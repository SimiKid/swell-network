#!/usr/bin/env python3
"""
Extension (optional, not a milestone): swell that arrived against swell that a storm left behind.

Status: a proposal. It changes nothing in the events, the links or the
network of steps 4 to 6, and no other step reads its output. The group and
the teaching assistants have to agree before the report uses it.

A storm that moves from node i to node j gives an edge i -> j although no
swell travelled from i to j. This step looks for these edges with the wind
sea, the part of the sea that the local wind is raising. A storm was at a
node when its wind sea was above the 95th percentile of the calendar month.
An event is local when a storm was at its node in the 48 hours before its
peak. An edge fails the wind-sea check when more than half of the target
events that it counted are local. The method is explained in `src/windsea.py`.

The step reports
- that the swell height never exceeds the total height, as the definition of
  the wind sea needs,
- why the wind sea at the peak of an event says nothing, and what the time
  before the peak says,
- the share of local events per node (a map of where swell is raised and
  where it arrives),
- the edges that fail, by travel time and by speed, and against the period
  check of step 6, which is independent of the wind sea,
- how the result depends on the two constants,
- what stays the same in the network without the failing edges.

Usage, from the repository root, after steps 2, 4 and 6:
  python pipeline/ext_wind_sea.py

Runs for about 30 seconds and needs about 7 GB of memory. Run it alone, not beside another step.

Writes:
  data/processed/wind_sea.nc        local flag per event, storm share and flag per link, local share per node
  results/ext_wind_sea.md           rule, events, edges, sensitivity, the network without the failing edges
  results/ext_wind_sea_map.png      share of local events per node
  results/ext_wind_sea_edges.png    edges that fail, by travel time and by speed against the swell
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import measures as M  # noqa: E402
from src import network as W  # noqa: E402
from src import sources as S  # noqa: E402
from src import windsea as X  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.events import STEP_HOURS, load_events, load_node_series  # noqa: E402
from src.maps import draw_map  # noqa: E402
from src.masks import load_masks  # noqa: E402

LOOK_BACKS = (0, 2, 4, 8, 12)               # time steps, for the sensitivity table (0, 12, 24, 48, 72 h)
LIMITS = (0.3, 0.4, 0.5, 0.6, 0.7)          # largest share of local events, for the sensitivity table
LAG_CLASSES = ((6, 12), (18, 24), (30, 48), (54, 96), (102, 336))            # travel time in hours
RATIO_CLASSES = ((0.0, 0.9), (0.9, 1.1), (1.1, 1.2), (1.2, 1.4), (1.4, np.inf))    # speed of the edge / group speed
BAND_LAT = 20.0                             # the latitude bands of step 5: north of 20 N, tropics, south of 20 S


def band_of(latitude):
    """Latitude band: 0 north of 20 N, 1 tropics, 2 south of 20 S."""
    return np.where(latitude > BAND_LAT, 0, np.where(latitude < -BAND_LAT, 2, 1))


def storm_within(storm, known, look_back):
    """
    Share of all time steps with a storm at the node at the step or in the `look_back` steps before it.

    This is the share of local events that events at random times would have.
    Steps whose window has a missing value and no storm are left out, as for
    the events.
    """
    found, complete = storm.copy(), known.copy()
    for back in range(1, look_back + 1):
        found[back:] |= storm[:-back]
        complete[back:] &= known[:-back]
        complete[:back] = False
    usable = found | complete
    return float(found[usable].mean())


def pct(x):
    return f"{100 * x:.1f}%"


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    events, _, times = load_events()
    links, nodes = W.load_network(filters=())
    n_nodes = len(nodes)
    lat = nodes.latitude.to_numpy()
    lon = nodes.longitude.to_numpy()
    tested = nodes.tested.to_numpy(bool)
    band = band_of(lat)
    band_names = (f"north of {BAND_LAT:g} N", "tropics", f"south of {BAND_LAT:g} S")
    months = pd.DatetimeIndex(times).month.to_numpy()

    # ---- wind sea and storms at the nodes --------------------------------------------------------
    series_times, series = load_node_series(masks, variables=("shts",), optional=(X.TOTAL_HEIGHT_VAR,))
    if not np.array_equal(series_times, times):
        sys.exit("The ERA5 files and events.nc have different time axes. Run pipeline/04_build_events.py again.")
    total, swell = series[X.TOTAL_HEIGHT_VAR], series["shts"]
    both = np.isfinite(total) & np.isfinite(swell)
    years_with_total = np.unique(pd.DatetimeIndex(times[np.isfinite(total).any(1)]).year)
    excess = (swell - total)[both]
    swell_above = float((excess > 0).mean())
    largest_excess = float(excess.max())
    del excess
    wind_sea = X.wind_sea_height(total, swell)
    known = np.isfinite(wind_sea)
    with np.errstate(invalid="ignore", divide="ignore"):
        energy_share = 1 - np.clip((swell / total) ** 2, 0, 1)          # share of the wave energy in the wind sea
    storm = X.storm_steps(wind_sea, months)

    step, node = events.step.to_numpy(), events.node_id.to_numpy()
    share_at_peak = energy_share[step, node].astype(float)
    share_all = energy_share[both].astype(float)
    del energy_share, total, swell, series, both

    # ---- local events ----------------------------------------------------------------------------
    local = {k: X.storm_before(storm, known, step, node, k) for k in LOOK_BACKS}
    chance = {k: storm_within(storm, known, k) for k in LOOK_BACKS}
    event_local = local[X.LOOK_BACK_STEPS]
    have = np.isfinite(event_local)
    n_events = np.bincount(node[have], minlength=n_nodes)
    with np.errstate(invalid="ignore", divide="ignore"):
        node_share = np.bincount(node[have], weights=event_local[have], minlength=n_nodes) / n_events
    node_share[~tested] = np.nan
    del wind_sea, known, storm

    # ---- share of local events among the target events that each link counted --------------------
    table = events.copy()
    for k in LOOK_BACKS:
        table[f"local_{k}"] = local[k]
    src, tgt = links.source.to_numpy(), links.target.to_numpy()
    _, _, _, means = W.matched_directions(table, src, tgt, links.window_steps.to_numpy(), n_steps=len(times),
                                          mean_of=[f"local_{k}" for k in LOOK_BACKS])
    share = {k: means[f"local_{k}"] for k in LOOK_BACKS}
    storm_share = share[X.LOOK_BACK_STEPS]
    passes = X.windsea_ok(storm_share)
    X.write_wind_sea(event_local, storm_share, passes, node_share)

    links["storm_share"], links["pass_windsea"] = storm_share, passes
    in_net = (links.pass_speed & links.pass_land & links.pass_direction).to_numpy()
    strict = in_net & links.pass_period.to_numpy()
    net = links[in_net]
    hours = X.LOOK_BACK_STEPS * STEP_HOURS

    # ---- summary: rule and definition ------------------------------------------------------------
    lines = [
        "# Extension: local events and the wind-sea check of the edges",
        "",
        "Status: a proposal, not part of the swell network. It changes nothing in the events, links or network of "
        "steps 4 to 6. The group and the teaching assistants have to agree before the report uses it.",
        "",
        "## Rule",
        "",
        f"- Wind sea: sqrt(`{X.TOTAL_HEIGHT_VAR}`^2 - `shts`^2), the height of the part of the sea that is not swell.",
        f"- Storm at a node: wind sea above the {X.STORM_PCT:g}th percentile of the node for the calendar month.",
        f"- Local event: a storm at the node at the peak of the event or in the {hours} h before it.",
        f"- Wind-sea check of an edge: it fails when more than {100 * X.MAX_STORM_SHARE:g}% of the target events "
        "that it counted are local. The counted events are those of step 6 (the window of the edge, never delay 0).",
        f"- Years with `{X.TOTAL_HEIGHT_VAR}`: {years_with_total.min()} to {years_with_total.max()}. Events of other "
        f"years have no value: {int((~have).sum()):,} of {len(events):,} events ({pct((~have).mean())}).",
        "",
        "## The definition of the wind sea on the data",
        "",
        "The definition needs the swell height to be at most the total height. "
        f"The swell is higher than the total at {pct(swell_above)} of the values, by at most {largest_excess:.4f} m, "
        "which is the rounding of the stored values. The wind sea is set to 0 there. The files hold no wind-sea "
        "height of ERA5 itself, so the sum of the two energies is not checked here. It follows from the wave model, "
        "which computes each height from its own part of the spectrum (see Sources), and holds for the spectrum of "
        "the model. Heights that were interpolated or averaged onto the grid of 2 degrees no longer add up exactly.",
        "",
        "## Why the time before the peak",
        "",
        "Share of the wave energy that is wind sea (1 - `shts`^2 / `swh`^2):",
        "",
        "| | Median | 95th percentile | Wind sea holds more than half |",
        "|---|---|---|---|",
        f"| All time steps | {np.nanmedian(share_all):.2f} | {np.nanpercentile(share_all, 95):.2f} | "
        f"{pct(np.nanmean(share_all > 0.5))} |",
        f"| At the peak of the events | {np.nanmedian(share_at_peak):.2f} | {np.nanpercentile(share_at_peak, 95):.2f} | "
        f"{pct(np.nanmean(share_at_peak[np.isfinite(share_at_peak)] > 0.5))} |",
        "",
        "At the peak of an event the sea is swell, whatever raised it: the event rule picks the highest swell, and "
        "the sea of a storm counts as swell once the wind has dropped. The wind sea at the peak therefore separates "
        "nothing. The time before the peak does:",
        "",
        "| Time searched before the peak | Events with a storm in it | The same for all time steps | Ratio |",
        "|---|---|---|---|",
    ]
    for k in LOOK_BACKS:
        mine = np.nanmean(local[k])
        mark = "**" if k == X.LOOK_BACK_STEPS else ""
        lines.append(f"| {mark}{k * STEP_HOURS} h{mark} | {mark}{pct(mine)}{mark} | {pct(chance[k])} | "
                     f"{mine / chance[k]:.1f} |")
    lines += [
        "",
        f"The middle column is the share that events at random times would have. With {hours} h, "
        f"{pct(np.nanmean(event_local))} of the events are local, {np.nanmean(event_local) / chance[X.LOOK_BACK_STEPS]:.1f} "
        "times the share of random times.",
        "",
        "## Local events by region",
        "",
        "| Band | Events with a value | Local | Tested nodes | Local share per node (median, lowest, highest) |",
        "|---|---|---|---|---|",
    ]
    event_band = band[node]
    for b, name in enumerate(band_names):
        sel = have & (event_band == b)
        per_node = node_share[tested & (band == b)]
        per_node = per_node[np.isfinite(per_node)]
        lines.append(f"| {name} | {int(sel.sum()):,} | {pct(event_local[sel].mean())} | {per_node.size:,} | "
                     f"{pct(np.median(per_node))}, {pct(per_node.min())}, {pct(per_node.max())} |")
    lines += [
        "",
        "Coasts of step 11:",
        "",
        "| Coast | Node | Events with a value | Local |",
        "|---|---|---|---|",
    ]
    coast_nodes = [(name, S.coast_node(lat, lon, tested, la, lo)) for name, la, lo in S.COASTS]
    for name, k in coast_nodes:
        lines.append(f"| {name} | {k} | {int(n_events[k]):,} | {pct(node_share[k])} |")
    coast_share = np.array([node_share[k] for _, k in coast_nodes])
    top = int(np.argmax(coast_share))
    below = [name for (name, _), value in zip(coast_nodes, coast_share) if value < chance[X.LOOK_BACK_STEPS]]
    lines += [
        "",
        f"Random times would give {pct(chance[X.LOOK_BACK_STEPS])}. {coast_nodes[top][0]} has the largest share "
        f"({pct(coast_share[top])}): most of its events follow a storm at the coast itself. "
        + (f"Below the share of random times: {', '.join(below)}." if below else
           "No coast lies below the share of random times."),
    ]

    # ---- summary: edges --------------------------------------------------------------------------
    def row(name, mask, bold=False):
        x = links.storm_share.to_numpy()[mask]
        x = x[np.isfinite(x)]
        mark = "**" if bold else ""
        return (f"| {mark}{name}{mark} | {int(mask.sum()):,} | {np.median(x):.2f} | {np.percentile(x, 90):.2f} | "
                f"{mark}{int((mask & ~passes).sum()):,}{mark} | {mark}{pct((mask & ~passes).sum() / mask.sum())}{mark} |")

    head = ["| Links | Number | Storm share (median) | Storm share (90th percentile) | Fail the check | Share |",
            "|---|---|---|---|---|---|"]
    lag_h, ratio = links.lag_h.to_numpy(), links.speed_ratio.to_numpy()
    lines += [
        "",
        "## Edges",
        "",
        "The storm share of an edge is the share of local events among the target events that it counted. "
        f"Links without a value: {int((~np.isfinite(storm_share)).sum()):,}; they pass.",
        "",
        *head,
        row("All significant links", np.ones(len(links), bool)),
        row("Fail the speed filter", ~links.pass_speed.to_numpy()),
        row("Pass speed and land, fail the direction filter",
            (links.pass_speed & links.pass_land & ~links.pass_direction).to_numpy()),
        row("Network", in_net, bold=True),
        row("Strict network (pass the period check)", strict),
        row("Network, fail the period check", in_net & ~strict),
        "",
        "By travel time, edges of the network:",
        "",
        *head,
        *(row(f"{lo} to {hi} h", in_net & (lag_h >= lo) & (lag_h <= hi)) for lo, hi in LAG_CLASSES),
        "",
        "By the speed of the edge divided by the group speed of its peak period (`speed_ratio` of step 6; 1 is the "
        "speed of the swell), edges of the network:",
        "",
        *head,
        *(row(f"{lo:g} to {hi:g}" if np.isfinite(hi) else f"{lo:g} and above",
              in_net & (ratio >= lo) & (ratio < hi)) for lo, hi in RATIO_CLASSES),
        "",
    ]
    slow = in_net & (ratio >= 0.9) & (ratio < 1.1)
    fast = in_net & (ratio >= 1.4)
    fail_net = in_net & ~passes
    both_fail = int((fail_net & ~strict).sum())
    rho = pd.Series(storm_share[in_net]).corr(pd.Series(ratio[in_net]), method="spearman")
    lines += [
        f"The check rests on the wind sea and the period check on the speed, so neither uses the data of the other. Among the "
        f"edges at the speed of their swell (ratio 0.9 to 1.1) {pct((slow & ~passes).sum() / slow.sum())} fail the "
        f"wind-sea check, among the edges that are 40% or more too fast {pct((fast & ~passes).sum() / fast.sum())}. "
        f"Rank correlation of storm share and speed ratio over the edges of the network: {rho:.2f}.",
        "",
        "| Edges of the network | Pass the wind-sea check | Fail the wind-sea check |",
        "|---|---|---|",
        f"| Pass the period check | {int((strict & passes).sum()):,} | {int((strict & ~passes).sum()):,} |",
        f"| Fail the period check | {int((in_net & ~strict & passes).sum()):,} | {both_fail:,} |",
        "",
        f"{pct(both_fail / fail_net.sum())} of the edges that fail the wind-sea check also fail the period check; "
        f"of all edges of the network {pct((in_net & ~strict).sum() / in_net.sum())} fail the period check.",
        "",
        "## Sensitivity",
        "",
        "Edges of the network that fail, for other values of the two constants. The chosen values are bold.",
        "",
        "| Time searched before the peak | " + " | ".join(f"Limit {100 * m:g}%" for m in LIMITS) + " |",
        "|---|" + "---|" * len(LIMITS),
    ]
    for k in LOOK_BACKS:
        cells = []
        for m in LIMITS:
            n = int((in_net & ~X.windsea_ok(share[k], m)).sum())
            chosen = k == X.LOOK_BACK_STEPS and m == X.MAX_STORM_SHARE
            cells.append(f"**{n:,} ({pct(n / in_net.sum())})**" if chosen else f"{n:,} ({pct(n / in_net.sum())})")
        lines.append(f"| {k * STEP_HOURS} h | " + " | ".join(cells) + " |")

    # ---- summary: the network without the failing edges ------------------------------------------
    def describe(mask):
        e = links[mask]
        s, t, q = e.source.to_numpy(), e.target.to_numpy(), e.q.to_numpy()
        out_s, in_s = M.strengths(s, t, q, n_nodes)
        top = np.argsort(-out_s, kind="stable")[:int(round(0.05 * tested.sum()))]
        to_tropics = (band[s] != 1) & (band[t] == 1)
        return [f"{len(e):,}", f"{e.speed_ratio.median():.2f}", pct(out_s[band == 2].sum() / out_s.sum()),
                pct((band[top] == 2).mean()), pct(in_s[band == 1].sum() / in_s.sum()), pct(to_tropics.mean()),
                pct((e.lag_h <= 12).mean())]

    variants = (("Network", in_net), ("Network, wind-sea check", in_net & passes),
                ("Strict network", strict), ("Strict network, wind-sea check", strict & passes))
    measures = ("Edges", "Speed ratio (median)", f"Out-strength south of {BAND_LAT:g} S",
                f"Strongest 5% of the sources south of {BAND_LAT:g} S", "In-strength in the tropics",
                "Edges from the mid-latitudes into the tropics", "Edges with a travel time of 12 h or less")
    columns = [describe(mask) for _, mask in variants]
    lines += [
        "",
        "## The network without the failing edges",
        "",
        "| | " + " | ".join(name for name, _ in variants) + " |",
        "|---|" + "---|" * len(variants),
        *(f"| {measure} | " + " | ".join(col[i] for col in columns) + " |" for i, measure in enumerate(measures)),
        "",
        "Sources of the coasts of step 11 (direct edges):",
        "",
        "| Coast | " + " | ".join(name for name, _ in variants) + " |",
        "|---|" + "---|" * len(variants),
    ]
    for name, k in coast_nodes:
        lines.append(f"| {name} | " + " | ".join(f"{int((mask & (tgt == k)).sum()):,}" for _, mask in variants) + " |")
    lines += [
        "",
        "## Sources",
        "",
        "Checked by a separate review against the documents themselves.",
        "",
        "- Wind sea and swell in the wave model of ECMWF: IFS Documentation Cy41r2, Part VII: ECMWF Wave Model "
        "(2016), Section 6.1. Wind sea is the part of the spectrum that is subject to wind forcing, swell is the "
        "rest, and each height comes from its own part. The formula for the heights is not written there. Not "
        "checked: that ERA5 uses this cycle.",
        "- The formula for the heights, and old wind sea in the swell of a wave model: Björkqvist, Pärt, Alari, "
        "Rikka, Lindgren and Tuomi (2021), Swell hindcast statistics for the Baltic Sea, Ocean Science 17, "
        "1815-1829, doi:10.5194/os-17-1815-2021. Their Eq. 6 is the formula. They find that waves raised at a "
        "place count as swell once the wind drops or turns. Their model is WAM for the Baltic Sea, not ERA5.",
        "- Share of the wave energy in the swell: Semedo, Sušelj, Rutgersson and Sterl (2011), Journal of Climate "
        "24, 1461-1479, doi:10.1175/2010JCLI3718.1.",
        "- The rule for a local event and the check of the edges are our own steps. No published source uses "
        "them.",
        "",
        "## Limits",
        "",
        "- A storm at the node before the peak does not prove that the swell is local. Swell from far away can "
        "arrive while a storm passes, and the event is then called local although part of it arrived. The check "
        "can therefore fail an edge of travelling swell.",
        "- The opposite error exists as well: a storm that passes beside a node raises swell there without a wind "
        "sea above the limit at the node itself. Such an event is not local here, although its storm was near.",
        "- ERA5 calls the part of the sea swell that the local wind no longer drives. The sea of a storm changes "
        "from wind sea to swell at the node when the wind drops or turns, without travelling.",
        f"- The two constants ({hours} h and {100 * X.MAX_STORM_SHARE:g}%) are choices; the sensitivity table shows "
        "what they change.",
        f"- No `{X.TOTAL_HEIGHT_VAR}` in the file of 2025, so the events of that year are not classified.",
        "- The edges stay in the network. The result is a flag, like the period check.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "ext_wind_sea.md").write_text(text)
    print(text)

    # ---- figure 1: share of local events per node -------------------------------------------------
    fig, ax = plt.subplots(figsize=(11, 6.5))
    mesh = draw_map(ax, masks, 100 * node_share, cmap="viridis", vmin=0, vmax=100,
                    title=f"Events with a storm at the node in the {hours} h before the peak")
    ax.set_ylabel("latitude (degrees north)")
    for _, k in coast_nodes:
        ax.scatter([lon[k]], [lat[k]], marker="*", s=160, c="white", edgecolor="black", zorder=3)
    fig.colorbar(mesh, ax=ax, shrink=0.7, label="local events (% of the events of the node)")
    fig.savefig(RESULTS / "ext_wind_sea_map.png", dpi=100, bbox_inches="tight")
    plt.close(fig)

    # ---- figure 2: failing edges by travel time and by speed --------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
    days = np.arange(0.25, 14.01, 0.5)
    lag_days = net.lag_h.to_numpy() / 24
    fails = ~net.pass_windsea.to_numpy()
    period_fails = ~net.pass_period.to_numpy()
    which = np.clip(np.digitize(lag_days, days) - 1, 0, len(days) - 2)
    count = np.bincount(which, minlength=len(days) - 1)
    centre = (days[:-1] + days[1:]) / 2
    ok = count >= 200
    for values, label, colour in ((fails, "wind-sea check", "#d95f02"), (period_fails, "period check", "#1b9e77")):
        axes[0].plot(centre[ok], 100 * np.bincount(which, weights=values, minlength=len(days) - 1)[ok] / count[ok],
                     marker="o", ms=3, label=label, color=colour)
    axes[0].set_xlabel("travel time of the edge (days)")
    axes[0].set_ylabel("edges that fail (%)")
    axes[0].set_title("By travel time", loc="left")
    axes[0].legend(frameon=False)
    bins = np.arange(0.7, 2.21, 0.1)
    r = net.speed_ratio.to_numpy()
    good = np.isfinite(r) & (r >= bins[0]) & (r < bins[-1])
    which = np.digitize(r[good], bins) - 1
    count = np.bincount(which, minlength=len(bins) - 1)
    ok = count >= 200
    centre = (bins[:-1] + bins[1:]) / 2
    axes[1].plot(centre[ok], 100 * np.bincount(which, weights=fails[good], minlength=len(bins) - 1)[ok] / count[ok],
                 marker="o", ms=3, color="#d95f02")
    axes[1].axvline(1.0, color="grey", lw=0.8, ls="--")
    axes[1].set_xlabel("speed of the edge / group speed of its peak period")
    axes[1].set_ylabel("edges that fail the wind-sea check (%)")
    axes[1].set_title("By speed against the swell", loc="left")
    fig.savefig(RESULTS / "ext_wind_sea_edges.png", dpi=100, bbox_inches="tight")
    plt.close(fig)
    print(f"Written: {X.WIND_SEA_FILE}, results/ext_wind_sea.md, results/ext_wind_sea_map.png, "
          "results/ext_wind_sea_edges.png")


if __name__ == "__main__":
    main()
