#!/usr/bin/env python3
"""
Step 5: links between nodes and their significance (Milestone 4).

For every ordered pair of nodes i -> j, counts how often events at j follow
events at i after a delay of 6 hours to 14 days, finds the delay where this
happens most often and tests the result against chance. The chance values
come from the same scan with the events shifted by whole years, which keeps
the season of every event. A link is significant when it is above the 99.9th
percentile of the chance values of pairs in the same latitude bands and with
similar event numbers. The summary shows that this holds the nominal rate of
chance links in every combination of bands, with a held-out test: every shift
is tested against thresholds found from the other 19. The method is explained
in `src/links.py`. The step needs the events of step 4.

The filters for swell speed and direction are Milestone 5. This step reports
the share of links whose distance and delay fit swell speeds only as a check,
and compares the speed of the links with the group speed of the peak wave
period that was measured at the events.

Usage, from the repository root:
  python pipeline/05_build_links.py

Runs for about 17 minutes and needs about 4 GB of memory (21 scans of 45 to 50 s each: one
for the real events and 20 for the shifts).

`pipeline/05b_check_null.py` is an optional check of the chance model itself, with shifts
inside the year.

Writes:
  data/processed/links.nc              one row per significant link, the tested nodes, the thresholds
  results/05_link_summary.md           counts, thresholds per group, delays, speeds, comparison with one threshold
  results/05_distance_vs_delay.png     distance against delay of the significant links, with the group speeds
                                       of the periods measured at the events
  results/05_links_per_node.png        maps of the outgoing and incoming links per node
  results/05_links_example.png         links from a storm-track node and links into Hawaii
  results/05_chance_distribution.png   link measure of the real pairs and of the shifted pairs

Read the result with `src.links.load_links`.
"""
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import links as L  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.events import MIN_PERIOD, STEP_HOURS, event_matrix, load_events, node_columns  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.masks import load_masks, node_table  # noqa: E402
from src.network import FEASIBILITY_SPEED_RANGE, group_speed_km_day  # noqa: E402

# Check only, not a filter: deep-water swell of about 8 to 25 s travels 500 to 1,700 km per day.
# The same range was used in the feasibility study. The filter itself is Milestone 5.
SPEED_RANGE = FEASIBILITY_SPEED_RANGE

# Nodes of the example figure: the storm of January 2016 (see step 4) and Hawaii.
EXAMPLE_SOURCE = (38.0, 190.0)
EXAMPLE_TARGET = (22.0, 202.0)

# The shift whose chance values are drawn in 05_chance_distribution.png.
PLOTTED_SHIFT = 10


def nearest_node(nodes, position):
    return int(np.argmin(gc_km(nodes.latitude.to_numpy(), nodes.longitude.to_numpy(), *position)))


# The thresholds by event number only are too low for some band combinations. To count the
# chance values above them, this many times more values are kept per scan than a threshold needs.
COUNT_ONLY_EXTRA = 5

COMBOS = [f"{a} -> {b}" for a in L.BANDS for b in L.BANDS]


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    nodes = node_table(masks)
    events, thresholds_events, times = load_events()
    if "peak_period" not in events or events.peak_period.isna().all():
        sys.exit("events.nc holds no peak wave period. Run pipeline/04_build_events.py again.")
    n_all = np.bincount(events.node_id, minlength=len(nodes))
    tested = np.flatnonzero(n_all >= L.MIN_EVENTS)
    M = len(tested)
    lat = nodes.latitude.to_numpy()[tested]
    lon = nodes.longitude.to_numpy()[tested]
    print(f"{M} of {len(nodes)} nodes have at least {L.MIN_EVENTS} events and are tested.")

    E = event_matrix(events, len(times), len(nodes))[:, tested].astype(np.float32)
    start = time.time()
    q, lag, window = L.lag_scan(E, E, return_window=True)
    print(f"Scan of the real events: {time.time() - start:.0f} s")
    # Two events of a node never fall inside one window (see `lag_scan`), so no pair can
    # count more coincidences than its smaller event number.
    if q.max() > 1 + 1e-6:
        sys.exit(f"Link measure above 1 ({q.max():.3f}): two events of one node lie inside one window. "
                 "Check the event rule (src/events.py) against the window of the scan (src/links.py).")

    groups, edges = L.pair_groups(n_all[tested], latitude=lat)
    groups_count, _ = L.pair_groups(n_all[tested])           # event number only, for the comparison
    single = np.zeros_like(groups_count)
    np.fill_diagonal(single, -1)
    combo = (groups // L.N_GROUPS).astype(int)
    combo[groups < 0] = -1
    # The groups by event number, kept apart per band combination. They get no thresholds of
    # their own: their chance values are counted against the thresholds by event number only,
    # to show what those thresholds let through in each band combination.
    count_by_combo = np.where(groups >= 0, combo * L.N_GROUPS + groups_count, -1).astype(np.int16)
    n_scans = len(L.SHIFT_YEARS)
    tails = {name: L.ChanceTail(g, n_scans=n_scans)
             for name, g in (("bands", groups), ("count", groups_count), ("one", single))}
    tail_by_combo = L.ChanceTail(count_by_combo, n_scans=n_scans, extra=COUNT_ONLY_EXTRA)
    plotted = None
    for k in L.SHIFT_YEARS:
        start = time.time()
        q_chance, _ = L.lag_scan(E, L.shift_years(E, k))
        for tail in (*tails.values(), tail_by_combo):
            tail.add(q_chance)
        if k == PLOTTED_SHIFT:
            plotted = q_chance[groups >= 0]
        print(f"  chance scan, shift {k:2d} years: {time.time() - start:.0f} s")
    thr = tails["bands"].thresholds()
    thr_count = tails["count"].thresholds()
    thr_one = tails["one"].thresholds()
    sig = L.significance(q, groups, thr)
    sig_count = L.significance(q, groups_count, thr_count)
    sig_one = L.significance(q, single, thr_one)

    links = L.links_table(q, lag, sig, tested, groups, thr, window=window)
    L.write_links(links, tested, thr, edges)

    del q_chance

    # ---- held-out calibration per band combination ----------------------------------------------
    # Every shift is tested against thresholds found from the other 19 shifts. A test on the
    # shifts that set the thresholds would give the nominal rate by construction.
    off = groups >= 0
    n_pairs = int(off.sum())
    pairs_combo = np.bincount(combo[off], minlength=9)

    def rate_per_combo(counts):
        """Counts per scan and group (9 x N_GROUPS groups) -> share of the pairs per scan and band combination."""
        padded = np.zeros((n_scans, 9 * L.N_GROUPS), np.int64)
        padded[:, :counts.shape[1]] = counts
        return padded.reshape(n_scans, 9, L.N_GROUPS).sum(2) / np.maximum(pairs_combo, 1)

    above, exact = tails["bands"].count_above(tails["bands"].leave_one_out())
    count_thr = tails["count"].leave_one_out()               # shifts x groups by event number
    above_count, exact_count = tail_by_combo.count_above(
        count_thr[:, np.arange(tail_by_combo.n_groups) % L.N_GROUPS])
    rate = {"bands": rate_per_combo(above), "count": rate_per_combo(above_count)}
    rate_all = above.sum(1) / n_pairs                        # all pairs, per shift
    filled = pairs_combo > 0                                 # all nine, unless a band has no tested node
    combo_mean = rate["bands"].mean(0)[filled]               # per band combination, mean of the shifts
    nominal = (100 - L.SIG_PCT) / 100
    lower_limits = int((~exact).sum() + (~exact_count).sum())

    # ---- checks ---------------------------------------------------------------------------------
    i, j = np.nonzero(sig)
    dist = gc_km(lat[i], lon[i], lat[j], lon[j])
    lag_days = lag[i, j] / L.STEPS_PER_DAY
    half = 0.5 / L.STEPS_PER_DAY        # half a time step of tolerance on the delay

    def fits_speed(d, days):
        return (d >= SPEED_RANGE[0] * np.clip(days - half, 0, None)) & (d <= SPEED_RANGE[1] * (days + half))

    fit = fits_speed(dist, lag_days)
    # the same check on pairs that are not significant, as a reference
    ni, nj = np.nonzero(off & ~sig)
    pick = np.linspace(0, len(ni) - 1, min(len(ni), 2_000_000)).astype(int)
    ni, nj = ni[pick], nj[pick]
    fit_ref = fits_speed(gc_km(lat[ni], lon[ni], lat[nj], lon[nj]), lag[ni, nj] / L.STEPS_PER_DAY)
    far = lag_days >= 1
    speed = dist[far] / lag_days[far]
    # The swell that was measured: the peak wave period at the events sets the speed of their energy.
    peak = events.peak_period.dropna().to_numpy()
    peak_median, peak_high = np.percentile(peak, [50, 99])
    km_day_per_s = float(group_speed_km_day(1.0))            # the group speed grows in proportion to the period
    reciprocal = sig & sig.T
    out_deg, in_deg = sig.sum(1), sig.sum(0)
    south = lat < -L.BAND_LIMIT_DEG
    max_lag = L.max_lag_steps()

    lines = [
        "# Links",
        "",
        f"Events of step 4, {len(times)} time steps. Delays from {L.MIN_LAG_STEPS * STEP_HOURS} h to {L.MAX_LAG_DAYS} days, "
        f"counted with a tolerance of {L.TOLERANCE_STEPS} time step on either side.",
        "",
        "## Method",
        "",
        f"- Tested nodes: {M} of {len(nodes)}, those with at least {L.MIN_EVENTS} events. "
        f"The other {len(nodes) - M} nodes have no links.",
        f"- Ordered pairs tested: {n_pairs:,}.",
        f"- Chance values: the same scan with the events of the target node shifted by 1 to "
        f"{L.SHIFT_YEARS[-1]} whole years ({len(L.SHIFT_YEARS)} scans, {n_pairs * len(L.SHIFT_YEARS):,} values). "
        "No random numbers are used.",
        f"- Threshold: {L.SIG_PCT}th percentile of the chance values, separately in "
        f"{int(groups.max()) + 1} groups: 9 combinations of the latitude bands of source and target "
        f"(north of {L.BAND_LIMIT_DEG:g} N, tropics, south of {L.BAND_LIMIT_DEG:g} S), each split into "
        f"{L.N_GROUPS} groups of equal size by sqrt(n_i n_j).",
        "",
        "## Counts",
        "",
        f"- Significant links: {len(links):,} of {n_pairs:,} ordered pairs ({100 * len(links) / n_pairs:.2f}%).",
        f"- Expected by chance: about {n_pairs * rate_all.mean():,.0f} links, {100 * rate_all.mean():.3f}% of the "
        f"pairs and {100 * n_pairs * rate_all.mean() / len(links):.1f}% of the significant links. This is the "
        f"held-out rate of the calibration below; single shift years give {n_pairs * rate_all.min():,.0f} to "
        f"{n_pairs * rate_all.max():,.0f}.",
        f"- Links in both directions (i -> j and j -> i): {int(reciprocal.sum()) // 2:,} pairs.",
        f"- Outgoing links per tested node: median {np.median(out_deg):.0f}, max {out_deg.max()}, "
        f"without any {int((out_deg == 0).sum())}.",
        f"- Incoming links per tested node: median {np.median(in_deg):.0f}, max {in_deg.max()}, "
        f"without any {int((in_deg == 0).sum())}.",
        f"- Link measure q of the significant links: median {np.median(links.q):.3f}, largest {links.q.max():.2f} "
        "(never above 1, because two events of a node are at least 36 h apart).",
        "",
        "## Delays",
        "",
        f"- Delay of the significant links: median {np.median(lag_days):.2f} days, "
        f"middle half {np.percentile(lag_days, 25):.2f} to {np.percentile(lag_days, 75):.2f} days.",
        f"- At the shortest delay ({L.MIN_LAG_STEPS * STEP_HOURS} h): {100 * np.mean(lag[i, j] == L.MIN_LAG_STEPS):.1f}%. "
        f"At the longest ({L.MAX_LAG_DAYS} days): {100 * np.mean(lag[i, j] >= max_lag):.1f}%. "
        f"Longest travel time: {lag[i, j].max() / L.STEPS_PER_DAY:.2f} days.",
        f"- Travel time differs from the centre of the best window: {100 * np.mean(lag[i, j] != window[i, j]):.0f}% "
        "of the links (by one time step).",
        f"- Distance of the significant links: median {np.median(dist):,.0f} km, "
        f"90th percentile {np.percentile(dist, 90):,.0f} km.",
        "",
        "## Check against swell speeds (not a filter)",
        "",
        f"- Share of significant links whose distance and delay fit {SPEED_RANGE[0]:.0f} to "
        f"{SPEED_RANGE[1]:.0f} km per day: {100 * fit.mean():.0f}%. Non-significant pairs: {100 * fit_ref.mean():.0f}%.",
    ]
    if far.any():
        lines.append(f"- Implied speed of links with a delay of 1 day or more: median {np.median(speed):,.0f} km per day, "
                     f"middle half {np.percentile(speed, 25):,.0f} to {np.percentile(speed, 75):,.0f}.")
        needed = np.median(speed) / km_day_per_s
        lines += [
            f"- Group speed at the peak wave period of the events: {group_speed_km_day(peak_median):,.0f} km per day "
            f"at the median ({peak_median:.1f} s) and {group_speed_km_day(peak_high):,.0f} km per day at the 99th "
            f"percentile ({peak_high:.1f} s).",
            f"- Swell would need a period of {needed:.1f} s to travel at the median speed of these links. "
            f"{100 * np.mean(peak >= needed):.2f}% of the events have a peak period that long. Step 6 compares "
            "every link with the peak period of its own events.",
        ]
    lines += [
        "",
        "## Thresholds and links per band combination",
        "",
        "Each combination has ten thresholds, one per group of sqrt(n_i n_j); the table gives their range.",
        "",
        "| Source -> target | Pairs | Thresholds | Links | Share significant |",
        "|---|---|---|---|---|",
    ]
    for c, name in enumerate(COMBOS):
        sel = combo == c
        t = thr[c * L.N_GROUPS:(c + 1) * L.N_GROUPS]
        lines.append(f"| {name} | {int(sel.sum()):,} | {t.min():.3f} to {t.max():.3f} | {int(sig[sel].sum()):,} | "
                     f"{100 * sig[sel].mean():.2f}% |")
    lines += [
        "",
        "## Calibration: chance values above the threshold, held out",
        "",
        f"Each of the {n_scans} shifts is tested against thresholds that were found without it, from the other "
        f"{n_scans - 1} shifts. The table gives the share of its chance values above those thresholds per band "
        f"combination: the mean over the {n_scans} shifts, and the lowest and the highest single shift. The nominal "
        f"rate is {100 - L.SIG_PCT:.1f}%. A test on the shifts that set the thresholds would give the nominal rate by "
        "construction; this one does not. The last column uses thresholds by event number only, without the bands "
        "(the first version of this step), found and tested in the same way.",
        "",
        "| Source -> target | Mean of the shifts (used) | Lowest shift | Highest shift | Event number only (mean) |",
        "|---|---|---|---|---|",
    ]
    for c, name in enumerate(COMBOS):
        if not filled[c]:
            lines.append(f"| {name} | no pairs | | | |")
            continue
        lines.append(f"| {name} | {100 * rate['bands'][:, c].mean():.3f}% | {100 * rate['bands'][:, c].min():.3f}% | "
                     f"{100 * rate['bands'][:, c].max():.3f}% | {100 * rate['count'][:, c].mean():.3f}% |")
    lines += [
        f"| all pairs | {100 * rate_all.mean():.3f}% | {100 * rate_all.min():.3f}% | {100 * rate_all.max():.3f}% | |",
        "",
        f"- The mean lies between {100 * combo_mean.min():.3f}% and {100 * combo_mean.max():.3f}% in the band "
        "combinations" + (", at the nominal rate: the thresholds hold on shifts that they were not made from."
                          if np.all(np.abs(combo_mean / nominal - 1) < 0.1) else
                          ". WARNING: this is more than a tenth away from the nominal rate. Check the thresholds."),
        f"- Single shifts differ: by a factor of {rate_all.max() / rate_all.min():.1f} over all pairs and by up to "
        f"{(rate['bands'].max(0)[filled] / rate['bands'].min(0)[filled]).max():.1f} within one band combination. "
        "A shift pairs each "
        "year with another year, and years differ in their storms, so one shift is a small sample of chance. The "
        f"thresholds use all {n_scans} together.",
        "- The check holds for the chance model of the year shift. Whether that model is the right one is a "
        "separate question: `pipeline/05b_check_null.py` repeats the scan with shifts inside the year.",
    ]
    if lower_limits:
        lines.append(f"- {lower_limits} of the counts behind this table are lower limits, because more chance values "
                     "passed a threshold than were kept. Raise `COUNT_ONLY_EXTRA`.")
    lines += [
        "",
        "## Comparison with simpler thresholds",
        "",
        f"- Thresholds by event number only ({L.N_GROUPS} groups): {int(sig_count.sum()):,} links.",
        f"- One threshold for all pairs: q > {thr_one[0]:.3f}, {int(sig_one.sum()):,} links.",
        f"- Share of the links that start south of {L.BAND_LIMIT_DEG:g} S: {100 * south[i].mean():.0f}% with the "
        f"thresholds used, {100 * south[np.nonzero(sig_count)[0]].mean():.0f}% by event number only, "
        f"{100 * south[np.nonzero(sig_one)[0]].mean():.0f}% with one threshold "
        f"({100 * south.mean():.0f}% of the tested nodes lie there).",
    ]
    cross = (combo == 2) | (combo == 6)                       # north -> south and south -> north
    lines.append(f"- Links between the hemispheres (north <-> south): {int(sig[cross].sum()):,} with the thresholds "
                 f"used, {int(sig_count[cross].sum()):,} by event number only.")
    text = "\n".join(lines) + "\n"
    (RESULTS / "05_link_summary.md").write_text(text)
    print(text)

    # ---- distance against delay -----------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 5.2))
    hb = ax.hexbin(lag_days, dist, gridsize=(56, 40), bins="log", cmap="viridis", mincnt=1)
    x = np.linspace(0, L.MAX_LAG_DAYS, 50)
    for period, style, name in ((MIN_PERIOD, ":", "period limit of the events"),
                                (peak_median, "--", "median peak period of the events"),
                                (peak_high, "-.", "99th percentile of the peak period")):
        v = group_speed_km_day(period)
        ax.plot(x, v * x, style, color="#d62728", lw=1.2, label=f"{name}, {period:.1f} s ({v:,.0f} km/day)")
    ax.set_ylim(0, np.percentile(dist, 99.5) * 1.05)
    ax.set_xlabel("delay (days)")
    ax.set_ylabel("great-circle distance (km)")
    ax.set_title("Significant links: distance against delay", loc="left")
    ax.legend(fontsize=8, loc="lower right", facecolor="white", framealpha=0.9, edgecolor="none",
              title="group speed of swell", title_fontsize=8)
    fig.colorbar(hb, ax=ax, label="links")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULTS / "05_distance_vs_delay.png", dpi=150)
    plt.close(fig)

    # ---- links per node -------------------------------------------------------------------------
    rows, cols = node_columns(masks)
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8))
    vmax = np.percentile(np.concatenate([out_deg, in_deg]), 99)
    for ax, deg, name in ((axes[0], out_deg, "outgoing"), (axes[1], in_deg, "incoming")):
        grid = np.full(masks.node.shape, np.nan)
        full = np.full(len(nodes), np.nan)
        full[tested] = deg
        grid[rows, cols] = full
        mesh = ax.pcolormesh(masks.longitude, masks.latitude, grid, cmap="viridis", vmin=0, vmax=vmax, shading="nearest")
        ax.set_aspect("equal")
        ax.set_title(f"{name} links per node (grey: not tested)", loc="left")
        ax.set_xlabel("longitude (degrees east)")
        ax.set_facecolor("#d9d9d9")
        untested = np.zeros(masks.node.shape, bool)
        untested[rows, cols] = np.isnan(full)
        ax.pcolormesh(masks.longitude, masks.latitude, np.where(untested, 1.0, np.nan), cmap="Greys",
                      vmin=0, vmax=2, shading="nearest")
    axes[0].set_ylabel("latitude (degrees north)")
    fig.colorbar(mesh, ax=axes, shrink=0.8, label="links")
    fig.savefig(RESULTS / "05_links_per_node.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---- example: links from the storm node and into Hawaii -------------------------------------
    pos = {int(n): k for k, n in enumerate(tested)}
    src_node = nearest_node(nodes, EXAMPLE_SOURCE)
    tgt_node = nearest_node(nodes, EXAMPLE_TARGET)
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8))
    for ax, node, outgoing in ((axes[0], src_node, True), (axes[1], tgt_node, False)):
        grid = np.full(masks.node.shape, np.nan)
        if node in pos:
            k = pos[node]
            linked = sig[k] if outgoing else sig[:, k]
            delay = (lag[k] if outgoing else lag[:, k]) / L.STEPS_PER_DAY
            full = np.full(len(nodes), np.nan)
            full[tested[linked]] = delay[linked]
            grid[rows, cols] = full
        land = np.where(masks.node.values == 1, np.nan, 1.0)
        ax.pcolormesh(masks.longitude, masks.latitude, land, cmap="Greys", vmin=0, vmax=4, shading="nearest")
        mesh = ax.pcolormesh(masks.longitude, masks.latitude, grid, cmap="plasma", vmin=0, vmax=L.MAX_LAG_DAYS,
                             shading="nearest")
        la, lo = nodes.latitude[node], nodes.longitude[node]
        ax.scatter([lo], [la], marker="*", s=260, c="#2ca02c", edgecolor="white", zorder=3)
        ax.set_aspect("equal")
        ax.set_xlabel("longitude (degrees east)")
        n_links = int(np.isfinite(grid).sum())
        if outgoing:
            ax.set_title(f"Links from node {node} ({la:.0f} N, {lo:.0f} E): {n_links} targets", loc="left")
        else:
            ax.set_title(f"Links into node {node} near Hawaii ({la:.0f} N, {lo:.0f} E): {n_links} sources", loc="left")
    axes[0].set_ylabel("latitude (degrees north)")
    fig.colorbar(mesh, ax=axes, shrink=0.8, label="delay (days)")
    fig.savefig(RESULTS / "05_links_example.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---- link measure of real and shifted pairs -------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 4.2))
    bins = np.linspace(0, np.percentile(q[off], 99.9) * 1.2, 120)
    ax.hist(q[off], bins=bins, histtype="step", lw=1.5, color="#1f77b4", label="real events", log=True)
    ax.hist(plotted, bins=bins, histtype="step", lw=1.5, color="#7f7f7f",
            label=f"events shifted by {PLOTTED_SHIFT} years (chance)", log=True)
    for t in (thr.min(), thr.max()):
        ax.axvline(t, color="#d62728", ls="--", lw=1)
    ax.text(thr.max(), ax.get_ylim()[1] * 0.3, "  thresholds\n  of the groups", color="#d62728", fontsize=8)
    ax.set_xlabel("link measure q (best delay)")
    ax.set_ylabel("ordered pairs")
    ax.set_title("Link measure of real and shifted events", loc="left")
    ax.legend(frameon=False, fontsize=8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULTS / "05_chance_distribution.png", dpi=150)
    plt.close(fig)

    print(f"Written: {L.LINK_FILE}, results/05_link_summary.md, results/05_distance_vs_delay.png, "
          "results/05_links_per_node.png, results/05_links_example.png, results/05_chance_distribution.png")


if __name__ == "__main__":
    main()
