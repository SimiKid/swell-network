#!/usr/bin/env python3
"""
Step 6: filters for speed, land and direction, and the swell network (Milestone 5).

Finds the significant links of step 5 that can be travelling swell:
- speed: distance over travel time between the group speeds of 10 s and 25 s swell,
- land: no more than 200 km of the great-circle path over land, and no more than 100 km
  over a land mass of three or more connected cells,
- direction: the swell at the target comes from the source (within 45 degrees).
The filters are explained in `src/network.py`. The step also checks on the
data that ERA5 gives the swell direction as "coming from", counts the edges
for other values of the filter constants, and reports which land masses the
land filter removes links at.

No link is deleted. Every significant link is stored with the value that each
filter looked at and one flag per filter. The network is the set of links
that pass all three filters; `load_network` returns it by default and other
combinations on request.

The speed filter only asks whether some swell could have made the trip. The
step therefore also compares the speed of every edge with the group speed of
the peak wave period that was measured at its own target events. This
comparison is the evidence that the delays are travel times of swell, and the
summary reports where it holds and where it does not.

From the same comparison the step computes the period check: a link fails
when it is more than 20% faster than the swell of its peak period, which is
what a moving storm gives. The result is stored as the flag `pass_period`.
It is not a filter. The edges that fail stay in the network, and
`load_network(strict=True)` returns the strict network without them. The
summary counts them by travel time and by latitude.

Usage, from the repository root:
  python pipeline/06_filter_network.py

Writes:
  data/processed/network.nc          all significant links with filter values and pass flags; all nodes
  results/06_network_summary.md      links removed by each filter, convention check, sensitivity, network counts
  results/06_filter_steps.png        distance against delay before and after the filters
  results/06_direction_check.png     swell direction at the target against the bearing to the source
  results/06_edges_per_node.png      maps of outgoing and incoming edges per node
  results/06_coast_sources.png       sources of four coasts, coloured by travel time

Read the result with `src.network.load_network` (add `as_graph=True` for a networkx DiGraph).

Runs for about 1 minute and needs about 6 GB of memory.
"""
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patheffects import withStroke
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import figures as F  # noqa: E402
from src import network as W  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.events import STEP_HOURS, load_events, node_columns  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.links import BAND_LIMIT_DEG, latitude_band, load_links  # noqa: E402
from src.masks import REGIONS, load_masks, node_table  # noqa: E402

# Other values of the filter constants, for the sensitivity table. One is changed at a time.
SPEED_VARIANTS = {"{:,.0f} to {:,.0f} km/day (feasibility study)".format(*W.FEASIBILITY_SPEED_RANGE):
                      W.FEASIBILITY_SPEED_RANGE,
                  "12 to 25 s swell": (float(W.group_speed_km_day(12)), W.SPEED_RANGE[1])}
# name, limit on the path over any land (km), limit on the path over the large land masses (km)
LAND_VARIANTS = (
    ("no stricter limit for large land masses ({land:g} km over any land)", W.LAND_TOL_KM, np.inf),
    ("{barrier:g} km over any land", W.BARRIER_TOL_KM, np.inf),
    ("no land at all on the path", 0.0, np.inf),
    ("500 km over any land", 500.0, np.inf),
    ("no land filter", np.inf, np.inf),
)
# Other sizes from which a land mass counts as a barrier (the filter uses W.BARRIER_MIN_CELLS).
BARRIER_SIZE_VARIANTS = (2, 5)
DIRECTION_VARIANTS = (30.0, 60.0, np.inf)
PERIOD_MARGINS = (0.1, W.PERIOD_MARGIN, 0.3)        # margins of the period check, for the strict network

# An edge counts as consistent with its swell when its speed is within this share of the group speed.
RATIO_TOL = 0.2
# The period that the report first compared the link speeds with. The summary states whether it occurs.
LONG_PERIOD_S = 20.0

# Names of the large land masses for the summary, each given by one of its cells (latitude,
# longitude). A land mass without a name here is called by the position of its first cell.
LAND_MASS_NAMES = (
    ("North America", 44, 260), ("Australia with Tasmania", -26, 136), ("Asia", 50, 130),
    ("South America north of 18 S", -10, 284), ("South America south of 22 S", -30, 290),
    ("New Guinea", -6, 140), ("Kamchatka", 56, 160), ("Japan (Honshu and Hokkaido)", 36, 138),
    ("Alaska", 60, 200), ("coast of China at 120 E", 32, 120), ("North Island of New Zealand", -38, 176),
    ("South Island of New Zealand", -44, 170), ("Sulawesi", -4, 120),
)

# Coasts of the example figure (target positions; the nearest tested node is used).
COASTS = (("Hawaii (north shore)", 22.0, 202.0), ("California", 36.0, 236.0),
          ("central Chile", -34.0, 286.0), ("eastern Australia", -34.0, 152.0))


def fmt_tol(x, unit):
    return "none" if np.isinf(x) else f"{x:g} {unit}"


def position(lat, lon):
    return f"{abs(lat):g} {'N' if lat >= 0 else 'S'} {lon:g} E"


def land_mass_names(labels, grid_lat, grid_lon):
    """Name of every land mass: from LAND_MASS_NAMES where one of its cells is listed, else its first cell."""
    names = {}
    for name, la, lo in LAND_MASS_NAMES:
        k = int(labels[np.argmin(np.abs(grid_lat - la)), np.argmin(np.abs(grid_lon - lo))])
        if k:
            names[k] = name
    for k in range(1, int(labels.max()) + 1):
        if k not in names:
            i, j = (int(a[0]) for a in np.nonzero(labels == k))
            names[k] = position(grid_lat[i], grid_lon[j])
    return names


def draw_filter_steps(lag_days, dist, final, event_peak):
    """Distance against travel time of all significant links and of the edges that pass the filters."""
    ymax = np.percentile(dist, 99.5) * 1.05
    x = np.array([0, 14.5])
    with F.report_style():
        fig, axes = plt.subplots(1, 2, figsize=(F.TEXT_WIDTH, 2.6), sharey=True)
        bins = []
        for ax, mask, title in ((axes[0], np.ones(len(dist), bool), F.lettered("a", f"Significant links ({len(dist):,})")),
                                (axes[1], final, F.lettered("b", f"Edges of the network ({int(final.sum()):,})"))):
            bins.append(ax.hexbin(lag_days[mask], dist[mask], gridsize=(56, 40), bins="log", cmap=F.AMOUNT,
                                  mincnt=1, extent=(0, 14.5, 0, ymax), linewidths=0.1, zorder=1))
            for period, style in ((W.MIN_PERIOD_S, (0, (4, 3))), (event_peak, "-"), (W.MAX_PERIOD_S, (0, (4, 3)))):
                v = W.group_speed_km_day(period)
                ax.plot(x, v * x, ls=style, color=F.CORAL, lw=1.2,
                        path_effects=[withStroke(linewidth=2.6, foreground="white")])
                ax.annotate(f"{period:.0f} s", (ymax / v, ymax), xytext=(0, 2), textcoords="offset points",
                            ha="center", va="bottom", fontsize=7, color=F.SOFT, annotation_clip=False)
            ax.set_xlim(0, 14.5)
            ax.set_ylim(0, ymax)
            ax.set_xticks(range(0, 15, 2))
            ax.yaxis.set_major_formatter("{x:,.0f}")
            ax.set_xlabel("travel time (days)")
            ax.set_title(title, pad=13)
            ax.grid()
        axes[0].set_ylabel("distance (km)")
        for hexagons in bins:                           # one scale for both panels
            hexagons.set_clim(1, max(h.get_array().max() for h in bins))
        F.colour_bar(fig, bins[0], axes, "links per bin", pad=0.01)
        F.save_report_figure(fig, "06_filter_steps")


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    nodes = node_table(masks)
    events, _, times = load_events()
    links, tested = load_links()
    n_events = np.bincount(events.node_id, minlength=len(nodes))
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    src, tgt = links.source.to_numpy(), links.target.to_numpy()
    lag = links.lag_steps.to_numpy().astype(int)
    dist = gc_km(lat[src], lon[src], lat[tgt], lon[tgt])
    window = links.window_steps.to_numpy().astype(int)
    n0 = len(links)
    print(f"{n0:,} significant links of step 5.")

    # The value of each filter is computed for every significant link, also for the links that
    # another filter removes. So the flags are independent, every combination of filters can be
    # read from the file, and all variants of the sensitivity table come from the same numbers.
    start = time.time()
    category, grid_lat, grid_lon = masks.category.values, masks.latitude.values, masks.longitude.values
    mass_labels, mass_cells = W.land_masses(category)
    barrier = W.barrier_cells(category)
    land_km, leaves, barrier_km = W.land_on_paths_chunked(lat[src], lon[src], lat[tgt], lon[tgt], category,
                                                          grid_lat, grid_lon, barrier=barrier)
    print(f"Land along {n0:,} paths: {time.time() - start:.0f} s")
    if "peak_period" not in events or events.peak_period.isna().all():
        sys.exit("events.nc holds no peak wave period. Run pipeline/04_build_events.py again.")
    start = time.time()
    mean_dir, dir_len, n_matched, means = W.matched_directions(events, src, tgt, window, n_steps=len(times),
                                                              mean_of=("peak_period", "period"))
    print(f"Directions and periods of {n0:,} links: {time.time() - start:.0f} s")
    # the speed of the link against the group speed of the swell that its target events measured
    peak_period, mean_period = means["peak_period"], means["period"]
    speed = dist / (lag / W.STEPS_PER_DAY)
    with np.errstate(invalid="ignore"):
        speed_ratio = speed / W.group_speed_km_day(peak_period)
        ratio_mean_period = speed / W.group_speed_km_day(mean_period)
    expected = W.bearing_deg(lat[tgt], lon[tgt], lat[src], lon[src])     # from the target towards the source
    diff_from = W.angle_diff_deg(mean_dir, expected)

    def passes(speed_range=W.SPEED_RANGE, speed_tol=W.TOLERANCE_STEPS, land_tol=W.LAND_TOL_KM,
               barrier_tol=W.BARRIER_TOL_KM, dir_tol=W.DIRECTION_TOL_DEG):
        """The three flags for one choice of the filter constants, each on its own."""
        with np.errstate(invalid="ignore"):
            return (W.speed_ok(dist, lag, speed_range, speed_tol),
                    W.land_ok(land_km, barrier_km, land_tol, barrier_tol),
                    (diff_from <= dir_tol) | (np.isinf(dir_tol) & (n_matched > 0)))

    def keep(**constants):
        """Links left after speed, after speed and land, and after all three filters."""
        speed, land, direction = passes(**constants)
        return speed, speed & land, speed & land & direction

    pass_speed, pass_land, pass_direction = passes()
    ok_speed, ok_land, ok_dir = keep()
    final = ok_dir
    # the period check: a flag on every link, not a filter of the network
    pass_period = W.period_ok(dist, lag, peak_period)
    strict = final & pass_period
    lag_days = lag / W.STEPS_PER_DAY
    short_lag = lag <= W.SHORT_LAG_STEPS
    table = pd.DataFrame({
        "source": src, "target": tgt, "q": links.q.to_numpy(),
        "lag_steps": lag, "lag_h": links.lag_h.to_numpy(), "window_steps": window,
        "distance_km": dist, "speed_km_day": speed,
        "peak_period_s": peak_period, "mean_period_s": mean_period, "speed_ratio": speed_ratio,
        "direction_deg": mean_dir, "bearing_to_source_deg": expected,
        "direction_diff_deg": diff_from, "direction_spread": 1 - dir_len,
        "matched_events": n_matched, "land_km": land_km, "barrier_km": barrier_km, "leaves_box": leaves,
        "short_lag": short_lag,
        "pass_speed": pass_speed, "pass_land": pass_land, "pass_direction": pass_direction,
        "pass_period": pass_period,
    })
    edges = table[final].reset_index(drop=True)           # the network
    is_tested = np.zeros(len(nodes), bool)
    is_tested[tested] = True
    node_out = pd.DataFrame({"node_id": nodes.node_id, "latitude": lat, "longitude": lon,
                             "region": nodes.region, "events": n_events, "tested": is_tested})
    W.write_network(table, node_out)

    # ---- paths that leave the data box ----------------------------------------------------------
    # Counted by the side on which they leave. Only the few links that leave are traced again.
    out = np.flatnonzero(leaves)
    p_lat, p_lon, p_path, _ = W.path_points(lat[src[out]], lon[src[out]], lat[tgt[out]], lon[tgt[out]])
    half = abs(float(masks.latitude.values[0] - masks.latitude.values[1])) / 2
    south = np.zeros(n0, bool)
    north = np.zeros(n0, bool)
    south[out] = np.bincount(p_path, weights=p_lat < masks.latitude.values.min() - half, minlength=len(out)) > 0
    north[out] = np.bincount(p_path, weights=p_lat > masks.latitude.values.max() + half, minlength=len(out)) > 0
    sideways = leaves & ~south & ~north

    # ---- what the land filter removes -----------------------------------------------------------
    # Among the links that pass the two other filters, so that the counts are edges of the network.
    others = pass_speed & pass_direction
    big = mass_cells >= W.BARRIER_MIN_CELLS
    big[0] = False
    strict_only = others & (land_km <= W.LAND_TOL_KM) & (barrier_km > W.BARRIER_TOL_KM)
    rows = np.flatnonzero(strict_only)
    crossed = W.main_land_mass(lat[src[rows]], lon[src[rows]], lat[tgt[rows]], lon[tgt[rows]],
                               np.where(barrier, mass_labels, 0), grid_lat, grid_lon)
    names = land_mass_names(mass_labels, grid_lat, grid_lon)
    per_mass = np.bincount(crossed, minlength=len(mass_cells))
    island_only = others & pass_land & (land_km > W.BARRIER_TOL_KM)
    land_lines = [
        "## Land filter: islands and barriers",
        "",
        f"The land mask holds {int((mass_labels > 0).sum()):,} land cells in {len(mass_cells) - 1} connected land "
        f"masses (cells that touch, also at a corner). {int(big.sum())} of them have {W.BARRIER_MIN_CELLS} or more "
        f"cells and count as barriers: the continents and the large islands. The other "
        f"{int((~big[1:]).sum())} are islands of one or two cells, which are smaller than the cells that stand for "
        "them. A path may cross "
        f"{W.LAND_TOL_KM:g} km of land cells in all and {W.BARRIER_TOL_KM:g} km of barriers.",
        "",
        f"The {int(others.sum()):,} links that pass the speed and the direction filter, by their path:",
        "",
        "| Path | Links | Kept |",
        "|---|---|---|",
        f"| no land | {int((others & (land_km == 0)).sum()):,} | yes |",
        f"| land, within both limits | {int((others & pass_land & (land_km > 0)).sum()):,} | yes |",
        f"| of these: more than {W.BARRIER_TOL_KM:g} km of land, at most {W.BARRIER_TOL_KM:g} km of it over "
        f"barriers (paths past an island of one or two cells) | {int(island_only.sum()):,} | yes |",
        f"| more than {W.BARRIER_TOL_KM:g} km over barriers, up to {W.LAND_TOL_KM:g} km of land in all | "
        f"{int(strict_only.sum()):,} | no |",
        f"| more than {W.LAND_TOL_KM:g} km of land | {int((others & (land_km > W.LAND_TOL_KM)).sum()):,} | no |",
        "",
        f"The limit for barriers removes {int(strict_only.sum()):,} links that a single limit of "
        f"{W.LAND_TOL_KM:g} km would keep. By the barrier that their path crosses for the longest stretch:",
        "",
        "| Barrier | Cells | Links removed |",
        "|---|---|---|",
        *(f"| {names[k]} | {int(mass_cells[k])} | {int(per_mass[k]):,} |"
          for k in np.argsort(-per_mass, kind="stable") if k and big[k] and per_mass[k]),
        "",
        "- Barriers without such a link: "
        + (", ".join(names[k] for k in np.flatnonzero(big) if not per_mass[k]) or "none") + ".",
        "- Islands of one or two cells, by their first cell: "
        + ", ".join(names[k] for k in np.flatnonzero(~big[1:]) + 1) + ".",
        "",
    ]

    def edges_with_barriers_from(min_cells):
        """Edges when a land mass counts as a barrier from `min_cells` connected cells. Only paths with land change."""
        rows = np.flatnonzero(others & (land_km > 0) & (land_km <= W.LAND_TOL_KM))
        km = W.land_on_path(lat[src[rows]], lon[src[rows]], lat[tgt[rows]], lon[tgt[rows]], category, grid_lat,
                            grid_lon, barrier=W.barrier_cells(category, min_cells))[2]
        return int((others & (land_km == 0)).sum() + (km <= W.BARRIER_TOL_KM).sum())

    # ---- convention check -----------------------------------------------------------------------
    sl = ok_land & (n_matched > 0)
    conv_median = np.nanmedian(diff_from[sl])
    opposite = 180 - W.DIRECTION_TOL_DEG
    near_share = 100 * np.nanmean(diff_from[sl] <= W.DIRECTION_TOL_DEG)     # swell from the source
    far_share = 100 * np.nanmean(diff_from[sl] >= opposite)                 # swell from the opposite side

    # ---- speed of the edges against the swell of their events -----------------------------------
    band = latitude_band(lat)             # the bands of the link step: 0 north, 1 tropics, 2 south
    tropics_src, tropics_tgt = band[src] == 1, band[tgt] == 1
    day = lag >= W.STEPS_PER_DAY
    ratio_rows = (
        ("all edges", final),
        (f"travel time of {W.SHORT_LAG_STEPS * STEP_HOURS} h or less (`short_lag`)", final & short_lag),
        ("travel time of 1 day or more", final & day),
        ("travel time of 2 days or more", final & (lag >= 2 * W.STEPS_PER_DAY)),
        ("travel time of 4 days or more", final & (lag >= 4 * W.STEPS_PER_DAY)),
        ("1 day or more, mid-latitudes -> tropics", final & day & ~tropics_src & tropics_tgt),
        ("1 day or more, mid-latitudes -> mid-latitudes", final & day & ~tropics_src & ~tropics_tgt),
        ("1 day or more, tropics -> tropics", final & day & tropics_src & tropics_tgt),
    )

    def ratio_line(name, mask, ratio=None):
        r = (speed_ratio if ratio is None else ratio)[mask]
        r = r[np.isfinite(r)]
        if not r.size:
            return f"| {name} | 0 | | | |"
        q1, med, q3 = np.percentile(r, [25, 50, 75])
        return (f"| {name} | {r.size:,} | {med:.2f} | {q1:.2f} to {q3:.2f} | "
                f"{100 * np.mean(np.abs(r - 1) <= RATIO_TOL):.0f}% |")

    have_period = final & np.isfinite(peak_period)
    early_days = (lag / W.STEPS_PER_DAY - dist / W.group_speed_km_day(peak_period))[have_period & day]
    slow = lag >= 2 * W.STEPS_PER_DAY
    event_peak = float(events.peak_period.median())
    speed_lines = [
        "## Speed of the edges against the swell of their events",
        "",
        "The speed filter keeps a link when some swell between "
        f"{W.MIN_PERIOD_S:g} s and {W.MAX_PERIOD_S:g} s could have made the trip. That the edges lie inside this "
        "range is therefore true by construction and shows nothing. The test that is left is the period that was "
        "measured: each edge is compared with the group speed of the peak wave period `pp1d` at the target events "
        "that it counted (column `peak_period_s`). The ratio of the two speeds is the column `speed_ratio`; 1 means "
        "that the delay is the travel time of that swell.",
        "",
        f"- Peak period of the counted target events, per edge: median {np.nanmedian(peak_period[final]):.1f} s, "
        f"middle half {np.nanpercentile(peak_period[final], 25):.1f} to "
        f"{np.nanpercentile(peak_period[final], 75):.1f} s, largest {np.nanmax(peak_period[final]):.1f} s. Edges "
        f"whose peak period reaches {LONG_PERIOD_S:g} s: {int((peak_period[final] >= LONG_PERIOD_S).sum()):,}. "
        f"Edges without a value (all counted events in the year without `pp1d`): "
        f"{int((final & ~np.isfinite(peak_period)).sum()):,}.",
        f"- Group speed at the median peak period of all events ({event_peak:.1f} s): "
        f"{W.group_speed_km_day(event_peak):,.0f} km per day. Median speed of the edges with a travel time of 1 day "
        f"or more: {np.median(speed[final & day]):,.0f} km per day.",
        "",
        f"| Edges | With a peak period | Speed ratio, median | Middle half | Within {100 * RATIO_TOL:.0f}% of 1 |",
        "|---|---|---|---|---|",
        *(ratio_line(name, mask) for name, mask in ratio_rows),
        ratio_line("all edges, with the mean swell period `mpts` in place of the peak period", final,
                   ratio_mean_period),
        "",
        f"- Edges with a travel time of 1 day or more arrive {-np.median(early_days):.2f} days earlier in the median "
        "than swell of their peak period would (travel time minus distance over group speed).",
        "- The mean swell period is shorter than the peak period, so it gives a lower group speed and a ratio that "
        "is further from 1. It is not the period that sets the speed of the energy, and it is not used.",
        f"- The speed filter does not make this result: the median speed of the links with a travel time of 2 days "
        f"or more is {np.median(speed[slow]):,.0f} km per day before the filters, "
        f"{np.median(speed[slow & pass_speed]):,.0f} after the speed filter and "
        f"{np.median(speed[slow & final]):,.0f} in the network.",
        "- A ratio above 1 means that the events at the target follow those at the source sooner than swell of the "
        "measured period can travel. A storm that moves towards the target, or that covers source and target one "
        "after the other, shortens the delay in this way. Edges with a ratio far above 1 are therefore candidates "
        "for storm motion. The period check of the next section flags them.",
        "",
    ]

    # ---- period check: the edges that are faster than their swell -------------------------------
    def fail_line(name, mask):
        n, bad = int((final & mask).sum()), int((final & mask & ~pass_period).sum())
        return f"| {name} | {n:,} | {bad:,} | {100 * bad / max(n, 1):.0f}% |"

    delay_rows = (
        *((f"{k * STEP_HOURS} h", lag == k) for k in range(W.MIN_LAG_STEPS, W.STEPS_PER_DAY)),
        ("1 day to under 2 days", day & (lag < 2 * W.STEPS_PER_DAY)),
        ("2 days to under 4 days", (lag >= 2 * W.STEPS_PER_DAY) & (lag < 4 * W.STEPS_PER_DAY)),
        ("4 days or more", lag >= 4 * W.STEPS_PER_DAY),
    )
    band_rows = (
        ("mid-latitudes -> tropics", ~tropics_src & tropics_tgt),
        ("mid-latitudes -> mid-latitudes", ~tropics_src & ~tropics_tgt),
        ("tropics -> tropics", tropics_src & tropics_tgt),
        ("tropics -> mid-latitudes", tropics_src & ~tropics_tgt),
    )
    no_period = ~np.isfinite(peak_period)
    tol_h = W.TOLERANCE_STEPS * STEP_HOURS
    equal_period = W.MAX_PERIOD_S / (1 + W.PERIOD_MARGIN)       # here the limit equals that of the speed filter
    strict_out = np.bincount(src[strict], minlength=len(nodes))[tested]
    strict_in = np.bincount(tgt[strict], minlength=len(nodes))[tested]
    period_lines = [
        "## Period check: edges that are faster than their swell",
        "",
        f"A link fails the check when its distance is more than {1 + W.PERIOD_MARGIN:g} x the group speed of its peak "
        f"period x (travel time + {tol_h} h). The margin of {100 * W.PERIOD_MARGIN:.0f}% allows a link to be that "
        f"much faster than its swell, and the {tol_h} h are the tolerance on the travel time of the speed filter. "
        "Only links that are too fast fail. They are what a storm gives that moves from the source to the target.",
        "",
        "The check is not a filter. The edges that fail stay in the network with the flag `pass_period` set to "
        "False. `load_network(strict=True)` returns the strict network, the edges that pass.",
        "",
        f"- Share of the links that pass the check: {100 * pass_period.mean():.1f}% of the {n0:,} significant links "
        f"before any filter, {100 * pass_period[ok_speed].mean():.1f}% after the speed filter, "
        f"{100 * pass_period[final].mean():.1f}% of the edges of the network.",
        f"- Strict network: {int(strict.sum()):,} of the {int(final.sum()):,} edges. "
        f"{int((final & ~pass_period).sum()):,} edges fail the check ({100 * (final & ~pass_period).sum() / final.sum():.1f}%).",
        f"- Links without a peak period cannot be tested and pass: {int(no_period.sum()):,} of the significant links, "
        f"{int((final & no_period).sum()):,} of them edges of the network.",
        f"- The limit of the check equals the upper limit of the speed filter at a peak period of {equal_period:.1f} s "
        f"and is stricter below it. The longest peak period of a link is {np.nanmax(peak_period):.1f} s.",
        f"- Median speed ratio: {np.nanmedian(speed_ratio[final]):.2f} in the network, "
        f"{np.nanmedian(speed_ratio[strict]):.2f} in the strict network. The second number follows from the selection "
        "and is no further evidence.",
        f"- The strict network in numbers: travel time median {np.median(lag[strict]) / W.STEPS_PER_DAY:.2f} days, "
        f"distance median {np.median(dist[strict]):,.0f} km, outgoing edges per tested node median "
        f"{np.median(strict_out):.0f}, incoming {np.median(strict_in):.0f}.",
        "",
        "Edges of the network that fail the check:",
        "",
        "| Travel time | Edges | Fail | Share |",
        "|---|---|---|---|",
        *(fail_line(name, mask) for name, mask in delay_rows),
        "",
        f"| Latitude of source -> target (mid-latitudes: beyond {BAND_LIMIT_DEG:g} degrees) | Edges | Fail | Share |",
        "|---|---|---|---|",
        *(fail_line(name, mask) for name, mask in band_rows),
        "",
        "The strict network for other margins. The row in bold is the check as stored.",
        "",
        "| Margin | Edges of the strict network |",
        "|---|---|",
        *(f"| **{100 * m:.0f}%** | **{int((final & W.period_ok(dist, lag, peak_period, m)).sum()):,}** |"
          if m == W.PERIOD_MARGIN else
          f"| {100 * m:.0f}% | {int((final & W.period_ok(dist, lag, peak_period, m)).sum()):,} |" for m in PERIOD_MARGINS),
        f"| {100 * W.PERIOD_MARGIN:.0f}%, without the tolerance of {tol_h} h | "
        f"{int((final & W.period_ok(dist, lag, peak_period, tol=0)).sum()):,} |",
        "",
    ]

    # ---- summary --------------------------------------------------------------------------------
    out_deg = np.bincount(edges.source, minlength=len(nodes))[tested]
    in_deg = np.bincount(edges.target, minlength=len(nodes))[tested]
    def reciprocal_pairs(mask):
        code = src[mask].astype(np.int64) * len(nodes) + tgt[mask]
        back = tgt[mask].astype(np.int64) * len(nodes) + src[mask]
        return int(np.isin(code, back).sum()) // 2

    recip = reciprocal_pairs(final)
    # the nodes with the most edges, and the one with the most outgoing edges north of the equator
    north_side = lat[tested] > 0
    top_out, top_in = int(tested[np.argmax(out_deg)]), int(tested[np.argmax(in_deg)])
    top_out_north = int(tested[north_side][np.argmax(out_deg[north_side])])
    cross = band[edges.source] + band[edges.target] == 2      # north <-> south
    cross &= band[edges.source] != 1
    too_fast = edges.speed_km_day > W.SPEED_RANGE[1]
    first_step = edges.lag_steps == W.MIN_LAG_STEPS
    region_name = {k: REGIONS[k] for k in range(1, len(REGIONS))}
    lines = [
        "# Swell network",
        "",
        "## Filters",
        "",
        f"- Speed: distance over travel time between {W.SPEED_RANGE[0]:,.0f} and {W.SPEED_RANGE[1]:,.0f} km per day "
        f"(group speed of {W.MIN_PERIOD_S:g} s and {W.MAX_PERIOD_S:g} s swell), with {W.TOLERANCE_STEPS * STEP_HOURS} h of "
        "tolerance on the travel time.",
        f"- Land: at most {W.LAND_TOL_KM:g} km of the great-circle path over land cells, and at most "
        f"{W.BARRIER_TOL_KM:g} km over a land mass of {W.BARRIER_MIN_CELLS} or more connected cells. Path sampled "
        f"every {W.PATH_STEP_KM:g} km.",
        f"- Direction: circular mean of the swell direction at the matched target events within "
        f"{W.DIRECTION_TOL_DEG:g} degrees of the bearing from the target to the source.",
        "",
        "| Step | Links left | Removed | Share of the significant links left |",
        "|---|---|---|---|",
        f"| significant links (step 5) | {n0:,} | | 100% |",
    ]
    prev = n0
    for name, mask in (("speed", ok_speed), ("land", ok_land), ("direction", ok_dir)):
        k = int(mask.sum())
        lines.append(f"| {name} | {k:,} | {prev - k:,} | {100 * k / n0:.1f}% |")
        prev = k
    lines += [
        "",
        f"- Paths that leave the data box (not known there, not counted as land): {int(leaves.sum()):,} of the "
        f"significant links ({100 * leaves.mean():.2f}%) and {int(leaves[final].sum()):,} edges of the network "
        f"({100 * leaves[final].mean():.2f}%). They leave to the south {int(south.sum()):,}, to the north "
        f"{int(north.sum()):,}, to the east or west {int(sideways.sum()):,}. South of the box lie open water and, "
        "farther south, the sea ice and the coast of Antarctica, so these paths are not checked for land. The flag "
        "`leaves_box` marks them.",
        f"- Links that pass speed and land but have no matched event: {int((ok_land & (n_matched == 0)).sum()):,}.",
        "",
        *land_lines,
        "## Direction convention of ERA5",
        "",
        "Difference between the mean swell direction `mdts` at the target and the bearing from the target to the "
        f"source, for the {int(sl.sum()):,} links that pass speed and land, with `mdts` read as the direction the "
        "swell comes from:",
        "",
        f"- median {conv_median:.0f} degrees,",
        f"- within {W.DIRECTION_TOL_DEG:g} degrees: {near_share:.0f}% of the links, {opposite:g} degrees or more: "
        f"{far_share:.0f}%.",
        "",
        "If `mdts` were the direction the swell travels to, the differences would cluster near 180 degrees. "
        "Random directions would spread evenly, with a median of 90 degrees. "
        + ("The data therefore confirm \"coming from\", which the filter uses." if near_share > far_share else
           "WARNING: the data favour \"travelling to\". Check the filter."),
        "",
        *speed_lines,
        *period_lines,
        "## Sensitivity to the filter constants",
        "",
        "One constant is changed at a time. The row in bold is the network.",
        "",
        "| Change | Edges |",
        "|---|---|",
        f"| **speed {W.SPEED_RANGE[0]:,.0f} to {W.SPEED_RANGE[1]:,.0f} km/day, land {W.LAND_TOL_KM:g} km and "
        f"{W.BARRIER_TOL_KM:g} km over large land masses, direction {W.DIRECTION_TOL_DEG:g} degrees** | "
        f"**{int(final.sum()):,}** |",
    ]
    for name, rng in SPEED_VARIANTS.items():
        lines.append(f"| speed {name} | {int(keep(speed_range=rng)[2].sum()):,} |")
    for name, land_tol, barrier_tol in LAND_VARIANTS:
        lines.append(f"| land: {name.format(land=W.LAND_TOL_KM, barrier=W.BARRIER_TOL_KM)} | "
                     f"{int(keep(land_tol=land_tol, barrier_tol=barrier_tol)[2].sum()):,} |")
    for min_cells in BARRIER_SIZE_VARIANTS:
        lines.append(f"| land: large land masses from {min_cells} connected cells | "
                     f"{edges_with_barriers_from(min_cells):,} |")
    for tol in DIRECTION_VARIANTS:
        lines.append(f"| direction tolerance {fmt_tol(tol, 'degrees')} | {int(keep(dir_tol=tol)[2].sum()):,} |")
    lines += [
        f"| speed filter without the tolerance of {W.TOLERANCE_STEPS * STEP_HOURS} h on the travel time | "
        f"{int(keep(speed_tol=0)[2].sum()):,} |",
        f"| without the edges with a travel time of {W.SHORT_LAG_STEPS * STEP_HOURS} h or less | "
        f"{int((final & ~short_lag).sum()):,} |",
    ]
    lines += [
        "",
        "## Network",
        "",
        f"- Nodes: {len(nodes):,}, of which {len(tested):,} were tested for links.",
        f"- Edges: {len(edges):,} ({100 * len(edges) / (len(tested) * (len(tested) - 1)):.2f}% of the ordered pairs "
        "of tested nodes).",
        f"- Pairs with edges in both directions: {recip:,}.",
        f"- Outgoing edges per tested node: median {np.median(out_deg):.0f}, max {out_deg.max()}, "
        f"without any {int((out_deg == 0).sum())}.",
        f"- Incoming edges per tested node: median {np.median(in_deg):.0f}, max {in_deg.max()}, "
        f"without any {int((in_deg == 0).sum())}.",
        f"- Most outgoing edges: {out_deg.max():,} at {position(lat[top_out], lon[top_out])}. North of the equator: "
        f"{out_deg[north_side].max():,} at {position(lat[top_out_north], lon[top_out_north])}. Most incoming edges: "
        f"{in_deg.max():,} at {position(lat[top_in], lon[top_in])}.",
        f"- Travel time: median {edges.lag_h.median() / 24:.2f} days, middle half "
        f"{edges.lag_h.quantile(0.25) / 24:.2f} to {edges.lag_h.quantile(0.75) / 24:.2f} days, "
        f"longest {edges.lag_h.max() / 24:.2f} days. At {W.MIN_LAG_STEPS * STEP_HOURS} h: "
        f"{100 * np.mean(edges.lag_steps == W.MIN_LAG_STEPS):.1f}%.",
        f"- Distance: median {edges.distance_km.median():,.0f} km, 90th percentile "
        f"{edges.distance_km.quantile(0.9):,.0f} km.",
        f"- Speed of edges with a travel time of 1 day or more: median "
        f"{edges.speed_km_day[edges.lag_h >= 24].median():,.0f} km per day.",
        f"- Direction difference: median {edges.direction_diff_deg.median():.0f} degrees. "
        f"Matched events per edge: median {edges.matched_events.median():.0f}.",
        f"- Weight q: median {edges.q.median():.3f}. By distance: "
        + ", ".join(f"{lo:,} to {hi:,} km {edges.q[(edges.distance_km >= lo) & (edges.distance_km < hi)].median():.2f}"
                    for lo, hi in ((0, 1000), (1000, 3000), (3000, 6000), (6000, 20000))
                    if ((edges.distance_km >= lo) & (edges.distance_km < hi)).any())
        + ". q falls with distance, so measures built on q favour near neighbours.",
        f"- Edges whose distance over travel time exceeds the group speed of {W.MAX_PERIOD_S:g} s swell "
        f"({W.SPEED_RANGE[1]:,.0f} km/day): {100 * too_fast.mean():.1f}%. They pass only through the tolerance of one "
        "time step on short travel times.",
        f"- Short travel times (flag `short_lag`): {int(first_step.sum()):,} edges "
        f"({100 * first_step.mean():.1f}%) at {W.MIN_LAG_STEPS * STEP_HOURS} h and {int(edges.short_lag.sum()):,} "
        f"({100 * edges.short_lag.mean():.1f}%) at {W.SHORT_LAG_STEPS * STEP_HOURS} h or less. At "
        f"{W.MIN_LAG_STEPS * STEP_HOURS} h the tolerance is as long as the travel time, so the speed filter sets no "
        f"lower limit on the distance: these edges span {edges.distance_km[first_step].quantile(0.05):,.0f} to "
        f"{edges.distance_km[first_step].quantile(0.95):,.0f} km (5th to 95th percentile), a nominal speed of "
        f"{edges.speed_km_day[first_step].median():,.0f} km per day in the median. A storm that covers both nodes "
        "within a few hours gives the same pattern as swell that travels between them, so these edges are the "
        "least certain ones.",
        f"- Spread of the matched directions (1 - mean resultant length): median "
        f"{edges.direction_spread.median():.2f}, 90th percentile {edges.direction_spread.quantile(0.9):.2f}.",
        f"- Pairs with edges in both directions after each filter: significant {reciprocal_pairs(np.ones(n0, bool)):,}, "
        f"speed {reciprocal_pairs(ok_speed):,}, land {reciprocal_pairs(ok_land):,}, direction {recip:,}.",
        f"- Edges between the hemispheres (north of {BAND_LIMIT_DEG:g} N <-> south of {BAND_LIMIT_DEG:g} S): "
        f"{int(cross.sum()):,}.",
        "",
        "| Region of the source | Edges | Region of the target | Edges |",
        "|---|---|---|---|",
    ]
    region = nodes.region.to_numpy()
    for k, name in region_name.items():
        lines.append(f"| {name} | {int((region[edges.source] == k).sum()):,} | {name} | "
                     f"{int((region[edges.target] == k).sum()):,} |")
    lines += [
        "",
        "## Sources of the four coasts",
        "",
        "The coasts of `06_coast_sources.png`. The sources of a coast are the nodes with an edge to its node. The "
        "strict network holds the sources whose edge passes the period check.",
        "",
        "| Coast | Node | Position | Sources | In the strict network | Within 4 days | Longest travel time | "
        "Farthest source | South of the equator |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for name, la, lo in COASTS:
        k = int(tested[np.argmin(gc_km(lat[tested], lon[tested], la, lo))])
        mine = edges[edges.target == k]
        if mine.empty:
            lines.append(f"| {name} | {k} | {position(lat[k], lon[k])} | 0 | 0 | | | | |")
            continue
        far = mine.loc[mine.distance_km.idxmax()]
        lines.append(
            f"| {name} | {k} | {position(lat[k], lon[k])} | {len(mine):,} | {int(mine.pass_period.sum()):,} | "
            f"{int((mine.lag_h <= 96).sum()):,} | "
            f"{mine.lag_h.max() / 24:.2f} days | {far.distance_km:,.0f} km at "
            f"{position(lat[int(far.source)], lon[int(far.source)])} | {int((lat[mine.source.to_numpy()] < 0).sum())} |")
    text = "\n".join(lines) + "\n"
    (RESULTS / "06_network_summary.md").write_text(text)
    print(text)

    # ---- distance against delay, before and after ---------------------------------------------
    draw_filter_steps(lag_days, dist, final, event_peak)

    # ---- direction check ------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 4))
    bins = np.arange(0, 181, 5)
    ax.hist(diff_from[sl], bins=bins, histtype="step", lw=1.6, color="#1f77b4", label="links")
    ax.axhline(sl.sum() * 5 / 180, color="#7f7f7f", ls=":", lw=1.2, label="random directions (even spread)")
    ax.axvspan(0, W.DIRECTION_TOL_DEG, color="#2ca02c", alpha=0.12, label=f"kept (within {W.DIRECTION_TOL_DEG:g} degrees)")
    ax.set_xlabel("difference between swell direction at the target and bearing to the source (degrees)")
    ax.set_ylabel("links")
    ax.set_title("Direction check of the links that pass speed and land", loc="left")
    ax.legend(frameon=False, fontsize=8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULTS / "06_direction_check.png", dpi=150)
    plt.close(fig)

    # ---- edges per node -------------------------------------------------------------------------
    rows, cols = node_columns(masks)
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8))
    full_out = np.full(len(nodes), np.nan)
    full_in = np.full(len(nodes), np.nan)
    full_out[tested], full_in[tested] = out_deg, in_deg
    vmax = np.nanpercentile(np.concatenate([full_out, full_in]), 99)
    for ax, full, name in ((axes[0], full_out, "outgoing"), (axes[1], full_in, "incoming")):
        grid = np.full(masks.node.shape, np.nan)
        grid[rows, cols] = full
        ax.set_facecolor("#d9d9d9")
        mesh = ax.pcolormesh(masks.longitude, masks.latitude, grid, cmap="viridis", vmin=0, vmax=vmax,
                             shading="nearest")
        untested = np.full(masks.node.shape, np.nan)
        untested[rows, cols] = np.where(np.isnan(full), 1.0, np.nan)
        ax.pcolormesh(masks.longitude, masks.latitude, untested, cmap="Greys", vmin=0, vmax=2, shading="nearest")
        ax.set_aspect("equal")
        ax.set_xlabel("longitude (degrees east)")
        ax.set_title(f"{name} edges per node (dark grey: not tested)", loc="left")
    axes[0].set_ylabel("latitude (degrees north)")
    fig.colorbar(mesh, ax=axes, shrink=0.8, label="edges")
    fig.savefig(RESULTS / "06_edges_per_node.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---- sources of four coasts -----------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(14, 9.2))
    land = np.where(masks.node.values == 1, np.nan, 1.0)
    for ax, (name, la, lo) in zip(axes.flat, COASTS):
        k = int(tested[np.argmin(gc_km(lat[tested], lon[tested], la, lo))])
        mine = edges[edges.target == k]
        full = np.full(len(nodes), np.nan)
        full[mine.source.to_numpy()] = mine.lag_h.to_numpy() / 24
        grid = np.full(masks.node.shape, np.nan)
        grid[rows, cols] = full
        ax.pcolormesh(masks.longitude, masks.latitude, land, cmap="Greys", vmin=0, vmax=4, shading="nearest")
        mesh = ax.pcolormesh(masks.longitude, masks.latitude, grid, cmap="plasma", vmin=0, vmax=14,
                             shading="nearest")
        ax.scatter([lon[k]], [lat[k]], marker="*", s=260, c="#2ca02c", edgecolor="white", zorder=3)
        ax.set_aspect("equal")
        ax.set_title(f"{name}: node {k} ({lat[k]:.0f}, {lon[k]:.0f} E), {len(mine)} sources", loc="left")
    for ax in axes[1]:
        ax.set_xlabel("longitude (degrees east)")
    for ax in axes[:, 0]:
        ax.set_ylabel("latitude (degrees north)")
    fig.colorbar(mesh, ax=axes, shrink=0.7, label="travel time (days)")
    fig.savefig(RESULTS / "06_coast_sources.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    print(f"Written: {W.NETWORK_FILE}, results/06_network_summary.md, results/06_filter_steps.png, "
          "results/06_direction_check.png, results/06_edges_per_node.png, results/06_coast_sources.png")


if __name__ == "__main__":
    main()
