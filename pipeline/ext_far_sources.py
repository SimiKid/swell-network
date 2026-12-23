#!/usr/bin/env python3
"""
Extension (optional, not a milestone): far sources of five coasts, from arrival events on the wave period.

Status: an extension of the network that the report uses, agreed by the group
on 23 December 2026. It changes nothing in the events, the links or the
network of steps 4 to 6.

The network of step 6 has no Southern Ocean sources for Hawaii and
California, because swell from a far storm is too low at the target to give
an event there. This step looks for the same swell by its period: the longest
waves of a far storm arrive first, as a jump of the peak wave period. It
defines arrival events on the peak period at five coastal nodes, and tests
every node as a source of these arrivals with the link measure, the
whole-year shifts and the 99.9th percentile of step 5. The speed and land
filters of step 6 are applied. The direction is checked afterwards, by
`pipeline/ext_far_direction.py`, because it needs the swell partitions. The
method is explained in `src/arrivals.py`.

Usage, from the repository root, after steps 2 and 4:
  python pipeline/ext_far_sources.py

If `network.nc` of step 6 exists, the summary and the figure compare the
sources found here with the sources of the same coasts in the network.

Runs for about 1 minute.

Writes:
  data/processed/far_sources.csv     one row per significant pair source -> coast, with the filter values
  results/ext_far_sources.md         rule, arrivals, sources per coast, chance rate, speed check
  results/ext_far_sources.png        sources of each coast in the network (left) and from the arrivals (right)
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import arrivals as A  # noqa: E402
from src import figures as F  # noqa: E402
from src import links as L  # noqa: E402
from src import network as W  # noqa: E402
from src.era5 import PEAK_PERIOD_VAR, PROCESSED, RESULTS  # noqa: E402
from src.events import MAX_GAP_STEPS, STEP_HOURS, event_matrix, load_events  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.masks import load_masks, node_table  # noqa: E402

# Coasts (target positions; the nearest tested node is used). The four coasts of step 6, and the
# south side of Hawaii: the node north of the islands lies in their shadow for swell from the south.
TARGETS = (("Hawaii, north side", 22.0, 202.0), ("Hawaii, south side", 18.0, 202.0),
           ("California", 36.0, 236.0), ("central Chile", -34.0, 286.0), ("eastern Australia", -34.0, 152.0))
FAR_KM = 5000.0         # a source counts as far from this distance on
DAY_STEPS = (0, 1, 2, 3, 4, 6, 8, 10)     # borders of the colours of the maps; 99% of the travel times lie below 10
SUMMER = (5, 6, 7, 8, 9)    # months of the southern winter, when the Southern Ocean sends the most swell north

FAR_SOURCES_FILE = PROCESSED / "far_sources.csv"


def draw_sources(masks, panels, file_name, window=None):
    """Travel times of the sources of every target: by swell height above, by wave period below."""
    with F.report_style():
        fig, axes = plt.subplots(2, len(panels), figsize=(max(F.TEXT_WIDTH * len(panels) / 4, 2.4), 3.3),
                                 squeeze=False)
        for column, (name, by_height, by_period, coast_lon, coast_lat) in zip(axes.T, panels):
            for ax, values in zip(column, (by_height, by_period)):
                mesh = F.report_map(ax, masks, values, f"{int(np.isfinite(values).sum())} sources", window=window,
                                    lon_step=60, scale=F.TIME, levels=DAY_STEPS, extend="max")
                F.parallel(ax)
                F.distance_circle(ax, coast_lon, coast_lat, FAR_KM)
                F.mark_coast(ax, coast_lon, coast_lat, size=4.5)
            column[0].set_title(f"{name}\n{column[0].get_title(loc='left')}")
            column[0].tick_params(labelbottom=False)
        for ax in axes[:, 1:].ravel():
            ax.tick_params(labelleft=False)
        axes[0, 0].set_ylabel("by swell height")
        axes[1, 0].set_ylabel("by wave period")
        F.colour_bar(fig, mesh, axes, "travel time (days)", location="bottom", shrink=0.45)
        F.save_report_figure(fig, file_name)


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    nodes = node_table(masks)
    events, _, times = load_events()
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    n_all = np.bincount(events.node_id, minlength=len(nodes))
    tested = np.flatnonzero(n_all >= L.MIN_EVENTS)
    months = pd.DatetimeIndex(times).month.to_numpy()
    target = np.array([int(tested[np.argmin(gc_km(lat[tested], lon[tested], la, lo))]) for _, la, lo in TARGETS])
    names = [name for name, _, _ in TARGETS]
    n_targets = len(TARGETS)

    # ---- arrival events at the targets ----------------------------------------------------------
    period_times, period = A.period_at(masks, target)
    if not np.array_equal(period_times, times):
        sys.exit("The ERA5 files and events.nc have different time axes. Run pipeline/04_build_events.py again.")
    arrivals, arrival_thr = A.arrival_events(period, months)
    n_arrivals = arrivals.sum(0)
    years_with_period = np.unique(pd.DatetimeIndex(times[np.isfinite(period).any(1)]).year)

    # ---- link measure of every source with every target, and its chance values -------------------
    E = event_matrix(events, len(times), len(nodes))[:, tested].astype(np.float32)
    q, lag = A.scan(E, arrivals)
    groups = A.source_groups(n_all[tested], lat[tested], n_targets)
    groups[tested[:, None] == target[None, :]] = -1                  # a node is not its own source
    tail = L.ChanceTail(groups, n_scans=len(L.SHIFT_YEARS))
    for years in L.SHIFT_YEARS:
        tail.add(A.scan(E, L.shift_years(arrivals, years))[0])
    thresholds = tail.thresholds()
    significant = L.significance(q, groups, thresholds)
    # held-out test as in step 5: every shift against the thresholds of the other shifts
    above, _ = tail.count_above(tail.leave_one_out())
    per_target = 3 * A.SOURCE_GROUPS
    chance = above.reshape(len(L.SHIFT_YEARS), n_targets, per_target).sum(2)     # shifts x targets
    pairs = (groups >= 0).sum(0)

    # ---- filters of step 6: speed and land -------------------------------------------------------
    src_lat = np.repeat(lat[tested], n_targets)
    src_lon = np.repeat(lon[tested], n_targets)
    tgt_lat, tgt_lon = np.tile(lat[target], len(tested)), np.tile(lon[target], len(tested))
    shape = q.shape
    dist = gc_km(src_lat, src_lon, tgt_lat, tgt_lon).reshape(shape)
    category = masks.category.values
    land_km, leaves, barrier_km = (a.reshape(shape) for a in W.land_on_path(
        src_lat, src_lon, tgt_lat, tgt_lon, category, masks.latitude.values, masks.longitude.values,
        barrier=W.barrier_cells(category)))
    pass_speed = W.speed_ok(dist, lag)
    pass_land = W.land_ok(land_km, barrier_km)
    kept = significant & pass_speed & pass_land
    with np.errstate(divide="ignore", invalid="ignore"):
        speed = dist / (lag / L.STEPS_PER_DAY)

    s, t = np.nonzero(significant)
    table = pd.DataFrame({
        "target": np.asarray(names)[t], "target_node": target[t], "source": tested[s],
        "latitude": lat[tested[s]], "longitude": lon[tested[s]], "q": q[s, t], "lag_h": lag[s, t] * STEP_HOURS,
        "distance_km": dist[s, t], "speed_km_day": speed[s, t], "land_km": land_km[s, t],
        "barrier_km": barrier_km[s, t], "leaves_box": leaves[s, t],
        "pass_speed": pass_speed[s, t], "pass_land": pass_land[s, t],
    }).sort_values(["target_node", "source"], kind="stable")
    PROCESSED.mkdir(parents=True, exist_ok=True)
    table.to_csv(FAR_SOURCES_FILE, index=False, float_format="%.4f", lineterminator="\n")

    # ---- the same coasts in the network of step 6 -------------------------------------------------
    network = None
    if W.NETWORK_FILE.exists():
        edges, _ = W.load_network()
        network = [edges[edges.target == k] for k in target]

    def other_side(k, source_lat):
        """True for sources on the other side of the equator than target node k."""
        return np.sign(source_lat) == -np.sign(lat[k])

    # ---- summary --------------------------------------------------------------------------------
    arrival_month = [months[arrivals[:, k]] for k in range(n_targets)]
    arrival_period = [period[arrivals[:, k], k] for k in range(n_targets)]
    lines = [
        "# Extension: far sources from arrival events on the wave period",
        "",
        "Status: an extension, not part of the swell network. It changes nothing in the events, links or network of "
        "steps 4 to 6. The group agreed on 23 December 2026 to keep it in the report.",
        "",
        "## Rule",
        "",
        f"- Arrival event at a target: peak wave period `{PEAK_PERIOD_VAR}` above the {A.ARRIVAL_PCT:g}th percentile "
        "of the node for the calendar month. Exceedances with at most "
        f"{MAX_GAP_STEPS * STEP_HOURS} h below the threshold between them form one episode, with one arrival at "
        "its longest period.",
        f"- Sources: the swell events of step 4 at the {len(tested):,} tested nodes.",
        f"- Link measure and delays as in step 5 ({L.MIN_LAG_STEPS * STEP_HOURS} h to {L.MAX_LAG_DAYS} days). Chance "
        f"values from the arrivals shifted by {L.SHIFT_YEARS[0]} to {L.SHIFT_YEARS[-1]} whole years. Threshold: "
        f"{L.SIG_PCT:g}th percentile, per target in {per_target} groups of sources (3 latitude bands x "
        f"{A.SOURCE_GROUPS} groups by event number).",
        "- Filters of step 6: speed and land. No direction filter: the mean swell direction of ERA5 mixes all swell "
        "at a node, and a far swell of low height does not turn it. The direction is checked with the single swells of "
        "ERA5 in `ext_far_direction.md`.",
        f"- Years with a peak period: {years_with_period.min()} to {years_with_period.max()}. A year without it has "
        "no arrivals.",
        "",
        "## Arrival events",
        "",
        "| Target | Node | Position | Arrivals | In May to September | Period at the arrivals (median) | "
        "Threshold (lowest and highest month) |",
        "|---|---|---|---|---|---|---|",
    ]
    for k, name in enumerate(names):
        lines.append(
            f"| {name} | {target[k]} | {abs(lat[target[k]]):g} {'N' if lat[target[k]] >= 0 else 'S'}, "
            f"{lon[target[k]]:g} E | {int(n_arrivals[k])} | "
            f"{100 * np.isin(arrival_month[k], SUMMER).mean():.0f}% | {np.median(arrival_period[k]):.1f} s | "
            f"{np.nanmin(arrival_thr[:, k]):.1f} to {np.nanmax(arrival_thr[:, k]):.1f} s |")
    lines += [
        "",
        "## Sources per target",
        "",
        f"Far means {FAR_KM:,.0f} km or more. The other hemisphere is the other side of the equator.",
        "",
        "| Target | Significant | After speed | After land | Far | Other hemisphere | Farthest | "
        "Longest travel time |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for k, name in enumerate(names):
        m = kept[:, k]
        far = m & (dist[:, k] >= FAR_KM)
        lines.append(
            f"| {name} | {int(significant[:, k].sum()):,} | {int((significant & pass_speed)[:, k].sum()):,} | "
            f"{int(m.sum()):,} | {int(far.sum()):,} | {int((m & other_side(target[k], lat[tested])).sum()):,} | "
            + (f"{dist[m, k].max():,.0f} km | {lag[m, k].max() / L.STEPS_PER_DAY:.2f} days |" if m.any() else "| |"))
    if network is not None:
        lines += [
            "",
            "The same nodes in the swell network of step 6 (events on the swell height at the target, all three "
            "filters):",
            "",
            "| Target | Sources | Far | Other hemisphere | Farthest | Longest travel time |",
            "|---|---|---|---|---|---|",
        ]
        for k, name in enumerate(names):
            mine = network[k]
            lines.append(
                f"| {name} | {len(mine):,} | {int((mine.distance_km >= FAR_KM).sum()):,} | "
                f"{int(other_side(target[k], lat[mine.source.to_numpy()]).sum()):,} | "
                + (f"{mine.distance_km.max():,.0f} km | {mine.lag_h.max() / 24:.2f} days |" if len(mine) else "| |"))
    else:
        lines += ["", "- Step 6 has not run, so the sources of the same nodes in the swell network are not shown."]
    lines += [
        "",
        "## Chance",
        "",
        f"Held-out test as in step 5: every shift is tested against the thresholds found from the other "
        f"{len(L.SHIFT_YEARS) - 1}. The table counts the sources that a shift gives by chance, before the filters.",
        "",
        "| Target | Pairs tested | Chance sources per shift (mean) | Lowest shift | Highest shift | "
        "Significant sources |",
        "|---|---|---|---|---|---|",
    ]
    for k, name in enumerate(names):
        lines.append(f"| {name} | {int(pairs[k]):,} | {chance[:, k].mean():.1f} | {int(chance[:, k].min())} | "
                     f"{int(chance[:, k].max())} | {int(significant[:, k].sum()):,} |")
    lines += [
        "",
        "## Speed of the far sources",
        "",
        f"Sources at {FAR_KM:,.0f} km or more that pass both filters. The group speed is that of the median peak "
        "period at the arrivals of the target. The last column is the correlation between travel time and distance "
        "over these sources: for travelling swell the travel time grows with the distance.",
        "",
        "| Target | Far sources | Travel time (median) | Speed (median) | Group speed at the arrivals | Ratio | "
        "Correlation |",
        "|---|---|---|---|---|---|---|",
    ]
    for k, name in enumerate(names):
        far = kept[:, k] & (dist[:, k] >= FAR_KM)
        group_speed = float(W.group_speed_km_day(np.median(arrival_period[k])))
        if far.sum() < 3:
            lines.append(f"| {name} | {int(far.sum())} | | | {group_speed:,.0f} km/day | | |")
            continue
        v = np.median(speed[far, k])
        lines.append(
            f"| {name} | {int(far.sum()):,} | {np.median(lag[far, k]) / L.STEPS_PER_DAY:.2f} days | {v:,.0f} km/day | "
            f"{group_speed:,.0f} km/day | {v / group_speed:.2f} | {np.corrcoef(lag[far, k], dist[far, k])[0, 1]:.2f} |")
    lines += [
        "",
        "## Limits",
        "",
        "- No direction filter. A source here is a node whose swell events are followed by long-period arrivals at "
        "the coast more often than chance allows, at a delay and along a path that swell can take. It is a "
        "candidate, not an edge of the network.",
        "- The delay runs from the largest swell height at the source to the longest period at the target. The "
        "longest waves of a storm travel fastest and arrive first, so this delay is shorter than the travel time of "
        "the swell that carries most of the energy. A ratio above 1 in the speed table is expected for this reason "
        "alone.",
        f"- `{PEAK_PERIOD_VAR}` is the peak period of the total sea state. At its {A.ARRIVAL_PCT:g}th percentile it "
        "is long-period swell, but the rule does not separate swell trains that arrive at the same time.",
        "- A storm that sends swell to the coast also raises events at the nodes around it and along the path, so "
        "the sources of one arrival are many neighbouring nodes. They are upstream cells, as in the network.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "ext_far_sources.md").write_text(text)
    print(text)

    # ---- figure: sources of each coast in the network and from the arrival events -----------------
    panels = []
    for k, name in enumerate(names):
        by_height, by_period = np.full(len(nodes), np.nan), np.full(len(nodes), np.nan)
        if network is not None:
            by_height[network[k].source.to_numpy()] = network[k].lag_h.to_numpy() / 24
        by_period[tested[kept[:, k]]] = lag[kept[:, k], k] / L.STEPS_PER_DAY
        panels.append((name, by_height, by_period, lon[target[k]], lat[target[k]]))
    # eastern Australia has few sources, and the report shows it in the table only
    draw_sources(masks, [panel for panel in panels if panel[0] != "eastern Australia"], "ext_far_sources",
                 window=(129, 291, -61, 61))
    draw_sources(masks, [panel for panel in panels if panel[0] == "eastern Australia"], "ext_far_sources_australia")
    print(f"Written: {FAR_SOURCES_FILE}, results/ext_far_sources.md, results/ext_far_sources.png")


if __name__ == "__main__":
    main()
