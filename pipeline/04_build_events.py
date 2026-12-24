#!/usr/bin/env python3
"""
Step 4: swell events at every node (Milestone 3).

Finds, for each of the 4,136 nodes, the times at which an unusually large,
long-period swell train passes: swell height above the node's own 95th
percentile for the calendar month and mean swell period of at least 10 s.
Exceedances with at most 24 hours below the limits between them form one
episode, and each episode gives one event at its peak. The rule is explained
in `src/events.py`. The step needs all yearly files from 2005 to 2025 and the
masks of step 2.

The summary also counts the events for other values of the three constants
(percentile, period, gap), so that the effect of these choices is visible.

Usage, from the repository root:
  python pipeline/04_build_events.py

The peak wave period `pp1d` at every event is stored with it. It takes no part
in the rule; step 6 needs it to compare the speed of the links with the speed
of the swell.

Writes:
  data/processed/events.nc           one row per event, the thresholds per month and node, the time axis
  results/04_event_summary.md        rule, counts per node, region, month and year, sensitivity table
  results/04_events_per_node.png     map of the number of events per node and year
  results/04_event_example.png       one node in January 2016: swell height, threshold, period, events
  results/04_events_per_month.png    share of events per calendar month, northern and southern nodes

Read the result with `src.events.load_events`, and turn it into the time x node
table for the link step (Milestone 4) with `src.events.event_matrix`.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import events as E  # noqa: E402
from src import figures as F  # noqa: E402
from src.era5 import PEAK_PERIOD_VAR, PROJECT_YEARS, RESULTS, missing_years  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.masks import MARGINAL_SEA, OPEN_PACIFIC, INDIAN_SECTOR, REGIONS, load_masks, node_table  # noqa: E402
from src.network import group_speed_km_day  # noqa: E402

# Values of the sensitivity table. The middle values are the ones used.
SENSITIVITY_PCT = (90.0, 95.0, 97.5)
SENSITIVITY_PERIOD = (8.0, 10.0, 12.0)

# The example of Fig. 04_event_example: the storm north of Hawaii in late January 2016,
# whose swell peaks at about 38 N, 190 E on 26 January (7.6 m).
EXAMPLE_POSITION = (38.0, 190.0)
EXAMPLE_WINDOW = ("2016-01-05", "2016-02-15")

# Node of the threshold comparison: north shore of Hawaii, where swell from the
# Southern Ocean arrives in the northern summer.
HAWAII = (22.0, 202.0)

# Fewer events than this per year leave little for the significance test of the link step.
FEW_EVENTS_PER_YEAR = 2


def per_year(counts, n_years):
    return counts / n_years


def stats_line(values):
    q1, med, q3 = np.percentile(values, [25, 50, 75])
    return f"median {med:.1f}, middle half {q1:.1f} to {q3:.1f}, min {values.min():.1f}, max {values.max():.1f}"


def sensitivity(times, series, n_years):
    """Events per node for each pair of percentile and period, and for the default without gap bridging."""
    months = pd.DatetimeIndex(times).month.values
    height, period = series["shts"], series["mpts"]
    rows = []
    for pct in SENSITIVITY_PCT:
        thresholds = E.monthly_thresholds(height, months, pct)
        for min_period in SENSITIVITY_PERIOD:
            exceed = E.exceedances(height, period, thresholds, months, min_period)
            gaps = (E.MAX_GAP_STEPS, 0) if (pct, min_period) == (E.EVENT_PCT, E.MIN_PERIOD) else (E.MAX_GAP_STEPS,)
            for gap in gaps:
                node, first, last, _ = E.find_episodes(exceed, height, gap)
                counts = np.bincount(node, minlength=height.shape[1])
                rows.append({
                    "pct": pct, "period": min_period, "gap_h": gap * E.STEP_HOURS,
                    "events": int(counts.sum()),
                    "median_per_year": float(np.median(counts) / n_years),
                    "no_events": int((counts == 0).sum()),
                    "few_events": int((counts < FEW_EVENTS_PER_YEAR * n_years).sum()),
                    "single_step": float(np.mean(last == first)) if len(first) else 0.0,
                })
    return pd.DataFrame(rows)


def threshold_variants(times, series, nodes, n_years):
    """
    Compare the threshold used with the two tested alternatives (see `src/events.py`).

    For each rule: number of events, share of the events of northern nodes in
    January and July, nodes with too few events, and the summer events of the
    node north of Hawaii with the share that comes from the south. The
    alternatives were tested because northern events cluster in winter.
    """
    months = pd.DatetimeIndex(times).month.values
    height, period, direction = series["shts"], series["mpts"], series["mdts"]
    north = nodes.latitude.to_numpy() > 0
    k = int(np.argmin(gc_km(nodes.latitude.to_numpy(), nodes.longitude.to_numpy(), *HAWAII)))
    rules = (
        ("used: 95th percentile of all heights", E.monthly_thresholds(height, months)),
        ("B: 95th percentile of the long-period heights", E.thresholds_long_period_only(height, period, months)),
        ("C: 5% of all time steps, chosen among long-period heights", E.thresholds_equal_share(height, period, months)),
    )
    rows = []
    for name, thresholds in rules:
        exceed = E.exceedances(height, period, thresholds, months)
        node, _, _, peak = E.find_episodes(exceed, height)
        month = months[peak]
        counts = np.bincount(node, minlength=height.shape[1])
        summer = (node == k) & np.isin(month, (6, 7, 8))
        d = direction[peak[summer], k]
        rows.append({
            "rule": name, "events": len(node),
            "north_jan": 100 * np.mean(month[north[node]] == 1), "north_jul": 100 * np.mean(month[north[node]] == 7),
            "weak": int((counts < FEW_EVENTS_PER_YEAR * n_years).sum()),
            "hawaii_summer": int(summer.sum()),
            "hawaii_south": 100 * np.mean((d > 90) & (d < 270)) if summer.any() else float("nan"),
        })
    # why no threshold can fix it: share of time steps with long-period swell per northern node
    scarce = {}
    for m in (1, 7):
        share = np.mean(period[months == m][:, north] >= E.MIN_PERIOD, axis=0)
        scarce[m] = (int((share < (100 - E.EVENT_PCT) / 100).sum()), float(np.median(share)))
    return pd.DataFrame(rows), k, scarce, int(north.sum())


def peak_period_lines(events):
    """
    Summary lines on the peak wave period at the events.

    The speed of a link is later compared with the group speed of this
    period, so the summary states which periods occur and how far above the
    mean swell period they lie.
    """
    have = events.peak_period.notna()
    if not have.any():
        return [f"- Peak wave period `{PEAK_PERIOD_VAR}` at the event peak: not in the files."]
    peak, mean = events.peak_period[have], events.period[have]
    p50, p95, p99 = np.percentile(peak, [50, 95, 99])
    return [
        f"- Peak wave period `{PEAK_PERIOD_VAR}` at the event peak ({100 * have.mean():.1f}% of the events; the "
        f"file for {PROJECT_YEARS[-1]} does not have it): median {p50:.1f} s, 95th percentile {p95:.1f} s, "
        f"99th percentile {p99:.1f} s. At 20 s or more: {100 * np.mean(peak >= 20):.2f}% of the events.",
        f"- The mean swell period of the same events has a median of {mean.median():.1f} s and a largest value of "
        f"{mean.max():.1f} s. The peak period is the longer one at {100 * np.mean(peak > mean):.1f}% of the events, "
        f"by {np.median(peak / mean - 1) * 100:.0f}% in the median.",
        f"- Group speed at the median peak period: {group_speed_km_day(p50):,.0f} km per day. At the median mean "
        f"period: {group_speed_km_day(mean.median()):,.0f} km per day. Swell energy travels at the first.",
    ]


def draw_event_example(t, h, p, thr, mine):
    """The event rule at one node: swell height with threshold and events, and the mean swell period."""
    with F.report_style():
        fig, (ax, axp) = plt.subplots(2, 1, figsize=(F.TEXT_WIDTH, 2.7), sharex=True,
                                      gridspec_kw={"height_ratios": [2, 1]})
        exceed = (h > thr) & (p >= E.MIN_PERIOD)
        ax.fill_between(t, 0, h, color=F.SKY, alpha=0.2, lw=0)
        ax.plot(t, h, color=F.BLUE, label="swell height")
        ax.bar(t[exceed], h[exceed], width=E.STEP_HOURS / 24, color=F.VERMILION, alpha=0.45, label="exceedance")
        ax.step(t, thr, where="mid", color=F.INK, ls=(0, (4, 3)), lw=0.9,
                label=f"threshold ({E.EVENT_PCT:g}th percentile of the month)")
        ax.scatter(mine.time, mine.height, color=F.VERMILION, edgecolor="white", linewidth=0.8, zorder=3, s=36,
                   label="event (peak of an episode)")
        ax.set_ylabel("swell height (m)")
        ax.set_ylim(0, 1.1 * np.nanmax(h))
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=4, columnspacing=1.6)
        axp.fill_between(t, E.MIN_PERIOD, p, where=p >= E.MIN_PERIOD, interpolate=True, color=F.GREEN, alpha=0.2, lw=0)
        axp.plot(t, p, color=F.GREEN, label="mean swell period")
        axp.axhline(E.MIN_PERIOD, color=F.INK, ls=(0, (4, 3)), lw=0.9, label=f"limit ({E.MIN_PERIOD:g} s)")
        axp.legend(loc="lower center", bbox_to_anchor=(0.5, 0.95), ncol=2, columnspacing=1.6)
        axp.set_ylabel("mean swell\nperiod (s)")
        axp.set_yticks([10, 15])
        axp.xaxis.set_major_locator(mdates.WeekdayLocator(byweekday=mdates.TU))
        axp.xaxis.set_major_formatter(lambda x, _: f"{mdates.num2date(x).day} {mdates.num2date(x):%b %Y}")
        ax.set_xlim(t[0] - pd.Timedelta(hours=12), t[-1] + pd.Timedelta(hours=12))
        for a in (ax, axp):
            a.grid(axis="y")
        fig.align_ylabels()
        F.save_report_figure(fig, "04_event_example")


def main():
    missing = missing_years()
    if missing:
        sys.exit(f"Missing ERA5 years: {missing}. Step 4 needs all years from "
                 f"{PROJECT_YEARS[0]} to {PROJECT_YEARS[-1]} in data/era5_pacific.")
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    nodes = node_table(masks)
    n_nodes, n_years = len(nodes), len(PROJECT_YEARS)

    print(f"Reading swell height, period, direction and peak period at {n_nodes} nodes, {n_years} years ...")
    times, series = E.load_node_series(masks, optional=(PEAK_PERIOD_VAR,))
    E.check_time_steps(times)
    print("Finding events ...")
    events, thresholds = E.build_events(times, series)
    E.write_events(events, thresholds, times)
    counts = np.bincount(events.node_id, minlength=n_nodes)
    rate = per_year(counts, n_years)

    print("Counting events for other values of the constants ...")
    table = sensitivity(times, series, n_years)
    print("Comparing the threshold with the two tested alternatives ...")
    variants, hawaii, scarce, n_north = threshold_variants(times, series, nodes, n_years)

    # ---- summary -------------------------------------------------------------------------------
    few = counts < FEW_EVENTS_PER_YEAR * n_years
    region = nodes.region.to_numpy()
    single = float(np.mean(events.n_exceeding == 1))
    lines = [
        "# Swell events",
        "",
        f"Years: {PROJECT_YEARS[0]} to {PROJECT_YEARS[-1]}, {len(times)} time steps of {E.STEP_HOURS} h, {n_nodes} nodes.",
        "",
        "## Rule",
        "",
        f"- Threshold: {E.EVENT_PCT:g}th percentile of the swell height `shts`, per node and calendar month, over all years.",
        f"- Exceedance: swell height above the threshold of its month and mean swell period `mpts` of at least {E.MIN_PERIOD:g} s.",
        f"- Episode: exceedances with at most {E.MAX_GAP_STEPS} time steps ({E.MAX_GAP_STEPS * E.STEP_HOURS} h) "
        "without exceedance between them.",
        "- Event: the time step with the largest swell height in each episode.",
        "",
        "## Counts",
        "",
        f"- Events: {len(events):,}.",
        f"- Events per node and year: {stats_line(rate)}.",
        f"- Nodes without any event: {int((counts == 0).sum())}.",
        f"- Nodes with fewer than {FEW_EVENTS_PER_YEAR} events per year: {int(few.sum())}.",
        f"- Episode length: median {np.median(events.duration_h):.0f} h, "
        f"90th percentile {np.percentile(events.duration_h, 90):.0f} h, longest {events.duration_h.max():.0f} h.",
        f"- Episodes of a single exceeding time step: {100 * single:.0f}%.",
        f"- At the event peak: swell height median {events.height.median():.2f} m, "
        f"mean swell period median {events.period.median():.1f} s.",
        *peak_period_lines(events),
        "",
        "| Region | Nodes | Events per node and year (median) | Without events | Fewer than "
        f"{FEW_EVENTS_PER_YEAR} per year |",
        "|---|---|---|---|---|",
    ]
    for reg in (OPEN_PACIFIC, MARGINAL_SEA, INDIAN_SECTOR):
        sel = region == reg
        lines.append(f"| {REGIONS[reg]} | {int(sel.sum())} | {np.median(rate[sel]):.1f} | "
                     f"{int((counts[sel] == 0).sum())} | {int(few[sel].sum())} |")
    lat = nodes.latitude.to_numpy()
    lines += ["", "| Latitude band | Nodes | Events per node and year (median) | Fewer than "
              f"{FEW_EVENTS_PER_YEAR} per year |", "|---|---|---|---|"]
    for lo, hi, name in ((20, 61, "20 N to 60 N"), (-20, 20, "20 S to 20 N"), (-61, -20, "60 S to 20 S")):
        sel = (lat >= lo) & (lat < hi)
        lines.append(f"| {name} | {int(sel.sum())} | {np.median(rate[sel]):.1f} | {int(few[sel].sum())} |")

    event_month = pd.DatetimeIndex(events.time).month
    north = lat[events.node_id.to_numpy()] > 0
    lines += ["", "## Events per calendar month", "",
              "Share of the events of each hemisphere. Northern nodes lie north of the equator, southern nodes on "
              "it or south of it. (The latitude bands of the link step are a different division, at 20 N and 20 S.) "
              "An even spread would be 8.3% per month.", "",
              "| Month | Northern nodes | Southern nodes |", "|---|---|---|"]
    for m in range(1, 13):
        n_share = 100 * np.mean(event_month[north] == m)
        s_share = 100 * np.mean(event_month[~north] == m)
        lines.append(f"| {m} | {n_share:.1f}% | {s_share:.1f}% |")

    event_year = pd.DatetimeIndex(events.time).year
    lines += ["", "## Events per year", "", "| Year | Events |", "|---|---|"]
    lines += [f"| {y} | {int((event_year == y).sum()):,} |" for y in PROJECT_YEARS]

    lines += ["", "## Sensitivity to the constants", "",
              f"The row in bold is the rule used. Fewer than {FEW_EVENTS_PER_YEAR} per year means fewer than "
              f"{FEW_EVENTS_PER_YEAR * n_years} events in {n_years} years. Single step is the share of episodes "
              "that last one time step.", "",
              "| Percentile | Period (s) | Gap bridged (h) | Events | Per node and year (median) | "
              f"Nodes without events | Nodes with fewer than {FEW_EVENTS_PER_YEAR} per year | Single step |",
              "|---|---|---|---|---|---|---|---|"]
    for r in table.itertuples():
        used = (r.pct, r.period, r.gap_h) == (E.EVENT_PCT, E.MIN_PERIOD, E.MAX_GAP_STEPS * E.STEP_HOURS)
        cells = [f"{r.pct:g}", f"{r.period:g}", f"{r.gap_h}", f"{r.events:,}", f"{r.median_per_year:.1f}",
                 f"{r.no_events}", f"{r.few_events}", f"{100 * r.single_step:.0f}%"]
        if used:
            cells = [f"**{c}**" for c in cells]
        lines.append("| " + " | ".join(cells) + " |")
    lines += ["", "## Alternative thresholds", "",
              "Northern events cluster in winter, because in the northern summer the largest swell at a node often "
              f"has a period below {E.MIN_PERIOD:g} s. Two other thresholds were tested to see whether they remove "
              "this clustering. They are not used. An even spread would be 8.3% per month. "
              f"The Hawaii node is node {hawaii}; south means a swell direction between 90 and 270 degrees.", "",
              "| Rule | Events | Northern events in January | Northern events in July | "
              f"Nodes with fewer than {FEW_EVENTS_PER_YEAR} per year | Hawaii events June to August | "
              "of these from the south |",
              "|---|---|---|---|---|---|---|"]
    for r in variants.itertuples():
        lines.append(f"| {r.rule} | {r.events:,} | {r.north_jan:.1f}% | {r.north_jul:.1f}% | {r.weak} | "
                     f"{r.hawaii_summer} | {r.hawaii_south:.0f}% |")
    lines += ["", "Neither alternative removes the clustering. In July, "
              f"{scarce[7][0]} of the {n_north} northern nodes have long-period swell (at least {E.MIN_PERIOD:g} s) "
              f"at fewer than {100 - E.EVENT_PCT:g}% of the time steps, against {scarce[1][0]} in January. "
              f"The median share is {100 * scarce[7][1]:.0f}% in July and {100 * scarce[1][1]:.0f}% in January. "
              "So no threshold can give July as many events as January while the period limit holds."]
    text = "\n".join(lines) + "\n"
    (RESULTS / "04_event_summary.md").write_text(text)
    print(text)

    # ---- map of events per node and year --------------------------------------------------------
    rows, cols = E.node_columns(masks)
    grid = np.full(masks.node.shape, np.nan)
    grid[rows, cols] = rate
    fig, ax = plt.subplots(figsize=(10, 6.6))
    mesh = ax.pcolormesh(masks.longitude, masks.latitude, grid, cmap="viridis",
                         vmin=0, vmax=np.ceil(np.percentile(rate, 99)), shading="nearest")
    ax.contour(masks.longitude, masks.latitude, np.where(np.isfinite(grid), grid, np.inf),
               levels=[FEW_EVENTS_PER_YEAR], colors="#d62728", linewidths=1.2)
    ax.set_aspect("equal")
    ax.set_xlabel("longitude (degrees east)")
    ax.set_ylabel("latitude (degrees north)")
    ax.set_title(f"Swell events per node and year, {PROJECT_YEARS[0]} to {PROJECT_YEARS[-1]} "
                 f"(red line: {FEW_EVENTS_PER_YEAR} per year)", loc="left")
    fig.colorbar(mesh, ax=ax, shrink=0.75, label="events per year")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULTS / "04_events_per_node.png", dpi=150)
    plt.close(fig)

    # ---- example node ---------------------------------------------------------------------------
    dist = gc_km(nodes.latitude.to_numpy(), nodes.longitude.to_numpy(), *EXAMPLE_POSITION)
    k = int(np.argmin(dist))
    t_index = pd.DatetimeIndex(times)
    window = (t_index >= EXAMPLE_WINDOW[0]) & (t_index < EXAMPLE_WINDOW[1])
    t = t_index[window]
    h = series["shts"][window, k]
    p = series["mpts"][window, k]
    thr = thresholds[t.month - 1, k]
    mine = events[(events.node_id == k) & window[events.step.to_numpy()]]
    draw_event_example(t, h, p, thr, mine)

    # ---- events per calendar month --------------------------------------------------------------
    month_names = ["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"]
    x = np.arange(12)
    fig, ax = plt.subplots(figsize=(8, 3.6))
    for offset, sel, name, colour in ((-0.2, north, "northern nodes", "#1f77b4"),
                                      (0.2, ~north, "southern nodes", "#ff7f0e")):
        share = [100 * np.mean(event_month[sel] == m) for m in range(1, 13)]
        ax.bar(x + offset, share, width=0.4, color=colour, label=name)
    ax.axhline(100 / 12, color="black", ls="--", lw=1, label="even spread")
    ax.set_xticks(x, month_names)
    ax.set_ylabel("share of events (%)")
    ax.set_title("Events per calendar month", loc="left")
    ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper center")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULTS / "04_events_per_month.png", dpi=150)
    plt.close(fig)

    print(f"Written: {E.EVENT_FILE}, results/04_event_summary.md, results/04_events_per_node.png, "
          "results/04_event_example.png, results/04_events_per_month.png")


if __name__ == "__main__":
    main()
