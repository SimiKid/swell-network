#!/usr/bin/env python3
"""
Extension (optional, not a milestone): the direction filter for the far-source candidates.

Status: an extension that the report uses, like `pipeline/ext_far_sources.py`,
whose candidates it reads. Agreed by the group on 23 December 2026. It changes nothing in the events, the links or the network.

A candidate source is a node whose swell events are followed by long-period
arrivals at a coast. This step checks whether the swell of these arrivals
comes from the direction of the source, within 45 degrees as in the network.
It uses the three single swells that ERA5 gives per cell, because the mean
direction of all swell does not show a low swell from far away. Two rules are
compared, and both are explained in `src/partitions.py`:

- any swell: one of the three swells comes from the side of the source. This
  is the rule that was agreed on first. It keeps almost every candidate, but
  it would do so without an arrival as well, so it is no test;
- the swell of the arrival: the swell whose mean period is closest to the
  peak wave period comes from the side of the source. This is the filter.

For both rules the step reports how often they hold at the arrivals and how
often at any time in the same calendar months. It repeats the count with
other constants, and it checks whether the seasonal shares of
`pipeline/ext_far_slices.py` hold with the candidates that remain.

Usage, from the repository root, after the far-source extension and the
download of the swell partitions:
  python pipeline/01b_download_partitions.py
  python pipeline/ext_far_sources.py
  python pipeline/ext_far_direction.py

Runs for about 30 seconds and needs about 2 GB of memory. No random numbers.

Writes:
  data/processed/far_direction.csv   one row per candidate: shares and flags of both rules
  results/ext_far_direction.md       candidates that remain, comparison with ordinary times, other constants
  results/ext_far_direction.png      share of the arrivals from the side of the source, Hawaii (south side) and California
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import arrivals as A  # noqa: E402
from src import partitions as P  # noqa: E402
from src import slices as T  # noqa: E402
from src.era5 import PROCESSED, PROJECT_YEARS, RESULTS  # noqa: E402
from src.events import event_matrix, load_events  # noqa: E402
from src.maps import node_grid  # noqa: E402
from src.masks import load_masks, node_table  # noqa: E402
from src.network import DIRECTION_TOL_DEG, bearing_deg  # noqa: E402

FAR_SOURCES_FILE = PROCESSED / "far_sources.csv"
OUT_FILE = PROCESSED / "far_direction.csv"
FAR_KM = 5000.0                                 # as in the far-source extension
SHOWN = ("Hawaii, south side", "California")    # the targets with many candidates across the equator
# other constants, one changed at a time: tolerance (degrees), share of the arrivals, lowest swell (m)
VARIANTS = ((DIRECTION_TOL_DEG, P.MIN_SHARE, P.MIN_SWELL_M), (30.0, P.MIN_SHARE, P.MIN_SWELL_M),
            (60.0, P.MIN_SHARE, P.MIN_SWELL_M), (DIRECTION_TOL_DEG, 2 / 3, P.MIN_SWELL_M),
            (DIRECTION_TOL_DEG, P.MIN_SHARE, 0.25), (DIRECTION_TOL_DEG, P.MIN_SHARE, 0.5))


def seasonal_shares(source_events, steps, hit, quarter, n_quarters, halves, groups):
    """
    Share of the supply from across the equator per half year, for several sets of candidates.

    Counts the link measure again per half year, as `pipeline/ext_far_slices.py`.
    `halves` are the quarters of the two half years and `groups` pairs of
    masks over the sources: the set, and its part across the equator.
    Returns one pair of shares per set.
    """
    counts = T.count_per_quarter(hit, quarter[steps], n_quarters)
    step_of, source_of = np.nonzero(source_events)
    n_source = np.zeros((source_events.shape[1], n_quarters), np.float32)
    np.add.at(n_source, (source_of, quarter[step_of]), 1)
    n_target = np.bincount(quarter[steps], minlength=n_quarters).astype(np.float32)[None, :]
    weights = []
    for half in halves:
        matched, sent, received = (T.group(x, half) for x in (counts, n_source, n_target))
        weights.append(T.slice_weight(matched, sent, received[0], np.ones((len(half), 1)))[:, 0])
    return [tuple(float(w[far].sum() / w[keep].sum()) for w in weights) for keep, far in groups]


def main():
    if not FAR_SOURCES_FILE.exists():
        sys.exit("far_sources.csv is missing. Run pipeline/ext_far_sources.py first.")
    missing = [path.name for path in P.partition_files() if not path.exists()]
    if missing:
        sys.exit(f"{len(missing)} files of the swell partitions are missing in {P.PARTITION_DIR}, first {missing[0]}. "
                 "Run pipeline/01b_download_partitions.py first (see the README).")
    far = pd.read_csv(FAR_SOURCES_FILE)
    far = far[far.pass_speed & far.pass_land].reset_index(drop=True)
    masks = load_masks()
    nodes = node_table(masks)
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    events, _, times = load_events()
    stamp = pd.DatetimeIndex(times)
    months = stamp.month.to_numpy()
    table = event_matrix(events, len(times), len(nodes))
    names = list(dict.fromkeys(far.target))
    target = np.array([int(far.target_node[far.target == name].iloc[0]) for name in names])
    _, peak = A.period_at(masks, target)
    arrivals, _ = A.arrival_events(peak, months)
    swell_times, height, period, direction = P.load_swells(lat[target], lon[target])
    if not np.array_equal(swell_times, times):
        sys.exit("The swell partitions and events.nc have different time axes. Check the download.")

    quarter = T.quarter_index(stamp.year, months, PROJECT_YEARS[0])
    last = int(stamp.year[np.isfinite(peak).any(1)].max())
    summer, winter = T.half_year_quarters(np.arange(PROJECT_YEARS[0], last), PROJECT_YEARS[0])

    rows, tables, variants, season = [], [], {}, []
    for k, name in enumerate(names):
        mine = far[far.target == name]
        src, steps = mine.source.to_numpy(), np.flatnonzero(arrivals[:, k])
        window, q = A.best_windows(table[:, src], steps)
        if np.abs(q - mine.q.to_numpy()).max() > 1e-3:
            sys.exit("The windows do not give the link measure of far_sources.csv. Run pipeline/ext_far_sources.py again.")
        hit = T.matches(table[:, src], steps, np.arange(len(src)), window)
        bearing = bearing_deg(lat[target[k]], lon[target[k]], lat[src], lon[src])
        across = np.sign(lat[src]) == -np.sign(lat[target[k]])
        valid = np.isfinite(peak[:, k])
        carrier = P.swell_of_arrival(period[:, k], peak[:, k])
        rules = {"any": P.any_swell_from(direction[:, k], bearing),
                 "arrival": P.one_swell_from(direction[:, k], carrier, bearing),
                 "highest": P.one_swell_from(direction[:, k], np.zeros(len(times), int), bearing)}
        out = mine[["target", "target_node", "source", "latitude", "longitude", "distance_km", "q"]].assign(
            bearing=bearing, across=across, arrivals=hit.sum(0))
        for rule, holds in rules.items():
            out[f"share_{rule}"] = P.share_at(holds, steps, hit)
            out[f"usual_{rule}"] = P.usual_share(holds, months, valid, steps, hit)
        out["pass_any"] = out.share_any > P.MIN_SHARE
        out["pass_direction"] = out.share_arrival > P.MIN_SHARE
        tables.append(out)
        rows.append((name, out))

        for tol, share, low in VARIANTS:
            _, per, direc = P.drop_low(height[:, k], period[:, k], direction[:, k], low)
            holds = P.one_swell_from(direc, P.swell_of_arrival(per, peak[:, k]), bearing, tol)
            passed = P.share_at(holds, steps, hit) > share
            variants.setdefault((tol, share, low), {})[name] = (int(passed.sum()), int((passed & across).sum()))
        if name in SHOWN:
            keep = out.pass_direction.to_numpy()
            shares = seasonal_shares(table[:, src], steps, hit, quarter, 4 * len(PROJECT_YEARS), (winter, summer),
                                     ((np.ones(len(src), bool), across), (keep, keep & across)))
            season += [f"| {name} | {label} | {100 * a:.1f}% | {100 * b:.1f}% |"
                       for label, (a, b) in zip(("all", "after the direction filter"), shares)]
    result = pd.concat(tables, ignore_index=True)
    result.to_csv(OUT_FILE, index=False, float_format="%.4f", lineterminator="\n")

    # ---- summary --------------------------------------------------------------------------------
    def pct(values):
        return f"{100 * np.median(values):.0f}%" if len(values) else ""

    def compared(rule):
        """Rows of the table that compares a rule at the arrivals with ordinary times, across the equator and not."""
        out = []
        for name, r in rows:
            for label, part in (("across the equator", r[r.across]), ("own hemisphere", r[~r.across])):
                if len(part) >= 10:
                    share, usual = part[f"share_{rule}"], part[f"usual_{rule}"]
                    out.append(f"| {name} | {label} | {len(part)} | {pct(share)} | {pct(usual)} | "
                               f"{int((share > P.MIN_SHARE).sum())} | {int((usual > P.MIN_SHARE).sum())} |")
        return out

    head = ["| Target | Candidates | Number | Share at their arrivals (median) | Share at any time (median) | "
            "Pass | Would pass at any time |", "|---|---|---|---|---|---|---|"]
    lines = [
        "# Extension: the direction filter for the far-source candidates",
        "",
        "Status: an extension. It uses the candidates of `ext_far_sources.md` and the three single swells per cell of ERA5. "
        "The method is explained in `src/partitions.py`.",
        "",
        "## Rule",
        "",
        f"- An arrival comes from the side of a source when the swell of the arrival lies within {DIRECTION_TOL_DEG:g} "
        "degrees of the bearing to the source, the tolerance of the network.",
        "- The swell of the arrival is the one of the three whose mean period is closest to the peak wave period.",
        f"- A candidate passes when this holds for more than {100 * P.MIN_SHARE:g}% of the arrivals that it counted.",
        f"- Swells below {P.MIN_SWELL_M:g} m do not count.",
        "",
        "## Candidates that remain",
        "",
        f"Far means {FAR_KM:,.0f} km or more. Across means on the other side of the equator.",
        "",
        "| Target | Candidates | Far | Across | After the filter | Far | Across |",
        "|---|---|---|---|---|---|---|",
        *[f"| {name} | {len(r)} | {int((r.distance_km >= FAR_KM).sum())} | {int(r.across.sum())} | "
          f"{int(r.pass_direction.sum())} | {int((r.pass_direction & (r.distance_km >= FAR_KM)).sum())} | "
          f"{int((r.pass_direction & r.across).sum())} |" for name, r in rows],
        "",
        "## The filter against ordinary times",
        "",
        "The share at any time covers all time steps in the calendar months of the arrivals, 2005 to 2024. The filter "
        "is a test only where the two shares differ. The last column counts the candidates that would pass with the "
        "share at any time. Groups of fewer than 10 candidates are left out.",
        "",
        *head, *compared("arrival"),
        "",
        "## The rule that was agreed on first: any of the three swells",
        "",
        "This rule removes almost nothing, and it is no test: a swell from the side of the source is there almost all "
        "the time, with or without an arrival. The filter above replaces it for this reason, after the result was seen.",
        "",
        *head, *compared("any"),
        "",
        "## The highest swell",
        "",
        "How often the highest of the three swells comes from the side of the source. For the candidates across the "
        "equator it seldom does. The mean direction of all swell follows the highest one, so it could not show them.",
        "",
        *head, *compared("highest"),
        "",
        "## Other constants",
        "",
        "Candidates that pass the filter, in brackets those across the equator. One constant is changed at a time.",
        "",
        "| Tolerance | Share of the arrivals | Lowest swell | " + " | ".join(names) + " |",
        "|---|---|---|" + "---|" * len(names),
        *[f"| {tol:g} degrees | {share:.2f} | {low:g} m | " +
          " | ".join(f"{counts[name][0]} ({counts[name][1]})" for name in names) + " |"
          for (tol, share, low), counts in variants.items()],
        "",
        "## The season with the candidates that remain",
        "",
        "Share of the supply from across the equator, as in `ext_far_slices.md`.",
        "",
        "| Target | Candidates | October to March | April to September |",
        "|---|---|---|---|",
        *season,
        "",
        "## Limits",
        "",
        "- The filter gives the side from which the swell came and not the distance. All nodes on one side of a coast "
        "pass or fail together, so it does not tell a source from its neighbours or from a nearer node on the same path.",
        "- The three swells of ERA5 come from a model that splits the wave spectrum. The split can cut one swell into "
        "two or join two into one.",
        "- The mean period of a swell is shorter than its peak period. The swell of the arrival is the closest one, not "
        "an exact match.",
        "- The candidates stay beside the network and are not edges. The event rule of the network is not changed.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "ext_far_direction.md").write_text(text)
    print(text)

    # ---- figure ---------------------------------------------------------------------------------
    fig, axes = plt.subplots(1, len(SHOWN), figsize=(12, 4.6), constrained_layout=True)
    for ax, name in zip(axes, SHOWN):
        r = result[result.target == name]
        full = np.full(len(nodes), np.nan)
        full[r.source.to_numpy()] = 100 * r.share_arrival
        ax.pcolormesh(masks.longitude, masks.latitude, np.where(masks.node.values == 1, np.nan, 1.0), cmap="Greys",
                      vmin=0, vmax=5, shading="nearest")
        mesh = ax.pcolormesh(masks.longitude, masks.latitude, node_grid(masks, full), cmap="RdBu", vmin=0, vmax=100,
                             shading="nearest")
        k = int(r.target_node.iloc[0])
        ax.plot(lon[k], lat[k], "*", color="black", markeredgecolor="white", markersize=14)
        ax.axhline(0, color="grey", lw=0.6)
        ax.set_aspect("equal")
        ax.set_title(f"{name}: {int(r.pass_direction.sum())} of {len(r)} candidates pass", loc="left", fontsize=10)
        ax.set_xlabel("longitude (degrees east)")
    axes[0].set_ylabel("latitude (degrees north)")
    fig.colorbar(mesh, ax=axes, shrink=0.8, label="arrivals from the side of the source (%)")
    fig.savefig(RESULTS / "ext_far_direction.png", dpi=150)
    plt.close(fig)
    print(f"Written: {OUT_FILE.name}, results/ext_far_direction.md, results/ext_far_direction.png")


if __name__ == "__main__":
    main()
