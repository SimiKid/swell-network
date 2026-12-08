#!/usr/bin/env python3
"""
Extension (optional, not a milestone): the far sources of five coasts in time slices.

Status: a proposal, like `pipeline/ext_far_sources.py`, whose sources it
reads. The group and the teaching assistants have to agree before the report
uses it.

Step 15 cannot show whether swell from the Southern Ocean reaches Hawaii and
California mostly in the northern summer, because the network has no source
across the equator at these coasts. The far-source extension has such
candidates. This step counts their link measure again per time slice, with
the method and the shuffle test of step 15 (`src/slices.py`). An event at the
coast is an arrival here, a peak of the wave period and not of the height.

Besides the share of the supply from across the equator, the step tests the
supply from across the equator itself, the sum of q over the candidates on
the other side. A share can also rise when only the supply from the own
hemisphere falls. The sum shows whether the far supply rises as well.

Usage, from the repository root, after steps 2, 4 and 6 and the far-source extension:
  python pipeline/ext_far_sources.py
  python pipeline/ext_far_slices.py

Writes:
  results/ext_far_slices.md        tests per target for season and climate state
  results/ext_far_slices.png       candidate sources of Hawaii (south side) and California per half year

Runs for about 1 minute and needs about 1.5 GB of memory.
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
from src import enso  # noqa: E402
from src import links as L  # noqa: E402
from src import slices as T  # noqa: E402
from src.era5 import PEAK_PERIOD_VAR, PROCESSED, PROJECT_YEARS, RESULTS, SWELL_VARS, open_year  # noqa: E402
from src.events import event_matrix, load_events, node_columns  # noqa: E402
from src.maps import draw_map  # noqa: E402
from src.masks import load_masks, node_table  # noqa: E402
from src.network import bearing_deg  # noqa: E402

FAR_SOURCES_FILE = PROCESSED / "far_sources.csv"
FIRST = PROJECT_YEARS[0]
MIN_ACROSS = 10                 # candidates across the equator that a target needs before their share is tested
SHOWN = ("Hawaii, south side", "California")
UNITS = {"events": "arrivals per year", "supply": "sum of q", "distance": "km", "bearing": "degrees",
         "across": "share from across the equator", "across_supply": "sum of q from across the equator"}
DIGITS = {"events": ".1f", "supply": ".1f", "distance": ",.0f", "bearing": ".0f", "across": ".2f",
          "across_supply": ".1f"}


def period_at(masks, node_ids):
    """Peak wave period at the given nodes for all years, as a time x node table (NaN where missing)."""
    rows, cols = node_columns(masks)
    rows, cols = rows[node_ids], cols[node_ids]
    parts = []
    for year in PROJECT_YEARS:
        ds = open_year(year, SWELL_VARS[:1], optional=(PEAK_PERIOD_VAR,))
        parts.append(ds[PEAK_PERIOD_VAR].values[:, rows, cols].astype(np.float32))
        ds.close()
    return np.concatenate(parts)


def best_windows(source_events, target_steps):
    """
    Window centre and link measure of every source, as the scan of `src/arrivals.py` finds them.

    The far-source table holds the travel time and not the window, and the
    slices have to count the events of the window. The first window with the
    largest count is the best one, as in the scan.
    """
    top = L.max_lag_steps()
    counts = np.zeros((top + 2, source_events.shape[1]), np.int32)
    for lag in range(L.MIN_LAG_STEPS, top + 1):
        t = target_steps - lag
        counts[lag] = source_events[t[t >= 0]].sum(0)
    window = counts[:-2] + counts[1:-1] + counts[2:]            # row w holds the window centred on w + 1
    best = window.argmax(0)
    norm = np.sqrt(source_events.sum(0) * float(len(target_steps)))
    return best + 1, window[best, np.arange(window.shape[1])] / norm


def supply_across(matched, n_source, n_target, select_a, select_b, across):
    """
    Supply from across the equator in two slices: the sum of q over the candidates on the other side.

    `T.compare` gives the share of the supply from across the equator. The
    share rises when the far supply rises, and also when the supply from the
    own hemisphere falls. This function tests the far supply itself, with the
    same shuffles. Returns the value in a, the value in b, the difference and
    the p-value, like an entry of `T.compare`.
    """
    far = np.asarray(across, np.float32)
    a = far @ T.slice_weight(matched, n_source, n_target, select_a)
    b = far @ T.slice_weight(matched, n_source, n_target, select_b)
    d = a - b
    return float(a[0]), float(b[0]), float(d[0]), T.shuffle_p(d)


def main():
    if not FAR_SOURCES_FILE.exists():
        sys.exit("far_sources.csv is missing. Run pipeline/ext_far_sources.py first.")
    far = pd.read_csv(FAR_SOURCES_FILE)
    far = far[far.pass_speed & far.pass_land].reset_index(drop=True)
    masks = load_masks()
    nodes = node_table(masks)
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    events, _, times = load_events()
    stamp = pd.DatetimeIndex(times)
    quarter = T.quarter_index(stamp.year, stamp.month, FIRST)
    n_quarters = 4 * len(PROJECT_YEARS)
    table = event_matrix(events, len(times), len(nodes))
    names = list(dict.fromkeys(far.target))
    target = np.array([int(far.target_node[far.target == name].iloc[0]) for name in names])
    period = period_at(masks, target)
    arrivals, _ = A.arrival_events(period, stamp.month.to_numpy())
    last = int(stamp.year[np.isfinite(period).any(1)].max())
    years = np.arange(FIRST, last)                      # years from July to June with a peak period to the end
    states = enso.year_states(years)
    n_el, n_la = int((states == 1).sum()), int((states == -1).sum())

    rng = np.random.default_rng(T.SEED + 2)
    select_state = T.state_selections(states, T.N_SHUFFLES, rng)
    select_season = T.season_selections(len(years), T.N_SHUFFLES, rng)
    q_year = T.year_quarters(years, FIRST)
    q_half = np.concatenate(T.half_year_quarters(years, FIRST))

    rows, shown, largest = [], {}, 0.0
    for k, name in enumerate(names):
        mine = far[far.target == name]
        src = mine.source.to_numpy()
        steps = np.flatnonzero(arrivals[:, k])
        source_events = table[:, src]
        window, q = best_windows(source_events, steps)
        largest = max(largest, float(np.abs(q - mine.q.to_numpy()).max()))
        hit = T.matches(source_events, steps, np.arange(len(src)), window)
        counts = T.count_per_quarter(hit, quarter[steps], n_quarters)
        step_of, source_of = np.nonzero(source_events)
        n_source = np.zeros((len(src), n_quarters), np.float32)
        np.add.at(n_source, (source_of, quarter[step_of]), 1)
        n_target = np.bincount(quarter[steps], minlength=n_quarters).astype(np.float32)[None, :]
        across = np.sign(lat[src]) == -np.sign(lat[target[k]])
        bearing = bearing_deg(lat[target[k]], lon[target[k]], lat[src], lon[src])
        for label, quarters, select, lengths in (
                ("season", q_half, select_season, (len(years) / 2, len(years) / 2)),
                ("state", q_year, select_state, (n_el, n_la))):
            grouped = (T.group(counts, quarters), T.group(n_source, quarters), T.group(n_target, quarters)[0])
            result = T.compare(*grouped, *select, *lengths, mine.distance_km.to_numpy(), bearing, across)
            if across.sum() >= MIN_ACROSS:
                result["across_supply"] = supply_across(*grouped, *select, across)
            rows += [{"comparison": label, "target": name, "measure": m, "a": a, "b": b, "difference": d, "p": p}
                     for m, (a, b, d, p) in result.items()
                     # a mean bearing says nothing when the sources lie on two sides of the coast
                     if m != "bearing" and (m != "across" or across.sum() >= MIN_ACROSS)]
        if name in SHOWN:
            half, n_half = T.group(counts, q_half), T.group(n_source, q_half)
            t_half = T.group(n_target, q_half)[0]
            shown[name] = [(src, T.slice_weight(half, n_half, t_half, sel[:, :1])[:, 0], int(t_half @ sel[:, 0]))
                           for sel in select_season]
    if largest > 1e-3:
        sys.exit(f"The windows do not give the link measure of far_sources.csv (largest difference {largest:.4f}).")
    result = pd.DataFrame(rows)
    result["adjusted"] = T.adjust(result.p)

    def value(label, name, measure):
        """Values of one measure in the two slices of a comparison."""
        r = result[(result.comparison == label) & (result.target == name) & (result.measure == measure)].iloc[0]
        return r.a, r.b

    halves = []
    for name in SHOWN:
        (all_a, all_b), (far_a, far_b) = value("season", name, "supply"), value("season", name, "across_supply")
        halves += [f"| {name} | across the equator | {far_a:.1f} | {far_b:.1f} |",
                   f"| {name} | own hemisphere | {all_a - far_a:.1f} | {all_b - far_b:.1f} |"]

    def lines_of(label, first, second):
        out = [f"| Target | Measure | {first} | {second} | Difference | p | Adjusted p |", "|---|---|---|---|---|---|---|"]
        for r in result[result.comparison == label].itertuples():
            f, bold = DIGITS[r.measure], "**" if r.adjusted <= T.FDR else ""
            out.append(f"| {r.target} | {UNITS[r.measure]} | {r.a:{f}} | {r.b:{f}} | {r.difference:+{f}} | {T.p_text(r.p)} | "
                       f"{bold}{r.adjusted:.3f}{bold} |")
        return out

    lines = [
        "# Extension: the far sources in time slices",
        "",
        "Status: a proposal. It uses the candidate sources of `ext_far_sources.py`, which have no direction filter. The "
        "group and the teaching assistants have to agree before the report uses it.",
        "",
        "The candidates stay fixed and their link measure is counted again per slice, with the method and the shuffle "
        f"test of step 15 (`src/slices.py`, {T.N_SHUFFLES:,} shuffles). The windows give back the link measure of the "
        f"extension (largest difference {largest:.1e}). The peak period ends in {last}, so there are {len(years)} years "
        f"from July to June, {n_el} of them El Niño and {n_la} La Niña (RONI). The adjusted p-value covers all "
        f"{len(result)} tests of this file (Benjamini and Hochberg). Bold: {T.FDR:g} or less.",
        "",
        "## October to March against April to September",
        "",
        *lines_of("season", "October to March", "April to September"),
        "",
        "The share from across the equator can also rise when only the supply from the own hemisphere falls. The sum of "
        "q from across the equator is therefore tested on its own. The supply from the own hemisphere is the sum of q "
        "minus this value.",
        "",
        "| Target | Supply from | October to March | April to September |",
        "|---|---|---|---|",
        *halves,
        "",
        "## El Niño against La Niña",
        "",
        *lines_of("state", "El Niño", "La Niña"),
        "",
        "## Limits",
        "",
        "- The candidates have no direction filter. A candidate across the equator is a node whose events are followed "
        "by long-period arrivals, and not a proven source.",
        "- An arrival is defined per calendar month, so every month has arrivals by construction. The slices can show "
        "where the arrivals of a season come from and not whether a season has more long-period swell.",
        f"- The share and the sum of q from across the equator are tested only for targets with at least {MIN_ACROSS} "
        "such candidates.",
        "- The sum of q says how reliably the events of the candidates are followed by arrivals in a slice. It is "
        "not an amount of wave energy.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "ext_far_slices.md").write_text(text)
    print(text)

    fig, axes = plt.subplots(len(shown), 2, figsize=(13, 4.4 * len(shown)), squeeze=False)
    for row, (name, (winter, summer)) in enumerate(shown.items()):
        k = target[names.index(name)]
        for ax, (src, weight, n), label in ((axes[row, 0], winter, "October to March"),
                                            (axes[row, 1], summer, "April to September")):
            full = np.zeros(len(nodes))
            full[src] = weight
            mesh = draw_map(ax, masks, full, f"{name}: {label} ({n} arrivals)", vmin=0, vmax=0.3)
            ax.plot(lon[k], lat[k], "*", color="red", markeredgecolor="white", markersize=14)
            fig.colorbar(mesh, ax=ax, shrink=0.8, label="q")
        axes[row, 0].set_ylabel("latitude (degrees north)")
    fig.tight_layout()
    fig.savefig(RESULTS / "ext_far_slices.png", dpi=100)
    plt.close(fig)
    print("Written: results/ext_far_slices.md, results/ext_far_slices.png")


if __name__ == "__main__":
    main()
