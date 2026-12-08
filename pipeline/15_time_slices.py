#!/usr/bin/env python3
"""
Step 15: the network in time slices (Milestone 11).

Asks whether the supply of a coast changes with the climate state (El Niño
against La Niña years) or with the season (October to March against April to
September). The edges of step 6 stay fixed, and only their weight is counted
again from the events of each slice. Differences are tested by shuffling the
labels of the years. The method and its reasons are explained in
`src/slices.py`, the El Niño years in `src/enso.py`.

The step does three things:
- it compares the slices for the four coasts of step 11,
- it repeats the comparison of the climate state with the strict network and
  with the older index ONI, to show what depends on these choices,
- it compares the out-strength and the in-strength of every node between El
  Niño and La Niña years and tests each map as a whole.

Usage, from the repository root:
  python pipeline/15_time_slices.py

Writes:
  results/15_slice_summary.md      El Niño years, tests per coast, checks, maps
  results/15_coast_tests.csv       one row per coast, comparison and measure
  results/15_coast_slices.png      sources of each coast in winter and summer, and El Niño minus La Niña
  results/15_coast_years.png       events and supply of each coast per year
  results/15_enso_maps.png         out-strength and in-strength, El Niño minus La Niña

Needs steps 4 and 6. Runs for about 1 minute and needs about 1.5 GB of memory.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import enso  # noqa: E402
from src import slices as T  # noqa: E402
from src import sources as S  # noqa: E402
from src.era5 import PROJECT_YEARS, RESULTS  # noqa: E402
from src.events import event_matrix, load_events  # noqa: E402
from src.links import latitude_band  # noqa: E402
from src.maps import draw_map  # noqa: E402
from src.masks import load_masks  # noqa: E402
from src.network import bearing_deg, load_network  # noqa: E402

FIRST = PROJECT_YEARS[0]
YEARS = np.arange(FIRST, PROJECT_YEARS[-1])     # years from July to June that the data covers in full
MAP_SHUFFLES = 999
BATCH = 10                                      # shuffles of the maps computed at once
UNITS = {"events": "per year", "supply": "sum of q", "distance": "km", "bearing": "degrees", "across": "share"}
COLOURS = {1: "#d62728", 0: "#7f7f7f", -1: "#1f77b4"}
NAMES = {1: "El Niño", 0: "neutral", -1: "La Niña"}


def number(name, value, signed=False):
    """A value as text, with the digits that fit the measure."""
    digits = {"events": ".1f", "supply": ".1f", "distance": ",.0f", "bearing": ".0f", "across": ".2f"}[name]
    return f"{value:{'+' if signed else ''}{digits}}"


def test_rows(label, name, result):
    """Rows of the result table for one coast and one comparison."""
    return [{"comparison": label, "coast": name, "measure": m, "a": a, "b": b, "difference": d, "p": p}
            for m, (a, b, d, p) in result.items() if m != "across"]


def table_lines(rows, first, second):
    """Markdown table of the rows of one comparison."""
    lines = [f"| Coast | Measure | {first} | {second} | Difference | p | Adjusted p |", "|---|---|---|---|---|---|---|"]
    for r in rows.itertuples():
        bold = "**" if r.adjusted <= T.FDR else ""
        lines.append(f"| {r.coast} | {r.measure} ({UNITS[r.measure]}) | {number(r.measure, r.a)} | "
                     f"{number(r.measure, r.b)} | {number(r.measure, r.difference, True)} | {T.p_text(r.p)} | "
                     f"{bold}{r.adjusted:.3f}{bold} |")
    return lines


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    edges, nodes = load_network()
    edges = edges[["source", "target", "q", "window_steps", "distance_km", "pass_period"]]
    events, _, times = load_events()
    events = events[["node_id", "step"]]
    stamp = pd.DatetimeIndex(times)
    quarter = T.quarter_index(stamp.year, stamp.month, FIRST)
    n_quarters = 4 * len(PROJECT_YEARS)
    n_nodes = len(nodes)
    lat, lon, tested = nodes.latitude.to_numpy(), nodes.longitude.to_numpy(), nodes.tested.to_numpy(bool)
    table = event_matrix(events, len(times), n_nodes)
    node_events = np.zeros((n_nodes, n_quarters), np.float32)
    np.add.at(node_events, (events.node_id.to_numpy(), quarter[events.step.to_numpy()]), 1)

    # ---- matches of every edge per quarter --------------------------------------------------------
    order = np.argsort(edges.target.to_numpy(), kind="stable")
    edges = edges.iloc[order].reset_index(drop=True)
    src, tgt = edges.source.to_numpy(np.int64), edges.target.to_numpy(np.int64)
    window = edges.window_steps.to_numpy()
    bounds = np.searchsorted(tgt, np.arange(n_nodes + 1))
    counts = np.zeros((len(edges), n_quarters), np.uint8)
    for j in range(n_nodes):
        lo, hi = bounds[j], bounds[j + 1]
        if hi > lo:
            steps = np.flatnonzero(table[:, j])
            counts[lo:hi] = T.count_per_quarter(T.matches(table, steps, src[lo:hi], window[lo:hi]),
                                                quarter[steps], n_quarters)
    del table
    total = node_events.sum(1)
    q_again = counts.sum(1) / np.sqrt(total[src] * total[tgt])
    largest = float(np.abs(q_again - edges.q.to_numpy()).max())
    if largest > 1e-4:
        sys.exit(f"The quarters do not add up to the link measure of the network (largest difference {largest:.4f}).")

    # ---- the slices ------------------------------------------------------------------------------
    rng = np.random.default_rng(T.SEED)
    states = enso.year_states(YEARS)
    states_oni = enso.year_states(YEARS, enso.ONI)
    select_state = T.state_selections(states, T.N_SHUFFLES, rng)
    select_oni = T.state_selections(states_oni, T.N_SHUFFLES, rng)
    select_season = T.season_selections(len(YEARS), T.N_SHUFFLES, rng)
    q_year = T.year_quarters(YEARS, FIRST)
    q_half = np.concatenate(T.half_year_quarters(YEARS, FIRST))
    year_events, half_events = T.group(node_events, q_year), T.group(node_events, q_half)

    def coast_test(k, quarters, unit_events, select, lengths, strict=False):
        """Compare two slices at coast node k."""
        rows = np.arange(bounds[k], bounds[k + 1])
        if strict:
            rows = rows[edges.pass_period.to_numpy(bool)[rows]]
        s = src[rows]
        bearing = bearing_deg(lat[k], lon[k], lat[s], lon[s])
        return T.compare(T.group(counts[rows], quarters), unit_events[s], unit_events[k], *select, *lengths,
                         edges.distance_km.to_numpy()[rows], bearing, np.sign(lat[s]) == -np.sign(lat[k]))

    coasts = [(name, S.coast_node(lat, lon, tested, la, lo)) for name, la, lo in S.COASTS]
    n_state = {v: int((states == v).sum()) for v in (1, 0, -1)}
    n_oni = {v: int((states_oni == v).sum()) for v in (1, 0, -1)}
    # the lengths are in years, so that events are events per year; a half year counts as 0.5
    main_rows, check_rows = [], []
    for name, k in coasts:
        main_rows += test_rows("state", name, coast_test(k, q_year, year_events, select_state,
                                                          (n_state[1], n_state[-1])))
        main_rows += test_rows("season", name, coast_test(k, q_half, half_events, select_season,
                                                           (len(YEARS) / 2, len(YEARS) / 2)))
        check_rows += test_rows("strict network", name, coast_test(k, q_year, year_events, select_state,
                                                                   (n_state[1], n_state[-1]), strict=True))
        check_rows += test_rows("index ONI", name, coast_test(k, q_year, year_events, select_oni,
                                                              (n_oni[1], n_oni[-1])))
    result = pd.DataFrame(main_rows)
    result["adjusted"] = T.adjust(result.p)
    check = pd.DataFrame(check_rows)
    out = pd.concat([result, check], ignore_index=True)
    out.to_csv(RESULTS / "15_coast_tests.csv", index=False, float_format="%.5g", lineterminator="\n")

    # ---- maps: El Niño minus La Niña at every node --------------------------------------------------
    el, la_ = T.state_selections(states, MAP_SHUFFLES, np.random.default_rng(T.SEED + 1))
    matched = T.group(counts, q_year)
    ids = np.flatnonzero(tested)
    maps = {"out": np.zeros((1 + MAP_SHUFFLES, len(ids)), np.float32),
            "in": np.zeros((1 + MAP_SHUFFLES, len(ids)), np.float32)}
    real = {}
    for start in range(0, 1 + MAP_SHUFFLES, BATCH):
        part = slice(start, min(start + BATCH, 1 + MAP_SHUFFLES))
        strength = []
        for select in (el[:, part].astype(np.float32), la_[:, part].astype(np.float32)):
            n = np.sqrt(year_events @ select)
            norm = n[src] * n[tgt]
            weight = np.divide(matched @ select, norm, out=np.zeros_like(norm), where=norm > 0)
            strength.append([np.stack([np.bincount(ends, weights=weight[:, c], minlength=n_nodes)[ids]
                                       for c in range(weight.shape[1])]) for ends in (src, tgt)])
        for side, name in enumerate(("out", "in")):
            maps[name][part] = strength[0][side] - strength[1][side]
            if start == 0:
                real[name] = (strength[0][side][0], strength[1][side][0])
    map_result = {name: T.map_test(values) for name, values in maps.items()}

    # ---- summary -----------------------------------------------------------------------------------
    def year_list(state, value):
        return ", ".join(f"{y}/{(y + 1) % 100:02d}" for y in YEARS[state == value]) or "none"

    band = latitude_band(lat[ids])
    lines = [
        "# The network in time slices",
        "",
        "The edges of step 6 stay fixed. The link measure of every edge is counted again from the events of each "
        "slice, and differences are tested by shuffling whole years (`src/slices.py`). Over all quarters the counts "
        f"give back the link measure of the network (largest difference {largest:.1e} over {len(edges):,} edges).",
        "",
        "## Years",
        "",
        f"A year runs from July to June. The data covers {len(YEARS)} of them, {YEARS[0]}/{(YEARS[0] + 1) % 100:02d} "
        f"to {YEARS[-1]}/{(YEARS[-1] + 1) % 100:02d}. The state comes from the RONI of NOAA and is that of the season "
        "November to January. The ONI is the older index, used as a check.",
        "",
        "| State | RONI (used) | ONI (check) |",
        "|---|---|---|",
        *(f"| {NAMES[v]} | {n_state[v]}: {year_list(states, v)} | {n_oni[v]}: {year_list(states_oni, v)} |"
          for v in (1, 0, -1)),
        "",
        "## El Niño against La Niña, per coast",
        "",
        f"{T.N_SHUFFLES:,} shuffles of the labels. The adjusted p-value covers the {len(result)} tests of this table "
        f"and the next one together (Benjamini and Hochberg). Bold: {T.FDR:g} or less. Events are the events at the "
        "coast, supply is the sum of the link measure over its sources, distance and bearing are means over the "
        "sources weighted by the link measure. A positive difference of the bearing is clockwise.",
        "",
        *table_lines(result[result.comparison == "state"], NAMES[1], NAMES[-1]),
        "",
        "## October to March against April to September, per coast",
        "",
        f"{len(YEARS)} pairs of half years. In a shuffle the two halves of random years are swapped. The sources are "
        f"compared only when both slices have at least {T.MIN_SLICE_EVENTS} events at the coast. Events are per year "
        "at the rate of the half year.",
        "",
        *table_lines(result[result.comparison == "season"], "October to March", "April to September"),
        "",
        "## Does the result depend on our choices?",
        "",
        "Difference El Niño minus La Niña with its p-value (not adjusted), for the network and the RONI as above, for "
        "the strict network, and for the labels of the ONI.",
        "",
        "| Coast | Measure | Network, RONI | Strict network, RONI | Network, ONI |",
        "|---|---|---|---|---|",
    ]
    state_rows = result[result.comparison == "state"]
    for r in state_rows.itertuples():
        cells = [f"{number(r.measure, r.difference, True)} (p {r.p:.3f})"]
        for label in ("strict network", "index ONI"):
            c = check[(check.comparison == label) & (check.coast == r.coast) & (check.measure == r.measure)]
            cells.append(f"{number(r.measure, c.difference.iloc[0], True)} (p {c.p.iloc[0]:.3f})" if len(c)
                         else "too few events")
        lines.append(f"| {r.coast} | {r.measure} | " + " | ".join(cells) + " |")
    lines += [
        "",
        "## Maps of all nodes, El Niño minus La Niña",
        "",
        f"{MAP_SHUFFLES} shuffles. A node counts as changed when its own p-value is 0.05 or less. By chance about 5% "
        "of the nodes are, and more in some shuffles, because neighbouring nodes change together. The p-value of "
        "the map is the share of the shuffled maps with at least as many changed nodes.",
        "",
        "| Map | Changed nodes | Shuffled maps, mean | Shuffled maps, 95th percentile | p of the map |",
        "|---|---|---|---|---|",
    ]
    for name, label in (("out", "out-strength (sources)"), ("in", "in-strength (sinks)")):
        _, share, mean, high, p = map_result[name]
        lines.append(f"| {label} | {100 * share:.1f}% | {100 * mean:.1f}% | {100 * high:.1f}% | {p:.3f} |")
    lines += ["", "Total strength of the nodes of a latitude band, El Niño over La Niña:", "",
              "| Band | Out-strength | In-strength |", "|---|---|---|"]
    for b, label in enumerate(("north of 20 N", "20 S to 20 N", "south of 20 S")):
        ratio = [real[side][0][band == b].sum() / real[side][1][band == b].sum() for side in ("out", "in")]
        lines.append(f"| {label} | {ratio[0]:.2f} | {ratio[1]:.2f} |")
    lines += [
        "",
        "## Limits",
        "",
        f"- {n_state[1]} El Niño and {n_state[-1]} La Niña years are few. A difference that is not significant can "
        "be real and too small for this number of years.",
        "- The edges come from all years and all seasons. A source that matters only in one slice can be missing, "
        "because it was not significant over all events. The slices show how the known sources change.",
        "- Northern events cluster in winter, so the edges of the northern coasts mostly describe winter swell, and "
        "their summer slice rests on few events.",
        "- The thresholds of the events are per calendar month and not per year. A stormy year has more events.",
        "- An event at the start of a slice can have its source event in the slice before. Delays are 14 days at most.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "15_slice_summary.md").write_text(text)
    print(text)

    # ---- figures -----------------------------------------------------------------------------------
    fig, axes = plt.subplots(len(coasts), 3, figsize=(17, 3.9 * len(coasts)), squeeze=False)
    for row, (name, k) in enumerate(coasts):
        rows = np.arange(bounds[k], bounds[k + 1])
        s = src[rows]
        second, first = (sel[:, :1] for sel in select_season)
        half = T.group(counts[rows], q_half)
        year = T.group(counts[rows], q_year)
        winter = T.slice_weight(half, half_events[s], half_events[k], second)[:, 0]
        summer = T.slice_weight(half, half_events[s], half_events[k], first)[:, 0]
        nino, nina = (T.slice_weight(year, year_events[s], year_events[k], sel[:, :1])[:, 0] for sel in select_state)
        n_w, n_s = int(half_events[k] @ second[:, 0]), int(half_events[k] @ first[:, 0])
        for ax, values, title, kw in (
                (axes[row, 0], winter, f"{name}: October to March ({n_w} events)", {"vmin": 0, "vmax": 0.6}),
                (axes[row, 1], summer, f"April to September ({n_s} events)", {"vmin": 0, "vmax": 0.6}),
                (axes[row, 2], nino - nina, "El Niño minus La Niña", {"vmin": -0.2, "vmax": 0.2, "cmap": "RdBu_r"})):
            full = np.zeros(n_nodes) * np.nan
            full[s] = values
            shown = np.where(np.isnan(full), 0.0, full)
            mesh = draw_map(ax, masks, np.ma.masked_where(np.isnan(full), shown).filled(0.0), title, **kw)
            ax.plot(lon[k], lat[k], "*", color="red", markeredgecolor="white", markersize=14)
            fig.colorbar(mesh, ax=ax, shrink=0.8, label="q")
        axes[row, 0].set_ylabel("latitude (degrees north)")
    fig.tight_layout()
    fig.savefig(RESULTS / "15_coast_slices.png", dpi=90)
    plt.close(fig)

    fig, axes = plt.subplots(len(coasts), 2, figsize=(14, 2.6 * len(coasts)), sharex=True, squeeze=False)
    single = np.eye(len(YEARS))
    for row, (name, k) in enumerate(coasts):
        rows = np.arange(bounds[k], bounds[k + 1])
        supply = T.slice_weight(T.group(counts[rows], q_year), year_events[src[rows]], year_events[k], single).sum(0)
        for ax, values, title in ((axes[row, 0], year_events[k], f"{name}: events"),
                                  (axes[row, 1], supply, f"{name}: supply (sum of q)")):
            ax.bar(YEARS, values, color=[COLOURS[v] for v in states])
            ax.set_title(title, loc="left", fontsize=10)
            ax.grid(axis="y", alpha=0.3)
    axes[0, 0].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=COLOURS[v], label=NAMES[v]) for v in (1, 0, -1)],
                      fontsize=8, ncol=3)
    for ax in axes[-1]:
        ax.set_xticks(YEARS[::2], [f"{y}/{(y + 1) % 100:02d}" for y in YEARS[::2]], rotation=45, fontsize=8)
    fig.tight_layout()
    fig.savefig(RESULTS / "15_coast_years.png", dpi=110)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(15, 5))
    for ax, name, title in ((axes[0], "out", "sources: out-strength"), (axes[1], "in", "sinks: in-strength")):
        full = np.full(n_nodes, np.nan)
        full[ids] = maps[name][0]
        limit = float(np.nanquantile(np.abs(full), 0.98))
        mesh = draw_map(ax, masks, full, f"{title}, El Niño minus La Niña", cmap="RdBu_r", vmin=-limit, vmax=limit)
        changed = ids[map_result[name][0] <= 0.05]
        ax.scatter(lon[changed], lat[changed], s=3, c="black", linewidths=0)
        fig.colorbar(mesh, ax=ax, shrink=0.8, label="difference of the sum of q")
    axes[0].set_ylabel("latitude (degrees north)")
    fig.tight_layout()
    fig.savefig(RESULTS / "15_enso_maps.png", dpi=110)
    plt.close(fig)
    print("Written: results/15_slice_summary.md, 15_coast_tests.csv and three figures")


if __name__ == "__main__":
    main()
