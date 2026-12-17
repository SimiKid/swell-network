#!/usr/bin/env python3
"""
Step 16: El Niño in depth, first half.

Question: does El Niño shift where swell arrives? Step 15 compared El Niño
with La Niña years as two classes. This step uses the index as a number per
year and puts the question to the map of all nodes at once. Which source
regions drive a shift is not part of this step.

The edges of step 6 stay fixed, and the link measure of every edge is counted
again in each of the 20 years from July to June, with the counting of step
15. The measure is the in-strength of a node in a year, the index is the RONI
of the season November to January. Two tests, both explained in
`src/elnino.py`:
- test A: correlation of in-strength and index at every node, and the map
  judged as a whole against maps from shuffled years,
- test B: leave one year out, fit the pattern on the other 19, predict the
  index of the year left out.

The rule was fixed before the run: it is a finding when A and B both have a
p-value of 0.05 or less in the network and in the strict network. The other
runs are checks and do not change the verdict: only nodes with at least 5
events in every year, five runs without strong El Niño years, and one with
the straight line over the years removed. By the RONI the strongest years
are 2015/16 (2.3), 2009/10 (1.5) and 2023/24 (1.4). By the older ONI the two
strongest are 2015/16 and 2023/24. As a description, every one of the 190
pairs of years is also removed in turn.

The two runs that decide the verdict use 9,999 shuffles and the checks 999.
The number was raised after the first run, in which the strict network
passed close to the limit. The summary keeps the p-values of the first run.

Usage, from the repository root:
  python pipeline/16_el_nino.py

Writes:
  results/16_el_nino_summary.md    the rule, the tests, the checks, the verdict and the limits
  results/16_el_nino_map.png       correlation of in-strength and index per node, network and strict network

Needs steps 4 and 6. Runs for about 1 minute and needs about 4.5 GB of memory.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import elnino as E  # noqa: E402
from src import enso  # noqa: E402
from src import slices as T  # noqa: E402
from src.era5 import PROJECT_YEARS, RESULTS  # noqa: E402
from src.events import load_events  # noqa: E402
from src.links import latitude_band  # noqa: E402
from src.maps import draw_map  # noqa: E402
from src.masks import load_masks  # noqa: E402
from src.network import load_network  # noqa: E402

FIRST = PROJECT_YEARS[0]
YEARS = np.arange(FIRST, PROJECT_YEARS[-1])     # years from July to June that the data covers in full
STRONG_FROM = 1.4                               # RONI from which a year counts as a strong El Niño in the checks
# every run has its own stream of random numbers, so that a new run does not change the shuffles of the others
STREAM = {"main": 0, "strict": 1, "enough": 2, "no_first": 3, "no_third": 4, "no_oni_pair": 5, "detrend": 6,
          "no_roni_pair": 7, "no_strong": 8}
DECIDING = ("main", "strict")                   # the runs that decide the verdict
ONI_PAIR = (2015, 2023)                         # the two strongest El Niño years by the older ONI, see main()
WEST_OF, FAR_EAST_FROM = 180, 240               # degrees east: borders of west, centre and far east in the tropics


def label(year):
    """A year from July to June as text, for example 2015/16."""
    return f"{year}/{(year + 1) % 100:02d}"


def passed(result):
    """Whether test A and test B of one run are both at or below the limit."""
    return result["p_map"] <= E.LIMIT and result["p_prediction"] <= E.LIMIT


def p(result, key):
    """A p-value of a run as text, with the digits that its number of shuffles gives."""
    return T.p_text(result[key], result["n_shuffles"], digits=4 if result["n_shuffles"] > 999 else 3)


def pp(value):
    """A p-value of the runs on pairs of years as text. They have fewer shuffles."""
    return T.p_text(value, E.PAIR_SHUFFLES, digits=3)


def contains(count):
    """A count of pairs with the verb in the right form: "1 contains", "8 contain"."""
    return f"{count} contain{'s' if count == 1 else ''}"


def region_rows(result, groups):
    """Rows of the description by region: nodes, share with a small p-value, and the sign of their correlation."""
    lines = []
    for name, inside in groups:
        r, small = result["r"][inside], result["p_node"][inside] <= E.LIMIT
        n_small = int(small.sum())
        signs = (f"{100 * (r[small] > 0).mean():.0f}% / {100 * (r[small] < 0).mean():.0f}%" if n_small else "none")
        lines.append(f"| {name} | {inside.sum():,} | {100 * small.mean():.1f}% | {signs} | {r.mean():+.2f} | "
                     f"{100 * (r > 0).mean():.0f}% |")
    return lines


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    edges, nodes = load_network()
    edges = edges[["source", "target", "q", "window_steps", "pass_period"]]
    events, _, times = load_events()
    n_nodes = len(nodes)
    lat, lon, tested = nodes.latitude.to_numpy(), nodes.longitude.to_numpy(), nodes.tested.to_numpy(bool)

    # ---- in-strength of every node in every year ---------------------------------------------------
    try:
        counted = T.count_edges(edges, events[["node_id", "step"]], times, n_nodes, FIRST, 4 * len(PROJECT_YEARS))
    except ValueError as error:
        sys.exit(str(error))
    edges = counted["edges"]
    src, tgt = edges.source.to_numpy(np.int64), edges.target.to_numpy(np.int64)
    quarters = T.year_quarters(YEARS, FIRST)
    matched = T.group(counted["counts"], quarters)
    year_events = T.group(counted["node_events"], quarters)
    ids = np.flatnonzero(tested)
    full = E.year_strength(matched, year_events, src, tgt, n_nodes)[ids].T              # years x tested nodes
    strict = E.year_strength(matched, year_events, src, tgt, n_nodes, keep=edges.pass_period.to_numpy(bool))[ids].T
    index = enso.year_index(YEARS)
    node_years_without_events = int((year_events[ids] == 0).sum())
    nodes_with_such_a_year = int((year_events[ids] == 0).any(1).sum())
    strict_share = float(edges.pass_period.mean())
    always_zero = [int((values == 0).all(0).sum()) for values in (full, strict)]

    # ---- the runs -----------------------------------------------------------------------------------
    all_years, all_nodes = np.ones(len(YEARS), bool), np.ones(len(ids), bool)
    enough = year_events[ids].min(1) >= E.MIN_YEAR_EVENTS
    # the strong El Niño years, in order of their RONI; the pair of the ONI is checked and not assumed
    strong = [int(y) for y in YEARS[np.argsort(-index)] if index[YEARS == y][0] >= STRONG_FROM]
    oni = enso.year_index(YEARS, enso.ONI)
    if sorted(int(y) for y in YEARS[np.argsort(-oni)[:2]]) != sorted(ONI_PAIR) or ONI_PAIR[0] != strong[0]:
        sys.exit("The strong El Niño years are not the ones that the checks of this step were written for.")
    first, second, third = strong[0], strong[1], ONI_PAIR[1]

    def named(*years):
        return " and ".join(f"{label(y)} ({index[YEARS == y][0]:.1f})" for y in years)

    def without(*years):
        return ~np.isin(YEARS, years)

    runs = [    # key, name, in-strength, years, nodes, detrend
        ("main", "Network, all tested nodes", full, all_years, all_nodes, False),
        ("strict", "Strict network", strict, all_years, all_nodes, False),
        ("enough", f"Nodes with at least {E.MIN_YEAR_EVENTS} events in every year", full, all_years, enough, False),
        ("no_first", f"Without {named(first)}", full, without(first), all_nodes, False),
        ("no_third", f"Without {named(third)}", full, without(third), all_nodes, False),
        ("no_oni_pair", f"Without {named(first, third)}, the two strongest by the ONI", full,
         without(first, third), all_nodes, False),
        ("no_roni_pair", f"Without {named(first, second)}, the two strongest by the RONI", full,
         without(first, second), all_nodes, False),
        ("no_strong", f"Without the {len(strong)} years with a RONI of {STRONG_FROM:g} or more", full,
         without(*strong), all_nodes, False),
        ("detrend", "Straight line over the years removed", full, all_years, all_nodes, True),
    ]
    # The two runs that decide the verdict have more shuffles. The first run of this step had 999 for all runs. It
    # is repeated here for these two, from the same stream of random numbers, so that its p-values stay on record.
    results, first_run = {}, {}
    for key, _, values, use_years, use_nodes, detrend in runs:
        for store, n_shuffles in ((results, E.DECIDING_SHUFFLES if key in DECIDING else E.N_SHUFFLES),
                                  (first_run, E.N_SHUFFLES)):
            if store is results or key in DECIDING:
                store[key] = E.run_tests(values[use_years][:, use_nodes], index[use_years], YEARS[use_years],
                                         detrend, n_shuffles=n_shuffles,
                                         rng=np.random.default_rng([E.SEED, STREAM[key]]))
    main_run, strict_run = results["main"], results["strict"]
    finding = E.is_finding(main_run, strict_run)

    # ---- every pair of years removed ----------------------------------------------------------------
    pairs = E.remove_pairs(full, index, YEARS)
    pair_years = np.stack([YEARS[pairs["first"]], YEARS[pairs["second"]]], axis=1)
    n_pairs = len(pair_years)

    def pair_place(*years):
        """Row of a pair, and its place among all pairs by test A (largest p first) and by test B (smallest r first)."""
        k = int(np.flatnonzero((pair_years == sorted(years)).all(1))[0])
        return k, int((pairs["p_map"] > pairs["p_map"][k]).sum()) + 1, \
            int((pairs["r_prediction"] < pairs["r_prediction"][k]).sum()) + 1

    failed = ~pairs["passed"]
    worst = np.argsort(pairs["r_prediction"])[:10]

    def same_map(key, use_nodes):
        """Correlation, over the nodes, of the map of a run with the map of the main run."""
        return float(np.corrcoef(main_run["r"][use_nodes], results[key]["r"])[0, 1])

    # ---- summary -----------------------------------------------------------------------------------
    band = latitude_band(lat[ids])
    tropics = band == 1
    groups = [("North of 20 N", band == 0), ("Tropics, 20 S to 20 N", tropics), ("South of 20 S", band == 2),
              (f"Tropics, west of {WEST_OF} E", tropics & (lon[ids] < WEST_OF)),
              (f"Tropics, centre, {WEST_OF} to {FAR_EAST_FROM} E",
               tropics & (lon[ids] >= WEST_OF) & (lon[ids] < FAR_EAST_FROM)),
              (f"Tropics, far east, from {FAR_EAST_FROM} E", tropics & (lon[ids] >= FAR_EAST_FROM))]
    region_head = ["| Region | Nodes | Nodes with p of 0.05 or less | Of these: positive / negative | "
                   "Mean correlation | Nodes with a positive correlation |", "|---|---|---|---|---|---|"]

    def verdict(key, r=None):
        r = results[key] if r is None else r
        return (f"A p {p(r, 'p_map')}, B r {r['r_prediction']:+.2f} with p {p(r, 'p_prediction')}: "
                + ("both pass" if passed(r) else "only A passes" if r["p_map"] <= E.LIMIT
                   else "only B passes" if r["p_prediction"] <= E.LIMIT else "neither passes"))

    strong_keys = ("no_first", "no_third", "no_oni_pair", "no_roni_pair", "no_strong")
    names = {key: name for key, name, *_ in runs}

    def outcome(key):
        return "both tests pass" if passed(results[key]) else "the two tests do not both pass"

    in_failed = {y: int((failed & (pair_years == y).any(1)).sum()) for y in strong}
    _, oni_place_a, oni_place_b = pair_place(first, third)
    per_year = np.array([int((failed & (pair_years == y).any(1)).sum()) for y in YEARS])
    often = np.sort(YEARS[np.argsort(-per_year, kind="stable")[:2]])                # the two years in most failing pairs
    with_often = int((failed & np.isin(pair_years, often).any(1)).sum())
    rests_on = [
        f"- The strongest year alone does not carry it: without {named(first)} {outcome('no_first')}, and without "
        f"{named(first, second)}, the two strongest years by the RONI, {outcome('no_roni_pair')}.",
        f"- Without {named(third)} {outcome('no_third')}. Without {named(first, third)} {outcome('no_oni_pair')}, "
        f"and without all {len(strong)} years with a RONI of {STRONG_FROM:g} or more {outcome('no_strong')}.",
        f"- Of all {n_pairs} pairs of years, {int(pairs['passed'].sum())} can be removed and both tests still pass "
        f"({E.PAIR_SHUFFLES} shuffles each). Of the {int(failed.sum())} pairs where they do not, "
        + ", ".join(f"{contains(in_failed[y])} {label(y)}" for y in strong) + ".",
        f"- The pair {label(first)} and {label(third)} was removed in the exploratory check, as the two strongest "
        f"years by the older ONI. Among all {n_pairs} pairs it is at place {oni_place_a} by the p-value of test A, "
        f"counted from the largest, and at place {oni_place_b} by the correlation of test B, counted from the "
        "smallest. It is close to the worst case for the result and not a typical pair.",
        f"- Together: the result holds for most sets of {len(YEARS) - 2} years. It fails mostly when "
        f"{label(often[0])} or {label(often[1])} is among the removed years ({with_often} of the "
        f"{int(failed.sum())} pairs that fail)."
        + ("" if passed(results["no_strong"]) else
           f" The {len(YEARS) - len(strong)} years without the {len(strong)} strong El Niño years do not show it. "
           "The data cannot tell whether this is because the arrival of swell shifts only in strong episodes, or "
           "because a few unusual years carry the result."),
    ]
    lines = [
        "# El Niño in depth: where swell arrives",
        "",
        "Question: does El Niño shift where swell arrives, and which source regions drive that shift? This step "
        "covers the first half only.",
        "",
        f"The edges of step 6 stay fixed. The link measure of every edge is counted again in each of the {len(YEARS)} "
        f"years from July to June, {label(YEARS[0])} to {label(YEARS[-1])}, with the counting of step 15 "
        f"(largest difference to the link measure of the network {counted['largest']:.1e}). The measure is the "
        "in-strength of a node in a year, the sum of the link measure over the edges into it. The index is the RONI "
        "of NOAA for the season November to January, one number per year. Methods: `src/elnino.py`.",
        "",
        "## What came before",
        "",
        "This run is not an independent test. Exploratory checks came first, and the tests of this step were chosen "
        "after seeing their results:",
        "",
        "- Step 15 compared El Niño with La Niña years as two classes. Its map of the in-strength differed as a "
        "whole (p 0.007).",
        "- On 7 December 2026 temporary scripts, which were not kept, used the RONI as a number and a prediction "
        "with one year left out, on both networks. They gave: map of the in-strength p 0.009, prediction r 0.63 "
        "(p 0.009), strict network r 0.50 (p 0.042), and the map without 2015/16 and 2023/24 p 0.072.",
        "",
        "This step confirms these results with code that is kept and tested, and makes them reproducible. A p-value "
        "below shows that the result is unlikely for years without a link to the index. It does not count as a "
        "test of a question that was asked before any look at the data.",
        "",
        "## The rule, fixed before this run",
        "",
        f"It is a finding when test A and test B both have a p-value of {E.LIMIT:g} or less in the network, and both "
        "also in the strict network. The result is reported either way. Only these two runs decide. The other "
        "runs are checks and do not change the verdict.",
        "",
        f"- Test A: correlation (Pearson) of in-strength and index at every node. The share of the nodes with a "
        f"p-value of {E.LIMIT:g} or less is compared with the same share in maps with the index in random order of "
        "the years.",
        "- Test B: each year is left out in turn, the pattern is fitted on the other years, and the index of the "
        "left-out year is predicted from its map. The result is the correlation of predicted and real index. The "
        "p-value repeats the whole procedure for every shuffled index and is one-sided.",
        f"- Shuffles: {E.DECIDING_SHUFFLES:,} for the network and the strict network, {E.N_SHUFFLES} for the "
        f"checks. Seed {E.SEED}.",
        "",
        "## Number of shuffles",
        "",
        f"The first run of this step used {E.N_SHUFFLES} shuffles for every run. In it the strict network passed "
        "close to the limit. A p-value from shuffles is itself uncertain: near 0.05 it varies by about "
        f"{2 * np.sqrt(0.05 * 0.95 / (E.N_SHUFFLES + 1)):.3f} up or down with {E.N_SHUFFLES} shuffles, and by "
        f"about {2 * np.sqrt(0.05 * 0.95 / (E.DECIDING_SHUFFLES + 1)):.3f} with {E.DECIDING_SHUFFLES:,}. After the "
        f"first run the number was therefore raised to {E.DECIDING_SHUFFLES:,} for the two runs that decide the "
        "verdict. The rule and the tests are as before, and the verdict below is that of the new p-values, "
        "whatever it is.",
        "",
        f"First run, {E.N_SHUFFLES} shuffles: network A p {p(first_run['main'], 'p_map')} and B p "
        f"{p(first_run['main'], 'p_prediction')}, strict network A p {p(first_run['strict'], 'p_map')} and B p "
        f"{p(first_run['strict'], 'p_prediction')}.",
        "",
        "## Verdict",
        "",
        f"- Network: {verdict('main')}.",
        f"- Strict network: {verdict('strict')}.",
        "",
        ("**By the rule this is a finding:** the map of the in-strength is linked to the El Niño index of the year, "
         "in the network and in the strict network." if finding else
         "**By the rule this is not a finding:** the four tests of the network and the strict network do not all "
         f"have a p-value of {E.LIMIT:g} or less."),
        "",
        "## What the finding rests on",
        "",
        *rests_on,
        "",
        "## All runs",
        "",
        "The number behind a year is its RONI of November to January.",
        "",
        "| Run | Shuffles | Years | Nodes | Nodes with p of 0.05 or less | Shuffled maps, mean | Shuffled maps, 95th percentile | "
        "A: p of the map | B: r of predicted and real index | B: p | Same map as the main run |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for key, name, _, use_years, use_nodes, _ in runs:
        r = results[key]
        lines.append(f"| {name} | {r['n_shuffles']:,} | {use_years.sum()} | {use_nodes.sum():,} | {100 * r['share']:.1f}% | "
                     f"{100 * r['share_shuffled']:.1f}% | {100 * r['share_95']:.1f}% | {p(r, 'p_map')} | "
                     f"{r['r_prediction']:+.2f} | {p(r, 'p_prediction')} | "
                     f"{'' if key == 'main' else f'{same_map(key, use_nodes):.2f}'} |")
    lines += [
        "",
        "The last column is the correlation, over the nodes, between the map of correlations of the run and that "
        f"of the main run. It is a description. The strict network holds {100 * strict_share:.0f}% of the edges of "
        "the network, so its map is similar by construction.",
        "",
        "## What the checks show",
        "",
        f"- Nodes with at least {E.MIN_YEAR_EVENTS} events in every year ({enough.sum():,} of {len(ids):,}): "
        f"{verdict('enough')}.",
        *(f"- {names[key]}: {verdict(key)}." for key in strong_keys),
        f"- Straight line over the years removed: {verdict('detrend')}.",
        "",
        "The p-values of the checks are not adjusted for their number. They show what the result depends on and are "
        "not tests of their own.",
        "",
        "## Every pair of years removed (description, no test)",
        "",
        f"The runs above remove years that were picked by hand. Here each of the {n_pairs} pairs of years is removed "
        f"in turn, and tests A and B run on the other {len(YEARS) - 2} years of the network, with "
        f"{E.PAIR_SHUFFLES} shuffles per pair instead of {E.N_SHUFFLES}. The smallest possible p-value is then "
        f"{1 / (E.PAIR_SHUFFLES + 1):g}, and a p-value near {E.LIMIT:g} can fall on either side of the limit.",
        "",
        f"- {int(pairs['passed'].sum())} of {n_pairs} pairs pass both tests. Test A passes for "
        f"{int((pairs['p_map'] <= E.LIMIT).sum())} pairs and test B for "
        f"{int((pairs['p_prediction'] <= E.LIMIT).sum())}.",
        f"- Of the {int(failed.sum())} pairs that do not pass both, "
        + ", ".join(f"{contains(int((failed & (pair_years == y).any(1)).sum()))} {label(y)}" for y in strong)
        + f". Each year is part of {len(YEARS) - 1} pairs.",
        *(f"- {label(a)} and {label(b)}, {why}: A p {pp(pairs['p_map'][k])} (place {place_a} of {n_pairs}, counted "
          f"from the largest p), B r {pairs['r_prediction'][k]:+.2f} with p {pp(pairs['p_prediction'][k])} (place "
          f"{place_b} of {n_pairs}, counted from the smallest r)."
          for (a, b), why in (((first, third), "the two strongest by the ONI"),
                              ((first, second), "the two strongest by the RONI"))
          for k, place_a, place_b in [pair_place(a, b)]),
        "- Pairs with the same value share a place.",
        f"- Median over all pairs: A p {np.median(pairs['p_map']):.3f}, B r {np.median(pairs['r_prediction']):+.2f}.",
        "",
        "The ten pairs with the lowest correlation of predicted and real index:",
        "",
        "| Years removed | Nodes with p of 0.05 or less | A: p of the map | B: r | B: p |",
        "|---|---|---|---|---|",
        *(f"| {label(pair_years[k, 0])} and {label(pair_years[k, 1])} | {100 * pairs['share'][k]:.1f}% | "
          f"{pp(pairs['p_map'][k])} | {pairs['r_prediction'][k]:+.2f} | {pp(pairs['p_prediction'][k])} |"
          for k in worst),
        "",
        "## Predicted and real index",
        "",
        "The index of each year, predicted from the map of that year with the pattern of the other 19 years.",
        "",
        "| Year | RONI, November to January | Predicted, network | Predicted, strict network |",
        "|---|---|---|---|",
        *(f"| {label(y)} | {index[k]:+.1f} | {main_run['predicted'][k]:+.2f} | {strict_run['predicted'][k]:+.2f} |"
          for k, y in enumerate(YEARS)),
        "",
        "## Where the nodes change (description, no test)",
        "",
        "A positive correlation means a higher in-strength in years with a higher index, towards El Niño. Network:",
        "",
        *region_head,
        *region_rows(main_run, groups),
        "",
        "Strict network:",
        "",
        *region_head,
        *region_rows(strict_run, groups),
        "",
        "These numbers describe the map. The regions were not tested one by one, and about 5% of the nodes of any "
        "region have a p-value of 0.05 or less by chance.",
        "",
        "## Limits",
        "",
        "- The tests were chosen after the exploratory checks named above. This run confirms and reproduces them.",
        f"- The result does not show that the shift grows with the strength of El Niño. The strongest year "
        f"{label(first)} is predicted at {main_run['predicted'][YEARS == first][0]:+.2f} for a real "
        f"{index[YEARS == first][0]:.1f} (strict network {strict_run['predicted'][YEARS == first][0]:+.2f}). The "
        "predicted and the real index go up and down together over the years, which is what the correlation of "
        "test B measures. The size of the predicted value says little.",
        "- The edges and their windows come from all 20 years. The left-out year of test B took part in finding "
        "them, so it is not fully unseen. The pattern and the scaling of the nodes are fitted without it.",
        "- The in-strength measures how reliably swell from the known sources arrives at a node, not how much swell "
        "arrives or how high it is. The link measure is divided by the number of events, so a year with more events "
        "does not have a higher in-strength for that reason alone.",
        f"- {len(YEARS)} years are few, and the few strong El Niño years carry much of the spread of the index. "
        "The section on what the finding rests on shows how much.",
        f"- Nodes without variation: {main_run['flat']} in the network and {strict_run['flat']} in the strict "
        f"network have the same in-strength in every year ({always_zero[0]} and {always_zero[1]} of them have 0 in "
        "every year: no edge leads into them, or none of their edges has a match). They get the correlation 0 and "
        "the p-value 1 and stay in the count of the nodes. In test B a node without variation in the 19 other years is left out of that fit.",
        f"- Nodes without events in a year: the in-strength is then 0, because no edge has a match. This is the "
        f"case for {node_years_without_events:,} of {year_events[ids].size:,} pairs of node and year, at "
        f"{nodes_with_such_a_year:,} of {len(ids):,} tested nodes. These zeros stay in. The check on nodes with at "
        f"least {E.MIN_YEAR_EVENTS} events in every year shows the result without them.",
        "- An edge whose source has no event in a year also counts 0 in that year.",
        "- This step does not say which source regions drive a shift. That is the second half of the question.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "16_el_nino_summary.md").write_text(text)
    print(text)

    # ---- figure ------------------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(15, 5))
    for ax, result, title in ((axes[0], main_run, "network"), (axes[1], strict_run, "strict network")):
        values = np.full(n_nodes, np.nan)
        values[ids] = result["r"]
        mesh = draw_map(ax, masks, values, f"In-strength and RONI per year, {title} (A: p {p(result, 'p_map')}, "
                        f"B: r {result['r_prediction']:.2f}, p {p(result, 'p_prediction')})",
                        cmap="RdBu_r", vmin=-0.8, vmax=0.8)
        changed = ids[result["p_node"] <= E.LIMIT]
        ax.scatter(lon[changed], lat[changed], s=3, c="black", linewidths=0)
        ax.title.set_fontsize(10)
        fig.colorbar(mesh, ax=ax, shrink=0.8, label="correlation (dots: p of the node 0.05 or less)")
    axes[0].set_ylabel("latitude (degrees north)")
    fig.tight_layout()
    fig.savefig(RESULTS / "16_el_nino_map.png", dpi=110)
    plt.close(fig)
    print("Written: results/16_el_nino_summary.md and 16_el_nino_map.png")


if __name__ == "__main__":
    main()
