#!/usr/bin/env python3
"""
Step 18: El Niño in depth, second half.

Step 16 found that the in-strength in the tropics changes with the El Niño
index, with opposite signs in the centre (180 to 240 E) and in the far east
(from 240 E). This step asks through which sources that change comes.

The in-strength of a node is a sum over its edges, so it can be split by
where the edges start: north of 20 N, in the tropics, or south of 20 S. For
each of the two targets and each year this gives three numbers, the mean over
the nodes of the target. These are six series of 20 years. Each is correlated
with the RONI of the season November to January, and tested by shuffling the
years. The p-values are adjusted over the six series (Benjamini and
Hochberg). The method is explained in `src/elnino.py`.

How much of the change a band gives: the slope of a series on the index is
its change per unit of RONI. The slopes of the three bands of a target add up
to the slope of its whole in-strength, so each band has a share of the
change. It is shown next to the usual share of the band, its share of the
mean in-strength. A band that gives most of the swell would also give most of
the change. The comparison shows whether it gives more than that.

A source is the cell where an edge starts, an upstream cell, and not the
place where the swell was made. The step shows through which band the change
comes. It does not show what causes it.

The rule was fixed before the run. An exploratory check pointed to northern
sources for the centre and to southern sources for the far east. This counts
as reproduced when the series from the north into the centre has a positive
correlation and the series from the south into the far east a negative one,
both with an adjusted p-value of 0.05 or less in the network and with the
same sign in the strict network. The p-values of the strict network and the
runs without 2015/16 and 2023/24 are reported and do not decide.

Usage, from the repository root:
  python pipeline/18_el_nino_sources.py

Writes:
  results/18_el_nino_sources_summary.md    the rule, the verdict per target, the tables, the checks and the limits
  results/18_el_nino_sources.csv           the six series per year, for the network and the strict network
  results/18_el_nino_sources.png           every series against the index

Needs steps 4 and 6. Runs for about 15 seconds and needs about 1.5 GB of memory.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import elnino as E  # noqa: E402
from src import enso  # noqa: E402
from src import slices as T  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.links import latitude_band  # noqa: E402

YEARS = E.YEARS
TARGETS = (f"Tropics, centre ({E.WEST_OF} to {E.FAR_EAST_FROM} E)", f"Tropics, far east (from {E.FAR_EAST_FROM} E)")
SHORT = ("centre", "far east")
N_BANDS = len(E.SOURCE_BANDS)
# the series that the exploratory check pointed to: position among the six and expected sign
EXPECTED = ((0 * N_BANDS + 0, 1),       # into the centre from north of 20 N: rises with the index
            (1 * N_BANDS + 2, -1))      # into the far east from south of 20 S: falls with the index
ONI_PAIR = (2015, 2023)                 # left out in the checks: the two strongest El Niño years by the older ONI
STREAM = {"main": 2000, "strict": 2001, "no_first": 2002, "no_second": 2003, "no_both": 2004}
COLOURS = ("#1f77b4", "#2ca02c", "#d62728")


def label(year):
    """A year from July to June as text, for example 2015/16."""
    return f"{year}/{(year + 1) % 100:02d}"


def p_text(result, value):
    """A p-value as text. A value at the limit of the shuffles is written as "at most"."""
    return T.p_text(value, result["n_shuffles"], digits=4)


def percent(value):
    """A share as text. Without a sum to divide by there is no share."""
    return f"{100 * value:.0f}%" if np.isfinite(value) else "none"


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    try:
        counted = E.load_year_counts()
    except ValueError as error:
        sys.exit(str(error))
    nodes, edges, matched, year_events = (counted[key] for key in ("nodes", "edges", "matched", "year_events"))
    n_nodes = len(nodes)
    lat, lon, tested = nodes.latitude.to_numpy(), nodes.longitude.to_numpy(), nodes.tested.to_numpy(bool)
    src, tgt = edges.source.to_numpy(np.int64), edges.target.to_numpy(np.int64)
    strict_edges = edges.pass_period.to_numpy(bool)
    index = enso.year_index(YEARS)
    if sorted(int(y) for y in YEARS[np.argsort(-enso.year_index(YEARS, enso.ONI))[:2]]) != sorted(ONI_PAIR):
        sys.exit("The two strongest El Niño years by the ONI are not the ones that the checks were written for.")

    # ---- the six series ----------------------------------------------------------------------------
    band = latitude_band(lat)
    _, centre, far_east = E.tropical_sectors(lat, lon)
    regions = [np.flatnonzero(region & tested) for region in (centre, far_east)]

    def six(keep=None):
        """Years x 6: the three source bands of the centre, then those of the far east."""
        return np.concatenate([E.band_series(matched, year_events, src, tgt, band, region, n_nodes, keep)
                               for region in regions], axis=1)

    series = {"network": six(), "strict network": six(strict_edges)}
    n_edges = {name: np.array([[int((np.isin(tgt, region) & (band[src] == b) & keep).sum()) for b in range(N_BANDS)]
                               for region in regions])
               for name, keep in (("network", np.ones(len(edges), bool)), ("strict network", strict_edges))}

    # ---- the runs ----------------------------------------------------------------------------------
    first, second = ONI_PAIR
    runs = [    # key, name, series, years
        ("main", "Network", series["network"], np.ones(len(YEARS), bool)),
        ("strict", "Strict network", series["strict network"], np.ones(len(YEARS), bool)),
        ("no_first", f"Network without {label(first)}", series["network"], YEARS != first),
        ("no_second", f"Network without {label(second)}", series["network"], YEARS != second),
        ("no_both", f"Network without {label(first)} and {label(second)}", series["network"],
         ~np.isin(YEARS, ONI_PAIR)),
    ]
    results = {key: E.series_tests(values[use], index[use], rng=np.random.default_rng([E.SEED, STREAM[key]]))
               for key, _, values, use in runs}
    main_run, strict_run = results["main"], results["strict"]
    reproduced = E.is_reproduced(main_run, strict_run, EXPECTED)

    def parts(result, values, target):
        """Per band of one target: position, usual share and share of the change."""
        k = np.arange(target * N_BANDS, (target + 1) * N_BANDS)
        return k, E.shares(values[:, k].mean(0)), E.shares(result["slope"][k])

    # ---- summary -----------------------------------------------------------------------------------
    def verdict(target):
        """One sentence on the expected series of a target, and one on the other bands."""
        (k, sign), = [(k, s) for k, s in EXPECTED if k // N_BANDS == target]
        positions, usual, change = parts(main_run, series["network"], target)
        _, usual_strict, change_strict = parts(strict_run, series["strict network"], target)
        b = k % N_BANDS
        ok = np.sign(main_run["r"][k]) == sign and main_run["adjusted"][k] <= E.LIMIT
        same = np.sign(strict_run["r"][k]) == sign
        total = main_run["slope"][positions].sum()
        held = ", ".join([
            "expected sign" if np.sign(main_run["r"][k]) == sign else "sign against the expectation",
            f"adjusted p {'at or below' if main_run['adjusted'][k] <= E.LIMIT else 'above'} {E.LIMIT:g}",
            "same sign in the strict network" if same else "other sign in the strict network"])
        text = (f"**{TARGETS[target]}:** with a higher index the in-strength {'rises' if total > 0 else 'falls'} "
                f"({total:+.2f} per unit of RONI), and "
                + ("this change comes through the sources " if ok and same else
                   "the rule is not met for the sources ")
                + f"{E.SOURCE_BANDS[b]} ({held}): r {main_run['r'][k]:+.2f}, adjusted p "
                f"{p_text(main_run, main_run['adjusted'][k])}, {percent(change[b])} of the change against "
                f"{percent(usual[b])} of the usual in-strength (strict network: r {strict_run['r'][k]:+.2f}, "
                f"adjusted p {p_text(strict_run, strict_run['adjusted'][k])}, {percent(change_strict[b])} of the "
                f"change against {percent(usual_strict[b])}).")
        others = [f"{E.SOURCE_BANDS[o]} {percent(change[o])} of the change against {percent(usual[o])} "
                  f"(r {main_run['r'][positions[o]]:+.2f}, adjusted p "
                  f"{p_text(main_run, main_run['adjusted'][positions[o]])})" for o in range(N_BANDS) if o != b]
        return text + " The other bands: " + "; ".join(others) + "."

    signs_fit = all(np.sign(run["r"][k]) == sign for run in (main_run, strict_run) for k, sign in EXPECTED)
    smallest = float(main_run["adjusted"].min())
    more = all(parts(run, series[name], k // N_BANDS)[2][k % N_BANDS] > parts(run, series[name], k // N_BANDS)[1][k % N_BANDS]
               for run, name in ((main_run, "network"), (strict_run, "strict network")) for k, _ in EXPECTED)
    if reproduced:
        closing = ("Both expected series pass the rule. The change of each target comes mostly through the band that "
                   "the exploratory check pointed to.")
    elif signs_fit:
        closing = ("Both expected series have the sign of the exploratory check, in the network and in the strict "
                   "network" + (", and each gives a larger share of the change than its usual share" if more else "")
                   + ". After the adjustment "
                   f"for six series no series is at or below {E.LIMIT:g} (smallest adjusted p "
                   f"{p_text(main_run, smallest)}). The direction of the exploratory check is seen again, and the "
                   "evidence from 20 years is too weak to count it as reproduced.")
    else:
        closing = "At least one expected series has the sign against the exploratory check."

    def table(key, name):
        result, values = results[key], series[name]
        lines = ["| Target | Sources | Edges | Mean in-strength | Usual share | r with the RONI | p | Adjusted p | "
                 "Change per unit of RONI | Share of the change |", "|---|---|---|---|---|---|---|---|---|---|"]
        for target in range(len(TARGETS)):
            positions, usual, change = parts(result, values, target)
            for b, k in enumerate(positions):
                bold = "**" if result["adjusted"][k] <= E.LIMIT else ""
                lines.append(f"| {SHORT[target]} | {E.SOURCE_BANDS[b]} | {n_edges[name][target, b]:,} | "
                             f"{values[:, k].mean():.2f} | {percent(usual[b])} | {result['r'][k]:+.2f} | "
                             f"{p_text(result, result['p'][k])} | {bold}{p_text(result, result['adjusted'][k])}{bold} "
                             f"| {result['slope'][k]:+.3f} | {percent(change[b])} |")
            whole = values[:, positions].sum(1)
            lines.append(f"| {SHORT[target]} | all | {n_edges[name][target].sum():,} | {whole.mean():.2f} | 100% | "
                         f"{np.corrcoef(whole, index)[0, 1]:+.2f} | not tested | | "
                         f"{result['slope'][positions].sum():+.3f} | 100% |")
        return lines

    names = [f"{SHORT[t]} from {E.SOURCE_BANDS[b]}" for t in range(len(TARGETS)) for b in range(N_BANDS)]
    lines = [
        "# El Niño in depth: through which sources the change comes",
        "",
        "Question: does El Niño shift where swell arrives, and which source regions drive that shift? Step 16 "
        "covered the first half. This step covers the second: it splits the in-strength of two target regions by "
        "where their sources lie.",
        "",
        f"Targets, as in step 16: the tested nodes of the tropics (20 S to 20 N) from {E.WEST_OF} to "
        f"{E.FAR_EAST_FROM} E ({len(regions[0])} nodes, centre) and from {E.FAR_EAST_FROM} E ({len(regions[1])} "
        "nodes, far east). For each target and each of the 20 years from July to June, the in-strength is split by "
        "the band in which its edges start: north of 20 N, tropics, south of 20 S. Each number is the mean over the "
        "nodes of the target. The six series are correlated with the RONI of November to January. Methods: "
        "`src/elnino.py`.",
        "",
        "## Wording",
        "",
        "A source is the cell in which an edge starts. It is an upstream cell, and the swell can have been made "
        "further away. This summary therefore says through which source band a change comes. It does not say which "
        "region causes or drives it.",
        "",
        "## What came before",
        "",
        "This is not an independent test.",
        "",
        "- The two target regions were chosen after seeing the map of step 16, because the correlation there has "
        "opposite signs in the two.",
        "- An exploratory check on 7 December 2026, with temporary scripts that were not kept, pointed to northern "
        "sources for the centre and to southern sources for the far east.",
        "",
        "This step describes the split and reproduces that check with code that is kept and tested.",
        "",
        "## The rule, fixed before this run",
        "",
        f"The exploratory result counts as reproduced when the series from {E.SOURCE_BANDS[0]} into the centre has a "
        f"positive correlation with the index, and the series from {E.SOURCE_BANDS[2]} into the far east a negative "
        f"one, both with an adjusted p-value of {E.LIMIT:g} or less in the network, and both with the same sign in "
        "the strict network. The p-values of the strict network and the runs without single years are reported and "
        "do not decide.",
        "",
        f"- p-values: two-sided, from {E.SERIES_SHUFFLES:,} shuffles of the years, the same shuffles for all six "
        f"series of a run. Adjusted with Benjamini and Hochberg over the six. Seed {E.SEED}.",
        "",
        "## Verdict",
        "",
        ("**By the rule the exploratory result is reproduced.**" if reproduced
         else "**By the rule the exploratory result is not reproduced.**"),
        "",
        f"- {verdict(0)}",
        f"- {verdict(1)}",
        "",
        closing,
        "",
        "The share of the change is the slope of the band divided by the sum of the three slopes of the target. "
        "The usual share is the mean in-strength of the band divided by that of the target. A share above 100% or "
        "below 0% means that the bands change in opposite directions.",
        "",
        "## Network",
        "",
        "Bold: adjusted p of 0.05 or less. Edges are the edges from the band into the nodes of the target.",
        "",
        *table("main", "network"),
        "",
        "## Strict network",
        "",
        *table("strict", "strict network"),
        "",
        "## Without 2015/16 and 2023/24",
        "",
        f"{label(first)} and {label(second)} are the two strongest El Niño years by the older ONI. By the RONI of "
        f"November to January the strongest are {label(first)} ({index[YEARS == first][0]:.1f}) and 2009/10 "
        f"({index[YEARS == 2009][0]:.1f}), and {label(second)} has {index[YEARS == second][0]:.1f}. Step 16 found "
        "that its result is weakest without this pair, so the same runs are shown here. Each cell holds the "
        "correlation and, in brackets, the p-value adjusted over the six series of the run.",
        "",
        "| Series | " + " | ".join(name for _, name, _, _ in runs) + " |",
        "|---|" + "---|" * len(runs),
        *(f"| {names[k]} | " + " | ".join(
            f"{results[key]['r'][k]:+.2f} ({p_text(results[key], results[key]['adjusted'][k])})"
            for key, *_ in runs) + " |" for k in range(len(names))),
        "",
        "Share of the change of each target that each band gives in these runs:",
        "",
        "| Series | " + " | ".join(name for _, name, _, _ in runs) + " |",
        "|---|" + "---|" * len(runs),
        *(f"| {names[k]} | " + " | ".join(
            percent(parts(results[key], values[use], k // N_BANDS)[2][k % N_BANDS]) for key, _, values, use in runs)
          + " |" for k in range(len(names))),
        "",
        "## Limits",
        "",
        "- The targets were chosen after seeing the map of step 16, and the expected bands after the exploratory "
        "check. This run describes and reproduces. It is not an independent test.",
        "- A source band says where the edges start. The swell can come from further upstream, and a storm that "
        "moves along a track gives edges of its own (see the limit on moving storms in step 6). The strict network "
        "removes part of these edges.",
        "- The tropical band holds the targets themselves and the edges between neighbouring tropical nodes.",
        "- The network has no source across the equator at some coasts (step 11), and far sources are missing in "
        "general. A band with few edges into a target can still matter for the real swell.",
        "- The in-strength measures how reliably swell from the known sources arrives, not how much swell arrives.",
        "- The slope is a straight line through 20 years. Step 16 showed that its result does not prove a shift "
        "that grows with the strength of El Niño, and the same holds here.",
        "- 20 years are few. The runs without 2015/16 and 2023/24 show how much the result rests on them.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "18_el_nino_sources_summary.md").write_text(text)
    print(text)

    rows = [{"year": label(y), "roni_ndj": index[t], "network": name, "target": SHORT[k // N_BANDS],
             "sources": E.SOURCE_BANDS[k % N_BANDS], "in_strength": values[t, k]}
            for name, values in series.items() for k in range(len(names)) for t, y in enumerate(YEARS)]
    pd.DataFrame(rows).to_csv(RESULTS / "18_el_nino_sources.csv", index=False, float_format="%.5g",
                              lineterminator="\n")

    # ---- figure ------------------------------------------------------------------------------------
    fig, axes = plt.subplots(len(TARGETS), 2, figsize=(13, 8.5), sharex=True)
    marked = np.isin(YEARS, ONI_PAIR)
    for column, (key, name) in enumerate((("main", "network"), ("strict", "strict network"))):
        result, values = results[key], series[name]
        for target in range(len(TARGETS)):
            ax = axes[target, column]
            for b in range(N_BANDS):
                k = target * N_BANDS + b
                y = values[:, k]
                ax.scatter(index, y, s=22, color=COLOURS[b],
                           label=f"{E.SOURCE_BANDS[b]}: r {result['r'][k]:+.2f}, adjusted p "
                                 f"{p_text(result, result['adjusted'][k])}")
                ax.scatter(index[marked], y[marked], s=90, facecolors="none", edgecolors="black", linewidths=0.9)
                line = np.array([index.min(), index.max()])
                ax.plot(line, y.mean() + result["slope"][k] * (line - index.mean()), color=COLOURS[b], linewidth=1)
            ax.set_title(f"{TARGETS[target]}, {name}", loc="left", fontsize=10)
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8, title="sources (circled: 2015/16 and 2023/24)", title_fontsize=8)
            if column == 0:
                ax.set_ylabel("in-strength per node (sum of q)")
    for ax in axes[-1]:
        ax.set_xlabel("RONI, November to January")
    fig.tight_layout()
    fig.savefig(RESULTS / "18_el_nino_sources.png", dpi=110)
    plt.close(fig)
    print("Written: results/18_el_nino_sources_summary.md, 18_el_nino_sources.csv and 18_el_nino_sources.png")


if __name__ == "__main__":
    main()
