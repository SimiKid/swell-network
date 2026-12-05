#!/usr/bin/env python3
"""
Step 9: the network against three null models (Milestone 7, first half).

Asks which properties of the swell network are more than chance. Three kinds
of random networks are drawn, each keeping more of the real network than the
one before (`src/nullmodels.py`):
- random network: the number of nodes and edges,
- configuration model: the out- and in-degree of every node,
- distance model: the out-degree of every node and the chance of an edge at
  every distance.
On each random network the step computes the same numbers as on the real one
and reports the mean, the range and the z-score of the real value.

The numbers compared:
- reciprocity and clustering coefficient (`src/measures.py`),
- the share of the edges that point towards the equator (the target lies
  nearer to the equator than the source) and the share that point east.
  Swell leaves the storm belts towards the equator, and the storms of the
  mid-latitudes send it east, so both shares should lie above the half that
  a network without directions gives,
- the median length of an edge,
- the rank correlation of out-degree and in-degree.

The random draws start from the fixed seed `src.nullmodels.SEED`, so every
laptop gets the same numbers.

Usage, from the repository root:
  python pipeline/09_null_models.py

Writes:
  results/09_null_model_summary.md     real value, mean and range of the random networks, z-score
  results/09_null_models.csv           one row per random network with its numbers
  results/09_null_models.png           the real values against the random networks
  results/09_edge_share_by_distance.png   chance of an edge by distance, the property that the distance model keeps

Needs step 6. Runs for about 3 minutes and needs about 3 GB of memory.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import measures as M  # noqa: E402
from src import nullmodels as N  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.network import load_network  # noqa: E402

N_SAMPLES = 20          # random networks per model
MODELS = ("random network", "configuration model", "distance model")
# column, name in the summary, number format
STATISTICS = (
    ("reciprocity", "Reciprocity", "{:.4f}"),
    ("clustering", "Clustering coefficient", "{:.4f}"),
    ("equatorward", "Edges towards the equator", "{:.3f}"),
    ("eastward", "Edges towards the east", "{:.3f}"),
    ("median_km", "Median edge length (km)", "{:,.0f}"),
    ("degree_correlation", "Rank correlation of out- and in-degree", "{:.3f}"),
)


def statistics(s, t, n, lat, lon, distance):
    """The numbers of one network, real or random. Node ids are positions among the tested nodes."""
    out_deg, in_deg = M.degrees(s, t, n)
    moves = np.abs(lat[t]) != np.abs(lat[s])            # edges along a latitude point neither way
    turns = lon[t] != lon[s]
    return {
        "reciprocity": M.reciprocity(s, t, n),
        "clustering": float(M.clustering(s, t, n).mean()),
        "equatorward": float((np.abs(lat[t]) < np.abs(lat[s]))[moves].mean()),
        "eastward": float((lon[t] > lon[s])[turns].mean()),
        "median_km": float(np.median(distance[s, t])),
        "degree_correlation": float(spearmanr(out_deg, in_deg).statistic),
    }


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    edges, nodes = load_network()
    idx = np.flatnonzero(nodes.tested.to_numpy(bool))
    n = len(idx)
    compact = np.full(len(nodes), -1)
    compact[idx] = np.arange(n)
    lat, lon = nodes.latitude.to_numpy()[idx], nodes.longitude.to_numpy()[idx]
    distance = gc_km(lat[:, None], lon[:, None], lat[None, :], lon[None, :])
    networks = {"network": edges, "strict network": edges[edges.pass_period]}

    rows, real, shares = [], {}, {}
    for k, (name, e) in enumerate(networks.items()):
        s, t = compact[e.source.to_numpy()], compact[e.target.to_numpy()]
        real[name] = statistics(s, t, n, lat, lon, distance)
        out_deg = np.bincount(s, minlength=n)
        shares[name] = N.edge_share_by_distance(s, t, distance)
        rng = np.random.default_rng([N.SEED, k])        # one stream of random numbers per network
        for sample in range(N_SAMPLES):
            drawn = {
                "random network": N.random_network(n, len(s), rng),
                "configuration model": N.swap_edges(s, t, n, rng)[:2],
                "distance model": N.distance_network(out_deg, distance, shares[name], rng),
            }
            for model, (rs, rt) in drawn.items():
                rows.append({"network": name, "model": model, "sample": sample, "edges": len(rs),
                             **statistics(rs, rt, n, lat, lon, distance)})
            print(f"{name}: random networks {sample + 1} of {N_SAMPLES}", flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / "09_null_models.csv", index=False, float_format="%.6g")

    lines = [
        "# The network against three null models",
        "",
        f"{N_SAMPLES} random networks per model and network, drawn from the seed {N.SEED}. Each model keeps more "
        "of the real network than the one before:",
        "",
        "- random network: the number of nodes and edges,",
        "- configuration model: the out-degree and the in-degree of every node (edge swaps, "
        f"{N.SWAPS_PER_EDGE} tried per edge),",
        "- distance model: the out-degree of every node and the share of linked pairs in every distance class "
        f"of {N.DISTANCE_CLASS_KM:g} km. It knows no directions.",
        "",
        "The z-score is the distance of the real value from the mean of the random networks, in their standard "
        "deviations. The random networks vary little, so a small difference gives a large z-score. Read the "
        "z-score as the answer to whether the difference is chance, and the ratio as its size.",
    ]
    for name in networks:
        lines += ["", f"## {name.capitalize()}", "",
                  "| Number | Real | Model | Mean of the random networks | Range | Real over mean | z-score |",
                  "|---|---|---|---|---|---|---|"]
        for column, label, fmt in STATISTICS:
            for model in MODELS:
                values = table[(table.network == name) & (table.model == model)][column].to_numpy()
                z = N.z_score(real[name][column], values)
                # a ratio says nothing for a correlation, which can be near 0 or change its sign
                ratio = "" if column == "degree_correlation" else f"{real[name][column] / values.mean():.2f}"
                lines.append(
                    f"| {label} | {fmt.format(real[name][column])} | {model} | {fmt.format(values.mean())} | "
                    f"{fmt.format(values.min())} to {fmt.format(values.max())} | {ratio} | "
                    f"{'not defined' if np.isnan(z) else f'{z:+,.0f}'} |")

    main_real = real["network"]

    def mean_of(model, column, name="network"):
        return table[(table.network == name) & (table.model == model)][column].mean()

    lines += [
        "",
        "## Reading",
        "",
        f"- Clustering: {main_real['clustering']:.3f} in the network, {mean_of('random network', 'clustering'):.3f} "
        f"in the random network, {mean_of('configuration model', 'clustering'):.3f} in the configuration model "
        f"and {mean_of('distance model', 'clustering'):.3f} in the distance model. The distance model reaches "
        f"{100 * mean_of('distance model', 'clustering') / main_real['clustering']:.0f}% of the real value "
        f"({100 * mean_of('distance model', 'clustering', 'strict network') / real['strict network']['clustering']:.0f}% "
        "in the strict network). Most of the clustering is geography, and a part of it is not.",
        f"- Reciprocity: {main_real['reciprocity']:.3f} in the network and "
        f"{mean_of('distance model', 'reciprocity'):.3f} in the distance model, where near nodes are often "
        "linked in both directions. Geography alone would give "
        f"{mean_of('distance model', 'reciprocity') / main_real['reciprocity']:.0f} times as many two-way pairs "
        "as the network has.",
        f"- Direction: {100 * main_real['equatorward']:.0f}% of the edges point towards the equator and "
        f"{100 * main_real['eastward']:.0f}% towards the east. The distance model gives "
        f"{100 * mean_of('distance model', 'equatorward'):.0f}% and {100 * mean_of('distance model', 'eastward'):.0f}%. "
        "The values of the models are not exactly 50%, because the shape of the ocean and the out-degrees that "
        "the models keep favour some directions.",
        f"- Edge length: the median is {main_real['median_km']:,.0f} km in the network, "
        f"{mean_of('distance model', 'median_km'):,.0f} km in the distance model, which keeps it by design, and "
        f"{mean_of('random network', 'median_km'):,.0f} km in the random network.",
        f"- The configuration model carried out {100 * np.mean(swap_rate(networks, compact, n)):.0f}% of the "
        "swaps that it tried. The others would have given an edge from a node to itself, an edge that exists "
        "already, or an edge that another swap of the same round creates.",
        "- The configuration model keeps the degrees, so it keeps the correlation of out- and in-degree by "
        "design. In the distance model the correlation is positive: without directions a node with many near "
        "nodes sends to many and receives from many. The negative value of the network is therefore a result of "
        "the directions and not of the map.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "09_null_model_summary.md").write_text(text)
    print(text)

    # ---- figure: real values against the random networks -----------------------------------------
    fig, axes = plt.subplots(2, 3, figsize=(14, 7))
    colours = {"random network": "#7f7f7f", "configuration model": "#ff7f0e", "distance model": "#2ca02c"}
    for ax, (column, label, _) in zip(axes.ravel(), STATISTICS):
        for x, name in enumerate(networks):
            for dx, model in zip((-0.25, 0.0, 0.25), MODELS):
                values = table[(table.network == name) & (table.model == model)][column]
                ax.scatter(np.full(len(values), x + dx), values, s=14, color=colours[model], alpha=0.6,
                           label=model if x == 0 else None)
            ax.hlines(real[name][column], x - 0.4, x + 0.4, color="#d62728", lw=2,
                      label="real value" if x == 0 else None)
        ax.set_xticks(range(len(networks)), list(networks))
        ax.set_title(label, loc="left")
        ax.grid(alpha=0.3, axis="y")
    axes[0, 0].legend(fontsize=8)
    fig.savefig(RESULTS / "09_null_models.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---- figure: chance of an edge by distance ---------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for name, colour in (("network", "#1f77b4"), ("strict network", "#d62728")):
        x = (np.arange(len(shares[name])) + 0.5) * N.DISTANCE_CLASS_KM
        ax.plot(x, shares[name], color=colour, label=name)
    ax.set_xlim(0, 12000)
    ax.set_ylim(0, None)
    ax.set_xlabel("distance between two nodes (km)")
    ax.set_ylabel("share of the ordered pairs that are edges")
    ax.set_title(f"chance of an edge by distance, classes of {N.DISTANCE_CLASS_KM:g} km", loc="left")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.savefig(RESULTS / "09_edge_share_by_distance.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def swap_rate(networks, compact, n):
    """Share of the tried swaps that the configuration model carries out, per network (one draw each)."""
    rates = []
    for k, e in enumerate(networks.values()):
        rng = np.random.default_rng([N.SEED, 100 + k])
        rates.append(N.swap_edges(compact[e.source.to_numpy()], compact[e.target.to_numpy()], n, rng)[2])
    return rates


if __name__ == "__main__":
    main()
