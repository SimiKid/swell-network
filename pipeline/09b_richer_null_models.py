#!/usr/bin/env python3
"""
Step 9b: random networks that keep one more property at a time.

Step 9 compares the network with random networks that keep the degrees or the
distances. This step asks how much more a random network has to keep until it
looks like the real one, and whether it can even be better. Three models are
drawn, each keeping everything that the one before keeps (`src/nullmodels.py`):
- distance: the out-degree of every node and the chance of an edge at every
  distance (the distance model of step 9),
- + direction: also the compass direction of the edges at every distance,
- + latitude band: also the difference between sources north of 20 N, in the
  tropics and south of 20 S.
What a model adds to the one before is the part of the network that this
property explains. What the last one still misses needs the swell events of
the single cells.

Every random network goes through the same tests as the real one:
- the share of the edges of the real network that it finds,
- the numbers of step 9: the share of the edges towards the equator and the
  east, reciprocity, clustering, correlation of out- and in-degree,
- the sources of the four coasts of step 11: how many it finds, and how many
  of its own lie in the main compass sector of the coast,
- the buoys: of its edges between the nodes of two buoys, the share that
  points the way the buoys show.
Only the last test can say that a random network is better. The others
measure how close it comes to the real network, which is 100% by definition.
The buoys took no part in building any of the networks.

The outcome was known from a first trial before this step was written, so the
result is a description and not a prediction made in advance.

Usage, from the repository root:
  python pipeline/09b_richer_null_models.py

Writes:
  results/09b_richer_null_models.md    the tests for the real and the random networks
  results/09b_richer_null_models.csv   one row per random network
  results/09b_richer_null_models.png   what every kept property adds

Needs steps 3, 4 and 6. Runs for about 3 minutes and needs about 3 GB of memory.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import nullmodels as N  # noqa: E402
from src import sources as S  # noqa: E402
from src import validation as V  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.links import BANDS, latitude_band  # noqa: E402
from src.network import bearing_deg, load_network  # noqa: E402

N_SAMPLES = 20          # random networks per model
MODELS = ("distance", "+ direction", "+ latitude band")
COLOURS = {"distance": "#a9c7de", "+ direction": "#5b93bd", "+ latitude band": "#1f4e79"}
# column, name in the summary, number format
STATISTICS = (
    ("found", "Edges of the real network found", "{:.1%}"),
    ("equatorward", "Edges towards the equator", "{:.1%}"),
    ("eastward", "Edges towards the east", "{:.1%}"),
    ("reciprocity", "Reciprocity", "{:.3f}"),
    ("clustering", "Clustering coefficient", "{:.3f}"),
    ("degree_correlation", "Rank correlation of out- and in-degree", "{:.2f}"),
    ("buoy_edges", "Edges between the nodes of two buoys", "{:.0f}"),
    ("buoy_right", "of these, in the direction of the buoys", "{:.0%}"),
)


def scores(s, t, real, n, lat, lon, distance, pairs, coasts):
    """All tests of one network, real or random. `real` holds the edges of the real network."""
    out = {"found": N.edges_found(s, t, *real, n), **N.network_numbers(s, t, n, lat, lon, distance)}
    out["buoy_edges"], right = V.edges_with_the_buoys(s, t, pairs, n)
    out["buoy_right"] = right / out["buoy_edges"] if out["buoy_edges"] else np.nan
    for name, node, sector in coasts:
        mine = s[t == node]
        true = real[0][real[1] == node]
        out[f"found {name}"] = float(np.isin(true, mine).mean())
        out[f"sector {name}"] = float((S.sector_of(bearing_deg(lat[node], lon[node], lat[mine], lon[mine]))
                                       == sector).mean()) if len(mine) else np.nan
    return out


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    edges, nodes = load_network()
    idx = np.flatnonzero(nodes.tested.to_numpy(bool))
    n = len(idx)
    compact = np.full(len(nodes), -1)
    compact[idx] = np.arange(n)
    lat, lon = nodes.latitude.to_numpy()[idx], nodes.longitude.to_numpy()[idx]
    distance = gc_km(lat[:, None], lon[:, None], lat[None, :], lon[None, :])
    pairs = V.buoy_pairs()
    pairs[["node_first", "node_second"]] = compact[pairs[["node_first", "node_second"]]]

    by_distance = N.distance_classes(distance)
    by_direction = N.split_classes(by_distance, N.direction_labels(lat, lon), len(S.SECTORS))
    by_band = N.split_classes(by_direction, latitude_band(lat)[:, None], len(BANDS))
    classes = dict(zip(MODELS, (by_distance, by_direction, by_band)))

    networks = {"network": edges, "strict network": edges[edges.pass_period]}
    rows, real_scores, main_sector = [], {}, {}
    for k, (name, e) in enumerate(networks.items()):
        real = compact[e.source.to_numpy()], compact[e.target.to_numpy()]
        coasts = []
        for coast, la, lo in S.COASTS:
            node = S.coast_node(lat, lon, np.ones(n, bool), la, lo)
            src = real[0][real[1] == node]
            coasts.append((coast, node, int(np.argmax(S.bearing_sectors(lat[node], lon[node], lat[src], lon[src])))))
        main_sector[name] = {coast: S.SECTORS[sector] for coast, _, sector in coasts}
        real_scores[name] = scores(*real, real, n, lat, lon, distance, pairs, coasts)
        out_degree = np.bincount(real[0], minlength=n)
        share = {m: N.edge_share_by_class(*real, classes[m]) for m in MODELS}
        rng = np.random.default_rng([N.SEED, 200 + k])      # one stream of random numbers per network
        for sample in range(N_SAMPLES):
            for model in MODELS:
                s, t = N.class_network(out_degree, classes[model], share[model], rng)
                rows.append({"network": name, "model": model, "sample": sample, "edges": len(s),
                             **scores(s, t, real, n, lat, lon, distance, pairs, coasts)})
            print(f"{name}: random networks {sample + 1} of {N_SAMPLES}", flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / "09b_richer_null_models.csv", index=False, float_format="%.6g")

    used = pairs[pairs.lag != 0]
    lines = [
        "# Random networks that keep one more property at a time",
        "",
        f"{N_SAMPLES} random networks per model and network, drawn from the seed {N.SEED}. Every node keeps its "
        "out-degree and draws new targets. The chance of a target is the share of linked pairs of the same "
        "class in the real network. The models differ in the classes, and each keeps what the one before keeps:",
        "",
        f"- distance: classes of {N.DISTANCE_CLASS_KM:g} km (the distance model of step 9),",
        "- + direction: every distance class split into the eight compass sectors in which the target lies,",
        "- + latitude band: these classes for sources north of 20 N, in the tropics and south of 20 S.",
        "",
        "The table gives the mean of the random networks and their range in brackets. The first row is 100% for the "
        "real network by definition, so it measures how close a model comes and cannot show that it is "
        "better. The buoys took no part in building any network. Only they can show that. A first trial had "
        "shown the outcome before this step was written, so it is not a prediction made in advance.",
    ]

    def cell(name, model, column, fmt):
        v = table[(table.network == name) & (table.model == model)][column]
        return f"{fmt.format(v.mean())} ({fmt.format(v.min())} to {fmt.format(v.max())})"

    for name in networks:
        real = real_scores[name]
        lines += ["", f"## {name.capitalize()}", "", "| Test | Real | " + " | ".join(MODELS) + " |",
                  "|---|---|" + "---|" * len(MODELS)]
        for column, label, fmt in STATISTICS:
            lines.append(f"| {label} | {fmt.format(real[column])} | "
                         + " | ".join(cell(name, m, column, fmt) for m in MODELS) + " |")
        for coast, *_ in S.COASTS:
            lines.append(f"| {coast}: sources found | 100% | "
                         + " | ".join(cell(name, m, f"found {coast}", "{:.0%}") for m in MODELS) + " |")
        for coast, *_ in S.COASTS:
            lines.append(f"| {coast}: own sources in the main sector ({main_sector[name][coast]}) | "
                         f"{real[f'sector {coast}']:.0%} | "
                         + " | ".join(cell(name, m, f"sector {coast}", "{:.0%}") for m in MODELS) + " |")

    mean = table[table.network == "network"].groupby("model").mean(numeric_only=True)
    real, last = real_scores["network"], mean.loc[MODELS[-1]]
    lines += [
        "",
        "## Reading",
        "",
        "- Every property brings the random network closer to the real one in the direction of its edges. It finds "
        f"{mean.found[MODELS[0]]:.0%} of the real edges with the distance, {mean.found[MODELS[1]]:.0%} with the "
        f"direction and {mean.found[MODELS[2]]:.0%} with the latitude band. Reciprocity falls from "
        + " to ".join(f"{mean.reciprocity[m]:.3f}" for m in MODELS) + f", against {real['reciprocity']:.3f}, and the "
        "correlation of out- and in-degree from "
        + " to ".join(f"{mean.degree_correlation[m]:.2f}" for m in MODELS)
        + f", against {real['degree_correlation']:.2f}.",
        "- The clustering does not get closer: "
        + ", ".join(f"{mean.clustering[m]:.3f}" for m in MODELS) + f" in the models and {real['clustering']:.3f} in the "
        "network. The part that the distance leaves open does not come from the average direction either.",
        f"- The richest model still misses {1 - last.found:.0%} of the edges. It knows the average of a band and not the "
        "single cell, for example which coast lies in the lee of land. At eastern Australia it finds "
        f"{last['found eastern Australia']:.0%} of the sources, fewer than the distance alone "
        f"({mean['found eastern Australia'][MODELS[0]]:.0%}).",
        f"- The buoys give a direction for {len(used)} of their {len(pairs)} pairs. All "
        f"{real['buoy_edges']:.0f} edges of the real network between two buoys point the way the buoys show. The "
        f"random networks have {mean.buoy_edges.min():.0f} to {mean.buoy_edges.max():.0f} such edges in the mean, and "
        f"{mean.buoy_right[MODELS[0]]:.0%}, {mean.buoy_right[MODELS[1]]:.0%} and {mean.buoy_right[MODELS[2]]:.0%} of "
        "them point the right way. No random network is better on the test from outside "
        f"(best single draw {table[table.network == 'network'].buoy_right.max():.0%}).",
        "- The models know the real network: their chances are counted from its edges. They show how much of it a "
        "few averages describe, and not what could be known without wave data. Step 17 asks that.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "09b_richer_null_models.md").write_text(text)
    print(text)

    # ---- figure: what every kept property adds ---------------------------------------------------
    panels = (("found", "real edges found"), ("equatorward", "towards the equator"),
              ("eastward", "towards the east"), ("buoy_right", "in the direction of the buoys"))
    fig, axes = plt.subplots(1, 4, figsize=(12, 2.6), sharey=True)
    for ax, (column, title) in zip(axes, panels):
        for y, model in enumerate(MODELS[::-1]):
            v = 100 * table[(table.network == "network") & (table.model == model)][column]
            ax.barh(y, v.mean(), color=COLOURS[model], height=0.62)
            ax.text(v.mean() - 2, y, f"{v.mean():.0f}%", va="center", ha="right", fontsize=9,
                    color="#1f2d3a" if model == MODELS[0] else "white")
        ax.axvline(100 * real[column], color="#c0392b", lw=1.6)
        ax.set_title(title, loc="left", fontsize=10)
        ax.set_xlim(0, 104)
        ax.set_xticks([0, 50, 100], ["0", "50", "100%"])
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[0].set_yticks(range(len(MODELS)), MODELS[::-1])
    axes[0].text(97, len(MODELS) - 1, "real network", color="#c0392b", fontsize=9, ha="right", va="center")
    fig.tight_layout()
    fig.savefig(RESULTS / "09b_richer_null_models.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
