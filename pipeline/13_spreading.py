#!/usr/bin/env python3
"""
Step 13: spreading on the network, best spreaders and homophily (Milestone 9, second half).

Three analyses from the course chapters on epidemics and social networks
(`src/spreading.py`). All three follow chains of edges, which swell does not
do, so they describe the network as a structure.

1. Arrival times along chains. An SI process that moves along every edge in
   its travel time reaches a node at the time of the fastest chain of edges.
   For real swell paths no chain could beat the direct edge. The step counts
   the edges that a chain beats, in the network and in the strict network.
   This measures how far the travel times of the network add up, and it is
   the reason why the source maps use direct edges only.

2. Best spreaders. The spreading ability of a node is the mean size of the
   SIR outbreak that it starts. The step tests which property of a node
   predicts it better: its out-degree, its k-shell or its out-strength. It
   does so on the full network and on the backbone of the strongest edges,
   at several probabilities per edge above the epidemic threshold.

3. Homophily. The share of the edges that stay within a hemisphere, within a
   latitude band and within a swell basin, as an assortativity coefficient,
   compared with the distance model, in which only the distance decides who
   is linked.

The random draws start from the fixed seed `src.nullmodels.SEED`.

Usage, from the repository root:
  python pipeline/13_spreading.py

Writes:
  results/13_spreading_summary.md      chains against direct edges, predictors of the spreading ability, homophily
  results/13_node_spreading.csv        one row per node: spreading ability, k-shell and degrees
  results/13_chain_shortcuts.png       travel time of the direct edge against the fastest chain
  results/13_spreading_ability.png     maps of the spreading ability and of the k-shell

Needs steps 6 and 10. Runs for about 2 minutes and needs about 3 GB of memory.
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
from src import robustness as R  # noqa: E402
from src import spreading as P  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.links import latitude_band  # noqa: E402
from src.maps import draw_map  # noqa: E402
from src.masks import load_masks  # noqa: E402
from src.network import load_network  # noqa: E402

COMMUNITY_FILE = RESULTS / "10_node_communities.csv"
THRESHOLD_FACTORS = (1.5, 3.0)      # probabilities per edge, as multiples of the epidemic threshold
RUNS = 200                          # draws of open edges per probability
N_NULL = 5                          # distance-model networks for the homophily


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    if not COMMUNITY_FILE.exists():
        raise FileNotFoundError(f"{COMMUNITY_FILE.name} is missing. Run pipeline/10_communities.py first.")
    masks = load_masks()
    edges, nodes = load_network()
    idx = np.flatnonzero(nodes.tested.to_numpy(bool))
    n = len(idx)
    compact = np.full(len(nodes), -1)
    compact[idx] = np.arange(n)
    lat, lon = nodes.latitude.to_numpy()[idx], nodes.longitude.to_numpy()[idx]
    rng = np.random.default_rng([N.SEED, 13])
    s, t, q = compact[edges.source.to_numpy()], compact[edges.target.to_numpy()], edges.q.to_numpy()
    lag = edges.lag_h.to_numpy().astype(float)
    strict = edges.pass_period.to_numpy(bool)

    lines = [
        "# Spreading on the network",
        "",
        "The three parts follow chains of edges. Swell is not sent out again at the nodes that it passes, so "
        "they describe the network as a structure and not the path of the swell.",
        "",
        "## Chains against direct edges",
        "",
        "For every edge, the travel time of the edge is compared with the fastest chain of edges between the "
        "same two nodes. Along great circles a detour cannot be faster than the direct way, so for real swell "
        "paths no chain would win.",
        "",
        "| | Network | Strict network |",
        "|---|---|---|",
    ]
    rows = {}
    for name, sel in (("network", np.ones(len(s), bool)), ("strict network", strict)):
        fastest = P.chain_shortcuts(s[sel], t[sel], lag[sel], n)
        direct = lag[sel]
        beaten = fastest < direct
        long_edges = direct >= 48
        rows[name] = [
            f"{100 * beaten.mean():.0f}%",
            f"{np.median((direct - fastest)[beaten]):.0f} h",
            f"{100 * np.median(((direct - fastest) / direct)[beaten]):.0f}%",
            f"{100 * (fastest <= direct - 12).mean():.0f}%",
            f"{100 * beaten[~long_edges].mean():.0f}%",
            f"{100 * beaten[long_edges].mean():.0f}%",
        ]
        if name == "network":
            figure_data = (direct, fastest)
    for limit in (12, 24):
        rows_limit = []
        for sel in (lag > limit, strict & (lag > limit)):
            fastest = P.chain_shortcuts(s[sel], t[sel], lag[sel], n)
            rows_limit.append(f"{100 * (fastest < lag[sel]).mean():.0f}%")
        rows["network"].append(rows_limit[0])
        rows["strict network"].append(rows_limit[1])
    for label, i in (("Edges that a chain beats", 0), ("Median gain of the chain, in hours", 1),
                     ("Median gain, as a share of the travel time of the edge", 2),
                     ("Edges that a chain beats by 12 h or more", 3),
                     ("Beaten, among edges with a travel time under 2 days", 4),
                     ("Beaten, among edges with a travel time of 2 days or more", 5),
                     ("Beaten, when all edges with a travel time of 12 h or less are left out", 6),
                     ("Beaten, when all edges with a travel time of 24 h or less are left out", 7)):
        lines.append(f"| {label} | {rows['network'][i]} | {rows['strict network'][i]} |")
    lines += [
        "",
        "- The edges do not all have the speed of one swell. The speed filter of step 06 allows 674 to 1,686 km "
        "per day, a factor of 2.5, and 6 h on top. A chain of fast edges therefore beats a slow direct edge, "
        "and nearly every edge of 2 days or more is beaten.",
        "- Very short edges are a part of it and not the cause: without the edges of 12 h or less a chain "
        "still beats most edges (last rows).",
        "- The travel times of the network therefore do not add up. Arrival times are read from direct edges "
        "only, and shortest paths, betweenness and spreading on travel times are not read as swell.",
    ]

    # ---- best spreaders --------------------------------------------------------------------------
    out_strength, _ = M.strengths(s, t, q, n)
    keep = R.backbone(s, t, q, n, R.BACKBONE_K)
    networks = {"full network": (s, t), f"backbone, {R.BACKBONE_K} strongest edges": (s[keep], t[keep])}
    node_table = pd.DataFrame({"node_id": nodes.node_id.to_numpy()[idx], "latitude": lat, "longitude": lon,
                               "out_strength": out_strength})
    lines += [
        "", "## Best spreaders", "",
        f"SIR process: every edge passes the infection on with the same probability, {RUNS} draws per "
        "probability, every node as the start in every draw. The spreading ability is the mean number of nodes "
        "reached. The table gives its rank correlation with three properties of the start node. The "
        "probability is a multiple of the epidemic threshold of the network.", "",
        "| Network | Threshold | Probability | Mean outbreak (share of the nodes) | Largest mean outbreak | "
        "Out-degree | k-shell | Out-strength |",
        "|---|---|---|---|---|---|---|---|",
    ]
    best = {}
    for name, (ns, nt) in networks.items():
        short = "full" if name == "full network" else "backbone"
        out_deg = np.bincount(ns, minlength=n)
        shell = P.k_shell(ns, nt, n)
        node_table[f"out_degree_{short}"] = out_deg
        node_table[f"k_shell_{short}"] = shell
        threshold = P.epidemic_threshold(ns, nt, n)
        for factor in THRESHOLD_FACTORS:
            ability = P.outbreak_sizes(ns, nt, n, factor * threshold, rng, RUNS)
            node_table[f"spreading_{short}_{factor:g}"] = ability
            rho = [spearmanr(ability, x).statistic for x in (out_deg, shell, out_strength)]
            best[(name, factor)] = rho
            lines.append(f"| {name} | {threshold:.4f} | {factor:g} x threshold | {100 * ability.mean() / n:.1f}% | "
                         f"{100 * ability.max() / n:.1f}% | " + " | ".join(f"{r:.2f}" for r in rho) + " |")
            print(f"{name}, {factor:g} x threshold: done", flush=True)
    wins = {"out-degree": 0, "k-shell": 0, "out-strength": 0}
    for rho in best.values():
        wins[list(wins)[int(np.argmax(rho))]] += 1
    lines += [
        "",
        "- Best predictor in the " + str(len(best)) + " cases: " + ", ".join(
            f"{name} {count} times" for name, count in wins.items()) + ".",
        f"- k-shell of the full network: {int(node_table.k_shell_full.min())} to "
        f"{int(node_table.k_shell_full.max())}, with {node_table.k_shell_full.nunique()} different values. "
        f"Backbone: {int(node_table.k_shell_backbone.min())} to {int(node_table.k_shell_backbone.max())}, "
        f"{node_table.k_shell_backbone.nunique()} values.",
        "- The k-shell ignores the direction of the edges. In the full network its rank correlation with the "
        f"in-degree is {spearmanr(node_table.k_shell_full, np.bincount(t, minlength=n)).statistic:.2f} and with "
        f"the out-degree {spearmanr(node_table.k_shell_full, node_table.out_degree_full).statistic:.2f}: a node "
        "can lie in the core because it receives from many nodes, and such a node passes little on. In this "
        "directed network the outgoing edges of a node say more about spreading than its layer.",
    ]

    # ---- homophily -------------------------------------------------------------------------------
    community = pd.read_csv(COMMUNITY_FILE).community.to_numpy()[idx]
    groups = {"hemisphere (north or south of the equator)": (lat < 0).astype(int),
              "latitude band (north of 20 N, tropics, south of 20 S)": latitude_band(lat),
              "swell basin (communities of step 10)": community - community.min()}
    distance = gc_km(lat[:, None], lon[:, None], lat[None, :], lon[None, :])
    share = N.edge_share_by_distance(s, t, distance)
    out_deg = np.bincount(s, minlength=n)
    null = {name: [] for name in groups}
    for _ in range(N_NULL):
        rs, rt = N.distance_network(out_deg, distance, share, rng)
        for name, group in groups.items():
            null[name].append(P.assortativity(rs, rt, group))
    lines += [
        "", "## Homophily", "",
        "Share of the edges that join two nodes of the same group, and the assortativity coefficient: 0 for "
        f"random mixing, 1 when no edge leaves its group. The distance model is the mean of {N_NULL} networks "
        "in which only the distance decides who is linked.", "",
        "| Grouping | Edges inside a group | Coefficient | Strict network | Distance model: inside | "
        "Distance model: coefficient |",
        "|---|---|---|---|---|---|",
    ]
    for name, group in groups.items():
        r, same = P.assortativity(s, t, group)
        r_strict, _ = P.assortativity(s[strict], t[strict], group)
        lines.append(f"| {name} | {100 * same:.1f}% | {r:.2f} | {r_strict:.2f} | "
                     f"{100 * np.mean([x[1] for x in null[name]]):.1f}% | "
                     f"{np.mean([x[0] for x in null[name]]):.2f} |")
    hemisphere = "hemisphere (north or south of the equator)"
    r_hemi = P.assortativity(s, t, groups[hemisphere])
    null_hemi = float(np.mean([x[1] for x in null[hemisphere]]))
    lines += [
        "",
        f"- {100 * r_hemi[1]:.1f}% of the edges stay within their hemisphere, "
        f"{'fewer' if r_hemi[1] < null_hemi else 'more'} than the {100 * null_hemi:.1f}% of the distance model. "
        "Hemisphere and latitude band are grouped by position, so distance alone gives high values. The "
        "network lies below them because its edges point towards the equator (step 09) and so leave their "
        "band, and part of them cross the equator.",
        "- The basins were found by maximising the weight inside them, so their high value is by design. The "
        "distance model shows how much of it geography gives.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "13_spreading_summary.md").write_text(text)
    print(text)
    node_table.to_csv(RESULTS / "13_node_spreading.csv", index=False, float_format="%.6g")

    # ---- figures ---------------------------------------------------------------------------------
    direct, fastest = figure_data
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    bins = np.arange(0, 342, 6) / 24
    h = ax.hist2d(direct / 24, fastest / 24, bins=[bins, bins], cmap="viridis", norm="log")
    ax.plot([0, 14], [0, 14], color="white", lw=1)
    ax.set_xlabel("travel time of the edge (days)")
    ax.set_ylabel("fastest chain between the same nodes (days)")
    ax.set_title("below the line a chain of edges beats the direct edge", loc="left", fontsize=10)
    fig.colorbar(h[3], ax=ax, label="edges")
    fig.savefig(RESULTS / "13_chain_shortcuts.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8))
    column = f"spreading_full_{THRESHOLD_FACTORS[0]:g}"
    for ax, values, title, cmap in (
            (axes[0], 100 * node_table[column].to_numpy() / n,
             f"spreading ability, full network at {THRESHOLD_FACTORS[0]:g} x threshold (% of the nodes reached)",
             "viridis"),
            (axes[1], node_table.k_shell_full.to_numpy(), "k-shell, full network", "magma")):
        full = np.full(len(nodes), np.nan)
        full[idx] = values
        mesh = draw_map(ax, masks, full, title, cmap=cmap)
        ax.title.set_fontsize(10)
        fig.colorbar(mesh, ax=ax, shrink=0.8)
    axes[0].set_ylabel("latitude (degrees north)")
    fig.savefig(RESULTS / "13_spreading_ability.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
