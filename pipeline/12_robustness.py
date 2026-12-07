#!/usr/bin/env python3
"""
Step 12: robustness of the network and of the supply of four coasts (Milestone 9, first half).

Removes nodes and measures what is left, in two ways (`src/robustness.py`):

1. Percolation. The largest connected component is followed while nodes are
   removed at random, as an attack on the strongest sources (by
   out-strength) and as an attack on the hubs (by number of neighbours). The full network is too dense to break, so this is done on
   backbones: the network thinned to the k strongest outgoing edges of every
   node, for several k. The breakdown under random failure is compared with
   the Molloy-Reed prediction, which uses the degrees alone, and with a
   shuffled backbone, in which the edges are swapped at random and every
   node keeps its degrees. The shuffled backbone has the degrees of the
   real one and no geography.

2. Supply of a coast. For each of the four coasts, the share of the link
   measure of its direct edges that is left while nodes are removed: at
   random, as an attack on the strongest sources of the whole ocean, and as
   an attack on the strongest sources of this coast. This has a direct
   reading: how concentrated the supply of a coast is.

The random orders start from the fixed seed `src.nullmodels.SEED`.

Usage, from the repository root:
  python pipeline/12_robustness.py

Writes:
  results/12_robustness_summary.md     breakdown points, Molloy-Reed prediction, supply of the coasts
  results/12_removal_curves.csv        largest component against the removed share, per backbone and order
  results/12_removal_curves.png        the same as a figure
  results/12_coast_supply.png          supply of each coast left under the three removals

Needs step 6. Runs for about 30 seconds and needs about 2 GB of memory.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import measures as M  # noqa: E402
from src import nullmodels as N  # noqa: E402
from src import robustness as R  # noqa: E402
from src import sources as S  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.network import load_network  # noqa: E402

BACKBONES = (3, R.BACKBONE_K, 10, 20)   # strongest outgoing edges per node
N_RANDOM = 20                           # random orders per network
SUPPLY_LEVELS = (0.5, 0.9)              # shares of the supply of a coast whose loss is reported


def mean_random_curve(s, t, n, rng, repeats=N_RANDOM):
    """Mean removal curve over several random orders, and the breakdown point of every order."""
    curves, points = [], []
    for _ in range(repeats):
        removed, size = R.removal_curve(s, t, n, rng.permutation(n))
        curves.append(size)
        points.append(R.breakdown_point(removed, size))
    return removed, np.mean(curves, axis=0), np.array(points)


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    edges, nodes = load_network()
    idx = np.flatnonzero(nodes.tested.to_numpy(bool))
    n = len(idx)
    compact = np.full(len(nodes), -1)
    compact[idx] = np.arange(n)
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    rng = np.random.default_rng([N.SEED, 12])

    def arrays(e):
        return compact[e.source.to_numpy()], compact[e.target.to_numpy()], e.q.to_numpy()

    s, t, q = arrays(edges)
    out_strength, _ = M.strengths(s, t, q, n)
    attack = np.argsort(-out_strength, kind="stable")           # strongest sources first

    networks = {f"backbone, {k} strongest edges": (s[keep], t[keep]) for k in BACKBONES
                for keep in [R.backbone(s, t, q, n, k)]}
    ss, st, sq = arrays(edges[edges.pass_period])
    keep = R.backbone(ss, st, sq, n, R.BACKBONE_K)
    networks[f"strict backbone, {R.BACKBONE_K} strongest edges"] = (ss[keep], st[keep])
    networks["full network"] = (s, t)

    lines = [
        "# Robustness of the network",
        "",
        f"Nodes are removed from the {n:,} tested nodes, and the largest connected component is followed. Two "
        f"nodes are connected when a chain of edges joins them in any direction. The breakdown point is the "
        f"removed share at which the largest component first falls below {100 * R.BREAKDOWN_SHARE:g}% of all "
        f"nodes. Random failure is the mean of {N_RANDOM} random orders. The attack on sources removes the nodes "
        "with the largest out-strength first, the attack on hubs the nodes with the most neighbours in the "
        "network that is tested. The robustness index is the mean size of the largest component over the "
        "whole removal: 0.5 for a network that only loses the removed nodes.",
        "",
        "Removing a node has no physical counterpart: this part describes the structure of the network.",
        "",
        "## Percolation",
        "",
        "| Network | Edges | Mean number of neighbours | Largest component at the start | Breakdown, random | "
        "Molloy-Reed prediction | Breakdown, shuffled | Breakdown, attack on sources | Breakdown, attack on hubs | "
        "Robustness index, random | Robustness index, attack on sources | Robustness index, attack on hubs |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    curves, results = [], {}
    for name, (ns, nt) in networks.items():
        degree = R.undirected_degree(ns, nt, n)
        removed, random_size, random_points = mean_random_curve(ns, nt, n, rng)
        _, attack_size = R.removal_curve(ns, nt, n, attack)
        _, hub_size = R.removal_curve(ns, nt, n, np.argsort(-degree, kind="stable"))
        if name == "full network":
            shuffled_point = np.nan                     # shuffling 1.3 million edges adds nothing here
        else:
            hs, ht, _ = N.swap_edges(ns, nt, n, rng)
            _, _, shuffled_points = mean_random_curve(hs, ht, n, rng, repeats=5)
            shuffled_point = float(np.nanmean(shuffled_points))
        results[name] = {"random": float(np.nanmean(random_points)), "attack": R.breakdown_point(removed, attack_size),
                         "hubs": R.breakdown_point(removed, hub_size),
                         "prediction": R.molloy_reed_threshold(degree), "shuffled": shuffled_point}
        for order, size in (("random", random_size), ("attack", attack_size), ("hubs", hub_size)):
            curves.append(pd.DataFrame({"network": name, "order": order, "removed": removed, "largest": size}))

        def share(x):
            return "never" if np.isnan(x) else f"{100 * x:.0f}%"
        lines.append(
            f"| {name} | {len(ns):,} | {degree.mean():.1f} | {100 * random_size[0]:.0f}% | "
            f"{share(results[name]['random'])} | {share(results[name]['prediction'])} | "
            f"{'not computed' if name == 'full network' else share(shuffled_point)} | "
            f"{share(results[name]['attack'])} | {share(results[name]['hubs'])} | "
            f"{R.robustness_index(random_size):.2f} | {R.robustness_index(attack_size):.2f} | "
            f"{R.robustness_index(hub_size):.2f} |")
        print(f"{name}: done", flush=True)
    main_name = f"backbone, {R.BACKBONE_K} strongest edges"
    lines += [
        "",
        "- \"Never\" means that the largest component stays above the limit until the last point of the curve "
        "before all nodes are gone.",
        f"- The backbone of {R.BACKBONE_K} edges breaks at {100 * results[main_name]['random']:.0f}% under random "
        f"failure. The Molloy-Reed prediction from its degrees is {100 * results[main_name]['prediction']:.0f}%, "
        f"and the shuffled backbone, which has the same degrees and no geography, breaks at "
        f"{100 * results[main_name]['shuffled']:.0f}%. The real backbone breaks earlier than its degrees "
        "predict: its edges join near nodes, so removing nodes cuts the map into pieces."
        if results[main_name]['random'] < results[main_name]['shuffled'] else
        f"- The backbone of {R.BACKBONE_K} edges breaks at {100 * results[main_name]['random']:.0f}% under random "
        f"failure, the shuffled backbone at {100 * results[main_name]['shuffled']:.0f}%.",
        f"- Under the attack on the strongest sources it breaks at {100 * results[main_name]['attack']:.0f}%, "
        f"later than under random failure. Under the attack on its hubs, the nodes with the most neighbours "
        f"in the backbone, it breaks at {100 * results[main_name]['hubs']:.0f}%. The strongest sources lie "
        "together in the Southern Ocean (step 08). Removing them takes one region off the map and leaves the "
        "rest in one piece, where random removal makes holes everywhere. Even the attack on the hubs needs most "
        "of the nodes, so no small set of nodes holds the network together.",
    ]
    pd.concat(curves).to_csv(RESULTS / "12_removal_curves.csv", index=False, float_format="%.5g")

    # ---- supply of the coasts --------------------------------------------------------------------
    lines += [
        "", "## Supply of four coasts", "",
        "Share of the tested nodes that must be removed until a coast has lost a given share of the link "
        "measure of its direct edges. Global attack: the nodes with the largest out-strength of the whole "
        "ocean first. Own sources: the strongest sources of this coast first. Under random removal the supply "
        "falls in step with the removed share, so half of it is lost at 50%.", "",
        "| Coast | Sources | " + " | ".join(
            f"Lose {100 * level:g}%: global attack | own sources (nodes)" for level in SUPPLY_LEVELS)
        + " | Supply held by the strongest 10% of its sources |",
        "|---|---|" + "---|---|" * len(SUPPLY_LEVELS) + "---|",
    ]
    supply = {}
    for name, la, lo in S.COASTS:
        k = S.coast_node(lat, lon, nodes.tested.to_numpy(bool), la, lo)
        mine = edges[edges.target == k]
        src, w = compact[mine.source.to_numpy()], mine.q.to_numpy()
        own = np.concatenate([src[np.argsort(-w, kind="stable")], np.setdiff1d(np.arange(n), src)])
        left_global, left_own = R.supply_left(src, w, attack), R.supply_left(src, w, own)
        supply[name] = (left_global, left_own, len(src))
        cells = []
        for level in SUPPLY_LEVELS:
            at_global = int(np.argmax(left_global <= 1 - level + 1e-12))
            at_own = int(np.argmax(left_own <= 1 - level + 1e-12))
            cells += [f"{100 * at_global / n:.1f}%", f"{100 * at_own / n:.2f}% ({at_own})"]
        top = max(1, int(round(0.1 * len(src))))
        lines.append(f"| {name} | {len(src)} | " + " | ".join(cells) +
                     f" | {100 * np.sort(w)[::-1][:top].sum() / w.sum():.0f}% |")
    lines += [
        "",
        "- A coast whose sources are among the strongest of the whole ocean loses its supply early under the "
        "global attack. A coast far from the main source regions keeps it until late.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "12_robustness_summary.md").write_text(text)
    print(text)

    # ---- figures ---------------------------------------------------------------------------------
    table = pd.concat(curves)
    fig, axes = plt.subplots(1, 3, figsize=(18, 4.6), sharey=True)
    for ax, order, title in ((axes[0], "random", f"random failure (mean of {N_RANDOM} orders)"),
                             (axes[1], "attack", "attack on the strongest sources"),
                             (axes[2], "hubs", "attack on the hubs")):
        for name in networks:
            part = table[(table.network == name) & (table.order == order)]
            ax.plot(part.removed, part.largest, label=name, lw=2 if name == main_name else 1.2,
                    ls="--" if name == "full network" else "-")
        ax.plot([0, 1], [1, 0], color="black", lw=0.8, ls=":", label="only the removed nodes are lost")
        if order == "random":
            ax.axvline(results[main_name]["prediction"], color="grey", lw=0.8)
            ax.text(results[main_name]["prediction"], 0.97, " Molloy-Reed,\n backbone of "
                    f"{R.BACKBONE_K}", va="top", ha="right", fontsize=8, color="grey")
        ax.set_xlabel("removed share of the nodes")
        ax.set_title(title, loc="left")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("largest component (share of all nodes)")
    axes[2].legend(fontsize=8)
    fig.savefig(RESULTS / "12_removal_curves.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(1, len(S.COASTS), figsize=(4.2 * len(S.COASTS), 4.0), sharey=True)
    x = np.arange(n + 1) / n
    for ax, (name, (left_global, left_own, n_sources)) in zip(axes, supply.items()):
        ax.plot(x, left_global, color="#d62728", label="attack on the strongest sources of the ocean")
        ax.plot(x, left_own, color="#1f77b4", label="attack on its own strongest sources")
        ax.plot([0, 1], [1, 0], color="black", lw=0.8, ls=":", label="random removal")
        ax.set_xlim(0, 0.6)
        ax.set_title(f"{name} ({n_sources} sources)", loc="left", fontsize=10)
        ax.set_xlabel("removed share of the nodes")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("supply of the coast that is left")
    axes[-1].legend(fontsize=7)
    fig.savefig(RESULTS / "12_coast_supply.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
