#!/usr/bin/env python3
"""
Step 7: statistical properties of the swell network (Milestone 6, first half).

Describes the network of step 6 with the measures of the course: degree,
strength, reciprocity, clustering and link length. The measures are explained
in `src/measures.py`. Every number is given for the network and for the
strict network, which leaves out the edges that are faster than their swell
(`load_network(strict=True)`), so that a reader sees which results depend on
the doubtful edges.

Three points guide the summary:
- Grid cells shrink towards the poles, so averages over nodes are also given
  as averages over the ocean area.
- A random network with the same number of edges is the first comparison:
  its reciprocity and its clustering both equal the density, and its degrees
  spread like a Poisson distribution. The null models of Milestone 7 are the
  stricter comparison.
- The link measure q falls with distance. The table of q by distance class is
  the basis of the relative weights that the centrality step uses.

Usage, from the repository root:
  python pipeline/07_network_statistics.py

Writes:
  results/07_statistics_summary.md     counts, degrees, reciprocity, clustering, path and link length, q by distance
  results/07_node_measures.csv         one row per node with its measures in both networks
  results/07_degree_distribution.png   share of nodes with at least k edges, against a random network
  results/07_link_length.png           lengths of the edges and the link measure by distance
  results/07_strength.png              maps of the outgoing and incoming strength
  results/07_clustering.png            maps of the clustering coefficient and of the mean edge length

Needs step 6. Runs for about 10 seconds and needs about 2 GB of memory.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import poisson, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import measures as M  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.links import BAND_LIMIT_DEG, latitude_band  # noqa: E402
from src.maps import draw_map, position  # noqa: E402
from src.masks import load_masks  # noqa: E402
from src.network import load_network  # noqa: E402

BAND_NAMES = (f"north of {BAND_LIMIT_DEG:g} N", f"{BAND_LIMIT_DEG:g} S to {BAND_LIMIT_DEG:g} N",
              f"south of {BAND_LIMIT_DEG:g} S")
TOP_SHARE = 0.01            # the summary reports the share of the edges at the top 1% of the nodes
FAR_CLASS_KM = 10000.0      # the table of q by distance shows the classes from here on as one row


def describe(edges, nodes, area):
    """All node measures of one network, as a table with one row per node (NaN for nodes without links)."""
    n = len(nodes)
    tested = nodes.tested.to_numpy(bool)
    s, t = edges.source.to_numpy(), edges.target.to_numpy()
    out_deg, in_deg = M.degrees(s, t, n)
    out_str, in_str = M.strengths(s, t, edges.q, n)
    out_area, in_area = M.area_degrees(s, t, area, n)
    out_len, in_len = M.mean_edge_length(s, t, edges.distance_km, n)
    table = pd.DataFrame({
        "out_degree": out_deg, "in_degree": in_deg, "out_strength": out_str, "in_strength": in_str,
        "out_area_share": out_area / area[tested].sum(), "in_area_share": in_area / area[tested].sum(),
        "clustering": M.clustering(s, t, n), "out_length_km": out_len, "in_length_km": in_len,
    }).astype(float)
    table[~tested] = np.nan
    return table


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    edges, nodes = load_network()
    strict = edges[edges.pass_period].reset_index(drop=True)
    networks = {"network": edges, "strict network": strict}
    n = len(nodes)
    tested = nodes.tested.to_numpy(bool)
    n_tested = int(tested.sum())
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    area = M.cell_area_km2(lat)
    band = latitude_band(lat)
    tables = {name: describe(e, nodes, area) for name, e in networks.items()}

    idx = np.flatnonzero(tested)
    compact = np.full(n, -1)
    compact[idx] = np.arange(n_tested)
    paths = {}
    for name, e in networks.items():
        steps = M.path_steps(compact[e.source.to_numpy()], compact[e.target.to_numpy()], n_tested)
        steps = steps[~np.eye(n_tested, dtype=bool)]
        joined = np.isfinite(steps)
        paths[name] = {"joined": joined.mean(), "mean": steps[joined].mean(), "two": (steps <= 2).mean(),
                       "longest": steps[joined].max()}

    def row(label, values):
        return f"| {label} | " + " | ".join(values) + " |"

    def per_network(function):
        return [function(name, networks[name], tables[name]) for name in networks]

    lines = [
        "# Statistical properties of the network",
        "",
        f"Network of step 6: {n:,} nodes, of which {n_tested:,} were tested for links. All shares and averages "
        f"refer to the tested nodes. The strict network leaves out the edges that fail the period check.",
        "",
        f"A grid cell covers {M.cell_area_km2(0):,.0f} km2 at the equator and {M.cell_area_km2(60):,.0f} km2 at "
        f"60 degrees. The tested nodes cover {area[tested].sum() / 1e6:,.1f} million km2. \"By area\" means that "
        "every node counts with the area of its cell.",
        "",
        "## Size and density",
        "",
        row("", list(networks)),
        "|---|---|---|",
        row("Edges", per_network(lambda name, e, tb: f"{len(e):,}")),
        row("Density (share of the ordered pairs)",
            per_network(lambda name, e, tb: f"{100 * M.density(len(e), n_tested):.2f}%")),
        row("Nodes without outgoing edges",
            per_network(lambda name, e, tb: f"{int((tb.out_degree[tested] == 0).sum())}")),
        row("Nodes without incoming edges",
            per_network(lambda name, e, tb: f"{int((tb.in_degree[tested] == 0).sum())}")),
        row("Nodes without any edge",
            per_network(lambda name, e, tb:
                        f"{int(((tb.out_degree[tested] == 0) & (tb.in_degree[tested] == 0)).sum())}")),
        "",
        "## Degree and strength",
        "",
        "The out-degree is the number of nodes that a node sends swell to, the in-degree the number that it "
        "receives swell from. The strength adds up the link measure q of these edges. The area share is the "
        "share of the tested ocean area that the neighbours of a node cover.",
        "",
        row("", list(networks)),
        "|---|---|---|",
    ]
    for column, label, fmt in (("out_degree", "Out-degree", "{:,.0f}"), ("in_degree", "In-degree", "{:,.0f}"),
                               ("out_strength", "Out-strength", "{:,.1f}"),
                               ("in_strength", "In-strength", "{:,.1f}")):
        lines.append(row(f"{label}: mean", per_network(lambda name, e, tb, column=column, fmt=fmt: fmt.format(tb[column][tested].mean()))))
        lines.append(row(f"{label}: median, middle half", per_network(
            lambda name, e, tb, column=column, fmt=fmt: f"{fmt.format(tb[column][tested].median())}, "
                                f"{fmt.format(tb[column][tested].quantile(0.25))} to "
                                f"{fmt.format(tb[column][tested].quantile(0.75))}")))
        lines.append(row(f"{label}: median by area", per_network(
            lambda name, e, tb, column=column, fmt=fmt: fmt.format(M.weighted_quantile(tb[column][tested], area[tested], 0.5)))))
        lines.append(row(f"{label}: largest", per_network(
            lambda name, e, tb, column=column, fmt=fmt: f"{fmt.format(tb[column].max())} at "
                                f"{position(lat[int(tb[column].idxmax())], lon[int(tb[column].idxmax())])}")))
    lines += [
        row("Out-area share: median", per_network(
            lambda name, e, tb: f"{100 * tb.out_area_share[tested].median():.1f}%")),
        row("In-area share: median", per_network(
            lambda name, e, tb: f"{100 * tb.in_area_share[tested].median():.1f}%")),
        row("Rank correlation of out-degree and in-degree", per_network(
            lambda name, e, tb: f"{spearmanr(tb.out_degree[tested], tb.in_degree[tested]).statistic:.2f}")),
        row("Rank correlation of out-degree and out-strength", per_network(
            lambda name, e, tb: f"{spearmanr(tb.out_degree[tested], tb.out_strength[tested]).statistic:.2f}")),
        "",
        "- A negative correlation of out-degree and in-degree means that the nodes that send swell to many "
        "nodes receive it from few, and the other way round: sources and sinks are different places.",
        "",
        "## Degree distribution",
        "",
        "A random network with the same number of nodes and edges has degrees that follow a Poisson "
        "distribution: the mean equals the variance, so the standard deviation is the square root of the mean. "
        "A scale-free network has a few nodes with a degree far above the mean and no typical size.",
        "",
        row("", list(networks)),
        "|---|---|---|",
    ]
    for column, label in (("out_degree", "Out-degree"), ("in_degree", "In-degree")):
        lines.append(row(f"{label}: standard deviation (random network)", per_network(
            lambda name, e, tb, column=column: f"{tb[column][tested].std():,.0f} ({np.sqrt(tb[column][tested].mean()):.0f})")))
        lines.append(row(f"{label}: largest over mean", per_network(
            lambda name, e, tb, column=column: f"{tb[column].max() / tb[column][tested].mean():.1f}")))
        lines.append(row(f"{label}: share of the edges at the top {100 * TOP_SHARE:g}% of the nodes", per_network(
            lambda name, e, tb, column=column: f"{100 * tb[column][tested].nlargest(int(TOP_SHARE * n_tested)).sum() / len(e):.1f}%")))
    lines += [
        "",
        f"- The largest possible degree is {n_tested - 1:,}. The degrees spread far more widely than in a random "
        "network, but the largest is only a few times the mean, and the distribution bends down on logarithmic "
        "axes (`07_degree_distribution.png`). The network has no heavy tail and is not scale-free.",
        "",
        "## Reciprocity and clustering",
        "",
        "In a random network both values equal the density.",
        "",
        row("", list(networks)),
        "|---|---|---|",
        row("Density", per_network(lambda name, e, tb: f"{M.density(len(e), n_tested):.4f}")),
        row("Reciprocity (share of the edges with a reverse edge)", per_network(
            lambda name, e, tb: f"{M.reciprocity(e.source.to_numpy(), e.target.to_numpy(), n):.4f}")),
        row("Reciprocity over density", per_network(
            lambda name, e, tb: "{:.2f}".format(M.reciprocity(e.source.to_numpy(), e.target.to_numpy(), n)
                                                / M.density(len(e), n_tested)))),
        row("Clustering coefficient: mean over the nodes", per_network(
            lambda name, e, tb: f"{tb.clustering[tested].mean():.3f}")),
        row("Clustering coefficient: mean by area", per_network(
            lambda name, e, tb: f"{M.weighted_mean(tb.clustering[tested], area[tested]):.3f}")),
        row("Clustering over density", per_network(
            lambda name, e, tb: f"{tb.clustering[tested].mean() / M.density(len(e), n_tested):.1f}")),
        "",
        "- Reciprocity below the density means fewer two-way pairs than chance gives: the edges have a "
        "direction, as travelling swell has.",
        "- Clustering far above the density means that the neighbours of a node are linked to each other. In "
        "a network on a map this is expected, because neighbours are near each other. Whether it is more than "
        "geography is a question for the null model that keeps the distances (Milestone 7).",
        "",
        "## Path length",
        "",
        "Smallest number of edges between two tested nodes, over all ordered pairs. This is a property of the "
        "network and not of the swell: swell is not sent out again at the nodes that it passes, so a chain of "
        "edges is not a route of swell.",
        "",
        row("", list(networks)),
        "|---|---|---|",
        row("Pairs joined by a chain of edges", per_network(lambda name, e, tb: f"{100 * paths[name]['joined']:.1f}%")),
        row("Mean number of edges, joined pairs", per_network(lambda name, e, tb: f"{paths[name]['mean']:.2f}")),
        row("Pairs joined by one or two edges", per_network(lambda name, e, tb: f"{100 * paths[name]['two']:.1f}%")),
        row("Longest shortest path", per_network(lambda name, e, tb: f"{paths[name]['longest']:.0f} edges")),
        "",
        "## Link length",
        "",
        row("", list(networks)),
        "|---|---|---|",
        row("Median", per_network(lambda name, e, tb: f"{e.distance_km.median():,.0f} km")),
        row("Middle half", per_network(
            lambda name, e, tb: f"{e.distance_km.quantile(0.25):,.0f} to {e.distance_km.quantile(0.75):,.0f} km")),
        row("90th percentile", per_network(lambda name, e, tb: f"{e.distance_km.quantile(0.9):,.0f} km")),
        row("Longest", per_network(lambda name, e, tb: f"{e.distance_km.max():,.0f} km")),
        row("Shorter than 1,000 km", per_network(lambda name, e, tb: f"{100 * (e.distance_km < 1000).mean():.1f}%")),
        row("5,000 km or longer", per_network(lambda name, e, tb: f"{100 * (e.distance_km >= 5000).mean():.1f}%")),
        "",
        "## By latitude band",
        "",
        "The bands of the link step. Medians over the tested nodes of each band, in the network (strict "
        "network in brackets).",
        "",
        "| Band | Tested nodes | Share of the area | Out-degree | In-degree | Clustering | "
        "Mean length of the outgoing edges | of the incoming edges |",
        "|---|---|---|---|---|---|---|---|",
    ]
    main_table, strict_table = tables["network"], tables["strict network"]
    for b, name in enumerate(BAND_NAMES):
        sel = tested & (band == b)

        def both(column, fmt, sel=sel):
            return f"{fmt.format(main_table[column][sel].median())} ({fmt.format(strict_table[column][sel].median())})"
        lines.append(
            f"| {name} | {int(sel.sum()):,} | {100 * area[sel].sum() / area[tested].sum():.0f}% | "
            f"{both('out_degree', '{:,.0f}')} | {both('in_degree', '{:,.0f}')} | {both('clustering', '{:.3f}')} | "
            f"{both('out_length_km', '{:,.0f}')} km | {both('in_length_km', '{:,.0f}')} km |")

    # edges between the bands: who sends to whom
    lines += ["", "Edges by the band of source and target, as a share of all edges of the network (strict network "
              "in brackets):", "", "| Source \\ target | " + " | ".join(BAND_NAMES) + " |", "|---|---|---|---|"]
    shares = {}
    for name, e in networks.items():
        combo = 3 * band[e.source.to_numpy()] + band[e.target.to_numpy()]
        shares[name] = np.bincount(combo, minlength=9) / len(e)
    for b, name in enumerate(BAND_NAMES):
        lines.append(f"| {name} | " + " | ".join(
            f"{100 * shares['network'][3 * b + c]:.1f}% ({100 * shares['strict network'][3 * b + c]:.1f}%)"
            for c in range(3)) + " |")
    toward = {name: (shares[name][1] + shares[name][7]) for name in networks}       # north or south -> tropics
    away = {name: (shares[name][3] + shares[name][5]) for name in networks}         # tropics -> north or south
    lines += [
        "",
        f"- From the mid-latitudes into the tropics: {100 * toward['network']:.1f}% of the edges "
        f"({100 * toward['strict network']:.1f}% in the strict network). From the tropics into the "
        f"mid-latitudes: {100 * away['network']:.1f}% ({100 * away['strict network']:.1f}%). Swell runs from the "
        "storm belts towards the equator.",
    ]

    # ---- q by distance ---------------------------------------------------------------------------
    relative, (lower, count, mean) = M.relative_weights(edges.distance_km, edges.q)
    lines += [
        "",
        "## Link measure by distance",
        "",
        f"Mean q of the edges of the network in classes of {M.DISTANCE_BIN_KM:g} km. The relative weight of an "
        "edge is its q divided by the mean of its class (`src.measures.relative_weights`).",
        "",
        "| Distance | Edges | Mean q |",
        "|---|---|---|",
    ]
    far = lower >= FAR_CLASS_KM
    for lo, c, m in zip(lower[~far], count[~far], mean[~far]):
        if c:
            lines.append(f"| {lo:,.0f} to {lo + M.DISTANCE_BIN_KM:,.0f} km | {int(c):,} | {m:.3f} |")
    if count[far].sum():
        lines.append(f"| {FAR_CLASS_KM:,.0f} km or more | {int(count[far].sum()):,} | "
                     f"{edges.q[edges.distance_km >= FAR_CLASS_KM].mean():.3f} |")
    rho = spearmanr(edges.distance_km, edges.q).statistic
    lines += [
        "",
        f"- Rank correlation of q and distance: {rho:.2f}. Relative weights: median {np.median(relative):.2f}, "
        f"middle half {np.percentile(relative, 25):.2f} to {np.percentile(relative, 75):.2f}.",
        "",
        "## Network against strict network",
        "",
        "Rank correlation of the node measures between the two networks, over the tested nodes. A value near 1 "
        "means that the edges that fail the period check do not change which nodes rank high.",
        "",
        "| Measure | Rank correlation |",
        "|---|---|",
    ]
    for column, label in (("out_degree", "Out-degree"), ("in_degree", "In-degree"), ("out_strength", "Out-strength"),
                          ("in_strength", "In-strength"), ("clustering", "Clustering coefficient"),
                          ("out_length_km", "Mean length of the outgoing edges")):
        ok = tested & np.isfinite(main_table[column]) & np.isfinite(strict_table[column])
        lines.append(f"| {label} | {spearmanr(main_table[column][ok], strict_table[column][ok]).statistic:.2f} |")
    text = "\n".join(lines) + "\n"
    (RESULTS / "07_statistics_summary.md").write_text(text)
    print(text)

    # ---- node table ------------------------------------------------------------------------------
    out = pd.DataFrame({"node_id": nodes.node_id, "latitude": lat, "longitude": lon, "area_km2": area.round(0),
                        "tested": tested})
    out = pd.concat([out, main_table, strict_table.add_suffix("_strict")], axis=1)
    out.to_csv(RESULTS / "07_node_measures.csv", index=False, float_format="%.6g")

    # ---- figure: degree distribution -------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
    for ax, column, label in ((axes[0], "out_degree", "out-degree"), (axes[1], "in_degree", "in-degree")):
        for name, colour in (("network", "#1f77b4"), ("strict network", "#d62728")):
            values = tables[name][column][tested].to_numpy()
            x, share = M.survival(values[values > 0])
            ax.loglog(x, share, color=colour, lw=1.8, label=name)
            k = np.arange(1, n_tested)
            ax.loglog(k, poisson.sf(k - 1, values.mean()), color=colour, lw=1, ls=":",
                      label=f"random network with the mean of the {name}")
        ax.set_xlabel(f"{label} k")
        ax.set_title(f"share of the nodes with an {label} of at least k", loc="left")
        ax.set_ylim(1 / n_tested / 2, 1.5)
        ax.grid(alpha=0.3, which="both")
    axes[0].set_ylabel("share of the tested nodes")
    axes[0].legend(fontsize=8, loc="lower left")
    fig.savefig(RESULTS / "07_degree_distribution.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---- figure: link length and q by distance ---------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4))
    bins = np.arange(0, edges.distance_km.max() + 250, 250)
    axes[0].hist(edges.distance_km, bins=bins, color="#1f77b4", alpha=0.6, label="network")
    axes[0].hist(strict.distance_km, bins=bins, color="#d62728", alpha=0.6, label="strict network")
    axes[0].set_xlim(0, edges.distance_km.quantile(0.999))
    axes[0].set_xlabel("length of the edge (km)")
    axes[0].set_ylabel("edges per 250 km")
    axes[0].set_title("lengths of the edges", loc="left")
    axes[0].legend()
    has = count > 0
    axes[1].plot(lower[has] + M.DISTANCE_BIN_KM / 2, mean[has], "o-", color="#1f77b4")
    axes[1].set_xlim(0, edges.distance_km.quantile(0.999))
    axes[1].set_ylim(0, None)
    axes[1].set_xlabel("length of the edge (km)")
    axes[1].set_ylabel("mean link measure q")
    axes[1].set_title(f"link measure by distance, classes of {M.DISTANCE_BIN_KM:g} km", loc="left")
    axes[1].grid(alpha=0.3)
    fig.savefig(RESULTS / "07_link_length.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---- figure: strength maps -------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8))
    vmax = np.nanpercentile(np.concatenate([main_table.out_strength, main_table.in_strength]), 99)
    for ax, column, label in ((axes[0], "out_strength", "outgoing strength (dark grey: node without links)"),
                              (axes[1], "in_strength", "incoming strength")):
        mesh = draw_map(ax, masks, main_table[column], label, vmin=0, vmax=vmax)
    axes[0].set_ylabel("latitude (degrees north)")
    fig.colorbar(mesh, ax=axes, shrink=0.8, label="sum of the link measure q")
    fig.savefig(RESULTS / "07_strength.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---- figure: clustering and edge length ------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8))
    mesh = draw_map(axes[0], masks, main_table.clustering, "clustering coefficient (dark grey: node without links)", cmap="magma", vmin=0,
                    vmax=np.nanpercentile(main_table.clustering, 99))
    fig.colorbar(mesh, ax=axes[0], shrink=0.8)
    mesh = draw_map(axes[1], masks, main_table.out_length_km, "mean length of the outgoing edges", cmap="cividis",
                    vmin=0, vmax=np.nanpercentile(main_table.out_length_km, 99))
    fig.colorbar(mesh, ax=axes[1], shrink=0.8, label="km")
    axes[0].set_ylabel("latitude (degrees north)")
    fig.savefig(RESULTS / "07_clustering.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
