#!/usr/bin/env python3
"""
Step 8: sources, sinks and corridors of the swell network (Milestone 6, second half).

Ranks the nodes with three centrality measures, which are explained in
`src/centrality.py`:
- strength: the sum of the link measure q over the outgoing or the incoming
  edges of a node,
- PageRank on the network (sinks) and on the reversed network (sources),
- betweenness with the cost -ln q as the length of an edge (corridors).

Strength and PageRank are computed twice: with q as the weight, and with the
relative weight, which is q divided by the mean q of the edges of similar
length (`src.measures.relative_weights`). q falls with distance, so with q a
node ranks high when it has many near neighbours. The relative weight shows
whether a node still ranks high when near and far edges count alike.

Every measure is also computed on the strict network, which leaves out the
edges that are faster than their swell. The summary reports how much the
ranking changes.

Betweenness and PageRank follow chains of edges. Swell is not sent out again
at the nodes that it passes, so these two describe the structure of the
network and not the path of the swell (see `src/centrality.py`).

Usage, from the repository root:
  python pipeline/08_centrality.py

Writes:
  results/08_centrality_summary.md    where the top nodes lie, the top nodes, agreement between the measures
  results/08_node_centrality.csv      one row per node with every measure in both networks
  results/08_sources_sinks.png        maps of the sources and sinks by strength and by PageRank
  results/08_betweenness.png          map of the betweenness
  results/08_relative_strength.png    maps of the strength with relative weights

Needs step 6. Runs for about 30 seconds and needs about 2 GB of memory.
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
from src import centrality as C  # noqa: E402
from src import figures as F  # noqa: E402
from src import measures as M  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.links import BAND_LIMIT_DEG, latitude_band  # noqa: E402
from src.maps import draw_map, neighbour_mean, position  # noqa: E402
from src.masks import INDIAN_SECTOR, MARGINAL_SEA, load_masks  # noqa: E402
from src.network import bearing_deg, load_network  # noqa: E402

TOP_SHARE = 0.05        # the summary describes the top 5% of the nodes of every measure
TOP_LISTED = 5          # and lists this many single nodes
WEST_EDGE_LON = 124.0   # nodes at or west of this longitude lie within three cells of the western box edge
BOX_DEG = 15            # size of the boxes in which the map averages the directions of the edges
BAND_NAMES = (f"north of {BAND_LIMIT_DEG:g} N", f"{BAND_LIMIT_DEG:g} S to {BAND_LIMIT_DEG:g} N",
              f"south of {BAND_LIMIT_DEG:g} S")

# column, name in the summary, what a high value means
MEASURES = (
    ("out_strength", "Out-strength", "source"),
    ("pagerank_source", "PageRank on the reversed network", "source"),
    ("out_strength_relative", "Out-strength, relative weights", "source"),
    ("pagerank_source_relative", "PageRank on the reversed network, relative weights", "source"),
    ("in_strength", "In-strength", "sink"),
    ("pagerank_sink", "PageRank", "sink"),
    ("in_strength_relative", "In-strength, relative weights", "sink"),
    ("pagerank_sink_relative", "PageRank, relative weights", "sink"),
    ("betweenness", "Betweenness", "corridor"),
)


def lat_text(latitude):
    return f"{abs(latitude):g} {'N' if latitude >= 0 else 'S'}"


def centralities(edges, nodes):
    """
    Every measure for one network, as a table with one row per node.

    PageRank and betweenness are computed among the tested nodes only: the
    other nodes have no links, and as places for the walker to jump to they
    would only thin out the values. PageRank is multiplied by the number of
    tested nodes, so 1 is the value of a node in a network of equal nodes.
    """
    n = len(nodes)
    idx = np.flatnonzero(nodes.tested.to_numpy(bool))
    compact = np.full(n, -1)
    compact[idx] = np.arange(len(idx))
    s, t = edges.source.to_numpy(), edges.target.to_numpy()
    cs, ct = compact[s], compact[t]
    q = edges.q.to_numpy()
    relative, _ = M.relative_weights(edges.distance_km, q)
    table = pd.DataFrame(np.nan, index=np.arange(n), columns=[m[0] for m in MEASURES])
    for suffix, w in (("", q), ("_relative", relative)):
        out_s, in_s = M.strengths(s, t, w, n)
        table.loc[idx, f"out_strength{suffix}"] = out_s[idx]
        table.loc[idx, f"in_strength{suffix}"] = in_s[idx]
        table.loc[idx, f"pagerank_sink{suffix}"] = C.pagerank(cs, ct, w, len(idx)) * len(idx)
        table.loc[idx, f"pagerank_source{suffix}"] = C.pagerank(cs, ct, w, len(idx), reverse=True) * len(idx)
    table.loc[idx, "betweenness"] = C.betweenness(cs, ct, -np.log(q), len(idx))
    return table


def flow_by_box(edges, lat, lon, ends):
    """
    Mean direction in which the swell travels, per box of the map, weighted by q.

    `ends` = "source" takes the edges that leave the nodes of a box and their
    direction at the start. "target" takes the edges that arrive and their
    direction at the end. Boxes with fewer than half of their nodes are left
    out. Returns the centre of every box and the mean arrow.
    """
    s, t = edges.source.to_numpy(), edges.target.to_numpy()
    if ends == "source":
        at, bearing = s, bearing_deg(lat[s], lon[s], lat[t], lon[t])
    else:                                                       # away from the source, seen at the target
        at, bearing = t, bearing_deg(lat[t], lon[t], lat[s], lon[s]) + 180
    row, col = ((lat + 61) // BOX_DEG).astype(int), ((lon - 119) // BOX_DEG).astype(int)
    box, n_boxes = row * 100 + col, 100 * (row.max() + 1)
    east, north = M.mean_direction(bearing, edges.q.to_numpy(), box[at], n_boxes)
    linked = np.bincount(box[np.unique(at)], minlength=n_boxes)
    k = np.flatnonzero(linked >= (BOX_DEG / 2) ** 2 / 2)
    return 119 + (k % 100 + 0.5) * BOX_DEG, -61 + (k // 100 + 0.5) * BOX_DEG, east[k], north[k]


def draw_pairs(masks, table, name, panels, unit, arrows=(None, None)):
    """Two maps side by side: a measure of the sources and the same measure of the sinks, with optional arrows."""
    levels = F.even_steps(min(np.nanpercentile(table[column], 99) for column, _ in panels))     # one scale for both
    with F.report_style():
        fig, axes = plt.subplots(1, 2, figsize=(F.TEXT_WIDTH, 2.15))
        for ax, (column, title), flow in zip(axes, panels, arrows):
            mesh = F.report_map(ax, masks, table[column], title, missing=F.NO_LINKS, scale=F.AMOUNT,
                                levels=levels, extend="max")
            if flow is not None:
                F.flow_arrows(ax, *flow)
            F.colour_bar(fig, mesh, ax, unit)
        F.save_report_figure(fig, name)


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    edges, nodes = load_network()
    strict = edges[edges.pass_period].reset_index(drop=True)
    tested = nodes.tested.to_numpy(bool)
    n_tested = int(tested.sum())
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    area = M.cell_area_km2(lat)
    band = latitude_band(lat)
    main_table = centralities(edges, nodes)
    strict_table = centralities(strict, nodes)
    n_top = int(round(TOP_SHARE * n_tested))

    lines = [
        "# Centrality: sources, sinks and corridors",
        "",
        f"Network of step 6, {n_tested:,} tested nodes. Sources are ranked by what they send out, sinks by what "
        "they receive, corridors by the shortest paths through them. PageRank is given as a multiple of the "
        "value that every node would have in a network of equal nodes. Relative weights divide the link "
        "measure q of an edge by the mean q of the edges of similar length.",
        "",
        "Betweenness and PageRank follow chains of edges. Swell is not sent out again at the nodes that it "
        "passes, so these two describe the structure of the network, not the path of the swell. Strength rests "
        "on direct edges.",
        "",
        f"## Where the top {100 * TOP_SHARE:g}% of the nodes lie",
        "",
        f"The {n_top} nodes with the largest value of each measure. The centre is the mean position by area. "
        "The share of the total is the share of the summed measure that these nodes hold; with equal nodes it "
        f"would be {100 * TOP_SHARE:g}%.",
        "",
        "| Measure | Ranks | " + " | ".join(BAND_NAMES) + " | Latitudes | Centre of the largest group | "
        "Share of the total | In the Indian Ocean sector | In a marginal sea |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    region = nodes.region.to_numpy()
    for column, label, kind in MEASURES:
        top = C.top_nodes(main_table[column], n_top)
        counts = np.bincount(band[top], minlength=3)
        b = int(np.argmax(counts))
        group = top[band[top] == b]
        centre = position(round(M.weighted_mean(lat[group], area[group])),
                          round(M.weighted_mean(lon[group], area[group])))
        lines.append(
            f"| {label} | {kind}s | " + " | ".join(f"{c}" for c in counts) +
            f" | {lat_text(lat[top].min())} to {lat_text(lat[top].max())} | {centre} | "
            f"{100 * main_table[column][top].sum() / main_table[column].sum():.0f}% | "
            f"{int((region[top] == INDIAN_SECTOR).sum())} | {int((region[top] == MARGINAL_SEA).sum())} |")
    top_source = C.top_nodes(main_table.pagerank_source, n_top)
    top_sink = C.top_nodes(main_table.pagerank_sink, n_top)
    in_deg = np.bincount(edges.target, minlength=len(nodes))
    out_deg = np.bincount(edges.source, minlength=len(nodes))
    lines += [
        "",
        f"- The Indian Ocean sector holds {int((tested & (region == INDIAN_SECTOR)).sum())} of the tested nodes "
        f"and the marginal seas {int((tested & (region == MARGINAL_SEA)).sum())}.",
        f"- PageRank on the reversed network collects at the nodes that nothing leads into. Its top nodes have a "
        f"median of {np.median(in_deg[top_source]):.0f} incoming edges (all tested nodes: "
        f"{np.median(in_deg[tested]):.0f}), and {int((lon[top_source] <= WEST_EDGE_LON).sum())} of them lie at "
        f"{WEST_EDGE_LON:g} E or west of it, at the western edge of the data box. Swell enters the box there "
        "from the Indian Ocean, and its sources outside the box are not in the network. The high values at the "
        "edge are therefore in part an effect of the box, and out-strength is the safer measure of a source.",
        f"- PageRank collects in the same way at the nodes that lead nowhere. Its top nodes have a median of "
        f"{np.median(out_deg[top_sink]):.0f} outgoing edges (all tested nodes: {np.median(out_deg[tested]):.0f}).",
    ]

    lines += ["", f"## The {TOP_LISTED} top nodes of each measure", "",
              "Neighbouring cells see the same swell and rank alike, so the top nodes of a measure lie together.",
              "", "| Measure | Top nodes (value) |", "|---|---|"]
    for column, label, _ in MEASURES:
        fmt = "{:.4f}" if column == "betweenness" else "{:.1f}"
        top = C.top_nodes(main_table[column], TOP_LISTED)
        lines.append(f"| {label} | " + ", ".join(
            f"{position(lat[k], lon[k])} ({fmt.format(main_table[column][k])})" for k in top) + " |")

    # ---- spread of every measure -----------------------------------------------------------------
    lines += ["", "## Spread of the measures", "",
              "The last column is the rank correlation between the value of a node and the mean value of the "
              "nodes next to it on the grid. Near 1 the measure forms regions on the map, near 0 it jumps from "
              "cell to cell.", "",
              "| Measure | Median | 95th percentile | Largest | Nodes with a value of 0 | "
              "Agreement with the neighbouring cells |", "|---|---|---|---|---|---|"]
    smooth = {}
    for column, label, _ in MEASURES:
        v = main_table[column][tested]
        fmt = "{:.5f}" if column == "betweenness" else "{:.2f}"
        around = neighbour_mean(masks, main_table[column].to_numpy())
        ok = np.isfinite(around) & np.isfinite(main_table[column].to_numpy())
        smooth[column] = spearmanr(main_table[column][ok], around[ok]).statistic
        lines.append(f"| {label} | {fmt.format(v.median())} | {fmt.format(v.quantile(0.95))} | "
                     f"{fmt.format(v.max())} | {int((v == 0).sum())} | {smooth[column]:.2f} |")
    lines += [
        "",
        f"- Betweenness agrees with its neighbouring cells at {smooth['betweenness']:.2f}, against "
        f"{smooth['out_strength']:.2f} for the out-strength. The network is dense and its paths are short "
        "(`07_statistics_summary.md`), so many chains of nearly the same cost join a pair of nodes, and small "
        "differences in q decide which single node carries the path. Betweenness therefore marks single cells "
        "and no corridors (`08_betweenness.png`).",
    ]

    # ---- agreement between the measures ----------------------------------------------------------
    def rho(a, b):
        ok = tested & np.isfinite(a) & np.isfinite(b)
        return spearmanr(a[ok], b[ok]).statistic

    def overlap(a, b):
        return len(np.intersect1d(C.top_nodes(a, n_top), C.top_nodes(b, n_top))) / n_top

    pairs = (
        ("Out-strength and PageRank on the reversed network", "out_strength", "pagerank_source"),
        ("Out-strength with q and with relative weights", "out_strength", "out_strength_relative"),
        ("PageRank on the reversed network with q and with relative weights", "pagerank_source",
         "pagerank_source_relative"),
        ("In-strength and PageRank", "in_strength", "pagerank_sink"),
        ("In-strength with q and with relative weights", "in_strength", "in_strength_relative"),
        ("PageRank with q and with relative weights", "pagerank_sink", "pagerank_sink_relative"),
        ("Out-strength and in-strength", "out_strength", "in_strength"),
        ("Betweenness and out-strength", "betweenness", "out_strength"),
        ("Betweenness and in-strength", "betweenness", "in_strength"),
    )
    lines += ["", "## Agreement between the measures", "",
              f"Rank correlation over the tested nodes, and the share of the top {100 * TOP_SHARE:g}% of the first "
              "measure that is also in the top of the second.", "",
              "| Measures | Rank correlation | Shared top nodes |", "|---|---|---|"]
    for label, a, b in pairs:
        lines.append(f"| {label} | {rho(main_table[a], main_table[b]):.2f} | "
                     f"{100 * overlap(main_table[a], main_table[b]):.0f}% |")

    lines += ["", "## Network against strict network", "",
              "The same measure in the network and in the strict network, which leaves out the edges that fail "
              "the period check.", "", "| Measure | Rank correlation | Shared top nodes |", "|---|---|---|"]
    for column, label, _ in MEASURES:
        lines.append(f"| {label} | {rho(main_table[column], strict_table[column]):.2f} | "
                     f"{100 * overlap(main_table[column], strict_table[column]):.0f}% |")

    # ---- sources and sinks by band ---------------------------------------------------------------
    lines += ["", "## Strength by latitude band", "",
              "Share of the summed strength that the nodes of each band hold, next to their share of the tested "
              "ocean area. A band that sends out more than its area is a net source.", "",
              "| Band | Area | Out-strength | In-strength | Out-strength, relative weights | "
              "In-strength, relative weights |", "|---|---|---|---|---|---|"]
    for b, name in enumerate(BAND_NAMES):
        sel = tested & (band == b)
        lines.append(f"| {name} | {100 * area[sel].sum() / area[tested].sum():.0f}% | " + " | ".join(
            f"{100 * main_table[c][sel].sum() / main_table[c][tested].sum():.0f}%"
            for c in ("out_strength", "in_strength", "out_strength_relative", "in_strength_relative")) + " |")
    text = "\n".join(lines) + "\n"
    (RESULTS / "08_centrality_summary.md").write_text(text)
    print(text)

    out = pd.DataFrame({"node_id": nodes.node_id, "latitude": lat, "longitude": lon, "tested": tested})
    out = pd.concat([out, main_table, strict_table.add_suffix("_strict")], axis=1)
    out.to_csv(RESULTS / "08_node_centrality.csv", index=False, float_format="%.6g")

    # ---- figure: sources and sinks ---------------------------------------------------------------
    draw_pairs(masks, main_table, "08_sources_sinks", (("out_strength", F.lettered("a", "Out-strength")),
                                                       ("in_strength", F.lettered("b", "In-strength"))), "sum of q",
               [flow_by_box(edges, lat, lon, ends) for ends in ("source", "target")])
    draw_pairs(masks, main_table, "08_pagerank", (("pagerank_source", F.lettered("a", "PageRank on the reversed network")),
                                                  ("pagerank_sink", F.lettered("b", "PageRank"))),
               "multiple of the equal share")

    # ---- figure: betweenness ---------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8))
    for ax, table, title in ((axes[0], main_table, "betweenness, network (dark grey: node without links)"),
                             (axes[1], strict_table, "betweenness, strict network")):
        mesh = draw_map(ax, masks, table.betweenness, title, cmap="inferno", vmin=0,
                        vmax=np.nanpercentile(main_table.betweenness, 99))
    axes[0].set_ylabel("latitude (degrees north)")
    fig.colorbar(mesh, ax=axes, shrink=0.8, label="share of the shortest paths")
    fig.savefig(RESULTS / "08_betweenness.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---- figure: relative strength ---------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8))
    vmax = np.nanpercentile(np.concatenate([main_table.out_strength_relative, main_table.in_strength_relative]), 99)
    for ax, column, title in ((axes[0], "out_strength_relative", "out-strength with relative weights"),
                              (axes[1], "in_strength_relative", "in-strength with relative weights")):
        mesh = draw_map(ax, masks, main_table[column], title, vmin=0, vmax=vmax)
    axes[0].set_ylabel("latitude (degrees north)")
    fig.colorbar(mesh, ax=axes, shrink=0.8, label="sum of q over the mean q at the distance of the edge")
    fig.savefig(RESULTS / "08_relative_strength.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
