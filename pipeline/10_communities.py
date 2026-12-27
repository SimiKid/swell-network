#!/usr/bin/env python3
"""
Step 10: communities of the swell network, the swell basins (Milestone 7, second half).

Divides the tested nodes into communities with the Louvain method, which
searches the division with the largest modularity (`src/communities.py`).
The step then asks three questions about the division:

1. Is it stable? The method is run from ten seeds. The agreement between the
   runs (adjusted Rand index) shows whether the borders are a property of
   the network or of the run.
2. Does it depend on our choices? The division is repeated on the strict
   network, with relative weights (the link measure divided by the mean of
   the edges of similar length), without weights, and with a lower and a
   higher resolution.
3. Is it more than chance and more than geography? The largest modularity
   that Louvain finds in the network is compared with what it finds in
   random networks of the configuration model and of the distance model
   (`src/nullmodels.py`). These random networks have no weights, so this
   comparison uses the network without weights.

The division that is reported is the run with the largest modularity. The
summary lists its communities, the swell that crosses between them, and how
far each variant agrees with it.

Usage, from the repository root:
  python pipeline/10_communities.py

Writes:
  results/10_community_summary.md      the communities, the flow between them, stability, variants, null models
  results/10_node_communities.csv      one row per node with its community in every variant
  results/10_communities.png           map of the communities
  results/10_community_variants.png    maps of the division in four variants
  results/10_community_flow.png        link measure summed from community to community

Needs step 6. Runs for about 3 minutes and needs about 3 GB of memory.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap, to_rgb
from scipy.ndimage import minimum_filter

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import communities as K  # noqa: E402
from src import figures as F  # noqa: E402
from src import measures as M  # noqa: E402
from src import nullmodels as N  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.maps import draw_map, node_grid, position  # noqa: E402
from src.masks import load_masks  # noqa: E402
from src.network import load_network  # noqa: E402

RESOLUTIONS = (0.5, 2.0)        # other resolutions than src.communities.RESOLUTION
N_NULL = 5                      # random networks per null model
MIN_NODES = 20                  # communities below this size are listed together as small
LABEL_ALONG, LABEL_BESIDE = 13, 4       # place of a share: degrees from the start of its arrow and beside it
ARROW_SHARE = 0.10              # the map shows the flows from basin to basin above this share
COLOURS = (*F.MAP_GROUPS, F.SKY, F.YELLOW, "#8c564b", "#5b4b9a", "#7f7f7f")


def lat_text(latitude):
    return f"{abs(latitude):g} {'N' if latitude >= 0 else 'S'}"


def best_run(s, t, w, n, resolution=K.RESOLUTION, seeds=K.SEEDS):
    """Louvain from every seed. Returns the division with the largest modularity, its Q and all divisions."""
    runs = [K.louvain(s, t, w, n, resolution, seed) for seed in seeds]
    q = [K.modularity(s, t, w, labels, resolution) for labels in runs]
    best = int(np.argmax(q))
    return runs[best], q[best], runs, q


def community_map(ax, masks, labels_full, title):
    """Map of a division with one colour per community; communities beyond the colour list share the last one."""
    shown = np.where(labels_full >= 0, np.minimum(labels_full, len(COLOURS) - 1), np.nan)
    return draw_map(ax, masks, shown, title, cmap=ListedColormap(COLOURS),
                    norm=BoundaryNorm(np.arange(len(COLOURS) + 1) - 0.5, len(COLOURS)))


def label_places(masks, labels_full, centres):
    """
    A place for the number of every basin: the cell nearest to its centre with only cells of the basin around it.

    The centre itself can lie on land or at a border, for example for the
    basin around Australia.
    """
    grid = node_grid(masks, labels_full.astype(float))
    lon, lat = np.meshgrid(masks.longitude.values, masks.latitude.values)
    places = {}
    for number, (x, y) in centres.items():
        inside = minimum_filter(grid == number - 1, size=5, mode="constant")
        distance = np.where(inside, np.hypot(lon - x, lat - y), np.inf)
        k = int(np.argmin(distance))
        places[number] = np.array([lon.flat[k], lat.flat[k]] if np.isfinite(distance.flat[k]) else [x, y])
    return places


def text_colour(background):
    """White on a dark colour and dark on a light one, by the brightness of the colour."""
    return F.INK if np.dot(to_rgb(background), (0.299, 0.587, 0.114)) > 0.5 else "white"


def draw_basins(masks, labels_full, centres, shares):
    """
    Map of the reported division.

    `centres` holds the centre of each large basin. `shares` is the matrix of
    `flow_between` divided by its row sums: the share of the link measure sent
    out by a basin (row) that ends in another (column). Shares above
    ARROW_SHARE are drawn as arrows, wider for a larger share, with the number
    beside the arrow in the basin that sends.
    """
    with F.report_style():
        fig, ax = plt.subplots(figsize=(4.1, 2.95))
        shown = np.where(labels_full >= 0, np.minimum(labels_full, len(COLOURS) - 1), np.nan)
        F.report_map(ax, masks, shown, missing=F.NO_LINKS, colours=COLOURS)
        F.outline(ax, masks, shown)
        places = label_places(masks, labels_full, centres)
        for a, b in zip(*np.nonzero(shares > ARROW_SHARE)):
            if a != b:
                start, end = places[a + 1], places[b + 1]
                width = 4 * shares[a, b]
                ax.annotate("", end, xytext=start, zorder=3,
                            arrowprops={"arrowstyle": "-|>,head_length=0.4,head_width=0.16",
                                        "mutation_scale": 8 + 3 * width, "color": "white", "lw": width,
                                        "shrinkA": 7, "shrinkB": 7, "joinstyle": "miter",
                                        "path_effects": F.halo(width + 0.6)})
                along = (end - start) / np.hypot(*(end - start))
                beside = LABEL_BESIDE * (1 + 0.6 * abs(along[1])) * np.array([-along[1], along[0]])     # text is wide
                x, y = start + LABEL_ALONG * along + beside
                ax.text(x, y, f"{100 * shares[a, b]:.0f}%", ha="center", va="center", fontsize=6.5, zorder=4,
                        color=text_colour(COLOURS[a]))
        for number, (x, y) in places.items():
            ax.text(x, y, str(number), ha="center", va="center", fontsize=9, fontweight="bold", zorder=4,
                    color=text_colour(COLOURS[number - 1]))
        F.map_key(fig, (F.NO_LINKS, "no links"))
        F.save_report_figure(fig, "10_communities")


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    edges, nodes = load_network()
    strict = edges[edges.pass_period]
    idx = np.flatnonzero(nodes.tested.to_numpy(bool))
    n = len(idx)
    compact = np.full(len(nodes), -1)
    compact[idx] = np.arange(n)
    lat, lon = nodes.latitude.to_numpy()[idx], nodes.longitude.to_numpy()[idx]
    area = M.cell_area_km2(lat)
    s, t, q = compact[edges.source.to_numpy()], compact[edges.target.to_numpy()], edges.q.to_numpy()
    ss, st, sq = compact[strict.source.to_numpy()], compact[strict.target.to_numpy()], strict.q.to_numpy()
    relative, _ = M.relative_weights(edges.distance_km, q)
    ones = np.ones(len(s))

    labels, q_best, runs, q_runs = best_run(s, t, q, n)
    print(f"network: Q {q_best:.3f}", flush=True)
    n_comm = int(labels.max()) + 1
    sizes = np.bincount(labels)
    large = np.flatnonzero(sizes >= MIN_NODES)

    # ---- variants --------------------------------------------------------------------------------
    variants = {"network, link measure q (reported)": (labels, q_best)}
    for name, (vs, vt, vw, res) in {
        "strict network": (ss, st, sq, K.RESOLUTION),
        "relative weights": (s, t, relative, K.RESOLUTION),
        "without weights": (s, t, ones, K.RESOLUTION),
        f"resolution {RESOLUTIONS[0]:g}": (s, t, q, RESOLUTIONS[0]),
        f"resolution {RESOLUTIONS[1]:g}": (s, t, q, RESOLUTIONS[1]),
    }.items():
        variants[name] = best_run(vs, vt, vw, n, res, seeds=K.SEEDS[:3])[:2]
        print(f"{name}: Q {variants[name][1]:.3f}", flush=True)

    # ---- null models, without weights ------------------------------------------------------------
    distance = gc_km(lat[:, None], lon[:, None], lat[None, :], lon[None, :])
    share = N.edge_share_by_distance(s, t, distance)
    out_deg = np.bincount(s, minlength=n)
    rng = np.random.default_rng([N.SEED, 10])
    null_q = {"configuration model": [], "distance model": []}
    null_count = {"configuration model": [], "distance model": []}
    for k in range(N_NULL):
        for model, (rs, rt) in (("configuration model", N.swap_edges(s, t, n, rng)[:2]),
                                ("distance model", N.distance_network(out_deg, distance, share, rng))):
            found = K.louvain(rs, rt, np.ones(len(rs)), n, seed=0)
            null_q[model].append(K.modularity(rs, rt, np.ones(len(rs)), found))
            null_count[model].append(int((np.bincount(found) >= MIN_NODES).sum()))
        print(f"null models {k + 1} of {N_NULL}", flush=True)
    del distance

    # ---- summary ---------------------------------------------------------------------------------
    flow = K.flow_between(s, t, q, labels)
    inside = np.diag(flow)
    lines = [
        "# Communities of the network: swell basins",
        "",
        f"Louvain method on the {n:,} tested nodes with the link measure q as weight, from {len(K.SEEDS)} seeds. "
        f"The division reported is the run with the largest modularity. Communities with fewer than {MIN_NODES} "
        "nodes are listed as small.",
        "",
        f"- Modularity Q: {q_best:.3f} (the {len(K.SEEDS)} runs: {min(q_runs):.3f} to {max(q_runs):.3f}).",
        f"- Communities: {n_comm}, of which {len(large)} have {MIN_NODES} nodes or more. "
        f"The small ones hold {int(sizes[sizes < MIN_NODES].sum())} nodes.",
        f"- Share of the link measure inside the communities: {100 * inside.sum() / flow.sum():.0f}%.",
        "",
        "## The communities",
        "",
        "The centre is the mean position by area. The share kept inside is the share of the link measure of "
        "the outgoing edges of a community that ends in the same community.",
        "",
        "| Community | Nodes | Share of the area | Latitudes | Longitudes | Centre | Kept inside | "
        "Sent out / received from outside |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for c in large:
        sel = labels == c
        sent, received = flow[c].sum() - inside[c], flow[:, c].sum() - inside[c]
        lines.append(
            f"| {c + 1} | {int(sel.sum())} | {100 * area[sel].sum() / area.sum():.0f}% | "
            f"{lat_text(lat[sel].min())} to {lat_text(lat[sel].max())} | {lon[sel].min():g} to {lon[sel].max():g} E | "
            f"{position(round(M.weighted_mean(lat[sel], area[sel])), round(M.weighted_mean(lon[sel], area[sel])))} | "
            f"{100 * inside[c] / flow[c].sum():.0f}% | {sent / received:.2f} |")
    lines += ["", "- A ratio of sent to received above 1 marks a basin that feeds others, below 1 a basin that "
              "is fed.",
              "", "## Swell between the communities", "",
              "Share of the link measure of the outgoing edges of each community (row) that ends in each "
              "community (column).", "",
              "| From \\ to | " + " | ".join(str(c + 1) for c in large) + " |",
              "|---|" + "---|" * len(large)]
    for a in large:
        lines.append(f"| {a + 1} | " + " | ".join(f"{100 * flow[a, b] / flow[a].sum():.0f}%" for b in large) + " |")

    agreement = [K.adjusted_rand(runs[a], runs[b]) for a in range(len(runs)) for b in range(a + 1, len(runs))]
    with_best = [K.adjusted_rand(labels, run) for run in runs]
    lines += [
        "", "## Stability across the seeds", "",
        f"- Adjusted Rand index between two runs: mean {np.mean(agreement):.2f}, lowest {min(agreement):.2f}, "
        f"highest {max(agreement):.2f} (1 is identical, 0 is chance).",
        f"- Number of communities with {MIN_NODES} nodes or more in the runs: "
        f"{min((np.bincount(r) >= MIN_NODES).sum() for r in runs)} to "
        f"{max((np.bincount(r) >= MIN_NODES).sum() for r in runs)}.",
        f"- Runs that agree with the reported division at 0.9 or more: "
        f"{sum(a >= 0.9 for a in with_best) - 1} of the other {len(runs) - 1}.",
        "", "## Variants", "",
        "Agreement of each variant with the reported division (adjusted Rand index). Each variant is the best "
        f"of {len(K.SEEDS[:3])} runs.", "",
        f"| Variant | Communities with {MIN_NODES} nodes or more | Modularity Q | Agreement with the reported division |",
        "|---|---|---|---|",
    ]
    for name, (found, q_found) in variants.items():
        lines.append(f"| {name} | {int((np.bincount(found) >= MIN_NODES).sum())} | {q_found:.3f} | "
                     f"{K.adjusted_rand(labels, found):.2f} |")
    unweighted_q = variants["without weights"][1]
    lines += [
        "",
        "- The modularity depends on the resolution by its definition, so the values of the two last rows "
        "cannot be compared with the others. Their number of communities and their agreement can.",
        "", "## Against the null models", "",
        "The random networks have no weights, so the network is taken without weights here. Louvain is run on "
        f"{N_NULL} random networks of each model, and the modularity that it finds is compared.", "",
        f"| Network | Modularity Q | Communities with {MIN_NODES} nodes or more |", "|---|---|---|",
        f"| network, without weights | {unweighted_q:.3f} | "
        f"{int((np.bincount(variants['without weights'][0]) >= MIN_NODES).sum())} |",
    ]
    for model in null_q:
        lines.append(f"| {model} | {np.mean(null_q[model]):.3f} ({min(null_q[model]):.3f} to "
                     f"{max(null_q[model]):.3f}) | {min(null_count[model])} to {max(null_count[model])} |")
    lines += [
        "",
        f"- The configuration model has almost no communities (Q {np.mean(null_q['configuration model']):.3f}), "
        "so the degrees do not explain the division.",
        f"- The distance model reaches Q {np.mean(null_q['distance model']):.3f}, "
        f"{100 * np.mean(null_q['distance model']) / unweighted_q:.0f}% of the network. A network in which only "
        "the distance decides who is linked also falls into compact regions. The modularity of the swell "
        "network lies above it, so the basins are sharper than geography alone makes them, but most of the "
        "modularity is geography."
        if np.mean(null_q['distance model']) < unweighted_q else
        f"- The distance model reaches Q {np.mean(null_q['distance model']):.3f}, at or above the network. The "
        "division is not more than geography.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "10_community_summary.md").write_text(text)
    print(text)

    # ---- node table ------------------------------------------------------------------------------
    out = pd.DataFrame({"node_id": nodes.node_id, "latitude": nodes.latitude, "longitude": nodes.longitude,
                        "tested": nodes.tested})
    full = {}
    for name, column in (("network, link measure q (reported)", "community"), ("strict network", "community_strict"),
                         ("relative weights", "community_relative"), ("without weights", "community_unweighted"),
                         (f"resolution {RESOLUTIONS[0]:g}", "community_low_resolution"),
                         (f"resolution {RESOLUTIONS[1]:g}", "community_high_resolution")):
        values = np.full(len(nodes), -1)
        values[idx] = variants[name][0] + 1             # communities are numbered from 1, 0 means no community
        out[column] = values
        full[name] = values - 1
    out.loc[~out.tested, [c for c in out.columns if c.startswith("community")]] = 0
    out.to_csv(RESULTS / "10_node_communities.csv", index=False)

    # ---- figures ---------------------------------------------------------------------------------
    centres = {c + 1: (M.weighted_mean(lon[labels == c], area[labels == c]),
                       M.weighted_mean(lat[labels == c], area[labels == c])) for c in large}
    inside_share = np.where(np.isin(np.arange(n_comm), large), flow, 0) / flow.sum(1, keepdims=True)
    draw_basins(masks, full["network, link measure q (reported)"], centres, inside_share)

    fig, axes = plt.subplots(2, 2, figsize=(14, 9.4))
    for ax, name in zip(axes.ravel(), ("strict network", "relative weights", f"resolution {RESOLUTIONS[0]:g}",
                                       f"resolution {RESOLUTIONS[1]:g}")):
        community_map(ax, masks, full[name], f"{name}: agreement {K.adjusted_rand(labels, variants[name][0]):.2f}")
    for ax in axes[:, 0]:
        ax.set_ylabel("latitude (degrees north)")
    fig.savefig(RESULTS / "10_community_variants.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.6, 4.8))
    shown = flow[np.ix_(large, large)] / flow[large].sum(1, keepdims=True)
    mesh = ax.imshow(shown, cmap="viridis", vmin=0, vmax=1)
    for a in range(len(large)):
        for b in range(len(large)):
            ax.text(b, a, f"{100 * shown[a, b]:.0f}", ha="center", va="center",
                    color="white" if shown[a, b] < 0.6 else "black", fontsize=9)
    ax.set_xticks(range(len(large)), [str(c + 1) for c in large])
    ax.set_yticks(range(len(large)), [str(c + 1) for c in large])
    ax.set_xlabel("to community")
    ax.set_ylabel("from community")
    ax.set_title("share of the outgoing link measure (%)", loc="left")
    fig.colorbar(mesh, ax=ax, shrink=0.8)
    fig.savefig(RESULTS / "10_community_flow.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
