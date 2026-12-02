#!/usr/bin/env python3
"""
Step 6: filters for speed, land and direction, and the swell network (Milestone 5).

Keeps only the significant links of step 5 that can be travelling swell:
- speed: distance over travel time between the group speeds of 10 s and 25 s swell,
- land: no more than 200 km of the great-circle path over land,
- direction: the swell at the target comes from the source (within 45 degrees).
The filters are explained in `src/network.py`. The step also checks on the
data that ERA5 gives the swell direction as "coming from", and counts the
edges for other values of the filter constants.

Usage, from the repository root:
  python pipeline/06_filter_network.py

Writes:
  data/processed/network.nc          edges with weight, travel time, distance, speed, direction; all nodes
  results/06_network_summary.md      links removed by each filter, convention check, sensitivity, network counts
  results/06_filter_steps.png        distance against delay before and after the filters
  results/06_direction_check.png     swell direction at the target against the bearing to the source
  results/06_edges_per_node.png      maps of outgoing and incoming edges per node
  results/06_coast_sources.png       sources of four coasts, coloured by travel time

Read the result with `src.network.load_network` (add `as_graph=True` for a networkx DiGraph).
"""
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import network as W  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.events import STEP_HOURS, load_events, node_columns  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.links import BAND_LIMIT_DEG, latitude_band, load_links  # noqa: E402
from src.masks import REGIONS, load_masks, node_table  # noqa: E402

# Other values of the filter constants, for the sensitivity table. One is changed at a time.
SPEED_VARIANTS = {"{:,.0f} to {:,.0f} km/day (feasibility study)".format(*W.FEASIBILITY_SPEED_RANGE):
                      W.FEASIBILITY_SPEED_RANGE,
                  "12 to 25 s swell": (float(W.group_speed_km_day(12)), W.SPEED_RANGE[1])}
LAND_VARIANTS = (0.0, 500.0, np.inf)
DIRECTION_VARIANTS = (30.0, 60.0, np.inf)

# Coasts of the example figure (target positions; the nearest tested node is used).
COASTS = (("Hawaii (north shore)", 22.0, 202.0), ("California", 36.0, 236.0),
          ("central Chile", -34.0, 286.0), ("eastern Australia", -34.0, 152.0))


def fmt_tol(x, unit):
    return "none" if np.isinf(x) else f"{x:g} {unit}"


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    nodes = node_table(masks)
    events, _, times = load_events()
    links, tested = load_links()
    n_events = np.bincount(events.node_id, minlength=len(nodes))
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    src, tgt = links.source.to_numpy(), links.target.to_numpy()
    lag = links.lag_steps.to_numpy().astype(int)
    dist = gc_km(lat[src], lon[src], lat[tgt], lon[tgt])
    print(f"{len(links):,} significant links of step 5.")

    # Land and direction are computed for every link that passes the widest speed range,
    # so that all variants of the sensitivity table come from the same numbers.
    widest = (min(r[0] for r in [W.SPEED_RANGE, *SPEED_VARIANTS.values()]),
              max(r[1] for r in [W.SPEED_RANGE, *SPEED_VARIANTS.values()]))
    cand = np.flatnonzero(W.speed_ok(dist, lag, widest))
    start = time.time()
    land_km = np.full(len(links), np.nan)
    leaves = np.zeros(len(links), bool)
    land_km[cand], leaves[cand] = W.land_on_paths_chunked(lat[src[cand]], lon[src[cand]], lat[tgt[cand]],
                                                          lon[tgt[cand]], masks.category.values,
                                                          masks.latitude.values, masks.longitude.values)
    print(f"Land along {len(cand):,} paths: {time.time() - start:.0f} s")
    start = time.time()
    mean_dir = np.full(len(links), np.nan)
    dir_len = np.full(len(links), np.nan)
    n_matched = np.zeros(len(links), np.int64)
    window = links.window_steps.to_numpy().astype(int)
    mean_dir[cand], dir_len[cand], n_matched[cand] = W.matched_directions(events, src[cand], tgt[cand],
                                                                         window[cand], n_steps=len(times))
    print(f"Directions of {len(cand):,} links: {time.time() - start:.0f} s")
    expected = W.bearing_deg(lat[tgt], lon[tgt], lat[src], lon[src])     # from the target towards the source
    diff_from = W.angle_diff_deg(mean_dir, expected)

    def keep(speed_range=W.SPEED_RANGE, land_tol=W.LAND_TOL_KM, dir_tol=W.DIRECTION_TOL_DEG):
        s = W.speed_ok(dist, lag, speed_range)
        with np.errstate(invalid="ignore"):
            l_ok = s & (land_km <= land_tol)
            d_ok = l_ok & ((diff_from <= dir_tol) | (np.isinf(dir_tol) & (n_matched > 0)))
        return s, l_ok, d_ok

    ok_speed, ok_land, ok_dir = keep()
    final = ok_dir
    lag_days = lag / W.STEPS_PER_DAY
    edges = pd.DataFrame({
        "source": src[final], "target": tgt[final], "q": links.q.to_numpy()[final],
        "lag_steps": lag[final], "lag_h": links.lag_h.to_numpy()[final],
        "distance_km": dist[final], "speed_km_day": dist[final] / lag_days[final],
        "direction_deg": mean_dir[final], "bearing_to_source_deg": expected[final],
        "direction_diff_deg": diff_from[final], "direction_spread": 1 - dir_len[final],
        "matched_events": n_matched[final], "land_km": land_km[final],
    })
    is_tested = np.zeros(len(nodes), bool)
    is_tested[tested] = True
    node_out = pd.DataFrame({"node_id": nodes.node_id, "latitude": lat, "longitude": lon,
                             "region": nodes.region, "events": n_events, "tested": is_tested})
    W.write_network(edges, node_out)

    # ---- convention check -----------------------------------------------------------------------
    sl = ok_land & (n_matched > 0)
    conv_median = np.nanmedian(diff_from[sl])
    opposite = 180 - W.DIRECTION_TOL_DEG
    near_share = 100 * np.nanmean(diff_from[sl] <= W.DIRECTION_TOL_DEG)     # swell from the source
    far_share = 100 * np.nanmean(diff_from[sl] >= opposite)                 # swell from the opposite side

    # ---- summary --------------------------------------------------------------------------------
    n0 = len(links)
    out_deg = np.bincount(edges.source, minlength=len(nodes))[tested]
    in_deg = np.bincount(edges.target, minlength=len(nodes))[tested]
    def reciprocal_pairs(mask):
        code = src[mask].astype(np.int64) * len(nodes) + tgt[mask]
        back = tgt[mask].astype(np.int64) * len(nodes) + src[mask]
        return int(np.isin(code, back).sum()) // 2

    recip = reciprocal_pairs(final)
    band = latitude_band(lat)             # the bands of the link step: 0 north, 1 tropics, 2 south
    cross = band[edges.source] + band[edges.target] == 2      # north <-> south
    cross &= band[edges.source] != 1
    too_fast = edges.speed_km_day > W.SPEED_RANGE[1]
    region_name = {k: REGIONS[k] for k in range(1, len(REGIONS))}
    lines = [
        "# Swell network",
        "",
        "## Filters",
        "",
        f"- Speed: distance over travel time between {W.SPEED_RANGE[0]:,.0f} and {W.SPEED_RANGE[1]:,.0f} km per day "
        f"(group speed of {W.MIN_PERIOD_S:g} s and {W.MAX_PERIOD_S:g} s swell), with {W.TOLERANCE_STEPS * STEP_HOURS} h of "
        "tolerance on the travel time.",
        f"- Land: at most {W.LAND_TOL_KM:g} km of the great-circle path over land cells, path sampled every "
        f"{W.PATH_STEP_KM:g} km.",
        f"- Direction: circular mean of the swell direction at the matched target events within "
        f"{W.DIRECTION_TOL_DEG:g} degrees of the bearing from the target to the source.",
        "",
        "| Step | Links left | Removed | Share of the significant links left |",
        "|---|---|---|---|",
        f"| significant links (step 5) | {n0:,} | | 100% |",
    ]
    prev = n0
    for name, mask in (("speed", ok_speed), ("land", ok_land), ("direction", ok_dir)):
        k = int(mask.sum())
        lines.append(f"| {name} | {k:,} | {prev - k:,} | {100 * k / n0:.1f}% |")
        prev = k
    lines += [
        "",
        f"- Paths that leave the data box (not known there, not counted as land): "
        f"{100 * leaves[ok_speed].mean():.1f}% of the links that pass the speed filter.",
        f"- Links that pass speed and land but have no matched event: {int((ok_land & (n_matched == 0)).sum()):,}.",
        "",
        "## Direction convention of ERA5",
        "",
        "Difference between the mean swell direction `mdts` at the target and the bearing from the target to the "
        f"source, for the {int(sl.sum()):,} links that pass speed and land, with `mdts` read as the direction the "
        "swell comes from:",
        "",
        f"- median {conv_median:.0f} degrees,",
        f"- within {W.DIRECTION_TOL_DEG:g} degrees: {near_share:.0f}% of the links, {opposite:g} degrees or more: "
        f"{far_share:.0f}%.",
        "",
        "If `mdts` were the direction the swell travels to, the differences would cluster near 180 degrees. "
        "Random directions would spread evenly, with a median of 90 degrees. "
        + ("The data therefore confirm \"coming from\", which the filter uses." if near_share > far_share else
           "WARNING: the data favour \"travelling to\". Check the filter."),
        "",
        "## Sensitivity to the filter constants",
        "",
        "One constant is changed at a time. The row in bold is the network.",
        "",
        "| Change | Edges |",
        "|---|---|",
        f"| **speed {W.SPEED_RANGE[0]:,.0f} to {W.SPEED_RANGE[1]:,.0f} km/day, land {W.LAND_TOL_KM:g} km, "
        f"direction {W.DIRECTION_TOL_DEG:g} degrees** | **{int(final.sum()):,}** |",
    ]
    for name, rng in SPEED_VARIANTS.items():
        lines.append(f"| speed {name} | {int(keep(speed_range=rng)[2].sum()):,} |")
    for tol in LAND_VARIANTS:
        lines.append(f"| land tolerance {fmt_tol(tol, 'km')} | {int(keep(land_tol=tol)[2].sum()):,} |")
    for tol in DIRECTION_VARIANTS:
        lines.append(f"| direction tolerance {fmt_tol(tol, 'degrees')} | {int(keep(dir_tol=tol)[2].sum()):,} |")
    lines += [
        "",
        "## Network",
        "",
        f"- Nodes: {len(nodes):,}, of which {len(tested):,} were tested for links.",
        f"- Edges: {len(edges):,} ({100 * len(edges) / (len(tested) * (len(tested) - 1)):.2f}% of the ordered pairs "
        "of tested nodes).",
        f"- Pairs with edges in both directions: {recip:,}.",
        f"- Outgoing edges per tested node: median {np.median(out_deg):.0f}, max {out_deg.max()}, "
        f"without any {int((out_deg == 0).sum())}.",
        f"- Incoming edges per tested node: median {np.median(in_deg):.0f}, max {in_deg.max()}, "
        f"without any {int((in_deg == 0).sum())}.",
        f"- Travel time: median {edges.lag_h.median() / 24:.2f} days, middle half "
        f"{edges.lag_h.quantile(0.25) / 24:.2f} to {edges.lag_h.quantile(0.75) / 24:.2f} days, "
        f"longest {edges.lag_h.max() / 24:.2f} days. At {W.MIN_LAG_STEPS * STEP_HOURS} h: "
        f"{100 * np.mean(edges.lag_steps == W.MIN_LAG_STEPS):.1f}%.",
        f"- Distance: median {edges.distance_km.median():,.0f} km, 90th percentile "
        f"{edges.distance_km.quantile(0.9):,.0f} km.",
        f"- Speed of edges with a travel time of 1 day or more: median "
        f"{edges.speed_km_day[edges.lag_h >= 24].median():,.0f} km per day.",
        f"- Direction difference: median {edges.direction_diff_deg.median():.0f} degrees. "
        f"Matched events per edge: median {edges.matched_events.median():.0f}.",
        f"- Weight q: median {edges.q.median():.3f}. By distance: "
        + ", ".join(f"{lo:,} to {hi:,} km {edges.q[(edges.distance_km >= lo) & (edges.distance_km < hi)].median():.2f}"
                    for lo, hi in ((0, 1000), (1000, 3000), (3000, 6000), (6000, 20000))
                    if ((edges.distance_km >= lo) & (edges.distance_km < hi)).any())
        + ". q falls with distance, so measures built on q favour near neighbours.",
        f"- Edges whose distance over travel time exceeds the group speed of {W.MAX_PERIOD_S:g} s swell "
        f"({W.SPEED_RANGE[1]:,.0f} km/day): {100 * too_fast.mean():.1f}%. They pass only through the tolerance of one "
        "time step on short travel times.",
        f"- Spread of the matched directions (1 - mean resultant length): median "
        f"{edges.direction_spread.median():.2f}, 90th percentile {edges.direction_spread.quantile(0.9):.2f}.",
        f"- Pairs with edges in both directions after each filter: significant {reciprocal_pairs(np.ones(n0, bool)):,}, "
        f"speed {reciprocal_pairs(ok_speed):,}, land {reciprocal_pairs(ok_land):,}, direction {recip:,}.",
        f"- Edges between the hemispheres (north of {BAND_LIMIT_DEG:g} N <-> south of {BAND_LIMIT_DEG:g} S): "
        f"{int(cross.sum()):,}.",
        "",
        "| Region of the source | Edges | Region of the target | Edges |",
        "|---|---|---|---|",
    ]
    region = nodes.region.to_numpy()
    for k, name in region_name.items():
        lines.append(f"| {name} | {int((region[edges.source] == k).sum()):,} | {name} | "
                     f"{int((region[edges.target] == k).sum()):,} |")
    text = "\n".join(lines) + "\n"
    (RESULTS / "06_network_summary.md").write_text(text)
    print(text)

    # ---- distance against delay, before and after ---------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    x = np.linspace(0, 14, 50)
    ymax = np.percentile(dist, 99.5) * 1.05
    for ax, mask, title in ((axes[0], np.ones(n0, bool), f"Significant links of step 5 ({n0:,})"),
                            (axes[1], final, f"Network after the filters ({int(final.sum()):,})")):
        hb = ax.hexbin(lag_days[mask], dist[mask], gridsize=(56, 40), bins="log", cmap="viridis", mincnt=1,
                       extent=(0, 14.5, 0, ymax))
        for period, style in ((W.MIN_PERIOD_S, ":"), (W.MAX_PERIOD_S, "--")):
            v = W.group_speed_km_day(period)
            ax.plot(x, v * x, style, color="#d62728", lw=1.3, label=f"{period:g} s swell ({v:,.0f} km/day)")
        ax.set_ylim(0, ymax)
        ax.set_xlabel("travel time (days)")
        ax.set_title(title, loc="left")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].set_ylabel("great-circle distance (km)")
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")
    fig.colorbar(hb, ax=axes, shrink=0.85, label="links")
    fig.savefig(RESULTS / "06_filter_steps.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---- direction check ------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 4))
    bins = np.arange(0, 181, 5)
    ax.hist(diff_from[sl], bins=bins, histtype="step", lw=1.6, color="#1f77b4", label="links")
    ax.axhline(sl.sum() * 5 / 180, color="#7f7f7f", ls=":", lw=1.2, label="random directions (even spread)")
    ax.axvspan(0, W.DIRECTION_TOL_DEG, color="#2ca02c", alpha=0.12, label=f"kept (within {W.DIRECTION_TOL_DEG:g} degrees)")
    ax.set_xlabel("difference between swell direction at the target and bearing to the source (degrees)")
    ax.set_ylabel("links")
    ax.set_title("Direction check of the links that pass speed and land", loc="left")
    ax.legend(frameon=False, fontsize=8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULTS / "06_direction_check.png", dpi=150)
    plt.close(fig)

    # ---- edges per node -------------------------------------------------------------------------
    rows, cols = node_columns(masks)
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8))
    full_out = np.full(len(nodes), np.nan)
    full_in = np.full(len(nodes), np.nan)
    full_out[tested], full_in[tested] = out_deg, in_deg
    vmax = np.nanpercentile(np.concatenate([full_out, full_in]), 99)
    for ax, full, name in ((axes[0], full_out, "outgoing"), (axes[1], full_in, "incoming")):
        grid = np.full(masks.node.shape, np.nan)
        grid[rows, cols] = full
        ax.set_facecolor("#d9d9d9")
        mesh = ax.pcolormesh(masks.longitude, masks.latitude, grid, cmap="viridis", vmin=0, vmax=vmax,
                             shading="nearest")
        untested = np.full(masks.node.shape, np.nan)
        untested[rows, cols] = np.where(np.isnan(full), 1.0, np.nan)
        ax.pcolormesh(masks.longitude, masks.latitude, untested, cmap="Greys", vmin=0, vmax=2, shading="nearest")
        ax.set_aspect("equal")
        ax.set_xlabel("longitude (degrees east)")
        ax.set_title(f"{name} edges per node (dark grey: not tested)", loc="left")
    axes[0].set_ylabel("latitude (degrees north)")
    fig.colorbar(mesh, ax=axes, shrink=0.8, label="edges")
    fig.savefig(RESULTS / "06_edges_per_node.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---- sources of four coasts -----------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(14, 9.2))
    land = np.where(masks.node.values == 1, np.nan, 1.0)
    for ax, (name, la, lo) in zip(axes.flat, COASTS):
        k = int(tested[np.argmin(gc_km(lat[tested], lon[tested], la, lo))])
        mine = edges[edges.target == k]
        full = np.full(len(nodes), np.nan)
        full[mine.source.to_numpy()] = mine.lag_h.to_numpy() / 24
        grid = np.full(masks.node.shape, np.nan)
        grid[rows, cols] = full
        ax.pcolormesh(masks.longitude, masks.latitude, land, cmap="Greys", vmin=0, vmax=4, shading="nearest")
        mesh = ax.pcolormesh(masks.longitude, masks.latitude, grid, cmap="plasma", vmin=0, vmax=14,
                             shading="nearest")
        ax.scatter([lon[k]], [lat[k]], marker="*", s=260, c="#2ca02c", edgecolor="white", zorder=3)
        ax.set_aspect("equal")
        ax.set_title(f"{name}: node {k} ({lat[k]:.0f}, {lon[k]:.0f} E), {len(mine)} sources", loc="left")
    for ax in axes[1]:
        ax.set_xlabel("longitude (degrees east)")
    for ax in axes[:, 0]:
        ax.set_ylabel("latitude (degrees north)")
    fig.colorbar(mesh, ax=axes, shrink=0.7, label="travel time (days)")
    fig.savefig(RESULTS / "06_coast_sources.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    print(f"Written: {W.NETWORK_FILE}, results/06_network_summary.md, results/06_filter_steps.png, "
          "results/06_direction_check.png, results/06_edges_per_node.png, results/06_coast_sources.png")


if __name__ == "__main__":
    main()
