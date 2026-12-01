#!/usr/bin/env python3
"""
Step 5: links between nodes and their significance (Milestone 4).

For every ordered pair of nodes i -> j, counts how often events at j follow
events at i after a delay of 6 hours to 14 days, finds the delay where this
happens most often and tests the result against chance. The chance values
come from the same scan with the events shifted by whole years, which keeps
the season of every event. A link is significant when it is above the 99.9th
percentile of the chance values of pairs with similar event numbers. The
method is explained in `src/links.py`. The step needs the events of step 4.

The filters for swell speed and direction are Milestone 5. This step reports
the share of links whose distance and delay fit swell speeds only as a check.

Usage, from the repository root:
  python pipeline/05_build_links.py

Runs for about 10 minutes (one scan for the real events and 20 for the shifts).

Writes:
  data/processed/links.nc              one row per significant link, the tested nodes, the thresholds
  results/05_link_summary.md           counts, thresholds per group, delays, speeds, comparison with one threshold
  results/05_distance_vs_delay.png     distance against delay of the significant links, with swell speeds
  results/05_links_per_node.png        maps of the outgoing and incoming links per node
  results/05_links_example.png         links from a storm-track node and links into Hawaii
  results/05_chance_distribution.png   link measure of the real pairs and of the shifted pairs

Read the result with `src.links.load_links`.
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
from src import links as L  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.events import event_matrix, load_events, node_columns  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.masks import load_masks, node_table  # noqa: E402

# Check only, not a filter: deep-water swell of about 8 to 25 s travels 500 to 1,700 km per day.
# The same range was used in the feasibility study. The filter itself is Milestone 5.
SPEED_RANGE = (500.0, 1700.0)

# Nodes of the example figure: the storm of January 2016 (see step 4) and Hawaii.
EXAMPLE_SOURCE = (38.0, 190.0)
EXAMPLE_TARGET = (22.0, 202.0)

# The shift whose chance values are drawn in 05_chance_distribution.png.
PLOTTED_SHIFT = 10


def nearest_node(nodes, position):
    return int(np.argmin(gc_km(nodes.latitude.to_numpy(), nodes.longitude.to_numpy(), *position)))


def group_rows(groups, edges, tail, q, sig):
    rows = []
    for g in range(len(edges) - 1):
        mask = groups == g
        rows.append({"group": g, "lo": edges[g], "hi": edges[g + 1], "pairs": int(mask.sum()),
                     "threshold": float(tail[g]), "links": int(sig[mask].sum())})
    return rows


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    nodes = node_table(masks)
    events, thresholds_events, times = load_events()
    n_all = np.bincount(events.node_id, minlength=len(nodes))
    tested = np.flatnonzero(n_all >= L.MIN_EVENTS)
    M = len(tested)
    print(f"{M} of {len(nodes)} nodes have at least {L.MIN_EVENTS} events and are tested.")

    E = event_matrix(events, len(times), len(nodes))[:, tested].astype(np.float32)
    start = time.time()
    q, lag = L.lag_scan(E, E)
    t_scan = time.time() - start
    print(f"Scan of the real events: {t_scan:.0f} s")

    groups, edges = L.pair_groups(n_all[tested])
    tail = L.ChanceTail(groups, n_scans=len(L.SHIFT_YEARS))
    single = np.zeros_like(groups)
    np.fill_diagonal(single, -1)
    tail_one = L.ChanceTail(single, n_scans=len(L.SHIFT_YEARS))
    plotted = None
    for k in L.SHIFT_YEARS:
        start = time.time()
        q_chance, _ = L.lag_scan(E, L.shift_years(E, k))
        tail.add(q_chance)
        tail_one.add(q_chance)
        if k == PLOTTED_SHIFT:
            plotted = q_chance[groups >= 0]
        print(f"  chance scan, shift {k:2d} years: {time.time() - start:.0f} s")
    thr = tail.thresholds()
    thr_one = tail_one.thresholds()
    sig = L.significance(q, groups, thr)
    sig_one = L.significance(q, single, thr_one)
    del q_chance

    links = L.links_table(q, lag, sig, tested, groups, thr)
    L.write_links(links, tested, thr, edges)

    # ---- checks ---------------------------------------------------------------------------------
    lat = nodes.latitude.to_numpy()[tested]
    lon = nodes.longitude.to_numpy()[tested]
    off = groups >= 0
    n_pairs = int(off.sum())
    i, j = np.nonzero(sig)
    dist = gc_km(lat[i], lon[i], lat[j], lon[j])
    lag_days = lag[i, j] / L.STEPS_PER_DAY
    half = 0.5 / L.STEPS_PER_DAY        # half a time step of tolerance on the delay

    def fits_speed(d, days):
        return (d >= SPEED_RANGE[0] * np.clip(days - half, 0, None)) & (d <= SPEED_RANGE[1] * (days + half))

    fit = fits_speed(dist, lag_days)
    # the same check on pairs that are not significant, as a reference
    ni, nj = np.nonzero(off & ~sig)
    pick = np.linspace(0, len(ni) - 1, min(len(ni), 2_000_000)).astype(int)
    ni, nj = ni[pick], nj[pick]
    fit_ref = fits_speed(gc_km(lat[ni], lon[ni], lat[nj], lon[nj]), lag[ni, nj] / L.STEPS_PER_DAY)
    far = lag_days >= 1
    speed = dist[far] / lag_days[far]
    reciprocal = sig & sig.T
    out_deg, in_deg = sig.sum(1), sig.sum(0)
    south = lat < -20
    max_lag = L.max_lag_steps()

    lines = [
        "# Links",
        "",
        f"Events of step 4, {len(times)} time steps. Delays from {L.MIN_LAG_STEPS * 6} h to {L.MAX_LAG_DAYS} days, "
        f"counted with a tolerance of {L.TOLERANCE_STEPS} time step on either side.",
        "",
        "## Method",
        "",
        f"- Tested nodes: {M} of {len(nodes)}, those with at least {L.MIN_EVENTS} events. "
        f"The other {len(nodes) - M} nodes have no links.",
        f"- Ordered pairs tested: {n_pairs:,}.",
        f"- Chance values: the same scan with the events of the target node shifted by 1 to "
        f"{L.SHIFT_YEARS[-1]} whole years ({len(L.SHIFT_YEARS)} scans, {n_pairs * len(L.SHIFT_YEARS):,} values). "
        "No random numbers are used.",
        f"- Threshold: {L.SIG_PCT}th percentile of the chance values, separately in {L.N_GROUPS} groups of pairs "
        "with similar sqrt(n_i n_j).",
        f"- Time: {t_scan:.0f} s per scan.",
        "",
        "## Counts",
        "",
        f"- Significant links: {len(links):,} of {n_pairs:,} ordered pairs ({100 * len(links) / n_pairs:.2f}%).",
        f"- Expected by chance at the {L.SIG_PCT}th percentile: about {n_pairs * (100 - L.SIG_PCT) / 100:,.0f} "
        f"({100 - L.SIG_PCT:.1f}% of the pairs).",
        f"- Links in both directions (i -> j and j -> i): {int(reciprocal.sum()) // 2:,} pairs.",
        f"- Outgoing links per tested node: median {np.median(out_deg):.0f}, max {out_deg.max()}, "
        f"without any {int((out_deg == 0).sum())}.",
        f"- Incoming links per tested node: median {np.median(in_deg):.0f}, max {in_deg.max()}, "
        f"without any {int((in_deg == 0).sum())}.",
        f"- Link measure q of the significant links: median {np.median(links.q):.3f}.",
        "",
        "## Delays",
        "",
        f"- Delay of the significant links: median {np.median(lag_days):.2f} days, "
        f"middle half {np.percentile(lag_days, 25):.2f} to {np.percentile(lag_days, 75):.2f} days.",
        f"- At the shortest delay ({L.MIN_LAG_STEPS * 6} h): {100 * np.mean(lag[i, j] == L.MIN_LAG_STEPS):.1f}%. "
        f"At the longest ({L.MAX_LAG_DAYS} days): {100 * np.mean(lag[i, j] == max_lag):.1f}%.",
        f"- Distance of the significant links: median {np.median(dist):,.0f} km, "
        f"90th percentile {np.percentile(dist, 90):,.0f} km.",
        "",
        "## Check against swell speeds (not a filter)",
        "",
        f"- Share of significant links whose distance and delay fit {SPEED_RANGE[0]:.0f} to "
        f"{SPEED_RANGE[1]:.0f} km per day: {100 * fit.mean():.0f}%. Non-significant pairs: {100 * fit_ref.mean():.0f}%.",
    ]
    if far.any():
        lines.append(f"- Implied speed of links with a delay of 1 day or more: median {np.median(speed):,.0f} km per day, "
                     f"middle half {np.percentile(speed, 25):,.0f} to {np.percentile(speed, 75):,.0f}. "
                     "Swell of 12 to 20 s travels 810 to 1,350 km per day.")
    lines += [
        "",
        "## Thresholds per group",
        "",
        "Groups of pairs by sqrt(n_i n_j), the geometric mean of the two event numbers.",
        "",
        "| Group | sqrt(n_i n_j) | Pairs | Threshold | Links |",
        "|---|---|---|---|---|",
    ]
    for r in group_rows(groups, edges, thr, q, sig):
        lines.append(f"| {r['group']} | {r['lo']:.0f} to {r['hi']:.0f} | {r['pairs']:,} | {r['threshold']:.3f} | {r['links']:,} |")
    lines += [
        "",
        "## Comparison with one threshold for all pairs",
        "",
        f"- One threshold: q > {thr_one[0]:.3f}, {int(sig_one.sum()):,} links.",
        f"- Share of the links that start south of 20 S: {100 * south[i].mean():.0f}% with the thresholds per group, "
        f"{100 * south[np.nonzero(sig_one)[0]].mean():.0f}% with one threshold "
        f"({100 * south.mean():.0f}% of the tested nodes lie there).",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "05_link_summary.md").write_text(text)
    print(text)

    # ---- distance against delay -----------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 5.2))
    hb = ax.hexbin(lag_days, dist, gridsize=(56, 40), bins="log", cmap="viridis", mincnt=1)
    x = np.linspace(0, L.MAX_LAG_DAYS, 50)
    for period, style in ((10, ":"), (14, "--"), (20, "-.")):
        v = 9.81 * period / (4 * np.pi) * 86.4
        ax.plot(x, v * x, style, color="#d62728", lw=1.2, label=f"{period} s swell ({v:,.0f} km/day)")
    ax.set_ylim(0, np.percentile(dist, 99.5) * 1.05)
    ax.set_xlabel("delay (days)")
    ax.set_ylabel("great-circle distance (km)")
    ax.set_title("Significant links: distance against delay", loc="left")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.colorbar(hb, ax=ax, label="links")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULTS / "05_distance_vs_delay.png", dpi=150)
    plt.close(fig)

    # ---- links per node -------------------------------------------------------------------------
    rows, cols = node_columns(masks)
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8))
    vmax = np.percentile(np.concatenate([out_deg, in_deg]), 99)
    for ax, deg, name in ((axes[0], out_deg, "outgoing"), (axes[1], in_deg, "incoming")):
        grid = np.full(masks.node.shape, np.nan)
        full = np.full(len(nodes), np.nan)
        full[tested] = deg
        grid[rows, cols] = full
        mesh = ax.pcolormesh(masks.longitude, masks.latitude, grid, cmap="viridis", vmin=0, vmax=vmax, shading="nearest")
        ax.set_aspect("equal")
        ax.set_title(f"{name} links per node (grey: not tested)", loc="left")
        ax.set_xlabel("longitude (degrees east)")
        ax.set_facecolor("#d9d9d9")
        untested = np.zeros(masks.node.shape, bool)
        untested[rows, cols] = np.isnan(full)
        ax.pcolormesh(masks.longitude, masks.latitude, np.where(untested, 1.0, np.nan), cmap="Greys",
                      vmin=0, vmax=2, shading="nearest")
    axes[0].set_ylabel("latitude (degrees north)")
    fig.colorbar(mesh, ax=axes, shrink=0.8, label="links")
    fig.savefig(RESULTS / "05_links_per_node.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---- example: links from the storm node and into Hawaii -------------------------------------
    pos = {int(n): k for k, n in enumerate(tested)}
    src_node = nearest_node(nodes, EXAMPLE_SOURCE)
    tgt_node = nearest_node(nodes, EXAMPLE_TARGET)
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8))
    for ax, node, outgoing in ((axes[0], src_node, True), (axes[1], tgt_node, False)):
        grid = np.full(masks.node.shape, np.nan)
        if node in pos:
            k = pos[node]
            linked = sig[k] if outgoing else sig[:, k]
            delay = (lag[k] if outgoing else lag[:, k]) / L.STEPS_PER_DAY
            full = np.full(len(nodes), np.nan)
            full[tested[linked]] = delay[linked]
            grid[rows, cols] = full
        land = np.where(masks.node.values == 1, np.nan, 1.0)
        ax.pcolormesh(masks.longitude, masks.latitude, land, cmap="Greys", vmin=0, vmax=4, shading="nearest")
        mesh = ax.pcolormesh(masks.longitude, masks.latitude, grid, cmap="plasma", vmin=0, vmax=L.MAX_LAG_DAYS,
                             shading="nearest")
        la, lo = nodes.latitude[node], nodes.longitude[node]
        ax.scatter([lo], [la], marker="*", s=260, c="#2ca02c", edgecolor="white", zorder=3)
        ax.set_aspect("equal")
        ax.set_xlabel("longitude (degrees east)")
        n_links = int(np.isfinite(grid).sum())
        if outgoing:
            ax.set_title(f"Links from node {node} ({la:.0f} N, {lo:.0f} E): {n_links} targets", loc="left")
        else:
            ax.set_title(f"Links into node {node} near Hawaii ({la:.0f} N, {lo:.0f} E): {n_links} sources", loc="left")
    axes[0].set_ylabel("latitude (degrees north)")
    fig.colorbar(mesh, ax=axes, shrink=0.8, label="delay (days)")
    fig.savefig(RESULTS / "05_links_example.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---- link measure of real and shifted pairs -------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 4.2))
    bins = np.linspace(0, np.percentile(q[off], 99.9) * 1.2, 120)
    ax.hist(q[off], bins=bins, histtype="step", lw=1.5, color="#1f77b4", label="real events", log=True)
    ax.hist(plotted, bins=bins, histtype="step", lw=1.5, color="#7f7f7f",
            label=f"events shifted by {PLOTTED_SHIFT} years (chance)", log=True)
    for t in (thr.min(), thr.max()):
        ax.axvline(t, color="#d62728", ls="--", lw=1)
    ax.text(thr.max(), ax.get_ylim()[1] * 0.3, "  thresholds\n  of the groups", color="#d62728", fontsize=8)
    ax.set_xlabel("link measure q (best delay)")
    ax.set_ylabel("ordered pairs")
    ax.set_title("Link measure of real and shifted events", loc="left")
    ax.legend(frameon=False, fontsize=8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULTS / "05_chance_distribution.png", dpi=150)
    plt.close(fig)

    print(f"Written: {L.LINK_FILE}, results/05_link_summary.md, results/05_distance_vs_delay.png, "
          "results/05_links_per_node.png, results/05_links_example.png, results/05_chance_distribution.png")


if __name__ == "__main__":
    main()
