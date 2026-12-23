#!/usr/bin/env python3
"""
Step 2: masks for land, sea ice and non-Pacific cells.

Classifies every cell of the ERA5 box, numbers the cells that become nodes of
the network and labels each water cell as open Pacific, marginal sea or Indian
Ocean sector. The method is explained in `src/masks.py`. The step needs all
yearly files from 2005 to 2025 in `data/era5_pacific` and stops if one is
missing, because the sea-ice mask and with it the node ids depend on the
period.

Usage, from the repository root:
  python pipeline/02_build_masks.py

Writes:
  data/processed/masks.nc        categories, node flag, node ids and region labels on the grid
  results/02_nodes.csv           node id, latitude, longitude and region of every node (committed,
                                 so that every group member can check they have the same nodes)
  results/02_mask_summary.md     cell counts per category and region
  results/02_masks.png           map of the nodes by region and of the masked cells
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import figures as F  # noqa: E402
from src.era5 import PROCESSED, RESULTS  # noqa: E402
from src.masks import (CATEGORIES, INDIAN_SECTOR, ISOLATED, LAND, MARGINAL_SEA, MASK_FILE, NODE,  # noqa: E402
                       NODES_FILE, NON_PACIFIC, OPEN_PACIFIC, REGIONS, SEA_ICE, build_masks, node_table,
                       same_nodes)
from src.sources import COASTS  # noqa: E402

# One colour per class of the map: the nodes by region, then the masked cells.
MAP_CLASSES = (
    ("node, open Pacific", F.BLUE),
    ("node, marginal sea", F.GREEN),
    ("node, Indian Ocean sector", F.ORANGE),
    ("sea ice", F.PINK),
    ("non-Pacific", F.VERMILION),
    ("isolated", F.YELLOW),
    ("land", F.LAND),
)
BUOY_FILES = ("03_buoy_stations.csv", "14b_south_buoys.csv")    # positions of the buoys, written by steps 03 and 14b
COAST_LABELS = {"Hawaii (north shore)": ("Hawaii", 0, 7), "California": ("California", 15, 4),
                "central Chile": ("central Chile", -15, 0), "eastern Australia": ("eastern\nAustralia", 14, 0)}


def latitude_span(lats, hemisphere):
    """Describe a set of absolute latitudes as 'at 60 S' or 'between 46 and 60 N'."""
    if lats.min() == lats.max():
        return f"at {lats.min():.0f} {hemisphere}"
    return f"between {lats.min():.0f} and {lats.max():.0f} {hemisphere}"


def buoy_positions():
    """Latitude and longitude (degrees east) of all buoys of the validation, from the committed tables of their steps."""
    tables = [pd.read_csv(RESULTS / name) for name in BUOY_FILES if (RESULTS / name).exists()]
    lat = [t.lat if "lat" in t else t.latitude for t in tables]
    lon = [t.lon if "lon" in t else t.longitude for t in tables]
    return np.concatenate([*lat, []]), np.concatenate([*lon, []]) % 360


def draw_masks(masks):
    """
    Map of the grid cells: nodes by region, and the cells that are not nodes by the reason.

    The map also shows where the buoys and the four coasts of the source maps lie.
    """
    category, region = masks.category.values, masks.region.values
    # one class per cell: nodes by region, then the masked categories
    cls = np.full(category.shape, 6, np.int8)
    for k, reg in enumerate((OPEN_PACIFIC, MARGINAL_SEA, INDIAN_SECTOR)):
        cls[(category == NODE) & (region == reg)] = k
    for k, cat in ((3, SEA_ICE), (4, NON_PACIFIC), (5, ISOLATED), (6, LAND)):
        cls[category == cat] = k
    colours = [c for _, c in MAP_CLASSES]
    with F.report_style():
        fig, ax = plt.subplots(figsize=(5.8, 2.8))
        F.report_map(ax, masks)
        ax.pcolormesh(masks.longitude, masks.latitude, np.ma.masked_equal(cls, 6), cmap=ListedColormap(colours),
                      vmin=-0.5, vmax=len(colours) - 0.5, shading="nearest", zorder=1)
        F.parallel(ax, color="white")
        buoy_lat, buoy_lon = buoy_positions()
        buoys = ax.scatter(buoy_lon, buoy_lat, s=9, color=F.YELLOW, edgecolors=F.INK, linewidths=0.4, zorder=4,
                           label=f"buoy ({len(buoy_lat)})")
        for name, lat, lon in COASTS:
            text, right, up = COAST_LABELS[name]
            F.mark_coast(ax, lon, lat, size=8)
            ax.text(lon + right, lat + up, text, ha="center", va="center", fontsize=6.5, color="white", zorder=4,
                    path_effects=F.halo(1.2, F.INK))
        star = Line2D([], [], marker="*", color=F.STAR, markersize=7, markeredgecolor="white", markeredgewidth=0.5,
                      linestyle="none", label="coast of the source maps")
        handles = [Patch(color=c, label=f"{name} ({int((cls == k).sum()):,})")
                   for k, (name, c) in enumerate(MAP_CLASSES) if (cls == k).any()] + [buoys, star]
        ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5), handlelength=1, handleheight=1,
                  labelspacing=0.7)
        F.save_report_figure(fig, "02_masks")


def main():
    PROCESSED.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = build_masks()
    masks.to_netcdf(MASK_FILE)
    nodes = node_table(masks)
    if NODES_FILE.exists() and not same_nodes(pd.read_csv(NODES_FILE), nodes):
        print(f"Note: the node list differs from the committed {NODES_FILE.name}. "
              "Check with `git diff` before you commit it, because every later step uses these ids.")
    nodes.to_csv(NODES_FILE, index=False)

    category = masks.category.values
    lat = masks.latitude.values
    years = masks.attrs["years"].split(",")
    counts = [int((category == k).sum()) for k in range(len(CATEGORIES))]
    LAT = np.broadcast_to(lat[:, None], category.shape)
    ice_lat = LAT[category == SEA_ICE]
    gaps = (category == NODE) & (masks.valid_fraction.values < 1)

    lines = [
        "# Masks",
        "",
        f"Years used: {years[0]} to {years[-1]} ({len(years)} files, {masks.attrs['time_steps']} time steps).",
        f"A node needs valid swell data in at least {100 * masks.attrs['min_valid']:.0f}% of the time steps.",
        "",
        "| Category | Cells |",
        "|---|---|",
    ]
    lines += [f"| {name} | {n} |" for name, n in zip(CATEGORIES, counts)]
    lines += [
        f"| total | {category.size} |",
        "",
        f"- Nodes with some missing time steps: {int(gaps.sum())}.",
    ]
    region = masks.region.values
    region_rows = [(REGIONS[k], int(((region == k) & (category == NODE)).sum()),
                    int(((region == k) & (category == SEA_ICE)).sum()))
                   for k in (OPEN_PACIFIC, MARGINAL_SEA, INDIAN_SECTOR)]
    region_lines = ["", "| Region | Nodes | Sea-ice cells |", "|---|---|---|"]
    region_lines += [f"| {name} | {n} | {ice} |" for name, n, ice in region_rows]
    north, south = ice_lat[ice_lat > 0], -ice_lat[ice_lat < 0]
    if len(north):
        lines.append(f"- Sea-ice cells in the north: {len(north)}, {latitude_span(north, 'N')} "
                     "(Bering Sea, Sea of Okhotsk and nearby coasts).")
    if len(south):
        lines.append(f"- Sea-ice cells in the south: {len(south)}, {latitude_span(south, 'S')}, "
                     "where the Antarctic sea ice reaches the southern edge of the box in some winters.")
    text = "\n".join(lines + region_lines) + "\n"
    (RESULTS / "02_mask_summary.md").write_text(text)
    print(text)

    draw_masks(masks)
    print(f"Written: {MASK_FILE}, results/02_nodes.csv, results/02_mask_summary.md, results/02_masks.png")


if __name__ == "__main__":
    main()
