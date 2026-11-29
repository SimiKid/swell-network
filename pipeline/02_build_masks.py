#!/usr/bin/env python3
"""
Step 2: masks for land, sea ice and non-Pacific cells.

Classifies every cell of the ERA5 box, numbers the cells that become nodes of
the network and labels each water cell as open Pacific, marginal sea or Indian
Ocean sector. The method is explained in `src/masks.py`. The step uses all
yearly files that exist in `data/era5_pacific`. Run it again when more years
are downloaded, because the sea-ice mask depends on the period.

Usage, from the repository root:
  python pipeline/02_build_masks.py

Writes:
  data/processed/masks.nc        categories, node flag, node ids and region labels on the grid
  results/02_mask_summary.md     cell counts per category and region
  results/02_masks.png           map of the nodes by region and of the masked cells
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.era5 import PROCESSED, RESULTS  # noqa: E402
from src.masks import (CATEGORIES, INDIAN_SECTOR, ISOLATED, LAND, MARGINAL_SEA, MASK_FILE, NODE,  # noqa: E402
                       NON_PACIFIC, OPEN_PACIFIC, REGIONS, SEA_ICE, build_masks)

# One colour per class of the map: the nodes by region, then the masked cells.
MAP_CLASSES = (
    ("node, open Pacific", "#2a78d6"),
    ("node, marginal sea", "#1baf7a"),
    ("node, Indian Ocean sector", "#eda100"),
    ("sea ice", "#e87ba4"),
    ("non-Pacific", "#eb6834"),
    ("isolated", "#6250d6"),
    ("land", "#d9d8d2"),
)


def main():
    PROCESSED.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = build_masks()
    masks.to_netcdf(MASK_FILE)

    category = masks.category.values
    lat, lon = masks.latitude.values, masks.longitude.values
    years = masks.attrs["years"].split(",")
    counts = [int((category == k).sum()) for k in range(len(CATEGORIES))]
    LAT = np.broadcast_to(lat[:, None], category.shape)
    ice_lat = np.abs(LAT[category == SEA_ICE])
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
    if len(ice_lat):
        lines.append(f"- Sea-ice cells lie between {ice_lat.min():.0f} and {ice_lat.max():.0f} degrees of latitude.")
    text = "\n".join(lines + region_lines) + "\n"
    (RESULTS / "02_mask_summary.md").write_text(text)
    print(text)

    # one class per cell: nodes by region, then the masked categories
    cls = np.full(category.shape, 6, np.int8)
    for k, reg in enumerate((OPEN_PACIFIC, MARGINAL_SEA, INDIAN_SECTOR)):
        cls[(category == NODE) & (region == reg)] = k
    for k, cat in ((3, SEA_ICE), (4, NON_PACIFIC), (5, ISOLATED), (6, LAND)):
        cls[category == cat] = k
    colours = [c for _, c in MAP_CLASSES]
    fig, ax = plt.subplots(figsize=(10, 6.6))
    ax.pcolormesh(lon, lat, cls, cmap=ListedColormap(colours), vmin=-0.5, vmax=len(colours) - 0.5, shading="nearest")
    ax.set_aspect("equal")
    ax.set_xlabel("longitude (degrees east)")
    ax.set_ylabel("latitude (degrees north)")
    ax.set_title(f"Nodes by region and masked cells, ERA5 {years[0]} to {years[-1]}", loc="left")
    handles = [Patch(color=c, label=f"{name} ({int((cls == k).sum())})")
               for k, (name, c) in enumerate(MAP_CLASSES) if (cls == k).any()]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=3, frameon=False)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULTS / "02_masks.png", dpi=150)
    plt.close(fig)
    print(f"Written: {MASK_FILE.relative_to(PROCESSED.parent.parent)}, results/02_mask_summary.md, results/02_masks.png")


if __name__ == "__main__":
    main()
