#!/usr/bin/env python3
"""
The method in one figure: how swell at two cells becomes an edge of the network.

The figure follows one real edge from the North Pacific to the north shore of
Hawaii, so every value in it comes from the data:

1. Two cells of the ocean, the source and the target of the edge.
2. The swell height at both cells in some weeks of 2016, with the threshold of
   the month and the events of step 4. Lines join the events of the source to
   those of the target that follow at the delay of the edge.
3. The link measure q of the pair for every delay from 6 hours to 14 days, over
   all 21 years, with the threshold that chance exceeds in 0.1% of the cases
   (step 5). The best window of three delays is coloured, and it holds the travel time.
4. The three filters of step 6 with the values of this edge.

Needs steps 2, 4, 5 and 6 and the ERA5 file of the year. Run from the
repository root:
  python report/method_diagram.py

Writes report/method_diagram.png.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import ConnectionPatch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import figures as F  # noqa: E402
from src import links as L  # noqa: E402
from src import network as W  # noqa: E402
from src.era5 import open_year  # noqa: E402
from src.events import load_events, node_columns  # noqa: E402
from src.masks import load_masks  # noqa: E402
from src.sources import COASTS, coast_node  # noqa: E402

OUT = Path(__file__).resolve().parent / "method_diagram.png"
SOURCE = (34.0, 188.0)                      # position of the source cell
WEEKS = ("2016-01-18", "2016-02-20")        # weeks of the second panel


def link_measure(source_steps, target_steps, n_steps):
    """q of one pair for every delay in time steps, as in `src.links`: three neighbouring delays, no delay 0."""
    a, b = np.zeros(n_steps, int), np.zeros(n_steps, int)
    a[source_steps], b[target_steps] = 1, 1
    longest = L.max_lag_steps()
    count = np.array([0] + [a[:-d] @ b[d:] for d in range(1, longest + 1)] + [0])
    return (count[:-2] + count[1:-1] + count[2:]) / np.sqrt(a.sum() * b.sum())


def main():
    masks = load_masks()
    events, thresholds, times = load_events()
    links, nodes = W.load_network()
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    tested = nodes.tested.to_numpy(bool)
    i = coast_node(lat, lon, tested, *SOURCE)
    j = coast_node(lat, lon, tested, *COASTS[0][1:])
    edge = links[(links.source == i) & (links.target == j)].iloc[0]
    all_links, _ = L.load_links()
    chance = all_links.threshold[(all_links.source == i) & (all_links.target == j)].iloc[0]
    q = link_measure(events.step[events.node_id == i], events.step[events.node_id == j], len(times))
    if not np.isclose(q.max(), edge.q, atol=1e-4):
        sys.exit("The link measure of the example does not match network.nc. Run steps 04 to 06 again.")

    rows, cols = node_columns(masks)
    era5 = open_year(int(WEEKS[0][:4]), variables=("shts",)).sel(valid_time=slice(*WEEKS))
    t = pd.DatetimeIndex(era5.valid_time.values)
    days = (t - t[0]) / pd.Timedelta(days=1)

    with F.report_style():
        fig, axes = plt.subplot_mosaic([["map", "source", "q", "filters"], ["map", "target", "q", "filters"]],
                                       figsize=(F.TEXT_WIDTH, 1.75), width_ratios=(1, 1.5, 1.32, 1.3))

        ax = axes["map"]
        F.report_map(ax, masks, np.full(len(nodes), np.nan), F.lettered(1, "Two cells"), window=(175, 215, 8, 48),
                     lon_step=20, lat_step=20)
        ax.set_anchor("N")
        ax.annotate("", (lon[j], lat[j]), xytext=(lon[i], lat[i]),
                    arrowprops={"arrowstyle": "-|>", "color": F.CREAM, "lw": 1.1, "shrinkA": 4, "shrinkB": 5})
        ax.plot(lon[i], lat[i], "o", color=F.BLUE, ms=6.5, mec="white", mew=0.7, zorder=5)
        ax.plot(lon[j], lat[j], "o", color=F.TARGET, ms=6.5, mec="white", mew=0.7, zorder=5)
        F.name_place(ax, lon[i], lat[i] + 4.5, "source", fontsize=7)
        F.name_place(ax, lon[j], lat[j] - 5.5, "target", fontsize=7)

        steps, shown = {}, (pd.DatetimeIndex(events.time) >= t[0]) & (pd.DatetimeIndex(events.time) <= t[-1])
        for name, node, colour in (("source", i, F.BLUE), ("target", j, F.TARGET)):
            ax = axes[name]
            height = era5.shts.values[:, rows[node], cols[node]]
            mine = events[shown & (events.node_id == node)]
            steps[name] = [(s, (when - t[0]) / pd.Timedelta(days=1), h)
                           for s, when, h in zip(mine.step, mine.time, mine.height)]
            ax.fill_between(days, 0, height, color=colour, alpha=0.13, lw=0)
            ax.plot(days, height, color=colour, lw=1)
            ax.step(days, np.asarray(thresholds)[t.month - 1, node], where="mid", color=F.INK, lw=0.8,
                    ls=(0, (4, 3)))
            ax.plot([d for _, d, _ in steps[name]], [h for _, _, h in steps[name]], "o", color=colour, ms=5,
                    mec="white", mew=0.7, zorder=4)
            ax.set_ylim(0, 1.2 * height.max())
            ax.set_xlim(0, days[-1])
            ax.set_yticks([0, 5])
            ax.set_ylabel(f"{name} (m)", fontsize=7)
        axes["source"].set_title(F.lettered(2, "Events: height above the threshold"))
        axes["source"].tick_params(labelbottom=False)
        axes["target"].set_xlabel("days")
        for s, day, height in steps["source"]:
            for s_j, day_j, height_j in steps["target"]:
                if abs(s_j - s - edge.window_steps) <= L.TOLERANCE_STEPS:
                    fig.add_artist(ConnectionPatch((day, height), (day_j, height_j), "data", "data",
                                                   axesA=axes["source"], axesB=axes["target"], color=F.INK, lw=0.8,
                                                   arrowstyle="-|>", shrinkA=3, shrinkB=3, mutation_scale=6))

        ax = axes["q"]
        delay = np.arange(1, len(q) + 1) / L.STEPS_PER_DAY
        best = np.abs(np.arange(1, len(q) + 1) - edge.window_steps) <= L.TOLERANCE_STEPS
        ax.bar(delay, q, width=0.8 / L.STEPS_PER_DAY, color=np.where(best, F.VERMILION, F.PALE_BLUE))
        ax.axhline(chance, color=F.INK, lw=0.8, ls=(0, (4, 3)))
        ax.text(14.2, chance + 0.006, "chance", ha="right", va="bottom", fontsize=7)
        ax.text(2.9, q.max(), f"q = {edge.q:.2f}\ntravel time\n{edge.lag_h / 24:g} days", va="top", fontsize=7)
        ax.set_xlim(0, 14.3)
        ax.set_xticks([0, 7, 14])
        ax.set_xlabel("delay (days)")
        ax.set_ylabel("link measure q", fontsize=7)
        ax.set_title(F.lettered(3, "Link: more than chance"))

        ax = axes["filters"]
        ax.set_axis_off()
        ax.set_title(F.lettered(4, "Edge: passes three filters"))
        for y, name, value, limit in (
                (0.86, "Speed", f"{edge.speed_km_day:,.0f} km per day",
                 f"{W.group_speed_km_day(W.MIN_PERIOD_S):,.0f} to {W.group_speed_km_day(W.MAX_PERIOD_S):,.0f}"),
                (0.52, "Land on the path", f"{edge.land_km:,.0f} km", f"at most {W.LAND_TOL_KM:,.0f}"),
                (0.18, "Direction", f"{edge.direction_diff_deg:.0f}° from the path",
                 f"at most {W.DIRECTION_TOL_DEG:g}°")):
            ax.plot([0.01, 0.04, 0.09], [y, y - 0.05, y + 0.06], color=F.GREEN, lw=1.8, transform=ax.transAxes,
                    clip_on=False, solid_capstyle="round")
            ax.text(0.15, y, f"{name}: {value}", transform=ax.transAxes, va="center")
            ax.text(0.15, y - 0.13, f"allowed: {limit}", transform=ax.transAxes, va="center", fontsize=7,
                    color=F.SOFT)
        fig.savefig(OUT, dpi=F.DPI)
        plt.close(fig)
    print(f"Written: report/{OUT.name}. Edge {i} -> {j}: q {edge.q:.3f}, delay {edge.lag_h} h")


if __name__ == "__main__":
    main()
