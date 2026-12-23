#!/usr/bin/env python3
"""
Step 11: source maps for four coasts (Milestone 8).

Answers the research question for single coasts: which cells feed the coast,
how strongly, and after how many days. The coasts are Hawaii, California,
central Chile and eastern Australia (`src.sources.COASTS`). The method and
its reading are explained in `src/sources.py`.

For every coast the step reports:
- the sources and the ocean area that they cover,
- where they lie: by compass sector as seen from the coast, by swell basin
  (the communities of step 10) and by distance,
- the footprint: the share of the ocean within reach of the coast that feeds
  it, per compass sector. It shows from which directions the coast is fed,
- the travel times, and one swell speed fitted to distance against travel
  time, with the wave period that travels at this speed,
- the same numbers in the strict network, which leaves out the edges that
  are faster than their swell. Results on travel times rest on it.

Only direct edges count. "Source" means a cell upstream of the coast, not
the centre of a storm.

Usage, from the repository root:
  python pipeline/11_source_maps.py

Writes:
  results/11_source_summary.md      sources, sectors, basins, footprint, travel times and speed per coast
  results/11_coast_sources.csv      one row per coast and source
  results/11_source_maps.png        maps of the sources of each coast by link measure and by travel time
  results/11_travel_times.png       distance against travel time of the sources of each coast

Needs steps 6 and 10. Runs for about 10 seconds and needs about 1 GB of memory.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import figures as F  # noqa: E402
from src import measures as M  # noqa: E402
from src import sources as S  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.maps import position  # noqa: E402
from src.masks import load_masks  # noqa: E402
from src.network import group_speed_km_day, load_network  # noqa: E402

COMMUNITY_FILE = RESULTS / "10_node_communities.csv"
BASINS = {1: "western North Pacific", 2: "south-east Pacific", 3: "north-east Pacific",
          4: "central South Pacific", 5: "Tasman Sea and Indian Ocean sector"}
# Distances of the two circles around each coast in km, and the direction from the coast in which they are labelled.
CIRCLES_KM = {"Hawaii (north shore)": (2000, 4000, 245), "California": (2000, 4000, 222),
              "central Chile": (2000, 4000, 318), "eastern Australia": (1000, 2000, 72)}
Q_STEPS = (0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6)      # borders of the colours of the maps
DAY_STEPS = (0, 0.5, 1, 1.5, 2, 3, 4, 5)
DISTANCE_LIMITS = (1000, 3000, 5000)        # km, classes of the distance table
DAY_LIMITS = (1, 2, 4)                      # days, classes of the travel-time table


def draw_source_maps(masks, lat, lon, coast_data):
    """Maps of the sources of every coast: link measure on the left, travel time on the right."""
    with F.report_style():
        fig, axes = plt.subplots(len(coast_data), 2, figsize=(4.4, 6.0))
        bars = {}
        for row, (name, k, mine) in zip(axes, coast_data):
            src = mine.source.to_numpy()
            fails = np.zeros(len(lat), bool)
            fails[src] = ~mine.pass_period.to_numpy(bool)
            west, east, _, _ = F.COAST_WINDOWS[name]
            step = 10 if east - west < 60 else 20           # eastern Australia is drawn larger
            for ax, column, scale, levels in ((row[0], "q", F.AMOUNT, Q_STEPS), (row[1], "lag_h", F.TIME, DAY_STEPS)):
                values = np.full(len(lat), np.nan)
                values[src] = mine[column].to_numpy() / (24 if column == "lag_h" else 1)
                bars[column] = F.report_map(ax, masks, values, window=F.COAST_WINDOWS[name], lon_step=2 * step,
                                            lat_step=step, scale=scale, levels=levels, extend="max")
                F.mark_nodes(ax, lon[fails], lat[fails])
                for km in CIRCLES_KM[name][:2]:
                    F.distance_circle(ax, lon[k], lat[k], km, CIRCLES_KM[name][2])
                F.mark_coast(ax, lon[k], lat[k])
            row[0].set_title(f"{name}, {len(mine)} sources")
            row[1].tick_params(labelleft=False)
        for column, key, label in zip(axes.T, ("q", "lag_h"), ("link measure q", "travel time (days)")):
            F.colour_bar(fig, bars[key], column, label, location="bottom", shrink=0.9)
        F.save_report_figure(fig, "11_source_maps")


def draw_travel_times(coast_data):
    """Distance against travel time of the sources of every coast, with the fitted speed."""
    with F.report_style():
        fig, axes = plt.subplots(1, len(coast_data), figsize=(F.TEXT_WIDTH, 2.0), sharey=True)
        for ax, (name, _, mine) in zip(axes, coast_data):
            lag_days, dist = mine.lag_h.to_numpy() / 24, mine.distance_km.to_numpy()
            strict = mine.pass_period.to_numpy(bool)
            ax.scatter(lag_days[~strict], dist[~strict], s=6, color=F.GREY, linewidths=0,
                       label="fails the period check")
            ax.scatter(lag_days[strict], dist[strict], s=6, color=F.BLUE, linewidths=0, label="strict network")
            speed, _ = S.fitted_speed(dist[strict], lag_days[strict])
            x = np.array([0, max(lag_days.max(), 1)])
            if not np.isnan(speed):
                ax.plot(x, speed * x, color=F.VERMILION, lw=1.2, label="fitted speed, strict network")
                ax.text(0, 1.03, f"{speed:,.0f} km per day", transform=ax.transAxes, fontsize=7, color=F.SOFT)
            ax.set_title(name, pad=13)
            ax.grid()
            ax.set_xlabel("travel time (days)")
            ax.set_xlim(0, 1.05 * x[1])
            ax.yaxis.set_major_formatter("{x:,.0f}")
        axes[0].set_ylim(0, 1.05 * max(mine.distance_km.max() for _, _, mine in coast_data))
        axes[0].set_ylabel("distance (km)")
        fig.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncol=3, markerscale=2)
        F.save_report_figure(fig, "11_travel_times")


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    if not COMMUNITY_FILE.exists():
        raise FileNotFoundError(f"{COMMUNITY_FILE.name} is missing. Run pipeline/10_communities.py first.")
    masks = load_masks()
    edges, nodes = load_network()
    community = pd.read_csv(COMMUNITY_FILE).community.to_numpy()
    tested = nodes.tested.to_numpy(bool)
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    area = M.cell_area_km2(lat)
    tested_area = area[tested].sum()

    lines = [
        "# Source maps of four coasts",
        "",
        "A coast is the tested node nearest to the given position. Its sources are the nodes with an edge to "
        "it. Only direct edges count, and a source is a cell upstream of the coast, not the centre of a storm. "
        "The strict network leaves out the edges that are faster than swell of their peak period.",
        "",
        "## Overview",
        "",
        "| Coast | Node | Sources | In the strict network | Area of the sources | Share of the tested ocean | "
        "Link measure q (median) | Distance (median, farthest) | Travel time (median, longest) |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    detail, rows, coast_data = [], [], []
    for name, la, lo in S.COASTS:
        k = S.coast_node(lat, lon, tested, la, lo)
        mine = edges[edges.target == k]
        src = mine.source.to_numpy()
        strict = mine.pass_period.to_numpy(bool)
        q, lag_days, dist = mine.q.to_numpy(), mine.lag_h.to_numpy() / 24, mine.distance_km.to_numpy()
        coast_data.append((name, k, mine))
        for i in range(len(mine)):
            rows.append({"coast": name, "coast_node": k, "source": int(src[i]), "latitude": lat[src[i]],
                         "longitude": lon[src[i]], "q": q[i], "lag_h": int(mine.lag_h.iloc[i]),
                         "distance_km": round(dist[i], 1), "pass_period": bool(strict[i]),
                         "community": int(community[src[i]])})
        lines.append(
            f"| {name} | {k} at {position(lat[k], lon[k])} | {len(mine):,} | {int(strict.sum()):,} | "
            f"{area[src].sum() / 1e6:.2f} million km2 | {100 * area[src].sum() / tested_area:.1f}% | "
            f"{np.median(q):.3f} | {np.median(dist):,.0f} km, {dist.max():,.0f} km | "
            f"{np.median(lag_days):.2f} days, {lag_days.max():.2f} days |")

        # ---- detail per coast --------------------------------------------------------------------
        detail += ["", f"## {name}", "",
                   f"Node {k} at {position(lat[k], lon[k])}, in basin {community[k]} "
                   f"({BASINS.get(int(community[k]), 'small community')})."]
        sector_q = S.bearing_sectors(lat[k], lon[k], lat[src], lon[src], weights=q)
        sector_n = S.bearing_sectors(lat[k], lon[k], lat[src], lon[src])
        is_source = np.zeros(len(nodes), bool)
        is_source[src] = True
        reach = float(np.percentile(dist, 95))
        whole, per_sector = S.footprint(lat[k], lon[k], lat[tested], lon[tested], is_source[tested], area[tested],
                                        reach)
        detail += ["", "By compass sector, as seen from the coast. The footprint is the share of the tested "
                   f"ocean within {reach:,.0f} km (the distance that holds 95% of the sources) that is a source; "
                   f"over all sectors it is {100 * whole:.0f}%.", "",
                   "| | " + " | ".join(S.SECTORS) + " |", "|---|" + "---|" * 8,
                   "| Share of the sources | " + " | ".join(f"{100 * v:.0f}%" for v in sector_n) + " |",
                   "| Share of the link measure | " + " | ".join(f"{100 * v:.0f}%" for v in sector_q) + " |",
                   "| Footprint | " + " | ".join("no ocean" if np.isnan(v) else f"{100 * v:.0f}%"
                                                 for v in per_sector) + " |"]
        by_basin = pd.Series(q).groupby(community[src]).sum().sort_values(ascending=False)
        detail += ["", "- By basin (share of the link measure): " + ", ".join(
            f"{BASINS.get(int(c), 'small community')} {100 * v / q.sum():.0f}%" for c, v in by_basin.items()) + "."]
        limits = (0,) + DISTANCE_LIMITS + (np.inf,)
        detail.append("- By distance (share of the sources): " + ", ".join(
            (f"{limits[i]:,} to {limits[i + 1]:,} km" if np.isfinite(limits[i + 1]) else f"{limits[i]:,} km or more")
            + f" {100 * ((dist >= limits[i]) & (dist < limits[i + 1])).mean():.0f}%"
            for i in range(len(limits) - 1)) + ".")
        detail.append("- By travel time (share of the sources): " + ", ".join(
            f"within {d} day{'s' if d > 1 else ''} {100 * (lag_days <= d).mean():.0f}%" for d in DAY_LIMITS) + ".")
        detail.append(f"- South of the equator: {int((lat[src] < 0).sum())} sources. "
                      f"On the other side of the equator from the coast: "
                      f"{int((np.sign(lat[src]) == -np.sign(lat[k])).sum())}.")
        for label, sel in (("network", np.ones(len(mine), bool)), ("strict network", strict)):
            speed, explained = S.fitted_speed(dist[sel], lag_days[sel])
            if np.isnan(speed):
                detail.append(f"- Fitted speed, {label}: too few sources.")
                continue
            period = mine.peak_period_s.to_numpy()[sel]
            detail.append(
                f"- Fitted speed, {label}: {speed:,.0f} km per day over {int(sel.sum())} sources (the line "
                f"explains {100 * explained:.0f}% of the variation of the distance). Swell of "
                f"{S.period_of_speed(speed):.1f} s travels at this speed. The peak period measured at the "
                f"matched events of these edges has a median of {np.nanmedian(period):.1f} s, whose swell "
                f"travels {group_speed_km_day(np.nanmedian(period)):,.0f} km per day: the fitted speed is "
                f"{speed / group_speed_km_day(np.nanmedian(period)):.2f} times that.")
        detail.append(
            f"- Kept in the strict network: {100 * strict.mean():.0f}% of the sources and "
            f"{100 * q[strict].sum() / q.sum():.0f}% of the link measure. Of the sources that drop out, "
            + (f"{100 * (lag_days[~strict] <= 2).mean():.0f}% have a travel time of 2 days or less."
               if (~strict).any() else "none exist."))

    lines += detail
    crossing = sum(int((np.sign(lat[mine.source.to_numpy()]) == -np.sign(lat[k])).sum()) for _, k, mine in coast_data)
    lines += [
        "", "## Reading", "",
        "- Every coast is fed from one side. The footprint is near 100% in one or two sectors and 0% in most "
        "others, so the sources are not simply the nearest cells.",
        f"- Sources on the other side of the equator from their coast: {crossing} in all four coasts. Swell "
        "from the other hemisphere reaches Hawaii and California, but it arrives too low to give an event "
        "there (see the limitations in the report).",
        "- The sources lie on a line of distance against travel time, as travelling swell does. The fitted "
        "speed is higher than the group speed of the peak period that was measured at the same events, also in "
        "the strict network. The delays of the network are therefore somewhat shorter than the travel time of "
        "the swell that carries most of the energy.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "11_source_summary.md").write_text(text)
    print(text)
    pd.DataFrame(rows).to_csv(RESULTS / "11_coast_sources.csv", index=False, float_format="%.6g")

    draw_source_maps(masks, lat, lon, coast_data)
    draw_travel_times(coast_data)


if __name__ == "__main__":
    main()
