#!/usr/bin/env python3
"""
Step 11b (optional): why eastern Australia has so few sources.

Step 11 finds 23 sources for the coast node off Sydney (34 S 152 E), against
247 to 405 for the other three coasts. Its summary names local storms as a
likely reason: 66% of the events at this node follow a storm at the node
itself. This step tests that explanation on the nodes around the coast and
looks for other limits.

It follows the nodes on three lines:
- along the coast: the westernmost tested node of every row from 26 S to 44 S,
- offshore at 34 S and at 40 S: every node from the Australian coast across
  the Tasman Sea to New Zealand and past it to 180 E.

For every node of these lines it reports
- the number of events and of sources (edges that end at the node),
- how far a link gets through the steps of the network: significant links
  (step 5), and those that also pass the speed, land and direction filters
  (step 6),
- the share of local events, with the rule of the wind-sea extension
  (`src/windsea.py`): a storm, wind sea above the 95th percentile of the node
  and calendar month, at the node in the 48 hours before the peak of the event,
- the open ocean within 4,000 km: tested nodes whose great-circle path to the
  node passes the land filter of step 6, in all and south of 40 S, where the
  storm belt lies,
- the direction from which the swell of its events comes (ERA5 `mdts` at the
  peak), by compass sector.

The direction tells whether the node is exposed to the storm belt. Swell from
the storms south of Australia comes from the south-west. A node in the lee of
Tasmania, or of New Zealand, receives little of it.

Over all tested nodes of the region (20 S to 50 S, 140 E to 190 E) the step
also gives the rank correlation (Spearman) of the number of sources with the
share of events from the south-west and with the number of events, and it
draws both as maps. The local share is computed for the nodes of the lines
only, because it needs the total wave height at every time step.

It changes nothing in the data files and uses no random numbers.

Usage, from the repository root, after steps 2 to 6:
  python pipeline/11b_east_australia.py

Outputs:
  results/11b_east_australia.md    the lines, the funnel and the correlations
  results/11b_east_australia.csv   one row per node of the lines
  results/11b_east_australia.png   maps of the sources and of the share of swell from the south-west
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import figures as F  # noqa: E402
from src import windsea as X  # noqa: E402
from src.era5 import PROJECT_YEARS, RESULTS, open_year  # noqa: E402
from src.events import load_events, node_columns  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.maps import position  # noqa: E402
from src.masks import load_masks  # noqa: E402
from src.network import barrier_cells, land_ok, land_on_paths_chunked, load_network  # noqa: E402
from src.sources import COASTS, coast_node  # noqa: E402

REGION = (-50.0, -20.0, 140.0, 190.0)   # south, north, west, east of the maps and the correlations
COAST_ROWS = range(-26, -46, -2)        # rows of the coastal line
COAST_LON = (146.0, 160.0)              # the coastal node of a row is its westernmost tested node in this range
OFFSHORE = ((-34, range(152, 182, 2)), (-40, range(146, 182, 2)))
REACH_KM = 4000.0                       # the open ocean is counted within this distance
BELT_LAT = -40.0                        # the storm belt: south of this latitude
SW = (202.5, 247.5)                     # the south-west sector of the swell direction (coming from)
OUT = "11b_east_australia"


def direction_shares(direction):
    """Share of the events whose swell comes from each of the eight compass sectors (N, NE, ..., NW)."""
    sector = (np.floor((np.asarray(direction, float) + 22.5) / 45.0) % 8).astype(int)
    return np.bincount(sector, minlength=8) / max(len(sector), 1)


def local_shares(masks, events, ids):
    """
    Share of local events at the nodes `ids`, with the rule of `src/windsea.py`.

    Reads the swell height and the total height at these nodes only, so the
    memory stays small. Returns one share per node; events without a known
    wind sea in the look-back window are left out.
    """
    rows, cols = node_columns(masks)
    swell, total, times = [], [], []
    for year in PROJECT_YEARS:
        ds = open_year(year, ("shts",), (X.TOTAL_HEIGHT_VAR,))
        swell.append(ds.shts.values[:, rows[ids], cols[ids]].astype(np.float32))
        total.append(ds[X.TOTAL_HEIGHT_VAR].values[:, rows[ids], cols[ids]].astype(np.float32))
        times.append(ds.valid_time.values)
        ds.close()
    months = pd.DatetimeIndex(np.concatenate(times)).month.to_numpy()
    wind_sea = X.wind_sea_height(np.concatenate(total), np.concatenate(swell))
    storm, known = X.storm_steps(wind_sea, months), np.isfinite(wind_sea)
    shares = []
    for j, k in enumerate(ids):
        steps = events.step[events.node_id == k].to_numpy()
        local = X.storm_before(storm, known, steps, np.full(len(steps), j))
        shares.append(float(np.nanmean(local)) if np.isfinite(local).any() else np.nan)
    return np.array(shares)


def draw_region(masks, sources, from_sw, window, coast_lon, coast_lat):
    """Two maps of the region: the number of sources and the share of events with swell from the south-west."""
    with F.report_style():
        fig, axes = plt.subplots(1, 2, figsize=(F.TEXT_WIDTH, 2.45), sharey=True)
        for ax, values, title, limits in ((axes[0], sources, F.lettered("a", "Sources per node"),
                                           {"levels": F.even_steps(np.nanmax(sources)), "extend": "max"}),
                                          (axes[1], from_sw, F.lettered("b", "Events with swell from the south-west (%)"),
                                           {"levels": (0, 10, 20, 30, 40, 50, 60, 80, 100)})):
            mesh = F.report_map(ax, masks, values, title, window=window, missing=F.NO_LINKS, lon_step=10,
                                lat_step=10, scale=F.AMOUNT, **limits)
            F.colour_bar(fig, mesh, ax, "")
            for la, lons in OFFSHORE:
                F.limit_line(ax, la, min(lons), max(lons))
            for x, y, text in ((144.8, -30, "Australia"), (177, -47.5, "New\nZealand")):
                F.name_place(ax, x, y, text)
            F.mark_coast(ax, coast_lon, coast_lat)
        F.map_key(fig, ("coast", "coast node"), ("dashed", "lines at 34°S and 40°S"), (F.NO_LINKS, "no links"))
        F.save_report_figure(fig, OUT)


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    edges, nodes = load_network(attributes=())
    links, _ = load_network(filters=(), attributes=())
    events, _, _ = load_events()
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    tested = nodes.tested.to_numpy(bool)
    n = len(nodes)
    sources = np.bincount(edges.target, minlength=n)
    belt_sources = np.bincount(edges.target[lat[edges.source] <= BELT_LAT], minlength=n)
    from_sw = np.full(n, np.nan)
    for k, d in events.groupby("node_id").direction:
        from_sw[k] = direction_shares(d)[5]

    # ---- the nodes of the three lines ---------------------------------------------------------------
    lines_of = {}
    for la in COAST_ROWS:
        ids = np.where((lat == la) & (lon >= COAST_LON[0]) & (lon <= COAST_LON[1]) & tested)[0]
        if len(ids):
            lines_of.setdefault(int(ids[np.argmin(lon[ids])]), []).append("coast")
    for la, lons in OFFSHORE:
        for lo in lons:
            ids = np.where((lat == la) & (lon == lo) & tested)[0]
            if len(ids):
                lines_of.setdefault(int(ids[0]), []).append(f"offshore {abs(la)} S")
    ids = np.array(sorted(lines_of))
    local = local_shares(masks, events, ids)

    category, grid_lat, grid_lon = masks.category.values, masks.latitude.values, masks.longitude.values
    barrier = barrier_cells(category)
    candidates = np.where(tested)[0]
    rows = []
    for j, k in enumerate(ids):
        d = gc_km(lat[candidates], lon[candidates], lat[k], lon[k])
        near = candidates[(d > 0) & (d <= REACH_KM)]
        land_km, leaves, barrier_km = land_on_paths_chunked(
            lat[near], lon[near], np.full(len(near), lat[k]), np.full(len(near), lon[k]),
            category, grid_lat, grid_lon, barrier=barrier)
        open_ = near[land_ok(land_km, barrier_km) & ~leaves]
        mine = links[links.target == k]
        speed = mine.pass_speed.to_numpy(bool)
        land = speed & mine.pass_land.to_numpy(bool)
        shares = direction_shares(events.direction[events.node_id == k])
        rows.append({
            "node": int(k), "line": ", ".join(lines_of[k]), "latitude": lat[k], "longitude": lon[k],
            "events": int(nodes.events[k]), "local_share": round(local[j], 3),
            "from_sw": round(shares[5], 3), "from_s": round(shares[4], 3),
            "from_e_se": round(shares[2] + shares[3], 3),
            "open_ocean": len(open_), "open_belt": int((lat[open_] <= BELT_LAT).sum()),
            "significant": len(mine), "pass_speed": int(speed.sum()), "pass_land": int(land.sum()),
            "sources": int(sources[k]), "belt_sources": int(belt_sources[k]),
        })
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / f"{OUT}.csv", index=False)

    # ---- correlations over the region ------------------------------------------------------------
    south, north, west, east = REGION
    region = tested & (lat >= south) & (lat <= north) & (lon >= west) & (lon <= east)
    rho_sw = spearmanr(from_sw[region], sources[region])
    rho_ev = spearmanr(nodes.events.to_numpy()[region], sources[region])
    line_tab = table.dropna(subset=["local_share"])
    rho_local = spearmanr(line_tab.local_share, line_tab.sources)
    rho_sw_line = spearmanr(line_tab.from_sw, line_tab.sources)

    sydney = coast_node(lat, lon, tested, *[c for c in COASTS if c[0] == "eastern Australia"][0][1:])
    syd = table.set_index("node").loc[sydney]
    off = table[(table.latitude == -34) & (table.longitude >= 160) & (table.longitude <= 172)]
    kept = off.sources / off.significant                # share of the significant links that pass the filters

    # ---- summary ---------------------------------------------------------------------------------
    def row(r):
        return (f"| {int(r.node)} | {position(r.latitude, r.longitude)} | {r.line} | {r.events} | "
                f"{100 * r.local_share:.0f}% | {100 * r.from_sw:.0f}% | {100 * r.from_s:.0f}% | "
                f"{100 * r.from_e_se:.0f}% | {r.open_ocean} | {r.open_belt} | {r.significant} | "
                f"{r.pass_speed} | {r.pass_land} | {r.sources} | {r.belt_sources} |")

    head = ["| Node | Position | Line | Events | Local events | Swell from SW | from S | from E and SE | "
            f"Open ocean within {REACH_KM:,.0f} km | of it south of {abs(BELT_LAT):g} S | Significant links | "
            "+ speed | + land | Sources (+ direction) | Sources south of 40 S |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    md = [
        "# Why eastern Australia has so few sources",
        "",
        "Step 11b. The coast node off Sydney has few sources. This step follows the nodes along the coast and "
        "across the Tasman Sea and tests two explanations: local storms and the exposure of a node to the swell "
        "of the storm belt. The method is described in the docstring of `pipeline/11b_east_australia.py`.",
        "",
        "## Main numbers",
        "",
        f"- The coast node {sydney} at {position(syd.latitude, syd.longitude)} has {syd.sources} sources. Along "
        f"34 S from 160 E to 172 E the nodes have {off.sources.min()} to {off.sources.max()}.",
        f"- Local events: {100 * syd.local_share:.0f}% at the coast node and {100 * off.local_share.min():.0f}% "
        f"to {100 * off.local_share.max():.0f}% at those offshore nodes, against 17% at Hawaii (`results/ext_wind_sea.md`). Local "
        "storms are common over the whole Tasman Sea. The share falls slightly away from the coast while the "
        "sources grow tenfold, so local storms alone cannot explain the gap. Over the nodes of the lines the "
        f"rank correlation with the number of sources is {rho_local.statistic:+.2f} (p {rho_local.pvalue:.2g}) "
        f"for the local share and {rho_sw_line.statistic:+.2f} (p {rho_sw_line.pvalue:.2g}) for the share of "
        f"swell from the south-west ({len(line_tab)} nodes).",
        f"- Swell from the south-west: {100 * syd.from_sw:.0f}% of the events at the coast node, "
        f"{100 * off.from_sw.min():.0f}% to {100 * off.from_sw.max():.0f}% offshore. Over the "
        f"{int(region.sum())} tested nodes of the region the rank correlation of this share with the number of "
        f"sources is {rho_sw.statistic:+.2f} (p {rho_sw.pvalue:.2g}), and that of the number of events "
        f"{rho_ev.statistic:+.2f} (p {rho_ev.pvalue:.2g}).",
        f"- The open ocean within reach does not differ as much: {syd.open_ocean} nodes ({syd.open_belt} south "
        f"of 40 S) at the coast node against {off.open_ocean.min()} to {off.open_ocean.max()} "
        f"({off.open_belt.min()} to {off.open_belt.max()}) offshore. Paths to the coast are open, but the swell "
        "on them seldom gives events at the coast.",
        f"- The links are lost mostly at the significance test: {syd.significant} significant links at the coast node, "
        f"against {off.significant.min()} to {off.significant.max()} offshore. The filters take a larger part as well: "
        f"{100 * syd.sources / syd.significant:.0f}% of the significant links pass them at the coast node, against "
        f"{100 * kept.min():.0f}% to {100 * kept.max():.0f}% offshore.",
        "",
        "## The nodes of the lines",
        "",
        *head,
        *[row(r) for r in table.sort_values(["line", "latitude", "longitude"], ascending=[True, False, True])
          .itertuples()],
        "",
        "Local events: share of the events with a storm at the node in the 48 hours before the peak. Swell "
        "direction: sector of `mdts` at the peak of the event, the direction the swell comes from. Open ocean: "
        "tested nodes whose path to the node passes the land filter of step 6.",
        "",
        "## Limits",
        "",
        "- The shadow is read from the direction at the node, not traced along the paths. ERA5 has a 2 degree "
        "grid, which is coarse next to Tasmania and Bass Strait.",
        "- The lines are chosen by hand. The correlations over the region use all tested nodes there, but "
        "neighbouring nodes are not independent, so the p-values are too small.",
        "- The direction sectors use the mean swell direction. Two swells from different directions at the same "
        "time are mixed into one.",
    ]
    (RESULTS / f"{OUT}.md").write_text("\n".join(md) + "\n")

    # ---- figure ----------------------------------------------------------------------------------
    draw_region(masks, np.where(region, sources, np.nan), np.where(region, 100 * from_sw, np.nan),
                (west - 1, east + 1, south - 1, north + 1), lon[sydney], lat[sydney])
    print(f"Wrote results/{OUT}.md, .csv and .png")


if __name__ == "__main__":
    main()
