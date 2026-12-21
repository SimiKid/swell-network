#!/usr/bin/env python3
"""
Step 14b (optional): validation in the southern hemisphere.

Step 14 validates ERA5, the events and the edges with 13 buoys of the North
Pacific. This step repeats its parts 1 to 3 with the buoys of
`pipeline/01c_download_south_buoys.py`: six Waverider buoys off the east
coast of Australia (Byron Bay to Eden) and NDBC 51209 off American Samoa.
The methods are those of step 14 and `src/validation.py`:

1. ERA5 against the buoys: total wave height (`swh`) and peak period
   (`pp1d`) of ERA5 at the node of each buoy, 2005 to 2024.
2. Events against the buoys: for every event at the node of a buoy, the rank
   of the measured wave height among all buoy values of the same calendar
   month.
3. Edges against the buoys: for every edge between the nodes of two buoys,
   the delay at which the wave height of the target buoy follows that of the
   source buoy best, against the travel time of the edge. No ERA5 data enter
   this delay.

Cleaning. The NSW files follow the IMOS conventions. The wave height and the
peak period are found by their CF standard names. The files of these six
stations hold no quality flags, so no value is dropped for a bad flag. If a
later version of the files has them, values whose flag is not 0 (no check),
1 (good) or 2 (probably good) are dropped. Heights below 0.2 m are dropped by
the rule of `src/buoys.py`. Station 51209 is read with
`src.buoys.read_buoy_file`, the reader of step 3. Records are assigned to
the nearest full hour and averaged, as in step 3, and then averaged onto
the six-hourly steps of ERA5 with `src.buoys.to_six_hourly`.

Every buoy is assigned to the nearest tested node. The NSW buoys lie in
70 to 100 m of water, 6 to 12 km from the shore, so they are closer to the
coast than the centre of their 2 degree cell. They measure the waves after
the shelf, while ERA5 describes the cell as a whole.

Usage, from the repository root, after steps 2 to 6 and step 1c:
  python pipeline/14b_validation_south.py

Outputs:
  results/14b_validation_south.md          the three parts as tables
  results/14b_south_buoys.csv              one row per station
  results/14b_south_edges.csv              one row per edge between buoy nodes
  results/14b_south_edges.png              travel time of the edges against the delay between the buoys
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import xarray as xr  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import validation as V  # noqa: E402
from src.buoys import MIN_HEIGHT, hourly_index, read_buoy_file, to_six_hourly  # noqa: E402
from src.era5 import DATA, PEAK_PERIOD_VAR, RESULTS, open_year  # noqa: E402
from src.events import STEP_HOURS, load_events, node_columns  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.links import max_lag_steps  # noqa: E402
from src.masks import load_masks  # noqa: E402
from src.network import load_network  # noqa: E402

BUOY_DIR = DATA / "buoys_south"
HEIGHT_VAR = "swh"
ERA5_YEARS = tuple(range(2005, 2025))       # the file for 2025 holds the swell variables only
LARGE_RANK = 90.0                           # as in step 14
GOOD_FLAGS = (0, 1, 2)                      # IMOS quality flags: no check, good, probably good
HEIGHT_NAME = "sea_surface_wave_significant_height"
PERIOD_NAME = "sea_surface_wave_period_at_variance_spectral_density_maximum"
NSW = ("Byron_Bay", "Coffs_Harbour", "Crowdy_Head", "Sydney", "Batemans_Bay", "Eden")
NDBC = {"51209": (-14.273, 189.499)}        # position of 51209 (14.273 S, 170.501 W)


def by_standard_name(ds, name):
    """The data variable with the given CF standard name, or None."""
    for var in ds.data_vars.values():
        if var.attrs.get("standard_name") == name:
            return var
    return None


def read_nsw(folder):
    """
    Read all files of one NSW station. Returns hourly height and period, and the mean position.

    Heights below `MIN_HEIGHT` are dropped, and values with a bad quality flag where a file has flags.
    """
    parts, lats, lons = [], [], []
    for path in sorted(folder.glob("*.nc")):
        with xr.open_dataset(path) as ds:
            h, p = by_standard_name(ds, HEIGHT_NAME), by_standard_name(ds, PERIOD_NAME)
            if h is None:
                continue
            time = pd.DatetimeIndex(ds[h.dims[0]].values)
            height = h.values.astype(float)
            period = p.values.astype(float) if p is not None else np.full(len(height), np.nan)
            for var, values in ((h, height), (p, period)):
                if var is not None and f"{var.name}_quality_control" in ds:
                    flag = ds[f"{var.name}_quality_control"].values
                    values[~np.isin(flag, GOOD_FLAGS)] = np.nan
            period[~np.isfinite(height)] = np.nan
            height[height < MIN_HEIGHT] = np.nan
            lats.append(float(np.nanmean(ds["LATITUDE"].values)))
            lons.append(float(np.nanmean(ds["LONGITUDE"].values)) % 360)
            parts.append(pd.DataFrame({"WVHT": height, "DPD": period}, index=time))
    if not parts:
        return None, np.nan, np.nan
    raw = pd.concat(parts).dropna(subset=["WVHT"])
    return hourly(raw), float(np.mean(lats)), float(np.mean(lons))


def read_ndbc(station):
    """Read all yearly files of one NDBC station with the reader of step 3. Returns the hourly table."""
    parts = [read_buoy_file(path)[0] for path in sorted(BUOY_DIR.glob(f"{station}h*.txt.gz"))]
    return hourly(pd.concat(parts)) if parts else None


def hourly(raw):
    """Assign records to the nearest full hour and average them, on the hourly grid of the project (as step 3)."""
    raw = raw.copy()
    if raw.index.tz is not None:
        raw.index = raw.index.tz_convert(None)
    raw.index = (raw.index + pd.Timedelta(minutes=30)).floor("h")
    return raw.groupby(level=0).mean().reindex(hourly_index())


def era5_at(masks, nodes, years=ERA5_YEARS):
    """Total wave height and peak period of ERA5 at the given nodes only, as time x node matrices."""
    rows, cols = node_columns(masks)
    h, p, t = [], [], []
    for year in years:
        ds = open_year(year, (HEIGHT_VAR, PEAK_PERIOD_VAR))
        h.append(ds[HEIGHT_VAR].values[:, rows[nodes], cols[nodes]])
        p.append(ds[PEAK_PERIOD_VAR].values[:, rows[nodes], cols[nodes]])
        t.append(ds.valid_time.values)
        ds.close()
    return np.concatenate(t), np.concatenate(h), np.concatenate(p)


def main():
    if not BUOY_DIR.exists():
        raise FileNotFoundError("data/buoys_south is missing. Run pipeline/01c_download_south_buoys.py first.")
    masks = load_masks()
    edges, nodes = load_network()
    lat, lon, tested = nodes.latitude.to_numpy(), nodes.longitude.to_numpy(), nodes.tested.to_numpy(bool)
    events, _, step_time = load_events()
    months_all = pd.DatetimeIndex(step_time).month.values

    # ---- read the buoys --------------------------------------------------------------------------
    stations, height, period, info = [], {}, {}, {}
    for name in NSW:
        table, la, lo = read_nsw(BUOY_DIR / name)
        if table is not None:
            stations.append(name)
            height[name], period[name], info[name] = table.WVHT, table.DPD, (la, lo)
    for name, pos in NDBC.items():
        table = read_ndbc(name)
        if table is not None:
            stations.append(name)
            height[name], period[name], info[name] = table.WVHT, table.DPD, pos
    if not stations:
        raise FileNotFoundError("No buoy files found in data/buoys_south.")
    node_of, km_of = {}, {}
    for s in stations:
        d = gc_km(lat, lon, *info[s])
        k = int(np.argmin(np.where(tested, d, np.inf)))
        node_of[s], km_of[s] = k, float(d[k])
    buoy_h = to_six_hourly(pd.DataFrame(height), step_time)
    buoy_p = to_six_hourly(pd.DataFrame(period), step_time)

    # ---- 1. ERA5 against the buoys, 2. events against the buoys -------------------------------------
    ids = np.array([node_of[s] for s in stations])
    times, era5_h, era5_p = era5_at(masks, ids)
    in_era5 = np.isin(step_time, times)
    rows = []
    for j, s in enumerate(stations):
        k = node_of[s]
        bh, bp = buoy_h[s].to_numpy(), buoy_p[s].to_numpy()
        hfit, pfit = V.agreement(era5_h[:, j], bh[in_era5]), V.agreement(era5_p[:, j], bp[in_era5])
        rank = V.monthly_rank(bh, months_all)
        steps = events.step.to_numpy()[events.node_id.to_numpy() == k]
        at = rank[steps]
        seen = np.isfinite(at)
        valid = pd.Series(bh, index=step_time).dropna()
        rows.append({
            "station": s, "latitude": info[s][0], "longitude": info[s][1], "node_id": k,
            "node_lat": lat[k], "node_lon": lon[k], "node_km": km_of[s],
            "first": valid.index.min().date() if len(valid) else None,
            "last": valid.index.max().date() if len(valid) else None,
            "steps": hfit["n"], "buoy_mean_m": hfit["mean"], "height_bias_m": hfit["bias"],
            "height_rmse_m": hfit["rmse"], "height_scatter": hfit["scatter"], "height_r": hfit["r"],
            "period_steps": pfit["n"], "period_bias_s": pfit["bias"], "period_rmse_s": pfit["rmse"],
            "period_r": pfit["r"], "events": len(steps), "events_with_buoy": int(seen.sum()),
            "median_rank": float(np.median(at[seen])) if seen.any() else np.nan,
            "share_large": float((at[seen] >= LARGE_RANK).mean()) if seen.any() else np.nan,
        })
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / "14b_south_buoys.csv", index=False, float_format="%.4g")

    # ---- 3. edges between the nodes of two buoys ---------------------------------------------------
    station_of = {}
    for s in stations:                      # one station per node: the first, in the order of NSW, NDBC
        station_of.setdefault(node_of[s], s)
    between = edges[edges.source.isin(station_of) & edges.target.isin(station_of) & (edges.source != edges.target)]
    anomalies = {s: V.remove_season(buoy_h[s].to_numpy(), months_all) for s in station_of.values()}
    max_lag = max_lag_steps()
    edge_rows = []
    for e in between.itertuples():
        a, b = station_of[e.source], station_of[e.target]
        lags, r = V.lagged_correlation(anomalies[a], anomalies[b], max_lag)
        lag, value = V.best_lag(lags, r)
        edge_rows.append({"source": a, "target": b, "distance_km": e.distance_km, "q": e.q,
                          "strict": bool(e.pass_period), "edge_lag_h": float(e.lag_h),
                          "buoy_lag_h": lag * STEP_HOURS, "buoy_r": value})
    edge_table = pd.DataFrame(edge_rows, columns=["source", "target", "distance_km", "q", "strict", "edge_lag_h",
                                                  "buoy_lag_h", "buoy_r"]).sort_values(["source", "distance_km"])
    edge_table.to_csv(RESULTS / "14b_south_edges.csv", index=False, float_format="%.4g")

    # ---- summary ---------------------------------------------------------------------------------
    w = table.events_with_buoy
    lines = [
        "# Validation in the southern hemisphere", "",
        "Step 14b repeats parts 1 to 3 of step 14 with buoys south of the equator. The method is described in the "
        "docstring of `pipeline/14b_validation_south.py`. Chile has no free buoy record for 2005 to 2025 "
        "(see `pipeline/01c_download_south_buoys.py`).", "",
        "## Stations", "",
        "| Station | Position | Node | Node at (km) | Record |", "|---|---|---|---|---|",
        *[f"| {r.station} | {abs(r.latitude):.2f} S {r.longitude:.2f} E | {r.node_id} ({abs(r.node_lat):g} S "
          f"{r.node_lon:g} E) | {r.node_km:.0f} | {r.first} to {r.last} |" for r in table.itertuples()],
        "", "## ERA5 against the buoys", "",
        "Total wave height and peak period of ERA5 at the node, against the buoy, 2005 to 2024.", "",
        "| Station | Steps | Mean of the buoy (m) | Bias (m) | Error (m) | Scatter index | Correlation | "
        "Period: bias (s) | Period: error (s) | Period: correlation |",
        "|---|---|---|---|---|---|---|---|---|---|",
        *[f"| {r.station} | {r.steps:,} | {r.buoy_mean_m:.2f} | {r.height_bias_m:+.2f} | {r.height_rmse_m:.2f} | "
          f"{r.height_scatter:.2f} | {r.height_r:.3f} | {r.period_bias_s:+.2f} | {r.period_rmse_s:.2f} | "
          f"{r.period_r:.2f} |" for r in table.itertuples()],
        "", "## Events against the buoys", "",
        f"Rank of the buoy height at each event among the buoy values of the same month. Unrelated events would "
        f"give a median rank of 50 and {100 - LARGE_RANK:.0f}% at rank {LARGE_RANK:.0f} or above.", "",
        f"| Station | Events at the node | With a buoy value | Median rank | Share at rank {LARGE_RANK:.0f} or above |",
        "|---|---|---|---|---|",
        *[f"| {r.station} | {r.events} | {r.events_with_buoy} | {r.median_rank:.0f} | {100 * r.share_large:.0f}% |"
          for r in table.itertuples()],
        "",
        f"- Over all stations, {100 * (table.share_large * w).sum() / w.sum():.0f}% of the {int(w.sum()):,} events "
        f"with a buoy value lie at rank {LARGE_RANK:.0f} or above.",
        "", "## Edges against the delay between the buoys", "",
    ]
    if len(edge_table):
        diff = edge_table.buoy_lag_h - edge_table.edge_lag_h
        lines += [
            "| Source | Target | Distance (km) | q | Strict network | Travel time of the edge (h) | "
            "Delay between the buoys (h) | Correlation at that delay |", "|---|---|---|---|---|---|---|---|",
            *[f"| {r.source} | {r.target} | {r.distance_km:,.0f} | {r.q:.2f} | {'yes' if r.strict else 'no'} | "
              f"{r.edge_lag_h:.0f} | {r.buoy_lag_h:.0f} | {r.buoy_r:.2f} |" for r in edge_table.itertuples()],
            "",
            f"- Direction: the target buoy follows the source buoy for {int((edge_table.buoy_lag_h > 0).sum())} of "
            f"the {len(edge_table)} edges, and the two are at the same step for "
            f"{int((edge_table.buoy_lag_h == 0).sum())}.",
            f"- Travel time: the buoy delay differs from the edge by a median of {np.median(np.abs(diff)):.0f} h, "
            f"and by 12 h or less for {int((np.abs(diff) <= 12).sum())} edges.",
        ]
    else:
        lines.append("No edge of the network joins the nodes of two buoys.")
    lines += [
        "", "## Limits", "",
        "- The NSW buoys lie close to the shore, inside the coastal cell of ERA5. Part of a difference from ERA5 "
        "comes from the shelf and from the sheltering of the coast, not from the model.",
        "- The edges between the NSW buoys are short (220 to 960 km) and run along one coast. The validation "
        "does not reach the Southern Ocean or the edges across the Pacific.",
        "- The buoy delay comes from the total wave height, so a storm that moves along the coast gives the "
        "same delay as swell. As in step 14, this test does not separate the two.",
        "- American Samoa has one buoy, so it tests ERA5 and the events, but no edge.",
    ]
    (RESULTS / "14b_validation_south.md").write_text("\n".join(lines) + "\n")

    if len(edge_table):
        fig, ax = plt.subplots(figsize=(5.6, 5.2))
        sc = ax.scatter(edge_table.edge_lag_h / 24, edge_table.buoy_lag_h / 24, c=edge_table.distance_km, s=45,
                        cmap="viridis")
        top = max(edge_table.edge_lag_h.max(), edge_table.buoy_lag_h.max()) / 24 + 0.25
        ax.plot([0, top], [0, top], color="grey", lw=1)
        ax.axhline(0, color="grey", lw=0.5)
        ax.set_xlabel("travel time of the edge (days)")
        ax.set_ylabel("delay between the two buoys (days)")
        ax.set_title("Eastern Australia: edges against the buoys", loc="left", fontsize=10)
        fig.colorbar(sc, ax=ax, label="distance (km)")
        fig.savefig(RESULTS / "14b_south_edges.png", dpi=150, bbox_inches="tight")
        plt.close(fig)
    print("Wrote results/14b_validation_south.md and the tables")


if __name__ == "__main__":
    main()
