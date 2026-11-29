#!/usr/bin/env python3
"""
Step 3: clean the buoy records.

Reads all NDBC files of the 13 stations, removes missing-value codes and
sensor faults, and puts wave height and dominant period on one hourly grid
from 2005 to 2025. Hours in which the neighbouring stations 51001 and 51101
disagree are kept and marked with a quality flag at both stations. The rules
are explained in
`src/buoys.py`. The step also finds the network node nearest to each buoy and
chooses one station per node for the validation. It needs the masks of step 2.

Usage, from the repository root:
  python pipeline/03_clean_buoys.py

Writes:
  data/processed/buoys_hourly.nc     wave height, period and quality flag, station x hour
  results/03_buoy_summary.md         every cleaning rule with its row count, flagged periods
  results/03_buoy_stations.csv       position, coverage, nearest node and counts per station
  results/03_buoy_files.csv          row counts per file and cleaning rule
  results/03_buoy_coverage.png       share of valid hours per station and year

Read the result with `src.buoys.load_buoys`. It hides the flagged hours by
default.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import buoys as B  # noqa: E402
from src.era5 import PROCESSED, RESULTS  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.masks import load_masks  # noqa: E402


def main():
    PROCESSED.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    node = masks.node.values == 1
    LAT, LON = np.meshgrid(masks.latitude.values, masks.longitude.values, indexing="ij")
    node_lat, node_lon, node_id = LAT[node], LON[node], masks.node_id.values[node]

    time = B.hourly_index()
    positions = B.station_positions()
    n_st = len(B.STATIONS)
    wvht = np.full((n_st, len(time)), np.nan, np.float32)
    dpd = np.full_like(wvht, np.nan)
    stations, file_logs = [], []
    for k, station in enumerate(B.STATIONS):
        hourly, log, missing_years = B.clean_station(station)
        file_logs.append(log)
        if hourly is not None:
            wvht[k], dpd[k] = hourly["WVHT"].values, hourly["DPD"].values
        lat, lon = positions[station]
        dist = gc_km(lat, lon, node_lat, node_lon)
        near = int(np.argmin(dist))
        stations.append({
            "station": station, "lat": lat, "lon": lon,
            "files": len(log), "years_without_file": " ".join(str(y) for y in missing_years),
            "node_id": int(node_id[near]), "node_lat": float(node_lat[near]),
            "node_lon": float(node_lon[near]), "node_km": round(float(dist[near])),
        })
    table = pd.DataFrame(stations)
    files = pd.concat(file_logs, ignore_index=True)

    # quality flag from the difference to the neighbouring buoy
    suspect = np.zeros(wvht.shape, np.int8)
    flag_lines = []
    for one, two in B.NEIGHBOUR_PAIRS:
        i, j = B.STATIONS.index(one), B.STATIONS.index(two)
        flag = B.suspect_hours(pd.Series(wvht[i], index=time), pd.Series(wvht[j], index=time))
        suspect[i] |= flag
        suspect[j] |= flag
        for first, last in B.flag_periods(flag, time):
            inside = (time >= pd.Timestamp(first)) & (time < pd.Timestamp(last) + pd.Timedelta(days=1))
            flag_lines.append(f"| {first} | {last} | "
                              f"{int(np.isfinite(wvht[i, inside]).sum()):,} | "
                              f"{int(np.isfinite(wvht[j, inside]).sum()):,} | "
                              f"{int((np.isfinite(wvht[i, inside]) & np.isfinite(wvht[j, inside])).sum()):,} |")

    valid = np.isfinite(wvht)
    usable = valid & (suspect == 0)
    table["valid_hours"] = valid.sum(1)
    table["suspect_hours"] = (valid & (suspect == 1)).sum(1)
    table["usable_hours"] = usable.sum(1)
    table["coverage_pct"] = np.round(100 * usable.mean(1), 1)
    table["period_coverage_pct"] = np.round(100 * (usable & np.isfinite(dpd)).mean(1), 1)
    table["validation"] = B.validation_stations(list(B.STATIONS), table["node_id"].tolist(),
                                                table["coverage_pct"].tolist()).astype(int)
    per_station = files.groupby("station")[["rows", "no_height", "zero_height", "low_height",
                                            "dropped_period", "kept"]].sum()
    table = table.join(per_station.add_suffix("_rows").rename(columns={"rows_rows": "rows_read"}), on="station")
    table.to_csv(RESULTS / "03_buoy_stations.csv", index=False)
    files.to_csv(RESULTS / "03_buoy_files.csv", index=False)

    ds = xr.Dataset(
        {
            "wvht": (("station", "time"), wvht, {"long_name": "significant wave height", "units": "m"}),
            "dpd": (("station", "time"), dpd, {"long_name": "dominant wave period", "units": "s"}),
            "suspect": (("station", "time"), suspect, {
                "long_name": "quality flag",
                "comment": "1 = hour lies in a period in which the station and its neighbouring buoy disagree, "
                           "0 = no objection. The flag is set at both buoys and does not say which one is right. "
                           "Flagged values are kept in wvht and dpd.",
            }),
            "lat": ("station", table["lat"].values),
            "lon": ("station", table["lon"].values),
            "node_id": ("station", table["node_id"].values),
            "validation": ("station", table["validation"].values.astype(np.int8), {
                "comment": "1 = station used in the comparison with ERA5, one per node",
            }),
        },
        coords={"station": list(B.STATIONS), "time": time},
        attrs={"source": "NOAA NDBC standard meteorological data, cleaned by pipeline/03_clean_buoys.py"},
    )
    compress = {"zlib": True, "complevel": 4}
    ds.to_netcdf(B.BUOY_FILE, encoding={"wvht": compress, "dpd": compress, "suspect": compress})

    # summary: every rule with its row count
    total = files.sum(numeric_only=True).astype(int)
    drops = "; ".join(f"{s} from {a} to {b}" for s, a, b in B.DROPPED_PERIODS)
    pairs = "; ".join(f"{a} and {b}" for a, b in B.NEIGHBOUR_PAIRS)
    pair_head = " | ".join(f"Flagged hours with data, {s}" for s in B.NEIGHBOUR_PAIRS[0])
    skipped = table.loc[table["validation"] == 0, "station"].tolist()
    lines = [
        "# Buoy cleaning",
        "",
        f"{len(files)} files of {n_st} stations, {B.FIRST_YEAR} to {B.LAST_YEAR}. "
        "The rules are explained in `src/buoys.py`. Each row is counted under the first rule that removes it.",
        "",
        "## Rows",
        "",
        "| Rule | Constant | Rows |",
        "|---|---|---|",
        f"| Rows read | | {total['rows']:,} |",
        f"| Removed: wrong number of columns | | {total['malformed']:,} |",
        f"| Removed: no wave height (code 99.00) | `MISSING_CODE` | {total['no_height']:,} |",
        f"| Removed: wave height 0.00 | | {total['zero_height']:,} |",
        f"| Removed: wave height above 0 and below {B.MIN_HEIGHT} m | `MIN_HEIGHT` | {total['low_height']:,} |",
        f"| Removed: failing sensor ({drops}) | `DROPPED_PERIODS` | {total['dropped_period']:,} |",
        f"| Rows kept | | {total['kept']:,} |",
        "",
        f"- Of the rows without a wave height, {total['no_height_but_period']:,} carry a period. It is dropped with the row.",
        f"- Of the rows with wave height 0.00, {total['zero_height_and_period']:,} also have period 0.00. "
        "The others have period 99.00.",
        f"- Of the rows kept, {total['kept_without_period']:,} have no period (99.00 or 0.00). "
        "The height is kept and the period is missing.",
        "",
        "## Hours",
        "",
        "The kept rows are assigned to the nearest full hour and averaged per hour.",
        "",
        "| Step | Station hours |",
        "|---|---|",
        f"| Hours in the grid ({n_st} stations x {len(time):,} hours) | {wvht.size:,} |",
        f"| Hours with a wave height | {int(valid.sum()):,} |",
        f"| Of these flagged as suspect | {int((valid & (suspect == 1)).sum()):,} |",
        f"| Usable hours | {int(usable.sum()):,} |",
        "",
        "## Quality flag",
        "",
        f"Neighbouring stations checked against each other: {pairs}. A day is suspect when the running median over "
        f"{B.FLAG_WINDOW_DAYS} days of the daily relative difference is above {B.FLAG_MAX_REL_DIFF} "
        "(`FLAG_MAX_REL_DIFF`). The relative difference is the root mean square difference of the two buoys divided "
        "by their mean height. A period runs across gaps until the two buoys are seen to agree again.",
        "",
        "The flag shows that the two buoys disagree. It does not show which one is right. ERA5 is not used to decide "
        "this, because both buoys are later compared with ERA5. The flag is therefore set at both stations. "
        "Flagged hours stay in the file and are marked in the variable `suspect`.",
        "",
        f"| First day | Last day | {pair_head} | Hours with data at both |",
        "|---|---|---|---|---|",
        *flag_lines,
        "",
        "## Validation",
        "",
        "The comparison with ERA5 uses one station per node and ignores the flagged hours of every station "
        f"(`load_buoys(validation_only=True)`). Not used: {', '.join(skipped) if skipped else 'none'}, "
        "because another station lies in the same node. In the flagged periods the station that represents the "
        "shared node is excluded as well, so the validation has no buoy at that node then.",
        "",
        "## Stations",
        "",
        "Coverage is the share of usable hours from 2005 to 2025.",
        "",
        "| Station | Node | Distance to node | Coverage | Suspect hours | Used in validation |",
        "|---|---|---|---|---|---|",
    ]
    lines += [f"| {r.station} | {r.node_id} | {r.node_km} km | {r.coverage_pct:.1f}% | {r.suspect_hours:,} | "
              f"{'yes' if r.validation else 'no'} |" for r in table.itertuples()]
    text = "\n".join(lines) + "\n"
    (RESULTS / "03_buoy_summary.md").write_text(text)

    # share of usable hours per station and year
    years = np.arange(time.year.min(), time.year.max() + 1)
    cover = np.array([[usable[k, time.year == y].mean() for y in years] for k in range(n_st)])
    fig, ax = plt.subplots(figsize=(10, 4.6))
    blues = LinearSegmentedColormap.from_list("blues", ["#f0efec", "#9ec5f4", "#2a78d6", "#0d366b"])
    im = ax.pcolormesh(years, np.arange(n_st), 100 * cover, cmap=blues, vmin=0, vmax=100,
                       shading="nearest", edgecolors="#fcfcfb", linewidth=1.5)
    ax.set_yticks(np.arange(n_st), [f"{s}  ({c:.0f}%)" for s, c in zip(B.STATIONS, table["coverage_pct"])])
    ax.set_xticks(years[::2])
    ax.invert_yaxis()
    ax.set_xlabel("year")
    ax.set_ylabel("station (coverage 2005 to 2025)")
    ax.set_title("Usable hours of wave height, per station and year", loc="left")
    fig.colorbar(im, ax=ax, label="usable hours (%)")
    for side in ax.spines.values():
        side.set_visible(False)
    ax.tick_params(length=0)
    fig.tight_layout()
    fig.savefig(RESULTS / "03_buoy_coverage.png", dpi=150)
    plt.close(fig)

    print(text)
    print("Written: data/processed/buoys_hourly.nc, results/03_buoy_summary.md, results/03_buoy_stations.csv, "
          "results/03_buoy_files.csv, results/03_buoy_coverage.png")


if __name__ == "__main__":
    main()
