#!/usr/bin/env python3
"""
Swell network feasibility test, step 3: checks on one real month of ERA5.

One month has too few events for the event network. This script uses the
continuous swell height instead:
  1. basic facts about the ERA5 file
  2. correlation between buoy wave height and ERA5 swell height at the nearest cell
  3. delay of best correlation between a source cell and every other cell

Usage:
  python 03_probe_month_check.py                 # uses ./data, writes ./results/probe_month_jan2016
  python 03_probe_month_check.py DATA_DIR OUT_DIR
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "data"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results" / "probe_month_jan2016"

_argv, sys.argv = sys.argv, sys.argv[:1]
_spec = importlib.util.spec_from_file_location("feasibility", HERE / "02_feasibility_analysis.py")
fa = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fa)
sys.argv = _argv
fa.DATA = DATA

MAX_LAG = 40            # steps of 6 h, so 10 days
MIN_CORR = 0.6
SOURCES = [(44, 170), (40, 190), (46, 180)]   # cells on the North Pacific storm track


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    files = sorted((DATA / "era5").glob("era5_swell_2016_01.nc")) or sorted((DATA / "era5").glob("probe_*.nc"))
    ds = xr.open_dataset(files[0])
    ds = ds.rename({"valid_time": "time"}) if "valid_time" in ds.coords else ds
    ds = ds.assign_coords(longitude=ds.longitude % 360).sortby("longitude").sortby("latitude")
    t = pd.DatetimeIndex(ds.time.values)
    lats, lons = ds.latitude.values, ds.longitude.values
    H, P = ds.shts.values, ds.mpts.values
    ocean = np.isfinite(H).mean(0) >= 0.99
    LAT, LON = np.meshgrid(lats, lons, indexing="ij")
    nlat, nlon = LAT[ocean], LON[ocean]
    h = H[:, ocean]
    h = np.where(np.isfinite(h), h, np.nanmean(h, 0))
    T, N = h.shape
    z = (h - h.mean(0)) / h.std(0)

    notes = ["# One real month of ERA5 (January 2016)", "",
             "## ERA5 file",
             f"- file. `{files[0].name}`, {files[0].stat().st_size / 1e6:.1f} MB",
             f"- grid. {len(lats)} x {len(lons)} cells at {abs(lats[1] - lats[0]):.0f} degrees, "
             f"{lats.min():.0f} to {lats.max():.0f} N, {lons.min():.0f} to {lons.max():.0f} E",
             f"- time. {T} steps of 6 h, {str(t[0])[:16]} to {str(t[-1])[:16]}",
             f"- ocean cells with at least 99% valid data. {N} of {ocean.size}",
             f"- swell height. median {np.nanmedian(H):.2f} m, maximum {np.nanmax(H):.2f} m",
             f"- swell period. median {np.nanmedian(P):.1f} s", ""]

    # buoys against the nearest ERA5 cell
    pos, _ = fa.station_positions()
    stations = sorted({f.name[:5] for f in (DATA / "buoys").glob("*h*.txt.gz")})
    notes += ["## Buoy wave height against ERA5 swell height at the nearest cell", "",
              "| Station | Lat | Lon | Distance to cell (km) | Buoy coverage in the month | Correlation |", "|---|---|---|---|---|---|"]
    corr = []
    for st in stations:
        if st not in pos:
            continue
        _, six, _ = fa.load_buoy(st, t)
        la, lo = pos[st][0], pos[st][1] % 360
        d = fa.gc_km(la, lo, nlat, nlon)
        cell = int(np.argmin(d))
        ok = six["WVHT"].notna().values
        r = np.corrcoef(six["WVHT"].values[ok], h[ok, cell])[0, 1] if ok.sum() > 50 else np.nan
        corr.append(r)
        notes.append(f"| {st} | {pos[st][0]:.1f} | {pos[st][1]:.1f} | {d[cell]:.0f} | {100 * ok.mean():.0f}% | "
                     + (f"{r:.2f}" if np.isfinite(r) else "no data") + " |")
    corr = np.array(corr)
    notes += ["", f"Median correlation over {int(np.isfinite(corr).sum())} stations with data. {np.nanmedian(corr):.2f}.",
              "The buoy value is the total wave height. The ERA5 value is the swell part only. "
              "Stations in Alaska and the Bering Sea have more local wind waves, which lowers the correlation there.", ""]

    # delay of best correlation from each source cell
    def best_lag(src):
        r = np.empty((MAX_LAG + 1, N))
        for lag in range(MAX_LAG + 1):
            a, b = z[: T - lag, src], z[lag:]
            a = (a - a.mean()) / a.std()
            b = (b - b.mean(0)) / b.std(0)
            r[lag] = (a[:, None] * b).mean(0)
        return r.argmax(0) / 4.0, r.max(0)

    notes += ["## Delay of best correlation from three source cells", "",
              f"For each source cell, a cell counts as a follower when its swell height correlates with the source "
              f"at {MIN_CORR} or more, at a delay of 1 day or more.", ""]
    shown = None
    for sla, slo in SOURCES:
        src = int(np.argmin(fa.gc_km(sla, slo, nlat, nlon)))
        lag, rmax = best_lag(src)
        d = fa.gc_km(nlat[src], nlon[src], nlat, nlon)
        ok = (rmax >= MIN_CORR) & (lag >= 1.0)
        if ok.any():
            sp = d[ok] / lag[ok]
            notes.append(f"- source {nlat[src]:.0f} N {nlon[src]:.0f} E. {int(ok.sum())} followers, implied speed median "
                         f"{np.median(sp):.0f} km/day, middle half {np.percentile(sp, 25):.0f} to {np.percentile(sp, 75):.0f} km/day")
            if shown is None:
                shown = (src, lag, rmax, d, ok)
        else:
            notes.append(f"- source {nlat[src]:.0f} N {nlon[src]:.0f} E. no followers")
    notes += ["", "Deep-water swell with a period of 12 to 20 s travels 810 to 1350 km/day (group speed g T / 4 pi).",
              "One month is one sample of the weather. The result depends on where the storms were in January 2016."]

    if shown is not None:
        src, lag, rmax, d, ok = shown
        fig, axes = plt.subplots(1, 2, figsize=(13, 4.4))
        ax = axes[0]
        grid = np.full(LAT.shape, np.nan)
        grid[ocean] = np.where(rmax >= MIN_CORR, lag, np.nan)
        ax.pcolormesh(lons, lats, np.where(ocean, np.nan, 1.0), cmap="Greys", vmin=0, vmax=3, shading="nearest")
        im = ax.pcolormesh(lons, lats, grid, cmap="viridis", vmin=0, vmax=8, shading="nearest")
        ax.plot(nlon[src], nlat[src], marker="*", color="red", markersize=16, markeredgecolor="white")
        plt.colorbar(im, ax=ax, label="delay of best correlation (days)")
        ax.set_title(f"Cells whose swell height follows the star cell ({nlat[src]:.0f} N, {nlon[src]:.0f} E)")
        ax.set_xlabel("longitude (degrees east)")
        ax.set_ylabel("latitude (degrees north)")
        ax = axes[1]
        ax.scatter(lag[ok], d[ok], s=8, alpha=0.5, color="#2a6f97")
        x = np.linspace(0, 10, 20)
        for period, style in ((12, "--"), (20, ":")):
            v = 9.81 * period / (4 * np.pi) * 86.4
            ax.plot(x, v * x, style, color="black", label=f"{period} s swell ({v:.0f} km/day)")
        ax.set_ylim(0, 9000)
        ax.set_xlabel("delay (days)")
        ax.set_ylabel("distance from the star cell (km)")
        ax.set_title("Distance against delay for the followers")
        ax.legend(frameon=False)
        fig.suptitle("Real ERA5 swell height, January 2016", y=1.02)
        fig.tight_layout()
        fig.savefig(OUT / "fig_delay_maps_jan2016.png", dpi=130, bbox_inches="tight")
        plt.close(fig)

    (OUT / "probe_month_notes.md").write_text("\n".join(notes) + "\n")
    print("\n".join(notes))


if __name__ == "__main__":
    main()
