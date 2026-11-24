"""Simulated data in the same file formats as the real downloads, with a known
swell speed (1000 km/day), to test the analysis pipeline end to end."""
import gzip
from pathlib import Path
import numpy as np
import pandas as pd
import xarray as xr

rng = np.random.default_rng(7)
OUT = Path(__file__).resolve().parent / "simulated_data"
(OUT / "era5").mkdir(parents=True, exist_ok=True)
(OUT / "buoys").mkdir(parents=True, exist_ok=True)

lats = np.arange(60, -1, -2.0)            # descending, like ERA5
lons = np.arange(120, 251, 2.0)
time = pd.date_range("2016-01-01", "2019-12-31 18:00", freq="6h")
T, ny, nx = len(time), len(lats), len(lons)
LAT, LON = np.meshgrid(lats, lons, indexing="ij")
land = ((LON < 140) & (LAT > 28)) | ((LON > 238) & (LAT > 30)) | ((LON < 126) & (LAT < 20))

def gc_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dl = np.radians(lon2 - lon1)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * 6371 * np.arcsin(np.sqrt(a))

# background: seasonal cycle + AR(1) noise
doy = time.dayofyear.values
season = 0.6 * np.cos(2 * np.pi * (doy - 15) / 365.25)[:, None, None] * (LAT / 60)[None]
noise = np.zeros((T, ny, nx), np.float32)
eps = rng.normal(0, 0.18, (T, ny, nx)).astype(np.float32)
for t in range(1, T):
    noise[t] = 0.85 * noise[t - 1] + eps[t]
back = 1.2 + season + noise
swell = np.zeros((T, ny, nx), np.float32)

C = 1000.0 / 4          # km per 6 h step
n_storm = 0
for t0 in range(T - 60):
    winter = np.cos(2 * np.pi * (doy[t0] - 15) / 365.25) > 0
    if rng.random() > (0.085 if winter else 0.02):
        continue
    n_storm += 1
    slat, slon = rng.uniform(36, 54), rng.uniform(150, 205)
    amp = rng.uniform(2.5, 6.0)
    d = gc_km(slat, slon, LAT, LON)
    for k in range(0, 60):
        arr = np.exp(-0.5 * ((k - d / C) / 3.0) ** 2)
        swell[t0 + k] += (amp * 900.0 / (d + 900.0) * arr).astype(np.float32)

shts = (np.clip(back, 0.2, None) + swell).astype(np.float32)
mpts = (8.0 + 7.0 * swell / (swell + 1.0) + rng.normal(0, 0.4, shts.shape)).astype(np.float32)
mdts = rng.uniform(0, 360, shts.shape).astype(np.float32)
for a in (shts, mpts, mdts):
    a[:, land] = np.nan
print("storms:", n_storm, "grid:", shts.shape)

for year in range(2016, 2020):
    sel = time.year == year
    ds = xr.Dataset(
        {v: (("valid_time", "latitude", "longitude"), a[sel]) for v, a in
         (("shts", shts), ("mpts", mpts), ("mdts", mdts))},
        coords={"valid_time": time[sel], "latitude": lats, "longitude": lons},
    )
    ds.to_netcdf(OUT / "era5" / f"era5_swell_{year}.nc")

# buoys in NDBC text format (hourly), with gaps and missing codes
stations = {"46066": (52.8, -155.0), "46006": (40.8, -137.4), "51001": (23.4, -162.3),
            "46042": (36.8, -122.4)}
lines = ["# STATION_ID | OWNER | TTYPE | HULL | NAME | PAYLOAD | LOCATION | TIMEZONE | FORECAST | NOTE", "#"]
for sid, (la, lo) in stations.items():
    lines.append(f"{sid}|N|Weather Buoy|3-meter|Test||{abs(la):.3f} N {abs(lo):.3f} W (x)|P| |")
    d = gc_km(la, lo % 360, LAT, LON)
    d[land] = 1e9
    iy, ix = np.unravel_index(np.argmin(d), d.shape)
    s = pd.Series(shts[:, iy, ix], index=time).resample("1h").interpolate()
    p = pd.Series(mpts[:, iy, ix], index=time).resample("1h").interpolate()
    s = s + rng.normal(0, 0.15, len(s))
    for year in range(2016, 2020):
        if sid == "46006" and year == 2017:
            continue                     # a missing year
        ss, pp = s[s.index.year == year], p[p.index.year == year]
        rows = ["#YY  MM DD hh mm WDIR WSPD GST  WVHT   DPD   APD MWD   PRES  ATMP  WTMP  DEWP  VIS  TIDE",
                "#yr  mo dy hr mn degT m/s  m/s     m   sec   sec degT   hPa  degC  degC  degC   mi    ft"]
        for i, (ts, h) in enumerate(ss.items()):
            if sid == "51001" and ts.month in (5, 6) and year == 2018:
                continue                 # a two-month outage
            wv, dp = (99.00, 99.00) if rng.random() < 0.03 else (max(h, 0.1), pp.iloc[i])
            rows.append(f"{ts.year} {ts.month:02d} {ts.day:02d} {ts.hour:02d} 50 999 99.0 99.0 "
                        f"{wv:5.2f} {dp:5.2f} 99.00 999 9999.0 999.0 999.0 999.0 99.0 99.00")
        with gzip.open(OUT / "buoys" / f"{sid}h{year}.txt.gz", "wt") as fh:
            fh.write("\n".join(rows) + "\n")
(OUT / "buoys" / "station_table.txt").write_text("\n".join(lines) + "\n")
print("done")
