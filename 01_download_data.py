#!/usr/bin/env python3
"""
Swell network feasibility test, step 1: download the data.

Run this on your own computer. It downloads into the folder "data" next to
this script:
  1. NOAA NDBC buoy records (no account needed)
  2. a small ERA5 swell sample from the Copernicus Climate Data Store
     (free account needed, see README.md)

Usage:
  python 01_download_data.py            # buoys, then ERA5
  python 01_download_data.py --buoys    # buoys only
  python 01_download_data.py --era5     # ERA5 only
  python 01_download_data.py --era5 --monthly   # ERA5 month by month (small requests leave the queue faster)
  python 01_download_data.py --era5 --monthly --years=2017   # only the given year(s), comma separated
  python 01_download_data.py --force    # continue even if the ERA5 files are large
"""
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
BUOY_DIR = DATA / "buoys"
ERA5_DIR = DATA / "era5"
REPORT = DATA / "download_report.json"

YEARS = [2016, 2017, 2018, 2019]

# North Pacific buoys: storm track (Alaska), mid-ocean, Hawaii, US West Coast.
BUOYS = [
    "46035", "46066", "46001",          # Bering Sea, Kodiak, Gulf of Alaska
    "46005", "46002", "46006", "46059", # offshore Washington to California
    "46042", "46047",                   # Monterey, Tanner Bank
    "51001", "51101", "51000", "51004", # Hawaii
]
NDBC_URL = "https://www.ndbc.noaa.gov/data/historical/stdmet/{station}h{year}.txt.gz"
NDBC_STATIONS = "https://www.ndbc.noaa.gov/data/stations/station_table.txt"

# ERA5 request. Area is [North, West, South, East]; 250 E equals 110 W, so the
# box covers the North Pacific across the date line.
ERA5_DATASET = "reanalysis-era5-single-levels"
ERA5_VARS = [
    "significant_height_of_total_swell",
    "mean_period_of_total_swell",
    "mean_direction_of_total_swell",
]
AREA_PACIFIC = [60, 120, 0, 250]
AREA_BAND = [60, -180, 0, 180]      # fallback: whole 0-60 N band
GRID = [2.0, 2.0]
PROBE_MAX_MB = 8                    # one month at 2 degrees is about 3 MB

report = {"started": time.strftime("%Y-%m-%d %H:%M:%S"), "buoys": {}, "era5": {}}
if REPORT.exists():  # keep what earlier runs recorded
    try:
        _old = json.loads(REPORT.read_text())
        report["buoys"] = _old.get("buoys", {})
        report["era5"] = {k: v for k, v in _old.get("era5", {}).items() if k not in ("error", "stopped")}
    except Exception:
        pass


def save_report():
    DATA.mkdir(parents=True, exist_ok=True)
    REPORT.write_text(json.dumps(report, indent=2))


def fetch(url, target):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (student project)"})
    with urllib.request.urlopen(req, timeout=120) as resp:
        target.write_bytes(resp.read())
    return target.stat().st_size


def download_buoys():
    BUOY_DIR.mkdir(parents=True, exist_ok=True)
    print("== NOAA buoys ==")
    try:
        size = fetch(NDBC_STATIONS, BUOY_DIR / "station_table.txt")
        print(f"station table: {size / 1e3:.0f} kB")
        report["buoys"]["station_table"] = "ok"
    except Exception as exc:  # the analysis has fallback positions
        print(f"station table: failed ({exc})")
        report["buoys"]["station_table"] = f"failed: {exc}"
    for station in BUOYS:
        got, missing = [], []
        for year in YEARS:
            target = BUOY_DIR / f"{station}h{year}.txt.gz"
            if target.exists() and target.stat().st_size > 0:
                got.append(year)
                continue
            try:
                fetch(NDBC_URL.format(station=station, year=year), target)
                got.append(year)
            except urllib.error.HTTPError as exc:
                missing.append(year)
                if target.exists():
                    target.unlink()
                if exc.code != 404:
                    print(f"  {station} {year}: HTTP {exc.code}")
            except Exception as exc:
                missing.append(year)
                print(f"  {station} {year}: {exc}")
            time.sleep(0.3)
        print(f"{station}: downloaded {got}  not available {missing}")
        report["buoys"][station] = {"years": got, "missing": missing}
        save_report()


def era5_request(year, months, area):
    return {
        "product_type": ["reanalysis"],
        "variable": ERA5_VARS,
        "year": [str(year)],
        "month": [f"{m:02d}" for m in months],
        "day": [f"{d:02d}" for d in range(1, 32)],
        "time": ["00:00", "06:00", "12:00", "18:00"],
        "data_format": "netcdf",
        "download_format": "unarchived",
        "area": area,
        "grid": GRID,
    }


def download_era5(force=False, monthly=False):
    print("== ERA5 swell sample ==")
    try:
        import cdsapi
    except ImportError:
        print("cdsapi is not installed. Run: pip install cdsapi")
        report["era5"]["error"] = "cdsapi not installed"
        save_report()
        return
    ERA5_DIR.mkdir(parents=True, exist_ok=True)
    try:
        client = cdsapi.Client()
    except Exception as exc:
        print(f"Could not start the CDS client: {exc}")
        print("Check the file .cdsapirc in your home folder (see README.md).")
        report["era5"]["error"] = f"client: {exc}"
        save_report()
        return

    # 1. Probe: one month. Tests the account, the licence, the date-line box
    #    and whether the server honours the coarse 2 degree grid.
    probe = ERA5_DIR / f"probe_{YEARS[0]}_01.nc"
    area = AREA_PACIFIC
    if not probe.exists():
        for candidate, label in ((AREA_PACIFIC, "pacific box"), (AREA_BAND, "0-60N band")):
            t0 = time.time()
            try:
                print(f"probe request ({label}) ...")
                client.retrieve(ERA5_DATASET, era5_request(YEARS[0], [1], candidate), str(probe))
                area = candidate
                report["era5"]["probe"] = {
                    "area": candidate, "label": label,
                    "seconds": round(time.time() - t0),
                    "mb": round(probe.stat().st_size / 1e6, 2),
                }
                break
            except Exception as exc:
                print(f"probe failed for {label}: {exc}")
                report["era5"].setdefault("probe_errors", []).append(f"{label}: {exc}")
                if probe.exists():
                    probe.unlink()
        save_report()
        if not probe.exists():
            print("ERA5 probe failed. See the messages above.")
            return
    else:
        area = report["era5"].get("probe", {}).get("area", AREA_PACIFIC)
    probe_mb = probe.stat().st_size / 1e6
    print(f"probe file: {probe_mb:.1f} MB")
    if probe_mb > PROBE_MAX_MB and not force:
        print("The probe is much larger than expected, so the server ignored the")
        print("coarse grid. Stopping here to keep the download small. Check the request,")
        print("or rerun with --force to download the full years anyway.")
        report["era5"]["stopped"] = "probe larger than expected"
        save_report()
        return

    # 2. The full period: one request per year, or per month with --monthly.
    jobs = []
    for year in YEARS:
        if (ERA5_DIR / f"era5_swell_{year}.nc").exists():
            print(f"{year}: already there")
            continue
        if monthly:
            jobs += [(year, [m], f"era5_swell_{year}_{m:02d}.nc", f"{year}-{m:02d}") for m in range(1, 13)]
        else:
            jobs.append((year, list(range(1, 13)), f"era5_swell_{year}.nc", str(year)))
    for year, months, name, label in jobs:
        target = ERA5_DIR / name
        if target.exists() and target.stat().st_size > 0:
            print(f"{label}: already there")
            continue
        t0 = time.time()
        try:
            print(f"{label}: requesting ...")
            client.retrieve(ERA5_DATASET, era5_request(year, months, area), str(target))
            report["era5"][label] = {
                "seconds": round(time.time() - t0),
                "mb": round(target.stat().st_size / 1e6, 2),
            }
            print(f"{label}: {target.stat().st_size / 1e6:.1f} MB in {time.time() - t0:.0f} s")
        except Exception as exc:
            print(f"{label}: failed ({exc})")
            report["era5"][label] = {"error": str(exc)}
            if target.exists():
                target.unlink()
        save_report()


if __name__ == "__main__":
    args = set(sys.argv[1:])
    for arg in args:
        if arg.startswith("--years="):
            YEARS[:] = [int(y) for y in arg.split("=", 1)[1].split(",")]
    do_buoys = "--buoys" in args or "--era5" not in args
    do_era5 = "--era5" in args or "--buoys" not in args
    if do_buoys:
        download_buoys()
    if do_era5:
        download_era5(force="--force" in args, monthly="--monthly" in args)
    report["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    save_report()
    print(f"\nDone. Summary written to {REPORT}")
