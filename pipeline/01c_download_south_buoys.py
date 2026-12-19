#!/usr/bin/env python3
"""
Step 1c (optional): download wave buoys of the southern hemisphere.

All buoys of step 1 lie in the North Pacific. This step fetches the free
buoy records that `pipeline/14b_validation_south.py` uses to validate the
network south of the equator:

- six Waverider buoys of Manly Hydraulics Laboratory (NSW government) off
  the east coast of Australia, from Byron Bay to Eden, licensed CC BY 4.0
  through the Australian Ocean Data Network (AODN). Port Kembla is left out:
  it shares its node with Sydney, which lies closer to the node centre.
- NDBC station 51209 off Aunu'u, American Samoa (2014 onward), public domain,
  in the same format as the buoys of step 1.

Chile has no free record for 2005 to 2025: the buoys of the Chilean Navy
(SHOA) are given out on request only, and the NOAA buoy off northern Chile
(32302) ran from 1986 to 1995.

The NSW files are listed from the THREDDS catalog of each station, and every
file that overlaps 2005 to 2025 is downloaded. Existing files are skipped, so
the script can be stopped and restarted. Files go to `data/buoys_south/`.

Usage, from the repository root (needs internet; about 30 MB):
  python pipeline/01c_download_south_buoys.py
"""
import sys
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from src.era5 import DATA, FIRST_YEAR, LAST_YEAR  # noqa: E402

OUT = DATA / "buoys_south"
THREDDS = "https://thredds.aodn.org.au/thredds"
NSW_PATH = "NSW-OEH/Manly_Hydraulics_Laboratory/Wave"
NSW_STATIONS = ("Byron_Bay", "Coffs_Harbour", "Crowdy_Head", "Sydney", "Batemans_Bay", "Eden")
NDBC_URL = "https://www.ndbc.noaa.gov/data/historical/stdmet/{station}h{year}.txt.gz"
NDBC_STATIONS = {"51209": range(2014, LAST_YEAR + 1)}
NS = {"t": "http://www.unidata.ucar.edu/namespaces/thredds/InvCatalog/v1.0"}


def fetch(url, path):
    """Download `url` to `path` through a temporary file. Returns the size in bytes, or 0 if not found."""
    if path.exists():
        return path.stat().st_size
    part = path.with_suffix(path.suffix + ".part")
    try:
        with urllib.request.urlopen(url, timeout=120) as response:
            part.write_bytes(response.read())
    except urllib.error.HTTPError as err:
        if err.code == 404:
            return 0
        raise
    part.rename(path)
    return path.stat().st_size


def nsw_files(station):
    """URL paths of the netCDF files of one NSW station whose period overlaps the project years."""
    with urllib.request.urlopen(f"{THREDDS}/catalog/{NSW_PATH}/{station}/catalog.xml", timeout=60) as response:
        root = ET.fromstring(response.read())
    paths = []
    for ds in root.iter(f"{{{NS['t']}}}dataset"):
        path = ds.get("urlPath")
        if not path or not path.endswith(".nc"):
            continue
        name = path.rsplit("/", 1)[-1]
        # IMOS_ANMN-NSW_W_<start>_WAVE..._END-<end>.nc, times as YYYYMMDDTHHMMSSZ
        start = int(name.split("_")[3][:4])
        end = int(name.split("END-")[1][:4])
        if end >= FIRST_YEAR and start <= LAST_YEAR:
            paths.append(path)
    return paths


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    total = 0
    for station in NSW_STATIONS:
        folder = OUT / station
        folder.mkdir(exist_ok=True)
        paths = nsw_files(station)
        for path in paths:
            total += fetch(f"{THREDDS}/fileServer/{path}", folder / path.rsplit("/", 1)[-1])
        print(f"{station}: {len(paths)} files")
    for station, years in NDBC_STATIONS.items():
        got = [y for y in years if fetch(NDBC_URL.format(station=station, year=y), OUT / f"{station}h{y}.txt.gz")]
        print(f"{station}: {len(got)} years ({got[0]} to {got[-1]})" if got else f"{station}: no files")
    print(f"Done, {total / 1e6:.0f} MB of NSW files in {OUT}")


if __name__ == "__main__":
    main()
