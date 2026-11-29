"""
Reading and cleaning of the NOAA NDBC buoy records.

The files are `data/buoys/{station}h{year}.txt.gz` in the NDBC standard
meteorological format. The buoys measure the total sea state: `WVHT` is the
significant wave height in m and `DPD` the dominant wave period in s.
"""
import gzip
import re

import numpy as np
import pandas as pd

from .era5 import DATA, PROCESSED

BUOY_DIR = DATA / "buoys"
BUOY_FILE = PROCESSED / "buoys_hourly.nc"

# North Pacific stations: Alaska storm track, offshore US West Coast, Hawaii.
STATIONS = (
    "46035", "46066", "46001",
    "46005", "46002", "46006", "46059",
    "46042", "46047",
    "51001", "51101", "51000", "51004",
)
FIRST_YEAR, LAST_YEAR = 2005, 2025

# Approximate positions, used only if the NOAA station table is missing.
FALLBACK_POS = {
    "46035": (57.0, -177.5), "46066": (52.8, -155.0), "46001": (56.3, -148.0),
    "46005": (46.1, -131.1), "46002": (42.6, -130.5), "46006": (40.7, -137.4),
    "46059": (38.1, -129.9), "46042": (36.8, -122.4), "46047": (32.4, -119.5),
    "51001": (24.5, -162.0), "51101": (24.3, -162.1), "51000": (23.5, -153.8),
    "51004": (17.5, -152.2),
}


def station_positions():
    """Return {station: (latitude, longitude)} with longitude in -180 to 180.

    The positions come from the NOAA station table that the download step
    saves next to the buoy files. The table gives one current position per
    station. A buoy is moored, so it stays within a few km of it.
    """
    pos = dict(FALLBACK_POS)
    table = BUOY_DIR / "station_table.txt"
    if table.exists():
        pattern = re.compile(r"([\d.]+)\s+([NS])\s+([\d.]+)\s+([EW])")
        for line in table.read_text(errors="replace").splitlines():
            station = line.split("|")[0].strip()
            match = pattern.search(line)
            if station in STATIONS and match:
                lat = float(match.group(1)) * (1 if match.group(2) == "N" else -1)
                lon = float(match.group(3)) * (1 if match.group(4) == "E" else -1)
                pos[station] = (lat, lon)
    return pos


def read_buoy_file(path):
    """Read one station year and return the records as they are in the file.

    - Files from 2005 and 2006 have one header line that starts with `YYYY`.
      Later files have two lines that start with `#YY` and `#yr`. The first
      line names the columns in both cases, and every other line that starts
      with `#` is skipped.
    - `WVHT` and `DPD` are taken by column name, because the column set
      changed over the years.
    - Rows with a wrong number of columns are skipped and counted.

    The values are not cleaned yet. Missing-value codes are still in the
    table.

    Returns a table with the columns `WVHT` and `DPD`, indexed by the time
    stamp of the record, and a dict with the number of rows read and skipped.
    """
    with gzip.open(path, "rt", errors="replace") as fh:
        lines = fh.read().splitlines()
    header = lines[0].lstrip("#").split()
    rows = [ln.split() for ln in lines[1:] if ln.strip() and not ln.startswith("#")]
    good = [r for r in rows if len(r) == len(header)]
    df = pd.DataFrame(good, columns=header)
    year = df["YY" if "YY" in df else "YYYY"].astype(int)
    year = year.where(year > 100, year + 1900)
    minute = df["mm"].astype(int) if "mm" in df else 0
    time = pd.to_datetime(dict(year=year, month=df["MM"].astype(int), day=df["DD"].astype(int),
                               hour=df["hh"].astype(int), minute=minute))
    wvht = pd.to_numeric(df["WVHT"], errors="coerce").to_numpy(float, copy=True)
    dpd = pd.to_numeric(df["DPD"], errors="coerce").to_numpy(float, copy=True)
    counts = {"rows": len(rows), "malformed": len(rows) - len(good)}
    out = pd.DataFrame({"WVHT": wvht, "DPD": dpd}, index=pd.DatetimeIndex(time, name="time"))
    return out, counts
