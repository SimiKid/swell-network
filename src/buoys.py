"""
Reading and cleaning of the NOAA NDBC buoy records.

The files are `data/buoys/{station}h{year}.txt.gz` in the NDBC standard
meteorological format. The buoys measure the total sea state: `WVHT` is the
significant wave height in m and `DPD` the dominant wave period in s.

Records are removed only for reasons that the buoy data shows by itself: a
missing-value code, an impossible value or a failing sensor. A period in which
two neighbouring stations disagree is kept and flagged as suspect at both
stations. ERA5 plays no part in either decision, so the later comparison of
ERA5 with the buoys stays independent.
"""
import gzip
import re

import numpy as np
import pandas as pd
import xarray as xr

from .era5 import DATA, FIRST_YEAR, LAST_YEAR, PROCESSED

BUOY_DIR = DATA / "buoys"
BUOY_FILE = PROCESSED / "buoys_hourly.nc"

# North Pacific stations: Alaska storm track, offshore US West Coast, Hawaii.
STATIONS = (
    "46035", "46066", "46001",
    "46005", "46002", "46006", "46059",
    "46042", "46047",
    "51001", "51101", "51000", "51004",
)

# ---- cleaning rules ---------------------------------------------------------
# NDBC writes 99.00 for a missing wave height or period.
MISSING_CODE = 99.0

# Wave heights below this value in m are sensor faults. See `read_buoy_file`.
MIN_HEIGHT = 0.2

# Periods with a failing wave sensor that the rules above do not remove
# completely, as (station, first day, last day). All records in them are
# dropped.
# 46035, August 2012: a segment of four weeks between two gaps in which the
# height falls to 0.01 m again and again. The values above 0.2 m in between
# come from the same failing sensor.
DROPPED_PERIODS = (
    ("46035", "2012-08-06", "2012-09-01"),
)

# ---- quality flag -----------------------------------------------------------
# Pairs of neighbouring stations that are checked against each other. The two
# buoys of the pair are moored 15 km apart north-west of Hawaii and see the
# same waves. A suspect period is flagged at both stations. See
# `suspect_hours`.
NEIGHBOUR_PAIRS = (
    ("51001", "51101"),
)
FLAG_MIN_HOURS = 12         # hours per day with both buoys valid, to use the day
FLAG_WINDOW_DAYS = 31       # length of the running window
FLAG_MIN_DAYS = 16          # usable days in the window, to judge its centre day
FLAG_MAX_REL_DIFF = 0.12    # largest accepted running relative difference

# Where several stations share a node, the validation uses the station listed
# here. 51001 and 51101 share one node. 51101 has the longer record from 2008
# on. This choice does not say which buoy is right in a suspect period: the
# flagged hours of both are left out.
PREFERRED_AT_SHARED_NODE = ("51101",)

# Approximate positions, used only if the NOAA station table is missing.
FALLBACK_POS = {
    "46035": (57.0, -177.5), "46066": (52.8, -155.0), "46001": (56.3, -148.0),
    "46005": (46.1, -131.1), "46002": (42.6, -130.5), "46006": (40.7, -137.4),
    "46059": (38.1, -129.9), "46042": (36.8, -122.4), "46047": (32.4, -119.5),
    "51001": (24.5, -162.0), "51101": (24.3, -162.1), "51000": (23.5, -153.8),
    "51004": (17.5, -152.2),
}


def station_positions():
    """
    Return {station: (latitude, longitude)} with longitude in -180 to 180.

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


def read_buoy_file(path, direction=False):
    """
    Read one station year and return the cleaned records and the counts.

    Reading
    - Files from 2005 and 2006 have one header line that starts with `YYYY`.
      Later files have two lines that start with `#YY` and `#yr`. The first
      line names the columns in both cases, and every other line that starts
      with `#` is skipped.
    - `WVHT` and `DPD` are taken by column name, because the column set
      changed over the years.

    Cleaning. Each row is counted under the first rule that removes it.
    - `MISSING_CODE` (99.00) in the wave height: no measurement. Most of these
      rows are the 10-minute weather records of recent files, which carry
      waves only twice per hour. A period in such a row is dropped with it,
      because the comparison with ERA5 always needs the height.
    - A wave height of 0.00 is not calm sea. These buoys float in the open
      ocean, where the sea is never flat, and the zeros appear in short runs
      next to gaps. The period is 0.00 or 99.00 in all of these rows.
    - A wave height below `MIN_HEIGHT` (0.2 m) is a sensor fault for the same
      reason. Station 46059 reports 0.01 m without a period for seven months
      of 2010. The limit is far below real values: at the eleven stations
      without such a fault, 99.9% of the hours lie above 0.5 m.
    - A row that keeps its height can still lack the period (99.00 or 0.00).
      The height is kept and the period becomes NaN.

    Returns a table with the columns `WVHT` and `DPD`, indexed by the time
    stamp of the record, and a dict with the number of rows per rule.

    With `direction` the table also has the column `MWD`, the direction that
    the waves of the dominant period come from, in degrees clockwise from
    north. NDBC writes 999 for a missing direction, and not every buoy
    measures it: a value outside 0 to 360 and a file without the column give
    NaN. The step on the swell energy and El Niño uses it.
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
    no_height = np.isnan(wvht) | (wvht >= MISSING_CODE)
    zero = wvht == 0
    low = (wvht > 0) & (wvht < MIN_HEIGHT)
    keep = ~(no_height | zero | low)
    no_period = np.isnan(dpd) | (dpd >= MISSING_CODE) | (dpd <= 0)
    counts = {
        "rows": len(rows),
        "malformed": len(rows) - len(good),
        "no_height": int(no_height.sum()),
        "no_height_but_period": int((no_height & ~no_period).sum()),
        "zero_height": int(zero.sum()),
        "zero_height_and_period": int((zero & (dpd == 0)).sum()),
        "low_height": int(low.sum()),
        "kept_without_period": int((keep & no_period).sum()),
    }
    dpd[no_period] = np.nan
    out = pd.DataFrame({"WVHT": wvht, "DPD": dpd}, index=pd.DatetimeIndex(time, name="time"))
    if direction:
        mwd = (pd.to_numeric(df["MWD"], errors="coerce").to_numpy(float, copy=True) if "MWD" in df
               else np.full(len(df), np.nan))
        mwd[~((mwd >= 0) & (mwd <= 360))] = np.nan
        out["MWD"] = mwd
    return out[keep], counts


def hourly_index():
    """All hours of the project period, 2005 to 2025, in UTC."""
    return pd.date_range(f"{FIRST_YEAR}-01-01 00:00", f"{LAST_YEAR}-12-31 23:00", freq="h", name="time")


def clean_station(station, direction=False):
    """
    Clean all files of one station and put them on a regular hourly grid.

    The reporting schedule changed over the years: on the hour until 2007, at
    minute 50 from 2008, later at minute 40, and in recent files every 10
    minutes with waves at minutes 10 and 40. Each record is assigned to the
    nearest full hour, and records that share an hour are averaged. This also
    removes duplicates and puts the record of 23:50 on 31 December, which
    NDBC stores in the file of the next year, into the right hour.

    Records inside the `DROPPED_PERIODS` of the station are dropped first.
    Hours without a valid record stay NaN, so gaps remain visible.

    With `direction` the hourly table also has the column `MWD` (see
    `read_buoy_file`). Directions that share an hour are averaged as
    arrows, so that 350 and 10 degrees give 0 and not 180.

    Returns the hourly table, a table of counts per file and the list of
    years without a file.
    """
    parts, log, missing_years = [], [], []
    for year in range(FIRST_YEAR, LAST_YEAR + 1):
        path = BUOY_DIR / f"{station}h{year}.txt.gz"
        if not path.exists():
            missing_years.append(year)
            continue
        records, counts = read_buoy_file(path, direction=direction)
        counts["dropped_period"] = 0
        for name, first, last in DROPPED_PERIODS:
            if name == station:
                bad = (records.index >= pd.Timestamp(first)) & (records.index < pd.Timestamp(last) + pd.Timedelta(days=1))
                counts["dropped_period"] += int(bad.sum())
                records = records[~bad]
        counts["kept"] = len(records)
        parts.append(records)
        log.append({"station": station, "year": year, **counts})
    if not parts:
        return None, pd.DataFrame(log), missing_years
    raw = pd.concat(parts)
    raw.index = (raw.index + pd.Timedelta(minutes=30)).floor("h")
    if direction:
        angle = np.deg2rad(raw.pop("MWD"))
        raw["north"], raw["east"] = np.cos(angle), np.sin(angle)
    hourly = raw.groupby(level=0).mean().reindex(hourly_index())
    if direction:
        hourly["MWD"] = np.rad2deg(np.arctan2(hourly.pop("east"), hourly.pop("north"))) % 360
    return hourly, pd.DataFrame(log), missing_years


def suspect_hours(first, second):
    """
    Flag the hours in which two neighbouring buoys disagree.

    `first` and `second` are hourly wave heights of two buoys that are moored
    close together, so they should agree. The flag is built from their
    difference alone.

    The flag shows that the two buoys disagree. It does not show which one is
    right. The difference of two series cannot tell that, and ERA5 must not
    decide it, because both buoys are later compared with ERA5. The flag
    therefore applies to both buoys, and the validation leaves out the
    flagged hours of both.

    1. Per day: the root mean square of the hourly differences, divided by the
       mean height of the two buoys on that day. The division makes calm
       summer days and stormy winter days comparable. A day counts only if
       both buoys are valid in at least `FLAG_MIN_HOURS` hours.
    2. Per day: the median of this value over a window of `FLAG_WINDOW_DAYS`
       days around it. The median ignores single bad days. A day is judged
       only if the window holds at least `FLAG_MIN_DAYS` usable days.
    3. A day is suspect when the running value is above `FLAG_MAX_REL_DIFF`.
       The normal value is about 0.07.
    4. Days that cannot be judged, because one of the buoys has a gap, take
       over the verdict of the nearest judged day before them and after them.
       They are suspect if either of the two is suspect. A suspect period
       therefore runs across a gap until the buoys are seen to agree again.

    The flag marks a period, not single hours. It is set for every hour of a
    suspect day, also where a buoy has no data.

    Returns a boolean array with one value per hour. It holds for both buoys.
    """
    both = first.notna() & second.notna()
    diff = (first - second).where(both)
    usable = both.resample("D").sum() >= FLAG_MIN_HOURS
    rms = np.sqrt((diff ** 2).resample("D").mean())
    mean = ((first + second) / 2).where(both).resample("D").mean()
    rel = (rms / mean).where(usable)
    running = rel.rolling(FLAG_WINDOW_DAYS, center=True, min_periods=FLAG_MIN_DAYS).median()
    verdict = (running > FLAG_MAX_REL_DIFF).astype(float).where(running.notna())
    suspect_day = (verdict.ffill().fillna(0) > 0) | (verdict.bfill().fillna(0) > 0)
    return suspect_day.reindex(first.index, method="ffill").to_numpy(bool)


def flag_periods(flag, time):
    """Return the first and last day of every run of flagged hours."""
    days = pd.Series(flag, index=time).resample("D").max().astype(bool)
    run = (days != days.shift()).cumsum()[days]
    return [(g.index[0].date(), g.index[-1].date()) for _, g in days[days].groupby(run)]


def validation_stations(stations, node_ids, coverage):
    """
    Choose one station per node for the comparison with ERA5.

    Two buoys in the same grid cell would count that cell twice. A station
    listed in `PREFERRED_AT_SHARED_NODE` wins its node. Without a listed
    station, the one with the highest coverage wins. Returns one boolean per
    station.
    """
    use = np.zeros(len(stations), bool)
    for node in sorted(set(node_ids)):
        members = [k for k in range(len(stations)) if node_ids[k] == node]
        listed = [k for k in members if stations[k] in PREFERRED_AT_SHARED_NODE]
        use[listed[0] if listed else max(members, key=lambda k: coverage[k])] = True
    return use


def load_buoys(drop_suspect=True, validation_only=False):
    """
    Load the cleaned buoys written by `pipeline/03_clean_buoys.py`.

    With `drop_suspect`, wave height and period are set to NaN in the hours
    that carry the quality flag. This is the default, so that no analysis
    uses the suspect hours by accident. The flag is set at both stations of a
    neighbour pair, because it shows that they disagree and not which one is
    right. With `validation_only`, only the one station per node that
    `validation_stations` chose is returned. The validation uses both
    settings: in a suspect period of 51001 and 51101 it has no buoy at their
    node.
    """
    if not BUOY_FILE.exists():
        raise FileNotFoundError(f"{BUOY_FILE.name} is missing. Run pipeline/03_clean_buoys.py first.")
    with xr.open_dataset(BUOY_FILE) as ds:
        ds = ds.load()
    if drop_suspect:
        ok = ds.suspect == 0
        ds["wvht"], ds["dpd"] = ds.wvht.where(ok), ds.dpd.where(ok)
    if validation_only:
        ds = ds.isel(station=ds.validation.values == 1)
    return ds


def to_six_hourly(hourly, times):
    """
    Average an hourly buoy table onto the six-hourly ERA5 time steps.

    Each ERA5 step (00, 06, 12, 18 UTC) gets the mean of the buoy hours from
    3 hours before to 2 hours after it, so every hour is used exactly once. A
    step without any valid hour stays NaN. This is the binning that the
    feasibility test used.
    """
    shifted = hourly.copy()
    shifted.index = shifted.index + pd.Timedelta(hours=3)
    return shifted.resample("6h").mean().reindex(pd.DatetimeIndex(times))
