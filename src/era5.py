"""
Access to the ERA5 files of the full Pacific box.

The files are `data/era5_pacific/era5_swell_YYYY.nc`, one per year. All paths
are resolved from the location of this file, so the code runs from any clone.

The data folder can be moved: if the environment variable `SWELL_DATA` is set,
it names the folder that replaces `data/`, for example a shared copy outside
the repository. The folder needs the same layout (`era5_pacific/`, `buoys/`).
Derived files are written to its `processed/` folder as well.
"""
import os
import re
from pathlib import Path

import numpy as np
import xarray as xr

ROOT = Path(__file__).resolve().parent.parent
DATA = Path(os.environ["SWELL_DATA"]).expanduser().resolve() if os.environ.get("SWELL_DATA") else ROOT / "data"
ERA5_DIR = DATA / "era5_pacific"
PROCESSED = DATA / "processed"      # derived data, ignored by Git like the rest of data/
RESULTS = ROOT / "results"

# The study period. The node set depends on the years (see `src/masks.py`), so
# the masks are always built from this full period and never from whatever
# subset happens to be on disk.
FIRST_YEAR, LAST_YEAR = 2005, 2025
PROJECT_YEARS = tuple(range(FIRST_YEAR, LAST_YEAR + 1))

# The network is built on these three variables. They exist in every file.
# `swh` and `pp1d` are missing in the file for 2025, so variables are always
# selected by name.
SWELL_VARS = ("shts", "mpts", "mdts")
# Peak wave period in s: the period at which the wave spectrum has the most energy. It is not
# a swell variable (it describes the total sea state), but at the peak of a swell event the
# swell dominates the spectrum. The energy of a swell train travels with the group speed of
# this period, so it is the period to compare travel times with. Missing in the file for 2025.
PEAK_PERIOD_VAR = "pp1d"


def available_years():
    """
    Return the sorted list of years with a complete yearly file.

    The download writes to `*.part` first and renames at the end, so every
    file that matches `era5_swell_YYYY.nc` is complete.
    """
    years = []
    for path in ERA5_DIR.glob("era5_swell_*.nc"):
        match = re.fullmatch(r"era5_swell_(\d{4})\.nc", path.name)
        if match:
            years.append(int(match.group(1)))
    return sorted(years)


def missing_years(years=PROJECT_YEARS):
    """Return the years of `years` that have no yearly file on disk."""
    have = set(available_years())
    return [y for y in years if y not in have]


def open_year(year, variables=SWELL_VARS, optional=()):
    """
    Open one yearly file and keep only the named variables.

    The result has the dimensions `valid_time`, `latitude` (60 to -60) and
    `longitude` (120 to 290 degrees east). The scalar coordinates `number` and
    `expver` carry no information and are dropped, so that years concatenate
    without conflicts.

    `variables` must exist in the file. `optional` variables are kept when
    the file has them and filled with NaN when it does not, so that a year
    without them (2025 has no `pp1d`) still joins the others.
    """
    ds = xr.open_dataset(ERA5_DIR / f"era5_swell_{year}.nc")
    absent = [name for name in optional if name not in ds]
    ds = ds[[*variables, *(name for name in optional if name in ds)]]
    for name in absent:
        ds[name] = xr.full_like(ds[variables[0]], np.nan)
    extra = [c for c in ds.coords if c not in ("valid_time", "latitude", "longitude")]
    return ds.drop_vars(extra)
