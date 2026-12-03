"""Tests for the project period and the data folder in `src/era5.py`."""
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from src import era5

ROOT = Path(__file__).resolve().parent.parent


def data_folder(env):
    """The data folder that a fresh Python process sees with this environment."""
    out = subprocess.run([sys.executable, "-c", "from src.era5 import DATA; print(DATA)"],
                         cwd=ROOT, env=env, capture_output=True, text=True, check=True)
    return Path(out.stdout.strip())


def test_project_period_is_2005_to_2025():
    assert era5.PROJECT_YEARS[0] == 2005 and era5.PROJECT_YEARS[-1] == 2025
    assert len(era5.PROJECT_YEARS) == 21


def test_missing_years(tmp_path, monkeypatch):
    for year in (2005, 2007):
        (tmp_path / f"era5_swell_{year}.nc").touch()
    (tmp_path / "era5_swell_2006.nc.part").touch()   # an unfinished download does not count
    monkeypatch.setattr(era5, "ERA5_DIR", tmp_path)
    assert era5.missing_years((2005, 2006, 2007)) == [2006]


def yearly_file(folder, year, names):
    """A yearly file of two time steps on a 1 x 2 grid, every variable filled with the year."""
    dims = ("valid_time", "latitude", "longitude")
    ds = xr.Dataset({name: (dims, np.full((2, 1, 2), float(year), np.float32)) for name in names},
                    coords={"valid_time": pd.date_range(f"{year}-01-01", periods=2, freq="6h").values,
                            "latitude": [10.0], "longitude": [200.0, 202.0]})
    ds.to_netcdf(folder / f"era5_swell_{year}.nc")


def test_optional_variable_is_kept_where_it_exists_and_missing_where_not(tmp_path, monkeypatch):
    # the file for 2025 has the three swell variables only, the earlier files also the peak period
    yearly_file(tmp_path, 2024, (*era5.SWELL_VARS, "swh", era5.PEAK_PERIOD_VAR))
    yearly_file(tmp_path, 2025, era5.SWELL_VARS)
    monkeypatch.setattr(era5, "ERA5_DIR", tmp_path)
    with_it = era5.open_year(2024, optional=(era5.PEAK_PERIOD_VAR,))
    without = era5.open_year(2025, optional=(era5.PEAK_PERIOD_VAR,))
    assert list(with_it.data_vars) == list(without.data_vars) == [*era5.SWELL_VARS, era5.PEAK_PERIOD_VAR]
    assert np.all(with_it[era5.PEAK_PERIOD_VAR].values == 2024)
    assert np.isnan(without[era5.PEAK_PERIOD_VAR].values).all()
    assert np.all(without["shts"].values == 2025)                 # the swell variables are untouched
    both = xr.concat([with_it, without], "valid_time")            # the two years join
    assert both.sizes["valid_time"] == 4


def test_missing_required_variable_is_an_error(tmp_path, monkeypatch):
    yearly_file(tmp_path, 2025, era5.SWELL_VARS)
    monkeypatch.setattr(era5, "ERA5_DIR", tmp_path)
    with pytest.raises(KeyError):
        era5.open_year(2025, variables=(*era5.SWELL_VARS, era5.PEAK_PERIOD_VAR))


def test_data_folder_defaults_to_the_repository(tmp_path):
    env = {k: v for k, v in os.environ.items() if k != "SWELL_DATA"}
    assert data_folder(env) == ROOT / "data"


def test_data_folder_can_be_moved(tmp_path):
    env = {**os.environ, "SWELL_DATA": str(tmp_path)}
    assert data_folder(env) == tmp_path.resolve()
