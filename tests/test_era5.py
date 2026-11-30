"""Tests for the project period and the data folder in `src/era5.py`."""
import os
import subprocess
import sys
from pathlib import Path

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


def test_data_folder_defaults_to_the_repository(tmp_path):
    env = {k: v for k, v in os.environ.items() if k != "SWELL_DATA"}
    assert data_folder(env) == ROOT / "data"


def test_data_folder_can_be_moved(tmp_path):
    env = {**os.environ, "SWELL_DATA": str(tmp_path)}
    assert data_folder(env) == tmp_path.resolve()
