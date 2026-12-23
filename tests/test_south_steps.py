"""
Tests for the steps 11b (eastern Australia), 01c and 14b (buoys of the southern hemisphere).

Their functions live in the pipeline scripts, so the scripts are loaded by
path. Small artificial files whose answer is known. No downloaded data is
needed and nothing is sent.
"""
import importlib.util
import io
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

PIPELINE = Path(__file__).resolve().parent.parent / "pipeline"


def load(name):
    """Load a pipeline script as a module. Its `main` does not run."""
    spec = importlib.util.spec_from_file_location(f"step_{name}", PIPELINE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


east = load("11b_east_australia")
south = load("14b_validation_south")
download = load("01c_download_south_buoys")


# ---- step 11b ----------------------------------------------------------------------------------

def test_the_sectors_are_centred_on_the_compass_directions():
    # N, N (across north), NE, S, SW, SW, W, NW
    shares = east.direction_shares([0.0, 337.5, 45.0, 180.0, 202.5, 247.4, 247.5, 300.0])
    assert shares.tolist() == [0.25, 0.125, 0, 0, 0.125, 0.25, 0.125, 0.125]
    assert east.direction_shares([225.0])[5] == 1                   # column 5 is the south-west, as the step reads it


def test_the_south_west_sector_of_the_docstring_is_column_five():
    west, inside = east.SW[1], np.linspace(east.SW[0], east.SW[1] - 0.1, 20)
    assert east.direction_shares(inside)[5] == 1
    assert east.direction_shares([west])[5] == 0


def test_no_event_gives_no_share():
    assert east.direction_shares([]).tolist() == [0] * 8


# ---- step 01c ----------------------------------------------------------------------------------

def test_only_files_that_overlap_the_project_years_are_listed(monkeypatch):
    name = "IMOS_ANMN-NSW_W_{0}0101T000000Z_WAVESYD_WAVERIDER_FV01_END-{1}1231T000000Z.nc"
    files = [name.format(a, b) for a, b in ((1992, 2004), (2000, 2005), (2015, 2017), (2026, 2027))]
    rows = "".join(f'<dataset name="x" urlPath="NSW/{f}"/>' for f in [*files, "readme.txt"])
    catalog = f'<catalog xmlns="{download.NS["t"]}"><dataset name="top">{rows}</dataset></catalog>'
    monkeypatch.setattr(download.urllib.request, "urlopen", lambda url, timeout: io.BytesIO(catalog.encode()))
    assert download.nsw_files("Sydney") == [f"NSW/{files[1]}", f"NSW/{files[2]}"]


def test_an_existing_file_is_not_fetched_again(tmp_path, monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("a request was sent")
    monkeypatch.setattr(download.urllib.request, "urlopen", refuse)
    path = tmp_path / "a.nc"
    path.write_bytes(b"1234")
    assert download.fetch("https://example.org/a.nc", path) == 4


# ---- step 14b ----------------------------------------------------------------------------------

def nsw_file(path, start, height, period, flags=None, latitude=-33.8):
    """Write a file in the layout of the NSW buoys: variables are known by their standard name only."""
    time = pd.date_range(start, periods=len(height), freq="h")
    data = {"HS": ("TIME", np.array(height, float), {"standard_name": south.HEIGHT_NAME}),
            "TP": ("TIME", np.array(period, float), {"standard_name": south.PERIOD_NAME}),
            "LATITUDE": ((), latitude), "LONGITUDE": ((), 151.4)}
    if flags is not None:
        data["HS_quality_control"] = ("TIME", np.array(flags, np.int8))
    xr.Dataset(data, {"TIME": time}).to_netcdf(path)


def test_the_files_of_a_station_are_joined_and_cleaned(tmp_path):
    nsw_file(tmp_path / "a.nc", "2010-01-01", [1.0, 0.05, 3.0], [8.0, 9.0, 10.0], latitude=-33.7)
    nsw_file(tmp_path / "b.nc", "2010-02-01", [2.0, 4.0], [11.0, 12.0], flags=[1, 4], latitude=-33.9)
    table, lat, lon = south.read_nsw(tmp_path)
    kept = table.dropna(subset=["WVHT"])
    assert kept.WVHT.tolist() == [1.0, 3.0, 2.0]                    # below 0.2 m and the bad flag are gone
    assert kept.DPD.tolist() == [8.0, 10.0, 11.0]
    assert (lat, lon) == pytest.approx((-33.8, 151.4))


def test_a_folder_without_wave_files_gives_no_station(tmp_path):
    table, lat, _ = south.read_nsw(tmp_path)
    assert table is None and np.isnan(lat)


def test_records_go_to_the_nearest_full_hour():
    index = pd.DatetimeIndex(["2010-01-01 00:20", "2010-01-01 00:40", "2010-01-01 01:10", "2010-01-01 02:30"])
    out = south.hourly(pd.DataFrame({"WVHT": [1.0, 2.0, 4.0, 5.0]}, index=index)).WVHT.dropna()
    assert out.index.strftime("%H:%M").tolist() == ["00:00", "01:00", "03:00"]
    assert out.tolist() == [1.0, 3.0, 5.0]
