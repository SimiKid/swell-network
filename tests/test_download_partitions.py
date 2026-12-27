"""
Tests of the partition download that need no connection: areas, requests and the probe check.

The script sends nothing on import, so it can be loaded here. Its name starts
with a digit, so it is loaded from its path.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

SCRIPT = Path(__file__).resolve().parent.parent / "pipeline" / "01b_download_partitions.py"
spec = importlib.util.spec_from_file_location("download_partitions", SCRIPT)
dl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dl)


def test_named_areas_hold_their_targets():
    assert dl.parse_area("full") == ("full", [60, 120, -60, 290])
    assert dl.targets_in(dl.AREAS["full"]) == list(dl.TARGETS)
    assert dl.targets_in(dl.AREAS["coasts"]) == ["Hawaii, north side", "Hawaii, south side", "California"]


def test_full_area_has_the_grid_of_the_main_download():
    lats, lons = dl.grid_points(dl.AREAS["full"])
    assert (len(lats), len(lons)) == (61, 86)
    assert lats[0] == 60 and lats[-1] == -60 and lons[0] == 120 and lons[-1] == 290


def test_own_area_needs_even_edges_and_a_valid_box():
    assert dl.parse_area("-30,140,-40,160") == ("N-30_W140_S-40_E160", [-30, 140, -40, 160])
    for bad in ("37,200,16,238", "16,200,38,238", "38,238,16,200", "38,200,16", "north"):
        with pytest.raises(ValueError):
            dl.parse_area(bad)


def test_half_years_stay_below_the_cost_limit():
    # The cost of the Climate Data Store is 12 per field: 9 variables x 4 steps x 365 days x 12 = 157,680 for a year,
    # above the limit of 121,000. A half year has at most 184 days.
    limit = 121_000
    assert len(dl.PARTITION_VARS) * len(dl.TIMES) * 365 * 12 > limit
    for _, months in dl.HALVES:
        days = sum(pd.Period(f"2024-{m:02d}").days_in_month for m in months)
        assert len(dl.PARTITION_VARS) * len(dl.TIMES) * days * 12 < limit
    req = dl.era5_request(2005, [7, 8], dl.AREAS["coasts"])
    assert req["month"] == ["07", "08"] and len(req["variable"]) == 9 and req["area"] == [38, 200, 16, 238]


def write_probe(path, area, names, lon_shift=0):
    lats, lons = dl.grid_points(area)
    t = pd.date_range("2005-01-01", periods=8, freq="6h")
    shape = (len(t), len(lats), len(lons))
    ds = xr.Dataset({n: (("valid_time", "latitude", "longitude"), np.ones(shape, "f4"), {"long_name": n}) for n in names},
                    coords={"valid_time": t, "latitude": lats, "longitude": [lo - lon_shift for lo in lons]})
    ds["expver"] = ("valid_time", np.array(["0001"] * len(t)))
    ds.to_netcdf(path)


def test_probe_check_accepts_negative_longitudes_and_finds_missing_variables(tmp_path):
    area = dl.AREAS["coasts"]
    names = [f"{q}{k}" for k in (1, 2, 3) for q in ("swh", "mwp", "mwd")]
    write_probe(tmp_path / "ok.nc", area, names, lon_shift=360)
    fields, problems = dl.check_probe(tmp_path / "ok.nc", area)
    assert problems == [] and sorted(fields) == sorted(names)
    write_probe(tmp_path / "bad.nc", area, names[:-1])
    _, problems = dl.check_probe(tmp_path / "bad.nc", area)
    assert len(problems) == 1 and "expected 9 variables" in problems[0]
    _, problems = dl.check_probe(tmp_path / "ok.nc", dl.AREAS["full"])
    assert any("latitudes" in p for p in problems)
