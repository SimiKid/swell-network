"""
Tests for the direction filter of the far-source candidates in `src/partitions.py`.

Small artificial swells whose answer is known. No downloaded data is needed.
"""
import numpy as np
import pandas as pd
import pytest
import xarray as xr

from src import partitions as P

NAN = np.nan


def test_the_swell_of_the_arrival_is_the_one_closest_to_the_peak_period():
    period = np.array([[9.0, 16.0, 12.0], [9.0, 16.0, 12.0], [NAN, NAN, NAN], [9.0, 16.0, 12.0], [NAN, 8.0, NAN]])
    peak = np.array([17.5, 9.4, 15.0, NAN, 18.0])
    assert P.swell_of_arrival(period, peak).tolist() == [1, 0, -1, -1, 1]


def test_a_low_swell_never_counts():
    height = np.array([[1.5, 0.05, 0.0]])
    _, period, direction = P.drop_low(height, np.array([[10.0, 17.0, 0.0]]), np.array([[300.0, 180.0, 0.0]]))
    assert np.isfinite(period).tolist() == [[True, False, False]]
    assert P.any_swell_from(direction, [180.0, 300.0, 0.0]).tolist() == [[False, True, False]]


def test_any_swell_is_enough_for_the_first_rule_but_not_for_the_filter():
    # a high swell from the north-west carries the arrival, and a low one from the south is there as well
    direction = np.array([[310.0, 185.0, NAN]])
    carrier = P.swell_of_arrival(np.array([[17.0, 13.0, NAN]]), np.array([18.0]))
    bearings = [180.0, 315.0]
    assert P.any_swell_from(direction, bearings).tolist() == [[True, True]]
    assert P.one_swell_from(direction, carrier, bearings).tolist() == [[False, True]]


def test_the_tolerance_holds_across_north():
    direction = np.array([[350.0, NAN, NAN]])
    assert P.any_swell_from(direction, [30.0, 34.9, 35.1, 305.0, 304.9]).tolist() == [[True, True, False, True, False]]


def test_no_swell_and_no_carrier_come_from_nowhere():
    direction = np.array([[180.0, NAN, NAN], [NAN, NAN, NAN]])
    assert P.one_swell_from(direction, np.array([-1, 0]), [180.0]).tolist() == [[False], [False]]


def test_the_share_counts_only_the_arrivals_of_the_source():
    holds = np.array([[1, 0], [0, 0], [1, 1], [0, 1]], bool)        # time x sources
    steps = np.array([0, 2, 3])
    hit = np.array([[1, 0], [1, 1], [0, 0]], bool)                  # arrivals x sources
    assert P.share_at(holds, steps, hit).tolist() == [1.0, 1.0]
    assert P.share_at(holds, steps, np.ones((3, 2), bool)).tolist() == [2 / 3, 2 / 3]
    assert P.share_at(holds, steps, np.zeros((3, 2), bool)).tolist() == [0.0, 0.0]


def test_the_usual_share_is_that_of_the_months_of_the_arrivals():
    months = np.array([1, 1, 1, 1, 7, 7, 7, 7])
    holds = np.array([1, 0, 0, 0, 1, 1, 1, 0], bool)[:, None]       # 25% in January, 75% in July
    valid = np.ones(8, bool)
    steps = np.array([0, 4, 5])
    assert P.usual_share(holds, months, valid, steps, np.array([[1], [0], [0]], bool)).tolist() == [0.25]
    assert np.isclose(P.usual_share(holds, months, valid, steps, np.ones((3, 1), bool))[0], (0.25 + 0.75 + 0.75) / 3)
    valid[4:6] = False                                              # steps that cannot hold an arrival are left out
    assert P.usual_share(holds, months, valid, steps, np.array([[0], [1], [0]], bool)).tolist() == [0.5]


def test_the_half_years_are_read_in_order_at_the_right_cells(tmp_path):
    lat, lon = [20.0, 18.0], [200.0, 202.0]
    for n, (half, start) in enumerate((("H1", "2010-01-01"), ("H2", "2010-07-01"))):
        time = pd.date_range(start, periods=2, freq="6h")
        base = np.array([[[1, 2], [3, 4]], [[5, 6], [7, 8]]], np.float32) + 10 * n
        data = {f"{name}{k}": (("valid_time", "latitude", "longitude"), base + 100 * k)
                for name in ("swh", "mwp", "mwd") for k in (1, 2, 3)}
        xr.Dataset(data, {"valid_time": time, "latitude": lat, "longitude": lon}).to_netcdf(
            tmp_path / f"era5_partitions_2010_{half}.nc")
    times, height, _, direction = P.load_swells([18.0, 20.0], [200.0, 202.0], years=(2010,), folder=tmp_path)
    assert len(times) == 4 and pd.DatetimeIndex(times).is_monotonic_increasing
    assert height.shape == (4, 2, 3)
    assert height[0].tolist() == [[103, 203, 303], [102, 202, 302]]
    assert direction[2, 0].tolist() == [113, 213, 313]


def test_the_energy_is_split_by_the_half_of_the_compass_and_the_period():
    height = np.array([[[2.0, 1.0, np.nan]], [[1.0, 3.0, 2.0]]])        # time x places x 3
    period = np.array([[[12.0, 8.0, np.nan]], [[14.0, 11.0, 9.0]]])
    direction = np.array([[[350.0, 180.0, np.nan]], [[45.0, 200.0, 91.0]]])
    everything = P.energy_by_half(height, period, direction)
    assert everything[:, 0].tolist() == [[4.0, 1.0], [1.0, 13.0]]         # north, south; a missing swell adds nothing
    long_only = P.energy_by_half(height, period, direction, min_period=10.0)
    assert long_only[:, 0].tolist() == [[4.0, 0.0], [1.0, 9.0]]


def test_a_year_runs_from_july_to_june():
    times = np.array(["2010-06-30T18", "2010-07-01T00", "2010-12-31T18", "2011-01-01T00", "2011-06-30T18"],
                     "datetime64[ns]")
    assert P.july_year(times).tolist() == [2009, 2010, 2010, 2010, 2010]


def write_half(folder, year, half, start, height, direction, periods=2):
    """A half-year file with one swell of the given height and direction at every cell, and two empty swells."""
    time = pd.date_range(start, periods=periods, freq="6h")
    dims, shape = ("valid_time", "latitude", "longitude"), (periods, 2, 2)
    data = {}
    for k in (1, 2, 3):
        data[f"swh{k}"] = (dims, np.full(shape, height if k == 1 else 0.0, np.float32))
        data[f"mwp{k}"] = (dims, np.full(shape, 12.0, np.float32))
        data[f"mwd{k}"] = (dims, np.full(shape, direction, np.float32))
    xr.Dataset(data, {"valid_time": time, "latitude": [20.0, 18.0], "longitude": [200.0, 202.0]}).to_netcdf(
        folder / f"era5_partitions_{year}_{half}.nc")


def test_the_energy_per_year_is_the_mean_over_its_two_half_years(tmp_path):
    for year, half, start, height, direction in (
            (2010, "H1", "2010-01-01", 7.0, 90.0), (2010, "H2", "2010-07-01", 1.0, 0.0),
            (2011, "H1", "2011-01-01", 3.0, 0.0), (2011, "H2", "2011-07-01", 2.0, 180.0),
            (2012, "H1", "2012-01-01", 2.0, 180.0), (2012, "H2", "2012-07-01", 9.0, 0.0)):
        write_half(tmp_path, year, half, start, height, direction)
    months, steps, energy = P.month_energy([20.0, 18.0], [200.0, 202.0], [np.array([0, 1])], (2010, 2011, 2012),
                                           min_periods=(10.0, 13.0), folder=tmp_path)
    assert len(months) == 36 and steps.sum() == 12 and energy.shape == (36, 1, 2, P.N_SECTORS)
    years = P.year_means(P.north_south(energy), steps, months, [2010, 2011])
    assert years[:, 0, 0].tolist() == [[5.0, 0.0], [0.0, 4.0]]      # (1 + 1 + 9 + 9) / 4 from the north, then the south
    assert not years[:, 0, 1].any()                                 # no swell reaches a period of 13 s
    winter = P.year_means(P.north_south(energy), steps, months, [2010, 2011], calendar_months=(1, 2, 3))
    assert winter[:, 0, 0].tolist() == [[9.0, 0.0], [0.0, 4.0]]     # only January of the second calendar year


def test_the_sectors_add_up_to_the_two_halves(tmp_path):
    rng = np.random.default_rng(5)
    time = pd.date_range("2010-01-01", periods=40, freq="6h")
    dims, shape = ("valid_time", "latitude", "longitude"), (40, 2, 2)
    data = {}
    for k in (1, 2, 3):
        data[f"swh{k}"] = (dims, rng.uniform(0, 3, shape).astype(np.float32))
        data[f"mwp{k}"] = (dims, rng.uniform(6, 16, shape).astype(np.float32))
        data[f"mwd{k}"] = (dims, rng.choice([0.0, 22.5, 89.0, 90.0, 180.0, 269.9, 270.0, 359.9, 360.0], shape)
                           .astype(np.float32))
    coords = {"valid_time": time, "latitude": [20.0, 18.0], "longitude": [200.0, 202.0]}
    xr.Dataset(data, coords).to_netcdf(tmp_path / "era5_partitions_2010_H1.nc")
    write_half(tmp_path, 2010, "H2", "2010-07-01", 0.0, 0.0)
    lat, lon = [20.0, 18.0], [200.0, 202.0]
    _, steps, energy = P.month_energy(lat, lon, [np.array([0]), np.array([0, 1])], (2010,), (0.0, 10.0), tmp_path)
    _, height, period, direction = P.load_swells(lat, lon, (2010,), tmp_path, halves=("H1",))
    for k, limit in enumerate((0.0, 10.0)):
        direct = P.energy_by_half(height, period, direction, limit)            # time x places x 2
        assert np.allclose(P.north_south(energy)[:, 0, k].sum(0), direct[:, 0].sum(0))
        assert np.allclose(P.north_south(energy)[:, 1, k].sum(0), direct.mean(1).sum(0))
    assert steps.sum() == 42


def test_a_gap_in_the_years_is_refused(tmp_path):
    with pytest.raises(ValueError):
        P.month_energy([20.0], [200.0], [np.array([0])], (2010, 2012), folder=tmp_path)
