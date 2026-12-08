"""
Tests for the extension in `src/windsea.py`: wind sea, storms at a node and local events.
"""
import numpy as np
import pytest

from src import windsea as S


# ---- height of the wind sea --------------------------------------------------------------------

def test_wind_sea_height_adds_up_as_energy():
    # 3 m of swell and 4 m of wind sea give 5 m in total
    assert S.wind_sea_height([5.0], [3.0])[0] == pytest.approx(4.0)


def test_wind_sea_height_is_zero_when_the_swell_is_the_whole_sea():
    assert S.wind_sea_height([2.0, 2.0], [2.0, 2.001]).tolist() == [0.0, 0.0]


def test_wind_sea_height_is_missing_when_one_height_is_missing():
    out = S.wind_sea_height([np.nan, 2.0], [1.0, np.nan])
    assert np.isnan(out).all()


# ---- storms ------------------------------------------------------------------------------------

def test_storm_steps_marks_the_highest_values_of_each_month():
    wind_sea = np.arange(40, dtype=np.float32).reshape(40, 1)
    months = np.repeat([1, 7], 20)
    storm = S.storm_steps(wind_sea, months, pct=95.0)[:, 0]
    # one value in 20 lies above the 95th percentile of its month: the last of each month
    assert np.flatnonzero(storm).tolist() == [19, 39]


def test_storm_steps_uses_the_threshold_of_the_node():
    wind_sea = np.column_stack([np.arange(20.0), 100 + np.arange(20.0)]).astype(np.float32)
    storm = S.storm_steps(wind_sea, np.ones(20, int), pct=95.0)
    assert storm.sum(0).tolist() == [1, 1]


def test_storm_steps_is_false_for_a_missing_value():
    wind_sea = np.arange(20, dtype=np.float32).reshape(20, 1)
    wind_sea[19] = np.nan
    assert not S.storm_steps(wind_sea, np.ones(20, int))[19, 0]


# ---- storm before an event ---------------------------------------------------------------------

def storm_table():
    storm = np.zeros((30, 2), bool)
    storm[10, 0] = True
    return storm, np.ones((30, 2), bool)


def test_storm_before_looks_back_and_not_ahead():
    storm, known = storm_table()
    steps = np.array([9, 10, 14, 15])
    out = S.storm_before(storm, known, steps, np.zeros(4, int), look_back=4)
    # step 9 lies before the storm, 10 and 14 within 4 steps after it, 15 too late
    assert out.tolist() == [0.0, 1.0, 1.0, 0.0]


def test_storm_before_uses_the_node_of_the_event():
    storm, known = storm_table()
    assert S.storm_before(storm, known, [12, 12], [0, 1], look_back=4).tolist() == [1.0, 0.0]


def test_storm_before_is_unknown_when_a_value_is_missing():
    storm, known = storm_table()
    known[20, 0] = False
    out = S.storm_before(storm, known, [22, 12], [0, 0], look_back=4)
    assert np.isnan(out[0]) and out[1] == 1.0


def test_storm_before_keeps_a_storm_that_it_saw_despite_a_missing_value():
    storm, known = storm_table()
    known[12, 0] = False
    assert S.storm_before(storm, known, [13], [0], look_back=4).tolist() == [1.0]


def test_storm_before_is_unknown_at_the_start_of_the_record():
    storm, known = storm_table()
    assert np.isnan(S.storm_before(storm, known, [2], [1], look_back=4)[0])


# ---- check of an edge --------------------------------------------------------------------------

def test_windsea_ok_fails_only_above_the_limit():
    assert S.windsea_ok([0.0, 0.5, 0.51, 1.0]).tolist() == [True, True, False, False]


def test_windsea_ok_passes_a_link_without_a_value():
    assert S.windsea_ok([np.nan]).tolist() == [True]


# ---- storage -----------------------------------------------------------------------------------

def test_result_file_round_trip(tmp_path):
    path = tmp_path / "wind_sea.nc"
    S.write_wind_sea([1.0, 0.0, np.nan], [0.25, 0.75], [True, False], [0.5, np.nan], path=path)
    local, links, node_share = S.load_wind_sea(path)
    assert local[:2].tolist() == [1.0, 0.0] and np.isnan(local[2])
    assert links.storm_share.tolist() == [0.25, 0.75]
    assert links.pass_windsea.tolist() == [True, False]
    assert node_share[0] == 0.5 and np.isnan(node_share[1])


def test_loading_a_missing_file_names_the_step(tmp_path):
    with pytest.raises(FileNotFoundError, match="ext_wind_sea"):
        S.load_wind_sea(tmp_path / "wind_sea.nc")
