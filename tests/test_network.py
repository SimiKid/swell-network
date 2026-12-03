"""
Tests for the filters in `src/network.py`.

The geometry is checked on places whose answer is known from a map, the
filters on small hand-made cases.
"""
import numpy as np
import pandas as pd
import pytest

from src import network as W
from src.geo import gc_km
from src.masks import LAND, NODE


# ---- speed -------------------------------------------------------------------------------------

def test_group_speed_of_10_and_25_s_swell():
    assert W.group_speed_km_day(10) == pytest.approx(674.6, abs=0.5)
    assert W.group_speed_km_day(25) == pytest.approx(1686.5, abs=0.5)
    assert W.SPEED_RANGE == pytest.approx((674.6, 1686.5), abs=0.5)


@pytest.mark.parametrize("distance, lag_steps, expected", [
    (1000, 4, True),      # 1,000 km in 1 day
    (2000, 4, True),      # 2,000 km in 1 day: just possible with the tolerance of 6 h (1,686 x 1.25)
    (2200, 4, False),     # too fast even for 25 s swell
    (300, 4, False),      # too slow even for 10 s swell (674 x 0.75 = 506 km)
    (500, 1, True),       # 6 h: anything up to 1,686 x 0.5 = 843 km
    (900, 1, False),
])
def test_speed_filter(distance, lag_steps, expected):
    assert bool(W.speed_ok(distance, lag_steps)) is expected


@pytest.mark.parametrize("distance, lag_steps, expected", [
    # 6 h: the tolerance is as long as the travel time, so there is no lower limit at all
    (0, 1, True),
    (843, 1, True),       # up to 1,686 km/day x 12 h
    (844, 1, False),
    # 12 h: from 674 km/day x 6 h = 169 km to 1,686 km/day x 18 h = 1,265 km
    (168, 2, False),
    (170, 2, True),
    (1264, 2, True),
    (1266, 2, False),
])
def test_speed_filter_at_the_shortest_travel_times(distance, lag_steps, expected):
    assert bool(W.speed_ok(distance, lag_steps)) is expected
    assert lag_steps <= W.SHORT_LAG_STEPS                # these are the travel times flagged as short


def test_speed_filter_without_tolerance_is_the_plain_speed_range():
    lo, hi = W.SPEED_RANGE
    ok = W.speed_ok(np.array([lo * 0.99, lo * 1.01, hi * 0.99, hi * 1.01]), 4, tol=0)      # one day
    assert ok.tolist() == [False, True, True, False]


# ---- geometry ----------------------------------------------------------------------------------

@pytest.mark.parametrize("lat2, lon2, expected", [
    (10, 0, 0),           # due north
    (0, 10, 90),          # due east
    (-10, 0, 180),        # due south
    (0, 350, 270),        # due west (longitude 0 to 360)
])
def test_bearing_on_the_compass(lat2, lon2, expected):
    assert W.bearing_deg(0, 0, lat2, lon2) == pytest.approx(expected, abs=1e-6)


def test_bearing_from_hawaii_to_the_storm_of_january_2016():
    # the storm at 38 N, 190 E lies to the north-west of Hawaii; ERA5 gave 321 degrees there
    assert W.bearing_deg(22, 202, 38, 190) == pytest.approx(325, abs=5)


def test_angle_difference_wraps_around_north():
    assert W.angle_diff_deg(350, 10) == pytest.approx(20)
    assert W.angle_diff_deg(10, 350) == pytest.approx(20)
    assert W.angle_diff_deg(0, 180) == pytest.approx(180)


def test_path_points_follow_the_great_circle():
    lat, lon, path, spacing = W.path_points([0], [180], [0], [200], step_km=100)
    assert np.all(path == 0)
    assert lat == pytest.approx(np.zeros_like(lat), abs=1e-9)     # the equator is a great circle
    assert lon[0] == pytest.approx(180) and lon[-1] == pytest.approx(200)
    total = gc_km(0, 180, 0, 200)
    assert spacing[0] * (len(lat) - 1) == pytest.approx(total)
    assert spacing[0] <= 100


def test_path_points_of_several_paths_and_of_a_zero_length_path():
    lat, lon, path, spacing = W.path_points([0, 10], [180, 200], [0, 10], [190, 200])
    assert set(path.tolist()) == {0, 1}
    assert np.sum(path == 1) == 2                      # start and end of the zero-length path


# ---- land --------------------------------------------------------------------------------------

def small_grid():
    """Water everywhere, with a wall of land at longitude 200 to 204 between 20 S and 20 N."""
    grid_lat = np.arange(30, -31, -2.0)
    grid_lon = np.arange(180, 221, 2.0)
    category = np.full((len(grid_lat), len(grid_lon)), NODE, np.int8)
    wall = (np.abs(grid_lat)[:, None] <= 20) & (grid_lon[None, :] >= 200) & (grid_lon[None, :] <= 204)
    category[wall] = LAND
    return category, grid_lat, grid_lon


def test_path_across_land_is_blocked_and_path_around_it_is_not():
    category, grid_lat, grid_lon = small_grid()
    land_km, leaves = W.land_on_path([0, 26], [190, 190], [0, 26], [214, 214], category, grid_lat, grid_lon)
    assert land_km[0] > W.LAND_TOL_KM                  # straight through the wall
    assert land_km[1] == 0                             # north of the wall
    assert not leaves.any()


def test_path_leaving_the_box_is_marked():
    category, grid_lat, grid_lon = small_grid()
    _, leaves = W.land_on_path([0], [184], [0], [240], category, grid_lat, grid_lon)
    assert leaves[0]


def western_edge_grid():
    """The project grid (120 E to 290 E), water everywhere, with land in its first column between 20 S and 20 N."""
    grid_lat = np.arange(60, -61, -2.0)
    grid_lon = np.arange(120, 291, 2.0)
    category = np.full((len(grid_lat), len(grid_lon)), NODE, np.int8)
    category[np.abs(grid_lat) <= 20, 0] = LAND
    return category, grid_lat, grid_lon


def test_land_in_the_first_longitude_column_is_seen():
    # A path down the 120 E meridian: its points come out as 119.99999999999999 E, a rounding
    # error that once sent them to the far side of the globe, so the land was never looked up.
    category, grid_lat, grid_lon = western_edge_grid()
    land_km, leaves = W.land_on_path([36], [120], [-36], [120], category, grid_lat, grid_lon)
    assert land_km[0] == pytest.approx(gc_km(21, 120, -21, 120), abs=2 * W.PATH_STEP_KM)
    assert not leaves[0]


def test_points_within_half_a_cell_of_the_box_edges_belong_to_the_edge_cells():
    category, grid_lat, grid_lon = western_edge_grid()
    # 0.5 degrees west of the first column and 0.5 degrees east of the last: still inside
    land_km, leaves = W.land_on_path([10, 10], [119.5, 290.5], [-10, -10], [119.5, 290.5],
                                     category, grid_lat, grid_lon)
    assert land_km[0] > W.LAND_TOL_KM and land_km[1] == 0
    assert not leaves.any()
    # more than half a cell outside on either side: outside the box, never land
    land_km, leaves = W.land_on_path([10, 10], [118.5, 291.5], [-10, -10], [118.5, 291.5],
                                     category, grid_lat, grid_lon)
    assert leaves.all() and np.all(land_km == 0)


def test_chunked_land_gives_the_same_result():
    category, grid_lat, grid_lon = small_grid()
    args = ([0, 26, 10], [190, 190, 182], [0, 26, -10], [214, 214, 196])
    a = W.land_on_path(*args, category, grid_lat, grid_lon)
    b = W.land_on_paths_chunked(*(np.array(x, float) for x in args), category, grid_lat, grid_lon, chunk=2)
    assert np.allclose(a[0], b[0]) and np.array_equal(a[1], b[1])


def island_grid():
    """
    Water with three land masses, on a grid of 2 degrees around the equator.

    - a chain of three cells that touch at their corners only, from (4 N, 196 E) to (0 N, 200 E),
    - an island of one cell at (0 N, 210 E),
    - an island of two cells at (-8 N, 190 E) and (-8 N, 192 E).
    """
    grid_lat = np.arange(20, -21, -2.0)
    grid_lon = np.arange(180, 221, 2.0)
    category = np.full((len(grid_lat), len(grid_lon)), NODE, np.int8)
    for la, lo in ((4, 196), (2, 198), (0, 200), (0, 210), (-8, 190), (-8, 192)):
        category[np.argmin(np.abs(grid_lat - la)), np.argmin(np.abs(grid_lon - lo))] = LAND
    return category, grid_lat, grid_lon


def test_land_masses_are_the_groups_of_touching_land_cells():
    category, grid_lat, grid_lon = island_grid()
    labels, cells = W.land_masses(category)
    assert sorted(cells[1:].tolist()) == [1, 2, 3]            # the island, the pair and the chain
    assert (labels > 0).sum() == 6 and np.array_equal(labels > 0, category == LAND)
    chain = labels[np.argmin(np.abs(grid_lat - 2)), np.argmin(np.abs(grid_lon - 198))]
    assert cells[chain] == 3                                   # cells that touch at a corner belong together


def test_only_land_masses_of_three_cells_or_more_are_barriers():
    category, grid_lat, grid_lon = island_grid()
    barrier = W.barrier_cells(category)
    assert barrier.sum() == 3
    assert barrier[np.argmin(np.abs(grid_lat - 0)), np.argmin(np.abs(grid_lon - 200))]
    assert not barrier[np.argmin(np.abs(grid_lat - 0)), np.argmin(np.abs(grid_lon - 210))]
    assert W.barrier_cells(category, min_cells=2).sum() == 5
    assert W.barrier_cells(category, min_cells=1).sum() == 6


def test_a_barrier_of_one_cell_width_blocks_and_a_small_island_does_not():
    category, grid_lat, grid_lon = island_grid()
    barrier = W.barrier_cells(category)
    # along the equator across the last cell of the chain, and across the island of one cell
    land_km, _, barrier_km = W.land_on_path([0, 0], [196, 206], [0, 0], [204, 214], category, grid_lat, grid_lon,
                                            barrier=barrier)
    one_cell = gc_km(0, 199, 0, 201)                           # 222 km at the equator
    assert land_km == pytest.approx([one_cell, one_cell], abs=W.PATH_STEP_KM)
    assert barrier_km[0] == land_km[0] and barrier_km[1] == 0
    assert W.land_ok(land_km, barrier_km, land_tol=250).tolist() == [False, True]
    # without the stricter limit both paths are treated alike
    assert W.land_ok(land_km, land_tol=250).tolist() == [True, True]


@pytest.mark.parametrize("land_km, barrier_km, expected", [
    (0, 0, True),
    (200, 0, True),        # a small island: the limit over any land
    (201, 0, False),
    (100, 100, True),      # a barrier: the stricter limit
    (150, 150, False),
    (200, 100, True),      # 100 km of barrier and 100 km of island
    (250, 50, False),      # too much land in all
])
def test_land_filter_limits(land_km, barrier_km, expected):
    assert bool(W.land_ok(land_km, barrier_km)) is expected


def test_chunked_land_with_barriers_gives_the_same_result():
    category, grid_lat, grid_lon = island_grid()
    barrier = W.barrier_cells(category)
    args = ([0, 0, 10], [196, 206, 182], [0, 0, -10], [204, 214, 196])
    a = W.land_on_path(*args, category, grid_lat, grid_lon, barrier=barrier)
    b = W.land_on_paths_chunked(*(np.array(x, float) for x in args), category, grid_lat, grid_lon, chunk=2,
                                barrier=barrier)
    assert len(a) == len(b) == 3
    assert np.allclose(a[0], b[0]) and np.array_equal(a[1], b[1]) and np.allclose(a[2], b[2])


def test_main_land_mass_is_the_one_with_the_longest_stretch():
    category, grid_lat, grid_lon = island_grid()
    labels, cells = W.land_masses(category)
    # along 8 S across both cells of the pair, along the equator across chain and island, and open water
    crossed = W.main_land_mass([-8, 0, 12], [184, 196, 184], [-8, 0, 12], [198, 204, 198], labels, grid_lat, grid_lon)
    assert cells[crossed[0]] == 2 and cells[crossed[1]] == 3 and crossed[2] == 0
    # with the labels of the barriers only, the pair does not count
    only_barriers = np.where(W.barrier_cells(category), labels, 0)
    assert W.main_land_mass([-8], [184], [-8], [198], only_barriers, grid_lat, grid_lon)[0] == 0


# Paths whose answer is known from a map, on the real land mask of the project.
KNOWN_PATHS = [
    # name, source (lat, lon), target (lat, lon), blocked by land
    ("Great Australian Bight to the Coral Sea, across Australia", (-34, 130), (-16, 150), True),
    ("Pacific coast of Mexico to the Gulf of Mexico", (20, 250), (24, 266), True),
    ("down the western edge of the box, across Western Australia", (-36, 120), (-12, 120), True),
    ("Gulf of Alaska to Hawaii", (50, 215), (24, 202), False),
    ("California to Hawaii", (36, 236), (22, 204), False),
    ("Southern Ocean to Tahiti", (-50, 200), (-18, 210), False),
]


@pytest.mark.data
@pytest.mark.parametrize("name, source, target, blocked", KNOWN_PATHS, ids=[p[0] for p in KNOWN_PATHS])
def test_land_filter_on_the_real_mask(real_masks, name, source, target, blocked):
    land_km, leaves = W.land_on_path([source[0]], [source[1]], [target[0]], [target[1]], real_masks.category.values,
                                     real_masks.latitude.values, real_masks.longitude.values)
    assert not leaves[0]
    if blocked:
        assert land_km[0] > 2 * W.LAND_TOL_KM          # a continent, far above the limit
    else:
        assert land_km[0] == 0                         # open water all the way


# Narrow land on the real mask: one cell wide, so the path over it is at most about 200 km long.
NARROW_PATHS = [
    # name, source (lat, lon), target (lat, lon), blocked
    ("Sea of Japan to the Pacific, across northern Honshu", (38, 134), (38, 144), True),
    ("Gulf of California to the Pacific, across Baja California", (26, 250), (26, 244), True),
    ("Tasman Sea to the Pacific, across the South Island of New Zealand", (-44, 166), (-44, 176), True),
    ("past the Big Island of Hawaii", (20, 200), (20, 208), False),
    ("past Fiji", (-18, 174), (-18, 182), False),
]


@pytest.mark.data
@pytest.mark.parametrize("name, source, target, blocked", NARROW_PATHS, ids=[p[0] for p in NARROW_PATHS])
def test_narrow_barriers_block_and_small_islands_do_not(real_masks, name, source, target, blocked):
    category = real_masks.category.values
    land_km, _, barrier_km = W.land_on_path([source[0]], [source[1]], [target[0]], [target[1]], category,
                                            real_masks.latitude.values, real_masks.longitude.values,
                                            barrier=W.barrier_cells(category))
    assert 100 < land_km[0] <= W.LAND_TOL_KM           # all of them would pass a single limit of 200 km
    assert bool(W.land_ok(land_km, barrier_km)[0]) is not blocked


# ---- direction ---------------------------------------------------------------------------------

def event_table(rows):
    return pd.DataFrame(rows, columns=["node_id", "step", "direction"])


def test_only_events_that_follow_the_source_are_used():
    # node 0 has events at 10 and 50; node 1 receives them 4 steps later from 300 degrees,
    # and has an unrelated event at 80 from 180 degrees
    events = event_table([(0, 10, 0), (0, 50, 0), (1, 14, 300), (1, 54, 300), (1, 80, 180)])
    mean_dir, length, n = W.matched_directions(events, [0], [1], [4], n_steps=100)
    assert n[0] == 2
    assert mean_dir[0] == pytest.approx(300) and length[0] == pytest.approx(1)


def test_matching_allows_one_step_of_tolerance():
    events = event_table([(0, 10, 0), (1, 15, 90), (1, 13, 270)])     # delays 5 and 3 for lag 4
    _, _, n = W.matched_directions(events, [0], [1], [4], n_steps=100)
    assert n[0] == 2


def test_circular_mean_across_north():
    events = event_table([(0, 10, 0), (0, 30, 0), (1, 14, 350), (1, 34, 10)])
    mean_dir, _, _ = W.matched_directions(events, [0], [1], [4], n_steps=100)
    assert W.angle_diff_deg(mean_dir[0], 0) == pytest.approx(0, abs=1e-6)


def test_link_without_matched_events_has_no_direction():
    events = event_table([(0, 10, 0), (1, 60, 90)])
    mean_dir, length, n = W.matched_directions(events, [0], [1], [4], n_steps=100)
    assert n[0] == 0 and np.isnan(mean_dir[0]) and np.isnan(length[0])
    assert not W.direction_ok(mean_dir, np.array([0.0]))[0]


def test_several_links_of_one_source():
    events = event_table([(0, 10, 0), (1, 14, 100), (2, 18, 200)])
    mean_dir, _, n = W.matched_directions(events, [0, 0], [1, 2], [4, 8], n_steps=100)
    assert n.tolist() == [1, 1] and mean_dir == pytest.approx([100, 200])


def test_same_time_events_are_not_matched():
    # window centred on 1 step: delays 0, 1, 2 -> only 1 and 2 count, as in the link step
    events = event_table([(0, 10, 0), (0, 40, 0), (1, 10, 180), (1, 41, 300)])
    mean_dir, _, n = W.matched_directions(events, [0], [1], [1], n_steps=100)
    assert n[0] == 1 and mean_dir[0] == pytest.approx(300)


def test_delays_beyond_the_longest_are_not_matched():
    events = event_table([(0, 10, 0), (1, 10 + 57, 90), (1, 10 + 56, 270)])
    mean_dir, _, n = W.matched_directions(events, [0], [1], [56], n_steps=200)
    assert n[0] == 1 and mean_dir[0] == pytest.approx(270)


def test_missing_direction_affects_only_its_own_link():
    # node 2 has one event with a missing direction that no link of node 0 counts
    events = event_table([(0, 10, 0), (2, 14, 90), (2, 70, np.nan)])
    mean_dir, _, n = W.matched_directions(events, [0], [2], [4], n_steps=100)
    assert n[0] == 1 and mean_dir[0] == pytest.approx(90)


def test_mean_of_another_event_column_over_the_matched_events():
    # node 1 follows node 0 twice, with peak periods of 14 and 16 s; its third event is unrelated
    events = pd.DataFrame({"node_id": [0, 0, 1, 1, 1], "step": [10, 50, 14, 54, 80],
                           "direction": [0, 0, 300, 300, 180], "peak_period": [12.0, 12.0, 14.0, 16.0, 30.0]})
    mean_dir, length, n, means = W.matched_directions(events, [0], [1], [4], n_steps=100, mean_of=("peak_period",))
    assert n[0] == 2 and mean_dir[0] == pytest.approx(300)
    assert means["peak_period"][0] == pytest.approx(15.0)       # the period at the target, not at the source


def test_mean_ignores_missing_values_and_is_missing_when_all_are():
    # 2025 has no peak period: such events are left out of the mean, not counted as zero
    events = pd.DataFrame({"node_id": [0, 0, 1, 1, 2], "step": [10, 50, 14, 54, 14],
                           "direction": [0, 0, 300, 300, 90], "peak_period": [12.0, 12.0, 14.0, np.nan, np.nan]})
    _, _, n, means = W.matched_directions(events, [0, 0], [1, 2], [4, 4], n_steps=100, mean_of=("peak_period",))
    assert n.tolist() == [2, 1]
    assert means["peak_period"][0] == pytest.approx(14.0) and np.isnan(means["peak_period"][1])


def test_speed_ratio_is_one_for_swell_that_travels_at_its_group_speed():
    # 15 s swell covers 1,012 km per day; a link of that distance and one day has a ratio of 1
    speed = W.group_speed_km_day(15.0)
    assert speed == pytest.approx(1011.9, abs=0.5)
    assert (2 * speed / 2) / W.group_speed_km_day(15.0) == pytest.approx(1.0)
    assert W.group_speed_km_day(14.0) / W.group_speed_km_day(12.0) == pytest.approx(14 / 12)   # linear in the period


def test_direction_filter_tolerance():
    ok = W.direction_ok(np.array([300.0, 300.0, 300.0]), np.array([330.0, 344.0, 346.0]))
    assert ok.tolist() == [True, True, False]


# ---- period check ------------------------------------------------------------------------------

# 15 s swell covers 1,012 km per day. With the margin of 20% and the tolerance of 6 h a link may
# cover 1.2 x 1,012 km per day x (travel time + 6 h).
@pytest.mark.parametrize("distance, lag_steps, expected", [
    (1500, 4, True),      # 1 day: up to 1.2 x 1,012 x 1.25 = 1,518 km
    (1530, 4, False),
    (600, 1, True),       # 6 h: up to 1.2 x 1,012 x 0.5 = 607 km
    (615, 1, False),
    (10000, 32, True),    # 8 days: up to 1.2 x 1,012 x 8.25 = 10,018 km
    (10100, 32, False),
    (100, 32, True),      # far slower than its swell: not what this check is for
])
def test_period_check_fails_only_links_that_are_too_fast_for_their_swell(distance, lag_steps, expected):
    assert bool(W.period_ok(distance, lag_steps, 15.0)) is expected


def test_period_check_follows_the_measured_period():
    # 2,000 km in one day is too fast for 15 s swell and possible for 20 s swell (1,349 km per day)
    assert W.period_ok(np.array([2000.0, 2000.0]), 4, np.array([15.0, 20.0])).tolist() == [False, True]


def test_period_check_without_margin_and_tolerance_is_the_group_speed():
    speed = W.group_speed_km_day(15.0)
    ok = W.period_ok(np.array([0.99, 1.01]) * 2 * speed, 8, 15.0, margin=0, tol=0)       # two days
    assert ok.tolist() == [True, False]
    assert W.period_ok(1.25 * 2 * speed, 8, 15.0, margin=0.3, tol=0)                     # a wider margin


def test_link_without_a_peak_period_passes_the_period_check():
    assert W.period_ok(np.array([9000.0]), 1, np.array([np.nan])).tolist() == [True]


def test_period_check_is_stricter_than_the_upper_limit_of_the_speed_filter():
    # the two limits are equal at 25 s / 1.2 = 20.8 s; no link has a peak period that long
    lags = np.arange(1, 57)
    for period in (12.0, 15.0, 18.0, 20.0):
        limit = (1 + W.PERIOD_MARGIN) * W.group_speed_km_day(period) * (lags + 1) / 4
        assert W.period_ok(limit - 1, lags, period).all() and not W.period_ok(limit + 1, lags, period).any()
        assert np.all(limit < W.SPEED_RANGE[1] * (lags + 1) / 4)
    assert W.MAX_PERIOD_S / (1 + W.PERIOD_MARGIN) == pytest.approx(20.83, abs=0.01)


# ---- storage -----------------------------------------------------------------------------------

def link_table():
    """Five links: two pass the three filters, one of them fails the period check; the others fail one filter each."""
    return pd.DataFrame({
        "source": [0, 1, 2, 0, 1], "target": [1, 2, 0, 2, 0], "q": [0.3, 0.2, 0.5, 0.1, 0.4],
        "lag_h": [24, 48, 6, 72, 12],
        "distance_km": [1000.0, 2000.0, 300.0, 3000.0, 1200.0],
        "speed_km_day": [1000.0, 1000.0, 1200.0, 1000.0, 2400.0],
        "land_km": [0.0, 0.0, 450.0, 0.0, 0.0], "short_lag": [False, False, True, False, True],
        "pass_speed": [True, False, True, True, True], "pass_land": [True, True, False, True, True],
        "pass_direction": [True, True, True, False, True], "pass_period": [True, True, True, True, False],
    })


def node_list():
    return pd.DataFrame({"node_id": [0, 1, 2], "latitude": [0.0, 2.0, 4.0], "longitude": [180.0, 182.0, 184.0],
                         "tested": [True, True, False]})


def test_write_and_load_network(tmp_path):
    links, nodes = link_table(), node_list()
    path = tmp_path / "network.nc"
    W.write_network(links, nodes, path=path)
    e, n = W.load_network(path)
    assert list(zip(e.source, e.target)) == [(0, 1), (1, 0)]          # the links that pass the three filters
    assert e.q[0] == pytest.approx(0.3) and e.lag_h[0] == 24
    assert n.node_id.tolist() == [0, 1, 2]
    graph = W.load_network(path, as_graph=True)
    assert graph.number_of_nodes() == 3 and graph.number_of_edges() == 2
    assert graph[0][1]["weight"] == pytest.approx(0.3) and graph[0][1]["lag_h"] == 24
    assert graph.nodes[2]["tested"] in (False, 0)


def test_period_check_is_a_flag_and_the_strict_network_applies_it(tmp_path):
    path = tmp_path / "network.nc"
    W.write_network(link_table(), node_list(), path=path)
    edges, _ = W.load_network(path)
    assert edges.pass_period.tolist() == [True, False]                # the fast edge stays in the network
    strict, _ = W.load_network(path, strict=True)
    assert list(zip(strict.source, strict.target)) == [(0, 1)]
    pd.testing.assert_frame_equal(strict, edges[edges.pass_period].reset_index(drop=True))
    by_name, _ = W.load_network(path, filters=("speed", "land", "direction", "period"))
    pd.testing.assert_frame_equal(by_name, strict)
    graph = W.load_network(path, as_graph=True)
    assert graph[0][1]["pass_period"] is True and graph[1][0]["pass_period"] is False
    assert W.load_network(path, as_graph=True, strict=True).number_of_edges() == 1
    # the check alone, on all significant links
    assert len(W.load_network(path, filters=(), strict=True)[0]) == 4


def test_no_link_is_deleted_and_filters_can_be_chosen(tmp_path):
    links, nodes = link_table(), node_list()
    path = tmp_path / "network.nc"
    W.write_network(links, nodes, path=path)
    everything, _ = W.load_network(path, filters=())
    pd.testing.assert_frame_equal(links, everything[links.columns], check_dtype=False)
    assert everything.pass_speed.dtype == bool and everything.short_lag.dtype == bool
    # the file is compact, the table in memory is not: small integers would overflow in later arithmetic
    assert everything.source.dtype == np.int64 and everything.lag_h.dtype == np.int64
    assert everything.q.dtype == np.float64
    assert (everything.lag_h * 3_600_000).max() == 72 * 3_600_000
    before_direction, _ = W.load_network(path, filters=("speed", "land"))
    assert list(zip(before_direction.source, before_direction.target)) == [(0, 1), (0, 2), (1, 0)]
    speed_only, _ = W.load_network(path, filters=("speed",))
    assert len(speed_only) == 4
    assert W.load_network(path, as_graph=True, filters=()).number_of_edges() == 5
    with pytest.raises(ValueError):
        W.load_network(path, filters=("speed", "wind"))


def test_graph_carries_a_strength_and_a_length(tmp_path):
    path = tmp_path / "network.nc"
    W.write_network(link_table(), node_list(), path=path)
    graph = W.load_network(path, as_graph=True, filters=())
    edge = graph[0][1]
    assert edge["weight"] == pytest.approx(0.3) and edge["cost"] == pytest.approx(-np.log(0.3))
    assert edge["distance_km"] == 1000.0 and edge["short_lag"] is False and edge["land_km"] == 0.0
    assert type(edge["weight"]) is float and type(edge["lag_h"]) is int        # plain Python values
    few = W.load_network(path, as_graph=True, filters=(), attributes=("lag_h",))
    assert set(few[0][1]) == {"weight", "cost", "lag_h"}


def test_shortest_paths_need_the_cost_and_not_the_weight(tmp_path):
    import networkx as nx
    # two ways from 0 to 2: the direct link is weak (q = 0.1), the way over node 1 is strong (0.9 and 0.8)
    links = pd.DataFrame({"source": [0, 0, 1], "target": [2, 1, 2], "q": [0.1, 0.9, 0.8], "lag_h": [24, 12, 12],
                          "pass_speed": True, "pass_land": True, "pass_direction": True, "pass_period": True})
    path = tmp_path / "network.nc"
    W.write_network(links, node_list(), path=path)
    graph = W.load_network(path, as_graph=True)
    assert nx.shortest_path(graph, 0, 2, weight="cost") == [0, 1, 2]          # the strong chain: 0.72 > 0.1
    assert nx.shortest_path_length(graph, 0, 2, weight="cost") == pytest.approx(-np.log(0.9 * 0.8))
    assert nx.shortest_path(graph, 0, 2, weight="weight") == [0, 2]           # the trap: q read as a distance
    assert graph.out_degree(0, weight="weight") == pytest.approx(1.0)         # strength: q is the right weight


@pytest.mark.parametrize("flag", ["pass_speed", "pass_land", "pass_direction", "pass_period"])
def test_network_needs_every_flag(tmp_path, flag):
    with pytest.raises(ValueError):
        W.write_network(link_table().drop(columns=flag), node_list(), path=tmp_path / "network.nc")


def test_file_of_an_older_version_is_refused(tmp_path):
    import xarray as xr
    path = tmp_path / "network.nc"
    xr.Dataset({"edge_source": ("edge", [0]), "edge_target": ("edge", [1]), "node_node_id": ("node", [0, 1])}
               ).to_netcdf(path)
    with pytest.raises(ValueError, match="older version"):
        W.load_network(path)


def test_file_without_the_period_flag_gives_the_network_but_not_the_strict_one(tmp_path):
    import xarray as xr
    new, old = tmp_path / "network.nc", tmp_path / "older.nc"
    W.write_network(link_table(), node_list(), path=new)
    with xr.open_dataset(new) as ds:
        ds.load().drop_vars("link_pass_period").to_netcdf(old)       # as step 6 wrote it before the check
    edges, _ = W.load_network(old)
    assert list(zip(edges.source, edges.target)) == [(0, 1), (1, 0)]
    with pytest.raises(ValueError, match="older version"):
        W.load_network(old, strict=True)
