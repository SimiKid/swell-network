"""
Tests for the cell categories in `src/masks.py`.

The non-Pacific line and the region outlines are drawn by hand, so the tests
check them on places whose answer is known from a map. The node-set checks
use a small hand-made grid, so they need no ERA5 data.
"""
import numpy as np
import pandas as pd
import pytest
import xarray as xr

from src import masks as M
from src.era5 import PROJECT_YEARS


def one_cell(lat, lon):
    return np.array([float(lat)]), np.array([float(lon)])


@pytest.mark.parametrize("name, lat, lon, expected", [
    ("Gulf of Mexico", 24, 270, True),
    ("Caribbean Sea", 15, 285, True),
    ("Atlantic off Florida", 30, 288, True),
    ("Hudson Bay", 58, 274, True),
    ("Pacific off southern Mexico", 14, 262, False),
    ("Gulf of Panama", 6, 280, False),
    ("Gulf of California", 28, 248, False),
    ("off California", 34, 238, False),
    ("Hawaii", 20, 202, False),
    ("western equatorial Pacific", 0, 150, False),
])
def test_non_pacific_line(name, lat, lon, expected):
    assert bool(M.non_pacific(*one_cell(lat, lon))[0, 0]) is expected, name


def test_non_pacific_on_the_full_grid():
    # the real grid: 60 N to 60 S and 120 E to 290 E in steps of 2 degrees
    lat, lon = np.arange(60, -61, -2.0), np.arange(120, 291, 2.0)
    outside = M.non_pacific(lat, lon)
    assert outside.shape == (61, 86)
    assert not outside[lat < 9].any()          # south of Panama all water is Pacific
    assert not outside[:, lon < 260].any()     # nothing west of 100 W is cut


@pytest.mark.parametrize("name, lat, lon, expected", [
    ("Bering Sea", 58, 180, M.MARGINAL_SEA),
    ("Sea of Okhotsk", 55, 150, M.MARGINAL_SEA),
    ("Sea of Japan", 40, 135, M.MARGINAL_SEA),
    ("South China Sea", 14, 120, M.MARGINAL_SEA),
    ("Gulf of California", 28, 248, M.MARGINAL_SEA),
    ("south of Australia", -40, 130, M.INDIAN_SECTOR),
    ("Tasman Sea", -40, 160, M.OPEN_PACIFIC),
    ("Coral Sea", -16, 155, M.OPEN_PACIFIC),
    ("Hawaii", 20, 202, M.OPEN_PACIFIC),
    ("Gulf of Alaska", 56, 214, M.OPEN_PACIFIC),
])
def test_region_labels(name, lat, lon, expected):
    assert M.region_labels(*one_cell(lat, lon))[0, 0] == expected, name


def test_largest_component_keeps_the_biggest_group():
    grid = np.array([
        [1, 1, 0, 0, 0],
        [1, 1, 0, 0, 1],
        [0, 0, 1, 0, 1],
        [0, 0, 0, 0, 0],
    ], bool)
    kept = M.largest_component(grid)
    # the 2 x 2 block and the cell that touches it at a corner form one group of 5
    expected = np.zeros_like(grid)
    expected[:2, :2] = True
    expected[2, 2] = True
    assert (kept == expected).all()


def small_masks(years=PROJECT_YEARS):
    """Masks of a 2 x 3 grid with four nodes, shaped like the output of `build_masks`."""
    node = np.array([[1, 1, 0], [1, 0, 1]], np.int8)
    node_id = np.full(node.shape, -1, np.int32)
    node_id[node == 1] = np.arange(4)
    region = np.array([[1, 2, 0], [1, 0, 3]], np.int8)
    dims = ("latitude", "longitude")
    return xr.Dataset(
        {"node": (dims, node), "node_id": (dims, node_id), "region": (dims, region)},
        coords={"latitude": [2.0, 0.0], "longitude": [150.0, 152.0, 154.0]},
        attrs={"years": ",".join(str(y) for y in years)},
    )


def test_node_table_lists_nodes_in_id_order():
    table = M.node_table(small_masks())
    assert table["node_id"].tolist() == [0, 1, 2, 3]
    assert table[["latitude", "longitude"]].values.tolist() == [[2, 150], [2, 152], [0, 150], [0, 154]]
    assert table["region"].tolist() == [1, 2, 1, 3]


def test_check_accepts_the_committed_node_list(tmp_path):
    masks = small_masks()
    path = tmp_path / "nodes.csv"
    M.node_table(masks).to_csv(path, index=False)
    M.check_masks(masks, path)


def test_check_rejects_masks_from_other_years(tmp_path):
    with pytest.raises(ValueError, match="years"):
        M.check_masks(small_masks(years=range(2015, 2026)), tmp_path / "absent.csv")


def test_check_rejects_a_different_node_list(tmp_path):
    masks = small_masks()
    path = tmp_path / "nodes.csv"
    other = M.node_table(masks)
    other.loc[3, "longitude"] = 156.0   # one node moved: ids no longer mean the same cell
    other.to_csv(path, index=False)
    with pytest.raises(ValueError, match="nodes"):
        M.check_masks(masks, path)


def test_build_masks_stops_when_a_year_is_missing(monkeypatch):
    monkeypatch.setattr(M, "missing_years", lambda years: [2007])
    with pytest.raises(FileNotFoundError, match="2007"):
        M.build_masks()


def test_committed_node_list_matches_the_rules():
    # results/02_nodes.csv is committed; it must be consistent on its own
    table = pd.read_csv(M.NODES_FILE)
    assert table["node_id"].tolist() == list(range(len(table)))
    LAT, LON = table["latitude"].to_numpy(), table["longitude"].to_numpy()
    for lat, lon in zip(LAT, LON):
        assert not M.non_pacific(np.array([lat]), np.array([lon]))[0, 0]
    # nodes are numbered in row order: north to south, then west to east
    order = np.lexsort((LON, -LAT))
    assert (order == np.arange(len(table))).all()
