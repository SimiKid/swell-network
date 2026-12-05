"""
Tests of the map helpers on a small grid.
"""
import numpy as np
import xarray as xr

from src.maps import neighbour_mean, node_grid, position


def small_masks():
    """Grid of 2 x 3 cells; the cell in the lower right corner is land, the others are nodes 0 to 4."""
    node = np.array([[1, 1, 1], [1, 1, 0]])
    node_id = np.array([[0, 1, 2], [3, 4, -1]])
    return xr.Dataset({"node": (("latitude", "longitude"), node), "node_id": (("latitude", "longitude"), node_id)},
                      coords={"latitude": [2.0, 0.0], "longitude": [100.0, 102.0, 104.0]})


def test_node_grid_puts_the_values_at_their_cells():
    grid = node_grid(small_masks(), [10.0, 11.0, 12.0, 13.0, 14.0])
    assert grid[0].tolist() == [10.0, 11.0, 12.0]
    assert grid[1, :2].tolist() == [13.0, 14.0] and np.isnan(grid[1, 2])


def test_neighbour_mean_uses_the_four_cells_around_a_node():
    mean = neighbour_mean(small_masks(), [10.0, 11.0, 12.0, 13.0, 14.0])
    assert mean[0] == (11.0 + 13.0) / 2             # node 0: east and south
    assert mean[1] == (10.0 + 12.0 + 14.0) / 3      # node 1: west, east and south
    assert mean[2] == 11.0                          # node 2: west only, land lies to the south


def test_neighbour_mean_skips_neighbours_without_a_value():
    mean = neighbour_mean(small_masks(), [10.0, np.nan, 12.0, 13.0, 14.0])
    assert mean[0] == 13.0
    assert np.isnan(mean[2])


def test_position_as_text():
    assert position(22.0, 202.0) == "22 N 202 E"
    assert position(-34.0, 286.0) == "34 S 286 E"
