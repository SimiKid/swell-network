"""
Maps of node values on the ERA5 grid, shared by the figures of the analysis steps.

Every analysis step ends with one value per node, for example its degree or
its community. `node_grid` puts these values back on the latitude-longitude
grid, and `draw_map` draws them in the same way in every figure: land and
other cells that are not nodes in light grey, nodes without a value in dark
grey.
"""
import numpy as np
from matplotlib.colors import ListedColormap

from src.events import node_columns


def node_grid(masks, values):
    """
    Put one value per node on the grid of the masks.

    `values` is ordered by node id. Cells that are not nodes get NaN. Returns
    an array of latitude x longitude.
    """
    rows, cols = node_columns(masks)
    grid = np.full(masks.node.shape, np.nan)
    grid[rows, cols] = values
    return grid


def neighbour_mean(masks, values):
    """
    Mean value of the neighbouring nodes of every node: the cells to the north, south, east and west.

    Swell fields are smooth, so a measure that describes the swell should be
    similar at neighbouring cells. Comparing every node with this mean shows
    whether a measure forms regions on the map or jumps from cell to cell. A
    node without a neighbouring node with a value gets NaN.
    """
    rows, cols = node_columns(masks)
    grid = node_grid(masks, np.asarray(values, float))
    padded = np.pad(grid, 1, constant_values=np.nan)
    around = np.stack([padded[:-2, 1:-1], padded[2:, 1:-1], padded[1:-1, :-2], padded[1:-1, 2:]])
    count = np.isfinite(around).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.nansum(around, 0) / count
    return np.where(count > 0, mean, np.nan)[rows, cols]


def draw_map(ax, masks, values, title="", cmap="viridis", vmin=None, vmax=None, missing="#959595", **kwargs):
    """
    Draw one value per node as a map and return the coloured mesh for a colour bar.

    Nodes whose value is NaN are drawn in the colour `missing`, dark grey by
    default: these are the nodes that a measure does not cover, such as the
    nodes without links. Cells that are not nodes stay light grey.
    """
    values = np.asarray(values, float)
    ax.set_facecolor("#d9d9d9")
    mesh = ax.pcolormesh(masks.longitude, masks.latitude, node_grid(masks, values), cmap=cmap, vmin=vmin,
                         vmax=vmax, shading="nearest", **kwargs)
    if np.isnan(values).any():
        ax.pcolormesh(masks.longitude, masks.latitude, node_grid(masks, np.where(np.isnan(values), 1.0, np.nan)),
                      cmap=ListedColormap([missing]), shading="nearest")
    ax.set_aspect("equal")
    ax.set_xlabel("longitude (degrees east)")
    ax.set_title(title, loc="left")
    return mesh


def position(lat, lon):
    """A position as text, for example `22 N 202 E`."""
    return f"{abs(lat):g} {'N' if lat >= 0 else 'S'} {lon:g} E"
