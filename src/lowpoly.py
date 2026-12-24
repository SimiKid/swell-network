"""
The sea and the land of the report maps as small triangles, in the style of the video.

Every cell of the ERA5 grid is drawn as two triangles, and both show the value
of that cell. No value is interpolated or smoothed. The corners of the cells
are moved a little at random, which gives the uneven triangles, and light from
the north-west gives them a relief. The light changes the brightness by at
most 6 percent. A shaded colour therefore stays closest to its own step of the
colour bar and can still be read there, as long as a scale has at most eight
steps (tested in `tests/test_lowpoly.py`).

The coastlines are those of Natural Earth at 1:50 million, a public domain map
(`src/coastline.json`). They are drawn over the cells and are for orientation
only: the analysis uses the land of the 2 degree grid. The green of the land
has no meaning. All random numbers come from a fixed seed, so every run draws
the same map.
"""
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import to_rgb
from matplotlib.path import Path as Outline
from scipy.spatial import Delaunay

COASTLINE = Path(__file__).resolve().parent / "coastline.json"
SEED = 7
JITTER = 0.5                # corners of the cells are moved by up to this many degrees
GRAIN = 0.025               # random part of the brightness of a triangle that shows a value
OPEN_GRAIN = 0.08           # the same for groups and for sea without a value, where no scale has to be read
RELIEF = 0.035              # largest part of the brightness that comes from the light
LIGHT = np.array([-0.55, 0.65, 1.1]) / np.linalg.norm([-0.55, 0.65, 1.1])    # direction to the light

GREENS = ("#4f7f52", "#5b8c5c", "#67986a", "#45734b", "#72a273", "#558658")
SAND, SHADOW = "#dfe3cc", "#0a1a30"
LAND_BOX = (104, 306, -66, 66)      # part of the coastline file that is filled with triangles
LAND_SPACING = 1.7                  # distance between the corners of the land triangles in degrees


@lru_cache
def sea_mesh(n_lat, n_lon, west, north, step):
    """
    Corners and triangles of the sea: two triangles per cell of the grid, the same ones for every map.

    Corners on the edge of the grid stay on it. Every cell is cut along its
    shorter diagonal. Returns the corners as an array of rows x columns x
    (longitude, latitude), the corner numbers of every triangle and a random
    number from -1 to 1 for the grain of every triangle. The triangles 2k and
    2k + 1 belong to cell k, counted row by row from the north-west.
    """
    rng = np.random.default_rng(SEED)
    x, y = np.meshgrid(west + step * np.arange(n_lon + 1), north - step * np.arange(n_lat + 1))
    dx, dy = rng.uniform(-JITTER, JITTER, (2, *x.shape))
    dx[:, [0, -1]], dy[[0, -1], :] = 0, 0
    corners = np.stack([x + dx, y + dy], axis=-1)
    flat, number = corners.reshape(-1, 2), np.arange(x.size).reshape(x.shape)
    a, b, c, d = (n.ravel() for n in (number[:-1, :-1], number[:-1, 1:], number[1:, :-1], number[1:, 1:]))
    cut = (np.linalg.norm(flat[a] - flat[d], axis=1) <= np.linalg.norm(flat[b] - flat[c], axis=1))[:, None]
    first = np.where(cut, np.stack([a, b, d], 1), np.stack([a, b, c], 1))
    second = np.where(cut, np.stack([a, d, c], 1), np.stack([b, d, c], 1))
    triangles = np.stack([first, second], axis=1).reshape(-1, 3)
    return corners, triangles, rng.uniform(-1, 1, len(triangles))


def grid_mesh(masks):
    """The mesh of the sea for the grid of the masks."""
    lat, lon = masks.latitude.values, masks.longitude.values
    step = float(abs(lat[1] - lat[0]))
    return sea_mesh(len(lat), len(lon), float(lon[0]) - step / 2, float(lat[0]) + step / 2, step)


def draw_sea(ax, masks, colours, height, scaled, by_cell=False):
    """
    Draw the cells of the grid as triangles.

    `colours` holds one RGB colour per cell (rows x columns x 3) and `height`
    the height of every cell for the relief, for example the number of its
    colour step. The relief only makes the triangles brighter or darker.
    `scaled` is true for the cells whose colour is read on a scale. They get
    less grain than the others. With `by_cell` both triangles of a cell get
    the same grain, so that the cells can be told apart.
    """
    corners, triangles, grain = grid_mesh(masks)
    padded = np.pad(np.asarray(height, float), 1, mode="edge")
    around = (padded[:-1, :-1] + padded[:-1, 1:] + padded[1:, :-1] + padded[1:, 1:]) / 4
    surface = np.concatenate([corners, 1.2 * around[..., None]], axis=-1).reshape(-1, 3)[triangles]
    normal = np.cross(surface[:, 1] - surface[:, 0], surface[:, 2] - surface[:, 0])
    normal *= np.sign(normal[:, 2:]) / np.linalg.norm(normal, axis=1, keepdims=True)
    if by_cell:
        grain = np.repeat(grain[::2], 2)
    grain = grain * np.repeat(np.where(scaled, GRAIN, OPEN_GRAIN).ravel(), 2)
    light = np.clip(0.2 * (normal @ LIGHT - LIGHT[2]), -RELIEF, RELIEF)
    shaded = np.clip(np.repeat(np.reshape(colours, (-1, 3)), 2, axis=0) * (1 + light + grain)[:, None], 0, 1)
    ax.add_collection(PolyCollection(corners.reshape(-1, 2)[triangles], facecolors=shaded, edgecolors=shaded,
                                     linewidths=0.25, zorder=1), autolim=False)


def cell_borders(masks, groups):
    """
    The lines between neighbouring cells of different groups, along the corners of the mesh.

    `groups` holds one number per cell, NaN for cells without a group. Borders
    to such cells are left out, because the coast is drawn there.
    """
    corners, _, _ = grid_mesh(masks)
    with np.errstate(invalid="ignore"):
        r, c = np.nonzero(np.abs(np.diff(groups, axis=1)) > 0)          # neighbours in the east
        lines = list(np.stack([corners[r, c + 1], corners[r + 1, c + 1]], axis=1))
        r, c = np.nonzero(np.abs(np.diff(groups, axis=0)) > 0)          # neighbours in the south
        return lines + list(np.stack([corners[r + 1, c], corners[r + 1, c + 1]], axis=1))


@lru_cache
def land_outlines():
    """The outlines of the land as a list of arrays with longitude (degrees east) and latitude."""
    rings = json.loads(COASTLINE.read_text(encoding="utf-8"))["rings"]
    return [np.reshape(ring, (-1, 2)) / 100 for ring in rings]


@lru_cache
def land_mesh():
    """The triangles that cover the land and their colours. They reach over the coast and are cut there."""
    rng = np.random.default_rng(SEED)
    west, east, south, north = LAND_BOX
    x, y = np.meshgrid(np.arange(west, east, LAND_SPACING), np.arange(south, north, LAND_SPACING))
    points = np.stack([x.ravel(), y.ravel()], axis=1) + rng.uniform(-0.6, 0.6, (x.size, 2))
    corners = Delaunay(points).simplices
    on_land = np.zeros(len(points), bool)
    for ring in land_outlines():
        on_land |= Outline(ring).contains_points(points)
    corners = corners[on_land[corners].any(axis=1)]
    greens = np.array([to_rgb(c) for c in GREENS])
    greens = (greens.mean(axis=0) + 0.6 * (greens - greens.mean(axis=0)))[rng.integers(0, len(greens), len(corners))]
    return points[corners], np.clip(greens * rng.uniform(0.94, 1.06, (len(corners), 1)), 0, 1)


def draw_land(ax, scale=1.0):
    """Draw the land: a shadow on the sea, green triangles and a rim of sand. `scale` < 1 is for enlarged maps."""
    outlines = land_outlines()
    ax.add_collection(PolyCollection([ring + scale * np.array([0.5, -0.6]) for ring in outlines], facecolors=SHADOW,
                                     linewidths=0, alpha=0.5, zorder=2), autolim=False)
    ax.add_collection(PolyCollection(outlines, facecolors=GREENS[0], linewidths=0, zorder=2.1), autolim=False)
    triangles, colours = land_mesh()
    land = PolyCollection(triangles, facecolors=colours, edgecolors=colours, linewidths=0.25, zorder=2.2)
    ax.add_collection(land, autolim=False)
    closed = [Outline(np.vstack([ring, ring[:1]]), closed=True) for ring in outlines]
    land.set_clip_path(Outline.make_compound_path(*closed), ax.transData)
    land.set_clip_box(ax.bbox)                      # the path alone would let the land run past the frame
    ax.add_collection(PolyCollection(outlines, facecolors="none", edgecolors=SAND, linewidths=0.55, zorder=2.3),
                      autolim=False)
