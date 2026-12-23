"""
The common look of the figures in the report.

The figures come from many pipeline steps and stand next to each other in the
report. This module holds what they share, so that they read as one set:

- `report_style` sets the font, the line widths and the axes. The figures are
  drawn at the size at which they are printed (`TEXT_WIDTH` is the text width
  of the report), so a label of 8 points is 8 points on the page.
- `report_map` draws one value per node on a map with a pale sea, grey land and
  degree labels, and `mark_coast` marks a coast with the same star everywhere.
  `distance_circle`, `parallel` and `flow_arrows` add distances, latitudes and
  directions to a map.
- Colours follow the kind of the value. Amounts use viridis and travel times
  plasma: both have even steps of lightness, so equal steps of the value look
  equal, also in grey. A difference runs from blue over white to red. The
  colours for groups are those of Okabe and Ito, which readers with a colour
  vision deficiency can tell apart.

The coastlines are those of Natural Earth at 1:50 million, a public domain map
(`src/coastline.json`). They are drawn over the cells and are for orientation
only: the analysis uses the land of the 2 degree grid. Only the look is defined
here. The values come from the pipeline steps.
"""
import json
from functools import lru_cache
from pathlib import Path as FilePath

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import ListedColormap
from matplotlib.patches import PathPatch
from matplotlib.path import Path
from matplotlib.patheffects import withStroke
from matplotlib.ticker import FuncFormatter, MultipleLocator
from matplotlib.transforms import Affine2D

from src.era5 import RESULTS
from src.geo import destination
from src.maps import node_grid

COASTLINE = FilePath(__file__).resolve().parent / "coastline.json"
TEXT_WIDTH = 6.8            # inches, the text width of the report
DPI = 300

INK = "#1f2933"             # text, single lines and outlines
SOFT = "#4a5561"            # axes, their numbers and notes
GREY = "#8f9aa5"            # reference lines and points in the background
GRID = "#e4e9ed"            # grid lines
SEA = "#eef4f8"             # sea without a value
LAND, COAST = "#d8d5cf", "#a09b92"
OTHER_SEA = "#e6e4e0"       # sea cells that are not nodes, such as the Caribbean
NO_LINKS = "#8f8f8f"        # nodes that a measure does not cover
STAR = "#e31a1c"            # the coast of a map

# Groups: Okabe and Ito (2008), Color Universal Design
BLUE, ORANGE, GREEN, VERMILION = "#0072b2", "#e69f00", "#009e73", "#d55e00"
PINK, SKY, YELLOW = "#cc79a7", "#56b4e9", "#f0e442"
PALE_BLUE = "#a9d6f2"       # a light partner of the blue

AMOUNT, TIME, DIFFERENCE = "viridis", "plasma", "RdBu_r"

# Part of the ocean around the sources of each coast of `src.sources.COASTS`: west, east, south, north.
# All have the same shape, and the one of eastern Australia shows half the distance.
COAST_WINDOWS = {
    "Hawaii (north shore)": (143, 243, -1, 61),
    "California": (151, 251, -1, 61),
    "central Chile": (191, 291, -61, 1),
    "eastern Australia": (135, 185, -56, -25),
}

STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "sans",
    "mathtext.it": "sans:italic",
    "mathtext.bf": "sans:bold",
    "mathtext.cal": "sans",
    "font.size": 8,
    "axes.titlesize": 8,
    "axes.titlelocation": "left",
    "axes.titlepad": 5,
    "axes.labelsize": 7.5,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "legend.frameon": False,
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": GREY,
    "xtick.color": GREY,
    "ytick.color": GREY,
    "xtick.labelcolor": SOFT,
    "ytick.labelcolor": SOFT,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.axisbelow": True,
    "grid.color": GRID,
    "grid.linewidth": 0.6,
    "lines.linewidth": 1.4,
    "lines.solid_capstyle": "round",
    "hatch.linewidth": 0.5,
    "hatch.color": "white",
    "figure.dpi": DPI,
    "figure.constrained_layout.use": True,
}


def report_style():
    """The style of the report figures, for use as `with report_style():` around the drawing code."""
    return plt.rc_context(STYLE)


def save_report_figure(fig, name):
    """Write a figure to `results/<name>.png` at its printed size and close it."""
    fig.savefig(RESULTS / f"{name}.png", dpi=DPI)
    plt.close(fig)


def lettered(letter, title):
    """A panel title with its letter in bold, as the captions name it."""
    return rf"$\bf{{{letter}}}$   {title}"


def degree_label(value, positive, negative):
    """A coordinate as text, for example `30°N`. The equator is `0°`."""
    return "0°" if value == 0 else f"{abs(value):g}°{positive if value > 0 else negative}"


@lru_cache
def land_outlines():
    """The outlines of the land as a list of arrays with longitude (degrees east) and latitude."""
    rings = json.loads(COASTLINE.read_text(encoding="utf-8"))["rings"]
    return [np.reshape(ring, (-1, 2)) / 100 for ring in rings]


def report_map(ax, masks, values=None, title="", window=None, missing=SEA, lon_step=40, lat_step=30, **kwargs):
    """
    Draw one value per node in the style of the report and return the mesh for a colour bar.

    Without `values` only the empty map is drawn. `window` = (west, east,
    south, north) shows a part of the ocean. `missing` is the colour of the
    nodes without a value: the colour of the sea for maps of sources, where
    most of the ocean is empty, or `NO_LINKS` for nodes without links.
    Longitudes run in degrees east, as in the text of the report.
    """
    lon, lat = masks.longitude.values, masks.latitude.values
    background = np.where(masks.node.values == 1, 0, 1)
    ax.pcolormesh(lon, lat, background, cmap=ListedColormap([missing, OTHER_SEA]), vmin=0, vmax=1, shading="nearest",
                  zorder=0)
    mesh = None
    if values is not None:
        mesh = ax.pcolormesh(lon, lat, node_grid(masks, np.asarray(values, float)), shading="nearest", zorder=1,
                             **kwargs)
    ax.add_collection(PolyCollection(land_outlines(), facecolors=LAND, edgecolors=COAST, linewidths=0.35, zorder=2),
                      autolim=False)
    west, east, south, north = window or (lon.min() - 1, lon.max() + 1, lat.min() - 1, lat.max() + 1)
    ax.set_xlim(west, east)
    ax.set_ylim(south, north)
    ax.set_aspect("equal")
    ax.xaxis.set_major_locator(MultipleLocator(lon_step))
    ax.yaxis.set_major_locator(MultipleLocator(lat_step))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: degree_label(v, "E", "W")))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: degree_label(v, "N", "S")))
    ax.spines[:].set_visible(True)
    ax.set_title(title)
    return mesh


def outline(ax, masks, groups, colour=INK, width=0.5):
    """
    Draw a line along the borders of the cells between nodes of different groups.

    `groups` holds one number per node. Borders to land and to other cells
    that are not nodes are left out, because the coast is drawn there.
    """
    grid = node_grid(masks, np.asarray(groups, float))
    lon, lat = masks.longitude.values, masks.latitude.values
    half = abs(lat[1] - lat[0]) / 2
    with np.errstate(invalid="ignore"):
        rows, cols = np.nonzero(np.abs(np.diff(grid, axis=1)) > 0)      # neighbours in the east
        lines = [((lon[c] + half, lat[r] - half), (lon[c] + half, lat[r] + half)) for r, c in zip(rows, cols)]
        rows, cols = np.nonzero(np.abs(np.diff(grid, axis=0)) > 0)      # neighbours in the south
        lines += [((lon[c] - half, lat[r] - half), (lon[c] + half, lat[r] - half)) for r, c in zip(rows, cols)]
    ax.add_collection(LineCollection(lines, colors=colour, linewidths=width, capstyle="round", zorder=1.5),
                      autolim=False)


def hatch_nodes(ax, masks, selected):
    """Hatch the cells of the nodes where `selected` is true, in white because their colours are mostly dark."""
    grid = np.nan_to_num(node_grid(masks, np.where(selected, 1.0, np.nan)))
    lon, lat = masks.longitude.values, masks.latitude.values
    half = abs(lat[1] - lat[0]) / 2
    cells = [Path.unit_rectangle().transformed(Affine2D().scale(2 * half).translate(lon[c] - half, lat[r] - half))
             for r, c in zip(*np.nonzero(grid))]
    if cells:
        ax.add_patch(PathPatch(Path.make_compound_path(*cells), facecolor="none", edgecolor="white", linewidth=0,
                               hatch="/" * 9, zorder=1.6))


def mark_coast(ax, lon, lat, size=9):
    """Mark the coast node of a map with a red star."""
    ax.plot(lon, lat, marker="*", color=STAR, markersize=size, markeredgecolor="white", markeredgewidth=0.7,
            linestyle="none", zorder=5, clip_on=False)


def halo(width=1.4, colour="white"):
    """A thin rim that keeps a line or a text readable on every colour."""
    return [withStroke(linewidth=width, foreground=colour)]


def parallel(ax, latitude=0, **kwargs):
    """A thin line along a latitude, by default the equator."""
    ax.axhline(latitude, **{"color": SOFT, "lw": 0.5, "zorder": 1.8, **kwargs})


def distance_circle(ax, lon, lat, km, label_bearing=None):
    """
    Draw all points at a distance from a point, measured along great circles.

    Such a circle is not round on the map, because a degree of longitude gets
    shorter towards the poles. The label stands on the circle in the
    direction `label_bearing` (degrees clockwise from north).
    """
    y, x = destination(lat, lon, np.linspace(0, 360, 361), km)
    ax.plot(x, y, color=INK, lw=0.55, ls=(0, (5, 3)), zorder=1.8, path_effects=halo(1.1), scalex=False, scaley=False)
    if label_bearing is not None:
        y, x = destination(lat, lon, label_bearing, km)
        ax.text(x, y, f"{km:,.0f} km", ha="center", va="center", fontsize=6, color=INK, zorder=4, clip_on=True,
                path_effects=halo(2.2))


def flow_arrows(ax, lon, lat, east, north):
    """
    Draw arrows of a flow at the given positions, for example from `src.measures.mean_direction`.

    The arrows show directions as on a compass, with north at the top. An
    arrow of length 1 is as long as 9 degrees of the map.
    """
    ax.quiver(lon, lat, east, north, angles="uv", pivot="mid", scale_units="x", scale=1 / 9, units="width",
              width=0.0075, headwidth=3.6, headlength=3.8, headaxislength=3.4, color="white", edgecolor=INK,
              linewidth=0.35, zorder=3)


def colour_bar(fig, mesh, ax, label, **kwargs):
    """A slim colour bar without a frame."""
    options = {"aspect": 30, "pad": 0.02, **kwargs}
    bar = fig.colorbar(mesh, ax=ax, label=label, **options)
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0, which="both")
    return bar
