"""
The common look of the figures in the report.

The figures come from many pipeline steps and stand next to each other in the
report. This module holds what they share, so that they read as one set:

- `report_style` sets the font, the line widths and the axes. The figures are
  drawn at the size at which they are printed (`TEXT_WIDTH` is the text width
  of the report), so a label of 8 points is 8 points on the page.
- `report_map` draws one value per node on a map with a pale sea, grey land and
  degree labels, and `mark_coast` marks a coast with the same star everywhere.
- Colours follow the kind of the value. An amount and a travel time run from
  light to dark in equal steps of lightness, so a darker cell always means
  more. A difference runs from blue over white to red. The five colours for
  groups were checked for readers with a colour vision deficiency.

The land of the maps is the land of the 2 degree grid, which the analysis uses,
with rounded corners. Only the look is defined here. The values come from the
pipeline steps.
"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import PathPatch
from matplotlib.path import Path
from matplotlib.ticker import FuncFormatter, MultipleLocator
from matplotlib.transforms import Affine2D

from src.era5 import RESULTS
from src.maps import node_grid, rounded_land

TEXT_WIDTH = 6.8            # inches, the text width of the report
DPI = 300

INK = "#24323f"             # text, single lines and outlines
SOFT = "#5d6975"            # axes, their numbers and notes
GREY = "#a3adb6"            # reference lines and points in the background
GRID = "#e4e9ed"            # grid lines
SEA = "#eef4f8"             # sea without a value
LAND, COAST = "#d8d5cf", "#a09b92"
OTHER_SEA = "#e6e4e0"       # sea cells that are not nodes, such as the Caribbean
NO_LINKS = "#8f99a3"        # nodes that a measure does not cover
STAR = "#d7191c"            # the coast of a map

# Groups, in this order. Every pair can be told apart with the common colour vision deficiencies.
BLUE, SAND, TEAL, CORAL, LILAC = "#2a6fa8", "#e5a93c", "#2a9d8c", "#d0653f", "#b08ad6"
PALE_BLUE = "#a9cbe0"


def ramp(name, *colours):
    """A colour scale through the given colours."""
    return LinearSegmentedColormap.from_list(name, colours)


# Equal steps of lightness (OKLab) from light to dark, and two such halves for the differences.
AMOUNT = ramp("amount", "#dff0ea", "#afddd1", "#82c8c3", "#57b1b6", "#3e96ae", "#2c7ba1", "#246090", "#204777",
              "#1b2f5e")
TIME = ramp("time", "#fde7c3", "#fac690", "#f4a274", "#e87e66", "#d25f6a", "#b4476d", "#903470", "#692b67",
            "#43205c")
DIFFERENCE = ramp("difference", "#1d4f7c", "#36709e", "#5292bf", "#85b3d2", "#b9d4e4", "#f4f3f0", "#f4c5b0", "#e9987c",
                  "#d86b4e", "#b34a36", "#8f2a20")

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
    "hatch.linewidth": 0.35,
    "hatch.color": INK,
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
    x, y, land = rounded_land(masks)
    ax.contourf(x, y, land, levels=[0.5, 2], colors=[LAND], zorder=2)
    ax.contour(x, y, land, levels=[0.5], colors=[COAST], linewidths=0.5, zorder=2)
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
    """Hatch the cells of the nodes where `selected` is true."""
    grid = np.nan_to_num(node_grid(masks, np.where(selected, 1.0, np.nan)))
    lon, lat = masks.longitude.values, masks.latitude.values
    half = abs(lat[1] - lat[0]) / 2
    cells = [Path.unit_rectangle().transformed(Affine2D().scale(2 * half).translate(lon[c] - half, lat[r] - half))
             for r, c in zip(*np.nonzero(grid))]
    if cells:
        ax.add_patch(PathPatch(Path.make_compound_path(*cells), facecolor="none", edgecolor=INK, linewidth=0,
                               hatch="/" * 11, zorder=1.6))


def mark_coast(ax, lon, lat, size=9):
    """Mark the coast node of a map with a red star."""
    ax.plot(lon, lat, marker="*", color=STAR, markersize=size, markeredgecolor="white", markeredgewidth=0.7,
            linestyle="none", zorder=5, clip_on=False)


def colour_bar(fig, mesh, ax, label, **kwargs):
    """A slim colour bar without a frame."""
    options = {"aspect": 30, "pad": 0.02, **kwargs}
    bar = fig.colorbar(mesh, ax=ax, label=label, **options)
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0, which="both")
    return bar
