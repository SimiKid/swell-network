"""
The common look of the figures in the report.

The figures come from many pipeline steps and stand next to each other in the
report. This module holds what they share, so that they read as one set:

- `report_style` sets the font, the line widths and the axes. The figures are
  drawn at the size at which they are printed (`TEXT_WIDTH` is the text width
  of the report), so a label of 8 points is 8 points on the page.
- `report_map` draws one value per node in the style of the video: the sea and
  the land as small triangles (`src/lowpoly.py`), with a plain frame and degree
  labels. `mark_coast` marks a coast in the same way everywhere, and
  `distance_circle`, `parallel` and `flow_arrows` add distances, latitudes and
  directions.
- Colours follow the kind of the value, and the maps use a few steps with a
  number at each border, so that a value can be read. An amount runs from dark
  blue to pale green and a travel time from purple to yellow: a brighter cell
  always means more. A difference is dark where nothing changes, blue below
  zero and orange above. The colours for groups can be told apart with the
  common colour vision deficiencies.

Only the look is defined here. The values come from the pipeline steps.
"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.collections import LineCollection
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap, to_rgb
from matplotlib.patheffects import withStroke
from matplotlib.ticker import FuncFormatter, MultipleLocator

from src import lowpoly
from src.era5 import RESULTS
from src.geo import destination
from src.maps import node_grid

TEXT_WIDTH = 6.8            # inches, the text width of the report
DPI = 300

INK = "#1f2933"             # text, single lines and outlines
SOFT = "#4a5561"            # axes, their numbers and notes
GREY = "#8f9aa5"            # reference lines and points in the background
GRID = "#e4e9ed"            # grid lines
TARGET = "#d7301f"          # the target cell in the diagram of the method

# Maps
SEA = "#15324f"             # sea without a value
NOT_NODES = "#3a4d60"       # cells that are not nodes: ice, the Atlantic side and the edge of the land
NO_LINKS = "#727f8c"        # nodes that a measure does not cover
CREAM = "#fff3d6"           # names, lines and markers on the maps
MARKER_EDGE = "#8a2c16"
FLOW = "#ff9f4a"            # arrows of the flow

# Lines and points: Okabe and Ito (2008), Color Universal Design
BLUE, ORANGE, GREEN, VERMILION = "#0072b2", "#e69f00", "#009e73", "#d55e00"
PINK, SKY, YELLOW = "#cc79a7", "#56b4e9", "#f0e442"
PALE_BLUE = "#a9d6f2"       # a light partner of the blue
# Groups on the maps, next to the green of the land
MAP_GROUPS = ("#2a6fa8", "#e5a93c", "#2a9d8c", "#d0653f", "#b08ad6")


def ramp(name, *colours):
    """A colour scale through the given colours."""
    return LinearSegmentedColormap.from_list(name, colours)


AMOUNT = ramp("amount", "#22567d", "#2a6891", "#317b9e", "#4495aa", "#60afb4", "#87c8bf", "#b3dfcf", "#e2f5e4")
TIME = ramp("time", "#5d4a9a", "#85509d", "#ad5894", "#d06582", "#ec7a68", "#f99a55", "#fdbf62", "#fee58f")
DIFFERENCE = ramp("difference", "#9be3f7", "#5bbce6", "#3a8fc4", "#28618f", "#1c3a56", "#7a4a35", "#b8653a", "#ea8b43",
                  "#ffc277")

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


def even_steps(largest, n=7):
    """Borders of at most `n` equal colour steps from 0 with round numbers, the last one at or below `largest`."""
    size = 10.0 ** np.floor(np.log10(largest / n))
    step = next(size * k for k in (1, 2, 2.5, 5, 10, 20) if largest / (size * k) < n + 1)
    return step * np.arange(int(largest / step) + 1)


def report_map(ax, masks, values=None, title="", window=None, missing=SEA, lon_step=40, lat_step=30, scale=None,
               levels=None, extend="neither", colours=None):
    """
    Draw one value per node in the style of the report and return the colour scale for `colour_bar`.

    `scale` is one of the colour scales above and `levels` the borders of its
    steps. `extend` = "max" or "both" adds a step for the values beyond the
    borders. For groups, `colours` holds one colour per group instead, and the
    values are the numbers of the groups. `values` may also be a grid of rows
    x columns with a value for any cell. Without `values` only the empty map
    is drawn.

    `window` = (west, east, south, north) shows a part of the ocean. `missing`
    is the colour of the nodes without a value: the colour of the sea for maps
    of sources, where most of the ocean is empty, or `NO_LINKS` for nodes
    without links. Longitudes run in degrees east, as in the text of the
    report.
    """
    grid = np.full(masks.node.shape, np.nan)
    if values is not None:
        values = np.asarray(values, float)
        grid = values if values.ndim == 2 else node_grid(masks, values)
    norm, step, height = None, np.nan_to_num(grid).astype(int), np.zeros(grid.shape)
    if levels is not None:
        n_colours = len(levels) - 1 + {"neither": 0, "max": 1, "both": 2}[extend]
        colours = scale(np.linspace(0, 1, n_colours))[:, :3]
        norm = BoundaryNorm(levels, n_colours, extend=extend)
        step = np.clip(np.digitize(np.nan_to_num(grid), levels) - (extend != "both"), 0, n_colours - 1)
        height = np.abs(step - n_colours // 2) if extend == "both" else step + 1
        height = np.where(np.isfinite(grid), height, 0)
    palette = np.array([to_rgb(c) for c in ([SEA] if colours is None else colours)])
    background = np.where((masks.node.values == 1)[..., None], to_rgb(missing), to_rgb(NOT_NODES))
    cells = np.where(np.isfinite(grid)[..., None], palette[step], background)
    lowpoly.draw_sea(ax, masks, cells, height, np.isfinite(grid) & (levels is not None))

    lon, lat = masks.longitude.values, masks.latitude.values
    west, east, south, north = window or (lon.min() - 1, lon.max() + 1, lat.min() - 1, lat.max() + 1)
    lowpoly.draw_land(ax, scale=min(1.0, (east - west) / 120))
    ax.set_xlim(west, east)
    ax.set_ylim(south, north)
    ax.set_aspect("equal")
    ax.xaxis.set_major_locator(MultipleLocator(lon_step))
    ax.yaxis.set_major_locator(MultipleLocator(lat_step))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: degree_label(v, "E", "W")))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: degree_label(v, "N", "S")))
    ax.spines[:].set_visible(True)
    ax.set_title(title)
    return ScalarMappable(norm, ListedColormap(palette)) if norm is not None else None


def outline(ax, masks, groups, colour=CREAM, width=1.1):
    """Draw a line along the borders between nodes of different groups. `groups` holds one number per node."""
    lines = lowpoly.cell_borders(masks, node_grid(masks, np.asarray(groups, float)))
    ax.add_collection(LineCollection(lines, colors=colour, linewidths=width, capstyle="round", zorder=1.5),
                      autolim=False)


def mark_nodes(ax, lon, lat, size=1.1):
    """A small dot on nodes that need a remark, such as those that fail a check."""
    ax.scatter(lon, lat, s=size, color="white", linewidths=0, zorder=1.7)


def mark_coast(ax, lon, lat, size=5.5, colour=CREAM):
    """Mark the node of a coast with a hexagon."""
    ax.plot(lon, lat, marker="h", color=colour, markersize=size, markeredgecolor=MARKER_EDGE, markeredgewidth=0.9,
            linestyle="none", zorder=5, clip_on=False)


def name_place(ax, lon, lat, text, **kwargs):
    """A name on the map, readable on every colour."""
    ax.text(lon, lat, text, **{"ha": "center", "va": "center", "fontsize": 6.5, "color": CREAM, "zorder": 4,
                               "path_effects": halo(1.5), **kwargs})


def halo(width=1.4, colour=lowpoly.SHADOW):
    """A thin rim that keeps a line or a text readable on every colour."""
    return [withStroke(linewidth=width, foreground=colour)]


def parallel(ax, latitude=0, **kwargs):
    """A thin line along a latitude, by default the equator."""
    ax.axhline(latitude, **{"color": CREAM, "lw": 0.5, "alpha": 0.75, "zorder": 1.8, **kwargs})


def distance_circle(ax, lon, lat, km, label_bearing=None):
    """
    Draw all points at a distance from a point, measured along great circles.

    Such a circle is not round on the map, because a degree of longitude gets
    shorter towards the poles. The label stands on the circle in the
    direction `label_bearing` (degrees clockwise from north).
    """
    y, x = destination(lat, lon, np.linspace(0, 360, 361), km)
    ax.plot(x, y, color=CREAM, lw=0.6, ls=(0, (5, 3)), zorder=1.8, scalex=False, scaley=False)
    if label_bearing is not None:
        y, x = destination(lat, lon, label_bearing, km)
        name_place(ax, x, y, f"{km:,.0f} km", fontsize=6, clip_on=True)


def flow_arrows(ax, lon, lat, east, north):
    """
    Draw arrows of a flow at the given positions, for example from `src.measures.mean_direction`.

    The arrows show directions as on a compass, with north at the top. An
    arrow of length 1 is as long as 13 degrees of the map.
    """
    ax.quiver(lon, lat, east, north, angles="uv", pivot="mid", scale_units="x", scale=1 / 13, units="width",
              width=0.0085, headwidth=3.4, headlength=3.8, headaxislength=3.3, color=FLOW, edgecolor=lowpoly.SHADOW,
              linewidth=0.35, zorder=3)


def colour_bar(fig, mappable, ax, label, **kwargs):
    """A slim colour bar with one number at every border between two colours."""
    options = {"aspect": 28, "pad": 0.02, "ticks": mappable.norm.boundaries, "format": "{x:g}", **kwargs}
    bar = fig.colorbar(mappable, ax=ax, label=label, spacing="uniform", **options)
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0, which="both")
    return bar
