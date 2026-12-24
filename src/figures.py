"""
The common look of the figures in the report.

The figures come from many pipeline steps and stand next to each other in the
report. This module holds what they share, so that they read as one set:

- `report_style` sets the font, the line widths and the axes. The figures are
  drawn at the size at which they are printed (`TEXT_WIDTH` is the text width
  of the report), so a label of 8 points is 8 points on the page.
- `report_map` draws one value per node in the style of the video: the sea and
  the land as small triangles (`src/lowpoly.py`), with a plain frame and degree
  labels. What appears on several maps is drawn by one function, so that it
  looks the same everywhere: `report_map` adds the equator, `mark_coast` the
  coasts, `mark_nodes` the dots, `distance_circle` distances and `edge_curves`
  edges. `map_key` explains these signs in a line below the maps.
- Colours follow the kind of the value, and the maps use a few steps with a
  number at each border, so that a value can be read. The maps are cold: an amount runs
  from dark blue to ice and the groups are blue, aqua and violet. A travel time runs from blue-violet to yellow, so that the two kinds of value cannot be
  mixed up. A brighter cell always means more. A difference is dark where nothing changes, blue below
  zero and orange above. The colours for groups can be told apart with the
  common colour vision deficiencies.

Only the look is defined here. The values come from the pipeline steps.
"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.collections import LineCollection
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap, to_rgb
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.patheffects import withStroke
from matplotlib.ticker import FuncFormatter, MultipleLocator

from src import lowpoly
from src.era5 import RESULTS
from src.geo import destination, great_circle
from src.maps import node_grid

TEXT_WIDTH = 6.8            # inches, the text width of the report
DPI = 300

INK = "#1f2933"             # text, single lines and outlines
SOFT = "#4a5561"            # axes, their numbers and notes
GREY = "#8f9aa5"            # reference lines and points in the background
GRID = "#e4e9ed"            # grid lines
TARGET = "#d7301f"          # the target cell in the diagram of the method

# Maps
SEA = "#16304f"             # sea without a value
NOT_NODES = "#3d4f66"       # cells that are not nodes: ice, the Atlantic side and the edge of the land
NO_LINKS = "#75839a"        # nodes that a measure does not cover
ICE = "#f1f8fd"             # names, lines and markers on the maps
FLOW = "#ffa552"            # edges towards the equator, and what stands out against the blue
AWAY = "#8cc8f5"            # edges away from the equator or along a latitude

# Lines and points: Okabe and Ito (2008), Color Universal Design
BLUE, ORANGE, GREEN, VERMILION = "#0072b2", "#e69f00", "#009e73", "#d55e00"
PINK, SKY, YELLOW = "#cc79a7", "#56b4e9", "#f0e442"
PALE_BLUE = "#a9d6f2"       # a light partner of the blue
# Groups on the maps, next to the green of the land
MAP_GROUPS = ("#2f7cc4", "#a58be0", "#4cc3c7", "#24406f", "#cfe4f6")


def ramp(name, *colours):
    """A colour scale through the given colours."""
    return LinearSegmentedColormap.from_list(name, colours)


AMOUNT = ramp("amount", "#1d4a7e", "#235f99", "#2c78b1", "#3f92c4", "#62aed2", "#8ec9df", "#bde1eb", "#edf9fa")
TIME = ramp("time", "#4a4a9c", "#74509f", "#a05796", "#c86486", "#e77a6b", "#f79a57", "#fdbf62", "#fee58f")
DIFFERENCE = ramp("difference", "#a6e1f8", "#5fb6ea", "#3a8aca", "#285d97", "#1b365a", "#7a4a35", "#b8653a", "#ea8b43",
                  "#ffc277")

# Borders of the colours on every map of the link measure q and of travel times in days
Q_STEPS = (0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4)
DAY_STEPS = (0, 0.5, 1, 2, 3, 5, 7, 10)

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


# Signs that appear on several maps
COAST_MARK = {"marker": "h", "color": ICE, "markersize": 5.5, "markeredgecolor": TARGET, "markeredgewidth": 1.0,
              "linestyle": "none"}
DASHED = {"color": ICE, "lw": 0.7, "ls": (0, (4, 2.5))}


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
               levels=None, extend="neither", colours=None, cells=False):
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
    without links. `cells` draws the borders of the cells. Longitudes run in
    degrees east, as in the text of the report. The equator is drawn when the
    map shows both sides of it.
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
    filled = np.where(np.isfinite(grid)[..., None], palette[step], background)
    lowpoly.draw_sea(ax, masks, filled, height, np.isfinite(grid) & (levels is not None), by_cell=cells)
    if cells:
        lines = lowpoly.cell_borders(masks, np.arange(grid.size).reshape(grid.shape))
        ax.add_collection(LineCollection(lines, colors=lowpoly.SHADOW, linewidths=0.25, alpha=0.55, zorder=1.2),
                          autolim=False)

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
    if south < -5 and north > 5:
        ax.axhline(0, color=ICE, lw=0.5, alpha=0.8, zorder=1.8)
    return ScalarMappable(norm, ListedColormap(palette)) if norm is not None else None


def outline(ax, masks, groups, colour=ICE, width=0.9):
    """Draw a line along the borders between nodes of different groups. `groups` holds one number per node."""
    lines = lowpoly.cell_borders(masks, node_grid(masks, np.asarray(groups, float)))
    ax.add_collection(LineCollection(lines, colors=colour, linewidths=width, capstyle="round", zorder=1.5),
                      autolim=False)


def mark_nodes(ax, lon, lat, size=1.3):
    """A small dot on nodes that need a remark, such as those that fail a check."""
    ax.scatter(lon, lat, s=size, color="white", edgecolors=lowpoly.SHADOW, linewidths=0.15, zorder=1.7)


def mark_coast(ax, lon, lat, size=5.5):
    """Mark the node of a coast with a hexagon."""
    ax.plot(lon, lat, **{**COAST_MARK, "markersize": size}, zorder=5, clip_on=False)


def name_place(ax, lon, lat, text, **kwargs):
    """A name on the map, readable on every colour."""
    ax.text(lon, lat, text, **{"ha": "center", "va": "center", "fontsize": 6.5, "color": ICE, "zorder": 4,
                               "path_effects": halo(1.5), **kwargs})


def halo(width=1.4, colour=lowpoly.SHADOW):
    """A thin rim that keeps a line or a text readable on every colour."""
    return [withStroke(linewidth=width, foreground=colour)]


def limit_line(ax, latitude, west=None, east=None):
    """A dashed line along a latitude, from edge to edge or between two longitudes."""
    west, east = west or ax.get_xlim()[0], east or ax.get_xlim()[1]
    ax.plot([west, east], [latitude, latitude], **DASHED, zorder=1.8, scalex=False, scaley=False)


def distance_circle(ax, lon, lat, km, label_bearing=None):
    """
    Draw all points at a distance from a point, measured along great circles.

    Such a circle is not round on the map, because a degree of longitude gets
    shorter towards the poles. The label stands on the circle in the
    direction `label_bearing` (degrees clockwise from north).
    """
    y, x = destination(lat, lon, np.linspace(0, 360, 361), km)
    ax.plot(x, y, **DASHED, zorder=1.8, scalex=False, scaley=False)
    if label_bearing is not None:
        y, x = destination(lat, lon, label_bearing, km)
        name_place(ax, x, y, f"{km:,.0f} km", fontsize=6, clip_on=True)


def edge_curves(ax, lat, lon, sources, targets, width=0.45):
    """
    Draw edges as great circles that fade in from the source to the target.

    The bright end is the target. Edges whose target lies nearer to the
    equator than their source are orange, all others blue.
    """
    share = np.linspace(0, 1, 25)
    y, x = great_circle(lat[sources], lon[sources], lat[targets], lon[targets], share)
    pieces = np.stack([np.stack([x[:, :-1], y[:, :-1]], -1), np.stack([x[:, 1:], y[:, 1:]], -1)], axis=2)
    colours = np.zeros((*pieces.shape[:2], 4))
    towards = np.abs(lat[targets]) < np.abs(lat[sources])
    colours[..., :3] = np.where(towards[:, None, None], to_rgb(FLOW), to_rgb(AWAY))
    colours[..., 3] = share[1:] ** 1.5
    ax.add_collection(LineCollection(pieces.reshape(-1, 2, 2), colors=colours.reshape(-1, 4), linewidths=width,
                                     capstyle="butt", zorder=1.9), autolim=False)


def map_key(fig, *signs, ncol=None):
    """
    A line below the maps that explains their signs.

    Every sign is a pair of its kind and its text. The kinds are "coast",
    "dot" and "dashed", each drawn on a piece of sea as on the map, or a
    colour for a filled box.
    """
    marks = {"coast": COAST_MARK, "dashed": DASHED,
             "dot": {"marker": "o", "color": "white", "markersize": 2, "linestyle": "none"}}
    handles = [(Patch(color=SEA), Line2D([], [], **marks[kind])) if kind in marks else (Patch(color=kind),)
               for kind, _ in signs]
    fig.legend(handles, [text for _, text in signs], loc="outside lower center", ncol=ncol or len(signs),
               handler_map={tuple: HandlerTuple(ndivide=1, pad=0)}, handlelength=1.9, handleheight=1.1,
               columnspacing=1.6)


def colour_bar(fig, mappable, ax, label, **kwargs):
    """A slim colour bar with one number at every border between two colours."""
    options = {"aspect": 28, "pad": 0.02, "ticks": mappable.norm.boundaries, "format": "{x:g}", **kwargs}
    bar = fig.colorbar(mappable, ax=ax, label=label, spacing="uniform", **options)
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0, which="both")
    return bar
