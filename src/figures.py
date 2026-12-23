"""
The common look of the figures in the report.

The figures come from many pipeline steps and stand next to each other in the
report. This module holds what they share, so that they read as one set:

- `report_style` sets the font, the line widths and the axes. The figures are
  drawn at the size at which they are printed (`TEXT_WIDTH` is the text width
  of the report), so a label of 8 points is 8 points on the page.
- `report_map` draws one value per node with the same frame, degree labels and
  land grey in every map, and `mark_coast` marks a coast with the same star.
- The colours are those of Okabe and Ito, which readers with a colour vision
  deficiency can tell apart. Amounts use viridis, travel times plasma and
  differences a scale from blue to red.

Only the look is defined here. The values come from the pipeline steps.
"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter, MultipleLocator

from src.era5 import RESULTS
from src.maps import draw_map, node_grid

TEXT_WIDTH = 6.8            # inches, the text width of the report
DPI = 300

INK = "#262626"             # text, axes and single lines
GREY = "#8c8c8c"            # reference lines and points in the background
LAND = "#d9d9d9"            # cells that are not nodes
NO_LINKS = "#959595"        # nodes that a measure does not cover
STAR = "#d7191c"            # the coast of a map

# Okabe and Ito (2008), Color Universal Design
BLUE, ORANGE, GREEN, VERMILION = "#0072b2", "#e69f00", "#009e73", "#d55e00"
PINK, SKY, YELLOW = "#cc79a7", "#56b4e9", "#f0e442"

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
    "mathtext.cal": "sans",
    "font.size": 8,
    "axes.titlesize": 8,
    "axes.titlelocation": "left",
    "axes.titlepad": 4,
    "axes.labelsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "legend.frameon": False,
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "lines.linewidth": 1.2,
    "hatch.linewidth": 0.4,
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


def degree_label(value, positive, negative):
    """A coordinate as text, for example `30°N`. The equator is `0°`."""
    return "0°" if value == 0 else f"{abs(value):g}°{positive if value > 0 else negative}"


def map_frame(ax, lon_step=40, lat_step=30):
    """Frame and degree labels of a map. Longitudes run in degrees east, as in the text of the report."""
    ax.set_aspect("equal")
    ax.xaxis.set_major_locator(MultipleLocator(lon_step))
    ax.yaxis.set_major_locator(MultipleLocator(lat_step))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: degree_label(v, "E", "W")))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: degree_label(v, "N", "S")))
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.spines[:].set_visible(True)
    ax.spines[:].set_color(GREY)
    ax.tick_params(color=GREY)


def report_map(ax, masks, values, title="", window=None, missing=NO_LINKS, lon_step=40, lat_step=30, **kwargs):
    """
    Draw one value per node in the style of the report and return the mesh for a colour bar.

    `window` = (west, east, south, north) shows a part of the ocean. `missing`
    is the colour of the nodes without a value: dark grey for nodes without
    links, or "white" for maps of sources, where most of the ocean is empty.
    """
    mesh = draw_map(ax, masks, values, title, missing=missing, **kwargs)
    ax.set_facecolor(LAND)
    map_frame(ax, lon_step, lat_step)
    if window is not None:
        ax.set_xlim(window[:2])
        ax.set_ylim(window[2:])
    return mesh


def mark_coast(ax, lon, lat, size=9):
    """Mark the coast node of a map with a red star."""
    ax.plot(lon, lat, marker="*", color=STAR, markersize=size, markeredgecolor="white", markeredgewidth=0.6,
            linestyle="none", zorder=5, clip_on=False)


def hatch_nodes(ax, masks, selected):
    """Hatch the nodes where `selected` is true."""
    grid = np.nan_to_num(node_grid(masks, np.where(selected, 1.0, np.nan)))
    ax.contourf(masks.longitude, masks.latitude, grid, levels=[0.5, 1.5], colors="none", hatches=["//////"])
