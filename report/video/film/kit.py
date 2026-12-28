"""
Small tools for the explaining animations: charts, bars, dots and arrows that appear and grow.

All places are pixels of a 1920 x 1080 picture, as in `stage.py`. A picture that
stays the same is drawn once as a layer. What grows is a layer that is opened
from one side (`wipe`) or a rectangle that is painted into the frame (`bar`).
"""

import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import to_rgb

import stage as T
from stage import F

LEFT, TOP, RIGHT, BOTTOM = T.MAP_LEFT, T.MAP_TOP, T.MAP_LEFT + T.MAP_WIDTH, T.MAP_BOTTOM  # the place of the pictures
OURS, CHANCE, WRONG, TRACK = T.ACCENT, "#a9bacb", "#ff5a45", "#1d3a60"  # our network, random networks, wrong, empty bar
CELL_A, CELL_B = "#ee7d1a", "#1f86c4"  # the two cells of the method
BROAD = (0, 164, 1920, 1008)  # a film that also covers the column with the text
TOWARDS, AWAY = T.FLOW, "#9fd6ff"  # edges towards the equator, and the others


DOWN = 412.2  # from one row of small maps to the next


def axes(fig, left, top, width, height):
    """Axes at a place given in pixels."""
    return fig.add_axes((left / 1920, 1 - (top + height) / 1080, width / 1920, height / 1080))


def tidy(ax, size=12.5):
    """Plain axes: two thin lines and readable numbers."""
    ax.patch.set_alpha(0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(F.GREY)
    ax.tick_params(labelsize=size, colors=F.GREY, labelcolor=T.SOFT, width=0.9, length=5)
    ax.xaxis.label.set(color=T.SOFT, size=size + 0.5)
    ax.yaxis.label.set(color=T.SOFT, size=size + 0.5)


def words(text, x, y, size, colour=T.INK, bold=False, align="left"):
    """A line of text as a layer. The place is its top left corner, or top middle or right with `align`."""
    return T.text(text, x / T.DPI, y / T.DPI, size, colour, bold, align)


def wipe(frame, item, share, opacity=1.0, way="right"):
    """Lay a layer over a frame, opened from the left (`right`) or from the bottom (`up`) up to `share` of its size."""
    if share <= 0 or opacity <= 0.003:
        return frame
    r, c, colour, alpha = item
    if share >= 1:
        return T.put(frame, item, opacity)
    n = alpha.shape[1 if way == "right" else 0]
    open_ = np.clip(share * n - np.arange(n), 0, 1).astype(np.float32)
    mask = open_[None, :, None] if way == "right" else open_[::-1][:, None, None]
    return T.put(frame, (r, c, colour, alpha * mask), opacity)


def bar(frame, x0, y0, x1, y1, colour, opacity=1.0):
    """Paint a rectangle. Its borders may lie between two pixels."""
    if x1 <= x0 or y1 <= y0 or opacity <= 0.003:
        return frame
    a, b, c, d = (T.SHARP * v for v in (x0, x1, y0, y1))
    cols, rows = np.arange(int(a), int(np.ceil(b))), np.arange(int(c), int(np.ceil(d)))
    cover = (
        np.clip(np.minimum(cols + 1, b) - np.maximum(cols, a), 0, 1)[None]
        * np.clip(np.minimum(rows + 1, d) - np.maximum(rows, c), 0, 1)[:, None]
    )
    part = np.s_[rows[0] : rows[-1] + 1, cols[0] : cols[-1] + 1]
    a = (cover * opacity).astype(np.float32)[..., None]
    frame[part] = frame[part] * (1 - a) + np.array(to_rgb(colour), np.float32) * a
    return frame


def dot(frame, x, y, radius, colour, opacity=1.0, edge="white", width=0.0):
    """Paint a round dot, with an edge if `width` is larger than 0."""
    if opacity <= 0.003:
        return frame
    k, r = T.SHARP, radius + width
    x0, x1, y0, y1 = (int(np.floor(k * v)) for v in (x - r - 1, x + r + 2, y - r - 1, y + r + 2))
    x0, y0 = max(x0, 0), max(y0, 0)
    yy, xx = np.mgrid[y0 : min(y1, frame.shape[0]), x0 : min(x1, frame.shape[1])] + 0.5
    if not xx.size:
        return frame
    away = np.hypot(xx - k * x, yy - k * y)
    for size, shade in ((r, edge), (radius, colour)) if width else ((radius, colour),):
        a = (np.clip(k * size - away + 0.5, 0, 1) * opacity).astype(np.float32)[..., None]
        part = np.s_[y0 : y0 + a.shape[0], x0 : x0 + a.shape[1]]
        frame[part] = frame[part] * (1 - a) + np.array(to_rgb(shade), np.float32) * a
    return frame


def hexagon(fig, x, y, colour, size=15, edge="white", width=2.2):
    """The mark of a cell or a coast, at a place in pixels."""
    T.slide_axes(fig).plot(x, y, "h", ms=size, mfc=colour, mec=edge, mew=width)


def low_poly_area(ax, x, y, scale, levels, rows=9, seed=3):
    """
    Fill the area under a curve with triangles, coloured by their height, like the sea on the maps.

    The mesh has one column per point of the curve and a row of corners at each
    share of its height. The inner corners are moved a little.
    """
    rng = np.random.default_rng(seed)
    share = np.linspace(0, 1, rows + 1)
    xx = np.repeat(np.asarray(x, float)[None], rows + 1, 0)
    yy = share[:, None] * np.asarray(y, float)[None]
    step, high = np.diff(x).mean(), np.asarray(y)[None] / rows
    xx[1:-1, 1:-1] += rng.uniform(-0.3, 0.3, xx[1:-1, 1:-1].shape) * step
    yy[1:-1] += rng.uniform(-0.3, 0.3, yy[1:-1].shape) * high
    p = np.stack([xx, yy], -1)
    a, b, c, d = p[:-1, :-1], p[:-1, 1:], p[1:, :-1], p[1:, 1:]
    turn = rng.random(a.shape[:2]) < 0.5
    one = np.where(turn[..., None, None], np.stack([a, b, d], 2), np.stack([a, b, c], 2))
    two = np.where(turn[..., None, None], np.stack([a, d, c], 2), np.stack([b, d, c], 2))
    triangles = np.concatenate([one.reshape(-1, 3, 2), two.reshape(-1, 3, 2)])
    place = np.interp(triangles[..., 1].mean(1), levels, np.linspace(0, 1, len(levels)))
    colours = np.clip(scale(place)[:, :3] * rng.uniform(0.9, 1.1, len(place))[:, None], 0, 1)
    ax.add_collection(PolyCollection(triangles, facecolors=colours, edgecolors=colours, linewidths=0.4, zorder=2))


def calm(m):
    """Colours of the sea without data: dark blue with the faint grain of the maps."""
    return np.array(to_rgb(T.SEA)) * 1.12 * (1 + 0.05 * m.grain[:, None])
