"""
A stage for the video animations: a slide-sized picture with the low-poly Pacific on it.

The map is the one of the report (`src/lowpoly.py`, `src/figures.py`), so the
video and the report look the same. The sea is drawn once as a picture of
triangle numbers. A frame then only looks up the colour of every triangle,
which takes a few hundredths of a second. Everything that does not move, or
that only fades in and out, is drawn once as a transparent layer.

All places are given in pixels of a 1920 x 1080 picture. The pictures are drawn
with `SHARP` times as many pixels, 3840 x 2160 for a whole slide, so that they
stay sharp in full screen.
"""

import os
import sys
from functools import lru_cache
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import ListedColormap, to_rgb  # noqa: F401
from matplotlib.path import Path as Outline
from PIL import Image
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
WORK = ROOT / "data/processed/video"  # the films and what is counted once for them, ignored by Git

sys.path.insert(0, str(ROOT))
from src import figures as F, lowpoly  # noqa: E402
from src.masks import load_masks  # noqa: E402

F.GREY = "#8fa6bb"

WIDTH, HEIGHT, DPI = 13 + 1 / 3, 7.5, 144  # inches of a slide, and 1920 x 1080 pixels
FPS, SHARP = int(os.environ.get("FPS", 30)), int(os.environ.get("SHARP", 2))
PAPER, INK, SOFT, ACCENT = "#0b1c36", "#ffffff", "#c6d6e6", "#4fb3f0"  # theme of the slides
MAP_LEFT, MAP_TOP, MAP_WIDTH, MAP_BOTTOM = 136, 189, 1144, 1000  # the map in pixels
COLUMN, RIGHT = 1356, 1836  # the column on the right, from edge to edge
MAP_BOX = (MAP_LEFT / DPI, MAP_TOP / DPI, MAP_WIDTH / DPI)  # the same in inches
TIME_WIDTH = 1064  # a map with a timeline below it is a little smaller, with the same top left corner
TIME_BOX = (MAP_LEFT / DPI, MAP_TOP / DPI, TIME_WIDTH / DPI)
TIME_RIGHT, TIME_BOTTOM = MAP_LEFT + TIME_WIDTH, MAP_TOP + TIME_WIDTH * 122 / 172
# More colour and contrast than on paper: from a dark sea through blue and teal to a pale mint, and the olive
# land with a rim of sand from the first draft of the animation.
AMOUNT = F.ramp("video amount", "#10264a", "#163f70", "#1b5a94", "#2279b3", "#309ac6", "#62bdcf", "#a6ddd6", "#effaf0")
SEA, NOT_NODES, NO_LINKS = "#10264a", "#1b2c49", "#55647c"
GREENS = ("#5f7f35", "#6e8f3b", "#7c9c42", "#89aa4a", "#97b354", "#547230")
SAND, FLOW, STORM = "#ecd9a4", "#ff9d3c", "#e8492a"
plt.rcParams.update({"font.family": ["Arial", "Helvetica Neue", "DejaVu Sans"], "text.color": INK})
LIGHT = lowpoly.LIGHT


def is_current(kept, *inputs):
    """True when the file `kept` exists and is newer than every input, so that a scene never shows the numbers of an older run."""
    return kept.exists() and all(p.stat().st_mtime <= kept.stat().st_mtime for p in inputs)


def smooth(x):
    """From 0 to 1 without a jump in speed."""
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


def fade(t, start, end=np.inf, ease=0.5):
    """Opacity of something that appears at `start` and is gone at `end` (seconds)."""
    return (
        float(smooth((t - start) / ease) * smooth((end - t) / ease))
        if np.isfinite(end)
        else float(smooth((t - start) / ease))
    )


def pixels(fig):
    """The figure as an array of RGBA values from 0 to 255."""
    fig.canvas.draw()
    out = np.array(fig.canvas.buffer_rgba())
    plt.close(fig)
    return out


def layer(draw):
    """A transparent slide-sized picture. `draw(fig)` puts things on it. Returns (rows, columns, colours, opacity)."""
    fig = plt.figure(figsize=(WIDTH, HEIGHT), dpi=SHARP * DPI)
    fig.patch.set_alpha(0)
    draw(fig)
    p = pixels(fig)
    rows, cols = np.flatnonzero(p[..., 3].any(1)), np.flatnonzero(p[..., 3].any(0))
    r, c = (slice(v[0], v[-1] + 1) if len(v) else slice(0, 0) for v in (rows, cols))
    part = p[r, c].astype(np.float32) / 255
    return r, c, part[..., :3], part[..., 3:]


def put(frame, item, opacity=1.0):
    """Lay a layer over a frame."""
    if opacity > 0.003:
        r, c, colour, alpha = item
        a = alpha * opacity
        frame[r, c] = frame[r, c] * (1 - a) + colour * a
    return frame


class PacificMap:
    """The low-poly Pacific at a place on the slide, or a part of it (`window` = west, east, south, north)."""

    def __init__(self, box=MAP_BOX, window=None, ticks=True, land_scale=1.0):
        self.masks = load_masks()
        lat, lon = self.masks.latitude.values, self.masks.longitude.values
        self.window = window or (lon[0] - 1, lon[-1] + 1, lat[-1] - 1, lat[0] + 1)
        west, east, south, north = self.window
        left, top, width = box
        height = width * (north - south) / (east - west)
        self.rect = (left / WIDTH, 1 - (top + height) / HEIGHT, width / WIDTH, height / HEIGHT)
        self.box = (left, top, width, height)
        self.corners, self.triangles, self.grain = lowpoly.grid_mesh(self.masks)
        self.points = self.corners.reshape(-1, 2)
        self._triangle_numbers()
        self.land = layer(lambda fig: self._land(fig, land_scale, ticks))

    def axes(self, fig, plain=True):
        """Axes on the map, in degrees."""
        ax = fig.add_axes(self.rect)
        ax.set_xlim(*self.window[:2])
        ax.set_ylim(*self.window[2:])
        ax.patch.set_alpha(0)
        if plain:
            ax.axis("off")
        return ax

    def _triangle_numbers(self):
        """
        For every pixel the number of its triangle (`number`).

        A pixel on the border of two triangles gets a mean colour: for these
        pixels (`border`) the numbers at four points are kept (`four`).
        """
        k = np.arange(1, len(self.triangles) + 1)
        code = np.stack([k & 255, k >> 8 & 255, k >> 16], 1) / 255
        fig = plt.figure(figsize=(WIDTH, HEIGHT), dpi=2 * SHARP * DPI, facecolor="black")
        ax = self.axes(fig)
        ax.add_collection(
            PolyCollection(
                self.points[self.triangles], facecolors=code, edgecolors=code, linewidths=0.2, antialiaseds=False
            )
        )
        p = pixels(fig)[..., :3].astype(np.int32)
        number = p[..., 0] + (p[..., 1] << 8) + (p[..., 2] << 16) - 1
        rows, cols = np.flatnonzero((number >= 0).any(1)), np.flatnonzero((number >= 0).any(0))
        self.at = (slice(rows[0] // 2, rows[-1] // 2 + 1), slice(cols[0] // 2, cols[-1] // 2 + 1))
        part = np.maximum(
            number[self.at[0].start * 2 : self.at[0].stop * 2, self.at[1].start * 2 : self.at[1].stop * 2], 0
        )
        four = np.stack([part[::2, ::2], part[::2, 1::2], part[1::2, ::2], part[1::2, 1::2]], -1)
        self.number = four[..., 0]
        self.border = np.nonzero((four != four[..., :1]).any(-1))
        self.four = four[self.border]

    def _land(self, fig, scale, ticks):
        ax = self.axes(fig, plain=False)
        outlines = lowpoly.land_outlines()
        ax.add_collection(
            PolyCollection(
                [o + scale * np.array([0.6, -0.75]) for o in outlines],
                facecolors=lowpoly.SHADOW,
                linewidths=0,
                alpha=0.55,
                zorder=2,
            )
        )
        ax.add_collection(PolyCollection(outlines, facecolors=GREENS[1], linewidths=0, zorder=2.1))
        triangles, colours = lowpoly.land_mesh(GREENS)
        colours = np.clip(colours.mean(0) + 1.5 * (colours - colours.mean(0)), 0, 1)
        land = PolyCollection(triangles, facecolors=colours, edgecolors=colours, linewidths=0.25, zorder=2.2)
        ax.add_collection(land)
        land.set_clip_path(
            Outline.make_compound_path(*[Outline(np.vstack([o, o[:1]]), closed=True) for o in outlines]), ax.transData
        )
        land.set_clip_box(ax.bbox)
        ax.add_collection(PolyCollection(outlines, facecolors="none", edgecolors=SAND, linewidths=1.1, zorder=2.3))
        west, east, south, north = self.window
        if south < 0 < north:
            ax.axhline(0, color=F.ICE, lw=0.9, alpha=0.7, zorder=1.8)
        for s in ax.spines.values():
            s.set_linewidth(0.9)
            s.set_color(F.GREY)
        ax.set_xticks([v for v in range(120, 291, 40) if west <= v <= east] if ticks and ticks != "latitude" else [])
        ax.set_yticks([v for v in range(-60, 61, 30) if south <= v <= north] if ticks else [])
        ax.xaxis.set_major_formatter(lambda v, _: F.degree_label(v, "E", "W"))
        ax.yaxis.set_major_formatter(lambda v, _: F.degree_label(v, "N", "S"))
        ax.tick_params(labelsize=10.5, colors=F.GREY, labelcolor=SOFT, width=0.8, length=4, pad=3)

    def shade(self, height, phase=0.0, relief=0.66, ripple=0.7):
        """Brightness of every triangle: light on a surface of the given height per cell, with a faint moving ripple."""
        padded = np.pad(np.asarray(height, float), 1, mode="edge")
        around = (padded[:-1, :-1] + padded[:-1, 1:] + padded[1:, :-1] + padded[1:, 1:]) / 4
        x, y = self.points.T
        wave = 0.10 * np.sin(x / 8 + 0.5 * phase) * np.cos(y / 6.5 - 0.3 * phase) + 0.05 * np.sin(
            x / 3.1 - y / 4.3 + phase
        )
        surface = np.column_stack([self.points, relief * around.ravel() + 10 * ripple * wave])[self.triangles]
        normal = np.cross(surface[:, 1] - surface[:, 0], surface[:, 2] - surface[:, 0])
        normal *= np.sign(normal[:, 2:]) / np.linalg.norm(normal, axis=1, keepdims=True)
        return 0.80 + 0.32 * np.clip(normal @ LIGHT, 0, 1) + 0.045 * self.grain, around.ravel()

    def sea(self, frame, colours):
        """Paint the triangles with their colours (one RGB row per triangle)."""
        colours = np.clip(colours, 0, 1).astype(np.float32)
        part = colours[self.number]
        part[self.border] = colours[self.four].mean(axis=1)
        frame[self.at] = part
        return frame

    def place(self, lon, lat):
        """Position of a point of the map on the slide in pixels, from the top left."""
        west, east, south, north = self.window
        left, top, width, height = self.box
        return (left + width * (lon - west) / (east - west)) * DPI, (
            top + height * (north - lat) / (north - south)
        ) * DPI


def slide_axes(fig):
    """Axes over the whole slide, in pixels from the top left."""
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_xlim(0, WIDTH * DPI)
    ax.set_ylim(HEIGHT * DPI, 0)
    ax.axis("off")
    return ax


def draw_arrow(fig, x, y, colour, width=5, head=23, rim=3):
    """An arrow with a dark rim along the points x, y (pixels). The last point is the tip."""
    ax = slide_axes(fig)
    x, y = np.asarray(x, float), np.asarray(y, float)
    left = np.hypot(np.diff(x), np.diff(y))[::-1].cumsum()[::-1]  # length from every point to the tip
    head = min(head, 0.8 * left[0])
    keep = np.append(left > 0.7 * head, False)
    foot = np.array([np.interp(head, np.append(left, 0)[::-1], v[::-1]) for v in (x, y)])
    along = np.array([x[-1], y[-1]]) - foot
    along /= np.hypot(*along)
    side = np.array([-along[1], along[0]]) * head * 0.46
    corners = np.array([[x[-1], y[-1]], foot + side, foot - side])
    points = 72 / DPI
    for z, (shade, edge) in enumerate(((lowpoly.SHADOW, rim), (colour, 0)), 1):
        line = np.column_stack([np.append(x[keep], foot[0]), np.append(y[keep], foot[1])])
        start = line[0] - line[1]
        line[0] += start / max(np.hypot(*start), 1e-6) * edge / 2  # the rim also closes the end of the shaft
        ax.plot(
            *line.T, color=shade, lw=(width + edge) * points, solid_capstyle="butt", solid_joinstyle="round", zorder=z
        )
        ax.add_patch(
            plt.Polygon(
                corners,
                closed=True,
                facecolor=shade,
                edgecolor=shade,
                linewidth=edge * points,
                joinstyle="round",
                zorder=z,
            )
        )


def threads(item, x, y):
    """
    A layer that can grow along the line x, y (pixels), such as an arrow that is drawn from its foot to its tip.

    Keeps the visible pixels only, each with its place along the line, from 0 to the length of the line.
    """
    rows, cols, colour, alpha = item
    r, c = np.nonzero(alpha[..., 0] > 0)
    x, y = (SHARP * np.asarray(v, float) for v in (x, y))
    length = np.append(0, np.hypot(np.diff(x), np.diff(y)).cumsum())
    s = np.linspace(0, length[-1], max(int(length[-1] / 2), 2))
    _, near = cKDTree(np.column_stack([np.interp(s, length, x), np.interp(s, length, y)])).query(
        np.column_stack([c + cols.start + 0.5, r + rows.start + 0.5])
    )
    return r + rows.start, c + cols.start, colour[r, c], alpha[r, c], s[near][:, None], length[-1]


def grow(frame, thread, share, soft=16):
    """Draw a layer of `threads` up to `share` of its length."""
    if share <= 0:
        return frame
    r, c, colour, alpha, place, length = thread
    a = alpha * np.clip((min(share, 1) * (length + 2 * soft) - place) / soft, 0, 1).astype(np.float32)
    frame[r, c] = frame[r, c] * (1 - a) + colour * a
    return frame


def capsule(frame, x0, x1, y, radius, colour, edge=None, width=0.0):
    """Paint a bar with round ends from x0 to x1 (pixels), with an edge if `width` is larger than 0."""
    k = SHARP
    for size, shade in ((radius + width, edge), (radius, colour)) if width else ((radius, colour),):
        rows, cols = (
            np.arange(int(k * a), int(np.ceil(k * b)) + 1)
            for a, b in ((y - size - 1, y + size + 1), (x0 - size + radius - 1, x1 + size - radius + 1))
        )
        dx = np.maximum(np.maximum(k * (x0 + radius) - cols - 0.5, cols + 0.5 - k * (x1 - radius)), 0)
        a = np.clip(k * size - np.hypot(dx[None], rows[:, None] + 0.5 - k * y) + 0.5, 0, 1).astype(np.float32)[
            ..., None
        ]
        part = np.s_[rows[0] : rows[-1] + 1, cols[0] : cols[-1] + 1]
        frame[part] = frame[part] * (1 - a) + np.array(to_rgb(shade), np.float32) * a
    return frame


class Timeline:
    """
    A bar below the map, as long as the map, that fills up while the video runs. The date moves along on it.

    `marks` are pairs of a place from 0 to 1 and a number below the bar. `events`
    are pairs of a place and a name above the bar. The dot of an event lights up
    when the time reaches it. The time runs from 0 to 1 between the two ends of
    the bar, half a date away from each, so that the date never leaves the bar.
    `widest` is the longest text on the bar: the date keeps this width all the time.
    """

    Y, THICK, PILL = 1000, 5, 18

    def __init__(self, marks, events, widest, left=MAP_LEFT, right=TIME_RIGHT):
        self.left, self.right, self.events, self.words = left, right, events, {}
        cols = self._word(widest)[1]
        self.half = (cols.stop - cols.start) / 2 / SHARP + 17
        self.base = layer(lambda fig: self._base(fig, marks))
        self.names = [[layer(lambda fig, e=e, on=on: self._event(fig, *e, on)) for on in (False, True)] for e in events]

    def x(self, place):
        return self.left + self.half + (self.right - self.left - 2 * self.half) * place

    def _base(self, fig, marks):
        ax = slide_axes(fig)
        for place, words in marks:
            ax.text(self.x(place), self.Y + 37, words, ha="center", va="center", fontsize=13, color=SOFT)

    def _event(self, fig, place, name, on):
        slide_axes(fig).text(
            self.x(place),
            self.Y - 37,
            name,
            ha="center",
            va="center",
            fontsize=14,
            color=INK if on else "#7d8c9b",
            fontweight="bold",
        )

    def _word(self, words):
        """The date as a layer, drawn once in the middle of the bar."""
        if words not in self.words:
            self.words[words] = layer(
                lambda fig: slide_axes(fig).text(
                    960,
                    self.Y + 0.5,
                    words,
                    ha="center",
                    va="center_baseline",
                    fontsize=13,
                    color="white",
                    fontweight="bold",
                )
            )
        return self.words[words]

    def draw(self, frame, place, words, lit):
        """`place` is the time from 0 to 1, `words` the date, and `lit` how far each event is lit, from 0 to 1."""
        place = float(np.clip(place, 0, 1))
        put(frame, self.base)
        x = round(SHARP * self.x(place)) / SHARP
        capsule(frame, self.left, self.right, self.Y, self.THICK, "#cfdae4")
        capsule(frame, self.left, x, self.Y, self.THICK, ACCENT)
        for (where, _), (off, on), light in zip(self.events, self.names, lit):
            put(frame, off, 1 - light)
            put(frame, on, light)
            capsule(
                frame,
                self.x(where) - 8,
                self.x(where) + 8,
                self.Y,
                8,
                ACCENT if light > 0.5 else "white",
                ACCENT if light > 0.5 else "#8d9cab",
                2.5,
            )
        r, c, colour, alpha = self._word(words)
        capsule(frame, x - self.half, x + self.half, self.Y, self.PILL, ACCENT, "white", 3)
        move = round(SHARP * (x - 960))
        return put(frame, (r, slice(c.start + move, c.stop + move), colour, alpha))


def blank():
    """An empty slide."""
    return np.broadcast_to(
        np.array(to_rgb(PAPER), np.float32), (SHARP * round(HEIGHT * DPI), SHARP * round(WIDTH * DPI), 3)
    ).copy()


@lru_cache(maxsize=512)
def text(words, x, y, size, colour=INK, bold=False, align="left"):
    """A line of text as a layer, with x and y in inches from the top left. For text that changes during the video."""
    return layer(
        lambda fig: fig.text(
            x / WIDTH,
            1 - y / HEIGHT,
            words,
            fontsize=size,
            color=colour,
            va="top",
            ha=align,
            fontweight="bold" if bold else "normal",
            linespacing=1.35,
        )
    )


@lru_cache(maxsize=64)
def layer_cache(words, x, y, size=20, ha="left"):
    """White words with a dark rim, for a map. The place is the top left corner in pixels, or the top middle."""
    return layer(
        lambda fig: slide_axes(fig).text(
            x, y, words, va="top", ha=ha, fontsize=size, fontweight="bold", color="white", path_effects=F.halo(3.8)
        )
    )


def save(frame, path):
    Image.fromarray((np.clip(frame, 0, 1) * 255 + 0.5).astype(np.uint8)).save(path)
