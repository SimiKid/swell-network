"""
The camera of the film: a map that fills the whole picture, and moves from one scene to the next.

A scene has a ground (the map, from edge to edge) and things on top of it (text,
charts, arrows). It consists of steps, and every step is a film of its own that
starts with the arrow key. The first step begins on the last picture of the scene
before: the old text fades, the camera moves to the new part of the map, and the
new scene begins. The other steps begin where the step before has stopped. Played
one after the other, the films look like one take.

At the end of a step only the sea keeps moving, longer than the text to speak
(`script.py`) takes. Nothing leaves the picture before the next press of the key.
"""

import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from functools import lru_cache

import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch
from PIL import Image
from scipy.ndimage import gaussian_filter

import kit as K
import script
import stage as T
from src import lowpoly

W, H, S = 1920, 1080, T.SHARP
OUT = T.WORK / ("steps" if S == 2 else "draft")  # the films in 4K, or quick drafts
OUT.mkdir(parents=True, exist_ok=True)
TALL = 122  # degrees of latitude in the whole picture
FULL = (112.0, 112.0 + TALL * W / H, -61.0, 61.0)  # the Pacific in the light, the Atlantic side in the dark
SOUTH = (FULL[0], FULL[1], -74.0, 48.0)  # the same, further south, with room for a timeline below the data
WIDE = (99.0, 99.0 + 136 * W / H, -75.0, 61.0)  # all of the Pacific, with room for a timeline
DARK = np.array(to_rgb("#071225"), np.float32)  # where the light ends
CALM = np.array(to_rgb(T.SEA)) * 1.12
MOVE = 2.2  # seconds of a camera move
T.MAP_BOX = (0, 0, T.WIDTH * 172 / (FULL[1] - FULL[0]))  # `content.Nodes` takes the size of a cell from it


# ---------------------------------------------------------------- fast pictures

ROWS = 90  # the pictures are painted in strips of this many rows, which fit into the cache
WORKERS = ThreadPoolExecutor(3)


def strips(n, work):
    """Call `work` with every strip of the rows 0 to n."""
    if n <= 2 * ROWS:
        return work(slice(0, n))
    list(WORKERS.map(work, [slice(k, min(k + ROWS, n)) for k in range(0, n, ROWS)]))


def put(frame, item, opacity=1.0):
    """As in stage.py: lay a layer over a frame."""
    if opacity > 0.003:
        r, c, colour, alpha = item
        part = frame[r, c]

        def work(k):
            a = (alpha[k] if np.ndim(alpha) == 3 and alpha.shape[0] == part.shape[0] else alpha) * np.float32(opacity)
            ink = (colour[k] if np.ndim(colour) == 3 and colour.shape[0] == part.shape[0] else colour) * a
            part[k] *= 1 - a
            part[k] += ink

        strips(part.shape[0], work)
    return frame


T.put = put


def ramp(v, start, end):
    """From 0 at `start` to 1 at `end`, soft at both ends."""
    return T.smooth((np.asarray(v, float) - start) / (end - start))


@lru_cache(maxsize=8)
def light(kind):
    """How bright every pixel is, from 0 to 1. The light lies on the Pacific, the place of the speaker is in the dark."""
    y, x = np.mgrid[0 : S * H, 0 : S * W].astype(np.float32) / S
    v = 1 - 0.42 * ramp(np.hypot((x - 860) / 1120, (y - 540) / 660), 0.72, 1.35)
    if kind in ("full", "time"):
        v *= 1 - ramp(x, 1560, 1700)
        v *= 0.45 + 0.55 * ramp(x, 0, 90)
    if kind == "time":  # room for the timeline
        v *= 1 - ramp(y, 915, 966)
    return v.astype(np.float32)[..., None]


Original = T.PacificMap


class Pane(Original):
    """A small map with round corners on the dark ground, given by its left and top corner and its width in pixels."""

    RADIUS = 16

    def __init__(self, left, top, width, window=None, land_scale=0.7):
        super().__init__((left / T.DPI, top / T.DPI, width / T.DPI), window, False, land_scale)
        self.left, self.top, self.width, self.tall = left, top, width, self.box[3] * T.DPI
        self.mask = self._inside(*self.at)
        r, c, colour, alpha = self.land
        self.land = r, c, colour, alpha * self._inside(r, c)

    def _inside(self, rows, cols):
        """How much of every pixel lies inside the round corners."""
        y, x = np.arange(rows.start, rows.stop) + 0.5, np.arange(cols.start, cols.stop) + 0.5
        k = self.RADIUS * S
        dx = np.maximum(np.maximum(S * self.left + k - x, x - S * (self.left + self.width) + k), 0)
        dy = np.maximum(np.maximum(S * self.top + k - y, y - S * (self.top + self.tall) + k), 0)
        return np.clip(k - np.hypot(dx[None], dy[:, None]) + 0.5, 0, 1).astype(np.float32)[..., None]

    def _land(self, fig, scale, ticks):
        super()._land(fig, scale, False)
        fig.axes[-1].axis("off")

    def sea(self, frame, colours, opacity=1.0):
        colours = np.clip(colours, 0, 1).astype(np.float32)
        part = colours[self.number]
        part[self.border] = colours[self.four].mean(axis=1)
        a = self.mask * np.float32(opacity)
        frame[self.at] = frame[self.at] * (1 - a) + part * a
        return frame


class SeaOnly(Exception):
    """Carries the picture of the sea before anything is laid over it."""


class World(T.PacificMap):
    """The low-poly Pacific from edge to edge of the picture. `window` = west, east, south, north; 16 to 9 like the picture."""

    def __init__(self, box=None, window=None, ticks=False, land_scale=1.0, kind=None):
        self.kind = kind or World.KIND
        key = self.kind, window or World.WINDOW, land_scale
        if key in World.MADE:  # the same map again: share its pictures
            self.__dict__.update(World.MADE[key].__dict__)
            return
        World.MADE[key] = self
        super().__init__((0.0, 0.0, T.WIDTH), window or World.WINDOW, False, land_scale)
        rows, cols, colour, alpha = self.land
        a, c = np.zeros((S * H, S * W, 1), np.float32), np.zeros((S * H, S * W, 3), np.float32)
        a[rows, cols], c[rows, cols] = alpha, colour * alpha
        v = light(self.kind)
        a, c = 1 - (1 - a) * v, c * v + DARK * (1 - v)
        self.land = np.s_[0 : S * H], np.s_[0 : S * W], c / np.maximum(a, 1e-4), a  # land and darkness in one layer

    KIND, WINDOW, MADE = "full", FULL, {}  # what a map gets that asks for nothing

    def _triangle_numbers(self):
        """The grid of the data, with a strip of sea on both sides that has no data and runs out into the dark."""
        n_lat, n_lon = self.masks.node.shape
        west, east, north = self.corners[0, 0, 0], self.corners[0, -1, 0], self.corners[0, 0, 1]
        points, triangles, cells, near = [self.points], [self.triangles], [], []
        for n, start, edge, column in ((11, west - 22, -1, 0), (20, east, 0, n_lon - 1)):
            corners, faces, _ = lowpoly.sea_mesh(n_lat, n, float(start), float(north), 2.0)
            corners = corners.copy()
            corners[:, edge] = self.corners[:, 0 if column == 0 else -1]
            triangles.append(faces + sum(map(len, points)))
            points.append(corners.reshape(-1, 2))
            row, depth = np.divmod(np.arange(n_lat * n).repeat(2), n)
            depth = n - depth if column == 0 else depth + 1
            sea = self.masks.category.values[row, column] != 1
            cells.append(row * n_lon + column)
            near.append(np.clip(1 - depth / (4.5 if column == 0 else 7), 0, 1) * sea)
        self.edge_cell, self.near = np.concatenate(cells), np.concatenate(near)[:, None]
        self.edge_grain = np.random.default_rng(5).uniform(-1, 1, len(self.edge_cell))[:, None]
        own = self.points, self.triangles
        self.points, self.triangles = np.concatenate(points), np.concatenate(triangles)
        super()._triangle_numbers()
        self.points, self.triangles = own

    def _land(self, fig, scale, ticks):
        super()._land(fig, scale, False)
        fig.axes[-1].axis("off")

    def sea(self, frame, colours):
        edge = np.asarray(colours).reshape(-1, 2, 3).mean(1)[self.edge_cell]
        edge = self.near * edge + (1 - self.near) * CALM * (1 + 0.05 * self.edge_grain)
        colours = np.clip(np.concatenate([colours, edge]), 0, 1).astype(np.float32)
        if World.PLAIN is not None and World.PLAIN != "sea":
            frame[self.at] = World.PLAIN
            return frame
        part = frame[self.at]

        def work(k):
            part[k] = colours.take(self.number[k], axis=0)

        strips(part.shape[0], work)
        part[self.border] = colours[self.four].mean(axis=1)
        if World.PLAIN == "sea":
            raise SeaOnly(frame)
        return frame

    def shade(self, height, phase=0.0, relief=0.66, ripple=0.7):
        """As on the slides, with three long waves that run slowly to the north-east over the sea, so that the picture never stands still."""
        light_, around = super().shade(height, phase, relief, ripple)
        if not hasattr(self, "centre"):
            self.centre = self.points[self.triangles].mean(1).T
        x, y = self.centre
        t = phase / 1.6  # seconds
        wave = sum(
            a * np.sin(2 * np.pi * ((np.sin(v) * x + np.cos(v) * y) / long - t / s))
            for a, v, long, s in ((0.55, 0.50, 17.0, 6.4), (0.40, 0.72, 13.5, 5.6), (0.18, 0.05, 23.0, 7.6))
        )  # share, direction, degrees, seconds
        return light_ * (1 + World.SWELL * ripple * wave), around

    SWELL = 0.17  # how much brighter and darker the long waves make the sea
    PLAIN = None  # a number: paint the whole sea in this grey; "sea": stop when the sea is painted


T.PacificMap = World  # the drawings of the slides now draw on the whole picture


@contextmanager
def layout(panes=True, window=None, kind=None, column=None, left=64, right=1576, top=150, down=464, size=1.0):
    """Another place for the drawings of the slides, while they are prepared: small maps with round corners, or another part of the map."""
    old = K.LEFT, K.RIGHT, K.TOP, K.DOWN, T.COLUMN, World.KIND, World.WINDOW
    K.LEFT, K.RIGHT, K.TOP, K.DOWN, T.COLUMN = left, right, top, down, column or T.COLUMN
    World.KIND, World.WINDOW = kind or World.KIND, window or World.WINDOW
    if panes:
        T.PacificMap = lambda box, window=None, ticks=False, land_scale=0.7: Pane(
            *(T.DPI * v for v in box), window, land_scale
        )
    hexagon, arrow = K.hexagon, T.draw_arrow  # `size`: marks and arrows that many times larger
    K.hexagon = lambda fig, x, y, colour, width=15, edge="white", rim=2.2: hexagon(
        fig, x, y, colour, size * width, edge, size * rim
    )
    T.draw_arrow = lambda fig, x, y, colour, width=5, head=23, rim=3: arrow(
        fig, x, y, colour, size * width, size * head, size * rim
    )
    try:
        yield
    finally:
        T.PacificMap, K.hexagon, T.draw_arrow = World, hexagon, arrow
        K.LEFT, K.RIGHT, K.TOP, K.DOWN, T.COLUMN, World.KIND, World.WINDOW = old


def calm(m, phase, colour=CALM, ripple=1.0):
    """The sea without data, with its ripple."""
    return np.array(colour) * m.shade(np.zeros(m.masks.node.shape), phase=phase, ripple=ripple)[0][:, None]


# ---------------------------------------------------------------- text


def glow(item, radius=18, strength=0.93):
    """Put a soft dark cloud behind a layer, so that white words can be read on every part of the map."""
    rows, cols, colour, alpha = item
    pad = round(3 * radius * S)
    r0, r1, c0, c1 = (
        max(rows.start - pad, 0),
        min(rows.stop + pad, S * H),
        max(cols.start - pad, 0),
        min(cols.stop + pad, S * W),
    )
    a, c = np.zeros((r1 - r0, c1 - c0, 1), np.float32), np.zeros((r1 - r0, c1 - c0, 3), np.float32)
    part = np.s_[rows.start - r0 : rows.stop - r0, cols.start - c0 : cols.stop - c0]
    a[part], c[part] = alpha, colour
    cloud = np.clip(3.0 * gaussian_filter(a[..., 0], radius * S), 0, 1)[..., None] * strength
    both = a + cloud * (1 - a)
    return np.s_[r0:r1], np.s_[c0:c1], (c * a + DARK * cloud * (1 - a)) / np.maximum(both, 1e-4), both


@lru_cache(maxsize=256)
def words(lines, x, y, align="left", cloud=True):
    """Lines of text as one layer. `lines` = (text, size, colour, bold) each; x, y = left, middle or right of the first base line."""

    def draw(fig):
        ax, at = T.slide_axes(fig), y
        for k, (text, size, colour, bold) in enumerate(lines):
            at += 0 if k == 0 else size * (2.1 if size > 30 else 2.45) + (6 if lines[k - 1][1] > 1.4 * size else 0)
            ax.text(
                x,
                at,
                text,
                ha=align,
                va="baseline",
                fontsize=size,
                color=colour,
                fontweight="bold" if bold else "normal",
            )

    item = T.layer(draw)
    return glow(item) if cloud else item


def rise(frame, item, s, gone=0.0, way=16):
    """Lay a layer over a frame. It comes up a little while it appears. `s` = seconds since its start."""
    share = T.smooth(s / 0.7)
    if share <= 0 or gone >= 1:
        return frame
    r, c, colour, alpha = item
    down = round(S * way * (1 - share))
    r = slice(r.start + down, r.stop + down)
    if r.stop > S * H:
        cut = r.stop - S * H
        r, colour, alpha = slice(r.start, S * H), colour[:-cut], alpha[:-cut]
    return T.put(frame, (r, c, colour, alpha), float(share * (1 - gone)))


def number(big, small, x, y, align="left", size=40, colour="#ffffff", below=17):
    """A number on the map with one or two short lines below it."""
    return words(((big, size, colour, True), *((v, below, "#eef5fb", False) for v in small.split("\n"))), x, y, align)


def card(line, x=96, y=520):
    """The sentence that opens a scene, in large letters."""
    lines = line.split("\n")
    return words(tuple((v, 46, "#ffffff", True) for v in lines), x, y - 47 * (len(lines) - 1))


def show_card(frame, item, t):
    """The sentence comes during the camera move, stays while the first step waits, and leaves after the next press of the key."""
    return rise(frame, item, t + 1.3, gone=float(T.smooth((t - 0.05) / 0.5)))


COLUMN = 1626  # left edge of the dark column on the right


@lru_cache(maxsize=32)
def tag(text):
    """The term of the course for what the picture shows, in the top left corner."""

    def draw(fig):
        ax = T.slide_axes(fig)
        item = ax.text(
            84, 60, text, ha="left", va="center_baseline", fontsize=15, fontweight="bold", color="#ffffff", zorder=3
        )
        fig.canvas.draw()
        box = item.get_window_extent().transformed(ax.transData.inverted())
        ax.add_patch(
            FancyBboxPatch(
                (84 - 4, 60 - 6),
                box.x1 - box.x0 + 8,
                12,
                boxstyle="round,pad=16,rounding_size=22",
                facecolor="#0b2a52",
                edgecolor="#7fc4ee",
                lw=1.4,
                alpha=0.92,
                zorder=2,
            )
        )

    return T.layer(draw)


@lru_cache(maxsize=8)
def answer(k, y=430):
    """One of the four answers, with its number, in the column above the speaker."""

    def draw(fig):
        ax = T.slide_axes(fig)
        ax.plot(COLUMN + 24, y, "o", ms=23, mfc=T.FLOW, mec="none")
        ax.text(
            COLUMN + 24,
            y + 0.5,
            str(k + 1),
            ha="center",
            va="center_baseline",
            fontsize=17,
            fontweight="bold",
            color="#0b1c36",
        )
        first, second = ANSWERS[k]
        ax.text(COLUMN + 60, y, "answer", ha="left", va="center_baseline", fontsize=14, color=T.SOFT)
        at = y + 58
        for lines, size, bold, colour in ((first, 16, True, "#ffffff"), (second, 15.5, False, "#eef5fb")):
            for v in lines.split("\n"):
                ax.text(
                    COLUMN,
                    at,
                    v,
                    ha="left",
                    va="center_baseline",
                    fontsize=size,
                    fontweight="bold" if bold else "normal",
                    color=colour,
                )
                at += 2.25 * size

    return T.layer(draw)


ANSWERS = (
    ("From the\nstorm belts", "to the equator\nand to the east"),
    ("The largest swell", "comes from\none side"),
    ("The longest swell", "shows the\nfar sources"),
    ("The far supply", "follows the season"),
)


def legend(title, scale, levels, labels, steps=None):
    """A small colour scale in the dark corner at the top right."""
    x, y, width, high = 1626, 84, 270, 15

    def draw(fig):
        ax = T.slide_axes(fig)
        name, _, unit = title.partition("\n")
        ax.text(x, y - (37 if unit else 14), name, va="baseline", fontsize=14, fontweight="bold", color="white")
        ax.text(x, y - 12, unit, va="baseline", fontsize=12, color=T.SOFT)
        v = np.linspace(0, 1, 400) if steps is None else np.repeat(np.linspace(0, 1, steps), 60)
        ax.imshow(scale(v)[None], aspect="auto", extent=(x, x + width, y + high, y), interpolation="nearest", zorder=3)
        ax.set_xlim(0, W)
        ax.set_ylim(H, 0)
        for place, level in zip(np.linspace(0, 1, len(levels)), levels):
            if any(abs(level - v) < 1e-9 for v in labels):
                ax.text(
                    x + width * place,
                    y + high + 8,
                    f"{level:g}",
                    va="top",
                    ha="left" if place == 0 else "right" if place == 1 else "center",
                    fontsize=12,
                    color=T.SOFT,
                )

    return T.layer(draw)


def edge_key(rows, y=178):
    """What the colours of the edges mean, below the colour scale."""

    def draw(fig):
        ax = T.slide_axes(fig)
        for k, (colour, text) in enumerate(rows):
            at = y + 34 * k
            s = np.linspace(0, 1, 40)
            for a, b in zip(s[:-1], s[1:]):
                ax.plot(
                    [1626 + 38 * a, 1626 + 38 * b],
                    [at, at],
                    color=colour,
                    alpha=float(b**1.3),
                    lw=3,
                    solid_capstyle="butt",
                )
            ax.text(1626 + 50, at, text, va="center_baseline", fontsize=12, color=T.SOFT)

    return T.layer(draw)


class Timeline(T.Timeline):
    """The timeline of the slides, in white on the dark lower edge of the map."""

    Y = 1012

    def __init__(self, marks, events, widest, left=64, right=1540):
        super().__init__(marks, events, widest, left, right)

    def _event(self, fig, place, name, on):
        T.slide_axes(fig).text(
            self.x(place),
            self.Y - 36,
            name,
            ha="center",
            va="center",
            fontsize=15,
            color="#ffffff" if on else "#8ba3bb",
            fontweight="bold",
        )

    def _word(self, text):
        if text not in self.words:
            self.words[text] = T.layer(
                lambda fig: T.slide_axes(fig).text(
                    960,
                    self.Y + 0.5,
                    text,
                    ha="center",
                    va="center_baseline",
                    fontsize=14,
                    color="#0b1c36",
                    fontweight="bold",
                )
            )
        return self.words[text]

    def draw(self, frame, place, text, lit):
        place = float(np.clip(place, 0, 1))
        T.put(frame, self.base)
        x = round(S * self.x(place)) / S
        T.capsule(frame, self.left, self.right, self.Y, 4, "#3a5676")
        T.capsule(frame, self.left, x, self.Y, 4, "#ffffff")
        for (where, _), (off, on), bright in zip(self.events, self.names, lit):
            T.put(frame, off, 1 - bright)
            T.put(frame, on, bright)
            T.capsule(
                frame,
                self.x(where) - 8,
                self.x(where) + 8,
                self.Y,
                8,
                T.FLOW if bright > 0.5 else "#0b1c36",
                "#ffffff" if bright > 0.5 else "#8ba3bb",
                2.5,
            )
        r, c, colour, alpha = self._word(text)
        T.capsule(frame, x - self.half, x + self.half, self.Y, self.PILL, "#ffffff")
        move = round(S * (x - 960))
        return T.put(frame, (r, slice(c.start + move, c.stop + move), colour, alpha))


T.Timeline = Timeline


# ---------------------------------------------------------------- the camera


def picture(frame):
    return (np.clip(frame, 0, 1) * 255 + 0.5).astype(np.uint8)


def soft(n, before, after):
    """From 0 at the ends of a strip of n pixels to 1 inside. An end on the border of the frame stays at 1."""
    at = np.arange(n) + 0.5
    edge = np.ones(n)
    for gap, away in ((before, at), (after, at[::-1])):
        if gap > 0:
            edge = np.minimum(edge, T.smooth(away / min(3.0 * gap, 160.0)))
    return edge.astype(np.float32)


def seen(image, window, view, under=None):
    """What the picture `image`, which shows `window`, looks like in `view`. At its edges it runs out into the dark, or into the picture `under`."""
    west, east, south, north = view
    kx, ky = S * W / (east - west), S * H / (north - south)
    left, right = max(west, window[0]), min(east, window[1])
    low, high = max(south, window[2]), min(north, window[3])
    c0, c1, r0, r1 = (
        round(kx * (left - west)),
        round(kx * (right - west)),
        round(ky * (north - high)),
        round(ky * (north - low)),
    )
    px, py = image.width / (window[1] - window[0]), image.height / (window[3] - window[2])
    box = (
        max(px * (left - window[0]), 0),
        max(py * (window[3] - high), 0),
        min(px * (right - window[0]), image.width),
        min(py * (window[3] - low), image.height),
    )
    part = np.asarray(image.resize((c1 - c0, r1 - r0), Image.BICUBIC, box=box), np.float32) / 255
    f = np.full((S * H, S * W, 3), DARK, np.float32)
    a = soft(r1 - r0, r0, S * H - r1)[:, None, None] * soft(c1 - c0, c0, S * W - c1)[None, :, None]
    if under is not None:
        f = under.copy()
        f[r0:r1, c0:c1] += (part - f[r0:r1, c0:c1]) * a
        return f
    f[r0:r1, c0:c1] = part * a + DARK * (1 - a)
    return f


def between(a, b, s):
    """The view on the way from the window `a` to the window `b`. One of them lies inside the other."""
    wa, wb = a[1] - a[0], b[1] - b[0]
    if abs(wa - wb) < 1e-6:
        return tuple((1 - s) * u + s * v for u, v in zip(a, b))
    width = wa * (wb / wa) ** s  # an even zoom
    share = (width - wa) / (wb - wa)
    return tuple((1 - share) * u + share * v for u, v in zip(a, b))


class Cut:
    """The camera move from the end of the last scene to the start of a new one."""

    def __init__(self, before, scene):
        self.full, self.clean = (Image.open(OUT / f"{before.name}_{k}.png").convert("RGB") for k in ("end", "clean"))
        self.move = scene.move
        self.a, self.b, clean = before.window, scene.window, self.clean
        self.new = Image.fromarray(picture(scene.ground(0.0, 0.0)))
        self.same = self.a == self.b
        self.over = None
        if scene.across:  # a flight to another part of the ocean, over the map of all of it
            m = World(window=scene.across, kind="time")
            self.over = (
                scene.across,
                Image.fromarray(picture(T.put(m.sea(T.blank(), calm(m, 0.0, to_rgb("#17457a"))), m.land))),
            )
        if hasattr(scene, "wide"):  # the map without its details, for a calm way in
            self.clean = Image.fromarray(picture(scene.wide()))
        self.pictures = [np.asarray(v, np.float32) / 255 for v in (self.full, clean, self.new)]
        self.wide = np.asarray(self.clean, np.float32) / 255 if hasattr(scene, "wide") else None

    def frame(self, t):
        """
        The old text leaves, then the camera moves over one picture of the map only.

        On the way in this is the old picture, on the way out the new one. The two
        pictures change places where both fill the frame, so no edge can be seen.
        """
        gone = float(T.smooth(t / 0.55))
        if self.over:
            window, image = self.over
            top = between(window, tuple((u + v) / 2 for u, v in zip(self.a, self.b)), 0.12)
            s = float(ramp(t, 0.4, self.move - 0.05))
            view = between(self.a, top, 2 * s) if s < 0.5 else between(top, self.b, 2 * s - 1)
            new, late = float(ramp(t, 0.35, 1.0)), float(ramp(t, self.move - 0.8, self.move - 0.15))
            f = seen(image, window, view) if new > 0 else 0
            f = (
                (1 - new) * (self.pictures[1] if view == self.a else seen(self.clean, self.a, view)) + new * f
                if new < 1
                else f
            )
            f = (1 - late) * f + late * seen(self.new, self.b, view, f) if late > 0 else f
        elif self.wide is not None and t < 0.9:
            s = float(ramp(t, 0.1, 0.9))
            f = (1 - s) * self.pictures[1] + s * self.wide
        elif self.same:
            s = float(ramp(t, 0.35, self.move))
            f = (1 - s) * self.pictures[1] + s * self.pictures[2]
        else:
            wa, wb = self.a[1] - self.a[0], self.b[1] - self.b[0]
            start, end, change = (
                (
                    0.35 if self.wide is None else 0.8,
                    self.move - 0.05,
                    (0.6, self.move - 0.2) if wb > 0.7 * wa else (self.move - 0.45, self.move),
                )
                if wb < wa
                else (0.55, self.move, (0.15, 0.75))
                if wb > wa
                else (0.3, self.move, (0.5, 1.7))
            )
            view, new = between(self.a, self.b, float(ramp(t, start, end))), float(ramp(t, *change))
            old = (self.pictures[1] if view == self.a else seen(self.clean, self.a, view)) if new < 1 else None
            f = (
                old
                if new <= 0
                else (1 - new) * old + new * seen(self.new, self.b, view, old if wb < wa else None)
                if new < 1
                else seen(self.new, self.b, view)
            )
        if gone < 1:
            f = f + (1 - gone) * (self.pictures[0] - self.pictures[1])
        return f


# ---------------------------------------------------------------- the scenes


class Clock:
    """
    The time of a story that runs, slows down and waits, and runs on after the next press of the key.

    `runs` = (end of the run in story time, slowness, seconds to wait after it). Every run starts and stops softly.
    `stops` are the times of the scene at which the clock has waited long enough for a step to end.
    """

    IN, OUT = 0.5, 0.9

    def __init__(self, runs, begin=0.0, start=0.0):
        self.runs, self.stops, at, story = [], [], begin, start
        for end, slow, wait in runs:
            long = slow * (end - story)
            a, b = min(self.IN, long / 3), min(self.OUT, long / 3)
            self.runs.append((at, story, end, long, a, b))
            at += long + a / 2 + b / 2 + wait
            story = end
            self.stops.append(at)
        self.grid = np.linspace(begin, at, 4000)
        self.values = np.array([self(t) for t in self.grid])

    def __call__(self, t):
        story = self.runs[0][1]
        for at, first, end, long, a, b in self.runs:
            r, full = t - at, long + a / 2 + b / 2
            if r <= 0:
                break
            done = (
                long
                if r >= full
                else r * r / (2 * a)
                if r < a
                else a / 2 + r - a
                if r < full - b
                else long - (full - r) ** 2 / (2 * b)
            )
            story = first + (end - first) * done / long
        return story

    def when(self, story):
        """The time of the scene at which the clock reaches a time of the story. Before the start: long ago."""
        if story <= self.values[0]:
            return self.grid[0] - 9.0
        return float(self.grid[min(np.searchsorted(self.values, story - 1e-6), len(self.grid) - 1)])


class Scene:
    """
    `ground(t, phase)` paints the map, `over(frame, t)` everything on top. t counts the seconds of the scene without the waiting.

    `stops` are the times at which the scene waits for the arrow key, one per step of the script. `tags` = (start, end, term of the course).
    """

    window, stops, name, tags = FULL, (0.0,), "", ()
    move = MOVE  # seconds of the camera move at the start
    across = None  # a window to fly over, when the new place lies outside the old one

    def ground(self, t, phase):
        raise NotImplementedError

    def opening(self, frame, t):
        """What lies on the map appears at the end of the camera move. t is negative."""
        a = float(T.smooth((t + 0.7) / 0.7))
        return frame if a <= 0 else (1 - a) * frame + a * self.top(frame.copy(), 0.0)

    def over(self, frame, t):
        return frame

    def top(self, frame, t):
        frame = self.over(frame, t)
        for start, end, text in self.tags:
            rise(frame, tag(text), t - start, gone=T.fade(t, end, ease=0.5) if np.isfinite(end) else 0, way=0)
        return frame

    def frame(self, t, phase=0.0):
        return self.top(self.ground(t, phase), t)

    def hold(self, t, phase):
        """The same as `frame`, but quick when t stays the same: only the sea changes, and all that lies on it stays as it is."""
        if getattr(self, "still", (None,))[0] != t:
            both = []
            for World.PLAIN in (0.0, 1.0):
                both.append(self.frame(t, phase).astype(np.float32))
            World.PLAIN = None
            self.still = t, both[0], (both[1] - both[0]).mean(2, keepdims=True)
        World.PLAIN = "sea"
        try:
            self.ground(t, phase)
        except SeaOnly as sea:
            f = sea.args[0]
        finally:
            World.PLAIN = None
        _, ink, clear = self.still

        def work(k):
            f[k] *= clear[k]
            f[k] += ink[k]

        strips(len(f), work)
        return f

    def parts(self, k):
        """Start and end of a step in the time of the scene, and the seconds that it waits after that."""
        speech = script.seconds(script.BY_NAME[self.name][3][k][1])
        a, b = self.stops[k - 1] if k else 0.0, self.stops[k]
        wait = max(1.3 * speech + 6 - (b - a) - (0 if k else self.move), 6.0)
        return a, b, min(wait, float(os.environ.get("WAIT", wait)))


def ends(scene):
    """Save the last picture of a scene, with and without the things on top."""
    t = scene.stops[-1]
    T.save(scene.hold(t, 0.0), OUT / f"{scene.name}_end.png")
    T.save(scene.ground(t, 0.0), OUT / f"{scene.name}_clean.png")


QUALITY = int(os.environ.get("Q", 66))  # of the encoder in the graphics chip, up to 100


def film(draw, seconds, path, quality=QUALITY):
    """
    Write the frames `draw(k)` as an MP4 for PowerPoint and Keynote. `draw` gives None when a frame is the same as the one before.

    On a Mac the encoder is the one in the graphics chip: faster than x264, and the fans stay quiet.
    """
    known = subprocess.run(["ffmpeg", "-hide_banner", "-encoders"], capture_output=True, text=True, check=True).stdout
    encoder = ["h264_videotoolbox", "-profile:v", "high", "-q:v", str(quality)]
    if "h264_videotoolbox" not in known:
        encoder = ["libx264", "-profile:v", "high", "-preset", "fast", "-crf", "20"]
    command = [
        "ffmpeg",
        "-y",
        "-loglevel",
        "error",
        "-f",
        "rawvideo",
        "-pix_fmt",
        "rgb24",
        "-s",
        f"{S * W}x{S * H}",
        "-r",
        str(T.FPS),
        "-i",
        "-",
        "-vf",
        "scale=out_color_matrix=bt709:out_range=tv",
        "-c:v",
        *encoder,
        "-g",
        "3600",
        "-pix_fmt",
        "yuv420p",
        "-colorspace",
        "bt709",
        "-color_primaries",
        "bt709",
        "-color_trc",
        "iec61966-2-1",
        "-bsf:v",
        "h264_metadata=colour_primaries=1:transfer_characteristics=13:matrix_coefficients=1",
        "-movflags",
        "+faststart",
        str(path),
    ]
    pipe = subprocess.Popen(command, stdin=subprocess.PIPE)
    out = np.empty((S * H, S * W, 3), np.uint8)
    n = round(seconds * T.FPS)
    for k in range(n):
        f = draw(k)
        if f is not None:

            def work(j, f=f):
                out[j] = np.clip(f[j], 0, 1) * 255 + 0.5

            strips(S * H, work)
        pipe.stdin.write(out)
    pipe.stdin.close()
    if pipe.wait():
        sys.exit("ffmpeg failed")
    return n


REST = 2  # while a step waits, the sea moves in every second frame only


def render(scene, before, k):
    """The film of one step."""
    a, b, wait = scene.parts(k)
    cut = Cut(before, scene) if before and k == 0 else None
    first = scene.move if cut else 0.0
    begin = time.time()

    def draw(n):
        t = n / T.FPS
        if t < first:
            f = cut.frame(t)
            return scene.opening(f, t - first)
        if cut:
            cut.__dict__.clear()  # the pictures of the move are not needed any more
        t -= first
        if a + t < b:
            return scene.begin(scene.frame(a + t, t), a + t)
        return scene.hold(b, t) if n % REST == 0 or a + t - b < 1 / T.FPS else None

    path = OUT / f"{scene.name}_{k + 1}.mp4"
    n = film(draw, first + b - a + wait, path)
    path.with_suffix(".txt").write_text(f"{first + b - a:.2f}\n")  # when only the sea still moves, for `deck.py --small`
    print(
        f"{path.name}: {first:.1f} s move, {b - a:.1f} s, {wait:.1f} s wait, {path.stat().st_size / 1e6:.1f} MB, {n} frames in {time.time() - begin:.0f} s",
        flush=True,
    )


Scene.begin = lambda self, f, t: f  # the first scene comes out of the dark


def main(scenes):
    """python film.py <name> --ends | --stops | --still 1 2.5 | --cut 0.5 1.2 | --step 1 3 | nothing: all steps"""
    names = [s.name for s in scenes]
    name, args = sys.argv[1], sys.argv[2:]
    k = names.index(name)
    begin = time.time()
    scene = scenes[k]()
    assert len(scene.stops) == len(script.BY_NAME[name][3]), (
        name,
        len(scene.stops),
        "stops for",
        len(script.BY_NAME[name][3]),
        "steps",
    )
    print(
        name,
        "prepared in",
        round(time.time() - begin, 1),
        "s, stops at",
        [round(float(v), 1) for v in scene.stops],
        flush=True,
    )

    def small(f, what):
        Image.fromarray(picture(f)).resize((W, H), Image.LANCZOS).save(OUT / f"{name}_{what}.png")

    if args[:1] == ["--ends"]:
        ends(scene)
    elif args[:1] == ["--stops"]:
        for j, v in enumerate(scene.stops):
            small(scene.frame(v, 0.0), f"s{j + 1}")
    elif args[:1] == ["--still"]:
        for v in args[1:]:
            begin = time.time()
            small(scene.begin(scene.frame(float(v), float(v)), float(v)), v)
            print(v, round(time.time() - begin, 2))
    elif args[:1] == ["--cut"]:
        cut = Cut(scenes[k - 1], scene)
        for v in args[1:]:
            f = cut.frame(float(v))
            small(scene.opening(f, float(v) - scene.move), f"cut{v}")
    else:
        for j in [int(v) - 1 for v in args[1:]] or range(len(scene.stops)):
            render(scene, scenes[k - 1] if k else None, j)
