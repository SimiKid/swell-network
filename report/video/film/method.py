"""
From an event to an edge, with real numbers: the event, the edge, the test against chance and the filters.

Cell A is node 619 at 32 N 176 W, cell B is node 948 at Hawaii. The heights, the
events, the counts and the chance values are those of the network. The place of
the pulse between A and B is only drawn.
"""

import matplotlib.dates as mdates
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb

import kit as K
import stage as T
from stage import F
from src import events as E
from src import network as W
from src.masks import load_masks, node_table
from src.geo import gc_km, great_circle

A, B = 619, 948
PAIRS = (
    ("2016-01-14 18", "2016-01-16 00"),
    ("2016-01-19 12", "2016-01-21 00"),
    ("2016-01-26 18", "2016-01-28 06"),
    ("2016-02-09 12", "2016-02-11 06"),
)
LEVELS = np.linspace(0, 9, 9)
NODES = node_table(load_masks())


def load_cell(node, start, end):
    """Swell height and period of a cell, every six hours."""
    lat, lon = NODES.latitude[node], NODES.longitude[node]
    with xr.open_dataset(T.ROOT / "data/era5_pacific/era5_swell_2016.nc") as f:
        s = f[["shts", "mpts"]].sel(latitude=lat, longitude=lon).sel(valid_time=slice(start, end)).load()
    return pd.DatetimeIndex(s.valid_time.values), s.shts.values, s.mpts.values


class Event:
    """The swell height of one January draws itself, the threshold appears, and the peaks above it become events."""

    seconds = 11.5
    pace = [(4.8, 3.2), (seconds, 1.8)]  # the curve draws itself slowly
    BOX = (K.LEFT + 44, K.TOP + 40, K.RIGHT - K.LEFT - 44, 610)

    def __init__(self):
        self.events, limits, _ = E.load_events()
        self.t, self.h, self.p = load_cell(A, "2016-01-01", "2016-01-31 18")
        self.limit = self.threshold(limits)
        mine = self.events[
            (self.events.node_id == A) & (self.events.time >= "2016-01-01") & (self.events.time < "2016-02-01")
        ]
        self.peaks = [(pd.Timestamp(e.time), float(e.height)) for e in mine.itertuples()]
        print(
            "limit", round(self.limit, 2), "events", self.peaks, "period below 10 s at", np.mean(self.p < 10).round(3)
        )
        self.top = 8.0
        self.frame_, self.area, self.line = T.layer(self._axes), T.layer(self._area), T.layer(self._line)
        self.dashes, self.above = T.layer(self._limit), T.layer(self._above)
        self.strip = T.layer(self._strip)

    def threshold(self, limits):
        return float(limits[0, A])

    def place(self, when, height):
        left, top, width, tall = self.BOX
        return left + width * ((when - self.t[0]) / (self.t[-1] - self.t[0])), top + tall * (1 - height / self.top)

    def _plain(self, fig):
        ax = K.axes(fig, *self.BOX)
        ax.set_xlim(self.t[0], self.t[-1])
        ax.set_ylim(0, self.top)
        return ax

    def _axes(self, fig):
        ax = self._plain(fig)
        K.tidy(ax)
        ax.xaxis.set_major_locator(mdates.DayLocator(bymonthday=(1, 5, 10, 15, 20, 25, 30)))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%-d Jan"))
        ax.set_yticks(range(0, 9, 2))
        ax.text(
            0,
            1.045,
            "Swell height at cell A in January 2016 (m)",
            transform=ax.transAxes,
            fontsize=15,
            fontweight="bold",
            color=T.INK,
        )

    def _area(self, fig):
        ax = self._plain(fig)
        ax.axis("off")
        K.low_poly_area(ax, mdates.date2num(self.t), self.h, T.AMOUNT, LEVELS, rows=8)

    def _line(self, fig):
        ax = self._plain(fig)
        ax.axis("off")
        ax.plot(self.t, self.h, color=T.INK, lw=2.4, solid_joinstyle="round")

    def _limit(self, fig):
        ax = self._plain(fig)
        ax.axis("off")
        ax.axhline(self.limit, color=K.CELL_A, lw=2.6, ls=(0, (5, 3)))

    def _above(self, fig):
        ax = self._plain(fig)
        ax.axis("off")
        ax.fill_between(
            self.t, self.limit, self.h, where=self.h >= self.limit, interpolate=True, color=K.CELL_A, lw=0, alpha=0.9
        )

    def _strip(self, fig):
        left, top, width, tall = self.BOX
        ax = T.slide_axes(fig)
        step = width / (len(self.t) - 1)
        y = top + tall + 78
        for k, p in enumerate(self.p):
            ax.fill_between(
                np.clip([left + (k - 0.5) * step, left + (k + 0.5) * step], left, left + width),
                y,
                y + 26,
                color="#2c8fbd" if p >= E.MIN_PERIOD else "#35527a",
                lw=0,
            )
        ax.text(
            left,
            y + 34,
            f"blue: mean swell period of at least {E.MIN_PERIOD:g} s",
            va="top",
            fontsize=12.5,
            color=T.SOFT,
        )

    def frame(self, t):
        f = T.blank()
        run = np.clip((t - 0.4) / 4.2, 0, 1)
        K.wipe(f, self.area, run)
        T.put(f, self.above, 0.95 * T.fade(t, 6.2))
        K.wipe(f, self.line, run)
        T.put(f, self.frame_)
        K.wipe(f, self.dashes, T.smooth((t - 5.0) / 0.9))
        left, top, width, _ = self.BOX
        y = self.place(self.t[0], self.limit)[1]
        T.put(
            f, K.words("highest 5% for this cell and month", left + 12, y - 38, 13.5, "#ffb062", True), T.fade(t, 5.6)
        )
        K.wipe(f, self.strip, T.smooth((t - 6.6) / 1.0))
        if 0 < run < 1:
            when = self.t[0] + run * (self.t[-1] - self.t[0])
            x, yy = self.place(when, np.interp(when.value, self.t.as_unit("ns").asi8, self.h))
            K.dot(f, x, yy, 7, T.INK, 1, "white", 2.5)
        for k, (when, h) in enumerate(self.peaks):
            s = t - 7.6 - 0.35 * k
            x, yy = self.place(when, h)
            if s > 0:
                K.dot(f, x, yy, 11 * min(1, T.smooth(s / 0.3) * 1.0), K.CELL_A, 1, "white", 3)
                T.put(
                    f,
                    K.words("event", round(x), round(yy) - 48, 14, "#ffb062", True, "center"),
                    T.fade(s, 0.15, ease=0.3),
                )
        return f


class Edge:
    """Pulses run from A to B, arrows join their events, bars count the delays over 21 years."""

    MAP = (168, 220, 9, 46.8)
    WIDE = 548
    FIRST, EACH = 1.9, 1.15
    BARS = FIRST + 4 * EACH + 0.5
    seconds = BARS + 5.0
    pace = [(1.8, 5.6), (seconds, 1.9)]

    def __init__(self):
        self.map = T.PacificMap(
            (K.LEFT / T.DPI, K.TOP / T.DPI, self.WIDE / T.DPI), window=self.MAP, ticks=False, land_scale=0.4
        )
        self.high = self.map.box[3] * T.DPI
        events, _, times = E.load_events()
        self.at = {k: (float(NODES.longitude[k]), float(NODES.latitude[k])) for k in (A, B)}
        self.series = {k: load_cell(k, "2016-01-12", "2016-02-13")[:2] for k in (A, B)}
        self.pairs = [tuple(pd.Timestamp(v + ":00") for v in p) for p in PAIRS]
        m = E.event_matrix(events, len(times), int(events.node_id.max()) + 1)
        x, y = m[:, A].astype(int), m[:, B].astype(int)
        self.counts = np.array([(x[: len(x) - k] * y[k:]).sum() for k in range(1, 41)])
        self.n = int(x.sum()), int(y.sum())
        self.sum = int(self.counts[5:8].sum())
        print(
            "events",
            self.n,
            "matches",
            self.sum,
            "q",
            self.sum / np.sqrt(self.n[0] * self.n[1]),
            "km",
            gc_km(self.at[A][1], self.at[A][0], self.at[B][1], self.at[B][0]),
        )
        lat, lon = self.map.masks.latitude.values, self.map.masks.longitude.values
        self.lon, self.lat = np.meshgrid(lon, lat)
        gy, gx = (
            np.ravel(v)
            for v in great_circle(
                *(np.array([v]) for v in (self.at[A][1], self.at[A][0], self.at[B][1], self.at[B][0])),
                np.linspace(0, 1, 200),
            )
        )
        self.path = gx, gy
        self.path_px = np.array(self.map.place(gx, gy))
        left = K.LEFT + self.WIDE + 82
        self.boxes = {A: (left, K.TOP + 34, K.RIGHT - left, 140), B: (left, K.TOP + 232, K.RIGHT - left, 140)}
        self.marks = T.layer(self._marks)
        self.chart = {k: T.layer(lambda fig, k=k: self._chart(fig, k)) for k in (A, B)}
        self.fill = {k: T.layer(lambda fig, k=k: self._fill(fig, k)) for k in (A, B)}
        self.joins = [T.layer(lambda fig, p=p: self._join(fig, *p)) for p in self.pairs]
        self.bar_axes = T.layer(self._bar_axes)
        self.shown = T.layer(self._shown)

    TALL = 8.2

    def _marks(self, fig):
        for k, colour, name, dx, dy in ((A, K.CELL_A, "A", -20, -16), (B, K.CELL_B, "B  Hawaii", 24, 0)):
            x, y = self.map.place(*self.at[k])
            K.hexagon(fig, x, y, colour, 17)
            T.slide_axes(fig).text(
                x + dx,
                y + dy,
                name,
                ha="right" if dx < 0 else "left",
                va="center",
                fontsize=16,
                fontweight="bold",
                color="white",
                path_effects=F.halo(3.4),
            )

    def _box(self, fig, k):
        ax = K.axes(fig, *self.boxes[k])
        t = self.series[k][0]
        ax.set_xlim(t[0], t[-1])
        ax.set_ylim(0, self.TALL)
        return ax

    def _chart(self, fig, k):
        ax = self._box(fig, k)
        K.tidy(ax, 11.5)
        if k == A:
            ax.tick_params(labelbottom=False)
        ax.xaxis.set_major_locator(mdates.DayLocator(bymonthday=(15, 25, 5)))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%-d %b"))
        ax.set_yticks((0, 3, 6))
        ax.text(
            0,
            1.07,
            f"Swell height at {'A' if k == A else 'B'} (m)",
            transform=ax.transAxes,
            fontsize=13.5,
            fontweight="bold",
            color="#ffb062" if k == A else "#7fcbf7",
            path_effects=F.halo(5, T.PAPER),
        )

    def _fill(self, fig, k):
        ax = self._box(fig, k)
        ax.axis("off")
        t, h = self.series[k]
        K.low_poly_area(ax, mdates.date2num(t)[::2], h[::2], T.AMOUNT, np.linspace(0, 8, 9), rows=4)
        ax.plot(t, h, color=T.INK, lw=1.8)

    def spot(self, k, when):
        left, top, width, tall = self.boxes[k]
        t, h = self.series[k]
        return left + width * ((when - t[0]) / (t[-1] - t[0])), top + tall * (1 - float(h[t.get_loc(when)]) / self.TALL)

    def _join(self, fig, one, two):
        (x0, y0), (x1, y1) = self.spot(A, one), self.spot(B, two)
        s = np.linspace(0, 1, 40)
        T.draw_arrow(fig, x0 + (x1 - x0) * s, y0 + 14 + (y1 - y0 - 28) * s, T.INK, 3, 15, 0)

    BAR = (K.LEFT + 44, K.TOP + 535, K.RIGHT - K.LEFT - 44, 218)

    def _bar_axes(self, fig):
        ax = K.axes(fig, *self.BAR)
        K.tidy(ax)
        ax.set_xlim(0, 10.2)
        ax.set_ylim(0, 50)
        ax.set_xticks(range(0, 11), [str(v) for v in range(0, 11)])
        ax.set_yticks((0, 20, 40))
        ax.set_xlabel("days after an event at A")
        ax.text(
            0,
            1.1,
            "Events at B after an event at A, 2005 to 2025",
            transform=ax.transAxes,
            fontsize=14.5,
            fontweight="bold",
            color=T.INK,
        )

    def _shown(self, fig):
        left, top, width, tall = self.BAR
        x = left + width * 1.75 / 10.2
        ax = T.slide_axes(fig)
        ax.text(x + 52, top + 6, "42 hours", va="top", fontsize=22, fontweight="bold", color=K.OURS)
        ax.text(x + 52, top + 52, f"{self.sum} matches", va="top", fontsize=15, color=T.SOFT)
        ax.text(
            left + width - 4, top + 6, "q = 0.30", ha="right", va="top", fontsize=22, fontweight="bold", color=K.OURS
        )
        ax.text(
            left + width - 4,
            top + 52,
            f"{self.sum} / √({self.n[0]} × {self.n[1]})",
            ha="right",
            va="top",
            fontsize=15,
            color=T.SOFT,
        )

    def pulse(self, share):
        """A swell between A and B: a few crests across the path."""
        k = min(int(share * 199), 197)
        gx, gy = self.path
        x0, y0 = gx[k], gy[k]
        shrink = np.cos(np.radians(y0))
        along = np.array([(gx[k + 2] - x0) * shrink, gy[k + 2] - y0])
        along /= np.hypot(*along)
        dx, dy = (self.lon - x0) * shrink, self.lat - y0
        ahead, side = dx * along[0] + dy * along[1], -dx * along[1] + dy * along[0]
        ahead = ahead + side**2 / 46
        return sum(
            w * np.exp(-0.5 * ((ahead + d) / 0.95) ** 2) for d, w in ((0, 1.0), (4.0, 0.62), (8.0, 0.32))
        ) * np.exp(-0.5 * (side / 5.2) ** 2)

    def frame(self, t):
        f = T.blank()
        height = np.zeros(self.lon.shape)
        for k in range(4):
            s = (t - self.FIRST - k * self.EACH) / 0.95
            if 0 < s < 1:
                height += self.pulse(s) * T.smooth(min(s, 1 - s) / 0.12)
        shade, around = self.map.shade(4.6 * height, phase=1.6 * min(t, self.BARS), relief=0.8, ripple=0.6)
        mean = 0.5 * height.ravel().repeat(2) + 0.5 * (around / 4.6)[self.map.triangles].mean(1)
        self.map.sea(f, T.AMOUNT(np.clip(0.06 + 0.92 * mean, 0, 1))[:, :3] * shade[:, None])
        T.put(f, self.map.land)
        T.put(f, self.marks)
        for k in (A, B):
            K.wipe(f, self.fill[k], T.smooth((t - 0.3) / 1.4))
        for k, (one, two) in enumerate(self.pairs):
            s = (t - self.FIRST - k * self.EACH) / 0.95
            if s <= 0:
                continue
            x, y = self.spot(A, one)
            K.dot(f, x, y, 8, K.CELL_A, T.smooth(s / 0.15), "white", 2.2)
            r, c, colour, alpha = self.joins[k]
            n = alpha.shape[0]
            T.put(f, (r, c, colour, alpha * np.clip(s * n * 1.02 - np.arange(n), 0, 1)[:, None, None]))
            x, y = self.spot(B, two)
            K.dot(f, x, y, 8, K.CELL_B, T.smooth((s - 0.9) / 0.12), "white", 2.2)
            hours = (two - one) / pd.Timedelta("1h")
            last = k == 3
            T.put(
                f,
                K.words(
                    f"{hours:.0f} h",
                    round(x) + (-14 if last else 14),
                    round(y) - 34,
                    13,
                    T.INK,
                    True,
                    "right" if last else "left",
                ),
                T.fade(s, 0.95, ease=0.2),
            )
        for k in (A, B):
            T.put(f, self.chart[k])
        T.put(f, self.bar_axes, T.fade(t, self.BARS - 0.5))
        left, top, width, tall = self.BAR
        lit = T.fade(t, self.BARS + 2.5)
        for k, n in enumerate(self.counts, 1):
            rise = T.smooth((t - self.BARS - 0.045 * k) / 0.5)
            x = left + width * k / 4 / 10.2
            colour = np.array(to_rgb("#7d93ab"))
            if k in (6, 7, 8):
                colour = (1 - lit) * colour + lit * np.array(to_rgb(K.OURS))
            K.bar(f, x - 10.5, top + tall * (1 - rise * n / 50), x + 10.5, top + tall, colour)
        T.put(f, self.shown, lit)
        return f


class Chance:
    """The events of B slide by whole years. Every shift gives one chance value, and the real value lands last."""

    FIRST, EACH = 1.6, 0.36
    LAST = FIRST + 21 * EACH
    seconds, slow = LAST + 3.0, 1.8
    ROWS = (K.LEFT + 44, K.TOP + 44, K.RIGHT - K.LEFT - 44, 74)
    SCALE = (K.LEFT + 44, K.TOP + 380, K.RIGHT - K.LEFT - 44, 360)
    LIMIT, WIDTH = 0.0837, 0.34

    def __init__(self):
        events, _, times = E.load_events()
        m = E.event_matrix(events, len(times), int(events.node_id.max()) + 1)
        self.n = len(times)
        x, y = m[:, A].astype(int), m[:, B].astype(int)
        self.steps = np.flatnonzero(x), np.flatnonzero(y)
        size = np.sqrt(x.sum() * y.sum())

        def largest(z):
            c = np.array([0] + [(x[: len(x) - k] * z[k:]).sum() for k in range(1, 58)])
            return (c[:-2] + c[1:-1] + c[2:]).max() / size

        self.q = [largest(np.roll(y, s * 1461)) for s in range(1, 21)]
        self.real = largest(y)
        print("real", self.real, "largest chance value", max(self.q))
        order, self.level = np.round(np.array(self.q) / 0.0075).astype(int), []
        for k, v in enumerate(order):
            self.level.append(int((order[:k] == v).sum()))
        self.columns = order * 0.0075
        self.base = T.layer(self._base)
        self.line = T.layer(self._line)
        self.names = T.layer(self._names)

    def x(self, q):
        return self.SCALE[0] + self.SCALE[2] * q / self.WIDTH

    def _base(self, fig):
        left, top, width, tall = self.ROWS
        ax = T.slide_axes(fig)
        ax.text(left, top - 12, "Events at A", va="bottom", fontsize=14, fontweight="bold", color="#ffb062")
        ax.text(left, top + 148, "Events at B", va="bottom", fontsize=14, fontweight="bold", color="#7fcbf7")
        for y in (top, top + 160):
            ax.fill_between([left, left + width], y, y + tall, color="#16355c", lw=0)
        for year in range(2005, 2026):
            x = left + width * (year - 2005) / 21
            ax.plot([x, x], [top, top + tall], color=T.PAPER, lw=1.6, zorder=3)
            if year % 5 == 0:
                ax.text(x + width / 42, top + tall + 8, str(year), ha="center", va="top", fontsize=12, color=T.SOFT)
        s = K.axes(fig, *self.SCALE)
        K.tidy(s)
        s.spines["left"].set_visible(False)
        s.set_yticks([])
        s.set_xlim(0, self.WIDTH)
        s.set_xticks((0, 0.1, 0.2, 0.3), ("0", "0.1", "0.2", "0.3"))
        s.set_xlabel("link measure q")

    def _line(self, fig):
        left, top, width, tall = self.SCALE
        T.slide_axes(fig).plot([self.x(self.LIMIT)] * 2, [top + 6, top + tall], color=T.INK, lw=2, ls=(0, (5, 3)))

    def _names(self, fig):
        left, top, width, tall = self.SCALE
        ax = T.slide_axes(fig)
        ax.text(self.x(self.LIMIT) + 14, top + 6, "threshold", va="top", fontsize=14, fontweight="bold", color=T.INK)
        ax.text(
            self.x(self.LIMIT) + 14,
            top + 40,
            "1 in 1,000 chance values lies above",
            va="top",
            fontsize=13,
            color=T.SOFT,
        )

    def ticks(self, f, steps, y, colour, shift=0.0):
        """A row of events. `shift` is in years, and what leaves on the right comes back on the left."""
        left, _, width, tall = self.ROWS
        k = T.SHARP
        x = k * width * ((steps / self.n + shift / 21) % 1.0)
        n, w = k * width, 1.7 * k
        cover = np.zeros(n + 8, np.float32)
        for d in range(int(w) + 2):
            i = np.floor(x).astype(int) + d
            np.add.at(cover, np.minimum(i, n + 7), np.clip(np.minimum(i + 1, x + w) - np.maximum(i, x), 0, 1))
        a = np.clip(cover[:n], 0, 1)[None, :, None]
        part = np.s_[k * y : k * (y + tall), k * left : k * (left + width)]
        f[part] = f[part] * (1 - a) + np.array(to_rgb(colour), np.float32) * a

    def frame(self, t):
        f = T.blank()
        T.put(f, self.base)
        left, top, width, tall = self.ROWS
        shift = float(np.clip((t - self.FIRST) / self.EACH, 0, 21))
        whole, rest = int(shift), shift % 1
        shift = whole + T.smooth((rest - 0.05) / 0.6)
        self.ticks(f, self.steps[0], top, K.CELL_A)
        self.ticks(f, self.steps[1], top + 160, K.CELL_B, shift)
        years = min(int(round(shift)), 21)
        if t > self.FIRST:
            home = years == 21
            text = "the real years again" if home else f"shifted by {years} year{'s' if years != 1 else ''}"
            T.put(
                f,
                K.words(text, left + width, top + 148 - 28, 14, K.OURS if home else T.INK, True, "right"),
                T.fade(t, self.FIRST + 0.1, ease=0.3),
            )
        floor = self.SCALE[1] + self.SCALE[3]
        start = top + 160 + tall + 10
        for k in range(20):
            s = (t - self.FIRST - (k + 0.7) * self.EACH) / 0.55
            if s > 0:
                y = floor - 15 - 25 * self.level[k]
                K.dot(
                    f,
                    self.x(self.columns[k]),
                    start + (y - start) * min(s, 1) ** 2,
                    11,
                    K.CHANCE,
                    min(s * 6, 1),
                    "white",
                    1.6,
                )
        T.put(f, self.line, T.fade(t, self.LAST - 0.6))
        T.put(f, self.names, T.fade(t, self.LAST - 0.4))
        s = (t - self.LAST - 0.1) / 0.65
        if s > 0:
            y = floor - 26
            K.dot(f, self.x(self.real), start + (y - start) * min(s, 1) ** 2, 21, K.OURS, min(s * 6, 1), "white", 2.5)
        shown = T.fade(t, self.LAST + 0.75)
        T.put(f, K.words("real years", round(self.x(self.real)), floor - 140, 14, K.OURS, True, "center"), shown)
        T.put(f, K.words(f"{self.real:.2f}", round(self.x(self.real)), floor - 108, 24, K.OURS, True, "center"), shown)
        return f


class Filters:
    """Three real links that fail one filter each. They stay on the map while the network that is left appears behind them."""

    CASES = (  # source, target, first line, second line, place of the text next to the target
        (351, 948, "too fast", "2,300 km in 12 hours", (218, 33, "left")),
        (3577, 3256, "across land", "the South Island of New Zealand", (186, -45, "left")),
        (1214, 1302, "wrong side", "the swell comes from the north", (209, 11, "left")),
    )
    EACH, SHOWN = 3.1, 2600
    NETWORK = 0.5 + 3 * EACH + 0.6
    seconds, slow = NETWORK + 5.0, 1.25
    WEB = 0.62  # opacity of the network behind the three links

    def __init__(self):
        self.map = T.PacificMap()
        links, nodes = W.load_network(filters=())
        self.lat, self.lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
        for a, b, name, *_ in self.CASES:
            r = links[(links.source == a) & (links.target == b)].iloc[0]
            print(
                name,
                self.lat[a],
                self.lon[a],
                "to",
                self.lat[b],
                self.lon[b],
                f"{r.distance_km:.0f} km {r.lag_h} h, barrier {r.barrier_km:.0f} km, swell from {r.direction_deg:.0f}, source at {r.bearing_to_source_deg:.0f};",
                r.pass_speed,
                r.pass_land,
                r.pass_direction,
            )
        self.links = [
            (
                T.layer(lambda fig, c=c: self._link(fig, c, K.TOWARDS)),
                T.layer(lambda fig, c=c: self._link(fig, c, "#aeb9c5")),
                T.layer(lambda fig, c=c: self._ends(fig, c)),
                T.layer(lambda fig, c=c: self._text(fig, c)),
                T.layer(lambda fig, c=c: self._no(fig, c)),
                self._patch(c),
            )
            for c in self.CASES
        ]
        self.from_north = T.layer(self._north)
        edges = links[links.pass_speed & links.pass_land & links.pass_direction]
        rng = np.random.default_rng(11)
        pick = edges.iloc[rng.choice(len(edges), self.SHOWN, replace=False)]
        a, b = pick.source.to_numpy(), pick.target.to_numpy()
        self.path = great_circle(self.lat[a], self.lon[a], self.lat[b], self.lon[b], np.linspace(0, 1, 25))
        self.towards = np.abs(self.lat[b]) < np.abs(self.lat[a])
        self.groups = [T.layer(lambda fig, g=g: self._web(fig, g)) for g in range(10)]
        self.dots = T.layer(
            lambda fig: self.map.axes(fig).scatter(self.lon, self.lat, s=2.6, color="white", linewidths=0, alpha=0.75)
        )
        print(len(edges), "edges")

    def _way(self, case, gap=14):
        a, b = case[:2]
        y, x = (
            np.ravel(v)
            for v in great_circle(
                *(np.array([v]) for v in (self.lat[a], self.lon[a], self.lat[b], self.lon[b])), np.linspace(0, 1, 200)
            )
        )
        px, py = self.map.place(x, y)
        length = np.append(0, np.hypot(np.diff(px), np.diff(py)).cumsum())
        keep = length <= length[-1] - gap
        return px[keep], py[keep]

    def _link(self, fig, case, colour):
        T.draw_arrow(fig, *self._way(case), colour, 5, 23, 3)

    def _ends(self, fig, case):
        for node, colour in zip(case[:2], (K.CELL_A, K.CELL_B)):
            K.hexagon(fig, *self.map.place(self.lon[node], self.lat[node]), colour, 12, width=1.8)

    def _text(self, fig, case):
        lon, lat, ha = case[4]
        x, y = self.map.place(lon, lat)
        ax = T.slide_axes(fig)
        number = self.CASES.index(case) + 1
        ax.plot(x + 17, y - 18, "o", ms=17, mfc=K.OURS, mec="white", mew=1.8, zorder=5)
        ax.text(
            x + 17,
            y - 17.5,
            str(number),
            ha="center",
            va="center_baseline",
            fontsize=14,
            fontweight="bold",
            color="white",
            zorder=6,
        )
        ax.text(
            x + 46,
            y,
            case[2],
            ha=ha,
            va="bottom",
            fontsize=18,
            fontweight="bold",
            color="white",
            path_effects=F.halo(3.8),
        )
        ax.text(x, y + 8, case[3], ha=ha, va="top", fontsize=14, color="white", path_effects=F.halo(3.4))

    def _north(self, fig):
        x, y = self.map.place(self.lon[1302], self.lat[1302])
        s = np.linspace(0, 1, 30)
        T.draw_arrow(fig, x + 9 - 9 * s, y - 92 + 78 * s, "#ffffff", 5, 23, 3)

    def _no(self, fig, case):
        """A red cross on the middle of a link that fails."""
        x, y = self._way(case)
        i = len(x) // 2 + 6
        ax = T.slide_axes(fig)
        for colour, width in ((T.lowpoly.SHADOW, 9.5), ("white", 7.5), (K.WRONG, 4.6)):
            for way in (1, -1):
                ax.plot(
                    [x[i] - 13, x[i] + 13],
                    [y[i] - 13 * way, y[i] + 13 * way],
                    color=colour,
                    lw=width,
                    solid_capstyle="round",
                )

    def _patch(self, case):
        """A soft dark place behind the words of a link, so that they stay readable on the network."""
        lon, lat, _ = case[4]
        x, y = self.map.place(lon, lat)
        wide = 46 + 9.4 * len(case[3])
        yy, xx = np.mgrid[0 : T.SHARP * 190, 0 : int(T.SHARP * (wide + 140))] / T.SHARP
        out = np.hypot(np.maximum(np.abs(xx - wide / 2 - 70) - wide / 2 + 20, 0), np.maximum(np.abs(yy - 95) - 24, 0))
        alpha = 0.78 * (1 - T.smooth(out / 62))
        r, c = round(T.SHARP * (y - 95)), round(T.SHARP * (x - 70))
        return (
            np.s_[r : r + yy.shape[0]],
            np.s_[c : c + yy.shape[1]],
            np.full((*yy.shape, 3), to_rgb("#143a63"), np.float32),
            alpha.astype(np.float32)[..., None],
        )

    def _web(self, fig, g):
        lines, colours = [], []
        y, x = self.path
        for k in range(g, self.SHOWN, 10):
            lines.append(np.stack([np.stack([x[k, :-1], y[k, :-1]], 1), np.stack([x[k, 1:], y[k, 1:]], 1)], 1))
            colours.append(
                np.column_stack(
                    [
                        np.repeat(np.array(to_rgb(K.TOWARDS if self.towards[k] else K.AWAY))[None], 24, 0),
                        0.04 + 0.62 * np.linspace(0, 1, 24) ** 1.8,
                    ]
                )
            )
        self.map.axes(fig).add_collection(
            LineCollection(np.concatenate(lines), colors=np.concatenate(colours), linewidths=0.9)
        )

    def frame(self, t):
        shade, _ = self.map.shade(np.zeros(self.map.masks.node.shape), phase=1.6 * min(t, self.NETWORK + 1), ripple=1.0)
        colour = np.array(to_rgb("#143a63")) * shade[:, None]
        f = self.map.sea(T.blank(), colour)
        T.put(f, self.dots, 0.8 * T.fade(t, self.NETWORK, ease=1.0))
        for g, web in enumerate(self.groups):
            T.put(f, web, self.WEB * T.fade(t, self.NETWORK + 0.6 + 0.22 * g, ease=0.7))
        for *_, patch in self.links:
            T.put(f, patch, T.fade(t, self.NETWORK, ease=1.0))
        T.put(f, self.map.land)
        for k, (on, off, ends, text, no, _) in enumerate(self.links):
            s = t - 0.4 - k * self.EACH
            if s <= 0:
                continue
            r, c, colour, alpha = on
            grey = T.fade(s, 1.9, ease=0.35)
            open_ = T.smooth(s / 0.7)
            x, y = self._way(self.CASES[k])
            wide = np.clip(
                open_ * alpha.shape[1] * 1.05
                - (np.arange(alpha.shape[1]) if x[-1] > x[0] else np.arange(alpha.shape[1])[::-1]),
                0,
                1,
            )[None, :, None]
            T.put(f, (r, c, colour, alpha * wide), 1 - grey)
            T.put(f, off, grey)
            T.put(f, ends, T.fade(s, 0, ease=0.3))
            if k == 2:
                T.put(f, self.from_north, T.fade(s, 0.9, ease=0.4))
            T.put(f, no, grey)
            T.put(f, text, T.fade(s, 0.7, ease=0.35))
        return f
