"""
The checks of the network.

`Times`: distance against travel time for the 247 sources of Hawaii. `Moving`:
a drawing, not data, of a storm that stays and one that moves. `Constants`: the
sources of Hawaii with one constant changed at a time. `Australia`: the number
of sources of every cell around the Tasman Sea.
"""

import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb

import coasts
import kit as K
import stage as T
from stage import F
from src import network as W
from src import sources as S


class Times:
    """The sources of Hawaii appear in the order of their travel time, then the two speeds and what they give at 3,000 km."""

    BOX = (K.LEFT + 74, K.TOP + 44, K.RIGHT - K.LEFT - 74, 690)
    DAYS, KM = 4.3, 5600
    seconds = 9.2
    pace = [(3.8, 1.7), (seconds, 2.8)]  # the lines come slower than the points

    def __init__(self):
        d = pd.read_csv(T.ROOT / "results/11_coast_sources.csv")
        d = d[d.coast == "Hawaii (north shore)"]
        self.days, self.km = d.lag_h.to_numpy() / 24, d.distance_km.to_numpy()
        self.speed, explained = S.fitted_speed(self.km, self.days)
        edges, _ = W.load_network()
        period = edges.peak_period_s[(edges.target == int(d.coast_node.iloc[0]))].median()
        self.swell = float(W.group_speed_km_day(period))
        self.at = 3000 / self.speed, 3000 / self.swell
        print(
            "speed",
            self.speed,
            "explains",
            explained,
            "swell",
            self.swell,
            "period",
            period,
            "days at 3,000 km",
            self.at,
        )
        rng = np.random.default_rng(2)
        self.side = rng.uniform(-5, 5, len(d))
        self.axes_ = T.layer(self._axes)
        self.lines = [
            T.layer(lambda fig, v=v, c=c, ls=ls: self._line(fig, v, c, ls))
            for v, c, ls in ((self.speed, K.OURS, "-"), (self.swell, "#ff9d3c", (0, (5, 3))))
        ]
        self.names = [
            T.layer(lambda fig: self._name(fig, self.speed, 3.55, "our network", K.OURS, -1)),
            T.layer(lambda fig: self._name(fig, self.swell, 3.6, "swell by its period", "#ffb062", 1)),
        ]
        self.drops = [
            T.layer(lambda fig, x=x, c=c: self._drop(fig, x, c)) for x, c in zip(self.at, (K.OURS, "#ff9d3c"))
        ]
        self.level = T.layer(self._level)

    def place(self, days, km):
        left, top, width, tall = self.BOX
        return left + width * days / self.DAYS, top + tall * (1 - km / self.KM)

    def _axes(self, fig):
        ax = K.axes(fig, *self.BOX)
        K.tidy(ax)
        ax.set_xlim(0, self.DAYS)
        ax.set_ylim(0, self.KM)
        ax.set_yticks(range(0, 5001, 1000), [f"{v:,}" for v in range(0, 5001, 1000)])
        ax.set_xlabel("travel time (days)")
        ax.text(
            0,
            1.02,
            "Distance of the sources of Hawaii (km)",
            transform=ax.transAxes,
            fontsize=15,
            fontweight="bold",
            color=T.INK,
        )

    def _line(self, fig, speed, colour, style):
        ax = T.slide_axes(fig)
        end = min(self.DAYS, self.KM / speed)
        (x0, y0), (x1, y1) = self.place(0, 0), self.place(end, end * speed)
        ax.plot([x0, x1], [y0, y1], color=colour, lw=3.4, ls=style, solid_capstyle="round")

    def _name(self, fig, speed, days, words, colour, side):
        x, y = self.place(days, days * speed)
        left, top, width, tall = self.BOX
        angle = np.degrees(np.arctan(speed * tall / self.KM / (width / self.DAYS)))
        T.slide_axes(fig).text(
            x + side * 22 * np.sin(np.radians(angle)),
            y + side * 22 * np.cos(np.radians(angle)),
            words,
            rotation=angle,
            rotation_mode="anchor",
            ha="center",
            va="center",
            fontsize=14.5,
            fontweight="bold",
            color=colour,
            path_effects=F.halo(4, T.PAPER),
        )

    def _level(self, fig):
        (x0, y), (x1, _) = self.place(0, 3000), self.place(self.at[1], 3000)
        T.slide_axes(fig).plot([x0, x1], [y, y], color=T.INK, lw=1.8, ls=(0, (2, 2)))

    def _drop(self, fig, days, colour):
        (x, y0), (_, y1) = self.place(days, 3000), self.place(days, 0)
        T.slide_axes(fig).plot([x, x], [y0, y1], color=colour, lw=2.6)

    def frame(self, t):
        f = T.blank()
        T.put(f, self.axes_)
        back = 1 - 0.55 * T.fade(t, 6.3, ease=0.6)
        for d, km, side in zip(self.days, self.km, self.side):
            s = (t - 0.5 - 0.75 * d) / 0.3
            if s > 0:
                x, y = self.place(d, km)
                K.dot(f, x + side, y, 6.5 * min(s, 1) ** 0.5, "#62bdcf", 0.62 * back)
        for k, (line, name) in enumerate(zip(self.lines, self.names)):
            K.wipe(f, line, T.smooth((t - 3.9 - 1.1 * k) / 0.9))
            T.put(f, name, T.fade(t, 4.6 + 1.1 * k, ease=0.4))
        K.wipe(f, self.level, T.smooth((t - 6.4) / 0.8))
        floor = self.BOX[1] + self.BOX[3]
        for k, (days, drop) in enumerate(zip(self.at, self.drops)):
            s = t - 7.1 - 0.5 * k
            r, c, colour, alpha = drop
            n = alpha.shape[0]
            T.put(f, (r, c, colour, alpha * np.clip(T.smooth(s / 0.6) * n - np.arange(n), 0, 1)[:, None, None]))
            x = round(self.place(days, 0)[0])
            tone = K.OURS if k == 0 else "#ffb062"
            T.put(
                f,
                K.words(
                    f"{days:.1f} days",
                    x + (-14 if k == 0 else 14),
                    round(floor) - 62,
                    20,
                    tone,
                    True,
                    "right" if k == 0 else "left",
                ),
                T.fade(s, 0.5, ease=0.3),
            )
        return f


class Moving:
    """Left the storm stays and its swell travels, right the storm itself travels. The heights at A and B look the same."""

    HALF, WINDOW = 562, (200, 244, -58, -26.8)
    A, B = (209.0, -45.5), (235.0, -40.5)
    LEAVE, ARRIVE = 1.5, 5.3
    seconds = 9.8

    def __init__(self):
        self.lefts = (K.LEFT, K.RIGHT - self.HALF)
        self.map = [
            T.PacificMap((x / T.DPI, (K.TOP + 36) / T.DPI, self.HALF / T.DPI), window=self.WINDOW, ticks=False)
            for x in self.lefts
        ]
        self.tall = self.map[0].box[3] * T.DPI
        m = self.map[0].masks
        self.lon, self.lat = np.meshgrid(m.longitude.values, m.latitude.values)
        self.shrink = np.cos(np.radians(-43))
        self.way = np.array([(self.B[0] - self.A[0]) * self.shrink, self.B[1] - self.A[1]])
        self.length = np.hypot(*self.way)
        self.marks = [T.layer(lambda fig, m=m: self._marks(fig, m)) for m in self.map]
        self.t = np.arange(0, 7.6, 0.05)
        self.height = [[np.array([self.sea(k, t, *p) for t in self.t]) for p in (self.A, self.B)] for k in range(2)]
        self.rows = (K.TOP + 36 + self.tall + 74, K.TOP + 36 + self.tall + 236)
        self.curves = [[T.layer(lambda fig, k=k, j=j: self._curve(fig, k, j)) for j in range(2)] for k in range(2)]
        self.base = T.layer(self._base)
        self.joins = [T.layer(lambda fig, k=k: self._join(fig, k)) for k in range(2)]
        self.star = {}

    TALL, END = 84, 7.6

    def sea(self, k, t, lon, lat):
        """Height of the waves at a place (or on the grid) at time t, in the left or the right panel. A drawing."""
        dx, dy = (np.asarray(lon) - self.A[0]) * self.shrink, np.asarray(lat) - self.A[1]
        share = np.clip((t - self.LEAVE) / (self.ARRIVE - self.LEAVE), -1, 1.5)
        rise = T.smooth(t / self.LEAVE)
        if k == 1:  # the storm moves with its waves
            s = np.clip(share, 0, 1.0)
            px, py = self.way * s
            gone = 1 - T.smooth((t - self.ARRIVE) / 1.6)
            return rise * gone * np.exp(-0.5 * ((dx - px) ** 2 + (dy - py) ** 2) / 2.7**2)
        calm = 1 - T.smooth((t - self.LEAVE) / 1.5)
        storm = rise * calm * np.exp(-0.5 * (dx**2 + dy**2) / 2.7**2)
        if share <= 0:
            return storm
        r = np.hypot(dx, dy)
        along = (dx * self.way[0] + dy * self.way[1]) / (np.maximum(r, 0.3) * self.length)
        fan = T.smooth((along - 0.62) / 0.33)
        front = share * self.length
        waves = sum(w * np.exp(-0.5 * ((r - front + d) / 1.05) ** 2) for d, w in ((0, 0.95), (3.4, 0.55), (6.8, 0.28)))
        return np.maximum(storm, fan * waves * (r > 0.8))

    def _marks(self, fig, m):
        for (lon, lat), colour, name in ((self.A, K.CELL_A, "A"), (self.B, K.CELL_B, "B")):
            x, y = m.place(lon, lat)
            K.hexagon(fig, x, y, colour, 16)
            T.slide_axes(fig).text(
                x,
                y + 26,
                name,
                ha="center",
                va="top",
                fontsize=16,
                fontweight="bold",
                color="white",
                path_effects=F.halo(3.4),
            )

    def _box(self, fig, k, j):
        ax = K.axes(fig, self.lefts[k] + 92, self.rows[j], self.HALF - 92, self.TALL)
        ax.set_xlim(0, self.END)
        ax.set_ylim(0, 1.12)
        ax.axis("off")
        return ax

    def _curve(self, fig, k, j):
        ax = self._box(fig, k, j)
        K.low_poly_area(ax, self.t, np.maximum(self.height[k][j], 0.02), T.AMOUNT, np.linspace(0, 1.15, 9), rows=4)
        ax.plot(self.t, self.height[k][j], color=T.INK, lw=2)

    def _base(self, fig):
        ax = T.slide_axes(fig)
        for x, name in zip(self.lefts, ("The swell travels", "The storm travels")):
            ax.text(x, K.TOP + 22, name, va="baseline", fontsize=16, fontweight="bold", color=T.INK)
            for y, words, colour in zip(self.rows, ("at A", "at B"), ("#ffb062", "#7fcbf7")):
                ax.text(x, y + self.TALL - 2, words, va="baseline", fontsize=15, fontweight="bold", color=colour)
                ax.plot([x + 92, x + self.HALF], [y + self.TALL] * 2, color=F.GREY, lw=1)
            ax.text(
                x + self.HALF, self.rows[1] + self.TALL + 12, "time", ha="right", va="top", fontsize=12.5, color=T.SOFT
            )

    def peak(self, k, j):
        i = int(np.argmax(self.height[k][j]))
        x = self.lefts[k] + 92 + (self.HALF - 92) * self.t[i] / self.END
        return x, self.rows[j] + self.TALL * (1 - self.height[k][j][i] / 1.12), self.t[i]

    def _join(self, fig, k):
        (x0, y0, _), (x1, y1, _) = self.peak(k, 0), self.peak(k, 1)
        s = np.linspace(0.07, 0.93, 40)
        T.draw_arrow(fig, x0 + (x1 - x0) * s, y0 + (y1 - y0) * s, T.INK, 3, 16, 0)

    def frame(self, t):
        f = T.blank()
        T.put(f, self.base)
        for k, m in enumerate(self.map):
            h = self.sea(k, min(t, self.t[-1]), self.lon, self.lat)
            shade, around = m.shade(5.0 * h, phase=1.8 * min(t, 7.6), relief=0.8, ripple=0.6)
            mean = 0.5 * h.ravel().repeat(2) + 0.5 * (around / 5.0)[m.triangles].mean(1)
            m.sea(f, T.AMOUNT(np.clip(0.07 + 0.93 * mean, 0, 1))[:, :3] * shade[:, None])
            T.put(f, m.land)
            T.put(f, self.marks[k])
            share = 0.0 if k == 0 else float(np.clip((t - self.LEAVE) / (self.ARRIVE - self.LEAVE), 0, 1))
            seen = T.fade(t, 0.3) * (
                1 - T.fade(t, self.LEAVE + 0.2, ease=1.2) if k == 0 else 1 - T.fade(t, self.ARRIVE + 0.6, ease=1.2)
            )
            x, y = m.place(self.A[0] + share * (self.B[0] - self.A[0]), self.A[1] + share * (self.B[1] - self.A[1]))
            if seen > 0.003:
                key = (round(x, 1), round(y, 1))
                if key not in self.star:
                    self.star[key] = T.layer(
                        lambda fig, x=x, y=y: T.slide_axes(fig).plot(
                            x, y - 34, marker=(8, 1, 0), ms=25, mfc=T.STORM, mec="#5e1408", mew=1.7
                        )
                    )
                T.put(f, self.star[key], seen)
            for j in range(2):
                K.wipe(f, self.curves[k][j], float(np.clip(t / self.END, 0, 1)))
                x, y, when = self.peak(k, j)
                K.dot(f, x, y, 9, (K.CELL_A, K.CELL_B)[j], T.fade(t, when + 0.15, ease=0.25), "white", 2.4)
            r, c, colour, alpha = self.joins[k]
            n = alpha.shape[1]
            T.put(f, (r, c, colour, alpha * np.clip(T.smooth((t - 6.6) / 1.3) * n - np.arange(n), 0, 1)[None, :, None]))
        return f


class Constants:
    """The sources of Hawaii in 13 networks, and the main side of every coast in each of them."""

    NAMES = {
        "constants of the report, built again": "our network",
        "90th percentile": "highest 10%, not 5%",
        "97th percentile": "highest 3%",
        "period limit 8 s": "period from 8 s, not 10 s",
        "period limit 12 s": "period from 12 s",
        "gap of 12 h": "gap of 12 h, not 24 h",
        "gap of 48 h": "gap of 48 h",
        "direction within 30 degrees": "direction within 30°, not 45°",
        "direction within 60 degrees": "direction within 60°",
        "speed 500 to 1,700 km per day": "speed 500 to 1,700 km a day",
        "speed of 12 to 25 s swell": "speed of 12 to 25 s swell",
        "no land on the path": "no land on the way",
        "500 km of land on the path": "500 km of land on the way",
    }
    COLUMNS = (
        ("Hawaii", "Hawaii (north shore)"),
        ("California", "California"),
        ("Chile", "central Chile"),
        ("Australia", "eastern Australia"),
    )
    ANGLE = {"NW": 315, "W": 270, "SW": 225, "S": 180, "N": 0}
    ROW, FIRST = 54, K.TOP + 88
    seconds = 6.2
    slow = 2.1

    def __init__(self):
        d = pd.read_csv(T.ROOT / "results/06b_sensitivity.csv")
        self.rows = []
        for variant, name in self.NAMES.items():
            v = d[d.variant == variant].set_index("coast")
            self.rows.append(
                (name, int(v.coast_sources["Hawaii (north shore)"]), [v.coast_sector[c] for _, c in self.COLUMNS])
            )
        counts = [r[1] for r in self.rows]
        print(len(self.rows), "networks,", min(counts), "to", max(counts), {tuple(r[2]) for r in self.rows})
        self.base = T.layer(self._base)
        self.lines = [T.layer(lambda fig, k=k: self._row(fig, k)) for k in range(len(self.rows))]

    def x(self, n):
        return K.LEFT + 380 + 270 * n / 300

    def side(self, k):
        return K.LEFT + 795 + 101 * k

    def _base(self, fig):
        ax = T.slide_axes(fig)
        ax.text(self.x(0), K.TOP + 14, "sources of Hawaii", va="center", fontsize=14, fontweight="bold", color=T.INK)
        ax.text(
            self.side(0) - 34,
            K.TOP + 14,
            "main side of every coast",
            va="center",
            fontsize=14,
            fontweight="bold",
            color=T.INK,
        )
        for k, (name, _) in enumerate(self.COLUMNS):
            ax.text(self.side(k), K.TOP + 50, name, ha="center", va="center", fontsize=12, color=T.SOFT)
        bottom = self.FIRST + self.ROW * (len(self.rows) - 0.5)
        ax.plot([self.x(247)] * 2, [self.FIRST - 20, bottom], color=K.OURS, lw=1.6, ls=(0, (4, 3)), alpha=0.6)

    def _row(self, fig, k):
        name, n, sides = self.rows[k]
        ax = T.slide_axes(fig)
        y = self.FIRST + self.ROW * k
        ax.text(
            K.LEFT,
            y,
            name,
            va="center",
            fontsize=14,
            fontweight="bold" if k == 0 else "normal",
            color=K.OURS if k == 0 else T.SOFT,
        )
        for j, side in enumerate(sides):
            a = np.radians(self.ANGLE[side])
            dx, dy = np.sin(a), -np.cos(a)
            s = np.linspace(1, -1, 20)
            x = self.side(j)
            T.draw_arrow(fig, x + 14 * dx * s, y + 14 * dy * s, K.OURS if k == 0 else "#93a9c0", 4, 15, 0)

    def frame(self, t):
        f = T.blank()
        T.put(f, self.base)
        for k, (_, n, _) in enumerate(self.rows):
            s = t - 0.4 - 0.3 * k
            T.put(f, self.lines[k], T.fade(s, 0, ease=0.35))
            y = self.FIRST + self.ROW * k
            grow = T.smooth(s / 0.6)
            colour = K.OURS if k == 0 else "#93a9c0"
            K.bar(f, self.x(0), y - 11, self.x(n * grow), y + 11, colour, 0.9)
            if s > 0:
                T.put(
                    f,
                    K.words(f"{n * grow:.0f}", round(self.x(300)) + 12, y - 16, 14.5, colour, True),
                    T.fade(s, 0.1, ease=0.3),
                )
        return f


class Australia:
    """South-west swell passes south of Tasmania. Then every cell gets the colour of its number of sources."""

    WINDOW = (134, 188, -59, -20.7)
    LEVELS = np.arange(0, 361, 45)
    seconds = 11.0
    pace = [(4.2, 2.0), (seconds, 1.15)]  # the arrows draw themselves slowly
    WAYS = (
        ((134, -50.5), (152, -47), (163, -38), (168, -29)),
        ((135, -55), (156, -52.5), (166, -45), (171.0, -35)),
        ((143, -57.6), (164, -56.5), (178, -51), (187, -43)),
    )

    def __init__(self):
        self.map = T.PacificMap(window=self.WINDOW, ticks=False, land_scale=0.6)
        edges, nodes = W.load_network()
        tested = nodes.tested.to_numpy(bool)
        self.n = np.where(tested, np.bincount(edges.target, minlength=len(nodes)), np.nan)
        lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()

        def at(la, lo):
            return int(self.n[np.flatnonzero((lat == la) & (lon == lo))[0]])

        self.spots = [
            ("23", 152, -34, "at the coast"),
            ("170 to 230", 163.4, -34, "in the open sea"),
            ("about 60", 179.4, -34, "behind New Zealand"),
        ]
        print(
            "coast",
            at(-34, 152),
            "open",
            [at(-34, v) for v in range(160, 173, 2)],
            "behind",
            [at(-34, v) for v in (176, 178, 180)],
        )
        grid = F.node_grid(self.map.masks, self.n)
        step = np.clip(np.digitize(np.nan_to_num(grid), self.LEVELS) - 1, 0, 7)
        other = np.where((self.map.masks.node.values == 1)[..., None], to_rgb(T.NO_LINKS), to_rgb(T.NOT_NODES))
        self.colour = (
            np.where(np.isfinite(grid)[..., None], T.AMOUNT(np.linspace(0.02, 1, 8))[:, :3][step], other)
            .reshape(-1, 3)
            .repeat(2, 0)
        )
        self.step = np.where(np.isfinite(grid), step, 0)
        self.ways = []
        for p in self.WAYS:
            p0, p1, p2, p3 = (np.array(v, float) for v in p)
            s = np.linspace(0, 1, 300)[:, None]
            q = (1 - s) ** 3 * p0 + 3 * s * (1 - s) ** 2 * p1 + 3 * s**2 * (1 - s) * p2 + s**3 * p3
            x, y = self.map.place(*q.T)
            self.ways.append((x, y, np.append(0, np.hypot(np.diff(x), np.diff(y)).cumsum())))
        self.done = T.layer(lambda fig: self._arrows(fig, 1))
        self.coast = T.layer(self._coast)
        self.sheltered = T.layer(self._shelter)
        self.words = [T.layer(lambda fig, s=s: self._spot(fig, *s)) for s in self.spots]
        self.names = T.layer(self._names)

    def _arrows(self, fig, share):
        for x, y, length in self.ways:
            tip = share * length[-1]
            n = int(np.searchsorted(length, tip))
            if tip > 14:
                T.draw_arrow(
                    fig,
                    np.append(x[:n], np.interp(tip, length, x)),
                    np.append(y[:n], np.interp(tip, length, y)),
                    "#ffffff",
                    6,
                    27,
                    3.4,
                )

    def _coast(self, fig):
        x, y = self.map.place(152, -34)
        K.hexagon(fig, x, y, coasts.COAST, 16, "#a3271a", 2.4)

    def _shelter(self, fig):
        x, y = self.map.place(150.4, -31.0)
        T.slide_axes(fig).text(
            x,
            y,
            "sheltered coast",
            ha="right",
            va="center",
            fontsize=17,
            fontweight="bold",
            color="white",
            path_effects=F.halo(3.8),
        )

    def _names(self, fig):
        ax = T.slide_axes(fig)
        for lon, lat, name in ((146.6, -42.2, "Tasmania"), (170.6, -43.9, "New\nZealand"), (142, -28, "Australia")):
            ax.text(
                *self.map.place(lon, lat),
                name,
                ha="center",
                va="center",
                fontsize=13,
                color="white",
                path_effects=F.halo(3),
            )

    def _spot(self, fig, number, lon, lat, words):
        x, y = self.map.place(lon, lat)
        ax = T.slide_axes(fig)
        if number == "23":
            ax.text(
                x - 26,
                y + 2,
                number,
                ha="right",
                va="center",
                fontsize=25,
                fontweight="bold",
                color="white",
                path_effects=F.halo(4.2),
            )
            ax.text(
                x - 26, y + 36, words, ha="right", va="center", fontsize=13.5, color="white", path_effects=F.halo(3.2)
            )
        else:
            ax.text(
                x,
                y - 14,
                number,
                ha="center",
                va="center",
                fontsize=25,
                fontweight="bold",
                color="white",
                path_effects=F.halo(4.2),
            )
            ax.text(x, y + 24, words, ha="center", va="center", fontsize=13.5, color="white", path_effects=F.halo(3.2))

    def frame(self, t):
        shown = T.fade(t, 5.0, ease=1.2)
        shade, _ = self.map.shade(self.step * shown, phase=1.8 * min(t, 6), relief=0.6, ripple=0.9 * (1 - shown) + 0.25)
        colour = (1 - shown) * np.array(to_rgb("#143a63")) + shown * self.colour
        f = self.map.sea(T.blank(), colour * shade[:, None] * (1 + 0.08 * shown))
        T.put(f, self.map.land)
        T.put(f, self.names)
        share = float(np.clip((t - 0.6) / 3.0, 0, 1))
        if share > 0:
            T.put(
                f,
                self.done if share == 1 else T.layer(lambda fig: self._arrows(fig, share)),
                1 - T.fade(t, 5.0, ease=0.8),
            )
        T.put(f, self.coast)
        T.put(f, self.sheltered, T.fade(t, 3.3) * (1 - T.fade(t, 5.6, ease=0.5)))
        for k, w in enumerate(self.words):
            T.put(f, w, T.fade(t, 6.3 + 0.7 * k))
        return f
