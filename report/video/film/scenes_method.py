"""
The scenes from the storm to the sinks:

  storm, title, nodes, event, edge, chance, filters, sources, sinks

The numbers and the drawings come from `storm.py`, `content.py` and `method.py`.
Here are the ground that fills the picture, the order in time and the words on
the map.
"""

import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb

import cinema as C
import stage as T
from cinema import SOUTH, Scene, World
from stage import F
import kit as K
import content
import method
import storm
from src import lowpoly, network as W
from src.geo import great_circle

A, B = method.A, method.B
NEAR_A = (171.0, 227.0, 11.8, 43.3)  # cell A and Hawaii
WAY = (170.4, 170.4 + 49.05 * 16 / 9, -5.65, 43.4)  # the way from A to B, with free sea on the right and below


class Storm(Scene):
    """The storm of July 2022 by wave height or by period. It waits when the storm is at its highest, and at both coasts."""

    name, window, look = "storm", SOUTH, "height"
    LEGEND = "Wave height (m)", (0, 2.5, 3.5, 6, 14)

    def __init__(self):
        World.KIND, World.WINDOW = "time", SOUTH
        self.film = storm.Storm(self.look, box=None, size=1.35)
        World.KIND, World.WINDOW = "full", C.FULL
        name, labels = self.LEGEND
        self.scale = C.legend(name, self.film.scale, self.film.levels, labels)
        x, y = self.film.map.place(*storm.STORM)
        self.high = C.number("14 m", "highest waves", x - 58, y - 118, "right")
        self.prepare()
        self.stops = self.clock.stops
        self.reached = {n: self.clock.when(storm.second(when) - 0.02) for n, when in storm.ARRIVAL.items()}
        self.begins = self.clock.when(storm.second(storm.STORM_BEGINS) - 0.6)

    def prepare(self):
        at = [storm.second(v) for v in (storm.STORM_TIME, storm.ARRIVAL["Hawaii"], storm.ARRIVAL["California"])]
        self.clock = C.Clock([(at[0], 1.1, 1.2), (at[1], 1.0, 2.6), (at[2] + 0.5, 1.0, 2.8)])
        self.highest = self.clock.when(at[0] - 0.3), self.stops_at(0)

    def stops_at(self, k):
        return self.clock.stops[k]

    def ground(self, t, phase):
        s = self.film
        step = min(self.clock(t) / storm.SECONDS_PER_DAY * 4, (storm.END - storm.START) / pd.Timedelta("6h"))
        i = int(step)
        v = s.values[i] + (step - i) * (s.values[min(i + 1, len(s.values) - 1)] - s.values[i])
        shade, around = s.map.shade(v, phase=1.6 * phase, relief=s.relief, ripple=0.7)
        mean = 0.5 * np.repeat(v.ravel(), 2) + 0.5 * around[s.map.triangles].mean(axis=1)
        place = np.interp(mean, s.levels, np.linspace(0, 1, len(s.levels)))
        return T.put(s.map.sea(T.blank(), s.scale(place)[:, :3] * shade[:, None]), s.map.land)

    def over(self, f, t):
        s = self.film
        now = min(storm.START + pd.Timedelta(days=self.clock(t) / storm.SECONDS_PER_DAY), storm.END)
        if self.highest:
            C.rise(f, self.high, t - self.highest[0], gone=T.fade(t, self.highest[1] + 0.8, ease=0.8))
        if now > storm.STORM_BEGINS:
            T.put(f, s._arrows(now))
        T.put(f, s.star, T.fade(t, self.begins))
        for name, when in self.reached.items():
            off, on = s.coasts[name]
            lit = T.fade(t, when)
            T.put(f, off, 1 - lit)
            T.put(f, on, lit)
            for wave in range(2):
                age = (t - when - 0.8 * wave) / 1.6
                if 0 <= age < 1:
                    T.put(f, s.rings[name][int(age * 24)], 1 - age)
        T.put(f, self.scale)
        moments = self.clock.when(storm.second(storm.STORM_TIME) - 0.02), *self.reached.values()
        s.timeline.draw(f, storm.share(now), f"{now.day} {now:%B %Y}", [T.fade(t, v, ease=0.4) for v in moments])
        return f

    def begin(self, f, t):
        return f * float(T.smooth(t / 1.4)) if t < 1.4 else f  # the film opens from black


class Title(Scene):
    """The same storm by period, half dark, with the question."""

    name, stops, window = "title", (1.2, 3.6), SOUTH

    def __init__(self):
        self.map = World(window=SOUTH, kind="time")
        _, self.look, self.levels, _, self.relief = storm.LOOKS["period"]
        times, values = storm.load("pp1d")
        self.v = values[list(times).index(pd.Timestamp("2022-07-16 18:00"))]
        y, x = np.mgrid[0 : C.S * C.H, 0 : C.S * C.W].astype(np.float32) / C.S
        self.dim = (0.36 + 0.5 * C.ramp(x - 0.12 * y, 560, 1250)).astype(np.float32)[..., None]
        self.lines = [
            C.words(
                (("Where do the", 66, "#ffffff", True), ("waves come from?", 66, "#ffffff", True)),
                110,
                420,
                cloud=False,
            ),
            C.words(
                (("A network of swell in the Pacific, 2005 to 2025", 24, "#ffd9a8", False),), 112, 640, cloud=False
            ),
            C.words(
                (
                    ("Simone Martinecz   Titouan Bregnard   Elia Aeberhard   Ali Elborady", 17, "#ffffff", False),
                    ("Network Science HS26, final project", 17, "#c6d6e6", False),
                ),
                112,
                935,
                cloud=False,
            ),
        ]

    def ground(self, t, phase):
        shade, around = self.map.shade(self.v, phase=1.6 * phase, relief=self.relief)
        mean = 0.5 * np.repeat(self.v.ravel(), 2) + 0.5 * around[self.map.triangles].mean(axis=1)
        place = np.interp(mean, self.levels, np.linspace(0, 1, len(self.levels)))
        f = T.put(self.map.sea(T.blank(), self.look(place)[:, :3] * shade[:, None]), self.map.land)
        return f * self.dim + C.DARK * (1 - self.dim)

    def over(self, f, t):
        for item, start in zip(self.lines, (0.2, 1.5, 2.4)):
            C.rise(f, item, t - start)
        return f


class Nodes(Scene):
    """The sea runs through the days, stands still, splits into cells, and the cells of the open Pacific become nodes."""

    name = "nodes"
    RUN, GRID, FLAT, DOTS = 12.5, 13.3, 16.2, 19.2
    stops = RUN + 0.1, 15.9, DOTS + 4.6, DOTS + 7.6
    tags = (0.3, RUN, "Data"), (GRID + 0.9, np.inf, "Nodes")

    def __init__(self):
        n = self.film = content.Nodes()
        self.map = n.map
        with xr.open_dataset(T.ROOT / "data/era5_pacific/era5_swell_2022.nc") as d:
            self.days = np.stack(
                [storm.filled(v) for v in d.swh.sel(valid_time=slice("2022-07-20", "2022-07-31")).load().values]
            )
        x, y = 890, 500
        self.facts = [
            (
                C.number(
                    "ERA5", "swell height, period and direction\nevery six hours, 2005 to 2025", x, y, "center", 52
                ),
                0.6,
                self.RUN + 0.3,
            ),
            (
                C.number("2° cells", "about 220 km wide at the equator", x, y, "center", 52),
                self.GRID + 1.1,
                self.FLAT - 0.1,
            ),
            (C.number("4,136 nodes", "the cells of the open Pacific", x, y, "center", 52), self.DOTS + 3.2, np.inf),
        ]
        s = pd.read_csv(T.ROOT / "results/03_buoy_stations.csv")
        s = s[s.validation == 1]
        print(len(s), "buoys")
        self.buoys = T.layer(
            lambda fig: [
                K.hexagon(fig, *n.map.place(v.node_lon % 360, v.node_lat), "#ffd84d", 16, "#a3271a", 2.2)
                for v in s.itertuples()
            ]
        )
        self.kept = C.words(
            ((f"{len(s)} buoys", 34, "#ffd84d", True), ("kept for a test at the end", 17, "#eef5fb", False)),
            640,
            232,
            "center",
        )

    def ground(self, t, phase):
        n = self.film
        run = min(t, self.RUN) / self.RUN
        step = 30 * (run - run**3 / 3)  # slower and slower, then still
        i = int(step)
        height = self.days[i] + (step - i) * (self.days[i + 1] - self.days[i])
        a, b = T.fade(t, self.GRID, ease=1.4), T.fade(t, self.FLAT, ease=1.6)
        shade, around = self.map.shade(height, phase=1.6 * phase, relief=1 - a, ripple=0.4 + 0.9 * a)
        mean = 0.5 * np.repeat(height.ravel(), 2) + 0.5 * around[self.map.triangles].mean(axis=1)
        places = np.linspace(0, 1, len(n.levels))
        wave = n.scale(np.interp(mean, n.levels, places))[:, :3]
        cell = n.scale(np.interp(height.ravel(), n.levels, places))[:, :3].repeat(2, 0)
        colour = (1 - b) * ((1 - a) * wave + a * cell) + b * n.flat.repeat(2, 0)
        shade = (1 - 0.6 * a) * shade + 0.6 * a * (1.0 + 0.03 * self.map.grain)
        f = self.map.sea(T.blank(), colour * shade[:, None])
        T.put(f, n.grid, 0.6 * T.fade(t, self.GRID, ease=1.6) * (1 - 0.8 * T.fade(t, self.DOTS, ease=1.5)))
        rows, cols, colours, alpha = n.dots
        x = np.linspace(0, 1, alpha.shape[1])[None, :, None]
        T.put(f, (rows, cols, colours, alpha * T.smooth((t - self.DOTS - 2.8 * x) / 0.8)))
        return T.put(f, self.map.land)

    def over(self, f, t):
        T.put(f, self.film.names, T.fade(t, self.FLAT + 0.6, self.DOTS + 0.4))
        for item, start, end in self.facts:
            C.rise(f, item, t - start, gone=T.fade(t, end, ease=0.6) if np.isfinite(end) else 0)
        T.put(f, self.buoys, T.fade(t, self.stops[2] + 0.2, ease=0.7))
        return C.rise(f, self.kept, t - self.stops[2] - 0.5)


def on_ground(film, f, t):
    """Draw a film of the slides that has no map of its own over a given ground."""
    blank, T.blank = T.blank, lambda: f
    try:
        return film.frame(t)
    finally:
        T.blank = blank


class EventChart(method.Event):
    BOX = (150, 150, 1360, 650)


class Event(Scene):
    """The camera goes to cell A. The map turns dark and the swell of one month draws itself on it."""

    name, window, move = "event", NEAR_A, 3.4
    DIM, START = 0.2, 1.2
    PACE = ((4.8, 2.6), (11.5, 1.8))
    tags = ((1.0, np.inf, "Events"),)

    def __init__(self):
        self.map = World(window=NEAR_A, land_scale=0.35, kind="near")
        self.chart = EventChart()
        self.film_time = np.append(0, [v for v, _ in self.PACE])
        self.real_time = np.append(0, np.cumsum(np.diff(self.film_time) * [v for _, v in self.PACE]))
        curve, line, peaks = (
            self.START + float(np.interp(v, self.film_time, self.real_time)) for v in (4.8, 6.56, 9.5)
        )
        self.stops = 0.0, curve, line, peaks, peaks + 1.2
        self.at = self.map.place(float(method.NODES.longitude[A]), float(method.NODES.latitude[A]))

        def mark(fig):
            K.hexagon(fig, *self.at, K.CELL_A, 30, width=3.4)
            T.slide_axes(fig).text(
                self.at[0] + 40,
                self.at[1],
                "cell A",
                ha="left",
                va="center",
                fontsize=28,
                fontweight="bold",
                color="white",
                path_effects=F.halo(4),
            )

        self.mark = T.layer(mark)
        self.card = C.card("When does large\nswell arrive?", y=860)
        self.sum = C.number("1.4 million", "events in all cells\nand 21 years", 1600, 330, size=30, below=15)

    def ground(self, t, phase):
        f = T.put(self.map.sea(T.blank(), C.calm(self.map, 1.6 * phase, to_rgb("#17457a"))), self.map.land)
        dim = 0.74 * T.fade(t, self.DIM, ease=1.2)
        return f * (1 - dim) + C.DARK * dim

    def wide(self):
        """The whole Pacific without the nodes: many small dots flicker when the camera moves over them."""
        m = World()
        return T.put(m.sea(T.blank(), C.calm(m, 0.0, to_rgb("#17457a"))), m.land)

    def opening(self, f, t):
        return C.show_card(T.put(f, self.mark, T.fade(t, -0.9, ease=0.6)), self.card, t)

    def over(self, f, t):
        C.show_card(f, self.card, t)
        T.put(f, self.mark, 1 - T.fade(t, self.DIM, ease=0.8))
        if t > self.START - 0.8:
            before = f.copy() if t < self.START else None
            on_ground(self.chart, f, float(np.interp(t - self.START, self.real_time, self.film_time)))
            if before is not None:
                a = T.fade(t, self.START - 0.8, ease=0.8)
                f = before * (1 - a) + f * a
        return C.rise(f, self.sum, t - self.stops[3] - 0.2)


class EdgeChart(method.Edge):
    """The charts of the slide on a map from edge to edge."""

    MAP, WIDE = WAY, 1920
    BAR = (150, 770, 1360, 200)

    def _shown(self, fig):
        left, top, width, tall = self.BAR
        x = left + width * 1.75 / 10.2 + 52
        ax = T.slide_axes(fig)
        ax.text(x, top + 6, "42 hours", va="top", fontsize=22, fontweight="bold", color=K.OURS)
        ax.text(x, top + 52, f"{self.sum} matches", va="top", fontsize=15, color=T.SOFT)

    def weight(self, fig):
        """The arrow of the edge from A to B, and how its weight is made."""
        x, y = self.path_px
        length = np.append(0, np.hypot(np.diff(x), np.diff(y)).cumsum())
        keep = (length <= length[-1] - 32) & (length >= 30)
        T.draw_arrow(fig, x[keep], y[keep], T.FLOW, 8, 34, 4)

    def sums(self, fig):
        left, top, width, tall = self.BAR
        ax = T.slide_axes(fig)
        ax.text(left + 0.46 * width, top + 6, "weight q = 0.30", va="top", fontsize=22, fontweight="bold", color=T.FLOW)
        ax.text(
            left + 0.46 * width,
            top + 54,
            f"{self.sum} matches / √({self.n[0]} events at A × {self.n[1]} events at B)",
            va="top",
            fontsize=15,
            color=T.SOFT,
        )

    boxes = property(lambda self: {A: (1010, 120, 500, 170), B: (1010, 375, 500, 170)}, lambda self, value: None)

    def _marks(self, fig):
        for k, colour, name, dx, dy in ((A, K.CELL_A, "A", -30, 0), (B, K.CELL_B, "B  Hawaii", 34, 0)):
            x, y = self.map.place(*self.at[k])
            K.hexagon(fig, x, y, colour, 26, width=3)
            T.slide_axes(fig).text(
                x + dx,
                y + dy,
                name,
                ha="right" if dx < 0 else "left",
                va="center",
                fontsize=24,
                fontweight="bold",
                color="white",
                path_effects=F.halo(4),
            )


class Edge(Scene):
    """The camera moves back. Pulses run from A to B, and the delays of 21 years are counted below."""

    name, window = "edge", WAY
    PACE, START = ((1.8, 2.8), (method.Edge.seconds, 1.8)), 0.4

    def __init__(self):
        left, top = K.LEFT, K.TOP
        K.LEFT, K.TOP, World.KIND = 0, 0, "near"
        e = self.film = EdgeChart()
        K.LEFT, K.TOP, World.KIND = left, top, "full"
        self.inside = np.append(0, [v for v, _ in self.PACE])
        self.real = np.append(0, np.cumsum(np.diff(self.inside) * [v for _, v in self.PACE]))
        pulses, bars = (self.START + float(np.interp(v, self.inside, self.real)) for v in (e.BARS - 0.52, e.BARS + 3.1))
        self.stops = 0.0, pulses, bars, bars + 2.4
        self.tags = (1.2, bars, "Travel time"), (bars + 0.6, np.inf, "Directed edge with a weight")
        self.arrow = T.threads(T.layer(e.weight), *e.path_px)
        self.sums = T.layer(e.sums)
        self.card = C.card("Does B\nfollow A?", y=860)
        y, x = np.mgrid[0 : C.S * C.H, 0 : C.S * C.W].astype(np.float32) / C.S
        self.right = (0.82 * C.ramp(x, 780, 1050)).astype(np.float32)[..., None]
        self.below = (0.82 * C.ramp(y, 560, 740)).astype(np.float32)[..., None]
        px, py = e.path_px
        self.far = C.words((("2,100 km", 22, "#ffffff", True),), round(px[100]) - 40, round(py[100]) + 46, "right")

    def ground(self, t, phase):
        e, t = self.film, float(np.interp(t - self.START, self.real, self.inside))
        height = np.zeros(e.lon.shape)
        for k in range(4):
            s = (t - e.FIRST - k * e.EACH) / 0.95
            if 0 < s < 1:
                height += e.pulse(s) * T.smooth(min(s, 1 - s) / 0.12)
        shade, around = e.map.shade(4.6 * height, phase=1.6 * phase, relief=0.8, ripple=0.9)
        mean = 0.5 * height.ravel().repeat(2) + 0.5 * (around / 4.6)[e.map.triangles].mean(1)
        f = T.put(e.map.sea(T.blank(), T.AMOUNT(np.clip(0.14 + 0.84 * mean, 0, 1))[:, :3] * shade[:, None]), e.map.land)
        dim = 1 - (1 - self.right * T.fade(t, 0.0, ease=0.25)) * (1 - self.below * T.fade(t, e.BARS - 0.8, ease=0.6))
        return f * (1 - dim) + C.DARK * dim

    def opening(self, f, t):
        return C.show_card(T.put(f, self.film.marks, T.fade(t, -0.9, ease=0.6)), self.card, t)

    def over(self, f, t):
        C.show_card(f, self.card, t)
        e, real, t = self.film, t - self.START, float(np.interp(t - self.START, self.real, self.inside))
        since = real + self.START - self.stops[2]
        T.grow(f, self.arrow, T.smooth((since - 0.2) / 1.2))
        T.put(f, e.marks)
        C.rise(f, self.far, real - 1.2)
        T.put(f, self.sums, T.fade(since, 1.2, ease=0.6))
        show = T.fade(real, 0.6, ease=0.8)
        for k in (A, B):
            K.wipe(f, e.fill[k], T.smooth((t - 0.3) / 1.4))
        for k, (one, two) in enumerate(e.pairs):
            s = (t - e.FIRST - k * e.EACH) / 0.95
            if s <= 0:
                continue
            x, y = e.spot(A, one)
            K.dot(f, x, y, 9, K.CELL_A, T.smooth(s / 0.15), "white", 2.2)
            r, c, colour, alpha = e.joins[k]
            n = alpha.shape[0]
            T.put(f, (r, c, colour, alpha * np.clip(s * n * 1.02 - np.arange(n), 0, 1)[:, None, None]))
            x, y = e.spot(B, two)
            K.dot(f, x, y, 9, K.CELL_B, T.smooth((s - 0.9) / 0.12), "white", 2.2)
            last = k == 3
            T.put(
                f,
                K.words(
                    f"{(two - one) / pd.Timedelta('1h'):.0f} h",
                    round(x) + (-14 if last else 14),
                    round(y) - 36,
                    12,
                    T.INK,
                    True,
                    "right" if last else "left",
                ),
                T.fade(s, 0.95, ease=0.2),
            )
        for k in (A, B):
            T.put(f, e.chart[k], show)
        T.put(f, e.bar_axes, T.fade(t, e.BARS - 0.5))
        left, top, width, tall = e.BAR
        lit = T.fade(t, e.BARS + 2.5)
        for k, n in enumerate(e.counts, 1):
            up = T.smooth((t - e.BARS - 0.045 * k) / 0.5)
            x = left + width * k / 4 / 10.2
            colour = np.array(to_rgb("#7d93ab"))
            if k in (6, 7, 8):
                colour = (1 - lit) * colour + lit * np.array(to_rgb(K.OURS))
            K.bar(f, x - 13, top + tall * (1 - up * n / 50), x + 13, top + tall, colour)
        return T.put(f, e.shown, lit)


class ChanceChart(method.Chance):
    ROWS = (150, 160, 1360, 84)
    SCALE = (150, 520, 1360, 420)


class Chance(Scene):
    """The same place in the dark: the events of B slide by whole years."""

    name, window = "chance", WAY
    START, SLOW = 1.0, 1.8
    tags = ((0.6, np.inf, "Test against chance"),)

    def __init__(self):
        self.map = World(window=WAY, land_scale=0.35, kind="near")
        self.chart = ChanceChart()
        falls, lands = (self.START + self.SLOW * v for v in (self.chart.LAST + 0.08, self.chart.LAST + 1.35))
        self.stops = 0.0, falls, lands, lands + 3.4
        self.card = C.card("Or is it chance?")
        self.facts = [
            C.number("16 million", "pairs tested\nin this way", 1600, 300, size=30, below=15),
            C.number("2.2 million", "pass the test,\nby chance alone\nabout 16,000", 1600, 520, size=30, below=15),
        ]

    def ground(self, t, phase):
        f = T.put(self.map.sea(T.blank(), C.calm(self.map, 1.6 * phase, to_rgb("#17457a"))), self.map.land)
        return 0.2 * f + 0.8 * C.DARK

    def opening(self, f, t):
        return C.show_card(f, self.card, t)

    def over(self, f, t):
        C.show_card(f, self.card, t)
        if t < 0.3:
            return f
        before = f.copy() if t < self.START else None
        on_ground(self.chart, f, float(np.clip((t - self.START) / self.SLOW, 0, self.chart.seconds)))
        if before is not None:
            a = T.fade(t, 0.3, ease=self.START - 0.3)
            f = before * (1 - a) + f * a
        for k, item in enumerate(self.facts):
            C.rise(f, item, t - self.stops[2] - 0.2 - 2.2 * k)
        return f


class Filters(Scene):
    """Back to the whole Pacific: three links that fail, then the network behind them."""

    name, SLOW, START, move = "filters", 1.35, 0.2, 2.8

    def __init__(self):
        self.film = method.Filters()
        tests, web = (
            [self.START + self.SLOW * (2.95 + self.film.EACH * k) for k in range(3)],
            self.START + self.SLOW * (self.film.NETWORK + 3.4),
        )
        self.stops = 0.0, *tests, web + 1.4
        self.tags = (0.4, tests[2], "Filters"), (web - 2.0, np.inf, "Directed, weighted network")
        self.card = C.card("Is it really\nswell?")
        self.fact = C.number(
            "1.28 million edges", "each with a direction, a weight and a travel time", 1010, 790, "center", 44
        )
        self.key = C.edge_key(((K.TOWARDS, "towards the equator"), (K.AWAY, "all others")), y=70)

    def ground(self, t, phase):
        m, t = self.film, (t - self.START) / self.SLOW
        f = m.map.sea(T.blank(), C.calm(m.map, 1.6 * phase, to_rgb("#143a63")))
        T.put(f, m.dots, 0.8 * T.fade(t, m.NETWORK, ease=1.0))
        for g, web in enumerate(m.groups):
            T.put(f, web, 0.75 * T.fade(t, m.NETWORK + 0.6 + 0.22 * g, ease=0.7))
        return T.put(f, m.map.land)

    def opening(self, f, t):
        return C.show_card(f, self.card, t)

    def over(self, f, t):
        C.show_card(f, self.card, t)
        m, real, t = self.film, t, (t - self.START) / self.SLOW
        for *_, patch in m.links:
            T.put(f, patch, T.fade(t, m.NETWORK, ease=1.0))
        for k, (on, off, two, text, no, _) in enumerate(m.links):
            s = t - 0.4 - k * m.EACH
            if s <= 0:
                continue
            r, c, colour, alpha = on
            grey = T.fade(s, 1.9, ease=0.35)
            x, _ = m._way(m.CASES[k])
            n = np.arange(alpha.shape[1])
            wide = np.clip(T.smooth(s / 0.7) * alpha.shape[1] * 1.05 - (n if x[-1] > x[0] else n[::-1]), 0, 1)[
                None, :, None
            ]
            T.put(f, (r, c, colour, alpha * wide), 1 - grey)
            T.put(f, off, grey)
            T.put(f, two, T.fade(s, 0, ease=0.3))
            if k == 2:
                T.put(f, m.from_north, T.fade(s, 0.9, ease=0.4))
            T.put(f, no, grey)
            T.put(f, text, T.fade(s, 0.7, ease=0.35))
        T.put(f, self.key, T.fade(t, m.NETWORK + 1.0))
        return C.rise(f, self.fact, real - self.stops[-1] + 1.0)


class Strength:
    """The out-strength and the in-strength, as on the slides, and the edges in between."""

    def __init__(self):
        self.film = content.Flow()
        self.map = self.film.map

    def base(self, name, phase):
        ripple = self.map.shade(np.zeros(self.map.masks.node.shape), phase=1.6 * phase, ripple=0.8)[0]
        return self.film.colours[name] * (self.film.shades[name] * ripple / np.median(ripple))[:, None]

    def ring(self, name, share=0.05):
        """The border around the strongest cells, as a layer, and their latitudes."""
        s = self.film.strength[name]
        n = round(share * np.isfinite(s).sum())
        top = np.argsort(np.nan_to_num(s))[::-1][:n]
        lat = self.film.lat[top]
        print(name, n, "strongest cells between", lat.min(), "and", lat.max())
        mark = np.zeros(len(s))
        mark[top] = 1
        grid = np.nan_to_num(F.node_grid(self.map.masks, mark))
        lines = lowpoly.cell_borders(self.map.masks, grid)

        def draw(fig):
            ax = self.map.axes(fig)
            for colour, width in ((T.lowpoly.SHADOW, 6.0), ("#ffd84d", 3.2)):
                ax.add_collection(LineCollection(lines, colors=colour, linewidths=width, capstyle="round"))

        return T.layer(draw)


class Sources(Scene):
    """The network without the failed links, its largest out-degree, and then the map of its sources."""

    name = "sources"
    HUB, OUT = 2.2, 6.6
    stops = 1.4, 6.2, OUT + 2.6, OUT + 5.4
    tags = (0.2, stops[1], "Out-degree"), (OUT + 0.8, np.inf, "Out-strength")

    def __init__(self):
        self.s, self.web = Strength(), method.Filters()
        edges, _ = W.load_network()
        out = np.bincount(edges.source, minlength=len(self.web.lat))
        k = int(np.argmax(out))
        lat, lon = self.web.lat, self.web.lon
        print(
            "largest out-degree",
            out[k],
            "at",
            lat[k],
            lon[k],
            "mean",
            len(edges) / 3968,
            "ratio",
            out[k] / (len(edges) / 3968),
        )
        to = edges.target[edges.source == k].to_numpy()
        y, x = great_circle(np.full(len(to), lat[k]), np.full(len(to), lon[k]), lat[to], lon[to], np.linspace(0, 1, 30))
        m = self.s.map

        def lines(fig):
            ax = m.axes(fig)
            ax.add_collection(LineCollection(np.stack([x, y], -1), colors=T.FLOW, linewidths=0.55, alpha=0.5))
            ax.scatter(lon[to], lat[to], s=11, color="#ffd9a8", linewidths=0)

        self.fan = T.layer(lines)
        self.at = m.place(lon[k], lat[k])
        r, c = self.fan[:2]
        yy, xx = np.mgrid[r.start : r.stop, c.start : c.stop].astype(np.float32) / C.S
        self.away = np.hypot(xx - self.at[0], yy - self.at[1])[..., None]
        self.hub = T.layer(lambda fig: K.hexagon(fig, *self.at, "#ffd84d", 21, "#a3271a", 2.8))
        self.scale = C.legend("What a cell sends\nsum of q", T.AMOUNT, np.arange(0, 201, 25), (0, 50, 100, 150), 8)
        self.key = C.edge_key(((K.TOWARDS, "towards the equator"), (K.AWAY, "all others")), y=70)
        self.ring = self.s.ring("out")
        self.facts = [
            (C.number("322 edges", "leave a cell on average", 890, 330, "center", 48), 0.2, self.stops[0]),
            (
                C.number("no hubs", "the largest out-degree is only 3.6 times the mean", 890, 180, "center", 48),
                4.4,
                self.stops[1],
            ),
            (
                C.number("34° S to 56° S", "the strongest 5% of the sources", 1000, 690, "center", 40),
                self.stops[2] + 1.0,
                np.inf,
            ),
        ]

    def ground(self, t, phase):
        m = self.s.map
        comes, thin = T.fade(t, self.OUT, ease=1.4), T.fade(t, self.HUB - 0.6, ease=1.0)
        colour = (
            np.array(to_rgb("#143a63"))
            * (m.shade(np.zeros(m.masks.node.shape), phase=1.6 * phase, ripple=1.0)[0])[:, None]
        )
        f = m.sea(T.blank(), (1 - comes) * colour + comes * self.s.base("out", phase))
        web = self.web
        T.put(f, web.dots, 0.8 * (1 - 0.7 * thin) * (1 - comes))
        for g in web.groups:
            T.put(f, g, 0.75 * (1 - 0.92 * thin) * (1 - comes))
        if t > self.HUB:
            r, c, colour, alpha = self.fan
            reach = 1500 * ((t - self.HUB) / 2.6)
            T.put(f, (r, c, colour, alpha * np.clip((reach - self.away) / 90, 0, 1)), 1 - comes)
        return T.put(f, m.land)

    def over(self, f, t):
        T.put(f, self.key, 1 - T.fade(t, self.HUB - 0.6))
        T.put(f, self.hub, T.fade(t, self.HUB - 0.5, self.OUT + 0.5))
        T.put(f, self.scale, T.fade(t, self.OUT + 0.5))
        T.put(f, self.ring, T.fade(t, self.stops[2] + 0.2, ease=1.0))
        for item, start, end in self.facts:
            C.rise(f, item, t - start, gone=T.fade(t, end + 0.05, ease=0.6) if np.isfinite(end) else 0)
        return f


class Sinks(Scene):
    """The sources send out their edges, and the map of the sinks appears."""

    name, WAIT, SLOW, move = "sinks", 0.3, 1.6, 1.0

    def __init__(self):
        s = self.s = Strength()
        self.steps = s.film.seconds
        self.end = self.WAIT + self.SLOW * self.steps
        self.stops = self.end, self.end + 3.4
        self.tags = ((self.WAIT + self.SLOW * 1.8, np.inf, "In-strength"),)
        self.scales = [
            C.legend(v, T.AMOUNT, np.arange(0, 201, 25), (0, 50, 100, 150), 8)
            for v in ("What a cell sends\nsum of q", "What a cell receives\nsum of q")
        ]
        self.key = C.edge_key(((K.TOWARDS, "towards the equator"), (K.AWAY, "all others")))
        self.ring = s.ring("in")
        self.fact = C.number(
            "46% of the edges",
            "run from the mid-latitudes into the tropics,\n0.4% the other way",
            655,
            500,
            "center",
            44,
        )

    def ground(self, t, phase):
        s, t = self.s.film, (t - self.WAIT) / self.SLOW
        last = s.seconds - 1.8
        fades, comes = T.fade(t, 0.45, ease=1.35), T.fade(t, 1.8, ease=max(last - 1.5, 0.8) * 0.8)
        colour = (1 - fades) * self.s.base("out", phase) + fades * C.calm(s.map, 1.6 * phase)
        colour = (1 - comes) * colour + comes * self.s.base("in", phase)
        f = s.map.sea(T.blank(), colour)
        if s.LEAVE[0] < t < last + 0.75:
            T.put(f, T.layer(lambda fig: s._edges(fig, t)))
        return T.put(f, s.map.land)

    def over(self, f, t):
        change = T.fade(t, self.WAIT + self.SLOW * 1.8, ease=1.0)
        T.put(f, self.scales[0], T.fade(t, 0, ease=0.5) * (1 - change))
        T.put(f, self.scales[1], change)
        T.put(f, self.key, T.fade(t, self.WAIT + 0.8))
        T.put(f, self.ring, T.fade(t, self.end + 0.2, ease=1.0))
        return C.rise(f, self.fact, t - self.end - 1.2)
