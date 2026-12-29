"""
The scenes from the far sources to the end:

  again, period, far, bars, season, enso, swell, buoys, south, untested, answers, limits, last
"""

import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb

import change_data
import cinema as C
import coasts
import ending
import kit as K
import stage as T
import storm
from cinema import WIDE as OCEAN, Scene, World
from scenes_method import Storm
from scenes_network import LEFTS, WIDE, Coast, Dark, titles
from stage import F
from src import buoys as B
from src import elnino as E
from src import enso
from src.events import MIN_PERIOD
from src.geo import gc_km

INF = np.inf
GREY = "#c3d0dd"


# ---------------------------------------------------------------- the storm once more


class Again(Storm):
    """The storm by wave height, with the question why the network does not know it."""

    name = "again"
    BEGINS = pd.Timestamp("2022-07-10 00:00")

    def prepare(self):
        self.clock = C.Clock(
            [(storm.second(storm.ARRIVAL["California"]) + 0.5, 1.1, 0.8)], start=storm.second(self.BEGINS)
        )
        self.highest = None
        self.card = C.card("Where is\nour storm?")

    def __init__(self):
        super().__init__()
        self.stops = 0.0, *self.stops

    def begin(self, f, t):
        return f

    def over(self, f, t):
        return C.show_card(super().over(f, t), self.card, t)


class Period(Storm):
    """The same days by wave period."""

    name, look, LEGEND = "period", "period", ("Wave period (s)", (0, 12, 14, 16, 19))

    def prepare(self):
        self.clock = C.Clock(
            [(storm.second(storm.ARRIVAL["California"]) + 0.5, 1.1, 0.8)], begin=0.2, start=storm.second(Again.BEGINS)
        )
        self.highest = None

    def begin(self, f, t):
        return f


class Far(Coast):
    """The candidate sources of the south side of Hawaii, with the storm among them."""

    name, tags = "far", ((0.2, INF, "A second kind of event"),)

    def make(self):
        return coasts.Sources(
            [("Hawaii, south side", coasts.far_coast("Hawaii, south side"), (0, 44, "center"))], 7.5, 1.7, star=True
        )

    def prepare(self):
        s, end = self.film, self.WAIT + self.film.arrive
        self.stops = 0.0, end + 2.4, end + 4.6
        self.card = C.card("Not the highest swell,\nbut the longest", y=880)
        x, y = s.map.place(261, -20)
        self.texts = [
            (
                C.number("508 of 855", "possible sources lie\nacross the equator", round(x), round(y), "center", 38),
                end + 0.4,
            )
        ]
        px, py = s.map.place(238.6, 34.6)
        self.california = T.layer(
            lambda fig: (
                K.hexagon(fig, px, py, coasts.COAST, 19, "#a3271a", 2.9),
                T.slide_axes(fig).text(
                    px + 30,
                    py,
                    "California",
                    ha="left",
                    va="center",
                    fontsize=20,
                    fontweight="bold",
                    color="white",
                    path_effects=F.halo(4.4),
                ),
            )
        )
        self.other = C.number("532", "for California,\nbefore: none", round(px) - 44, round(py) - 10, "right", 38)
        sx, sy = s.map.place(*storm.STORM)
        self.star = T.layer(
            lambda fig: (
                T.slide_axes(fig).plot(sx, sy, marker=(8, 1, 0), ms=33, mfc=T.STORM, mec="#5e1408", mew=2.2),
                T.slide_axes(fig).text(
                    sx - 34,
                    sy,
                    "storm of July 2022",
                    ha="right",
                    va="center",
                    fontsize=20,
                    fontweight="bold",
                    color="white",
                    path_effects=F.halo(4.4),
                ),
            )
        )

    def over(self, f, t):
        C.show_card(super().over(f, t), self.card, t)
        T.put(f, self.star, T.fade(t, self.stops[1] + 0.1))
        T.put(f, self.california, T.fade(t, self.stops[1] + 0.8))
        return C.rise(f, self.other, t - self.stops[1] - 1.0)


def there(lat, lon, bearing, km):
    """The place that lies `km` away in the direction `bearing` (degrees clockwise from north)."""
    a, b, d = np.radians(lat), np.radians(bearing), np.asarray(km) / 6371.0
    to = np.arcsin(np.sin(a) * np.cos(d) + np.cos(a) * np.sin(d) * np.cos(b))
    return np.degrees(to), (
        lon + np.degrees(np.arctan2(np.sin(b) * np.sin(d) * np.cos(a), np.cos(d) - np.sin(a) * np.sin(to)))
    ) % 360


class Bars(Scene):
    """The check of the direction on the map, the rule that tested nothing, and how often the swell comes from the right side."""

    name, window = "bars", OCEAN
    stops = 4.4, 7.8, 11.6, 15.4, 16.8
    tags = ((0.2, INF, "Check of the direction"),)
    AT, SLOW = (18, 202), 2.6  # Hawaii, south side; seconds that a bar of 100% takes
    X0, X1 = 470, 1400

    def __init__(self):
        self.map = m = World(window=OCEAN, kind="time")
        d = pd.read_csv(T.ROOT / "data/processed/far_direction.csv")
        self.shares = []
        for name in ("Hawaii, south side", "California"):
            v = d[(d.target == name) & d.across]
            self.shares.append((float(v.share_arrival.median()), float(v.usual_arrival.median())))
            print(name, len(v), int(v.pass_direction.sum()), "median shares", self.shares[-1])
        (lat, lon), (to_lon, to_lat) = self.AT, storm.STORM
        far = float(gc_km(lat, lon, to_lat, to_lon))
        p, q, w = np.radians(lat), np.radians(to_lat), np.radians(to_lon - lon)
        way = np.degrees(np.arctan2(np.sin(w) * np.cos(q), np.cos(p) * np.sin(q) - np.sin(p) * np.cos(q) * np.cos(w)))
        km, side = np.linspace(0, 0.86 * far, 40), np.linspace(-45, 45, 60)
        rim = [
            there(lat, lon, way - 45, km),
            there(lat, lon, way + side, 0.86 * far),
            there(lat, lon, way + 45, km[::-1]),
        ]
        wx, wy = m.place(np.concatenate([v[1] for v in rim]), np.concatenate([v[0] for v in rim]))
        self.wedge = T.layer(lambda fig: T.slide_axes(fig).fill(wx, wy, color="#62bdcf", alpha=0.5, lw=0))
        y, x = there(lat, lon, way, np.linspace(0, far, 80))
        lx, ly = m.place(x, y)
        self.line = T.threads(
            T.layer(lambda fig: T.slide_axes(fig).plot(lx, ly, color="white", lw=2.4, ls=(0, (5, 4)))), lx, ly
        )
        y, x = there(lat, lon, way - 27, np.linspace(0.80 * far, 520, 80))
        ax_, ay_ = m.place(x, y)
        self.swell = T.threads(T.layer(lambda fig: T.draw_arrow(fig, ax_, ay_, T.FLOW, 8, 34, 4)), ax_, ay_)

        def marks(fig):
            ax = T.slide_axes(fig)
            hx, hy = m.place(lon, lat)
            K.hexagon(fig, hx, hy, coasts.COAST, 19, "#a3271a", 2.9)
            ax.text(
                hx - 32,
                hy,
                "Hawaii, south side",
                ha="right",
                va="center",
                fontsize=20,
                fontweight="bold",
                color="white",
                path_effects=F.halo(4.4),
            )
            sx, sy = m.place(*storm.STORM)
            K.hexagon(fig, sx, sy, K.CELL_A, 21, width=2.9)
            ax.text(
                sx,
                sy + 40,
                "source",
                ha="center",
                va="center",
                fontsize=20,
                fontweight="bold",
                color="white",
                path_effects=F.halo(4.4),
            )

        self.marks = T.layer(marks)

        def angles(fig):
            ax = T.slide_axes(fig)
            for s in (-1, 1):
                y, x = there(lat, lon, way + s * 22, 0.95 * far)
                ax.text(
                    *m.place(x, y),
                    "45°",
                    ha="center",
                    va="center",
                    fontsize=18,
                    fontweight="bold",
                    color="white",
                    path_effects=F.halo(4),
                )
            k = 26
            ax.text(
                ax_[k] + 26,
                ay_[k] + 12,
                "swell",
                ha="left",
                va="center",
                fontsize=20,
                fontweight="bold",
                color=T.FLOW,
                path_effects=F.halo(4.4),
            )

        self.angles = T.layer(angles)
        self.facts = [
            C.number("507 of 508", "pass at Hawaii", C.COLUMN, 200, size=28, below=16),
            C.number("492 of 532", "pass at California", C.COLUMN, 330, size=28, below=16),
        ]
        # rows: top of the group, title, (label, value, colour) of its bars
        first = (("at any time", 0.92, K.CHANCE),)
        both = [(("at the arrivals", a, K.OURS), ("at any time", b, K.CHANCE)) for a, b in self.shares]
        self.groups = (
            (170, "First rule: any of the three swells, Hawaii", first),
            (400, "Second rule: the swell of the arrival, Hawaii", both[0]),
            (720, "The same at California", both[1]),
        )
        self.titles = [T.layer(lambda fig, g=g: self._title(fig, *g)) for g in self.groups]
        self.cross = T.layer(self._cross)

    def _title(self, fig, top, title, rows):
        ax = T.slide_axes(fig)
        ax.text(96, top, title, va="baseline", fontsize=18, fontweight="bold", color="white")
        for k, (label, *_) in enumerate(rows):
            ax.text(96, top + 68 + 84 * k, label, va="center", fontsize=16, color=T.SOFT)

    def _cross(self, fig):
        ax = T.slide_axes(fig)
        for colour, width in (("white", 14), (K.WRONG, 8)):
            for s in (-1, 1):
                ax.plot([862, 1008], [238 - 44 * s, 238 + 44 * s], color=colour, lw=width, solid_capstyle="round")

    def ground(self, t, phase):
        f = T.put(self.map.sea(T.blank(), C.calm(self.map, 1.6 * phase, to_rgb("#17457a"))), self.map.land)
        dim = 0.8 * T.fade(t, self.stops[0] + 0.1, ease=1.1)
        return f * (1 - dim) + C.DARK * dim

    def over(self, f, t):
        here = 1 - T.fade(t, self.stops[0] + 0.05, ease=0.7)
        T.put(f, self.wedge, T.fade(t, 1.0, ease=0.9) * here)
        if here > 0:
            before = f.copy() if here < 1 else None
            T.grow(f, self.line, T.smooth((t - 0.1) / 1.2))
            T.grow(f, self.swell, T.smooth((t - 1.9) / 1.3))
            T.put(f, self.marks)
            T.put(f, self.angles, T.fade(t, 1.6))
            if before is not None:
                f = before + here * (f - before)
        for k, item in enumerate(self.facts):
            C.rise(f, item, t - 2.4 - 0.7 * k)
        for k, ((top, _, rows), title, start) in enumerate(zip(self.groups, self.titles, self.stops)):
            s = t - start - 0.8 * (k == 0)
            pale = 1 - 0.55 * T.fade(t, self.stops[1] + 0.1, ease=0.8) if k == 0 else 1.0
            T.put(f, title, T.fade(s, 0.0) * pale)
            for j, (_, v, colour) in enumerate(rows):
                since, y = s - 0.4 - 1.5 * j, top + 68 + 84 * j
                grow = T.smooth(since / (0.5 + self.SLOW * 0.6 * v))
                K.bar(f, self.X0, y - 21, self.X1, y + 21, K.TRACK, T.fade(s, 0) * pale)
                K.bar(f, self.X0, y - 21, self.X0 + (self.X1 - self.X0) * v * grow, y + 21, colour, pale)
                if since > 0:
                    T.put(
                        f,
                        K.words(
                            f"{100 * v * grow:.0f}%",
                            self.X1 + 150,
                            y - 34,
                            27,
                            K.OURS if colour == K.OURS else GREY,
                            True,
                            "right",
                        ),
                        T.fade(since, 0, ease=0.3) * pale,
                    )
            if k == 0:
                T.put(f, self.cross, T.fade(s, 1.9, ease=0.35) * (1 - 0.35 * T.fade(t, self.stops[1] + 0.1, ease=0.8)))
        return C.rise(f, C.answer(2, y=500), t - self.stops[3] - 0.2)


# ---------------------------------------------------------------- change over time


class Season(Scene):
    """The far sources of Hawaii in the two halves of the year."""

    name, window = "season", OCEAN
    stops = 1.6, 4.4, 5.8
    tags = ((0.2, INF, "Time slices"),)

    def __init__(self):
        d = np.load(change_data.FILE)
        self.map = m = World(window=OCEAN, kind="time")
        self.colours, self.share = [], []
        for half in ("winter", "summer"):
            for k in (0, 1):
                q, across = d[f"{half}_{k}"], ending.LAT[d[f"source_{k}"]] < 0
                share = 100 * q[across].sum() / q.sum()
                print(half, ("Hawaii", "California")[k], "share", round(share, 1))
                if k == 0:
                    values = np.full(len(ending.LAT), np.nan)
                    values[d["source_0"]] = np.where(q > 0, q, np.nan)
                    self.colours.append(ending.stepped(m, values, ending.Q_LEVELS, ending.Q))
                    self.share.append(share)
        x, y = m.place(202, 18)

        def coast(fig):
            K.hexagon(fig, x, y, coasts.COAST, 19, "#a3271a", 2.9)
            T.slide_axes(fig).text(
                x,
                y + 46,
                "Hawaii, south side",
                ha="center",
                va="center",
                fontsize=20,
                fontweight="bold",
                color="white",
                path_effects=F.halo(4.4),
            )

        self.coast = T.layer(coast)
        self.at = tuple(round(float(v)) for v in m.place(262, -22))
        self.small = C.words(
            (("of the supply comes", 18, "#eef5fb", False), ("from across the equator", 18, "#eef5fb", False)),
            self.at[0],
            self.at[1] + 48,
            "center",
        )
        self.scale = C.legend(Coast.LEGEND, ending.Q, ending.Q_LEVELS, (0, 0.1, 0.2, 0.3), 8)
        self.names = [[T.layer(lambda fig, k=k, on=on: self._name(fig, k, on)) for on in (0, 1)] for k in range(2)]
        self.other = C.number("28 to 56%", "at California", C.COLUMN, 270, size=26, below=16)

    LEFT, RIGHT, Y = 64, 1540, 1006

    def _name(self, fig, k, on):
        half = (self.RIGHT - self.LEFT) / 2
        T.slide_axes(fig).text(
            self.LEFT + half * (k + 0.5),
            self.Y + 0.5,
            ("October to March", "April to September")[k],
            ha="center",
            va="center_baseline",
            fontsize=18,
            fontweight="bold",
            color="#0b1c36" if on else "#8ba3bb",
        )

    def turn(self, t):
        return float(T.smooth((t - self.stops[0] - 0.1) / 1.8))

    def ground(self, t, phase):
        m, a, comes = self.map, self.turn(t), T.fade(t, -0.6, ease=1.4)
        ripple = m.shade(np.zeros(m.masks.node.shape), phase=1.6 * phase, ripple=0.8)[0]
        colour = (1 - a) * self.colours[0] + a * self.colours[1]
        colour = (1 - comes) * np.array(to_rgb("#143a63")) + comes * colour
        return T.put(m.sea(T.blank(), colour * (ripple / np.median(ripple))[:, None]), m.land)

    def over(self, f, t):
        a, half = self.turn(t), (self.RIGHT - self.LEFT) / 2
        T.put(f, self.scale)
        T.put(f, self.coast)
        T.put(f, self.small, T.fade(t, 0.5))
        T.put(
            f,
            C.words(
                ((f"{self.share[0] + a * (self.share[1] - self.share[0]):.0f}%", 52, "#ffffff", True),),
                *self.at,
                "center",
            ),
            T.fade(t, 0.4),
        )
        T.capsule(f, self.LEFT, self.RIGHT, self.Y, 25, "#1d3a60")
        T.capsule(f, self.LEFT + a * half, self.LEFT + half + a * half, self.Y, 25, "#ffffff")
        for k, (off, on) in enumerate(self.names):
            lit = 1 - a if k == 0 else a
            T.put(f, off, 1 - lit)
            T.put(f, on, lit)
        C.rise(f, self.other, t - self.stops[0] - 1.4)
        return C.rise(f, C.answer(3), t - self.stops[1] - 0.2)


class EnsoMaps(ending.Enso):
    """The map that builds up over the 20 years, with its bars from edge to edge."""

    LEFT, RIGHT, BASE, TALL = 64, 1540, 996, 38

    def x(self, k):
        return self.LEFT + (self.RIGHT - self.LEFT) * (k + 0.5) / len(self.years)

    def _axis(self, fig):
        T.slide_axes(fig).plot([self.LEFT, self.RIGHT], [self.BASE] * 2, color=F.GREY, lw=1)

    def _bar(self, fig, k, on):
        v, y, ax = self.index[k], self.years[k], T.slide_axes(fig)
        ax.bar(
            self.x(k),
            -v * self.TALL / 2.3,
            bottom=self.BASE,
            width=54,
            color=(ending.MORE if v > 0 else ending.LESS) if on else "#2b4568",
            lw=0,
        )
        if k % 2 == 0:
            ax.text(
                self.x(k),
                self.BASE + 52,
                f"{y}/{(y + 1) % 100:02d}",
                ha="center",
                va="center",
                fontsize=13,
                color="white" if on else "#7f94ab",
            )


class Enso(Scene):
    """The link of the in-strength with the El Niño index, one year after the other."""

    name, window = "enso", OCEAN
    BEGIN, EACH = 0.5, 0.8
    stops = BEGIN + 20 * EACH + 0.6, BEGIN + 20 * EACH + 2.4, BEGIN + 20 * EACH + 4.6
    tags = ((0.2, INF, "In-strength over 20 years"),)
    STRONG = 10, 18  # 2015/16 and 2023/24

    def __init__(self):
        with C.layout(panes=False, window=OCEAN, kind="time"):
            self.film = e = EnsoMaps()
        self.map = e.map
        assert [int(e.years[k]) for k in self.STRONG] == [2015, 2023]
        self.scale = C.legend(
            "Link with El Niño\ncorrelation",
            T.ListedColormap(ending.BOTH(np.linspace(0, 1, 8))),
            e.LEVELS,
            (-0.3, 0, 0.3),
            8,
        )
        self.names = [
            C.number(big, "in El Niño years", *(round(float(v)) for v in e.map.place(lon, lat)), "center", 32)
            for lon, lat, big in ((207, 11, "more reliable"), (264, -12, "less reliable"))
        ]
        self.index = T.layer(
            lambda fig: T.slide_axes(fig).text(
                C.COLUMN - 72, e.BASE + 30, "El Niño\nindex", va="center", fontsize=12.5, linespacing=1.15, color=T.SOFT
            )
        )

        def rings(fig):
            ax = T.slide_axes(fig)
            for k in self.STRONG:
                high = e.index[k] * e.TALL / 2.3
                ax.plot(
                    [e.x(k) + s * v for s, v in ((-1, 36), (1, 36), (1, 36), (-1, 36), (-1, 36))],
                    [e.BASE - high - 9] * 2 + [e.BASE + 9] * 2 + [e.BASE - high - 9],
                    color="#ffd84d",
                    lw=3,
                )

        self.rings = T.layer(rings)
        self.limit = C.words(
            (
                ("without these", 19, "#ffd84d", True),
                ("two years", 19, "#ffd84d", True),
                ("the tests", 16, "#eef5fb", False),
                ("do not pass", 16, "#eef5fb", False),
            ),
            C.COLUMN,
            330,
        )

    def ground(self, t, phase):
        e, m, n = self.film, self.map, len(self.film.years)
        s = float(np.clip((t - self.BEGIN) / self.EACH, 0, n))
        k = min(int(s), n - 1)
        mix = T.smooth(s - k)
        ripple = m.shade(np.zeros(m.masks.node.shape), phase=1.6 * phase, ripple=0.8)[0]
        return T.put(
            m.sea(T.blank(), ((1 - mix) * e.maps[k] + mix * e.maps[k + 1]) * (ripple / np.median(ripple))[:, None]),
            m.land,
        )

    def over(self, f, t):
        e = self.film
        T.put(f, self.scale)
        T.put(f, e.axis)
        T.put(f, self.index)
        s = (t - self.BEGIN) / self.EACH
        for j, (off, on) in enumerate(e.bars):
            lit = T.fade(s, j, ease=0.6)
            T.put(f, off, 1 - lit)
            T.put(f, on, lit)
        for k, item in enumerate(self.names):
            C.rise(f, item, t - self.stops[0] - 0.2 - 0.5 * k)
        T.put(f, self.rings, T.fade(t, self.stops[1] + 0.2))
        return C.rise(f, self.limit, t - self.stops[1] - 0.6)


class Swell(Dark):
    """
    The swell energy of 20 years in two parts of the tropics, against the El Niño index (step 19).

    Every dot is one year. The height of a dot is the energy of all long swell, compared with the mean of the La Niña
    years. The two short lines are the means of the La Niña and of the El Niño years. The yellow dots are a buoy.
    """

    name, window, kind, question = "swell", OCEAN, "time", "Does more swell\narrive with El Niño?"
    tags = ((0.3, INF, "A check without the network"),)
    BOX, LOW, HIGH, INDEX = (430, 470), -0.3, 0.9, (-1.9, 2.6)  # top and height of the charts, their range
    BEGIN, EACH = 1.0, 0.32  # the first dot, and the seconds between two dots
    BUOY, YELLOW = "51004", "#ffd84d"
    stops = 0.0, BEGIN + 20 * EACH + 3.0, BEGIN + 20 * EACH + 6.0, BEGIN + 20 * EACH + 12.0

    def prepare(self):
        d = pd.read_csv(T.ROOT / "results/19_el_nino_swell.csv")
        energy = d.groupby(["target", "year"], sort=False).energy_m2.sum()
        self.state, self.index = enso.year_states(E.YEARS), enso.year_index(E.YEARS)
        self.targets = [self.compare(energy[name].to_numpy()) for name in ("centre", "far east")]
        hourly = B.clean_station(self.BUOY)[0]
        long = (hourly.WVHT**2).where(hourly.DPD >= MIN_PERIOD, 0.0).where(hourly.WVHT.notna() & hourly.DPD.notna())
        usual = long.groupby([long.index.year, long.index.month]).mean().groupby(level=1).mean().mean()
        self.buoy = self.compare(usual + E.year_anomaly(long, E.YEARS))
        self.rise = [v[self.state == 1].mean() for v in self.targets]
        print(
            "El Niño against La Niña years:",
            [round(float(v), 3) for v in self.rise],
            "buoy:",
            np.isfinite(self.buoy).sum(),
            "years, r",
            round(np.corrcoef(self.buoy[np.isfinite(self.buoy)], self.index[np.isfinite(self.buoy)])[0, 1], 2),
        )

        self.panes = [C.Pane(x, 150, WIDE, (119, 291, -24, 24)) for x in LEFTS]
        masks = self.panes[0].masks
        lat, lon = np.meshgrid(masks.latitude, masks.longitude, indexing="ij")
        self.inside = [
            np.repeat(v & masks.node.to_numpy().ravel().astype(bool), 2)
            for v in E.tropical_sectors(lat.ravel(), lon.ravel())[1:]
        ]  # two triangles per cell
        self.names = [titles(((x, name, "#ffffff"),)) for x, name in zip(LEFTS, ("central tropics", "far east"))]
        self.axes_ = [T.layer(lambda fig, x=x: self._axes(fig, x)) for x in LEFTS]
        self.means = [[T.layer(lambda fig, k=k, g=g: self._mean(fig, k, g)) for g in (-1, 1)] for k in range(2)]
        self.key = T.layer(self._key)
        self.mark = T.layer(
            lambda fig: K.hexagon(fig, *(float(v) for v in self.panes[0].place(207.8, 17.5)), self.YELLOW, 11)
        )
        self.words = (
            C.number("+18%", "swell energy in\nEl Niño years", C.COLUMN, 300, size=34, below=16),
            C.words((("a buoy agrees", 19, self.YELLOW, True), ("without ERA5", 16, "#eef5fb", False)), C.COLUMN, 470),
            C.words(
                (
                    ("no clear", 19, "#ffffff", True),
                    ("change", 19, "#ffffff", True),
                    ("in the far east", 16, "#eef5fb", False),
                ),
                C.COLUMN,
                600,
            ),
        )
        assert round(100 * self.rise[0]) == 18

    def compare(self, values):
        return values / np.nanmean(values[self.state == -1]) - 1

    def at(self, k, index, value):
        """The place of a year in chart k, in pixels."""
        (top, tall), (a, b) = self.BOX, self.INDEX
        return LEFTS[k] + 70 + (WIDE - 70) * (index - a) / (b - a), top + tall * (self.HIGH - value) / (
            self.HIGH - self.LOW
        )

    def _axes(self, fig, x):
        ax = K.axes(fig, x + 70, self.BOX[0], WIDE - 70, self.BOX[1])
        K.tidy(ax)
        ax.set(xlim=self.INDEX, ylim=(self.LOW, self.HIGH), xticks=(-1, 0, 1, 2))
        ax.set_yticks((-0.2, 0, 0.2, 0.4, 0.6, 0.8), ["−20%", "0%", "+20%", "+40%", "+60%", "+80%"])
        ax.axhline(0, color=F.GREY, lw=0.9, alpha=0.5)
        ax.set_xlabel("El Niño index")
        ax.text(
            0,
            1.045,
            "Swell energy against La Niña years",
            transform=ax.transAxes,
            fontsize=14,
            fontweight="bold",
            color=T.INK,
        )

    def _mean(self, fig, k, group):
        inside, v = self.state == group, self.targets[k][self.state == group].mean()
        (x0, y), (x1, _) = (
            self.at(k, end, v) for end in (self.index[inside].min() - 0.12, self.index[inside].max() + 0.12)
        )
        T.slide_axes(fig).plot(
            [x0, x1], [y, y], color=ending.MORE if group == 1 else ending.LESS, lw=4, solid_capstyle="round"
        )

    def _key(self, fig):
        ax = T.slide_axes(fig)
        for k, (colour, text) in enumerate(
            ((ending.MORE, "El Niño year"), (GREY, "neutral year"), (ending.LESS, "La Niña year"))
        ):
            ax.plot(C.COLUMN + 10, 72 + 36 * k, "o", ms=11, mfc=colour, mec="none")
            ax.text(C.COLUMN + 34, 72 + 36 * k, text, va="center_baseline", fontsize=13, color=T.SOFT)

    def dots(self, f, k, values, start, colour=None, size=10):
        for index, state, v, s in zip(self.index, self.state, values, start):
            if s > 0 and np.isfinite(v):
                pop = min(s / 0.4, 1)
                K.dot(
                    f,
                    *self.at(k, index, v),
                    size * pop**0.5,
                    colour or {1: ending.MORE, 0: GREY, -1: ending.LESS}[state],
                    pop,
                    "#0b1c36",
                    1.6,
                )

    def show(self, f, t):
        order, n = np.arange(20), self.BEGIN + 20 * self.EACH
        for k, m in enumerate(self.panes):
            seen = T.fade(t, 0.3, ease=0.7) * (1 if k == 0 else 0.35 + 0.65 * T.fade(t, self.stops[2] + 0.1, ease=0.7))
            sea = K.calm(m)
            sea[self.inside[k]] = np.array(to_rgb("#3d9ad6")) * (1 + 0.10 * m.grain[self.inside[k], None])
            m.sea(f, sea, seen)
            for item in (m.land, self.names[k], self.axes_[k]):
                T.put(f, item, seen)
        T.put(f, self.key, T.fade(t, 0.6))
        for k, begin in enumerate((self.BEGIN, self.stops[2] + 0.8)):
            each = self.EACH if k == 0 else 0.12
            for j, item in enumerate(self.means[k]):
                K.wipe(f, item, T.smooth((t - begin - 20 * each - 0.3 - 0.7 * j) / 0.7))
            self.dots(f, k, self.targets[k], t - begin - each * order)
        C.rise(f, self.words[0], t - n - 1.7)
        T.put(f, self.mark, T.fade(t, self.stops[1] + 0.1))
        self.dots(f, 0, self.buoy, t - self.stops[1] - 0.4 - 0.06 * order, self.YELLOW, 7)
        C.rise(f, self.words[1], t - self.stops[1] - 1.6)
        return C.rise(f, self.words[2], t - self.stops[2] - 0.8 - 20 * 0.12 - 1.6)


# ---------------------------------------------------------------- the test with the buoys

NORTH = (173.0, 173.0 + 53 * 16 / 9, 12.0, 65.0)
EAST = (142.6, 142.6 + 15.17 * 16 / 9, -39.6, -24.43)


class Buoys(Scene):
    """The twelve buoys of the North Pacific and the 28 edges between them."""

    name, window, move = "buoys", NORTH, 2.6
    BEGIN, EACH, DRAW = 0.8, 0.42, 1.0
    stops = 0.0, BEGIN + 31 * EACH + DRAW
    tags = ((0.3, INF, "Validation"),)

    def __init__(self):
        class Film(ending.Buoys):
            WINDOW = NORTH

        with C.layout(panes=False, window=NORTH, kind="full", size=1.55):
            self.film = Film()
        self.map = self.film.map
        self.card = C.card("Can we trust\nthis network?", y=560)
        self.key = C.edge_key(
            ((ending.Buoys.RIGHT, "delay within 12 hours"), (ending.Buoys.OTHER, "another delay")), y=70
        )
        self.small = [
            C.words(((v, 16, "#eef5fb", False),), C.COLUMN, y, cloud=False)
            for v, y in (("right direction", 282), ("delay within 12 h", 422))
        ]

    def ground(self, t, phase):
        return T.put(self.map.sea(T.blank(), C.calm(self.map, 1.6 * phase, to_rgb("#17457a"))), self.map.land)

    def over(self, f, t):
        e = self.film
        since = [t - self.BEGIN - self.EACH * (k + (0 if close else 2)) for k, (_, close) in enumerate(e.edges)]
        for (a, _), s in zip(e.edges, since):
            T.grow(f, a, T.smooth(s / self.DRAW))
        T.put(f, e.buoys)
        done = [k for k, s in enumerate(since) if s > 0.8 * self.DRAW]
        seen = T.fade(t, 0.4)
        T.put(f, self.key, seen)
        for item, y, n in zip(self.small, (180, 320), (len(done), sum(e.edges[k][1] for k in done))):
            T.put(f, item, seen)
            T.put(f, K.words(f"{n} of 28", C.COLUMN, y, 34, "#ffffff", True), seen)
        return C.show_card(f, self.card, t)


class South(Scene):
    """The camera flies to eastern Australia: ten edges between buoys."""

    name, window, move, across = "south", EAST, 3.8, OCEAN
    BEGIN, EACH = 0.4, 0.45
    stops = (BEGIN + 11 * EACH + 1.2,)
    tags = ((0.3, INF, "Validation"),)
    CREDIT = "Buoy data: IMOS, NSW Office of Environment and Heritage, Manly Hydraulics Laboratory (CC BY 4.0)"

    def __init__(self):
        class Film(ending.South):
            WINDOW = EAST

        with C.layout(panes=False, window=OCEAN, kind="full", size=1.5):
            self.film = Film()
        self.map = self.film.near
        self.credit = C.words(((self.CREDIT, 13, "#eef5fb", False),), 84, 1036)
        self.key = C.edge_key(((ending.Buoys.RIGHT, "right direction"), (ending.Buoys.OTHER, "at the same time")), y=70)
        self.small = C.words((("right direction", 16, "#eef5fb", False),), C.COLUMN, 282, cloud=False)

    def ground(self, t, phase):
        return T.put(self.map.sea(T.blank(), C.calm(self.map, 1.6 * phase, to_rgb("#17457a"))), self.map.land)

    def over(self, f, t):
        done = 0
        for k, (a, right) in enumerate(self.film.edges):
            shown = T.fade(t, self.BEGIN + self.EACH * k + (0.6 if not right else 0), ease=0.45)
            T.put(f, a, shown)
            done += int(shown > 0.5 and right)
        T.put(f, self.film.buoys)
        T.put(f, self.credit)
        T.put(f, self.key, T.fade(t, 0.1))
        T.put(f, self.small, T.fade(t, 0.1))
        return T.put(f, K.words(f"{done} of 10", C.COLUMN, 180, 34, "#ffffff", True), T.fade(t, 0.1))


class Untested(Scene):
    """All buoys on the whole Pacific, and the part of the ocean without any."""

    name, window, move = "untested", OCEAN, 2.8
    stops = (3.4,)

    def __init__(self):
        self.map = m = World(window=OCEAN, kind="time")
        s = pd.read_csv(T.ROOT / "results/14b_south_buoys.csv")
        n = pd.read_csv(T.ROOT / "results/03_buoy_stations.csv")
        places = [
            (v.node_lon % 360, v.node_lat)
            for v in (*s[s.longitude < 180].itertuples(), *n[n.validation == 1].itertuples())
        ]
        self.buoys = T.layer(
            lambda fig: [K.hexagon(fig, *m.place(*p), coasts.COAST, 15, "#a3271a", 2.3) for p in places]
        )
        lat = np.repeat(m.masks.latitude.values, m.masks.node.shape[1])
        self.belt = T.smooth((-lat - 38) / 6).repeat(2)[:, None]
        x, y = (round(float(v)) for v in m.place(225, -49))
        self.words = C.number("no free buoy record", "the long paths from the south are untested", x, y, "center", 40)

    def ground(self, t, phase):
        a = 0.74 * T.fade(t, 0.4, ease=1.4) * self.belt
        light = self.map.shade(np.zeros(self.map.masks.node.shape), phase=1.6 * phase, ripple=1.0)[0][:, None]
        colour = (1 - a) * np.array(to_rgb("#17457a")) + a * np.array(to_rgb("#d7301f"))
        return T.put(self.map.sea(T.blank(), colour * light), self.map.land)

    def over(self, f, t):
        T.put(f, self.buoys)
        return C.rise(f, self.words, t - 1.7)


# ---------------------------------------------------------------- the end

LAYOUT = {"left": 64, "right": 1316, "top": 146, "down": 456, "column": 1376}


class Answers(Scene):
    """The four answers, one map for each."""

    name, window = "answers", OCEAN
    HALF = 610
    stops = 2.2, 4.0, 5.8, 9.4

    def __init__(self):
        class Film(ending.Answers):
            HALF = self.HALF

        with C.layout(**LAYOUT, size=1.15):
            self.film = Film()
        self.map = World(window=OCEAN, kind="time")
        self.title = C.words((("Where do the waves come from?", 30, "#ffffff", True),), 64, 98, cloud=False)
        self.chips = [T.layer(lambda fig, k=k: self._chip(fig, k)) for k in range(4)]
        self.numbers = [T.layer(lambda fig, k=k: self._number(fig, k)) for k in range(4)]

    def _circle(self, fig, x, y, k, size, text):
        ax = T.slide_axes(fig)
        ax.plot(x, y, "o", ms=size, mfc=T.FLOW, mec="none")
        ax.text(
            x, y + 0.5, str(k + 1), ha="center", va="center_baseline", fontsize=text, fontweight="bold", color="#0b1c36"
        )
        return ax

    def _number(self, fig, k):
        m = self.film.maps[k]
        self._circle(fig, m.left + 34, m.top + 34, k, 21, 15.5)

    def _chip(self, fig, k):
        y = 176 + 128 * k
        ax = self._circle(fig, 1376 + 24, y, k, 23, 17)
        first, second = ending.Answers.WORDS[k]
        ax.text(1376 + 64, y, first, va="center_baseline", fontsize=20, fontweight="bold", color="white")
        ax.text(1376 + 64, y + 40, second, va="center_baseline", fontsize=16.5, color="#eef5fb")

    def ground(self, t, phase):
        f = T.put(self.map.sea(T.blank(), C.calm(self.map, 1.6 * phase, to_rgb("#17457a"))), self.map.land)
        dim = 0.8 * T.fade(t, 0.0, ease=1.0)
        return f * (1 - dim) + C.DARK * dim

    def over(self, f, t):
        e, seen = self.film, T.fade(t, 0.1, ease=0.9)
        if seen <= 0:
            return f
        T.put(f, self.title, seen)
        for k, m in enumerate(e.maps):
            s = t - (0.8 if k == 0 else self.stops[k - 1] + 0.1)
            lit, colour = T.fade(s, 0, ease=0.8), e.colours[k]
            if k == 3:
                turn = T.fade(s, 1.7, ease=1.0)
                colour = (1 - turn) * colour + turn * e.colours[4]
            m.sea(f, (1 - lit) * K.calm(m) * 0.8 + lit * colour, seen)
            T.put(f, m.land, seen)
            T.put(f, e.marks[k], lit)
            if k == 3:
                T.put(f, e.share[0], lit * (1 - T.fade(s, 1.7, ease=0.5)))
                T.put(f, e.share[1], T.fade(s, 2.2, ease=0.5))
            T.put(f, self.numbers[k], lit)
            C.rise(f, self.chips[k], s - 0.1)
        return f


class Limits(Scene):
    """Left: the edges become a map of the sources and a map of the sinks. Right: what an edge does not say."""

    name, window = "limits", OCEAN
    HALF, DEEP = 610, 0.8
    stops = 5.2, 9.0, 11.6

    def __init__(self):
        class Film(ending.Limits):
            HALF = self.HALF

        with C.layout(**LAYOUT, size=1.15):
            self.film = Film()
        self.map = World(window=OCEAN, kind="time")
        e, A, B = self.film, K.CELL_A, K.CELL_B
        p = ending.Limits.PLACES
        cells = (
            (e.map[1], (("A", p[0], A, 40), ("B", p[1], "#7fb93c", -62), ("C", p[2], B, 40))),
            (e.map[3], (("A", p[0], A, 40), ("B", (240, 6), B, 40))),
        )
        e.cells_of = [T.layer(lambda fig, v=v: self._cells(fig, *v)) for v in cells]
        e.names_left, e.names_right = (
            T.layer(lambda fig: self._names(fig, (0, 2))),
            [T.layer(lambda fig, k=k: self._names(fig, (k,))) for k in (1, 3)],
        )
        self.heads = [
            C.words(((v, 26, "#ffffff", True),), x, 98, cloud=False)
            for v, x in (("What a network adds", 64), ("Where it stops", 706))
        ]
        self.texts = [
            C.words(
                (
                    ("strength", 19, "#ffffff", True),
                    *(
                        (v, 15.5, "#eef5fb", False)
                        for v in ("1.28 million edges become", "one map of sources and", "one map of sinks")
                    ),
                ),
                1376,
                190,
                cloud=False,
            ),
            C.words(
                (
                    ("no chains", 19, "#ffffff", True),
                    *((v, 15.5, "#eef5fb", False) for v in ("swell is not passed on", "from cell to cell")),
                ),
                1376,
                390,
                cloud=False,
            ),
            C.words(
                (
                    ("no forecast", 19, "#ffffff", True),
                    *((v, 15.5, "#eef5fb", False) for v in ("an edge is a pattern", "over 21 years")),
                ),
                1376,
                560,
                cloud=False,
            ),
        ]

    def _cells(self, fig, m, cells):
        ax = T.slide_axes(fig)
        for name, place, colour, down in cells:
            x, y = m.place(*place)
            K.hexagon(fig, x, y, colour, 20)
            ax.text(
                x,
                y + down,
                name,
                ha="center",
                va="center",
                fontsize=18,
                fontweight="bold",
                color="white",
                path_effects=F.halo(3.6),
            )

    def _names(self, fig, which):
        for k in which:
            m = self.film.map[k]
            T.slide_axes(fig).text(
                m.left + 16,
                m.top + 14,
                ending.Limits.NAMES[k],
                va="top",
                fontsize=18,
                fontweight="bold",
                color="white",
                path_effects=F.halo(3.8),
            )

    def ground(self, t, phase):
        f = T.put(self.map.sea(T.blank(), C.calm(self.map, 1.6 * phase, to_rgb("#17457a"))), self.map.land)
        return (1 - self.DEEP) * f + self.DEEP * C.DARK

    def over(self, f, t):
        e, a, b = self.film, *self.stops[:2]
        seen = T.fade(t, 0.0, ease=0.8)
        if seen <= 0:
            return f
        T.put(f, self.heads[0], seen)
        lit, lines = T.fade(t, 2.8, ease=1.5), T.fade(t, 0.5, ease=1.0) * (1 - T.fade(t, 2.6, ease=1.4))
        for m, colour, net in zip(e.map[::2], e.colours, e.lines):
            m.sea(f, (1 - lit) * K.calm(m) + lit * colour, seen)
            T.put(f, net, lines)
            T.put(f, m.land, seen)
        T.put(f, e.names_left, T.fade(t, 2.8, ease=0.8))
        C.rise(f, self.texts[0], t - 3.2)
        T.put(f, self.heads[1], T.fade(t, a + 0.1, ease=0.8))
        for k, (m, start) in enumerate(zip(e.map[1::2], (a, b))):
            on = T.fade(t, start + 0.1, ease=0.8)
            if on > 0:
                m.sea(f, K.calm(m), on)
                T.put(f, m.land, on)
                T.put(f, e.cells_of[k], on)
                T.put(f, e.names_right[k], on)
                C.rise(f, self.texts[k + 1], t - start - 1.0)
        for item, begin in zip(e.steps, (a + 0.8, a + 1.6, b + 0.7)):
            K.wipe(f, item, T.smooth((t - begin) / 0.8))
        T.put(f, e.cells_of[0], T.fade(t, a + 0.1, ease=0.8))
        T.put(f, e.cells_of[1], T.fade(t, b + 0.1, ease=0.8))
        T.put(f, e.cross, T.fade(t, a + 2.7, ease=0.35))
        return T.put(f, e.question, T.fade(t, b + 1.5, ease=0.35))


class Last(Storm):
    """The last days of the storm by period, and the end."""

    name, look, LEGEND = "last", "period", Period.LEGEND

    def prepare(self):
        self.clock = C.Clock(
            [(storm.second(storm.ARRIVAL["California"]) + 0.5, 1.5, 0.8)],
            begin=0.2,
            start=storm.second(pd.Timestamp("2022-07-15 06:00")),
        )
        self.highest = None
        y, x = np.mgrid[0 : C.S * C.H, 0 : C.S * C.W].astype(np.float32) / C.S
        self.dim = (0.30 + 0.5 * C.ramp(x - 0.12 * y, 560, 1250)).astype(np.float32)[..., None]
        self.lines = [
            C.words((("Thank you", 66, "#ffffff", True), ("for watching", 66, "#ffffff", True)), 110, 420, cloud=False),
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

    def __init__(self):
        super().__init__()
        self.stops = *self.stops, self.stops[-1] + 2.6

    def begin(self, f, t):
        return f

    def over(self, f, t):
        a = T.fade(t, self.stops[0] + 0.1, ease=1.4)
        plain = f * self.dim + C.DARK * (1 - self.dim) if a > 0 else None
        f = super().over(f, t)
        if a > 0:
            f = f + a * (plain - f)
            for item, start in zip(self.lines, (0.8, 1.6)):
                C.rise(f, item, t - self.stops[0] - start)
        return f
