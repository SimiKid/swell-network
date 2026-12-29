"""
Change over time, the test with the buoys and the answers.

`change_data.py` has to run once before.
"""

import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, to_rgb

import change_data
import coasts
import kit as K
import stage as T
from stage import F
from src import network as W
from src.geo import great_circle

LAT, LON = coasts.LAT, coasts.LON
Q = T.ListedColormap(T.AMOUNT(0.16 + 0.84 * np.linspace(0, 1, 8)))
Q_LEVELS = np.arange(0, 0.41, 0.05)
LESS, MORE = "#2c86c0", "#ee7a3c"  # fewer and more reliable arrivals in El Niño years
BOTH = LinearSegmentedColormap.from_list(
    "both", ["#a6e4f6", "#4aa6d6", "#2269a3", "#16406f", "#2f3f75", "#8d5391", "#ee745f", "#fdb857"]
)


def stepped(m, values, levels, scale):
    """Flat colours of node values for a map, with the light of the map. Cells without a value keep the colour of the sea."""
    grid = F.node_grid(m.masks, values)
    has = np.isfinite(grid)
    step = np.clip(np.digitize(np.nan_to_num(grid), levels) - 1, 0, len(levels) - 2)
    colour = np.where(has[..., None], scale(np.linspace(0, 1, len(levels) - 1))[:, :3][step], to_rgb("#143a63"))
    shade, _ = m.shade(np.where(has, step, 0), relief=0.55, ripple=0.4)
    return colour.reshape(-1, 3).repeat(2, 0) * (1 + 0.7 * (shade - np.median(shade)))[:, None]


def neighbours(m, values):
    """Mean of every cell with its eight neighbours, for a calmer picture. Cells without a value stay empty."""
    grid = F.node_grid(m.masks, values)
    has = np.isfinite(grid)
    total, count = (np.pad(v, 1) for v in (np.nan_to_num(grid), has.astype(float)))
    total, count = (
        sum(np.roll(v, (i, j), (0, 1)) for i in (-1, 0, 1) for j in (-1, 0, 1))[1:-1, 1:-1] for v in (total, count)
    )
    mean = np.where(has, total / np.maximum(count, 1), np.nan)
    ids = m.masks.node_id.values
    out = np.full(len(values), np.nan)
    out[ids[ids >= 0].astype(int)] = mean[ids >= 0]
    return out


class Enso:
    """
    The link of every cell with the El Niño index, built up from the 20 years.

    The correlation is a sum with one part per year: how unusual the in-strength
    of the cell was, times how unusual the index was. The map starts empty and
    every year adds its part, so the last picture is the correlation itself.
    """

    BEGIN, EACH = 0.8, 0.85
    LEVELS = np.array([-1, -0.45, -0.3, -0.15, 0, 0.15, 0.3, 0.45, 1])
    seconds = BEGIN + 20 * EACH + 3.0
    BASE, TALL = 1000, 34

    def __init__(self):
        d = np.load(change_data.FILE)
        self.map = T.PacificMap(T.TIME_BOX, ticks="latitude")
        self.years, self.index = d["years"], d["index"]
        s, n = d["strength"], len(self.years)
        spread = s.std(1, keepdims=True)
        z = np.where(spread > 0, (s - s.mean(1, keepdims=True)) / np.where(spread > 0, spread, 1), 0)
        parts = z * (self.index - self.index.mean()) / self.index.std() / n
        sums = np.column_stack([np.zeros(len(z)), parts.cumsum(1)])
        print(
            "largest difference between the sum of the 20 parts and the correlation:",
            np.abs(sums[:, -1] - d["r"]).max(),
        )
        self.maps = []
        for k in range(n + 1):
            values = np.full(len(LAT), np.nan)
            values[d["ids"]] = sums[:, k]
            self.maps.append(self._colours(neighbours(self.map, neighbours(self.map, values)), BOTH).astype(np.float32))
        self.names = T.layer(self._names)
        self.bars = [[T.layer(lambda fig, k=k, on=on: self._bar(fig, k, on)) for on in (False, True)] for k in range(n)]
        self.axis = T.layer(self._axis)

    def _colours(self, values, scale):
        """Eight flat colours with soft borders between them, so that a cell slides from one to the next."""
        grid = F.node_grid(self.map.masks, values)
        has = np.isfinite(grid)
        step = np.interp(np.nan_to_num(grid), self.LEVELS, np.arange(9))
        low = np.floor(step - 0.5 + 1e-9)
        step = np.clip(
            low + T.smooth((step - 0.5 - low - 0.36) / 0.28), 0, 7
        )  # flat inside a class, a short slope at its border
        colour = np.where(has[..., None], scale(step / 7)[..., :3], to_rgb("#143a63"))
        shade, _ = self.map.shade(np.where(has, step, 3.5), relief=0.5, ripple=0.4)
        return colour.reshape(-1, 3).repeat(2, 0) * (1 + 0.7 * (shade - np.median(shade)))[:, None]

    def x(self, k):
        return T.MAP_LEFT + T.TIME_WIDTH * (k + 0.5) / len(self.years)

    def _axis(self, fig):
        ax = T.slide_axes(fig)
        ax.plot([T.MAP_LEFT, T.TIME_RIGHT], [self.BASE] * 2, color=F.GREY, lw=1)
        ax.text(T.TIME_RIGHT + 14, self.BASE, "El Niño\nindex", ha="left", va="center", fontsize=13, color=T.SOFT)

    def _bar(self, fig, k, on):
        v = self.index[k]
        ax = T.slide_axes(fig)
        ax.bar(
            self.x(k),
            -v * self.TALL / 2.3,
            bottom=self.BASE,
            width=40,
            color=(MORE if v > 0 else LESS) if on else "#2b4568",
            lw=0,
        )
        y = self.years[k]
        if k % 2 == 0:
            ax.text(
                self.x(k),
                self.BASE + 38,
                f"{y}/{(y + 1) % 100:02d}",
                ha="center",
                va="center",
                fontsize=11.5,
                color=T.INK if on else "#7f94ab",
            )

    def _names(self, fig):
        ax = T.slide_axes(fig)
        for lon, lat, number, words in (
            (207, 11, "more reliable", "in El Niño years"),
            (261, -10, "less reliable", "in El Niño years"),
        ):
            x, y = self.map.place(lon, lat)
            ax.text(
                x,
                y,
                number,
                ha="center",
                va="center",
                fontsize=22,
                fontweight="bold",
                color="white",
                path_effects=F.halo(4.4),
            )
            ax.text(x, y + 34, words, ha="center", va="center", fontsize=14, color="white", path_effects=F.halo(3.2))

    def frame(self, t):
        n = len(self.years)
        s = float(np.clip((t - self.BEGIN) / self.EACH, 0, n))
        k = min(int(s), n - 1)
        mix = T.smooth(s - k)
        f = self.map.sea(T.blank(), (1 - mix) * self.maps[k] + mix * self.maps[k + 1])
        T.put(f, self.map.land)
        T.put(f, self.names, T.fade(t, self.BEGIN + n * self.EACH + 0.2, ease=0.9))
        T.put(f, self.axis)
        for j, (off, on) in enumerate(self.bars):
            lit = T.fade(s, j, ease=0.6)
            T.put(f, off, 1 - lit)
            T.put(f, on, lit)
        return f


class Buoys:
    """The 28 edges between two buoys of the North Pacific, one after the other. Two of them have another delay than the buoys."""

    WINDOW = (176, 248, 10, 61)
    BEGIN, EACH, DRAW = 0.8, 0.6, 1.1  # time between two arrows, and time to draw one
    seconds = BEGIN + 31 * EACH + 2.6
    RIGHT, OTHER = "#ffb347", "#ffffff"

    def __init__(self):
        self.map = T.PacificMap(window=self.WINDOW, ticks=False, land_scale=0.6)
        e = pd.read_csv(T.ROOT / "results/14_buoy_edges.csv")
        s = pd.read_csv(T.ROOT / "results/03_buoy_stations.csv").set_index("station")
        s = s[s.validation == 1]
        e["close"] = (e.edge_lag_h - e.buoy_lag_h).abs() <= 12
        print(
            len(e),
            "edges, right direction",
            int((e.buoy_lag_h > 0).sum()),
            "within 12 h",
            int(e.close.sum()),
            "buoys",
            len(s),
        )
        self.edges = []
        for r in e.sort_values(["close", "source"], ascending=[False, True]).itertuples():
            a, b = s.loc[r.source], s.loc[r.target]
            self.edges.append((self._arrow(a, b, r.close), r.close))
        self.buoys = T.layer(
            lambda fig: [
                K.hexagon(fig, *self.map.place(v.node_lon % 360, v.node_lat), coasts.COAST, 15, "#a3271a", 2.2)
                for v in s.itertuples()
            ]
        )
        self.words = T.layer(self._words)

    def _arrow(self, a, b, close):
        y, x = (
            np.ravel(v)
            for v in great_circle(
                *(np.array([float(v)]) for v in (a.node_lat, a.node_lon % 360, b.node_lat, b.node_lon % 360)),
                np.linspace(0, 1, 90),
            )
        )
        px, py = self.map.place(x, y)
        length = np.append(0, np.hypot(np.diff(px), np.diff(py)).cumsum())
        keep = (length <= length[-1] - 17) & (length >= 13)
        x, y = px[keep], py[keep]
        return T.threads(
            T.layer(lambda fig: T.draw_arrow(fig, x, y, self.RIGHT if close else self.OTHER, 3.4, 19, 2.2)), x, y
        )

    PLACES = (217, 235)

    def _words(self, fig):
        ax = T.slide_axes(fig)
        for lon, words in zip(self.PLACES, ("right direction", "delay within 12 hours")):
            x, y = self.map.place(lon, 13.2)
            ax.text(x, y + 22, words, ha="center", va="center", fontsize=15, color="white", path_effects=F.halo(3.4))

    def frame(self, t):
        f = self.map.sea(T.blank(), K.calm(self.map))
        T.put(f, self.map.land)
        since = [
            t - self.BEGIN - self.EACH * (k + (0 if close else 2)) for k, (_, close) in enumerate(self.edges)
        ]  # the two others come after a short pause
        for (a, _), s in zip(self.edges, since):
            T.grow(f, a, T.smooth(s / self.DRAW))
        T.put(f, self.buoys)
        T.put(f, self.words, T.fade(t, 0.3))
        done = [k for k, s in enumerate(since) if s > 0.8 * self.DRAW]
        for lon, n in zip(self.PLACES, (len(done), sum(self.edges[k][1] for k in done))):
            x, y = self.map.place(lon, 13.2)
            T.put(f, T.layer_cache(f"{n} of 28", round(x), round(y) - 58, 30, "center"), T.fade(t, 0.3))
        return f


class South:
    """Ten edges between buoys off eastern Australia. Then the whole Pacific, with the part that no free buoy tests."""

    WINDOW = (143, 164.4, -39.6, -24.43)
    ZOOM = 5.4
    seconds, slow = 9.6, 1.9

    def __init__(self):
        self.near, self.wide = T.PacificMap(window=self.WINDOW, ticks=False, land_scale=0.34), T.PacificMap(ticks=False)
        s = pd.read_csv(T.ROOT / "results/14b_south_buoys.csv").set_index("station")
        s = s[s.longitude < 180]
        e = pd.read_csv(T.ROOT / "results/14b_south_edges.csv")
        print(
            len(e), "edges, right direction", int((e.buoy_lag_h > 0).sum()), "same time", int((e.buoy_lag_h == 0).sum())
        )
        self.edges = []
        shift = {}
        for r in e.sort_values("distance_km").itertuples():
            k = shift.get(r.source, 0)
            shift[r.source] = k + 1
            self.edges.append(
                (
                    T.layer(
                        lambda fig, r=r, k=k: self._arrow(
                            fig, s.loc[r.source], s.loc[r.target], r.buoy_lag_h > 0, r.distance_km
                        )
                    ),
                    r.buoy_lag_h > 0,
                )
            )
        self.edges.sort(key=lambda v: not v[1])
        self.buoys = T.layer(lambda fig: self._buoys(fig, s))
        wide = self.wide
        lat, lon = np.meshgrid(wide.masks.latitude.values, wide.masks.longitude.values, indexing="ij")
        belt = T.smooth((-lat - 38) / 6)
        base = K.calm(wide)
        self.wide_colour = base * (1 - 0.72 * belt.reshape(-1).repeat(2)[:, None]) + 0.72 * belt.reshape(-1).repeat(2)[
            :, None
        ] * np.array(to_rgb("#d7301f"))
        self.wide_words = T.layer(self._untested)
        self.wide_buoys = T.layer(lambda fig: self._all(fig, s))

    def _arrow(self, fig, a, b, right, km):
        (x0, y0), (x1, y1) = self.near.place(a.node_lon, a.node_lat), self.near.place(b.node_lon, b.node_lat)
        u = np.linspace(0, 1, 80)
        bend = (
            0.0 if km < 230 else 0.16 * (km / 480) ** 0.6
        )  # long edges bend to the side of the sea, so that all are visible
        px, py = (
            x0 + (x1 - x0) * u - (y1 - y0) * bend * 4 * u * (1 - u),
            y0 + (y1 - y0) * u + (x1 - x0) * bend * 4 * u * (1 - u),
        )
        length = np.append(0, np.hypot(np.diff(px), np.diff(py)).cumsum())
        keep = (length <= length[-1] - 19) & (length >= 15)
        T.draw_arrow(fig, px[keep], py[keep], Buoys.RIGHT if right else "white", 4, 21, 2.4)

    def _buoys(self, fig, s):
        ax = T.slide_axes(fig)
        for name, v in zip(s.index, s.itertuples()):
            x, y = self.near.place(v.node_lon, v.node_lat)
            K.hexagon(fig, x, y, coasts.COAST, 17, "#a3271a", 2.4)
            ax.text(
                x - 24,
                y,
                name.replace("_", " "),
                ha="right",
                va="center",
                fontsize=14,
                fontweight="bold",
                color="white",
                path_effects=F.halo(3.2),
            )

    def _all(self, fig, s):
        north = pd.read_csv(T.ROOT / "results/03_buoy_stations.csv")
        for v in (*s.itertuples(), *north[north.validation == 1].itertuples()):
            K.hexagon(fig, *self.wide.place(v.node_lon % 360, v.node_lat), coasts.COAST, 11, "#a3271a", 1.7)
        T.slide_axes(fig)

    def _untested(self, fig):
        ax = T.slide_axes(fig)
        x, y = self.wide.place(232, -50)
        ax.text(
            x,
            y,
            "no free buoy record found",
            ha="center",
            va="center",
            fontsize=25,
            fontweight="bold",
            color="white",
            path_effects=F.halo(4.6),
        )
        ax.text(
            x,
            y + 38,
            "the long paths from the south are untested",
            ha="center",
            va="center",
            fontsize=15,
            color="white",
            path_effects=F.halo(3.4),
        )

    def frame(self, t):
        change = T.fade(t, self.ZOOM, ease=1.0)
        f = T.blank()
        if change < 1:
            self.near.sea(f, K.calm(self.near))
            T.put(f, self.near.land)
            done = 0
            for k, (a, right) in enumerate(self.edges):
                shown = T.fade(t, 0.6 + 0.26 * k + (0.5 if not right else 0), ease=0.35)
                T.put(f, a, shown)
                done += int(shown > 0.5 and right)
            T.put(f, self.buoys)
            x, y = round(self.near.place(159.4, 0)[0]), 800
            T.put(f, T.layer_cache(f"{done} of 10", x, y, 34, "center"), T.fade(t, 0.3))
            T.put(f, T.layer_cache("right direction", x, y + 84, 15, "center"), T.fade(t, 0.3))
        if change > 0:
            g = self.wide.sea(T.blank(), self.wide_colour)
            T.put(g, self.wide.land)
            T.put(g, self.wide_buoys)
            T.put(g, self.wide_words, T.fade(t, self.ZOOM + 0.9))
            f = f + change * (g - f)
        return f


class Answers:
    """The four answers, one map for each."""

    part = K.BROAD
    HALF = 562
    FIRST, EACH = 0.4, 1.0
    seconds, slow = FIRST + 4 * EACH + 1.2, 1.8
    WORDS = (
        ("From the storm belts", "to the equator and to the east"),
        ("The largest swell", "comes from one side"),
        ("The longest swell", "shows the far sources"),
        ("The far supply", "follows the season"),
    )

    def __init__(self):
        edges, nodes = W.load_network()
        tested = nodes.tested.to_numpy(bool)
        out = np.where(tested, np.bincount(edges.source, weights=edges.q, minlength=len(nodes)), np.nan)
        d = np.load(change_data.FILE)

        def on_map(source, q):
            v = np.full(len(LAT), np.nan)
            v[source] = np.where(q > 0, q, np.nan)
            return v

        near, far = coasts.near_coast("Hawaii (north shore)"), coasts.far_coast("Hawaii, south side")
        values = [
            (out, np.arange(0, 201, 25), T.ListedColormap(T.AMOUNT(np.linspace(0, 1, 8)))),
            (on_map(near[1], near[3]), Q_LEVELS, Q),
            (on_map(far[1], far[3]), Q_LEVELS, Q),
            *((on_map(d["source_0"], d[f"{h}_0"]), Q_LEVELS, Q) for h in ("winter", "summer")),
        ]
        self.maps = []
        for k in range(4):
            left, top = K.LEFT + (k % 2) * (K.RIGHT - K.LEFT - self.HALF), K.TOP + (k // 2) * K.DOWN
            self.maps.append(T.PacificMap((left / T.DPI, top / T.DPI, self.HALF / T.DPI), ticks=False, land_scale=0.7))
        self.colours = [stepped(self.maps[min(k, 3)], *v) for k, v in enumerate(values)]
        self.marks = [
            T.layer(self._arrows),
            *(
                T.layer(lambda fig, m=m, lat=lat: K.hexagon(fig, *m.place(202, lat), coasts.COAST, 11, "#a3271a", 1.8))
                for m, lat in zip(self.maps[1:], (22, 18, 18))
            ),
        ]
        self.chips = [(T.layer(lambda fig, k=k: self._chip(fig, k, True))) for k in range(4)]
        self.on = [T.layer(lambda fig, k=k: self._number(fig, k)) for k in range(4)]
        self.share = [self._share(self.maps[3], w) for w in ("29%", "70%")]

    def _share(self, m, words):
        x, y = m.place(259, -26)
        return T.layer(
            lambda fig: T.slide_axes(fig).text(
                x,
                y,
                words,
                ha="center",
                va="center",
                fontsize=24,
                fontweight="bold",
                color="white",
                path_effects=F.halo(4),
            )
        )

    def _arrows(self, fig):
        m = self.maps[0]
        for (a, b), (c, d), (e, g) in (
            ((176, -46), (206, -44), (228, -8)),
            ((222, -47), (250, -44), (268, -6)),
            ((160, 41), (186, 40), (206, 15)),
        ):
            u = np.linspace(0, 1, 80)
            x, y = ((1 - u) ** 2 * p + 2 * u * (1 - u) * q + u**2 * r for p, q, r in ((a, c, e), (b, d, g)))
            T.draw_arrow(fig, *m.place(x, y), T.FLOW, 5, 22, 3)

    def _number(self, fig, k):
        x, y = self.maps[k].box[0] * T.DPI + 30, self.maps[k].box[1] * T.DPI + 30
        ax = T.slide_axes(fig)
        ax.plot(x, y, "o", ms=17, mfc=K.OURS, mec="white", mew=1.8)
        ax.text(
            x, y + 0.5, str(k + 1), ha="center", va="center_baseline", fontsize=13.5, fontweight="bold", color="white"
        )

    def _chip(self, fig, k, on):
        ax = T.slide_axes(fig)
        y = K.TOP + 22 + 112 * k
        ax.plot(T.COLUMN + 20, y, "o", ms=19, mfc=K.OURS, mec="none")
        ax.text(
            T.COLUMN + 20,
            y + 0.5,
            str(k + 1),
            ha="center",
            va="center_baseline",
            fontsize=14.5,
            fontweight="bold",
            color="white",
        )
        ax.text(T.COLUMN + 56, y - 4, self.WORDS[k][0], va="center", fontsize=18, fontweight="bold", color=T.INK)
        ax.text(T.COLUMN + 56, y + 32, self.WORDS[k][1], va="center", fontsize=16, color=T.SOFT)

    def frame(self, t):
        f = T.blank()
        for k, m in enumerate(self.maps):
            s = t - self.FIRST - k * self.EACH
            lit = T.fade(s, 0, ease=0.6)
            colour = self.colours[k]
            if k == 3:
                turn = T.fade(s, 1.0, ease=0.7)
                colour = (1 - turn) * colour + turn * self.colours[4]
            m.sea(f, (1 - lit) * K.calm(m) + lit * colour)
            T.put(f, m.land)
            T.put(f, self.marks[k], lit)
            if k == 3:
                T.put(f, self.share[0], lit * (1 - T.fade(s, 1.0, ease=0.4)))
                T.put(f, self.share[1], T.fade(s, 1.3, ease=0.4))
            T.put(f, self.on[k])
            T.put(f, self.chips[k], lit)
        return f


class Limits:
    """Left: more than a million edges become a map of the sources and a map of the sinks. Right: what an edge does not say."""

    HALF = 562
    seconds, slow = 8.2, 1.5
    PLACES = ((184, 44), (216, 27), (252, 2))
    NAMES = ("sources", "no chains", "sinks", "no forecast")

    def __init__(self):
        edges, nodes = W.load_network()
        lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
        tested = nodes.tested.to_numpy(bool)
        self.map = [
            T.PacificMap(
                (
                    (K.LEFT + (k % 2) * (K.RIGHT - K.LEFT - self.HALF)) / T.DPI,
                    (K.TOP + (k // 2) * K.DOWN) / T.DPI,
                    self.HALF / T.DPI,
                ),
                ticks=False,
                land_scale=0.7,
            )
            for k in range(4)
        ]
        rng = np.random.default_rng(7)
        pick = edges.iloc[rng.choice(len(edges), 1500, replace=False)]
        a, b = pick.source.to_numpy(), pick.target.to_numpy()
        y, x = great_circle(lat[a], lon[a], lat[b], lon[b], np.linspace(0, 1, 25))
        colour = np.where((np.abs(lat[b]) < np.abs(lat[a]))[:, None], to_rgb(T.FLOW), to_rgb("#9fd6ff"))
        self.lines = [
            T.layer(
                lambda fig, m=m: m.axes(fig).add_collection(
                    LineCollection(np.stack([x, y], -1), colors=colour, linewidths=0.6, alpha=0.55)
                )
            )
            for m in self.map[::2]
        ]
        self.colours = []
        for m, end in zip(self.map[::2], ("source", "target")):
            v = np.where(tested, np.bincount(edges[end], weights=edges.q, minlength=len(nodes)), np.nan)
            self.colours.append(stepped(m, v, np.arange(0, 201, 25), T.ListedColormap(T.AMOUNT(np.linspace(0, 1, 8)))))
        self.names = T.layer(self._names)
        self.steps = [
            T.layer(lambda fig, k=k: self._step(fig, self.map[1], *self.PLACES[k : k + 2])) for k in range(2)
        ] + [T.layer(lambda fig: self._step(fig, self.map[3], self.PLACES[0], (240, 6)))]
        self.cells = T.layer(self._cells)
        self.cross = T.layer(self._cross)
        x3, y3 = self.map[3].place(240, 6)
        self.question = T.layer(
            lambda fig: T.slide_axes(fig).text(
                x3 + 62,
                y3 + 2,
                "?",
                ha="center",
                va="center",
                fontsize=50,
                fontweight="bold",
                color=coasts.COAST,
                path_effects=F.halo(5),
            )
        )

    def _names(self, fig):
        for m, name in zip(self.map, self.NAMES):
            T.slide_axes(fig).text(
                m.box[0] * T.DPI + 14,
                m.box[1] * T.DPI + 12,
                name,
                va="top",
                fontsize=16,
                fontweight="bold",
                color="white",
                path_effects=F.halo(3.6),
            )

    def _step(self, fig, m, start, end):
        (x0, y0), (x1, y1) = m.place(*start), m.place(*end)
        u = np.linspace(0, 1, 60)
        px, py = x0 + (x1 - x0) * u, y0 + (y1 - y0) * u - 46 * u * (1 - u)
        length = np.append(0, np.hypot(np.diff(px), np.diff(py)).cumsum())
        keep = (length <= length[-1] - 20) & (length >= 18)
        T.draw_arrow(fig, px[keep], py[keep], T.FLOW, 5, 24, 3)

    def _cells(self, fig):
        ax = T.slide_axes(fig)
        for m, name, p, colour, (dx, dy) in (
            (self.map[1], "A", self.PLACES[0], K.CELL_A, (0, 36)),
            (self.map[1], "B", self.PLACES[1], "#7fb93c", (0, -62)),
            (self.map[1], "C", self.PLACES[2], K.CELL_B, (0, 36)),
            (self.map[3], "A", self.PLACES[0], K.CELL_A, (0, 36)),
            (self.map[3], "B", (240, 6), K.CELL_B, (0, 36)),
        ):
            x, y = m.place(*p)
            K.hexagon(fig, x, y, colour, 17)
            ax.text(
                x + dx,
                y + dy,
                name,
                ha="center",
                va="center",
                fontsize=16,
                fontweight="bold",
                color="white",
                path_effects=F.halo(3.4),
            )

    def _cross(self, fig):
        x, y = self.map[1].place(*self.PLACES[1])
        ax = T.slide_axes(fig)
        for colour, width in (("white", 12), (K.WRONG, 7)):
            for s in (-1, 1):
                ax.plot([x - 30, x + 30], [y - 30 * s, y + 30 * s], color=colour, lw=width, solid_capstyle="round")

    def frame(self, t):
        f = T.blank()
        lit, lines = T.fade(t, 1.8, ease=1.2), T.fade(t, 0.2, ease=0.6) * (1 - T.fade(t, 1.6, ease=1.2))
        for m, colour, net in zip(self.map[::2], self.colours, self.lines):
            m.sea(f, (1 - lit) * K.calm(m) + lit * colour)
            T.put(f, net, lines)
            T.put(f, m.land)
        for m in self.map[1::2]:
            m.sea(f, K.calm(m))
            T.put(f, m.land)
        for a, begin in zip(self.steps, (3.4, 4.2, 6.1)):
            K.wipe(f, a, T.smooth((t - begin) / 0.7))
        T.put(f, self.cells)
        T.put(f, self.cross, T.fade(t, 5.2, ease=0.35))
        T.put(f, self.question, T.fade(t, 6.9, ease=0.35))
        T.put(f, self.names)
        return f
