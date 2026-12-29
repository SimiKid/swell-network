"""
The scenes from the random networks to the four rules:

  against, basins, richer, arrows, hawaii, two, times, moving, constants, australia, rules
"""

import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb

import cinema as C
import kit as K
import stage as T
from cinema import SOUTH, WIDE as OCEAN, Scene, World
from stage import F
import checks
import coasts
import nets
from scenes_method import on_ground
from src import lowpoly
from src.geo import great_circle

INF = np.inf
GREY = "#c3d0dd"


class Dark(Scene):
    """A scene with charts or small maps in front of the sea, which is nearly dark. It can open with a question."""

    question, kind, DEEP = "", "full", 0.8

    def __init__(self):
        self.map = World(window=self.window, kind=self.kind)
        self.card = C.card(self.question)
        self.prepare()

    def prepare(self):
        """Everything that has to be drawn once."""

    def ground(self, t, phase):
        f = T.put(self.map.sea(T.blank(), C.calm(self.map, 1.6 * phase, to_rgb("#17457a"))), self.map.land)
        return (1 - self.DEEP) * f + self.DEEP * C.DARK

    def opening(self, f, t):
        return C.show_card(f, self.card, t) if self.question else f

    def over(self, f, t):
        if self.question:
            C.show_card(f, self.card, t)
        return self.show(f, t) if t > 0 else f

    def show(self, f, t):
        return f


def titles(names, y=128):
    """The names above two small maps."""

    def draw(fig):
        ax = T.slide_axes(fig)
        for x, name, colour in names:
            ax.text(x, y, name, va="baseline", fontsize=17, fontweight="bold", color=colour)

    return T.layer(draw)


LEFTS, WIDE = (64, 836), 740  # two small maps next to each other


class Against(Dark):
    """Two maps with 700 edges each, and four measures below them."""

    name, question, stops = "against", "Swell, or only the\nshape of the map?", (0.0, 7.4, 9.2, 11.0, 12.8, 14.6, 16.2)
    tags = ((0.3, INF, "Null model"),)
    ROWS = (
        ("towards the equator", 0.880, 0.636, "{:.0f}%"),
        ("towards the east", 0.836, 0.497, "{:.0f}%"),
        ("with a reverse edge (reciprocity)", 0.024, 0.237, "{:.0f}%"),
        ("clustering", 0.294, 0.224, "{:.2f}"),
    )
    SLOW = 1.8

    def prepare(self):
        class Film(nets.Against):
            HALF = WIDE

            def __init__(self):
                """The parts that the film needs are set below."""

        b, r = nets.Base(), nets.random_networks()
        e = self.film = Film()
        e.map = [C.Pane(x, 150, WIDE) for x in LEFTS]
        rng = np.random.default_rng(3)
        e.lines = []
        for s, t in (b.real, (r["plain_s"], r["plain_t"])):
            pick = rng.choice(len(s), 700, replace=False)
            i, j = s[pick], t[pick]
            y, x = great_circle(b.lat[i], b.lon[i], b.lat[j], b.lon[j], np.linspace(0, 1, 31))
            inside = (x > 118).all(1) & (x < 292).all(1)
            towards = (np.abs(b.lat[j]) < np.abs(b.lat[i]))[inside]
            e.lines.append(
                (
                    x[inside],
                    y[inside],
                    towards,
                    rng.uniform(0.4, 1.4, 700)[inside],
                    np.clip(b.distance[i, j] / 2600, 0.35, 2.2)[inside],
                )
            )
        self.whole = [T.layer(lambda fig, k=k: e._edges(fig, k, 99.0)) for k in range(2)]
        self.names = titles(((LEFTS[0], "our network", K.OURS), (LEFTS[1], "random network, same distances", GREY)))
        self.captions = [T.layer(lambda fig, k=k: self._caption(fig, k)) for k in range(4)]
        self.key = C.edge_key(((K.TOWARDS, "towards the equator"), (K.AWAY, "all others")), y=164)

    def row(self, k):
        return 694 + 90 * k

    def _caption(self, fig, k):
        ax = T.slide_axes(fig)
        for x in LEFTS:
            ax.text(x, self.row(k) + 30, self.ROWS[k][0], va="baseline", fontsize=15.5, color=T.SOFT)

    def show(self, f, t):
        e, s = self.film, (t - 0.6) / self.SLOW
        for k, m in enumerate(e.map):
            m.sea(f, K.calm(m), T.fade(t, 0.3, ease=0.7))
            if s >= e.RUN:
                T.put(f, self.whole[k])
            elif s > 0.4:
                T.put(f, T.layer(lambda fig, k=k: e._edges(fig, k, s)))
            T.put(f, m.land, T.fade(t, 0.3, ease=0.7))
        T.put(f, self.names, T.fade(t, 0.5))
        T.put(f, self.key, T.fade(t, 1.0))
        for k, (_, *values, form) in enumerate(self.ROWS):
            since = t - self.stops[k + 1]
            if since <= 0:
                break
            T.put(f, self.captions[k], T.fade(since, 0.1))
            grow = T.smooth((since - 0.2) / 1.2)
            for x, value, colour, tone in zip(LEFTS, values, (K.OURS, K.CHANCE), (K.OURS, GREY)):
                y = self.row(k) + 42
                K.bar(f, x, y, x + WIDE, y + 20, K.TRACK, T.fade(since, 0.1))
                K.bar(f, x, y, x + WIDE * value * grow, y + 20, colour)
                T.put(
                    f,
                    K.words(form.format((100 if "%" in form else 1) * value * grow), x + WIDE, round(self.row(k)) - 6, 22, tone, True, "right"),
                    T.fade(since, 0.2, ease=0.3),
                )
        return C.rise(f, C.answer(0), t - self.stops[5] - 0.2)


class Basins(Scene):
    """The five communities of the network, what flows between them, and how much of this is geography."""

    name = "basins"
    BEGIN, EACH = 0.4, 1.3
    stops = 0.0, 8.0, 12.6, 14.8
    tags = ((0.3, INF, "Communities"),)
    ORDER = (  # community, colour, name, place of the name
        (1, "#2f80cf", "western\nNorth Pacific", (160, 26)),
        (3, "#2bb39c", "north-east\nPacific", (217, 30)),
        (4, "#e2604a", "central\nSouth Pacific", (203, -27)),
        (2, "#efb440", "south-east\nPacific", (262, -36)),
        (5, "#a9cfe4", "Tasman Sea and\nIndian Ocean", (152, -48)),
    )
    FLOWS = (
        ((169, 14), (207, 21)),
        ((214, -34), (245, -31)),
        ((210, -17), (222, 6)),
        ((172, -44), (190, -39)),
    )  # 1 to 3, 4 to 2, 4 to 3, 5 to 4

    def __init__(self):
        self.map = m = World()
        d = pd.read_csv(T.ROOT / "results/10_node_communities.csv").set_index("node_id")
        labels = d.community.reindex(range(int(m.masks.node_id.max()) + 1)).fillna(0).to_numpy(float)
        grid = np.nan_to_num(F.node_grid(m.masks, labels)).astype(int)
        self.cells = [(grid == k).reshape(-1).repeat(2)[:, None] for k, *_ in self.ORDER]
        print("cells", [int(v.sum() / 2) for v in self.cells])
        shown = np.where(np.isin(grid, (1, 2, 3, 4, 5)), grid, 0)
        lines = lowpoly.cell_borders(m.masks, shown)
        self.borders = T.layer(
            lambda fig: m.axes(fig).add_collection(
                LineCollection(lines, colors="#0b1c36", linewidths=2.2, capstyle="round")
            )
        )
        self.names = [T.layer(lambda fig, v=v: self._name(fig, *v[2:])) for v in self.ORDER]
        self.arrows = [
            T.threads(
                T.layer(lambda fig, a=a, b=b: T.draw_arrow(fig, *self._way(a, b), "#ffffff", 9, 36, 4)),
                *self._way(a, b),
            )
            for a, b in self.FLOWS
        ]
        self.card = C.card("Who belongs\ntogether?")
        self.inside = C.number("77%", "of the weight\nstays inside\na basin", C.COLUMN, 150, size=36)
        self.bars = [T.layer(lambda fig, k=k: self._bar(fig, k)) for k in range(2)]

    def _name(self, fig, name, at):
        x, y = self.map.place(*at)
        T.slide_axes(fig).text(
            x,
            y,
            name,
            ha="center",
            va="center",
            fontsize=20,
            fontweight="bold",
            color="white",
            linespacing=1.25,
            path_effects=F.halo(4.4),
        )

    def _way(self, a, b):
        (x0, y0), (x1, y1) = self.map.place(*a), self.map.place(*b)
        u = np.linspace(0, 1, 80)
        return x0 + (x1 - x0) * u + (y1 - y0) * 0.35 * u * (1 - u), y0 + (y1 - y0) * u - (x1 - x0) * 0.35 * u * (1 - u)

    BARS = ((0.460, "our network", K.OURS), (0.376, "random network", K.CHANCE))

    def _bar(self, fig, k):
        ax = T.slide_axes(fig)
        if k == 0:
            ax.text(C.COLUMN, 410, "Modularity", va="baseline", fontsize=17, fontweight="bold", color="white")
            ax.text(C.COLUMN, 440, "without weights", va="baseline", fontsize=13, color=T.SOFT)
        for j, line in enumerate(self.BARS[k][1].split("\\n")):
            ax.text(C.COLUMN, 540 + 122 * k + 28 * j, line, va="baseline", fontsize=13, color=T.SOFT)

    def ground(self, t, phase):
        m = self.map
        light = m.shade(np.zeros(m.masks.node.shape), phase=1.6 * phase, ripple=1.0)[0][:, None]
        colour = np.repeat(np.array(to_rgb("#143a63"))[None], len(light), 0)
        for k, (cells, (_, tone, *_)) in enumerate(zip(self.cells, self.ORDER)):
            a = T.fade(t, self.BEGIN + self.EACH * k, ease=1.0)
            colour = colour + a * cells * (0.88 * np.array(to_rgb(tone)) - colour)
        return T.put(m.sea(T.blank(), colour * light), m.land)

    def opening(self, f, t):
        return C.show_card(f, self.card, t)

    def over(self, f, t):
        C.show_card(f, self.card, t)
        T.put(f, self.borders, 0.85 * T.fade(t, self.BEGIN + self.EACH * 3.6, ease=1.0))
        for k, a in enumerate(self.arrows):
            T.grow(f, a, T.smooth((t - self.stops[1] - 1.0 - 0.5 * k) / 1.1))
        for k, item in enumerate(self.names):
            C.rise(f, item, t - self.BEGIN - self.EACH * k - 0.3)
        C.rise(f, self.inside, t - self.stops[1] - 0.2)
        for k, (value, _, colour) in enumerate(self.BARS):
            s = t - self.stops[2] - 0.2 - 0.5 * k
            if s <= 0:
                break
            T.put(f, self.bars[k], T.fade(s, 0))
            y, grow = 478 + 122 * k, T.smooth(s / 1.2)
            K.bar(f, C.COLUMN, y, C.COLUMN + 270, y + 26, K.TRACK, T.fade(s, 0))
            K.bar(f, C.COLUMN, y, C.COLUMN + 270 * value / 0.6 * grow, y + 26, colour)
            T.put(
                f,
                K.words(f"{value * grow:.2f}", C.COLUMN + 270, y + 32, 16, "#ffffff", True, "right"),
                T.fade(s, 0.1, ease=0.3),
            )
        return f


class Richer(Scene):
    """One source cell: what random networks say that know more and more, and then its real targets."""

    name, window = "richer", SOUTH
    stops = 1.6, 4.4, 7.2, 10.0, 12.6
    tags = ((0.2, INF, "Richer null models"),)
    ROWS = ("knows the\ndistance", "+ the compass\ndirection", "+ north, tropics\nor south")

    def __init__(self):
        self.map = m = World(window=SOUTH, kind="time")
        r, b = nets.random_networks(), nets.Base()
        self.found = [nets.mean_of("found", v) for v in ("distance", "+ direction", "+ latitude band")]
        self.grids = []
        for values in [*r["chance"], r["hit"].astype(float)]:
            every = np.full(len(b.pos), np.nan)
            every[b.ids] = values
            self.grids.append(F.node_grid(m.masks, every))
        self.at = m.place(b.lon[r["node"]], b.lat[r["node"]])
        self.colours = [self._colours(g, k == 3) for k, g in enumerate(self.grids)]
        self.mark = T.layer(lambda fig: K.hexagon(fig, *self.at, K.CELL_A, 26, width=3))
        self.label = T.layer(
            lambda fig: T.slide_axes(fig).text(
                self.at[0] - 34,
                self.at[1],
                "one source cell",
                ha="right",
                va="center",
                fontsize=20,
                fontweight="bold",
                color="white",
                path_effects=F.halo(4),
            )
        )
        self.scale = C.legend("Chance of an edge\nin per cent", T.AMOUNT, np.arange(0, 101, 12.5), (0, 50, 100), 8)
        self.rows = [
            C.number(f"{100 * v:.0f}%", words, C.COLUMN, 220 + 150 * k, size=30, below=15)
            for k, (v, words) in enumerate(zip(self.found, self.ROWS))
        ]
        self.real = C.number("real targets", "of this cell", C.COLUMN, 700, size=20, below=15)
        self.line = C.Timeline([(v / 100, f"{v}%") for v in range(0, 101, 20)], [], "100%")
        self.title = T.layer(
            lambda fig: T.slide_axes(fig).text(
                64,
                976,
                "share of our edges that the random network finds",
                va="baseline",
                fontsize=15,
                fontweight="bold",
                color="white",
            )
        )

    def _colours(self, grid, real):
        has = np.isfinite(grid)
        step = np.clip(np.nan_to_num(grid) * 8, 0, 7).astype(int)
        colour = np.where(has[..., None], T.AMOUNT(np.linspace(0, 1, 8))[:, :3][step], to_rgb(T.NOT_NODES))
        if real:
            colour = np.where(
                (np.nan_to_num(grid) > 0.5)[..., None],
                to_rgb(T.FLOW),
                np.where(has[..., None], to_rgb("#143a63"), to_rgb(T.NOT_NODES)),
            )
        return colour.reshape(-1, 3).repeat(2, 0)

    def ground(self, t, phase):
        m = self.map
        light = m.shade(np.zeros(m.masks.node.shape), phase=1.6 * phase, ripple=1.0)[0][:, None]
        colour = np.repeat(np.array(to_rgb("#143a63"))[None], len(light), 0)
        for k, c in enumerate(self.colours):
            a = T.fade(t, self.stops[k] + 0.1, ease=1.3)
            colour = (1 - a) * colour + a * c
        return T.put(m.sea(T.blank(), colour * light), m.land)

    def over(self, f, t):
        T.put(f, self.mark, T.fade(t, 0.3))
        T.put(f, self.label, T.fade(t, 0.6))
        T.put(f, self.scale, T.fade(t, self.stops[0] + 0.2, self.stops[3] + 0.6))
        place = 0.0
        for k, item in enumerate(self.rows):
            C.rise(f, item, t - self.stops[k] - 1.2)
            place += T.smooth((t - self.stops[k] - 0.4) / 1.8) * (self.found[k] - (self.found[k - 1] if k else 0))
        C.rise(f, self.real, t - self.stops[3] - 0.9)
        if t > self.stops[0]:
            a, under = T.fade(t, self.stops[0] + 0.1), f[C.S * 950 :].copy()
            self.line.draw(f, place, f"{100 * place:.0f}%", [])
            T.put(f, self.title)
            f[C.S * 950 :] = under + a * (f[C.S * 950 :] - under)
        return f


class Arrows(Dark):
    """The edges between two buoys, in our network and in the best random network."""

    name, window, kind, stops = "arrows", OCEAN, "time", (1.4, 13.6, 27.2)
    tags = ((0.2, INF, "Null models and buoys"),)
    question = ""
    EACH, DRAW = 0.36, 0.8

    def prepare(self):
        class Film(nets.Arrows):
            def __init__(self):
                """The parts that the film needs are set below."""

        b, r = nets.Base(), nets.random_networks()
        pairs = nets.V.buoy_pairs()
        pairs[["node_first", "node_second"]] = b.pos[pairs[["node_first", "node_second"]]]
        nodes, film = np.unique(pairs[["node_first", "node_second"]].to_numpy()), Film()
        self.panes, self.sets = [C.Pane(x, 150, WIDE, nets.Arrows.WINDOW, 0.6) for x in LEFTS], []
        for m, (s, t) in zip(self.panes, (b.real, (r["rich_s"], r["rich_t"]))):
            have, found = set((s.astype(np.int64) * b.n + t).tolist()), []
            for p in pairs[pairs.lag != 0].itertuples():
                for i, j, right in ((p.node_first, p.node_second, p.lag > 0), (p.node_second, p.node_first, p.lag < 0)):
                    if int(i) * b.n + int(j) in have:
                        found.append((i, j, bool(right)))
            found.sort(key=lambda e: (not e[2], b.lon[e[0]]))
            print("edges between buoys", len(found), "right", sum(e[2] for e in found))
            self.sets.append(
                (
                    sum(e[2] for e in found),
                    len(found),
                    [film._thread(m, b, e) for e in found],
                    T.layer(
                        lambda fig, m=m: [
                            K.hexagon(fig, *m.place(b.lon[k], b.lat[k]), "#ffd84d", 13, "#a3271a", 1.9) for k in nodes
                        ]
                    ),
                )
            )
        self.names = titles(((LEFTS[0], "our network", K.OURS), (LEFTS[1], "best random network", GREY)))
        self.words = [
            K.words("edges point the way\nthe buoys show", LEFTS[0] + 300, 728, 16, T.SOFT),
            K.words("in this one, and 81% in the\nmean of 20 random networks", LEFTS[1] + 300, 728, 16, T.SOFT),
        ]
        self.key = C.edge_key((("#bfe6ff", "as the buoys show"), ("#ff4a35", "the other way")), y=164)

    def show(self, f, t):
        T.put(f, self.names, T.fade(t, 0.2))
        T.put(f, self.key, T.fade(t, self.stops[0] + 0.3))
        for k, (m, (right, n, arrows, buoys)) in enumerate(zip(self.panes, self.sets)):
            seen, begin = T.fade(t, 0.1, ease=0.7), self.stops[k] + 0.3
            m.sea(f, K.calm(m), seen)
            T.put(f, m.land, seen)
            for e, a in enumerate(arrows):
                T.grow(f, a, T.smooth((t - begin - self.EACH * e) / self.DRAW))
            T.put(f, buoys, T.fade(t, 0.5))
            tone, x = (K.OURS, LEFTS[0]) if k == 0 else (GREY, LEFTS[1])
            for e in range(n):
                on = T.fade(t, begin + self.EACH * e + 0.4, ease=0.35)
                K.bar(
                    f,
                    x + e * WIDE / 32,
                    860,
                    x + e * WIDE / 32 + 16,
                    892,
                    (K.OURS if k == 0 else K.CHANCE) if e < right else K.WRONG,
                    on,
                )
            shown = T.fade(t, begin + self.EACH * n + 0.6, ease=0.7)
            T.put(f, K.words(f"{right} of {n}", x, 716, 36, tone, True), shown)
            T.put(f, self.words[k], shown)
        return f


class Coast(Scene):
    """The sources of a coast light up when their swell leaves, and the swell runs to the coast."""

    window, kind, move = OCEAN, "time", 1.8
    WAIT = 0.3
    coasts, days, day, star = (), 4, 2.4, False
    numbers = ()  # number, words, place, side

    def __init__(self):
        with C.layout(panes=False, window=OCEAN, kind="time", size=1.35):
            self.film = self.make()
        self.scale = C.legend(
            self.LEGEND,
            T.ListedColormap(T.AMOUNT(0.16 + 0.84 * np.linspace(0, 1, 8))),
            coasts.Sources.LEVELS,
            (0, 0.1, 0.2, 0.3),
            8,
        )
        self.prepare()

    LEGEND = "Weight of the edge\nlink measure q"

    def prepare(self):
        end = self.WAIT + self.film.arrive
        self.stops = 0.0, end + 2.6
        self.texts = [(C.number(*v), end + 0.4) for v in self.numbers]

    def ground(self, t, phase):
        s, t = self.film, t - self.WAIT
        lit = T.smooth((t - s.leave_grid) / 0.35)
        flash = np.clip(1 - np.abs(t - s.leave_grid - 0.25) / 0.45, 0, 1)
        colour = (1 - lit[..., None]) * np.array(to_rgb("#143a63")) + lit[..., None] * s.colour
        colour = colour + 0.3 * flash[..., None] * (1 - colour)
        shade, _ = s.map.shade(np.where(lit > 0, s.step * lit, 0), phase=1.6 * phase, relief=0.55, ripple=0.8)
        return T.put(s.map.sea(T.blank(), colour.reshape(-1, 3).repeat(2, 0) * shade[:, None] * 1.02), s.map.land)

    def over(self, f, t):
        s, real, t = self.film, t, t - self.WAIT
        T.put(f, self.scale)
        if s.begin < t < s.arrive + 0.4:
            T.put(f, T.layer(lambda fig: s._pulses(fig, t)))
        reached = T.fade(t, s.arrive, ease=0.3)
        for (name, *_), (off, on) in zip(s.coasts, s.marks):
            T.put(f, off, 1 - reached)
            T.put(f, on, reached)
            for wave in range(2):
                age = (t - s.arrive - 0.7 * wave) / 1.5
                if 0 <= age < 1:
                    T.put(f, s.rings[name][int(age * 24)], 1 - age)
        for item, start in self.texts:
            C.rise(f, item, real - start)
        left = float(np.clip((s.arrive - t) / s.day, 0, s.days))
        n = min(max(round(left), 1), int(s.days))
        return s.timeline.draw(
            f, 1 - left / s.days, "arrival" if left == 0 else f"{n} day{'s' if n > 1 else ''} before", [reached]
        )


class Hawaii(Coast):
    name, tags = "hawaii", ((0.2, INF, "Incoming edges of one cell"),)
    numbers = (("247 sources", "to the north-west and the north, all within four days", 890, 650, "center", 48),)
    move = 2.2

    def make(self):
        return coasts.Sources([("Hawaii", coasts.near_coast("Hawaii (north shore)"), (0, 44, "center"))], 4, 2.4)

    def prepare(self):
        super().prepare()
        self.card = C.card("Who sends the\nswell of Hawaii?", y=850)

    def over(self, f, t):
        return C.show_card(super().over(f, t), self.card, t)


class Two(Coast):
    name, tags = "two", ((-1.0, INF, "Incoming edges of one cell"),)
    numbers = (
        ("275 sources", "of California", 700, 330, "center", 34),
        ("405 sources", "of central Chile", 760, 690, "center", 34),
    )

    def make(self):
        return coasts.Sources(
            [
                ("California", coasts.near_coast("California"), (32, 0, "left")),
                ("central Chile", coasts.near_coast("central Chile"), (-14, -44, "right")),
            ],
            4.5,
            2.2,
        )

    def prepare(self):
        super().prepare()
        self.stops = self.stops[1], self.stops[1] + 1.4

    def over(self, f, t):
        return C.rise(super().over(f, t), C.answer(1), t - self.stops[0] - 0.2)


class Times(Dark):
    """The sources of Hawaii by distance and travel time, the two speeds, and what they give at 3,000 km."""

    name, window, kind, question = "times", OCEAN, "time", "How good are the\ntravel times?"
    tags = ((0.3, INF, "Travel times of the edges"),)
    INSIDE, REAL = (0, 3.75, 6.2, 9.2), (0.4, 7.4, 12.4, 17.4)
    stops = 0.0, *REAL[1:]

    def prepare(self):
        class Film(checks.Times):
            BOX = (160, 170, 1360, 770)

        self.film = Film()
        self.fact = C.number(
            "15 to 19%", "faster than its\nswell, at Hawaii,\nCalifornia and\nChile", C.COLUMN, 330, size=30, below=16
        )

    def show(self, f, t):
        before, a = f.copy() if t < 0.7 else None, T.fade(t, 0.1, ease=0.6)
        on_ground(self.film, f, float(np.interp(t, self.REAL, self.INSIDE)))
        if before is not None:
            f = before + a * (f - before)
        return C.rise(f, self.fact, t - self.stops[2] + 1.6)


class Moving(Dark):
    """Left the storm stays and its swell travels, right the storm itself travels. Then the two checks and the range."""

    name, window, kind, question = "moving", OCEAN, "time", "Why too fast?"
    tags = ((0.3, INF, "False edges"),)
    RUN = 9.6
    stops = 0.0, 0.4 + RUN, 0.8 + 2 * RUN, 0.8 + 2 * RUN + 2.0, 0.8 + 2 * RUN + 3.6
    begins = 0.4, 0.8 + RUN

    def prepare(self):
        class Film(checks.Moving):
            HALF, TALL = WIDE, 100

        with C.layout(top=114):  # the small maps begin 36 pixels below `top`
            self.film = Film()
        self.facts = [
            C.number("30%", "of the edges are\ntoo fast for\ntheir period", C.COLUMN, 160, size=28, below=15),
            C.number("10%", "had a storm\non the spot", C.COLUMN, 350, size=28, below=15),
            C.number(
                "2.3 to 2.8", "days from\n3,000 km away\nto Hawaii", C.COLUMN, 560, size=28, below=15, colour=K.OURS
            ),
        ]

    def show(self, f, t):
        m_ = self.film
        T.put(f, m_.base, T.fade(t, 0.2))
        for k, m in enumerate(m_.map):
            seen, s = T.fade(t, 0.1, ease=0.7), max((t - self.begins[k]) / 1.15, 0.0)
            h = m_.sea(k, min(s, m_.t[-1]), m_.lon, m_.lat)
            shade, around = m.shade(5.0 * h, phase=1.8 * min(s, 7.6), relief=0.8, ripple=0.6)
            mean = 0.5 * h.ravel().repeat(2) + 0.5 * (around / 5.0)[m.triangles].mean(1)
            m.sea(f, T.AMOUNT(np.clip(0.07 + 0.93 * mean, 0, 1))[:, :3] * shade[:, None], seen)
            T.put(f, m.land, seen)
            T.put(f, m_.marks[k], seen)
            share = 0.0 if k == 0 else float(np.clip((s - m_.LEAVE) / (m_.ARRIVE - m_.LEAVE), 0, 1))
            star = T.fade(s, 0.3) * (
                1 - T.fade(s, m_.LEAVE + 0.2, ease=1.2) if k == 0 else 1 - T.fade(s, m_.ARRIVE + 0.6, ease=1.2)
            )
            x, y = m.place(m_.A[0] + share * (m_.B[0] - m_.A[0]), m_.A[1] + share * (m_.B[1] - m_.A[1]))
            if star > 0.003:
                T.put(
                    f,
                    T.layer(
                        lambda fig, x=x, y=y: T.slide_axes(fig).plot(
                            x, y - 38, marker=(8, 1, 0), ms=29, mfc=T.STORM, mec="#5e1408", mew=1.8
                        )
                    ),
                    star,
                )
            for j in range(2):
                K.wipe(f, m_.curves[k][j], float(np.clip(s / m_.END, 0, 1)))
                x, y, when = m_.peak(k, j)
                K.dot(f, x, y, 9, (K.CELL_A, K.CELL_B)[j], T.fade(s, when + 0.15, ease=0.25), "white", 2.4)
            r, c, colour, alpha = m_.joins[k]
            n = alpha.shape[1]
            T.put(f, (r, c, colour, alpha * np.clip(T.smooth((s - 6.6) / 1.3) * n - np.arange(n), 0, 1)[None, :, None]))
        for item, start in zip(self.facts, (self.stops[2] + 0.2, self.stops[2] + 1.0, self.stops[3] + 0.2)):
            C.rise(f, item, t - start)
        return f


class Constants(Dark):
    """The sources of Hawaii in 13 networks, and the main side of every coast in each of them."""

    name, window, kind, question = "constants", OCEAN, "time", "What if we choose\nother constants?"
    tags = ((0.3, INF, "Sensitivity"),)
    stops = 0.0, 7.4, 10.4
    FIRST, ROW = 214, 64

    def prepare(self):
        c = self.film = checks.Constants.__new__(checks.Constants)
        d = pd.read_csv(T.ROOT / "results/06b_sensitivity.csv")
        self.rows = []
        for variant, name in c.NAMES.items():
            v = d[d.variant == variant].set_index("coast")
            self.rows.append(
                (name, int(v.coast_sources["Hawaii (north shore)"]), [v.coast_sector[s] for _, s in c.COLUMNS])
            )
        n = [r[1] for r in self.rows]
        print(len(self.rows), "networks,", min(n), "to", max(n), {tuple(r[2]) for r in self.rows})
        self.heads = T.layer(lambda fig: self._heads(fig, 0)), T.layer(lambda fig: self._heads(fig, 1))
        self.names = [T.layer(lambda fig, k=k: self._name(fig, k)) for k in range(len(self.rows))]
        self.sides = [T.layer(lambda fig, k=k: self._sides(fig, k)) for k in range(len(self.rows))]
        self.facts = [
            C.number("184 to 289", "sources of Hawaii", C.COLUMN, 330, size=28, below=16),
            C.number("one side", "for every coast,\nin all networks", C.COLUMN, 500, size=28, below=16),
        ]

    def x(self, n):
        return 520 + 380 * n / 300

    def side(self, k):
        return 1110 + 122 * k

    def y(self, k):
        return self.FIRST + self.ROW * k

    def _heads(self, fig, part):
        ax = T.slide_axes(fig)
        if part == 0:
            ax.text(
                self.x(0), 128, "number of sources of Hawaii", va="center", fontsize=16, fontweight="bold", color=T.INK
            )
            ax.plot(
                [self.x(247)] * 2, [self.FIRST - 24, self.y(12) + 24], color=K.OURS, lw=1.8, ls=(0, (4, 3)), alpha=0.7
            )
        else:
            ax.text(
                self.side(0) - 44,
                128,
                "main side of every coast",
                va="center",
                fontsize=16,
                fontweight="bold",
                color=T.INK,
            )
            for k, (name, _) in enumerate(self.film.COLUMNS):
                ax.text(self.side(k), 166, name, ha="center", va="center", fontsize=13.5, color=T.SOFT)

    def _name(self, fig, k):
        T.slide_axes(fig).text(
            96,
            self.y(k),
            self.rows[k][0],
            va="center",
            fontsize=15.5,
            fontweight="bold" if k == 0 else "normal",
            color=K.OURS if k == 0 else T.SOFT,
        )

    def _sides(self, fig, k):
        for j, side in enumerate(self.rows[k][2]):
            a = np.radians(self.film.ANGLE[side])
            s = np.linspace(1, -1, 20)
            T.draw_arrow(
                fig,
                self.side(j) + 17 * np.sin(a) * s,
                self.y(k) - 17 * np.cos(a) * s,
                K.OURS if k == 0 else "#c3d0dd",
                5,
                18,
                0,
            )

    def show(self, f, t):
        T.put(f, self.heads[0], T.fade(t, 0.3))
        T.put(f, self.heads[1], T.fade(t, self.stops[1] + 0.2))
        for k, (_, n, _) in enumerate(self.rows):
            s, y = t - 0.5 - 0.42 * k, self.y(k)
            T.put(f, self.names[k], T.fade(s, 0, ease=0.4))
            grow, colour = T.smooth(s / 0.9), K.OURS if k == 0 else "#93a9c0"
            K.bar(f, self.x(0), y - 13, self.x(n * grow), y + 13, colour, 0.95)
            if s > 0:
                T.put(
                    f,
                    K.words(f"{n * grow:.0f}", round(self.x(300)) + 14, y - 18, 15.5, colour, True),
                    T.fade(s, 0.1, ease=0.3),
                )
            T.put(f, self.sides[k], T.fade(t, self.stops[1] + 0.4 + 0.12 * k, ease=0.4))
        C.rise(f, self.facts[0], t - self.stops[1] + 1.0)
        return C.rise(f, self.facts[1], t - self.stops[1] - 2.0)


class Australia(Scene):
    """The sheltered coast: its 23 sources, the numbers of the open sea, the swell from the south-west, and New Zealand."""

    WEST = (126.5, 126.5 + 38.4 * 16 / 9, -59.2, -20.8)
    name, window, move = "australia", WEST, 2.8
    stops = 0.8, 3.6, 8.4, 10.6
    tags = ((0.1, INF, "In-degree"),)

    def __init__(self):
        class Film(checks.Australia):
            WINDOW = self.WEST
            WAYS = (
                ((134, -50.5), (150, -47.5), (158, -43), (162.6, -37.8)),
                ((135, -55), (154, -53), (163, -48.5), (166.8, -41.5)),
                ((143, -57.6), (164, -56.5), (178, -51), (186, -43.5)),
            )

        with C.layout(panes=False, window=self.WEST, kind="full"):
            self.film = Film()
        a = self.film
        self.map = a.map
        self.scale = C.legend(
            "Sources of a cell\nin-degree",
            T.ListedColormap(T.AMOUNT(np.linspace(0.02, 1, 8))),
            a.LEVELS,
            (0, 90, 180, 270),
            8,
        )
        self.coast = T.layer(lambda fig: K.hexagon(fig, *self.map.place(152, -34), coasts.COAST, 24, "#a3271a", 3))
        x, y = self.map.place(152, -34)
        self.first = C.words(
            (("23 sources", 34, "#ffffff", True), ("eastern Australia", 18, "#eef5fb", False)),
            round(x) - 44,
            round(y) - 6,
            "right",
        )
        self.names = T.layer(
            lambda fig: [
                T.slide_axes(fig).text(
                    *self.map.place(lon, lat),
                    name,
                    ha="center",
                    va="center",
                    fontsize=17,
                    color="white",
                    path_effects=F.halo(3.6),
                )
                for lon, lat, name in ((146.6, -42.2, "Tasmania"), (170.6, -43.9, "New\nZealand"))
            ]
        )
        self.others = [
            C.number(n, words, *(round(v) for v in self.map.place(lon, lat)), "center", 34)
            for n, words, lon, lat in (
                ("170 to 230", "in the open sea", 164.2, -33.4),
                ("about 60", "behind New Zealand", 180.4, -34.6),
            )
        ]
        self.arrows = [
            T.threads(T.layer(lambda fig, x=x, y=y: T.draw_arrow(fig, x, y, "#ffffff", 9, 38, 5)), x, y)
            for x, y, _ in a.ways
        ]

    def ground(self, t, phase):
        a, shown = self.film, T.fade(t, self.stops[0] + 0.2, ease=1.4)
        shade, _ = a.map.shade(a.step * shown, phase=1.6 * phase, relief=0.6, ripple=0.9)
        colour = (1 - shown) * np.array(to_rgb("#17457a")) + shown * a.colour
        return T.put(a.map.sea(T.blank(), colour * shade[:, None] * (1 + 0.08 * shown)), a.map.land)

    def over(self, f, t):
        for k, a in enumerate(self.arrows):
            T.grow(f, a, T.smooth((t - self.stops[1] - 0.2 - 0.7 * k) / 2.6))
        T.put(f, self.names, T.fade(t, 0.1))
        T.put(f, self.coast, T.fade(t, 0.0))
        C.rise(f, self.first, t - 0.1)
        T.put(f, self.scale, T.fade(t, self.stops[0] + 0.4))
        C.rise(f, self.others[0], t - self.stops[0] - 1.6)
        return C.rise(f, self.others[1], t - self.stops[2] - 0.4)


class Rules(Dark):
    """Four coasts: every rule takes cells away, then the real sources light up."""

    name, question = "rules", "Can the map replace\nthe wave data?"
    tags = ((0.3, INF, "A network from the map alone"),)

    def prepare(self):
        class Film(coasts.Rules):
            HALF, EACH = 620, 2.3
            REVEAL = 0.7 + 4 * EACH + 0.5

        with C.layout(left=64, right=1328, top=130, column=1372):
            r = self.film = Film()
        with C.layout(left=64, right=1328, top=146, column=1372):
            r.rules = [
                (T.layer(lambda fig, k=k: r._rule(fig, k, False)), T.layer(lambda fig, k=k: r._rule(fig, k, True)))
                for k in range(4)
            ]
        with C.layout(left=64, right=1328, top=140, column=1372):
            r.key = T.layer(r._key)
        self.empty = np.array(to_rgb(T.SEA)) * 1.12
        self.shares = [T.layer(lambda fig, v=v: self._share(fig, *v[3:5])) for v in r.maps]
        self.stops = 0.0, r.REVEAL - 0.1, r.REVEAL + 2.4, r.REVEAL + 4.2
        self.past = C.words(
            (
                ("1 million years ago", 19, "#ffffff", True),
                ("plates moved 25 to 150 km,", 14.5, "#eef5fb", False),
                ("and a cell is 220 km wide", 14.5, "#eef5fb", False),
            ),
            1372,
            676,
        )

    def _share(self, fig, found, corner):
        left, top = corner
        T.slide_axes(fig).text(
            left + 0.43 * 620,
            top + (258 if top < 500 else 120),
            f"{100 * found:.0f}% found",
            ha="center",
            va="center",
            fontsize=28,
            fontweight="bold",
            color="white",
            path_effects=F.halo(4.4),
        )

    def show(self, f, t):
        r, s = self.film, (t - self.film.FIRST) / self.film.EACH
        real, seen = T.fade(t, r.REVEAL, ease=0.9), T.fade(t, 0.1, ease=0.6)
        for (m, alive, kind, *_, mark), share in zip(r.maps, self.shares):
            keep = np.zeros(alive.shape)
            for n in range(1, 5):
                gone = T.smooth((s - n) / 0.45) if n < 4 else 0.0
                keep = np.where(alive == n, T.smooth(s / 0.45) * (1 - gone), keep)
            colour = self.empty + keep[..., None] * (np.array(to_rgb(r.NAMED)) - self.empty)
            for n, c in ((1, r.FOUND), (2, r.MISSED)):
                colour = np.where((kind == n)[..., None], colour + real * (np.array(to_rgb(c)) - colour), colour)
            shade, _ = m.shade(3.0 * keep + 2.0 * real * (kind > 0), relief=0.6, ripple=0)
            m.sea(f, colour.reshape(-1, 3).repeat(2, 0) * (1 + 0.55 * (shade - np.median(shade)))[:, None], seen)
            T.put(f, m.land, seen)
            T.put(f, mark, seen)
            T.put(f, share, T.fade(t, r.REVEAL + 0.7, ease=0.9))
        T.put(f, r.names, seen)
        for k, (off, on) in enumerate(r.rules):
            lit = T.fade(t, r.FIRST + k * r.EACH, ease=0.4)
            T.put(f, off, (1 - lit) * seen)
            T.put(f, on, lit)
        T.put(f, r.key, T.fade(t, r.REVEAL))
        return C.rise(f, self.past, t - self.stops[2] - 0.2)
