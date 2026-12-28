"""
The sources of the coasts, and the four rules that use nothing but the map.

The time runs towards the arrival at the coast. A source lights up when its
swell leaves, which is its travel time before the arrival, and a pulse runs from
it to the coast. What moves comes from the edges: source, travel time and link
measure. The even speed on the way is only drawn.
"""

import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb

import kit as K
import stage as T
import storm
from stage import F
from src import geography as G
from src import network as W
from src import sources as S
from src.geo import gc_km, great_circle
from src.masks import load_masks, node_table

NODES = node_table(load_masks())
LAT, LON = NODES.latitude.to_numpy(), NODES.longitude.to_numpy()
COAST = "#ffd84d"


def near_coast(name):
    """Sources of a coast in the network, with travel time and q."""
    d = pd.read_csv(T.ROOT / "results/11_coast_sources.csv")
    d = d[d.coast == name]
    return int(d.coast_node.iloc[0]), d.source.to_numpy(), d.lag_h.to_numpy() / 24, d.q.to_numpy()


def far_coast(name):
    """Candidate sources of a target that pass the direction check."""
    passed = pd.read_csv(T.ROOT / "data/processed/far_direction.csv")
    passed = passed[(passed.target == name) & passed.pass_direction]
    lags = pd.read_csv(T.ROOT / "data/processed/far_sources.csv")
    d = passed.merge(lags[["target", "source", "lag_h"]], on=["target", "source"], validate="one_to_one")
    print(
        name,
        len(d),
        "sources,",
        int(d.across.sum()),
        "across the equator, longest",
        d.lag_h.max() / 24,
        "days; the storm is one of them:",
        bool(((d.latitude == storm.STORM[1]) & (d.longitude == storm.STORM[0])).any()),
    )
    return int(d.target_node.iloc[0]), d.source.to_numpy(), d.lag_h.to_numpy() / 24, d.q.to_numpy()


class Sources:
    """`coasts` holds (name, (node, sources, days, q), place of the name)."""

    LEVELS = np.arange(0, 0.41, 0.05)

    def __init__(self, coasts, days, day, star=False):
        self.map = T.PacificMap(T.TIME_BOX, ticks="latitude")
        self.coasts, self.days, self.day = coasts, days, day
        self.begin = 0.7
        self.arrive = self.begin + days * day
        self.seconds = self.arrive + 3.4
        self.q = np.full(len(LAT), np.nan)
        self.leave = np.full(len(LAT), np.inf)
        paths = []
        for name, (node, source, lag, q), _ in coasts:
            print(name, len(source), "sources, longest", lag.max(), "days")
            self.q[source] = q
            self.leave[source] = np.minimum(self.leave[source], self.arrive - np.minimum(lag, days) * day)
            y, x = great_circle(
                LAT[source],
                LON[source],
                np.full(len(source), LAT[node]),
                np.full(len(source), LON[node]),
                np.linspace(0, 1, 41),
            )
            paths.append((x, y, self.arrive - lag * day, lag * day))
        self.path = [np.concatenate(v) for v in zip(*paths)]
        grid = F.node_grid(self.map.masks, self.q)
        self.step = np.clip(np.digitize(np.nan_to_num(grid), self.LEVELS) - 1, 0, 7)
        self.leave_grid = np.nan_to_num(
            F.node_grid(self.map.masks, np.where(np.isfinite(self.leave), self.leave, 1e9)), nan=1e9
        )
        self.colour = T.AMOUNT(0.16 + 0.84 * np.linspace(0, 1, 8))[:, :3][self.step]
        self.marks = [
            (
                T.layer(lambda fig, c=c: self._coast(fig, c, "white")),
                T.layer(lambda fig, c=c: self._coast(fig, c, COAST)),
            )
            for c in coasts
        ]
        self.rings = {
            c[0]: [
                T.layer(
                    lambda fig, r=r, c=c: T.slide_axes(fig).plot(
                        *self.map.place(LON[c[1][0]], LAT[c[1][0]]),
                        "o",
                        ms=13 + 2.4 * r,
                        mfc="none",
                        mec="white",
                        mew=2.4 * (1 - r / 26),
                    )
                )
                for r in range(1, 25)
            ]
            for c in coasts
        }
        self.star = (
            T.layer(
                lambda fig: self.map.axes(fig).plot(
                    *storm.STORM, marker=(8, 1, 0), ms=20, mfc=T.STORM, mec="#5e1408", mew=1.5
                )
            )
            if star
            else None
        )
        self.star_name = (
            T.layer(
                lambda fig: self.map.axes(fig).text(
                    storm.STORM[0] - 3.6,
                    storm.STORM[1],
                    "storm of July 2022",
                    ha="right",
                    va="center",
                    fontsize=13,
                    fontweight="bold",
                    color="white",
                    path_effects=F.halo(3.2),
                )
            )
            if star
            else None
        )
        self.timeline = T.Timeline(
            [(1 - d / days, str(d)) for d in range(int(days) + 1)], [(1.0, "arrival")], f"{int(days)} days before"
        )
        self.timeline.names[0][1] = T.layer(lambda fig: None)  # at the arrival the word moves onto the bar

    def _coast(self, fig, coast, colour):
        name, (node, *_), (dx, dy, ha) = coast
        x, y = self.map.place(LON[node], LAT[node])
        K.hexagon(fig, x, y, colour, 14, "#a3271a", 2.2)
        T.slide_axes(fig).text(
            x + dx,
            y + dy,
            name,
            ha=ha,
            va="center",
            fontsize=19,
            fontweight="bold",
            color="white",
            path_effects=F.halo(4.2),
        )

    def _pulses(self, fig, t):
        x, y, leave, takes = self.path
        head = (t - leave) / takes
        place = np.linspace(0, 1, x.shape[1])
        lines, colours = [], []
        for k in np.flatnonzero((head > 0) & (t < leave + takes + 0.35)):
            h = min(head[k], 1.0)
            tail = min(0.5 / takes[k], 0.5)
            s = np.linspace(max(h - tail, 0), h, 12)
            if s[-1] - s[0] < 1e-3:
                continue
            a, b = np.interp(s, place, x[k]), np.interp(s, place, y[k])
            gone = np.clip((t - leave[k] - takes[k]) / 0.35, 0, 1)
            lines.append(np.stack([np.stack([a[:-1], b[:-1]], 1), np.stack([a[1:], b[1:]], 1)], 1))
            colours.append(
                np.column_stack(
                    [
                        np.repeat(np.array(to_rgb(T.FLOW))[None], 11, 0),
                        np.linspace(0, 1, 12)[1:] ** 1.3 * (1 - gone) * 0.9,
                    ]
                )
            )
        if lines:
            self.map.axes(fig).add_collection(
                LineCollection(np.concatenate(lines), colors=np.concatenate(colours), linewidths=1.9)
            )

    def frame(self, t):
        lit = T.smooth((t - self.leave_grid) / 0.35)
        flash = np.clip(1 - np.abs(t - self.leave_grid - 0.25) / 0.45, 0, 1)
        empty = np.array(to_rgb("#143a63"))
        colour = (1 - lit[..., None]) * empty + lit[..., None] * self.colour
        colour = colour + 0.35 * flash[..., None] * (1 - colour)
        shade, _ = self.map.shade(
            np.where(lit > 0, self.step * lit, 0), phase=1.4 * min(t, self.arrive), relief=0.55, ripple=0.7
        )
        f = self.map.sea(T.blank(), colour.reshape(-1, 3).repeat(2, 0) * shade[:, None] * 1.02)
        T.put(f, self.map.land)
        if self.begin < t < self.arrive + 0.4:
            T.put(f, T.layer(lambda fig: self._pulses(fig, t)))
        if self.star:
            T.put(f, self.star, T.fade(t, self.arrive + 0.9))
            T.put(f, self.star_name, T.fade(t, self.arrive + 0.9))
        reached = T.fade(t, self.arrive, ease=0.3)
        for (name, *_), (off, on) in zip(self.coasts, self.marks):
            T.put(f, off, 1 - reached)
            T.put(f, on, reached)
            for wave in range(2):
                age = (t - self.arrive - 0.7 * wave) / 1.5
                if 0 <= age < 1:
                    T.put(f, self.rings[name][int(age * 24)], 1 - age)
        left = float(np.clip((self.arrive - t) / self.day, 0, self.days))  # days before the arrival
        n = min(max(round(left), 1), int(self.days))
        return self.timeline.draw(
            f, 1 - left / self.days, "arrival" if left == 0 else f"{n} day{'s' if n > 1 else ''} before", [reached]
        )


class Rules:
    """Four maps, one per coast. Every rule takes cells away. Then the real sources light up."""

    part = K.BROAD
    HALF, FIRST, EACH = 562, 0.7, 1.35
    REVEAL = FIRST + 4 * EACH + 0.5
    seconds = REVEAL + 4.8
    PLACES = {
        "Hawaii (north shore)": (0, 0, "Hawaii"),
        "California": (1, 0, "California"),
        "eastern Australia": (0, 1, "eastern Australia"),
        "central Chile": (1, 1, "central Chile"),
    }
    NAMED, FOUND, MISSED = "#2f7fb8", "#d9f7ee", T.FLOW
    WORDS = (
        ("Open water", "on the way, up to 5,000 km"),
        ("From a storm belt", "more than 30° from the equator"),
        ("Towards the equator", "the target lies closer to it"),
        ("Towards the east", "the target lies further east"),
    )

    def __init__(self):
        masks = load_masks()
        tested = NODES.tested.to_numpy(bool) if "tested" in NODES else W.load_network()[1].tested.to_numpy(bool)
        table = pd.read_csv(T.ROOT / "results/17_geography_coasts.csv")
        full = (
            table[table.rules == table.rules.unique()[-1]].set_index("coast")
            if len(table.rules.unique()) == 4
            else table[table.rules == G.RULES[-1]].set_index("coast")
        )
        self.maps = []
        for name, *_ in S.COASTS:
            col, row, short = self.PLACES[name]
            left, top = K.LEFT + col * (K.RIGHT - K.LEFT - self.HALF), K.TOP + row * K.DOWN
            m = T.PacificMap((left / T.DPI, top / T.DPI, self.HALF / T.DPI), ticks=False, land_scale=0.7)
            node, real, *_ = near_coast(name)
            km = gc_km(LAT, LON, LAT[node], LON[node])
            ids = np.flatnonzero(tested & (km > 0) & (km <= G.MAX_KM))
            land_km, _, barrier = W.land_on_paths_chunked(
                LAT[ids],
                LON[ids],
                np.full(len(ids), LAT[node]),
                np.full(len(ids), LON[node]),
                masks.category.values,
                masks.latitude.values,
                masks.longitude.values,
                barrier=W.barrier_cells(masks.category.values),
            )
            ids = ids[W.land_ok(land_km, barrier)]
            keeps = [
                ids[G.follow_rules(ids, np.full(len(ids), node), km[ids], LAT, LON, n_rules=n)] for n in (1, 2, 3, 4)
            ]
            found, right = G.score(keeps[-1], real)
            print(
                name,
                [len(k) for k in keeps],
                "found",
                round(found, 3),
                "right",
                round(right, 3),
                "table",
                full.loc[name, "found"],
                full.loc[name, "right"],
            )
            alive = np.zeros(len(LAT))
            for k in keeps:
                alive[k] += 1  # number of rules that a cell passes
            kind = np.zeros(len(LAT))
            kind[real] = 2
            kind[np.intersect1d(real, keeps[-1])] = 1
            grids = [np.nan_to_num(F.node_grid(m.masks, v)).astype(int) for v in (alive, kind)]
            x, y = m.place(LON[node], LAT[node])
            self.maps.append(
                (
                    m,
                    *grids,
                    found,
                    (left, top),
                    short,
                    T.layer(lambda fig, x=x, y=y: K.hexagon(fig, x, y, COAST, 11, "#a3271a", 1.8)),
                )
            )
        self.names = T.layer(self._names)
        self.rules = [
            (T.layer(lambda fig, k=k: self._rule(fig, k, False)), T.layer(lambda fig, k=k: self._rule(fig, k, True)))
            for k in range(4)
        ]
        self.key = T.layer(self._key)

    def _names(self, fig):
        ax = T.slide_axes(fig)
        for *_, (left, top), short, _ in self.maps:
            ax.text(
                left + 14,
                top + 12,
                short,
                va="top",
                fontsize=15,
                fontweight="bold",
                color="white",
                path_effects=F.halo(3.4),
            )

    def _rule(self, fig, k, on):
        ax = T.slide_axes(fig)
        y = K.TOP + 22 + 84 * k
        ax.plot(T.COLUMN + 20, y, "o", ms=19, mfc=K.OURS if on else "#1d3a60", mec="none")
        ax.text(
            T.COLUMN + 20,
            y + 0.5,
            str(k + 1),
            ha="center",
            va="center_baseline",
            fontsize=14.5,
            fontweight="bold",
            color="white" if on else "#8ba3bb",
        )
        ax.text(
            T.COLUMN + 56,
            y - 4,
            self.WORDS[k][0],
            va="center",
            fontsize=16,
            fontweight="bold",
            color=T.INK if on else "#7f94ab",
        )
        ax.text(T.COLUMN + 56, y + 28, self.WORDS[k][1], va="center", fontsize=13, color=T.SOFT if on else "#6d839b")

    def _key(self, fig):
        ax = T.slide_axes(fig)
        for k, (colour, name) in enumerate(
            (
                (self.FOUND, "real source, found by the rules"),
                (self.MISSED, "real source, missed"),
                (self.NAMED, "named, but not a source"),
            )
        ):
            y = K.TOP + 372 + 38 * k
            ax.fill_between([T.COLUMN, T.COLUMN + 40], y - 11, y + 11, color=colour, ec="#5d7185", lw=0.8)
            ax.text(T.COLUMN + 56, y, name, va="center", fontsize=13, color=T.SOFT)

    def frame(self, t):
        f = T.blank()
        s = (t - self.FIRST) / self.EACH
        real = T.fade(t, self.REVEAL, ease=0.8)
        empty = np.array(to_rgb(T.SEA)) * 1.12
        for m, alive, kind, found, (left, top), _, mark in self.maps:
            keep = np.zeros(alive.shape)
            for n in range(1, 5):  # a cell with n rules is lit from rule 1 on and goes with rule n + 1
                gone = T.smooth((s - n) / 0.45) if n < 4 else 0.0
                keep = np.where(alive == n, T.smooth(s / 0.45) * (1 - gone), keep)
            colour = empty + keep[..., None] * (np.array(to_rgb(self.NAMED)) - empty)
            for n, c in ((1, self.FOUND), (2, self.MISSED)):
                colour = np.where((kind == n)[..., None], colour + real * (np.array(to_rgb(c)) - colour), colour)
            shade, _ = m.shade(3.0 * keep + 2.0 * real * (kind > 0), relief=0.6, ripple=0)
            m.sea(f, colour.reshape(-1, 3).repeat(2, 0) * (1 + 0.55 * (shade - np.median(shade)))[:, None])
            T.put(f, m.land)
            T.put(f, mark)
            T.put(
                f,
                T.layer_cache(
                    f"{100 * found:.0f}% found",
                    round(left + 0.44 * self.HALF),
                    round(top + (232 if top < 500 else 92)),
                    26,
                    "center",
                ),
                T.fade(t, self.REVEAL + 0.7, ease=1.5),
            )
        T.put(f, self.names)
        for k, (off, on) in enumerate(self.rules):
            lit = T.fade(t, self.FIRST + k * self.EACH, ease=0.3)
            T.put(f, off, 1 - lit)
            T.put(f, on, lit)
        T.put(f, self.key, T.fade(t, self.REVEAL))
        return f
