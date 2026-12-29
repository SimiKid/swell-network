"""
The network next to random networks.

`Against`: 700 edges of the network and 700 of a random network that keeps the
out-degree of every node and the share of linked pairs at every distance.
`Arrows`: the edges between two buoys, in our network and in one random network
that also knows direction and latitude band.
"""

import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb

import kit as K
import stage as T
from src import network as W
from src import nullmodels as N
from src import sources as S
from src import validation as V
from src.geo import gc_km, great_circle
from src.links import BANDS, latitude_band

KEEP = T.WORK / "nets.npz"
HALF = 562  # width of one of two maps next to each other
SOURCE = (-46, 228)  # the source of `richer`, in the centre of the strongest sources


def mean_of(column, model, table="09b_richer_null_models.csv"):
    r = pd.read_csv(T.ROOT / "results" / table)
    return float(r[(r.network == "network") & (r.model == model)][column].mean())


class Base:
    """The tested nodes and the edges between them, numbered without gaps."""

    def __init__(self):
        self.edges, nodes = W.load_network()
        self.ids = np.flatnonzero(nodes.tested.to_numpy(bool))
        pos = np.full(len(nodes), -1)
        pos[self.ids] = np.arange(len(self.ids))
        self.pos = pos
        self.lat, self.lon = nodes.latitude.to_numpy()[self.ids], nodes.longitude.to_numpy()[self.ids]
        self.real = pos[self.edges.source.to_numpy()], pos[self.edges.target.to_numpy()]
        self.n = len(self.ids)
        self.distance = gc_km(self.lat[:, None], self.lon[:, None], self.lat[None, :], self.lon[None, :])

    def classes(self):
        one = N.distance_classes(self.distance)
        two = N.split_classes(one, N.direction_labels(self.lat, self.lon), len(S.SECTORS))
        return dict(
            zip(
                ("distance", "+ direction", "+ latitude band"),
                (one, two, N.split_classes(two, latitude_band(self.lat)[:, None], len(BANDS))),
            )
        )


def random_networks():
    """One random network of the distance model of step 9, and the one of step 09b that is closest to the mean on the buoys. Kept in a file until the network changes."""
    if T.is_current(KEEP, W.NETWORK_FILE, T.ROOT / "results/09b_richer_null_models.csv"):
        with np.load(KEEP) as f:
            return {k: f[k] for k in f.files}
    b = Base()
    s, t = b.real
    out_degree = np.bincount(s, minlength=b.n)
    plain = N.distance_network(
        out_degree, b.distance, N.edge_share_by_distance(s, t, b.distance), np.random.default_rng(N.SEED)
    )
    table = pd.read_csv(T.ROOT / "results/09b_richer_null_models.csv")
    row = table[(table.network == "network") & (table.model == "+ latitude band")]
    off = (row.buoy_right - row.buoy_right.mean()).abs() * 10 + (row.buoy_edges - row.buoy_edges.mean()).abs() / 30
    sample = int(row["sample"].to_numpy()[np.argmin(off)])
    print(
        "sample",
        sample,
        row.buoy_edges.to_numpy()[np.argmin(off)],
        row.buoy_right.to_numpy()[np.argmin(off)],
        "mean",
        row.buoy_edges.mean(),
        row.buoy_right.mean(),
        flush=True,
    )
    classes = b.classes()
    share = {m: N.edge_share_by_class(s, t, c) for m, c in classes.items()}
    rng = np.random.default_rng([N.SEED, 200])
    for k in range(sample + 1):
        for m in classes:
            rich = N.class_network(out_degree, classes[m], share[m], rng)
        print("random network", k, flush=True)
    node = int(np.argmin(gc_km(b.lat, b.lon, *SOURCE)))
    out = {
        "plain_s": plain[0],
        "plain_t": plain[1],
        "rich_s": rich[0],
        "rich_t": rich[1],
        "node": node,
        "chance": np.stack([share[m][classes[m][node]] for m in classes]),
        "hit": np.isin(np.arange(b.n), t[s == node]),
    }
    KEEP.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(KEEP, **out)
    return out


class Against:
    """Two maps with 700 edges each, and three shares under each map."""

    RUN, DAY = 3.6, 0.36
    seconds = 9.0
    pace = [(3.6, 1.8), (seconds, 2.3)]
    ROWS = (
        ("towards the equator", 0.880, 0.636),
        ("towards the east", 0.836, 0.497),
        ("with a reverse edge", 0.024, 0.237),
    )

    def __init__(self):
        b, r = Base(), random_networks()
        self.map = [
            T.PacificMap((x / T.DPI, (K.TOP + 36) / T.DPI, HALF / T.DPI), ticks=False, land_scale=0.8)
            for x in (K.LEFT, K.RIGHT - HALF)
        ]
        self.tall = self.map[0].box[3] * T.DPI
        rng = np.random.default_rng(3)
        self.lines = []
        for s, t in (b.real, (r["plain_s"], r["plain_t"])):
            moves = np.abs(b.lat[t]) < np.abs(b.lat[s])
            print("towards the equator", moves[np.abs(b.lat[t]) != np.abs(b.lat[s])].mean(), "edges", len(s))
            pick = rng.choice(len(s), 700, replace=False)
            i, j = s[pick], t[pick]
            y, x = great_circle(b.lat[i], b.lon[i], b.lat[j], b.lon[j], np.linspace(0, 1, 31))
            inside = (x > 118).all(1) & (x < 292).all(1)
            km = b.distance[i, j]
            self.lines.append(
                (
                    x[inside],
                    y[inside],
                    moves[pick][inside],
                    rng.uniform(0.4, 1.4, 700)[inside],
                    np.clip(km / 2600, 0.35, 2.2)[inside],
                )
            )
        for name, real, null in self.ROWS:
            print(name, real, null)
        self.last = [T.layer(lambda fig, k=k: self._edges(fig, k, 99.0)) for k in range(2)]
        self.names = T.layer(self._names)
        self.captions = T.layer(self._captions)

    def _names(self, fig):
        ax = T.slide_axes(fig)
        ax.text(K.LEFT, K.TOP + 22, "our network", va="baseline", fontsize=16, fontweight="bold", color=K.OURS)
        ax.text(
            K.RIGHT - HALF,
            K.TOP + 22,
            "random network, same distances",
            va="baseline",
            fontsize=16,
            fontweight="bold",
            color="#c3d0dd",
        )

    def row(self, k):
        return K.TOP + 36 + self.tall + 40 + 116 * k

    def _captions(self, fig):
        ax = T.slide_axes(fig)
        for k, (name, *_) in enumerate(self.ROWS):
            for x in (K.LEFT, K.RIGHT - HALF):
                ax.text(x, self.row(k) + 34, name, va="baseline", fontsize=15, color=T.SOFT)

    def _edges(self, fig, k, t):
        x, y, towards, leave, takes = self.lines[k]
        head = np.clip((t - leave) / takes, 0, 1)
        place = np.linspace(0, 1, x.shape[1])
        lines, colours = [], []
        for e in np.flatnonzero(head > 0):
            s = np.append(place[place < head[e]], head[e])
            if len(s) < 2:
                continue
            a, b = np.interp(s, place, x[e]), np.interp(s, place, y[e])
            lines.append(np.stack([np.stack([a[:-1], b[:-1]], 1), np.stack([a[1:], b[1:]], 1)], 1))
            tail = 0.05 + 0.85 * np.clip(1 - (head[e] - s[1:]) / 0.95, 0, 1) ** 1.6
            colours.append(
                np.column_stack(
                    [np.repeat(np.array(to_rgb(K.TOWARDS if towards[e] else K.AWAY))[None], len(s) - 1, 0), tail]
                )
            )
        if lines:
            self.map[k].axes(fig).add_collection(
                LineCollection(np.concatenate(lines), colors=np.concatenate(colours), linewidths=1.15)
            )

    def frame(self, t):
        f = T.blank()
        for k, m in enumerate(self.map):
            m.sea(f, K.calm(m))
            if t >= self.RUN:
                T.put(f, self.last[k])
            elif t > 0.4:
                T.put(f, T.layer(lambda fig, k=k: self._edges(fig, k, t)))
            T.put(f, m.land)
        T.put(f, self.names)
        T.put(f, self.captions, T.fade(t, self.RUN))
        for k, (_, *values) in enumerate(self.ROWS):
            grow = T.smooth((t - self.RUN - 0.3 - 1.0 * k) / 1.0)
            for x, value, colour, tone in zip(
                (K.LEFT, K.RIGHT - HALF), values, (K.OURS, K.CHANCE), (K.OURS, "#c3d0dd")
            ):
                y = self.row(k) + 48
                K.bar(f, x, y, x + HALF, y + 24, K.TRACK, T.fade(t, self.RUN))
                K.bar(f, x, y, x + HALF * value * grow, y + 24, colour)
                if grow > 0:
                    T.put(
                        f,
                        K.words(
                            f"{100 * value * grow:.0f}%", x + HALF, round(self.row(k)) - 14, 24, tone, True, "right"
                        ),
                        T.fade(t, self.RUN + 0.3 + k, ease=0.25),
                    )
        return f


class Arrows:
    """The edges between two buoys: right ones light blue, wrong ones red."""

    WINDOW = (176, 248, 10, 61)
    BEGIN, EACH, DRAW = (0.8, 12.6), 0.36, 0.8  # start of each map, time between two arrows, time to draw one
    seconds = 12.6 + 32 * 0.36 + 3.0

    def __init__(self):
        b, r = Base(), random_networks()
        pairs = V.buoy_pairs()
        pairs[["node_first", "node_second"]] = b.pos[pairs[["node_first", "node_second"]]]
        self.map = [
            T.PacificMap(
                (x / T.DPI, (K.TOP + 36) / T.DPI, HALF / T.DPI), window=self.WINDOW, ticks=False, land_scale=0.6
            )
            for x in (K.LEFT, K.RIGHT - HALF)
        ]
        self.tall = self.map[0].box[3] * T.DPI
        self.sets = []
        nodes = np.unique(pairs[["node_first", "node_second"]].to_numpy())
        for m, (s, t) in zip(self.map, (b.real, (r["rich_s"], r["rich_t"]))):
            print("edges, right", V.edges_with_the_buoys(s, t, pairs, b.n))
            have = set((s.astype(np.int64) * b.n + t).tolist())
            found = []
            for p in pairs[pairs.lag != 0].itertuples():
                for i, j, right in ((p.node_first, p.node_second, p.lag > 0), (p.node_second, p.node_first, p.lag < 0)):
                    if int(i) * b.n + int(j) in have:
                        found.append((i, j, bool(right)))
            found.sort(key=lambda e: (not e[2], b.lon[e[0]]))
            self.sets.append(
                (
                    sum(e[2] for e in found),
                    len(found),
                    [self._thread(m, b, e) for e in found],
                    T.layer(
                        lambda fig, m=m: [
                            K.hexagon(fig, *m.place(b.lon[k], b.lat[k]), "#ffd84d", 10, "#a3271a", 1.6) for k in nodes
                        ]
                    ),
                )
            )
        self.names = T.layer(self._names)

    def _names(self, fig):
        ax = T.slide_axes(fig)
        ax.text(K.LEFT, K.TOP + 22, "our network", va="baseline", fontsize=16, fontweight="bold", color=K.OURS)
        ax.text(
            K.RIGHT - HALF,
            K.TOP + 22,
            "best random network",
            va="baseline",
            fontsize=16,
            fontweight="bold",
            color="#c3d0dd",
        )

    def _thread(self, m, b, edge):
        x, y = self._way(m, b, *edge[:2])
        colour, width = ("#bfe6ff", 2.4) if edge[2] else ("#ff4a35", 3.4)
        return T.threads(T.layer(lambda fig: T.draw_arrow(fig, x, y, colour, width, 14, 1.6)), x, y)

    def _way(self, m, b, i, j):
        y, x = (
            np.ravel(v)
            for v in great_circle(
                *(np.array([v]) for v in (b.lat[i], b.lon[i], b.lat[j], b.lon[j])), np.linspace(0, 1, 60)
            )
        )
        px, py = m.place(x, y)
        length = np.append(0, np.hypot(np.diff(px), np.diff(py)).cumsum())
        keep = (length <= length[-1] - 11) & (length >= 9)
        return px[keep], py[keep]

    def frame(self, t):
        f = T.blank()
        y = K.TOP + 36 + self.tall
        T.put(f, self.names)
        for k, (m, (right, n, arrows, buoys)) in enumerate(zip(self.map, self.sets)):
            m.sea(f, K.calm(m))
            T.put(f, m.land)
            begin = self.BEGIN[k]
            for e, a in enumerate(arrows):
                T.grow(f, a, T.smooth((t - begin - self.EACH * e) / self.DRAW))
            T.put(f, buoys)
            shown = T.fade(t, begin + self.EACH * n + 0.5, ease=0.7)
            x, tone = (K.LEFT, K.OURS) if k == 0 else (K.RIGHT - HALF, "#c3d0dd")
            T.put(f, K.words(f"{right} of {n}", x, round(y) + 38, 38, tone, True), shown)
            T.put(
                f,
                K.words(
                    "edges point the way the buoys show"
                    if k == 0
                    else "edges point the way the buoys show\n(mean of 20 random networks: 81%)",
                    x,
                    round(y) + 128,
                    16,
                    T.SOFT,
                ),
                shown,
            )
            for e in range(n):
                on = T.fade(t, begin + self.EACH * e + 0.4, ease=0.35)
                K.bar(
                    f,
                    x + e * HALF / 32,
                    y + 236,
                    x + e * HALF / 32 + 13,
                    y + 262,
                    (K.OURS if k == 0 else K.CHANCE) if e < right else K.WRONG,
                    on,
                )
        return f
