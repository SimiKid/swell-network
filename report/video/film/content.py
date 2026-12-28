"""
The maps from the sea to the 4,136 nodes, and from the sources to the sinks.
"""

import numpy as np
import xarray as xr
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb

import stage as T
import storm
from stage import F
from src import network as W
from src.geo import great_circle

NODE, LAND, NON_PACIFIC, SEA_ICE = range(4)


class Nodes:
    """The sea splits into cells, the cells that are not used turn grey, and every other cell becomes a node."""

    SECONDS = 11.0

    def __init__(self):
        self.map = T.PacificMap()
        m = self.map.masks
        with xr.open_dataset(T.ROOT / "data/era5_pacific/era5_swell_2022.nc") as d:
            self.height = storm.filled(d.swh.sel(valid_time=storm.END).load().values)
        self.scale, self.levels = storm.LOOKS["height"][1:3]
        self.category = m.category.values
        flat = {NODE: "#164277", LAND: T.NOT_NODES, NON_PACIFIC: "#5f6d82", SEA_ICE: "#e3eff7"}
        self.flat = np.array([to_rgb(flat.get(int(k), "#5f6d82")) for k in self.category.ravel()])
        c = self.map.corners
        self.grid = T.layer(
            lambda fig: self.map.axes(fig).add_collection(
                LineCollection([*c, *np.swapaxes(c, 0, 1)], colors="white", linewidths=0.5)
            )
        )
        lat, lon = np.meshgrid(m.latitude.values, m.longitude.values, indexing="ij")
        used = self.category == NODE
        self.n = int(used.sum())
        size = 72 * T.MAP_BOX[2] / 172 * 0.95  # points per cell, times the size of a dot
        self.dots = T.layer(
            lambda fig: self.map.axes(fig).scatter(lon[used], lat[used], s=size**2, color="white", linewidths=0)
        )
        self.names = T.layer(self._names)

    def _names(self, fig):
        ax = self.map.axes(fig)
        for x, y, words in ((185, 56, "sea ice"), (274, 25, "Atlantic side"), (262, 45, "land"), (133, -25, "land")):
            ax.text(
                x,
                y,
                words,
                ha="center",
                va="center",
                fontsize=14,
                fontweight="bold",
                color="white",
                path_effects=F.halo(3.2),
            )

    def frame(self, t):
        a, b = T.fade(t, 1.0, ease=1.2), T.fade(t, 3.6, ease=1.4)
        shade, around = self.map.shade(self.height, phase=1.6 * min(t, 3), relief=1 - a)
        mean = 0.5 * np.repeat(self.height.ravel(), 2) + 0.5 * around[self.map.triangles].mean(axis=1)
        places = np.linspace(0, 1, len(self.levels))
        wave = self.scale(np.interp(mean, self.levels, places))[:, :3]
        cell = self.scale(np.interp(self.height.ravel(), self.levels, places))[:, :3].repeat(2, 0)
        colour = (1 - a) * wave + a * cell
        colour = (1 - b) * colour + b * self.flat.repeat(2, 0)
        shade = (1 - 0.7 * a) * shade + 0.7 * a * (1.0 + 0.03 * self.map.grain)
        frame = self.map.sea(T.blank(), colour * shade[:, None])
        T.put(frame, self.grid, 0.6 * T.fade(t, 1.0, ease=1.4) * (1 - 0.8 * T.fade(t, 6.4, ease=1.5)))
        rows, cols, colours, alpha = self.dots  # the nodes appear from west to east
        x = np.linspace(0, 1, alpha.shape[1])[None, :, None]
        T.put(frame, (rows, cols, colours, alpha * T.smooth((t - 6.2 - 2.4 * x) / 0.7)))
        T.put(frame, self.map.land)
        T.put(frame, self.names, T.fade(t, 3.9))
        return frame


class Flow:
    """
    The out-strength turns into the in-strength.

    First every node has the colour of what it sends. Then 700 edges, drawn at
    random as in the report, run from their source to their target along great
    circles. The time an edge takes is its travel time in the network, one day
    in 0.34 seconds. Orange edges lead towards the equator. At the end every
    node has the colour of what it receives.
    """

    N, DAY, LEAVE = 700, 0.34, (0.6, 2.2)
    LEVELS = np.arange(0, 176, 25)

    def __init__(self):
        edges, nodes = W.load_network()
        self.lat, self.lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
        tested = nodes.tested.to_numpy(bool)
        self.map = T.PacificMap()
        self.colours, self.shades, self.strength = {}, {}, {}
        for name, column in (("out", "source"), ("in", "target")):
            s = np.where(tested, np.bincount(edges[column], weights=edges.q, minlength=len(nodes)), np.nan)
            self.strength[name] = s
            grid = F.node_grid(self.map.masks, s)
            step = np.clip(np.digitize(np.nan_to_num(grid), self.LEVELS) - 1, 0, 7)
            other = np.where((self.map.masks.node.values == 1)[..., None], to_rgb(T.NO_LINKS), to_rgb(T.NOT_NODES))
            colour = np.where(np.isfinite(grid)[..., None], T.AMOUNT(np.linspace(0, 1, 8))[:, :3][step], other)
            shade, _ = self.map.shade(np.where(np.isfinite(grid), step, 0), relief=0.8, ripple=0)
            self.colours[name] = colour.reshape(-1, 3).repeat(2, 0)
            self.shades[name] = 1 + 0.6 * (shade - np.median(shade))
        rng = np.random.default_rng(7)
        pick = edges.iloc[rng.choice(len(edges), self.N, replace=False)]
        a, b = pick.source.to_numpy(), pick.target.to_numpy()
        self.leave = rng.uniform(*self.LEAVE, self.N)
        self.takes = np.maximum(pick.lag_h.to_numpy() / 24 * self.DAY, 0.27)
        self.seconds = float((self.leave + self.takes).max()) + 1.8
        self.y, self.x = great_circle(self.lat[a], self.lon[a], self.lat[b], self.lon[b], np.linspace(0, 1, 41))
        self.colour = np.where((np.abs(self.lat[b]) < np.abs(self.lat[a]))[:, None], to_rgb(T.FLOW), to_rgb("#9fd6ff"))

    def _edges(self, fig, t):
        """The edges at time t: bright at the head, with a tail that fades, and gone soon after the arrival."""
        head = (t - self.leave) / self.takes
        lines, colours = [], []
        place = np.linspace(0, 1, 41)
        for k in np.flatnonzero((head > 0) & (t < self.leave + self.takes + 0.7)):
            h = min(head[k], 1.0)
            gone = np.clip((t - self.leave[k] - self.takes[k]) / 0.7, 0, 1)
            s = np.append(place[place < h], h)
            if len(s) < 2:
                continue
            x, y = np.interp(s, place, self.x[k]), np.interp(s, place, self.y[k])
            lines.append(np.stack([np.stack([x[:-1], y[:-1]], 1), np.stack([x[1:], y[1:]], 1)], 1))
            strength = np.clip(1 - (h - s[1:]) / 0.75, 0, 1) ** 1.4 * (1 - gone)
            colours.append(np.column_stack([np.repeat(self.colour[k][None], len(s) - 1, 0), strength]))
        if lines:
            self.map.axes(fig).add_collection(
                LineCollection(np.concatenate(lines), colors=np.concatenate(colours), linewidths=1.7)
            )

    def frame(self, t):
        last = self.seconds - 1.8
        empty = np.array(to_rgb(T.SEA)) * 1.12
        fades = T.fade(t, 0.45, ease=1.35)  # the sources fade while the edges leave
        comes = T.fade(t, 1.8, ease=max(last - 1.5, 0.8) * 0.8)  # the sinks appear while they arrive
        colour = (1 - fades) * self.colours["out"] * self.shades["out"][:, None] + fades * empty * (
            1 + 0.05 * self.map.grain[:, None]
        )
        colour = (1 - comes) * colour + comes * self.colours["in"] * self.shades["in"][:, None]
        frame = self.map.sea(T.blank(), colour)
        if self.LEAVE[0] < t < last + 0.75:
            T.put(frame, T.layer(lambda fig: self._edges(fig, t)))
        return T.put(frame, self.map.land)
