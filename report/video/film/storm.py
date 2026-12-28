"""
The storm of July 2022, by total wave height or by peak wave period.

ERA5 has one map every six hours. Between two maps the value is interpolated.
A triangle shows the mean of its cell and of its corners. Missing cells at the
coast take the value of the nearest sea cell and lie under the land.

The arrows follow the shortest paths from the storm to two coasts. They start
with the storm and arrive when the swell arrives in ERA5. In between they run at
a steady speed, so that the eye can follow them.
"""

import numpy as np
import pandas as pd
import xarray as xr
from scipy.ndimage import distance_transform_edt

import stage as T
from stage import F
from src.geo import great_circle

START, END = pd.Timestamp("2022-07-08 12:00"), pd.Timestamp("2022-07-20 00:00")
SECONDS_PER_DAY = 1.85
LOOKS = {
    "height": ("swh", T.AMOUNT, (0, 2, 2.5, 3, 3.5, 4.5, 6, 9, 14), "height", 1.0),
    "period": (
        "pp1d",
        F.ramp(
            "period", "#10264a", "#173560", "#2c4478", "#5b4c8c", "#93528e", "#cb5d7c", "#ee7a5c", "#fbab55", "#fff0a0"
        ),
        (0, 10, 12, 13, 14, 15, 16, 17, 19),
        "period",
        0.55,
    ),
}
STORM, STORM_TIME = (200, -54), pd.Timestamp("2022-07-11 06:00")  # largest total wave height, 14.0 m
STORM_BEGINS = pd.Timestamp("2022-07-10 12:00")  # the waves pass 13 m
COASTS = {
    "Hawaii": (202, 20.4, 18.0),
    "California": (238.6, 35, 34.0),
}  # place on the map, latitude of the last sea cell
ARRIVAL = {"Hawaii": pd.Timestamp("2022-07-16 12:00"), "California": pd.Timestamp("2022-07-19 00:00")}
GAP = 25  # pixels between the tip of an arrow and its coast


def second(when):
    """The second of the video that shows a time."""
    return (when - START) / pd.Timedelta("1D") * SECONDS_PER_DAY


def share(when):
    """The place of a time on the timeline, from 0 to 1."""
    return float((when - START) / (END - START))


def filled(v):
    """A map without gaps: missing cells take the value of the nearest sea cell."""
    hole = np.isnan(v)
    return v[tuple(distance_transform_edt(hole, return_distances=False, return_indices=True))] if hole.any() else v


def load(name):
    with xr.open_dataset(T.ROOT / "data/era5_pacific/era5_swell_2022.nc") as d:
        w = d[name].sel(valid_time=slice(START, END + pd.Timedelta("6h"))).load()
    return pd.DatetimeIndex(w.valid_time.values), np.stack([filled(v) for v in w.values])


def path(name, n=600):
    """Longitude and latitude along the shortest path from the storm to a coast."""
    lon, lat, _ = COASTS[name]
    y, x = (
        np.ravel(v)
        for v in great_circle(
            np.array([float(STORM[1])]),
            np.array([float(STORM[0])]),
            np.array([float(lat)]),
            np.array([float(lon)]),
            np.linspace(0, 1, n),
        )
    )
    return x, y


def travelled(name, when):
    """Share of its way that an arrow has covered. It grows evenly from the storm to the arrival."""
    return float(np.clip((when - STORM_BEGINS) / (ARRIVAL[name] - STORM_BEGINS), 0, 1))


class Storm:
    def __init__(self, look, box=T.TIME_BOX, ticks="latitude", size=1.0):
        name, self.scale, self.levels, _, self.relief = LOOKS[look]
        self.size = size
        self.arrow_colour = T.FLOW if look == "height" else "#ffffff"
        self.map = T.PacificMap(box, ticks=ticks)
        self.times, self.values = load(name)
        self.paths = {n: self._path(n) for n in COASTS}
        self.coasts = {
            n: (
                T.layer(lambda fig, n=n: self._coast(fig, n, False)),
                T.layer(lambda fig, n=n: self._coast(fig, n, True)),
            )
            for n in COASTS
        }
        self.star, self.done = T.layer(self._star), None
        self.moments = (STORM_TIME, *(ARRIVAL[n] for n in COASTS))
        self.timeline = T.Timeline(
            [(share(d), str(d.day)) for d in pd.date_range(START.ceil("1D"), END)],
            [(share(when), n) for when, n in zip(self.moments, ("storm", *COASTS))],
            "20 July 2022",
        )
        self.rings = {
            n: [
                T.layer(
                    lambda fig, r=r, n=n: self.map.axes(fig).plot(
                        *COASTS[n][:2], "o", ms=(13 + 2.4 * r) * size, mfc="none", mec="white", mew=2.4 * (1 - r / 26)
                    )
                )
                for r in range(1, 25)
            ]
            for n in COASTS
        }

    def _coast(self, fig, name, reached):
        ax = self.map.axes(fig)
        lon, lat, _ = COASTS[name]
        ax.plot(
            lon,
            lat,
            "h",
            ms=14 * self.size,
            mfc="#ffd84d" if reached else "white",
            mec="#a3271a",
            mew=2.2 * self.size,
            zorder=5,
        )
        dx, ha = (-3.6, "right") if name == "Hawaii" else (3.6, "left")
        words = {
            "size": 15 * self.size,
            "color": "white",
            "ha": ha,
            "zorder": 5,
            "path_effects": F.halo(3.4 * self.size),
        }
        ax.text(lon + dx, lat, name, va="center", fontweight="bold", **words)
        if reached:
            days = round((ARRIVAL[name] - STORM_TIME) / pd.Timedelta("1D"))
            ax.text(lon + dx, lat - 5.2, f"after {days} days", va="center", **{**words, "size": 13 * self.size})

    def _star(self, fig):
        ax = self.map.axes(fig)
        ax.plot(*STORM, marker=(8, 1, 0), ms=27 * self.size, mfc=T.STORM, mec="#5e1408", mew=1.8 * self.size, zorder=6)
        ax.text(
            STORM[0] - 5,
            STORM[1],
            "storm",
            ha="right",
            va="center",
            fontsize=15 * self.size,
            fontweight="bold",
            color="white",
            path_effects=F.halo(3.4 * self.size),
        )

    def _path(self, name):
        """The way of an arrow in pixels, up to the gap before the coast, with the length up to every point."""
        x, y = self.map.place(*path(name))
        length = np.append(0, np.hypot(np.diff(x), np.diff(y)).cumsum())
        keep = length <= length[-1] - GAP * self.size
        return x[keep], y[keep], length[keep]

    def _arrow(self, fig, name, share):
        x, y, length = self.paths[name]
        tip = share * length[-1]
        n = int(np.searchsorted(length, tip))
        x, y = np.append(x[:n], np.interp(tip, length, x)), np.append(y[:n], np.interp(tip, length, y))
        T.draw_arrow(fig, x, y, self.arrow_colour, 5 * self.size, 23 * self.size, 3 * self.size)

    def _arrows(self, now):
        """Both arrows. They come out from under the star of the storm, so they need no fade."""
        shares = {n: travelled(n, now) for n in COASTS}
        shares = {n: s for n, s in shares.items() if s * self.paths[n][2][-1] > 12}
        if min(shares.values(), default=0) < 1:
            return T.layer(lambda fig: [self._arrow(fig, n, s) for n, s in shares.items()])
        if self.done is None:
            self.done = T.layer(lambda fig: [self._arrow(fig, n, 1) for n in COASTS])
        return self.done

    def frame(self, t, timeline=True):
        step = min(t / SECONDS_PER_DAY * 4, (END - START) / pd.Timedelta("6h"))
        now = START + pd.Timedelta(hours=6 * step)
        i = int(step)
        v = self.values[i] + (step - i) * (self.values[min(i + 1, len(self.values) - 1)] - self.values[i])
        shade, around = self.map.shade(v, phase=1.6 * t, relief=self.relief)
        mean = 0.5 * np.repeat(v.ravel(), 2) + 0.5 * around[self.map.triangles].mean(axis=1)
        place = np.interp(mean, self.levels, np.linspace(0, 1, len(self.levels)))
        frame = self.map.sea(T.blank(), self.scale(place)[:, :3] * shade[:, None])
        T.put(frame, self.map.land)
        if now > STORM_BEGINS:
            T.put(frame, self._arrows(now))
        T.put(frame, self.star, T.fade(t, second(STORM_BEGINS) - 0.6))
        for name, when in ARRIVAL.items():
            off, on = self.coasts[name]
            lit = T.fade(t, second(when))
            T.put(frame, off, 1 - lit)
            T.put(frame, on, lit)
            for wave in range(3):
                age = (t - second(when) - 0.8 * wave) / 1.6
                if 0 <= age < 1:
                    T.put(frame, self.rings[name][int(age * 24)], 1 - age)
        if timeline:
            self.timeline.draw(
                frame,
                share(now),
                f"{now.day} {now:%B %Y}",
                [T.fade(t, second(when), ease=0.4) for when in self.moments],
            )
        return frame
