"""
Travel times: why the delays of the network are shorter than the swell needs, and a range for them.

Used by `pipeline/11c_travel_times.py`. Step 11 finds that the edges are faster
than the group speed of the peak period measured at the same events. This
module takes one edge apart.

The swell time of an edge is its distance divided by the group speed of the
peak period of its target events: the time that the most energetic part of
the swell needs (`swell_hours`).

The travel time of the network is the most common delay, the single delay
with the largest count. A swell train does not arrive at one moment. Long
waves travel faster and come first, and storms differ. So the delays of one
edge are spread, and when the spread has a longer tail on the late side, the
most common delay is shorter than the mean delay.

The mean delay (`mean_delay`) needs all matches of an edge and not only those
of the best window, and most pairs of events many days apart match by chance.
The number of matches by chance at every delay is taken from the 20 shifts by
whole years, as in step 5, and subtracted (`excess_matches`). What is left is
averaged over the delays that swell of 10 to 25 s can have on that distance,
the same limits as in the speed filter (`swell_window`).

The limits matter. On long distances they span many days, and matches that
are neither chance nor swell pull the mean towards their middle. A second
mean therefore uses a window with the same width on both sides of the most
common delay (`symmetric_window`). It cannot prefer late arrivals by its
shape, so a mean above the most common delay shows a real late tail. It cuts
the tail off, so it is the careful value of the two.
"""
import numpy as np

from src.links import MAX_LAG_DAYS, SHIFT_YEARS, STEPS_PER_DAY, STEPS_PER_YEAR, TOLERANCE_STEPS
from src.network import SPEED_RANGE, group_speed_km_day

MAX_LAG_STEPS = MAX_LAG_DAYS * STEPS_PER_DAY
SYMMETRIC_STEPS = 8         # half width of the symmetric window: 48 h


def swell_hours(distance_km, peak_period_s):
    """Hours that swell of the given peak period needs for the distance, at its deep-water group speed."""
    return 24 * np.asarray(distance_km, float) / group_speed_km_day(peak_period_s)


def matches_per_delay(matrix, sources, target_steps, max_lag=MAX_LAG_STEPS):
    """
    Events of a target that follow an event of each source, for every delay.

    `matrix` is the time x node table of events and `target_steps` the time
    steps of the target events. Entry (i, tau) of the result counts the target
    events at t with an event of source i at t - tau. Column 0 stays 0: delay
    0 is never used.
    """
    out = np.zeros((len(sources), max_lag + 1))
    for lag in range(1, max_lag + 1):
        t = target_steps - lag
        out[:, lag] = matrix[t[t >= 0]][:, sources].sum(0)
    return out


def excess_matches(matrix, sources, target_steps, shifts=SHIFT_YEARS, steps_per_year=STEPS_PER_YEAR,
                   max_lag=MAX_LAG_STEPS):
    """
    Matches per delay beyond chance: the real count minus the mean count over the shifts by whole years.

    The mean over the shifts can lie above the real count, so single values
    can be negative. They are kept, because cutting them off would add a
    false tail.
    """
    real = matches_per_delay(matrix, sources, target_steps, max_lag)
    chance = sum(matches_per_delay(matrix, sources, (target_steps + years * steps_per_year) % len(matrix), max_lag)
                 for years in shifts)
    return real - chance / len(shifts)


def swell_window(distance_km, max_lag=MAX_LAG_STEPS, speed_range=SPEED_RANGE, tol=TOLERANCE_STEPS):
    """True for the delays (columns, in steps) at which swell of 10 to 25 s can cover each distance (rows)."""
    lag = np.arange(max_lag + 1)[None, :]
    distance = np.asarray(distance_km, float)[:, None]
    fastest, slowest = distance / speed_range[1] * STEPS_PER_DAY, distance / speed_range[0] * STEPS_PER_DAY
    return (lag >= np.maximum(fastest - tol, 1)) & (lag <= slowest + tol)


def symmetric_window(lag_steps, half_width=SYMMETRIC_STEPS, max_lag=MAX_LAG_STEPS):
    """
    True for the delays within `half_width` steps of the most common delay of each edge.

    Where that would reach delay 0 or pass the longest delay, both sides are
    cut to the same shorter width, so that the window stays symmetric.
    """
    common = np.asarray(lag_steps, int)[:, None]
    half = np.minimum(np.minimum(half_width, common - 1), max_lag - common)
    return np.abs(np.arange(max_lag + 1)[None, :] - common) <= half


def mean_delay(excess, window):
    """
    Mean delay of every edge in steps, over the matches beyond chance inside the window.

    NaN where the window holds no match beyond chance.
    """
    weight = np.where(window, excess, 0.0)
    total = weight.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(total > 0, (weight * np.arange(excess.shape[1])).sum(1) / total, np.nan)


def pooled_profile(excess, window, swell_steps, bins):
    """
    Share of the matches beyond chance per class of delay / swell time, over all given edges together.

    A delay of 1 is the swell time. Dividing by it makes near and far sources
    comparable. The shares add up to 1.
    """
    ratio = np.arange(excess.shape[1])[None, :] / np.asarray(swell_steps, float)[:, None]
    total = np.histogram(ratio[window], bins, weights=excess[window])[0]
    return total / total.sum()


def profile_quantiles(profile, bins, shares=(0.1, 0.5, 0.9)):
    """
    The values of delay / swell time below which the given shares of a pooled profile lie.

    Linear inside a class. Negative classes are set to 0 first, because a
    cumulative share cannot fall.
    """
    cumulative = np.concatenate([[0.0], np.cumsum(np.clip(profile, 0, None))])
    return np.interp(shares, cumulative / cumulative[-1], bins)
