"""
El Nino and La Nina years from the published index of NOAA.

The time slices of Milestone 11 compare swell in El Nino years with swell in
La Nina years. The label of a year must come from outside the project. If we
called a year El Nino because it has many swell events, the result would be
built into the question.

The index is the Relative Oceanic Nino Index (RONI) of the NOAA Climate
Prediction Center, the official index since February 2026: the three-month
running mean of the sea surface temperature anomaly in the Nino 3.4 region,
minus the mean anomaly of the tropics (20 S to 20 N). NOAA then rescales the
difference so that it varies as much as the Nino 3.4 anomaly itself. Without
this step the index would vary less than the ONI, and the limit of 0.5 would
mean something else. Each value belongs to three months, from DJF (December
to February) to NDJ. The older Oceanic Nino Index (ONI) neither subtracts the
tropical mean nor rescales. It is kept to test whether the choice of the
index matters.

NOAA marks an episode when the index stays at or above 0.5 (El Nino) or at or
below -0.5 (La Nina) for at least five overlapping seasons in a row. Episodes
peak around the turn of the year, so a year runs from July to June here, and
it takes the state of its NDJ season, its middle. Calendar years would cut
most episodes in half.
"""
import numpy as np

SEASONS = ("DJF", "JFM", "FMA", "MAM", "AMJ", "MJJ", "JJA", "JAS", "ASO", "SON", "OND", "NDJ")
THRESHOLD = 0.5         # degrees C, from the definition of NOAA
MIN_SEASONS = 5         # overlapping seasons in a row that make an episode
STATES = {1: "El Nino", 0: "neutral", -1: "La Nina"}

# Copied from the pages of the NOAA Climate Prediction Center on 7 December 2026, both based on ERSST.v6:
# https://cpc.ncep.noaa.gov/products/analysis_monitoring/enso/roni/
# https://www.cpc.ncep.noaa.gov/products/analysis_monitoring/enso/oni/v6/
# 2004 is needed to see an episode that crosses the start of the project years. The tables end with NDJ 2025/26 and
# hold no value of 2026. None is needed: the last year in use is 2024/25, and by its NDJ season the RONI has been at
# or below -0.5 for six seasons in a row, while the ONI is at -0.4 and neutral whatever follows.
RONI = {
    2004: (0.2, 0.1, 0.1, 0.1, 0.2, 0.4, 0.5, 0.7, 0.7, 0.7, 0.7, 0.7),
    2005: (0.5, 0.4, 0.3, 0.3, 0.2, 0.1, -0.1, -0.1, 0.0, -0.2, -0.5, -0.8),
    2006: (-0.9, -0.9, -0.7, -0.5, -0.2, 0.0, 0.1, 0.4, 0.6, 0.7, 0.9, 0.9),
    2007: (0.6, 0.2, -0.1, -0.3, -0.4, -0.4, -0.5, -0.8, -1.0, -1.3, -1.5, -1.6),
    2008: (-1.7, -1.6, -1.4, -1.0, -0.8, -0.5, -0.2, -0.2, -0.3, -0.4, -0.6, -0.9),
    2009: (-1.0, -0.9, -0.7, -0.4, 0.0, 0.2, 0.4, 0.4, 0.5, 0.9, 1.3, 1.5),
    2010: (1.4, 1.1, 0.7, 0.1, -0.5, -1.0, -1.2, -1.4, -1.5, -1.6, -1.6, -1.5),
    2011: (-1.4, -1.2, -1.0, -0.8, -0.5, -0.3, -0.3, -0.4, -0.7, -0.9, -1.0, -1.0),
    2012: (-0.8, -0.6, -0.5, -0.4, -0.3, 0.0, 0.3, 0.4, 0.4, 0.2, 0.0, -0.3),
    2013: (-0.5, -0.6, -0.5, -0.4, -0.5, -0.5, -0.5, -0.4, -0.4, -0.2, -0.2, -0.3),
    2014: (-0.4, -0.4, -0.1, 0.1, 0.2, 0.0, -0.1, -0.1, 0.1, 0.4, 0.5, 0.6),
    2015: (0.5, 0.5, 0.6, 0.7, 0.9, 1.0, 1.3, 1.5, 1.8, 2.0, 2.2, 2.3),
    2016: (2.1, 1.8, 1.3, 0.7, 0.1, -0.4, -0.7, -0.8, -0.9, -1.0, -1.0, -0.9),
    2017: (-0.6, -0.4, -0.2, -0.1, 0.0, 0.0, -0.2, -0.5, -0.6, -0.8, -1.0, -1.1),
    2018: (-1.1, -1.0, -0.9, -0.7, -0.3, 0.0, 0.1, 0.2, 0.4, 0.6, 0.8, 0.8),
    2019: (0.7, 0.6, 0.6, 0.5, 0.4, 0.2, 0.0, -0.1, 0.0, 0.2, 0.3, 0.2),
    2020: (0.1, 0.1, 0.0, -0.3, -0.5, -0.7, -0.8, -0.8, -1.2, -1.4, -1.5, -1.4),
    2021: (-1.3, -1.2, -1.1, -0.9, -0.7, -0.6, -0.6, -0.8, -0.9, -1.1, -1.2, -1.2),
    2022: (-1.2, -1.1, -1.2, -1.3, -1.2, -0.9, -0.9, -0.9, -1.1, -1.1, -1.1, -1.0),
    2023: (-0.9, -0.7, -0.5, -0.3, 0.0, 0.3, 0.5, 0.8, 1.0, 1.3, 1.4, 1.4),
    2024: (1.1, 0.8, 0.4, 0.0, -0.3, -0.4, -0.5, -0.6, -0.7, -0.8, -0.9, -1.0),
    2025: (-1.1, -0.8, -0.7, -0.5, -0.5, -0.4, -0.4, -0.6, -0.8, -0.9, -1.0, -1.0),
}
ONI = {
    2004: (0.3, 0.3, 0.2, 0.1, 0.1, 0.2, 0.4, 0.5, 0.6, 0.6, 0.6, 0.7),
    2005: (0.6, 0.6, 0.4, 0.4, 0.3, 0.1, 0.0, -0.1, -0.1, -0.3, -0.6, -0.8),
    2006: (-0.9, -0.8, -0.6, -0.4, -0.2, 0.0, 0.1, 0.3, 0.5, 0.7, 0.9, 0.9),
    2007: (0.6, 0.2, -0.1, -0.3, -0.3, -0.4, -0.5, -0.8, -1.0, -1.4, -1.6, -1.7),
    2008: (-1.8, -1.6, -1.4, -1.0, -0.8, -0.6, -0.3, -0.2, -0.2, -0.4, -0.6, -0.8),
    2009: (-0.9, -0.8, -0.6, -0.3, 0.0, 0.3, 0.5, 0.6, 0.7, 0.9, 1.3, 1.5),
    2010: (1.5, 1.2, 0.9, 0.4, -0.2, -0.7, -1.0, -1.2, -1.4, -1.5, -1.6, -1.5),
    2011: (-1.3, -1.1, -0.8, -0.7, -0.5, -0.3, -0.4, -0.5, -0.8, -0.9, -1.0, -0.9),
    2012: (-0.7, -0.6, -0.4, -0.3, -0.2, 0.0, 0.3, 0.4, 0.4, 0.3, 0.1, 0.0),
    2013: (-0.2, -0.3, -0.2, -0.2, -0.3, -0.4, -0.4, -0.3, -0.3, -0.1, -0.1, -0.1),
    2014: (-0.2, -0.2, 0.0, 0.3, 0.4, 0.2, 0.1, 0.1, 0.2, 0.5, 0.7, 0.8),
    2015: (0.7, 0.7, 0.7, 0.9, 1.0, 1.2, 1.4, 1.7, 2.0, 2.3, 2.5, 2.6),
    2016: (2.5, 2.2, 1.7, 1.1, 0.6, 0.1, -0.2, -0.3, -0.4, -0.5, -0.5, -0.4),
    2017: (-0.1, 0.1, 0.3, 0.3, 0.4, 0.3, 0.1, -0.1, -0.2, -0.4, -0.6, -0.8),
    2018: (-0.7, -0.7, -0.5, -0.3, -0.1, 0.1, 0.2, 0.3, 0.5, 0.8, 1.0, 1.1),
    2019: (1.0, 0.9, 0.9, 0.8, 0.7, 0.6, 0.4, 0.2, 0.3, 0.5, 0.7, 0.8),
    2020: (0.7, 0.7, 0.6, 0.3, 0.0, -0.2, -0.3, -0.4, -0.8, -1.0, -1.1, -1.1),
    2021: (-1.0, -0.9, -0.7, -0.6, -0.4, -0.3, -0.3, -0.5, -0.6, -0.8, -0.9, -0.8),
    2022: (-0.8, -0.7, -0.8, -0.9, -0.8, -0.7, -0.7, -0.8, -0.9, -0.9, -0.8, -0.7),
    2023: (-0.5, -0.3, -0.1, 0.2, 0.5, 0.7, 1.0, 1.3, 1.5, 1.7, 1.9, 2.0),
    2024: (1.8, 1.5, 1.2, 0.8, 0.4, 0.2, 0.1, 0.0, -0.1, -0.2, -0.3, -0.4),
    2025: (-0.5, -0.2, -0.1, 0.0, 0.0, 0.0, -0.1, -0.3, -0.4, -0.6, -0.6, -0.6),
}


def episodes(values, threshold=THRESHOLD, min_seasons=MIN_SEASONS):
    """
    State of every season: 1 in an El Nino episode, -1 in a La Nina episode, 0 otherwise.

    `values` is the index in time order. A run of at least `min_seasons`
    values at or above the threshold is an El Nino episode, and a run at or
    below minus the threshold a La Nina episode. Shorter runs stay neutral.
    """
    values = np.asarray(values, float)
    sign = np.where(values >= threshold, 1, np.where(values <= -threshold, -1, 0))
    state = np.zeros(len(sign), int)
    start = 0
    for k in range(1, len(sign) + 1):
        if k == len(sign) or sign[k] != sign[start]:
            if sign[start] != 0 and k - start >= min_seasons:
                state[start:k] = sign[start]
            start = k
    return state


def year_states(years, index=RONI):
    """State (1, 0, -1) of the years from July to June that start in `years`: that of their NDJ season."""
    first = sorted(index)
    state = episodes(np.concatenate([index[y] for y in first])).reshape(len(first), len(SEASONS))
    return np.array([state[first.index(y), SEASONS.index("NDJ")] for y in years])


def year_index(years, index=RONI):
    """
    The index as a number, for the years from July to June that start in `years`: the value of their NDJ season.

    `year_states` sorts the years into three classes. That loses how strong
    an episode is: 2015/16 (2.3) and 2018/19 (0.8) are both El Nino. The
    number keeps the strength, and it needs no threshold.
    """
    return np.array([index[y][SEASONS.index("NDJ")] for y in years], float)
