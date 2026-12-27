"""
El Nino in depth: does the strength of El Nino shift where swell arrives?

Pipeline step `16_el_nino.py`. Step 15 compared El Nino years with La Nina
years as two classes. Here the index is a number per year, so that a strong
El Nino counts more than a weak one, and the question is put to the map of
all nodes at once.

Units. The 20 years from July to June, as in `src/enso.py`. The edges of the
network stay fixed, and the link measure q of every edge is counted again in
each year (`src/slices.py`).

Measure. The in-strength of a node in a year: the sum of q over the edges
that lead into it, counted from the events of that year only. q is the share
of events that source and target have together. The in-strength therefore
says how reliably swell from the known sources arrives at a node in that
year. It does not say how much swell arrives or how high it is.

Index. The RONI of the season November to January, one number per year
(`enso.year_index`).

Test A, the map. Each node gets the correlation of its 20 in-strengths with
the 20 index values. With thousands of nodes many correlations are large by
chance, and neighbouring nodes are large together. The map is therefore
judged as a whole, as in step 15 (`slices.map_test`): the share of the nodes
with a p-value of 0.05 or less is compared with the same share when the
index values are given to the years in random order. The in-strength does
not depend on the index, so only the index is shuffled.

Test B, the prediction. A map can pass test A and still be of no use from one
year to the next. Test B asks whether the pattern of 19 years says something
about the year that was left out. For each year in turn:
1. the year is put aside,
2. every node is brought to mean 0 and spread 1 with the other 19 years,
3. the pattern is fitted on these 19 years: the slope of the in-strength on
   the index, node by node,
4. the index of the left-out year is predicted as the value at which the
   pattern, multiplied by it, fits the map of the left-out year best (least
   squares). The index of the left-out year is never used.
The result is the correlation of the 20 predicted values with the 20 real
ones. Its p-value comes from shuffling the index and repeating all four
steps for every shuffle. It is one-sided: only a positive correlation is a
prediction, and without any signal this correlation lies below zero on
average, because the mean of the other 19 years is low when the left-out
year is high.

Trend. A slow change over the 20 years in both the swell and the index would
look like a link between them. As a check, a straight line over the years is
removed from the in-strength of every node and from the index before test A.
In test B the line is fitted without the left-out year, and the prediction is
compared with what the line leaves of the real index.

Nodes without variation. A node whose in-strength is the same in every year
(in practice 0 in every year) has no correlation. It gets the value 0 and
the p-value 1 and stays in the count of the nodes, as a node that does not
change. A node without events in a year has the in-strength 0 in that year,
because none of its edges has a match. This is a real value and stays in.
"""
from itertools import combinations

import numpy as np

from src import slices as T
from src.era5 import PROJECT_YEARS
from src.events import load_events
from src.links import latitude_band
from src.network import load_network

SEED = 20261208             # seed of all shuffles of this step
N_SHUFFLES = 999            # shuffles of the index per test in the checks
DECIDING_SHUFFLES = 9999    # shuffles in the two runs that decide the verdict, raised after the first run
LIMIT = 0.05                # limit of the p-values, for a node and for a test
PAIR_SHUFFLES = 499         # shuffles per run when every pair of years is removed in turn
MIN_YEAR_EVENTS = 5         # events in every year that a node needs in the check on nodes with enough events
YEARS = np.arange(PROJECT_YEARS[0], PROJECT_YEARS[-1])      # years from July to June that the data covers in full
WEST_OF, FAR_EAST_FROM = 180, 240   # degrees east: borders of west, centre and far east in the tropics


def load_year_counts():
    """
    Load the network and count the matches of every edge per year from July to June.

    The common start of steps 16 and 18. Returns a dictionary:
    - `years`: the first calendar year of every year from July to June,
    - `nodes`: the node table of the network,
    - `edges`: the edge table sorted by target, with `pass_period` for the
      strict network,
    - `matched`: matches, edges x years,
    - `year_events`: events, nodes x years,
    - `largest`: the check of `slices.count_edges`, the largest difference
      to the link measure of the network.
    """
    edges, nodes = load_network()
    edges = edges[["source", "target", "q", "window_steps", "pass_period"]]
    events, _, times = load_events()
    first = PROJECT_YEARS[0]
    counted = T.count_edges(edges, events[["node_id", "step"]], times, len(nodes), first, 4 * len(PROJECT_YEARS))
    quarters = T.year_quarters(YEARS, first)
    return {"years": YEARS, "nodes": nodes, "edges": counted["edges"], "matched": T.group(counted["counts"], quarters),
            "year_events": T.group(counted["node_events"], quarters), "largest": counted["largest"]}


def tropical_sectors(latitude, longitude):
    """
    The three parts of the tropics (20 S to 20 N) by longitude: west, centre and far east.

    Returns three arrays of True/False, one entry per node. The borders are
    `WEST_OF` and `FAR_EAST_FROM`, round numbers that were set before the
    first run of step 16.
    """
    tropics, lon = latitude_band(latitude) == 1, np.asarray(longitude, float)
    return tropics & (lon < WEST_OF), tropics & (lon >= WEST_OF) & (lon < FAR_EAST_FROM), tropics & (lon >= FAR_EAST_FROM)


def year_strength(matched, year_events, source, target, n_nodes, keep=None):
    """
    In-strength of every node in every year.

    `matched` holds the matches of every edge per year (edges x years) and
    `year_events` the events of every node per year (nodes x years).
    `source` and `target` are the two ends of every edge. The link measure of
    an edge in a year is matches / sqrt(events of the source x events of the
    target), all from that year, and 0 when one of the two has no event. The
    in-strength of a node is the sum over the edges that lead into it. `keep`
    selects edges, for the strict network. Returns nodes x years.
    """
    source, target = np.asarray(source), np.asarray(target)
    if keep is not None:
        matched, source, target = matched[keep], source[keep], target[keep]
    n_years = matched.shape[1]
    weight = T.slice_weight(matched, year_events[source], year_events[target], np.eye(n_years, dtype=np.float32))
    return np.stack([np.bincount(target, weights=weight[:, y], minlength=n_nodes) for y in range(n_years)], axis=1)


def shuffled_index(index, n_shuffles, rng):
    """The index in row 0 and the same values in random order of the years in the rows below it."""
    index = np.asarray(index, float)
    return np.stack([index] + [rng.permutation(index) for _ in range(n_shuffles)])


def design(years, detrend):
    """Columns that are removed before a fit: the mean, and with `detrend` also a straight line over the years."""
    years = np.asarray(years, float)
    columns = [np.ones(len(years))] + ([years - years.mean()] if detrend else [])
    return np.stack(columns, axis=1)


def remainder(values, years, detrend=False):
    """
    What is left of `values` after the mean, or the mean and the straight line over the years, is removed.

    `values` is years x anything. The line is fitted by least squares,
    separately for every column.
    """
    d = design(years, detrend)
    values = np.asarray(values, float)
    return values - d @ np.linalg.lstsq(d, values, rcond=None)[0]


def correlations(values, index, years=None, detrend=False):
    """
    Correlation of the in-strength of every node with every version of the index.

    `values` is years x nodes and `index` versions x years (the real index
    and the shuffled ones). The correlation is that of Pearson: both series
    are brought to mean 0, and the sum of their products is divided by their
    lengths. With `detrend` a straight line over the years is removed from
    both first. Returns versions x nodes. A node without variation gets 0.
    """
    years = np.arange(len(values)) if years is None else years
    x = remainder(values, years, detrend)
    i = remainder(np.atleast_2d(index).T, years, detrend).T
    x_size, i_size = np.sqrt((x ** 2).sum(0)), np.sqrt((i ** 2).sum(1))
    flat = x_size <= 1e-12 * max(1.0, float(np.abs(values).max()))
    with np.errstate(invalid="ignore", divide="ignore"):
        r = (i @ x) / (i_size[:, None] * x_size[None, :])
    r[:, flat] = 0.0
    return np.nan_to_num(r)


def predict_left_out(values, index, years=None, detrend=False):
    """
    Predict the index of every year from the pattern of the other years.

    `values` is years x nodes and `index` versions x years. For each year the
    four steps of test B in the text at the top of this file are done
    without that year. Returns two arrays of versions x years: the predicted
    index, and the base, which is what is known without the swell. The base
    is the mean index of the other years, or with `detrend` the straight line
    through the index of the other years, read at the left-out year. The
    prediction is the base plus what the map of the left-out year adds.

    A node without variation in the other years is left out of that fit.
    """
    values, index = np.asarray(values, float), np.atleast_2d(np.asarray(index, float))
    n_years = len(values)
    years = np.arange(n_years) if years is None else np.asarray(years, float)
    d_all = design(years, detrend)
    predicted, base = np.zeros(index.shape), np.zeros(index.shape)
    for t in range(n_years):
        rest = np.arange(n_years) != t
        d = d_all[rest]
        read_at_t = d_all[t] @ np.linalg.pinv(d)            # weights of the other years in the fitted value at year t
        x = values[rest] - d @ np.linalg.lstsq(d, values[rest], rcond=None)[0]
        x_out = values[t] - read_at_t @ values[rest]
        spread = np.sqrt((x ** 2).mean(0))
        use = spread > 1e-12 * max(1.0, float(np.abs(values).max()))
        z, z_out = x[:, use] / spread[use], x_out[use] / spread[use]
        i = index[:, rest] - (index[:, rest] @ np.linalg.pinv(d).T) @ d.T
        base[:, t] = index[:, rest] @ read_at_t
        with np.errstate(invalid="ignore", divide="ignore"):
            pattern = (i @ z) / (i ** 2).sum(1)[:, None]    # slope of every node on the index, versions x nodes
            added = (pattern @ z_out) / (pattern ** 2).sum(1)
        predicted[:, t] = base[:, t] + np.nan_to_num(added)
    return predicted, base


def row_correlation(a, b):
    """Correlation of every row of `a` with the same row of `b`. A row without variation gets 0."""
    a = a - a.mean(1, keepdims=True)
    b = b - b.mean(1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.nan_to_num((a * b).sum(1) / np.sqrt((a ** 2).sum(1) * (b ** 2).sum(1)))


def prediction_scores(values, index, years=None, detrend=False):
    """
    Correlation of the predicted with the real index, for every version of the index.

    Without `detrend` the predicted index is compared with the real one.
    With `detrend` the straight line of the other years is taken off both
    first. Otherwise a trend of the index alone would count as a successful
    prediction, without any help from the swell. Returns the scores, and the
    predicted and the real values of version 0 as they were compared.
    """
    index = np.atleast_2d(np.asarray(index, float))
    predicted, base = predict_left_out(values, index, years, detrend)
    shown, real = (predicted - base, index - base) if detrend else (predicted, index)
    return row_correlation(shown, real), shown[0], real[0]


def one_sided_p(scores):
    """Share of the versions with a score at least as large as that of the real index in entry 0, itself included."""
    scores = np.asarray(scores, float)
    return float((scores >= scores[0] - 1e-9).mean())


def run_tests(values, index, years=None, detrend=False, n_shuffles=N_SHUFFLES, rng=None, limit=LIMIT):
    """
    Test A and test B for one set of years and nodes.

    `values` is years x nodes, `index` one value per year. Both tests use
    the same shuffled versions of the index. Returns a dictionary:
    - `r`, `p_node`: correlation and p-value of every node (test A),
    - `share`: share of the nodes with a p-value at or below `limit`,
    - `share_shuffled`, `share_95`: mean and 95th percentile of this share
      over the shuffled maps,
    - `p_map`: p-value of test A,
    - `r_prediction`, `p_prediction`: correlation of predicted and real
      index, and the p-value of test B,
    - `predicted`, `real`: the values that this correlation compares,
    - `n_shuffles`: the number of shuffles behind the p-values,
    - `flat`: number of nodes without variation.
    """
    rng = np.random.default_rng(SEED) if rng is None else rng
    values = np.asarray(values, float)
    versions = shuffled_index(index, n_shuffles, rng)
    r = correlations(values, versions, years, detrend)
    p_node, share, share_shuffled, share_95, p_map = T.map_test(r, limit)
    scores, predicted, real = prediction_scores(values, versions, years, detrend)
    return {"r": r[0], "p_node": p_node, "share": share, "share_shuffled": share_shuffled, "share_95": share_95,
            "p_map": p_map, "r_prediction": float(scores[0]), "p_prediction": one_sided_p(scores),
            "predicted": predicted, "real": real, "n_shuffles": n_shuffles, "flat": int((np.ptp(values, axis=0) == 0).sum())}


def remove_pairs(values, index, years=None, n_shuffles=PAIR_SHUFFLES, seed=SEED, limit=LIMIT):
    """
    Remove every pair of years in turn and repeat test A and test B without it.

    A result that holds for 20 years can rest on two of them. Checking only
    the pairs that look important would be a choice made after seeing the
    data. This function removes each of the possible pairs (190 for 20
    years), so that a pair of interest can be placed among all of them: is
    it the one pair that breaks the result, or one of many?

    Every pair gets its own stream of random numbers from `seed`. Returns a
    dictionary of arrays with one entry per pair: `first` and `second` (the
    positions of the two years), `share`, `p_map`, `r_prediction` and
    `p_prediction` as in `run_tests`, and `passed` (both p-values at or
    below the limit). This is a description: 190 runs on nearly the same
    data are not 190 tests.
    """
    values, index = np.asarray(values, float), np.asarray(index, float)
    years = np.arange(len(values)) if years is None else np.asarray(years)
    keys = ("share", "p_map", "r_prediction", "p_prediction")
    out = {key: [] for key in ("first", "second") + keys}
    for number, (a, b) in enumerate(combinations(range(len(values)), 2)):
        keep = ~np.isin(np.arange(len(values)), (a, b))
        result = run_tests(values[keep], index[keep], years[keep], n_shuffles=n_shuffles, limit=limit,
                           rng=np.random.default_rng([seed, 1000 + number]))
        out["first"].append(a)
        out["second"].append(b)
        for key in keys:
            out[key].append(result[key])
    out = {key: np.array(column) for key, column in out.items()}
    out["passed"] = (out["p_map"] <= limit) & (out["p_prediction"] <= limit)
    return out


def is_finding(main, strict, limit=LIMIT):
    """
    The rule that was fixed before the run.

    It is a finding when test A and test B both have a p-value at or below
    the limit in the network, and both also in the strict network. The other
    checks do not enter the rule.
    """
    return all(result[key] <= limit for result in (main, strict) for key in ("p_map", "p_prediction"))


# ---- step 18: through which source bands the change comes -----------------------------------------------------------
#
# Step 16 shows where the in-strength changes with the index. The in-strength of a node is a sum over its edges, so
# it can be split by where the edges start: north of 20 N, in the tropics, or south of 20 S. Each part is a series
# over the years, and the three parts add up to the whole. A part that follows the index shows through which band of
# sources the change comes. A source is the cell where an edge starts, an upstream cell. It is not the place where
# the swell was made, and the split does not show what causes the change.

SOURCE_BANDS = ("north of 20 N", "tropics", "south of 20 S")
SERIES_SHUFFLES = 9999      # shuffles of the years for the six series of step 18


def band_series(matched, year_events, source, target, source_band, target_nodes, n_nodes, keep=None):
    """
    In-strength of a target region per year, split by the latitude band of the sources.

    `source_band` holds the band (0, 1, 2 as in `links.latitude_band`) of
    every node and `target_nodes` the ids of the nodes of the target region.
    For each band the in-strength of every target node is summed over the
    edges that start in that band (`year_strength`), and the mean over the
    target nodes is taken. `keep` selects edges, for the strict network.
    Returns years x 3. The three columns add up to the mean in-strength of
    the region.
    """
    source, target = np.asarray(source), np.asarray(target)
    into = np.isin(target, target_nodes)
    if keep is not None:
        into &= keep
    band = np.asarray(source_band)[source]
    return np.stack([year_strength(matched, year_events, source, target, n_nodes, keep=into & (band == b))
                     [target_nodes].mean(0) for b in range(len(SOURCE_BANDS))], axis=1)


def slopes(series, index):
    """
    Change of every series per unit of the index: the slope of the straight line through the years.

    `series` is years x k. The slope of a sum of series is the sum of their
    slopes, so the slopes of the three source bands of a target add up to
    the slope of its whole in-strength. This is what makes shares possible.
    """
    series, index = np.asarray(series, float), np.asarray(index, float)
    centred = index - index.mean()
    return centred @ (series - series.mean(0)) / (centred ** 2).sum()


def series_tests(series, index, n_shuffles=SERIES_SHUFFLES, rng=None):
    """
    Correlate each series with the index and test it by shuffling the years.

    `series` is years x k. The p-value of a series is the share of the
    shuffled indices with a correlation at least as large in either
    direction, the real one included (`slices.shuffle_p`). All series see
    the same shuffles. Returns a dictionary with one entry per series in
    `r`, `p`, `adjusted` (Benjamini and Hochberg over the k series, see
    `slices.adjust`) and `slope`.
    """
    rng = np.random.default_rng(SEED) if rng is None else rng
    series = np.asarray(series, float)
    r = correlations(series, shuffled_index(index, n_shuffles, rng))
    p = np.array([T.shuffle_p(r[:, k]) for k in range(series.shape[1])])
    return {"r": r[0], "p": p, "adjusted": T.adjust(p), "slope": slopes(series, index), "n_shuffles": n_shuffles}


def shares(values):
    """
    Each value as a share of the sum of all values.

    Used for the slopes of the three source bands of a target, and for
    their mean in-strength. When the slopes have different signs, a share
    can be negative or above 1: one band then works against the others.
    """
    values = np.asarray(values, float)
    return values / values.sum()


def is_reproduced(main, strict, expected, limit=LIMIT):
    """
    The rule of step 18, fixed before the run.

    `expected` lists the series that the exploratory check pointed to, as
    pairs of the position of the series and its expected sign. The result
    counts as reproduced when each of them has the expected sign and an
    adjusted p-value at or below the limit in the network, and the same
    sign in the strict network. The p-values of the strict network do not
    decide.
    """
    return all(np.sign(main["r"][k]) == sign and main["adjusted"][k] <= limit and np.sign(strict["r"][k]) == sign
               for k, sign in expected)


# ---- step 19: a second measure, and a buoy with gaps ----------------------------------------------------------------

MIN_MONTH_HOURS = 240       # valid hours that a calendar month of a buoy needs to count, about a third of the month
MIN_YEAR_MONTHS = 9         # such months that a year from July to June needs to count


def year_anomaly(values, years, min_hours=MIN_MONTH_HOURS, min_months=MIN_YEAR_MONTHS):
    """
    A quantity per year from July to June, from an hourly record with gaps.

    A buoy has gaps, and the waves have a strong season. A plain mean over
    the hours of a year would therefore depend on which months are missing.
    Instead every calendar month with at least `min_hours` valid hours gets
    its mean, the mean of the same calendar month over all years is taken
    off, and the value of a year is the mean of these monthly differences.
    A year with fewer than `min_months` such months gets NaN.

    `values` is a pandas Series with an hourly time index and NaN in the
    gaps. `years` are the first calendar years of the years from July to
    June. Returns one value per year.
    """
    valid = values.dropna()
    month = valid.index.year * 12 + valid.index.month - 1
    grouped = valid.groupby(month)
    monthly = grouped.mean()[grouped.count() >= min_hours]
    usual = monthly.groupby(monthly.index % 12).mean()
    difference = monthly - usual.reindex(monthly.index % 12).to_numpy()
    out = []
    for year in years:
        own = difference.reindex([int(year) * 12 + 6 + k for k in range(12)]).dropna()
        out.append(own.mean() if len(own) >= min_months else np.nan)
    return np.array(out, float)


def leave_one_out(series, index):
    """
    The correlation of a series with the index when each year is left out in turn.

    Shows whether one year carries the correlation. Returns one value per
    year that is left out.
    """
    series, index = np.asarray(series, float), np.asarray(index, float)
    keep = ~np.eye(len(series), dtype=bool)
    return np.array([np.corrcoef(series[k], index[k])[0, 1] for k in keep])
