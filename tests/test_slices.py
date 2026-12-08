"""
Tests for `src/slices.py` and `src/enso.py`: weights per time slice, the shuffle tests and the El Nino years.

Small cases whose answer is known. No downloaded data is needed.
"""
import numpy as np
import pandas as pd
import pytest

from src import enso
from src import links as L
from src import slices as T


def test_episode_needs_five_seasons_in_a_row():
    values = [0.5, 0.6, 0.7, 0.6, 0.4, 0.5, 0.5, 0.5, 0.5, 0.5, 0.0, -0.5, -0.9, -0.6, -0.5, -0.5]
    assert enso.episodes(values).tolist() == [0] * 5 + [1] * 5 + [0] + [-1] * 5


def test_known_el_nino_and_la_nina_years():
    years = list(range(2005, 2025))
    state = dict(zip(years, enso.year_states(years)))
    assert [y for y in years if state[y] == 1] == [2006, 2009, 2014, 2015, 2018, 2023]
    assert [y for y in years if state[y] == 0] == [2012, 2013, 2019]
    oni = dict(zip(years, enso.year_states(years, enso.ONI)))
    assert oni[2015] == 1 and oni[2010] == -1           # the strongest episodes agree in both indices


def test_index_of_a_year_is_that_of_its_ndj_season():
    values = enso.year_index([2015, 2023, 2010])
    assert values.tolist() == [2.3, 1.4, -1.5]
    years = np.arange(2005, 2025)
    index, state = enso.year_index(years), enso.year_states(years)
    assert index[state == 1].min() >= 0.5 and index[state == -1].max() <= -0.5


def test_every_year_of_the_index_has_twelve_seasons():
    for table in (enso.RONI, enso.ONI):
        assert sorted(table) == list(range(2004, 2026)) and all(len(v) == 12 for v in table.values())


def test_quarters_of_years_and_half_years():
    assert T.quarter_index([2005, 2005, 2006], [1, 12, 4], 2005).tolist() == [0, 3, 5]
    assert T.year_quarters([2005], 2005).tolist() == [[2, 3, 4, 5]]             # July 2005 to June 2006
    summer, winter = T.half_year_quarters([2005], 2005)
    assert summer.tolist() == [[1, 2]] and winter.tolist() == [[3, 4]]          # April to September, October to March


def spaced(rng, n_steps, n_nodes, n_events):
    """Events at least 10 steps apart, as a time x node table."""
    table = np.zeros((n_steps, n_nodes), bool)
    for k in range(n_nodes):
        table[rng.choice(n_steps // 10, n_events, replace=False) * 10 + rng.integers(0, 4), k] = True
    return table


def test_all_quarters_together_give_the_link_measure_of_the_scan():
    rng = np.random.default_rng(1)
    events = spaced(rng, 4000, 5, 120)
    events[8:, 4] |= events[:-8, 0]                                             # node 4 follows node 0 after 8 steps
    q, _, window = L.lag_scan(events, events, return_window=True)
    steps = np.flatnonzero(events[:, 3])
    hit = T.matches(events, steps, [0, 1, 2], window[[0, 1, 2], 3])
    counts = T.count_per_quarter(hit, steps // 1000, 4)
    assert counts.shape == (3, 4)
    weight = T.slice_weight(counts.astype(np.float32),
                            np.stack([np.bincount(np.flatnonzero(events[:, k]) // 1000, minlength=4) for k in range(3)]),
                            np.bincount(steps // 1000, minlength=4), np.ones((4, 1)))
    assert weight[:, 0] == pytest.approx(q[[0, 1, 2], 3], abs=1e-5)


def test_count_edges_gives_back_the_link_measure_and_sorts_by_target():
    rng = np.random.default_rng(7)
    table = spaced(rng, 4000, 4, 120)
    table[8:, 3] |= table[:-8, 0]                                               # node 3 follows node 0 after 8 steps
    q, _, window = L.lag_scan(table, table, return_window=True)
    pairs = [(0, 3), (1, 2), (2, 3), (0, 1)]
    edges = pd.DataFrame({"source": [i for i, _ in pairs], "target": [j for _, j in pairs],
                          "q": [q[i, j] for i, j in pairs], "window_steps": [window[i, j] for i, j in pairs]})
    step, node = np.nonzero(table)
    events = pd.DataFrame({"node_id": node, "step": step})
    times = pd.date_range("2005-01-01", periods=4000, freq="6h")                # 2.7 years, 11 quarters
    out = T.count_edges(edges, events, times, 4, 2005, 12)
    assert out["edges"].target.tolist() == [1, 2, 3, 3] and out["bounds"].tolist() == [0, 0, 1, 2, 4]
    assert out["counts"].shape == (4, 12) and out["largest"] < 1e-5
    assert out["node_events"].sum(1).tolist() == table.sum(0).tolist()
    assert out["counts"][2].sum() >= 110                                        # the planted edge 0 -> 3
    with pytest.raises(ValueError, match="do not add up"):
        T.count_edges(edges.assign(q=edges.q + 0.1), events, times, 4, 2005, 12)


def test_matches_use_the_window_and_never_delay_zero():
    source = np.zeros((100, 1), bool)
    source[[10, 50, 80], 0] = True
    hit = T.matches(source, [14, 18, 50, 81], [0], [1])
    assert hit[:, 0].tolist() == [False, False, False, True]                    # 50 is delay 0, 81 is delay 1
    assert T.matches(source, [14, 18, 57], [0], [7])[:, 0].tolist() == [False, True, True]
    assert not T.matches(source, [2], [0], [4]).any()                           # before the first time step


def test_weight_of_a_slice_uses_the_events_of_the_slice():
    matched = np.array([[4.0, 0.0, 2.0]])
    n_source, n_target = np.array([[4.0, 5.0, 8.0]]), np.array([4.0, 5.0, 2.0])
    select = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    assert T.slice_weight(matched, n_source, n_target, select)[0] == pytest.approx([1.0, 0.0, 0.5])
    assert T.slice_weight(matched, n_source, n_target, np.zeros((3, 1)))[0, 0] == 0


def test_selections_keep_the_number_of_units():
    rng = np.random.default_rng(2)
    states = np.array([1, 1, 0, -1, -1, -1])
    a, b = T.state_selections(states, 50, rng)
    assert a[:, 0].tolist() == (states == 1).tolist() and b[:, 0].tolist() == (states == -1).tolist()
    assert (a.sum(0) == 2).all() and (b.sum(0) == 3).all() and not (a & b).any()
    second, first = T.season_selections(4, 50, rng)
    assert first[:, 0].tolist() == [True] * 4 + [False] * 4
    assert ((first[:4] ^ first[4:]).all()) and (second == ~first).all()         # one half of every year in each slice


def test_bearing_difference_takes_the_short_way():
    assert T.difference("bearing", np.array([10.0]), np.array([350.0]))[0] == 20
    assert T.difference("bearing", np.array([350.0]), np.array([10.0]))[0] == -20
    d = T.describe(np.array([[1.0], [1.0]]), np.array([100.0, 300.0]), np.array([350.0, 10.0]), [True, False])
    assert d["distance"][0] == 200 and d["across"][0] == 0.5
    assert min(d["bearing"][0], 360 - d["bearing"][0]) == pytest.approx(0, abs=1e-4)


def coast(rng, n_years, states, shift):
    """Two sources, one near and one far. In the years of state 1 a share `shift` of the matches moves to the far one."""
    n_target = np.full(n_years, 20.0, np.float32)
    far = np.where(states == 1, 0.3 + shift, 0.3)
    matched = np.stack([rng.binomial(20, 0.6 - (far - 0.3)), rng.binomial(20, far)]).astype(np.float32)
    return matched, np.full((2, n_years), 20.0, np.float32), n_target


def test_a_planted_shift_is_found_and_its_absence_is_not():
    rng = np.random.default_rng(3)
    states = np.array([1] * 6 + [-1] * 11 + [0] * 3)
    a, b = T.state_selections(states, 999, rng)
    args = (np.array([1000.0, 8000.0]), np.array([300.0, 180.0]), [False, True])
    found = T.compare(*coast(rng, 20, states, 0.25), a, b, 6, 11, *args)
    assert found["distance"][2] > 500 and found["distance"][3] <= 0.01 and found["across"][3] <= 0.01
    assert found["events"][2] == 0 and found["events"][3] == 1
    p = [T.compare(*coast(rng, 20, states, 0.0), a, b, 6, 11, *args)["distance"][3] for _ in range(200)]
    assert 0.01 <= np.mean(np.array(p) <= 0.05) <= 0.10                         # about 5% without a shift


def test_few_events_are_not_compared():
    rng = np.random.default_rng(4)
    states = np.array([1, -1, -1])
    a, b = T.state_selections(states, 9, rng)
    out = T.compare(np.ones((2, 3)), np.full((2, 3), 5.0), np.full(3, 5.0), a, b, 1, 2,
                    np.array([1.0, 2.0]), np.zeros(2), [False, False])
    assert list(out) == ["events"]


def test_a_real_difference_that_is_not_a_number_stops_the_comparison():
    rng = np.random.default_rng(6)
    states = np.array([1, 1, -1, -1])
    a, b = T.state_selections(states, 9, rng)
    # the sources have events only in the La Nina years, so the El Nino slice has no supply and no mean distance
    matched = np.array([[0.0, 0.0, 5.0, 5.0], [0.0, 0.0, 5.0, 5.0]], np.float32)
    n_source = np.array([[0.0, 0.0, 10.0, 10.0], [0.0, 0.0, 10.0, 10.0]], np.float32)
    with pytest.raises(ValueError, match="'distance' is not a number"):
        T.compare(matched, n_source, np.full(4, 10.0), a, b, 2, 2, np.array([1.0, 2.0]), np.zeros(2), [False, False],
                  min_events=1)


def test_p_value_at_the_limit_of_the_shuffles_is_written_as_at_most():
    assert T.p_text(1 / 10000, n_shuffles=9999) == "at most 0.0001"
    assert T.p_text(2 / 10000, n_shuffles=9999) == "0.0002"
    assert T.p_text(T.shuffle_p([5.0] + [1.0] * 999), n_shuffles=999, digits=3) == "at most 0.001"


def test_adjusted_p_values():
    assert T.adjust([0.01, 0.04, 0.03, 0.5]) == pytest.approx([0.04, 0.16 / 3, 0.16 / 3, 0.5])
    assert T.adjust([0.9, 1.0]).max() <= 1


def test_map_test_tells_a_signal_from_noise():
    rng = np.random.default_rng(5)
    noise = rng.normal(size=(400, 300))
    _, share, mean, _, p = T.map_test(noise)
    assert mean == pytest.approx(0.05, abs=0.01) and p > 0.01
    noise[0, :150] += 5
    p_node, share, _, _, p = T.map_test(noise)
    assert share > 0.4 and p == 1 / 400 and (p_node[:150] < 0.05).all()
