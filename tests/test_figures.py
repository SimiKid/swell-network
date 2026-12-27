"""
Tests of the common look of the report figures.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from src import figures as F
from src.sources import COASTS
from tests.test_maps import small_masks


def test_degree_labels():
    assert [F.degree_label(v, "N", "S") for v in (30, 0, -60)] == ["30°N", "0°", "60°S"]


def test_every_coast_has_a_window_around_it():
    for name, lat, lon in COASTS:
        west, east, south, north = F.COAST_WINDOWS[name]
        assert west < lon < east and south < lat < north


def test_report_map_shows_the_window_and_leaves_the_style_outside_alone():
    size = plt.rcParams["font.size"]
    with F.report_style():
        fig, ax = plt.subplots()
        F.report_map(ax, small_masks(), [1.0, 2.0, float("nan"), 3.0, 4.0], "title", window=(100, 103, -1, 3),
                     scale=F.AMOUNT, levels=F.even_steps(4))
        fig.canvas.draw()
        assert ax.get_xlim() == (100, 103) and ax.get_title("left") == "title"
        plt.close(fig)
    assert plt.rcParams["font.size"] == size


def test_even_steps_are_round_and_few():
    assert F.even_steps(178).tolist() == [0, 25, 50, 75, 100, 125, 150, 175]
    assert np.allclose(F.even_steps(0.31), [0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3])
    assert all(4 <= len(F.even_steps(x)) <= 8 and F.even_steps(x)[-1] <= x for x in np.geomspace(0.01, 900, 200))


def test_every_cell_gets_the_colour_of_its_value():
    fig, ax = plt.subplots()
    values, levels = [0.5, 1.0, float("nan"), 2.5, 9.0], (0, 1, 2, 3)
    F.report_map(ax, small_masks(), values, scale=F.AMOUNT, levels=levels, extend="max")
    drawn = ax.collections[0].get_facecolor()[::2, :3][(small_masks().node.values == 1).ravel()]
    steps = F.AMOUNT(np.linspace(0, 1, 4))[:, :3]
    expected = np.array([steps[0], steps[1], matplotlib.colors.to_rgb(F.SEA), steps[2], steps[3]])
    shading = np.array([0.061, 0.061, 0.14, 0.061, 0.061])
    assert (np.abs(drawn / expected - 1).max(axis=1) < shading).all()
    plt.close(fig)


def test_outline_leaves_out_the_borders_to_cells_that_are_not_nodes():
    masks = small_masks()
    fig, ax = plt.subplots()
    F.outline(ax, masks, np.zeros(5))
    assert len(ax.collections[0].get_segments()) == 0
    F.outline(ax, masks, np.arange(5))
    assert len(ax.collections[1].get_segments()) > 0
    plt.close(fig)


def test_a_distance_circle_keeps_the_limits_of_the_map():
    fig, ax = plt.subplots()
    ax.set_xlim(150, 250)
    ax.set_ylim(0, 60)
    F.distance_circle(ax, 202, 22, 4000, 180)
    assert ax.get_xlim() == (150, 250) and ax.get_ylim() == (0, 60)
    assert ax.texts[0].get_text() == "4,000 km" and abs(ax.texts[0].get_position()[1] - (22 - 35.97)) < 0.01
    plt.close(fig)


def test_the_equator_is_drawn_only_when_both_sides_are_shown():
    masks = small_masks()
    for south, lines in ((-30, 1), (-1, 0)):
        fig, ax = plt.subplots()
        F.report_map(ax, masks, window=(100, 120, south, 30))
        assert len(ax.lines) == lines
        plt.close(fig)


def test_edges_fade_in_towards_the_target_and_show_their_direction():
    fig, ax = plt.subplots()
    F.edge_curves(ax, np.array([40.0, 10.0]), np.array([180.0, 200.0]), np.array([0, 1]), np.array([1, 0]))
    colours = ax.collections[0].get_colors().reshape(2, -1, 4)
    assert (np.diff(colours[:, :, 3], axis=1) > 0).all() and np.allclose(colours[:, -1, 3], 1)
    assert np.allclose(colours[0, 0, :3], matplotlib.colors.to_rgb(F.FLOW))
    assert np.allclose(colours[1, 0, :3], matplotlib.colors.to_rgb(F.AWAY))
    plt.close(fig)


def test_the_key_of_a_map_explains_every_sign():
    with F.report_style():
        fig, _ = plt.subplots()
        F.map_key(fig, ("coast", "coast"), ("dot", "fails"), ("dashed", "limit"), (F.NO_LINKS, "no links"))
        assert [text.get_text() for text in fig.legends[0].get_texts()] == ["coast", "fails", "limit", "no links"]
        fig.canvas.draw()
        plt.close(fig)


def test_a_colour_bar_works_with_steps_and_with_a_smooth_scale():
    with F.report_style():
        fig, ax = plt.subplots()
        points = ax.scatter([0, 1], [0, 1], c=[0, 4000], cmap="viridis")
        F.colour_bar(fig, points, ax, "distance (km)", format="{x:,.0f}")
        steps = F.report_map(ax, small_masks(), np.array([0.5, 1.5, np.nan, 2.5, 3.5]), scale=F.AMOUNT, levels=(0, 1, 2, 3, 4))
        assert F.colour_bar(fig, steps, ax, "q").get_ticks().tolist() == [0, 1, 2, 3, 4]
        fig.canvas.draw()
        plt.close(fig)
