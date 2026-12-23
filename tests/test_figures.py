"""
Tests of the common look of the report figures.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path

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
        F.report_map(ax, small_masks(), [1.0, 2.0, float("nan"), 3.0, 4.0], "title", window=(100, 103, -1, 3))
        fig.canvas.draw()
        assert ax.get_xlim() == (100, 103) and ax.get_title("left") == "title"
        plt.close(fig)
    assert plt.rcParams["font.size"] == size


def lightness(colours):
    """Perceived lightness (OKLab) of RGB colours."""
    c = np.asarray(colours)
    linear = np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
    cones = linear @ np.array([[0.4122, 0.5363, 0.0514], [0.2119, 0.6807, 0.1074], [0.0883, 0.2817, 0.6300]]).T
    return np.cbrt(cones) @ np.array([0.2105, 0.7936, -0.0041])


def scale(name, values):
    return lightness(plt.get_cmap(name)(np.asarray(values))[:, :3])


def test_amounts_and_times_get_lighter_in_even_steps():
    for name in (F.AMOUNT, F.TIME):
        steps = np.diff(scale(name, np.linspace(0, 1, 11)))
        assert steps.min() > 0.05 and steps.max() < 0.08


def test_differences_are_as_dark_below_zero_as_above():
    below, above = scale(F.DIFFERENCE, np.linspace(0.5, 0, 6)), scale(F.DIFFERENCE, np.linspace(0.5, 1, 6))
    assert np.abs(below - above).max() < 0.02


def test_outline_leaves_out_the_borders_to_cells_that_are_not_nodes():
    masks = small_masks()
    fig, ax = plt.subplots()
    F.outline(ax, masks, np.zeros(5))
    assert len(ax.collections[0].get_segments()) == 0
    F.outline(ax, masks, np.arange(5))
    assert len(ax.collections[1].get_segments()) > 0
    plt.close(fig)


def on_land(lat, lon):
    return any(Path(ring).contains_point((lon, lat)) for ring in F.land_outlines())


def test_the_coastlines_lie_where_they_should():
    for lat, lon in ((-25, 135), (36, 138), (40, 250), (19.6, 204.5), (-44, 170), (-40, 290)):
        assert on_land(lat, lon)                    # Australia, Japan, North America, Hawaii, New Zealand, South America
    for _, lat, lon in COASTS:
        assert not on_land(lat, lon)
    assert not on_land(0, 220)


def test_a_distance_circle_keeps_the_limits_of_the_map():
    fig, ax = plt.subplots()
    ax.set_xlim(150, 250)
    ax.set_ylim(0, 60)
    F.distance_circle(ax, 202, 22, 4000, 180)
    assert ax.get_xlim() == (150, 250) and ax.get_ylim() == (0, 60)
    assert ax.texts[0].get_text() == "4,000 km" and abs(ax.texts[0].get_position()[1] - (22 - 35.97)) < 0.01
    plt.close(fig)
