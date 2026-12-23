"""
Tests of the common look of the report figures.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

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
