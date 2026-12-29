"""
Tests of the code that makes the video: the script, the drawing tools and the PowerPoint file.

They need neither the data nor the rendered films.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from pptx import Presentation
from pptx.oxml.ns import qn

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "report/video/film"))
import deck  # noqa: E402
import script  # noqa: E402
import script_pdf  # noqa: E402
import stage  # noqa: E402

STEPS = [(who, what, words) for _, who, _, steps, _ in script.SCRIPT for what, words in steps]


def spoken(name):
    """All words of a scene."""
    return " ".join(words for _, words in script.BY_NAME[name][3])


def test_everyone_speaks_once_and_in_the_agreed_order():
    order = [who for who, *_ in STEPS]
    blocks = [who for k, who in enumerate(order) if k == 0 or order[k - 1] != who]
    assert blocks == ["Simone", "Titouan", "Elia", "Ali"] == list(script.PARTS)


@pytest.mark.parametrize("who", list(script.PARTS))
def test_a_part_takes_about_five_minutes(who):
    minutes = sum(script.seconds(words) for speaker, _, words in STEPS if speaker == who) / 60
    assert 4.2 <= minutes <= 5.2


def test_every_step_has_something_to_see_and_to_say():
    assert len(script.BY_NAME) == len(script.SCRIPT)
    assert all(what.strip() and words.strip() for _, what, words in STEPS)


def test_the_spoken_numbers_are_those_of_the_results():
    nodes = len(pd.read_csv(ROOT / "results/02_nodes.csv"))
    assert f"{nodes:,} cells are left" in spoken("nodes")

    swell = pd.read_csv(ROOT / "results/19_el_nino_swell.csv")
    centre = swell[swell.target == "centre"].groupby("year").agg(energy=("energy_m2", "sum"), index=("roni_ndj", "first"))
    rise = centre.energy[centre["index"] >= 0.5].mean() / centre.energy[centre["index"] <= -0.5].mean() - 1
    assert f"{100 * rise:.0f} per cent higher in El Niño years" in spoken("swell")


def test_time_to_speak():
    assert script.seconds("one " * script.WORDS_PER_MINUTE) == pytest.approx(60)


def test_something_fades_in_and_out_again():
    assert stage.smooth(np.array([-1, 0, 0.5, 1, 2])).tolist() == [0, 0, 0.5, 1, 1]
    assert [stage.fade(t, 1, 4, ease=1) for t in (0.5, 1.5, 2.5, 3.5, 4.5)] == [0, 0.5, 1, 0.5, 0]


def test_a_layer_covers_only_its_place():
    frame = np.zeros((4, 4, 3), np.float32)
    white, half = np.ones((2, 2, 3), np.float32), np.full((2, 2, 1), 0.5, np.float32)
    stage.put(frame, (slice(0, 2), slice(1, 3), white, half), 0.5)
    assert np.allclose(frame[:2, 1:3], 0.25) and frame.sum() == pytest.approx(0.25 * 12)


def test_notes_hold_the_words_and_the_next_press():
    first = deck.notes(0, 0, 1).splitlines()
    assert first[0] == script.SCRIPT[0][3][0][1] and first[2] == f"[KEY] {script.SCRIPT[0][3][1][0]}"
    last = max(k for k, s in enumerate(script.SCRIPT) if s[1] == "Simone")
    assert "END OF THE PART OF SIMONE. Titouan goes on" in deck.notes(last, len(script.SCRIPT[last][3]) - 1, 33)


def test_the_slides_in_the_repository_hold_the_words_of_the_script():
    slides = Presentation(deck.SMALL_DECK).slides
    steps = [(k, j) for k, scene in enumerate(script.SCRIPT) for j in range(len(scene[3]))]
    assert len(slides) == len(steps) + 1        # the last one is the page to set up the camera
    for number, ((k, j), slide) in enumerate(zip(steps, slides), start=1):
        assert slide.notes_slide.notes_text_frame.text == deck.notes(k, j, number)


def test_kept_numbers_are_counted_again_after_a_new_run(tmp_path):
    kept, source = tmp_path / "kept.npz", tmp_path / "source.nc"
    source.touch()
    assert not stage.is_current(kept, source)
    kept.touch()
    os.utime(source, (1000, 1000))
    os.utime(kept, (2000, 2000))
    assert stage.is_current(kept, source)
    os.utime(source, (3000, 3000))
    assert not stage.is_current(kept, source)


def test_the_presentation_names_the_master_of_its_notes(tmp_path):
    """Without this entry Keynote does not open the file."""
    slides = Presentation()
    deck.add_slide(slides, "A title").notes_slide.notes_text_frame.text = "words"
    deck.list_notes_master(slides)
    slides.save(tmp_path / "deck.pptx")
    again = Presentation(tmp_path / "deck.pptx")
    listed = again.part._element.findall(f"{qn('p:notesMasterIdLst')}/{qn('p:notesMasterId')}")
    assert [again.part.related_part(e.get(qn("r:id"))) for e in listed] == [again.part.notes_master_part]


def test_signs_that_mean_something_to_latex_are_safe():
    assert script_pdf.tex("77% & 1.80 m²") == r"77\% \& 1.80 m\textsuperscript{2}"
    assert script_pdf.clock(125.4) == "2:05"
