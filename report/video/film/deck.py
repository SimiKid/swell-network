"""
Puts the films of the steps into a PowerPoint file: one slide per press of the arrow key, with the words in the notes.

  python report/video/film/deck.py               the deck for the recording, with the films in 4K
  python report/video/film/deck.py --small       the deck of the repository, report/video/swell_video.pptx

Every film fills its slide and starts by itself. Until then the slide shows its
first picture. The films follow each other without a visible cut, so the deck
looks like one take. The last slide is a page to set up the camera.

The deck for the recording is about 620 MB and goes to data/processed/video/,
which Git ignores. GitHub takes no file above 100 MB. `--small` therefore writes
the films again in 1080p, and cuts the time at the end of a step in which only
the sea moves to `REST` seconds. The pictures and the words are the same.

Needs ffmpeg and the films of `film.py`.
"""
import argparse
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import script
import stage as T
from lxml import etree
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.dml import MSO_LINE
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN
from pptx.opc.constants import RELATIONSHIP_TYPE as RT
from pptx.oxml.ns import qn
from pptx.util import Emu, Pt

STEPS, SMALL = T.WORK / "steps", T.WORK / "small"
LARGE_DECK, SMALL_DECK = T.WORK / "swell_video.pptx", T.HERE.parent / "swell_video.pptx"
PX = 6350  # EMU per pixel of a 1920 x 1080 slide
CAMERA = (1626, 786, 270)  # place of the person who speaks: left, top, size of the circle
REST = 3.0  # seconds that the sea moves at the end of a step of the small deck
DARK, WHITE, BLUE = "071225", "FFFFFF", "4FB3F0"
P = "http://schemas.openxmlformats.org/presentationml/2006/main"
R = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
P14 = "http://schemas.microsoft.com/office/powerpoint/2010/main"

# starts the film `spid` as soon as the slide appears, `ms` = its length
AUTOPLAY = """<p:timing xmlns:p="{ns}"><p:tnLst><p:par><p:cTn id="1" dur="indefinite" restart="never" nodeType="tmRoot"><p:childTnLst>
<p:seq concurrent="1" nextAc="seek"><p:cTn id="2" dur="indefinite" nodeType="mainSeq"><p:childTnLst>
<p:par><p:cTn id="3" fill="hold"><p:stCondLst><p:cond delay="indefinite"/><p:cond evt="onBegin" delay="0"><p:tn val="2"/></p:cond></p:stCondLst><p:childTnLst>
<p:par><p:cTn id="4" fill="hold"><p:stCondLst><p:cond delay="0"/></p:stCondLst><p:childTnLst>
<p:par><p:cTn id="5" presetID="1" presetClass="mediacall" presetSubtype="0" fill="hold" nodeType="afterEffect"><p:stCondLst><p:cond delay="0"/></p:stCondLst><p:childTnLst>
<p:cmd type="call" cmd="playFrom(0.0)"><p:cBhvr><p:cTn id="6" dur="{ms}" fill="hold"/><p:tgtEl><p:spTgt spid="{spid}"/></p:tgtEl></p:cBhvr></p:cmd>
</p:childTnLst></p:cTn></p:par></p:childTnLst></p:cTn></p:par></p:childTnLst></p:cTn></p:par></p:childTnLst></p:cTn>
<p:prevCondLst><p:cond evt="onPrev" delay="0"><p:tgtEl><p:sldTgt/></p:tgtEl></p:cond></p:prevCondLst>
<p:nextCondLst><p:cond evt="onNext" delay="0"><p:tgtEl><p:sldTgt/></p:tgtEl></p:cond></p:nextCondLst></p:seq>
<p:video><p:cMediaNode vol="80000"><p:cTn id="7" fill="hold" display="0"><p:stCondLst><p:cond delay="indefinite"/></p:stCondLst></p:cTn><p:tgtEl><p:spTgt spid="{spid}"/></p:tgtEl></p:cMediaNode></p:video>
</p:childTnLst></p:cTn></p:par></p:tnLst></p:timing>"""


def run(*command):
    return subprocess.run([str(c) for c in command], capture_output=True, text=True, check=True).stdout


def length(path):
    """Seconds of a film."""
    return float(run("ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", path))


def still(path, out, last=False, width=1920, quality=88):
    """
    The first or the last picture of a film as a JPEG.

    It is taken as a PNG first: a JPEG straight from ffmpeg has slightly other
    colours, and the start of the film would blink. It is written once, as long as
    the film stays the same.
    """
    if out.exists() and out.stat().st_mtime > path.stat().st_mtime:
        return out
    first = out.with_suffix(".png")
    where = ("-sseof", "-0.2") if last else ()
    run("ffmpeg", "-y", "-loglevel", "error", *where, "-i", path, "-frames:v", "1", "-pix_fmt", "rgb24", first)
    image = Image.open(first).convert("RGB")
    image.resize((width, width * 9 // 16), Image.LANCZOS).save(out, quality=quality, subsampling=0 if quality > 80 else 2)
    first.unlink()
    return out


def shrink(name):
    """A film of a step in 1080p with a short rest at the end. It is written once."""
    source, small = STEPS / f"{name}.mp4", SMALL / f"{name}.mp4"
    if not small.exists() or small.stat().st_mtime < source.stat().st_mtime:
        seconds = min(length(source), moving(name) + REST)
        run("ffmpeg", "-y", "-loglevel", "error", "-i", source, "-t", f"{seconds:.2f}", "-vf", "scale=1920:1080:flags=lanczos",
            "-c:v", "libx264", "-preset", "slower", "-tune", "animation", "-crf", "31", "-g", "600", "-pix_fmt", "yuv420p", "-movflags", "+faststart", small)
    return small


def moving(name):
    """Seconds of a film until only the sea moves. `film.py` writes them next to the film."""
    return float((STEPS / f"{name}.txt").read_text())


def pixels(*values):
    """Pixels as the length unit of PowerPoint."""
    return [Emu(round(v * PX)) for v in values]


def add_slide(deck, words, top=-140):
    """A dark slide. Its title is a real one, for the outline and for screen readers, and lies above the edge of the slide."""
    slide = deck.slides.add_slide(deck.slide_layouts.get_by_name("Title Only"))
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = RGBColor.from_string(DARK)
    holder = slide.shapes.title
    holder.left, holder.top, holder.width, holder.height = pixels(110, top, 1700, 70)
    write(holder.text_frame, words, 26, bold=True)
    return slide


def write(frame, words, size, colour=WHITE, bold=False, align=PP_ALIGN.LEFT):
    frame.word_wrap = True
    frame.margin_left = frame.margin_right = frame.margin_top = frame.margin_bottom = 0
    frame.paragraphs[0].alignment = align
    part = frame.paragraphs[0].add_run()
    part.text = words
    part.font.name, part.font.size, part.font.bold, part.font.color.rgb = "Arial", Pt(size), bold, RGBColor.from_string(colour)


def add_text(slide, words, left, top, width, size, colour=WHITE, bold=False, align=PP_ALIGN.LEFT):
    write(slide.shapes.add_textbox(*pixels(left, top, width, 60)).text_frame, words, size, colour, bold, align)


def add_film(slide, path, words, quality):
    """A film as large as the slide, which starts by itself. `words` says what it shows, for screen readers."""
    poster = still(path, path.with_suffix(".first.jpg"), quality=quality)
    movie = slide.shapes.add_movie(str(path), *pixels(0, 0, 1920, 1080), poster_frame_image=str(poster), mime_type="video/mp4")
    movie._element.nvPicPr.cNvPr.set("descr", words)
    old = slide._element.find(qn("p:timing"))
    if old is not None:
        slide._element.remove(old)
    timing = AUTOPLAY.format(ns=P, spid=movie.shape_id, ms=round(1000 * length(path)))
    slide._element.append(etree.fromstring(re.sub(r">\n<", "><", timing)))
    fade = etree.fromstring(f'<p:transition xmlns:p="{P}" spd="fast"><p:fade/></p:transition>')
    slide._element.find(qn("p:timing")).addprevious(fade)


def notes(k, j, number):
    """The notes of a step: the words first, so that they can be read without scrolling, then the next press of the key."""
    _, who, title, steps, extra = script.SCRIPT[k]
    lines = [steps[j][1], ""]
    if j + 1 < len(steps):
        lines.append(f"[KEY] {steps[j + 1][0]}")
    elif k + 1 < len(script.SCRIPT):
        _, after, name, *_ = script.SCRIPT[k + 1]
        lines.append(f"[KEY] Next scene: {name}" if after == who else f"END OF THE PART OF {who.upper()}. {after} goes on with: {name}")
    else:
        lines.append("End of the video.")
    lines += ["", f"Slide {number}. {who}, scene {k + 1}: {title}, step {j + 1} of {len(steps)}. On screen: {steps[j][0]}"]
    if extra and j + 1 == len(steps):
        lines += ["", f"For questions, not to say: {extra}"]
    return "\n".join(lines)


def add_setup_page(deck):
    """The last page: where the camera goes. As the last one it does not change the numbers of the other slides."""
    slide = add_slide(deck, "Set-up page, not part of the video", 90)
    for i, words in enumerate(("Show this page in full screen, as you will record it.",
                               "Move your camera onto the circle at the bottom right.",
                               "Go to the first slide of your part and record. Every press of the arrow key starts the next step.",
                               "The picture waits for you: only the sea moves until you press the key again.")):
        add_text(slide, f"{i + 1}", 110, 250 + 110 * i, 60, 26, BLUE, True)
        add_text(slide, words, 180, 258 + 110 * i, 1500, 18)
    add_text(slide, "In pixels of a 1920 × 1080 picture: circle 270 × 270 at 1626, 786", 180, 710, 1300, 14)
    x, y, size = CAMERA
    ring = slide.shapes.add_shape(MSO_SHAPE.OVAL, *pixels(x, y, size, size))
    ring.fill.background()
    ring.line.color.rgb, ring.line.width, ring.line.dash_style = RGBColor.from_string(WHITE), Pt(2), MSO_LINE.DASH
    ring.shadow.inherit = False
    ring.name = "place for the camera"
    add_text(slide, "camera", x, y + size / 2 - 18, size, 16, align=PP_ALIGN.CENTER)
    slide.notes_slide.notes_text_frame.text = "SET-UP PAGE. Not part of the video."


def add_sections(deck, groups):
    """One section per speaker in the slide list of PowerPoint. `groups` = (name, slide ids)."""
    slides = "".join(
        f'<p14:section name="{name}" id="{{00000000-0000-0000-0000-{k + 1:012d}}}"><p14:sldIdLst>'
        + "".join(f'<p14:sldId id="{i}"/>' for i in ids) + "</p14:sldIdLst></p14:section>" for k, (name, ids) in enumerate(groups))
    lists = etree.fromstring(f'<p:extLst xmlns:p="{P}"><p:ext uri="{{521415D9-36F7-43E2-AB2F-B90AF26B5E84}}">'
                             f'<p14:sectionLst xmlns:p14="{P14}">{slides}</p14:sectionLst></p:ext></p:extLst>')
    old = deck.part._element.find(qn("p:extLst"))
    if old is not None:
        deck.part._element.remove(old)
    deck.part._element.append(lists)


def list_notes_master(deck):
    """
    Name the master of the notes in the presentation.

    python-pptx adds the master but not this entry. PowerPoint opens the file all
    the same, but Keynote calls it invalid.
    """
    master = deck.part.relate_to(deck.part.notes_master_part, RT.NOTES_MASTER)
    entry = (f'<p:notesMasterIdLst xmlns:p="{P}" xmlns:r="{R}"><p:notesMasterId r:id="{master}"/></p:notesMasterIdLst>')
    deck.part._element.find(qn("p:sldMasterIdLst")).addnext(etree.fromstring(entry))


def build(path, small=False):
    deck = Presentation()
    deck.slide_width, deck.slide_height = pixels(1920, 1080)
    deck.part._element.find(qn("p:sldSz")).attrib.pop("type", None)  # the template is a 4:3 one and says so
    SMALL.mkdir(parents=True, exist_ok=True)
    number, parts = 0, {}
    for k, (name, who, title, steps, _) in enumerate(script.SCRIPT):
        for j, (what, _) in enumerate(steps):
            number += 1
            slide = add_slide(deck, f"{k + 1}. {title}" + (f" ({j + 1} of {len(steps)})" if len(steps) > 1 else ""))
            add_film(slide, shrink(f"{name}_{j + 1}") if small else STEPS / f"{name}_{j + 1}.mp4", what, 72 if small else 88)
            slide.notes_slide.notes_text_frame.text = notes(k, j, number)
            parts.setdefault(who, []).append(slide.slide_id)
    add_setup_page(deck)
    groups = [(f"{who}: {script.PARTS[who]}", ids) for who, ids in parts.items()]
    add_sections(deck, [*groups, ("Set-up page", [deck.slides[-1].slide_id])])
    list_notes_master(deck)
    deck.core_properties.title, deck.core_properties.author = "Where do the waves come from?", script.AUTHORS
    deck.core_properties.last_modified_by = script.AUTHORS
    deck.core_properties.created = deck.core_properties.modified = datetime.now(timezone.utc).replace(tzinfo=None)
    deck.save(path)
    print(Path(path).name, len(deck.slides), "slides,", round(Path(path).stat().st_size / 1e6), "MB")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="PowerPoint file with one film per slide")
    parser.add_argument("--small", action="store_true", help="films in 1080p, for the repository")
    args = parser.parse_args()
    build(SMALL_DECK if args.small else LARGE_DECK, args.small)
