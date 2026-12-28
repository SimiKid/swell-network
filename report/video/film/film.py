"""
Renders the scenes of the film, in the order of the script.

  python report/video/film/film.py <scene>                 every step of a scene as a film in 4K
  python report/video/film/film.py <scene> --step 2        one step
  python report/video/film/film.py <scene> --ends          the last picture, which the next scene needs for its camera move
  python report/video/film/film.py <scene> --stops         a picture of every moment at which the scene waits
  python report/video/film/film.py <scene> --still 3 6     pictures at these seconds
  python report/video/film/film.py <scene> --cut 1.2       a picture of the camera move from the scene before
  python report/video/film/film.py --all                   everything, scene by scene

SHARP=1 gives quick drafts in 1080p, and WAIT=1 keeps the waiting at the end of a step short.
The films go to data/processed/video/, which Git ignores.
"""

import subprocess
import sys

import change_data
import cinema as C
import scenes_coasts
import scenes_method
import scenes_network
import script

CLASSES = {
    c.name: c
    for module in (scenes_method, scenes_network, scenes_coasts)
    for c in vars(module).values()
    if isinstance(c, type) and issubclass(c, C.Scene) and c.__module__ == module.__name__
}
SCENES = [CLASSES[name] for name, *_ in script.SCRIPT]


def render_all():
    """Every scene in a process of its own: first the last pictures, then the films."""
    if not change_data.FILE.exists():
        change_data.main()
    for more in (["--ends"], []):
        for scene in SCENES:
            subprocess.run([sys.executable, __file__, scene.name, *more], check=True)


if __name__ == "__main__":
    render_all() if sys.argv[1:] == ["--all"] else C.main(SCENES)
