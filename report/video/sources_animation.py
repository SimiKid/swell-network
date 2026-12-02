#!/usr/bin/env python3
"""
Video material: the sources of one coast as a map and as an animation.

Not a pipeline step and not a figure of the report. The map draws the Pacific
as a mesh of triangles, shaded like a relief model. Every 2 degree cell of the
grid is two triangles. The cells of the nodes that send swell to the chosen
coast get the colour of their link measure q, all other sea keeps the darkest
colour. Land is drawn from the land cells of the same grid, with rounded
coasts.

In the animation time runs towards the arrival at the coast. A source lights
up when its swell leaves, which is its travel time before the arrival, and
stays marked. A pulse then moves from the source along the great circle to the
coast and arrives at time zero. The pulses of many sources merge into bands
that close in on the coast. The last frame shows all sources and is the still.

What moves comes from the edges: source, travel time, link measure and
great-circle path. The network holds no positions between a source and the
coast, so the even speed of a pulse along its path and its width are choices
of the display. The faint ripple of the sea changes the shading only, never
the colour step.

The sources are the edges of the swell network that end at the node of the
coast (`data/processed/network.nc`, step 6). With `--extension` they are the
candidate far sources of `pipeline/ext_far_sources.py` instead, and the title
says so. The extension is a proposal that the group has not agreed on.

Usage, from the repository root, after step 6:
  python report/video/sources_animation.py                          Hawaii, video and still
  python report/video/sources_animation.py --coast california
  python report/video/sources_animation.py --coast hawaii-south --extension
  python report/video/sources_animation.py --still-only             only the last frame as PNG
  python report/video/sources_animation.py --gif                    a small GIF and not an MP4

Writes into report/video/:
  sources_<coast>.png      the last frame, with all sources
  sources_<coast>.mp4      the animation, 1920 x 1080, 14 seconds (needs ffmpeg; without it a GIF is written)
The extension adds `_extension` to the file names. Git ignores the videos and
all stills but `sources_hawaii.png`.

Takes about a minute and a half for the MP4. The mesh is drawn with a fixed
seed, so every run gives the same picture.
"""
import argparse
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import animation
from matplotlib.collections import PolyCollection
from matplotlib.colors import BoundaryNorm, ListedColormap, to_rgb
from scipy.ndimage import gaussian_filter
from scipy.spatial import Delaunay

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))
from src import network as W  # noqa: E402
from src.era5 import PROCESSED, PROJECT_YEARS  # noqa: E402
from src.geo import EARTH_RADIUS_KM, gc_km  # noqa: E402
from src.masks import LAND, load_masks  # noqa: E402

# Coasts: name on the map, name in the title and position. The nearest tested node is used, as in step 6.
COASTS = {
    "hawaii": ("Hawaii", "Hawaii", 22.0, 202.0),
    "hawaii-south": ("Hawaii", "the south side of Hawaii", 18.0, 202.0),
    "california": ("California", "California", 36.0, 236.0),
    "chile": ("Central Chile", "central Chile", -34.0, 286.0),
    "australia": ("Eastern Australia", "eastern Australia", -34.0, 152.0),
}
FAR_SOURCES_FILE = PROCESSED / "far_sources.csv"
SEED = 7                    # of the mesh: corner positions, shade of the triangles, colours of the land

# Sea: nine colours from the open sea to the strongest links, and the link measures q that separate them.
SEA = ("#173452", "#1d4466", "#245679", "#2c6a8c", "#36809d", "#4799ab", "#63b4b6", "#8fcfc2", "#c9ead8")
LEVELS = (0.02, 0.04, 0.06, 0.10, 0.15, 0.20, 0.30, 0.45)
LAND_GREENS = ("#6e8f3b", "#7c9c42", "#89aa4a", "#5f7f35", "#97b354", "#738f3e")
LAND_CONTRAST = 0.6         # the greens are drawn this much closer to their mean, so that the land stays calm
SAND = "#dcc78e"
SHADOW = "#0f2236"
MARKER = "#f6e7c1"          # the coast before the arrival
MARKER_ARRIVED = "#ffd166"
MARKER_EDGE = "#7a2e1f"
INK = "#333333"             # title
GREY = "#6b6b6b"            # ticks, labels and frame

LIGHT = np.array([-0.55, 0.65, 1.1]) / np.linalg.norm([-0.55, 0.65, 1.1])    # direction to the light of the relief
RELIEF = 14.0               # height of the relief in degrees per unit of q
JITTER = 0.55               # corners of the cells are moved by up to this many degrees
PULSE_KM = 300.0            # width of a pulse (standard deviation of its bell shape)

FPS = 25
LEAD_SECONDS = 0.6          # calm sea before the first source
TRAVEL_SECONDS = 10.5       # from the longest travel time to the arrival
ARRIVAL_SECONDS = 0.9       # the pulses fade at the coast
HOLD_SECONDS = 2.0          # the last frame is held this long
EASE_SECONDS = 0.4          # a source takes this long to light up


def sources_of(coast, extension):
    """
    The sources of a coast: its node, the node ids of its sources, their travel times in days and their link measures.

    From the network of step 6, or with `extension` from the candidate far
    sources that pass the speed and the land filter.
    """
    if not W.NETWORK_FILE.exists():
        sys.exit("network.nc is missing. Run pipeline/06_filter_network.py first.")
    edges, nodes = W.load_network()
    la, lo = COASTS[coast][2:]
    tested = np.flatnonzero(nodes.tested.to_numpy(bool))
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    node = int(tested[np.argmin(gc_km(lat[tested], lon[tested], la, lo))])
    if not extension:
        mine = edges[edges.target == node]
    else:
        if not FAR_SOURCES_FILE.exists():
            sys.exit("far_sources.csv is missing. Run pipeline/ext_far_sources.py first.")
        table = pd.read_csv(FAR_SOURCES_FILE)
        mine = table[(table.target_node == node) & table.pass_speed & table.pass_land]
        if mine.empty:
            sys.exit(f"The extension has no sources for node {node}. Its coasts are listed in "
                     "pipeline/ext_far_sources.py.")
    return node, mine.source.to_numpy(), mine.lag_h.to_numpy() / 24, mine.q.to_numpy(float)


def unit_vectors(lat, lon):
    """Points on the globe as vectors of length 1, so that angles between them are dot products."""
    la, lo = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], axis=-1)


def smoothstep(x):
    """From 0 to 1 without a jump in speed, for x from 0 to 1."""
    x = np.clip(x, 0.0, 1.0)
    return x * x * (3 - 2 * x)


def sea_mesh(grid_lat, grid_lon, rng):
    """
    The mesh of the sea: corner points and triangles, two triangles per cell of the grid.

    The corners of the cells are moved a little at random, which gives the
    uneven triangles. Corners on the edge of the map stay on it. Every cell is
    cut along its shorter diagonal. Returns the corners as (longitude,
    latitude) and the three corner numbers of every triangle; triangles 2k and
    2k + 1 belong to cell k, counted row by row.
    """
    n_lat, n_lon = len(grid_lat), len(grid_lon)
    lat_step, lon_step = grid_lat[1] - grid_lat[0], grid_lon[1] - grid_lon[0]
    corner_lat = grid_lat[0] - lat_step / 2 + lat_step * np.arange(n_lat + 1)
    corner_lon = grid_lon[0] - lon_step / 2 + lon_step * np.arange(n_lon + 1)
    x, y = np.meshgrid(corner_lon, corner_lat)
    dx, dy = rng.uniform(-JITTER, JITTER, (2, *x.shape))
    dx[:, [0, -1]] = 0
    dy[[0, -1], :] = 0
    corners = np.stack([(x + dx).ravel(), (y + dy).ravel()], axis=1)

    number = np.arange(corners.shape[0]).reshape(x.shape)
    a, b, c, d = number[:-1, :-1].ravel(), number[:-1, 1:].ravel(), number[1:, :-1].ravel(), number[1:, 1:].ravel()
    cut_ad = np.linalg.norm(corners[a] - corners[d], axis=1) <= np.linalg.norm(corners[b] - corners[c], axis=1)
    first = np.where(cut_ad[:, None], np.stack([a, b, d], 1), np.stack([a, b, c], 1))
    second = np.where(cut_ad[:, None], np.stack([a, d, c], 1), np.stack([b, d, c], 1))
    triangles = np.stack([first, second], axis=1).reshape(-1, 3)
    return corners, triangles


def draw_land(ax, masks, rng):
    """
    Draw the land on the map: a shadow, a rim of sand and green triangles.

    The land cells of the grid are blocks of 2 degrees. They are blurred on a
    finer grid and cut at one half, which rounds the coast without moving it.
    The rim follows this line, and the green triangles are cut off a little
    inside it.
    """
    lat, lon = masks.latitude.values, masks.longitude.values
    step, pad, fine = abs(lat[1] - lat[0]), 2, 6
    blocks = np.pad((masks.category.values == LAND).astype(float), pad, mode="edge")     # land goes on past the edge
    smooth = gaussian_filter(np.kron(blocks, np.ones((fine, fine))), sigma=0.33 * fine, mode="nearest")
    offset = (np.arange(smooth.shape[1]) + 0.5) * step / fine
    x = lon[0] - (pad + 0.5) * step + offset
    y = lat[0] + (pad + 0.5) * step - (np.arange(smooth.shape[0]) + 0.5) * step / fine

    ax.contourf(x + 0.45, y - 0.5, smooth, levels=[0.5, 2], colors=[SHADOW], alpha=0.45, zorder=2)
    ax.contourf(x, y, smooth, levels=[0.5, 2], colors=[SAND], zorder=3)
    inner = ax.contourf(x, y, smooth, levels=[0.66, 2])
    coast = inner.get_paths()[0]
    inner.remove()

    spacing = 1.6
    px, py = np.meshgrid(np.arange(x[0], x[-1], spacing), np.arange(y[-1], y[0], spacing))
    points = np.stack([px.ravel(), py.ravel()], axis=1) + rng.uniform(-0.55, 0.55, (px.size, 2))
    triangles = points[Delaunay(points).simplices]
    centre = triangles.mean(axis=1)
    col = np.clip(((centre[:, 0] - x[0]) / (step / fine)).astype(int), 0, len(x) - 1)
    row = np.clip(((y[0] - centre[:, 1]) / (step / fine)).astype(int), 0, len(y) - 1)
    triangles, centre = triangles[smooth[row, col] > 0.2], centre[smooth[row, col] > 0.2]
    greens = np.array([to_rgb(c) for c in LAND_GREENS])
    greens = greens.mean(axis=0) + LAND_CONTRAST * (greens - greens.mean(axis=0))
    greens = greens[rng.integers(0, len(greens), len(triangles))]
    darker_to_the_poles = np.clip(1 - np.abs(centre[:, 1]) / 140, 0.75, 1)[:, None]
    colours = np.clip(greens * darker_to_the_poles * rng.uniform(0.95, 1.05, (len(triangles), 1)), 0, 1)
    land = PolyCollection(triangles, facecolors=colours, edgecolors=colours, linewidths=0.4, zorder=4)
    ax.add_collection(land)
    land.set_clip_path(coast, ax.transData)
    land.set_clip_box(ax.bbox)                      # the path alone would let the land run past the frame


def degrees(value, positive, negative):
    """A coordinate as text: 22, "N", "S" gives 22° N."""
    return f"{abs(value):g}°" + (f" {positive if value > 0 else negative}" if value else "")


def build(coast, extension, dpi):
    """Draw the map and return the figure, the function that draws one frame and the number of frames."""
    masks = load_masks()
    node, sources, days, strength = sources_of(coast, extension)
    grid_lat, grid_lon = masks.latitude.values, masks.longitude.values
    node_id = masks.node_id.values
    is_node = masks.node.values == 1
    n_lat, n_lon = is_node.shape
    rng = np.random.default_rng(SEED)

    # cell of every node, counted row by row as in the mesh
    cell_of = np.zeros(int(node_id.max()) + 1, int)
    cell_of[node_id[is_node]] = np.flatnonzero(is_node.ravel())
    source_cell = cell_of[sources]
    target_lat, target_lon = grid_lat[cell_of[node] // n_lon], grid_lon[cell_of[node] % n_lon]

    corners, triangles = sea_mesh(grid_lat, grid_lon, rng)
    shade_of_triangle = rng.uniform(-0.045, 0.045, len(triangles))
    corner_vector = unit_vectors(corners[:, 1], corners[:, 0])
    source_vector = unit_vectors(grid_lat[source_cell // n_lon], grid_lon[source_cell % n_lon])
    target_vector = unit_vectors(target_lat, target_lon)
    angle = np.arccos(np.clip(source_vector @ target_vector, -1, 1))       # source to coast, as seen from the centre
    sea_colours = np.array([to_rgb(c) for c in SEA])

    # Time: the frames before the arrival run evenly from the longest travel time to zero.
    longest = float(days.max()) if len(days) else 1.0
    frames_per_day = TRAVEL_SECONDS * FPS / longest
    lead, travel, arrival = (round(seconds * FPS) for seconds in (LEAD_SECONDS, TRAVEL_SECONDS, ARRIVAL_SECONDS))
    n_frames = lead + travel + arrival + round(HOLD_SECONDS * FPS) + 1
    ease_days = EASE_SECONDS * FPS / frames_per_day

    fig = plt.figure(figsize=(12.8, 7.2), dpi=dpi, facecolor="white")
    lon_edges = grid_lon[0] - 1, grid_lon[-1] + 1
    lat_edges = grid_lat[-1] - 1, grid_lat[0] + 1
    left, bottom, width = 0.14, 0.10, 0.62
    height = width * 12.8 / 7.2 * (lat_edges[1] - lat_edges[0]) / (lon_edges[1] - lon_edges[0])
    beside = left + width + 0.04                    # the column of the clock and the colour bar
    ax = fig.add_axes((left, bottom, width, height))
    ax.set_xlim(*lon_edges)
    ax.set_ylim(*lat_edges)
    ax.set_facecolor(SEA[0])
    sea = PolyCollection(corners[triangles], linewidths=0.35, zorder=1)
    ax.add_collection(sea)
    draw_land(ax, masks, rng)
    marker, = ax.plot([target_lon], [target_lat], marker="h", markersize=10, markerfacecolor=MARKER,
                      markeredgecolor=MARKER_EDGE, markeredgewidth=1.5, linestyle="none", zorder=9)
    to_the_left = target_lon > 262
    ax.annotate(COASTS[coast][0], (target_lon, target_lat), xytext=(-11 if to_the_left else 11, 0),
                textcoords="offset points", ha="right" if to_the_left else "left", va="center", fontsize=10,
                color=MARKER, zorder=10)

    ax.set_xticks(np.arange(120, 291, 30), [f"{v}° E" for v in range(120, 291, 30)])
    ax.set_yticks(np.arange(-60, 61, 30), [degrees(v, "N", "S") for v in range(-60, 61, 30)])
    ax.tick_params(labelsize=10, colors=GREY, length=3, width=0.6)
    for side in ax.spines.values():
        side.set_linewidth(0.6)
        side.set_color(GREY)
        side.set_zorder(11)

    top = bottom + height
    if extension:
        title = (f"Candidate far sources of swell at {COASTS[coast][1]}: {len(sources):,} nodes "
                 "(extension, not the swell network)")
    else:
        title = (f"Sources of large swell at {COASTS[coast][1]}: {len(sources):,} nodes, "
                 f"ERA5 {PROJECT_YEARS[0]}–{PROJECT_YEARS[-1]}")
    fig.text(left, top + 0.028, title, ha="left", va="bottom", fontsize=13, color=INK)
    clock = fig.text(beside, top, "", ha="left", va="top", fontsize=10, color=INK)

    scale = BoundaryNorm((0, *LEVELS), len(SEA), extend="max")
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=scale, cmap=ListedColormap(SEA)),
                       cax=fig.add_axes((beside, bottom, 0.012, 0.50)), spacing="uniform", ticks=(0, *LEVELS),
                       format="{x:.2f}")
    bar.set_label("link measure q", fontsize=10, color=GREY)
    bar.ax.tick_params(labelsize=10, colors=GREY, length=3, width=0.6)
    bar.outline.set_linewidth(0.6)
    bar.outline.set_edgecolor(GREY)

    def draw(frame, label=True):
        moving = min(frame, lead + travel)
        day = (moving - lead) / frames_per_day - longest                  # days from the arrival, negative before it
        after = np.clip((frame - lead - travel) / arrival, 0, 1)          # 0 at the arrival, 1 when the pulses are gone
        lit = smoothstep((day + days) / ease_days + 0.5)

        # the cells of the sources
        marked = np.zeros(n_lat * n_lon)
        marked[source_cell] = strength * lit

        # the pulses: each one a bell shape around its place on the great circle
        on = lit > 0
        pulse_at_corner = np.zeros(len(corners))
        if on.any() and after < 1:
            done = np.clip((day + days[on]) / days[on], 0, 1)[:, None]
            w = angle[on][:, None]
            place = (np.sin((1 - done) * w) * source_vector[on] + np.sin(done * w) * target_vector) / np.sin(w)
            km = EARTH_RADIUS_KM * np.arccos(np.clip(corner_vector @ place.T, -1, 1))
            bells = (strength[on] * lit[on] * (1 - smoothstep(after))) * np.exp(-0.5 * (km / PULSE_KM) ** 2)
            pulse_at_corner = bells.max(axis=1)
        value = np.maximum(np.repeat(marked, 2), pulse_at_corner[triangles].mean(axis=1))

        # relief: the corners are as high as the cells around them or the pulse, plus a faint ripple
        cells = np.pad(marked.reshape(n_lat, n_lon), 1)
        around = (cells[:-1, :-1] + cells[:-1, 1:] + cells[1:, :-1] + cells[1:, 1:]).ravel() / 4
        phase = frame / FPS
        ripple = (0.10 * np.sin(corners[:, 0] / 8 + 0.5 * phase) * np.cos(corners[:, 1] / 6.5 - 0.3 * phase)
                  + 0.05 * np.sin(corners[:, 0] / 3.1 - corners[:, 1] / 4.3 + phase))
        relief = np.column_stack([corners, RELIEF * np.maximum(around, pulse_at_corner) + 9 * ripple])[triangles]
        normal = np.cross(relief[:, 1] - relief[:, 0], relief[:, 2] - relief[:, 0])
        normal *= np.sign(normal[:, 2:3])
        normal /= np.linalg.norm(normal, axis=1, keepdims=True)
        shade = 0.80 + 0.32 * np.clip(normal @ LIGHT, 0, 1) + shade_of_triangle
        colours = np.clip(sea_colours[np.digitize(value, LEVELS)] * shade[:, None], 0, 1)
        sea.set_facecolor(colours)
        sea.set_edgecolor(colours)

        arrived = float(smoothstep(2.5 * (frame - lead - travel) / arrival))
        marker.set_markersize(10 + 4 * arrived)
        marker.set_markerfacecolor(tuple((1 - arrived) * np.array(to_rgb(MARKER))
                                         + arrived * np.array(to_rgb(MARKER_ARRIVED))))
        # the number keeps its width: the digits of the font are equally wide, and so is the figure space
        clock.set_text(f"{max(-day, 0):4.1f}".replace(" ", " ") + " days before arrival" if label else "")
        return sea, marker, clock

    return fig, draw, n_frames


def main():
    parser = argparse.ArgumentParser(description="Map and animation of the sources of one coast, for the video.")
    parser.add_argument("--coast", choices=sorted(COASTS), default="hawaii")
    parser.add_argument("--extension", action="store_true",
                        help="show the candidate far sources of pipeline/ext_far_sources.py and not the network")
    parser.add_argument("--still-only", action="store_true", help="write only the last frame as PNG")
    parser.add_argument("--gif", action="store_true", help="write a small GIF and not an MP4")
    args = parser.parse_args()

    stem = f"sources_{args.coast.replace('-', '_')}" + ("_extension" if args.extension else "")
    as_gif = args.gif or shutil.which("ffmpeg") is None
    if as_gif and not args.gif and not args.still_only:
        print("ffmpeg was not found, so a GIF is written and not an MP4.")

    # the still: all sources, without the label of the animation
    fig, draw, n_frames = build(args.coast, args.extension, dpi=150)
    draw(n_frames - 1, label=False)
    fig.savefig(HERE / f"{stem}.png")
    plt.close(fig)
    print(f"Written: report/video/{stem}.png")
    if args.still_only:
        return

    fig, draw, n_frames = build(args.coast, args.extension, dpi=60 if as_gif else 150)
    if as_gif:
        # every second frame keeps the GIF small
        movie = animation.FuncAnimation(fig, draw, frames=range(0, n_frames, 2), blit=False)
        movie.save(HERE / f"{stem}.gif", writer=animation.PillowWriter(fps=FPS / 2))
    else:
        movie = animation.FuncAnimation(fig, draw, frames=n_frames, blit=False)
        writer = animation.FFMpegWriter(fps=FPS, codec="libx264", bitrate=6000, extra_args=["-pix_fmt", "yuv420p"])
        movie.save(HERE / f"{stem}.mp4", writer=writer)
    plt.close(fig)
    print(f"Written: report/video/{stem}.{'gif' if as_gif else 'mp4'}")


if __name__ == "__main__":
    main()
