# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Schultze et al. (2011), Figure 2: argon's yields across a focus.

The paper prints no table. Figure 2 (pdf page 6) is a vector drawing of seven series in
six panels: the yields of Ar1+ to Ar6+ (circles) against the position x of the
detection volume, and half their sum, with the authors' ADK lines. Each series of
circles is one path, blue (Ar1+ to Ar5+) or green (Ar6+); every circle in it is a
closed subpath of four cubic curves, 13 vertices. A marker's position is the centre of
its bounding box. Each panel's axes are calibrated from its own tick marks (the short
strokes inside its frame), whose labels are read from the page's text and checked.

The ion of a panel is the label inside its frame (``Ar`` then ``1+``); the bottom-left
panel holds two series, Ar5+ (blue) and Ar6+ (green), and the script checks that the
green one is the lower, as its arrow shows. The half-sum panel and the lines are not
curated (the record's notes).
"""

import itertools
from collections import defaultdict

import numpy as np
from _figure import Axis, Painted, painted, texts
from _library import Point, archive_original, write

DIRECTORY = "Schultze_2011_SpatiallyResolvedMeasurement"
PAGE = 6
FIGURE = (140.0, 430.0, 480.0, 740.0)  # the figure's region on the page, pt
BLACK = (0, 0, 0)
BLUE = (0, 0, 255)
GREEN = (0, 128, 0)
CIRCLE = 13  # vertices of one marker: a move and four cubic curves
X_TICKS = (-20.0, -10.0, 0.0, 10.0, 20.0)
Y_TICKS = (0.0, 0.2, 0.4, 0.6)
TOLERANCE = 0.05  # pt, _figure's default: the y ticks depart by 0.021 pt (2e-4)


def _frames(found: list[Painted]) -> list[Painted]:
    """Return the six panels' frames: black paths of 16 vertices, about 121 pt wide."""
    frames = [
        p
        for p in found
        if p.stroke == BLACK and len(p.vertices) == 16 and 120 < p.right - p.left < 123
    ]
    if len(frames) != 6:
        msg = f"expected six panel frames, found {len(frames)}"
        raise ValueError(msg)
    return sorted(frames, key=lambda f: (-f.top, f.left))


def _inside(frame: Painted, x: float, y: float, margin: float = 1.0) -> bool:
    """Whether a point lies inside a frame (with a margin for markers on its edge)."""
    return (
        frame.left - margin <= x <= frame.right + margin
        and frame.bottom - margin <= y <= frame.top + margin
    )


def _axes(frame: Painted, found: list[Painted]) -> tuple[Axis, Axis]:
    """Return a panel's x and y axes, calibrated from its tick strokes.

    A tick is a black path of four vertices spanning the frame, with a short stroke at
    each end (as drawn by the plotting program): vertical ones are the x ticks, the
    horizontal ones the y ticks. The -20 tick of x is drawn in the frame's own path.
    """
    xs, ys = set(), set()
    for p in found:
        if p.stroke != BLACK or len(p.vertices) != 4:
            continue
        v = p.vertices
        if not _inside(frame, *v.mean(axis=0)):
            continue
        if np.ptp(v[:, 0]) < 0.01:  # vertical: an x tick
            xs.add(round(float(v[0, 0]), 3))
        elif np.ptp(v[:, 1]) < 0.01:  # horizontal: a y tick
            ys.add(round(float(v[0, 1]), 3))
    # The -20 ticks are drawn inside the frame's own path, as the others are drawn in
    # theirs: short vertical strokes (about 1.2 pt) at the frame's top and bottom edges.
    vertices = frame.vertices
    for start, end in itertools.pairwise(vertices):
        if abs(start[0] - end[0]) < 0.01 and 0.5 < abs(start[1] - end[1]) < 2.0:
            xs.add(round(float(start[0]), 3))
    x_positions, y_positions = sorted(xs), sorted(ys)
    if len(x_positions) != len(X_TICKS) or len(y_positions) != len(Y_TICKS):
        msg = f"ticks found: x {x_positions}, y {y_positions}"
        raise ValueError(msg)
    x_axis = Axis(tuple(x_positions), X_TICKS, tolerance=TOLERANCE)
    y_axis = Axis(tuple(y_positions), Y_TICKS, tolerance=TOLERANCE)
    x_axis.check()
    y_axis.check()
    return x_axis, y_axis


def _labels_agree(frame: Painted, x_axis: Axis, y_axis: Axis) -> None:
    """Check each tick label's text against the value its tick is given."""
    labels = texts(archive_original(DIRECTORY), PAGE, FIGURE)
    printed = {label.replace("\N{MINUS SIGN}", "-") for label, _, _ in labels}
    for value in X_TICKS:
        if f"{value:g}" not in printed:
            msg = f"no x label {value:g} on the page"
            raise ValueError(msg)
    for value in Y_TICKS:
        if f"{value:g}" not in printed:
            msg = f"no y label {value:g} on the page"
            raise ValueError(msg)
    # The labels sit under and left of the frame, centred on their ticks.
    below = [
        (t, x)
        for t, x, y in labels
        if frame.bottom - 12 < y < frame.bottom and frame.left - 5 < x < frame.right + 5
    ]
    for text, x in below:
        value = float(text.replace("\N{MINUS SIGN}", "-"))
        if abs(float(x_axis(x)) - value) > 1.0:  # um: a label's centre is near its tick
            msg = f"x label {text} at {x:.2f} pt reads {float(x_axis(x)):.2f}"
            raise ValueError(msg)
    left = [
        (t, y)
        for t, x, y in labels
        if frame.left - 14 < x < frame.left and frame.bottom - 3 < y < frame.top
    ]
    for text, y in left:
        value = float(text)
        if abs(float(y_axis(y)) - value) > 0.02:  # a label's centre is near its tick
            msg = f"y label {text} at {y:.2f} pt reads {float(y_axis(y)):.3f}"
            raise ValueError(msg)


def _ions(frame: Painted) -> list[str]:
    """Return the ion labels inside a panel (``Ar`` followed by its charge)."""
    labels = texts(archive_original(DIRECTORY), PAGE, FIGURE)
    found = []
    for text, x, y in labels:
        if text.endswith("+") and _inside(frame, x, y, margin=0.0):
            found.append((x, f"Ar{text}"))
    return [name for _, name in sorted(found)]


def _markers(path: Painted) -> list[tuple[float, float]]:
    """Return the centres of a series' circles, after checking each is one circle."""
    vertices = path.vertices
    if len(vertices) % CIRCLE:
        msg = f"{len(vertices)} vertices is not a whole number of circles"
        raise ValueError(msg)
    centres, sizes = [], []
    for chunk in vertices.reshape(-1, CIRCLE, 2):
        width, height = np.ptp(chunk, axis=0)
        sizes.append((width, height))
        centres.append(tuple((chunk.min(axis=0) + chunk.max(axis=0)) / 2))
    sizes_array = np.array(sizes)
    median = float(np.median(sizes_array))
    if np.max(np.abs(sizes_array - median)) > 0.02 * median:  # one marker size
        msg = "a chunk of 13 vertices is not a circle of the series' size"
        raise ValueError(msg)
    return sorted(centres)


def extract() -> dict[str, list[Point]]:
    """Read the six series and return their points."""
    found = painted(archive_original(DIRECTORY), PAGE, FIGURE)
    frames = _frames(found)
    series = [p for p in found if p.stroke in {BLUE, GREEN} and len(p.vertices) > 100]
    files: dict[str, list[Point]] = {}
    peaks: dict[str, float] = {}
    by_frame: defaultdict[int, list[Painted]] = defaultdict(list)
    for path in series:
        (index,) = [
            i for i, f in enumerate(frames) if _inside(f, *path.vertices.mean(axis=0))
        ]
        by_frame[index].append(path)
    for index, frame in enumerate(frames):
        ions = _ions(frame)
        if ions == ["Ari+"]:  # the half-sum panel, 1/2 sum_i Ar^(i+): not curated
            continue
        x_axis, y_axis = _axes(frame, found)
        _labels_agree(frame, x_axis, y_axis)
        paths = by_frame[index]
        # Ar5+ (blue) and Ar6+ (green) share the bottom-left panel.
        shared = {"Ar5+": BLUE, "Ar6+": GREEN}
        colour = shared if len(ions) == 2 else {ions[0]: BLUE}
        for ion, wanted in colour.items():
            (path,) = [p for p in paths if p.stroke == wanted]
            points = []
            for row, (x, y) in enumerate(_markers(path), start=1):
                position, value = float(x_axis(x)), float(y_axis(y))
                points.append(
                    Point(
                        row=f"p{row:02d}",
                        x=f"{position:.2f}",
                        value=f"{value:.4f}",
                        printed=f"Fig. 2, {ion}: marker at ({x:.3f}, {y:.3f}) pt",
                    )
                )
            files[f"Ar/schultze_2011__fig2_{ion}.csv"] = points
            peaks[ion] = max(float(p.value) for p in points)
            steps = np.diff([float(p.x) for p in points])
            print(
                f"{ion}: {len(points)} markers, x {points[0].x} to {points[-1].x} um, "
                f"steps {steps.min():.2f} to {steps.max():.2f}, peak {peaks[ion]:.3f}"
            )
    if sorted(files) != [f"Ar/schultze_2011__fig2_Ar{q}+.csv" for q in range(1, 7)]:
        msg = f"series found: {sorted(files)}"
        raise ValueError(msg)
    # The arrow labelled Ar6+ points to the lower series of its panel; and Ar5+ is
    # the predominant charge state (p. 4).
    if not peaks["Ar6+"] < peaks["Ar5+"]:
        msg = "the green series is not the lower of the bottom-left panel"
        raise ValueError(msg)
    return files


def main() -> None:
    """Check the figure and write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
