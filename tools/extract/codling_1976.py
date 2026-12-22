# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Codling et al. (1976), Fig. 1: neon's 2p asymmetry parameter, digitised.

The paper prints no table: beta of neon's 2p photoelectrons, from threshold to 80 eV
above it, is given in Fig. 1 alone (p. L84, PDF page 3, library figure ``fig_1``), with
error bars (data rule 8, TC-699). The maintainer allowed it to be digitised and used in
neon's recommended photorecombination table, on condition that it is cross-checked
against the tabulated points there are and looks reasonable (TC-1192).

The page is one embedded one-bit image, 2076 pixels wide, 300 pixels per inch, read by
:func:`_figure.image` at its native pixels. No vector drawing exists. Taken: the open
circles with their error bars ('Present data'). Read but not curated: the filled
circles, the three points of Dehmer et al. 1975 that the figure plots (curated from
their Table I as ``dehmer_1975/ne_2p``), and the filled triangle, the point of
Wuilleumier and Krause 1974 at the photoelectron energy the text prints, 87.3 eV
(p. L85), whose positions check the calibration against printed numbers. Not taken:
the curves (HF-L, HF-V, RPAE).

How the image is read (a pixel is ink when darker than ``INK``):

* the frame: the rows where a long run of ink crosses the figure (the top and bottom
  lines), and the longest run of ink along the bottom line (its extent).
* the axes: the photoelectron energy from its ticks, 0 to 90 eV in steps of 10: the 0
  and 90 eV ticks continue the frame's left and right lines below the bottom line; all
  ten are the runs of ink in the rows ``X_TICK_ROWS`` below the bottom line (above the
  labels). beta from the ticks left of the frame, -1 to 2 in steps of 1: the runs of
  ink in the column ``Y_TICK_COLUMN`` pixels left of the 0 eV tick. Each tick is the
  centre of its run; the ticks of each axis must lie on one linear scale within
  ``TICK_TOLERANCE``. The drawing itself is irregular by a few pixels: the ticks of the
  top line, read in the rows ``X_TOP_ROWS`` above it, lie up to 4.5 pixels from those
  of the bottom line, and that departure is part of the digitising uncertainty.
* the open circles: each is seeded at a pixel inside its hole, found by inspecting the
  image (``CIRCLES``). The hole is the white region connected to the seed within
  ``HOLE`` pixels; it must hold between ``HOLE_AREA`` pixels and be no wider or taller
  than ``HOLE_SIZE``. The marker is the centroid of the hole; the midpoints of the
  hole's extent along the row and the column through the centroid must agree with it
  within ``CENTRE_AGREEMENT``.
* the error bars: from the hole's top (bottom) edge outward along the bar, the run of
  ink through the bar's column in each row; the bar ends at the last row of the
  contiguous ink. Its end is the mean row of the outermost group of rows whose run is
  a cap's width (``CAP_WIDTH``); a curve crossing the bar gives a longer run and is
  passed over. A bar whose cap lies in the curves or on another marker is not read at
  that end (``CIRCLES``, with the reason), and the other half-bar stands for both.
* the filled markers: each seeded by inspection (``DEHMER``, ``TRIANGLE``). The curves
  run through all of them, so the marker is what survives an erosion of the ink by a
  disc of radius ``FILLED_ERODE`` (thicker than any curve, thinner than the marker):
  the eroded component within ``FILLED_SEARCH`` of the seed with the most pixels, at
  least ``FILLED_PIXELS``, at its centroid (the centroid of a triangle for the
  triangle).

The figure's own plotting is checked against printed numbers: the filled circles are
Dehmer et al.'s three points, whose kinetic energies and beta Table I of their paper
prints (:func:`dehmer_1975.neon_points`), and the triangle's photoelectron energy is
the 87.3 eV the text prints (its beta is not printed in this paper). The largest
difference between a filled marker as read and its printed point, in each coordinate,
is taken as the figure's plotting uncertainty; an extraction whose difference exceeds
``PLOTTED`` is refused.

The photon energy is the photoelectron energy read plus neon's first ionisation
energy (``nist_asd_2026/ie_Ne_I``, the 2P3/2 threshold to which OEP 12 refers an LS
table): the paper does not say from which threshold of the unresolved doublet it
counts the electron's energy. The abscissa's uncertainty is half the splitting of the
two thresholds (``nist_asd_2026/level_Ne+_2P12``), the digitising (the centre to
``CENTRE_PIXELS``, and the drawing's worst departure from a linear scale) and the
plotting uncertainty, in quadrature; it is carried into beta through the local slope
of the digitised points (the central difference of the neighbours, one-sided at the
ends).

``sigma`` is the half-length of the bar in beta (the mean of the two halves where both
are read), the abscissa's share, the digitising of beta and its plotting uncertainty,
in quadrature. Each ``printed`` cell gives the hole's centre (column, row), the
photoelectron energy read, and the rows of the bar's ends.
"""

import math
from collections import deque
from dataclasses import dataclass

import numpy as np
from _figure import Axis, image
from _library import Point, archive_original, write
from dehmer_1975 import neon_points
from scipy import ndimage

from optmat._catalogue import dataset
from optmat.constants import E_CHARGE, HBAR, C

DIRECTORY = "Codling_1976_AngularDistributionPhotoionization"
PAGE = 3
SHAPE = (2945, 2076)
INK = 128
FRAME_RUN = 900  # pixels: a frame line's ink along its row (the lines are ~1180 long)
FIGURE_ROWS = (1000, 1800)  # the figure's rows on the page (the caption is below)
X_VALUES = tuple(float(v) for v in range(0, 100, 10))
Y_VALUES = (2.0, 1.0, 0.0, -1.0)
X_TICK_ROWS = (3, 9)  # rows below the bottom frame line searched for the x ticks
X_TOP_ROWS = (3, 12)  # rows above the top frame line searched for its ticks (10-80 eV)
Y_TICK_COLUMN = 9  # columns left of the 0 eV tick where the y ticks are read
TICK_TOLERANCE = 4.0  # pixels: the drawing is irregular (the 90 eV tick, 3.7 px off)
HOLE = 10  # pixels: the search for the hole about the seed
HOLE_AREA = (70, 130)  # pixels: the hole of an open circle (about 11 across)
HOLE_SIZE = 14  # pixels: a hole is 10 to 13 across
CENTRE_AGREEMENT = 1.5  # pixels: a one-bit scan of a ring 11 pixels across
RING = 3  # pixels: the ring's thickness, passed over before the bar is followed
CAP_WIDTH = (5, 12)  # pixels: a cap's run (6-9), shorter than a crossing curve
BAR_HALF_WIDTH = 4  # pixels: the bar's run is sought this far about its column
FILLED_ERODE = 4  # pixels: a filled marker is ~10 across, a curve at most ~7 thick
FILLED_SEARCH = 6  # pixels
FILLED_PIXELS = 10  # pixels: the least eroded area of a filled marker
CENTRE_PIXELS = 1.0  # pixels: the digitising of a marker's centre
TRIANGLE_ENERGY = 87.3  # eV: the triangle's photoelectron energy, printed on p. L85
PLOTTED = (
    1.0,
    0.05,
)  # eV, beta: the most a filled marker may lie from its printed point


@dataclass(frozen=True)
class Seed:
    """An open circle seeded by inspection, and which of its bar's ends are read.

    Attributes
    ----------
    column, row : int
        A pixel inside the circle's hole.
    top, bottom : str
        "" if the bar's end is read; otherwise why not.
    """

    column: int
    row: int
    top: str = ""
    bottom: str = ""


_IN_CURVES = "the bar runs into the curves near their minimum; no cap is separable"
CIRCLES: tuple[Seed, ...] = (
    Seed(629, 1581, top=_IN_CURVES),
    Seed(642, 1554, top=_IN_CURVES),
    Seed(655, 1519, top=_IN_CURVES),
    Seed(681, 1453),
    Seed(707, 1413),
    Seed(759, 1325),
    Seed(812, 1275),
    Seed(864, 1245, bottom="the bar ends on Dehmer et al.'s filled circle"),
    Seed(921, 1254),
    Seed(1053, 1227),
    Seed(1144, 1188),
    Seed(1183, 1186),
    Seed(1317, 1236),
    Seed(1445, 1201),
    Seed(1683, 1177),
)
DEHMER: tuple[tuple[int, int], ...] = (
    (690, 1434),
    (863, 1286),
    (977, 1243),
)
"""The filled circles, by inspection: Dehmer et al.'s points, in their order."""
TRIANGLE: tuple[int, int] = (1763, 1173)
"""The filled triangle, by inspection: Wuilleumier and Krause's point."""


def ink(grey: np.ndarray) -> np.ndarray:
    """Return where the page has ink."""
    return grey < INK


def _groups(index: np.ndarray) -> list[np.ndarray]:
    """Return the runs of consecutive integers in a sorted index."""
    return np.split(index, np.flatnonzero(np.diff(index) > 1) + 1)


def frame(dark: np.ndarray) -> tuple[float, float, int, int]:
    """Return the frame's top and bottom lines (pixel centres) and the bottom's extent.

    The extent is the first and last column of the longest run of ink along the bottom
    line.
    """
    first, last = FIGURE_ROWS
    rows = first + np.flatnonzero(dark[first:last].sum(axis=1) > FRAME_RUN)
    lines = _groups(rows)
    if len(lines) != 2:
        msg = f"Fig. 1: frame lines at rows {[float(g.mean()) for g in lines]}"
        raise ValueError(msg)
    top, bottom = (float(g.mean()) for g in lines)
    runs = _groups(np.flatnonzero(dark[round(bottom)]))
    longest = max(runs, key=len)
    return top, bottom, int(longest[0]), int(longest[-1])


def _runs(line: np.ndarray, start: int) -> list[float]:
    """Return the centres of the runs of ink along a line of booleans."""
    index = np.flatnonzero(line)
    if index.size == 0:
        return []
    return [start + float(g.mean()) for g in _groups(index)]


def axes(dark: np.ndarray) -> tuple[Axis, Axis, Axis]:
    """Return the photoelectron-energy (eV) and beta axes, and the top line's ticks.

    The third axis is the top line's ticks (10 to 80 eV), against which the bottom
    line's calibration is compared (:func:`drawing_residual`).
    """
    top, bottom, left, right = frame(dark)
    near, far = X_TICK_ROWS
    band = dark[round(bottom) + near : round(bottom) + far + 1, left : right + 1]
    columns = _runs(band.any(axis=0), left)
    if len(columns) != len(X_VALUES):
        msg = f"Fig. 1: {len(columns)} energy ticks, not {len(X_VALUES)}"
        raise ValueError(msg)
    near, far = X_TOP_ROWS
    above = dark[round(top) - far : round(top) - near + 1, left : right + 1]
    top_columns = _runs(above.any(axis=0), left)
    if len(top_columns) != len(X_VALUES) - 2:
        msg = f"Fig. 1: {len(top_columns)} ticks above the top line, not 8"
        raise ValueError(msg)
    column = round(columns[0]) - Y_TICK_COLUMN
    rows = _runs(dark[round(top) - 5 : round(bottom) + 6, column], round(top) - 5)
    if len(rows) != len(Y_VALUES):
        msg = f"Fig. 1: {len(rows)} beta ticks, not {len(Y_VALUES)}"
        raise ValueError(msg)
    x_axis = Axis(tuple(columns), X_VALUES, tolerance=TICK_TOLERANCE)
    y_axis = Axis(tuple(rows), Y_VALUES, tolerance=TICK_TOLERANCE)
    x_axis.check()
    y_axis.check()
    return x_axis, y_axis, Axis(tuple(top_columns), X_VALUES[1:-1])


def worst_residual(axis: Axis) -> float:
    """Return the largest distance of a tick from the axis's linear scale, pixels."""
    slope, intercept = np.polyfit(axis.values, axis.positions, 1)
    predicted = slope * np.asarray(axis.values) + intercept
    return float(np.max(np.abs(predicted - np.asarray(axis.positions))))


def drawing_residual(x_axis: Axis, top: Axis) -> float:
    """Return the largest distance of a top-line tick from the bottom line's scale.

    In pixels: the energy of each tick above the top line, placed by the bottom line's
    calibration, against the value it marks.
    """
    read = np.asarray(x_axis(np.asarray(top.positions)))
    return float(np.max(np.abs(read - np.asarray(top.values))) / x_axis.resolution())


def digitising(axis: Axis, drawing: float = 0.0) -> float:
    """Return the digitising uncertainty on an axis, in its unit.

    The centre of a marker (``CENTRE_PIXELS``) and the drawing's departure from a
    linear scale (the worst tick's residual, or ``drawing`` pixels if larger), in
    quadrature.
    """
    departure = max(worst_residual(axis), drawing)
    return float(np.hypot(CENTRE_PIXELS, departure) * axis.resolution())


def hole(dark: np.ndarray, seed: Seed) -> tuple[float, float, int, int]:
    """Return a circle's centre (column, row) and its hole's extent along the column."""
    if dark[seed.row, seed.column]:
        msg = f"Fig. 1: the seed ({seed.column}, {seed.row}) is on ink"
        raise ValueError(msg)
    seen = {(seed.row, seed.column)}
    queue = deque(seen)
    while queue:
        r, c = queue.popleft()
        for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nr, nc = r + dr, c + dc
            if (
                (nr, nc) not in seen
                and abs(nr - seed.row) <= HOLE
                and abs(nc - seed.column) <= HOLE
                and not dark[nr, nc]
            ):
                seen.add((nr, nc))
                queue.append((nr, nc))
    pixels = np.array(sorted(seen))
    height, width = np.ptp(pixels, axis=0) + 1
    if (
        not (HOLE_AREA[0] <= len(pixels) <= HOLE_AREA[1])
        or max(height, width) > HOLE_SIZE
    ):
        msg = (
            f"Fig. 1: the hole at ({seed.column}, {seed.row}) is {len(pixels)} pixels, "
            f"{width} x {height}"
        )
        raise ValueError(msg)
    row, column = pixels.mean(axis=0)
    in_row = pixels[pixels[:, 0] == round(row)][:, 1]
    in_column = pixels[pixels[:, 1] == round(column)][:, 0]
    across = (in_row.min() + in_row.max()) / 2
    down = (in_column.min() + in_column.max()) / 2
    if abs(across - column) > CENTRE_AGREEMENT or abs(down - row) > CENTRE_AGREEMENT:
        msg = (
            f"Fig. 1: the hole at ({seed.column}, {seed.row}) is not round: centroid "
            f"({column:.1f}, {row:.1f}), midpoints ({across:.1f}, {down:.1f})"
        )
        raise ValueError(msg)
    return float(column), float(row), int(in_column.min()), int(in_column.max())


def _run_width(dark: np.ndarray, row: int, column: int) -> int:
    """Return the width of the run of ink in a row that meets the bar's column."""
    window = dark[row, column - BAR_HALF_WIDTH : column + BAR_HALF_WIDTH + 1]
    hits = np.flatnonzero(window)
    if hits.size == 0:
        return 0
    start = column - BAR_HALF_WIDTH + int(hits[0])
    left = start
    while dark[row, left - 1]:
        left -= 1
    right = start
    while dark[row, right + 1]:
        right += 1
    return right - left + 1


def bar_end(dark: np.ndarray, column: int, edge: int, direction: int) -> float:
    """Return the mean row of the outermost cap from a hole's edge (up is -1)."""
    r = edge + direction + direction * RING  # past the ring
    caps: list[int] = []
    while width := _run_width(dark, r, column):
        if CAP_WIDTH[0] <= width <= CAP_WIDTH[1]:
            caps.append(r)
        r += direction
    if not caps:
        msg = f"Fig. 1: no cap from ({column}, {edge}) in direction {direction}"
        raise ValueError(msg)
    outermost = [caps[-1]]
    for row in reversed(caps[:-1]):
        if abs(row - outermost[-1]) > 1:
            break
        outermost.append(row)
    return float(np.mean(outermost))


def filled(dark: np.ndarray, seed: tuple[int, int]) -> tuple[float, float]:
    """Return the centre (column, row) of a filled marker near a seed."""
    yy, xx = np.mgrid[
        -FILLED_ERODE : FILLED_ERODE + 1, -FILLED_ERODE : FILLED_ERODE + 1
    ]
    disc = np.hypot(xx, yy) <= FILLED_ERODE
    column, row = seed
    reach = FILLED_SEARCH + 3 * FILLED_ERODE
    window = dark[row - reach : row + reach + 1, column - reach : column + reach + 1]
    eroded = ndimage.binary_erosion(window, structure=disc)
    labels, count = ndimage.label(eroded)
    best: tuple[int, float, float] = (0, 0.0, 0.0)
    for label in range(1, count + 1):
        rows, columns = np.nonzero(labels == label)
        r, c = rows.mean() - reach, columns.mean() - reach
        if math.hypot(r, c) <= FILLED_SEARCH and len(rows) > best[0]:
            best = (len(rows), float(c), float(r))
    if best[0] < FILLED_PIXELS:
        msg = f"Fig. 1: no filled marker near {seed} ({best[0]} pixels eroded)"
        raise ValueError(msg)
    return column + best[1], row + best[2]


@dataclass(frozen=True)
class Marker:
    """One open circle as read: its centre, values and bar."""

    column: float
    row: float
    energy: float
    beta: float
    top: float | None
    bottom: float | None
    half_bar: float


@dataclass(frozen=True)
class Reading:
    """The figure as read: the open circles, the filled markers and the axes."""

    markers: list[Marker]
    dehmer: list[tuple[float, float]]
    triangle: tuple[float, float]
    x_axis: Axis
    y_axis: Axis
    top_ticks: Axis


def read() -> Reading:
    """Read the open circles, the filled markers and the axes."""
    grey = image(archive_original(DIRECTORY), PAGE)
    if grey.shape != SHAPE:
        msg = f"Fig. 1: page {PAGE} is {grey.shape}, not {SHAPE}"
        raise ValueError(msg)
    dark = ink(grey)
    x_axis, y_axis, top_ticks = axes(dark)
    markers = []
    for seed in CIRCLES:
        column, row, upper, lower = hole(dark, seed)
        bar = round(column)
        top = None if seed.top else bar_end(dark, bar, upper, -1)
        bottom = None if seed.bottom else bar_end(dark, bar, lower, +1)
        beta = float(y_axis(row))
        halves = [
            abs(float(y_axis(end)) - beta) for end in (top, bottom) if end is not None
        ]
        markers.append(
            Marker(
                column=column,
                row=row,
                energy=float(x_axis(column)),
                beta=beta,
                top=top,
                bottom=bottom,
                half_bar=float(np.mean(halves)),
            )
        )
    return Reading(
        markers=markers,
        dehmer=[filled(dark, seed) for seed in DEHMER],
        triangle=filled(dark, TRIANGLE),
        x_axis=x_axis,
        y_axis=y_axis,
        top_ticks=top_ticks,
    )


def plotting(reading: Reading) -> tuple[float, float, list[tuple[float, float]]]:
    """Return the figure's plotting uncertainty (eV, beta) from the printed points.

    Each filled circle as read against the kinetic energy and beta that Dehmer et
    al.'s Table I prints, and the triangle's energy against the 87.3 eV the text
    prints; the differences are returned too, the triangle's last (its beta 0, not
    compared).
    """
    x_axis, y_axis = reading.x_axis, reading.y_axis
    differences = [
        (float(x_axis(column)) - energy, float(y_axis(row)) - beta)
        for (column, row), (energy, beta) in zip(
            reading.dehmer, neon_points(), strict=True
        )
    ]
    differences.append((float(x_axis(reading.triangle[0])) - TRIANGLE_ENERGY, 0.0))
    worst_x = max(abs(d[0]) for d in differences)
    worst_y = max(abs(d[1]) for d in differences)
    if worst_x > PLOTTED[0] or worst_y > PLOTTED[1]:
        msg = f"Fig. 1: a filled marker is {worst_x:.2f} eV, {worst_y:.3f} off"
        raise ValueError(msg)
    return worst_x, worst_y, differences


def uncertainties(reading: Reading) -> tuple[float, float]:
    """Return the uncertainty of the abscissa (eV) and of beta, beyond the error bar."""
    plotted_x, plotted_y, _ = plotting(reading)
    wavenumber = float(dataset("nist_asd_2026/level_Ne+_2P12").scaled_values()[0])
    splitting = 100 * wavenumber * 2 * math.pi * HBAR * C / E_CHARGE  # cm-1 to eV
    drawing = drawing_residual(reading.x_axis, reading.top_ticks)
    abscissa = math.hypot(splitting / 2, digitising(reading.x_axis, drawing), plotted_x)
    return abscissa, math.hypot(digitising(reading.y_axis), plotted_y)


def extract() -> dict[str, list[Point]]:
    """Read Fig. 1 and return the open circles against photon energy."""
    reading = read()
    markers = reading.markers
    threshold = float(dataset("nist_asd_2026/ie_Ne_I").scaled_values()[0])
    energies = np.array([m.energy for m in markers])
    betas = np.array([m.beta for m in markers])
    slope = np.gradient(betas, energies)
    spread, beta_reading = uncertainties(reading)
    points = []
    for index, marker in enumerate(markers):
        sigma = math.hypot(marker.half_bar, float(slope[index]) * spread, beta_reading)
        ends = ", ".join(
            f"{name} row {end:.1f}" if end is not None else f"{name} not read"
            for name, end in (("top", marker.top), ("bottom", marker.bottom))
        )
        points.append(
            Point(
                row=f"p{index + 1:02d}",
                x=f"{marker.energy + threshold:.3f}",
                value=f"{marker.beta:.3f}",
                sigma=f"{sigma:.3f}",
                printed=(
                    f"Fig. 1: circle at ({marker.column:.1f}, {marker.row:.1f}) px, "
                    f"photoelectron energy {marker.energy:.2f} eV; bar {ends}"
                ),
            )
        )
    return {"Ne/codling_1976__fig1_2p.csv": points}


def main() -> None:
    """Read the figure and write the data file."""
    write(extract())


if __name__ == "__main__":
    main()
