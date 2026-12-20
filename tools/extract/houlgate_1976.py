# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Houlgate et al. (1976), Fig. 1: argon's 3p asymmetry parameter, digitised.

The paper prints no table: beta of argon's 3p photoelectrons, from threshold to 70 eV
above it, is given in Fig. 1 alone (p. 206, PDF page 2, library figure ``fig_1``), with
error bars (data rule 8, TC-699). The maintainer allowed it to be digitised and used in
argon's recommended photorecombination table, on condition that it is cross-checked
against the tabulated points there are and looks reasonable (TC-1175).

The PDF is a scan: each page is 24 one-bit image strips, 2144 pixels wide, 300 pixels
per inch, which :func:`_figure.strips` stacks into one page at its native pixels. No
vector drawing exists. Taken: the open circles with their error bars ('Present
expt.'). Read but not curated: the filled circles, the four points of Dehmer et al.
1975 that the figure plots (curated from their Table I as ``dehmer_1975/ar_3p``), whose
positions check the calibration against printed numbers. Not taken: the curves (HF-L,
HF-V, RPAE).

How the image is read (a pixel is ink when darker than ``INK``):

* the frame: the rows and columns where a long run of ink crosses the figure.
* the axes: the photoelectron energy from its ticks, 0 to 80 eV in steps of 10: the 0
  and 80 eV ticks continue the frame's left and right lines; all nine are the runs of
  ink in the rows ``X_TICK_ROWS`` below the bottom line (above the labels). beta from
  the ticks left of the frame, -1 to 2 in steps of 1: the runs of ink in column
  ``Y_TICK_COLUMN``. Each tick is the centre of its run; the ticks of
  each axis must lie on one linear scale within ``TICK_TOLERANCE``.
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
  passed over. A bar whose cap lies on a curve or on the frame is not read at that end
  (``CIRCLES``, with the reason), and the other half-bar stands for both.
* the filled circles: each seeded by inspection (``DEHMER``); the centre is the pixel
  within ``FILLED_SEARCH`` of the seed whose disc of radius ``FILLED_RADIUS`` holds the
  most ink.

The figure's own plotting is checked against printed numbers: the filled circles are
Dehmer et al.'s four points, whose kinetic energies and beta Table I of their paper
prints (:func:`dehmer_1975.argon_points`). The largest difference between a filled
circle as read and its printed point, in each coordinate (a kinetic energy inside a
braced pair counts as no difference), is taken as the figure's plotting uncertainty;
an extraction whose difference exceeds ``PLOTTED`` is refused.

The photon energy is the photoelectron energy read plus argon's first ionisation
energy (``nist_asd_2026/ie_Ar_I``, the 2P3/2 threshold to which OEP 12 refers an LS
table): the paper does not say from which threshold of the unresolved doublet it
counts the electron's energy. The abscissa's uncertainty is half the splitting of the
two thresholds (``nist_asd_2026/level_Ar+_2P12``), the digitising (the centre to
``CENTRE_PIXELS`` and the scan's worst departure from a linear scale) and the plotting
uncertainty, in quadrature; it is carried into beta through the local slope of the
digitised points (the central difference of the neighbours, one-sided at the ends).

``sigma`` is the half-length of the bar in beta (the mean of the two halves where both
are read), the abscissa's share, the digitising of beta and its plotting uncertainty,
in quadrature. Each ``printed`` cell gives the hole's centre (column, row), the
photoelectron energy read, and the rows of the bar's ends.
"""

import math
from collections import deque
from dataclasses import dataclass

import numpy as np
from _figure import Axis, strips
from _library import Point, archive_original, write
from dehmer_1975 import argon_points

from optmat._catalogue import dataset
from optmat.constants import E_CHARGE, HBAR, C

DIRECTORY = "Houlgate_1976_AngularDistribution3p"
PAGE = 2
SHAPE = (2928, 2144)
INK = 128
FRAME_RUN = 900  # pixels: a frame line's ink along its row or column
FIGURE_ROWS = (1500, 2500)  # the figure's rows on the page (the caption is below)
X_VALUES = tuple(float(v) for v in range(0, 90, 10))
Y_VALUES = (2.0, 1.0, 0.0, -1.0)
X_TICK_ROWS = (4, 16)  # rows below the bottom frame line searched for the x ticks
Y_TICK_COLUMN = 7  # columns left of the left frame line where the y ticks are read
TICK_TOLERANCE = 2.5  # pixels: the scan is not exactly linear (worst tick 2.2 px off)
HOLE = 12  # pixels: the search for the hole about the seed
HOLE_AREA = (50, 140)  # pixels: the hole of an open circle (about 11 across)
HOLE_SIZE = 16  # pixels: a hole is 9 to 15 across
CENTRE_AGREEMENT = 1.5  # pixels: a one-bit scan of a ring 11 pixels across
RING = 3  # pixels: the ring's thickness, passed over before the bar is followed
CAP_WIDTH = (12, 22)  # pixels: a cap's run (14-18), shorter than a crossing curve
BAR_HALF_WIDTH = 4  # pixels: the bar's run is sought this far about its column
FILLED_RADIUS = 8  # pixels
FILLED_SEARCH = 4  # pixels
CENTRE_PIXELS = 1.0  # pixels: the digitising of a marker's centre
PLOTTED = (
    0.5,
    0.05,
)  # eV, beta: the most a filled circle may lie from its printed point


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


CIRCLES: tuple[Seed, ...] = (
    Seed(330, 2100),
    Seed(352, 2054),
    Seed(394, 1930),
    Seed(449, 1795),
    Seed(509, 1741),
    Seed(583, 1741),
    Seed(619, 1725),
    Seed(678, 1677),
    Seed(732, 1626),
    Seed(792, 1621),
    Seed(800, 1606),
    Seed(826, 1727),
    Seed(852, 1784),
    Seed(881, 2011),
    Seed(901, 2008),
    Seed(915, 2054),
    Seed(958, 2145),
    Seed(1002, 2144),
    Seed(1065, 2118),
    Seed(1154, 2034),
    Seed(1247, 1947),
    Seed(1346, 1936),
    Seed(1438, 1886),
    Seed(1532, 1836),
    Seed(1626, 1822),
)
DEHMER: tuple[tuple[int, int], ...] = (
    (330, 2117),
    (412, 1887),
    (522, 1761),
    (780, 1637),
)
"""The filled circles, by inspection: Dehmer et al.'s points, in their order."""


def ink(grey: np.ndarray) -> np.ndarray:
    """Return where the page has ink."""
    return grey < INK


def frame(dark: np.ndarray) -> tuple[float, float, float, float]:
    """Return the frame's left, right, top and bottom lines (pixel centres)."""
    first, last = FIGURE_ROWS
    region = dark[first:last]
    rows = first + np.flatnonzero(region.sum(axis=1) > FRAME_RUN)
    columns = np.flatnonzero(region.sum(axis=0) > FRAME_RUN * 0.75)

    def groups(index: np.ndarray) -> list[float]:
        split = np.split(index, np.flatnonzero(np.diff(index) > 1) + 1)
        return [float(g.mean()) for g in split]

    horizontal, vertical = groups(rows), groups(columns)
    if len(horizontal) != 2 or len(vertical) != 2:
        msg = f"Fig. 1: frame lines at rows {horizontal}, columns {vertical}"
        raise ValueError(msg)
    return vertical[0], vertical[1], horizontal[0], horizontal[1]


def _runs(line: np.ndarray, start: int) -> list[float]:
    """Return the centres of the runs of ink along a line of booleans."""
    index = np.flatnonzero(line)
    if index.size == 0:
        return []
    groups = np.split(index, np.flatnonzero(np.diff(index) > 1) + 1)
    return [start + float(g.mean()) for g in groups]


def axes(dark: np.ndarray) -> tuple[Axis, Axis]:
    """Return the photoelectron-energy (eV) and beta axes, from their ticks."""
    left, right, top, bottom = frame(dark)
    near, far = X_TICK_ROWS
    band = dark[round(bottom) + near : round(bottom) + far + 1]
    span = slice(round(left) - 4, round(right) + 5)
    columns = _runs(band[:, span].any(axis=0), span.start)
    if len(columns) != len(X_VALUES):
        msg = f"Fig. 1: {len(columns)} energy ticks, not {len(X_VALUES)}"
        raise ValueError(msg)
    column = round(left) - Y_TICK_COLUMN
    rows = _runs(dark[round(top) - 5 : round(bottom) + 6, column], round(top) - 5)
    if len(rows) != len(Y_VALUES):
        msg = f"Fig. 1: {len(rows)} beta ticks, not {len(Y_VALUES)}"
        raise ValueError(msg)
    x_axis = Axis(tuple(columns), X_VALUES, tolerance=TICK_TOLERANCE)
    y_axis = Axis(tuple(rows), Y_VALUES, tolerance=TICK_TOLERANCE)
    x_axis.check()
    y_axis.check()
    return x_axis, y_axis


def worst_residual(axis: Axis) -> float:
    """Return the largest distance of a tick from the axis's linear scale, pixels."""
    slope, intercept = np.polyfit(axis.values, axis.positions, 1)
    predicted = slope * np.asarray(axis.values) + intercept
    return float(np.max(np.abs(predicted - np.asarray(axis.positions))))


def digitising(axis: Axis) -> float:
    """Return the digitising uncertainty on an axis, in its unit.

    The centre of a marker (``CENTRE_PIXELS``) and the scan's departure from a linear
    scale (the worst tick's residual), in quadrature.
    """
    return float(np.hypot(CENTRE_PIXELS, worst_residual(axis)) * axis.resolution())


def hole(dark: np.ndarray, seed: Seed) -> tuple[float, float, int, int, int, int]:
    """Return a circle's centre (column, row) and its hole's extent through it."""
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
    return (
        float(column),
        float(row),
        int(in_column.min()),
        int(in_column.max()),
        int(in_row.min()),
        int(in_row.max()),
    )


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
    while _run_width(dark, r, column):
        width = _run_width(dark, r, column)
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
    """Return the centre (column, row) of a filled circle near a seed."""
    yy, xx = np.mgrid[
        -FILLED_RADIUS : FILLED_RADIUS + 1, -FILLED_RADIUS : FILLED_RADIUS + 1
    ]
    disc = np.hypot(xx, yy) <= FILLED_RADIUS
    best, where = -1, seed
    column0, row0 = seed
    for dr in range(-FILLED_SEARCH, FILLED_SEARCH + 1):
        for dc in range(-FILLED_SEARCH, FILLED_SEARCH + 1):
            r, c = row0 + dr, column0 + dc
            window = dark[
                r - FILLED_RADIUS : r + FILLED_RADIUS + 1,
                c - FILLED_RADIUS : c + FILLED_RADIUS + 1,
            ]
            score = int(window[disc].sum())
            if score > best:
                best, where = score, (c, r)
    return float(where[0]), float(where[1])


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


def read() -> tuple[list[Marker], list[tuple[float, float]], Axis, Axis]:
    """Read the open circles, the filled ones and the axes."""
    grey = strips(archive_original(DIRECTORY), PAGE)
    if grey.shape != SHAPE:
        msg = f"Fig. 1: page {PAGE} is {grey.shape}, not {SHAPE}"
        raise ValueError(msg)
    dark = ink(grey)
    x_axis, y_axis = axes(dark)
    markers = []
    for seed in CIRCLES:
        column, row, upper, lower, _, _ = hole(dark, seed)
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
    centres = [filled(dark, seed) for seed in DEHMER]
    return markers, centres, x_axis, y_axis


def plotting(
    markers: list[tuple[float, float]], x_axis: Axis, y_axis: Axis
) -> tuple[float, float, list[tuple[float, float]]]:
    """Return the figure's plotting uncertainty (eV, beta) from Dehmer et al.'s points.

    Each filled circle as read against the kinetic energy (or braced pair) and beta
    that Dehmer et al.'s Table I prints; the differences are returned too.
    """
    differences = []
    for (column, row), (low, high, beta) in zip(markers, argon_points(), strict=True):
        energy = float(x_axis(column))
        offset = (
            0.0 if low <= energy <= high else min(energy - low, energy - high, key=abs)
        )
        differences.append((offset, float(y_axis(row)) - beta))
    worst_x = max(abs(d[0]) for d in differences)
    worst_y = max(abs(d[1]) for d in differences)
    if worst_x > PLOTTED[0] or worst_y > PLOTTED[1]:
        msg = f"Fig. 1: a filled circle is {worst_x:.2f} eV, {worst_y:.3f} off"
        raise ValueError(msg)
    return worst_x, worst_y, differences


def uncertainties(
    x_axis: Axis, y_axis: Axis, centres: list[tuple[float, float]]
) -> tuple[float, float]:
    """Return the uncertainty of the abscissa (eV) and of beta, beyond the error bar."""
    plotted_x, plotted_y, _ = plotting(centres, x_axis, y_axis)
    wavenumber = float(dataset("nist_asd_2026/level_Ar+_2P12").scaled_values()[0])
    splitting = 100 * wavenumber * 2 * math.pi * HBAR * C / E_CHARGE  # cm-1 to eV
    abscissa = math.hypot(splitting / 2, digitising(x_axis), plotted_x)
    return abscissa, math.hypot(digitising(y_axis), plotted_y)


def extract() -> dict[str, list[Point]]:
    """Read Fig. 1 and return the open circles against photon energy."""
    markers, centres, x_axis, y_axis = read()
    threshold = float(dataset("nist_asd_2026/ie_Ar_I").scaled_values()[0])
    energies = np.array([m.energy for m in markers])
    betas = np.array([m.beta for m in markers])
    slope = np.gradient(betas, energies)
    spread, reading = uncertainties(x_axis, y_axis, centres)
    points = []
    for index, marker in enumerate(markers):
        sigma = math.hypot(marker.half_bar, float(slope[index]) * spread, reading)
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
    return {"Ar/houlgate_1976__fig1_3p.csv": points}


def main() -> None:
    """Read the figure and write the data file."""
    write(extract())


if __name__ == "__main__":
    main()
