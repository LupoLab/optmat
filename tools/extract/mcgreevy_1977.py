# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract McGreevy and Stewart (1977): the 1skp 1P phase shifts of helium.

Table 1 (group library ``tbl_1``): the wavenumber k (atomic units), the phases eta_0,
tan eta_2, tan eta_4, tan eta and this work's delta = eta_0 + eta, then the phase
shifts of three other calculations as the paper reproduces them (columns 7 to 9). The
table prints a raised decimal point (``0·2``), which is written as ``.`` in the ``x``
and ``value`` columns; ``printed`` keeps the cells as the library reads them. A dash
(``—``) is no value: the other calculations stop at k = 1.4.

The library marks no cell of Table 1 unresolved and agrees on its structure; the cells
were compared with the table's image all the same (TC-1167). The script checks that
each printed row is consistent with itself: delta = eta_0 + arctan(tan eta), and
tan eta = tan^2 eta_2 / (tan eta_2 - tan eta_4) (Eq. (6)), each to the rounding of the
printed digits.
"""

import math

from _library import Point, archive_table, number, write

DIRECTORY = "McGreevy_1977_PhaseshiftsThe1PContinuum"
TABLE_1 = "tbl_1"
PREFIX = "He/mcgreevy_1977__"
COLUMNS = {"delta": 5, "norcross_1971": 6, "jacobs_1971": 7, "oppenheimer_1975": 8}
"""The dataset of each extracted column of Table 1."""
HALF_DIGIT = 0.5e-4
"""Half a unit of the fourth decimal, the printed rounding of the phases."""


def _plain(cell: str) -> str:
    """Return a cell with its raised decimal point written as a full stop."""
    return cell.replace("\N{MIDDLE DOT}", ".")


def _check_row(cells: list[str]) -> None:
    """Check that a printed row reproduces delta and tan eta from its own phases."""
    eta_0, tan_2, tan_4, tan_eta, delta = (float(number(_plain(c))) for c in cells[1:6])
    # Eq. (6), with each input rounded to half a unit of its fourth decimal.
    implied = tan_2**2 / (tan_2 - tan_4)
    slack = 3 * HALF_DIGIT + 2 * HALF_DIGIT * implied / (tan_2 - tan_4)
    if abs(implied - tan_eta) > slack:
        msg = f"k = {cells[0]}: Eq. (6) gives {implied:.5f}, printed {tan_eta}"
        raise ValueError(msg)
    if abs(eta_0 + math.atan(tan_eta) - delta) > 3 * HALF_DIGIT:
        msg = f"k = {cells[0]}: eta_0 + arctan(tan eta) is not delta = {delta}"
        raise ValueError(msg)


def extract() -> dict[str, list[Point]]:
    """Return this work's phase shift and the three reproduced calculations."""
    rows = archive_table(DIRECTORY, TABLE_1, label="Table 1")[1:]
    files: dict[str, list[Point]] = {f"{PREFIX}{name}.csv": [] for name in COLUMNS}
    for cells in rows:
        _check_row(cells)
        k = number(_plain(cells[0]))
        for name, column in COLUMNS.items():
            cell = cells[column].strip()
            if cell == "\N{EM DASH}":
                continue
            files[f"{PREFIX}{name}.csv"].append(
                Point(k, k, number(_plain(cell)), "", f"{cells[0]} | {cell}")
            )
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
