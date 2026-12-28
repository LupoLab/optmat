# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Wuilleumier and Krause (1979) Table 1: neon's 2p channel, 30 to 300 eV.

Table 1 (p. 20; group library ``tbl_1``) prints, for unpolarised radiation, the photon
energy hv (eV), the averaged total photoabsorption sigma_tot (Mb), the 2p partial
cross section sigma_2p (Mb), with the partition error in parentheses in units of its
last digit where it changes (footnote a), dsigma/dOmega at 90 degrees (Mb/sr) and
beta. The 66 rows are set in two halves side by side: 30 to 98 eV on the left, 100 to
300 eV on the right, which runs four rows shorter. All four columns are extracted.

The library holds the table only as markup, with no cells and no cell-level marks, so
it is read with :func:`_library.archive_html_table`. Every cell of every row was
compared with the table's image (the page at its native 300 dpi, 2026-12-22): the
markup's rows and columns are the page's, and every cell agrees with the image except
one (:data:`CORRECTIONS`). The scan prints no decimal point (``8 86``): every value has
one digit before it, which :func:`_value` checks, and the decimal point is restored.
``printed`` keeps the library's cells of the row.

The table's own check (TC-1176): the paper calculates dsigma/dOmega at 90 degrees from
sigma_2p and beta in the dipole form for unpolarised light, (sigma/4 pi)(1 + beta/4),
and every row satisfies it within the rounding of its printed digits once the one
misreading is corrected.
"""

import re
from typing import Final

from _library import Point, archive_html_table, write

DIRECTORY: Final = "Wuilleumier_1979_RedeterminationPartialDifferential"
TABLE: Final = "tbl_1"
COLUMNS: Final = ("hv", "sigma_tot", "sigma_2p", "dsigma_dOmega_90", "beta")
HEADER: Final = [
    "hv",
    r"\sigma_{\text{tot}}",
    r"\sigma_{2p}^{a}",
    r"d\sigma/d\Omega90°",
    r"\beta",
]
"""One half's header as the markup gives it (the cells' equations as text)."""
CORRECTIONS: Final = {
    # sigma_2p at 300 eV: the library reads "0 27"; the page prints "0 21". The last
    # glyph has the vertical stem and flat top bar of the table's other 1s (e.g. "1 96"
    # at 130 eV, "0 211", "0 115"), not the slanted stroke of its 7s ("1 27" at 70 eV,
    # "0 70" at 200 eV). The row's dsigma/dOmega, 0.023, and beta, 1.39, give
    # 4 pi 0.023 / (1 + 1.39/4) = 0.214 Mb, and 0.21 continues 0.26 and 0.23 at 280
    # and 290 eV below sigma_tot = 0.36; 0.27 would miss the row's dsigma/dOmega by
    # 5.6 times the largest error its printed digits allow (TC-1176).
    ("300", "sigma_2p"): ("0 27", "0 21"),
}
"""Library misreads, ``(row, column): (library cell, the cell the page prints)``."""
_CELL: Final = re.compile(r"^(\d) (\d{2,3})(?:\((\d)\))?$")
FILES: Final = {
    "sigma_tot": "Ne/wuilleumier_1979__ne_total.csv",
    "sigma_2p": "Ne/wuilleumier_1979__ne_2p.csv",
    "dsigma_dOmega_90": "Ne/wuilleumier_1979__ne_2p_differential_90.csv",
    "beta": "Ne/wuilleumier_1979__ne_2p_beta.csv",
}


def _value(cell: str, *, error: bool) -> tuple[str, str]:
    """Return a cell's number with its decimal point, and its parenthesised error.

    The error, in units of the last digit, is returned in the value's unit (``7 72(4)``
    gives ``("7.72", "0.04")``), or empty where none is printed; only the sigma_2p
    column (``error``) may carry one.
    """
    match = _CELL.match(cell.strip())
    if match is None or (match.group(3) is not None and not error):
        msg = f"not a printed value of Table 1: {cell!r}"
        raise ValueError(msg)
    whole, decimals, last = match.groups()
    places = len(decimals)
    sigma = "" if last is None else f"{int(last) * 10.0**-places:.{places}f}"
    return f"{whole}.{decimals}", sigma


def _rows() -> list[list[str]]:
    """Return the table's rows, five cells each, in order of energy."""
    markup = archive_html_table(DIRECTORY, TABLE, label="Table 1", image_checked=True)
    if markup[0] != HEADER + HEADER:
        msg = f"{DIRECTORY}: Table 1's header is {markup[0]}"
        raise ValueError(msg)
    rows = []
    for half in (0, len(HEADER)):
        for cells in markup[1:]:
            part = cells[half : half + len(HEADER)]
            if len(part) == len(HEADER) and part[0]:
                rows.append(part)
    energies = [int(row[0]) for row in rows]
    if energies != sorted(set(energies)) or len(rows) != 66:
        msg = f"{DIRECTORY}: Table 1's energies are not 66 increasing rows"
        raise ValueError(msg)
    return rows


def extract() -> dict[str, list[Point]]:
    """Return the four columns of Table 1, each against photon energy."""
    points: dict[str, list[Point]] = {name: [] for name in FILES}
    used = set()
    for cells in _rows():
        energy, printed = cells[0], " | ".join(cells)
        for name, cell in zip(COLUMNS[1:], cells[1:], strict=True):
            page = cell
            correction = CORRECTIONS.get((energy, name))
            if correction is not None:
                if cell != correction[0]:
                    msg = f"{energy} eV {name}: the library now reads {cell!r}"
                    raise ValueError(msg)
                page = correction[1]
                used.add((energy, name))
            value, sigma = _value(page, error=name == "sigma_2p")
            points[name].append(Point(energy, energy, value, sigma, printed))
    if used != set(CORRECTIONS):
        msg = f"corrections for absent cells: {sorted(set(CORRECTIONS) - used)}"
        raise ValueError(msg)
    return {FILES[name]: column for name, column in points.items()}


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
