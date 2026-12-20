# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Bizau and Wuilleumier (1995): partial photoionisation cross sections.

- Table 5 (group library ``tbl_5`` and its continuation ``tbl_5_cont``): helium, the
  photon energy (eV) and the cross section leaving He+ in n = 1, sigma_{n=1} (Mb),
  24.6 to 300 eV.
- Table 6 (``tbl_6``, ``tbl_6_cont``, ``tbl_6_cont_b``): neon, the photon energy and the
  2p cross section sigma_{2p} (Mb), 21.56 to 280 eV.

Each value is printed with its uncertainty in units of its last digit,
``7.42 (7)``: the ``sigma`` column is that uncertainty in Mb (``0.07``), and
``printed`` keeps the cell. The library marks no cell of these tables unresolved and
agrees on their structure; the cells were compared with the tables' images (TC-1169).
"""

import re

from _library import Point, archive_table, number, write

DIRECTORY = "Bizau_1995_RedeterminationAbsolutePartial"
HELIUM = (("tbl_5", "Table 5"), ("tbl_5_cont", "Table 5"))
NEON = (("tbl_6", "Table 6"), ("tbl_6_cont", "Table 6"), ("tbl_6_cont_b", "Table 6"))
HELIUM_N1 = 4
"""The column of sigma_{n=1} in Table 5."""
NEON_2P = 5
"""The column of sigma_{2p} in Table 6."""
_WITH_ERROR = re.compile(r"^(\d+(?:\.(\d+))?)\s*\((\d+)\)$")


def _value_and_sigma(cell: str) -> tuple[str, str]:
    """Return the value of a ``7.42 (7)`` cell and its uncertainty, both as printed."""
    match = _WITH_ERROR.match(cell.strip())
    if match is None:
        msg = f"not a value with its uncertainty: {cell!r}"
        raise ValueError(msg)
    value, decimals, error = match.group(1), match.group(2) or "", match.group(3)
    places = len(decimals)
    sigma = f"{int(error) * 10.0**-places:.{places}f}"
    return number(value), sigma


def _column(tables: tuple[tuple[str, str], ...], column: int) -> list[Point]:
    """Return one column of a table and its continuations, against photon energy."""
    points = []
    for table_id, label in tables:
        for cells in archive_table(DIRECTORY, table_id, label=label)[1:]:
            energy = number(cells[0])
            value, sigma = _value_and_sigma(cells[column])
            points.append(
                Point(energy, energy, value, sigma, f"{cells[0]} | {cells[column]}")
            )
    return points


def extract() -> dict[str, list[Point]]:
    """Return helium's n = 1 and neon's 2p partial cross sections."""
    return {
        "He/bizau_1995__he_n1.csv": _column(HELIUM, HELIUM_N1),
        "Ne/bizau_1995__ne_2p.csv": _column(NEON, NEON_2P),
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
