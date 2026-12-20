# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Möbus et al. (1993): argon's 3s partial cross-section and beta.

- Table I (group library ``tbl_I``): the 3s cross section by photon-induced fluorescence
  spectroscopy (PIFS), 28.40 to 100 eV; printed as two pairs of columns (photon energy,
  cross section), read left pair then right pair.
- Table II (``tbl_II``): the 3s cross section by time-of-flight photoelectron
  spectroscopy (TOF), 36.20 to 77.00 eV.
- Table III (``tbl_III``): the 3s asymmetry parameter (TOF), 36.20 to 77.0 eV.

Each value is printed with its uncertainty in units of its last digit, ``0.89(16)``:
the ``sigma`` column is that uncertainty (``0.16``), and ``printed`` keeps the cell.
The library marks no cell of these tables unresolved and agrees on their structure;
the cells were compared with the tables' images (TC-1176).
"""

import re

from _library import Point, archive_table, number, write

DIRECTORY = "Mobus_1993_MeasurementsAbsoluteAr"
_WITH_ERROR = re.compile(r"^(\d+(?:\.(\d+))?)\s*\((\d+)\)$")


def _value_and_sigma(cell: str) -> tuple[str, str]:
    """Return the value of a ``0.89(16)`` cell and its uncertainty, both as printed."""
    match = _WITH_ERROR.match(cell.strip())
    if match is None:
        msg = f"not a value with its uncertainty: {cell!r}"
        raise ValueError(msg)
    value, decimals, error = match.group(1), match.group(2) or "", match.group(3)
    places = len(decimals)
    sigma = f"{int(error) * 10.0**-places:.{places}f}"
    return number(value), sigma


def _pairs(table_id: str, label: str, pairs: int) -> list[Point]:
    """Return a table of (photon energy, value) column pairs, pair by pair."""
    rows = archive_table(DIRECTORY, table_id, label=label)[1:]
    points = []
    for pair in range(pairs):
        for cells in rows:
            energy, cell = cells[2 * pair], cells[2 * pair + 1]
            if not energy:  # the right pair of Table I is one row shorter
                continue
            value, sigma = _value_and_sigma(cell)
            energy = number(energy)
            points.append(Point(energy, energy, value, sigma, f"{energy} | {cell}"))
    points.sort(key=lambda point: float(point.x))
    return points


def extract() -> dict[str, list[Point]]:
    """Return the 3s cross sections (PIFS, TOF) and asymmetry parameters (TOF)."""
    return {
        "Ar/mobus_1993__pifs_3s.csv": _pairs("tbl_I", "Table I", 2),
        "Ar/mobus_1993__tof_3s.csv": _pairs("tbl_II", "Table II", 1),
        "Ar/mobus_1993__beta_3s.csv": _pairs("tbl_III", "Table III", 1),
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
