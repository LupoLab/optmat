# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Li et al. (1997), Tables 1 and 2: the n2 of SHG crystals at 532 nm.

Table 1 (p. 76; group library ``tbl_1``) prints, for five z-cut crystals, the band gap,
the thickness, the measured nonlinear index for the laser polarized along [100] and
along [010], each ``4.8 ± 0.9`` in units of 10^-16 cm^2/W, a two-band-model value, and
the two-photon absorption and damage columns. Table 2 (p. 77; ``tbl_2``) prints the
thickness, the measured nonlinear index, ``5.0 \pm 1.0`` in the same unit, and the
absorption and damage columns for three crystals cut at the phase-matching angle for
second-harmonic generation of 1064 nm. Every measured nonlinear index is taken, one
dataset per material and geometry.

The group library holds Table 1 only as its HTML reading (no cells, structure
unchecked), read with :func:`_library.archive_html_table`; Table 2 has the library's
cells, with no cell marked. Every cell of both tables was compared with its image: the
readings agree with the images.
"""

import re

from _library import Point, archive_html_table, archive_table, number, write

DIRECTORY = "Li_1997_BoundElectronicKerr"
WAVELENGTH_NM = "532"
DIRECTIONS = {"[100]": "100", "[010]": "010"}
# The material of each row label of Table 1, in the table's order.
Z_CUT = {
    "LBO": "LBO",
    "BBO": "BBO",
    "KTA": "KTA",
    "KTP": "KTP",
    "LiNbO_3": "LiNbO3",
}
PHASE_MATCHING_CUT = ("LBO", "BBO", "KTP")
_WITH_ERROR = re.compile(r"^(\d+(?:\.\d+)?) (?:±|\\pm) (\d+(?:\.\d+)?)$")


def _point(table: str, row: list[str], cell: str) -> Point:
    """Return the point of one measured cell, ``value ± uncertainty``."""
    match = _WITH_ERROR.match(cell)
    if match is None:
        msg = f"{table}: not a value with its uncertainty, {cell!r}"
        raise ValueError(msg)
    value, sigma = number(match.group(1)), number(match.group(2))
    return Point(row[0], WAVELENGTH_NM, value, sigma, " | ".join(row))


def _z_cut() -> dict[str, list[Point]]:
    """Return the n2 of each z-cut crystal for each of the two polarizations."""
    rows = archive_html_table(DIRECTORY, "tbl_1", label="Table 1", image_checked=True)
    if "(exp.)" not in rows[0][3] or "10^{-16}" not in rows[0][3]:
        msg = f"Table 1: unexpected header of the measured columns, {rows[0][3]!r}"
        raise ValueError(msg)
    if rows[1][:2] != list(DIRECTIONS):
        msg = f"Table 1: unexpected polarization header {rows[1]}"
        raise ValueError(msg)
    if [cells[0] for cells in rows[2:]] != list(Z_CUT):
        msg = f"Table 1: unexpected rows {[cells[0] for cells in rows[2:]]}"
        raise ValueError(msg)
    files = {}
    for row in rows[2:]:
        material = Z_CUT[row[0]]
        # The measured columns follow the crystal, E_g and L columns.
        for direction, cell in zip(DIRECTIONS.values(), row[3:5], strict=True):
            name = f"{material}/li_1997__n2_{material}_{direction}.csv"
            files[name] = [_point("Table 1", row, cell)]
    return files


def _phase_matching_cut() -> dict[str, list[Point]]:
    """Return the n2 of each crystal cut at its phase-matching angle."""
    rows = archive_table(DIRECTORY, "tbl_2", label="Table 2")
    if "(exp.)" not in rows[0][2] or "10^{-16}" not in rows[0][2]:
        msg = f"Table 2: unexpected header of the measured column, {rows[0][2]!r}"
        raise ValueError(msg)
    if [cells[0] for cells in rows[1:]] != list(PHASE_MATCHING_CUT):
        msg = f"Table 2: unexpected rows {[cells[0] for cells in rows[1:]]}"
        raise ValueError(msg)
    files = {}
    for row in rows[1:]:
        name = f"{row[0]}/li_1997__n2_{row[0]}_pm.csv"
        files[name] = [_point("Table 2", row, row[2])]
    return files


def extract() -> dict[str, list[Point]]:
    """Return every measured n2 of Tables 1 and 2."""
    return _z_cut() | _phase_matching_cut()


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
