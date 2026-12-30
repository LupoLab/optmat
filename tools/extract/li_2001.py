# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Li et al. (2001), Table 1: the n2 of five z-cut crystals at 780 nm.

Table 1 (p. 238; group library ``tbl_1``) prints, for five z-cut crystals, the
thickness, the dispersion distance, the band gap, the measured nonlinear index for the
laser polarized along [1 0 0] and along [0 1 0], each ``0.40 \pm 0.05`` in units of
10^-15 cm^2/W, and a two-band-model value. The two measured values of every row are
taken, one dataset per material and polarization.

The group library holds the table only as its HTML reading (no cells, structure
unchecked), read with :func:`_library.archive_html_table`. Every cell of the table was
compared with its image: the reading agrees with the image.
"""

import re

from _library import Point, archive_html_table, number, write

DIRECTORY = "Li_2001_FemtosecondZscanMeasurements"
WAVELENGTH_NM = "780"
DIRECTIONS = {"[1 0 0]": "100", "[0 1 0]": "010"}
# The material of each row label, in the table's order.
MATERIALS = {
    "LN:Mg": "LiNbO3-MgO",
    "KTA": "KTA",
    "KTP": "KTP",
    "BBO": "BBO",
    "LBO": "LBO",
}
_WITH_ERROR = re.compile(r"^\\\( (\d+(?:\.\d+)?) \\pm (\d+(?:\.\d+)?) \\\)$")


def extract() -> dict[str, list[Point]]:
    """Return the measured n2 of each crystal for each of the two polarizations."""
    rows = archive_html_table(DIRECTORY, "tbl_1", label="Table 1", image_checked=True)
    if "(Exp.)" not in rows[0][4] or "10^{-15}" not in rows[0][4]:
        msg = f"Table 1: unexpected header of the measured columns, {rows[0][4]!r}"
        raise ValueError(msg)
    if rows[1] != list(DIRECTIONS):
        msg = f"Table 1: unexpected polarization header {rows[1]}"
        raise ValueError(msg)
    if [cells[0] for cells in rows[2:]] != list(MATERIALS):
        msg = f"Table 1: unexpected rows {[cells[0] for cells in rows[2:]]}"
        raise ValueError(msg)
    files = {}
    for row in rows[2:]:
        material = MATERIALS[row[0]]
        # The measured columns follow the crystal, L, L_D and E_g columns.
        for direction, cell in zip(DIRECTIONS.values(), row[4:6], strict=True):
            match = _WITH_ERROR.match(cell)
            if match is None:
                msg = f"Table 1: not a value with its uncertainty, {cell!r}"
                raise ValueError(msg)
            value, sigma = number(match.group(1)), number(match.group(2))
            name = f"{material}/li_2001__n2_{material}_{direction}.csv"
            files[name] = [Point(row[0], WAVELENGTH_NM, value, sigma, " | ".join(row))]
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
