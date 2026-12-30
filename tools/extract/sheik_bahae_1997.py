# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Sheik-Bahae & Ebrahimzadeh (1997), Table 2: n2 of five crystals at 850 nm.

Table 2 (p. 296; group library ``tbl_2``) prints, for KTP, KNbO3, BBO, LBO and ZnS, the
nonlinear index measured in this work at 850 nm with its uncertainty,
``3.65(\pm 0.6)``, in units of 10^-16 cm^2/W, beside earlier values, the UV cut-off, the
linear index and a two-band-model value. The measured value of every row is taken, one
dataset per material.

The library marks no cell of the table unresolved and agrees on its structure; the
header and the measured column were compared with the table's image.
"""

import re

from _library import Point, archive_table, number, write

DIRECTORY = "SheikBahae_1997_MeasurementsNonlinearRefraction"
WAVELENGTH_NM = "850"
# The material of each row label, in the table's order.
MATERIALS = {"KTP": "KTP", "KNB": "KNbO3", "BBO": "BBO", "LBO": "LBO", "ZnS": "ZnS"}
_WITH_ERROR = re.compile(r"^(\d+(?:\.\d+)?)\(\\pm (\d+(?:\.\d+)?)\)$")


def extract() -> dict[str, list[Point]]:
    """Return the measured n2 of each crystal with its printed uncertainty."""
    rows = archive_table(DIRECTORY, "tbl_2", label="Table 2")
    header = rows[0][1]
    if "this work" not in header or "10^{-16}" not in header or "850" not in header:
        msg = f"Table 2: unexpected header of the measured column, {header!r}"
        raise ValueError(msg)
    if [cells[0] for cells in rows[1:]] != list(MATERIALS):
        msg = f"Table 2: unexpected rows {[cells[0] for cells in rows[1:]]}"
        raise ValueError(msg)
    files = {}
    for cells in rows[1:]:
        match = _WITH_ERROR.match(cells[1])
        if match is None:
            msg = f"Table 2: not a value with its uncertainty, {cells[1]!r}"
            raise ValueError(msg)
        value, sigma = number(match.group(1)), number(match.group(2))
        material = MATERIALS[cells[0]]
        point = Point(cells[0], WAVELENGTH_NM, value, sigma, " | ".join(cells))
        files[f"{material}/sheik_bahae_1997__n2_{material}.csv"] = [point]
    return files


def main() -> None:
    """Write the data file."""
    write(extract())


if __name__ == "__main__":
    main()
