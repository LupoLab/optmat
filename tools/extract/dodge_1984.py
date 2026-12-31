# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Dodge (1984): MgF2, both indices and the birefringence at 19 degrees C.

Table II gives n_O, n_E and beta = n_E - n_O at 36 regular wavelengths, 0.20-7.00 um,
computed from the Table I Sellmeier formulas (text, p. 1981): the measured indices
themselves are not printed. One file per column (rows are the wavelengths in um as
printed). The birefringence is the difference of the two printed columns to the last
digit, checked here. The cells agree with the image.

Table I holds the constants of the two formulas; this script checks the record's strings
against it. The library holds it as markup only; it was compared with its image
(TC-1277).
"""

from decimal import Decimal

from _library import Point, archive_html_table, archive_table, number, write

DIRECTORY = "Dodge_1984_RefractivePropertiesMagnesium"
PREFIX = "MgF2/dodge_1984__"
COLUMNS = ((1, "n_o_19C"), (2, "n_e_19C"), (3, "birefringence_19C"))

# Table I as printed, by row: (O ray, E ray).
TABLE_1_PRINTED = (
    ("0.48755108", "0.41344023"),
    ("0.39875031", "0.50497499"),
    ("2.3120353", "2.4904862"),
    ("0.04338408", "0.03684262"),
    ("0.09461442", "0.09076162"),
    ("23.793604", "23.771995"),
)


def _check_table_1() -> None:
    """Check the record's transcription of Table I against the library's."""
    rows = archive_html_table(DIRECTORY, "tbl_I", label="Table I", image_checked=True)
    header = next(i for i, row in enumerate(rows) if row[1:] == ["O ray", "E ray"])
    found = tuple(tuple(row[1:]) for row in rows[header + 1 :])
    if found != TABLE_1_PRINTED:
        msg = f"Table I reads {found}, not {TABLE_1_PRINTED}"
        raise ValueError(msg)


def extract() -> dict[str, list[Point]]:
    """Return Table II's ordinary and extraordinary indices and its birefringence."""
    _check_table_1()
    rows = archive_table(DIRECTORY, "tbl_II", label="Table II")
    if rows[0][1:3] != ["n_{O}", "n_{E}"] or len(rows) != 37:
        msg = f"unexpected Table II layout {rows[0]!r}, {len(rows)} rows"
        raise ValueError(msg)
    files: dict[str, list[Point]] = {}
    for cells in rows[1:]:
        wavelength, n_o, n_e, beta = (number(cell) for cell in cells)
        if Decimal(n_e) - Decimal(n_o) != Decimal(beta):
            msg = f"Table II at {wavelength} um: beta is not n_E - n_O"
            raise ValueError(msg)
        printed = " | ".join(cells)
        for column, name in COLUMNS:
            point = Point(wavelength, wavelength, number(cells[column]), "", printed)
            files.setdefault(f"{PREFIX}{name}.csv", []).append(point)
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
