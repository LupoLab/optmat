# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Ganeev et al. (2004), Tables 2 and 3: the n2 of KDP, BBO and LiNbO3.

Table 2 (p. 408; group library ``tbl_2``) prints, for six Z-scans at 1064 nm, the
crystal and its angle theta, the length L, the diffraction length R_d, and the
third-order susceptibility, the n2 in esu and the nonlinear index gamma in 10^-20 m^2/W,
each from two analyses of the same scan (the Gaussian decomposition method and the
paraxial method), then values of other authors. Table 3 (p. 410; ``tbl_3``) prints L and
the same three quantities at 532 nm for three crystals. The gamma of every row is
taken, one dataset per row and analysis; the susceptibility and the n2 in esu are the
same measurement in other units and are not taken.

The group library holds Table 2 only as its HTML reading (no cells, structure
unchecked), read with :func:`_library.archive_html_table`. That reading is of a table
printed sideways: the header cells are broken, digits are separated by spaces
(``3 . 5`` for 3.5) and the angle of each crystal is on a row of its own under the
crystal's name, with garbled symbols. The spaces are removed and the first three
columns of every row are checked against the rows expected. Table 3 has the library's
cells, with no cell marked. Every cell used was compared with the table's image: the
numbers agree with the images.
"""

import re

from _library import Point, archive_html_table, archive_table, number, write

DIRECTORY = "Ganeev_2004_CharacterizationNonlinearOptical"
# Table 2, row by row: the crystal, theta in degrees, L and R_d as printed, and the
# tag of the row in the names of its data files.
ROWS_1064 = (
    ("KDP", "59", "2", "0.6", "KDP_59_rd06"),
    ("KDP", "59", "2", "1.6", "KDP_59_rd16"),
    ("KDP", "78", "1.5", "0.6", "KDP_78"),
    ("KDP", "90", "1.5", "1.6", "KDP_90"),
    ("BBO", "51", "0.8", "1.3", "BBO_51"),
    ("LiNbO3", "90", "0.8", "1.3", "LiNbO3_90"),
)
# The column of gamma under each analysis, after crystal, L, R_d, chi and n2 (esu).
ANALYSES = {"gaussian": 5, "paraxial": 8}
# Table 3: the crystal and theta of each row, and the tag of its data file.
ROWS_532 = (
    ("KDP", "41", "KDP_41"),
    ("KDP", "78", "KDP_78"),
    ("BBO", "51", "BBO_51"),
)
_ANGLE_532 = re.compile(r"^(\w+) \(\\\( \\theta = (\d+)\^\{\\circ\} \\\)\)$")


def _joined(cell: str) -> str:
    """Return a cell of Table 2 with the spaces inside its number removed."""
    return cell.replace(" ", "")


def _at_1064() -> dict[str, list[Point]]:
    """Return gamma of each row of Table 2 under each of the two analyses."""
    rows = archive_html_table(DIRECTORY, "tbl_2", label="Table 2", image_checked=True)
    header = rows[1]
    # The header row holds chi, n2 and gamma for each analysis, then other authors'.
    if not (header[2].startswith("c (1 0 20 m2 W") and header[2] == header[5]):
        msg = f"Table 2: unexpected header of the gamma columns, {header}"
        raise ValueError(msg)
    if not rows[0][3].startswith("Present paper Gaussian"):
        msg = f"Table 2: unexpected order of the analyses, {rows[0]}"
        raise ValueError(msg)
    body = rows[2 : 2 + 2 * len(ROWS_1064)]
    files = {}
    for index, (crystal, theta, length, diffraction, tag) in enumerate(ROWS_1064):
        row, angle = body[2 * index], body[2 * index + 1]
        found = (
            row[0],
            "".join(re.findall(r"\d", angle[0])),
            _joined(row[1]),
            _joined(row[2]),
        )
        if found != (crystal, theta, length, diffraction):
            msg = f"Table 2: row {index} is {found}, not {ROWS_1064[index][:4]}"
            raise ValueError(msg)
        label = f"{crystal} theta={theta} L={length} Rd={diffraction}"
        for analysis, column in ANALYSES.items():
            name = f"{crystal}/ganeev_2004__n2_{tag}_1064_{analysis}.csv"
            value = number(_joined(row[column]))
            files[name] = [Point(label, "1064", value, "", " | ".join(row + angle[:1]))]
    return files


def _at_532() -> dict[str, list[Point]]:
    """Return gamma of each row of Table 3."""
    rows = archive_table(DIRECTORY, "tbl_3", label="Table 3")
    if "\\gamma" not in rows[0][4] or "10^{-20}" not in rows[0][4]:
        msg = f"Table 3: unexpected header of the gamma column, {rows[0][4]!r}"
        raise ValueError(msg)
    if len(rows) != 1 + len(ROWS_532):
        msg = f"Table 3: {len(rows) - 1} rows, not {len(ROWS_532)}"
        raise ValueError(msg)
    files = {}
    for row, (crystal, theta, tag) in zip(rows[1:], ROWS_532, strict=True):
        match = _ANGLE_532.match(row[0])
        if match is None or match.groups() != (crystal, theta):
            msg = f"Table 3: unexpected row {row[0]!r}"
            raise ValueError(msg)
        name = f"{crystal}/ganeev_2004__n2_{tag}_532.csv"
        label = f"{crystal} theta={theta} L={row[1]}"
        files[name] = [Point(label, "532", number(row[4]), "", " | ".join(row))]
    return files


def extract() -> dict[str, list[Point]]:
    """Return every measured gamma of Tables 2 and 3."""
    return _at_1064() | _at_532()


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
