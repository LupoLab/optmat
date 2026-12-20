# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Popmintchev et al. (2015), Table S2: argon and its ions at 270 nm.

Table S2 (supplement p. 8; the group library's ``si1_tbl_S2``, read with
:func:`archive_table`): for Ar, Ar+1, Ar+2, Ar+3, Ar+5 and Ar+6, the active space, the
polarizability component alpha_zz (a.u.), (n0 - 1) (10^-4) and n2 (10^-8 cm^2/TW), from
multiconfiguration self-consistent-field response at 0.27 um. The library's readings
agree on every cell and on the structure; the image was compared cell by cell. The
alpha_zz and n2 columns are written, at the printed 270 nm; (n0 - 1) follows from
alpha_zz and is not.
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Popmintchev_2015_UltravioletSurpriseEfficient"
TABLE_S2 = "si1_tbl_S2"
# The table's row labels, as the library reads them, to the material names.
MATERIALS = {
    "Ar": "Ar",
    "Ar+1": "Ar+",
    "Ar+2": "Ar+2",
    "Ar+3": "Ar+3",
    "Ar+5": "Ar+5",
    "Ar+6": "Ar+6",
}
HEADER = [
    "Element",
    "active spaces",
    "\N{GREEK SMALL LETTER ALPHA}zz(a.u)",
    "(n0-1) (10-4)",
    "n2 (10-8 cm2/TW)",
]


def extract() -> dict[str, list[Point]]:
    """Return alpha_zz and n2 at 270 nm for each row of Table S2."""
    grid = archive_table(DIRECTORY, TABLE_S2, label="Table S2")
    if grid[0] != HEADER:
        msg = f"unexpected Table S2 header {grid[0]!r}"
        raise ValueError(msg)
    files: dict[str, list[Point]] = {}
    for cells in grid[1:]:
        material = MATERIALS[cells[0]]
        printed = " | ".join(cells)
        files[f"{material}/popmintchev_2015__alpha_zz_270nm_{material}.csv"] = [
            Point(cells[0], "270", number(cells[2]), "", printed)
        ]
        files[f"{material}/popmintchev_2015__n2_270nm_{material}.csv"] = [
            Point(cells[0], "270", number(cells[4]), "", printed)
        ]
    if len(files) != 2 * len(MATERIALS):
        msg = f"Table S2 lost a row: {sorted(files)}"
        raise ValueError(msg)
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
