# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Ennos & Opperman (1966): the birefringence of three natural quartzes, 21 C.

**Table I** (p. 170): four wavelengths, 455.4-670.8 nm, each of three crystals. The
column computed from Mace de Lepinay's formula is not a measurement and is left out.

The library holds the table as markup only; it was compared with the image (TC-1284).
"""

from _library import Point, archive_html_table, number, write

DIRECTORY = "Ennos_1966_BirefringenceNaturalQuartz"
SOURCE = "ennos_1966"


def extract() -> dict[str, list[Point]]:
    """Return the birefringence of each crystal."""
    markup = archive_html_table(DIRECTORY, "tbl_I", label="Table I", image_checked=True)
    rows = [row for row in markup if len(row) == 6 and row[0][0].isdigit()]
    if len(rows) != 4:
        msg = f"Table I holds {len(rows)} wavelengths, not 4"
        raise ValueError(msg)
    return {
        f"SiO2_quartz/{SOURCE}__crystal_{crystal}.csv": [
            Point(row[0], number(row[0]), number(row[crystal]), "", " | ".join(row))
            for row in rows
        ]
        for crystal in (1, 2, 3)
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
