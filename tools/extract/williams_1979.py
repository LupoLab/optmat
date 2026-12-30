# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Williams & Arakawa (1979): n and k of MgF2, 115-500 nm, 22 C.

**Table I** (p. 1478): the ordinary index at 19 wavelengths and the extinction
coefficient, in units of 1e-6, at 10. The one cell the library leaves unresolved is a
heading; it was compared with the image (TC-1243).
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Williams_1979_OpticalPropertiesCrystalline"
SOURCE = "williams_1979"


def extract() -> dict[str, list[Point]]:
    """Return Table I's two columns."""
    rows = archive_table(DIRECTORY, "tbl_I", label="Table I", checked=((0, 2),))[1:]
    return {
        f"MgF2/{SOURCE}__{name}.csv": [
            Point(row[0], row[0], number(row[column]), "", " | ".join(row).rstrip(" |"))
            for row in rows
            if row[column]
        ]
        for column, name in ((1, "n_o"), (2, "k"))
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
