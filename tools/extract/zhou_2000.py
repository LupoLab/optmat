# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Zhou et al. (2000): the refractive indices of alpha-BaB2O4, 254-633 nm.

**Table 1** (p. 87): n_e at eight lines and n_o at five. The library leaves two heading
cells unresolved; they were compared with the image (TC-1245).
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Zhou_2000_SynthesisNovelBirefringent"
SOURCE = "zhou_2000"


def extract() -> dict[str, list[Point]]:
    """Return Table 1's two columns; a slash marks a value not measured."""
    rows = archive_table(DIRECTORY, "tbl_1", label="Table 1", checked=((0, 1), (0, 2)))
    if [rows[0][1], rows[0][2]] != ["n_e", "n_o"]:
        msg = f"unexpected columns {rows[0]!r}"
        raise ValueError(msg)
    return {
        f"alpha-BBO/{SOURCE}__n_{axis}.csv": [
            Point(row[0], row[0], number(row[column]), "", " | ".join(row))
            for row in rows[1:]
            if row[column] != "/"
        ]
        for column, axis in ((2, "o"), (1, "e"))
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
