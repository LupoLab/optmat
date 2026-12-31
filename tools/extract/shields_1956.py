# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Shields & Ellis (1956): the birefringence of quartz, 0.6-2.6 um, 22 C.

**Table I** (p. 264): 41 values at steps of 0.05 um. The library leaves the two column
headings unresolved; they were compared with the image (TC-1279).
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Shields_1956_DispersionBirefringenceQuartz"
SOURCE = "shields_1956"


def extract() -> dict[str, list[Point]]:
    """Return Table I's birefringence, its two halves joined."""
    rows = archive_table(DIRECTORY, "tbl_I", label="Table I", checked=((0, 1), (0, 3)))[
        1:
    ]
    cells = [row[start : start + 2] for start in (0, 2) for row in rows]
    points = [Point(x, number(x), number(b), "", f"{x} | {b}") for x, b in cells if x]
    if len(points) != 41:
        msg = f"Table I holds {len(points)} values, not 41"
        raise ValueError(msg)
    return {f"SiO2_quartz/{SOURCE}__birefringence.csv": points}


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
