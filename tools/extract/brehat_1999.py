# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Brehat et al. (1999): the birefringence of quartz at four lines, 21 C.

**Table 4** (p. 231): the column marked (a), their own measurements. The other column
quotes other papers and is left out. The library leaves the two headings unresolved;
they were compared with the image (TC-1282).
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Brehat_1999_MethodBirefringenceMeasurements"
SOURCE = "brehat_1999"


def extract() -> dict[str, list[Point]]:
    """Return the measured birefringence."""
    rows = archive_table(DIRECTORY, "tbl_4", label="Table 4", checked=((0, 1), (0, 2)))[
        1:
    ]
    points = [
        Point(row[0], number(row[0]), number(row[1].removesuffix(" (a)")), "", row[1])
        for row in rows
        if row[1].endswith("(a)")
    ]
    if len(points) != 4:
        msg = f"Table 4 holds {len(points)} measurements, not 4"
        raise ValueError(msg)
    return {f"SiO2_quartz/{SOURCE}__birefringence.csv": points}


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
