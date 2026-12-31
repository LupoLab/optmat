# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Nagib et al. (2003): the birefringence of quartz, 371-794 nm, 23 C.

**Table 1** (p. 101): the 33 wavelengths at which the plate's retardance is a whole
number of half waves, which were measured. The 32 rows between them, at odd quarter
waves, were interpolated (p. 100) and are left out. The library leaves four headings
unresolved; they were compared with the image (TC-1282).
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Nagib_2003_RetardationCharacteristicsBirefringence"
SOURCE = "nagib_2003"


def extract() -> dict[str, list[Point]]:
    """Return the measured birefringence."""
    rows = archive_table(
        DIRECTORY,
        "tbl_1",
        label="Table 1",
        checked=((0, 0), (0, 2), (0, 3), (0, 5)),
    )[1:]
    cells = [row[start : start + 3] for start in (0, 3) for row in rows]
    points = [
        Point(row[1], number(row[1]), number(row[2]), "", " | ".join(row))
        for row in cells
        if row[0].endswith((".00", ".50"))
    ]
    if len([row for row in cells if row[0]]) != 65 or len(points) != 33:
        msg = f"Table 1 holds {len(points)} measured rows, not 33"
        raise ValueError(msg)
    return {f"SiO2_quartz/{SOURCE}__birefringence.csv": points}


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
