# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Smartt & Steel (1959): the birefringence of quartz and calcite at 20 C.

- **Table II** (p. 711): quartz, 13 lines, 434.0-667.8 nm. The ``printed`` column keeps
  the whole row: the line, its wavelength, the birefringence, the relative change of
  the retardation from 20 to 40 C and the size of the dispersion (cm^-1).
- **Table IV** (p. 712): calcite, all plates, 6 lines, 435.8-656.3 nm; likewise.

The library leaves cells of both unresolved, and the structure of Table IV (the row of
uncertainties, which it joins to the last line); they were compared with the images
(TC-1278).
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Smartt_1959_BirefringenceQuartzCalcite"
SOURCE = "smartt_1959"


def _points(rows: list[list[str]], count: int) -> list[Point]:
    """Return the points of a table's lines, the row of uncertainties dropped."""
    lines = [[cell.split("\\pm")[0].strip() for cell in row] for row in rows if row[0]]
    if len(lines) != count:
        msg = f"{len(lines)} lines, not {count}"
        raise ValueError(msg)
    return [
        Point(row[1], number(row[1]), number(row[2]), "", " | ".join(row))
        for row in lines
    ]


def extract() -> dict[str, list[Point]]:
    """Return the birefringences of Tables II and IV."""
    quartz = archive_table(
        DIRECTORY, "tbl_II", label="Table II", checked=((0, 2), (0, 3), (0, 4))
    )
    calcite = archive_table(
        DIRECTORY,
        "tbl_IV",
        label="Table IV",
        checked=((0, 1), (0, 2), (0, 3), (1, 2), (6, 2)),
        structure_checked=True,
    )
    return {
        f"SiO2_quartz/{SOURCE}__birefringence_SiO2_quartz.csv": _points(quartz[1:], 13),
        f"CaCO3/{SOURCE}__birefringence_CaCO3.csv": _points(calcite[1:], 6),
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
