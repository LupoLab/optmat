# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Micheli (1902): dn/dT of calcite and quartz, mean temperature 61 C.

- **Table 9** (p. 788): calcite, 211-644 nm; the change per degree of
  the index relative to air (Delta n) and of the absolute index (Delta N), both rays, in
  units of the fifth decimal. Delta N is the value; Delta n is kept in the ``printed``
  column.
- **Table 7** (p. 787): quartz, 202-644 nm; likewise.
- **Table 1** (p. 781): the lines' wavelengths in air, the abscissae used here. Tables 7
  and 9 name the lines by their wavelength cut to whole nanometres.

The library leaves cells of all three unresolved; they were compared with the images
(TC-1240, TC-1283).
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Micheli_1902_UeberDenEinfluss"
SOURCE = "micheli_1902"
LINES_CHECKED = ((0, 2), (0, 3), (0, 4))
SLOPES_CHECKED = ((0, 1), (0, 2), (0, 3), (0, 4), (8, 4))


def _decimal(cell: str) -> str:
    """Return a number printed with a decimal comma."""
    return number(cell.replace(",", "."))


def _slopes(
    table: str, label: str, checked: tuple[tuple[int, int], ...], count: int
) -> dict[str, list[Point]]:
    """Return a table's absolute dn/dT of both rays at Table 1's wavelengths."""
    first = archive_table(DIRECTORY, "tbl_1", label="Table 1", checked=LINES_CHECKED)
    lines = {row[3].split(",")[0]: _decimal(row[3]) for row in first[1:]}
    rows = archive_table(DIRECTORY, table, label=label, checked=checked)[1:]
    if len(lines) != 32 or len(rows) != count:
        msg = f"unexpected layout: {len(lines)} lines, {len(rows)} rows"
        raise ValueError(msg)
    return {
        axis: [
            Point(
                row[0],
                lines[row[0]],
                _decimal(row[column]),
                "",
                f"{row[0]} | {row[column - 1]} | {row[column]}",
            )
            for row in rows
            if row[column] != "\u2014"
        ]
        for column, axis in ((2, "o"), (4, "e"))
    }


def extract() -> dict[str, list[Point]]:
    """Return Table 9's (calcite) and Table 7's (quartz) dn/dT of both rays."""
    calcite = _slopes("tbl_9", "Table 9", SLOPES_CHECKED, 20)
    quartz = _slopes("tbl_7", "Table 7", SLOPES_CHECKED[:4], 23)
    files = {f"CaCO3/{SOURCE}__dndt_{axis}.csv": p for axis, p in calcite.items()}
    for axis, points in quartz.items():
        files[f"SiO2_quartz/{SOURCE}__dndt_{axis}_SiO2_quartz.csv"] = points
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
