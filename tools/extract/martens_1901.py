# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Martens (1901): the indices of calcite and quartz, 18 degrees C.

- **Table 9** (p. 627): calcite, n_omega (ordinary) and n_epsilon (extraordinary) at 37
  lines, 198.99-768.24 nm, which the table names by their wavelength cut to whole
  nanometres.
- **Table 10** (p. 628): quartz, likewise, at 40 lines, 185.41-768.24 nm.
- **Table 1** (p. 610): the lines' measured wavelengths, the abscissae used here.

The library leaves cells of all three unresolved; they were compared with the images. It
reads the hydrogen line of Table 1 as 656,804 without a mark, where the image prints
656,304; the script corrects that reading (TC-1237, TC-1283).
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Martens_1901_UeberDieDispersion"
SOURCE = "martens_1901"
LINES_CHECKED = ((0, 2), (0, 6), (2, 4), (11, 7))
INDEX_CHECKED = ((0, 1), (0, 2), (0, 4), (0, 5), (6, 4))
QUARTZ_CHECKED = ((0, 1), (0, 2), (0, 4), (0, 5))


def _decimal(cell: str) -> str:
    """Return a number printed with a decimal comma."""
    return number(cell.replace(",", "."))


def _lines() -> dict[str, str]:
    """Return Table 1's wavelengths (nm) by their whole-nanometre part."""
    rows = archive_table(DIRECTORY, "tbl_1", label="Table 1", checked=LINES_CHECKED)[1:]
    printed = [_decimal(row[column]) for column in (2, 6) for row in rows]
    if len(printed) != 42 or printed.count("656.804") != 1:
        msg = f"unexpected Table 1 wavelengths {printed!r}"
        raise ValueError(msg)
    printed[printed.index("656.804")] = "656.304"
    return {value.split(".")[0]: value for value in printed}


def _indices(
    table: str, label: str, checked: tuple[tuple[int, int], ...], count: int
) -> dict[str, list[Point]]:
    """Return a table's indices of both rays at Table 1's wavelengths."""
    lines = _lines()
    rows = archive_table(DIRECTORY, table, label=label, checked=checked)[1:]
    cells = [row[start : start + 3] for start in (0, 3) for row in rows]
    cells = [row for row in cells if row[0]]
    if len(cells) != count:
        msg = f"{label} holds {len(cells)} lines, not {count}"
        raise ValueError(msg)
    # Table 9 names the lines 670.82 and 768.24 nm; the first is printed '671'.
    lines["671"] = lines["670"]
    return {
        axis: [
            Point(row[0], lines[row[0]], _decimal(row[column]), "", " | ".join(row))
            for row in cells
            if row[column] != "\u2014"
        ]
        for column, axis in ((1, "o"), (2, "e"))
    }


def extract() -> dict[str, list[Point]]:
    """Return Table 9's (calcite) and Table 10's (quartz) indices of both rays."""
    calcite = _indices("tbl_9", "Table 9", INDEX_CHECKED, 37)
    quartz = _indices("tbl_10", "Table 10", QUARTZ_CHECKED, 40)
    files = {f"CaCO3/{SOURCE}__n_{axis}.csv": p for axis, p in calcite.items()}
    for axis, points in quartz.items():
        files[f"SiO2_quartz/{SOURCE}__n_{axis}_SiO2_quartz.csv"] = points
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
