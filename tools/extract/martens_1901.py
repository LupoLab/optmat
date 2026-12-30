# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Martens (1901): the indices of calcite, 198.99-768.24 nm, 18 degrees C.

- **Table 9** (p. 627): n_omega (ordinary) and n_epsilon (extraordinary) at 37 lines,
  which the table names by their wavelength cut to whole nanometres.
- **Table 1** (p. 610): the lines' measured wavelengths, the abscissae used here.

The library leaves cells of both unresolved; they were compared with the images. It
reads the hydrogen line of Table 1 as 656,804 without a mark, where the image prints
656,304; the script corrects that reading (TC-1237).
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Martens_1901_UeberDieDispersion"
SOURCE = "martens_1901"
LINES_CHECKED = ((0, 2), (0, 6), (2, 4), (11, 7))
INDEX_CHECKED = ((0, 1), (0, 2), (0, 4), (0, 5), (6, 4))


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


def extract() -> dict[str, list[Point]]:
    """Return Table 9's indices of both rays at Table 1's wavelengths."""
    lines = _lines()
    rows = archive_table(DIRECTORY, "tbl_9", label="Table 9", checked=INDEX_CHECKED)[1:]
    cells = [row[start : start + 3] for start in (0, 3) for row in rows]
    cells = [row for row in cells if row[0]]
    if len(cells) != 37:
        msg = f"Table 9 holds {len(cells)} lines, not 37"
        raise ValueError(msg)
    # Table 9 names the lines 670.82 and 768.24 nm; the first is printed '671'.
    lines["671"] = lines["670"]
    return {
        f"CaCO3/{SOURCE}__n_{axis}.csv": [
            Point(row[0], lines[row[0]], _decimal(row[column]), "", " | ".join(row))
            for row in cells
            if row[column] != "\u2014"
        ]
        for column, axis in ((1, "o"), (2, "e"))
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
