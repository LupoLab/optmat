# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Paschen (1911): the ordinary index of quartz, 0.546-3.09 um, 18 C.

- **The table of p. 1006**: 8 lines measured by eye, and 10 lines measured with the
  bolometer against one of them.
- **The table of p. 1007**: 12 wavelengths of a grating, by Langley's method.

The library holds both tables as markup only, without labels; they were compared with
the images (TC-1283).
"""

from _library import Point, archive_html_table, number, write

DIRECTORY = "Paschen_1911_UberDieDispersion"
SOURCE = "paschen_1911"


def _decimal(cell: str) -> str:
    """Return a number printed with a decimal comma."""
    return number(cell.replace(",", "."))


def _points(rows: list[list[str]]) -> list[Point]:
    """Return the points of alternating rows of wavelengths and indices."""
    numbers = [
        row[1:]
        for row in rows
        if len(row) > 1 and row[1][:2] in {"0,", "1,", "2,", "3,"}
    ]
    return [
        Point(_decimal(x), _decimal(x), _decimal(n), "", f"{x} | {n}")
        for first, second in zip(numbers[::2], numbers[1::2], strict=True)
        for x, n in zip(first, second, strict=True)
        if x
    ]


def extract() -> dict[str, list[Point]]:
    """Return the ordinary index of the three series."""
    lines, grating = (
        _points(archive_html_table(DIRECTORY, name, label=None, image_checked=True))
        for name in ("tbl_u1", "tbl_u2")
    )
    if len(lines) != 18 or len(grating) != 12:
        msg = f"unexpected tables: {len(lines)} lines, {len(grating)} of the grating"
        raise ValueError(msg)
    return {
        f"SiO2_quartz/{SOURCE}__n_o_{name}.csv": points
        for name, points in (
            ("optical", lines[:8]),
            ("bolometric", lines[8:]),
            ("grating", grating),
        )
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
