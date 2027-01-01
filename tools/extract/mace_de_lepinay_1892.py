# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Mace de Lepinay (1892): the birefringence of quartz at 0 C, 310-688 nm.

**The table** (p. 31): 16 solar lines, with the birefringence at 0 C and A, the size of
its change per degree at 0 C. The ``printed`` column of both files keeps the row: the
wavelength, the birefringence, and A observed and calculated.

The library holds the table as markup only, without a label; the cells used were
compared with the image (TC-1280).
"""

from _library import Point, archive_html_table, number, write

DIRECTORY = "MaceDeLepinay_1892_SurLaDouble"
SOURCE = "mace_de_lepinay_1892"
LINES = [
    "B1",
    "C",
    "D",
    "b1",
    "F",
    "G",
    "h",
    "H'",
    "L",
    "M",
    "N",
    "O",
    "P",
    "Q",
    "r",
    "S",
]
"""The lines' names, in the table's order."""


def _decimal(cell: str) -> str:
    """Return a number printed with a decimal comma."""
    return number(cell.replace(",", "."))


def extract() -> dict[str, list[Point]]:
    """Return the birefringence and its temperature coefficient at each line."""
    table = archive_html_table(DIRECTORY, "tbl_u1", label=None, image_checked=True)
    rows = [row for row in table if len(row) == 6 and row[4].startswith("1,")]
    if len(rows) != len(LINES):
        msg = f"the table holds {len(rows)} lines, not {len(LINES)}"
        raise ValueError(msg)
    kept = [
        (name, row[1].lstrip("\\mu^{} "), row[2], row[4], row[5])
        for name, row in zip(LINES, rows, strict=True)
    ]
    return {
        f"SiO2_quartz/{SOURCE}__{dataset}.csv": [
            Point(
                row[0],
                _decimal(row[1]),
                _decimal(row[column]),
                "",
                " | ".join(row[1:]),
            )
            for row in kept
        ]
        for dataset, column in (("birefringence_0C", 2), ("coefficient_0C", 3))
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
