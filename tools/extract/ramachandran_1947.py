# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Ramachandran (1947): the computed indices of calcite, for checking.

**Table I** (p. 81): n_th of both rays, the values the paper computes from its formulas
(6) and (7). The measured column n_exp is Martens's and Carvallo's and is not extracted.
The library holds the table as markup only; every cell used was compared with the image
(TC-1236).
"""

from _library import Point, archive_html_table, number, write

DIRECTORY = "Ramachandran_1947_BIREFRINGENCECRYSTALSITS"
SOURCE = "ramachandran_1947"


def extract() -> dict[str, list[Point]]:
    """Return Table I's computed indices of both rays."""
    rows = archive_html_table(DIRECTORY, "tbl_I", label="Table I", image_checked=True)
    body = [[cell.replace("\u00b7", ".") for cell in row] for row in rows[2:]]
    if len(body) != 18 or any(len(row) != 7 for row in body):
        msg = f"unexpected Table I layout {rows!r}"
        raise ValueError(msg)
    return {
        f"CaCO3/{SOURCE}__computed_{axis}.csv": [
            Point(row[0], number(row[0]), number(row[column]), "", " | ".join(row))
            for row in body
            if row[column] != ".."
        ]
        for column, axis in ((2, "o"), (5, "e"))
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
