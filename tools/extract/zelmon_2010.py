# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Zelmon et al. (2010): the index and dn/dT of 0.5 % Nd-doped YVO4.

- **Table 2** (p. 646): ten wavelengths (um) with the coefficients A and B of n against
  temperature for each ray. A is dn/dT at 23 degrees C, the value; B, half the second
  derivative, is kept in the ``printed`` column. The library marks the header's cells
  only; they were compared with the image (TC-1230). One B is misread, ``-0:02`` for the
  image's -0.02, and corrected here.
- **Table 1** (p. 645): the Sellmeier coefficients of both rays. They are the record's
  formulas; this script checks the record's strings against the cells.
"""

import tomllib

from _library import DATA, Point, archive_table, number, write

DIRECTORY = "Zelmon_2010_RevisitingOpticalProperties"
SOURCE = "zelmon_2010"
MISREAD = {"-0:02": "-0.02"}
HEADER_CELLS = tuple((0, column) for column in range(1, 5))


def _check_table_1() -> None:
    """Check the record's transcription of Table 1 against the library's cells."""
    cells = archive_table(DIRECTORY, "tbl_1", label="Table 1")
    with (DATA / "sources" / f"{SOURCE}.toml").open("rb") as handle:
        formulas = {f["id"]: f for f in tomllib.load(handle)["formulas"]}
    for column, axis in ((1, "o"), (2, "e")):
        found = {row[0]: number(row[column]) for row in cells[1:]}
        formula = formulas[f"sellmeier_{axis}"]
        terms = {
            "A": [found["A"], "-1"],
            "B": [found["B"], found["D"]],
            "C": [found["C"], found["E"]],
        }
        if formula["coefficients"] != found or formula["terms"] != terms:
            msg = f"Table 1 reads {found} for {axis}, not the record's {formula}"
            raise ValueError(msg)


def extract() -> dict[str, list[Point]]:
    """Return Table 2's dn/dT at 23 degrees C of both rays."""
    _check_table_1()
    rows = archive_table(DIRECTORY, "tbl_2", label="Table 2", checked=HEADER_CELLS)
    if len(rows) != 11 or not rows[0][1].startswith("no, A"):
        msg = f"unexpected Table 2 layout {rows[0]!r}, {len(rows)} rows"
        raise ValueError(msg)
    return {
        f"YVO4/{SOURCE}__dndt_{axis}.csv": [
            Point(
                number(row[0]),
                number(row[0]),
                number(row[column]),
                "",
                f"{row[0]} | {row[column]} | "
                f"{MISREAD.get(row[column + 1], row[column + 1])}",
            )
            for row in rows[1:]
        ]
        for column, axis in ((1, "o"), (3, "e"))
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
