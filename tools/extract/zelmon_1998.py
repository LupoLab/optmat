# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Zelmon, Small and Page (1998): the index of undoped YAG at 21 degrees C.

- **Table 1** (p. 4934): 46 wavelengths (um) and the measured index. The library's
  readings agree on every cell; the rows are taken as printed, and the row id is the
  wavelength.
- **Table 2** (p. 4934): the four Sellmeier coefficients. They are the record's formula;
  this script checks the record's strings against the cells. The library had not
  confirmed this table's structure: its image was compared with the cells (TC-1211).
"""

import tomllib

from _library import DATA, Point, archive_table, number, write

DIRECTORY = "Zelmon_1998_RefractiveindexMeasurementsUndoped"
SOURCE = "zelmon_1998"
FILE = "YAG/zelmon_1998__n_21C.csv"


def _check_table_2() -> None:
    """Check the record's transcription of Table 2 against the library's cells."""
    cells = archive_table(DIRECTORY, "tbl_2", label="Table 2", structure_checked=True)
    found = {name: number(value) for name, value in cells[1:]}
    with (DATA / "sources" / f"{SOURCE}.toml").open("rb") as handle:
        (formula,) = tomllib.load(handle)["formulas"]
    printed = formula["coefficients"]
    terms = {
        "B": [printed["A"], printed["C"]],
        "C": [printed["B"], printed["D"]],
    }
    if found != printed or formula["terms"] != terms:
        msg = f"Table 2 reads {found}, not the record's {printed}, {formula['terms']}"
        raise ValueError(msg)


def extract() -> dict[str, list[Point]]:
    """Return Table 1's measured indices."""
    _check_table_2()
    rows = archive_table(DIRECTORY, "tbl_1", label="Table 1")
    if len(rows) != 47 or rows[0][1] != "Refractive Index":
        msg = f"unexpected Table 1 layout {rows[0]!r}, {len(rows)} rows"
        raise ValueError(msg)
    return {
        FILE: [
            Point(number(x), number(x), number(n), "", f"{x} | {n}")
            for x, n in rows[1:]
        ]
    }


def main() -> None:
    """Write the data file."""
    write(extract())


if __name__ == "__main__":
    main()
