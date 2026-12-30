# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Sato and Taira (2014): dn/dT of 1.0 at.% Nd-doped YVO4.

- **Table 1** (p. 883): dn/dT of YVO4 for [100] (the ordinary ray) and [001] (the
  extraordinary) at three wavelengths, printed 0.9, 1.1 and 1.3 um; the text gives them
  as 914, 1064 and 1342 nm (p. 882). **Table 5** (p. 886): the errors, the sigma column.
- **Table 2** (p. 884): the Sellmeier coefficients of undoped and doped YVO4. They are
  the record's formulas; this script checks the record's strings against the cells.

The library holds the three tables as markup only; the cells used were compared with
the images (TC-1233).
"""

import tomllib

from _library import DATA, Point, archive_html_table, number, write

DIRECTORY = "Sato_2014_HighlyAccurateInterferometric"
SOURCE = "sato_2014"
WAVELENGTHS = {"0.9": "914", "1.1": "1064", "1.3": "1342"}


def _table(number_: int) -> list[list[str]]:
    """Return one of the paper's tables, compared with its image."""
    return archive_html_table(
        DIRECTORY, f"tbl_{number_}", label=f"Table {number_}", image_checked=True
    )


def _check_table_2() -> None:
    """Check the record's transcription of Table 2's YVO4 rows."""
    rows = _table(2)
    first = next(i for i, row in enumerate(rows) if row[0] == "YVO_4")
    found = {
        name: dict(zip("ABCD", map(number, row[-4:]), strict=True))
        for name, row in zip(
            ("undoped_o", "undoped_e", "nd_o", "nd_e"), rows[first:], strict=False
        )
    }
    with (DATA / "sources" / f"{SOURCE}.toml").open("rb") as handle:
        formulas = tomllib.load(handle)["formulas"]
    printed = {f["id"].removeprefix("sellmeier_"): f["coefficients"] for f in formulas}
    if found != printed:
        msg = f"Table 2 reads {found}, not the record's {printed}"
        raise ValueError(msg)


def _rows(rows: list[list[str]]) -> dict[str, tuple[str, str]]:
    """Return the YVO4 cells ([100], [001]) of the rows labelled by a wavelength."""
    found = {}
    for row in rows:
        # The last six cells are the wavelength, YAG, YVO4 (two) and GdVO4 (two).
        label = row[-6].removesuffix("\u03bcm") if len(row) >= 6 else ""
        if label in WAVELENGTHS:
            found[label] = (row[-4], row[-3])
    if set(found) != set(WAVELENGTHS):
        msg = f"unexpected layout {rows!r}"
        raise ValueError(msg)
    return found


def extract() -> dict[str, list[Point]]:
    """Return Table 1's dn/dT of YVO4 with Table 5's errors."""
    _check_table_2()
    values, errors = _rows(_table(1)), _rows(_table(5))
    return {
        f"YVO4/{SOURCE}__dndt_{axis}.csv": [
            Point(
                nm,
                nm,
                number(values[um][column]),
                number(errors[um][column]),
                f"{um} um | {values[um][column]} | {errors[um][column]}",
            )
            for um, nm in WAVELENGTHS.items()
        ]
        for column, axis in enumerate("oe")
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
