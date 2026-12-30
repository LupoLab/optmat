# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Shi, Zhang and Shen (2001): the indices and dn/dT of YVO4, 20-140 degrees C.

- **Table 1** (p. 87): n_o and n_e at four laser wavelengths and five temperatures.
  The library holds it as markup only; every cell was compared with the image (TC-1231).
- **Table 2** (p. 87): the Sellmeier coefficients at each temperature. They are the
  record's formulas; this script checks the record's strings against the cells.
- **Table 3** (p. 87): dn/dT of both rays. The library marks the header's cells only.
"""

import tomllib

from _library import DATA, Point, archive_html_table, archive_table, number, write

DIRECTORY = "Shi_2001_MeasurementPrincipalRefractive"
SOURCE = "shi_2001"
WAVELENGTHS = ("0.488", "0.6328", "1.0795", "1.3414")
TEMPERATURES = ("20", "50", "80", "110", "140")
HEADER_CELLS = tuple((0, column) for column in range(1, 6))


def _markup(table_id: str, label: str) -> list[list[str]]:
    """Return the body of a table held as markup, its five temperatures checked."""
    rows = archive_html_table(DIRECTORY, table_id, label=label, image_checked=True)
    if tuple(row[0] for row in rows[2:]) != TEMPERATURES or len(rows[2]) != 9:
        msg = f"unexpected {label} layout {rows!r}"
        raise ValueError(msg)
    return rows


def _check_table_2() -> None:
    """Check the record's transcription of Table 2 against the library's cells."""
    with (DATA / "sources" / f"{SOURCE}.toml").open("rb") as handle:
        formulas = {f["id"]: f for f in tomllib.load(handle)["formulas"]}
    for row in _markup("tbl_2", "Table 2")[2:]:
        for start, axis in ((1, "o"), (5, "e")):
            found = dict(zip("ABCD", map(number, row[start : start + 4]), strict=True))
            printed = formulas[f"sellmeier_{axis}_{row[0]}C"]["coefficients"]
            if found != printed:
                msg = f"Table 2 reads {found} for {axis}, {row[0]} C, not {printed}"
                raise ValueError(msg)


def extract() -> dict[str, list[Point]]:
    """Return Table 1's indices and Table 3's dn/dT."""
    _check_table_2()
    files: dict[str, list[Point]] = {}
    rows = _markup("tbl_1", "Table 1")
    for wavelength, cell in zip(WAVELENGTHS, rows[0][1:], strict=True):
        if f"= {wavelength}" not in cell:
            msg = f"Table 1's columns are {rows[0]!r}"
            raise ValueError(msg)
    for row in rows[2:]:
        for start, axis in ((1, "o"), (2, "e")):
            files[f"YVO4/{SOURCE}__n_{axis}_{row[0]}C.csv"] = [
                Point(x, x, number(n), "", f"{row[0]} | {x} | {n}")
                for x, n in zip(WAVELENGTHS, row[start::2], strict=True)
            ]
    slopes = archive_table(DIRECTORY, "tbl_3", label="Table 3", checked=HEADER_CELLS)
    if tuple(row[0] for row in slopes[1:]) != WAVELENGTHS:
        msg = f"unexpected Table 3 layout {slopes!r}"
        raise ValueError(msg)
    for column, axis in ((2, "o"), (4, "e")):
        files[f"YVO4/{SOURCE}__dndt_{axis}.csv"] = [
            Point(row[0], row[0], number(row[column]), "", f"{row[0]} | {row[column]}")
            for row in slopes[1:]
        ]
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
