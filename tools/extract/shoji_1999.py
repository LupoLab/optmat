# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Shoji et al. (1999), Table 2: BBO's absolute d22 at four wavelengths.

Table 2 (p. 623) prints d22 (pm/V) at the fundamental wavelengths 0.532, 0.852, 1.064
and 1.313 um, with Miller's delta and the effective coefficients calculated from d22.
Only the d22 row is taken: the rest is derived from it.

The group library holds the table only as its HTML reading (no cells), read with
:func:`_library.archive_html_table`. The header and the d22 row were compared with the
table's image (2026-12-29) and agree (TC-1247). The +-5 % of the text (p. 622) is in the
source record.
"""

from _library import Point, archive_html_table, number, write

DIRECTORY = "Shoji_1999_AbsoluteMeasurementSecondorder"
TABLE = ("tbl_2", "Table 2")


def extract() -> dict[str, list[Point]]:
    """Return d22 at each fundamental wavelength."""
    rows = archive_html_table(DIRECTORY, TABLE[0], label=TABLE[1], image_checked=True)
    title, wavelengths, coefficient = rows[:3]
    if "Fundamental Wavelength" not in title[1] or coefficient[0] != "d_{22}":
        msg = f"Table 2: unexpected first rows {rows[:3]}"
        raise ValueError(msg)
    points = [
        Point(row=number(x), x=number(x), value=number(d), printed=f"{x} um | {d}")
        for x, d in zip(wavelengths, coefficient[1:], strict=True)
    ]
    return {"BBO/shoji_1999__d22.csv": points}


def main() -> None:
    """Write the data file."""
    write(extract())


if __name__ == "__main__":
    main()
