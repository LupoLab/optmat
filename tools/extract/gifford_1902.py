# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Gifford (1902): the indices of calcite, 209.88-795 nm, 15 degrees C.

**The table of refractive indices** (pp. 336-337): the two calcite columns, at 21
(o) and 20 (e) lines. Fluorite and quartz are not extracted. The library holds the table
as markup only; the calcite cells and the wavelengths were compared with the images
(TC-1239).

The line printed 2445.86 (Ag) is written to files of its own, excluded from use: its
wavelength does not belong to its indices.
"""

import re

from _library import Point, archive_html_table, number, write

DIRECTORY = "Gifford_1902_RefractiveIndicesFluorite"
SOURCE = "gifford_1902"
SET_ASIDE = "2445.86"
WAVELENGTH = re.compile(r"(?:Maximum )?\*?(\d{4}(?:\.\d+)?)")
INDEX = re.compile(r"1\.\d{7}")


def _rows() -> list[tuple[str, str, str, str]]:
    """Return (wavelength in angstroms, its cell, n_o, n_e) of the calcite columns."""
    found = []
    for table in ("tbl_u4", "tbl_u5"):
        rows = archive_html_table(DIRECTORY, table, label=None, image_checked=True)
        for raw in rows:
            row = [cell.replace("\u00b7", ".") for cell in raw]
            match = WAVELENGTH.match(row[0])
            # The cells after the wavelength: fluorite, quartz o and e, calcite o and e.
            calcite = [c if INDEX.fullmatch(c) else "" for c in [*row[4:6], "", ""][:2]]
            if match and calcite[0]:
                found.append((match.group(1), row[0], *calcite))
    if len(found) != 21 or sum(bool(row[3]) for row in found) != 20:
        msg = f"unexpected calcite columns {found!r}"
        raise ValueError(msg)
    return found


def extract() -> dict[str, list[Point]]:
    """Return the calcite indices of both rays, the misprinted line apart."""
    files: dict[str, list[Point]] = {}
    for wavelength, cell, *pair in _rows():
        for axis, value in zip("oe", pair, strict=True):
            if value:
                suffix = "_set_aside" if wavelength == SET_ASIDE else ""
                relative = f"CaCO3/{SOURCE}__n_{axis}{suffix}.csv"
                files.setdefault(relative, []).append(
                    Point(
                        wavelength,
                        wavelength,
                        number(value),
                        "",
                        f"{cell.rstrip('.')} | {value}",
                    )
                )
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
