# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Gifford (1902): the indices of calcite and quartz, 15 degrees C.

**The table of refractive indices** (pp. 336-337): the two calcite columns, at 21
(o) and 20 (e) lines, 209.88-795 nm, and the two of right-handed quartz, at 26 lines,
185.22-795 nm. Fluorite is not extracted. The library holds the table as markup only;
the cells used and the wavelengths were compared with the images (TC-1239, TC-1283).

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


COLUMNS = {"CaCO3": (4, 21, 20), "SiO2_quartz": (2, 26, 26)}
"""Each crystal's first column (o; e follows) and how many lines each ray has."""


def _rows(first: int) -> list[tuple[str, str, str, str]]:
    """Return (wavelength in angstroms, its cell, n_o, n_e) of a crystal's columns."""
    found = []
    for table in ("tbl_u4", "tbl_u5"):
        rows = archive_html_table(DIRECTORY, table, label=None, image_checked=True)
        for raw in rows:
            row = [cell.replace("\u00b7", ".") for cell in raw]
            match = WAVELENGTH.match(row[0])
            # The first line's quartz cells carry the marks of two footnotes.
            cells = [
                c.lstrip("\\dager ") for c in [*row[first : first + 2], "", ""][:2]
            ]
            pair = [c if INDEX.fullmatch(c) else "" for c in cells]
            if match and pair[0]:
                found.append((match.group(1), row[0], *pair))
    return found


def extract() -> dict[str, list[Point]]:
    """Return the indices of both rays of both crystals, the misprinted line apart."""
    files: dict[str, list[Point]] = {}
    for material, (first, *counts) in COLUMNS.items():
        rows = _rows(first)
        if [len(rows), sum(bool(row[3]) for row in rows)] != counts:
            msg = f"unexpected columns of {material}: {rows!r}"
            raise ValueError(msg)
        for wavelength, cell, *pair in rows:
            for axis, value in zip("oe", pair, strict=True):
                if value:
                    suffix = "_set_aside" if wavelength == SET_ASIDE else ""
                    if material == "SiO2_quartz":
                        suffix += "_SiO2_quartz"
                    relative = f"{material}/{SOURCE}__n_{axis}{suffix}.csv"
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
