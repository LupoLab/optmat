# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Grojo et al. (2013), Table I: the band gaps the paper takes as known.

Each gap is printed with its type, "11.8 (direct)"; the number is the value and the
cell is kept as printed. The library's three unresolved cells are the heading of the gap
column and the formulas CaF2 and a-SiO2; the image confirms them, and every gap
(TC-1223).
"""

import re

from _library import Point, archive_table, number, write

DIRECTORY = "Grojo_2013_LongwavelengthMultiphotonIonization"
MATERIALS = {
    "CaF2": "CaF2",
    "a-SiO2": "SiO2",
    "KBr": "KBr",
    "ZnS": "ZnS",
    "ZnSe": "ZnSe",
    "Si": "Si",
}
GAP = re.compile(r"([\d.]+) \((?:in)?direct\)")


def extract() -> dict[str, list[Point]]:
    """Return the six data files' points."""
    cells = archive_table(
        DIRECTORY, "tbl_I", label="Table I", checked=[(0, 2), (1, 1), (2, 1)]
    )
    if [row[1] for row in cells[1:]] != list(MATERIALS):
        msg = f"{DIRECTORY}: Table I's materials are not {list(MATERIALS)}"
        raise ValueError(msg)
    files = {}
    for _, printed, gap in cells[1:]:
        match = GAP.fullmatch(gap)
        if match is None:
            msg = f"{DIRECTORY}: {gap!r} is not a gap with its type"
            raise ValueError(msg)
        material = MATERIALS[printed]
        files[f"{material}/grojo_2013__band_gap_{material}.csv"] = [
            Point(row="1", x="", value=number(match.group(1)), printed=gap)
        ]
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
