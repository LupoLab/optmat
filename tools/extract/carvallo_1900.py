# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Carvallo (1900): the indices of calcite, 214-644 nm, 20 degrees C.

**Table I** (p. 468): Carvallo's own indices of both rays. Sarasin's (1882),
printed beside them, are another paper's and are not extracted.

The library holds the table as markup only, and its markup sets the indices one line too
high from line 13 on. The columns themselves are complete and in order, so this script
reads the wavelengths and the indices as two sequences and joins them line by line; the
result was compared with the image, cell by cell (TC-1238). Two of the markup's indices
are misread, and corrected here: 1.511 18 (read 1.511 48) and 1.559 95 (read 1.559 93;
p. 469 prints 1,55995 too).

Five lines are written to files of their own, excluded from use: line 7, whose
wavelength has an illegible digit, and lines 22, 23 alpha, 23 beta and 24 alpha, whose
printed wavelengths do not belong to their indices. So is the ordinary index of line 13,
a probable misprint; its extraordinary index is sound.
"""

import re

from _library import Point, archive_html_table, number, write

DIRECTORY = "Carvallo_1900_SurLaDispersion"
SOURCE = "carvallo_1900"
# The lines in the table's order, with their wavelengths as printed (um, the leading
# '0,' only on the first); a pair is a doublet, joined by a brace.
LINES = (
    ("Cd 1", ("0,643850",)),
    ("D", ("589298",)),
    ("Cd 2", ("537902",)),
    ("Cd 3", ("533830",)),
    ("Cd 4", ("508585",)),
    ("Cd 5", ("479994",)),
    ("Cd 6", ("467822",)),
    ("Cd 7", ("441007",)),
    ("Cd 9", ("361294", "361051")),
    ("Cd 10", ("346767", "346624")),
    ("Cd 11", ("340365",)),
    ("Cd 12 alpha", ("326108",)),
    ("Cd 12 beta gamma", ("325254", "32504")),
    ("Cd 13", ("31332",)),
    ("Cd 14", ("298067",)),
    ("Cd 17", ("27486",)),
    ("Cd 18", ("257305",)),
    ("Cd 22", ("232929",)),
    ("Cd 23", ("231289",)),
    ("Cd 23 alpha", ("228804",)),
    ("Cd 23 beta", ("226747",)),
    ("Cd 24", ("226507",)),
    ("Cd 24 alpha", ("226230",)),
    ("Cd 25", ("219461",)),
    ("Cd 26", ("214439",)),
)
WRONG_LINES = ("Cd 7", "Cd 22", "Cd 23 alpha", "Cd 23 beta", "Cd 24 alpha")
SET_ASIDE = {"e": WRONG_LINES, "o": (*WRONG_LINES, "Cd 13")}
MISREAD = {"1.511 48": "1.511 18", "1.559 93": "1.559 95"}
WAVELENGTH = re.compile(r"(0,)?\d{5,6}")
INDEX = re.compile(r"1\.\d{3} \d\d")


def _columns() -> tuple[list[str], list[tuple[str, str]]]:
    """Return the printed wavelengths and Carvallo's pairs (n_e, n_o), in order."""
    rows = archive_html_table(DIRECTORY, "tbl_u1", label=None, image_checked=True)
    wavelengths, indices = [], []
    for row in rows[3:]:
        wavelengths += [cell for cell in row[:2] if WAVELENGTH.fullmatch(cell)]
        start = next((i for i, cell in enumerate(row) if INDEX.fullmatch(cell)), None)
        if start is not None:
            # Six columns follow the author's: n_e of Carvallo, Sarasin (two prisms),
            # then n_o of the same.
            indices.append((MISREAD.get(row[start], row[start]), row[start + 3]))
    return wavelengths, indices


def _micrometres(printed: tuple[str, ...]) -> str:
    """Return a line's wavelength in um; a doublet's is the mean of its two."""
    values = [float("0." + text.removeprefix("0,")) for text in printed]
    if len(values) == 1:
        return "0." + printed[0].removeprefix("0,")
    return f"{sum(values) / 2:.7f}".rstrip("0")


def extract() -> dict[str, list[Point]]:
    """Return Carvallo's indices of both rays, the lines set aside apart."""
    wavelengths, indices = _columns()
    expected = [text for _, printed in LINES for text in printed]
    if wavelengths != expected or len(indices) != len(LINES):
        msg = f"unexpected Table I columns {wavelengths!r}, {indices!r}"
        raise ValueError(msg)
    files: dict[str, list[Point]] = {}
    for (name, printed), pair in zip(LINES, indices, strict=True):
        for axis, cell in zip("eo", pair, strict=True):
            if cell:
                suffix = "_set_aside" if name in SET_ASIDE[axis] else ""
                point = Point(
                    name,
                    _micrometres(printed),
                    number(cell.replace(" ", "")),
                    "",
                    f"{name} | {' / '.join(printed)} | {cell}",
                )
                relative = f"CaCO3/{SOURCE}__n_{axis}{suffix}.csv"
                files.setdefault(relative, []).append(point)
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
