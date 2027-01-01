# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Beckers (1967): the birefringence of two natural quartzes, 41-43 C.

**Table I** (p. 1279): the rows 'Present sample A' and 'Present sample B', at three
wavelengths. The temperature, which differs from row to row, is an extra column. The
other rows quote other papers and are left out.

The library holds the table as markup only; it was compared with the image (TC-1284).
"""

import re

from _library import Point, archive_html_table, number, write

DIRECTORY = "Beckers_1967_VariationsBirefringenceQuartz"
SOURCE = "beckers_1967"


def extract() -> dict[str, list[Point]]:
    """Return the birefringence of samples A and B."""
    markup = archive_html_table(DIRECTORY, "tbl_I", label="Table I", image_checked=True)
    files: dict[str, list[Point]] = {}
    wavelength = ""
    for row in markup[1:]:
        # The wavelength is printed once for its group of rows.
        if len(row) == 7:
            wavelength = row[0]
        cells = row[-6:]
        match = re.fullmatch(r"Present sample ([AB])", cells[0])
        if match:
            name = f"SiO2_quartz/{SOURCE}__sample_{match.group(1)}.csv"
            files.setdefault(name, []).append(
                Point(
                    wavelength,
                    number(wavelength),
                    number(cells[2]),
                    number(cells[3]),
                    " | ".join(cells),
                    {"temperature": number(cells[1])},
                )
            )
    if [len(points) for points in files.values()] != [3, 3]:
        msg = f"unexpected samples in Table I: {files!r}"
        raise ValueError(msg)
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
