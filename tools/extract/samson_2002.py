# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Samson and Stolte (2002): argon's total photoionisation cross section.

Table 3 (group library ``tbl_3``): argon from the 2P1/2 threshold (15.937 eV) to
125 eV, the photon energy (eV), wavelength, cross section (Mb) and oscillator strength,
set in two halves side by side (15.937-66 eV, then 67-125 eV). The library holds this
table only as its HTML reading of the page, with no cells and no cell-level marks, so
it is read with :func:`_library.archive_html_table`: every energy and cross section
extracted here was compared with the table's image (TC-1234). Each data row of the
markup has eight cells, the two halves; the right half alone runs on below the left.
The halves are read left then right, which is the order of energy.
"""

from _library import Point, archive_html_table, number, write

DIRECTORY = "Samson_2002_PrecisionMeasurementsTotal"
TABLE_3 = "tbl_3"
HALVES = (0, 4)
"""The first column of each half of a data row: energy, wavelength, sigma, f."""


def extract() -> dict[str, list[Point]]:
    """Return argon's total photoionisation cross section, 15.937-125 eV."""
    rows = archive_html_table(DIRECTORY, TABLE_3, label="Table 3", image_checked=True)
    data = [cells for cells in rows if len(cells) == 8]
    points = []
    for start in HALVES:
        for cells in data:
            energy, sigma = cells[start].strip(), cells[start + 2].strip()
            if not energy:
                continue
            points.append(
                Point(
                    number(energy),
                    number(energy),
                    number(sigma),
                    "",
                    " | ".join(cells[start : start + 4]),
                )
            )
    energies = [float(p.x) for p in points]
    if energies != sorted(energies) or len(set(energies)) != len(energies):
        msg = "argon's energies are not read in increasing order"
        raise ValueError(msg)
    return {"Ar/samson_2002__ar_total.csv": points}


def main() -> None:
    """Write the data file."""
    write(extract())


if __name__ == "__main__":
    main()
