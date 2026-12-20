# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Sinha, Sharma, Singh and Modi (2016) Table I: a sputtered alumina film.

Table I (p. 5) prints, for 21 wavelengths from 6 to 20 nm, the energy (eV), the
wavelength (nm), and delta and beta each as "Exp." and "Henke" (Henke et al.'s values
for Al2O3 at the film's 2.93 g/cm3). The measured columns are taken; the Henke columns,
a calculation, are not. The row id and the abscissa are the energy as printed.

The group library flattens the two-level header (delta: Exp., Henke; beta: Exp., Henke)
into one row and marks the structure unchecked: the columns were compared with the
table's image (2026-12-20) and are, in order, energy, wavelength, delta Exp., delta
Henke, beta Exp., beta Henke; every cell agrees with the image (TC-1175).
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Sinha_2016_OpticalConstantsOffstoichiometric"
HEADER = ["Energy (eV)", "Wavelength (nm)", "Exp.", "δHenke", "Exp.", "βHenke"]
FILES = {
    "delta": "Al2O3_amorphous/sinha_2016__delta_Al2O3.csv",
    "beta": "Al2O3_amorphous/sinha_2016__k_Al2O3.csv",
}


def _rows() -> list[tuple[str, str, str]]:
    """Return ``(E, delta, beta)`` as printed, in the table's order."""
    cells = archive_table(DIRECTORY, "tbl_I", label="Table I", structure_checked=True)
    if cells[0] != HEADER:
        msg = f"{DIRECTORY}: Table I's header is {cells[0]}, not {HEADER}"
        raise ValueError(msg)
    return [(number(row[0]), number(row[2]), number(row[4])) for row in cells[1:]]


def extract() -> dict[str, list[Point]]:
    """Return the two data files' points."""
    rows = _rows()
    return {
        FILES["delta"]: [Point(row=e, x=e, value=d, printed=d) for e, d, _ in rows],
        FILES["beta"]: [Point(row=e, x=e, value=b, printed=b) for e, _, b in rows],
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
