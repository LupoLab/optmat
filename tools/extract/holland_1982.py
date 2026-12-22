# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Holland et al. (1982), Table 1: the valence beta of Ar, Kr and Xe by level.

Table 1 (p. 333) prints, at 26 wavelengths from 950 to 500 A, the wavelength (A), the
photon energy (eV), and the asymmetry parameter of the valence photoelectrons that leave
the ion in each of its two fine-structure levels, beta_3/2 and beta_1/2, for argon,
krypton and xenon, each cell ``value±uncertainty``; a blank cell is a level not
measured there. Every cell is taken: six datasets, one per gas and level, each row at
the photon energy as printed, with the wavelength as printed in its own column.

The group library holds the table only as its HTML reading (no cells, structure
unchecked), read with :func:`_library.archive_html_table`. Every cell was compared with
the table's image (2026-12-22): the reading agrees with the image in every row and
column, blanks included. The image prints a speck above the first '1' of krypton's
beta_3/2 at 850 A ('0.11±0.11'), five pixels, clear of the digit: a printing mark, not
a character; the cell reads 0.11 (TC-1181).

The script checks that every printed energy is h c / lambda of its printed wavelength
to within the rounding of the energy (half a unit of its last digit) and of the
wavelength (half an angstrom), and that the two header rows are those of the image.
"""

import math

from _library import Point, archive_html_table, number, write

from optmat.constants import E_CHARGE, HBAR, C

DIRECTORY = "Holland_1982_AngularDistributionParameters"
TABLE = ("tbl_1", "Table 1")
HEADER = (
    [
        "Wave length (\N{LATIN CAPITAL LETTER A WITH RING ABOVE})",
        "Energy (eV)",
        "Argon",
        "Krypton",
        "Xenon",
    ],
    ["\\beta_{3/2}", "\\beta_{1/2}"] * 3,
)
# The data file of each column of beta, counted from the first column of beta.
FILES = (
    "Ar/holland_1982__ar_3p_2p32.csv",
    "Ar/holland_1982__ar_3p_2p12.csv",
    "Kr/holland_1982__kr_4p_2p32.csv",
    "Kr/holland_1982__kr_4p_2p12.csv",
    "Xe/holland_1982__xe_5p_2p32.csv",
    "Xe/holland_1982__xe_5p_2p12.csv",
)
HC_EV_ANGSTROM = 2 * math.pi * HBAR * C / E_CHARGE * 1e10
"""h c in eV A, from the package's CODATA constants."""


def _cell(text: str) -> tuple[str, str]:
    """Return the value and the uncertainty of a ``0.89±0.04`` cell, as printed."""
    value, _, sigma = text.replace(" ", "").partition("\N{PLUS-MINUS SIGN}")
    return number(value), number(sigma)


def _rows() -> list[list[str]]:
    """Return the table's data rows, after checking its header and its energies."""
    rows = archive_html_table(DIRECTORY, TABLE[0], label=TABLE[1], image_checked=True)
    if tuple(rows[:2]) != HEADER:
        msg = f"Table 1: unexpected header {rows[:2]}"
        raise ValueError(msg)
    data = rows[2:]
    for row in data:
        if len(row) != 2 + len(FILES):
            msg = f"Table 1: a row of {len(row)} cells, {row}"
            raise ValueError(msg)
        wavelength, energy = number(row[0]), number(row[1])
        # Half a unit of the energy's last printed digit, and the energy that half an
        # angstrom of the wavelength's rounding makes.
        decimals = len(energy.partition(".")[2])
        tolerance = (
            0.5 * 10.0**-decimals + HC_EV_ANGSTROM * 0.5 / float(wavelength) ** 2
        )
        if abs(HC_EV_ANGSTROM / float(wavelength) - float(energy)) > tolerance:
            msg = f"Table 1: {energy} eV is not h c / {wavelength} A"
            raise ValueError(msg)
    return data


def extract() -> dict[str, list[Point]]:
    """Return the six columns of beta, each at the energies where it is printed."""
    files: dict[str, list[Point]] = {name: [] for name in FILES}
    for row in _rows():
        wavelength, energy = number(row[0]), number(row[1])
        for name, cell in zip(FILES, row[2:], strict=True):
            if not cell:
                continue
            value, sigma = _cell(cell)
            files[name].append(
                Point(
                    row=energy,
                    x=energy,
                    value=value,
                    sigma=sigma,
                    printed=f"{wavelength} A | {energy} eV | {cell}",
                    extra={"wavelength": wavelength},
                )
            )
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
