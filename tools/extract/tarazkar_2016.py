# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Tarazkar, Romanov & Levis (2016): static n2 of the noble gases and their ions.

Table II (``tbl_53f14a8f3c08``, CSV; image checked, every cell agrees): n2 in 10^-9
cm^2/TW for He, Ne, Ar, Kr and their ions, in the static limit and at a species-specific
shortest wavelength, lambda_min, "about 100 nm above the two-photon absorption
resonance" (the caption, p. 9), which the paper does not state numerically. The neutral atoms'
static column is written, and for the ions of helium, neon and argon (materials since
TC-440 and TC-1100; OEP 11, phase 5) both columns, the second with the wavelength
``not stated``. The ions of krypton are not written (OEP 11, Q9). The image prints the
negative values with a dash, the CSV with a hyphen.
"""

import re

from _library import Point, number, table, write

DIRECTORY = "Tarazkar_2016_NonlinearOpticalResponses"
TABLE_II = "tbl_53f14a8f3c08"
NEUTRALS = ("He", "Ne", "Ar", "Kr")
_ION = re.compile(r"^(He|Ne|Ar)(\d)\+$")


def _material(label: str) -> str | None:
    """Return the material of an ion's row ("Ar2+" is Ar+2, "Ar1+" Ar+), or None."""
    match = _ION.match(label)
    if match is None:
        return None
    gas, charge = match.group(1), int(match.group(2))
    return f"{gas}+" if charge == 1 else f"{gas}+{charge}"


def extract() -> dict[str, list[Point]]:
    """Return the static n2 of each neutral atom, and both columns of each ion."""
    grid = table(DIRECTORY, TABLE_II)
    files: dict[str, list[Point]] = {}
    for cells in grid[1:]:
        printed = " | ".join(cells)
        if cells[0] in NEUTRALS:
            files[f"{cells[0]}/tarazkar_2016__n2_static_{cells[0]}.csv"] = [
                Point(cells[0], "inf", number(cells[1]), "", printed)
            ]
            continue
        ion = _material(cells[0])
        if ion is None:
            continue
        files[f"{ion}/tarazkar_2016__n2_static_{ion}.csv"] = [
            Point(cells[0], "inf", number(cells[1]), "", printed)
        ]
        files[f"{ion}/tarazkar_2016__n2_lambda_min_{ion}.csv"] = [
            Point(cells[0], "not stated", number(cells[2]), "", printed)
        ]
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
