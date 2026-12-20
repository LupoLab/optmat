# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Henke, Gullikson & Davis (1993): mirror reflectivities of Table III.

Table III, "Specular Reflectivity for Mirrors" (pp. 306-336; explanation of tables p.
212), prints P(%) = 100 I(theta)/I_0 for unpolarized radiation and an ideally smooth
semi-infinite mirror, calculated with Eqs. (54)-(57) (p. 193) from the paper's atomic
scattering factors, at 10 grazing angles (5 to 400 mrad) and 35 line energies per
mirror. Nine of its ten mirrors, those of one element or of silica, whose
scattering factors the package holds (``data/external/henke``), are extracted, each
into one file of 350 values, with the mass density printed under the mirror's name
(headers checked on the page images); the aluminium oxide table (p. 309, TC-385) is
not:

- carbon, "Carbon (C)", rho = 2.00 gm/cm3, p. 307 (pdf p. 127), ``tbl_48a4e661770c``;
- aluminium, "Aluminum (Al)", rho = 2.70 gm/cm3, p. 308 (pdf p. 128),
  ``tbl_55b480c5451e``;
- copper, "Copper (Cu)", rho = 8.96 gm/cm3, p. 312 (pdf p. 132), ``tbl_601d97a07a4b``;
- gold, "Gold (Au)", rho = 19.30 gm/cm3, p. 315 (pdf p. 135), ``tbl_b3ac70806d22``;
- beryllium, "Beryllium (Be)", rho = 1.85 gm/cm3, p. 306 (pdf p. 126),
  ``tbl_0a093575cdcf``;
- silica, "Quartz (SiO2)", rho = 2.20 gm/cm3, p. 310 (pdf p. 130),
  ``tbl_54a15c06ece9`` (the density is silica glass's, so the material is ``SiO2``;
  TC-385);
- nickel, "Nickel (Ni)", rho = 8.90 gm/cm3, p. 311 (pdf p. 131), ``tbl_1ff27f0e2ae7``;
- molybdenum, "Molybdenum (Mo)", rho = 10.20 gm/cm3, p. 313 (pdf p. 133),
  ``tbl_aff5b19b4a05``;
- platinum, "Platinum (Pt)", rho = 21.40 gm/cm3, p. 314 (pdf p. 134),
  ``tbl_2657b6e7af52``.

All nine tables are JSON only. A row id is ``<line>/<angle>``: the printed line label
(element and transition, the Greek letters spelled out: ``Kalpha``, ``Lalpha``,
``Mzeta``; ``L2,3``) and the grazing angle in mrad, e.g. ``"Al L2,3/5"``. ``x`` is the
printed E(eV), the column ``angle`` the angle in mrad from the header, ``value`` the
printed percentage (the record's scale is 0.01) and ``printed`` the line, the energy
and the library's cell. The carbon and beryllium tables' 35 lines differ from the
others' (they have Mo Mzeta, Fe, Ge, Nb and Mo Lalpha and stop at Ge Kalpha, 9886.4
eV): as printed.

Every cell was compared with the page images (2026-12-19). The library reads the
transition alpha as "a" in the carbon and gold tables (the images print alpha). In the
aluminium table the left part of the leading digit of the 200 mrad column is faint
from the O Kalpha row down, and the library misreads three of those digits
(:data:`CORRECTIONS`). The aluminium table prints "0." at 400 mrad for Sn and Xe
Kalpha (on the page): kept as printed, and left out of the dataset by the record.

The beryllium, silica, nickel, molybdenum and platinum tables were compared cell by
cell with the page images (2026-12-20), and every cell agrees with the library's
reading: no correction. The leading digits of the beryllium and platinum tables' 200
mrad columns are faint (beryllium Al L2,3 60.8; platinum 48.5, 62.6, 62.6, 28.5 in the
first four rows), and the digits read are the ones the page shows. The silica table
prints "8.87F-5" at Ge Kalpha, 50 mrad (an F for the E of the exponent; the library
reads 8.87E-5, the only number it can mean, and the equations agree), and "0." at 400
mrad for Pd, Sn and Xe Kalpha: kept as printed, and left out of the dataset by the
record. Three rows are printed in italics (beryllium's Ca Kalpha, nickel's B Kalpha,
molybdenum's Zn Lalpha); their digits read as clearly as the others'.
"""

from _json_table import json_table
from _library import Point, number, write

DIRECTORY = "Henke_1993_RayInteractionsPhotoabsorption"
TABLES = {
    "C": "tbl_48a4e661770c",
    "Al": "tbl_55b480c5451e",
    "Cu": "tbl_601d97a07a4b",
    "Au": "tbl_b3ac70806d22",
    "Be": "tbl_0a093575cdcf",
    "SiO2": "tbl_54a15c06ece9",
    "Ni": "tbl_1ff27f0e2ae7",
    "Mo": "tbl_aff5b19b4a05",
    "Pt": "tbl_2657b6e7af52",
}
ANGLES = ("5", "10", "15", "20", "30", "50", "80", "125", "200", "400")
"""The grazing angles of every table's header, mrad."""
HEADER = ["Line", "", "E(eV)", *(f"{angle} mr" for angle in ANGLES)]
TRANSITIONS = {
    "L_{2,3}": "L2,3",
    "K": "K",
    "Mζ": "Mzeta",
    "Ka": "Kalpha",  # the library's reading of the printed alpha (C, Au, Be, SiO2, Mo)
    "K\N{GREEK SMALL LETTER ALPHA}": "Kalpha",
    "La": "Lalpha",
    "L\N{GREEK SMALL LETTER ALPHA}": "Lalpha",
}
"""The library's transition cells, and the row id's spelling of what is printed."""

CORRECTIONS = {
    # The aluminium table's 200 mrad column, rows Cl Kalpha, Cr Kalpha and Y Kalpha: the
    # left half of the leading digit is faint on the page and the library reads "3".
    # Cl: the visible right half is one smooth arc with a stroke at mid-height and no
    # notch, as the 9s of the table, unlike the notched 3s of the same column (3.40E-3,
    # 3.97E-4, 3.75E-6); Cr: a detached top bar over a lower bowl, the same glyph as the
    # column's 5.85E-5 and 5.52E-9; Y: the faint left sides of both bowls of an 8 show,
    # where the column's 3s show only the end strokes. Each corrected value is what Eqs.
    # (54)-(57) give with the held scattering factors to the printed digits (9.710e-5,
    # 5.306e-6, 8.685e-8), and the row's 200/400 mrad ratio becomes the 18.4 of its
    # neighbours (TC-1118).
    ("Al", "Cl Kalpha/200"): ("3.71E-5", "9.71E-5"),
    ("Al", "Cr Kalpha/200"): ("3.31E-6", "5.31E-6"),
    ("Al", "Y Kalpha/200"): ("3.68E-8", "8.68E-8"),
}
"""Library misreads, ``(material, row): (library cell, the cell the page prints)``."""


def mirror(material: str) -> list[Point]:
    """Return one mirror's 350 reflectivities, row by row and angle by angle."""
    grid = json_table(DIRECTORY, TABLES[material])
    if grid[0] != HEADER or len(grid) != 36:
        msg = f"{material}: unexpected Table III layout {grid[0]!r}, {len(grid)} rows"
        raise ValueError(msg)
    points = []
    for element, transition, energy, *cells in grid[1:]:
        line = f"{element} {TRANSITIONS[transition]}"
        for angle, cell in zip(ANGLES, cells, strict=True):
            row = f"{line}/{angle}"
            value = cell
            if (material, row) in CORRECTIONS:
                misread, value = CORRECTIONS[material, row]
                if cell != misread:
                    msg = f"{material} {row}: the library now reads {cell!r}"
                    raise ValueError(msg)
            printed = f"{element} {transition} | {energy} | {cell}"
            points.append(
                Point(row, number(energy), number(value), "", printed, {"angle": angle})
            )
    used = {row for (name, row) in CORRECTIONS if name == material}
    if not used <= {p.row for p in points}:
        msg = f"{material}: corrections for absent rows {sorted(used)}"
        raise ValueError(msg)
    return points


def extract() -> dict[str, list[Point]]:
    """Return the nine mirrors' reflectivities."""
    return {
        f"{material}/henke_1993__reflectance_{material}.csv": mirror(material)
        for material in TABLES
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
