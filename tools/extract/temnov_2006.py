# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Temnov et al. (2006) Table I: six-photon ionisation and breakdown.

Table I (p. 237403-3) prints, for sapphire and fused silica and for linear and circular
polarisation, the six-photon coefficient sigma_6 (s^-1 cm^9/W^6) and the threshold
intensity of surface breakdown (TW/cm^2).

- A sigma_6 cell is ``m \times 10^{-47 \pm 0.5}``: the mantissa is the value (the
  dataset's scale is 1e-47), and the uncertainty in the exponent, which a sigma cannot
  hold, stays in ``printed``.
- A threshold cell is ``I \pm dI``: the value and its sigma.

The library marks eight cells as unresolved: the four row labels and the four sigma_6
cells. Each was compared with the table's image and agrees (TC-1213).
"""

import re

from _library import Point, archive_table, number, write

DIRECTORY = "Temnov_2006_MultiphotonIonizationDielectrics"
WAVELENGTH_NM = "800"
HEADER = ["Physical quantity", "Sapphire", "Fused silica"]
MATERIALS = {1: "Al2O3", 2: "SiO2"}
ROWS = {
    1: ("sigma6_lin", r"\sigma_{6}^{\text{lin}} [s^{-1}cm^9/W^6]"),
    2: ("sigma6_circ", r"\sigma_{6}^{\text{circ}} [s^{-1}cm^9/W^6]"),
    3: ("threshold_lin", r"I_{\text{thr}}^{\text{lin}} [TW/cm^2]"),
    4: ("threshold_circ", r"I_{\text{thr}}^{\text{circ}} [TW/cm^2]"),
}
CHECKED = ((1, 0), (1, 1), (1, 2), (2, 0), (2, 1), (2, 2), (3, 0), (4, 0))

_SIGMA = re.compile(r"^([\d.]+) \\times 10\^\{-47 \\pm 0\.5\}$")
_THRESHOLD = re.compile(r"^([\d.]+) \\pm ([\d.]+)$")


def _point(name: str, cell: str) -> Point:
    """Return the point of one cell, refusing any form the table does not have."""
    pattern = _SIGMA if name.startswith("sigma6") else _THRESHOLD
    match = pattern.match(cell)
    if match is None:
        msg = f"{DIRECTORY}: unexpected {name} cell {cell!r}"
        raise ValueError(msg)
    value, *sigma = (number(part) for part in match.groups())
    return Point("1", WAVELENGTH_NM, value, sigma[0] if sigma else "", cell)


def extract() -> dict[str, list[Point]]:
    """Return the eight data files' points."""
    cells = archive_table(DIRECTORY, "tbl_I", label="Table I", checked=CHECKED)
    if cells[0] != HEADER:
        msg = f"{DIRECTORY}: Table I's header is {cells[0]}, not {HEADER}"
        raise ValueError(msg)
    files: dict[str, list[Point]] = {}
    for row, (name, label) in ROWS.items():
        if cells[row][0] != label:
            msg = f"{DIRECTORY}: row {row} is {cells[row][0]!r}, not {label!r}"
            raise ValueError(msg)
        for column, material in MATERIALS.items():
            files[f"{material}/temnov_2006__{name}_{material}.csv"] = [
                _point(name, cells[row][column])
            ]
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
