# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extrapolate Wang et al.'s magnesium-like series to Ar6+: a check of its one value.

OEP 11, section 4.7: Ar6+ (3s2 1S) continues the magnesium-like series Al+, Si2+, P3+,
S4+ whose static polarizabilities Wang et al. (2021) computed by CCSD(T) (Table 3, the
row "Ours."; ``wang_2021``). Its one published value is Popmintchev et al.'s
:math:`\alpha_{zz}` at 270 nm, 2.21 a.u. (``popmintchev_2015``), which is the model
``single-value/Ar+6``; an extrapolation of the static values along the series to Z = 18
checks it. Cl5+ is not in the table.

No form of the dependence on Z is established for the series, so the script uses two
power laws, :math:`\alpha^{-1/3}` and :math:`\alpha^{-1/4}` as functions of Z (the
first for a series whose polarizability is dominated by a line within the shell, whose
energy grows as Z and strength falls as 1/Z; the second the hydrogen-like scaling of
OEP 11, equation (2)), each extended linearly through the last two members and
quadratically through the last three. The spread of the four is the check's
resolution. It prints each extrapolated static value, the band of the model at 270 nm
that it implies, and its ratio to the model's value. Nothing is written: the outcome is
recorded in the register (TC-1282), and the values of the series are not curated
(their ions are not materials of optmat).

Run with ``PAPER_LIBRARY`` set (the earlier library, from which ``wang_2021`` is
extracted):

    PAPER_LIBRARY=<path> uv run python tools/ion_series_extrapolation.py
"""

import importlib
import math
import sys
from pathlib import Path

import numpy as np

from optmat import _catalogue
from optmat.constants import AU_POLARIZABILITY, HBAR, C
from optmat.gas.ion_optics import single_value_models

# The magnesium-like ions of Table 3, the library's heading of each column, its part
# and the nuclear charge.
SERIES = {
    "Al+": ("tbl_eede931cbc2d", "Al^+", 13),
    "Si2+": ("tbl_eede931cbc2d", "Si^{2+}", 14),
    "P3+": ("tbl_0bf0dd86ab78", "P^{3+}", 15),
    "S4+": ("tbl_0bf0dd86ab78", "S^{4+}", 16),
}
TARGET_Z = 18


def ours(table_id: str, heading: str) -> float:
    """Return the CCSD(T) value ("Ours.") under a column heading of Table 3."""
    # The extraction script of wang_2021 reads the table's parts; it lives beside the
    # other extraction scripts, which import their helpers by bare name.
    sys.path.insert(0, str(Path(__file__).resolve().parent / "extract"))
    grid = importlib.import_module("wang_2021")._table_3_part(table_id)
    block = next(
        i for i, cells in enumerate(grid) if heading in (c.strip() for c in cells)
    )
    column = [c.strip() for c in grid[block]].index(heading)
    row = next(cells for cells in grid[block + 1 :] if cells[0].strip() == "Ours.")
    return float(row[column].replace(" ", ""))


def extrapolate(z: np.ndarray, alpha: np.ndarray, power: float, points: int) -> float:
    """Return alpha at TARGET_Z from alpha^-power as a polynomial in Z."""
    y = alpha[-points:] ** -power
    coefficients = np.polyfit(z[-points:], y, points - 1)
    return float(np.polyval(coefficients, TARGET_Z) ** (-1 / power))


def main() -> None:
    """Print the series, the four extrapolations and their comparison with 2.21."""
    z = np.array([charge for _, _, charge in SERIES.values()], dtype=float)
    alpha = np.array([ours(t, h) for t, h, _ in SERIES.values()])
    for name, value in zip(SERIES, alpha, strict=True):
        print(f"{name:5s} {value:g} a.u.")
    m = single_value_models()["single-value/Ar+6"]
    value = m.value / AU_POLARIZABILITY
    wavelength = m.wavelength_range[0]
    photon = 2 * math.pi * HBAR * C / wavelength
    factor = 1 / (1 - (photon / m.first_line) ** 2)
    measured = _catalogue.dataset("popmintchev_2015/alpha_zz_270nm_Ar+6")
    print(f"single-value/Ar+6: {value:g} a.u. ({measured.key}); 1/(1 - w^2/E1^2) =")
    print(f"  {factor:.4f} at {wavelength * 1e9:g} nm with E1 from NIST")
    for power in (1 / 3, 1 / 4):
        for points in (2, 3):
            static = extrapolate(z, alpha, power, points)
            # The band at 270 nm of that static value: below the first line the value
            # there lies between the static value and the static value times factor.
            print(
                f"alpha^-{power:.3g}, {'linear' if points == 2 else 'quadratic'}: "
                f"static {static:.3f} a.u., at 270 nm at most {static * factor:.3f}; "
                f"static / model {static / value:.3f}"
            )


if __name__ == "__main__":
    main()
