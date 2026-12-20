# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Henke et al.'s mirror tables against their small-angle equations (TC-1118, TC-1174).

Table III of Henke, Gullikson and Davis (1993) prints P(%) = 100 I/I_0 for unpolarized
light on an ideally smooth semi-infinite mirror, from Eqs. (54)-(57) (p. 193) with the
paper's scattering factors. The package holds the later revision of those factors
(``data/external/henke``, TC-88), so the printed tables are recomputed here from the
held files, at the printed density and with the atomic weight printed in Table I, and
the agreement asserted is the one measured (2026-12-19 for C, Al, Cu and Au;
2026-12-20 for Be, SiO2, Ni, Mo and Pt), region by region.
"""

import math
from typing import cast

import numpy as np
import pytest

from optmat import _catalogue
from optmat.constants import CLASSICAL_ELECTRON_RADIUS, E_CHARGE, HBAR, N_A, C
from optmat.datasets import DATA_DIRECTORY, Dataset

HENKE = DATA_DIRECTORY / "external" / "henke"
MATERIALS = ("C", "Al", "Cu", "Au", "Be", "SiO2", "Ni", "Mo", "Pt")

# Atoms per formula unit; the atomic weights are the dataset's parameters (Table I):
# atomic_weight for an element, atomic_weight_<element> for silica.
COMPOSITION = {"SiO2": {"Si": 1, "O": 2}}

# Rows the page prints as "0." (below the printed range), left out by the record.
ZEROS = {"Al": 2, "SiO2": 3}

# The line energies just below, at or just above an absorption edge of the mirror's own
# element, where the held files differ from the factors of 1993 (TC-1118): at C Kalpha
# Table I prints f1 = 1.08 for carbon and the files give 1.31; at Cu Lalpha it prints
# f1, f2 = 0.13, 12.91 for copper and the files give -11.6, 2.18; at Al L2,3 f2 = 0.48
# against 0.27. Recomputed with the printed factors, these rows agree to 0.4-3 %; with
# the files they differ by up to 59 % (C 277.0 eV, 50 mrad), 85 % (Cu 929.7 eV, 30 mrad)
# and 10.5 % (Al 72.4 eV, 400 mrad), so only a factor is asserted: printed and computed
# within a factor of 3 (the largest measured ratio is 2.46, C 277.0 eV, 50 mrad), which
# still fails a misread exponent or a cell in the wrong row.
EDGE_LINES = {
    "C": {"C Kalpha"},
    "Al": {"Al L2,3", "Al Kalpha"},
    "Cu": {"Ni Lalpha", "Cu Lalpha", "Zn Lalpha"},
    "Au": set(),
    # TC-1174, the edges printed on Table I's pages: beryllium's K edge is 111.5 eV
    # (Si L2,3 at 91.5 eV differs by 54 %, Be K by 2.9 %); molybdenum's M5, M4 at 227.9,
    # 231.1 eV (C Kalpha, 22 %), M3 at 394.0 eV (N Kalpha, 27 %), L3, L2 at 2520.2,
    # 2625.1 eV (Cl Kalpha, 2622.4 eV, 92 %); nickel's L3 at 852.7 eV (Ni Lalpha, 851.5
    # eV, a factor of 5.95: Table I prints f1, f2 = 5.41, 6.48, the files give -4.78,
    # 2.14). Recomputed with the printed factors, these rows agree to 0.66 % (Be,
    # Si L2,3), 0.30 % (Mo) and 0.11 % (Ni Lalpha). Silica and platinum have no row
    # so far from the files that a band cannot hold it.
    "Be": {"Si L2,3", "Be K"},
    "SiO2": set(),
    "Ni": {"Ni Lalpha"},
    "Mo": {"C Kalpha", "N Kalpha", "Cl Kalpha"},
    "Pt": set(),
}
EDGE_FACTOR = 3.0
# Nickel's Ni Lalpha row lies 1.2 eV below the L3 edge, where the files place the
# edge's dispersion differently from the factors of 1993 (above): the measured ratio
# reaches 5.95 (30 mrad), so a factor of 3 cannot hold it. Asserted for that row
# alone: within a factor of 8, which still fails a misread exponent (a factor of ten).
EDGE_FACTORS = {"Ni": 8.0}

# Away from those lines the measured largest differences are:
# - C, Al, Cu from 1 keV: half a unit of the printed last digit plus 0.10 % (C),
#   0.27 % (Al), 0.41 % (Cu); the largest relative difference is 0.54 % (Al, Sn
#   Kalpha, 200 mrad), against TC-385's 0.3 % with the printed factors. Gold from
#   14 keV: half a unit plus 0.37 %. Asserted: half a unit plus 0.5 %.
# - C, Al, Cu from 200 eV to 1 keV: 0.55 % (C), 0.81 % (Al), 1.49 % (Cu, C Kalpha,
#   200 mrad), at the large angles, where P ~ |delta + i beta|^2 / (4 theta^4) doubles
#   a relative change of the factors. Asserted: 2 %.
# - C, Al, Cu below 200 eV: 9.1 % (C, Al L2,3, 400 mrad; 0.15 % at 80 mrad and below),
#   1.6 % (Al), 2.6 % (Cu), growing with the angle. Asserted: 10 %, 2 %, 3 %.
# - gold from 5.4 to 14 keV: 1.42 % (Cr Kalpha, 15 mrad). Asserted: 2 %.
# - gold below 5.4 keV: 27.9 % (B Kalpha, 400 mrad), 27.7 % (Zr Lalpha, 30 mrad):
#   across gold's N and M edges the files differ from the factors of 1993 (Table I, at
#   Zr Lalpha: f1 45.01 printed, 49.10 in the files); recomputed with the printed
#   factors, the Zr Lalpha row agrees to 0.3 %. Asserted: 35 %.
# The five tables of TC-1174, with the printed density and Table I's atomic weights:
# - Be from 1 keV: half a unit plus 0.42 % (Ge Kalpha, 400 mrad); from 200 eV, 0.98 %
#   (N Kalpha, 80 mrad); below, 16.0 % (Al L2,3, 400 mrad), 10.0 % (Zr Mzeta, 200
#   mrad), across the K edge, where Table I's factors and the files differ (with the
#   printed factors the Zr Mzeta row agrees to 1.0 %). Asserted: settled, 2 %, 20 %.
# - SiO2 from 2 keV: half a unit plus 0.22 % (Sn Kalpha, 200 mrad); from 1 keV, 1.76 %
#   (Zn Lalpha, 30 mrad); from 200 eV, 6.56 % (O Kalpha, 50 mrad, below oxygen's K
#   edge at 543.1 eV; with the printed factors of Si and O, 0.26 %); below, 13.2 % (Be
#   K, 200 mrad, above silicon's L edges; with the printed factors, 1.6 %). Asserted:
#   settled, 2 %, 7 %, 15 %.
# - Ni from 1 keV: 1.13 % (Zn Lalpha, 400 mrad, 3 eV above the L1 edge at 1008.6 eV),
#   0.82 % (Cu Kalpha, 20 mrad), 0.79 % (Xe Kalpha, 400 mrad); below, 2.53 % (Co
#   Lalpha, 80 mrad; with the printed factors, 0.31 %), 2.40 % (B Kalpha, 400 mrad).
#   Asserted: 1.5 %, 3 %.
# - Mo from 3.6 keV: half a unit plus 0.43 % (Pd Kalpha, 5 mrad); from 1 keV, 2.92 %
#   (Zn Lalpha, 50 mrad), 1.83 % elsewhere (Al Kalpha, 30 mrad); below, 11.7 % (Cr
#   Lalpha, 80 mrad, above the M1 edge at 506.3 eV; with the printed factors, 0.48 %),
#   10.6 % (Si L2,3, 400 mrad). Asserted: settled, 3 %, 15 %.
# - Pt from 3.6 keV: 2.19 % (Mo Kalpha, 5 mrad), 1.2 % elsewhere; below, 21.9 % (Be
#   K, 400 mrad), 10.6 % (Cl Kalpha, 30 mrad, 23 eV below the M3 edge; with the printed
#   factors, 0.38 %): as for gold, across the N and M edges the files differ from the
#   factors of 1993 (with the printed factors, the Be K row agrees to 6.2 %). Asserted:
#   3 %, 25 %.
SETTLED_RELATIVE = 0.005
BANDS = {
    # material: (lowest energy of the band in eV, its relative bound, None for the
    # settled bound of half a unit of the last printed digit plus SETTLED_RELATIVE),
    # from the highest band down.
    "C": ((1000.0, None), (200.0, 0.02), (0.0, 0.10)),
    "Al": ((1000.0, None), (200.0, 0.02), (0.0, 0.02)),
    "Cu": ((1000.0, None), (200.0, 0.02), (0.0, 0.03)),
    "Au": ((14000.0, None), (5400.0, 0.02), (0.0, 0.35)),
    "Be": ((1000.0, None), (200.0, 0.02), (0.0, 0.20)),
    "SiO2": ((2000.0, None), (1000.0, 0.02), (200.0, 0.07), (0.0, 0.15)),
    "Ni": ((1000.0, 0.015), (0.0, 0.03)),
    "Mo": ((3600.0, None), (1000.0, 0.03), (0.0, 0.15)),
    "Pt": ((3600.0, 0.03), (0.0, 0.25)),
}

# The median relative difference over a whole table, measured: 0.054 % (C), 0.084 %
# (Al), 0.10 % (Cu), 0.68 % (Au); 0.070 % (Be), 0.20 % (SiO2), 0.11 % (Ni), 0.35 %
# (Mo), 0.62 % (Pt). A wrong density, atomic weight or unit would move every cell;
# asserted: 0.2 % (C, Al, Cu, Be, Ni), 0.5 % (SiO2) and 1 % (Au, Mo, Pt).
MEDIAN = {
    "C": 0.002, "Al": 0.002, "Cu": 0.002, "Au": 0.01,
    "Be": 0.002, "SiO2": 0.005, "Ni": 0.002, "Mo": 0.01, "Pt": 0.01,
}  # fmt: skip


def _mirror(material: str) -> Dataset:
    return _catalogue.dataset(f"henke_1993/reflectance_{material}")


def _factors(element: str, energy_ev: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return f1 (interpolated linearly in energy) and f2 (log-log) of the held file."""
    table = np.loadtxt(HENKE / f"{element.lower()}.nff", skiprows=1)
    energy, f1, f2 = table[:, 0], table[:, 1], table[:, 2]
    given = f1 > -9000  # CXRO writes -9999 where no f1 is given
    f1_at = np.interp(energy_ev, energy[given], f1[given])
    f2_at = np.exp(np.interp(np.log(energy_ev), np.log(energy), np.log(f2)))
    return f1_at, f2_at


def _recomputed(dataset: Dataset) -> np.ndarray:
    """Return the table recomputed from the held factors, a fraction per row."""
    energy = dataset.abscissa_values()  # eV, as printed
    theta = dataset.column_values("angle") * 1e-3
    # Formula units per m^3 from the printed density (g/cm^3) and atomic weights
    # (g/mol).
    parameters = dataset.parameters
    density = cast("float", parameters["mass_density_g_cm3"])
    composition = COMPOSITION.get(dataset.material, {dataset.material: 1})
    weights = {
        element: cast(
            "float",
            parameters[
                "atomic_weight" if len(composition) == 1 else f"atomic_weight_{element}"
            ],
        )
        for element in composition
    }
    weight = sum(count * weights[element] for element, count in composition.items())
    units = density * 1e6 / weight * N_A
    wavelength = 2 * math.pi * HBAR * C / (energy * E_CHARGE)
    # delta, beta = r_e lambda^2 sum_q N_q (f1q, f2q) / (2 pi): Eq. (3), p. 184, and
    # Eqs. (17)-(18), p. 187, for a compound (record notes).
    factor = CLASSICAL_ELECTRON_RADIUS * wavelength**2 * units / (2 * math.pi)
    f1 = np.zeros_like(energy)
    f2 = np.zeros_like(energy)
    for element, count in composition.items():
        g1, g2 = _factors(element, energy)
        f1 += count * g1
        f2 += count * g2
    delta, beta = factor * f1, factor * f2
    sine = np.sin(theta)
    a = sine**2 - 2 * delta
    rho2 = 0.5 * (a + np.sqrt(a**2 + 4 * beta**2))  # Eq. (56)
    rho = np.sqrt(rho2)
    sigma = (rho2 * (sine - rho) ** 2 + beta**2) / (rho2 * (sine + rho) ** 2 + beta**2)
    cc = np.cos(theta) / np.tan(theta)  # cos(theta) cot(theta) of Eq. (55)
    ratio = (rho2 * (rho - cc) ** 2 + beta**2) / (rho2 * (rho + cc) ** 2 + beta**2)
    return sigma * (1 + ratio) / 2  # Eq. (57)


def _half_unit(printed: str) -> float:
    """Return half a unit of a cell's last printed digit, in the cell's unit (%)."""
    mantissa, _, exponent = printed.lower().partition("e")
    decimals = len(mantissa.partition(".")[2])
    return 0.5 * 10.0 ** (int(exponent or 0) - decimals)


def _lines(dataset: Dataset) -> list[str]:
    return [row.rpartition("/")[0] for row in dataset.rows]


@pytest.mark.parametrize("material", MATERIALS)
def test_each_table_is_350_values_with_the_printed_angles(material):
    dataset = _mirror(material)
    # Aluminium's two and silica's three printed "0." cells are left out (TC-1118,
    # TC-1174).
    assert len(dataset.rows) == 350 - ZEROS.get(material, 0)
    assert set(dataset.columns["angle"]) == {
        "5", "10", "15", "20", "30", "50", "80", "125", "200", "400"
    }  # fmt: skip
    assert dataset.use == "check"
    assert dataset.parameters["polarization"] == "unpolarized"
    assert dataset.parameters["angle_from"] == "grazing"


@pytest.mark.parametrize("material", MATERIALS)
def test_the_reflectance_falls_with_the_angle_at_every_energy(material):
    # Every printed row falls with the grazing angle (checked on all nine tables); a
    # misread or misplaced cell would usually break it.
    dataset = _mirror(material)
    values = dataset.scaled_values()
    for line in dict.fromkeys(_lines(dataset)):
        at = [i for i, name in enumerate(_lines(dataset)) if name == line]
        assert np.all(np.diff(values[at]) < 0), line


@pytest.mark.parametrize("material", MATERIALS)
def test_the_tables_follow_from_the_held_factors(material):
    dataset = _mirror(material)
    printed = dataset.scaled_values()
    computed = _recomputed(dataset)
    energy = dataset.abscissa_values()
    lines = _lines(dataset)
    for i, row in enumerate(dataset.rows):
        if lines[i] in EDGE_LINES[material]:
            ratio = printed[i] / computed[i]
            factor = EDGE_FACTORS.get(material, EDGE_FACTOR)
            assert 1 / factor < ratio < factor, row
            continue
        lowest, bound = next(b for b in BANDS[material] if energy[i] >= b[0])
        difference = abs(printed[i] - computed[i])
        if bound is None:
            allowed = dataset.scale * _half_unit(dataset.values[i])
            allowed += SETTLED_RELATIVE * computed[i]
        else:
            allowed = bound * computed[i]
        assert difference <= allowed, (row, lowest, printed[i], computed[i])
    relative = np.abs(printed / computed - 1)
    assert np.median(relative) < MEDIAN[material]
