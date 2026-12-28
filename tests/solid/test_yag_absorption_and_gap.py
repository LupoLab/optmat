# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""YAG's multiphoton absorption, collision time and absorption edge.

TC-1207 to TC-1210. Each check compares curated values with another number that the same
or another paper prints, or pins what the register says a value is and is not. The
extraction is reproduced in the library lane (``tests/test_extraction.py``).
"""

import math
from collections.abc import Mapping

import pytest

from optmat._catalogue import dataset, source
from optmat.constants import E_CHARGE, HBAR, C

BOLTZMANN_EV = 8.617333262e-5  # eV/K (exact in the SI, to these digits)
PHOTON_EV = 2 * math.pi * HBAR * C / 800e-9 / E_CHARGE  # 1.55 eV


def _value(key: str) -> float:
    """Return the one value of a dataset, in its unit."""
    (value,) = dataset(key).scaled_values()
    return float(value)


def _transmittance(beta: float, energy: float) -> float:
    """Return Okhrimchuk et al.'s Eq. (2) for YAG, K = 5, T_0 = 1 (cm, W, s, J)."""
    order, waist, wavelength, index = 5, 0.6e-4, 0.8e-4, 1.82
    tau_p = 115e-15 / math.sqrt(2 * math.log(2))  # half width at 1/e^2
    mu = math.pi * 5 / 16
    a = (
        beta
        * (2 / math.pi) ** (1.5 * (order - 1))
        * (math.pi * mu * index / (order**1.5 * wavelength * tau_p ** (order - 1)))
        / waist ** (2 * (order - 2))
    )
    return (1 + (order - 1) * a * energy ** (order - 1)) ** (-1 / (order - 1))


def _urbach(energy_ev: float, temperature_k: float) -> float:
    """Return Tomiki et al.'s absorption constant (cm^-1), Eqs. (1)-(3)."""
    (formula,) = source("tomiki_1989").formulas
    printed = formula["coefficients"]
    assert isinstance(printed, Mapping)
    a0, e0, sigma0, phonon = (
        float(str(printed[name]).split()[0])
        for name in ("A_0", "E_0", "sigma_s0", "hbar_omega")
    )
    kt = BOLTZMANN_EV * temperature_k
    x = phonon * 1e-3 / (2 * kt)
    return a0 * math.exp(-sigma0 * math.tanh(x) / x * (e0 - energy_ev) / kt)


@pytest.mark.parametrize(
    "name",
    ["beta5_YAG", "beta5_SiO2", "beta6_SiO2", "beta3_BK7", "beta4_BK7", "beta5_BK7"],
)
def test_okhrimchuks_units_are_those_of_an_absorption_coefficient(name):
    # dI/dz = -beta_K I^K: cm^(2K-3)/W^(K-1).
    found = dataset(f"okhrimchuk_2009/{name}")
    order = found.parameters["photons"]
    assert isinstance(order, int)
    assert found.unit == f"cm{2 * order - 3}/W{order - 1}"
    assert found.quantity == "multiphoton_absorption_coefficient"


def test_only_yags_order_is_settled():
    # Silica fits K = 5 and 6, BK7 K = 3, 4 and 5: alternatives, never added.
    record = source("okhrimchuk_2009")
    primary = {
        d.id
        for d in record.datasets
        if d.quantity == "multiphoton_absorption_coefficient" and d.use == "primary"
    }
    assert primary == {"beta5_YAG"}
    # The analytical and the numerical fit, 3.1e-51 and 3e-51: one printed digit.
    assert _value("okhrimchuk_2009/beta5_YAG") == pytest.approx(
        _value("okhrimchuk_2009/beta5_numerical_YAG"), rel=0.05, abs=0.0
    )


def test_okhrimchuks_formula_gives_the_registers_transmittances():
    beta = _value("okhrimchuk_2009/beta5_YAG")
    # The register's three digits (TC-1207), with the incident energy and with what the
    # entrance face lets through; the curve drawn in Fig. 2(c) ends near 0.755.
    inside = 1 - ((1.82 - 1) / (1.82 + 1)) ** 2
    assert _transmittance(beta, 40e-9) == pytest.approx(0.702, rel=0.0, abs=5e-4)
    assert _transmittance(beta, 40e-9 * inside) == pytest.approx(
        0.748, rel=0.0, abs=5e-4
    )


@pytest.mark.parametrize("name", ["YAG", "YAG_Nd", "SiO2", "BK7"])
def test_threshold_intensities_are_about_half_the_gaussian_peak(name):
    energy = dataset(f"okhrimchuk_2009/threshold_energy_{name}").scaled_values()[0]
    peak_power = energy * 1e-9 * 2 * math.sqrt(math.log(2) / math.pi) / 115e-15
    peak = 2 * peak_power / (math.pi * 0.6e-4**2)  # W/cm2
    ratio = _value(f"okhrimchuk_2009/threshold_intensity_{name}") / peak
    # 0.545 to 0.566, the energies and intensities being printed to about 2 %.
    assert ratio == pytest.approx(0.555, rel=0.0, abs=0.02)


def test_doped_crystals_say_so():
    dopants = {
        d.id: d.parameters.get("dopant")
        for d in source("okhrimchuk_2009").datasets
        if d.material == "YAG"
    }
    assert {name for name, dopant in dopants.items() if dopant} == {
        "threshold_energy_YAG_Nd",
        "threshold_intensity_YAG_Nd",
        "threshold_energy_YAG_Cr",
    }


def test_the_urbach_rule_meets_an_independent_measurement():
    # Slack et al. (1969) measured 1e3 cm^-1 at 6.73 eV and 300 K. The rule gives 1.02e3
    # at its own 292 K and 1.13e3 at 300 K; the edge is steep (0.01 eV is a fifth), so
    # their energy, printed to 0.01 eV, allows 20 %.
    assert _urbach(6.73, 292.0) == pytest.approx(1.0e3, rel=0.2, abs=0.0)
    assert _urbach(6.73, 300.0) == pytest.approx(1.0e3, rel=0.2, abs=0.0)


def test_the_gap_that_simulations_assume_lies_on_the_tail_below_the_exciton():
    assumed = _value("silva_2012/model_band_gap")
    assert assumed == _value("cheng_2018/model_band_gap")
    assert _urbach(assumed, 292.0) == pytest.approx(13.1, rel=0.01, abs=0.0)  # TC-1210
    exciton = dataset("tomiki_1993/exciton")
    assert exciton.parameters["kind"] == "exciton"
    assert assumed < float(exciton.scaled_values()[0])
    # Four photons at 800 nm reach neither, five both.
    for energy in (assumed, _value("tomiki_1993/exciton")):
        assert math.ceil(energy / PHOTON_EV) == 5


def test_yags_exciton_and_tail_energies_agree():
    # 7.012 (fitted), about 7.0 and 7.00 eV: within the last digit of the second.
    energies = [
        _value(f"tomiki_{name}")
        for name in ("1989/urbach_energy", "1989/exciton", "1993/exciton")
    ]
    assert energies == pytest.approx([7.0] * 3, rel=0.0, abs=0.05)


def test_a_calculated_gap_is_not_a_dataset():
    record = source("xu_1999")
    assert record.kind == "theory"
    assert not record.datasets
