# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Avalanche coefficients, damage thresholds and gaps of YAG, silica, quartz and KDP.

The curated values against what can be recomputed from them (TC-1200 to TC-1205).
"""

import math

import numpy as np
import pytest

from optmat import _catalogue
from optmat.constants import E_CHARGE, EPS0, M_E, C
from optmat.datasets import sources


def _value(dataset_id: str) -> float:
    """Return a dataset's single value, in its own unit."""
    (value,) = _catalogue.dataset(dataset_id).scaled_values()
    return float(value)


def test_xu_yag_threshold_agrees_with_the_printed_keldysh_parameters():
    # The table's row gamma, printed but not curated. gamma goes as 1/sqrt(intensity),
    # so as sqrt(tau/F_th). Each gamma is rounded to 0.005 in at least 1.72 (0.3 %) and
    # F_th to 0.005 in 3.01 (0.1 % in the root): 0.4 % about a common constant.
    gamma = np.array([1.72, 2.16, 2.66, 2.83, 3.31, 3.22, 3.59, 3.58])
    d = _catalogue.dataset("xu_2007/damage_YAG")
    constant = gamma / np.sqrt(d.abscissa_values() * 1e15 / d.scaled_values())
    assert constant == pytest.approx(constant.mean(), rel=4e-3, abs=0.0)
    assert d.parameters["site"] == "surface"
    assert d.parameters["shots"] == 1
    assert d.uncertainty.relative == pytest.approx(0.15, rel=1e-12, abs=0.0)


def test_xu_quartz_thresholds_are_the_printed_ends_of_the_range():
    # "grows from 3.7 to 15.2 J/cm2, when the pulse width increases from 70 to 912 fs"
    d = _catalogue.dataset("xu_2007/damage_SiO2_quartz")
    assert d.abscissa_values() == pytest.approx([70e-15, 912e-15], rel=1e-12, abs=0.0)
    assert d.scaled_values() == pytest.approx([3.7, 15.2], rel=1e-12, abs=0.0)
    assert d.uncertainty.relative == pytest.approx(0.15, rel=1e-12, abs=0.0)


def test_xu_avalanche_coefficients_are_fits_and_the_gaps_are_not_measurements():
    fits = {"YAG": 0.7, "SiO2_quartz": 1.4, "SiO2": 6.0}
    for material, expected in fits.items():
        d = _catalogue.dataset(f"xu_2007/avalanche_{material}")
        assert d.scaled_values() == pytest.approx([expected], rel=1e-12, abs=0.0)
        assert "R_II = sigma I" in str(d.parameters["definition"])
        assert str(d.parameters["technique"]).startswith("fit")
    for material in ("YAG", "SiO2"):
        d = _catalogue.dataset(f"xu_2007/model_band_gap_{material}")
        assert (d.use, d.parameters["assumed"]) == ("check", True)


def test_hu_six_photon_coefficient_is_the_text_s_not_the_caption_s():
    # The caption of Fig. 2 prints 4e-13. At 12 TW/cm2, where absorption sets in, the
    # density made in 50 fs must be of the order Fig. 2(b) plots (above 1e18 cm^-3)
    # and below silica's 2e22 formula units per cm3.
    linear = _value("hu_2022/sigma6_linear")
    density = linear * 12.0**6 * 0.05
    assert 1e18 < density < 2e22


@pytest.mark.parametrize(
    ("dataset", "printed", "unit"),
    [
        ("avalanche_linear", 4.0, "cm2/J"),
        ("avalanche_circular", 4.0, "cm2/J"),
        ("sigma6_linear", 4e13, "cm-3 ps-1 (cm2/TW)6"),
        ("sigma6_circular", 2e13, "cm-3 ps-1 (cm2/TW)6"),
    ],
)
def test_hu_coefficients_are_as_printed(dataset, printed, unit):
    d = _catalogue.dataset(f"hu_2022/{dataset}")
    assert d.unit == unit
    assert d.scaled_values() == pytest.approx([printed], rel=1e-12, abs=0.0)


def test_hrabovsky_yag_formula_gives_the_printed_index():
    (formula,) = sources()["hrabovsky_2021"].formulas
    coefficients = formula["coefficients"]
    assert isinstance(coefficients, dict)
    c = {str(k): float(v) for k, v in coefficients.items()}

    def index(um: float) -> float:
        oscillator = c["A_E"] * um**2 / (um**2 - c["B_E"] ** 2)
        return math.sqrt(c["eps_inf"] + oscillator - c["C_E"] * um**2)

    # Printed "n ~ 2.142" at 193 nm; the formula gives 2.1412, one in its last digit.
    assert index(0.193) == pytest.approx(2.142, rel=0.0, abs=1e-3)
    # The gap is quoted from other papers, so the record has no dataset.
    assert not sources()["hrabovsky_2021"].datasets


def test_grojo_absorption_threshold_is_not_a_damage_threshold():
    d = _catalogue.dataset("grojo_2013/absorption_threshold_SiO2")
    assert d.quantity == "nonlinear_absorption_threshold_intensity"
    assert d.scaled_values() == pytest.approx([2e13], rel=1e-12, abs=0.0)
    assert "damage_threshold_intensity" not in {
        s.quantity for s in sources()["grojo_2013"].datasets
    }


@pytest.mark.parametrize(
    ("material", "printed"),
    [
        ("CaF2", 11.8),
        ("SiO2", 9.0),
        ("KBr", 7.6),
        ("ZnS", 3.6),
        ("ZnSe", 2.7),
        ("Si", 1.1),
    ],
)
def test_grojo_gaps_are_as_printed(material, printed):
    gap = _value(f"grojo_2013/band_gap_{material}")  # eV
    assert gap == pytest.approx(printed, rel=1e-12, abs=0.0)


def test_grojo_gap_gives_the_printed_photon_numbers():
    # "the multiphoton order varies from 9 to 16" from 1200 to 2200 nm in silica.
    gap = _value("grojo_2013/band_gap_SiO2")
    photon = [1239.84198 / nm for nm in (1200.0, 2200.0)]  # eV
    assert [math.ceil(gap / e) for e in photon] == [9, 16]
    for d in sources()["grojo_2013"].datasets:
        if d.quantity == "band_gap":
            assert (d.use, d.parameters["assumed"]) == ("check", True)


def _drude_cross_section(tau: float, index: float, wavelength: float) -> float:
    """Return the inverse-bremsstrahlung cross section (m2) of a free electron."""
    omega_tau = 2 * math.pi * C / wavelength * tau
    return E_CHARGE**2 * tau / (M_E * index * EPS0 * C * (1 + omega_tau**2))


def test_galinis_cross_section_is_the_drude_value_of_the_collision_time():
    sigma = _value("galinis_2015/model_avalanche_cross_section")
    tau = _value("galinis_2015/model_collision_time") * 1e-15
    index = _value("galinis_2015/model_refractive_index")
    # 5.6e-22 printed; 5.91e-22 with the printed index 1.74 (5.3 % low) and 5.67e-22
    # with YAG's index 1.815 (1.2 % low, the digits dropped): TC-1204.
    assert sigma / _drude_cross_section(tau, index, 1055e-9) == pytest.approx(
        0.947, rel=0.0, abs=2e-3
    )
    assert sigma / _drude_cross_section(tau, 1.815, 1055e-9) == pytest.approx(
        0.988, rel=0.0, abs=2e-3
    )


@pytest.mark.parametrize(
    ("dataset", "printed", "unit"),
    [
        ("model_n2", 6.5e-16, "cm2/W"),
        ("model_molecule_density", 2.1e22, "cm-3"),
        ("model_band_gap", 6.5, "eV"),
        ("model_recombination_time", 1.0, "ps"),
    ],
)
def test_galinis_inputs_are_as_printed(dataset, printed, unit):
    d = _catalogue.dataset(f"galinis_2015/{dataset}")
    assert d.unit == unit
    assert d.scaled_values() == pytest.approx([printed], rel=1e-12, abs=0.0)


def test_every_galinis_value_is_an_assumed_input():
    for d in sources()["galinis_2015"].datasets:
        assert (d.use, d.parameters["assumed"]) == ("check", True)


def test_rolle_silica_cross_section_is_the_drude_value():
    sigma = _value("rolle_2014/model_avalanche_cross_section_SiO2") * 1e-4  # cm2 to m2
    tau = _value("rolle_2014/model_collision_time_SiO2") * 1e-15
    index = _value("rolle_2014/model_refractive_index_SiO2")
    # Three printed digits, 6.57e-19 cm2; computed 6.58e-19.
    assert _drude_cross_section(tau, index, 800e-9) == pytest.approx(
        sigma, rel=3e-3, abs=0.0
    )


@pytest.mark.parametrize("material", ["SiO2", "KDP"])
def test_rolle_critical_powers_follow_from_n0_and_n2(material):
    n0 = _value(f"rolle_2014/model_refractive_index_{material}")
    n2 = _value(f"rolle_2014/model_n2_{material}")  # cm2/W
    power = (800e-7) ** 2 / (2 * math.pi * n0 * n2) * 1e-6  # MW
    # Printed to 0.01 MW: half a unit of the last digit.
    assert power == pytest.approx(
        _value(f"rolle_2014/critical_power_{material}"), rel=0.0, abs=5e-3
    )


def test_rolle_kdp_rates_are_the_five_photon_channel_s():
    sigma5 = _catalogue.dataset("rolle_2014/model_sigma5_KDP")
    assert sigma5.scaled_values() == pytest.approx([1.0e-59], rel=1e-12, abs=0.0)
    gap = _value("rolle_2014/model_band_gap_KDP")
    assert sigma5.parameters["photons"] == math.ceil(gap / (1239.84198 / 800.0))
    tau = _value("rolle_2014/model_recombination_time_KDP")
    assert tau == pytest.approx(9000.0, rel=1e-12, abs=0.0)


def test_rolle_kdp_values_from_others_data_are_not_marked_assumed():
    # sigma_5 and tau_rec are fitted, tau_c is estimated (p. 3); the other inputs are
    # taken as given. The critical powers follow from n0 and n2.
    derived = {"model_sigma5_KDP", "model_recombination_time_KDP"}
    derived |= {"model_collision_time_KDP"}
    for d in sources()["rolle_2014"].datasets:
        assert d.use == "check"
        own = d.id.rpartition("/")[2] in derived
        if own:
            assert "Duchateau et al. (2011)" in str(d.parameters["technique"])
        expected = not own and d.quantity != "critical_power"
        assert d.parameters.get("assumed", False) is expected
