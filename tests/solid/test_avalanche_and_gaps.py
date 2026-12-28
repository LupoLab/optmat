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


def test_xu_avalanche_coefficients_are_fits_and_the_gaps_are_not_measurements():
    fits = {"YAG": 0.7, "SiO2_quartz": 1.4, "SiO2": 6.0}
    for material, expected in fits.items():
        d = _catalogue.dataset(f"xu_2007/avalanche_{material}")
        assert d.scaled_values() == pytest.approx([expected], rel=1e-12, abs=0.0)
        assert "R_II = sigma I" in d.parameters["definition"]
        assert d.parameters["technique"].startswith("fit")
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
    assert linear / _value("hu_2022/sigma6_circular") == pytest.approx(
        2.0, rel=1e-12, abs=0.0
    )
    assert _value("hu_2022/avalanche_linear") == _value("hu_2022/avalanche_circular")


def test_hrabovsky_yag_formula_gives_the_printed_index():
    (formula,) = sources()["hrabovsky_2021"].formulas
    c = {k: float(v) for k, v in formula["coefficients"].items()}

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


def test_grojo_gap_gives_the_printed_photon_numbers():
    # "the multiphoton order varies from 9 to 16" from 1200 to 2200 nm in silica.
    gap = _value("grojo_2013/band_gap_SiO2")
    photon = [1239.84198 / nm for nm in (1200.0, 2200.0)]  # eV
    assert [math.ceil(gap / e) for e in photon] == [9, 16]
    for d in sources()["grojo_2013"].datasets:
        if d.quantity == "band_gap":
            assert (d.use, d.parameters["assumed"]) == ("check", True)
