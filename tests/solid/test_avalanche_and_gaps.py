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
