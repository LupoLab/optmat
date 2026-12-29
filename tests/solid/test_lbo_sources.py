# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""LBO's curated values against what their own papers say (OEP 9)."""

import math

import numpy as np
import pytest

from optmat.constants import C
from optmat.materials import material
from optmat.solid.models.registry import model


def test_lbo_is_a_biaxial_crystal_of_group_mm2():
    lbo = material("LiB3O5")
    assert lbo.id == "LBO"
    assert (lbo.optics, lbo.axes) == ("biaxial", ("x", "y", "z"))
    assert lbo.point_group == "mm2"
    assert material("KDP").point_group == "-42m"


@pytest.mark.parametrize(
    ("axis", "at_1064", "at_532"),
    [
        ("x", 1.564773065240475, 1.5785005105606058),
        ("y", 1.590430100020294, 1.6065016999903536),
        ("z", 1.605340244093362, 1.6216005357275785),
    ],
)
def test_kato_1994_indices_at_20_c(axis, at_1064, at_532):
    # Eq. 2 of Kato (1994), evaluated separately from this package.
    m = model(f"kato_1994/sellmeier_{axis}")
    n = np.real(m.refractive_index(np.array([1064.2e-9, 532.1e-9])))
    assert n == pytest.approx([at_1064, at_532], rel=1e-14, abs=1e-14)  # rounding


@pytest.mark.parametrize("axis", ["x", "y", "z"])
@pytest.mark.parametrize("wavelength", [266e-9, 532e-9, 1030e-9, 1908e-9])
def test_the_derivative_of_the_pole_form_matches_a_difference(axis, wavelength):
    # Fourth-order central difference with step 1e-4 omega: its truncation is below
    # 1e-10 relative away from the poles (at 0.11 um), and its rounding, 1e-16/1e-4
    # over a relative slope of 0.02 to 0.5, is below 1e-10.
    m = model(f"kato_1994/sellmeier_{axis}")
    omega = 2 * math.pi * C / wavelength
    h = 1e-4 * omega
    f = m.permittivity(
        2 * math.pi * C / (omega + h * np.array([-2.0, -1.0, 1.0, 2.0])), warn=False
    )
    numeric = (f[0] - 8 * f[1] + 8 * f[2] - f[3]) / (12 * h)
    exact = m.dpermittivity_domega(wavelength)
    assert abs(exact - numeric) <= 1e-9 * abs(exact)
