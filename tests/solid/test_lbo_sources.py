# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""LBO's curated values against what their own papers say (OEP 9)."""

import math

import numpy as np
import pytest

from optmat import _catalogue
from optmat.constants import C
from optmat.materials import material
from optmat.solid._crystal_records import _in_setting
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


# The second-order coefficients.


def close(expected):
    """Match to rounding, for numbers of order one (pm/V, or a ratio)."""
    return pytest.approx(expected, rel=1e-12, abs=1e-12)


def printed(key):
    """Return a dataset's value and uncertainty, in its own unit."""
    d = _catalogue.dataset(key)
    (value,), (sigma,) = d.scaled_values(), d.standard_uncertainty()
    return float(value), float(sigma)


@pytest.mark.parametrize(
    ("key", "value", "sigma"),
    [
        ("shoji_1997/d36_kdp", 0.39, None),  # p. 2279
        ("shoji_1997/d11_quartz", 0.30, None),  # p. 2279
        ("zhang_2007/d31_ratio", 2.467, 0.052),  # Eq. 5, p. 2881
        ("zhang_2007/d32_ratio", 2.672, 0.168),
        ("zhang_2007/d33_ratio", 0.156, 0.001),
        ("lin_1990/d31_ratio", 2.51, 2.51 * 0.09),  # abstract, p. 634
        ("lin_1990/d32_ratio", 2.69, 2.69 * 0.12),
        ("lin_1990/d33_ratio", 0.15, 0.15 * 0.10),
        ("lin_1990/d15_ratio", 2.30, 2.30 * 0.22),
        ("lin_1990/d24_ratio", 2.52, 2.52 * 0.20),
        ("velsko_1991/d32_shg", 0.83, 0.06),  # Table VIIIb, p. 2189
        ("velsko_1991/d32_thg", 0.85, 0.05),
        ("velsko_1991/d15_shg", 0.71, 0.05),
        ("velsko_1991/d15_thg", 0.76, 0.05),
        ("velsko_1991/deff_shg_I", 0.82, 0.06),  # Table VIIIa, p. 2189
        ("velsko_1991/deff_shg_II", 0.68, 0.05),
        ("velsko_1991/deff_thg_I", 0.67, 0.04),
        ("velsko_1991/deff_thg_II", 0.55, 0.03),
        ("alford_2001/d23", 1.04, 0.08),  # p. 532
        ("eckardt_1990/d36", 0.38, 0.038),  # pp. 922, 930
        ("jerphagnon_1970/d36_ratio", 1.30, 0.06),  # p. 1742
        ("eimerl_1987b/d36", 0.39, 0.01),  # Eq. 5, p. 111
    ],
)
def test_the_coefficients_are_as_printed(key, value, sigma):
    found, uncertainty = printed(key)
    assert found == close(value)
    if sigma is None:
        assert math.isnan(uncertainty)
    else:
        assert uncertainty == close(sigma)
    assert _catalogue.dataset(key).parameters.get("sign", "unknown") == "unknown"


LBO_COEFFICIENTS = {
    "zhang_2007/d31_ratio": "d31",
    "zhang_2007/d32_ratio": "d32",
    "zhang_2007/d33_ratio": "d33",
    "lin_1990/d31_ratio": "d31",
    "lin_1990/d32_ratio": "d32",
    "lin_1990/d33_ratio": "d33",
    "lin_1990/d15_ratio": "d15",
    "lin_1990/d24_ratio": "d24",
    "velsko_1991/d32_shg": "d32",
    "velsko_1991/d15_shg": "d15",
    # His polar axis is y and his z is along b: d_yzz is the setting's d32.
    "alford_2001/d23": "d32",
}


@pytest.mark.parametrize(("key", "component"), LBO_COEFFICIENTS.items())
def test_each_frame_maps_to_the_settings_component(key, component):
    d = _catalogue.dataset(key)
    frame = _catalogue.source(d.source).frames[str(d.parameters["frame"])]
    found, _ = _in_setting(str(d.parameters["component"]), frame, "mm2")
    assert found == component


@pytest.mark.parametrize(
    ("component", "table"), [("d31", 0.96), ("d32", 1.04), ("d33", 0.06)]
)
def test_zhangs_ratios_round_to_his_table(component, table):
    # Table 1, p. 2881, with d36(KDP) = 0.39 pm/V.
    assert round(0.39 * printed(f"zhang_2007/{component}_ratio")[0], 2) == table


@pytest.mark.parametrize(
    ("plate", "component"),
    [
        ("deff_shg_I", "d32_shg"),
        ("deff_shg_II", "d15_shg"),
        ("deff_thg_I", "d32_thg"),
        ("deff_thg_II", "d15_thg"),
    ],
)
def test_velskos_coefficients_follow_from_the_plates(plate, component):
    # Eqs. 6a and 6b, p. 2188: d_eff = d sin(angle from the dielectric y).
    d = _catalogue.dataset(f"velsko_1991/{plate}")
    angle = math.radians(float(str(d.parameters["angle_deg"])))
    value, sigma = printed(f"velsko_1991/{component}")
    assert abs(printed(d.key)[0] / math.sin(angle) - value) < sigma


@pytest.mark.parametrize(
    ("dataset", "relative_to"),
    [
        ("lin_1990/d31_ratio", "d32"),
        ("lin_1990/d33_ratio", "d31"),
        ("velsko_1991/d15_shg", "d32"),
    ],
)
def test_the_measured_relative_signs(dataset, relative_to):
    parameters = _catalogue.dataset(dataset).parameters
    assert parameters["relative_to"] == relative_to
    assert parameters["relative_sign"] == "-"


# KDP's reference.


def test_kdps_reference_agrees_with_its_checks():
    reference, _ = printed("shoji_1997/d36_kdp")
    for key in ("eckardt_1990/d36", "eimerl_1987b/d36"):
        value, sigma = printed(key)
        assert abs(reference - value) <= sigma, key
    ratio, sigma = printed("jerphagnon_1970/d36_ratio")
    quartz, _ = printed("shoji_1997/d11_quartz")
    assert abs(reference / quartz - ratio) <= sigma


def test_shojis_own_ratios_give_a_slightly_smaller_reference():
    # TC-1217: 25.2 pm/V over 65.6 is 0.384, which the paper prints as 0.39.
    assert 25.2 / 65.6 == pytest.approx(0.384, abs=5e-4)
    assert 25.2 / 65.6 / printed("shoji_1997/d36_kdp")[0] == pytest.approx(
        0.985, abs=5e-4
    )


@pytest.mark.parametrize("component", ["d31", "d32", "d33"])
def test_lins_and_zhangs_ratios_agree(component):
    (a, sa), (b, sb) = (
        printed(f"{source}/{component}_ratio") for source in ("lin_1990", "zhang_2007")
    )
    assert abs(a - b) <= math.hypot(sa, sb)


def test_eimerls_bbo_is_below_shojis():
    # A registered disagreement (TC-1219): both on the scale of KDP's 0.39 pm/V, but
    # 1.6 +- 0.4 against 2.2 pm/V +- 5 %.
    value, sigma = printed("eimerl_1987/d11")
    d22 = _catalogue.dataset("shoji_1999/d22")
    (row,) = np.flatnonzero(np.isclose(d22.vacuum_wavelength(), 1064e-9, rtol=1e-6))
    shoji = float(d22.scaled_values()[row])
    combined = math.hypot(sigma, float(d22.standard_uncertainty()[row]))
    assert (shoji - value) / combined == pytest.approx(1.45, abs=0.01)
