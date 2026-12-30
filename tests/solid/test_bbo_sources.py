# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""BBO's curated second-order values against what their own papers say (OEP 9)."""

import numpy as np
import pytest

from optmat import _catalogue
from optmat._axes import signed_axes
from optmat.exceptions import DataError
from optmat.solid._crystal_records import read_coefficients
from optmat.solid.point_groups import expand, transform
from optmat.solid.quadratic import Coefficient, QuadraticTensor


def curated(key):
    return _catalogue.dataset(key)


def printed(key):
    (value,) = curated(key).scaled_values()
    return float(value)


def tensor(**pm_per_v):
    """Return the 3m tensor d_ijk, in pm/V, of these coefficients."""
    coefficients = [
        Coefficient(name, "value", v * 1e-12, sign="convention", source="test")
        for name, v in ({"d33": 0.0, "d15": 0.0} | pm_per_v).items()
    ]
    named = QuadraticTensor("BBO", "test", "3m", tuple(coefficients))
    return expand(named.d) / 1e-12


def d_eff(d, theta, phi, waves):
    """Return e . d : a b, for ``waves`` a and b, each "o" or "e"; angles in degrees."""
    t, p = np.radians(theta), np.radians(phi)
    vectors = {
        "o": np.array([np.sin(p), -np.cos(p), 0.0]),
        "e": np.array([-np.cos(t) * np.cos(p), -np.cos(t) * np.sin(p), np.sin(t)]),
    }
    return np.einsum("i,ijk,j,k", vectors["e"], d, *(vectors[w] for w in waves))


DIRECTIONS = [
    (theta, phi) for theta in (23.0, 60.0) for phi in (0.0, 17.0, 90.0, 270.0)
]


def same(a, b):
    # Values of order 1 pm/V: rounding only.
    return np.allclose(a, b, rtol=0, atol=1e-12)


def test_shoji_reproduces_his_printed_effective_coefficients():
    # Table 2, p. 623: d31 neglected and theta + rho, at phi = 90 (type I) and 0 degrees
    # (type II). Columns: 0.532, 0.852, 1.064 and 1.313 um.
    d22 = curated("shoji_1999/d22").scaled_values()
    one = np.radians(np.add([47.48, 27.45, 22.88, 20.60], [4.84, 3.71, 3.20, 2.90]))
    two = np.radians(np.add([81.29, 39.44, 32.51, 29.04], [1.36, 4.32, 3.96, 3.67]))
    # Half of the last printed digit, and what the rounding of d22 (0.05 pm/V) adds.
    type_one, type_two = np.cos(one), np.cos(two) ** 2
    assert np.all(
        np.abs(d22 * type_one - [1.6, 2.0, 2.0, 1.7]) <= 0.05 + 0.05 * type_one
    )
    half_digit = np.array([0.005, 0.05, 0.05, 0.05])
    assert np.all(
        np.abs(d22 * type_two - [0.04, 1.2, 1.4, 1.3]) <= half_digit + 0.05 * type_two
    )


def test_shojis_ratios_give_his_rounded_values():
    # p. 622: 0.04, 0.04 and 0.03 pm/V for d33, d31 and d15.
    d22 = float(curated("shoji_1999/d22").scaled_values()[2])
    for name, value in {"d33": 0.04, "d31": 0.04, "d15": 0.03}.items():
        assert abs(printed(f"shoji_1999/{name}_ratio") * d22 - value) <= 0.005


def test_shoji_and_klein_label_the_setting():
    for source in ("shoji_1999", "klein_2003"):
        frame = _catalogue.source(source).frames["paper"]
        assert (frame.point_group, frame.setting) == ("3m", ("+X", "+Y", "+Z"))
    d = tensor(d22=2.2, d31=0.3)
    for theta, phi in DIRECTIONS:
        t, p = np.radians(theta), np.radians(phi)
        # Klein Eqs. 1 and 2, p. 164; Shoji's Table 2 without the walk-off.
        assert same(
            d_eff(d, theta, phi, "oo"),
            0.3 * np.sin(t) - 2.2 * np.cos(t) * np.sin(3 * p),
        )
        assert same(
            abs(d_eff(d, theta, phi, "oe")), abs(2.2 * np.cos(t) ** 2 * np.cos(3 * p))
        )


def test_kleins_yz_form_is_eq_1_at_the_azimuth_of_its_record():
    # p. 164 prints d31 sin(theta) + d22 cos(theta) for the YZ plane.
    parameters = curated("klein_2003/deff_I_YZ").parameters
    theta, phi = (float(str(parameters[k])) for k in ("theta_deg", "phi_deg"))
    t = np.radians(theta)
    form = 0.26 * np.sin(t) + 2.11 * np.cos(t)
    assert same(d_eff(tensor(d22=2.11, d31=0.26), theta, phi, "oo"), form)
    # The other cut is the same form with d31 reversed, up to the overall sign.
    other = d_eff(tensor(d22=2.11, d31=-0.26), theta, 270, "oo")
    assert same(-other, form)


def test_kleins_coefficients_follow_from_his_effective_ones():
    # pp. 165-166. The printed values are rounded to 0.01 pm/V.
    d22 = printed("klein_2003/deff_II_XZ") / np.cos(np.radians(32.56)) ** 2
    assert abs(d22 - printed("klein_2003/d22")) <= 0.005 + 0.005 / np.cos(0.568) ** 2
    d31 = printed("klein_2003/deff_I_XZ") / np.sin(np.radians(22.88))
    assert abs(d31 - printed("klein_2003/d31")) <= 0.005 + 0.005 / np.sin(0.399)
    # His two predictions for the YZ plane, for equal and for opposite signs.
    t = np.radians(22.88)
    a, b = printed("klein_2003/d31") * np.sin(t), printed("klein_2003/d22") * np.cos(t)
    assert abs(b + a - 2.04) <= 0.01
    assert abs(b - a - 1.84) <= 0.01


def test_eimerl_eq_18_and_eq_17_up_to_the_sign_of_d11():
    # His axes: the mirror normal to y (p. 1973), so his d11 is -d22 of the setting.
    frame = _catalogue.source("eimerl_1987").frames["paper"]
    to_source = signed_axes(frame.setting, "XYZ", "eimerl")
    d = transform(tensor(d22=-1.6, d31=0.3), to_source)
    assert same(d[0, 0, 0], 1.6)
    assert same(d[1, 1, 1], 0.0)
    for theta, phi in DIRECTIONS:
        t, p = np.radians(theta), np.radians(phi)
        eq_18 = 1.6 * np.cos(t) ** 2 * np.sin(3 * p)
        assert same(abs(d_eff(d, theta, phi, "oe")), abs(eq_18))
        # Eq. 17 prints d31 sin(theta) - d11 cos(theta) cos(3 phi). The tensor of his
        # frame gives a plus: the two agree with the sign of d11 reversed.
        ours = d_eff(d, theta, phi, "oo")
        assert same(ours, 0.3 * np.sin(t) + 1.6 * np.cos(t) * np.cos(3 * p))


@pytest.mark.parametrize(
    ("key", "values", "uncertainties"),
    [
        # Shoji et al. 1999, Table 2, p. 623, "accurate to +-5%" (p. 622).
        ("shoji_1999/d22", (2.6, 2.3, 2.2, 1.9), (0.13, 0.115, 0.11, 0.095)),
        ("shoji_1999/d33_ratio", (0.019,), None),
        ("shoji_1999/d31_ratio", (0.018,), None),
        ("shoji_1999/d15_ratio", (0.012,), None),
        # Klein et al. 2003, pp. 165-166.
        ("klein_2003/deff_II_XZ", (1.50,), (0.07,)),
        ("klein_2003/deff_I_YZ", (1.76,), (0.08,)),
        ("klein_2003/deff_I_XZ", (0.10,), (0.02,)),
        ("klein_2003/d22", (2.11,), (0.1,)),
        ("klein_2003/d31", (0.26,), (0.05,)),
        # Eimerl et al. 1987, Eqs. 14-16, p. 1976.
        ("eimerl_1987/d11", (1.6,), (0.4,)),
        ("eimerl_1987/d22_ratio", (0.05,), None),
        ("eimerl_1987/d31_ratio", (0.05,), None),
    ],
)
def test_the_records_hold_what_the_papers_print(key, values, uncertainties):
    dataset = curated(key)
    # Decimal numbers through one multiplication: rounding only.
    np.testing.assert_allclose(dataset.scaled_values(), values, rtol=1e-12, atol=0)
    stated = np.full(len(values), np.nan) if uncertainties is None else uncertainties
    np.testing.assert_allclose(
        dataset.standard_uncertainty(), stated, rtol=1e-12, atol=0
    )
    if "sign" in dataset.parameters:  # second-harmonic power gives none
        assert dataset.parameters["sign"] == "unknown"


def test_eimerls_bound_holds_for_shoji_and_not_for_klein():
    bound = printed("eimerl_1987/d31_ratio")
    assert curated("eimerl_1987/d31_ratio").parameters["bound"] == "upper"
    assert printed("shoji_1999/d31_ratio") < bound
    assert printed("klein_2003/d31") / printed("klein_2003/d22") > bound


def test_eimerls_scaled_value_agrees_with_shoji():
    # 1.6 +- 0.4 pm/V against 2.2 pm/V +- 5 %: 1.5 of his uncertainties.
    d11 = curated("eimerl_1987/d11")
    assert d11.parameters["reference_value"] == "0.39"
    difference = 2.2 - printed("eimerl_1987/d11")
    assert 1 < difference / float(d11.standard_uncertainty()[0]) < 2


@pytest.mark.parametrize("key", ["eimerl_1987/d22_ratio", "eimerl_1987/d31_ratio"])
def test_a_bound_is_never_a_value(key):
    entry = {"state": "value", "dataset": key, "wavelength_nm": 1064}
    entry |= {"sign": "convention", "sense": "+", "times": "d22"}
    with pytest.raises(DataError, match="gives only an upper bound"):
        read_coefficients("BBO", {"d31": entry})
