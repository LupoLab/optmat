# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""LBO's noncritical phase-matching temperatures: the models, then measurements (OEP 9).

A process is written as the polarisation of its waves along the dielectric axes, ``zzy``
for type I along x and ``xyx`` for type II along z, and its two longer wavelengths.
"""

import math

import numpy as np
import pytest

from optmat import _catalogue
from optmat.solid.models.registry import model
from optmat.solid.models.thermo_optic import ThermoOpticModel

ZERO_C = 273.15


def mismatch(relation, process, first, second, kelvin):
    """Return n1/l1 + n2/l2 - n3/l3, 1/um, with 1/l3 = 1/l1 + 1/l2 (l in um)."""
    third = first * second / (first + second)
    terms = []
    for axis, wavelength in zip(process, (first, second, third), strict=True):
        m = model(f"{relation}/index_{axis}")
        assert isinstance(m, ThermoOpticModel)
        n = m.at_temperature(kelvin).refractive_index(np.array([wavelength * 1e-6]))
        terms.append(float(np.real(n[0])) / wavelength)
    return terms[0] + terms[1] - terms[2]


def matching_temperature(relation, process, first, second):
    """Return the phase-matching temperature, C.

    The mismatch is a polynomial in T, of degree 1 (Kato et al. 2018) or 2 (Kato 1994),
    so it is fixed by its values at two or three temperatures, all inside the
    relation's own range. The root may lie outside that range.
    """
    celsius = {"kato_2018": [20.0, 200.0], "kato_1994": [20.0, 170.0, 320.0]}[relation]
    # Centred and scaled, for the conditioning of the polynomial.
    x = (np.array(celsius) - 20.0) / 100.0
    y = [mismatch(relation, process, first, second, t + ZERO_C) for t in celsius]
    roots = np.roots(np.polyfit(x, y, len(x) - 1))
    roots = 20.0 + 100.0 * np.real(roots[np.isreal(roots)])
    distance = np.maximum(celsius[0] - roots, 0) + np.maximum(roots - celsius[-1], 0)
    return float(roots[np.argmin(distance)])


# The models against a separate evaluation of the printed equations, in C.
SEPARATE = {
    "kato_2018": [
        ("zzy", 1.46, 1.46, 45.784295),
        ("xyx", 1.342, 1.342, 38.971485),
        ("xyx", 1.3188, 1.3188, 43.014822),
        ("zzy", 1.3188, 1.3188, 2.981830),  # extrapolated, below 20 C
        ("xyx", 1.30, 1.30, 44.470835),
        ("zzy", 1.252, 1.252, 7.904523),  # extrapolated
        ("zzy", 1.206, 1.206, 23.062453),
        ("zzy", 1.1351, 1.1351, 69.068496),
        ("zzy", 1.0642, 1.0642, 148.929165),
        ("zzy", 1.0470, 1.0470, 174.445587),
        ("zzy", 1.9079, 1.0642, 65.698942),
        ("zzy", 1.444, 1.080, 15.176675),  # extrapolated
        ("zzy", 1.1351, 1.0642, 105.145070),
        ("zzy", 1.5880, 0.8002, 107.128120),
    ],
    "kato_1994": [
        ("zzy", 1.46, 1.46, 51.690217),
        ("xyx", 1.342, 1.342, 38.539532),
        ("xyx", 1.3188, 1.3188, 42.327777),
        ("zzy", 1.3188, 1.3188, -0.918199),  # extrapolated
        ("zzy", 1.206, 1.206, 23.552959),
        ("zzy", 1.1351, 1.1351, 73.340279),
        ("zzy", 1.0795, 1.0795, 130.486535),
        ("zzy", 1.0642, 1.0642, 148.900862),
        ("zzy", 1.0470, 1.0470, 170.958156),
        ("zzy", 1.030, 1.030, 194.157067),
        ("zzy", 1.029, 1.029, 195.564785),
        ("zzy", 1.596, 1.596, 160.418533),
        ("zzy", 1.9079, 1.0642, 73.492885),
        ("zzy", 1.1351, 1.0642, 108.852360),
        ("zzy", 1.3188, 1.0642, 39.373899),
    ],
}


@pytest.mark.parametrize(
    ("relation", "process", "first", "second", "expected"),
    [(r, *row) for r, rows in SEPARATE.items() for row in rows],
)
def test_the_models_give_the_separately_evaluated_temperatures(
    relation, process, first, second, expected
):
    found = matching_temperature(relation, process, first, second)
    # 1e-5 C: the six printed decimals, with room for the solver's rounding (a mismatch
    # of 1e-15 of n/l over a slope of 1e-5 per C is 1e-10 C).
    assert found == pytest.approx(expected, rel=0.0, abs=1e-5)


# The curated observations: value and stated uncertainty, C, as printed.
PRINTED = {
    "ukachi_1992/tpm_1025": (190.3, 0.5),
    "ukachi_1992/tpm_1064": (148.0, 0.5),
    "ukachi_1992/tpm_1100": (108.2, 0.5),
    "ukachi_1992/tpm_1150": (61.1, 0.5),
    "ukachi_1992/tpm_1200": (24.3, 0.5),
    "ukachi_1992/tpm_1253": (-2.9, 0.5),
    "gontijo_1994/tpm_1064": (148.5, 0.5),
    "xuan_2015/tpm_1030": (187.9, None),
    "liu_2020/tpm_1030": (190.0, None),
    "kato_1994/tpm_1064_ref2": (148.5, 0.5),
    "kato_1994/tpm_1064_ref3": (149.5, None),
    "kato_1994/tpm_1064_ref5": (149.5, None),
    "kato_1994/tpm_1064_ref6": (133.0, None),
    "kato_1994/tpm_1064_ref8": (148.5, 0.5),
    "kato_1994/tpm_1079_ref1": (113.0, None),
    "kato_1994/tpm_1135_ref3": (77.4, None),
    "kato_1994/tpm_1319_ref4": (-9.1, None),
    "kato_1994/tpm_1596": (160.0, None),
    "kato_1994/tpm_1135_1064_ref3": (112.0, None),
    "kato_1994/tpm_1319_1064_ref4": (41.0, None),
    "kato_1994/tpm_1908_1064_ref3": (81.0, None),
    "kato_1994/tpm_1908_1064": (73.2, None),
}


@pytest.mark.parametrize(("key", "expected"), PRINTED.items())
def test_the_observations_are_as_printed(key, expected):
    d = _catalogue.dataset(key)
    celsius, sigma = expected
    (value,), (uncertainty,) = d.scaled_values(), d.standard_uncertainty()
    assert (d.unit, value) == ("C", celsius)
    if sigma is None:
        assert math.isnan(uncertainty)
    else:
        assert uncertainty == sigma
    # Every one is type I along x.
    assert d.quantity == "phase_matching_temperature"
    assert d.parameters["interaction"] == "zzy"
    assert (d.parameters["theta_deg"], d.parameters["phi_deg"]) == (90, 0)


def test_kato_marks_what_he_quotes():
    own = {"tpm_1596", "tpm_1908_1064"}
    for key in PRINTED:
        source, name = key.split("/")
        if source == "kato_1994":
            d = _catalogue.dataset(key)
            assert ("quoted" in d.notes) == (name not in own)
            assert d.use == ("primary" if name in own else "check")


# The comparison (TC-1227 and TC-1229): role, then model minus observed, C, for Kato
# (1994), Eq. 4, and for Kato et al. (2018), Eq. 1. The residuals are pinned as found.
# "beside" is an observation shown beside the fit of 1994, and independent of the 2018
# relation as far as its paper says; "calibration" is Kato's Table II.
COMPARED = {
    "ukachi_1992/tpm_1025": ("beside", 10.94, 20.79),
    "ukachi_1992/tpm_1100": ("beside", -0.58, -4.36),
    "ukachi_1992/tpm_1150": ("beside", -0.41, -4.24),
    "ukachi_1992/tpm_1200": ("beside", 2.44, 1.53),
    "ukachi_1992/tpm_1064": ("reproduction", 1.15, 1.21),
    "gontijo_1994/tpm_1064": ("reproduction", 0.65, 0.71),
    "ukachi_1992/tpm_1253": ("outside", 8.16, 10.59),
    "xuan_2015/tpm_1030": ("reported setting", 6.26, 14.45),
    "liu_2020/tpm_1030": ("reported setting", 4.16, 12.35),
    "kato_1994/tpm_1064_ref2": ("calibration", 0.40, 0.43),
    "kato_1994/tpm_1064_ref3": ("calibration", -0.60, -0.57),
    "kato_1994/tpm_1064_ref5": ("calibration", -0.60, -0.57),
    "kato_1994/tpm_1064_ref6": ("calibration", 15.90, 15.93),
    "kato_1994/tpm_1064_ref8": ("calibration", 0.40, 0.43),
    "kato_1994/tpm_1079_ref1": ("calibration", 17.49, 15.39),
    "kato_1994/tpm_1135_ref3": ("calibration", -4.06, -8.33),
    "kato_1994/tpm_1319_ref4": ("calibration", 8.18, 12.08),
    "kato_1994/tpm_1596": ("calibration", 0.42, -20.60),
    "kato_1994/tpm_1135_1064_ref3": ("calibration", -3.15, -6.85),
    "kato_1994/tpm_1319_1064_ref4": ("calibration", -1.63, -3.92),
    "kato_1994/tpm_1908_1064_ref3": ("calibration", -7.51, -15.30),
    "kato_1994/tpm_1908_1064": ("calibration", 0.29, -7.50),
}


def compared(key, relation):
    """Return the model's temperature minus the observed one, C, and the wavelengths."""
    d = _catalogue.dataset(key)
    waves = d.parameters["wavelengths_nm"]
    assert isinstance(waves, list | tuple)
    first, second = (float(w) * 1e-3 for w in waves[:2])
    model_c = matching_temperature(relation, "zzy", first, second)
    return model_c - float(d.scaled_values()[0]), first, second


def test_every_observation_has_a_role():
    assert COMPARED.keys() == PRINTED.keys()


@pytest.mark.parametrize(("key", "found"), COMPARED.items())
def test_the_residuals_are_as_registered(key, found):
    _, in_1994, in_2018 = found
    # 0.1 C: finer than any stated uncertainty (0.5 C), so a change of model shows.
    assert compared(key, "kato_1994")[0] == pytest.approx(in_1994, rel=0.0, abs=0.1)
    assert compared(key, "kato_2018")[0] == pytest.approx(in_2018, rel=0.0, abs=0.1)


@pytest.mark.parametrize(
    ("relation", "passes"),
    [
        ("kato_1994", (False, True, True, False)),
        ("kato_2018", (False, False, False, True)),
    ],
)
def test_neither_relation_meets_the_criterion_everywhere(relation, passes):
    found = []
    for name in ("tpm_1025", "tpm_1100", "tpm_1150", "tpm_1200"):
        residual, first, _ = compared(f"ukachi_1992/{name}", relation)
        step = 1e-4  # um; the curvature changes the slope by below 1e-3 C/nm
        high, low = (
            matching_temperature(relation, "zzy", w, w)
            for w in (first + step, first - step)
        )
        slope = (high - low) / (2 * step * 1e3)  # C/nm
        # TC-1227: the stated 0.5 C, the neglected 1 C, and the wavelength's rounding.
        u = math.sqrt(0.5**2 + 1.0 / 3 + (slope * 0.5) ** 2 / 3)
        found.append(abs(residual) <= 2 * u)
    assert tuple(found) == passes


def tuning_curve(um):
    """Return Kato's fit to his own measured temperatures, C (1994, Eq. 1a, p. 2950)."""
    return 1e3 * np.polyval([-1.8933, 8.8866, -13.0198, 5.4015, 0.8639], um)


@pytest.mark.parametrize("um", [0.97, 1.0, 1.025, 1.030, 1.0470, 1.0642, 1.1, 1.15])
def test_the_default_follows_katos_own_measurements(um):
    # He states 2 C for the curve against his points, and 2 C for Eqs. 2 and 4. The
    # relation was built on the same points, so this is no independent check.
    difference = matching_temperature("kato_1994", "zzy", um, um) - tuning_curve(um)
    assert abs(difference) < 2.0


def test_katos_own_measurements_contradict_the_lower_values_near_1030_nm():
    # 194.4 C from his curve, which he states to 2 C; the others report 188 to 190 C.
    assert tuning_curve(1.030) == pytest.approx(194.4, abs=0.05, rel=0)
    for key in ("xuan_2015/tpm_1030", "liu_2020/tpm_1030"):
        assert tuning_curve(1.030) - _catalogue.dataset(key).scaled_values()[0] > 2.0
