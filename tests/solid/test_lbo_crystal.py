# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""LBO's crystal record: its frame, tensors, indices and provenance (OEP 9)."""

import warnings

import numpy as np
import pytest

from optmat import _catalogue
from optmat.exceptions import ModelRangeWarning
from optmat.materials import material
from optmat.solid.crystal import crystal_bundle
from optmat.solid.models.registry import model
from optmat.solid.point_groups import contract, expand, transform

ROOM = 293.15
KDP = 0.39  # pm/V, Shoji et al. (1997), p. 2279


def close(expected):
    """Match to rounding, in pm/V."""
    return pytest.approx(expected, rel=1e-12, abs=1e-12)


def coefficient(component):
    return next(
        c for c in crystal_bundle("LBO").data.coefficients if c.component == component
    )


def test_lbo_has_a_frame_and_a_tensor():
    lbo = crystal_bundle("LBO")
    assert crystal_bundle("LiB3O5") is lbo
    assert lbo.identity.name == "crystal/LBO"
    assert lbo.frame.point_group == material("LBO").point_group == "mm2"
    assert lbo.frame.crystallographic == ("+a", "+c", "-b")
    assert [(s.freedom, s.fixed_by) for s in lbo.frame.senses] == [
        ("180 deg about X", "d32"),
        ("90 deg about Z", "physical"),
    ]
    assert {c.component: (c.state, c.sign) for c in lbo.data.coefficients} == {
        "d32": ("value", "convention"),
        "d31": ("value", "measured"),
        "d33": ("value", "chosen"),
        "d15": ("value", "measured"),
        "d24": ("value", "chosen"),
    }


def test_the_data_tensor_in_the_dielectric_frame():
    # Zhang et al.'s and Lin et al.'s ratios times KDP's 0.39 pm/V.
    expected = np.zeros((3, 6))
    expected[1, 0], expected[1, 1], expected[1, 2] = -0.96213, 0.06084, 1.04208
    expected[0, 5], expected[2, 3] = -0.8970, 0.9828  # d16, d34
    got = crystal_bundle("LBO").dielectric_d("data") / 1e-12
    # Rounding, for numbers of order one.
    np.testing.assert_allclose(got, expected, rtol=0, atol=1e-12)


def test_the_conservative_tensor_keeps_d31_and_d32():
    lbo = crystal_bundle("LBO")
    expected = np.zeros((3, 6))
    expected[1, 0], expected[1, 1], expected[1, 2] = -0.96213, 0.06084, 1.04208
    expected[0, 5], expected[2, 3] = -0.96213, 1.04208
    got = lbo.dielectric_d("conservative") / 1e-12
    np.testing.assert_allclose(got, expected, rtol=0, atol=1e-12)  # rounding
    assert lbo.conservative.rule == "preferred:d31,d32"


@pytest.mark.parametrize(
    ("component", "value", "ratio_error"),
    [
        ("d31", 2.467 * KDP, 0.052 / 2.467),
        ("d32", 2.672 * KDP, 0.168 / 2.672),
        ("d33", 0.156 * KDP, 0.001 / 0.156),
        ("d15", 2.30 * KDP, 0.22),
        ("d24", 2.52 * KDP, 0.20),
    ],
)
def test_the_uncertainties_join_the_ratios_and_kdps(component, value, ratio_error):
    c = coefficient(component)
    assert abs(c.value) / 1e-12 == close(value)
    # KDP's scale is accurate to 5 % (Shoji et al. 1997, p. 2272).
    assert c.uncertainty / abs(c.value) == close(np.hypot(ratio_error, 0.05))


def test_lins_reference_is_taken_at_another_wavelength():
    for component in ("d15", "d24"):
        c = coefficient(component)
        assert c.wavelengths == pytest.approx((1079e-9,), rel=1e-12, abs=1e-20)
        assert c.method.startswith("relative to KDP d36 at 1064 nm (TC-")


def test_the_frame_is_right_handed_and_b_has_no_sense():
    lbo = crystal_bundle("LBO")
    turn = lbo.frame.setting_to_dielectric
    assert np.linalg.det(turn) == pytest.approx(1.0, rel=1e-15, abs=1e-15)
    # z along +b would be left-handed, which the record refuses, but the mirror normal
    # to b makes the tensor the same.
    left = np.diag([1.0, 1.0, -1.0]) @ turn
    assert np.linalg.det(left) == pytest.approx(-1.0, rel=1e-15, abs=1e-15)
    mirrored = contract(transform(expand(lbo.data.d), left))
    np.testing.assert_array_equal(mirrored, lbo.dielectric_d("data"))


@pytest.mark.parametrize("angle", np.radians([0.0, 11.3, 45.0, 72.0, 90.0]))
def test_the_published_effective_coefficients(angle):
    # Dmitriev and Nikogosyan's forms, from field vectors in the dielectric frame and
    # without walk-off; the overall sign of each is that of the field vectors.
    lbo = crystal_bundle("LBO")
    d = {c.component: c.value / 1e-12 for c in lbo.data.coefficients}
    full = lbo.dielectric_chi2("data") / 2e-12
    s, c = np.sin(angle), np.cos(angle)
    x, y, z = np.eye(3)

    def effective(out, first, second):
        return abs(np.einsum("ijk,i,j,k", full, out, first, second))

    in_xy = np.array([-s, c, 0.0])  # k at phi from x
    in_yz = np.array([0.0, c, -s])  # k at theta from z
    in_xz = np.array([c, 0.0, -s])
    assert effective(in_xy, z, z) == close(abs(d["d32"] * c))
    assert effective(x, x, in_yz) == close(abs(d["d15"] * c))
    assert effective(y, in_xz, in_xz) == close(abs(d["d32"] * s**2 + d["d31"] * c**2))
    assert effective(in_xz, in_xz, y) == close(abs(d["d24"] * s**2 + d["d15"] * c**2))


def test_the_three_axis_models_stay_distinct():
    lbo = crystal_bundle("LBO")
    override = tuple(model(f"kato_2018/index_{axis}") for axis in "xyz")
    changed = lbo.with_parameters(axis_models=override)
    for bundle in (lbo, lbo.at_temperature(400.0), changed):
        assert len({id(m) for m in bundle.axis_models}) == 3
    assert [m.name for m in lbo.axis_models] == [
        f"kato_1994/index_{axis}" for axis in "xyz"
    ]


def test_a_temperature_there_and_back():
    lbo = crystal_bundle("LBO")
    assert lbo.temperature == ROOM
    assert lbo.at_temperature(ROOM) is lbo
    moved = lbo.at_temperature(400.0)
    assert moved.identity.digest != lbo.identity.digest
    assert moved.at_temperature(ROOM).identity.digest == lbo.identity.digest


@pytest.mark.parametrize("temperature", [295.0, 298.0, 593.15])
def test_temperatures_in_range_do_not_warn(temperature):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        moved = crystal_bundle("LBO").at_temperature(temperature)
        moved.principal_permittivity([1030e-9, 515e-9])


@pytest.mark.parametrize(("relation", "top"), [("kato_1994", 320), ("kato_2018", 200)])
def test_a_temperature_above_the_relations_range_warns(relation, top):
    lbo = crystal_bundle("LBO").with_parameters(
        axis_models=tuple(model(f"{relation}/index_{axis}") for axis in "xyz")
    )
    assert lbo.validity.temperature_range == (293.15, top + 273.15)
    with pytest.warns(ModelRangeWarning, match=rf"outside 293\.15-{top + 273}\.15 K"):
        hot = lbo.at_temperature(top + 273.15 + 1)
        hot.principal_permittivity(1030e-9)


@pytest.mark.parametrize(
    ("relation", "celsius"),
    [("kato_1994", (20, 110, 200, 320)), ("kato_2018", (20, 110, 200))],
)
def test_the_index_order_names_the_axes_everywhere(relation, celsius):
    # n_x < n_y < n_z over the models' whole range (OEP 9, Q6).
    lbo = crystal_bundle("LBO").with_parameters(
        axis_models=tuple(model(f"{relation}/index_{axis}") for axis in "xyz")
    )
    wavelength = np.linspace(266e-9, 1908e-9, 400)
    for t in celsius:
        epsilon = lbo.at_temperature(t + 273.15).principal_permittivity(wavelength)
        assert np.all(np.diff(np.real(epsilon), axis=-1) > 0), t


def test_the_validity():
    validity = crystal_bundle("LBO").validity
    assert validity.temperature_range == (293.15, 593.15)
    ((low, high),) = validity.wavelength_intervals
    assert (low, high) == pytest.approx((266e-9, 1908e-9), rel=1e-12, abs=1e-20)


def test_the_status_names_what_is_open():
    lbo = crystal_bundle("LBO")
    assert lbo.status == "provisional"
    assert "the sign of d33 is chosen (TC-" in lbo.status_reason
    assert "the sign of d24 is chosen (TC-" in lbo.status_reason
    assert "uncertainty of" not in lbo.status_reason
    assert "TC-1229); the sign" in lbo.status_reason
    # Both sides of the disagreement between laboratories near 1.030 um.
    assert "Kato's own measurements" in lbo.status_reason
    assert "187.9 C" in lbo.status_reason


def test_each_tensor_cites_its_own_sources():
    lbo = crystal_bundle("LBO")
    data, conservative = lbo.source("data"), lbo.source("conservative")
    for line in (data, conservative):
        for author in ("X. Zhang", "S. Lin", "I. Shoji"):
            assert author in line
        assert line.endswith(lbo.identity.digest)
    # Velsko et al. give only the sign of d15, which the conservative tensor drops.
    assert "S. P. Velsko" in data
    assert "S. P. Velsko" not in conservative


# The tensor against measurements it was not built from (TC-1232).


def test_alford_and_smiths_absolute_d32_agrees():
    # A parametric gain, so it needs no reference crystal: 532 nm to 1550 and 810 nm.
    dataset = _catalogue.dataset("alford_2001/d23")
    (theirs,), (sigma,) = dataset.scaled_values(), dataset.standard_uncertainty()
    assert (
        abs(crystal_bundle("LBO").dielectric_d("data")[1, 2] / 1e-12 - theirs) < sigma
    )


@pytest.mark.parametrize(
    ("plate", "conservative", "data", "excess"),
    [
        # Model, pm/V, for the two tensors, and the data tensor's excess over the plate,
        # in units of the plate's stated uncertainty.
        ("deff_shg_I", 1.022, 1.022, 3.4),
        ("deff_shg_II", 0.905, 0.843, 3.3),
        ("deff_thg_I", 0.830, 0.830, 4.0),
        ("deff_thg_II", 0.701, 0.654, 3.5),
    ],
)
def test_velskos_plates_are_registered_disagreements(plate, conservative, data, excess):
    dataset = _catalogue.dataset(f"velsko_1991/{plate}")
    theta, phi = (
        np.radians(float(str(dataset.parameters[name])))
        for name in ("theta_deg", "phi_deg")
    )
    ordinary = np.array([np.sin(phi), -np.cos(phi), 0.0])
    extraordinary = np.array(
        [np.cos(theta) * np.cos(phi), np.cos(theta) * np.sin(phi), -np.sin(theta)]
    )
    # Type I in the xy plane: two waves along z make one in the plane. Type II in the
    # yz plane: a wave along x and one in the plane make a wave along x.
    in_xy = dataset.parameters["plane"] == "XY"
    waves = (
        (ordinary, extraordinary, extraordinary)
        if in_xy
        else (ordinary, ordinary, extraordinary)
    )
    lbo = crystal_bundle("LBO")
    found = {
        which: abs(np.einsum("ijk,i,j,k", lbo.dielectric_chi2(which) / 2e-12, *waves))
        for which in ("conservative", "data")
    }
    # The table's three decimals.
    assert found["conservative"] == pytest.approx(conservative, rel=0.0, abs=1e-3)
    assert found["data"] == pytest.approx(data, rel=0.0, abs=1e-3)
    (theirs,), (sigma,) = dataset.scaled_values(), dataset.standard_uncertainty()
    # One decimal, so that a change of either is noticed.
    assert (found["data"] - theirs) / sigma == pytest.approx(excess, rel=0.0, abs=0.1)


@pytest.mark.parametrize(
    ("which", "expected"), [("data", (0.8, 0.7)), ("conservative", (2.4, 2.2))]
)
def test_the_type_two_plates_agree_with_the_data_tensor_only(which, expected):
    # In the yz plane only d15 enters, as d15 cos(theta): the data tensor's is 22 %
    # uncertain, the conservative one's is d31 (TC-1226).
    lbo = crystal_bundle("LBO")
    tensor = lbo.data if which == "data" else lbo.conservative
    (d15,) = (c for c in tensor.coefficients if c.component == "d15")
    for plate, combined in zip(("deff_shg_II", "deff_thg_II"), expected, strict=True):
        dataset = _catalogue.dataset(f"velsko_1991/{plate}")
        factor = np.cos(np.radians(float(str(dataset.parameters["theta_deg"])))) / 1e-12
        (theirs,), (sigma,) = dataset.scaled_values(), dataset.standard_uncertainty()
        excess = (abs(d15.value) * factor - theirs) / np.hypot(
            d15.uncertainty * factor, sigma
        )
        assert excess == pytest.approx(combined, rel=0.0, abs=0.05)
