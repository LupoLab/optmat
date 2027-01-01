# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The phase and group birefringence of the curated crystals (OEP 14, phase 1)."""

import numpy as np
import pytest

from optmat.conditions import State, air_refractivity
from optmat.constants import STD_ATMOSPHERE
from optmat.datasets import datasets
from optmat.exceptions import ArgumentError, ModelRangeWarning, OptmatError
from optmat.solid.birefringence import birefringence, group_birefringence
from optmat.solid.models.registry import default_model


def _wavelengths(material):
    """Return wavelengths over the joint range of a uniaxial crystal's two models."""
    ranges = [default_model(material, axis).wavelength_range for axis in ("o", "e")]
    # A hair inside the ends, so that rounding cannot step over them.
    low = max(r[0] for r in ranges) * (1 + 1e-9)
    high = min(r[1] for r in ranges) * (1 - 1e-9)
    return np.geomspace(low, high, 400)


@pytest.mark.parametrize(
    ("material", "sign"), [("MgF2", 1), ("YVO4", 1), ("Al2O3", -1), ("CaCO3", -1)]
)
def test_the_sign_is_that_of_the_crystal_over_its_whole_range(material, sign):
    assert np.all(sign * birefringence(material, _wavelengths(material)) > 0)


def test_bbo_changes_sign_in_the_infrared():
    # The recommended pair crosses zero at 4.63 um (TC-1095).
    wavelength = _wavelengths("BBO")
    delta = birefringence("BBO", wavelength)
    assert np.all(delta[wavelength < 4.6e-6] < 0)
    assert np.all(delta[wavelength > 4.66e-6] > 0)
    # The zero is at 4.6255 um in vacuum: the 4.624 um of TC-1095 is in air.
    below, above = birefringence("BBO", [4.625e-6, 4.626e-6])
    assert below < 0 < above


def test_mgf2_against_dodges_printed_column():
    data = next(d for d in datasets() if d.key == "dodge_1984/birefringence_19C")
    # The comparison below is too coarse to tell these conventions apart (TC-1277).
    assert data.use == "check"
    assert data.wavelength_medium == "standard_air"
    assert data.parameters["axes"] == ["e", "o"]
    assert data.parameters["index_medium"] == "air"
    assert data.parameters["temperature_k"] == 292.15
    wavelength = data.vacuum_wavelength()
    inside = wavelength > default_model("MgF2", "o").wavelength_range[0]
    assert inside.sum() == len(data) - 1  # 0.20 um is below the measured range
    temperature = data.parameters["air_temperature_k"]
    assert isinstance(temperature, float)
    assert temperature == 292.15
    room = State(pressure=STD_ATMOSPHERE, temperature=temperature)
    air = 1 + air_refractivity(1 / wavelength[inside], room)
    ours = birefringence("MgF2", wavelength[inside])
    # The column is the difference of two indices rounded to 1e-5, so it is off by up
    # to one unit of its last digit, 1e-5: 8.2e-6 at most here. Left relative to air, it
    # would be 1.1e-5 off.
    assert ours == pytest.approx(air * data.scaled_values()[inside], abs=1e-5)


def test_dodges_column_is_the_difference_of_his_index_columns():
    keyed = {d.key: d for d in datasets()}
    beta, n_o, n_e = (
        keyed[f"dodge_1984/{name}_19C"] for name in ("birefringence", "n_o", "n_e")
    )
    assert beta.abscissae == n_o.abscissae == n_e.abscissae
    # To the last printed digit, 1e-5.
    assert beta.scaled_values() == pytest.approx(
        n_e.scaled_values() - n_o.scaled_values(), rel=0, abs=1e-9
    )


@pytest.mark.parametrize("material", ["MgF2", "Al2O3", "BBO", "YVO4", "CaCO3"])
def test_the_group_birefringence_is_that_of_the_phase_birefringence(material):
    wavelength = _wavelengths(material)[20:-20]
    step = 1e-4 * wavelength
    slope = (
        birefringence(material, wavelength - 2 * step)
        - 8 * birefringence(material, wavelength - step)
        + 8 * birefringence(material, wavelength + step)
        - birefringence(material, wavelength + 2 * step)
    ) / (12 * step)
    expected = birefringence(material, wavelength) - wavelength * slope
    # Rounding of the indices (4e-16) over the relative step, 4e-12, with a margin; the
    # fourth-order truncation is smaller.
    assert group_birefringence(material, wavelength) == pytest.approx(
        expected, rel=0, abs=1e-10
    )


def test_the_order_of_the_axes_is_the_sign():
    forward = birefringence("MgF2", 800e-9, ("e", "o"))
    assert forward == birefringence("MgF2", 800e-9)
    assert birefringence("MgF2", 800e-9, ("o", "e")) == -forward
    group = group_birefringence("sapphire", [500e-9, 800e-9])
    assert group.shape == (2,)
    assert np.all(group_birefringence("Al2O3", [500e-9, 800e-9], ("o", "e")) == -group)


def test_a_biaxial_crystal_needs_its_axes():
    with pytest.raises(ArgumentError, match="biaxial: give the two axes, of x, y, z"):
        birefringence("LBO", 800e-9)
    zx, zy, yx = (
        birefringence("LBO", 800e-9, pair)
        for pair in (("z", "x"), ("z", "y"), ("y", "x"))
    )
    assert zx > zy > 0
    # Rounding of three differences of indices near 1.6.
    assert zx == pytest.approx(zy + yx, abs=1e-15)


@pytest.mark.parametrize("function", [birefringence, group_birefringence])
def test_an_isotropic_material_is_refused(function):
    for material in ("CaF2", "SiO2"):
        with pytest.raises(ArgumentError, match="isotropic"):
            function(material, 800e-9, ("e", "o"))


@pytest.mark.parametrize("axes", [("o", "o"), ("e", "x")])
def test_axes_that_are_not_a_pair_of_the_crystals_are_refused(axes):
    with pytest.raises(ArgumentError, match="not two different ones of MgF2's o, e"):
        birefringence("MgF2", 800e-9, axes)


def test_a_crystal_without_a_recommended_model_is_refused():
    with pytest.raises(OptmatError, match="no dispersion model is recommended"):
        birefringence("alpha-BBO", 800e-9)


@pytest.mark.parametrize("function", [birefringence, group_birefringence])
def test_an_unphysical_wavelength_is_refused_and_a_missing_one_gives_nan(function):
    for wavelength in (0.0, -800e-9, np.inf):
        with pytest.raises(ArgumentError, match="positive and finite"):
            function("MgF2", wavelength)
    # The models' group index divides by the NaN index, and numpy warns of it.
    with np.errstate(invalid="ignore"):
        values = function("MgF2", [800e-9, np.nan])
    assert values[0] == function("MgF2", 800e-9)
    assert np.isnan(values[1])


def test_each_model_warns_outside_its_range():
    with pytest.warns(ModelRangeWarning) as caught:
        birefringence("MgF2", 150e-9)
    assert {str(w.message).split(" ")[0] for w in caught} == {
        "dodge_1984/sellmeier_e",
        "dodge_1984/sellmeier_o",
    }
