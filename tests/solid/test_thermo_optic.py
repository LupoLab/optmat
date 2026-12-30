# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The thermo-optic model: a formula at one temperature and a relation for others."""

import dataclasses
import math
import pickle
import warnings

import numpy as np
import pytest

import optmat.solid.models.formulas as solid_formulas
from optmat.constants import C
from optmat.exceptions import DataError, ModelRangeWarning
from optmat.solid.crystal import crystal_bundle
from optmat.solid.models._defaults import curated, defaults
from optmat.solid.models.registry import default_model, model, models
from optmat.solid.models.thermo_optic import ThermoOpticModel

ZERO_C = 273.15
BOTH = np.array([1064.2e-9, 532.1e-9])


def moved(name, celsius):
    m = model(name)
    assert isinstance(m, ThermoOpticModel)
    return m.at_temperature(celsius + ZERO_C)


@pytest.mark.parametrize(
    ("name", "at_1064", "at_532"),
    [
        # Eq. 2 of Kato (1994) with Eq. 1 of Kato et al. (2018), and with Eq. 4 of Kato
        # (1994), evaluated separately from this package.
        ("kato_2018/index_x", 1.564555287064475, 1.5785388214726057),
        ("kato_2018/index_y", 1.588744597530694, 1.6044225967455537),
        ("kato_2018/index_z", 1.604414226378162, 1.6203971108699784),
        ("kato_1994/index_x", 1.5637432706463144, 1.5786816690715255),
        ("kato_1994/index_y", 1.5894663225463403, 1.6053009149205768),
        ("kato_1994/index_z", 1.6052919818273013, 1.621547520012148),
    ],
)
def test_indices_at_148_c(name, at_1064, at_532):
    n = np.real(moved(name, 148).refractive_index(BOTH))
    assert n == pytest.approx([at_1064, at_532], rel=1e-14, abs=1e-14)  # rounding


@pytest.mark.parametrize("source", ["kato_1994", "kato_2018"])
@pytest.mark.parametrize("axis", ["x", "y", "z"])
def test_the_base_formula_at_its_own_temperature(source, axis):
    base = model(f"kato_1994/sellmeier_{axis}").permittivity(BOTH)
    # rounding of one square root and one square
    assert model(f"{source}/index_{axis}").permittivity(BOTH) == pytest.approx(
        base, rel=1e-15, abs=0.0
    )


@pytest.mark.parametrize("name", ["kato_1994/index_x", "kato_2018/index_z"])
@pytest.mark.parametrize("wavelength", [266e-9, 532e-9, 1030e-9, 1908e-9])
def test_the_omega_derivative_matches_a_difference(name, wavelength):
    # Fourth-order central difference with step 1e-4 omega: truncation and rounding
    # each below 1e-10 relative, as for the base formula.
    m = moved(name, 127)
    omega = 2 * math.pi * C / wavelength
    h = 1e-4 * omega
    f = m.permittivity(
        2 * math.pi * C / (omega + h * np.array([-2.0, -1.0, 1.0, 2.0])), warn=False
    )
    numeric = (f[0] - 8 * f[1] + 8 * f[2] - f[3]) / (12 * h)
    exact = m.dpermittivity_domega(wavelength)
    assert abs(exact - numeric) <= 1e-9 * abs(exact)


def test_a_celsius_number_warns():
    lbo = default_model("LBO", "y")
    assert isinstance(lbo, ThermoOpticModel)
    with pytest.warns(ModelRangeWarning, match=r"149.* K, outside 293.15-593.15 K"):
        lbo.at_temperature(149)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        lbo.at_temperature(149 + ZERO_C)


def test_the_identity_holds_the_temperature_and_the_base():
    cold, hot = model("kato_2018/index_y"), moved("kato_2018/index_y", 148)
    assert isinstance(cold, ThermoOpticModel)
    assert cold.base_model is not None
    assert cold.identity.digest != hot.identity.digest
    back = dataclasses.replace(hot, temperature=293.15)
    assert cold.identity.digest == back.identity.digest
    other = dataclasses.replace(cold.base_model, terms={"A": (2.5,), "B": (), "C": ()})
    changed = dataclasses.replace(cold, base_model=other)
    assert changed.identity.digest != cold.identity.digest
    assert pickle.loads(pickle.dumps(hot)).identity.digest == hot.identity.digest


def test_the_identity_and_the_citation_name_both_sources():
    newer, older = model("kato_2018/index_x"), model("kato_1994/index_x")
    assert newer.identity.sources == ("kato_2018", "kato_1994")
    assert older.identity.sources == ("kato_1994",)
    assert "(2018)" in newer.citation
    assert "(1994)" in newer.citation
    assert older.citation.count("(1994)") == 1


def test_the_default_is_the_relation_of_1994():
    for axis in "xyz":
        assert default_model("LBO", axis).name == f"kato_1994/index_{axis}"
    assert model("kato_2018/index_x").status == "comparison"


def test_lbo_is_provisional_and_other_defaults_are_validated():
    for material, (names, _) in defaults().items():
        expected = "provisional" if material == "LBO" else "validated"
        for name in names.values():
            assert models(material)[name].status == expected, name
    assert "1.030 um" in default_model("LBO", "x").status_reason


def test_a_recommended_model_that_declares_no_status_is_validated():
    declared = dataclasses.replace(
        model("kato_1994/index_x"), status="provisional", status_reason="why"
    )
    plain = dataclasses.replace(declared, status="user", status_reason="")
    name = declared.name
    assert curated({name: declared})[name].status_reason == "why"
    assert curated({name: plain})[name].status == "validated"


ENTRY = {
    "id": "test",
    "material": "LBO",
    "form": "thermo_optic",
    "parameters": {"axis": "x"},
    "base": "kato_1994/sellmeier_x",
    "range_nm": [300, 1500],
    "terms": {"slope": ["-0.5"], "constant": ["2"]},
    "factor": "1e-5",
    "temperature_range_k": [290, 400],
}


def build(**changes):
    return solid_formulas._model("test", "synthetic", ENTRY | changes)


def test_the_factor_scales_the_slope_and_the_constant():
    terms = ENTRY["terms"] | {"quadratic": ["0.01"]}
    m = build(terms=terms)
    assert isinstance(m, ThermoOpticModel)
    assert dict(m.terms) == {
        "slope": (-0.5e-5,),
        "constant": (2e-5,),
        "quadratic": (0.01,),
    }
    base = model("kato_1994/sellmeier_x").refractive_index(1e-6)
    # g = 1.5e-5 1/K at 1 um; dT + q dT^2 = 10 + 1 K. The difference of two indices
    # near 1.56 keeps 1e-16/1.65e-4 of it.
    n = m.at_temperature(303.15).refractive_index(1e-6)
    assert float(np.real(n - base)) == pytest.approx(1.65e-4, rel=1e-11, abs=0.0)


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"base": "kato_1994/none"}, "no solid formula"),
        ({"base": "malitson_1965/sellmeier"}, "of another material or axis"),
        ({"base": "kato_1994/sellmeier_y"}, "of another material or axis"),
        ({"base": "kato_1994/index_x"}, "is itself a thermo-optic model"),
        ({"range_nm": [200, 1500]}, "beyond its base formula's"),
        ({"range_nm": [300, 2500]}, "beyond its base formula's"),
        ({"terms": {"slope": ["1"]}}, "one slope and one constant"),
        ({"terms": {"slope": ["1", "2"], "constant": ["1"]}}, "one slope"),
        (
            {"terms": {"slope": ["1"], "constant": ["1"], "cubic": ["1"]}},
            "one slope and one constant",
        ),
        ({"temperature_range_k": [300, 400]}, "293.15 K, outside"),
        ({"temperature_range_k": [300]}, "temperature_range_k"),
        ({"status": "provisional"}, "needs a status_reason"),
    ],
)
def test_malformed_records_are_refused(changes, message):
    with pytest.raises(DataError, match=message):
        build(**changes)


def test_a_base_without_a_temperature_is_refused():
    m = build()
    assert isinstance(m, ThermoOpticModel)
    assert m.base_model is not None
    bare = dataclasses.replace(m.base_model, temperature=None)
    with pytest.raises(DataError, match="states no temperature"):
        dataclasses.replace(m, base_model=bare)
    with pytest.raises(DataError, match="needs a base formula"):
        dataclasses.replace(m, base_model=None)


def test_a_gap_of_the_base_is_not_bridged():
    # The outer ends agree, but the base is not qualified from 0.8 to 1.2 um.
    whole = model("kato_1994/index_x")
    assert isinstance(whole, ThermoOpticModel)
    assert whole.base_model is not None
    low, high = whole.wavelength_range
    gap = ((low, 0.8e-6), (1.2e-6, high))
    base = whole.base_model.with_parameters(intervals=gap)
    with pytest.raises(DataError, match="beyond its base formula's"):
        dataclasses.replace(whole, base_model=base)
    # The same gap, or a wider one, is accepted and warns like the base.
    for intervals in (gap, ((0.3e-6, 0.7e-6), (1.3e-6, 1.8e-6))):
        narrow = whole.with_parameters(intervals=intervals)
        joined = dataclasses.replace(narrow, base_model=base)
        for quantity in (joined.refractive_index, joined.dpermittivity_domega):
            with pytest.warns(ModelRangeWarning, match="evaluated outside"):
                quantity(1.064e-6)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            joined.refractive_index(0.6e-6)
            joined.dpermittivity_domega(1.5e-6)


def test_a_crystal_shows_the_gap_of_its_base():
    lbo = crystal_bundle("LBO")
    whole = lbo.axis_models[0]
    assert isinstance(whole, ThermoOpticModel)
    assert whole.base_model is not None
    low, high = whole.wavelength_range
    gap = ((low, 0.8e-6), (1.2e-6, high))
    base = whole.base_model.with_parameters(intervals=gap)
    joined = dataclasses.replace(whole.with_parameters(intervals=gap), base_model=base)
    crystal = lbo.with_parameters(axis_models=(joined, *lbo.axis_models[1:]))
    assert crystal.validity.wavelength_intervals == gap
