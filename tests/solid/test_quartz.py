# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Quartz: the recommended pair against its data, as OEP 14, section 8 asks.

Also the other crystals' birefringences that came with quartz's sources.
"""

import dataclasses
import functools
import json

import numpy as np
import pytest

from optmat import _catalogue
from optmat.datasets import VALUES_DIRECTORY
from optmat.solid.birefringence import birefringence, group_birefringence
from optmat.solid.fitting import air_index
from optmat.solid.models._temperature import stated_temperature
from optmat.solid.models.formulas import FormulaModel, published_model
from optmat.solid.models.paired import birefringence_formula, from_record
from optmat.solid.models.registry import default_model
from optmat.solid.pair_fitting import (
    STORED_DIRECTORY,
    absolute,
    dumps,
    fit,
    load_config,
)

NAME = "SiO2_quartz_e"
EXPANSION = (
    13.6e-6  # 1/K, normal to the axis, 20 C: quoted by De Nicola et al. (p. 135)
)

config = functools.cache(lambda: load_config(NAME))
result = functools.cache(lambda: fit(config()))


def _relation():
    """Return the configuration's temperature relation, which quartz must have."""
    relation = config().relation
    assert relation is not None
    return relation


def _dataset(key):
    return _catalogue.dataset(key)


def _printed(key):
    """Return the cells of a dataset's rows, as its file keeps them."""
    source, name = key.split("/")
    path = next(VALUES_DIRECTORY.glob(f"*/*/{source}__{name}.csv"))
    lines = path.read_text(encoding="utf-8").splitlines()
    return [line.split(",", 4)[-1].strip('"').split(" | ") for line in lines[1:]]


def _coefficient(um, celsius):
    """Return the relation's d(n_e - n_o)/dT, 1/K."""
    relation = _relation()
    t = celsius + 273.15 - relation.zero_k
    per_kelvin = relation.constant + relation.slope_um2 * np.square(um)
    return per_kelvin * (1 + 2 * relation.quadratic * t)


def test_the_stored_fit_is_reproduced():
    stored = (STORED_DIRECTORY / f"{NAME}.json").read_text(encoding="utf-8")
    kept, again = (from_record(json.loads(s)) for s in (stored, dumps(result())))
    wavelength = np.linspace(225e-9, 2000e-9, 200)
    np.testing.assert_allclose(
        again.refractive_index(wavelength),
        kept.refractive_index(wavelength),
        rtol=0,
        atol=1e-10,
    )


def test_the_pair_is_recommended_at_one_temperature():
    ordinary, extraordinary = (default_model("quartz", axis) for axis in "oe")
    assert (ordinary.name, extraordinary.name) == (
        "burer_1967/sellmeier_o",
        f"fit/{NAME}",
    )
    assert extraordinary.status == "validated"
    assert stated_temperature(ordinary) == stated_temperature(extraordinary) == 291.15
    # The difference is the fitted formula, which is positive over the whole range.
    wavelength = np.linspace(224.1e-9, 2000.5e-9, 500)
    difference = birefringence("quartz", wavelength)
    np.testing.assert_allclose(
        difference,
        birefringence_formula(result().coefficients, wavelength),
        rtol=0,
        atol=1e-10,
    )
    assert np.all(difference > 0)


def test_the_fitted_data_are_held_to_their_accuracy():
    # rms and largest residual, 1e-6 (TC-1285).
    for key, limits in {
        "smartt_1959/birefringence_SiO2_quartz": (0.5, 1.0),
        "shields_1956/birefringence": (2.5, 5.5),
        "chandrasekharan_1968/birefringence_SiO2_quartz": (17, 45),
    }.items():
        _, _, rms, largest = result().residuals[key]
        assert rms * 1e6 < limits[0]
        assert largest * 1e6 < limits[1]


def test_every_held_out_set_passes_the_rule():
    held = result().held_out
    assert [h.key.split("/")[0] for h in held] == [
        "mace_de_lepinay_1892",
        "brehat_1999",
        "nagib_2003",
        "martens_1901",
        "martens_1901",
        "gifford_1902",
        "gifford_1902",
    ]
    assert [h.points for h in held] == [11, 3, 33, 10, 19, 4, 13]
    assert all(h.passes for h in held)
    # The rule's limit is 2, which `passes` holds. This keeps TC-1285's 1.56.
    assert max(h.after[0] / h.stated for h in held) == pytest.approx(1.56, abs=0.01)


@pytest.mark.parametrize(
    ("source", "scale", "ratios"),
    [("martens_1901", -0.14e-3, (1.08, 0.59)), ("gifford_1902", 0.31e-3, (1.79, 0.91))],
)
def test_one_factor_for_each_source_passes_too(source, scale, ratios):
    # OEP 14, section 8, gives each source one scale factor; the configuration gives
    # these two one for each window (TC-1285). Both windows pass either way.
    windows = [o for o in config().held_out if o.key.startswith(source)]
    whole = dataclasses.replace(
        windows[0], range_nm=(windows[0].range_nm[0], windows[1].range_nm[1])
    )
    (held,) = fit(dataclasses.replace(config(), held_out=(whole,))).held_out
    assert held.scale == pytest.approx(scale, abs=0.01e-3)
    extraordinary, ordinary = _dataset(whole.key), _dataset(whole.minus)
    wavelength = ordinary.vacuum_wavelength()
    value = extraordinary.scaled_values() - ordinary.scaled_values()
    value *= air_index(ordinary, wavelength)
    temperature = ordinary.parameters["temperature_k"]
    assert isinstance(temperature, float)
    value -= _relation().change(wavelength, temperature, config().temperature_k)
    residual = value - (1 + held.scale) * birefringence_formula(
        result().coefficients, wavelength
    )
    for options, ratio in zip(windows, ratios, strict=True):
        low, high = options.range_nm
        inside = (wavelength > low * 1e-9) & (wavelength < high * 1e-9)
        rms = np.sqrt(np.mean(residual[inside] ** 2))
        assert rms / held.stated == pytest.approx(ratio, abs=0.01)
        assert rms < 2 * held.stated


def _refitted(monkeypatch, change):
    """Return the fit with one choice of TC-1285 changed."""
    changed = config()
    smartt, shields, ultraviolet = changed.fitted
    relation = _relation()
    if change.startswith("slope"):
        # The intercept, his 1.01e-6, is kept.
        factor = {"slope zero": 0, "slope doubled": 2}[change]
        slope = factor * relation.slope_um2
        relation = dataclasses.replace(relation, slope_um2=slope)
        changed = dataclasses.replace(changed, relation=relation)
    elif change.startswith("Shields"):
        last = 1505.0 if "1.5" in change else 2700.0
        exclude = {"2.150": "a probable misprint"} if "without" in change else {}
        shields = dataclasses.replace(shields, range_nm=(600.0, last), exclude=exclude)
        changed = dataclasses.replace(changed, fitted=(smartt, shields, ultraviolet))
    elif change == "Smartt absolute":
        data = _dataset(smartt.key)
        vacuum = dataclasses.replace(
            data, parameters={**data.parameters, "index_medium": "vacuum"}
        )
        original = _catalogue.dataset
        monkeypatch.setattr(
            _catalogue,
            "dataset",
            lambda key: vacuum if key == smartt.key else original(key),
        )
    else:
        smartt = dataclasses.replace(smartt, scale_sigma=1e-3)
        changed = dataclasses.replace(changed, fitted=(smartt, shields, ultraviolet))
    return fit(changed)


@pytest.mark.parametrize(
    ("change", "nm", "expected"),
    [
        ("slope zero", 2000.0, -3.2),
        ("slope doubled", 2000.0, 3.2),
        ("Shields to 1.5 um", 2000.0, -3.7),
        ("Shields to 2.6 um", 2000.0, 3.4),
        ("Shields to 2.6 um without 2.150", 2000.0, 2.9),
        ("Smartt absolute", 589.3, -2.5),
        ("Smartt with a scale factor", 589.3, 3.2),
    ],
)
def test_the_sensitivities_of_the_fit(monkeypatch, change, nm, expected):
    # TC-1285 gives them in 1e-6, to one decimal. Every held-out set still passes.
    again = _refitted(monkeypatch, change)
    at = np.array([nm * 1e-9])
    moved = birefringence_formula(again.coefficients, at) - birefringence_formula(
        result().coefficients, at
    )
    assert moved[0] * 1e6 == pytest.approx(expected, abs=0.051)
    assert all(h.passes for h in again.held_out)


def test_the_dispersion_smartt_and_steel_measured():
    # d(mu)/d(lambda) from the spacing of the bands, whose size they print in 1/cm to
    # 1.5: not used by the fit. (Delta n - Delta n_g) / lambda is the same quantity.
    data = _dataset("smartt_1959/birefringence_SiO2_quartz")
    wavelength = data.vacuum_wavelength()
    printed = [float(cells[4]) for cells in _printed(data.key)]
    slope = birefringence("quartz", wavelength) - group_birefringence(
        "quartz", wavelength
    )
    residual = np.array(printed) + slope / wavelength / 100
    # The limits keep the agreement found, rms 1.8 and largest 3.8, as OEP 14 expected.
    # They are not the paper's accuracy, which 5 of the 13 lines exceed (TC-1278).
    assert np.sqrt(np.mean(residual**2)) < 2.0
    assert np.max(np.abs(residual)) < 4.0
    assert np.count_nonzero(np.abs(residual) > 1.505) == 5


def test_the_relation_is_the_sources():
    # The configuration repeats Mace de Lepinay's formula with the corrected sign.
    formula = next(
        f
        for f in _catalogue.source("mace_de_lepinay_1892").formulas
        if f["id"] == "birefringence"
    )
    coefficients = formula["coefficients"]
    assert isinstance(coefficients, dict)
    c = {name: float(value) for name, value in coefficients.items()}
    relation = _relation()
    assert relation.constant == pytest.approx(-1e-6 * c["change"], rel=1e-12, abs=0)
    assert relation.slope_um2 == pytest.approx(
        -1e-6 * c["change_square"], rel=1e-12, abs=0
    )
    assert relation.quadratic == pytest.approx(1 / c["quadratic_c"], rel=1e-12, abs=0)
    # The formula against his table, in both columns: 1.4e-6, and 3 % of A.
    data = _dataset("mace_de_lepinay_1892/birefringence_0C")
    um = np.array([float(x) for x in data.abscissae])
    value = c["constant"] + c["inverse_square"] / um**2 + c["inverse_fourth"] / um**4
    value = 1e-3 * (value + c["square"] * um**2)
    assert np.max(np.abs(data.scaled_values() - value)) < 1.4e-6
    observed = _dataset("mace_de_lepinay_1892/coefficient_0C").scaled_values()
    np.testing.assert_allclose(observed, -_coefficient(um, 0.0), rtol=0.03)


def test_the_change_with_temperature_against_three_sources():
    # Within the 20 % given to the relation, in the visible.
    # n_o - n_e is printed: the other order than the relation's.
    de_nicola = []
    for t in (25, 300):
        data = _dataset(f"de_nicola_1994/coefficient_{t}C")
        assert data.parameters["axes"] == ["o", "e"]
        assert data.parameters["temperature_k"] == pytest.approx(t + 273.15)
        de_nicola.append(data.scaled_values()[0])
    mace = _dataset("mace_de_lepinay_1892/coefficient_0C")
    assert mace.parameters["axes"] == ["o", "e"]
    assert mace.parameters["temperature_k"] == 273.15
    np.testing.assert_allclose(
        de_nicola, -_coefficient(0.6328, np.array([25.0, 300.0])), rtol=0.2
    )
    micheli_o, micheli_e = (
        _dataset(f"micheli_1902/dndt_{axis}_SiO2_quartz") for axis in "oe"
    )
    for axis, data in (("o", micheli_o), ("e", micheli_e)):
        assert data.parameters["axis"] == axis
        assert data.parameters["temperature_k"] == pytest.approx(61.4 + 273.15)
    difference = micheli_e.scaled_values() - micheli_o.scaled_values()
    um = micheli_o.vacuum_wavelength() * 1e6
    ratio = difference / _coefficient(um, 61.4)
    assert np.all(np.abs(ratio[um > 0.43] - 1) < 0.2)
    # Only about half of it in the deep ultraviolet, which the floor covers.
    assert 0.4 < ratio[micheli_o.rows.index("231")] < 0.6

    # Smartt & Steel's change of retardation from 20 to 40 C, less the expansion.
    data = _dataset("smartt_1959/birefringence_SiO2_quartz")
    change = np.array([float(cells[3]) for cells in _printed(data.key)])
    measured = -(change + 20 * EXPANSION) * data.scaled_values() / 20
    expected = _coefficient(data.vacuum_wavelength() * 1e6, 30.0)
    np.testing.assert_allclose(measured, expected, rtol=0.1)


def _relative(key):
    """Return a dataset's indices less the base formula's, both relative to air."""
    data = _dataset(key)
    base = published_model("burer_1967/sellmeier_o")
    assert isinstance(base, FormulaModel)
    wavelength = data.vacuum_wavelength()
    formula = dataclasses.replace(base, air=None).refractive_index(
        wavelength, warn=False
    )
    return data.scaled_values() - np.real(formula), wavelength


def test_the_base_reproduces_the_two_tables_it_was_fitted_to():
    martens, wavelength = _relative("martens_1901/n_o_SiO2_quartz")
    fitted = wavelength > 224e-9
    assert np.count_nonzero(fitted) == 29
    paschen = [
        _relative(f"paschen_1911/n_o_{series}")[0]
        for series in ("optical", "bolometric", "grating")
    ]
    together = np.concatenate([martens[fitted], *paschen])
    assert np.sqrt(np.mean(together**2)) < 1.2e-5  # the paper states 0.93e-5
    assert np.max(np.abs(together)) < 3.7e-5
    # Below its range the formula fails: 9e-4 at 185 nm.
    assert np.max(martens) == pytest.approx(9.2e-4, abs=1e-5)


def test_the_base_is_relative_to_air():
    # Gifford's prism is independent. A formula of the absolute index would lie above it
    # by 4.2e-4 (OEP 14, Q6). dn_o/dT takes it from 15 to 18 C (Micheli's, 0.7e-5/K).
    residual, wavelength = _relative("gifford_1902/n_o_SiO2_quartz")
    inside = wavelength > 226e-9
    assert np.all(np.abs(residual[inside] - 3 * 0.7e-5) < 1.5e-4)
    aside, _ = _relative("gifford_1902/n_o_set_aside_SiO2_quartz")
    assert aside[0] == pytest.approx(6e-4, abs=0.5e-4)


def _departure(key):
    """Return a dataset at 18 C less the fitted formula, its rows and wavelengths."""
    data = _dataset(key)
    wavelength = data.vacuum_wavelength()
    stated = data.parameters["temperature_k"]
    temperatures = np.full(
        len(wavelength), 293.15 if stated == "not stated" else stated
    )
    if "temperature" in data.columns:
        temperatures = data.column_values("temperature") + 273.15
    change = [
        _relation().change(wavelength[i : i + 1], t, config().temperature_k)[0]
        for i, t in enumerate(temperatures)
    ]
    formula = birefringence_formula(result().coefficients, wavelength)
    return absolute(data) - change - formula, data.rows, wavelength


def test_natural_crystals_differ_by_up_to_the_specimen_term():
    # Beckers's sample A is 2.3e-3 below the model and 2.9e-3 below sample B (TC-1284).
    relative = {}
    for key in (
        *(f"beckers_1967/sample_{s}" for s in "AB"),
        *(f"ennos_1966/crystal_{i}" for i in "123"),
    ):
        departure, _, wavelength = _departure(key)
        formula = birefringence_formula(result().coefficients, wavelength)
        relative[key] = departure / formula
        assert np.max(np.abs(relative[key])) < config().specimen
    pair = relative["beckers_1967/sample_B"] - relative["beckers_1967/sample_A"]
    np.testing.assert_allclose(pair, 2.95e-3, atol=0.15e-3)


def test_beyond_two_micrometres_only_the_later_values_test_the_formula():
    # Why the range ends at 2.0 um (TC-1285): Shields & Ellis's later values lie
    # above the formula and Maillard's, at 3.4 and 3.5 um, below it.
    departure, rows, wavelength = _departure("shields_1956/birefringence")
    late = departure[wavelength > 2.01e-6]
    doubtful = rows.index("2.150") - rows.index("2.050")
    assert late[doubtful] == pytest.approx(19e-6, abs=1e-6)
    late = np.delete(late, doubtful)
    assert np.all((late > 3e-6) & (late < 9e-6))
    maillard, *_ = _departure("maillard_1971/birefringence")
    np.testing.assert_allclose(maillard, -5.4e-5, atol=0.5e-5)


THICKNESS = {"Al2O3": 2.603e-3, "MgF2": 0.493e-3, "SiO2_quartz": 0.498e-3}


@pytest.mark.parametrize("material", THICKNESS)
def test_the_ultraviolet_minima_obey_their_orders(material):
    # M lambda = |n_e - n_o| t (Eq. 1 of p. 939), with the errata of TC-1281.
    data = _dataset(f"chandrasekharan_1968/birefringence_{material}")
    order = np.array([int(row) for row in data.rows])
    expected = order * data.vacuum_wavelength() / THICKNESS[material]
    departure = np.abs(data.scaled_values()) / expected - 1
    if material == "MgF2":
        row = data.rows.index("45")  # left as printed
        assert departure[row] == pytest.approx(4.5e-4, abs=0.1e-4)
        departure = np.delete(departure, row)
    assert np.max(np.abs(departure)) < 2.1e-4
    assert "37" not in data.rows or material != "SiO2_quartz"


@pytest.mark.parametrize(("material", "limit"), [("Al2O3", 6e-5), ("MgF2", 6e-5)])
def test_sapphire_and_mgf2_against_their_recommended_pairs(material, limit):
    # Over the models' ranges, with the signs corrected.
    data = _dataset(f"chandrasekharan_1968/birefringence_{material}")
    wavelength = data.vacuum_wavelength()
    inside = wavelength > default_model(material, "e").wavelength_range[0]
    residual = data.scaled_values()[inside] - birefringence(
        material, wavelength[inside]
    )
    assert np.max(np.abs(residual)) < limit


def test_smartt_and_steels_calcite_is_relative_to_air():
    data = _dataset("smartt_1959/birefringence_CaCO3")
    assert data.parameters["index_medium"] == "air"
    # The air at 20 C: 1.000272-1.000276 from 656 to 436 nm.
    np.testing.assert_allclose(
        absolute(data) / data.scaled_values(), 1.000274, atol=4e-6
    )
    assert np.all(data.scaled_values() < 0)
