# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The paired model: one axis of a crystal as the other's plus a birefringence."""

import dataclasses
import json
import math
import pickle
import warnings

import numpy as np
import pytest

from optmat.constants import C
from optmat.exceptions import DataError, ModelRangeWarning, OptmatError
from optmat.solid.models import _defaults, paired, registry
from optmat.solid.models.formulas import published_model
from optmat.solid.models.paired import PairedModel, from_record, paired_models
from optmat.solid.models.registry import model, models

BASE = "dodge_1984/sellmeier_o"  # MgF2, 0.2-7 um, 292.15 K
# Synthetic, of the size of MgF2's birefringence; C and E in um^2.
COEFFICIENTS = {"A": 1.5e-3, "B": 1.03e-2, "C": 1.1e-2, "D": 4e-3, "E": 400.0}
COVARIANCE = np.diag([4e-12, 1e-12, 1e-10, 9e-12])
RECORD = {
    "name": "MgF2_e",
    "material": "MgF2",
    "axis": "e",
    "base": BASE,
    "temperature_k": 292.15,
    "range_nm": [150.0, 2000.0],
    "coefficients": COEFFICIENTS,
    "covariance": COVARIANCE.tolist(),
    "chi2": 24.0,
    "dof": 20,
    "floor": [[150.0, 310.0, 3e-5], [310.0, 2000.0, 2e-6]],
    "specimen": 3e-3,
    "sources": ["dodge_1984", "synthetic_1999"],
}
WAVELENGTH = np.array([210e-9, 310e-9, 589e-9, 1.2e-6, 2e-6])


@pytest.fixture
def pair():
    return from_record(RECORD)


def difference(um, c=COEFFICIENTS):
    """Return the formula of OEP 14, section 4.4, written out separately."""
    square = um**2
    return (
        c["A"]
        + c["B"] * square / (square - c["C"])
        + c["D"] * square / (square - c["E"])
    )


def test_the_pair_is_the_base_plus_the_formula(pair):
    base = published_model(BASE)
    n = np.real(pair.refractive_index(WAVELENGTH) - base.refractive_index(WAVELENGTH))
    expected = difference(WAVELENGTH * 1e6)
    # rounding: the difference of two indices near 1.4
    assert n == pytest.approx(expected, abs=1e-15)
    assert pair.birefringence(WAVELENGTH) == pytest.approx(expected, rel=1e-14, abs=0)


def test_the_pair_keeps_the_absorption_of_its_base(pair):
    base = published_model(BASE)
    k = np.imag(pair.refractive_index(WAVELENGTH))
    assert np.array_equal(k, np.imag(base.refractive_index(WAVELENGTH)))


@pytest.mark.parametrize("wavelength", [210e-9, 589e-9, 2e-6])
def test_the_omega_derivative_matches_a_difference(pair, wavelength):
    # Fourth-order central difference with step 1e-4 omega, as for the thermo-optic
    # model: truncation and rounding each below 1e-10 relative.
    omega = 2 * math.pi * C / wavelength
    h = 1e-4 * omega
    points = 2 * math.pi * C / (omega + h * np.array([-2.0, -1.0, 1.0, 2.0]))
    f = pair.permittivity(points, warn=False)
    numeric = (f[0] - 8 * f[1] + 8 * f[2] - f[3]) / (12 * h)
    exact = pair.dpermittivity_domega(wavelength)
    assert abs(exact - numeric) <= 1e-9 * abs(exact)


def test_the_group_birefringence_is_that_of_the_formula(pair):
    base = published_model(BASE)
    um = WAVELENGTH * 1e6
    h = 1e-4 * um
    slope = (
        difference(um - 2 * h)
        - 8 * difference(um - h)
        + 8 * difference(um + h)
        - difference(um + 2 * h)
    ) / (12 * h)
    got = pair.group_index(WAVELENGTH) - base.group_index(WAVELENGTH)
    # rounding of a difference of indices near 1.4, and 1e-12/1e-4 of the slope's
    assert got == pytest.approx(difference(um) - um * slope, abs=1e-12)


def test_the_range_is_the_overlap_of_the_two(pair):
    low, _ = published_model(BASE).wavelength_range
    assert low > 150e-9
    assert pair.wavelength_range == pytest.approx((low, 2e-6), rel=1e-15, abs=0)
    with pytest.warns(ModelRangeWarning, match="evaluated outside"):
        pair.birefringence(2.1e-6)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        pair.birefringence(1.9e-6)
        pair.birefringence(2.1e-6, warn=False)


def test_a_gap_of_the_base_is_not_bridged(pair):
    low, high = published_model(BASE).wavelength_range
    gap = ((low, 0.8e-6), (1.2e-6, high))
    base = published_model(BASE).with_parameters(intervals=gap)
    changed = pair.with_parameters(base_model=base)
    assert changed.intervals == ((low, 0.8e-6), (1.2e-6, pair.wavelength_range[1]))
    assert changed.wavelength_range == pair.wavelength_range


def test_the_two_uncertainties_are_kept_apart(pair):
    fit, specimen = pair.birefringence_sigma(WAVELENGTH)
    um = WAVELENGTH * 1e6

    def slope(name, step):
        up = difference(um, COEFFICIENTS | {name: COEFFICIENTS[name] + step})
        down = difference(um, COEFFICIENTS | {name: COEFFICIENTS[name] - step})
        return (up - down) / (2 * step)

    gradient = np.array([slope(name, 1e-6) for name in "ABCD"])
    variance = np.diag(COVARIANCE) @ gradient**2
    # At 310 nm two bands meet: the larger floor holds.
    floor = np.array([3e-5, 3e-5, 2e-6, 2e-6, 2e-6])
    # The numerical slope: truncation in C of (1e-6/0.03)^2, rounding 1e-18/1e-6.
    assert fit == pytest.approx(np.sqrt(variance + floor**2), rel=1e-7, abs=0)
    assert specimen == pytest.approx(3e-3 * difference(um), rel=1e-14, abs=0)


def test_there_is_no_stated_uncertainty_outside_the_floors(pair):
    fit, specimen = pair.birefringence_sigma([100e-9, 1e-6, 3e-6])
    assert np.isnan(fit).tolist() == [True, False, True]
    assert np.isnan(specimen).tolist() == [True, False, True]


def test_there_is_no_stated_uncertainty_outside_the_model():
    # The floor's bands may be wider than the model, whose base begins at 202.6 nm.
    wide = from_record(RECORD | {"floor": [[100.0, 9000.0, 1e-6]]})
    fit, specimen = wide.birefringence_sigma([150e-9, 1e-6, 2e-6, 5e-6])
    assert np.isnan(fit).tolist() == [True, False, False, True]
    assert np.isnan(specimen).tolist() == [True, False, False, True]


def test_the_identity_holds_the_base_and_the_coefficients(pair):
    assert pair.identity.name == "fit/MgF2_e"
    assert pair.identity.sources == ("dodge_1984", "synthetic_1999")
    assert "Dodge" in pair.citation
    assert "synthetic_1999" in pair.citation
    assert pickle.loads(pickle.dumps(pair)).identity.digest == pair.identity.digest
    base = published_model(BASE)
    moved = base.with_parameters(intervals=((250e-9, 3e-6),))
    for changes in ({"base_model": moved}, {"coefficients": {"C": 1.2e-2}}):
        changed = pair.with_parameters(**changes)
        assert changed.identity.digest != pair.identity.digest
        assert changed.identity.base == pair.identity.digest
        assert changed.status == "user"


def test_an_override_drops_the_uncertainty(pair):
    changed = pair.with_parameters(coefficients={"A": 2e-3})
    assert dict(changed.coefficients) == COEFFICIENTS | {"A": 2e-3}
    assert np.all(np.isnan(changed.birefringence_sigma(WAVELENGTH)))
    assert math.isnan(changed.reduced_chi2)
    with pytest.raises(OptmatError, match="no coefficient F"):
        pair.with_parameters(coefficients={"F": 1.0})
    with pytest.raises(OptmatError, match="derived from the inputs"):
        pair.with_parameters(intervals=((250e-9, 3e-6),))


def test_a_narrower_birefringence_narrows_the_range(pair):
    changed = pair.with_parameters(birefringence_range=(400e-9, 700e-9))
    assert changed.wavelength_range == (400e-9, 700e-9)


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"base": "malitson_1965/sellmeier"}, "another material"),
        ({"base": "dodge_1984/sellmeier_e"}, "not another axis"),
        ({"base": "dodge_1984/none"}, "no solid formula"),
        ({"temperature_k": 293.15}, "at 292.15 K, not 293.15 K"),
        ({"range_nm": [10.0, 100.0]}, "no wavelength in common"),
        ({"coefficients": {"A": 1.0}}, "needs the coefficients"),
        ({"coefficients": COEFFICIENTS | {"C": math.nan}}, "finite"),
        ({"coefficients": COEFFICIENTS | {"C": 0.25}}, "a pole at 0.5 um"),
        ({"coefficients": COEFFICIENTS | {"E": 1.0}}, "a pole at 1 um"),
        ({"status": "provisional"}, "needs a status_reason"),
        ({"specimen": -3e-3}, "specimen .* not negative"),
        ({"floor": [[150.0, 2000.0, -1e-6]]}, "floor .* not negative"),
        ({"floor": [[150.0, 2000.0, math.nan]]}, "floor .* not negative"),
    ],
)
def test_malformed_pairs_are_refused(changes, message):
    with pytest.raises(DataError, match=message):
        from_record(RECORD | changes)


def test_a_pair_needs_a_base_with_a_temperature(pair):
    with pytest.raises(DataError, match="needs a base model"):
        dataclasses.replace(pair, base_model=None)
    unnamed = dataclasses.replace(pair.base_model, name="mine")
    with pytest.raises(DataError, match="states no temperature"):
        pair.with_parameters(base_model=unnamed)


def test_a_stale_range_is_refused(pair):
    with pytest.raises(DataError, match="not the overlap"):
        dataclasses.replace(pair, birefringence_range=(400e-9, 700e-9))


def test_the_fit_registry_returns_the_stored_pairs(tmp_path, monkeypatch, pair):
    root = tmp_path / "models" / "paired"
    root.mkdir(parents=True)
    provisional = {"status": "provisional", "status_reason": "why", "name": "other"}
    for record in (RECORD, RECORD | provisional):
        text = json.dumps(record)
        (root / f"{record['name']}.json").write_text(text, encoding="utf-8")
    monkeypatch.setattr(paired, "SOLID_DATA_DIRECTORY", tmp_path)
    paired_models.cache_clear()
    registry._all_models.cache_clear()
    try:
        stored = model("fit/MgF2_e")
        assert isinstance(stored, PairedModel)
        assert stored.identity.digest == pair.identity.digest
        assert stored.status == "comparison"
        assert model("fit/other").status == "provisional"
        assert model("fit/SiO2").material == "SiO2"
        assert {"fit/MgF2_e", "fit/other"} <= set(models("MgF2"))
    finally:
        paired_models.cache_clear()
        registry._all_models.cache_clear()


def test_a_recommended_pair_keeps_its_declared_reason(tmp_path, monkeypatch):
    # The recommendation gives a model its own reason. A failed check that the
    # maintainers waived must still be seen beside it.
    root = tmp_path / "models" / "paired"
    root.mkdir(parents=True)
    waiver = "synthetic_1999/check fails: another crystal"
    record = RECORD | {"status": "comparison", "status_reason": waiver}
    (root / "MgF2_e.json").write_text(json.dumps(record), encoding="utf-8")
    monkeypatch.setattr(paired, "SOLID_DATA_DIRECTORY", tmp_path)
    recommended = {"MgF2": ({"o": BASE, "e": "fit/MgF2_e"}, "the best there is")}
    monkeypatch.setattr(_defaults, "defaults", lambda: recommended)
    paired_models.cache_clear()
    try:
        stored = paired_models()["fit/MgF2_e"]
        assert stored.status == "validated"
        assert stored.status_reason == f"the best there is; {waiver}"
    finally:
        paired_models.cache_clear()
