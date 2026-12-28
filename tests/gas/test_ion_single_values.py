# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The argon ions without a static polarizability (OEP 11, phase 6).

The single-value models of Ar5+ and Ar6+, Popmintchev et al.'s alpha_zz at 270 nm
with a 20 % judgement; the bracket of Ar4+ between its neighbours (Q12); V11 as far as
it reaches these ions: none of them has a static value to test, and Ar3+'s value at
270 nm stays a contradicted check that no model uses.
"""

import math
import re
from pathlib import Path

import numpy as np
import pytest

from optmat import _catalogue
from optmat.constants import AU_POLARIZABILITY, E_CHARGE, HBAR, C
from optmat.exceptions import ModelRangeWarning, UnavailableModelError
from optmat.gas.ion_optics import (
    BRACKET_IONS,
    SINGLE_VALUE_IONS,
    SINGLE_VALUE_UNCERTAINTY,
    SingleValueModel,
    band_models,
    single_value_models,
)
from optmat.gas.ions import ion_default, ion_models
from optmat.gas.models.registry import default_model, model, models

_CM1 = 2 * math.pi * HBAR * C * 100
"""One cm^-1 as an energy, J."""

_NAMES = {
    "Ar+4": "series-bracket/Ar+4",
    "Ar+5": "single-value/Ar+5",
    "Ar+6": "single-value/Ar+6",
}

_LINES = {"Ar+4": 121628.7, "Ar+5": 100157.5, "Ar+6": 113905.5}
"""NIST's first lines, cm^-1 (``level_<ion>_first_line``)."""


def _value(key):
    """Return the one value of a curated dataset, scaled."""
    return float(_catalogue.dataset(key).scaled_values()[0])


def _model(ion) -> SingleValueModel:
    """Return an ion's model, typed."""
    return single_value_models()[_NAMES[ion]]


def _au(alpha):
    """Return a polarizability in atomic units."""
    return np.asarray(alpha) / AU_POLARIZABILITY


# ------------------------------------------------------------------------------------
# The registry
# ------------------------------------------------------------------------------------


def test_the_models_in_the_registry():
    assert set(single_value_models()) == set(_NAMES.values())
    assert set(SINGLE_VALUE_IONS) | set(BRACKET_IONS) == set(_NAMES)
    for ion, name in _NAMES.items():
        m = single_value_models()[name]
        assert model(name) is m
        assert ion_models()[name] is m
        assert models(ion) == {name: m}
        assert isinstance(m, SingleValueModel)
        assert m.gas == ion
        assert m.name == name
        assert m.kind == "theory"


@pytest.mark.parametrize("ion", list(_NAMES))
def test_untested_and_no_default(ion):
    # OEP 11, sections 4.1 and 4.7, Q12, Q13: one value with no independent test, or
    # none at all, is untested, never a default, and obtained by name.
    name = _NAMES[ion]
    assert model(name).status == "untested"
    assert "obtained by name" in model(name).status_reason
    with pytest.raises(UnavailableModelError, match=rf"model\('{re.escape(name)}'\)"):
        ion_default(ion)
    with pytest.raises(UnavailableModelError, match="untested"):
        default_model(ion)


# ------------------------------------------------------------------------------------
# The single values of Ar5+ and Ar6+
# ------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("ion", "printed", "electrons"),
    [("Ar+5", 2.46, 13), ("Ar+6", 2.21, 12)],
)
def test_the_single_values(ion, printed, electrons):
    m = _model(ion)
    key = f"popmintchev_2015/alpha_zz_270nm_{ion}"
    # The printed alpha_zz of Table S2, exactly as curated: only the unit's rounding.
    assert _au(m.value) == pytest.approx(printed, rel=1e-12, abs=0.0)
    assert m.value == _value(key) * AU_POLARIZABILITY
    assert m.relative_uncertainty == SINGLE_VALUE_UNCERTAINTY == 0.20
    assert m.first_line == pytest.approx(_LINES[ion] * _CM1, rel=1e-12, abs=0.0)
    assert m.electrons == electrons
    # From the wavelength of the value, 270 nm in vacuum, to zero frequency.
    assert m.wavelength_range == (pytest.approx(270e-9, rel=1e-12, abs=0.0), math.inf)
    assert m.sources["value"] == key
    assert m.sources["first_line"] == f"nist_asd_2026/level_{ion}_first_line"
    assert m.identity.sources == ("nist_asd_2026", "popmintchev_2015")
    assert set(m.reasons) == {"value", "term", "range", "uncertainty"}
    assert "preliminary" in m.reasons["value"]


def test_the_terms():
    # Ar5+ is 2P: alpha_zz is not the sublevel mean. Ar6+ is 1S: it is the
    # polarizability.
    assert "not the mean over the sublevels" in _model("Ar+5").reasons["term"]
    assert "no tensor part" in _model("Ar+6").reasons["term"]


@pytest.mark.parametrize(
    ("ion", "factor"),
    # 1 - (E_270 / E_1)^2 with NIST's lowest line, found to three decimals.
    [("Ar+5", 0.863), ("Ar+6", 0.894)],
)
def test_the_uncertainty_covers_the_static_end(ion, factor):
    # OEP 11, section 4.7: if the value at 270 nm is right, the static value lies
    # below it by at most 1 - w^2/E_1^2 (equation (8)), which the 20 % covers for a
    # first line above 10.3 eV.
    m = _model(ion)
    photon = 2 * math.pi * HBAR * C / 270e-9
    floor = 1 - (photon / m.first_line) ** 2
    assert floor == pytest.approx(factor, abs=0.0005)
    assert floor >= 1 - SINGLE_VALUE_UNCERTAINTY
    threshold = photon / math.sqrt(SINGLE_VALUE_UNCERTAINTY)
    assert threshold / E_CHARGE == pytest.approx(10.27, abs=0.005)
    assert m.first_line > threshold
    assert f"{factor:.3f}" in m.reasons["range"]
    # The intercombination line is the lowest, so its factor is the wider; the line
    # that keeps the multiplicity would give a narrower one.
    same_spin = _value(f"nist_asd_2026/level_{ion}_first_line_same_spin") * _CM1
    assert same_spin > m.first_line
    assert "intercombination" in m.reasons["range"]


# ------------------------------------------------------------------------------------
# The bracket of Ar4+ (Q12)
# ------------------------------------------------------------------------------------


def test_the_bracket_of_ar4():
    m = _model("Ar+4")
    upper = _value("wang_2021/ccsdt_Ar+3")
    lower = _value("popmintchev_2015/alpha_zz_270nm_Ar+5")
    # The trend the bracket rests on: Ar3+'s static value above Ar5+'s at 270 nm.
    assert upper > lower
    # The middle and the half-width, the same arithmetic: only rounding.
    assert _au(m.value) == pytest.approx((upper + lower) / 2, rel=1e-14, abs=0.0)
    half = _au(m.value) * m.relative_uncertainty
    assert half == pytest.approx((upper - lower) / 2, rel=1e-13, abs=0.0)
    # OEP 11, Q12: 3.0 +- 0.55 a.u. The value to its printed digit; the half-width,
    # 0.5445 a.u., is printed rounded up.
    assert float(_au(m.value)) == pytest.approx(3.0, abs=0.05)
    assert 0.54 < float(half) <= 0.55
    assert m.first_line == pytest.approx(_LINES["Ar+4"] * _CM1, rel=1e-12, abs=0.0)
    assert m.electrons == 14
    assert m.wavelength_range == (pytest.approx(270e-9, rel=1e-12, abs=0.0), math.inf)
    assert m.sources["upper"] == "wang_2021/ccsdt_Ar+3"
    assert m.sources["lower"] == "popmintchev_2015/alpha_zz_270nm_Ar+5"
    assert m.identity.sources == ("nist_asd_2026", "popmintchev_2015", "wang_2021")
    assert set(m.reasons) == {"value", "expectation", "range", "term"}
    assert "not a bound" in m.reasons["expectation"]


def test_the_series_falls_with_the_charge():
    # At 800 nm the models of Ar+3 (untested band), Ar+4, Ar+5 and Ar+6 fall with the
    # charge, as the trend Q12 rests on says; Ar+4 lies inside its bracket.
    higher = ("Ar+4", "Ar+5", "Ar+6")
    alpha = [
        float(band_models()["sum-rule-band/Ar+3"].polarizability(800e-9)),
        *(float(_model(ion).polarizability(800e-9)) for ion in higher),
    ]
    assert alpha == sorted(alpha, reverse=True)


# ------------------------------------------------------------------------------------
# Evaluation
# ------------------------------------------------------------------------------------

_WAVELENGTHS = np.array([math.inf, 2e-6, 1030e-9, 800e-9, 400e-9, 270e-9])


@pytest.mark.parametrize("ion", list(_NAMES))
def test_the_value_is_flat(ion):
    m = _model(ion)
    alpha = m.polarizability(_WAVELENGTHS)
    np.testing.assert_array_equal(alpha, m.value)
    np.testing.assert_array_equal(m.complex_polarizability(_WAVELENGTHS), m.value)
    slope = m.dpolarizability_domega(_WAVELENGTHS)
    np.testing.assert_array_equal(slope, 0.0)
    assert slope.dtype == np.complex128
    u = m.polarizability_uncertainty(_WAVELENGTHS)
    np.testing.assert_array_equal(np.imag(u), 0.0)
    np.testing.assert_array_equal(np.real(u), m.value * m.relative_uncertainty)
    assert m.polarizability(800e-9).shape == ()


@pytest.mark.parametrize("ion", list(_NAMES))
def test_outside_the_range(ion):
    m = _model(ion)
    # Shorter than 270 nm, above the first line's wavelength: the warning, the value.
    with pytest.warns(ModelRangeWarning, match=re.escape(m.name)):
        alpha = m.polarizability(200e-9)
    assert float(alpha) == m.value
    # At and beyond the first line: NaN in every quantity.
    line = 2 * math.pi * HBAR * C / m.first_line
    beyond = np.array([line, 0.9 * line])
    with pytest.warns(ModelRangeWarning):
        assert np.all(np.isnan(m.polarizability(beyond)))
    with pytest.warns(ModelRangeWarning):
        assert np.all(np.isnan(np.real(m.dpolarizability_domega(beyond))))
    with pytest.warns(ModelRangeWarning):
        assert np.all(np.isnan(np.real(m.polarizability_uncertainty(beyond))))


def test_an_ion_has_no_index():
    m = model("single-value/Ar+6")
    with pytest.raises(UnavailableModelError, match="no equation of state"):
        m.refractivity(800e-9)
    with pytest.raises(UnavailableModelError, match="no equation of state"):
        m.refractive_index(800e-9)


def test_the_identities_differ():
    identities = [m.identity for m in single_value_models().values()]
    assert len({i.digest for i in identities}) == len(_NAMES)
    assert all(i.kind == "gas_refractive" for i in identities)
    assert {i.name for i in identities} == set(_NAMES.values())


# ------------------------------------------------------------------------------------
# V11, as far as it reaches these ions
# ------------------------------------------------------------------------------------


def test_v11_no_static_value_to_test():
    # V11 compares the value at 270 nm with the band of the static value for each ion
    # with both. Ar4+, Ar5+ and Ar6+ have no static value in the record, so the check
    # cannot be made for them, and their models are untested (above).
    wang = {d.material for d in _catalogue.source("wang_2021").datasets}
    assert not {"Ar+4", "Ar+5", "Ar+6"} & wang
    popmintchev = {d.material for d in _catalogue.source("popmintchev_2015").datasets}
    assert "Ar+4" not in popmintchev


def test_v11_ar3_stays_contradicted_and_unused():
    # The row of Ar3+ at 270 nm is curated as a check, recorded as contradicted, and
    # no model rests on it (OEP 11, section 4.7; TC-1148).
    dataset = _catalogue.dataset("popmintchev_2015/alpha_zz_270nm_Ar+3")
    assert dataset.use == "check"
    assert "CONTRADICTED" in dataset.notes
    every = {**band_models(), **single_value_models()}
    for m in every.values():
        assert dataset.key not in m.sources.values()


# ------------------------------------------------------------------------------------
# The manual's table
# ------------------------------------------------------------------------------------

_DOCS = Path(__file__).resolve().parents[2] / "docs"


def _table():
    lines = [
        "| Ion | Model | Value (a.u.) | Its uncertainty | First line (eV) "
        "| Range | `status` |",
        "|---|---|---|---|---|---|---|",
    ]
    for ion, name in _NAMES.items():
        m = single_value_models()[name]
        lines.append(
            f"| {ion} | `{name}` | {float(_au(m.value)):.4g} "
            f"| {100 * m.relative_uncertainty:.2g} % "
            f"| {m.first_line / E_CHARGE:.2f} "
            f"| {m.wavelength_range[0] * 1e9:g} nm to static | {m.status} |"
        )
    return "\n".join(lines) + "\n"


def test_the_manuals_table_is_current():
    text = (_DOCS / "ions.md").read_text(encoding="utf-8")
    start = "<!-- ion-single-value-models:start -->\n"
    end = "<!-- ion-single-value-models:end -->"
    assert text[text.index(start) + len(start) : text.index(end)] == _table()
