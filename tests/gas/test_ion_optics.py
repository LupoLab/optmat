# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The optics of the ions at the driver where a static value exists (OEP 11, phase 5).

The band models of Ne+, Ne2+, Ne3+, Ne6+, Ar+, Ar2+ and Ar3+; the cubic response of
the ions of neon and argon; the curated values they rest on. The checks of OEP 11's
section 8 are named where they are made: V5 (for the neutrals), V11 and V20.
"""

import math
import re
import warnings
from pathlib import Path

import numpy as np
import pytest

from optmat import _catalogue
from optmat.constants import (
    AU_ANGULAR_FREQUENCY,
    AU_POLARIZABILITY,
    E_CHARGE,
    HBAR,
    C,
)
from optmat.exceptions import ModelRangeWarning, UnavailableModelError
from optmat.gas.gases import Gas
from optmat.gas.ion_optics import (
    BAND_IONS,
    STATIC_UNCERTAINTY_FLOOR,
    SumRuleBandModel,
    band_models,
    single_value_models,
    tarazkar_cubic_response,
)
from optmat.gas.ions import (
    ion_default,
    ion_hyperpolarizability,
    ion_models,
    polarizability_band,
)
from optmat.gas.models.registry import default_model, model, models
from optmat.gas.nonlinear import hyperpolarizability_models

_CM1 = 2 * math.pi * HBAR * C * 100
"""One cm^-1 as an energy, J."""

_N2_PER_AU = 8.28e-23
"""cm^2/W per a.u.: Tarazkar et al.'s Eq. (5), Popmintchev et al.'s supplement p. 8."""


def _value(key):
    """Return the one value of a curated dataset, scaled."""
    return float(_catalogue.dataset(key).scaled_values()[0])


def _band(ion):
    """Return an ion's band model, typed."""
    return band_models()[f"sum-rule-band/{ion}"]


def _au(alpha):
    """Return a polarizability in atomic units."""
    return np.asarray(alpha) / AU_POLARIZABILITY


# ------------------------------------------------------------------------------------
# The curated values (TC-1143, TC-1144, TC-1145)
# ------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("key", "printed"),
    [
        ("wang_2021/hf_Ne+2", 0.8305),
        ("wang_2021/ccsdt_Ne+2", 0.8373),
        ("wang_2021/calc_medved_2000_Ne+2", 0.82),
        ("wang_2021/hf_Ne+3", 0.71444),
        ("wang_2021/ccsdt_Ne+3", 0.68325),
        ("wang_2021/hf_Ne+6", 0.5251),
        ("wang_2021/ccsdt_Ne+6", 0.4500),
        ("wang_2021/chf_markiewicz_1981_Ne+6", 0.5251),
        ("wang_2021/uhf_drake_1968_Ne+6", 0.471),
        ("wang_2021/hf_Ar+2", 4.806),
        ("wang_2021/ccsdt_Ar+2", 4.747),
        ("wang_2021/chf_stewart_1975_Ar+2", 4.78),
        ("wang_2021/calc_medved_2000_Ar+2", 4.69),
        ("wang_2021/hf_Ar+3", 3.713),
        ("wang_2021/ccsdt_Ar+3", 3.549),
        ("wang_2021/chf_stewart_1975_Ar+3", 3.60),
        ("popmintchev_2015/alpha_zz_270nm_Ar", 12.06),
        ("popmintchev_2015/alpha_zz_270nm_Ar+", 7.18),
        ("popmintchev_2015/alpha_zz_270nm_Ar+2", 5.01),
        ("popmintchev_2015/alpha_zz_270nm_Ar+3", 3.03),
        ("popmintchev_2015/alpha_zz_270nm_Ar+5", 2.46),
        ("popmintchev_2015/alpha_zz_270nm_Ar+6", 2.21),
        ("popmintchev_2015/n2_270nm_Ar", 22.22e-20),
        ("popmintchev_2015/n2_270nm_Ar+3", 0.28e-20),
        ("popmintchev_2015/n2_270nm_Ar+6", -0.032e-20),
        ("tarazkar_2016/n2_static_Ne+", 0.802e-21),
        ("tarazkar_2016/n2_lambda_min_Ne+3", -0.151e-21),
        ("tarazkar_2016/n2_static_Ar+", 16.543e-21),
        ("tarazkar_2016/n2_lambda_min_Ar+", 34.540e-21),
        ("tarazkar_2016/n2_static_Ar+6", -0.268e-21),
    ],
)
def test_the_curated_values(key, printed):
    # The printed values, read on the tables' images; only the scale's rounding.
    assert _value(key) == pytest.approx(printed, rel=1e-12, abs=0.0)


def test_the_curated_sets_are_whole():
    wang = {d.material for d in _catalogue.source("wang_2021").datasets}
    assert {"Ne+2", "Ne+3", "Ne+6", "Ar+2", "Ar+3"} <= wang
    # Every ion of helium, neon and argon has both of Tarazkar et al.'s columns.
    ids = {d.id for d in _catalogue.source("tarazkar_2016").datasets}
    for ion in ["He+", *(f"Ne+{q}" for q in ("", 2, 3, 4, 5, 6))] + [
        f"Ar+{q}" for q in ("", 2, 3, 4, 5, 6)
    ]:
        assert {f"n2_static_{ion}", f"n2_lambda_min_{ion}"} <= ids
    popmintchev = _catalogue.source("popmintchev_2015").datasets
    assert len(popmintchev) == 12
    assert {d.use for d in popmintchev} == {"check"}


# ------------------------------------------------------------------------------------
# The band models (TC-1146)
# ------------------------------------------------------------------------------------

_STATIC = {
    "Ne+": 1.311,
    "Ne+2": 0.8373,
    "Ne+3": 0.68325,
    "Ne+6": 0.4500,
    "Ar+": 6.834,
    "Ar+2": 4.747,
    "Ar+3": 3.549,
}
"""Wang et al.'s CCSD(T) values, a.u. (Table 3)."""

_LINES = {
    "Ne+": 217047.598,
    "Ne+2": 204290.0,
    "Ne+3": 183862.7,
    "Ne+6": 111708.0,
    "Ar+": 108721.537,
    "Ar+2": 113800.52,
    "Ar+3": 117563.4,
}
"""NIST's first lines, cm^-1 (``level_<ion>_first_line``)."""


def test_the_band_models_in_the_registry():
    assert set(band_models()) == {f"sum-rule-band/{ion}" for ion in BAND_IONS}
    # With the untested models of Ar+4 to Ar+6 (phase 6; test_ion_single_values.py).
    assert set(ion_models()) == {"exact/He+", *band_models(), *single_value_models()}
    for ion in BAND_IONS:
        name = f"sum-rule-band/{ion}"
        assert model(name) is band_models()[name]
        assert models(ion) == {name: band_models()[name]}
        assert isinstance(model(name), SumRuleBandModel)
        if ion in ("Ne+3", "Ar+3"):
            continue
        assert ion_default(ion) == name
        assert default_model(ion) is model(name)


@pytest.mark.parametrize("ion", ["Ne+3", "Ar+3"])
def test_an_untested_band_is_no_default(ion):
    # OEP 11, Q13: an untested model is never a default; it is obtained by name.
    name = f"sum-rule-band/{ion}"
    assert model(name).status == "untested"
    with pytest.raises(UnavailableModelError, match=rf"model\('{re.escape(name)}'\)"):
        ion_default(ion)
    with pytest.raises(UnavailableModelError, match="untested"):
        default_model(ion)


@pytest.mark.parametrize("ion", list(BAND_IONS))
def test_the_inputs(ion):
    m = band_models()[f"sum-rule-band/{ion}"]
    gas, charge = BAND_IONS[ion]
    assert m.gas == ion
    # The CCSD(T) value, exactly as curated.
    assert _au(m.static) == pytest.approx(_STATIC[ion], rel=1e-12, abs=0.0)
    assert m.first_line == pytest.approx(_LINES[ion] * _CM1, rel=1e-12, abs=0.0)
    assert m.electrons == {Gas.Ne: 10, Gas.Ar: 18}[gas] - charge
    # The range ends at the first line.
    low, high = m.wavelength_range
    assert low == pytest.approx(1e-2 / _LINES[ion], rel=1e-12, abs=0.0)
    assert high == math.inf
    assert m.sources["first_line"] == f"nist_asd_2026/level_{ion}_first_line"
    assert m.kind == "theory"
    assert set(m.reasons) >= {"band", "static", "first_line", "sublevels", "dispersion"}


def test_the_statuses():
    statuses = {ion: band_models()[f"sum-rule-band/{ion}"].status for ion in BAND_IONS}
    assert statuses == {
        "Ne+": "validated",
        "Ne+2": "provisional",
        "Ne+3": "untested",
        "Ne+6": "provisional",
        "Ar+": "validated",
        "Ar+2": "provisional",
        "Ar+3": "untested",
    }
    assert "bounded, not calibrated" in default_model("Ar+").status_reason
    assert "lower level" in default_model("Ar+2").status_reason
    # Section 4.1: one published calculation, with no independent test that holds.
    assert "the only value there is" in _band("Ne+3").status_reason
    assert "contradicts" in _band("Ar+3").status_reason
    assert "comparison" in _band("Ne+3").reasons


@pytest.mark.parametrize(
    ("ion", "expected"),
    [
        # The measurement 7.2 over 6.834 (above the 5 % floor of Ar+).
        ("Ar+", 7.2 / 6.834 - 1),
        # The calculations 0.82 against 0.8373.
        ("Ne+2", 1 - 0.82 / 0.8373),
        # Nothing quoted: the floor.
        ("Ne+3", 0.02),
        # Two Hartree-Fock values, the farther 0.5251 against 0.4500.
        ("Ne+6", 0.5251 / 0.4500 - 1),
        # 4.69 and 4.78 against 4.747: 1.2 %, under the floor.
        ("Ar+2", 0.02),
        # 3.60 against 3.549: 1.4 %, under the floor.
        ("Ar+3", 0.02),
        # 1.30 and 1.33 a.u. against 1.311: under the floor.
        ("Ne+", 0.02),
    ],
)
def test_the_static_uncertainty(ion, expected):
    m = band_models()[f"sum-rule-band/{ion}"]
    # The rule of OEP 11, Q5, on the printed values: only rounding.
    assert m.static_relative_uncertainty == pytest.approx(expected, rel=1e-12, abs=0.0)
    assert m.static_relative_uncertainty >= STATIC_UNCERTAINTY_FLOOR[ion]
    assert f"at least {STATIC_UNCERTAINTY_FLOOR[ion]:g}" in m.reasons["static"]


def test_ne6_takes_the_intercombination_line():
    # The lowest line is a bound; the lowest that keeps the multiplicity is not.
    m = _band("Ne+6")
    assert m.first_line / E_CHARGE == pytest.approx(13.85, abs=0.005)
    same_spin = _value("nist_asd_2026/level_Ne+6_first_line_same_spin") * _CM1
    assert same_spin > 1.9 * m.first_line
    assert "intercombination" in m.reasons
    assert "intercombination" not in _band("Ne+").reasons
    assert "comparison" in _band("Ar+3").reasons


_WAVELENGTHS = np.array([math.inf, 2e-6, 1030e-9, 800e-9, 400e-9, 270e-9, 200e-9])


@pytest.mark.parametrize("ion", list(BAND_IONS))
def test_the_value_is_the_band_centre(ion):
    m = band_models()[f"sum-rule-band/{ion}"]
    wavelength = _WAVELENGTHS[m.wavelength_range[0] < _WAVELENGTHS]
    alpha = m.polarizability(wavelength)
    low, high = m.bounds(wavelength)
    np.testing.assert_array_equal(
        low, polarizability_band(wavelength, m.static, m.first_line, m.electrons)[0]
    )
    # The geometric mean, to the floating point of two square roots.
    np.testing.assert_allclose(alpha, np.sqrt(low * high), rtol=1e-14, atol=0.0)
    assert np.all((low <= alpha) & (alpha <= high))
    assert alpha[0] == m.static
    assert np.all(np.diff(alpha) > 0)
    np.testing.assert_allclose(
        m.relative_half_width(wavelength), (high / low - 1) / 2, rtol=1e-15, atol=0.0
    )
    assert m.relative_half_width(math.inf) == 0.0


@pytest.mark.parametrize("ion", list(BAND_IONS))
def test_the_uncertainty(ion):
    m = band_models()[f"sum-rule-band/{ion}"]
    wavelength = _WAVELENGTHS[m.wavelength_range[0] < _WAVELENGTHS]
    u = m.polarizability_uncertainty(wavelength)
    np.testing.assert_array_equal(np.imag(u), 0.0)
    expected = m.polarizability(wavelength) * (
        m.relative_half_width(wavelength) + m.static_relative_uncertainty
    )
    # The same arithmetic in another order.
    np.testing.assert_allclose(np.real(u), expected, rtol=1e-13, atol=0.0)
    assert np.real(u[0]) == pytest.approx(
        m.static * m.static_relative_uncertainty, rel=1e-15, abs=0.0
    )


def test_the_half_widths_at_the_drivers():
    # OEP 11, section 4.7: well under 1 % at 800 nm, a few per cent at 270 nm; Ne6+
    # wider with its intercombination line.
    half = {
        ion: float(band_models()[f"sum-rule-band/{ion}"].relative_half_width(w))
        for ion in BAND_IONS
        for w in (800e-9,)
    }
    assert max(half.values()) < 0.0065
    at_270 = {
        ion: float(band_models()[f"sum-rule-band/{ion}"].relative_half_width(270e-9))
        for ion in BAND_IONS
    }
    assert at_270["Ar+"] == pytest.approx(0.0592, abs=0.0001)
    assert at_270["Ne+"] == pytest.approx(0.0129, abs=0.0001)
    assert at_270["Ne+6"] == pytest.approx(0.0600, abs=0.0001)


def test_beyond_the_first_line():
    m = _band("Ar+")
    line = m.wavelength_range[0]
    with pytest.warns(ModelRangeWarning):
        m.polarizability(0.9 * line)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ModelRangeWarning)
        assert math.isnan(float(m.polarizability(0.9 * line)))
        assert math.isnan(float(m.polarizability(0.5 * line)))
        assert math.isnan(float(np.real(m.polarizability_uncertainty(0.9 * line))))
        assert math.isnan(float(np.real(m.dpolarizability_domega(0.9 * line))))
    with pytest.raises(ValueError, match="first line"):
        m.bounds(0.9 * line)


@pytest.mark.parametrize("ion", list(BAND_IONS))
def test_the_derivative(ion):
    m = band_models()[f"sum-rule-band/{ion}"]
    wavelength = np.array([2e-6, 800e-9, 270e-9])
    omega = 2 * np.pi * C / wavelength
    step = 1e-4 * omega
    up = m.polarizability(2 * np.pi * C / (omega + step))
    down = m.polarizability(2 * np.pi * C / (omega - step))
    central = (up - down) / (2 * step)
    slope = m.dpolarizability_domega(wavelength)
    np.testing.assert_array_equal(np.imag(slope), 0.0)
    # A central difference's truncation, (step/omega)^2 times the curvature: 1e-7.
    np.testing.assert_allclose(np.real(slope), central, rtol=1e-6, atol=0.0)
    assert float(np.real(m.dpolarizability_domega(math.inf))) == 0.0
    assert np.real(slope).dtype == np.float64
    assert AU_ANGULAR_FREQUENCY > 0


def test_an_ion_has_no_index():
    m = default_model("Ar+2")
    with pytest.raises(UnavailableModelError, match="no equation of state"):
        m.refractivity(800e-9)
    with pytest.raises(UnavailableModelError, match="no equation of state"):
        m.refractive_index(800e-9)


def test_the_ions_still_without_a_polarizability():
    # Ar+4 to Ar+6 have untested models since phase 6 (test_ion_single_values.py).
    for ion in ("Ne+4", "Ne+5"):
        assert models(ion) == {}
        with pytest.raises(UnavailableModelError, match="none in hand"):
            ion_default(ion)


def test_the_identities_differ():
    identities = [band_models()[f"sum-rule-band/{ion}"].identity for ion in BAND_IONS]
    assert len({i.digest for i in identities}) == len(BAND_IONS)
    assert all(i.sources == ("nist_asd_2026", "wang_2021") for i in identities)
    assert all(i.kind == "gas_refractive" for i in identities)


# ------------------------------------------------------------------------------------
# V5 for the neutrals: the fitted models inside their bands, 2000 to 125 nm
# ------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("gas", "level", "electrons", "lowest", "highest"),
    [
        # The positions within the band, (alpha - lower)/(upper - lower), found.
        ("He", "level_He_1s2p_1P1", 2, 0.444, 0.445),
        ("Ne", "level_Ne_odd_J1", 10, 0.297, 0.338),
        ("Ar", "level_Ar_odd_J1", 18, 0.241, 0.393),
    ],
)
def test_v5_the_neutral_fits_inside_their_bands(gas, level, electrons, lowest, highest):
    # Each fit's own static value and NIST's first odd J = 1 level. For helium the
    # singlet is used: the intercombination level 1s2p 3P1 lies 2048 cm^-1 below it,
    # and a lower E_1 only raises the upper bound, so the test is the stricter.
    fit = default_model(gas)
    line = _value(f"nist_asd_2026/{level}") * _CM1
    wavelength = np.geomspace(2000e-9, 125e-9, 200)
    static = float(fit.polarizability(math.inf))
    alpha = fit.polarizability(wavelength)
    low, high = polarizability_band(wavelength, static, line, electrons)
    position = (alpha - low) / (high - low)
    # Well inside, with the positions found to three decimals.
    assert position.min() == pytest.approx(lowest, abs=0.001)
    assert position.max() == pytest.approx(highest, abs=0.001)
    assert np.all((position > 0.2) & (position < 0.5))


# ------------------------------------------------------------------------------------
# V11: the ions' polarizabilities at 270 nm (popmintchev_2015)
# ------------------------------------------------------------------------------------


def test_v11_argon_ions_at_270_nm():
    alpha_zz = {
        ion: _value(f"popmintchev_2015/alpha_zz_270nm_{ion}")
        for ion in ("Ar+", "Ar+2", "Ar+3")
    }
    for ion in ("Ar+", "Ar+2"):
        low, high = _au(_band(ion).bounds(270e-9))
        assert low < alpha_zz[ion] < high
        u = np.real(_band(ion).polarizability_uncertainty(270e-9))
        centre = _au(_band(ion).polarizability(270e-9))
        assert abs(alpha_zz[ion] - centre) < _au(u)
    # Ar3+: below the lower bound, where no polarizability below the first line can
    # lie; recorded as contradicted (TC-1148). 15 % below, to the printed digits.
    low, _ = _au(_band("Ar+3").bounds(270e-9))
    assert alpha_zz["Ar+3"] / low - 1 == pytest.approx(-0.152, abs=0.001)


def test_v11_neutral_argon_at_270_nm():
    # The same calculation for the neutral against optmat's fitted model: 0.8 % above,
    # within what a single-configuration response of argon gives (TC-1148).
    fit = _au(default_model("Ar").polarizability(270e-9))
    printed = _value("popmintchev_2015/alpha_zz_270nm_Ar")
    assert printed / fit - 1 == pytest.approx(0.0084, abs=0.0005)


# ------------------------------------------------------------------------------------
# The cubic response (TC-1147) and V20
# ------------------------------------------------------------------------------------

_CUBIC = {
    "Ne+": (0.802, 1.126, 5.0),
    "Ne+2": (0.132, 0.156, 1.0),
    "Ne+3": (-0.049, -0.151, 1.0),
    "Ne+4": (-0.009, -0.033, 1.0),
    "Ne+5": (-0.009, -0.024, 1.0),
    "Ne+6": (0.011, 0.034, 1.0),
    "Ar+": (16.543, 34.540, 100.0),
    "Ar+2": (4.234, 7.210, 15.0),
    "Ar+3": (1.011, 1.188, 20.0),
    "Ar+4": (0.198, 0.264, 4.0),
    "Ar+5": (-0.046, -0.156, 4.0),
    "Ar+6": (-0.268, -0.613, 4.0),
}
"""Table II (1e-9 cm^2/TW, static and at lambda_min); the uncertainty of Q5 (a.u.)."""


@pytest.mark.parametrize("ion", list(_CUBIC))
def test_the_cubic_response(ion):
    static, shortest, uncertainty = _CUBIC[ion]
    response = ion_hyperpolarizability(ion)
    assert response == tarazkar_cubic_response(ion)
    assert response.ion == ion
    # Eq. (5) of the paper; only the scale's rounding.
    assert response.gamma3 == pytest.approx(
        static * 1e-21 / _N2_PER_AU, rel=1e-12, abs=0
    )
    assert response.band == pytest.approx(
        (response.gamma3, shortest * 1e-21 / _N2_PER_AU), rel=1e-12, abs=0
    )
    assert math.isnan(response.support[0])
    assert response.support[1] == math.inf
    assert response.uncertainty == uncertainty
    assert response.status == "untested"
    assert set(response.reasons) == {"static", "support", "uncertainty", "method"}
    assert response.sources["gamma3"].startswith(f"tarazkar_2016/n2_static_{ion},")


def test_the_cubic_response_values():
    # OEP 11, section 4.8: Ar+ 199.8 a.u. static, 417.1 at lambda_min.
    response = ion_hyperpolarizability("Ar+")
    assert response.gamma3 == pytest.approx(199.8, abs=0.05)
    assert response.band[1] == pytest.approx(417.1, abs=0.05)


@pytest.mark.parametrize("species", ["Kr+", "Ar", "Ne+7", "He+2"])
def test_the_cubic_response_refused(species):
    with pytest.raises(UnavailableModelError, match="no cubic response"):
        tarazkar_cubic_response(species)


@pytest.mark.parametrize(
    ("gas", "dataset", "departure"),
    [
        # Table II's neutral rows read back with Eq. (5), against optmat's fits:
        # He 0.8 % low, Ne 1.3 % high, Ar 0.6 % low.
        (Gas.He, "n2_static_He", -0.0081),
        (Gas.Ne, "n2_static_Ne", 0.0131),
        (Gas.Ar, "n2_static_Ar", -0.0055),
    ],
)
def test_v20_the_neutrals_against_optmat(gas, dataset, departure):
    fit = float(hyperpolarizability_models()[gas].gamma_au("static", math.inf))
    table = _value(f"tarazkar_2016/{dataset}") / _N2_PER_AU
    # The departures found, to the table's three or four printed digits.
    assert table / fit - 1 == pytest.approx(departure, abs=0.0005)
    # The method's closed-shell error is far inside the ions' uncertainties.
    assert abs(table / fit - 1) < 0.015


@pytest.mark.parametrize("ion", ["Ar+", "Ar+2", "Ar+3", "Ar+5", "Ar+6"])
def test_v20_the_two_calculations_of_argon(ion):
    # The earlier calculation at 270 nm lies within the band widened by the
    # uncertainty of Q5: the uncertainty covers the disagreement, which is what it
    # is built from.
    response = ion_hyperpolarizability(ion)
    earlier = _value(f"popmintchev_2015/n2_270nm_{ion}") / _N2_PER_AU
    low, high = sorted(response.band)
    assert low - response.uncertainty <= earlier <= high + response.uncertainty


# ------------------------------------------------------------------------------------
# The manual's table
# ------------------------------------------------------------------------------------

_DOCS = Path(__file__).resolve().parents[2] / "docs"


def _band_table():
    lines = [
        "| Ion | Static (a.u.) | Its uncertainty | First line (eV) "
        "| Half-width at 800 nm | at 270 nm | `status` |",
        "|---|---|---|---|---|---|---|",
    ]
    for ion in BAND_IONS:
        m = _band(ion)
        lines.append(
            f"| {ion} | {float(_au(m.static)):g} "
            f"| {100 * m.static_relative_uncertainty:.2g} % "
            f"| {m.first_line / E_CHARGE:.2f} "
            f"| {100 * float(m.relative_half_width(800e-9)):.2g} % "
            f"| {100 * float(m.relative_half_width(270e-9)):.2g} % | {m.status} |"
        )
    return "\n".join(lines) + "\n"


def test_the_manuals_table_is_current():
    text = (_DOCS / "ions.md").read_text(encoding="utf-8")
    start, end = "<!-- ion-band-models:start -->\n", "<!-- ion-band-models:end -->"
    assert text[text.index(start) + len(start) : text.index(end)] == _band_table()
