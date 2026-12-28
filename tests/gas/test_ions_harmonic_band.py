# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""He+ in the harmonic band as the registry entry ``euv/He+`` (OEP 11, phase 7, first
part).

The checks of OEP 11's section 8 are named where they are made: V13 (the two sum
rules, to 1e-8), V24 as far as it concerns He+ (its two coverages and its completion),
and V4 as the registry form states it (the sums scaled with the reduced mass, and the
agreement with ``exact/He+`` below the first line). V12, the cubic response, is not
carried by the entry and is unchanged.
"""

import dataclasses
import math
import warnings

import numpy as np
import pytest
from scipy import constants, integrate

from optmat.constants import AU_ANGULAR_FREQUENCY, AU_POLARIZABILITY, EPS0, C
from optmat.datasets import datasets
from optmat.exceptions import (
    ArgumentError,
    ModelAbsorptionWarning,
    ModelRangeWarning,
    OptmatError,
    UnavailableModelError,
)
from optmat.gas.euv import EV_PER_HARTREE
from optmat.gas.ions import (
    HELIUM_NUCLEUS_MASS_RATIO,
    HydrogenLikeModel,
    hydrogen_like_cross_section,
    hydrogen_like_ionization_energy,
    hydrogen_line_strengths,
    ion_models,
)
from optmat.gas.models import euv_ions
from optmat.gas.models.euv import LINE_KINDS
from optmat.gas.models.euv_ions import HydrogenLikeEUVModel, ion_euv_entries
from optmat.gas.models.oscillator import angular_frequency_au
from optmat.gas.models.registry import (
    default_model,
    model,
    models,
    spectral_structure,
)

RECOIL = 1 + 1 / HELIUM_NUCLEUS_MASS_RATIO
SCALE = 4 / RECOIL  # the ion's hartree per hydrogen's
RELATIVITY = (2 * constants.fine_structure) ** 2


def _entry() -> HydrogenLikeEUVModel:
    entry = model("euv/He+")
    assert isinstance(entry, HydrogenLikeEUVModel)
    return entry


def _exact() -> HydrogenLikeModel:
    exact = model("exact/He+")
    assert isinstance(exact, HydrogenLikeModel)
    return exact


def _wavelength(energy_ev):
    return (
        2
        * np.pi
        * C
        / (np.asarray(energy_ev, dtype=float) * constants.e / constants.hbar)
    )


def _dataset_ev(key):
    (dataset,) = [d for d in datasets() if d.key == key]
    return dataset


# ------------------------------------------------------------------------------------
# The registry
# ------------------------------------------------------------------------------------


def test_the_entry_is_in_the_registry_and_not_a_second_default():
    entry = _entry()
    assert ion_euv_entries() == {"euv/He+": entry}
    assert models("He+") == {"exact/He+": _exact(), "euv/He+": entry}
    # The default of He+ stays exact/He+ (OEP 11, Q13): euv/He+ is asked for by name.
    assert default_model("He+") is _exact()
    assert spectral_structure("He+") is entry.structure
    assert entry.structure.gas == "He+" and entry.structure.model == "euv/He+"
    assert len(entry.structure.digest) == 64
    assert (entry.status, entry.kind, entry.charge) == ("validated", "theory", 2)
    assert entry.mass_ratio == HELIUM_NUCLEUS_MASS_RATIO
    assert entry.absorbing
    assert "euv/He+" not in ion_models()  # the ion's optical models stay as they were
    with pytest.raises(OptmatError, match="no model named"):
        model("euv/Ne+")  # Ne+ and Ar+ wait for their data (phase 7, first part)
    # The gases' entries are found as before.
    assert model("euv/He").gas == "He"


def test_an_ion_has_no_index():
    # An ion's model gives the quantities of one particle only (OEP 11, section 6).
    entry = _entry()
    with pytest.raises(UnavailableModelError, match="no equation of state"):
        entry.refractivity(20e-9)
    with pytest.raises(UnavailableModelError, match="no equation of state"):
        entry.refractive_index(20e-9)


def test_the_absorption_intervals_must_hold_the_qualified_ones():
    entry = _entry()
    low, high = entry.intervals[0]
    with pytest.raises(ValueError, match="must contain the qualified"):
        dataclasses.replace(entry, absorption_intervals=((low, 0.5 * (low + high)),))


# ------------------------------------------------------------------------------------
# The distribution: V13 and the closed forms
# ------------------------------------------------------------------------------------


def test_v13_the_two_sum_rules():
    entry = _entry()
    # S(0) = N: with the reduced mass the strengths of the relative coordinate sum to
    # 1 + m_e/M (TC-1163). S(-2) = alpha(0) of exact/He+. Both to 1e-8 (section 8);
    # the quadrature gives a few parts in 1e14.
    static = float(_exact().polarizability(math.inf)) / AU_POLARIZABILITY
    assert entry.dipole_sum(0).value == pytest.approx(RECOIL, rel=1e-8, abs=0.0)
    assert entry.dipole_sum(-2).value == pytest.approx(static, rel=1e-8, abs=0.0)
    trk, trk_target = entry.completion.thomas_reiche_kuhn
    s2, s2_target = entry.completion.static_polarizability
    assert trk == pytest.approx(trk_target, rel=1e-8, abs=0.0)
    assert s2 == pytest.approx(s2_target, rel=1e-8, abs=0.0)
    assert (trk_target, s2_target) == (
        pytest.approx(RECOIL, rel=1e-15, abs=0.0),
        static,
    )
    # S(-4): hydrogen's 319/12 (TC-1104), scaled by (1 + m_e/M) s^-4.
    assert entry.dipole_sum(-4).value == pytest.approx(
        RECOIL * SCALE**-4 * 319 / 12, rel=1e-8, abs=0.0
    )


def test_the_mean_density_is_the_lines_scaled_density():
    # n^3 f_n = g-bar(E_n) for every n carried (the module docstring's identity); the
    # strengths at large n lose about 1e-11 to the powers in their closed form.
    n = np.arange(2, 2001, dtype=float)
    energies = 0.5 * (1 - 1 / n**2)
    np.testing.assert_allclose(
        euv_ions._mean_density(energies),
        n**3 * hydrogen_line_strengths(n),
        rtol=1e-10,
        atol=0,
    )
    # ... and the continuum's density at the threshold (1 - e^(-2 pi/k) -> 1).
    assert float(euv_ions._mean_density(np.array(0.5))) == pytest.approx(
        float(euv_ions._density(np.array(0.5))), rel=1e-15, abs=0.0
    )


def test_the_series_and_the_closed_forms_join():
    # A(u) and A'(u) switch from series to closed form at |u| = 0.01: the two agree
    # there to rounding (the series' remainder is below 1e-24).
    for u in (-0.01, 0.01):
        both = np.array([u * (1 - 1e-12), u * (1 + 1e-12)])
        a = euv_ions._arctan_ratio(both)
        slope = euv_ions._arctan_ratio_slope(both)
        assert a[0] == pytest.approx(a[1], rel=1e-13, abs=0.0)
        assert slope[0] == pytest.approx(slope[1], rel=1e-11, abs=0.0)
    # The closed forms against their definitions.
    assert float(euv_ions._arctan_ratio(np.array(0.25))) == pytest.approx(
        math.atanh(0.5) / 0.5, rel=1e-15, abs=0.0
    )
    assert float(euv_ions._arctan_ratio(np.array(-3.0))) == pytest.approx(
        math.atan(math.sqrt(3)) / math.sqrt(3), rel=1e-15, abs=0.0
    )


@pytest.mark.parametrize("energy", [0.5 + 1e-6, 0.5005, 0.6, 2.0, 50.0])
def test_the_density_slope_against_differences(energy):
    # Central differences with h = 1e-7 E: truncation h^2 g'''/g' and rounding
    # 1e-16/h both below 1e-8.
    h = 1e-7 * energy
    difference = (
        euv_ions._density(np.array(energy + h))
        - euv_ions._density(np.array(energy - h))
    ) / (2 * h)
    assert float(euv_ions._density_slope(np.array(energy))) == pytest.approx(
        float(difference), rel=1e-8, abs=0.0
    )


def _cauchy(density, x):
    """The principal value by QUADPACK's Cauchy weight, an independent quadrature."""

    def f(energy):
        return float(density(np.array([energy]))[0]) / (energy + x)

    near, _ = integrate.quad(
        f,
        0.5,
        2 * x + 2,
        weight="cauchy",
        wvar=x,
        epsabs=1e-15,
        epsrel=1e-13,
        limit=500,
    )
    far, _ = integrate.quad(
        lambda e: f(e) / (e - x),
        2 * x + 2,
        np.inf,
        epsabs=1e-16,
        epsrel=1e-13,
        limit=500,
    )
    return near + far


@pytest.mark.parametrize("x", [0.5002, 0.6, 2.0, 23.0])
def test_the_principal_value_against_an_independent_quadrature(x):
    # From 10 meV above the threshold to the top of the interval (23 hartree of
    # hydrogen): both to a few parts in 1e15; 1e-13 leaves room for QUADPACK's own.
    for density in (euv_ions._density, euv_ions._tilted, euv_ions._stretched):
        got = float(euv_ions._principal_value(np.array([x]), density)[0])
        assert got == pytest.approx(_cauchy(density, x), rel=1e-13, abs=1e-15)


@pytest.mark.parametrize(
    "x", [0.1, 0.3, 0.45, 0.474, 0.5003, 0.51, 0.6, 1.0, 3.0, 20.0]
)
def test_the_derivative_against_differences(x):
    # Below the first line, between the resolved lines (0.474, midway between n = 4
    # and 5) and in the continuum. Central differences with h = 1e-6 x: truncation
    # (h / distance to the nearest pole)^2 and rounding 1e-16 / h, both below 1e-7.
    h = 1e-6 * x
    alpha, slope, _ = euv_ions._response(np.array([x - h, x, x + h]))
    difference = (alpha[2] - alpha[0]) / (2 * h)
    assert slope[1].real == pytest.approx(difference.real, rel=1e-7, abs=0.0)
    if x > 0.5:
        assert slope[1].imag == pytest.approx(difference.imag, rel=1e-7, abs=0.0)
    else:
        assert slope[1].imag == 0.0


def test_v4_the_value_below_the_first_line_is_exact_he_plus():
    # The same distribution by another quadrature: exact/He+'s 96-node continuum and
    # the band at its centre against this entry's; they agree to a few parts in 1e14.
    entry, exact = _entry(), _exact()
    wavelength = np.array([np.inf, 1e-6, 100e-9, 40e-9, 31e-9, 30.5e-9])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ModelRangeWarning)
        alpha = entry.complex_polarizability(wavelength)
        derivative = entry.dpolarizability_domega(wavelength)
        support = entry.support(wavelength)
    np.testing.assert_allclose(
        alpha, exact.complex_polarizability(wavelength), rtol=1e-12, atol=0
    )
    np.testing.assert_allclose(
        derivative[1:], exact.dpolarizability_domega(wavelength[1:]), rtol=1e-12, atol=0
    )
    # The static limit is exactly zero slope and outside the entry's interval.
    assert derivative[0] == 0
    assert set(support.kind.tolist()) == {"outside"}
    assert not np.any(support.qualified)


def test_the_cross_section_is_hydrogens_scaled():
    # sigma = omega Im alpha / (eps0 c) equals (1 + m_e/M) times optmat.gas.ions's
    # hydrogen_like_cross_section (normalised to S(0) = 1; TC-1165). The two routes
    # use different CODATA constants, consistent to about 1e-12.
    entry = _entry()
    wavelength = np.geomspace(0.5e-9, 22.7e-9, 9)
    sigma = entry.absorption_cross_section(wavelength)
    energy = 2 * np.pi * constants.hbar * C / wavelength
    reference = RECOIL * hydrogen_like_cross_section(
        energy, 2, HELIUM_NUCLEUS_MASS_RATIO
    )
    np.testing.assert_allclose(sigma, reference, rtol=1e-10, atol=0)
    alpha = entry.complex_polarizability(wavelength)
    omega = 2 * np.pi * C / wavelength
    np.testing.assert_array_equal(sigma, omega * np.imag(alpha) / (EPS0 * C))
    # Below the first line it is zero; in the gaps NaN.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ModelRangeWarning)
        outside = entry.absorption_cross_section([100e-9, 30.0e-9, 22.8e-9])
    assert outside[0] == 0 and np.all(np.isnan(outside[1:]))


# ------------------------------------------------------------------------------------
# The structure record, the classes and the singular points
# ------------------------------------------------------------------------------------


def test_the_structure_record():
    entry = _entry()
    s = entry.structure
    exact = _exact()
    assert "exact" in LINE_KINDS
    # Every line n = 2..2000, from exact/He+'s first line, with (1 + m_e/M) f_n.
    assert len(s.lines) == 1999
    assert s.first_resonance is s.lines[0]
    assert s.lines[0].energy_ev * constants.e == pytest.approx(
        exact.first_line, rel=1e-12, abs=0.0
    )
    n = np.arange(2, 2001, dtype=float)
    np.testing.assert_allclose(
        [x.strength for x in s.lines],
        RECOIL * hydrogen_line_strengths(n),
        rtol=1e-15,
        atol=0,
    )
    # The listed (resolved) lines: spacing above twice their position's uncertainty,
    # (Z alpha_fs)^2 E; the first unresolved is the first member of the series gap.
    kinds = [x.kind for x in s.lines]
    listed = kinds.count("exact")
    assert kinds == ["exact"] * listed + ["continued"] * (1999 - listed)
    energies = np.array([x.energy_ev for x in s.lines])
    sigma = np.array([x.energy_sigma_ev for x in s.lines])
    np.testing.assert_allclose(sigma, RELATIVITY * energies, rtol=1e-15, atol=0)
    spacing = np.diff(energies)
    assert np.all(spacing[:listed] > 2 * sigma[:listed])
    assert spacing[listed] <= 2 * sigma[listed]
    assert listed == 15
    # The threshold: the ionisation energy with the reduced mass (TC-1104), its
    # uncertainty (Z alpha_fs)^2 I; NIST's value lies inside one standard uncertainty.
    (threshold,) = s.thresholds
    assert threshold.energy_ev * constants.e == pytest.approx(
        hydrogen_like_ionization_energy(2, HELIUM_NUCLEUS_MASS_RATIO),
        rel=1e-12,
        abs=0.0,
    )
    assert threshold.sigma_ev == pytest.approx(
        RELATIVITY * threshold.energy_ev, rel=1e-15, abs=0.0
    )
    nist = float(_dataset_ev("nist_asd_2026/ie_He_II").scaled_values()[0])
    assert abs(threshold.energy_ev - nist) < threshold.sigma_ev
    assert s.guard_ev == pytest.approx(2 * threshold.sigma_ev, rel=1e-15, abs=0.0)
    # One qualified interval, from the guard to where 2 alpha_fs^2 E reaches 1 %.
    ((low, high),) = entry.intervals
    assert entry.wavelength_range == (low, high) == s.intervals[0]
    assert entry.absorption_intervals == entry.intervals
    top = 0.01 / (2 * constants.fine_structure**2) * EV_PER_HARTREE
    assert low == pytest.approx(float(_wavelength(top)), rel=1e-12, abs=0.0)
    assert high == pytest.approx(
        float(_wavelength(threshold.energy_ev + s.guard_ev)), rel=1e-12, abs=0.0
    )
    # The gaps: lines from the first line to the last listed, series from there to the
    # guard; they meet, and the series gap holds the step of the band.
    lines, series = entry.gaps
    assert (lines.kind, lines.real_part, series.kind, series.real_part) == (
        "lines",
        True,
        "series",
        False,
    )
    assert lines.upper == s.lines[0].wavelength
    assert lines.lower == series.upper == s.lines[listed - 1].wavelength
    assert series.lower == high
    poles = [p for p in s.singular_points if p.kind == "pole"]
    (step,) = [p for p in s.singular_points if p.kind == "step"]
    assert len(poles) == 1999
    assert [p.wavelength for p in poles] == [x.wavelength for x in s.lines]
    assert series.lower < step.wavelength < series.upper
    assert step.energy_ev < threshold.energy_ev
    assert math.isnan(s.last_measured) and math.isnan(s.knot_eta)


def test_the_first_line_against_nist():
    # The model's first line lies within its stated position uncertainty of NIST's.
    entry = _entry()
    dataset = _dataset_ev("nist_asd_2026/level_He+_first_line")
    assert dataset.unit == "cm-1"
    # A wavenumber in cm^-1 is h c (100 / m) per unit.
    nist_joule = float(dataset.scaled_values()[0]) * 100 * constants.h * C
    line = entry.structure.lines[0]
    assert (
        abs(line.energy_ev * constants.e - nist_joule)
        < line.energy_sigma_ev * constants.e
    )


def test_the_support_mask_and_warnings():
    entry = _entry()
    threshold = entry.structure.thresholds[0].energy_ev
    energy = np.array([30.0, 45.0, 54.40, threshold + 0.01, 60.0, 3000.0])
    support = entry.support(_wavelength(energy))
    assert support.kind.tolist() == [
        "outside",
        "lines",
        "series",
        "series",
        "qualified",
        "outside",
    ]
    assert support.absorption.tolist() == [
        "model",
        "none",
        "none",
        "none",
        "model",
        "model",
    ]
    assert support.qualified.tolist() == [False, False, False, False, True, False]
    assert entry.support(np.inf).kind.tolist() == "outside"
    with pytest.raises(ArgumentError):
        entry.support(-1.0)
    with pytest.warns(
        ModelRangeWarning, match=r"in its lines gap .* \(absorption: none\)"
    ):
        entry.complex_polarizability(_wavelength(45.0))
    with pytest.warns(ModelRangeWarning, match="outside its qualified intervals"):
        entry.complex_polarizability(_wavelength(3000.0))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        entry.complex_polarizability(_wavelength(60.0))
        assert np.isnan(entry.complex_polarizability(np.nan))
        # Between the lines the real part is given, and the ion absorbs nothing there.
        assert np.isfinite(entry.polarizability(_wavelength(45.0), warn=False))
    with pytest.warns(ModelAbsorptionWarning):
        entry.polarizability(_wavelength(60.0))
    # Below the first line it warns of the range only: the ion absorbs nothing there.
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        assert np.isfinite(entry.polarizability(100e-9))
    assert [w.category for w in caught] == [ModelRangeWarning]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ModelRangeWarning)
        values = entry.complex_polarizability(_wavelength(energy))
        real = entry.polarizability(_wavelength(energy), warn=False)
    assert np.all(np.isfinite(values[[0, 4, 5]])) and np.all(np.isnan(values[1:4]))
    assert np.isfinite(real[1]) and np.all(np.isnan(real[2:4]))
    assert entry.complex_polarizability(np.array([])).shape == (0,)


def test_the_guard_is_never_qualified():
    entry = _entry()
    threshold = entry.structure.thresholds[0].energy_ev
    guard = entry.structure.guard_ev
    support = entry.support(_wavelength(threshold + np.linspace(-0.01, guard, 1001)))
    assert not np.any(support.qualified)
    assert set(support.kind.tolist()) == {"series"}
    assert entry.support(_wavelength(threshold + 1.01 * guard)).qualified


def test_every_stored_point_and_its_neighbours():
    entry = _entry()
    points = entry.structure.singular_points
    stored = np.array([p.wavelength for p in points])
    at = entry.support(stored)
    assert np.all(at.singular) and not np.any(at.qualified)
    assert np.all(np.isnan(entry.complex_polarizability(stored, warn=False)))
    assert np.all(np.isnan(entry.dpolarizability_domega(stored, warn=False)))
    assert np.all(np.isnan(entry.polarizability(stored, warn=False)))
    u = entry.polarizability_uncertainty(stored, warn=False)
    assert np.all(np.isinf(u.real)) and np.all(np.isinf(u.imag))
    # Next to a resolved line the real part is finite, large and of either sign; the
    # last listed line bounds the series gap, which holds its shorter side.
    listed = [x.wavelength for x in entry.structure.lines if x.kind == "exact"]
    for side in (np.nextafter(listed, 0), np.nextafter(listed, np.inf)):
        support = entry.support(side)
        assert not np.any(support.singular)
        lines = support.kind == "lines"
        assert np.sum(~lines) <= 1 and support.kind[-1] in {"lines", "series"}
        assert np.all(np.isfinite(entry.polarizability(side[lines], warn=False)))


def test_a_wavelength_at_a_poles_energy_is_moved_off_it():
    # A wavelength a few units in the last place from a stored line can convert to the
    # line's energy exactly; it is moved to its own side and its value is finite.
    entry = _entry()
    poles, _ = euv_ions._poles()
    found = []
    for i, line in enumerate(entry.structure.lines[:15]):
        for direction in (0.0, np.inf):
            w = line.wavelength
            for _ in range(40):
                w = np.nextafter(w, direction)
                if (
                    float(angular_frequency_au(np.array(w))) / entry._energy_scale
                    == poles[i]
                ):
                    found.append((i, w, direction))
    assert found  # (n = 10 and n = 15 have one each)
    for i, w, direction in found:
        (x,) = entry._reduced(np.array([w]))
        # A longer wavelength is a lower energy: moved down, and up for a shorter one.
        assert (x < poles[i]) if direction == np.inf else (x > poles[i])
        assert np.isfinite(entry.polarizability(w, warn=False))


# ------------------------------------------------------------------------------------
# The uncertainty
# ------------------------------------------------------------------------------------


def test_the_uncertainty_components():
    entry = _entry()
    wavelength = np.array([22.0e-9, 10e-9, 2e-9, 0.6e-9])
    u = entry.polarizability_uncertainty(wavelength)
    alpha = entry.complex_polarizability(wavelength)
    derivative = entry.dpolarizability_domega(wavelength)
    omega = 2 * np.pi * C / wavelength
    assert sorted(u.components) == ["energies", "pair", "strengths"]
    # A common shift of the energies by (Z alpha_fs)^2 at fixed matrix elements.
    np.testing.assert_allclose(
        u.components["energies"],
        -RELATIVITY * (alpha + omega * derivative),
        rtol=1e-12,
        atol=0,
    )
    # The pair's dipole (TC-1104).
    np.testing.assert_allclose(
        u.components["pair"],
        2 / (HELIUM_NUCLEUS_MASS_RATIO + 1) * alpha,
        rtol=1e-14,
        atol=0,
    )
    # The strengths: the imaginary part is (Z alpha_fs)^2 (2 E / I) Im alpha exactly,
    # 2 alpha_fs^2 E in the ion's hartree.
    x = angular_frequency_au(wavelength) / SCALE
    np.testing.assert_allclose(
        np.imag(u.components["strengths"]),
        RELATIVITY * 2 * x * np.imag(alpha),
        rtol=1e-13,
        atol=0,
    )
    # It reaches 1 % at the top of the interval and is below 1e-3 near the threshold.
    assert u.imag[-1] / abs(np.imag(alpha)[-1]) < 0.01
    assert (
        u.real[0] / abs(np.real(alpha)[0]) < 1e-3
        and u.imag[0] / abs(np.imag(alpha)[0]) < 1e-3
    )
    total = np.sqrt(sum(np.real(c) ** 2 for c in u.components.values()))
    np.testing.assert_allclose(u.real, total, rtol=1e-15, atol=0)
    assert np.all(np.abs(u.correlation) <= 1)
    np.testing.assert_array_equal(u.offset, 0)
    assert u.correlation_length == math.inf
    # The interface of the gases' entries: a correlation length is checked and changes
    # nothing.
    again = entry.polarizability_uncertainty(wavelength, correlation_length=0.5)
    np.testing.assert_array_equal(again.real, u.real)
    with pytest.raises(ArgumentError, match="correlation length"):
        entry.polarizability_uncertainty(wavelength, correlation_length=0.0)
    with pytest.raises(ArgumentError):
        entry.polarizability_uncertainty(np.inf)


def test_the_uncertainty_in_the_gaps():
    entry = _entry()
    with pytest.warns(ModelRangeWarning):
        u = entry.polarizability_uncertainty(_wavelength(np.array([30.0, 45.0, 54.40])))
    # Below the first line: real only; between the lines: real only; series: neither.
    assert np.isfinite(u.real[0]) and u.imag[0] == 0
    assert np.isfinite(u.real[1]) and np.isnan(u.imag[1])
    assert np.isnan(u.real[2]) and np.isnan(u.imag[2])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        entry.polarizability_uncertainty(_wavelength(45.0), warn=False)


def test_the_dipole_sums_and_their_uncertainty():
    entry = _entry()
    s = entry.dipole_sum(-2)
    assert (s.order, s.offset, s.correlation_length) == (-2.0, 0.0, math.inf)
    # The energies' component (k + 1)(Z alpha_fs)^2 S, the pair's 2 m_e/(M + m_e) S
    # and the strengths' at least (Z alpha_fs)^2 S: the total lies between.
    pair = 2 / (HELIUM_NUCLEUS_MASS_RATIO + 1)
    floor = math.hypot(-RELATIVITY, RELATIVITY, pair) * s.value
    assert floor < s.uncertainty < 1.1 * floor
    assert entry.dipole_sum(0).uncertainty > entry.dipole_sum(0).value * RELATIVITY
    assert entry.dipole_sum(-2, correlation_length=0.5) == s
    with pytest.raises(ArgumentError, match="k <= 0"):
        entry.dipole_sum(1)
    with pytest.raises(ArgumentError, match="correlation length"):
        entry.dipole_sum(-2, correlation_length=-1.0)


# ------------------------------------------------------------------------------------
# V24, as far as it concerns He+: the two coverages and the completion
# ------------------------------------------------------------------------------------


def test_v24_both_coverages_and_the_completion():
    entry = _entry()
    # The complex coverage and the absorption coverage are the same interval: the
    # strength outside it is the closed form (OEP 11, section 4.9: "exact ... both
    # coverages").
    assert entry.absorption_intervals == entry.intervals
    c = entry.completion
    assert "closed form" in c.lines and "closed form" in c.continuum
    assert "no range to vary" in c.varied
    # The strength outside plus the continuum's inside the interval is S(0).
    ((low, high),) = entry.intervals
    inside = RECOIL * euv_ions._continuum_strength(
        float(angular_frequency_au(np.array(high))) / SCALE,
        float(angular_frequency_au(np.array(low))) / SCALE,
    )
    assert c.strength + inside == pytest.approx(
        c.thomas_reiche_kuhn[0], rel=1e-12, abs=0.0
    )
    # Inside the interval both parts are finite, and the cross-section is the
    # imaginary part's; outside the gaps' NaN is the same in both.
    wavelength = np.geomspace(low * 1.001, high * 0.999, 50)
    alpha = entry.complex_polarizability(wavelength)
    assert np.all(np.isfinite(np.real(alpha))) and np.all(np.imag(alpha) > 0)
    sigma = entry.absorption_cross_section(wavelength)
    np.testing.assert_array_equal(
        sigma, 2 * np.pi * C / wavelength * np.imag(alpha) / (EPS0 * C)
    )


def test_the_derivative_units():
    # d alpha / d omega in SI: hydrogen's slope times (L^2/s)/s.
    entry = _entry()
    wavelength = np.array([20e-9])
    x = angular_frequency_au(wavelength) / SCALE
    _, slope, _ = euv_ions._response(x)
    expected = slope * RECOIL**3 / 16 / SCALE * AU_POLARIZABILITY / AU_ANGULAR_FREQUENCY
    np.testing.assert_allclose(
        entry.dpolarizability_domega(wavelength), expected, rtol=1e-14, atol=0
    )
