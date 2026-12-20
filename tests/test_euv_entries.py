# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The registry entries ``euv/<gas>`` and their structure record (OEP 10, phase 1).

The rows of OEP 10's section 8, part A, down to "A grid that hits a boundary": the
entry against ``euv_model``, the numbers of the manual page, helium's integrated
strength and series, the quadrature, the static limit, the structure record, the
classes, helium's resonance regions, the singular points analytically and in the
entries, and a frequency grid that hits a boundary.
"""

import itertools
import math
import re
import warnings

import numpy as np
import pytest
from scipy.integrate import quad

from optmat import _catalogue
from optmat.conditions import State
from optmat.constants import (
    AU_ANGULAR_FREQUENCY,
    AU_POLARIZABILITY,
    E_CHARGE,
    HBAR,
    C,
)
from optmat.exceptions import (
    ArgumentError,
    DataError,
    ModelAbsorptionWarning,
    ModelRangeWarning,
    OptmatError,
)
from optmat.gas import GAS_DATA_DIRECTORY, euv
from optmat.gas.eos import number_density
from optmat.gas.euv import EV_PER_HARTREE, MB_PER_INVERSE_EV, OscillatorDistribution
from optmat.gas.gases import Gas
from optmat.gas.lorentz_lorenz import refractive_index
from optmat.gas.models import euv as entries
from optmat.gas.models import euv_uncertainty
from optmat.gas.models.registry import default_model, model, models, spectral_structure

GASES = ["He", "Ne", "Ar", "Kr", "Xe"]


def _wavelength(energy_ev):
    return 2 * np.pi * C / (np.asarray(energy_ev, dtype=float) * E_CHARGE / HBAR)


def _energy(wavelength):
    return 2 * np.pi * C / np.asarray(wavelength, dtype=float) * HBAR / E_CHARGE


@pytest.fixture
def variant(tmp_path, monkeypatch):
    """Return a function that builds a gas's construction from an edited file."""

    def build(gas, edit):
        text = (GAS_DATA_DIRECTORY / "euv" / f"{gas}.toml").read_text(encoding="utf-8")
        folder = tmp_path / f"{gas}{len(list(tmp_path.iterdir()))}"
        (folder / "euv").mkdir(parents=True)
        (folder / "euv" / f"{gas}.toml").write_text(edit(text), encoding="utf-8")
        monkeypatch.setattr(euv, "GAS_DATA_DIRECTORY", folder)
        euv.construction.cache_clear()
        try:
            return euv.construction(gas)
        finally:
            euv.construction.cache_clear()
            monkeypatch.setattr(euv, "GAS_DATA_DIRECTORY", GAS_DATA_DIRECTORY)

    return build


def _entry_from(built):
    """Return the registry entry of an edited construction."""
    structure = entries._structure(built)
    return entries.EUVModel(
        gas=built.gas,
        name=f"euv/{built.gas.value}",
        citation="edited",
        wavelength_range=(structure.intervals[0][0], structure.intervals[-1][1]),
        kind="distribution",
        intervals=structure.intervals,
        distribution=built.distribution,
        chi0_au=built.chi0_au,
        factor=built.factor,
        structure=structure,
        uncertainty_inputs=euv_uncertainty.uncertainty_inputs(built),
    )


def _qualified_grid(m, count=40):
    """Return wavelengths strictly inside the qualified intervals, between knots."""
    knots = np.array([p.wavelength for p in m.structure.singular_points])
    points = np.concatenate(
        [np.geomspace(low, high, count + 2)[1:-1] for low, high in m.intervals]
    )
    # Keep away from every stored point by 1e-6 relative: the derivative there is the
    # two-sided mean, tested apart.
    gap = np.min(np.abs(points[:, None] - knots[None, :]) / points[:, None], axis=1)
    return points[gap > 1e-5]


# --- the entry against euv_model -------------------------------------------------


@pytest.mark.parametrize("gas", GASES)
def test_the_entry_is_the_released_construction_in_its_intervals(gas):
    m = entries.euv_entry(f"euv/{gas}")
    released = euv.euv_model(gas)
    wavelength = np.concatenate(
        [_qualified_grid(m, 12)]
        + [
            np.geomspace(g.lower, g.upper, 7)[1:-1]
            for g in m.gaps
            if g.kind == "averaged"
        ]
    )
    omega = 2 * np.pi * C / wavelength / AU_ANGULAR_FREQUENCY
    expected = released.polarizability_au(omega) * AU_POLARIZABILITY
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ModelRangeWarning)
        got = m.complex_polarizability(wavelength)
    # They share the distribution: only the wavelength-to-energy rounding differs.
    np.testing.assert_allclose(got, expected, rtol=1e-12, atol=0)


@pytest.mark.parametrize("pressure", [101325.0, 10e5, 50e5])
def test_the_index_is_lorentz_lorenz_without_the_virial_term(pressure):
    m = entries.euv_entry("euv/Ar")
    state = State(pressure, 293.15)
    wavelength = _qualified_grid(m, 5)
    alpha = m.complex_polarizability(wavelength)
    expected = refractive_index(alpha, number_density(Gas.Ar, state), 0.0)
    # The same arithmetic with the ratio set to zero: rounding only.
    np.testing.assert_allclose(
        m.refractive_index(wavelength, state), expected, rtol=1e-15, atol=0
    )
    assert m.refractivity_virial == 0.0
    assert m.identity_record()["extras"]["refractivity_virial"] == 0.0
    assert default_model("Ar").refractivity_virial != 0.0


def test_the_entries_are_listed_and_provisional_with_no_second_default():
    for gas in GASES:
        m = model(f"euv/{gas}")
        assert m is entries.euv_entry(f"euv/{gas}")
        assert f"euv/{gas}" in models(gas)
        assert default_model(gas).name == f"fit/{gas}"
        assert (m.status, m.kind) == ("provisional", "distribution")
        # OEP 10, phase 2 states the uncertainty; the coverage keeps every entry
        # provisional (tests/test_euv_uncertainty.py).
        assert m.status_reason.startswith("its uncertainty is stated")
        assert m.absorbing
        assert len(m.identity.digest) == 64
        assert m.identity.sources
    with pytest.raises(OptmatError, match="no model named"):
        model("euv/N2")
    with pytest.raises(OptmatError, match="no model named"):
        model("euv/Nope")
    with pytest.raises(OptmatError, match="derived from the inputs"):
        model("euv/Ar").with_parameters(intervals=((1e-8, 2e-8),))


def test_an_unknown_prefix_is_not_an_entry():
    with pytest.raises(KeyError):
        entries.euv_entry("fit/Ar")


# --- the numbers of the manual page ----------------------------------------------


@pytest.mark.parametrize(
    ("gas", "factor", "trk"),
    # The factors and S(0) as docs/euv.md prints them, to their printed digits.
    [
        ("He", "1.0037", "1.995"),
        ("Ne", "1.052", "9.71"),
        ("Ar", "0.981", "18.50"),
        ("Kr", "0.994", "34.51"),
        ("Xe", "1.0004", "50.85"),
    ],
)
def test_the_manual_page_numbers(gas, factor, trk):
    m = entries.euv_entry(f"euv/{gas}")
    digits = len(factor.split(".")[1])
    assert f"{m.factor:.{digits}f}" == factor
    assert f"{m.distribution.sum_rule(0):.{len(trk.split('.')[1])}f}" == trk


def test_neon_and_argon_moments_as_printed():
    ne = entries.euv_entry("euv/Ne").distribution
    assert (f"{ne.sum_rule(-4):.3f}", f"{ne.sum_rule(-6):.3f}") == ("2.829", "4.772")
    assert f"{entries.euv_entry('euv/Ar').distribution.sum_rule(-4):.3f}" == "27.934"


def test_argon_real_part_changes_sign_above_threshold():
    # OEP 10, section 4.2: +5.3, +1.4, -5.2 and -8.3 a.u. at 18, 20, 25 and 30 eV.
    m = entries.euv_entry("euv/Ar")
    alpha = m.polarizability(_wavelength([18.0, 20.0, 25.0, 30.0]), warn=False)
    values = (alpha / AU_POLARIZABILITY - m.chi0_au).tolist()
    assert [f"{v:.1f}" for v in values] == ["5.3", "1.4", "-5.2", "-8.3"]


# --- helium's integrated strength and series -------------------------------------


def _strength(distribution, low_ev, high_ev):
    """Return the strength of the lines and the continuum between two energies."""
    energies = distribution.continuum_energies * EV_PER_HARTREE
    density = distribution.continuum_density / EV_PER_HARTREE
    total = 0.0
    for a, b, ga, gb in zip(
        energies[:-1], energies[1:], density[:-1], density[1:], strict=True
    ):
        lo, hi = max(a, low_ev), min(b, high_ev)
        if hi > lo:
            p = math.log(gb / ga) / math.log(b / a)
            total += ga * a**-p * (hi ** (p + 1) - lo ** (p + 1)) / (p + 1)
    lines = distribution.line_energies * EV_PER_HARTREE
    inside = (lines >= low_ev) & (lines <= high_ev)
    return total + float(np.sum(distribution.line_strengths[inside]))


def test_helium_integrated_strength_against_samsons_printed_value():
    built = euv.construction("He")
    measured = OscillatorDistribution(
        gas=Gas.He,
        name="unconstrained",
        line_energies=built.distribution.line_energies,
        line_strengths=built.distribution.line_strengths,
        continuum_energies=built.distribution.continuum_energies,
        continuum_density=built.distribution.continuum_density
        / np.where(
            built.distribution.continuum_energies * EV_PER_HARTREE < 120.5,
            built.factor,
            1.0,
        ),
    )
    # Samson et al.'s Table 3 prints 1.4194 +- 0.021 for 24.6-120 eV: from the
    # threshold, the six points left out and the resonance terms added, the measured
    # continuum before the constraint integrates within that uncertainty.
    strength = _strength(measured, 24.587389011, 120.0)
    assert abs(strength - 1.4194) < 0.021
    assert f"{strength:.3f}" == "1.419"
    # The first background gap: the model's strength there is the interpolant's plus
    # the listed excess strength, an identity of the record.
    (gap,) = [
        g
        for g in entries.euv_entry("euv/He").gaps
        if g.excess_strength and g.excess_strength.in_model
    ]
    low, high = float(_energy(gap.upper)), float(_energy(gap.lower))
    interpolant = _strength(
        OscillatorDistribution(
            gas=Gas.He,
            name="continuum only",
            line_energies=np.zeros(0),
            line_strengths=np.zeros(0),
            continuum_energies=measured.continuum_energies,
            continuum_density=measured.continuum_density,
        ),
        low,
        high,
    )
    excess = gap.excess_strength
    assert excess is not None
    assert _strength(measured, low, high) == pytest.approx(
        interpolant + excess.value, rel=1e-14, abs=0.0
    )
    assert f"{excess.value:.4g}" == "0.006355"


def test_helium_series_reaches_the_threshold(variant):
    further = _entry_from(
        variant(
            "He", lambda t: t.replace("rydberg_to_n = 3000", "rydberg_to_n = 30000")
        )
    )
    m = entries.euv_entry("euv/He")
    threshold = m.structure.thresholds[0].energy_ev
    lower_edge = float(_energy(m.intervals[-1][1]))
    assert lower_edge == pytest.approx(
        threshold + m.structure.guard_ev, rel=1e-15, abs=0.0
    )
    wavelength = _wavelength(
        [lower_edge * (1 + 1e-9), threshold + 0.1, threshold + 0.72]
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ModelAbsorptionWarning)
        here = m.polarizability(wavelength) / AU_POLARIZABILITY
        there = further.polarizability(wavelength) / AU_POLARIZABILITY
    # A series continued ten times further moves the real part by less than 1 % of
    # its stated uncertainty at each (OEP 10, section 8), the scale of the continued
    # series left out of it: that component reintroduces the step at the threshold
    # and makes the stated uncertainty diverge there, so it would test the criterion
    # against an artefact of the error model (TC-1139).
    u = m.polarizability_uncertainty(wavelength)
    stated = (
        np.sqrt(u.real**2 - np.real(u.components["continued scale"]) ** 2)
        / AU_POLARIZABILITY
    )
    assert np.all(np.abs(here - there) < 0.01 * stated)
    continued = [x for x in m.structure.lines if x.kind == "continued"]
    assert len(continued) == 2990
    assert threshold - continued[-1].energy_ev < 2e-6


def test_helium_absorption_agrees_with_liu():
    liu = _catalogue.dataset("liu_1997/alpha_imaginary")
    wavelength = _wavelength([float(x) for x in liu.abscissae])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ModelRangeWarning)
        imaginary = np.imag(
            entries.euv_entry("euv/He").complex_polarizability(wavelength)
        )
    # OEP 10, section 4.4: "within 1.3 %" of Liu's ab initio values after the
    # corrections; the largest, 1.32 % at 45 eV, rounds to the printed figure.
    np.testing.assert_allclose(
        imaginary / AU_POLARIZABILITY, liu.scaled_values(), rtol=0.0135
    )


# --- the quadrature ----------------------------------------------------------------


def _segment_integral(distribution, a, b, omega):
    """Return one segment's principal-value integral by QUADPACK."""

    def g(x):
        inside = min(max(x, a * (1 + 1e-15)), b)
        return float(distribution.density(np.array([inside]))[0])

    if a < omega < b:
        value, _ = quad(
            lambda x: g(x) / (x + omega),
            a,
            b,
            weight="cauchy",
            wvar=omega,
            epsabs=0,
            epsrel=1e-12,
            limit=200,
        )
    else:
        value, _ = quad(
            lambda x: g(x) / (x * x - omega * omega),
            a,
            b,
            epsabs=0,
            epsrel=1e-12,
            limit=200,
        )
    return value


def _independent_real(distribution, omega):
    """Return Re alpha by adaptive quadrature, segment by segment (QUADPACK)."""
    energies = list(distribution.continuum_energies)
    ends = energies + [energies[-1] * 1.25**k for k in range(1, 42)]
    total = 0.0
    for a, b in itertools.pairwise(ends):
        total += _segment_integral(distribution, a, b, omega)
    x = ends[-1]
    gx = distribution.continuum_density[-1] * (x / energies[-1]) ** -3.5
    total += gx / x * (1 / 4.5 + (omega / x) ** 2 / 6.5)
    lines = np.sum(
        distribution.line_strengths / (distribution.line_energies**2 - omega**2)
    )
    return total + lines


@pytest.mark.parametrize("energy_ev", [24.65, 33.3, 77.7])
def test_the_quadrature_against_an_independent_one(energy_ev):
    distribution = entries.euv_entry("euv/He").distribution
    omega = energy_ev / EV_PER_HARTREE
    real, _ = distribution.complex_polarizability_au(np.array([omega]))
    # QUADPACK converged to 1e-12 per segment; the closed form of the pole term and
    # an 8-point rule leave 6e-13 of a segment's contribution.
    assert real[0] == pytest.approx(
        _independent_real(distribution, omega), rel=1e-10, abs=1e-12
    )


@pytest.mark.parametrize("gas", GASES)
def test_the_static_limit_is_the_constraint_target(gas):
    m = entries.euv_entry(f"euv/{gas}")
    built = euv.construction(gas)
    constraint = built.config["constraint"]
    dataset = _catalogue.dataset(constraint["dataset"])
    target = dataset.scaled_values()[dataset.rows.index(constraint["row"])]
    static = m.polarizability(np.inf, warn=False) / AU_POLARIZABILITY - m.chi0_au
    # The secant iteration stops at 1e-14 relative (TC-736); the quadrature at
    # omega = 0 and the closed-form sum agree to the rule's 6e-13.
    assert float(static) == pytest.approx(target, rel=1e-12, abs=0.0)
    assert m.dpolarizability_domega(np.inf, warn=False) == 0


def test_ten_thousand_frequencies_take_well_under_a_second():
    import time  # noqa: PLC0415

    m = entries.euv_entry("euv/Ar")
    wavelength = np.linspace(2.5e-9, 100e-9, 10_000)
    x = np.linspace(1.0, 2.0, 10_000)[:, None]
    y = np.linspace(3.0, 4.0, 2_000)[None, :]
    elapsed, reference = [], []
    for _ in range(3):
        start = time.perf_counter()
        m.complex_polarizability(wavelength, warn=False)
        m.dpolarizability_domega(wavelength, warn=False)
        elapsed.append(time.perf_counter() - start)
        start = time.perf_counter()
        (1.0 / (y * y - x * x)).sum(axis=1)
        reference.append(time.perf_counter() - start)
    # The target of OEP 10, section 7: 1e4 frequencies well under a second. Alone on
    # a laptop the two calls take about 0.15 s. A bound in seconds does not hold on a
    # shared machine: beside the suite's other workers the best of three runs took
    # 3 s on a Linux machine running two full gates and on a Windows runner. So the
    # time is measured against a fixed piece of array arithmetic of the evaluation's
    # size timed in the same loop (2e7 divisions and a sum, about 0.011 s alone, which
    # the load slows as it slows the entry): the entry takes about 13 of it, and 100
    # of it is a second on an idle machine. An evaluation that looped over the
    # frequencies in Python would take thousands.
    assert min(elapsed) < 100 * min(reference)


# --- the structure record ------------------------------------------------------------


@pytest.mark.parametrize("gas", GASES)
def test_the_structure_record_against_the_curated_datasets(gas):
    s = spectral_structure(gas)
    assert s is entries.euv_entry(f"euv/{gas}").structure
    ie = _catalogue.dataset(f"nist_asd_2026/ie_{gas}_I").scaled_values()[0]
    assert s.thresholds[0].energy_ev == ie
    assert s.thresholds[0].wavelength == _wavelength(ie)
    first_knot = next(p for p in s.singular_points if p.kind == "step")
    assert first_knot.energy_ev == ie
    assert euv.construction(gas).continuum_energies_ev[0] == ie
    assert s.first_resonance == min(
        (x for x in s.lines if x.kind == "measured"), key=lambda x: x.energy_ev
    )
    assert len(s.digest) == 64
    assert s.digest == spectral_structure(gas).digest


def test_the_lowest_lines_and_upper_limits_as_curated():
    he = spectral_structure("He")
    # The intercombination line is the lowest listed line, whatever its strength.
    assert f"{he.first_resonance.energy_ev:.3f}" == "20.964"
    assert he.first_resonance.strength < 1e-7
    for gas, row in [("Ne", "Ne+"), ("Ar", "Ar+"), ("Kr", "Kr+"), ("Xe", "Xe+")]:
        s = spectral_structure(gas)
        level = _catalogue.dataset(f"nist_asd_2026/level_{row}_2P12").scaled_values()[0]
        ie = _catalogue.dataset(f"nist_asd_2026/ie_{gas}_I").scaled_values()[0]
        assert s.thresholds[1].energy_ev == ie + level * euv._EV_PER_INVERSE_CM
    ar = spectral_structure("Ar")
    assert f"{ar.first_resonance.energy_ev:.3f}" == "11.624"
    lines_gap = ar.gaps[0]
    assert lines_gap.upper == ar.first_resonance.wavelength
    he_thresholds = [f"{t.energy_ev:.2f}" for t in he.thresholds]
    assert he_thresholds == ["24.59", "65.40", "72.96", "75.60", "79.01"]


# --- the classes -------------------------------------------------------------------


@pytest.mark.parametrize("gas", GASES)
def test_every_frequency_is_in_exactly_one_class(gas):
    m = entries.euv_entry(f"euv/{gas}")
    s = m.structure
    low = s.first_resonance.energy_ev
    high = float(_energy(s.last_measured))
    energy = np.arange(low, high, 0.001)
    wavelength = _wavelength(energy)
    support = m.support(wavelength)
    assert set(support.kind.tolist()) <= {"qualified", "averaged", "series", "lines"}
    in_gap = np.zeros(len(energy), dtype=int)
    for gap in m.gaps:
        in_gap += (wavelength >= gap.lower) & (wavelength <= gap.upper)
    in_interval = np.zeros(len(energy), dtype=int)
    for a, b in m.intervals:
        in_interval += (wavelength > a) & (wavelength < b)
    # A frequency is in one interval or in at least one gap (two only on a shared
    # boundary), never both.
    assert np.all((in_interval == 1) != (in_gap >= 1))
    assert np.all(in_gap <= 2)
    alpha = m.complex_polarizability(wavelength, warn=False)
    blank = (support.kind == "lines") | (support.kind == "series")
    assert np.all(np.isnan(np.real(alpha[blank])))
    assert np.all(np.isnan(np.imag(alpha[blank])))
    assert np.all(np.isfinite(alpha[~blank & ~support.singular]))
    above = energy > s.thresholds[0].energy_ev
    imaginary = np.imag(alpha)
    finite = np.isfinite(imaginary)
    # No finite zero of the absorption above the threshold.
    assert np.all(imaginary[above & finite] > 0)
    real = m.polarizability(wavelength[support.kind == "lines"], warn=False)
    assert np.all(np.isfinite(real[~support.singular[support.kind == "lines"]]))


@pytest.mark.parametrize("gas", GASES)
def test_a_boundary_and_its_neighbours_are_in_their_classes(gas):
    m = entries.euv_entry(f"euv/{gas}")
    rank = {"series": 0, "lines": 1, "averaged": 2}
    for gap in m.gaps:
        for end in (gap.lower, gap.upper):
            around = np.array([np.nextafter(end, 0), end, np.nextafter(end, np.inf)])
            support = m.support(around)
            assert not support.qualified[1]
            sharing = [g for g in m.gaps if end in (g.lower, g.upper)]
            owner = min(sharing, key=lambda g: rank[g.kind])
            assert support.kind[1] == owner.kind
            inside = 0 if end == gap.upper else 2
            outside = 2 - inside
            assert support.kind[inside] in {gap.kind, "series", "lines"}
            neighbour = [
                g
                for g in m.gaps
                if g is not gap and g.lower <= around[outside] <= g.upper
            ]
            if not neighbour:
                expected = (
                    "qualified"
                    if any(a < around[outside] < b for a, b in m.intervals)
                    else "outside"
                )
                assert support.kind[outside] == expected


def test_the_support_mask_absorption_and_warnings():
    m = entries.euv_entry("euv/He")
    energy = np.array([10.0, 22.0, 24.5876, 40.0, 62.0, 75.0, 200.0])
    support = m.support(_wavelength(energy))
    assert support.kind.tolist() == [
        "outside",
        "lines",
        "series",
        "qualified",
        "averaged",
        "averaged",
        "outside",
    ]
    assert support.absorption.tolist() == [
        "model",
        "none",
        "none",
        "model",
        "background",
        "background",
        "model",
    ]
    assert support.qualified.tolist() == [
        False,
        False,
        False,
        True,
        False,
        False,
        False,
    ]
    assert m.support(np.inf).kind.tolist() == "outside"
    with pytest.warns(
        ModelRangeWarning, match=r"in its averaged gap .* \(absorption: background\)"
    ):
        m.complex_polarizability(_wavelength(62.0))
    with pytest.warns(
        ModelRangeWarning, match="outside its qualified intervals and gaps"
    ):
        m.complex_polarizability(_wavelength(200.0))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m.complex_polarizability(_wavelength(40.0))
        m.complex_polarizability(np.nan)
    with pytest.warns(ModelAbsorptionWarning):
        m.polarizability(_wavelength(40.0))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        # Between the lines the real part is given and absorbs nothing.
        real = m.polarizability(_wavelength(22.0), warn=False)
    assert np.isfinite(real)
    with pytest.warns(ModelRangeWarning):
        assert np.isfinite(m.polarizability(_wavelength(22.0)))
    sigma = m.absorption_cross_section(_wavelength(np.array([22.0, 40.0])), warn=False)
    assert np.isnan(sigma[0])
    # sigma = 109.76 Mb per eV^-1 times df/dE, from the constrained density at 40 eV.
    g = m.distribution.density(np.array([40.0 / EV_PER_HARTREE]))[0] / EV_PER_HARTREE
    # The two routes use different CODATA constants (the atomic unit of
    # polarizability; the fine-structure constant), consistent to about 1e-12.
    assert sigma[1] == pytest.approx(g * MB_PER_INVERSE_EV * 1e-22, rel=1e-10, abs=0.0)
    with pytest.raises(ArgumentError):
        m.support(-1.0)


# --- helium's resonance regions -----------------------------------------------------


def test_helium_absorption_decreases_across_its_background_gaps():
    m = entries.euv_entry("euv/He")
    for low, high in [(59.0, 66.0), (71.0, 73.0)]:
        energy = np.linspace(low, high, 701)
        imaginary = np.imag(m.complex_polarizability(_wavelength(energy), warn=False))
        assert np.all(np.diff(imaginary) < 0)
    background = [g.excess_strength for g in m.gaps if g.absorption == "background"]
    assert all(x is not None for x in background)
    assert [x.in_model for x in background if x] == [True, False]
    assert [f"{x.value:.3e}" for x in background if x] == [
        "6.355e-03",
        "2.430e-04",
    ]


def test_helium_resonance_terms_are_poles_and_a_constrained_continuum(variant):
    without = variant(
        "He", lambda t: re.sub(r"\[\[resonances\]\]\ndataset = .*\nrows = .*\n", "", t)
    )
    m = entries.euv_entry("euv/He")
    omega = np.array([58.0, 66.0]) / EV_PER_HARTREE
    with_terms, _ = m.distribution.complex_polarizability_au(omega)
    plain, _ = without.distribution.complex_polarizability_au(omega)
    terms = [x for x in m.structure.lines if x.kind == "resonance"]
    assert len(terms) == 12
    energies = np.array([x.energy_ev for x in terms]) / EV_PER_HARTREE
    poles = np.sum(
        np.array([x.strength for x in terms])[:, None]
        / (energies[:, None] ** 2 - omega**2),
        axis=0,
    )
    continuum = m.distribution._continuum_real(
        omega, derivative=False
    ) - without.distribution._continuum_real(omega, derivative=False)
    # An identity of the construction: rounding only.
    np.testing.assert_allclose(
        with_terms - plain, poles + continuum, rtol=1e-9, atol=1e-14
    )
    # OEP 10, section 4.4: +0.016 a.u. at 58 eV and -0.009 a.u. at 66 eV.
    assert [f"{v:.3f}" for v in with_terms - plain] == ["0.016", "-0.009"]


# --- the singular points, analytically ----------------------------------------------


def _toy(energies, densities):
    return OscillatorDistribution(
        gas=Gas.He,
        name="toy",
        line_energies=np.array([0.5]),
        line_strengths=np.array([0.1]),
        continuum_energies=np.array(energies, dtype=float),
        continuum_density=np.array(densities, dtype=float),
    )


def _tail(c, b, omega, terms=80):
    """The E^-3.5 tail from b, by its series in (omega / b)^2."""
    u = (omega / b) ** 2
    return c / b * sum(u**m / (2 * m + 4.5) for m in range(terms))


def test_a_step_gives_a_logarithm_and_its_derivative_a_pole():
    # A constant density c on [a, b], then the E^-3.5 tail.
    a, b, c = 1.0, 8.0, 0.3
    toy = _toy([a, b], [c, c])
    for delta in 10.0 ** -np.arange(2, 13):
        for omega in (a * (1 - delta), a * (1 + delta)):
            closed = (
                c
                / (2 * omega)
                * math.log(abs((b - omega) * (a + omega) / ((b + omega) * (a - omega))))
            )
            closed += _tail(c, b, omega) + 0.1 / (0.25 - omega**2)
            real, _ = toy.complex_polarizability_au(np.array([omega]))
            # Rounding: the logarithm is taken in closed form on both sides.
            assert real[0] == pytest.approx(closed, rel=1e-12, abs=0.0)
            derivative, _ = toy.dcomplex_polarizability_domega_au(
                np.array([omega]), knot_eta=1e-6
            )
            pole = -c / (2 * a * (omega - a))
            # The pole -c / [2a (omega - a)] dominates, the rest is O(log delta).
            assert derivative[0] == pytest.approx(pole, rel=40 * delta + 1e-9, abs=0.0)
    real, imaginary = toy.complex_polarizability_au(np.array([a]))
    assert np.isnan(real[0]) and np.isnan(imaginary[0])


def test_a_knot_is_finite_and_its_derivative_a_logarithm():
    # A constant density c on [a, k], then c E / k on [k, b] (continuous at k, its
    # slope jumping by c / k), then the tail: both pieces have closed forms.
    a, k, b, c = 1.0, 2.0, 16.0, 0.3

    def closed(omega):
        # The two logarithms of |k - omega| combined, with c / (2 omega) - c / (2 k)
        # written as c (k - omega) / (2 omega k), so that nothing cancels.
        value = (
            c / (2 * omega) * math.log(abs((a + omega) / ((k + omega) * (a - omega))))
        )
        value += c / (2 * k) * math.log(abs((b * b - omega**2) / (k + omega)))
        value += c * (k - omega) / (2 * omega * k) * math.log(abs(k - omega))
        return value + _tail(c * b / k, b, omega) + 0.1 / (0.25 - omega**2)

    def closed_derivative(omega):
        h = omega * 1e-6
        # The tail and the line are smooth here: their derivative by differences.
        smooth = (
            _tail(c * b / k, b, omega + h)
            + 0.1 / (0.25 - (omega + h) ** 2)
            - _tail(c * b / k, b, omega - h)
            - 0.1 / (0.25 - (omega - h) ** 2)
        ) / (2 * h)
        log = math.log(abs((k - omega) * (a + omega) / ((k + omega) * (a - omega))))
        first = -c / (2 * omega**2) * log
        first += c / (2 * omega) * (1 / (a + omega) - 1 / (k + omega) + 1 / (a - omega))
        second = -c / (2 * k) * 2 * omega / (b * b - omega**2)
        # The two 1/(k - omega) terms cancel; combined analytically to avoid the
        # cancellation: -c / [2 omega (k - omega)] + c omega / [k (k^2 - omega^2)].
        combined = -c * (2 * omega + k) / (2 * omega * k * (k + omega))
        return first + second + combined + smooth

    toy = _toy([a, k, b], [c, c, c * b / k])
    for delta in 10.0 ** -np.arange(2, 13):
        for omega in (k * (1 - delta), k * (1 + delta)):
            real, _ = toy.complex_polarizability_au(np.array([omega]))
            assert real[0] == pytest.approx(closed(omega), rel=1e-12, abs=0.0)
            derivative, _ = toy.dcomplex_polarizability_domega_au(
                np.array([omega]), knot_eta=1e-13
            )
            # The smooth parts' differences leave 1e-9; the logarithm itself is exact.
            assert derivative[0] == pytest.approx(
                closed_derivative(omega), rel=1e-8, abs=0.0
            )
    real, _ = toy.complex_polarizability_au(np.array([k]))
    # At the knot the two logarithms of |k - omega| cancel: the closed form's limit.
    limit = c / (2 * k) * math.log((a + k) * (b * b - k * k) / (4 * k * k * abs(a - k)))
    limit += _tail(c * b / k, b, k) + 0.1 / (0.25 - k * k)
    assert real[0] == pytest.approx(limit, rel=1e-12, abs=0.0)
    # Exactly at the knot, and within eta of it, the mean of the two sides at eta.
    eta = 1e-6
    sides = [closed_derivative(k * (1 - eta)), closed_derivative(k * (1 + eta))]
    for omega in (k, k * (1 + eta / 2), k * (1 - 0.999 * eta)):
        derivative, _ = toy.dcomplex_polarizability_domega_au(
            np.array([omega]), knot_eta=eta
        )
        assert derivative[0] == pytest.approx(np.mean(sides), rel=1e-7, abs=0.0)


def test_the_distribution_refuses_bad_inputs():
    toy = _toy([1.0, 2.0], [0.3, 0.3])
    with pytest.raises(ArgumentError, match="knot_eta"):
        toy.dcomplex_polarizability_domega_au(np.array([1.5]), knot_eta=0.0)
    with pytest.raises(ArgumentError, match="not negative"):
        toy.complex_polarizability_au(np.array([-1.0]))
    with pytest.raises(ValueError, match="positive"):
        _toy([1.0, 2.0], [0.3, 0.0])
    real, imaginary = toy.complex_polarizability_au(np.array([np.nan, 0.5, 1.5]))
    assert np.isnan(real[0]) and np.isnan(real[1]) and np.isfinite(real[2])
    assert imaginary[2] > 0
    # Far above the table the tail is analytic and the derivative finite.
    derivative, _ = toy.dcomplex_polarizability_domega_au(
        np.array([5e4]), knot_eta=1e-6
    )
    assert np.isfinite(derivative[0])


# --- the singular points of the entries ---------------------------------------------


@pytest.mark.parametrize("gas", GASES)
def test_every_stored_point_and_its_neighbours(gas):
    m = entries.euv_entry(f"euv/{gas}")
    points = m.structure.singular_points
    stored = np.array([p.wavelength for p in points])
    kinds = np.array([p.kind for p in points])
    below = np.nextafter(stored, 0)
    above = np.nextafter(stored, np.inf)
    at = m.support(stored)
    alpha = m.complex_polarizability(stored, warn=False)
    derivative = m.dpolarizability_domega(stored, warn=False)
    # A bound point (a resonance counted only in the uncertainty) has finite values.
    singular = (kinds == "pole") | (kinds == "step")
    assert np.all(at.singular == singular)
    assert not np.any(at.qualified[singular])
    assert np.all(np.isnan(alpha[singular])) and np.all(np.isnan(derivative[singular]))
    assert np.all(np.isnan(m.polarizability(stored[singular], warn=False)))
    for side in (below, above):
        support = m.support(side)
        assert not np.any(support.singular)
        value = m.complex_polarizability(side, warn=False)
        given = (support.kind != "lines") & (support.kind != "series")
        assert np.all(np.isfinite(value[given]))
    knots = ~singular
    knot_kind = at.kind[knots]
    finite = (knot_kind != "lines") & (knot_kind != "series")
    assert np.all(np.isfinite(alpha[knots][finite]))
    assert np.all(np.isfinite(derivative[knots][finite]))
    # A knot inside a qualified interval stays qualified.
    inside = np.array([any(a < w < b for a, b in m.intervals) for w in stored[knots]])
    assert np.all(at.qualified[knots][inside])
    # Exactly at a knot the derivative is the mean of the two sides at eta: the sides
    # from the distribution with a negligible eta, so that they are evaluated there.
    eta = m.structure.knot_eta
    at_knot = np.array([p.energy_ev for p in points])[knots][inside][:20]
    knot_au = m.distribution.continuum_energies[
        np.isin(m.distribution.continuum_energies * EV_PER_HARTREE, at_knot)
        | np.isin(
            np.round(m.distribution.continuum_energies * EV_PER_HARTREE, 9),
            np.round(at_knot, 9),
        )
    ][:20]
    sides = [
        m.distribution.dcomplex_polarizability_domega_au(
            knot_au * (1 + s * eta), knot_eta=1e-15
        )
        for s in (-1, 1)
    ]
    mean = np.mean([r + 1j * i for r, i in sides], axis=0)
    got = m.dpolarizability_domega(_wavelength(knot_au * EV_PER_HARTREE), warn=False)
    # Both evaluate the same two points: rounding only.
    np.testing.assert_allclose(
        got / (AU_POLARIZABILITY / AU_ANGULAR_FREQUENCY), mean, rtol=1e-12, atol=0
    )


def test_helium_guard_is_never_qualified():
    m = entries.euv_entry("euv/He")
    threshold = m.structure.thresholds[0].energy_ev
    guard = m.structure.guard_ev
    energy = threshold + np.linspace(0.0, guard, 1001)
    support = m.support(_wavelength(energy))
    assert not np.any(support.qualified)
    assert set(support.kind.tolist()) == {"series"}
    assert m.support(_wavelength(threshold + 1.01 * guard)).qualified


def test_the_derivative_is_the_difference_between_knots():
    for gas in ("He", "Ar"):
        m = entries.euv_entry(f"euv/{gas}")
        knots = np.sort(
            [p.energy_ev for p in m.structure.singular_points if p.kind == "knot"]
        )
        middles = (knots[:-1] + knots[1:]) / 2
        wavelength = _wavelength(middles)
        wavelength = wavelength[m.support(wavelength).qualified][::25]
        omega = 2 * np.pi * C / wavelength
        analytic = m.dpolarizability_domega(wavelength, warn=False)
        h = omega * 1e-6
        difference = (
            m.complex_polarizability(2 * np.pi * C / (omega + h), warn=False)
            - m.complex_polarizability(2 * np.pi * C / (omega - h), warn=False)
        ) / (2 * h)
        # Second order in a step of 1e-6 relative, far from the knots: 1e-6.
        np.testing.assert_allclose(difference, analytic, rtol=1e-6, atol=0)


# --- a grid that hits a boundary -----------------------------------------------------


def _bins_through(omega_target, k0=4096):
    """Return a DFT grid k d_omega that holds omega_target in one bin exactly."""
    for k in range(k0, k0 + 64):
        step = omega_target / k
        if k * step == omega_target:
            return np.arange(1, 2 * k) * step, k - 1
    raise AssertionError  # pragma: no cover - found within a few tries


def test_a_fourier_grid_that_hits_a_threshold_a_gap_edge_and_a_knot():
    m = entries.euv_entry("euv/Ar")
    s = m.structure
    averaged = next(g for g in m.gaps if g.kind == "averaged")
    knot = next(
        p
        for p in s.singular_points
        if p.kind == "knot" and any(a < p.wavelength < b for a, b in m.intervals)
    )
    for target, qualified in [
        (s.thresholds[0].energy_ev, False),
        (float(_energy(averaged.lower)), False),
        (knot.energy_ev, True),
    ]:
        omega_target = target * E_CHARGE / HBAR
        grid, index = _bins_through(omega_target)
        wavelength = 2 * np.pi * C / grid
        support = m.support(wavelength)
        assert support.qualified[index] == qualified
        if qualified:
            assert np.isfinite(m.complex_polarizability(wavelength[index], warn=False))
    # The threshold's bin is the step itself: singular, NaN.
    grid, index = _bins_through(s.thresholds[0].energy_ev * E_CHARGE / HBAR)
    assert m.support(2 * np.pi * C / grid[index]).singular


# --- the configuration's checks ---------------------------------------------------


def test_a_bad_configuration_is_refused(variant):
    with pytest.raises(DataError, match="no threshold labelled"):
        entries._structure(
            variant("Ar", lambda t: t.replace('lower = "3p5 2P3/2"', 'lower = "nope"'))
        )
    with pytest.raises(DataError, match="overlaps"):
        entries._structure(
            variant("Ar", lambda t: t.replace("lower = 25.0", "lower = 16.0"))
        )
    with pytest.raises(DataError, match="overlaps"):
        entries._structure(
            variant("Ar", lambda t: t.replace("upper = 327.0", "upper = 600.0"))
        )
    with pytest.raises(DataError, match="without a guard"):
        entries._structure(
            variant("He", lambda t: t.replace("guard_ev = 0.010", "guard_ev = 0.0"))
        )
    with pytest.raises(DataError, match="only averaged"):
        entries._structure(
            variant(
                "Ar",
                lambda t: t.replace(
                    'kind = "averaged"\nabsorption = "mean"\nlower = 25.0',
                    'kind = "lines"\nabsorption = "none"\nlower = 25.0',
                ),
            )
        )
    with pytest.raises(DataError, match="has no rows"):
        entries._structure(
            variant("He", lambda t: t.replace('rows = ["II-13"', 'rows = ["II-99"'))
        )
    with pytest.raises(DataError, match="no rows"):
        variant("He", lambda t: t.replace('"II-12"]', '"II-99"]', 1))
    with pytest.raises(DataError, match="no rows"):
        variant("He", lambda t: t.replace('"65.40"]', '"65.41"]'))
    with pytest.raises(DataError, match="within 2 eV"):
        variant(
            "Ar",
            lambda t: t.replace(
                'dataset = "chan_1992/continuum_Ar"',
                'dataset = "chan_1992/continuum_Ar"\nmin_ev = 30.0',
            ),
        )
    with pytest.raises(ValueError, match="cannot supply"):
        entries.Gap(
            lower=1e-8,
            upper=2e-8,
            kind="lines",
            real_part=True,
            absorption="mean",
            reason="",
            sources=(),
        )
    with pytest.raises(ValueError, match="lower < upper"):
        entries.Gap(
            lower=2e-8,
            upper=1e-8,
            kind="averaged",
            real_part=True,
            absorption="mean",
            reason="",
            sources=(),
        )


def test_a_threshold_from_a_level_and_an_offset_bound(variant):
    built = variant("Ar", lambda t: t)
    labels = {t.label: t for t in built.thresholds}
    assert labels["3p5 2P1/2"].sources == (
        "nist_asd_2026/ie_Ar_I",
        "nist_asd_2026/level_Ar+_2P12",
    )
    # Krypton's level states no uncertainty: the limit has none.
    kr = euv.construction("Kr").thresholds[1]
    assert math.isnan(kr.sigma_ev)
    ar = euv.construction("Ar").thresholds[1]
    assert ar.sigma_ev > 0


def test_a_gap_may_end_at_the_last_measured_energy(variant):
    last = euv.construction("Ar").last_measured_ev
    built = variant("Ar", lambda t: t.replace("upper = 327.0", f"upper = {last!r}"))
    structure = entries._structure(built)
    # No qualified interval above the gap: the highest one ends where it begins.
    assert float(_energy(structure.intervals[0][0])) == pytest.approx(
        321.0, rel=1e-15, abs=0.0
    )


def test_the_released_index_is_the_registry_index():
    m = entries.euv_entry("euv/Ar")
    state = State(101325.0, 273.15)
    wavelength = _qualified_grid(m, 4)
    released = euv.euv_model("Ar").refractive_index(wavelength, state)
    # The same polarizability through the same Lorentz-Lorenz relation, written two
    # ways: rounding only.
    np.testing.assert_allclose(
        m.refractive_index(wavelength, state), released, rtol=1e-13, atol=0
    )
    assert released.shape == wavelength.shape
