# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The uncertainty of the EUV entries' complex polarizability (OEP 10, phase 2).

The rows of OEP 10's section 8, part A, from "The sensitivities" to "Coverage": the
sensitivities against rebuilt distributions, the linearisation against an ensemble,
the pseudo-line's position against an ensemble that rebuilds and constrains the model
and against closed-form moments, the correlation length and the coverage (the
manual's tables, written by ``tools/euv_uncertainty_tables.py``), with the
uncertainty at and next to the singular points and the configuration's checks.
"""

import dataclasses
import functools
import importlib.util
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

from optmat import _catalogue
from optmat.constants import E_CHARGE, HBAR, C
from optmat.exceptions import ArgumentError, DataError, ModelRangeWarning
from optmat.gas import GAS_DATA_DIRECTORY, euv
from optmat.gas.euv import EV_PER_HARTREE, OscillatorDistribution
from optmat.gas.gases import Gas
from optmat.gas.models import euv as entries
from optmat.gas.models import euv_uncertainty as eu
from optmat.gas.models.euv import EUVModel
from optmat.gas.models.registry import model

ROOT = Path(__file__).parents[1]
GASES = ("He", "Ne", "Ar", "Kr", "Xe")


def _tool():
    path = ROOT / "tools" / "euv_uncertainty_tables.py"
    spec = importlib.util.spec_from_file_location("euv_uncertainty_tables", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("euv_uncertainty_tables", module)
    spec.loader.exec_module(module)
    return module


T = _tool()


def _entry(gas: str) -> EUVModel:
    result = model(f"euv/{gas}")
    assert isinstance(result, EUVModel)
    return result


def _wavelength(energy_ev):
    return 2 * np.pi * C / (np.asarray(energy_ev, dtype=float) * E_CHARGE / HBAR)


def _complex(d: OscillatorDistribution, omega) -> np.ndarray:
    real, imaginary = d.complex_polarizability_au(omega)
    return np.asarray(real) + 1j * np.asarray(imaginary)


@pytest.fixture
def variant(tmp_path, monkeypatch):
    """Return a function that builds a gas's entry from an edited configuration."""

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


# --- the linear response of the distribution ---------------------------------------


@pytest.mark.parametrize("gas", ["He", "Ar"])
def test_the_continuum_response_is_the_derivative_of_a_rebuilt_distribution(gas):
    d = euv.construction(gas).distribution
    energies = d.continuum_energies
    rng = np.random.default_rng(7)
    weights = np.column_stack(
        [
            rng.normal(size=len(energies)),
            np.where(
                (np.arange(len(energies)) >= 5) & (np.arange(len(energies)) < 9), 1, 0
            ),
            np.ones(len(energies)),
        ]
    ).astype(float)
    # Next to the threshold, ordinary frequencies, the tail, and exactly a knot.
    omega = np.array(
        [d.threshold * 1.0001, 0.8, 1.0, 1.5, 3.0, 20.0, 100.0, energies[3]]
    )
    response, sums = d.continuum_response_au(omega, weights, (-2.0, -4.0, 0.0))
    step = 1e-5
    for j in range(weights.shape[1]):
        sides = [
            dataclasses.replace(
                d,
                continuum_density=d.continuum_density * (1 + s * step * weights[:, j]),
            )
            for s in (1, -1)
        ]
        difference = (_complex(sides[0], omega) - _complex(sides[1], omega)) / (
            2 * step
        )
        # Central differences: the response is linear in the density, so only the
        # power law between rows is second order in the step (1e-10) and rounding
        # (1e-16 / 1e-5 of values of order 1) remains; 1e-8 relative, 1e-9 absolute.
        np.testing.assert_allclose(response[:, j], difference, rtol=1e-8, atol=1e-9)
        for i, k in enumerate((-2.0, -4.0, 0.0)):
            moment = (sides[0].sum_rule(k) - sides[1].sum_rule(k)) / (2 * step)
            assert sums[i, j] == pytest.approx(moment, rel=1e-8, abs=1e-9)


def test_the_continuum_response_at_the_step_and_its_checks():
    d = euv.construction("Ar").distribution
    weights = np.ones((len(d.continuum_energies), 1))
    response, _ = d.continuum_response_au(np.array([d.threshold, np.nan, 1.0]), weights)
    assert np.isnan(response[0, 0]) and np.isnan(response[1, 0])
    assert np.isfinite(response[2, 0])
    with pytest.raises(ArgumentError, match="one row per tabulated energy"):
        d.continuum_response_au(np.array([1.0]), np.ones((3, 1)))
    for bad in (0.0, -1.0, np.inf):
        with pytest.raises(ArgumentError, match="positive and finite"):
            d.continuum_response_au(np.array([bad]), weights)


# --- the sensitivities against rebuilt distributions -------------------------------


@dataclasses.dataclass(frozen=True)
class _Deltas:
    """Each ingredient's change of the distribution per unit of its u_j."""

    names: tuple[str, ...]
    energies: np.ndarray  # ingredients x lines, hartree
    strengths: np.ndarray  # ingredients x lines
    density: np.ndarray  # ingredients x tabulated energies
    bound: dict[int, tuple[np.ndarray, np.ndarray]]  # poles not in the model


@functools.cache
def _deltas(gas: str) -> _Deltas:
    m = _entry(gas)
    d = m.distribution
    inputs = m.uncertainty_inputs
    linear, _ = eu._linear(m, np.array([1.0]), inputs.correlation_length, ())
    count, lines, table = (
        len(linear.names),
        len(d.line_energies),
        len(d.continuum_energies),
    )
    energies, strengths = np.zeros((count, lines)), np.zeros((count, lines))
    density, bound = np.zeros((count, table)), {}
    rows = np.arange(table)
    modes, _ = eu._modes(inputs, inputs.correlation_length)
    hats = eu._hats(d.continuum_energies * EV_PER_HARTREE, inputs.node_energies_ev)
    hats = hats * (rows < inputs.measured_rows)[:, None]
    shared = np.array([x.kind in {"measured", "pseudo"} for x in m.structure.lines])
    items = {x.name: x for x in inputs.ingredients}
    for j, name in enumerate(linear.names):
        if name.startswith("continuum mode"):
            density[j] = d.continuum_density * (hats @ modes[:, j])
            if math.isfinite(inputs.normalisation_ev):
                at = eu._hats(
                    np.array([inputs.normalisation_ev]), inputs.node_energies_ev
                )
                strengths[j, shared] = d.line_strengths[shared] * float(
                    (at @ modes)[0, j]
                )
            continue
        item = items[name]
        if item.kind == "strength":
            strengths[j, item.lines[0]] = item.sigma
        elif item.kind == "position":
            energies[j, item.lines[0]] = item.sigma / EV_PER_HARTREE
        elif item.kind == "scale":
            strengths[j, list(item.lines)] = (
                item.sigma * d.line_strengths[list(item.lines)]
            )
        elif item.kind == "bound":
            bound[j] = (
                np.array(item.energies_ev) / EV_PER_HARTREE,
                item.sigma * np.array(item.strengths),
            )
        elif item.kind == "tail":
            density[j] = (
                d.continuum_density * item.sigma * (rows >= inputs.measured_rows)
            )
    return _Deltas(linear.names, energies, strengths, density, bound)


def _rebuilt(gas: str, steps: dict[int, float]) -> OscillatorDistribution:
    """Return the distribution with ingredients moved by the given steps of u_j."""
    d = _entry(gas).distribution
    deltas = _deltas(gas)
    columns = np.array(list(steps), dtype=int)
    z = np.array(list(steps.values()))
    energies = d.line_energies + z @ deltas.energies[columns]
    strengths = d.line_strengths + z @ deltas.strengths[columns]
    density = d.continuum_density + z @ deltas.density[columns]
    for j, zj in steps.items():
        if j in deltas.bound:
            e, f = deltas.bound[j]
            energies = np.concatenate([energies, e])
            strengths = np.concatenate([strengths, zj * f])
    order = np.argsort(energies, kind="stable")
    return dataclasses.replace(
        d,
        line_energies=energies[order],
        line_strengths=strengths[order],
        continuum_density=density,
    )


@pytest.mark.parametrize("gas", ["He", "Ar"])
def test_each_sensitivity_against_rebuilt_distributions(gas):
    m = _entry(gas)
    inputs = m.uncertainty_inputs
    # Above the threshold, between two lines (Ar) or below the first (He), and far.
    omega = np.array([18.0, 30.0, 80.0, 300.0]) / EV_PER_HARTREE
    if gas == "Ar":
        omega = np.append(omega, 11.7 / EV_PER_HARTREE)
    linear, _ = eu._linear(m, omega, inputs.correlation_length, ())
    kinds = {x.name: x.kind for x in inputs.ingredients}
    columns = [
        j
        for j, name in enumerate(linear.names)
        if kinds.get(name) != "fill"  # a step in the density: the closed-form test
    ]
    step = 1e-4
    fd_values = np.zeros((len(omega), len(columns)), dtype=complex)
    fd_static = np.zeros(len(columns))
    for i, j in enumerate(columns):
        up, down = (_rebuilt(gas, {j: s * step}) for s in (1, -1))
        fd_values[:, i] = (_complex(up, omega) - _complex(down, omega)) / (2 * step)
        fd_static[i] = (up.sum_rule(-2) - down.sum_rule(-2)) / (2 * step)
    # Second order in the step (the positions; 1e-8 relative) and rounding: values of
    # order 10 a.u. differenced at 1e-4 lose 10 * 2e-16 / 1e-4 = 2e-11 absolute.
    np.testing.assert_allclose(
        linear.values[:, columns], fd_values, rtol=1e-6, atol=1e-10
    )
    np.testing.assert_allclose(linear.static[columns], fd_static, rtol=1e-6, atol=1e-10)
    # K, and the sum of the squared components against a'a - (a'g)^2/V, from the
    # rebuilt columns; argon's fill column is the module's, checked against its
    # closed form below.
    full_values, full_static = linear.values.copy(), linear.static.copy()
    full_values[:, columns], full_static[columns] = fd_values, fd_static
    variance = full_static @ full_static + linear.sigma0**2
    gain = full_values @ full_static / variance
    got_gain, components = eu._estimate(linear)
    np.testing.assert_allclose(got_gain, gain, rtol=1e-6, atol=1e-12)
    for part in (np.real, np.imag):
        a = part(full_values)
        expected = np.sum(a**2, axis=1) - (a @ full_static) ** 2 / variance
        # The squared components cancel to a'a - (a'g)^2/V; their sum agrees to the
        # rebuilt columns' accuracy squared (1e-6 relative).
        np.testing.assert_allclose(
            np.sum(part(components) ** 2, axis=1), expected, rtol=1e-6, atol=1e-16
        )
    names, everything, offset = eu.evaluate(m, omega, inputs.correlation_length)
    assert len(names) == everything.shape[1]
    assert np.all(np.isfinite(offset))


def test_the_modes_reproduce_the_stated_covariance():
    # The parametrisation itself: the continuum's nodes, their stated accuracy and the
    # covariance sigma_i sigma_j exp(-|ln E_i/E_j|/ell), written out independently.
    for gas, stated in (("He", {0.01, 0.015, 0.02}), ("Ar", {0.05})):
        m = _entry(gas)
        inputs = m.uncertainty_inputs
        nodes = inputs.node_energies_ev
        threshold = euv.construction(gas).thresholds[0].energy_ev
        last = euv.construction(gas).last_measured_ev
        assert nodes[0] == pytest.approx(threshold, rel=1e-12, abs=0.0)
        assert nodes[-1] == pytest.approx(last, rel=1e-12, abs=0.0)
        assert np.all(np.diff(np.log(nodes)) <= 0.1 + 1e-12)
        assert {round(float(x), 6) for x in inputs.node_sigma} <= stated
        for length in (0.3, 1.0, 3.0):
            modes, _ = eu._modes(inputs, length)
            covariance = np.array(
                [
                    [
                        si * sj * math.exp(-abs(math.log(ei / ej)) / length)
                        for ej, sj in zip(nodes, inputs.node_sigma, strict=True)
                    ]
                    for ei, si in zip(nodes, inputs.node_sigma, strict=True)
                ]
            )
            # An eigen-decomposition reproduces its matrix to rounding of the
            # largest entry (sigma^2 <= 2.5e-3).
            np.testing.assert_allclose(modes @ modes.T, covariance, rtol=0, atol=1e-15)
        # The interpolation is a partition of unity on the measured rows, nothing above.
        table_ev = m.distribution.continuum_energies * EV_PER_HARTREE
        hats = eu._hats(table_ev, nodes)
        measured = np.arange(len(table_ev)) < inputs.measured_rows
        np.testing.assert_allclose(hats[measured].sum(axis=1), 1.0, rtol=0, atol=1e-12)


def test_the_fill_against_its_closed_form():
    # A constant density g on [a, b]: Re = (g/2w) ln|(b-w)(a+w)/((b+w)(a-w))| and
    # Im = pi g/(2w) inside, against scipy's Cauchy-weighted quadrature.
    a, b, g = 0.58, 0.62, 0.3
    omega = np.array([0.4, 0.6, 0.7, 2.0])
    values, sums = eu._fill_terms(g, a, b, omega, (-2.0, -4.0))
    for w, value in zip(omega, values, strict=True):
        # 1/(E^2 - w^2) = [1/(E - w) - 1/(E + w)]/(2w): the first by the Cauchy weight.
        half = g / (2 * w)
        pv = (
            quad(lambda e, h=half: h, a, b, weight="cauchy", wvar=w)[0]
            if a < w < b
            else quad(lambda e, h=half, x=w: h / (e - x), a, b)[0]
        )
        regular = quad(lambda e, h=half, x=w: h / (e + x), a, b)[0]
        # quad's own accuracy, 1e-10 relative.
        assert value.real == pytest.approx(pv - regular, rel=1e-9, abs=1e-12)
        inside = math.pi * g / (2 * w) if a < w < b else 0.0
        assert value.imag == pytest.approx(inside, rel=1e-12, abs=0.0)
    for k, total in zip((-2.0, -4.0), sums, strict=True):
        assert total == pytest.approx(
            g * (b ** (k + 1) - a ** (k + 1)) / (k + 1), rel=1e-12, abs=0.0
        )


# --- the linearisation against an ensemble -----------------------------------------


@pytest.mark.parametrize("gas", ["He", "Ar"])
def test_the_linearisation_against_an_ensemble(gas):
    m = _entry(gas)
    inputs = m.uncertainty_inputs
    omega = np.array([20.0, 30.0, 60.0]) / EV_PER_HARTREE
    linear, _ = eu._linear(m, omega, inputs.correlation_length, ())
    gain, components = eu._estimate(linear)
    kinds = {x.name: x.kind for x in inputs.ingredients}
    columns = [j for j, n in enumerate(linear.names) if kinds.get(n) != "fill"]
    base = _complex(m.distribution, omega)
    static = m.distribution.sum_rule(-2)
    rng = np.random.default_rng(11)
    count = 1000
    errors = np.zeros((count, len(omega)), dtype=complex)
    predicted = np.zeros((count, len(omega)), dtype=complex)
    bounds = np.zeros(count)
    for n in range(count):
        z = rng.normal(size=len(columns) + 1)
        # All the ingredients moved at once, each by z_j of its u_j, rebuilt as one
        # distribution.
        sample = _rebuilt(gas, dict(zip(columns, z[:-1], strict=True)))
        relative = sample.continuum_density / m.distribution.continuum_density - 1
        bounds[n] = float(np.max(np.abs(relative))) ** 2
        delta0 = z[-1] * linear.sigma0
        errors[n] = (
            _complex(sample, omega)
            - base
            - gain * (sample.sum_rule(-2) - static - delta0)
        )
        predicted[n] = components[:, [*columns, components.shape[1] - 1]] @ z
    # Sample by sample the linearisation holds to second order: the rebuilt density
    # interpolates g(1 + eps) as a power law, linear in ln(1 + eps) rather than eps,
    # so the remainder is bounded by eps^2/2 of the response (the positions' second
    # order is far smaller); twice that, eps the sample's largest relative change.
    assert np.all(np.abs(errors - predicted) < bounds[:, None] * np.abs(base))
    for part in (np.real, np.imag):
        stated = np.sqrt(np.sum(part(components[:, [*columns, -1]]) ** 2, axis=1))
        sampled = np.std(part(errors), axis=0)
        # The ensemble's sampling error: the standard deviation of 1000 draws is
        # known to 1/sqrt(2 * 1000) = 2.2 %; 4 of those, 9 %.
        np.testing.assert_allclose(sampled, stated, rtol=0.09, atol=0.0)


# --- the pseudo-line's position -----------------------------------------------------


def test_the_position_against_an_ensemble_that_rebuilds_and_constrains():
    m = _entry("Ar")
    d = m.distribution
    inputs = m.uncertainty_inputs
    built = euv.construction("Ar")
    region_max = float(built.config["constraint"]["region_max_ev"]) / EV_PER_HARTREE
    target = d.sum_rule(-2)
    # One below the lowest line, two above the threshold.
    omega = np.array([10.0, 20.0, 40.0]) / EV_PER_HARTREE
    k = next(i for i, x in enumerate(m.structure.lines) if x.kind == "pseudo")
    low, high = (e / EV_PER_HARTREE for e in inputs.position_interval_ev)
    count = 1000
    xs = low + (high - low) * (np.arange(count) + 0.5) / count
    base = _complex(d, omega)
    shifts = []
    for x in xs:
        energies = d.line_energies.copy()
        energies[k] = x
        moved, _ = euv.constrained(
            dataclasses.replace(d, line_energies=energies), region_max, (-2.0, target)
        )
        shifts.append(_complex(moved, omega) - base)
    shifts = np.array(shifts)
    # The quadrature through the single-factor gain the constraint applies.
    released, _, _ = eu._released_gain(m, omega, ())
    mean, components, _, _ = eu._position(m, omega, released)
    # The midpoint ensemble of 1000 draws converges as 1/count^2 (1e-6 relative) and
    # the constraint's secant meets S(-2) to rounding: 1e-5 relative.
    np.testing.assert_allclose(mean, shifts.mean(axis=0), rtol=1e-5, atol=1e-12)
    for part in (np.real, np.imag):
        sampled = np.cov(part(shifts).T, bias=True)
        quadrature = part(components) @ part(components).T
        np.testing.assert_allclose(quadrature, sampled, rtol=1e-5, atol=1e-14)
    assert (
        abs(np.cov(np.real(shifts).T)[0, 1]) > 0
    )  # the two frequencies are correlated


def test_the_position_factor_against_its_closed_form_moments():
    m = _entry("Ar")
    k = next(i for i, x in enumerate(m.structure.lines) if x.kind == "pseudo")
    f, x0 = m.distribution.line_strengths[k], m.distribution.line_energies[k]
    a, b = (e / EV_PER_HARTREE for e in m.uncertainty_inputs.position_interval_ev)
    w = 20.0 / EV_PER_HARTREE
    mean, components, _, _ = eu._position(m, np.array([w]), np.zeros(1, dtype=complex))

    def first(x):
        return math.log(abs((x - w) / (x + w))) / (2 * w)

    def second(x):
        return -x / (2 * w**2 * (x**2 - w**2)) - math.log(abs((x - w) / (x + w))) / (
            4 * w**3
        )

    m1 = (first(b) - first(a)) / (b - a)
    m2 = (second(b) - second(a)) / (b - a)
    # 64 Gauss-Legendre nodes on a function analytic over the interval: rounding.
    assert mean[0].real == pytest.approx(
        f * (m1 - 1 / (x0**2 - w**2)), rel=1e-10, abs=0.0
    )
    variance = float(np.sum(np.real(components) ** 2))
    assert variance == pytest.approx(f**2 * (m2 - m1**2), rel=1e-8, abs=0.0)


def test_sixty_four_nodes_are_the_smallest_rule_within_one_percent():
    # Against 1024 nodes, from 1 meV above each threshold: 32 nodes miss by about 3 %
    # for argon, 64 agree to 4e-4 (1 % of the stated uncertainty is the criterion).
    m = _entry("Ar")
    threshold = euv.construction("Ar").thresholds[0].energy_ev
    energy = threshold + np.geomspace(1e-3, 3.0, 60)
    omega = energy / EV_PER_HARTREE

    def stated(nodes):
        inputs = dataclasses.replace(m.uncertainty_inputs, position_nodes=nodes)
        mm = dataclasses.replace(m, uncertainty_inputs=inputs)
        _, components, offset = eu.evaluate(mm, omega, 1.0)
        return np.sqrt(np.sum(np.real(components) ** 2, axis=1) + np.real(offset) ** 2)

    reference = stated(1024)
    assert np.max(np.abs(stated(64) / reference - 1)) < 0.01
    assert np.max(np.abs(stated(32) / reference - 1)) > 0.01


# --- the public interface -------------------------------------------------------------


@pytest.mark.parametrize("gas", GASES)
def test_the_uncertainty_is_stated_in_every_qualified_interval(gas):
    m = _entry(gas)
    for low, high in m.intervals:
        wavelength = np.geomspace(low, high, 12)[1:-1]
        u = m.polarizability_uncertainty(wavelength)
        alpha = m.complex_polarizability(wavelength)
        assert np.all(np.isfinite(u.real)) and np.all(u.real > 0)
        assert np.all(np.isfinite(u.imag)) and np.all(u.imag > 0)
        # The imaginary part is local: its relative uncertainty is the continuum's
        # stated accuracy there, reduced by the constraint (to 0.38 of it at least,
        # helium at 30 eV) and raised by the fill, the normalisation and the offset
        # (to 1.19 of it at most, neon); 0.25 and 1.25 of the stated range.
        absorption = np.imag(alpha)
        sigma = m.uncertainty_inputs.node_sigma
        relative = u.imag / absorption
        assert np.all((relative > 0.25 * sigma.min()) & (relative < 1.25 * sigma.max()))
        assert np.all(np.abs(u.correlation) <= 1)
        total = (
            sum(np.real(c) ** 2 for c in u.components.values()) + np.real(u.offset) ** 2
        )
        np.testing.assert_allclose(np.sqrt(total), u.real, rtol=1e-12, atol=0.0)
        assert u.correlation_length == m.uncertainty_inputs.correlation_length


def test_the_classes_of_the_uncertainty():
    m = _entry("Ar")
    threshold = m.structure.thresholds[0].energy_ev
    lines = [x.energy_ev for x in m.structure.lines if x.kind == "measured"]
    between = (lines[0] + lines[1]) / 2
    wavelength = _wavelength([between, (lines[-1] + threshold) / 2, 50.0])
    with pytest.warns(ModelRangeWarning):
        u = m.polarizability_uncertainty(wavelength)
    # In a lines gap the real part's, with the positions counted; in the series gap
    # neither part.
    assert np.isfinite(u.real[0]) and np.isnan(u.imag[0])
    assert np.isnan(u.real[1]) and np.isnan(u.imag[1])
    assert np.isfinite(u.real[2]) and np.isfinite(u.imag[2])
    positions = [n for n in u.components if n.endswith("position")]
    assert any(abs(u.components[n][0].real) > 0 for n in positions)
    # Only a series gap: nothing evaluated.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ModelRangeWarning)
        alone = m.polarizability_uncertainty(wavelength[1])
    assert np.isnan(alone.real) and alone.real.shape == ()
    # A scalar keeps its shape; no warning when asked for none.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        one = m.polarizability_uncertainty(float(wavelength[0]), warn=False)
    assert one.real.shape == () and one.offset.shape == ()


@pytest.mark.parametrize("gas", GASES)
def test_the_uncertainty_at_every_stored_point_and_next_to_it(gas):
    m = _entry(gas)
    points = m.structure.singular_points
    stored = np.array([p.wavelength for p in points])
    kinds = np.array([p.kind for p in points])
    singular = (kinds == "pole") | (kinds == "step")
    bound = kinds == "bound"
    u = m.polarizability_uncertainty(stored, warn=False)
    assert np.all(np.isinf(u.real[singular])) and np.all(np.isinf(u.imag[singular]))
    # A resonance counted as a bound: the real part's uncertainty has a pole, the
    # imaginary part's does not (the model gives it no absorption), and the values
    # are finite and not marked singular by the support mask.
    assert np.all(np.isinf(u.real[bound])) and np.all(np.isfinite(u.imag[bound]))
    assert np.all(np.isfinite(m.complex_polarizability(stored[bound], warn=False)))
    assert not np.any(m.support(stored[bound]).singular)
    assert bound.sum() == (6 if gas == "He" else 0)
    first_measured = euv.construction(gas).continuum_energies_ev[1]
    fill = np.array([p.energy_ev == first_measured for p in points]) & (
        "fill" in {x.kind for x in m.uncertainty_inputs.ingredients}
    )
    support = m.support(stored)
    given = ~singular & ~bound & (support.kind != "lines") & (support.kind != "series")
    # At a knot finite, except the real part where the fill's density steps: the
    # first measured energy, in each heavier gas's averaged gap.
    assert np.all(np.isfinite(u.real[given & ~fill]))
    assert np.all(np.isinf(u.real[fill]))
    assert np.all(np.isfinite(u.imag[given]))
    assert not np.any(support.qualified[fill])
    for side in (np.nextafter(stored, 0), np.nextafter(stored, np.inf)):
        near = m.polarizability_uncertainty(side, warn=False)
        kind = m.support(side).kind
        real_given = kind != "series"
        imaginary_given = real_given & (kind != "lines")
        assert np.all(np.isfinite(near.real[real_given]))
        assert np.all(np.isfinite(near.imag[imaginary_given]))
        assert np.all(np.isnan(near.real[~real_given]))
        assert np.all(np.isnan(near.imag[~imaginary_given]))


def test_a_qualified_knot_on_a_fourier_grid_has_a_finite_uncertainty():
    m = _entry("Ar")
    knot = next(
        p
        for p in m.structure.singular_points
        if p.kind == "knot" and any(a < p.wavelength < b for a, b in m.intervals)
    )
    target = knot.energy_ev * E_CHARGE / HBAR
    # A bin count whose step meets the knot exactly: found within a few tries.
    k = next(k for k in range(4096, 4096 + 64) if (target / k) * k == target)
    step = target / k
    grid = np.arange(1, 2 * k) * step
    u = m.polarizability_uncertainty(2 * np.pi * C / grid[k - 1], warn=False)
    assert np.isfinite(u.real) and np.isfinite(u.imag)


def test_the_correlation_length():
    m = _entry("He")
    wavelength = _wavelength([30.0, 50.0])
    by_length = {
        length: m.polarizability_uncertainty(wavelength, correlation_length=length)
        for length in (0.3, 1.0, 3.0)
    }
    default = m.polarizability_uncertainty(wavelength)
    np.testing.assert_array_equal(default.real, by_length[1.0].real)
    assert by_length[0.3].correlation_length == 0.3
    # A longer correlation leaves less after the constraint (the manual's coverage).
    assert np.all(by_length[3.0].real < by_length[0.3].real)
    for bad in (0.0, -1.0, math.inf, math.nan):
        with pytest.raises(ArgumentError, match="correlation length"):
            m.polarizability_uncertainty(wavelength, correlation_length=bad)
        with pytest.raises(ArgumentError, match="correlation length"):
            m.dipole_sum(-2, correlation_length=bad)


def test_the_dipole_sums():
    he = _entry("He")
    s = he.dipole_sum(-2)
    # S(-2) is the constraint's target: its uncertainty is that of the target and the
    # known offset, below 1e-6 a.u.
    assert s.value == pytest.approx(he.distribution.sum_rule(-2), rel=1e-15, abs=0.0)
    assert s.uncertainty < 1e-6
    assert he.dipole_sum(-4, correlation_length=0.3).correlation_length == 0.3
    ar = _entry("Ar")
    zero = ar.dipole_sum(0)
    # The TRK sum: the number of electrons, within its stated uncertainty.
    assert abs(zero.value - 18) < 3 * zero.uncertainty
    for bad in (2.5, 3.0):
        with pytest.raises(ArgumentError, match=r"k < 2\.5"):
            ar.dipole_sum(bad)


def test_the_line_accuracies_reach_the_structure_record():
    accuracy = euv.nist_line_accuracy(Gas.He)
    grades = {grade for grade, _ in accuracy.values()}
    assert grades <= {"AAA", "AA"}
    m = _entry("He")
    measured = [x for x in m.structure.lines if x.kind == "measured"]
    assert all(0 < x.energy_sigma_ev < 1e-6 for x in measured)
    assert all(
        math.isnan(x.energy_sigma_ev)
        for x in m.structure.lines
        if x.kind == "continued"
    )
    ar = _entry("Ar")
    assert {x.energy_sigma_ev for x in ar.structure.lines if x.kind == "measured"} == {
        0.001
    }
    ne = euv.nist_line_accuracy(Gas.Ne)
    assert {"B+", "C+", "D+"} <= {grade for grade, _ in ne.values()}


def test_the_line_accuracies_skip_excited_lower_states(tmp_path, monkeypatch):
    path = tmp_path / "external" / "nist_asd" / "Ar_I_lines.tsv"
    path.parent.mkdir(parents=True)
    path.write_text(
        "fik\tJ_k\tEi(cm-1)\tritz_wl_vac(nm)\tobs_wl_vac(nm)\tunc_ritz_wl\tAcc\n"
        "0.2\t1\t10\t100\t\t0.001\tA\n"
        "0.3\t1\t0\t\t200\t\tB+\n"
        "0.4\t1\t0\t50\t\t0.0005\tAA\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(euv, "DATA_DIRECTORY", tmp_path)
    accuracy = euv.nist_line_accuracy(Gas.Ar)
    assert len(accuracy) == 2
    grade, sigma = accuracy[45.56335252767 / 200]
    # No Ritz wavelength: no stated position uncertainty.
    assert grade == "B+" and math.isnan(sigma)
    assert accuracy[45.56335252767 / 50] == ("AA", 0.0005 / 50)


# --- the inputs and the configuration's checks -------------------------------------


def test_the_inputs_as_curated():
    he = _entry("He").uncertainty_inputs
    assert he.correlation_length == 1.0 and he.position_nodes == 0
    assert math.isnan(he.normalisation_ev)
    # Samson et al.'s stated 1-2 % (samson_1994).
    assert he.node_sigma.min() == pytest.approx(0.01, rel=1e-12, abs=0.0)
    assert he.node_sigma.max() == pytest.approx(0.02, rel=1e-12, abs=0.0)
    ar = _entry("Ar").uncertainty_inputs
    assert ar.normalisation_ev == 21.218 and ar.position_nodes == 64
    assert np.all(ar.node_sigma == pytest.approx(0.05, rel=1e-12, abs=0.0))
    assert _entry("Xe").uncertainty_inputs.normalisation_ev == 16.848
    ne = _entry("Ne").uncertainty_inputs
    assert ne.continuum_reading == "choice"
    fill = next(x for x in ne.ingredients if x.kind == "fill")
    # Uniform from nothing to twice the present fill (Q4): 2/sqrt(12).
    assert fill.sigma == pytest.approx(2 / math.sqrt(12), rel=1e-15, abs=0.0)
    assert set(eu.INGREDIENT_KINDS) >= {
        x.kind for g in GASES for x in _entry(g).uncertainty_inputs.ingredients
    }


def _without(table: str):
    """Return an edit that drops a key or a table of the [uncertainty] section."""

    def edit(text):
        lines = text.splitlines()
        out = [x for x in lines if not x.startswith(table)]
        return "\n".join(out) + "\n"

    return edit


def test_a_bad_uncertainty_configuration_is_refused(variant, monkeypatch):
    def cut(text):
        return text.split("\n[uncertainty]")[0] + "\n"

    with pytest.raises(DataError, match=r"no \[uncertainty\] table"):
        eu.uncertainty_inputs(variant("Ar", cut))
    with pytest.raises(DataError, match="strength of the line"):
        eu.uncertainty_inputs(variant("He", _without("line_grades")))
    with pytest.raises(DataError, match="position of the line"):
        eu.uncertainty_inputs(variant("Ar", _without("line_position_sigma_ev")))
    with pytest.raises(DataError, match="states no accuracy"):
        eu.uncertainty_inputs(variant("Ne", _without("relative")))
    # Without the tail the inputs have no tail ingredient.
    built = variant("He", _without("tail"))
    assert "tail" not in {x.kind for x in eu.uncertainty_inputs(built).ingredients}
    # A constraint's target that states no uncertainty.
    built = euv.construction("Ar")
    key = str(built.config["constraint"]["dataset"])
    original = _catalogue.dataset

    def dataset(name):
        found = original(name)
        return _NoSigma(found) if name == key else found

    monkeypatch.setattr(eu._catalogue, "dataset", dataset)
    with pytest.raises(DataError, match="constraint's target"):
        eu.uncertainty_inputs(built)


class _NoSigma:
    """A dataset whose standard uncertainty is not stated."""

    def __init__(self, dataset):
        self._dataset = dataset
        self.rows = dataset.rows
        self.key = dataset.key

    def standard_uncertainty(self):
        return np.full(len(self.rows), math.nan)


def test_the_entry_carries_the_inputs_in_its_identity():
    m = _entry("Ar")
    assert "optmat.gas.models.euv_uncertainty" in EUVModel.EVALUATES_THROUGH
    assert eu.EVALUATION_VERSION >= 1
    again = eu.uncertainty_inputs(euv.construction("Ar"))
    assert again.ingredients == m.uncertainty_inputs.ingredients
    np.testing.assert_array_equal(again.node_sigma, m.uncertainty_inputs.node_sigma)
    assert entries.euv_entry("euv/Ar") is m


# --- the manual's tables -----------------------------------------------------------


def _block(name: str) -> str:
    text = "\n".join(path.read_text(encoding="utf-8") for path in T.PAGES)
    return text.split(f"<!-- {name}:start -->\n")[1].split(f"\n<!-- {name}:end -->")[0]


@pytest.fixture(scope="module")
def tables():
    return T.tables()


@pytest.mark.parametrize(
    "name",
    [
        "euv-uncertainty-liu",
        "euv-uncertainty-sums",
        *(f"euv-uncertainty-{t}-{g}" for g in GASES for t in ("inputs", "intervals")),
    ],
)
def test_the_page_holds_the_tool_output(name, tables):
    assert _block(name) == tables[name]


def test_the_coverage_as_the_page_states_it():
    energy, _, _, z_real, z_imag = T.liu_z()
    lengths = list(T.LENGTHS)
    default = lengths.index(1.0)
    outside = [
        (part, float(e))
        for part, z in (("real", z_real), ("imaginary", z_imag))
        for e, x in zip(energy, z[default], strict=True)
        if abs(x) > 2
    ]
    # The real part at 58 eV sits just inside, at 1.95.
    assert outside == [("real", 55.0), ("imaginary", 45.0)]
    # The agreement worsens as ell grows.
    assert np.all(np.abs(z_real[-1]) >= np.abs(z_real[0]))
    for gas in T.SUMS:
        for order in T.ORDERS:
            *_, z = T.sum_z(gas, order)
            assert all(abs(x) < 2 for x in z)
    # Every entry stays provisional: the criterion of section 8 keeps an interval
    # whose validator lies outside twice the uncertainty provisional.
    for gas in GASES:
        assert _entry(gas).status == "provisional"


def test_the_tool_prints_and_rewrites(tmp_path, monkeypatch, capsys):
    T.main([])
    assert "<!-- euv-uncertainty-liu:start -->" in capsys.readouterr().out
    page = tmp_path / "euv.md"
    page.write_text(
        (ROOT / "docs/euv.md").read_text(encoding="utf-8"), encoding="utf-8"
    )
    monkeypatch.setattr(T, "PAGES", (page,))
    T.main(["--update-docs"])
    assert page.read_text(encoding="utf-8") == (ROOT / "docs/euv.md").read_text(
        encoding="utf-8"
    )
    page.write_text("nothing", encoding="utf-8")
    with pytest.raises(ValueError, match="Expected one destination"):
        T.main(["--update-docs"])
