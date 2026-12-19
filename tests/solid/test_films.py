# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The stack optics of optmat.solid.films against independent forms (OEP 10, part B)."""

import math
from dataclasses import dataclass

import mpmath
import numpy as np
import pytest

from optmat.constants import CLASSICAL_ELECTRON_RADIUS, E_CHARGE, HBAR, N_A, C
from optmat.datasets import DATA_DIRECTORY
from optmat.exceptions import ArgumentError, DataError, ModelRangeWarning
from optmat.solid import films
from optmat.solid.films import Layer, Stack
from optmat.solid.models import registry
from optmat.solid.models.base import Model

WAVELENGTH = 1.0e-6
"""The wavelength of the constructed cases, m: only k0 d enters them."""


@dataclass(frozen=True)
class Constant(Model):
    """A medium of one complex index at every wavelength, for the analytic checks."""

    index: complex = 1.0

    def _permittivity(self, omega):
        return np.full(np.shape(omega), complex(self.index) ** 2)

    def _dpermittivity_domega(self, omega):
        return np.zeros(np.shape(omega), dtype=complex)


def constant(index, name="test/constant"):
    """Return a constant-index model (material silica: no surface layer is needed)."""
    return Constant("SiO2", name, "none", (1e-12, 1.0), "published", index=index)


def photon(energy_ev):
    """Return the vacuum wavelength of a photon energy, m."""
    return 2 * math.pi * HBAR * C / (np.asarray(energy_ev, dtype=float) * E_CHARGE)


def kappa(index, sin2):
    """Return the normal wavevector component over k0, Im >= 0 (the branch of 4.5)."""
    root = np.sqrt(np.asarray(index, dtype=complex) ** 2 - sin2)
    return np.where(root.imag < 0, -root, root)


def matrix_reference(indices, thicknesses, exit_index, theta, polarization):
    """Return r and t by the product of characteristic matrices, in double precision.

    The textbook form (cos phi and sin phi / xi), written independently of the module:
    with (U, V) at the top equal to M (U, V) at the bottom, r = (xi0 B - C)/(xi0 B + C)
    and t = 2 xi0 / (xi0 B + C), B = m11 + m12 xi_exit, C = m21 + m22 xi_exit.
    """
    k0 = 2 * math.pi / WAVELENGTH
    sin2 = math.sin(theta) ** 2
    xi0 = math.cos(theta)
    product = np.eye(2, dtype=complex)
    for index, depth in zip(indices, thicknesses, strict=True):
        normal = kappa(index, sin2)
        xi = normal / (index**2 if polarization == "p" else 1)
        phi = k0 * normal * depth
        layer = np.array(
            [
                [np.cos(phi), -1j * np.sin(phi) / xi],
                [-1j * xi * np.sin(phi), np.cos(phi)],
            ]
        )
        product = product @ layer
    if exit_index is None:
        xi_exit = xi0
    else:
        xi_exit = kappa(exit_index, sin2) / (
            exit_index**2 if polarization == "p" else 1
        )
    b = product[0, 0] + product[0, 1] * xi_exit
    c = product[1, 0] + product[1, 1] * xi_exit
    return (xi0 * b - c) / (xi0 * b + c), 2 * xi0 / (xi0 * b + c), xi_exit


def mp_reference(indices, thicknesses, exit_index, kappa0, polarization):
    """Return r, t and T at 50 digits, by matrices written with sin(phi)/phi.

    Each layer's matrix is [[cos phi, -i c k0 d S], [-i (kappa^2/c) k0 d S, cos phi]],
    S = sin(phi)/phi: even in kappa, so finite at kappa = 0 and free of the branch. The
    inputs are the double-precision numbers the module receives (kappa0 = cos theta0
    as a double), so the comparison measures the module's own rounding.
    """
    with mpmath.workdps(50):
        k0 = 2 * mpmath.pi / mpmath.mpf(WAVELENGTH)
        xi0 = mpmath.mpf(kappa0)
        sin2 = 1 - xi0**2
        m11, m12, m21, m22 = mpmath.mpf(1), mpmath.mpf(0), mpmath.mpf(0), mpmath.mpf(1)
        for index, depth in zip(indices, thicknesses, strict=True):
            n = mpmath.mpc(index)
            squared = n**2 - sin2
            c = n**2 if polarization == "p" else mpmath.mpf(1)
            kd = k0 * mpmath.mpf(depth)
            phi = kd * mpmath.sqrt(squared)
            sinc = mpmath.sin(phi) / phi if phi != 0 else mpmath.mpf(1)
            a, b = mpmath.cos(phi), -1j * c * kd * sinc
            e = -1j * squared / c * kd * sinc
            m11, m12, m21, m22 = (
                m11 * a + m12 * e,
                m11 * b + m12 * a,
                m21 * a + m22 * e,
                m21 * b + m22 * a,
            )
        if exit_index is None:
            xi_exit = xi0
        else:
            n = mpmath.mpc(exit_index)
            c = n**2 if polarization == "p" else mpmath.mpf(1)
            xi_exit = mpmath.sqrt(n**2 - sin2) / c
        b = m11 + m12 * xi_exit
        c = m21 + m22 * xi_exit
        r = (xi0 * b - c) / (xi0 * b + c)
        t = 2 * xi0 / (xi0 * b + c)
        transmittance = abs(t) ** 2 * mpmath.re(xi_exit) / xi0
        return complex(r), complex(t), float(transmittance)


def stack_of(indices, thicknesses, exit_index=None):
    """Return a stack of constant-index layers, each its own model."""
    layers = [
        Layer(constant(n, f"test/layer{i}"), d)
        for i, (n, d) in enumerate(zip(indices, thicknesses, strict=True))
    ]
    substrate = None if exit_index is None else constant(exit_index, "test/exit")
    return Stack(layers, substrate=substrate)


def critical_pair():
    """Return an angle near pi/6 and an index near 1/2 with kappa^2 = 0 in double.

    The module forms kappa^2 as (n - 1)(n + 1) + cos^2 theta0; no double angle makes
    cos^2 exactly 3/4, so the index is moved by a few units in the last place too.
    """
    for i in range(1000):
        theta = math.pi / 6 - i * np.spacing(math.pi / 6)
        squared = math.cos(theta) ** 2
        index = math.sqrt(1 - squared)
        for j in range(-20, 21):
            candidate = index + j * np.spacing(index)
            if (candidate - 1) * (candidate + 1) + squared == 0:
                return float(theta), float(candidate)
    raise AssertionError


CRITICAL_ANGLE, CRITICAL_INDEX = critical_pair()


# --------------------------------------------------------------------------------------
# Stack optics, analytic


@pytest.mark.parametrize("polarization", ["s", "p"])
@pytest.mark.parametrize("index", [1.5, 0.95 + 0.02j, 0.3 + 3.0j])
def test_one_interface_is_fresnel(polarization, index):
    theta = np.linspace(0, 1.5, 16)
    result = Stack([], substrate=constant(index)).amplitudes(
        WAVELENGTH, theta, polarization=polarization
    )
    # Snell's law and Fresnel's equations with the angle of refraction.
    cos_t = np.sqrt(1 - (np.sin(theta) / index) ** 2 + 0j)
    cos_t = np.where((index * cos_t).imag < 0, -cos_t, cos_t)
    cos_i = np.cos(theta)
    if polarization == "s":
        expected = (cos_i - index * cos_t) / (cos_i + index * cos_t)
    else:
        expected = (index * cos_i - cos_t) / (index * cos_i + cos_t)
    # Rounding: a few operations on numbers of order one.
    np.testing.assert_allclose(result.reflection, expected, rtol=1e-14, atol=1e-15)


@pytest.mark.parametrize("polarization", ["s", "p"])
def test_one_film_is_the_airy_formula(polarization):
    film, substrate, depth = 2.1 + 0.3j, 1.45 + 0.001j, 0.37e-6
    theta = np.linspace(0, 1.4, 9)
    result = stack_of([film], [depth], substrate).amplitudes(
        WAVELENGTH, theta, polarization=polarization
    )
    sin2 = np.sin(theta) ** 2
    c = (lambda n: n**2) if polarization == "p" else (lambda n: 1)
    xi0 = np.cos(theta)
    xi1 = kappa(film, sin2) / c(film)
    xi2 = kappa(substrate, sin2) / c(substrate)
    r01, r12 = (xi0 - xi1) / (xi0 + xi1), (xi1 - xi2) / (xi1 + xi2)
    t01, t12 = 2 * xi0 / (xi0 + xi1), 2 * xi1 / (xi1 + xi2)
    phase = np.exp(1j * 2 * math.pi / WAVELENGTH * kappa(film, sin2) * depth)
    denominator = 1 + r01 * r12 * phase**2
    # Rounding.
    np.testing.assert_allclose(
        result.reflection, (r01 + r12 * phase**2) / denominator, rtol=1e-13
    )
    np.testing.assert_allclose(
        result.transmission, t01 * t12 * phase / denominator, rtol=1e-13
    )


@pytest.mark.parametrize("polarization", ["s", "p"])
def test_power_is_conserved_where_every_index_is_real(polarization):
    rng = np.random.default_rng(7)
    for _ in range(200):
        m = int(rng.integers(1, 5))
        indices = rng.uniform(0.3, 3.0, m)
        depths = rng.uniform(0, 2e-6, m)
        exit_index = None if rng.integers(2) else float(rng.uniform(1.0, 3.0))
        theta = rng.uniform(0, 1.55)
        result = stack_of(indices, depths, exit_index).amplitudes(
            WAVELENGTH, theta, polarization=polarization
        )
        # Rounding (a layer beyond its critical angle carries a decaying field).
        assert result.reflectance + result.transmittance == pytest.approx(1, abs=1e-13)
        assert result.absorptance == pytest.approx(0, abs=1e-13)


@pytest.mark.parametrize("polarization", ["s", "p"])
def test_transmittance_is_reciprocal(polarization):
    indices = [1.3 + 0.2j, 0.7 + 1.1j, 2.0 + 0.01j]
    depths = [80e-9, 30e-9, 210e-9]
    theta = np.linspace(0, 1.5, 7)
    forward = stack_of(indices, depths).amplitudes(
        WAVELENGTH, theta, polarization=polarization
    )
    backward = stack_of(indices[::-1], depths[::-1]).amplitudes(
        WAVELENGTH, theta, polarization=polarization
    )
    # Rounding. The reflectances differ (the layers absorb), the transmittances not.
    np.testing.assert_allclose(
        forward.transmittance, backward.transmittance, rtol=1e-13
    )
    assert not np.allclose(forward.reflectance, backward.reflectance)


def test_a_quarter_wave_layer_matches_its_closed_form():
    substrate = 2.25
    for film in (1.5, 1.38, 2.0):
        result = stack_of([film], [WAVELENGTH / (4 * film)], substrate).amplitudes(
            WAVELENGTH
        )
        expected = ((substrate - film**2) / (substrate + film**2)) ** 2
        # Rounding.
        assert result.reflectance == pytest.approx(expected, abs=1e-15)
    # The matched layer, n = sqrt(n_s), reflects nothing.
    matched = stack_of([1.5], [WAVELENGTH / 6], substrate).amplitudes(WAVELENGTH)
    assert float(matched.reflectance) == pytest.approx(0, abs=1e-30)


def test_r_p_vanishes_at_brewster_angle_and_is_minus_r_s_at_normal_incidence():
    substrate = Stack([], substrate=constant(1.7))
    brewster = math.atan(1.7)
    p = substrate.amplitudes(WAVELENGTH, brewster, polarization="p")
    # Rounding: |r_p| is a difference of numbers of order one.
    assert abs(complex(p.reflection)) < 1e-15
    s0 = substrate.amplitudes(WAVELENGTH, polarization="s")
    p0 = substrate.amplitudes(WAVELENGTH, polarization="p")
    assert complex(p0.reflection) == pytest.approx(-complex(s0.reflection), abs=1e-16)


# --------------------------------------------------------------------------------------
# Stack optics, independent and stable


@pytest.mark.parametrize("polarization", ["s", "p"])
def test_random_absorbing_stacks_match_the_matrix_product(polarization):
    rng = np.random.default_rng(2026)
    worst = 0.0
    for _ in range(500):
        m = int(rng.integers(1, 5))
        indices = rng.uniform(0.3, 3.0, m) + 1j * rng.uniform(0, 0.5, m)
        # Thicknesses to 0.3 wavelength: the matrix product grows as e^{Im phi} per
        # layer, so its relative rounding is ~1e-16 e^{2 sum Im phi} < 1e-12 here.
        depths = rng.uniform(0, 0.3 * WAVELENGTH, m)
        exit_index = complex(rng.uniform(0.5, 3.0), rng.uniform(0, 1.0))
        theta = math.radians(rng.uniform(0, 89))
        result = stack_of(indices, depths, exit_index).amplitudes(
            WAVELENGTH, theta, polarization=polarization
        )
        r, t, _ = matrix_reference(indices, depths, exit_index, theta, polarization)
        worst = max(
            worst,
            abs(complex(result.reflection) - r),
            abs(complex(result.transmission) - t) / abs(t),
        )
    # Rounding of both forms (above).
    assert worst < 1e-11


def test_a_layer_beyond_the_overflow_of_the_matrix_product_is_finite():
    index, depth = 1 + 1j, 2e-4
    k0 = 2 * math.pi / WAVELENGTH
    normal = kappa(index, 0)
    assert k0 * depth * normal.imag > 700
    with np.errstate(over="ignore", invalid="ignore"):
        r_matrix, _, _ = matrix_reference([index], [depth], None, 0.0, "s")
    assert not np.isfinite(r_matrix)
    result = stack_of([index], [depth]).amplitudes(WAVELENGTH)
    r01 = (1 - index) / (1 + index)
    t01, t10 = 2 / (1 + index), 2 * index / (1 + index)
    # Rounding: the back face is e^{-2514} away, so the film is one interface.
    assert complex(result.reflection) == pytest.approx(r01, rel=1e-15, abs=0.0)
    expected_ln = 2 * math.log(abs(t01 * t10)) - 2 * k0 * depth * normal.imag
    assert float(result.ln_transmittance) == pytest.approx(
        expected_ln, rel=1e-14, abs=0.0
    )
    assert float(result.transmittance) == 0


# --------------------------------------------------------------------------------------
# A layer's critical angle


@pytest.mark.parametrize(
    ("polarization", "printed"), [("s", 0.6836963), ("p", 0.9718977)]
)
def test_a_transparent_film_at_its_critical_angle(polarization, printed):
    theta, index = CRITICAL_ANGLE, CRITICAL_INDEX
    depth = WAVELENGTH / 4
    film = stack_of([index], [depth])
    result = film.amplitudes(WAVELENGTH, theta, polarization=polarization)
    c = index**2 if polarization == "p" else 1.0
    xi0 = math.cos(theta)
    expected = 1 / (1 + (2 * math.pi / WAVELENGTH * depth * xi0 * c / 2) ** 2)
    # Rounding; the OEP prints seven decimals.
    assert float(result.transmittance) == pytest.approx(expected, rel=1e-15, abs=0.0)
    assert round(float(result.transmittance), 7) == printed
    assert float(result.reflectance + result.transmittance) == pytest.approx(
        1, abs=1e-15
    )
    # Inside a stack, between layers of vacuum of zero and of finite thickness.
    other = stack_of([1.0, index, 1.0], [0.0, depth, 0.3e-6]).amplitudes(
        WAVELENGTH, theta, polarization=polarization
    )
    assert float(other.transmittance) == pytest.approx(expected, rel=1e-15, abs=0.0)
    # The sensitivities are finite there.
    for component in result.sensitivities.inputs.values():
        assert np.isfinite(component.ln_transmittance)


@pytest.mark.parametrize("polarization", ["s", "p"])
@pytest.mark.parametrize("shift", [1e-6, -1e-6, 1e-10, -1e-10, 1e-14, -1e-14])
def test_a_film_near_its_critical_angle_matches_fifty_digits(polarization, shift):
    theta = math.asin(math.sqrt(0.25 + shift))
    depth = WAVELENGTH / 4
    result = stack_of([0.5], [depth]).amplitudes(
        WAVELENGTH, theta, polarization=polarization
    )
    r, t, transmittance = mp_reference(
        [0.5], [depth], None, math.cos(theta), polarization
    )
    # Rounding of a computation on numbers of order one, entire in kappa^2.
    assert complex(result.reflection) == pytest.approx(r, abs=2e-15)
    assert complex(result.transmission) == pytest.approx(t, abs=2e-15)
    assert float(result.transmittance) == pytest.approx(transmittance, abs=2e-15)


@pytest.mark.parametrize("polarization", ["s", "p"])
def test_a_critical_layer_inside_five_absorbing_layers_matches_fifty_digits(
    polarization,
):
    theta = CRITICAL_ANGLE
    indices = [1.2 + 0.1j, 0.9 + 0.05j, 1.5 + 0.2j, CRITICAL_INDEX, 0.8 + 0.3j]
    indices.append(1.1 + 0.02j)
    depths = [0.11e-6, 0.23e-6, 0.07e-6, 0.25e-6, 0.13e-6, 0.31e-6]
    exit_index = 1.4 + 0.01j
    stack = stack_of(indices, depths, exit_index)
    result = stack.amplitudes(WAVELENGTH, theta, polarization=polarization)
    r, t, transmittance = mp_reference(
        indices, depths, exit_index, math.cos(theta), polarization
    )
    # Rounding, as above.
    assert complex(result.reflection) == pytest.approx(r, abs=1e-14)
    assert complex(result.transmission) == pytest.approx(t, rel=1e-13, abs=0.0)
    assert float(result.transmittance) == pytest.approx(
        transmittance, rel=1e-13, abs=0.0
    )


# --------------------------------------------------------------------------------------
# The thin-absorber limit


@pytest.mark.parametrize("polarization", ["s", "p"])
@pytest.mark.parametrize("degrees", [0.0, 60.0])
def test_the_thin_absorber_limit(polarization, degrees):
    theta = math.radians(degrees)
    cos = math.cos(theta)
    k0 = 2 * math.pi / WAVELENGTH
    # Not a whole number of wavelengths, where the interfaces' terms cancel.
    depth = 3.3e-6
    errors = []
    for scale in (1e-3, 1e-4):
        epsilon = scale * (-1 + 0.3j)
        result = stack_of([1 + epsilon], [depth]).amplitudes(
            WAVELENGTH, theta, polarization=polarization
        )
        law = -2 * k0 * epsilon.imag * depth / cos
        phase = k0 * epsilon.real * depth / cos
        ln_error = abs(float(result.ln_transmittance) - law)
        phase_error = abs(float(np.angle(result.relative_transmission)) - phase)
        # Second order in (n - 1)/cos^2: the propagation term k0 d |eps|^2 / (2 cos^3)
        # and the interfaces' |r|^2 ~ (|eps| / 2 cos^2)^2, with a factor 2 of margin.
        bound = 2 * (
            k0 * depth * abs(epsilon) ** 2 / (2 * cos**3) + (abs(epsilon) / cos**2) ** 2
        )
        assert ln_error < bound
        assert phase_error < bound
        errors.append(max(ln_error, phase_error))
    # And the error is second order: a tenth of (n - 1) leaves a hundredth (to 20 %).
    assert errors[1] / errors[0] == pytest.approx(0.01, rel=0.2, abs=0.0)


# --------------------------------------------------------------------------------------
# Sensitivities


def _foil(oxide, metal, d_oxide, d_metal, substrate=None):
    """Return an oxide/metal/oxide stack of constant models (the oxide one input)."""
    oxide_model = constant(oxide, "test/oxide")
    layers = [
        Layer(oxide_model, d_oxide[0]),
        Layer(constant(metal, "test/metal"), d_metal),
        Layer(oxide_model, d_oxide[1]),
    ]
    exit_model = None if substrate is None else constant(substrate, "test/substrate")
    return Stack(layers, substrate=exit_model)


@pytest.mark.parametrize("polarization", ["s", "p"])
@pytest.mark.parametrize("substrate", [None, 1.3 + 0.4j])
def test_sensitivities_match_finite_differences(polarization, substrate):
    oxide, metal = 1.6 + 0.3j, 0.4 + 2.5j
    d_oxide, d_metal = (12e-9, 30e-9), 90e-9
    theta = 0.7
    base = _foil(oxide, metal, d_oxide, d_metal, substrate)
    result = base.amplitudes(WAVELENGTH, theta, polarization=polarization)
    names = set(result.sensitivities.inputs)
    expected_names = {
        "thickness/0",
        "thickness/1",
        "thickness/2",
        "n/test/oxide",
        "k/test/oxide",
        "n/test/metal",
        "k/test/metal",
    }
    if substrate is not None:
        expected_names |= {"n/test/substrate", "k/test/substrate"}
    assert names == expected_names

    def perturbed(name, step):
        o, mt, s = oxide, metal, substrate
        do, dm = list(d_oxide), d_metal
        part, _, what = name.partition("/")
        delta = step if part != "k" else 1j * step
        if part == "thickness":
            i = int(what)
            if i == 1:
                dm += step
            else:
                do[i // 2] += step
        elif what == "test/oxide":
            o += delta
        elif what == "test/metal":
            mt += delta
        else:
            s += delta
        return _foil(o, mt, do, dm, s).amplitudes(
            WAVELENGTH, theta, polarization=polarization
        )

    for name, component in result.sensitivities.inputs.items():
        step = 1e-12 if name.startswith("thickness") else 1e-6
        up, down = perturbed(name, step), perturbed(name, -step)
        d_ln = (up.ln_transmittance - down.ln_transmittance) / (2 * step)
        d_r = (up.reflectance - down.reflectance) / (2 * step)
        d_phase = np.angle(up.relative_transmission / down.relative_transmission) / (
            2 * step
        )
        # Central differences: truncation ~ step^2 f''' and rounding ~ 1e-16 / step,
        # both below 1e-8 of the scale of each derivative here.
        scale = {"thickness": 1e8}.get(name.partition("/")[0], 10.0)
        assert float(component.ln_transmittance) == pytest.approx(
            float(d_ln), abs=1e-7 * scale
        ), name
        assert float(component.reflectance) == pytest.approx(
            float(d_r), abs=1e-7 * scale
        ), name
        assert float(component.phase) == pytest.approx(
            float(d_phase), abs=1e-7 * scale
        ), name


def test_sensitivities_at_a_critical_layer_match_finite_differences():
    theta, index = CRITICAL_ANGLE, CRITICAL_INDEX
    result = stack_of([index], [WAVELENGTH / 4]).amplitudes(WAVELENGTH, theta)
    step = 1e-7
    for part, delta in (("n", step), ("k", 1j * step)):
        up = stack_of([index + delta], [WAVELENGTH / 4]).amplitudes(WAVELENGTH, theta)
        down = stack_of([index - delta], [WAVELENGTH / 4]).amplitudes(WAVELENGTH, theta)
        numeric = (up.ln_transmittance - down.ln_transmittance) / (2 * step)
        # Central difference across kappa = 0, entire in kappa^2: as above.
        analytic = result.sensitivities.inputs[f"{part}/test/layer0"].ln_transmittance
        assert float(analytic) == pytest.approx(float(numeric), abs=1e-7)


# --------------------------------------------------------------------------------------
# The uncertainty of a film (Q6)


def test_the_combined_uncertainty_needs_every_input():
    gold = Stack([Layer("Au", 30e-9, thickness_uncertainty=1e-9)])
    result = gold.amplitudes(photon(30.0))
    unc = result.uncertainty
    assert unc.unquantified == ()
    squares = sum(c.ln_transmittance**2 for c in unc.components.values())
    # Rounding.
    assert float(unc.ln_transmittance) == pytest.approx(
        math.sqrt(float(squares)), rel=1e-14, abs=0.0
    )
    assert np.isfinite(unc.reflectance)
    assert np.isfinite(unc.phase)
    assert set(unc.components) == {"thickness/0", "n/table/Au", "k/table/Au"}

    oxide = Layer("table/Al2O3_amorphous", 5e-9, thickness_uncertainty=1e-9)
    foil = Stack([oxide, Layer("Al", 200e-9), oxide]).amplitudes(photon(20.0))
    assert math.isnan(foil.uncertainty.ln_transmittance)
    assert foil.uncertainty.unquantified == (
        "thickness/1",
        "n/table/Al2O3_amorphous",
        "k/table/Al2O3_amorphous",
    )
    assert np.isfinite(foil.uncertainty.components["n/table/Al"].ln_transmittance)
    assert math.isnan(foil.uncertainty.components["thickness/1"].ln_transmittance)


def test_an_input_that_does_not_matter_contributes_nothing():
    # A stated oxide of zero thickness: its index has no first-order effect, so its
    # missing uncertainty leaves the combined value finite, though it is listed.
    oxide = Layer("table/Al2O3_amorphous", 0.0, thickness_uncertainty=3e-9)
    metal = Layer("Al", 200e-9, thickness_uncertainty=5e-9)
    result = Stack([oxide, metal, oxide]).amplitudes(photon(20.0))
    unc = result.uncertainty
    assert unc.components["n/table/Al2O3_amorphous"].ln_transmittance == 0
    assert "n/table/Al2O3_amorphous" in unc.unquantified
    assert np.isfinite(unc.ln_transmittance)


def _aluminium_foil_changes(energy, u):
    """Return the linear and the direct changes of ln T of the foil of section 2.

    A 200 nm aluminium foil with 5 nm of oxide on each face, rebuilt from constant
    models (the indices of table/Al and table/Al2O3_amorphous at the energy) so that
    each input can be moved to the ends of its range.

    Returns
    -------
    dict
        By input: (linear, odd part, even part) of the change over +- u.
    """
    wavelength = float(photon(energy))
    aluminium = complex(registry.model("table/Al").refractive_index(wavelength))
    alumina = complex(
        registry.model("table/Al2O3_amorphous").refractive_index(wavelength)
    )

    def ln_t(d_oxide=5e-9, d_metal=200e-9, metal=aluminium):
        oxide_model = constant(alumina, "test/oxide")
        stack = Stack(
            [
                Layer(oxide_model, d_oxide),
                Layer(constant(metal, "test/metal"), d_metal),
                Layer(oxide_model, d_oxide),
            ]
        )
        return stack.amplitudes(wavelength)

    centre = ln_t()
    sens = centre.sensitivities.inputs
    moves = {
        "oxide": lambda h: ln_t(d_oxide=5e-9 + h),
        "metal": lambda h: ln_t(d_metal=200e-9 + h),
        "n": lambda h: ln_t(metal=aluminium + h),
        "k": lambda h: ln_t(metal=aluminium + 1j * h),
    }
    slopes = {
        # One oxide thickness moves both faces: its two sensitivities add.
        "oxide": sens["thickness/0"].ln_transmittance
        + sens["thickness/2"].ln_transmittance,
        "metal": sens["thickness/1"].ln_transmittance,
        "n": sens["n/test/metal"].ln_transmittance,
        "k": sens["k/test/metal"].ln_transmittance,
    }
    out = {}
    for name, move in moves.items():
        up = float(move(u[name]).ln_transmittance - centre.ln_transmittance)
        down = float(move(-u[name]).ln_transmittance - centre.ln_transmittance)
        out[name] = (float(slopes[name]) * u[name], (up - down) / 2, (up + down) / 2)
    return out


@pytest.mark.parametrize("energy", [16.0, 20.0, 30.0, 50.0])
def test_linear_uncertainty_against_the_ends_of_each_range(energy):
    # The inputs: Harth et al.'s 5 +- 3 nm oxide, a metal thickness of 200 +- 5 nm and
    # the aluminium table's spread at the energy.
    spread = films.index_uncertainty(registry.model("table/Al"), photon(energy))
    u = {"oxide": 3e-9, "metal": 5e-9, "n": float(spread.n), "k": float(spread.k)}
    changes = _aluminium_foil_changes(energy, u)
    for name in ("oxide", "n", "k"):
        linear, odd, _ = changes[name]
        # The first-order part of the direct change against the linear term: measured
        # within 5.3 % (the oxide at 50 eV) and 0.7 % for the index (TC-1119); 8 %
        # here, with 1e-4 absolute where both are tiny.
        assert odd == pytest.approx(linear, rel=0.08, abs=1e-4), name
    # The metal's thickness is not in the linear regime over +- 5 nm: ln T oscillates
    # with it at the period lambda / 2n of the fringes (13 to 90 nm here). Over
    # +- 0.5 nm the linear term holds (second order in the step).
    small = _aluminium_foil_changes(energy, u | {"metal": 0.5e-9})["metal"]
    assert small[1] == pytest.approx(small[0], rel=0.05, abs=0.0)


def test_linear_uncertainty_misjudges_a_thickness_a_fringe_wide():
    # Reported (TC-1119): at 50 eV, +- 5 nm of aluminium is 0.4 of a fringe, and the
    # linear term is about twice the direct change.
    spread = films.index_uncertainty(registry.model("table/Al"), photon(50.0))
    u = {"oxide": 3e-9, "metal": 5e-9, "n": float(spread.n), "k": float(spread.k)}
    linear, odd, _ = _aluminium_foil_changes(50.0, u)["metal"]
    assert abs(linear / odd) > 1.5


# --------------------------------------------------------------------------------------
# Grazing incidence and the motivating number


def test_grazing_and_normal_angles_agree():
    gold = Stack([], substrate="Au")
    grazing = gold.amplitudes(4e-9, grazing_angle=0.3, warn=False)
    normal = gold.amplitudes(4e-9, math.pi / 2 - 0.3, warn=False)
    # Rounding: the two routes form cos theta0 differently.
    assert float(grazing.reflectance) == pytest.approx(
        float(normal.reflectance), rel=1e-12, abs=0.0
    )
    # At grazing incidence a mirror reflects almost everything.
    tiny = gold.unpolarized(4e-9, grazing_angle=1e-6, warn=False)
    assert float(tiny.reflectance) > 0.999


def _small_angle(delta, beta, theta):
    """Return Henke et al.'s unpolarised mirror reflectance, Eqs. (54)-(57) (p. 193).

    The small-angle form of the reflectance of a smooth semi-infinite mirror of index
    1 - delta + i beta at the grazing angle theta (as transcribed in
    test_henke_mirrors.py).
    """
    sine = np.sin(theta)
    a = sine**2 - 2 * delta
    rho2 = 0.5 * (a + np.sqrt(a**2 + 4 * beta**2))
    rho = np.sqrt(rho2)
    sigma = (rho2 * (sine - rho) ** 2 + beta**2) / (rho2 * (sine + rho) ** 2 + beta**2)
    cc = np.cos(theta) / np.tan(theta)
    ratio = (rho2 * (rho - cc) ** 2 + beta**2) / (rho2 * (rho + cc) ** 2 + beta**2)
    return sigma * (1 + ratio) / 2


def _alumina_from_factors(energy):
    """Return the index of Al2O3 from the held Al and O files at 3.96 g/cm^3.

    The density Henke et al. print for their Al2O3 mirror (Table III, p. 309); the
    atomic weights of their Table I. f1 is interpolated linearly, f2 log-log.
    """

    def factors(element):
        table = np.loadtxt(
            DATA_DIRECTORY / "external" / "henke" / f"{element}.nff", skiprows=1
        )
        given = table[:, 1] > -9000
        f1 = np.interp(energy, table[given, 0], table[given, 1])
        f2 = np.exp(np.interp(np.log(energy), np.log(table[:, 0]), np.log(table[:, 2])))
        return f1, f2

    formula_units = 3.96e6 / (2 * 26.982 + 3 * 15.999) * N_A
    wavelength = photon(energy)
    scale = CLASSICAL_ELECTRON_RADIUS * wavelength**2 * formula_units / (2 * math.pi)
    (al1, al2), (o1, o2) = factors("al"), factors("o")
    return 1 - scale * (2 * al1 + 3 * o1) + 1j * scale * (2 * al2 + 3 * o2)


def test_the_exact_mirror_against_the_small_angle_equations():
    model = registry.model("table/Al2O3_amorphous")
    mirror = Stack([], substrate=model)
    angles = np.array([5, 10, 15, 20, 30, 50, 80, 125, 200, 400]) * 1e-3
    for low, high, bound in ((72.0, 183.0, 0.05), (1500.0, 1600.0, 1e-3)):
        energy = np.geomspace(low, high, 40)[:, None]
        index = np.asarray(model.refractive_index(photon(energy)), dtype=complex)
        exact = mirror.unpolarized(photon(energy), grazing_angle=angles, warn=False)
        small = _small_angle(1 - np.real(index), np.imag(index), angles)
        difference = np.abs(small / exact.reflectance - 1)
        # The difference of the two forms, measured (TC-1119): with the DESY table's
        # delta and beta, 4.3 % at 400 mrad and 72 eV (the OEP's 2 % is reproduced,
        # as 2.4 %, with the scattering-factor index below) and 3e-5 above 1.5 keV.
        assert difference.max() < bound
        # At 5 mrad the forms agree to 0.04 % everywhere.
        assert difference[:, 0].max() < 1e-3
    energy = np.geomspace(72.0, 183.0, 40)
    index = _alumina_from_factors(energy)
    # The exact form for a bare surface: Fresnel's equations, sin^2 theta0 = cos^2.
    theta = 0.4
    q0, cos2 = math.sin(theta), math.cos(theta) ** 2
    normal = kappa(index, cos2)
    r_s = (q0 - normal) / (q0 + normal)
    r_p = (index**2 * q0 - normal) / (index**2 * q0 + normal)
    fresnel = (np.abs(r_s) ** 2 + np.abs(r_p) ** 2) / 2
    difference = np.abs(_small_angle(1 - index.real, index.imag, theta) / fresnel - 1)
    # Measured 2.4 % at 72 eV.
    assert 0.02 < difference.max() < 0.03


def test_the_alumina_table_against_aluminium_and_oxygen_factors():
    # A consistency check, reported (TC-1117): the DESY table against the held Al and O
    # files at Henke et al.'s 3.96 g/cm^3, between the Al L and O K edges. The table
    # prints n to three decimals, so 1 - n (0.002 to 0.03 here) is resolved to 0.001.
    energy = np.geomspace(100.0, 500.0, 60)
    alumina = registry.model("table/Al2O3_amorphous")
    table = np.asarray(alumina.refractive_index(photon(energy)), dtype=complex)
    factors = _alumina_from_factors(energy)
    delta = (1 - np.real(table)) / (1 - np.real(factors))
    k = np.imag(table) / np.imag(factors)
    # Measured: delta 0.71 to 1.18 (median 0.83), k 0.63 to 1.10 (median 0.83).
    assert delta.min() > 0.65 and delta.max() < 1.25
    assert k.min() > 0.6 and k.max() < 1.15
    assert np.median(delta) == pytest.approx(0.83, abs=0.02)
    assert np.median(k) == pytest.approx(0.83, abs=0.02)


def test_a_table_may_declare_its_own_status():
    alumina = registry.model("table/Al2O3_amorphous")
    assert alumina.status == "untested"
    assert "TC-1117" in alumina.status_reason
    assert registry.model("table/Al").status == "validated"


def test_the_foil_of_section_2():
    # A free-standing 200 nm aluminium foil (no oxide, stated as zero) from table/Al:
    # the exponential law over the stack's transmittance, printed as 1.6, 1.09 and 1.01
    # at 16, 20 and 30 eV.
    energies = np.array([16.0, 20.0, 30.0])
    wavelength = photon(energies)
    none = Layer("table/Al2O3_amorphous", 0.0)
    foil = Stack([none, Layer("Al", 200e-9), none])
    stack = foil.amplitudes(wavelength).transmittance
    k = np.imag(registry.model("table/Al").refractive_index(wavelength))
    law = np.exp(-4 * math.pi * k * 200e-9 / wavelength)
    ratio = law / stack
    assert [round(float(ratio[0]), 1), *np.round(ratio[1:], 2)] == [1.6, 1.09, 1.01]


# --------------------------------------------------------------------------------------
# The API: layers, stacks, the oxide and the film data


def test_aluminium_needs_its_oxide_stated():
    with pytest.raises(ArgumentError, match="no default"):
        Stack([Layer("Al", 200e-9)])
    oxide = Layer("table/Al2O3_amorphous", 4e-9)
    with pytest.raises(ArgumentError, match="no default"):
        Stack([oxide, Layer("Al", 200e-9)])
    with pytest.raises(ArgumentError, match="no default"):
        Stack([], substrate="Al")
    # On a substrate, only the face towards the vacuum is exposed.
    Stack([oxide, Layer("Al", 100e-9)], substrate="SiO2")
    Stack([oxide, Layer("Al", 100e-9), oxide])
    assert Stack([], substrate=None).amplitudes(WAVELENGTH).transmittance == 1


def test_layers_and_stacks_refuse_what_they_cannot_represent():
    with pytest.raises(ArgumentError, match="anisotropic"):
        Layer("Al2O3", 1e-9)
    with pytest.raises(ArgumentError, match="not two models"):
        Layer("table/Al", 1e-9, model="table/Al")
    with pytest.raises(ArgumentError, match="not of"):
        Layer("Au", 1e-9, model="table/Al")
    axis = next(
        registry.model(n) for n in registry.models("Al2O3") if registry.model(n).axis
    )
    with pytest.raises(ArgumentError, match="one axis"):
        Layer(axis, 1e-9)
    for bad in (-1e-9, math.nan, math.inf):
        with pytest.raises(ArgumentError, match="finite"):
            Layer("Au", bad)
    with pytest.raises(ArgumentError, match="finite"):
        Layer("Au", 1e-9, thickness_uncertainty=-1.0)
    gold = Stack([Layer("Au", 1e-9, model=registry.model("table/Au"))])
    with pytest.raises(ArgumentError, match="'s' or 'p'"):
        gold.amplitudes(4e-9, polarization="x")
    with pytest.raises(ArgumentError, match="not both"):
        gold.amplitudes(4e-9, 0.1, grazing_angle=0.1)
    with pytest.raises(ArgumentError, match="grazing angle"):
        gold.amplitudes(4e-9, grazing_angle=0.0)
    with pytest.raises(ArgumentError, match="angle of incidence"):
        gold.amplitudes(4e-9, math.pi / 2)


def test_a_layer_and_a_stack_describe_themselves():
    layer = Layer("Au", 20e-9)
    assert layer.label == "table/Au 20 nm"
    assert layer.material == "Au"
    stack = Stack([layer], substrate="SiO2")
    assert stack.exit_model is not None
    assert stack.identity.name == f"stack[table/Au 20 nm, on {stack.exit_model.name}]"
    assert stack.identity.kind == "film_stack"
    assert Stack([layer]).identity.name == "stack[table/Au 20 nm, free-standing]"
    # The digest follows every input, uncertainty included.
    other = Stack([Layer("Au", 20e-9, thickness_uncertainty=1e-9)], substrate="SiO2")
    assert other.identity.digest != stack.identity.digest
    assert (
        Stack([Layer("Au", 20e-9)], substrate="SiO2").identity.digest
        == stack.identity.digest
    )


def test_two_models_with_one_name_are_two_inputs():
    a, b = constant(1.5), constant(1.6)
    result = Stack([Layer(a, 1e-7), Layer(b, 1e-7)]).amplitudes(WAVELENGTH)
    names = [n for n in result.sensitivities.inputs if n.startswith("n/")]
    assert len(names) == 2
    assert all("@" in n for n in names)


def test_outside_its_range_a_layer_warns_and_says_where():
    gold = Stack([Layer("Au", 20e-9)])
    with pytest.warns(ModelRangeWarning, match="table/Au"):
        result = gold.amplitudes([4e-9, 1.0])
    assert result.outside[0].tolist() == [False, True]
    quiet = gold.amplitudes([4e-9, 1.0], warn=False)
    assert quiet.outside[0].tolist() == [False, True]


def test_unpolarized_is_the_mean_of_s_and_p():
    stack = Stack([Layer("Au", 20e-9)], substrate="SiO2")
    wavelength = photon([30.0, 60.0])
    s = stack.amplitudes(wavelength, 0.5, polarization="s", warn=False)
    p = stack.amplitudes(wavelength, 0.5, polarization="p", warn=False)
    mean = stack.unpolarized(wavelength, 0.5, warn=False)
    np.testing.assert_array_equal(mean.reflectance, (s.reflectance + p.reflectance) / 2)
    np.testing.assert_array_equal(
        mean.transmittance, (s.transmittance + p.transmittance) / 2
    )
    np.testing.assert_array_equal(mean.absorptance, (s.absorptance + p.absorptance) / 2)


def test_the_oxide_helpers_convert_a_nominal_thickness():
    after = films.metal_after_oxidation(
        200e-9, [5e-9, 5e-9], oxide_density=2.0e28, metal_density=6.0e28
    )
    assert after == pytest.approx(200e-9 - 10e-9 * 2 * 2.0 / 6.0, rel=1e-15, abs=0.0)
    assert films.metal_before_oxidation(
        after, [5e-9, 5e-9], oxide_density=2.0e28, metal_density=6.0e28
    ) == pytest.approx(200e-9, rel=1e-15, abs=0.0)
    with pytest.raises(ArgumentError, match="no curated surface layer"):
        films.metal_after_oxidation(
            1e-7, [1e-9], material="Au", oxide_density=2.0e28, metal_density=6.0e28
        )
    with pytest.raises(ArgumentError, match="finite and >= 0"):
        films.metal_after_oxidation(
            1e-7, [-1e-9], oxide_density=2.0e28, metal_density=6.0e28
        )
    with pytest.raises(ArgumentError, match="finite and >= 0"):
        films.metal_after_oxidation(1e-7, [1e-9], oxide_density=1e28, metal_density=0.0)
    with pytest.raises(ArgumentError, match="more than the metal"):
        films.metal_after_oxidation(
            1e-9, [5e-9], oxide_density=2.0e28, metal_density=6.0e28
        )
    with pytest.raises(ArgumentError, match="more than the metal"):
        films.metal_after_oxidation(
            math.inf, [5e-9], oxide_density=2.0e28, metal_density=6.0e28
        )
    with pytest.raises(ArgumentError, match="metal's thickness"):
        films.metal_before_oxidation(
            -1.0, [5e-9], oxide_density=2.0e28, metal_density=6.0e28
        )


def test_the_surface_layer_of_aluminium_is_documented():
    surface = films.surface_layer("Al")
    assert surface is not None
    assert surface.model == "table/Al2O3_amorphous"
    assert surface.metal_atoms_per_formula == 2
    assert any("2.0-8.0 nm" in r for r in surface.reported)
    assert films.surface_layer("Au") is None


def test_the_kinds_of_index_uncertainty():
    gold = registry.model("table/Au")
    u = films.index_uncertainty(gold, photon([30.0, 60.0, 1.0]))
    assert u.kind.tolist() == ["stated", "spread", "none"]
    assert np.all(np.isfinite(u.n[:2])) and math.isnan(u.n[2])
    # Werner et al.'s 'better than 10 %' bound on epsilon, uniform: about 3 % in n.
    n = complex(gold.refractive_index(photon(30.0)))
    assert 0.01 < float(u.n[0]) / n.real < 0.05
    assert (
        films.index_uncertainty(registry.model("table/Al"), photon(20.0)).kind
        == "spread"
    )
    assert (
        films.index_uncertainty(
            registry.model("table/Al2O3_amorphous"), photon(20.0)
        ).kind
        == "none"
    )
    assert films.index_uncertainty(constant(1.5), WAVELENGTH).kind == "none"


def test_every_film_data_entry_resolves():
    surfaces, entries = films._film_data()
    for surface in surfaces.values():
        assert registry.model(surface.model).material == surface.layer_material
    for entry in entries:
        model = registry.model(entry.model)
        for pair in entry.datasets:
            for key in pair:
                assert films._dataset(key).material == model.material
        low, high = entry.range_nm
        u = films.index_uncertainty(model, np.geomspace(low, high, 7) * 1e-9)
        if entry.kind == "none":
            assert np.all(u.kind == "none")
        else:
            # Every interval yields its kind somewhere inside it.
            assert np.any(u.kind == entry.kind), entry


def test_a_malformed_film_data_entry_is_refused():
    good = {"model": "table/Au", "range_nm": [1.0, 2.0], "kind": "none", "reason": "r"}
    assert films._parse_uncertainty(good).kind == "none"
    for change in (
        {"kind": "guess"},
        {"range_nm": [2.0, 1.0]},
        {"kind": "stated"},
        {"kind": "spread"},
        {"kind": "stated", "datasets": [["a/b", "a/c"], ["a/d", "a/e"]]},
    ):
        with pytest.raises(DataError):
            films._parse_uncertainty(good | change)
    with pytest.raises(DataError, match="no dataset"):
        films._dataset("nobody_2000/nothing")


def test_a_spread_or_a_stated_kind_that_no_source_reaches_is_none(monkeypatch):
    surfaces, _ = films._film_data()
    entries = (
        films._parse_uncertainty(
            {
                "model": "table/Au",
                "range_nm": [1e6, 1e7],
                "kind": "spread",
                "datasets": [["hagemann_1974/n_Au", "hagemann_1974/k_Au"]],
                "reason": "r",
            }
        ),
        films._parse_uncertainty(
            {
                "model": "table/Au",
                "range_nm": [1e7, 1e8],
                "kind": "stated",
                "datasets": [
                    ["werner_2009/eps1_reels_Au", "werner_2009/eps2_reels_Au"]
                ],
                "reason": "r",
            }
        ),
    )
    monkeypatch.setattr(films, "_film_data", lambda: (surfaces, entries))
    u = films.index_uncertainty(registry.model("table/Au"), [2e-3, 2e-2])
    assert u.kind.tolist() == ["none", "none"]
    assert np.all(np.isnan(u.n))


def test_a_stated_uncertainty_of_n_and_k_is_used_as_it_is(monkeypatch):
    # No curated metal states the uncertainty of n and k; Frey et al.'s silicon index
    # (stated) stands in for both parts, to check the branch.
    surfaces, _ = films._film_data()
    key = "frey_2006/n_Si_295K"
    dataset = films._dataset(key)
    entry = films._parse_uncertainty(
        {
            "model": "fit/Si",
            "range_nm": [1e-3, 1e9],
            "kind": "stated",
            "datasets": [[key, key]],
            "reason": "r",
        }
    )
    monkeypatch.setattr(films, "_film_data", lambda: (surfaces, (entry,)))
    order = np.argsort(dataset.vacuum_wavelength())
    knots = dataset.vacuum_wavelength()[order]
    wavelength = np.sqrt(knots[1:4] * knots[2:5])
    u = films.index_uncertainty(registry.model("fit/Si"), wavelength)
    expected = np.interp(
        np.log(wavelength), np.log(knots), dataset.standard_uncertainty()[order]
    )
    # Rounding.
    np.testing.assert_allclose(u.n, expected, rtol=1e-12)
    np.testing.assert_allclose(u.k, expected, rtol=1e-12)
    assert np.all(u.kind == "stated")
