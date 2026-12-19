# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The hydrogen atom against independent quadratures (OEP 12, V2 and V13).

The radial dipoles are integrated here against Coulomb functions (mpmath's
``coulombf``), and the amplitude on the axis is integrated in three dimensions against
the closed-form Coulomb scattering state, which knows nothing of partial waves:

    psi(+)_k(r) = (2 pi)^(-3/2) exp(pi nu/2) Gamma(1 - i nu) exp(i k.r)
                  1F1(i nu; 1; i(kr - k.r)),    nu = Z/k,

normalised to delta^3(k - k'), the outgoing wave of an attractive charge Z; and
psi(-)_k = [psi(+)_{-k}]^*. Agreement of the module's assembly (section 4.2 of OEP 12)
with these integrals tests the normalisation, the signs, the Coulomb phases and, for
the 2p_0 orbital, the relative sign and phase of the s and d waves and the factor 2.
These tests are slow (mpmath at every node) and so live apart from the others.
"""

import math

import mpmath as mp
import numpy as np
import pytest

from optmat.constants import AU_ANGULAR_FREQUENCY
from optmat.gas import photorecombination as pr

# Double precision is enough at the nodes: every comparison below is to 1e-6 or
# looser than the 1e-12 that 15 digits carry.
mp.mp.dps = 15

_ALPHA = pr.ALPHA


def _p1s(r: np.ndarray, z: int) -> np.ndarray:
    """Hydrogen-like 1s radial function P(r) = 2 Z^(3/2) r exp(-Zr): C1, positive."""
    return 2 * z**1.5 * r * np.exp(-z * r)


def _p2p(r: np.ndarray) -> np.ndarray:
    """Hydrogen 2p radial function r^2 exp(-r/2) / (2 sqrt 6): C1, positive."""
    return r**2 * np.exp(-r / 2) / (2 * math.sqrt(6))


def _legendre(n: int, low: float, high: float) -> tuple[np.ndarray, np.ndarray]:
    """Gauss-Legendre nodes and weights on [low, high]."""
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) * (high - low) / 2 + low, w * (high - low) / 2


def _continuum(wave: int, z: int, k: float, r: np.ndarray) -> np.ndarray:
    """The energy-normalised Coulomb function sqrt(2/(pi k)) F_l(-Z/k, kr) of C2."""
    values = [float(mp.coulombf(wave, -z / k, k * x)) for x in r]
    return math.sqrt(2 / (math.pi * k)) * np.array(values)


def _radial(bound: np.ndarray, r: np.ndarray, w: np.ndarray, wave, z, k) -> float:
    """The radial dipole of C5 by quadrature."""
    return float(np.sum(w * bound * r * _continuum(wave, z, k, r)))


def _coulomb_phase(wave: int, z: int, k: float) -> float:
    """sigma_l = arg Gamma(l + 1 - iZ/k), from mpmath's log-gamma."""
    return float(mp.im(mp.loggamma(wave + 1 - 1j * z / k)))


# -- V2, the closed form of section 4.8 against quadrature -------------------------


@pytest.mark.parametrize(
    ("charge", "energy"),
    [(1, 1e-4), (1, 0.05), (1, 0.5), (1, 5.0), (2, 0.02), (2, 2.0)],
)
def test_the_closed_form_radial_dipole_is_the_coulomb_quadrature(charge, energy):
    # The table's R_1 comes from the printed closed form of sigma (section 4.8); here
    # it is integrated against the Coulomb function. 400 Gauss-Legendre nodes on
    # [0, 60/Z] converge the integral of exp(-Zr) times a function oscillating at
    # k <= 3.2 to near rounding (exp(-60) is far below it); 1e-10 leaves room for the
    # 15-digit Coulomb functions.
    table = pr.hydrogenic(charge)
    k = math.sqrt(2 * energy)
    r, w = _legendre(400, 0.0, 60.0 / charge)
    expected = _radial(_p1s(r, charge), r, w, 1, charge, k)
    omega_au = table.threshold_au + energy
    got = float(table.radial_dipole_au(1, omega_au))
    assert expected > 0  # C1 and C2 make the 1s radial dipole positive
    assert got == pytest.approx(expected, rel=1e-10, abs=0.0)
    assert float(table.phase_shift(1, omega_au * AU_ANGULAR_FREQUENCY)) == 0.0


def test_the_threshold_cross_section_of_hydrogen_is_6_30_mb():
    # Section 4.8 prints 6.30 Mb at the threshold; 1e-8 above it the cross-section
    # differs from its limit by far less than the printed rounding.
    table = pr.hydrogenic()
    omega = (table.threshold_au + 1e-8) * AU_ANGULAR_FREQUENCY
    assert round(float(table.cross_section(omega)) / 1e-22, 2) == 6.30


# -- the three-dimensional integrals --------------------------------------------------


_K_VALUES = (0.5, 1.0)
_R_MAX = 60.0
# 2p decays as r^2 exp(-r/2): at 60 bohr its weight is below 1e-10 of its peak, and
# 1s's far below. 160 radial and 140 angular nodes resolve exp(ikru) up to kr = 60
# (a polynomial of degree ~2kr in u); the integrals then agree with the assembly to
# 6e-14 for 1s and 1e-8 for 2p_0 (measured at k = 0.5 and 1), against the 1e-6 of V13.
_N_R, _N_U = 160, 140


@pytest.fixture(scope="module")
def scattering_states():
    """psi(+)_{k zhat}(r, u) on the quadrature grid, for each k of the tests."""
    r, wr = _legendre(_N_R, 0.0, _R_MAX)
    u, wu = np.polynomial.legendre.leggauss(_N_U)
    states = {}
    for k in _K_VALUES:
        nu = 1 / k
        prefactor = (
            (2 * math.pi) ** -1.5 * mp.exp(math.pi * nu / 2) * mp.gamma(1 - 1j * nu)
        )
        grid = np.empty((_N_R, _N_U), dtype=complex)
        for i, x in enumerate(r):
            for j, c in enumerate(u):
                kz = k * x * c
                grid[i, j] = complex(
                    prefactor * mp.expj(kz) * mp.hyp1f1(1j * nu, 1, 1j * (k * x - kz))
                )
        states[k] = grid
    return r, wr, u, wu, states


def _direct(states, k: float, bound: str, *, direction: int, kind: str) -> complex:
    """<phi_{l0}| z |psi> integrated over r and the polar angle (azimuth trivial).

    ``kind`` is ``"plus"`` for psi(+)_{direction k zhat} or ``"minus"`` for
    psi(-)_{direction k zhat} = [psi(+)_{-direction k zhat}]^*. The Gauss-Legendre
    nodes in u = cos(theta) are symmetric, so psi(+)_{-k zhat}(r, u) =
    psi(+)_{k zhat}(r, -u) is the grid reversed in u.
    """
    r, wr, u, wu, grids = states
    plus = grids[k]
    if kind == "plus":
        psi = plus if direction == 1 else plus[:, ::-1]
    else:
        psi = np.conj(plus[:, ::-1] if direction == 1 else plus)
    if bound == "1s":
        radial, angular = _p1s(r, 1), np.full_like(u, math.sqrt(1 / (4 * math.pi)))
    else:
        radial, angular = _p2p(r), math.sqrt(3 / (4 * math.pi)) * u
    # phi = (P/r) Y_l0(u), z = r u, d^3r = 2 pi r^2 dr du.
    inner = psi @ (wu * angular * u)
    return complex(2 * math.pi * np.sum(wr * r**2 * (radial / r) * r * inner))


def _hydrogen_2p_table(energies: np.ndarray) -> pr.PartialWaveTable:
    """A table of hydrogen's 2p_0 from radial dipoles integrated here (delta = 0)."""
    r, w = _legendre(400, 0.0, 120.0)
    bound = _p2p(r)
    dipoles = {
        wave: np.array(
            [_radial(bound, r, w, wave, 1, math.sqrt(2 * e)) for e in energies]
        )
        for wave in (0, 2)
    }
    return pr.PartialWaveTable(
        material="H",
        subshell="2p",
        electrons=1,
        charge=1,
        threshold_au=1 / 8,
        energies=energies,
        radial_dipoles=dipoles,
        phase_shifts={0: np.zeros_like(energies), 2: np.zeros_like(energies)},
        potential="coulomb",
    )


@pytest.mark.parametrize("k", _K_VALUES)
@pytest.mark.parametrize("direction", [1, -1])
def test_v2_the_hydrogen_1s_amplitude_is_the_three_dimensional_integral(
    scattering_states, k, direction
):
    # The analytic table, with its closed-form R_1 and Coulomb phase, against the
    # direct integral; odd in the direction. 1e-6 is the tolerance of V13; the
    # grid's convergence is stated with it above.
    table = pr.hydrogenic()
    omega_au = table.threshold_au + k**2 / 2
    expected = _direct(scattering_states, k, "1s", direction=direction, kind="plus")
    got = complex(table.amplitude_au(omega_au, direction))
    assert abs(got - expected) <= 1e-6 * abs(expected)
    assigned = 1j * np.exp(1j * _coulomb_phase(1, 1, k))
    assigned *= float(table.radial_dipole_au(1, omega_au)) / math.sqrt(4 * math.pi * k)
    assert abs(got - direction * assigned) <= 1e-12 * abs(got)


@pytest.mark.parametrize("k", _K_VALUES)
def test_v2_the_conjugate_relations_of_section_4_3_for_1s(scattering_states, k):
    # Photoionisation into +k is <psi(-)_k|z|phi> = (-1)^(l+1) D_rec = -D_rec for an
    # s orbital, and the conjugate form <phi|z|psi(-)_k> = -D_rec^*; both by direct
    # integration with the incoming state. Tolerance as for the amplitude.
    table = pr.hydrogenic()
    d_rec = complex(table.amplitude_au(table.threshold_au + k**2 / 2))
    conjugate_form = _direct(scattering_states, k, "1s", direction=1, kind="minus")
    photoionisation = np.conj(conjugate_form)
    assert abs(photoionisation - (-d_rec)) <= 1e-6 * abs(d_rec)
    assert abs(conjugate_form - (-np.conj(d_rec))) <= 1e-6 * abs(d_rec)


@pytest.fixture(scope="module")
def hydrogen_2p():
    """Hydrogen 2p_0 at the electron energies of the k values, by quadrature."""
    return _hydrogen_2p_table(np.array([k**2 / 2 for k in _K_VALUES]))


@pytest.mark.parametrize("k", _K_VALUES)
@pytest.mark.parametrize("direction", [1, -1])
def test_v13_the_hydrogen_2p0_amplitude_is_the_three_dimensional_integral(
    scattering_states, hydrogen_2p, k, direction
):
    # The assembly with R_0 and R_2 by quadrature against Coulomb functions and their
    # Coulomb phases, at grid energies (no interpolation), against the direct integral
    # of <2p_0|z|psi(+)>: 1e-6 relative (V13). Even in the direction.
    omega_au = hydrogen_2p.threshold_au + k**2 / 2
    expected = _direct(scattering_states, k, "2p", direction=direction, kind="plus")
    got = complex(hydrogen_2p.amplitude_au(omega_au, direction))
    assert abs(got - expected) <= 1e-6 * abs(expected)
    # The two waves interfere: each alone misses the integral by far more than V13's
    # tolerance, so the relative sign and the factor 2 are what agree.
    r0 = float(hydrogen_2p.radial_dipole_au(0, omega_au))
    r2 = float(hydrogen_2p.radial_dipole_au(2, omega_au))
    s_wave = np.exp(1j * _coulomb_phase(0, 1, k)) * r0 / math.sqrt(12 * math.pi * k)
    d_wave = np.exp(1j * _coulomb_phase(2, 1, k)) * r2 / math.sqrt(12 * math.pi * k)
    assert abs(got - (s_wave - 2 * d_wave)) <= 1e-12 * abs(got)
    for wrong in (s_wave + 2 * d_wave, s_wave - d_wave, s_wave, -2 * d_wave):
        assert abs(wrong - expected) > 1e-2 * abs(expected)


@pytest.mark.parametrize("k", _K_VALUES)
def test_v13_the_conjugate_relations_for_2p0(scattering_states, hydrogen_2p, k):
    # For a p orbital (-1)^(l+1) = +1: photoionisation is +D_rec and the conjugate
    # form +D_rec^*. Tolerance as for V13.
    d_rec = complex(hydrogen_2p.amplitude_au(hydrogen_2p.threshold_au + k**2 / 2))
    conjugate_form = _direct(scattering_states, k, "2p", direction=1, kind="minus")
    assert abs(np.conj(conjugate_form) - d_rec) <= 1e-6 * abs(d_rec)
    assert abs(conjugate_form - np.conj(d_rec)) <= 1e-6 * abs(d_rec)


def test_v13_the_2p0_cross_section_and_beta_follow_from_the_same_pieces(hydrogen_2p):
    # The identity of section 4.5 on the 2p_0 table, g = 1/3 for one electron in the
    # sublevel m = 0 of a p shell: rounding.
    for k in _K_VALUES:
        omega_au = hydrogen_2p.threshold_au + k**2 / 2
        d = complex(hydrogen_2p.amplitude_au(omega_au))
        sigma = float(hydrogen_2p.cross_section_au(omega_au))
        beta = float(hydrogen_2p.asymmetry_parameter(omega_au * AU_ANGULAR_FREQUENCY))
        g = hydrogen_2p.occupancy
        left = 16 * math.pi**3 * g * _ALPHA * omega_au * k * abs(d) ** 2
        assert left == pytest.approx(sigma * (1 + beta), rel=1e-12, abs=0.0)
