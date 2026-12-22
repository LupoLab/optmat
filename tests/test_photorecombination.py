# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Photorecombination amplitudes: conventions, identities, refusals (OEP 12, phase 1).

The verification rows of OEP 12, section 8, that phase 1 owns, on the analytic
hydrogen-like tables and on synthetic tables built here: V3 (the plane wave), V4 (the
identity of section 4.5), V5 (sigma and beta against a direct sum over sublevels and
directions), V16 (the refusals), V17 (the sign of the delay) and V18 (the phase on
synthetic tables). V2 and V13, which integrate against Coulomb functions, are in
``test_photorecombination_hydrogen.py``.
"""

import math

import mpmath as mp
import numpy as np
import pytest
from scipy.special import sph_harm_y, spherical_jn

from optmat.constants import (
    AU_ANGULAR_FREQUENCY,
    AU_ENERGY,
    BOHR_RADIUS,
    HBAR,
    M_E,
)
from optmat.exceptions import (
    ArgumentError,
    DataError,
    OptmatError,
    UnavailableModelError,
)
from optmat.gas import photorecombination as pr

ALPHA = pr.ALPHA


def _sigma(wave: int, z: int, k: float) -> float:
    """sigma_l = arg Gamma(l + 1 - iZ/k), from mpmath, independent of the module."""
    return float(mp.im(mp.loggamma(wave + 1 - 1j * z / k)))


def _wrap(angle):
    """An angle reduced to (-pi, pi]."""
    return np.angle(np.exp(1j * np.asarray(angle)))


def _table(subshell, energies, dipoles, shifts, **fields):
    """A synthetic table, status 'user', of a neutral atom unless told otherwise."""
    defaults = {
        "material": "synthetic",
        "electrons": 2 * (2 * "spdf".index(subshell[-1]) + 1),
        "charge": 1,
        "threshold_au": 0.5,
    }
    return pr.PartialWaveTable(
        subshell=subshell,
        energies=np.asarray(energies, dtype=float),
        radial_dipoles={k: np.asarray(v, dtype=float) for k, v in dipoles.items()},
        phase_shifts={k: np.asarray(v, dtype=float) for k, v in shifts.items()},
        **(defaults | fields),
    )


def _p_shell(energies, r0, r2, d0, d2, **fields):
    return _table("2p", energies, {0: r0, 2: r2}, {0: d0, 2: d2}, **fields)


def _direct_p(table, energy):
    """The amplitude of a p shell assembled here from the stored pieces (4.2)."""
    k = math.sqrt(2 * energy)
    r0 = np.interp(energy, table.energies, table.radial_dipoles[0])
    r2 = np.interp(energy, table.energies, table.radial_dipoles[2])
    d0 = np.interp(energy, table.energies, table.phase_shifts[0])
    d2 = np.interp(energy, table.energies, table.phase_shifts[2])
    eta0 = _sigma(0, table.charge, k) + d0
    eta2 = _sigma(2, table.charge, k) + d2
    return (np.exp(1j * eta0) * r0 - 2 * np.exp(1j * eta2) * r2) / math.sqrt(
        12 * math.pi * k
    )


def _direct_s(table, energy):
    """The amplitude of an s shell assembled here from the stored pieces (4.2)."""
    k = math.sqrt(2 * energy)
    r1 = np.interp(energy, table.energies, table.radial_dipoles[1])
    d1 = np.interp(energy, table.energies, table.phase_shifts[1])
    return (
        1j
        * np.exp(1j * (_sigma(1, table.charge, k) + d1))
        * r1
        / math.sqrt(4 * math.pi * k)
    )


# Electron energies, hartree, uniform in k (step 0.025): near threshold the Coulomb
# phases vary as sqrt(epsilon), and a grid uniform in energy would not resolve them.
K_GRID = np.linspace(0.0, 2.0, 81)
GRID = K_GRID**2 / 2


def _seen(table, omega):
    """The electron energies the module forms from SI frequencies, hartree.

    Near threshold the phase varies as fast as (Z/k) ln(Z/k), so a direct assembly
    compared to rounding has to start from the same rounded energy.
    """
    return np.asarray(omega) / AU_ANGULAR_FREQUENCY - table.threshold_au


@pytest.fixture
def argon_like():
    """A p shell with R_0 < 0 everywhere and R_2 changing sign (as in section 4.2)."""
    return _p_shell(
        GRID,
        r0=-0.3 - 0.1 * GRID,
        r2=0.4 - 0.5 * GRID,
        d0=0.3 + 0.1 * GRID,
        d2=0.05 + 0.2 * GRID,
        threshold_au=0.58,
    )


# -- V3: the plane wave ---------------------------------------------------------------


def _plane_wave_quadrature(k: float, kappa: float) -> complex:
    """<1s_kappa| z |k zhat> by a direct integral over r and cos(theta).

    phi = kappa^(3/2) exp(-kappa r)/sqrt(pi), the plane wave exp(ikz)/(2 pi)^(3/2):
    no partial waves.
    """
    x, w = np.polynomial.legendre.leggauss(300)
    r, wr = (x + 1) * 25 / kappa, w * 25 / kappa
    u, wu = np.polynomial.legendre.leggauss(120)
    phase = np.exp(1j * k * np.outer(r, u))
    inner = phase @ (wu * u)
    bound = kappa**1.5 * np.exp(-kappa * r) / math.sqrt(math.pi)
    return complex(
        2 * math.pi * np.sum(wr * r**2 * bound * r * inner) / (2 * math.pi) ** 1.5
    )


@pytest.mark.parametrize("ip", [0.5, 0.9])
@pytest.mark.parametrize("energy", [0.05, 0.5, 3.0])
def test_v3_plane_wave_is_plus_i_d_hat_by_direct_integration(ip, energy):
    # +i d(k) of C7 against the integral of the 1s orbital with the plane wave: the
    # quadrature (300 x 120 Gauss-Legendre nodes over 50/kappa bohr, exp(-50) below
    # rounding) converges to rounding; 1e-11 allows its sum.
    k, kappa = math.sqrt(2 * energy), math.sqrt(2 * ip)
    expected = _plane_wave_quadrature(k, kappa)
    got = complex(pr.plane_wave_au(ip + energy, ip))
    assert expected.imag > 0 and abs(expected.real) <= 1e-12 * abs(expected)
    assert abs(got - expected) <= 1e-11 * abs(expected)
    assert complex(pr.plane_wave_au(ip + energy, ip, -1)) == -got  # odd


def test_v3_the_assembly_without_a_potential_is_the_plane_wave():
    # A table with Z = 0 and no phase shift holds plane waves: its R_1 is the
    # integral of the 1s orbital against sqrt(2/pi k) kr j_1(kr) (C2 with Z = 0), and
    # the assembly must return +i d(k). The radial quadrature converges to rounding.
    ip = 0.5
    kappa = math.sqrt(2 * ip)
    energies = np.array([0.02, 0.2, 1.0, 4.0])
    x, w = np.polynomial.legendre.leggauss(400)
    r, wr = (x + 1) * 25, w * 25
    bound = 2 * kappa**1.5 * r * np.exp(-kappa * r)
    dipoles = [
        float(
            np.sum(
                wr
                * bound
                * r
                * math.sqrt(2 / (math.pi * k))
                * k
                * r
                * spherical_jn(1, k * r)
            )
        )
        for k in np.sqrt(2 * energies)
    ]
    table = _table(
        "1s",
        energies,
        {1: dipoles},
        {1: np.zeros(4)},
        charge=0,
        threshold_au=ip,
        electrons=1,
    )
    got = table.amplitude_au(ip + energies)
    expected = pr.plane_wave_au(ip + energies, ip)
    assert np.all(np.abs(got - expected) <= 1e-11 * np.abs(expected))
    # The Coulomb phase of Z = 0 vanishes: sigma_l = arg Gamma(l + 1) = 0.
    assert np.all(table.coulomb_phase(1, (ip + energies) * AU_ANGULAR_FREQUENCY) == 0)


def test_v3_the_si_plane_wave_is_the_atomic_one_scaled():
    # m^(5/2) = a0^(5/2) per atomic unit (section 4.9); rounding.
    omega = 1.3 * AU_ANGULAR_FREQUENCY
    ip = 0.6 * AU_ENERGY
    si = complex(pr.plane_wave(omega, ip))
    au = complex(pr.plane_wave_au(1.3, 0.6))
    assert si == pytest.approx(au * BOHR_RADIUS**2.5, rel=1e-13, abs=0.0)
    assert pr.plane_wave(np.full((2, 3), omega), ip).shape == (2, 3)


@pytest.mark.parametrize(
    ("omega", "ip", "direction"),
    [(0.5, 0.5, 1), (0.4, 0.5, 1), (1.0, 0.0, 1), (np.inf, 0.5, 1), (1.0, 0.5, 0)],
)
def test_v16_the_plane_wave_refuses(omega, ip, direction):
    with pytest.raises(ArgumentError):
        pr.plane_wave_au(omega, ip, direction)


# -- V4: the identity of section 4.5 --------------------------------------------------


def _tables_for_the_identity():
    energies = np.linspace(0.0, 3.0, 31)
    closed_s = _table(
        "1s",
        energies,
        {1: 0.8 * np.exp(-energies)},
        {1: 0.1 + 0.05 * energies},
        threshold_au=0.9,
    )
    closed_p = _p_shell(
        energies,
        r0=-0.3 + 0.05 * energies,
        r2=0.4 - 0.2 * energies,
        d0=0.3 + 0.1 * energies,
        d2=0.05 + 0.2 * energies,
        threshold_au=0.58,
    )
    return {
        "H": pr.hydrogenic(1),
        "He+": pr.hydrogenic(2),
        "closed s": closed_s,
        "closed p": closed_p,
    }


@pytest.mark.parametrize("name", ["H", "He+", "closed s", "closed p"])
def test_v4_the_identity_holds_in_atomic_units_and_si(name):
    # 16 pi^3 g alpha omega k |D|^2 = sigma (1 + beta) with the table's own sigma,
    # beta and electrons, g = N/(2l+1): 1 for hydrogen and He+, 2 for the closed
    # shells. Both sides are the same algebra, so rounding.
    table = _tables_for_the_identity()[name]
    expected_g = 1.0 if name in {"H", "He+"} else 2.0
    assert table.occupancy == expected_g
    omega_au = table.threshold_au + np.array([0.01, 0.3, 1.1, 2.9])
    k = np.sqrt(2 * (omega_au - table.threshold_au))
    d = table.amplitude_au(omega_au)
    sigma = table.cross_section_au(omega_au)
    omega = omega_au * AU_ANGULAR_FREQUENCY
    beta = table.asymmetry_parameter(omega)
    left = 16 * math.pi**3 * expected_g * ALPHA * omega_au * k * np.abs(d) ** 2
    assert left == pytest.approx(sigma * (1 + beta), rel=1e-12, abs=0.0)
    # SI (section 4.9): |D|^2 = hbar sigma (1 + beta) / (16 pi^3 g alpha m_e omega k).
    d_si = table.amplitude(omega)
    k_si = table.wavevector(omega)
    assert k_si == pytest.approx(k / BOHR_RADIUS, rel=1e-13, abs=0.0)
    right = HBAR * table.cross_section(omega) * (1 + beta)
    right /= 16 * math.pi**3 * expected_g * ALPHA * M_E * omega * k_si
    assert np.abs(d_si) ** 2 == pytest.approx(right, rel=1e-12, abs=0.0)


@pytest.mark.parametrize("name", ["H", "He+", "closed s", "closed p"])
def test_v4_the_parity_in_direction(name):
    # D(-k) = (-1)^(l+1) D(+k): odd for an s shell, even for a p shell. Exact.
    table = _tables_for_the_identity()[name]
    omega_au = table.threshold_au + np.array([0.2, 1.5])
    parity = (-1) ** (table.angular_momentum + 1)
    assert np.array_equal(
        table.amplitude_au(omega_au, -1), parity * table.amplitude_au(omega_au, 1)
    )
    omega = omega_au * AU_ANGULAR_FREQUENCY
    shift = math.pi if parity == -1 else 0.0
    assert table.phase(omega, -1) == pytest.approx(
        table.phase(omega) + shift, abs=1e-15
    )


def test_v4_the_cross_section_of_hydrogen_like_ions_scales_with_charge():
    # sigma_Z(omega) = sigma_1(omega / Z^2) / Z^2 for the hydrogen-like 1s (the
    # equation of section 4.8 with nu = Z/k); rounding.
    hydrogen, helium = pr.hydrogenic(1), pr.hydrogenic(2)
    omega_au = np.array([0.6, 1.0, 5.0])
    assert helium.cross_section_au(4 * omega_au) == pytest.approx(
        hydrogen.cross_section_au(omega_au) / 4, rel=1e-12, abs=0.0
    )


# -- V5: sigma and beta against a direct sum over sublevels and directions ------------


def _angular_matrix(l_bound, l_wave):
    """<Y_lm| cos(theta) |Y_l'm'> by quadrature, exact for these polynomials."""
    u, wu = np.polynomial.legendre.leggauss(24)
    phi = np.linspace(0, 2 * math.pi, 32, endpoint=False)
    theta, azimuth = np.meshgrid(np.arccos(u), phi, indexing="ij")
    weights = np.outer(wu, np.full(32, 2 * math.pi / 32))
    matrix = {}
    for m in range(-l_bound, l_bound + 1):
        for mp_ in range(-l_wave, l_wave + 1):
            integrand = (
                np.conj(sph_harm_y(l_bound, m, theta, azimuth))
                * np.cos(theta)
                * sph_harm_y(l_wave, mp_, theta, azimuth)
            )
            matrix[m, mp_] = complex(np.sum(weights * integrand))
    return matrix


def _differential(table, energy, theta_k, phi_k):
    """dsigma/dOmega summed over the sublevels and spin, from C4 directly.

    <phi_lm| z |psi(-)_k> = k^(-1/2) sum_{l'm'} i^l' exp(-i eta_l') R_l'
    Y*_{l'm'}(k) <Y_lm|cos|Y_l'm'>, the photoionisation amplitude its conjugate, and
    dsigma/dOmega = 4 pi^2 alpha omega k (N/(2l+1)) sum_m |amplitude|^2 (4.3, 4.4).
    """
    l = table.angular_momentum  # noqa: E741 - the physicists' l
    k = math.sqrt(2 * energy)
    omega_au = table.threshold_au + energy
    total = np.zeros(np.shape(theta_k))
    radial = {
        w: float(table.radial_dipole_au(w, omega_au)) for w in table.partial_waves
    }
    shift = {
        w: float(table.phase_shift(w, omega_au * AU_ANGULAR_FREQUENCY))
        for w in table.partial_waves
    }
    matrices = {w: _angular_matrix(l, w) for w in table.partial_waves}
    for m in range(-l, l + 1):
        amplitude = np.zeros(np.shape(theta_k), dtype=complex)
        for w in table.partial_waves:
            eta = _sigma(w, table.charge, k) + shift[w]
            for mp_ in range(-w, w + 1):
                angular = matrices[w][m, mp_]
                if abs(angular) < 1e-14:
                    continue
                amplitude += (
                    1j**w
                    * np.exp(-1j * eta)
                    * radial[w]
                    * np.conj(sph_harm_y(w, mp_, theta_k, phi_k))
                    * angular
                )
        total += np.abs(amplitude / math.sqrt(k)) ** 2
    return 4 * math.pi**2 * ALPHA * omega_au * k * table.occupancy * total


@pytest.mark.parametrize("name", ["H", "closed s", "closed p"])
def test_v5_sigma_and_beta_against_a_sum_over_sublevels_and_directions(name):
    # Integrating the differential cross-section over directions gives sigma, and its
    # projection on P2 gives beta: sigma beta / 5 = int dsigma/dOmega P2 dOmega / (4 pi)
    # times 4 pi. The quadrature is exact for these polynomials in cos and exp(i phi),
    # so rounding (1e-11 allows the sums).
    table = _tables_for_the_identity()[name]
    u, wu = np.polynomial.legendre.leggauss(16)
    phi = np.linspace(0, 2 * math.pi, 12, endpoint=False)
    theta_k, phi_k = np.meshgrid(np.arccos(u), phi, indexing="ij")
    weights = np.outer(wu, np.full(12, 2 * math.pi / 12))
    p2 = (3 * np.cos(theta_k) ** 2 - 1) / 2
    for energy in (0.1, 0.9, 2.5):
        omega_au = table.threshold_au + energy
        differential = _differential(table, energy, theta_k, phi_k)
        # Linear polarisation: no dependence on the azimuth.
        assert np.all(np.ptp(differential, axis=1) <= 1e-12 * differential.max())
        sigma = float(np.sum(weights * differential))
        beta = 5 * float(np.sum(weights * differential * p2)) / sigma
        assert float(table.cross_section_au(omega_au)) == pytest.approx(
            sigma, rel=1e-11, abs=0.0
        )
        got = float(table.asymmetry_parameter(omega_au * AU_ANGULAR_FREQUENCY))
        assert got == pytest.approx(beta, abs=1e-11)


def test_v5_the_closed_form_p_shell_beta_of_section_4_4():
    # beta_np = (2x^2 - 4x cos(Delta)) / (1 + 2x^2), x = R_2/R_0, the special case of
    # the Cooper-Zare expression; rounding.
    table = _tables_for_the_identity()["closed p"]
    energy = np.array([0.2, 1.3])
    omega_au = table.threshold_au + energy
    omega = omega_au * AU_ANGULAR_FREQUENCY
    k = np.sqrt(2 * energy)
    x = table.radial_dipole_au(2, omega_au) / table.radial_dipole_au(0, omega_au)
    delta = (
        np.array([_sigma(2, 1, kk) - _sigma(0, 1, kk) for kk in k])
        + table.phase_shift(2, omega)
        - table.phase_shift(0, omega)
    )
    expected = (2 * x**2 - 4 * x * np.cos(delta)) / (1 + 2 * x**2)
    assert table.asymmetry_parameter(omega) == pytest.approx(expected, abs=1e-13)


# -- V16: the refusals ----------------------------------------------------------------


@pytest.mark.parametrize("gas", ["Ne", "Kr", "Xe"])
def test_v16_every_rare_gas_but_helium_and_argon_is_refused_with_its_reason(gas):
    # Helium's recommended table (phase 3) is tested in
    # tests/test_photorecombination_measured.py; argon's refusal, by the maintainer's
    # decision on Q13, in tests/test_photorecombination_modulus.py.
    with pytest.raises(UnavailableModelError, match="no recommended") as refused:
        pr.amplitudes(gas)
    reason = str(refused.value)
    assert "hydrogenic(charge)" in reason
    if gas == "Ne":
        assert "no calculated phase passes the gate" in reason
    else:
        assert "no calculated table is built for it" in reason
    # Phase 2 builds the calculated tables of He, Ne and Ar
    # (tests/test_photorecombination_tables.py); Kr and Xe have none.
    if gas in {"Kr", "Xe"}:
        with pytest.raises(UnavailableModelError, match="no calculated"):
            pr.amplitudes(gas, source="calculated")
        with pytest.raises(UnavailableModelError, match="'tong_2005'"):
            pr.amplitudes(gas, source="calculated", potential="tong_2005")


@pytest.mark.parametrize(
    ("gas", "match"),
    [
        ("N2", "is a molecule"),
        ("CO2", "is a molecule"),
        ("H", r"hydrogenic\(charge=1\)"),
        ("He+", r"hydrogenic\(charge=2\)"),
        ("Ar+", "OEP 11"),
    ],
)
def test_v16_molecules_and_ions_are_refused(gas, match):
    with pytest.raises(UnavailableModelError, match=match):
        pr.amplitudes(gas)


def test_v16_the_arguments_of_amplitudes_are_checked():
    with pytest.raises(ArgumentError, match="source must be one of"):
        pr.amplitudes("Ar", source="measured")
    with pytest.raises(ArgumentError, match="selects a calculated table"):
        pr.amplitudes("Ar", potential="tong_2005")
    with pytest.raises(OptmatError, match="unknown gas"):
        pr.amplitudes("Unobtainium")


def test_v16_a_table_refuses_frequencies_it_does_not_cover(argon_like):
    h = pr.hydrogenic()
    threshold = h.threshold / HBAR
    for bad in (threshold, 0.5 * threshold, -threshold):
        with pytest.raises(ArgumentError, match="at or below the threshold"):
            h.amplitude(bad)
    with pytest.raises(ArgumentError, match="must be finite"):
        h.amplitude(np.array([2 * threshold, np.nan]))
    top = argon_like.intervals[-1][1]
    for method in (
        argon_like.amplitude,
        argon_like.phase,
        argon_like.cross_section,
        argon_like.asymmetry_parameter,
        argon_like.wavevector,
    ):
        with pytest.raises(UnavailableModelError, match="beyond the table"):
            method(1.001 * top)
    assert np.isfinite(argon_like.amplitude(top))  # the last grid energy is in


def test_v16_a_frequency_in_a_gap_of_the_amplitude_is_refused():
    table = _p_shell(
        GRID,
        r0=-0.3 + 0 * GRID,
        r2=0.2 + 0 * GRID,
        d0=0 * GRID,
        d2=0 * GRID,
        amplitude_gaps=((0.5, 0.7, "an autoionising resonance"),),
    )
    inside = (table.threshold_au + 0.6) * AU_ANGULAR_FREQUENCY
    with pytest.raises(UnavailableModelError, match="autoionising resonance"):
        table.amplitude(inside)
    with pytest.raises(UnavailableModelError, match="autoionising resonance"):
        table.cross_section(inside)
    (gap,) = table.gaps
    assert gap.quantity == "amplitude" and gap.reason == "an autoionising resonance"
    to_photon = (
        table.threshold_au + np.array([0.0, 0.5, 0.7, 2.0])
    ) * AU_ANGULAR_FREQUENCY
    assert table.intervals == (
        (to_photon[0], to_photon[1]),
        (to_photon[2], to_photon[3]),
    )
    assert (gap.lower, gap.upper) == (to_photon[1], to_photon[2])
    # The ends of the gap are on the table.
    assert np.isfinite(table.amplitude(to_photon[1:3])).all()


def test_v16_the_direction_and_the_partial_wave_are_checked(argon_like):
    omega = (argon_like.threshold_au + 0.5) * AU_ANGULAR_FREQUENCY
    for bad in (0, 2, True, -2):
        with pytest.raises(ArgumentError, match="direction"):
            argon_like.amplitude(omega, bad)
    for wave in (1, 3, True):
        with pytest.raises(ArgumentError, match="no partial wave"):
            argon_like.radial_dipole(wave, omega)


@pytest.mark.parametrize("charge", [0, -1, True])
def test_v16_hydrogenic_needs_a_positive_integer_charge(charge):
    with pytest.raises(ArgumentError, match="positive integer"):
        pr.hydrogenic(charge)


# -- V17: the sign of the delay -------------------------------------------------------


@pytest.mark.parametrize("energy", [0.05, 0.5, 2.0])
def test_v17_the_delay_of_hydrogen_is_plus_d_eta_d_epsilon(energy):
    # d arg D_rec / d omega = + d eta_1 / d epsilon (C8, section 4.3), positive: the
    # sign of Pazourek et al.'s photoemission delay. The derivative of eta_1 is taken
    # by mpmath; the module's phase is differenced centrally with a step of 1e-6 of
    # the frequency: its O(h^2) error is below 1e-9 relative even at 0.05 hartree,
    # where the phase curves most, and rounding of a phase of a few rad over 2h is
    # below 1e-9 too; 1e-7 bounds both.
    table = pr.hydrogenic()
    k_of = lambda e: mp.sqrt(2 * e)  # noqa: E731 - a one-line map for mp.diff
    tau_au = float(mp.diff(lambda e: mp.im(mp.loggamma(2 - 1j / k_of(e))), energy))
    assert tau_au > 0
    omega = (table.threshold_au + energy) * AU_ANGULAR_FREQUENCY
    step = 1e-6 * omega
    phases = table.phase(np.array([omega - step, omega + step]))
    tau = (phases[1] - phases[0]) / (2 * step)  # s
    assert tau == pytest.approx(tau_au / AU_ANGULAR_FREQUENCY, rel=1e-7, abs=0.0)
    # The photoionisation amplitude, -D_rec for an s shell, has the same delay; the
    # conjugate form has the opposite one.
    amplitudes = table.amplitude(np.array([omega - step, omega + step]))
    photo = np.unwrap(np.angle(-amplitudes))
    conjugate = np.unwrap(np.angle(-np.conj(amplitudes)))
    assert (photo[1] - photo[0]) / (2 * step) == pytest.approx(tau, rel=1e-7, abs=0.0)
    assert (conjugate[1] - conjugate[0]) / (2 * step) == pytest.approx(
        -tau, rel=1e-7, abs=0.0
    )


def test_v17_a_wave_packet_with_the_time_dependence_of_c8_is_delayed_by_tau():
    # d(t) = int a(omega) D_rec(omega) exp(-i omega t) d omega, with a real Gaussian
    # envelope of 0.05 hartree about 1.5 hartree, peaks and has its centroid at the
    # group delay +d arg D / d omega (C8), in atomic units. The centroid of |d|^2 is
    # the delay weighted by |a D|^2 (Parseval); with the delay differenced on the
    # frequency grid (1001 points, 1e-3 hartree) the two agree to 8e-7, an O(d omega^2)
    # error that 2001 points cut to 2e-7, so 1e-5. The window of +-150 au holds the
    # packet (14 au wide) entire. The peak lies within one time step (0.1 au) of
    # tau(omega_0), 0.18 au; with the conjugate amplitude it lies as far before zero.
    table = pr.hydrogenic()
    omega0, width = 1.5, 0.05
    omega = omega0 + np.linspace(-10, 10, 1001) * width
    envelope = np.exp(-((omega - omega0) ** 2) / (2 * width**2))
    amplitude = table.amplitude_au(omega)
    times = np.linspace(-150.0, 150.0, 3001)
    kernel = np.exp(-1j * np.outer(times, omega))
    packet = np.trapezoid(kernel * (envelope * amplitude)[None, :], omega, axis=1)
    power = np.abs(packet) ** 2
    centroid = np.trapezoid(times * power, times) / np.trapezoid(power, times)
    delay = np.gradient(table.phase(omega * AU_ANGULAR_FREQUENCY), omega)
    weight = np.abs(envelope * amplitude) ** 2
    weighted = np.trapezoid(delay * weight, omega) / np.trapezoid(weight, omega)
    assert centroid == pytest.approx(weighted, rel=1e-5, abs=0.0)
    tau0 = float(np.interp(omega0, omega, delay))
    step = times[1] - times[0]
    assert tau0 > step  # resolved, and positive
    assert abs(times[np.argmax(power)] - tau0) <= step
    lead = np.trapezoid(
        kernel * (envelope * np.conj(amplitude))[None, :], omega, axis=1
    )
    assert abs(times[np.argmax(np.abs(lead))] + tau0) <= step


# -- V18: the phase on synthetic tables -----------------------------------------------


def _evaluation_energies(table):
    """Grid energies and midpoints, inside the grid and above zero."""
    nodes = table.energies[1:]
    middles = (table.energies[1:] + table.energies[:-1]) / 2
    return np.sort(np.concatenate([nodes, middles]))


def test_v18_r0_negative_with_r2_of_either_sign(argon_like):
    # The phase is the argument of the whole sum, modulo 2 pi, with R_0 < 0 and R_2
    # passing from positive to negative: rounding against the direct assembly.
    energy = _evaluation_energies(argon_like)
    omega_au = argon_like.threshold_au + energy
    omega = omega_au * AU_ANGULAR_FREQUENCY
    seen = omega_au - argon_like.threshold_au
    direct = np.array([_direct_p(argon_like, e) for e in seen])
    assert np.all(np.abs(argon_like.amplitude_au(omega_au) - direct) <= 1e-13)
    phase = argon_like.phase(omega)
    direct = np.array([_direct_p(argon_like, e) for e in _seen(argon_like, omega)])
    assert np.all(np.abs(_wrap(phase - np.angle(direct))) <= 1e-12)
    assert argon_like.gaps == ()
    # Continuous in energy: less the Coulomb phase of the s wave, which diverges at
    # threshold, no step comes near pi.
    k = np.sqrt(2 * _seen(argon_like, omega))
    sigma0 = np.array([_sigma(0, 1, kk) for kk in k])
    assert np.max(np.abs(np.diff(phase - sigma0))) < 0.5
    # The tempting form eta_0 + arg(1 - 2x exp(i Delta)) is wrong by pi where R_0 < 0.
    x = argon_like.radial_dipole_au(2, omega_au) / argon_like.radial_dipole_au(
        0, omega_au
    )
    eta0 = np.array([_sigma(0, 1, kk) for kk in k]) + argon_like.phase_shift(0, omega)
    eta2 = np.array([_sigma(2, 1, kk) for kk in k]) + argon_like.phase_shift(2, omega)
    naive = eta0 + np.angle(1 - 2 * x * np.exp(1j * (eta2 - eta0)))
    assert np.all(np.abs(np.abs(_wrap(naive - phase)) - math.pi) <= 1e-12)


def test_v18_r0_vanishing_at_one_energy_with_r2_finite():
    # R_0 = 0 exactly at one grid energy (k = 1.4): the amplitude there is the d wave
    # alone, -2 exp(i eta_2) R_2 / sqrt(12 pi k), finite; the phase is defined and
    # continuous through it, and nothing is refused. Rounding.
    zero = GRID[56]
    table = _p_shell(
        GRID,
        r0=0.5 * (GRID - zero),
        r2=0.3 - 0.05 * GRID,
        d0=0.2 + 0 * GRID,
        d2=0.1 + 0.1 * GRID,
    )
    assert table.radial_dipoles[0][56] == 0.0
    assert table.gaps == ()
    energy = _evaluation_energies(table)
    omega = (table.threshold_au + energy) * AU_ANGULAR_FREQUENCY
    phase = table.phase(omega)
    direct = np.array([_direct_p(table, e) for e in _seen(table, omega)])
    assert np.all(np.abs(_wrap(phase - np.angle(direct))) <= 1e-12)
    sigma0 = np.array([_sigma(0, 1, kk) for kk in np.sqrt(2 * energy)])
    assert np.max(np.abs(np.diff(phase - sigma0))) < 0.5
    d_wave_alone = -2 * np.exp(1j * (_sigma(2, 1, 1.4) + 0.1 + 0.1 * zero))
    d_wave_alone *= 0.3 - 0.05 * zero
    at_zero = (table.threshold_au + zero) * AU_ANGULAR_FREQUENCY
    assert abs(_wrap(table.phase(at_zero) - np.angle(d_wave_alone))) <= 1e-12


def test_v18_a_negative_radial_dipole_of_an_s_shell():
    # R_1 < 0: arg D = pi/2 + eta_1 + pi, modulo 2 pi; rounding.
    table = _table("1s", GRID, {1: -0.5 - 0.1 * GRID}, {1: 0.2 + 0 * GRID})
    omega = (table.threshold_au + _evaluation_energies(table)) * AU_ANGULAR_FREQUENCY
    energy = _seen(table, omega)
    k = np.sqrt(2 * energy)
    expected = math.pi / 2 + np.array([_sigma(1, 1, kk) for kk in k]) + 0.2 + math.pi
    assert np.all(np.abs(_wrap(table.phase(omega) - expected)) <= 1e-12)
    direct = np.array([_direct_s(table, e) for e in energy])
    assert np.all(np.abs(table.amplitude(omega) / BOHR_RADIUS**2.5 - direct) <= 1e-13)


@pytest.mark.parametrize("on_a_node", [True, False])
def test_v18_an_amplitude_through_zero_is_refused_for_the_phase_not_bridged(on_a_node):
    # R_1 = 0.5 - epsilon changes sign at 0.5 hartree, on a grid energy or between two.
    # The amplitude there is zero and is returned; the phase is refused there, with
    # its reason, and on each side it is the direct assembly's, modulo 2 pi; across
    # the zero it jumps by pi, which no unwrapping bridges.
    grid = GRID if on_a_node else (K_GRID + 0.0125) ** 2 / 2
    table = _table("1s", grid, {1: 0.5 - grid}, {1: 0.2 + 0.1 * grid})
    (gap,) = table.gaps
    assert gap.quantity == "phase"
    reason = "vanishes at a grid energy" if on_a_node else "more than pi/2"
    assert reason in gap.reason
    zero = (table.threshold_au + 0.5) * AU_ANGULAR_FREQUENCY
    assert gap.lower < zero < gap.upper
    with pytest.raises(UnavailableModelError, match="gap of the phase"):
        table.phase(zero)
    with pytest.raises(UnavailableModelError, match="gap of the phase"):
        table.phase(np.array([gap.lower, 0.5 * (gap.lower + zero)]))
    amplitude = complex(table.amplitude(zero))
    assert abs(amplitude) <= 1e-15 * abs(complex(table.amplitude(gap.lower)))
    # The interval of the amplitude is whole: a gap of the phase does not split it.
    assert len(table.intervals) == 1
    below = grid[(grid > 0) & (grid < 0.5 - 0.02)]
    above = grid[grid > 0.5 + 0.02]
    for side in (below, above):
        omega = (table.threshold_au + side) * AU_ANGULAR_FREQUENCY
        direct = np.array([_direct_s(table, e) for e in _seen(table, omega)])
        phase = table.phase(omega)
        assert np.all(np.abs(_wrap(phase - np.angle(direct))) <= 1e-12)
        sigma1 = np.array([_sigma(1, 1, kk) for kk in np.sqrt(2 * side)])
        assert np.max(np.abs(np.diff(phase - sigma1))) < 0.5
    # Not bridged: the phase on the far side differs from the near side's
    # continuation by pi, modulo 2 pi.
    edge_low = (table.threshold_au + below[-1]) * AU_ANGULAR_FREQUENCY
    edge_high = (table.threshold_au + above[0]) * AU_ANGULAR_FREQUENCY
    jump = table.phase(edge_high) - table.phase(edge_low)
    smooth = 0.1 * (above[0] - below[-1])  # the change of delta_1 across
    smooth += _sigma(1, 1, math.sqrt(2 * above[0])) - _sigma(
        1, 1, math.sqrt(2 * below[-1])
    )
    assert abs(abs(_wrap(jump - smooth)) - math.pi) <= 1e-12


def test_v18_the_ratio_to_the_plane_wave():
    # The ratio of a table's amplitude to plane_wave (C7, +i d with d > 0) has the
    # phase of the amplitude less pi/2 (plus pi/2 for -z, where both are odd), modulo
    # 2 pi; where the amplitude vanishes, the ratio vanishes and its phase is refused
    # with the amplitude's.
    for table in (
        _table("1s", GRID, {1: 0.5 - GRID}, {1: 0.2 + 0.1 * GRID}),
        _p_shell(GRID, -0.3 - 0.1 * GRID, 0.4 - 0.5 * GRID, 0.3 + 0 * GRID, 0.1 * GRID),
    ):
        energy = np.array([0.1, 0.33, 1.2, 1.9])
        omega = (table.threshold_au + energy) * AU_ANGULAR_FREQUENCY
        for direction in (1, -1):
            ratio = table.amplitude(omega, direction) / pr.plane_wave(
                omega, table.threshold, direction
            )
            reference = math.pi / 2 * direction
            assert np.all(
                np.abs(
                    _wrap(np.angle(ratio) - (table.phase(omega, direction) - reference))
                )
                <= 1e-12
            )
    s_shell = _table("1s", GRID, {1: 0.5 - GRID}, {1: 0.2 + 0.1 * GRID})
    zero = (s_shell.threshold_au + 0.5) * AU_ANGULAR_FREQUENCY
    assert (
        complex(s_shell.amplitude(zero) / pr.plane_wave(zero, s_shell.threshold)) == 0
    )
    with pytest.raises(UnavailableModelError, match="gap of the phase"):
        s_shell.phase(zero)


def test_v18_a_p_shell_amplitude_near_zero_on_a_coarse_grid_is_a_gap():
    # x = R_2/R_0 = 1/2 and Delta = 0 at 0.5 hartree: the p-shell amplitude
    # R_0 (1 - 2x exp(i Delta)) vanishes there (section 4.2). On a grid of 0.1
    # hartree the phase swings by nearly pi between the nodes around it, and that
    # interval is a gap of the phase; the amplitude itself stays on the table.
    grid = np.linspace(0.05, 1.05, 11)
    k = np.sqrt(2 * grid)
    coulomb = np.arctan(1 / k) + np.arctan(1 / (2 * k))  # sigma_0 - sigma_2
    table = _p_shell(
        grid,
        r0=-0.4 + 0 * grid,
        r2=-0.2 + 0.3 * (grid - 0.5),
        d0=0 * grid,
        d2=coulomb + 0.1 * (grid - 0.5),
    )
    (gap,) = table.gaps
    assert gap.quantity == "phase" and "pi/2" in gap.reason
    near = (table.threshold_au + 0.5) * AU_ANGULAR_FREQUENCY
    assert gap.lower < near < gap.upper
    with pytest.raises(UnavailableModelError, match="gap of the phase"):
        table.phase(near)
    edges = table.amplitude(np.array([gap.lower, near, gap.upper]))
    assert abs(edges[1]) < 0.1 * min(abs(edges[0]), abs(edges[2]))


def test_an_isolated_zero_at_the_first_grid_energy_is_refused():
    # A zero at the first node: the gap starts there and the node itself is refused.
    grid = np.linspace(0.1, 1.0, 10)
    table = _table("1s", grid, {1: grid - 0.1}, {1: 0 * grid})
    (gap,) = table.gaps
    assert gap.lower == (table.threshold_au + 0.1) * AU_ANGULAR_FREQUENCY
    with pytest.raises(UnavailableModelError, match="gap of the phase"):
        table.phase(gap.lower)
    assert np.isfinite(table.phase(gap.upper))


# -- the tables themselves ------------------------------------------------------------


def test_scalars_and_arrays_keep_their_shape(argon_like):
    h = pr.hydrogenic()
    scalar = 1.2 * AU_ANGULAR_FREQUENCY
    grid = np.full((2, 3), scalar)
    for table in (h, argon_like):
        for method in (
            table.amplitude,
            table.phase,
            table.cross_section,
            table.asymmetry_parameter,
            table.wavevector,
        ):
            assert method(scalar).shape == ()
            assert method(grid).shape == (2, 3)
        assert table.amplitude_au(np.full((4, 1), 1.2)).shape == (4, 1)
        assert table.coulomb_phase(table.partial_waves[0], grid).shape == (2, 3)
        assert table.radial_dipole(table.partial_waves[-1], grid).shape == (2, 3)
        assert table.phase_shift(table.partial_waves[-1], grid).shape == (2, 3)


def test_the_si_accessors_are_the_atomic_ones_converted(argon_like):
    omega_au = argon_like.threshold_au + np.array([0.3, 1.4])
    omega = omega_au * AU_ANGULAR_FREQUENCY
    assert argon_like.radial_dipole(0, omega) == pytest.approx(
        argon_like.radial_dipole_au(0, omega_au) * BOHR_RADIUS / math.sqrt(AU_ENERGY),
        rel=1e-13,
        abs=0.0,
    )
    assert argon_like.cross_section(omega) == pytest.approx(
        argon_like.cross_section_au(omega_au) * BOHR_RADIUS**2, rel=1e-13, abs=0.0
    )
    assert argon_like.threshold == argon_like.threshold_au * AU_ENERGY


def test_the_coulomb_phase_follows_its_recurrence_and_vanishes_far_above():
    # sigma_l - sigma_(l-1) = -arctan(Z/(l k)) (section 4.8), the principal arg Gamma
    # modulo 2 pi (mpmath), and sigma -> 0 as Z/k -> 0; rounding.
    table = pr.hydrogenic(2)
    energy = np.array([1e-4, 0.01, 0.7, 30.0, 1e6])
    omega = (table.threshold_au + energy) * AU_ANGULAR_FREQUENCY
    sigma = table.coulomb_phase(1, omega)
    k = np.sqrt(2 * energy)
    for value, kk in zip(sigma, k, strict=True):
        principal = float(mp.arg(mp.gamma(2 - 2j / kk)))
        assert abs(_wrap(value - principal)) <= 1e-9 * max(1.0, abs(value))
    assert abs(sigma[-1]) < 1e-2
    # Continuous from 1e-4 hartree upward: less its divergence -(Z/k)[ln(Z/k) - 1]
    # (section 4.8), it changes slowly, with no step of 2 pi, while sigma itself
    # falls by some 300 rad towards threshold.
    dense = np.geomspace(1e-4, 10, 4000)
    nu = 2 / np.sqrt(2 * dense)
    sigma = table.coulomb_phase(1, (table.threshold_au + dense) * AU_ANGULAR_FREQUENCY)
    assert np.ptp(sigma) > 100
    assert np.max(np.abs(np.diff(sigma + nu * (np.log(nu) - 1)))) < 0.01


def test_the_identities_of_the_tables():
    h = pr.hydrogenic()
    he = pr.hydrogenic(2)
    assert h.identity.name == "photorecombination/hydrogenic/Z=1"
    assert (h.identity.material, he.identity.material) == ("H", "He+")
    assert pr.hydrogenic(3).identity.material == "hydrogen-like Z=3"
    assert h.identity.kind == "photorecombination_amplitude"
    assert h.identity.status == "validated" and "analytic" in h.identity.status_reason
    assert h.identity.sources == ()
    assert h.identity.digest != he.identity.digest
    assert h.identity.digest == pr.hydrogenic().identity.digest
    assert pr.CONVENTIONS in str(h.identity_record()["extras"])
    assert (h.subshell, h.electrons, h.partial_waves, h.nuclear_charge) == (
        "1s",
        1,
        (1,),
        1,
    )
    assert h.intervals == ((h.threshold / HBAR, math.inf),)
    assert h.gaps == ()
    synthetic = _p_shell(
        GRID,
        -0.3 + 0 * GRID,
        0.1 + 0 * GRID,
        0 * GRID,
        0 * GRID,
        material="Ar",
        potential="muller",
        eigenvalue_au=0.58,
        sources=("x_2011",),
    )
    assert synthetic.identity.status == "user"
    assert synthetic.identity.name == "photorecombination/Ar/2p/muller"
    assert synthetic.identity.sources == ("x_2011",)
    assert synthetic.eigenvalue == 0.58 * AU_ENERGY
    assert (
        _p_shell(GRID, -0.3 + 0 * GRID, 0.1 + 0 * GRID, 0 * GRID, 0 * GRID).eigenvalue
        is None
    )
    assert (synthetic.partial_waves, synthetic.electrons, synthetic.occupancy) == (
        (0, 2),
        6,
        2.0,
    )
    changed = _p_shell(
        GRID,
        -0.3 + 0 * GRID,
        0.1 + 1e-9 + 0 * GRID,
        0 * GRID,
        0 * GRID,
        material="Ar",
        potential="muller",
        eigenvalue_au=0.58,
        sources=("x_2011",),
    )
    assert changed.identity.digest != synthetic.identity.digest
    # The table owns its storage.
    assert not synthetic.energies.flags.writeable
    assert not synthetic.radial_dipoles[0].flags.writeable


def test_beta_is_refused_where_the_cross_section_vanishes():
    r = np.where(np.arange(GRID.size) == 40, 0.0, 0.3)  # zero at 0.5 hartree
    table = _p_shell(GRID, r0=r, r2=r, d0=0 * GRID, d2=0 * GRID)
    at = (table.threshold_au + 0.5) * AU_ANGULAR_FREQUENCY
    with pytest.raises(UnavailableModelError, match="not defined"):
        table.asymmetry_parameter(at)
    assert float(table.cross_section(at)) == 0.0


@pytest.mark.parametrize(
    ("changes", "match"),
    [
        ({"subshell": "1p"}, "not of the form"),
        ({"subshell": "p2"}, "not of the form"),
        ({"electrons": 0}, "electrons"),
        ({"electrons": 7}, "electrons"),
        ({"electrons": True}, "electrons"),
        ({"charge": -1}, "non-negative integer"),
        ({"charge": True}, "non-negative integer"),
        ({"threshold_au": 0.0}, "threshold"),
        ({"threshold_au": math.inf}, "threshold"),
        ({"radial_dipoles": {0: GRID}}, "radial dipoles and phase shifts"),
        ({"phase_shifts": {0: GRID, 1: GRID}}, "radial dipoles and phase shifts"),
        ({"energies": GRID[::-1].copy()}, "the grid"),
        ({"energies": GRID - 1.0}, "the grid"),
        ({"energies": np.where(GRID > 1, np.nan, GRID)}, "the grid"),
        ({"amplitude_gaps": ((0.5, 0.4, "x"),)}, "gaps"),
        ({"amplitude_gaps": ((1.5, 2.5, "x"),)}, "gaps"),
        ({"amplitude_gaps": ((0.2, 0.6, "x"), (0.5, 0.7, "y"))}, "gaps"),
    ],
)
def test_a_malformed_table_is_refused(changes, match):
    fields = {
        "material": "synthetic",
        "subshell": "2p",
        "electrons": 6,
        "charge": 1,
        "threshold_au": 0.5,
        "energies": GRID,
        "radial_dipoles": {0: GRID, 2: GRID},
        "phase_shifts": {0: GRID, 2: GRID},
    }
    with pytest.raises(DataError, match=match):
        pr.PartialWaveTable(**(fields | changes))


def test_a_grid_of_one_energy_is_refused():
    one = np.array([0.5])
    with pytest.raises(DataError, match="the grid"):
        _table("1s", one, {1: one}, {1: one})


def test_a_hydrogenic_table_must_describe_a_hydrogen_like_1s():
    def table(subshell="1s", electrons=1, threshold_au=0.5):
        return pr.HydrogenicTable(
            material="H",
            subshell=subshell,
            electrons=electrons,
            charge=1,
            threshold_au=threshold_au,
        )

    assert table().identity.status == "user"
    for wrong in (lambda: table(subshell="2s"), lambda: table(electrons=2)):
        with pytest.raises(DataError, match="hydrogen-like table"):
            wrong()
    with pytest.raises(DataError, match="hydrogen-like table"):
        table(threshold_au=0.4)
