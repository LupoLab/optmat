# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The hole of Ne+ and Ar+ (OEP 11, phase 3): its alignment and its motion.

The checks of OEP 11's section 8 made here are V19 (``hole_alignment`` against the
evolution of the six states of the hole) and V23 (``hole_motion`` without loss, with
loss against the six states, and the average over the ions made against it for two
bursts half a spin-orbit period apart, which fixes ``history_limit``, Q17).
"""

import itertools
import math

import numpy as np
import pytest
from scipy import linalg
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from optmat.constants import HBAR
from optmat.exceptions import ArgumentError, UnavailableModelError
from optmat.gas.ions import (
    ALIGNMENT_NAMES,
    DEFAULT_SHARE,
    HISTORY_LIMIT,
    alignment_probability,
    hole_alignment,
    hole_motion,
    ionisation_stage,
    spin_orbit_splitting,
)

# ------------------------------------------------------------------------------------
# The six states of a p hole, built here from the angular-momentum matrices
# ------------------------------------------------------------------------------------

# Basis |m_l, m_s>, m_l in (1, 0, -1) and m_s in (+1/2, -1/2): index 2 * i + j.
_L_Z = np.diag([1.0, 0.0, -1.0])
_L_PLUS = np.sqrt(2.0) * np.diag([1.0, 1.0], k=1)  # <m+1|l+|m> = sqrt(2) for l = 1
_S_Z = np.diag([0.5, -0.5])
_S_PLUS = np.array([[0.0, 1.0], [0.0, 0.0]])
_ONE_L, _ONE_S = np.eye(3), np.eye(2)


def _l_dot_s():
    """Return l.s = l_z s_z + (l+ s- + l- s+)/2 on the six states."""
    lz, sz = np.kron(_L_Z, _ONE_S), np.kron(_ONE_L, _S_Z)
    lp, sp = np.kron(_L_PLUS, _ONE_S), np.kron(_ONE_L, _S_PLUS)
    return lz @ sz + 0.5 * (lp @ sp.T + lp.T @ sp)


def _projectors():
    """Return the projectors on m_l = 0 and on |m_l| = 1."""
    along = np.kron(np.diag([0.0, 1.0, 0.0]), _ONE_S)
    return along, np.eye(6) - along


def _hamiltonian(splitting):
    """Return H_so / hbar with 2P1/2 the splitting above 2P3/2 (an inverted hole).

    The eigenvalues of l.s are 1/2 for j = 3/2 and -1 for j = 1/2.
    """
    return -(2 * splitting / 3) * _l_dot_s()


def _made(share):
    """Return the density matrix of one ion as made, equation (11)."""
    along, across = _projectors()
    return share / 2 * along + (1 - share) / 4 * across


def test_the_six_states_have_the_levels_of_the_hole():
    # The check of the construction: 2P3/2 four-fold, 2P1/2 two-fold, Delta apart.
    levels = np.linalg.eigvalsh(_hamiltonian(1.0))
    np.testing.assert_allclose(
        levels, [-1 / 3] * 4 + [2 / 3] * 2, rtol=0, atol=1e-14
    )  # rounding of a 6x6 eigenvalue problem


@pytest.mark.parametrize("ion", ["Ne+", "Ar+"])
@pytest.mark.parametrize("share", [1.0, DEFAULT_SHARE, 0.5, 0.0])
def test_hole_alignment_is_the_free_evolution_of_the_six_states(ion, share):
    # V19: equation (9) against U rho U^dagger, at 1e-12 (rounding of expm).
    splitting = spin_orbit_splitting(ion)
    along, _ = _projectors()
    delays = np.linspace(0.0, 2 * math.pi / splitting, 23)
    expected = []
    for delay in delays:
        u = linalg.expm(-1j * _hamiltonian(splitting) * delay)
        rho = u @ _made(share) @ u.conj().T
        expected.append(np.trace(along @ rho).real)
    got = hole_alignment(ion, delays, share=share)
    np.testing.assert_allclose(got, expected, rtol=0, atol=1e-12)


def test_the_values_of_the_free_motion():
    # V19: 5/9 averaged over a period and 1/9 half a period later for a = 1.
    splitting = spin_orbit_splitting("Ar+")
    period = 2 * math.pi / splitting
    half = hole_alignment("Ar+", period / 2, share=1.0)
    assert float(half) == pytest.approx(1 / 9, rel=0, abs=1e-15)  # rounding
    delays = np.linspace(0.0, period, 4097)[:-1]  # a period's uniform samples
    mean = np.mean(hole_alignment("Ar+", delays, share=1.0))
    assert mean == pytest.approx(5 / 9, rel=0, abs=1e-14)  # exact for a cosine
    assert np.mean(hole_alignment("Ar+", delays)) == pytest.approx(
        alignment_probability("averaged"), rel=0, abs=1e-14
    )
    # The other values of the table of section 4.4, a = 0.95.
    assert alignment_probability("averaged") == pytest.approx(0.539, rel=0, abs=5e-4)
    assert float(hole_alignment("Ar+", period / 2)) == pytest.approx(
        (4 - 3 * DEFAULT_SHARE) / 9, rel=0, abs=1e-15
    )


def test_no_coherence_is_the_averaged_value_at_every_delay():
    delays = np.linspace(0.0, 1e-13, 7)
    np.testing.assert_array_equal(
        hole_alignment("Ne+", delays, coherence=0.0),
        np.full(7, (2 + 3 * DEFAULT_SHARE) / 9),
    )


@pytest.mark.parametrize(("ion", "period_fs"), [("Ar+", 23.3), ("Ne+", 42.7)])
def test_the_periods_from_the_curated_splitting(ion, period_fs):
    # OEP 11, section 4.4: 23.3 fs and 42.7 fs, to the digits printed.
    period = 2 * math.pi / spin_orbit_splitting(ion)
    assert period * 1e15 == pytest.approx(period_fs, rel=0, abs=0.05)
    (upper,) = [t for t in ionisation_stage(ion[:-1], 1).terms if t.j == "1/2"]
    assert spin_orbit_splitting(ion) == upper.energy / HBAR
    assert hole_motion(ion).period == period


def test_the_named_alignments():
    assert ALIGNMENT_NAMES == ("averaged", "as-made", "statistical")
    assert alignment_probability("as-made", 0.9) == 0.9
    assert alignment_probability("statistical", 0.9) == 1 / 3
    assert alignment_probability("averaged", 0.9) == (2 + 3 * 0.9) / 9
    assert alignment_probability(0.25) == 0.25


@pytest.mark.parametrize(
    ("alignment", "share", "match"),
    [
        ("aligned", 0.95, "one of"),
        (1.5, 0.95, "probability"),
        (-0.1, 0.95, "probability"),
        (True, 0.95, "probability"),
        ("averaged", 1.2, "share"),
    ],
)
def test_a_bad_alignment_is_refused(alignment, share, match):
    with pytest.raises(ArgumentError, match=match):
        alignment_probability(alignment, share)


def test_the_hole_functions_refuse_other_ions_and_bad_arguments():
    for ion in ("He+", "Ar+2", "Ar"):
        with pytest.raises(UnavailableModelError, match="Ne\\+ and Ar\\+"):
            hole_alignment(ion, 0.0)
        with pytest.raises(UnavailableModelError):
            hole_motion(ion)
    with pytest.raises(ArgumentError, match="coherence"):
        hole_alignment("Ar+", 0.0, coherence=1.5)
    with pytest.raises(ArgumentError, match="share"):
        hole_alignment("Ar+", 0.0, share=-0.5)
    with pytest.raises(ArgumentError, match="share"):
        hole_motion("Ar+", share=2.0)
    with pytest.raises(ArgumentError, match="five numbers"):
        hole_motion("Ar+").derivative(np.zeros(4), 0.0, 0.0, 0.0)


# ------------------------------------------------------------------------------------
# V23: hole_motion
# ------------------------------------------------------------------------------------

_TIGHT = {"rtol": 1e-11, "atol": 1e-14, "method": "DOP853"}
"""The integrations' settings: 1e-11 relative, so that 1e-8 is the comparison's."""


def test_the_state_as_made():
    motion = hole_motion("Ar+", share=0.9)
    np.testing.assert_array_equal(
        motion.made, [0.9, (1 - 0.9) / 2, 0, 0, (1 - 0.9) / 2]
    )
    assert motion.history_limit == HISTORY_LIMIT == 0.1
    assert float(motion.population(motion.made)) == 1.0
    assert float(motion.alignment(motion.made)) == 0.9


@pytest.mark.parametrize("ion", ["Ne+", "Ar+"])
def test_without_loss_the_motion_is_equation_9(ion):
    # V23: with no loss and no new ions, (9) at every delay, 1e-8 (the integration).
    motion = hole_motion(ion)
    delays = np.linspace(0.0, 2 * motion.period, 41)
    run = solve_ivp(
        lambda t, x: motion.derivative(x, 0.0, 0.0, 0.0),
        (0.0, delays[-1]),
        motion.made,
        t_eval=delays,
        **_TIGHT,
    )
    np.testing.assert_allclose(
        motion.alignment(run.y), hole_alignment(ion, delays), rtol=0, atol=1e-8
    )
    np.testing.assert_allclose(motion.population(run.y), 1.0, rtol=0, atol=1e-8)


def _pulse(t, centre, width):
    return math.exp(-(((t - centre) / width) ** 2))


def test_with_loss_the_motion_is_the_six_states():
    # V23: the five numbers against the 6x6 density matrix of (11), integrated with
    # its commutator and anticommutator, for rates and a birth rate that vary in
    # time; 1e-8 relative to the population made (the integrations).
    motion = hole_motion("Ar+")
    period = motion.period
    h = _hamiltonian(motion.splitting)
    along, across = _projectors()
    made = _made(motion.share)

    def rates(t):
        s = 3 / period * _pulse(t, 0.8 * period, 0.3 * period)
        return 0.17 * s, 1.61 * s, 2 / period * _pulse(t, 0.3 * period, 0.2 * period)

    def six(t, y):
        rho = y.view(complex).reshape(6, 6)
        w_along, w_across, birth = rates(t)
        gamma = w_along * along + w_across * across
        d = -1j * (h @ rho - rho @ h) - 0.5 * (gamma @ rho + rho @ gamma) + birth * made
        return d.ravel().view(float)

    def five(t, x):
        return motion.derivative(x, *rates(t))

    times = np.linspace(0.0, 1.6 * period, 33)
    exact = solve_ivp(six, (0, times[-1]), np.zeros(72), t_eval=times, **_TIGHT)
    reduced = solve_ivp(five, (0, times[-1]), np.zeros(5), t_eval=times, **_TIGHT)
    rho = exact.y.T.copy().view(complex).reshape(-1, 6, 6)
    p_along = np.einsum("ij,tji->t", along, rho).real
    p_across = np.einsum("ij,tji->t", across, rho).real
    scale = 2.0  # of the order of the ions made
    np.testing.assert_allclose(reduced.y[0], p_along, rtol=0, atol=1e-8 * scale)
    np.testing.assert_allclose(
        reduced.y[1] + reduced.y[4], p_across, rtol=0, atol=1e-8 * scale
    )
    np.testing.assert_allclose(
        motion.population(reduced.y), p_along + p_across, rtol=0, atol=1e-8 * scale
    )
    # The coherence: x_2 + i x_3 is <0, +1/2| rho |1, -1/2> + <0, -1/2| rho |-1, +1/2>.
    coherence = rho[:, 2, 1] + rho[:, 3, 4]
    np.testing.assert_allclose(reduced.y[2], coherence.real, rtol=0, atol=1e-8 * scale)
    np.testing.assert_allclose(reduced.y[3], coherence.imag, rtol=0, atol=1e-8 * scale)


# ------------------------------------------------------------------------------------
# V23: the average over the ions made against (11), and history_limit (Q17)
# ------------------------------------------------------------------------------------

_SHARE = 0.95
# The rates of the 0.100 au row of OEP 11's estimate (section 4.4), in its units: the
# ion as made (P0 = a) ionises at 0.24, the statistical one at 1.13.
_ALONG, _ACROSS = np.linalg.solve([[_SHARE, 1 - _SHARE], [1 / 3, 2 / 3]], [0.24, 1.13])


def _doubly_ionised(case, strength):
    """Return the share ionised again: exact by (11), by the average, by constants.

    Bursts 2 % of the spin-orbit period long and rectangular, as section 4.4 takes
    them; ``case`` 1 makes the ions in one burst and ionises them in another half a
    period later, ``case`` 2 makes and ionises them in each of the two. The births of
    the two bursts of case 2 are equal.
    """
    motion = hole_motion("Ar+", share=_SHARE)
    period, splitting = motion.period, motion.splitting
    width = 0.02 * period
    births, ionising = ([0.0], [period / 2]) if case == 1 else ([0.0, period / 2],) * 2

    def burst(t, starts):
        return sum(1.0 / width for t0 in starts if t0 <= t < t0 + width)

    def exact(t, y):
        s, b = strength * burst(t, ionising), burst(t, births) / len(births)
        w = (s * _ALONG, s * _ACROSS)
        return [*motion.derivative(y[:5], *w, b), w[0] * y[0] + w[1] * (y[1] + y[4])]

    def averaged(t, z):
        # The consumer's average over every ion made: P0 from the complex number c
        # with dc/dt = i Delta c + b (section 4.4).
        p, c_re, c_im, made, _ = z
        s, b = strength * burst(t, ionising), burst(t, births) / len(births)
        p0 = 1 / 3 + (3 * _SHARE - 1) / 9 * (1 + 2 * c_re / made) if made else _SHARE
        w = s * (p0 * _ALONG + (1 - p0) * _ACROSS)
        return [b - w * p, -splitting * c_im + b, splitting * c_re, b, w * p]

    def constant(t, z, p0):
        s, b = strength * burst(t, ionising), burst(t, births) / len(births)
        w = s * (p0 * _ALONG + (1 - p0) * _ACROSS)
        return [b - w * z[0], w * z[0]]

    edges = sorted({0.0, *births, *ionising, *(t + width for t in births + ionising)})
    y, z = np.zeros(6), np.zeros(5)
    constants = {(2 + 3 * _SHARE) / 9: np.zeros(2), _SHARE: np.zeros(2)}
    for t0, t1 in itertools.pairwise(edges):
        y = solve_ivp(exact, (t0, t1), y, **_TIGHT).y[:, -1]
        z = solve_ivp(averaged, (t0, t1), z, **_TIGHT).y[:, -1]
        for p0, state in constants.items():
            constants[p0] = solve_ivp(
                constant, (t0, t1), state, args=(p0,), **_TIGHT
            ).y[:, -1]
    averaged_value, as_made = (constants[p][1] for p in constants)
    return y[5], z[4], averaged_value, as_made


def _at(case, share_ionised):
    strength = brentq(
        lambda k: _doubly_ionised(case, k)[0] - share_ionised, 1e-3, 50.0, xtol=1e-9
    )
    return _doubly_ionised(case, strength)


def _within_a_tenth(value, printed, digit):
    # A tenth of the printed number, or half its last printed digit where that is
    # larger (2 % is 1.5 to 2.5 %).
    return abs(value - printed) <= max(0.1 * abs(printed), digit / 2)


@pytest.mark.parametrize(
    ("share_ionised", "error", "digit"), [(0.07, 0.4, 0.1), (0.34, 2, 1), (0.72, 6, 1)]
)
def test_one_burst_made_and_one_ionising_half_a_period_later(
    share_ionised, error, digit
):
    # V23, the first case of section 4.4: the average high by 0.4, 2 and 6 %.
    exact, averaged, constant, as_made = _at(1, share_ionised)
    assert exact == pytest.approx(share_ionised, rel=1e-7, abs=0.0)  # brentq's xtol
    assert _within_a_tenth(100 * (averaged / exact - 1), error, digit)
    # The constants: the averaged value 0.60 to 0.79 of the exact share, as made 0.17
    # to 0.30 (to the printed digits).
    assert 0.595 <= constant / exact <= 0.795
    assert 0.165 <= as_made / exact <= 0.305


@pytest.mark.parametrize(
    ("share_ionised", "error", "digit"),
    [(0.04, 1.4, 0.1), (0.08, 2.8, 0.1), (0.20, 8, 1), (0.43, 23, 1), (0.59, 38, 1)],
)
def test_two_bursts_making_and_ionising_half_a_period_apart(
    share_ionised, error, digit
):
    # V23, the second case: 1.4, 2.8, 8, 23 and 38 % high.
    exact, averaged, _, _ = _at(2, share_ionised)
    assert _within_a_tenth(100 * (averaged / exact - 1), error, digit)
    # The error has one sign and is at most two thirds of f2 (section 4.4).
    assert 0 < averaged / exact - 1 <= 2 / 3 * share_ionised


@pytest.mark.parametrize("case", [1, 2])
def test_the_history_limit(case):
    # Q17: at f2 = history_limit the average over the ions made is within 4 % of the
    # exact share in both cases, the margin the limit was set with.
    exact, averaged, _, _ = _at(case, HISTORY_LIMIT)
    assert 0 < averaged / exact - 1 < 0.04
