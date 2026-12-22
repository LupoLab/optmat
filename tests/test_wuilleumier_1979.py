# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Wuilleumier and Krause (1979) Table 1: neon's 2p channel, 30 to 300 eV (TC-1176).

The table's own check, the reading of its partition errors, and its comparison with
the curated neon data (TC-1178). The extraction itself is reproduced in the library
lane (``tests/test_extraction.py``).
"""

import math

import numpy as np
import pytest

from optmat._catalogue import dataset
from optmat.gas.euv import MB_PER_INVERSE_EV

ROUNDING = 1e-12


def _table():
    """Return the four columns on the common energies: E, total, 2p, dsigma, beta."""
    total = dataset("wuilleumier_1979/ne_total")
    partial = dataset("wuilleumier_1979/ne_2p")
    differential = dataset("wuilleumier_1979/ne_2p_differential_90")
    beta = dataset("wuilleumier_1979/ne_2p_beta")
    energy = total.abscissa_values()
    for other in (partial, differential, beta):
        np.testing.assert_array_equal(other.abscissa_values(), energy)
    return (
        energy,
        total.scaled_values(),
        partial.scaled_values(),
        differential.scaled_values(),
        beta.scaled_values(),
    )


def _rounding_bound(sigma: np.ndarray, beta: np.ndarray) -> np.ndarray:
    """Return the largest error the printed digits allow in (sigma/4 pi)(1 + beta/4).

    Half a unit of the last printed digit of each column (dsigma/dOmega to 0.001,
    sigma_2p and beta to 0.01), propagated linearly and added: a bound, not a standard
    uncertainty, so a row that exceeds it has a wrong digit.
    """
    return (
        0.0005
        + 0.005 * (1 + beta / 4) / (4 * math.pi)
        + 0.005 * sigma / (16 * math.pi)
    )


def test_the_unpolarised_form_at_90_degrees_is_the_polarisation_average():
    # The paper does not print the formula it used (p. 17: the dipole form, beta 'used
    # to calculate' dsigma/dOmega). For unpolarised light along the beam, the
    # distribution is the average of (sigma/4 pi)[1 + beta P2(cos theta)] over the
    # directions of linear polarisation perpendicular to the beam; at 90 degrees from
    # the beam theta is the angle between the electron and the polarisation, in one
    # plane, so the factor is 1 + beta <P2(cos phi)> = 1 + beta/4. Midpoint quadrature
    # of a trigonometric polynomial over its period is exact to rounding.
    phi = (np.arange(64) + 0.5) * 2 * math.pi / 64
    p2 = (3 * np.cos(phi) ** 2 - 1) / 2
    assert p2.mean() == pytest.approx(0.25, rel=ROUNDING, abs=ROUNDING)


def test_every_row_passes_the_tables_own_check():
    _, _, sigma, differential, beta = _table()
    expected = sigma / (4 * math.pi) * (1 + beta / 4)
    excess = np.abs(differential - expected) / _rounding_bound(sigma, beta)
    assert len(sigma) == 66
    assert np.all(excess <= 1)


def test_the_300_ev_misreading_fails_the_check_and_the_page_passes():
    energy, _, sigma, differential, beta = _table()
    (row,) = np.flatnonzero(energy == 300)
    assert sigma[row] == 0.21  # the page's 0 21 (TC-1176)
    misread = 0.27  # the library's reading of the same cell
    expected = misread / (4 * math.pi) * (1 + beta[row] / 4)
    bound = _rounding_bound(np.array(misread), beta[row])
    # TC-1176: the misreading misses the row's printed dsigma/dOmega by 5.6 times the
    # largest error the digits allow; the page's reading is within it (the test above).
    assert abs(differential[row] - expected) > 5 * bound


def test_the_2p_cross_section_is_the_total_below_the_2s_channel():
    # Below the 2s threshold nothing is partitioned: the printed sigma_2p equals the
    # total at 30 to 48 eV, and lies below it from 50 eV, where the partition errors
    # start (footnote a).
    energy, total, partial, _, _ = _table()
    low = energy <= 48
    np.testing.assert_array_equal(partial[low], total[low])
    assert np.all(partial[~low] < total[~low])
    errors = dataset("wuilleumier_1979/ne_2p")
    printed = {row for row, sigma in zip(errors.rows, errors.sigmas, strict=True) if sigma}
    assert printed == {
        "50", "52", "54", "56", "66", "88", "100", "110", "120", "125", "165",
        "195", "230",
    }  # fmt: skip
    assert min(float(r) for r in printed) == 50


def test_the_2p_cross_section_agrees_with_bizau_within_two_combined_uncertainties():
    # Fixed before the comparison, as V10: |sigma_W - sigma_B| <= 2 u_c, u_c the two
    # standard uncertainties combined in quadrature (Wuilleumier and Krause's 8 %,
    # Bizau and Wuilleumier's printed one). Not independent: both partition averaged
    # totals with the same group's ratios, and bizau_1995 supersedes this table.
    ours = dataset("wuilleumier_1979/ne_2p")
    bizau = dataset("bizau_1995/ne_2p")
    common = np.isin(ours.abscissa_values(), bizau.abscissa_values())
    theirs = np.isin(bizau.abscissa_values(), ours.abscissa_values())
    np.testing.assert_array_equal(
        ours.abscissa_values()[common], bizau.abscissa_values()[theirs]
    )
    difference = ours.scaled_values()[common] - bizau.scaled_values()[theirs]
    combined = np.hypot(
        ours.standard_uncertainty()[common], bizau.standard_uncertainty()[theirs]
    )
    assert common.sum() == 64  # 30 to 280 eV; bizau_1995 stops at 280 eV
    assert np.all(np.abs(difference) <= 2 * combined)
    # Reported (TC-1178): the table lies above bizau_1995 at 62 of the 64 energies,
    # by 5.3 % on average and 12.7 % at most (210 eV), within 1.10 u_c.
    relative = difference / bizau.scaled_values()[theirs]
    assert np.count_nonzero(relative > 0) == 62
    assert relative.mean() == pytest.approx(0.053, abs=0.0005)
    assert relative.max() == pytest.approx(0.127, abs=0.0005)
    assert np.max(np.abs(difference) / combined) == pytest.approx(1.10, abs=0.005)


def test_the_total_against_chan_reproduces_the_registers_numbers():
    # TC-1178 (reported, no tolerance claimed: chan_1992_neon states no uncertainty):
    # at the 53 energies the two tables share, 30 to 250 eV, the averaged total lies
    # above Chan et al.'s dipole (e,e) df/dE times 109.761 Mb eV by 7.9 % on average,
    # 16.0 % at most (110 eV). The abs= floors are the rounding of those printed
    # numbers.
    ours = dataset("wuilleumier_1979/ne_total")
    chan = dataset("chan_1992_neon/continuum_Ne")
    common = np.isin(ours.abscissa_values(), chan.abscissa_values())
    theirs = np.isin(chan.abscissa_values(), ours.abscissa_values())
    sigma = chan.scaled_values()[theirs] * MB_PER_INVERSE_EV
    relative = ours.scaled_values()[common] / sigma - 1
    assert common.sum() == 53
    assert relative.mean() == pytest.approx(0.079, abs=0.0005)
    assert relative.max() == pytest.approx(0.160, abs=0.0005)
    assert ours.abscissa_values()[common][np.argmax(relative)] == 110
