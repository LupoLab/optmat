# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The one-electron solver against known answers (OEP 12, phase 2: V1, V6).

``tools/photorecombination/solver.py`` is a development script, not part of the
package; it is loaded here by path. Before it is trusted with a gas it reproduces the
hydrogen atom: the 1s eigenvalue, the closed-form radial dipole and cross-section of
section 4.8 (phase 1's ``hydrogenic``) with no short-range phase shift, from threshold
to 1 keV (V1); the 2p state, whose two partial waves are integrated here against
mpmath's Coulomb functions; the length form against the velocity form (V6); and the
threshold limit of the Coulomb functions. Each comparison runs on a grid coarser than
the stored tables' (step 2e-3 bohr against 5e-4), so its tolerance bounds the stored
tables' error from above.
"""

import importlib.util
import math
import sys
from pathlib import Path
from types import ModuleType

import mpmath as mp
import numpy as np
import pytest

from optmat.gas import photorecombination as pr

_TOOLS = Path(__file__).resolve().parents[1] / "tools" / "photorecombination"


def _load(name: str) -> ModuleType:
    key = f"photorecombination_{name}"
    if key in sys.modules:
        return sys.modules[key]
    spec = importlib.util.spec_from_file_location(key, _TOOLS / f"{name}.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[key] = module
    spec.loader.exec_module(module)
    return module


solver = _load("solver")

# Step 2e-3 bohr, the edge at 60 bohr where exp(-60) is far below rounding for the 1s
# and 2p tails, the continuum matched at 50 bohr where a pure Coulomb potential has no
# short-range part at all.
GRID = solver.Grid(2e-3, 60.0, 50.0)
# Electron energies from threshold to 1 keV (V1), uniform in k.
K = np.sqrt(2 * np.array([0.0, 1e-3, 0.05, 0.5, 2.0, 8.0, 1000 / 27.211386245988]))


@pytest.fixture(scope="module")
def hydrogen():
    potential = solver.coulomb(1.0)
    bound = solver.bound_state(potential, 1, 0, GRID)
    return potential, bound, solver.continuum(potential, bound, 1, K, GRID)


def test_the_hydrogen_1s_eigenvalue(hydrogen):
    _, bound, _ = hydrogen
    # Numerov's error at h = 2e-3 is h^4/240 times the fourth derivative: ~1e-12; the
    # bisection stops at a few ulp. 1e-10 hartree bounds both.
    assert bound.energy == pytest.approx(-0.5, abs=1e-10)
    assert bound.kink < 1e-8  # the join of the two integrations, relative
    assert bound.orbital[-2] > 0  # C1: positive at large r


def test_v1_hydrogen_radial_dipole_phase_and_cross_section(hydrogen):
    # V1 against phase 1's closed form: 1e-4 relative in R_1 and sigma, 1e-4 rad in
    # delta_1 (section 8). The solver meets it by five orders at this grid.
    _, _, wave = hydrogen
    table = pr.hydrogenic()
    omega_au = table.threshold_au + K[1:] ** 2 / 2
    expected = table.radial_dipole_au(1, omega_au)
    assert wave.length[1:] == pytest.approx(expected, rel=1e-4, abs=0)
    assert np.all(np.abs(wave.phase_shift) < 1e-4)
    sigma = 4 * math.pi**2 * pr.ALPHA * omega_au / 3 * wave.length[1:] ** 2
    assert sigma == pytest.approx(table.cross_section_au(omega_au), rel=1e-4, abs=0)
    # At threshold, the closed form's finite limit, taken 1e-9 relative above it.
    near = table.threshold_au * (1 + 1e-9)
    assert wave.length[0] == pytest.approx(
        float(table.radial_dipole_au(1, near)), rel=1e-4, abs=0
    )


def test_v1_the_wronskian_of_the_coulomb_functions(hydrogen):
    _, _, wave = hydrogen
    # W(F^, G^) = -2/pi for energy-normalised functions, at every k including 0;
    # mpmath at 20 digits and scipy's Bessel functions give it to rounding.
    assert wave.wronskian == pytest.approx(-2 / math.pi, rel=1e-12, abs=1e-14)


def test_v6_hydrogen_length_and_velocity_forms(hydrogen):
    # V6: 1e-4 relative, with the photon energy from the potential's own eigenvalue.
    _, bound, wave = hydrogen
    omega = K**2 / 2 - bound.energy
    assert -wave.velocity / omega == pytest.approx(wave.length, rel=1e-4, abs=1e-12)


def test_the_coulomb_functions_at_threshold_are_the_limit():
    # F^ and G^ tend to sqrt(2r) J_{2l+1}(sqrt(8Zr)) and -sqrt(2r) Y_{2l+1} as k -> 0,
    # with a difference of order k^2: ten times smaller k, a hundred times closer.
    for wave in (0, 1, 2):
        limit = np.array(solver.coulomb_functions(wave, 1.0, 0.0, 30.0))
        far = np.array(solver.coulomb_functions(wave, 1.0, 1e-3, 30.0)) / limit - 1
        near = np.array(solver.coulomb_functions(wave, 1.0, 1e-4, 30.0)) / limit - 1
        # At k = 1e-4 and r = 30 bohr the difference is below 1e-5 for l <= 2.
        assert np.all(np.abs(near) < 1e-5)
        # The ratio of the two is 100 to O(k^2) itself (1 %).
        assert far / near == pytest.approx(100.0, rel=0.01, abs=0)


def _p2p(r: np.ndarray) -> np.ndarray:
    """Hydrogen 2p radial function r^2 exp(-r/2) / (2 sqrt 6): C1, positive."""
    return r**2 * np.exp(-r / 2) / (2 * math.sqrt(6))


@pytest.mark.parametrize("k", [0.3, 1.0, 2.5])
def test_hydrogen_2p_both_waves_against_quadrature(k):
    # The 2p bound state and its s and d radial dipoles against an independent
    # quadrature of the closed-form orbital against mpmath's Coulomb functions
    # (C2: energy-normalised, positive at the origin), with no phase shift. 600
    # Gauss-Legendre nodes on [0, 80] bohr converge the integral (exp(-40) is far
    # below rounding) to ~1e-12; the solver at h = 2e-3 is good to ~1e-9; 1e-6 is the
    # tolerance of V13 for the same quantities.
    # The 2p tail falls as exp(-r/2), so the grid reaches 80 bohr and the continuum
    # is matched at 76: the radial dipoles are integrated to the matching radius, and
    # r^3 exp(-38) is far below rounding there.
    grid = solver.Grid(2e-3, 80.0, 76.0)
    potential = solver.coulomb(1.0)
    bound = solver.bound_state(potential, 2, 1, grid)
    assert bound.energy == pytest.approx(-0.125, abs=1e-10)
    radii = grid.radii
    assert bound.orbital[: len(radii)] == pytest.approx(_p2p(radii), abs=1e-7)
    x, w = np.polynomial.legendre.leggauss(600)
    r, w = (x + 1) * 40, w * 40
    for wave in (0, 2):
        piece = solver.continuum(potential, bound, wave, np.array([k]), grid)
        with mp.workdps(20):
            values = [float(mp.coulombf(wave, -1 / k, k * float(t))) for t in r]
        expected = math.sqrt(2 / (math.pi * k)) * float(
            np.sum(w * _p2p(r) * r * np.array(values))
        )
        assert piece.length[0] == pytest.approx(expected, rel=1e-6, abs=1e-12)
        assert abs(piece.phase_shift[0]) < 1e-6


def test_the_potentials_have_their_charges_and_series():
    # Tong and Lin's form, Eq. (4) of tong_2005, and Muller's, Eq. (1) of muller_1999
    # after its sign correction: r V(r) -> -Z at the origin and -Z_c far out, and
    # V(r) + Z/r -> V0, the constant of the regular series, at the origin.
    tong = solver.tong_lin(1.0, [5.4, 1.0, 0.0, 1.0, 11.6, 3.682], name="x")
    muller = solver.muller(5.4, 1.0, 3.682, 18.0, name="y")
    for potential in (tong, muller):
        assert potential.nuclear_charge == pytest.approx(18.0, abs=1e-12)
        assert potential.residual_charge == 1.0
        small, large = np.array([1e-7]), np.array([200.0])
        assert float(small[0] * potential(small)[0]) == pytest.approx(-18.0, abs=1e-5)
        assert float(large[0] * potential(large)[0]) == pytest.approx(-1.0, abs=1e-12)
        # The series constant to O(r): 1e-7 bohr times the next coefficient (~100).
        assert float(potential(small)[0] + 18 / small[0]) == pytest.approx(
            potential.constant, abs=1e-4
        )
    # The two forms coincide when Tong and Lin's a_3 = 0, a_5 = Z - 1 - a_1.
    r = np.linspace(0.01, 20, 50)
    assert tong(r) == pytest.approx(muller(r), rel=1e-13, abs=1e-14)


def test_the_eigenvalues_of_a_potential_count_its_states():
    # Hydrogen's l = 0 eigenvalues are -1/(2 n^2) to the solver's accuracy.
    values = solver.eigenvalues(solver.coulomb(1.0), 0, (1, 2, 3), GRID)
    assert list(values.values()) == pytest.approx([-0.5, -0.125, -1 / 18], abs=1e-9)
