# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The calculated photorecombination tables and the gate (OEP 12, phase 2).

The tables of ``data/gas/models/photorecombination/`` are written by
``tools/photorecombination/build.py``: one-electron radial dipoles and phase shifts in
Tong and Lin's potentials (He, Ne, Ar) and Muller's (Ar), status ``comparison``. These
tests check what each table records against the curated data it rests on (V6, V7), the
printed numbers of argon in Muller's potential (V14) and of Tong and Lin's (V8), the
shipped grid against the solver at its midpoints (V15), and the sign and branch of each
threshold phase against the potential's own bound states (Seaton's relation). The full
reproduction of a table, every midpoint and Seaton's relation are in the fits lane. The
refusals (V16), which need only the package, are in
``tests/test_photorecombination_refusals.py``.

Three groups here are regression checks of stored numbers against the code that wrote
them, not independent verification: the stored gate recomputed with ``build.gate``, the
stored length-velocity agreement and convergence (V6), and the numbers the manual
prints. The independent checks are the solver's hydrogen tests
(``tests/test_photorecombination_solver.py``), V14, V8, V15 and Seaton's relation.
"""

import importlib.util
import json
import math
import sys
from pathlib import Path
from types import ModuleType

import numpy as np
import pytest

from optmat._catalogue import dataset
from optmat.constants import (
    AU_ANGULAR_FREQUENCY,
    AU_ENERGY,
    E_CHARGE,
)
from optmat.gas import photorecombination as pr

_TOOLS = Path(__file__).resolve().parents[1] / "tools" / "photorecombination"
EV = E_CHARGE / AU_ENERGY  # hartree per eV
TABLES = [
    ("He", "tong_2005"),
    ("Ne", "tong_2005"),
    ("Ar", "tong_2005"),
    ("Ar", "muller_1999"),
]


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


build = _load("build")
solver = build.solver


def _table(gas: str, potential: str) -> pr.CalculatedTable:
    table = pr.amplitudes(gas, source="calculated", potential=potential)
    assert isinstance(table, pr.CalculatedTable)
    return table


def _record(gas: str, potential: str) -> dict:
    path = build.OUTPUT / f"{gas}_{potential}.json"
    return json.loads(path.read_text(encoding="utf-8"))


# -- V7: the gate on the threshold phase -------------------------------------------


@pytest.mark.parametrize(("gas", "potential"), TABLES)
def test_v7_the_stored_gate_follows_from_the_curated_levels(gas, potential):
    # The gate is recomputed from the NIST levels of nist_asd_2026, the reduced-mass
    # Rydberg constant and the stored threshold phase: the same numbers to rounding.
    table = _table(gas, potential)
    tolerance = build.configuration()["gate"]["tolerance"]
    for result in table.gate:
        fresh = build.gate(gas, result.wave, result.threshold_phase, tolerance)
        assert fresh["levels"] == list(result.levels)
        assert fresh["passed"] is result.passed
        for name in ("defect", "measured_phase", "scatter", "distance", "tolerance"):
            assert fresh[name] == pytest.approx(
                getattr(result, name), rel=1e-12, abs=1e-15
            )
        # The threshold phase is the first point of the stored phase shift.
        assert result.threshold_phase == table.phase_shifts[result.wave][0]
        assert 0 <= result.measured_phase < math.pi
        assert result.distance <= math.pi / 2


def test_v7_the_results():
    # OEP 12, section 7 and Part III: helium's phase misses its defect by 0.138 rad
    # (rounded as printed) against 0.05 rad; argon in Muller's potential passes for
    # both waves; Tong and Lin's argon fails for s and passes for d; neon fails for
    # both (the phase report, TC-1126).
    def verdicts(gas, potential):
        return {g.wave: g.passed for g in _table(gas, potential).gate}

    (helium,) = _table("He", "tong_2005").gate
    assert round(helium.distance, 3) == 0.138
    assert helium.tolerance == 0.05  # one level: no scatter
    assert verdicts("He", "tong_2005") == {1: False}
    assert verdicts("Ar", "muller_1999") == {0: True, 2: True}
    assert verdicts("Ar", "tong_2005") == {0: False, 2: True}
    assert verdicts("Ne", "tong_2005") == {0: False, 2: False}
    assert _table("Ar", "muller_1999").gate_passed
    assert not _table("Ar", "tong_2005").gate_passed


def test_v7_helium_defect_is_the_series_limit():
    # The defect of 1s35p 1P against its limit: -0.01214 to four figures (section 5
    # prints -0.01207 at n = 10 and -0.01212 at n = 20, approaching the limit).
    (helium,) = _table("He", "tong_2005").gate
    assert helium.defect == pytest.approx(-0.012136, abs=5e-7)


@pytest.mark.parametrize(("gas", "potential"), TABLES)
def test_v7_the_eigenvalue_and_the_stated_binding_energy_are_recorded(gas, potential):
    # Reported, not gated: the record carries the potential's eigenvalue and the
    # binding energy its source states (Tong and Lin's Table 2; for Muller's, the
    # configuration average of argon's two thresholds that the paper says it
    # reproduces).
    record = _record(gas, potential)
    assert record["stated_binding_ev"] == pytest.approx(
        build.stated_binding_ev(gas, potential), rel=1e-15, abs=0
    )
    assert record["eigenvalue_ev"] == pytest.approx(
        record["eigenvalue"] / EV, rel=1e-15, abs=0
    )


def test_v7_muller_binds_argon_at_the_configuration_average():
    # The finding of phase 2 (TC-1122): 15.819966 eV against the (2J+1)-weighted mean
    # 15.8188 eV of the two thresholds, not the 2P3/2 threshold 15.7596 eV. The
    # eigenvalue reproduces Part III's 15.820 eV to its printed digit.
    record = _record("Ar", "muller_1999")
    assert record["eigenvalue_ev"] == pytest.approx(15.820, abs=5e-4)
    assert record["stated_binding_ev"] == pytest.approx(15.8188, abs=5e-5)
    assert abs(record["eigenvalue_ev"] - record["stated_binding_ev"]) < 0.002


# -- V6 and the convergence the build recorded ------------------------------------


@pytest.mark.parametrize(("gas", "potential"), TABLES)
def test_v6_length_and_velocity_forms_and_the_convergence(gas, potential):
    record = _record(gas, potential)
    # V6: 1e-4 relative (of each wave's largest |R|), with the photon energy formed
    # from the potential's own eigenvalue.
    assert max(record["velocity_form"].values()) < 1e-4
    # Against half the step and another matching radius: V15 asks 1e-3 of the
    # interpolation, so the solution itself must sit far below it; 1e-6 is three
    # orders below (the records hold 1e-10 to 1e-8).
    check = record["convergence"]
    assert max(check["radial_dipoles"].values()) < 1e-6
    assert max(check["phase_shifts"].values()) < 1e-6
    assert check["eigenvalue"] < 1e-8


# -- V14: argon in Muller's potential against Higuet et al. ------------------------


def _fine(table: pr.CalculatedTable, low_ev: float, high_ev: float):
    energy = np.linspace(low_ev, high_ev, 20001) * EV  # electron energy, hartree
    omega = (energy + table.threshold_au) * AU_ANGULAR_FREQUENCY
    return energy, omega


def test_v14_argon_in_mullers_potential_reproduces_the_printed_energies():
    table = _table("Ar", "muller_1999")
    energy, omega = _fine(table, 20.0, 45.0)
    r2 = table.radial_dipole_au(2, energy + table.threshold_au)
    (zero,) = np.nonzero(np.diff(np.sign(r2)))[0]
    # The zero of R_2 against the printed 30.6 eV: 0.1 eV, one unit of the digit.
    assert energy[zero] / EV == pytest.approx(30.6, abs=0.1)
    # The minima of sigma and of |D|^2 against 50.1 and 51.6 eV less 15.7 eV, the
    # offset of the paper's own pair (30.6 and 46.3 eV): 0.15 eV (section 8).
    sigma = table.cross_section(omega)
    modulus = np.abs(table.amplitude(omega)) ** 2
    assert energy[np.argmin(sigma)] / EV == pytest.approx(50.1 - 15.7, abs=0.15)
    assert energy[np.argmin(modulus)] / EV == pytest.approx(51.6 - 15.7, abs=0.15)


def test_v18_v14_the_sign_and_size_of_r0_in_mullers_potential():
    # Section 4.2: R_0 < 0 in the conventions C1 and C2 (Higuet et al. print the
    # integral positive in theirs). Part III's solution: -0.33, -0.23, -0.17 at 20,
    # 30 and 40 eV, to the printed digit (half a unit, 0.005).
    table = _table("Ar", "muller_1999")
    energy = np.array([20.0, 30.0, 40.0]) * EV
    r0 = table.radial_dipole_au(0, energy + table.threshold_au)
    assert r0 == pytest.approx([-0.33, -0.23, -0.17], abs=0.005)
    assert np.all(table.radial_dipoles[0] < 0)


def test_v8_the_argon_minimum_in_tong_and_lins_potential():
    # Le et al. (le_2009 is not a source record; the paper is cited in OEP 12 [8]):
    # the differential photorecombination cross-section on the axis in Tong and Lin's
    # potential 'shows a Cooper minimum near 42 eV' (photon energy): within 1 eV.
    table = _table("Ar", "tong_2005")
    energy, omega = _fine(table, 15.0, 40.0)
    modulus = np.abs(table.amplitude(omega)) ** 2
    photon = (energy[np.argmin(modulus)] + table.threshold_au) / EV
    assert photon == pytest.approx(42.0, abs=1.0)


# -- V15: the shipped grid at its midpoints -----------------------------------------


def _midpoints(gas: str, potential: str, k: np.ndarray):
    # The solver on the stored grid's own radial settings at wavenumbers k.
    settings = build.configuration()["solver"]
    grid = solver.Grid(settings["step"], settings["extent"], settings["matching"])
    return build.solve(gas, potential, grid, k)


def _assert_midpoints(gas: str, potential: str, k: np.ndarray) -> None:
    table = _table(gas, potential)
    fresh = _midpoints(gas, potential, k)
    energy = k**2 / 2
    omega = (energy + table.threshold_au) * AU_ANGULAR_FREQUENCY
    pieces = table._pieces_au(energy)
    exact = {}
    for wave, piece in fresh["waves"].items():
        radial, shift = pieces[wave]
        scale = float(np.max(np.abs(table.radial_dipoles[wave])))
        # 1e-3 relative (section 8), of the wave's largest |R| where R itself passes
        # through zero; 1e-3 rad in the phase shift.
        assert radial == pytest.approx(piece.length, rel=1e-3, abs=1e-3 * scale)
        assert shift == pytest.approx(piece.phase_shift, rel=0, abs=1e-3)
        exact[wave] = (piece.length, piece.phase_shift)
    reference = table._bracket(energy, exact)
    interpolated = table._bracket(energy, pieces)
    # The assembled modulus and phase, from the same pieces: 1e-3 relative, 1e-3 rad.
    assert np.abs(interpolated) == pytest.approx(
        np.abs(reference), rel=1e-3, abs=1e-3 * float(np.max(np.abs(reference)))
    )
    step = np.angle(interpolated / reference)
    assert np.all(np.abs(step) < 1e-3)
    assert np.all(np.isfinite(table.phase(omega)))


def test_v15_argon_midpoints_through_the_cooper_minimum():
    # Six midpoints of the k grid from near threshold through the zero of R_2 and the
    # minima (electron energies 0.03 to 50 eV) in Muller's potential; every midpoint
    # in the fits lane.
    k = (np.array([2, 60, 120, 150, 165, 190]) + 0.5) * 0.01
    _assert_midpoints("Ar", "muller_1999", k)


@pytest.mark.fits
@pytest.mark.parametrize(("gas", "potential"), TABLES)
def test_v15_every_midpoint_to_the_cooper_minimum(gas, potential):
    # Every midpoint from threshold to k = 2.2 (66 eV, past argon's minima).
    k = (np.arange(220) + 0.5) * 0.01
    _assert_midpoints(gas, potential, k)


@pytest.mark.parametrize(("gas", "potential"), TABLES)
def test_v15_the_phase_shifts_and_phase_are_continuous(gas, potential):
    # delta and the assembled phase continuous, with no step of 2 pi: between
    # neighbouring grid points a step of a few hundredths of a radian at most here
    # (0.5 rad would already be a resolution failure; the largest is 0.09).
    table = _table(gas, potential)
    for wave in table.partial_waves:
        assert np.max(np.abs(np.diff(table.phase_shifts[wave]))) < 0.5
    phase, alive, resolved = table._phase_grid
    assert np.all(alive) and np.all(resolved)
    assert np.max(np.abs(np.diff(phase))) < 0.5


# -- Seaton's relation: the threshold phase against the potential's own bound states --

# (gas, potential, wave, two principal quantum numbers of its Rydberg series)
SEATON = [
    ("He", "tong_2005", 1, (5, 7)),
    ("Ne", "tong_2005", 0, (5, 7)),
    ("Ne", "tong_2005", 2, (5, 7)),
    ("Ar", "tong_2005", 0, (5, 7)),
    ("Ar", "tong_2005", 2, (5, 7)),
    ("Ar", "muller_1999", 0, (5, 7)),
    ("Ar", "muller_1999", 2, (5, 7)),
]


def _fraction(x: float) -> float:
    """Return x modulo 1 in [-1/2, 1/2): a defect or delta/pi known modulo one."""
    return (x + 0.5) % 1.0 - 0.5


@pytest.mark.fits
@pytest.mark.parametrize(("gas", "potential", "wave", "levels"), SEATON)
def test_seaton_the_threshold_phase_continues_the_potentials_own_series(
    gas, potential, wave, levels
):
    # Seaton's theorem: in a potential that is Coulombic beyond a short-range core,
    # the quantum defect mu(E) of the bound states, E = -1/(2 (n - mu)^2), continues
    # analytically into the threshold phase shift, delta(0) = pi mu(0), modulo pi.
    # This checks the sign and branch of every stored threshold phase against bound
    # eigenvalues found by node counting, which share no matching code with the
    # continuum. mu(E) is extrapolated linearly in E from two states of the
    # potential's own series to E = 0.
    #
    # The tolerance is the residual energy dependence the linear extrapolation leaves:
    # the next term of mu(E), relative to the linear correction it follows, is of
    # order E_5 over the core's energy scale (0.02-0.06 hartree against a hartree),
    # so a quarter of the linear correction at the higher state bounds it; 2e-4
    # covers the solver's own accuracy on this grid (the defects agree with a grid
    # of half the step to 1e-4). A phase of the wrong sign, or off by pi/2, misses by
    # 0.1 to 0.5.
    pot = build.potential(gas, potential)
    grid = solver.Grid(4e-3, 400.0, 390.0)
    defects, energies = [], []
    for n in levels:
        energy = solver.bound_state(pot, n, wave, grid).energy
        energies.append(energy)
        defects.append(n - 1 / math.sqrt(-2 * energy))
    (e1, e2), (m1, m2) = energies, (_fraction(defects[0]), _fraction(defects[1]))
    extrapolated = m2 - e2 * (m1 - m2) / (e1 - e2)
    threshold = _fraction(_table(gas, potential).phase_shifts[wave][0] / math.pi)
    correction = abs(extrapolated - m2)
    assert abs(_fraction(extrapolated - threshold)) <= 0.25 * correction + 2e-4
    # The series approaches the threshold phase from the side the extrapolation says.
    assert abs(_fraction(m2 - threshold)) <= abs(_fraction(m1 - threshold)) + 2e-4


# -- the reproduction of a stored table (fits lane) --------------------------------


_RESIDUALS = (
    "record.convergence.eigenvalue",
    "record.convergence.phase_shifts",
    "record.convergence.radial_dipoles",
    "record.velocity_form",
    "record.eigenvalue_kink",
)
"""The stored differences between two solutions of the same quantity."""


def _same(fresh, stored, path="record"):
    # Platforms differ in the last bits of libm and of mpmath's floats: numbers to
    # 1e-9 relative (the solution itself is converged to 1e-8, V6 above), a stored
    # zero stays zero, everything else exactly.
    if isinstance(stored, float) and path.startswith(_RESIDUALS):
        # A residual is the difference of two order-one numbers that agree to 1e-8 or
        # better (two grids, two forms of the dipole), so the platform's rounding of
        # those numbers, about 1e-15, is 1e-5 of the residual: on Linux the stored
        # 2.8470e-10 comes back 2.8470e-10 with its sixth digit changed. It is held
        # absolutely, to 1e-12: a thousand times that rounding, and 1e-4 of the
        # convergence the build must reach.
        assert abs(fresh - stored) <= 1e-12, path
    elif isinstance(stored, float) or isinstance(fresh, float):
        assert math.isclose(fresh, stored, rel_tol=1e-9, abs_tol=1e-15), path
    elif isinstance(stored, dict):
        assert fresh.keys() == stored.keys(), path
        for key in stored:
            _same(fresh[key], stored[key], f"{path}.{key}")
    elif isinstance(stored, list):
        assert len(fresh) == len(stored), path
        for i, (now, before) in enumerate(zip(fresh, stored, strict=True)):
            _same(now, before, f"{path}[{i}]")
    else:
        assert fresh == stored, path


@pytest.mark.fits
@pytest.mark.parametrize(("gas", "potential"), TABLES)
def test_the_stored_tables_are_reproduced(gas, potential):
    fresh = json.loads(build.dumps(build.build(gas, potential)))
    _same(fresh, _record(gas, potential))


def _samson() -> list[tuple[float, float]]:
    d = dataset("samson_1994/measured")
    return [
        (float(e), float(s))
        for e, s in zip(d.abscissae, d.scaled_values(), strict=True)
    ]


# -- the numbers the manual prints ---------------------------------------------------


def test_the_manual_prints_the_tables_numbers():
    page = (
        Path(__file__).resolve().parents[1] / "docs" / "photorecombination.md"
    ).read_text(encoding="utf-8")
    for gas, potential in TABLES:
        table = _table(gas, potential)
        row = next(
            line
            for line in page.splitlines()
            if line.startswith(f"| {gas} | `{potential}` |")
        )
        assert table.eigenvalue is not None
        assert (
            f"| {table.eigenvalue / E_CHARGE:.3f} | {table.threshold / E_CHARGE:.3f} |"
            in (row)
        )
        for result in table.gate:
            assert f"{result.distance:.3f}" in row
            assert f"{result.tolerance:.3f}" in row
    muller = _table("Ar", "muller_1999")
    energy, omega = _fine(muller, 20.0, 45.0)
    r2 = muller.radial_dipole_au(2, energy + muller.threshold_au)
    (zero,) = np.nonzero(np.diff(np.sign(r2)))[0]
    sigma_min = energy[np.argmin(muller.cross_section(omega))] / EV
    modulus_min = energy[np.argmin(np.abs(muller.amplitude(omega)))] / EV
    assert f"zero of $R_2$ at {energy[zero] / EV:.2f} eV" in page
    assert f"minimum of $\\sigma$ at {sigma_min:.2f} eV" in page
    assert f"of $|D|^2$ on the axis at {modulus_min:.2f} eV" in page
    tong = _table("Ar", "tong_2005")
    energy, omega = _fine(tong, 15.0, 40.0)
    photon = (energy[np.argmin(np.abs(tong.amplitude(omega)))] + tong.threshold_au) / EV
    assert f"photon energy of {photon:.1f} eV" in page
    helium = _table("He", "tong_2005")
    measured = dict(_samson())
    for ev, word in ((25.0, "above"), (59.0, "below")):
        ratio = float(helium.cross_section(ev * EV * AU_ANGULAR_FREQUENCY)) / (
            measured[ev] * 1e-22
        )
        assert f"{abs(ratio - 1) * 100:.0f} %" in page
        assert (ratio > 1) == (word == "above")
