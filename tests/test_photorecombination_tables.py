# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The calculated photorecombination tables and the gate (OEP 12, phase 2).

The tables of ``data/gas/models/photorecombination/`` are written by
``tools/photorecombination/build.py``: one-electron radial dipoles and phase shifts in
Tong and Lin's potentials (He, Ne, Ar) and Muller's (Ar), status ``comparison``. These
tests check what each table records against the curated data it rests on (V6, V7), the
printed numbers of argon in Muller's potential (V14) and of Tong and Lin's (V8), the
shipped grid against the solver at its midpoints (V15), the refusals (V16), and, on a
table built here from helium's measured cross-section and the comparison phase and
returned by no call, V9, V12 and V19. The full reproduction of a table and of every
midpoint are in the fits lane.
"""

import dataclasses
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
    BOHR_RADIUS,
    E_CHARGE,
    HBAR,
    M_E,
)
from optmat.exceptions import ArgumentError, DataError, UnavailableModelError
from optmat.gas import photorecombination as pr
from optmat.gas.gases import Gas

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


# -- V16: what amplitudes serves and refuses --------------------------------------


@pytest.mark.parametrize(("gas", "potential"), TABLES)
def test_v16_each_named_potential_returns_its_own_table(gas, potential):
    table = _table(gas, potential)
    record = _record(gas, potential)
    assert table.potential == potential
    assert table.identity.status == "comparison"
    assert table.identity.name == (
        f"photorecombination/{gas}/{record['subshell']}/{potential}"
    )
    assert set(table.identity.sources) == {potential, "nist_asd_2026"}
    # The measured threshold (NIST's first ionisation energy), not the eigenvalue.
    measured = dataset(f"nist_asd_2026/ie_{gas}_I").scaled_values()[0]
    assert table.threshold == pytest.approx(measured * E_CHARGE, rel=1e-15, abs=0)
    assert table.eigenvalue == pytest.approx(
        record["eigenvalue"] * AU_ENERGY, rel=1e-15, abs=0
    )
    assert table.electrons == {"He": 2, "Ne": 6, "Ar": 6}[gas]
    assert table.gaps == ()
    # The identity records the gate of every partial wave and the solver.
    assert tuple(g.wave for g in table.gate) == table.partial_waves
    assert "tools/photorecombination/solver.py version 1" in table.solver
    assert pr.amplitudes(gas, source="calculated", potential=potential) is table


def test_v16_helium_has_no_recommended_table_and_names_the_comparison():
    with pytest.raises(UnavailableModelError) as refused:
        pr.amplitudes("He")
    reason = str(refused.value)
    # Section 6: the failed gate, by 0.138 rad against 0.05 rad, and the call.
    assert "fails the gate on the threshold phase, by 0.138 rad against 0.05 rad" in (
        reason
    )
    assert 'amplitudes("He", source="calculated", potential="tong_2005")' in reason
    # One potential: it may be omitted.
    omitted = pr.amplitudes("He", source="calculated")
    assert isinstance(omitted, pr.CalculatedTable)
    assert omitted.potential == "tong_2005"


@pytest.mark.parametrize("gas", ["Ne", "Ar"])
def test_v16_neon_and_argon_name_their_comparison_tables(gas):
    with pytest.raises(UnavailableModelError, match="no measured asymmetry") as refused:
        pr.amplitudes(gas)
    for potential in pr._potentials(Gas(gas)):
        call = f'amplitudes("{gas}", source="calculated", potential="{potential}")'
        assert call in str(refused.value)


def test_v16_argon_without_a_potential_lists_the_two():
    with pytest.raises(ArgumentError, match=r"\['tong_2005', 'muller_1999'\]"):
        pr.amplitudes("Ar", source="calculated")


@pytest.mark.parametrize(
    ("gas", "potential", "match"),
    [
        ("Ar", "higuet_2011", "potential='muller_1999'"),
        ("Ar", "nobody_2000", r"its potentials are \['tong_2005', 'muller_1999'\]$"),
        ("He", "muller_1999", r"its potentials are \['tong_2005'\]$"),
        ("Kr", "tong_2005", "built for He, Ne and Ar"),
        ("Xe", None, "built for He, Ne and Ar"),
    ],
)
def test_v16_a_potential_the_gas_does_not_have_is_refused(gas, potential, match):
    with pytest.raises(UnavailableModelError, match=match):
        pr.amplitudes(gas, source="calculated", potential=potential)


def test_a_missing_or_foreign_record_is_a_data_error(tmp_path, monkeypatch):
    monkeypatch.setattr(pr, "_CALCULATED_DIRECTORY", tmp_path)
    pr._calculated_table.cache_clear()
    try:
        with pytest.raises(DataError, match="missing"):
            pr._calculated_table(Gas.He, "tong_2005")
        record = _record("Ar", "tong_2005")
        (tmp_path / "He_tong_2005.json").write_text(
            json.dumps(record), encoding="utf-8"
        )
        with pytest.raises(DataError, match="another table"):
            pr._calculated_table(Gas.He, "tong_2005")
    finally:
        pr._calculated_table.cache_clear()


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
    # both (the phase report, TC-1194).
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
    # The finding of phase 2 (TC-1190): 15.819966 eV against the (2J+1)-weighted mean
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


# -- the reproduction of a stored table (fits lane) --------------------------------


def _same(fresh, stored, path="record"):
    # Platforms differ in the last bits of libm and of mpmath's floats: numbers to
    # 1e-9 relative (the solution itself is converged to 1e-8, V6 above), a stored
    # zero stays zero, everything else exactly.
    if isinstance(stored, float) or isinstance(fresh, float):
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


# -- table E, built here: V9, V12, V19 ---------------------------------------------

_LAST_SMOOTH_EV = 59.0
_FIRST_RESONANCE_EV = 60.15
_GAP_REASON = "no sample between the last smooth point and the first resonance"


@dataclasses.dataclass(frozen=True, eq=False)
class _TableE(pr.PartialWaveTable):
    """Helium's measured modulus with the comparison phase: a test object only.

    The modulus is sqrt(sigma(1 + beta)/(16 pi^3 g alpha omega k)) with beta = 2, the
    cross-section interpolated linearly in the logarithms of cross-section and photon
    energy (section 5); the phase that of table A at the same electron energy. Stored
    as an s-wave radial dipole R_1 = [3 sigma / (8 pi^2 alpha omega)]^(1/2) (section
    4.4 with N = 2) and table A's delta_1.
    """

    log_energy: np.ndarray = dataclasses.field(default_factory=lambda: np.zeros(2))
    log_sigma: np.ndarray = dataclasses.field(default_factory=lambda: np.zeros(2))
    phase_table: pr.CalculatedTable | None = None
    end_au: float = 0.0

    def _sigma_au(self, energy: np.ndarray) -> np.ndarray:
        omega = energy + self.threshold_au
        return np.exp(np.interp(np.log(omega), self.log_energy, self.log_sigma))

    def _pieces_au(self, energy):
        assert self.phase_table is not None
        omega = energy + self.threshold_au
        radial = np.sqrt(
            3 * self._sigma_au(energy) / (8 * math.pi**2 * pr.ALPHA * omega)
        )
        (shift,) = [self.phase_table._pieces_au(energy)[1][1]]
        return {1: (radial, shift)}

    def _energy_range_au(self):
        return float(self.energies[0]), self.end_au

    def _amplitude_gaps_au(self):
        last = float(self.energies[-1])
        return ((last, self.end_au, _GAP_REASON),) if self.end_au > last else ()


def _table_e(points: list[tuple[float, float]]) -> _TableE:
    """Table E from (photon eV, sigma Mb) samples: those below the first resonance."""
    phase = _table("He", "tong_2005")
    threshold = phase.threshold_au
    kept = [(e, s) for e, s in points if threshold / EV < e < _FIRST_RESONANCE_EV]
    photon = np.array([e for e, _ in kept]) * EV
    sigma = np.array([s for _, s in kept]) * 1e-22 / BOHR_RADIUS**2  # Mb to bohr^2
    energies = photon - threshold
    radial = np.sqrt(3 * sigma / (8 * math.pi**2 * pr.ALPHA * photon))
    return _TableE(
        material="He",
        subshell="1s",
        electrons=2,
        charge=1,
        threshold_au=threshold,
        energies=energies,
        radial_dipoles={1: radial},
        phase_shifts={1: phase._pieces_au(energies)[1][1]},
        potential="table E (test)",
        log_energy=np.log(photon),
        log_sigma=np.log(sigma),
        phase_table=phase,
        end_au=_FIRST_RESONANCE_EV * EV - threshold,
    )


def _samson() -> list[tuple[float, float]]:
    d = dataset("samson_1994/measured")
    return [
        (float(e), float(s))
        for e, s in zip(d.abscissae, d.scaled_values(), strict=True)
    ]


def test_v9_table_e_modulus_and_phase():
    table = _table_e(_samson())
    photon_ev = np.array([25.0, 30.5, 40.0, 58.9])
    omega = photon_ev * EV * AU_ANGULAR_FREQUENCY
    sigma = table.cross_section(omega)
    beta = table.asymmetry_parameter(omega)
    assert np.all(beta == 2.0)
    # The modulus returns sigma(1 + beta) of the inputs (rounding: 1e-12).
    d = table.amplitude(omega)
    k = table.wavevector(omega)
    left = 16 * math.pi**3 * table.occupancy * pr.ALPHA * M_E * omega * k
    left *= np.abs(d) ** 2 / HBAR
    assert left == pytest.approx(sigma * (1 + beta), rel=1e-12, abs=0)
    au = table._sigma_au(photon_ev * EV - table.threshold_au)
    assert table.cross_section_au(photon_ev * EV) == pytest.approx(au, rel=1e-12, abs=0)
    # The phase is table A's at the same electron energy, to rounding.
    comparison = _table("He", "tong_2005")
    assert table.phase(omega) == pytest.approx(comparison.phase(omega), abs=1e-12)


def test_v19_helium_modulus_at_58_9_ev_and_the_window_point():
    points = _samson()
    with_window = _table_e(points)
    without = _table_e([(e, s) for e, s in points if e != 60.19])
    omega = 58.9 * EV * AU_ANGULAR_FREQUENCY
    # The log-log interpolation of the samples at 58 and 59 eV.
    s58, s59 = (s for e, s in points if e in (58.0, 59.0))
    expected = math.exp(
        math.log(s58)
        + (math.log(58.9) - math.log(58.0))
        / (math.log(59.0) - math.log(58.0))
        * (math.log(s59) - math.log(s58))
    )
    sigma = float(with_window.cross_section(omega)) / 1e-22  # Mb
    assert sigma == pytest.approx(expected, rel=1e-12, abs=0)
    # The same whether or not the window point is in the dataset: exactly.
    assert with_window.amplitude(omega) == without.amplitude(omega)
    # Between 59 and 60.15 eV: refused with the reason of section 5.
    with pytest.raises(UnavailableModelError, match=_GAP_REASON):
        with_window.amplitude(59.5 * EV * AU_ANGULAR_FREQUENCY)


def test_v12_the_modulus_uncertainty_against_a_monte_carlo():
    # |D| goes as sqrt(sigma (1 + beta)); with beta = 2 exact for an s shell its
    # relative uncertainty is half sigma's (1.5 % at 50 eV, samson_1994's statement).
    # A Monte Carlo of sigma with that relative sigma: the sampling error of the
    # standard deviation of 20000 samples is 1/sqrt(2 x 20000) = 0.5 % of it, so 3 %
    # (six of those) of the stated value.
    d = dataset("samson_1994/measured")
    relative = float(d.standard_uncertainty()[list(d.abscissae).index("50")]) / float(
        d.scaled_values()[list(d.abscissae).index("50")]
    )
    assert relative == pytest.approx(0.015, abs=1e-12)
    table = _table_e(_samson())
    omega = 50.0 * EV * AU_ANGULAR_FREQUENCY
    modulus = float(np.abs(table.amplitude(omega)))
    rng = np.random.default_rng(12)
    samples = modulus * np.sqrt(1 + relative * rng.standard_normal(20000))
    stated = relative / 2
    assert np.std(samples) / modulus == pytest.approx(stated, rel=0.03, abs=0)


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
