# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The recommended photorecombination tables: measured modulus, phase (OEP 12, phase 3).

Helium's recommended table (table E) takes its modulus from the measured cross-section
of samson_1994 and its phase from the published two-electron phase shift of
mcgreevy_1977. These tests check the gate on that phase at threshold (V7), the table
against its inputs (V9, V4), the modulus against a second measurement (V10), the stated
modulus uncertainty against a Monte Carlo (V12), the refusals (V16) and helium's
measured cross-section at the end of its interval (V19). The machinery of a ``p`` shell,
whose phase is a calculated table's, is checked here on synthetic inputs; argon's
table, which uses it, is tested in tests/test_photorecombination_argon.py.

Independent checks, recomputed here from the curated datasets without the module's
interpolation or arithmetic: the V9 phase (the Coulomb phase with mpmath), the V9
modulus (log-log interpolation written out), V10 (both comparisons), helium's V12 (draws
from samson_1994's stated uncertainty), V19 and the refusals. Regression checks, which
transcribe the module's own rule and so test its arithmetic rather than its choices:
the V7 distance, the sign-discrimination test (which calls ``_published_gate``), the
sign of the radial dipole and ``test_the_uncertainties_follow_section_4_10``.
"""

import dataclasses
import math

import mpmath as mp
import numpy as np
import pytest

from optmat._catalogue import dataset
from optmat.constants import (
    AU_ANGULAR_FREQUENCY,
    AU_ENERGY,
    BOHR_RADIUS,
    E_CHARGE,
    HBAR,
)
from optmat.datasets import Dataset
from optmat.exceptions import ArgumentError, DataError, UnavailableModelError
from optmat.gas import photorecombination as pr
from optmat.gas.gases import Gas

EV = E_CHARGE / AU_ENERGY
"""Hartree per eV."""
ROUNDING = 1e-12
"""Relative tolerance of a quantity the table forms from its inputs in a few floating
operations (exp, log, sqrt, interpolation): many orders above double rounding, many
below any physical difference."""


def _omega(ev):
    """Return photon energies in eV as angular frequencies, rad/s."""
    return np.asarray(ev, dtype=float) * E_CHARGE / HBAR


@pytest.fixture
def helium() -> pr.MeasuredTable:
    table = pr.amplitudes("He")
    assert isinstance(table, pr.MeasuredTable)
    return table


@pytest.fixture
def fresh_helium():
    """Clear the cached recommended table before and after a test that patches it."""
    pr._recommended_table.cache_clear()
    yield
    pr._recommended_table.cache_clear()


def _calculated_helium() -> pr.CalculatedTable:
    table = pr.amplitudes("He", source="calculated")
    assert isinstance(table, pr.CalculatedTable)
    return table


def _helium_entry() -> dict:
    entry = pr._recommended_configuration()["He"]
    assert isinstance(entry, dict)
    return entry


def _published() -> tuple[np.ndarray, np.ndarray]:
    """Return mcgreevy_1977's rows used, k <= 1.4: electron energy (hartree), delta."""
    rows = dataset("mcgreevy_1977/delta")
    k = rows.abscissa_values() * BOHR_RADIUS
    keep = k <= 1.4 + 1e-9  # the configuration's last row
    return k[keep] ** 2 / 2, rows.scaled_values()[keep]


# -- V7: the gate on the published phase -----------------------------------------------


def test_v7_the_published_phase_passes_the_gate(helium):
    energies, delta = _published()
    measured = _calculated_helium().gate[0]
    defect = measured.defect
    # The measured side is phase 2's (TC-1126): pi times the 1snp 1P defect.
    assert measured.measured_phase == pytest.approx(
        (math.pi * defect) % math.pi, rel=ROUNDING, abs=ROUNDING
    )
    # The extrapolation to threshold, linear in electron energy from the first two
    # rows, recomputed here, and the first row itself.
    slope = (delta[1] - delta[0]) / (energies[1] - energies[0])
    extrapolated = delta[0] - slope * energies[0]
    worst = max(abs(extrapolated - math.pi * defect), abs(delta[0] - math.pi * defect))
    (gate,) = helium.gate
    assert gate.threshold_phase == pytest.approx(
        extrapolated, rel=ROUNDING, abs=ROUNDING
    )
    assert gate.distance == pytest.approx(worst, rel=ROUNDING, abs=ROUNDING)
    assert gate.passed and helium.gate_passed
    # The gate is 0.05 rad plus the scatter, which is 0 for helium's single level.
    assert gate.tolerance == pytest.approx(0.05, rel=ROUNDING, abs=ROUNDING)
    assert gate.distance < 0.003
    assert gate.levels == measured.levels
    # The distance is the first row's here; recomputed from threshold_phase alone it
    # is smaller (0.0020 against 0.0026 rad), as ThresholdGate documents.
    alone = abs(gate.threshold_phase - math.pi * defect)
    assert alone < gate.distance
    assert gate.distance == pytest.approx(
        abs(delta[0] - math.pi * defect), rel=ROUNDING, abs=ROUNDING
    )


def test_v7_the_gate_tells_the_sign_convention_apart():
    # Read with the opposite sign, the published phase misses pi mu by about 0.08 rad:
    # the gate fails it, so the comparison at threshold fixes the sign (TC-1167).
    energies, delta = _published()
    measured = _calculated_helium().gate[0]
    flipped = pr._published_gate(energies, -delta, measured, 0.05)
    assert not flipped.passed
    assert flipped.distance > 0.07


def test_v7_a_failing_published_phase_gives_no_table(monkeypatch, fresh_helium):
    configuration = dict(pr._calculated_configuration())
    configuration["gate"] = {"tolerance": 0.001}
    monkeypatch.setattr(pr, "_calculated_configuration", lambda: configuration)
    with pytest.raises(UnavailableModelError) as refused:
        pr.amplitudes("He")
    assert (
        "the published phase mcgreevy_1977/delta fails the gate on the threshold "
        "phase, by 0.003 rad against 0.001 rad"
    ) in str(refused.value)


# -- V9 and V4: the table against its inputs -------------------------------------------


def _samson_log_log(ev: np.ndarray) -> np.ndarray:
    """Interpolate samson_1994 below 60 eV in log-log, written out, in Mb."""
    measured = dataset("samson_1994/measured")
    x = measured.abscissa_values()
    y = measured.scaled_values()
    below = x < 60.151  # sakamoto_2010's first 2snp resonance
    x, y = x[below], y[below]
    out = []
    for e in np.atleast_1d(ev):
        i = int(np.searchsorted(x, e, side="right")) - 1
        i = min(max(i, 0), len(x) - 2)
        t = (math.log(e) - math.log(x[i])) / (math.log(x[i + 1]) - math.log(x[i]))
        out.append(math.exp(math.log(y[i]) + t * (math.log(y[i + 1]) - math.log(y[i]))))
    return np.array(out)


def _samson_relative(ev: np.ndarray) -> np.ndarray:
    """Return samson_1994's stated relative uncertainty, linear in photon energy."""
    measured = dataset("samson_1994/measured")
    values = measured.scaled_values()
    relative = measured.standard_uncertainty() / values
    return np.interp(ev, measured.abscissa_values(), relative)


def test_helium_covers_the_published_phase_and_the_measurement(helium):
    energies, _ = _published()
    ((low, high),) = helium.intervals
    threshold_ev = float(dataset("nist_asd_2026/ie_He_I").scaled_values()[0])
    assert low / AU_ANGULAR_FREQUENCY / EV == pytest.approx(
        threshold_ev + energies[0] / EV, rel=ROUNDING, abs=ROUNDING
    )
    assert high / AU_ANGULAR_FREQUENCY / EV == pytest.approx(
        threshold_ev + energies[-1] / EV, rel=ROUNDING, abs=ROUNDING
    )
    # 25.13 to 51.25 eV, as the manual states.
    assert f"{low * HBAR / E_CHARGE:.2f} {high * HBAR / E_CHARGE:.2f}" == "25.13 51.25"
    assert helium.gaps == ()
    assert helium.identity.status == "provisional"
    assert "mcgreevy_1977" in helium.identity.status_reason
    assert helium.identity.name == "photorecombination/He/1s/recommended"
    assert helium.identity.sources == (
        "samson_1994",
        "sakamoto_2010",
        "mcgreevy_1977",
        "tong_2005",
        "nist_asd_2026",
    )
    assert (helium.subshell, helium.electrons, helium.partial_waves) == ("1s", 2, (1,))


@pytest.mark.parametrize("ev", [25.2, 26.0, 29.7, 37.31, 44.0, 51.2])
def test_v9_the_modulus_returns_the_measured_cross_section(helium, ev):
    omega = _omega(ev)
    sigma = _samson_log_log(np.array([ev]))[0] * 1e-22
    assert float(helium.cross_section(omega)) == pytest.approx(
        sigma, rel=ROUNDING, abs=0
    )
    assert float(helium.asymmetry_parameter(omega)) == 2.0
    # V4 in SI (OEP 12, 4.9): 16 pi^3 g alpha omega k |D|^2 = sigma (1 + beta), with
    # omega k |D|^2 in SI carrying m_e / hbar.
    from optmat.constants import M_E  # noqa: PLC0415

    d = complex(helium.amplitude(omega))
    k = float(helium.wavevector(omega))
    left = 16 * math.pi**3 * 2 * pr.ALPHA * M_E * float(omega) * k * abs(d) ** 2 / HBAR
    assert left == pytest.approx(sigma * 3, rel=ROUNDING, abs=0)


@pytest.mark.parametrize("ev", [25.2, 26.0, 29.7, 37.31, 44.0, 51.2])
def test_v9_the_phase_is_the_published_one(helium, ev):
    # arg D = sigma_1 + pi/2 + delta_1 (R_1 > 0), delta_1 linear in electron energy
    # between the published rows; sigma_1 = arg Gamma(2 - i/k) with mpmath.
    energies, delta = _published()
    energy = ev * EV - helium.threshold_au
    k = math.sqrt(2 * energy)
    coulomb = float(mp.im(mp.loggamma(2 - 1j / k)))
    expected = coulomb + math.pi / 2 + float(np.interp(energy, energies, delta))
    assert float(helium.phase(_omega(ev))) == pytest.approx(
        expected, rel=ROUNDING, abs=ROUNDING
    )
    d = complex(helium.amplitude(_omega(ev)))
    assert math.remainder(np.angle(d) - expected, 2 * math.pi) == pytest.approx(
        0, abs=ROUNDING
    )
    # Return along -z: the parity (-1)^(l+1) = -1 of an s shell.
    assert complex(helium.amplitude(_omega(ev), direction=-1)) == pytest.approx(
        -d, rel=ROUNDING, abs=0
    )
    assert float(helium.phase(_omega(ev), direction=-1)) == pytest.approx(
        expected + math.pi, rel=ROUNDING, abs=ROUNDING
    )


def test_the_sign_of_the_radial_dipole_is_the_calculations(helium):
    # A regression check of the pairing (TC-1168): R_1 of tong_2005's table is positive
    # on the range, and the published shift is on the same branch as that table's
    # (they differ by 0.14 to 0.16 rad, far from pi), so arg R_1 = 0 with
    # McGreevy and Stewart's delta. It does not check the sign of a two-electron
    # dipole, which no curated source gives; the measured cross-section being positive
    # throughout is what keeps a real R_1 from changing sign on the range.
    calculated = _calculated_helium()
    low, high = helium._energy_range_au()
    on = (calculated.energies >= low) & (calculated.energies <= high)
    assert np.all(calculated.radial_dipoles[1][on] > 0)
    energies, delta = _published()
    one_electron = np.interp(energies, calculated.energies, calculated.phase_shifts[1])
    assert np.all(np.abs(one_electron - delta) < math.pi / 2)
    assert helium.bracket_phases == pytest.approx(
        math.pi / 2 + delta, rel=ROUNDING, abs=ROUNDING
    )


def test_the_uncertainties_follow_section_4_10(helium):
    energies, delta = _published()
    spread = np.zeros(len(delta))
    for name in ("norcross_1971", "jacobs_1971", "oppenheimer_1975"):
        other = dataset(f"mcgreevy_1977/{name}").scaled_values()
        spread = np.maximum(spread, np.abs(other - delta))
    expected = np.maximum(spread, helium.gate[0].distance)
    assert helium.phase_uncertainties == pytest.approx(
        expected, rel=ROUNDING, abs=ROUNDING
    )
    # Between rows, linear in electron energy; the sensitivity dominates everywhere.
    middle = (energies[2] + energies[3]) / 2
    omega = (helium.threshold_au + middle) * AU_ANGULAR_FREQUENCY
    assert float(helium.phase_uncertainty(omega)) == pytest.approx(
        (expected[2] + expected[3]) / 2, rel=ROUNDING, abs=ROUNDING
    )
    # The modulus: half samson_1994's relative uncertainty, 1 % below 49 eV and
    # 1.5 % from 49 to 59 eV (its relative_rows).
    assert helium.modulus_uncertainty(_omega([30.0, 50.0])) == pytest.approx(
        [0.005, 0.0075], rel=ROUNDING, abs=ROUNDING
    )


def test_the_manual_prints_the_tables_numbers(helium):
    from pathlib import Path  # noqa: PLC0415

    page = (
        Path(__file__).resolve().parents[1] / "docs" / "photorecombination.md"
    ).read_text(encoding="utf-8")
    page = " ".join(page.split())
    ((low, high),) = helium.intervals
    to_ev = HBAR / E_CHARGE
    assert f"from {low * to_ev:.2f} to {high * to_ev:.2f} eV" in page
    first, last = helium.phase_uncertainties[0], helium.phase_uncertainties[-1]
    assert f"from {first:.3f} rad at 25 eV to {last:.3f} rad at 51 eV" in page
    assert f"within {math.ceil(helium.gate[0].distance * 1000) / 1000:.3f} rad" in page


def test_the_calculation_is_the_published_dataset(helium):
    calculation = helium.calculation
    assert isinstance(calculation, Dataset)
    assert calculation.key == "mcgreevy_1977/delta"


# -- V10: a second measurement of the modulus ------------------------------------------


def test_v10_bizau_agrees_with_samson_within_their_combined_uncertainty():
    # Fixed before the comparison: |sigma_B - sigma_S| <= 2 u_c, with u_c the two
    # relative standard uncertainties combined in quadrature (coverage factor 2).
    # Bizau's 26 eV row is excluded in its record (TC-1169). The two are not
    # independent: Bizau's recommended total rests partly on samson_1994 (TC-1171).
    bizau = dataset("bizau_1995/he_n1")
    ev = bizau.abscissa_values()
    keep = ev <= 58.0  # below the first resonance, as helium's measured modulus
    ev, sigma = ev[keep], bizau.scaled_values()[keep]
    relative = (bizau.standard_uncertainty()[keep]) / sigma
    samson = _samson_log_log(ev)
    combined = np.hypot(relative, _samson_relative(ev))
    deviation = np.abs(sigma - samson) / samson
    assert len(ev) == 17
    assert np.all(deviation <= 2 * combined)
    # Reported (TC-1171): every point is within one combined standard uncertainty.
    assert np.all(deviation <= combined)


def test_v10_in_modulus_on_the_tables_range(helium):
    # The table's modulus against the one Bizau and Wuilleumier's cross-section gives
    # through the identity of section 4.5, written out in SI with beta = 2 and g = 2:
    # |D|^2 = 3 sigma hbar / (32 pi^3 alpha m_e omega k). Tolerance as above.
    from optmat.constants import M_E  # noqa: PLC0415

    bizau = dataset("bizau_1995/he_n1")
    ev = bizau.abscissa_values()
    keep = (ev >= 25.2) & (ev <= 51.2)
    ev, sigma = ev[keep], bizau.scaled_values()[keep] * 1e-22
    relative = bizau.standard_uncertainty()[keep] * 1e-22 / sigma
    omega = _omega(ev)
    threshold = float(dataset("nist_asd_2026/ie_He_I").scaled_values()[0]) * E_CHARGE
    k = np.sqrt(2 * M_E * (HBAR * omega - threshold)) / HBAR
    second = np.sqrt(3 * sigma * HBAR / (32 * math.pi**3 * pr.ALPHA * M_E * omega * k))
    table = np.abs(helium.amplitude(omega))
    combined = np.hypot(_samson_relative(ev), relative) / 2
    assert len(ev) == 12  # 28 to 50 eV; 26 eV is excluded
    assert np.all(np.abs(second / table - 1) <= 2 * combined)


# -- V12: the stated modulus uncertainty against a Monte Carlo -------------------------

SAMPLES = 40_000


def _sampling_tolerance(spread: float) -> float:
    """Return the tolerance of a Monte Carlo standard deviation, relative.

    Four standard errors of a sample standard deviation, 1/sqrt(2N), and the
    second-order term of the square root, bounded by the squared relative spread of
    sigma (1 + beta).
    """
    return 4 / math.sqrt(2 * SAMPLES) + spread**2


def test_v12_helium_modulus_uncertainty_against_a_monte_carlo(helium):
    # The draws take samson_1994's stated relative uncertainty from the dataset at its
    # own samples, not the table's: the table's modulus_uncertainty is then compared
    # with the spread the draws give.
    rng = np.random.default_rng(20261220)
    measured = dataset("samson_1994/measured")
    for ev in (30.0, 50.0):
        row = int(np.flatnonzero(measured.abscissa_values() == ev)[0])
        sigma = float(measured.scaled_values()[row])
        relative = float(measured.standard_uncertainty()[row]) / sigma
        omega = _omega(ev)
        draws = sigma * (1 + relative * rng.standard_normal(SAMPLES))
        modulus = np.sqrt(draws * 3)  # the constant factor drops out of the ratio
        stated = float(helium.modulus_uncertainty(omega))
        assert np.std(modulus) / np.mean(modulus) == pytest.approx(
            stated, rel=_sampling_tolerance(relative), abs=0
        )


# -- the machinery of a p shell, on synthetic inputs -----------------------------------


def _synthetic_calculation(zero: bool = False) -> pr.PartialWaveTable:
    """Return a p-shell table on 0 to 0.4 hartree; with ``zero`` its amplitude
    vanishes at 0.2 hartree, a gap of its phase."""
    energies = np.linspace(0.0, 0.4, 5)
    if zero:
        r0, r2 = np.array([1.0, 0.5, 0.0, -0.5, -1.0]), np.zeros(5)
    else:
        r0, r2 = -np.linspace(1.0, 0.6, 5), np.linspace(0.1, 0.5, 5)
    return pr.PartialWaveTable(
        material="Ar",
        subshell="3p",
        electrons=6,
        charge=1,
        threshold_au=0.58,
        energies=energies,
        radial_dipoles={0: r0, 2: r2},
        phase_shifts={0: np.linspace(1.0, 0.8, 5), 2: np.linspace(0.1, 0.3, 5)},
        potential="synthetic",
    )


def _p_shell(**changes) -> pr.MeasuredTable:
    """Return a synthetic p-shell table E on 0.05 to 0.35 hartree of electron energy."""
    photon = 0.58 + np.array([0.0, 0.1, 0.2, 0.3, 0.4])
    arguments = {
        "material": "Ar",
        "subshell": "3p",
        "electrons": 6,
        "charge": 1,
        "threshold_au": 0.58,
        "energy_range": (0.05, 0.35),
        "cross_section_energies": photon,
        "cross_sections": np.array([10.0, 8.0, 5.0, 3.0, 2.0]),
        "cross_section_uncertainties": np.array([0.03, 0.03, 0.04, 0.05, 0.05]),
        "asymmetry_energies": photon,
        "asymmetries": np.array([0.5, 0.8, 1.2, 0.2, -0.4]),
        "asymmetry_uncertainties": np.array([0.05, 0.05, 0.1, 0.1, 0.1]),
        "phase_energies": np.array([0.0, 0.4]),
        "phase_uncertainties": np.array([0.02, 0.06]),
        "phase_table": _synthetic_calculation(),
        "limits": ("", ""),
        "sources": ("synthetic",),
    }
    arguments.update(changes)
    return pr.MeasuredTable(**arguments)


def test_v9_a_p_shell_takes_the_calculated_phase_and_the_measured_modulus():
    table = _p_shell()
    calculation = table.phase_table
    assert calculation is not None
    assert table.calculation is calculation
    energy = np.array([0.05, 0.13, 0.2, 0.31, 0.35])
    omega_au = table.threshold_au + energy
    omega = omega_au * AU_ANGULAR_FREQUENCY
    for direction in (1, -1):
        # V9: the phase is the calculation's at the same electron energy, to rounding.
        assert table.phase(omega, direction) == pytest.approx(
            calculation.phase(omega, direction), rel=ROUNDING, abs=ROUNDING
        )
    sigma = np.exp(
        np.interp(
            np.log(omega_au),
            np.log(table.cross_section_energies),
            np.log(table.cross_sections),
        )
    )
    beta = np.interp(omega_au, table.asymmetry_energies, table.asymmetries)
    d = table.amplitude_au(omega_au)
    k = np.sqrt(2 * energy)
    # V9 and V4: 16 pi^3 g alpha omega k |D|^2 = sigma (1 + beta), g = 2.
    left = 16 * math.pi**3 * 2 * pr.ALPHA * omega_au * k * np.abs(d) ** 2
    assert left == pytest.approx(sigma * (1 + beta), rel=ROUNDING, abs=0)
    assert table.cross_section_au(omega_au) == pytest.approx(sigma, rel=ROUNDING, abs=0)
    assert table.asymmetry_parameter(omega) == pytest.approx(
        beta, rel=ROUNDING, abs=ROUNDING
    )
    # The parity of a p shell: +1 along -z.
    assert table.amplitude_au(omega_au, -1) == pytest.approx(d, rel=ROUNDING, abs=0)
    # The uncertainties: section 4.10's modulus formula, the phase's nodes.
    u_sigma = np.interp(
        omega_au, table.cross_section_energies, [0.03, 0.03, 0.04, 0.05, 0.05]
    )
    u_beta = np.interp(omega_au, table.asymmetry_energies, [0.05, 0.05, 0.1, 0.1, 0.1])
    assert table.modulus_uncertainty(omega) == pytest.approx(
        0.5 * np.sqrt(u_sigma**2 + (u_beta / (1 + beta)) ** 2), rel=ROUNDING, abs=0
    )
    assert table.phase_uncertainty(omega) == pytest.approx(
        0.02 + 0.1 * energy, rel=ROUNDING, abs=ROUNDING
    )


def test_v12_a_p_shell_modulus_uncertainty_against_a_monte_carlo():
    table = _p_shell()
    rng = np.random.default_rng(20261221)
    for energy in (0.1, 0.25, 0.35):
        omega_au = table.threshold_au + energy
        omega = omega_au * AU_ANGULAR_FREQUENCY
        sigma = float(table.cross_section_au(omega_au))
        beta = float(table.asymmetry_parameter(omega))
        u_sigma = float(
            np.interp(
                omega_au,
                table.cross_section_energies,
                table.cross_section_uncertainties,
            )
        )
        u_beta = float(
            np.interp(omega_au, table.asymmetry_energies, table.asymmetry_uncertainties)
        )
        draws_sigma = sigma * (1 + u_sigma * rng.standard_normal(SAMPLES))
        draws_beta = beta + u_beta * rng.standard_normal(SAMPLES)
        modulus = np.sqrt(draws_sigma * (1 + draws_beta))
        spread = math.hypot(u_sigma, u_beta / (1 + beta))
        assert np.std(modulus) / np.mean(modulus) == pytest.approx(
            float(table.modulus_uncertainty(omega)),
            rel=_sampling_tolerance(spread),
            abs=0,
        )


def test_a_gap_of_the_calculated_phase_is_refused():
    table = _p_shell(
        phase_table=_synthetic_calculation(zero=True),
        asymmetries=np.full(5, 0.5),
    )
    (gap,) = table.gaps
    assert gap.quantity == "phase"
    inside = (table.threshold_au + 0.2) * AU_ANGULAR_FREQUENCY
    with pytest.raises(UnavailableModelError, match="in a gap of the phase: the amp"):
        table.amplitude(inside)
    with pytest.raises(UnavailableModelError, match="in a gap of the phase"):
        table.phase(inside)
    # Outside the gap the phase is the calculation's.
    assert table.phase_table is not None
    outside = (table.threshold_au + 0.06) * AU_ANGULAR_FREQUENCY
    assert table.phase(outside) == pytest.approx(
        table.phase_table.phase(outside), rel=ROUNDING, abs=ROUNDING
    )
    # The modulus and the measurements are still served in the gap.
    assert table.modulus_uncertainty(inside) > 0
    assert table.cross_section(inside) > 0
    # A gap that does not meet the range is not the table's.
    beyond = _p_shell(
        phase_table=_synthetic_calculation(zero=True),
        energy_range=(0.32, 0.35),
    )
    assert beyond.gaps == ()


def test_a_gap_of_the_modulus_is_refused_and_listed():
    table = _p_shell(amplitude_gaps=((0.1, 0.12, "a resonance"),))
    (gap,) = table.gaps
    assert (gap.quantity, gap.reason) == ("amplitude", "a resonance")
    inside = (table.threshold_au + 0.11) * AU_ANGULAR_FREQUENCY
    with pytest.raises(UnavailableModelError, match="a resonance"):
        table.amplitude(inside)
    assert len(table.intervals) == 2


def test_a_table_without_limits_refuses_beyond_its_range_plainly():
    table = _p_shell()
    beyond = (table.threshold_au + 0.38) * AU_ANGULAR_FREQUENCY
    with pytest.raises(UnavailableModelError, match=r"qualified intervals .* rad/s$"):
        table.amplitude(beyond)


@pytest.mark.parametrize(
    ("changes", "match"),
    [
        ({"energy_range": (0.0, 0.35)}, "the range must be finite"),
        ({"energy_range": (0.2, 0.1)}, "the range must be finite"),
        ({"energy_range": (0.05, 0.45)}, "nodes of the cross-section"),
        ({"cross_sections": np.array([10.0, 8.0, 5.0, 0.0, 2.0])}, "positive"),
        (
            {
                "asymmetry_energies": np.empty(0),
                "asymmetries": np.empty(0),
                "asymmetry_uncertainties": np.empty(0),
            },
            "needs a measured asymmetry",
        ),
        (
            {"asymmetries": np.array([0.5, 0.8, np.nan, 0.2, -0.4])},
            "asymmetry parameter",
        ),
        ({"bracket_phases": np.array([1.0, 2.0])}, "from a calculated table or"),
        ({"phase_table": None}, "from a calculated table or"),
        (
            {"phase_table": None, "bracket_phases": np.array([1.0, 2.0])},
            "a p shell takes its phase",
        ),
        ({"phase_energies": np.array([0.1, 0.4])}, "nodes of the phase"),
        ({"amplitude_gaps": ((0.2, 0.1, "x"),)}, "gaps must be disjoint"),
        ({"amplitude_gaps": ((0.3, 0.4, "x"),)}, "gaps must be disjoint"),
    ],
)
def test_an_inconsistent_table_is_a_data_error(changes, match):
    with pytest.raises(DataError, match=match):
        _p_shell(**changes)


def test_a_calculation_short_of_the_range_is_a_data_error():
    short = dataclasses.replace(
        _synthetic_calculation(),
        energies=np.linspace(0.1, 0.4, 5),
    )
    with pytest.raises(DataError, match="does not cover the range"):
        _p_shell(phase_table=short)


def test_an_s_shell_with_an_asymmetry_parameter_is_a_data_error(helium):
    with pytest.raises(DataError, match="needs a measured asymmetry"):
        dataclasses.replace(
            helium,
            asymmetry_energies=helium.cross_section_energies,
            asymmetries=np.full(len(helium.cross_section_energies), 2.0),
            asymmetry_uncertainties=np.zeros(len(helium.cross_section_energies)),
        )


# -- V16: what the recommended table refuses -------------------------------------------


def test_v16_helium_is_refused_below_its_first_published_row(helium):
    with pytest.raises(UnavailableModelError, match=r"starts at its row at k = 0\.2 "):
        helium.amplitude(_omega(24.9))
    with pytest.raises(ArgumentError, match="at or below the threshold"):
        helium.amplitude(_omega(24.5))


def test_v16_helium_is_refused_above_its_last_used_row(helium):
    with pytest.raises(UnavailableModelError) as refused:
        helium.phase(_omega(55.0))
    reason = str(refused.value)
    assert "used to its row at k = 1.4 (photon energy 51.25 eV)" in reason
    assert "wing of the 2s2p 1P resonance" in reason


@pytest.mark.parametrize("method", ["radial_dipole", "phase_shift"])
def test_v16_the_recommended_table_holds_no_radial_dipoles(helium, method):
    with pytest.raises(UnavailableModelError, match="not a pair of radial dipoles"):
        getattr(helium, method)(1, _omega(30.0))


def test_v16_the_calculated_table_is_still_asked_for_by_name(helium):
    calculated = pr.amplitudes("He", source="calculated", potential="tong_2005")
    assert isinstance(calculated, pr.CalculatedTable)
    assert calculated.identity.status == "comparison"
    assert pr.amplitudes("He") is helium
    with pytest.raises(ArgumentError, match="a potential selects a calculated table"):
        pr.amplitudes("He", potential="tong_2005")


def test_a_sign_change_of_the_radial_dipole_is_a_data_error(monkeypatch, fresh_helium):
    stored = pr._calculated_table(Gas.He, "tong_2005")
    flipped = stored.radial_dipoles[1].copy()
    flipped[50] = -flipped[50]
    changed = dataclasses.replace(stored, radial_dipoles={1: flipped})
    monkeypatch.setattr(pr, "_calculated_table", lambda species, potential: changed)
    with pytest.raises(DataError, match="sign of the calculated radial dipole"):
        pr.amplitudes("He")


def test_a_comparison_short_of_the_rows_is_a_data_error(monkeypatch, fresh_helium):
    entry = dict(_helium_entry(), phase_last=1.6)
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: {"He": entry})
    with pytest.raises(DataError, match="no value at every row"):
        pr.amplitudes("He")


def test_a_measurement_that_ends_first_gives_its_own_limit(monkeypatch, fresh_helium):
    # With every row of the published phase the measurement, which ends at 59 eV, is
    # what ends the table, and the refusal says so (no comparison reaches k = 1.6).
    entry = dict(_helium_entry(), phase_last=1.6, phase_comparisons=[])
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: {"He": entry})
    table = pr.amplitudes("He")
    assert table.intervals[0][1] * HBAR / E_CHARGE == pytest.approx(
        59.0, rel=ROUNDING, abs=0
    )
    with pytest.raises(UnavailableModelError, match="no sample between the last"):
        table.amplitude(_omega(59.5))


# -- V19: helium's measured cross-section at the end of its interval -------------------


def _samson() -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    measured = dataset("samson_1994/measured")
    values = measured.scaled_values()
    resonance = float(dataset("sakamoto_2010/excess_He").abscissa_values()[0])
    return (
        measured.abscissa_values(),
        values,
        measured.standard_uncertainty() / values,
        resonance,
    )


def test_v19_the_measured_modulus_at_58_9_ev():
    x, y, u, resonance = _samson()
    measured = pr._measured_cross_section(x, y, u, resonance)
    at = 58.9
    # Log-log between the samples at 58 and 59 eV, written out.
    i58, i59 = int(np.flatnonzero(x == 58.0)[0]), int(np.flatnonzero(x == 59.0)[0])
    t = math.log(at / 58.0) / math.log(59.0 / 58.0)
    expected = math.exp(math.log(y[i58]) + t * math.log(y[i59] / y[i58]))
    value = float(measured(np.array([at * EV]))[0]) * BOHR_RADIUS**2 / 1e-22
    assert value == pytest.approx(expected, rel=ROUNDING, abs=0)
    # The same with or without the window point at 60.19 eV in the dataset.
    window = x == 60.19
    assert window.sum() == 1
    without = pr._measured_cross_section(x[~window], y[~window], u[~window], resonance)
    assert float(without(np.array([at * EV]))[0]) == float(
        measured(np.array([at * EV]))[0]
    )
    assert np.array_equal(without.energies, measured.energies)


@pytest.mark.parametrize("ev", [59.01, 59.5, 60.14])
def test_v19_between_59_ev_and_the_first_resonance_is_refused(ev):
    measured = pr._measured_cross_section(*_samson())
    with pytest.raises(UnavailableModelError) as refused:
        measured(np.array([ev * EV]))
    assert str(refused.value).endswith(
        "no sample between the last smooth point and the first resonance "
        "(OEP 12, section 5)"
    )


def test_the_measured_uncertainty_is_the_stated_one_between_its_samples():
    # samson_1994 states 1 % to 48 eV and 1.5 % from 49 eV; between two samples the
    # helper interpolates linearly in photon energy. Against the dataset, with the
    # interpolation written out for one point between the 48 and 49 eV samples.
    measured = pr._measured_cross_section(*_samson())
    ev = np.array([30.0, 48.0, 48.25, 49.0, 55.0])
    relative = measured.uncertainty(ev * EV)
    assert relative == pytest.approx(_samson_relative(ev), rel=1e-12, abs=0.0)
    assert relative[[0, 1, 3, 4]] == pytest.approx(
        [0.01, 0.01, 0.015, 0.015], rel=1e-9, abs=0.0
    )
    assert relative[2] == pytest.approx(0.01 + 0.25 * 0.005, rel=1e-9, abs=0.0)


def test_the_measured_cross_section_refuses_beyond_its_samples():
    measured = pr._measured_cross_section(*_samson())
    with pytest.raises(UnavailableModelError, match="at or above the first resonance"):
        measured(np.array([60.2 * EV]))
    with pytest.raises(UnavailableModelError, match="below the first sample"):
        measured(np.array([24.0 * EV]))
    x, y, u, _ = _samson()
    with pytest.raises(DataError, match="two positive samples"):
        pr._measured_cross_section(x, y, u, 25.0)
