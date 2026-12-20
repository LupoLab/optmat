# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Argon's recommended photorecombination table (OEP 12, phase 3, part 2).

Argon's table E takes its modulus from measurements, the total photoabsorption of
samson_2002 below the first window (there the 3p partial cross-section) and the 3p
asymmetry parameter digitised from houlgate_1976's Fig. 1, and its phase from the
one-electron table in Muller's potential (muller_1999) at the same electron energy.
Dehmer et al.'s tabulated beta (dehmer_1975) is held out of the table for V10.

Independent checks, recomputed here from the curated datasets without the module's
interpolation or arithmetic: the range and its limits, the V9 modulus (log-log and
linear interpolation and the identity of section 4.5 in SI, written out), the V9 phase
(against the calculated table's own ``phase``), V10 against the held-out beta, V12
(draws from the datasets' stated uncertainties), the displacement term (a brute-force
scan with the Coulomb phase from mpmath, the measured minimum formed here from the
datasets), the refusal of an unapproved raster figure and the refusals (V16). Regression
checks, which transcribe the module's rule: the floor and the sensitivity of the phase
uncertainty, and the V8 numbers the manual prints.
"""

import math
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest

from optmat._catalogue import dataset
from optmat.constants import AU_ANGULAR_FREQUENCY, AU_ENERGY, E_CHARGE, HBAR, M_E, C
from optmat.exceptions import DataError, UnavailableModelError
from optmat.gas import photorecombination as pr
from optmat.gas.gases import Gas

EV = E_CHARGE / AU_ENERGY
"""Hartree per eV."""
ROUNDING = 1e-12
"""Relative tolerance of a quantity the table forms from its inputs in a few floating
operations (exp, log, sqrt, interpolation): many orders above double rounding, many
below any physical difference."""
IP = float(dataset("nist_asd_2026/ie_Ar_I").scaled_values()[0])
"""Argon's first ionisation energy, eV: the 2P3/2 threshold."""
INSIDE = (16.8, 18.0, 20.5, 23.3, 25.9)
"""Photon energies, eV, inside the table's range."""


def _omega(ev):
    """Return photon energies in eV as angular frequencies, rad/s."""
    return np.asarray(ev, dtype=float) * E_CHARGE / HBAR


@pytest.fixture
def argon() -> pr.MeasuredTable:
    table = pr.amplitudes("Ar")
    assert isinstance(table, pr.MeasuredTable)
    return table


@pytest.fixture
def fresh_argon():
    """Clear the cached recommended table before and after a test that patches it."""
    pr._recommended_table.cache_clear()
    yield
    pr._recommended_table.cache_clear()


def _muller() -> pr.CalculatedTable:
    table = pr.amplitudes("Ar", source="calculated", potential="muller_1999")
    assert isinstance(table, pr.CalculatedTable)
    return table


def _samson_log_log(ev: np.ndarray) -> np.ndarray:
    """Return samson_2002's total, Mb, interpolated in log-log between its rows."""
    rows = dataset("samson_2002/ar_total")
    return np.exp(
        np.interp(
            np.log(ev), np.log(rows.abscissa_values()), np.log(rows.scaled_values())
        )
    )


def _houlgate(ev: np.ndarray) -> np.ndarray:
    """Return houlgate_1976's beta, interpolated linearly between its points."""
    rows = dataset("houlgate_1976/fig1_3p")
    return np.interp(ev, rows.abscissa_values(), rows.scaled_values())


def _modulus_si(ev: np.ndarray, sigma_mb: np.ndarray, beta: np.ndarray) -> np.ndarray:
    """Return |D| from the identity of section 4.5, written out in SI with g = 2.

    |D|^2 = sigma (1 + beta) hbar / (16 pi^3 g alpha m_e omega k), with the electron's
    wavenumber k from the photon energy above argon's 2P3/2 threshold.
    """
    omega = _omega(ev)
    k = np.sqrt(2 * M_E * (np.asarray(ev) - IP) * E_CHARGE) / HBAR
    sigma = np.asarray(sigma_mb) * 1e-22
    return np.sqrt(
        sigma * (1 + beta) * HBAR / (16 * math.pi**3 * 2 * pr.ALPHA * M_E * omega * k)
    )


# -- the table and its range -----------------------------------------------------------


def test_argon_is_provisional_with_its_inputs_named(argon):
    assert argon.identity.name == "photorecombination/Ar/3p/recommended"
    assert argon.identity.status == "provisional"
    for record in ("samson_2002", "houlgate_1976", "muller_1999", "tong_2005"):
        assert record in argon.identity.sources
    # Dehmer et al. are held out for V10 and enter nothing.
    assert "dehmer_1975" not in argon.identity.sources
    assert argon.calculation is argon.phase_table
    assert argon.phase_table is not None
    assert argon.phase_table.potential == "muller_1999"
    assert argon.gate_passed
    assert argon.gate == _muller().gate


def test_the_range_runs_from_the_first_beta_to_the_last_sample_below_the_window(argon):
    houlgate = dataset("houlgate_1976/fig1_3p").abscissa_values()
    samson = dataset("samson_2002/ar_total").abscissa_values()
    window = float(dataset("sakamoto_2010/window_Ar").abscissa_values()[0])
    last = float(samson[samson < window][-1])
    # The upper fine-structure threshold: 2P1/2, its level in cm-1 as eV (h c).
    level = float(dataset("nist_asd_2026/level_Ar+_2P12").scaled_values()[0])
    upper = IP + 100 * level * 2 * math.pi * HBAR * C / E_CHARGE
    assert upper < houlgate[0]
    assert samson[0] < houlgate[0]
    low, high = (float(e) / EV + IP for e in argon.energy_range)
    assert low == pytest.approx(float(houlgate[0]), rel=ROUNDING, abs=0)
    assert high == pytest.approx(last, rel=ROUNDING, abs=0)
    assert last == 26.0
    assert window > last
    # V19 for argon: samson_2002's rows inside the windows (26.65 eV upward) are never
    # nodes of the cross-section, which ends at its 26 eV sample.
    assert np.any(samson > window)
    nodes = argon.cross_section_energies / EV
    assert nodes[-1] == pytest.approx(last, rel=ROUNDING, abs=0)
    assert np.all(nodes < window)
    below, above = argon.limits
    assert "the measured asymmetry parameter starts at its first point" in below
    assert f"{houlgate[0]:.2f} eV" in below
    assert "sakamoto_2010/window_Ar" in above
    assert "26.00 eV" in above


@pytest.mark.parametrize("ev", [16.0, 16.69, 26.01, 27.0, 40.81])
def test_v16_argon_is_refused_beyond_its_range_with_the_reason(argon, ev):
    with pytest.raises(UnavailableModelError) as refused:
        argon.amplitude(_omega(ev))
    reason = str(refused.value)
    if ev < 20:
        assert "the measured asymmetry parameter starts at its first point" in reason
    else:
        assert "the measured cross-section ends at its last sample" in reason


def test_v16_argon_holds_no_radial_dipoles(argon):
    with pytest.raises(UnavailableModelError, match="pair of radial dipoles"):
        argon.radial_dipole(0, _omega(20.0))


# -- V9: the table against its inputs --------------------------------------------------


@pytest.mark.parametrize("ev", INSIDE)
def test_v9_the_modulus_returns_the_measurements(argon, ev):
    sigma = _samson_log_log(np.array([ev]))
    beta = _houlgate(np.array([ev]))
    expected = _modulus_si(np.array([ev]), sigma, beta)
    assert np.abs(argon.amplitude(_omega([ev]))) == pytest.approx(
        expected, rel=ROUNDING, abs=0
    )
    assert argon.asymmetry_parameter(_omega([ev])) == pytest.approx(
        beta, rel=ROUNDING, abs=ROUNDING
    )


@pytest.mark.parametrize("ev", INSIDE)
def test_v9_the_phase_is_mullers_at_the_same_electron_energy(argon, ev):
    muller = _muller()
    for direction in (1, -1):
        assert float(argon.phase(_omega(ev), direction)) == pytest.approx(
            float(muller.phase(_omega(ev), direction)), rel=ROUNDING, abs=ROUNDING
        )
    d = complex(argon.amplitude(_omega(ev)))
    expected = float(muller.phase(_omega(ev)))
    assert math.remainder(np.angle(d) - expected, 2 * math.pi) == pytest.approx(
        0, abs=ROUNDING
    )


# -- V10: the modulus against the held-out beta ----------------------------------------


def test_v10_the_modulus_against_dehmers_held_out_beta(argon):
    # Fixed before the comparison: the modulus the held-out beta gives, with the same
    # cross-section, differs from the table's by at most the two asymmetry parameters'
    # combined uncertainty, (1/2) hypot(u_H / (1 + beta_H), u_D / (1 + beta_D)); the
    # cross-section is common and drops out. Dehmer's points inside the range: the
    # unresolved Ne I pair (taken at its middle, 16.76 eV) and 21.22 eV.
    dehmer = dataset("dehmer_1975/ar_3p")
    ev = (dehmer.abscissa_values() + dehmer.column_values("x_upper")) / 2
    keep = ev <= 26.0
    ev, beta_d = ev[keep], dehmer.scaled_values()[keep]
    u_d = dehmer.standard_uncertainty()[keep]
    assert ev == pytest.approx([16.76, 21.22], rel=ROUNDING, abs=0)
    houlgate = dataset("houlgate_1976/fig1_3p")
    beta_h = _houlgate(ev)
    u_h = np.interp(ev, houlgate.abscissa_values(), houlgate.standard_uncertainty())
    held_out = _modulus_si(ev, _samson_log_log(ev), beta_d)
    table = np.abs(argon.amplitude(_omega(ev)))
    combined = 0.5 * np.hypot(u_h / (1 + beta_h), u_d / (1 + beta_d))
    deviation = np.abs(held_out / table - 1)
    assert np.all(deviation <= combined)
    # Reported (TC-1193): 0.35 and 0.26 of the combined uncertainty.
    assert deviation / combined == pytest.approx([0.35, 0.26], abs=0.01, rel=0)


# -- V12: the stated modulus uncertainty against a Monte Carlo -------------------------

SAMPLES = 40_000


def _sampling_tolerance(spread: float) -> float:
    """Return the tolerance of a Monte Carlo standard deviation, relative.

    Four standard errors of a sample standard deviation, 1/sqrt(2N), and the
    second-order term of the square root, bounded by the squared relative spread of
    sigma (1 + beta).
    """
    return 4 / math.sqrt(2 * SAMPLES) + spread**2


def test_v12_argon_modulus_uncertainty_against_a_monte_carlo(argon):
    # At houlgate_1976's points inside the range, where beta and its uncertainty are
    # the dataset's own: beta drawn from its stated uncertainty, the cross-section from
    # samson_2002's (3 %, the same at every row, so its interpolation is exact).
    rng = np.random.default_rng(20261222)
    houlgate = dataset("houlgate_1976/fig1_3p")
    samson = dataset("samson_2002/ar_total")
    relative = samson.standard_uncertainty() / samson.scaled_values()
    assert np.ptp(relative) < 1e-15  # one relative uncertainty, to rounding
    u_sigma = float(relative[0])
    ev = houlgate.abscissa_values()
    inside = (ev > 16.71) & (ev < 26.0)
    assert inside.sum() == 3
    for x, beta, u_beta in zip(
        ev[inside],
        houlgate.scaled_values()[inside],
        houlgate.standard_uncertainty()[inside],
        strict=True,
    ):
        draws_sigma = 1 + u_sigma * rng.standard_normal(SAMPLES)
        draws_beta = beta + u_beta * rng.standard_normal(SAMPLES)
        modulus = np.sqrt(draws_sigma * (1 + draws_beta))
        spread = math.hypot(u_sigma, u_beta / (1 + beta))
        assert np.std(modulus) / np.mean(modulus) == pytest.approx(
            float(argon.modulus_uncertainty(_omega(x))),
            rel=_sampling_tolerance(spread),
            abs=0,
        )


# -- the phase uncertainty of section 4.10 ---------------------------------------------


def _measured_bracket() -> tuple[float, float]:
    """Return the photon energies, eV, either side of the two lowest measured points.

    sigma(1 + beta)/(omega k) at houlgate_1976's points from 40 to 80 eV, with the 3p
    cross-section samson_2002's total less mobus_1993's 3s (PIFS), both linear in
    photon energy: the two lowest points are neighbours, and the measured minimum lies
    between the points either side of them.
    """
    houlgate = dataset("houlgate_1976/fig1_3p")
    ev, beta = houlgate.abscissa_values(), houlgate.scaled_values()
    keep = (ev >= 40) & (ev <= 80)
    ev, beta = ev[keep], beta[keep]
    samson = dataset("samson_2002/ar_total")
    mobus = dataset("mobus_1993/pifs_3s")
    sigma = np.interp(ev, samson.abscissa_values(), samson.scaled_values())
    sigma = sigma - np.interp(ev, mobus.abscissa_values(), mobus.scaled_values())
    axis = sigma * (1 + beta) / (ev * np.sqrt(ev - IP))
    lowest = sorted(np.argsort(axis)[:2])
    assert lowest[1] == lowest[0] + 1
    return float(ev[lowest[0] - 1]), float(ev[lowest[1] + 1])


def _bracket_phase(table: pr.PartialWaveTable, energy: np.ndarray) -> np.ndarray:
    """Return a calculated table's phase less sigma_0 = arg Gamma(1 - i/k) (mpmath)."""
    omega = (table.threshold_au + energy) * AU_ANGULAR_FREQUENCY
    coulomb = np.array(
        [float(mp.im(mp.loggamma(1 - 1j / math.sqrt(2 * e)))) for e in energy]
    )
    return np.asarray(table.phase(omega)) - coulomb


def test_the_measured_minimum_and_the_displacement_bound():
    below, above = _measured_bracket()
    # The points at 31.99 and 39.91 eV of photoelectron energy either side of the two
    # lowest, 34.28 and 36.55 eV (houlgate_1976 reads the minimum as 35 eV).
    assert below - IP == pytest.approx(31.99, abs=0.01, rel=0)
    assert above - IP == pytest.approx(39.91, abs=0.01, rel=0)
    # The calculated minimum of |D| on the axis, scanned at 0.01 eV in the table's own
    # amplitude: V14's 35.82 eV within the scan.
    muller = _muller()
    ev = np.arange(40.0, 80.0, 0.01)
    calculated = float(ev[np.argmin(np.abs(muller.amplitude(_omega(ev))))]) - IP
    assert calculated == pytest.approx(35.82, abs=0.02, rel=0)


def test_the_phase_uncertainty_follows_section_4_10(argon):
    muller = _muller()
    tong = pr.amplitudes("Ar", source="calculated", potential="tong_2005")
    assert isinstance(tong, pr.CalculatedTable)
    energy = argon.phase_energies
    assert energy[0] == argon.energy_range[0]
    assert energy[-1] == argon.energy_range[1]
    omega = (argon.threshold_au + energy) * AU_ANGULAR_FREQUENCY
    # Regression (the module's rule): the floor is the larger wave's distance at the
    # gate, the sensitivity the difference from Tong and Lin's phase modulo 2 pi.
    floor = max(result.distance for result in muller.gate)
    sensitivity = np.abs(
        np.angle(np.exp(1j * (muller.phase(omega) - tong.phase(omega))))
    )
    # Independent: the displacement term by a brute-force scan of 8001 displacements
    # within the bound (and the one that reaches the calculated table's first energy
    # above threshold), the farther edge of the measured bracket from the calculated
    # minimum, with the Coulomb phase from mpmath.
    below, above = _measured_bracket()
    ev = np.arange(40.0, 80.0, 0.001)
    calculated = float(ev[np.argmin(np.abs(muller.amplitude(_omega(ev))))])
    bound = max(abs(below - calculated), abs(above - calculated)) * EV
    displacement = []
    for e in energy:
        shifts = np.linspace(-bound, bound, 8001)
        shifted = e - shifts
        # The lowest energy reached is the calculated table's first above threshold.
        first = muller.energies[1]
        if shifted.min() < first:
            shifted = np.append(shifted[shifted > first], first)
        difference = _bracket_phase(muller, np.array([e])) - _bracket_phase(
            muller, shifted
        )
        displacement.append(np.max(np.abs(np.angle(np.exp(1j * difference)))))
    expected = np.maximum(np.maximum(floor, sensitivity), displacement)
    # The module takes the largest difference at the calculated grid and the scan's
    # ends, the scan at 8001 points: they agree to 0.002 rad, the change of the phase
    # (at most 2 rad/eV near threshold) over half the scan's step of 0.001 eV and the
    # interpolation of the calculated phase between its grid energies.
    assert argon.phase_uncertainties == pytest.approx(expected, abs=2e-3, rel=0)
    # The displacement dominates everywhere: from 0.93 rad at the first energy to
    # 0.28 rad at the last, against a sensitivity of 0.22 to 0.26 rad.
    assert np.all(np.asarray(displacement) > sensitivity)
    assert argon.phase_uncertainties[0] == pytest.approx(0.93, abs=0.01, rel=0)
    assert argon.phase_uncertainties[-1] == pytest.approx(0.28, abs=0.01, rel=0)
    assert float(argon.phase_uncertainty(_omega(20.5))) == pytest.approx(
        float(np.interp(20.5 * EV - argon.threshold_au, energy, expected)),
        abs=2e-3,
        rel=0,
    )


# -- the inputs the builder refuses ----------------------------------------------------


def test_a_raster_figure_without_an_approval_is_refused(monkeypatch, fresh_argon):
    entry: dict = dict(pr._recommended_configuration()["Ar"])  # type: ignore[arg-type]
    entry["approved_figures"] = {}
    configuration = {**pr._recommended_configuration(), "Ar": entry}
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: configuration)
    with pytest.raises(DataError, match="approved_figures"):
        pr.amplitudes("Ar")


def test_a_failing_phase_gives_no_table(monkeypatch, fresh_argon):
    entry = {**pr._recommended_configuration()["Ar"], "phase_potential": "tong_2005"}  # type: ignore[dict-item]
    configuration = {**pr._recommended_configuration(), "Ar": entry}
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: configuration)
    with pytest.raises(UnavailableModelError, match="tong_2005 fails the gate"):
        pr.amplitudes("Ar")


def test_a_minimum_at_the_edge_of_the_search_is_refused(monkeypatch, fresh_argon):
    # Searched from 50 to 80 eV only, the lowest point is the first: no bracket.
    entry = {**pr._recommended_configuration()["Ar"], "minimum_search": [50.0, 80.0]}  # type: ignore[dict-item]
    configuration = {**pr._recommended_configuration(), "Ar": entry}
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: configuration)
    with pytest.raises(DataError, match="two lowest points must be neighbours"):
        pr.amplitudes("Ar")


def test_two_lowest_points_apart_are_refused():
    # A synthetic axis whose two lowest points are not neighbours.
    entry = {
        "minimum_search": [10.0, 100.0],
        "cross_section": "samson_2002/ar_total",
        "minimum_subtract": [],
    }
    omega = np.array([40.0, 45.0, 50.0, 55.0, 60.0, 65.0]) * EV
    beta = np.array([1.0, -0.9, 1.0, 1.0, -0.9, 1.0])
    with pytest.raises(DataError, match="neighbours"):
        pr._measured_minimum(entry, omega, beta, IP * EV)


# -- V8: the calculated tables' own beta against the measurements --------------------


def test_v8_the_calculated_beta_against_the_measured(argon):
    # Reported in the manual: the calculated tables' beta at Dehmer et al.'s held-out
    # points and at houlgate_1976's minimum, and the measured values there.
    page = (
        Path(__file__).resolve().parents[1] / "docs" / "photorecombination.md"
    ).read_text(encoding="utf-8")
    page = " ".join(page.split())
    tong = pr.amplitudes("Ar", source="calculated", potential="tong_2005")
    for ev in (21.22, 26.86, 40.81):
        for name, table in (("muller_1999", _muller()), ("tong_2005", tong)):
            beta = float(table.asymmetry_parameter(_omega(ev)))
            assert f"| {ev:.2f} | {name} | {beta:.2f} |" in page
    assert argon.asymmetry_parameter(_omega(21.22)) == pytest.approx(
        float(_houlgate(np.array([21.22]))[0]), rel=ROUNDING, abs=ROUNDING
    )


def test_the_manual_prints_the_tables_numbers(argon):
    page = (
        Path(__file__).resolve().parents[1] / "docs" / "photorecombination.md"
    ).read_text(encoding="utf-8")
    page = " ".join(page.split())
    ((low, high),) = argon.intervals
    to_ev = HBAR / E_CHARGE
    assert f"argon's from {low * to_ev:.2f} to {high * to_ev:.2f} eV" in page
    first, last = argon.phase_uncertainties[0], argon.phase_uncertainties[-1]
    assert f"from {first:.2f} rad at 16.7 eV to {last:.2f} rad at 26 eV" in page


def test_the_calculated_tables_cover_argons_range(argon):
    # Phase 2's tables are unchanged: argon's range lies inside both, with no gap.
    for potential in ("muller_1999", "tong_2005"):
        table = pr._calculated_table(Gas.Ar, potential)
        low, high = table._energy_range_au()
        assert low <= argon.energy_range[0] and argon.energy_range[1] <= high
        assert table._phase_gaps_au() == ()
