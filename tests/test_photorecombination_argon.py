# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Argon's recommended photorecombination table (OEP 12, phase 3, part 2).

Argon's table E takes its modulus from measurements, the total photoabsorption of
samson_2002 below the first window (there the 3p partial cross-section) and the 3p
asymmetry parameter digitised from houlgate_1976's Fig. 1, and its phase from the
one-electron table in Muller's potential (muller_1999) at the same electron energy.
Dehmer et al.'s tabulated beta (dehmer_1975) enters nothing in the table; it is the
cross-check of the digitised figure and V10's comparison.

Independent checks (the expectation is formed here from the curated datasets and the
stored calculation, with the formulas written out): the range and its limits; the V9
modulus (log-log and linear interpolation and the identity of section 4.5 in SI); the
V9 phase (assembled from the stored radial dipoles and phase shifts with mpmath's
Coulomb phases); V10; V12 (draws from the datasets' stated uncertainties); the
cross-check of the digitised figure; the displacement and consistency terms of the
phase uncertainty (the stored short-range pieces displaced here, the constructions
solved here); the parabolic consistency of the measured minimum; the refusals.
Regression checks, which transcribe the module's rule or pin what it carries: the floor
and the sensitivity of the phase uncertainty, the gate the table carries, the location
of the measured minimum's interval, and the V8 numbers the manual prints.
"""

import cmath
import json
import math
from pathlib import Path
from typing import ClassVar

import mpmath as mp
import numpy as np
import pytest

from optmat import _catalogue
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
    # Regression: the table carries the gate of the calculated table it takes its phase
    # from (both come from the same cached table, so this pins the wiring only).
    assert argon.gate == _muller().gate
    # The digitised figure enters by its recorded approval, which the table carries.
    ((figure, approval),) = argon.approved_figures
    assert figure == "houlgate_1976/fig1_3p"
    assert "2026-12-20" in approval


def test_the_approval_is_part_of_the_identity(argon, monkeypatch, fresh_argon):
    # A table built under a different recorded approval is a different table.
    record = argon.identity_record()
    assert record["fields"]["approved_figures"] == [list(argon.approved_figures[0])]
    entry: dict = dict(pr._recommended_configuration()["Ar"])  # type: ignore[arg-type]
    entry["approved_figures"] = {"houlgate_1976/fig1_3p": "another decision"}
    configuration = {**pr._recommended_configuration(), "Ar": entry}
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: configuration)
    other = pr.amplitudes("Ar")
    assert isinstance(other, pr.MeasuredTable)
    assert other.approved_figures == (("houlgate_1976/fig1_3p", "another decision"),)
    assert other.identity.digest != argon.identity.digest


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


def _stored(potential: str = "muller_1999") -> dict:
    """Return a calculated table's stored record, read here from its file."""
    path = (
        Path(pr.__file__).resolve().parents[1]
        / "data"
        / "gas"
        / "models"
        / "photorecombination"
        / f"Ar_{potential}.json"
    )
    return json.loads(path.read_text(encoding="utf-8"))


def _stored_pieces(record: dict, energy: float) -> tuple[float, float, float, float]:
    """Return R_0, delta_0, R_2, delta_2 interpolated linearly in electron energy."""
    grid = np.asarray(record["energies"])
    return tuple(  # type: ignore[return-value]
        float(np.interp(energy, grid, np.asarray(record[name][wave])))
        for wave in ("0", "2")
        for name in ("radial_dipoles", "phase_shifts")
    )


def _coulomb(l: int, energy: float) -> float:  # noqa: E741 - the physicists' l
    """Return sigma_l = arg Gamma(l + 1 - i/k) for charge 1 (mpmath)."""
    return float(mp.im(mp.loggamma(l + 1 - 1j / math.sqrt(2 * energy))))


@pytest.mark.parametrize("ev", INSIDE)
def test_v9_the_phase_is_the_stored_calculation_assembled(argon, ev):
    # D is proportional to (R_0 e^{i eta_0} - 2 R_2 e^{i eta_2}) / sqrt(12 pi k), with
    # eta_l = sigma_l + delta_l, the pieces from the stored record at the same electron
    # energy and the Coulomb phases from mpmath; the real positive factor drops out of
    # the argument, which is compared modulo 2 pi.
    energy = (ev - IP) * EV
    r0, d0, r2, d2 = _stored_pieces(_stored(), energy)
    assembled = r0 * complex(
        mp.exp(1j * (_coulomb(0, energy) + d0))
    ) - 2 * r2 * complex(mp.exp(1j * (_coulomb(2, energy) + d2)))
    for direction in (1, -1):
        phase = float(argon.phase(_omega(ev), direction))
        assert math.remainder(phase - cmath.phase(assembled), 2 * math.pi) == (
            pytest.approx(0, abs=ROUNDING)
        )
    d = complex(argon.amplitude(_omega(ev)))
    assert math.remainder(cmath.phase(d) - cmath.phase(assembled), 2 * math.pi) == (
        pytest.approx(0, abs=ROUNDING)
    )


# -- V10: the modulus against the held-out beta ----------------------------------------


def test_v10_the_modulus_against_dehmers_held_out_beta(argon):
    # Fixed before the comparison: the modulus the held-out beta gives, with the same
    # cross-section, differs from the table's by at most the two asymmetry parameters'
    # combined uncertainty, (1/2) hypot(u_H / (1 + beta_H), u_D / (1 + beta_D)); the
    # cross-section is common and drops out. Dehmer's points inside the range: the
    # unresolved Ne I pair (taken at its middle, 16.76 eV) and 21.22 eV. Its power is
    # low: it fails only for a difference of beta above about 0.17 at 16.76 eV and 0.13
    # at 21.22 eV (the present differences are 0.06 and 0.03), the
    # comparison overlaps the figure's cross-check (test_the_digitised_figure_passes_
    # its_cross_check), and Dehmer et al.'s points are not wholly held out, for they set
    # the figure's plotting uncertainty (TC-1175). Reported in TC-1177 (0.35 and 0.26
    # of the combined uncertainty), not pinned here.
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


# -- the cross-check of the digitised figure (TC-1175) ---------------------------------

CHECKS = (
    "dehmer_1975/ar_3p",
    "dehmer_1975/niehaus_2p12",
    "dehmer_1975/niehaus_2p32",
    "dehmer_1975/carlson_2p12",
    "dehmer_1975/carlson_2p32",
)
"""The tabulated beta of argon the digitised figure is checked against."""


def test_the_digitised_figure_passes_its_cross_check():
    # The criteria of the maintainer's condition, fixed before the check: every |z| <= 2
    # and the weighted mean offset within two standard errors, z the digitised beta
    # (linear in photon energy, held at the end point's value outside the figure; the
    # larger of the two neighbours' uncertainties) less the tabulated one, over both
    # uncertainties in quadrature, at the middle of an unresolved pair.
    figure = dataset("houlgate_1976/fig1_3p")
    x, beta, spread = (
        figure.abscissa_values(),
        figure.scaled_values(),
        figure.standard_uncertainty(),
    )
    offsets, uncertainties = [], []
    for key in CHECKS:
        table = dataset(key)
        ev = table.abscissa_values()
        if "x_upper" in table.columns:
            ev = (ev + table.column_values("x_upper")) / 2
        for e, value, u in zip(
            ev, table.scaled_values(), table.standard_uncertainty(), strict=True
        ):
            above = min(max(int(np.searchsorted(x, e)), 1), len(x) - 1)
            mine = max(spread[above - 1], spread[above])
            offsets.append(float(np.interp(e, x, beta)) - value)
            uncertainties.append(math.hypot(mine, u))
            assert abs(offsets[-1] / uncertainties[-1]) <= 2
    weights = 1 / np.asarray(uncertainties) ** 2
    mean = float(np.sum(weights * offsets) / np.sum(weights))
    assert abs(mean) <= 2 / math.sqrt(float(np.sum(weights)))
    assert len(offsets) == 14
    # The configuration names the same check datasets.
    checks = pr._recommended_configuration()["Ar"]["figure_checks"]  # type: ignore[index]
    assert tuple(checks["houlgate_1976/fig1_3p"]) == CHECKS


def test_a_figure_that_fails_its_cross_check_is_refused(monkeypatch, fresh_argon):
    # Checked against the 3s beta (near 2 at these energies), the 3p figure fails.
    entry: dict = dict(pr._recommended_configuration()["Ar"])  # type: ignore[arg-type]
    entry["figure_checks"] = {"houlgate_1976/fig1_3p": ["mobus_1993/beta_3s"]}
    configuration = {**pr._recommended_configuration(), "Ar": entry}
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: configuration)
    with pytest.raises(DataError, match="fails its cross-check against mobus_1993"):
        pr.amplitudes("Ar")


def test_an_approved_figure_without_a_cross_check_is_refused(monkeypatch, fresh_argon):
    entry: dict = dict(pr._recommended_configuration()["Ar"])  # type: ignore[arg-type]
    entry["figure_checks"] = {}
    configuration = {**pr._recommended_configuration(), "Ar": entry}
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: configuration)
    with pytest.raises(DataError, match="figure_checks"):
        pr.amplitudes("Ar")


class _Rows:
    """A stand-in for a curated dataset: two rows of a quantity."""

    digitised = "raster"
    columns: ClassVar[dict] = {}

    def __init__(self, x, values, spread):
        self._x, self._v, self._s = (
            np.asarray(a, dtype=float) for a in (x, values, spread)
        )

    def abscissa_values(self):
        return self._x

    def scaled_values(self):
        return self._v

    def standard_uncertainty(self):
        return self._s


def test_checks_that_pass_alone_but_not_together_refuse_the_figure(monkeypatch):
    # Two check sets, one point each at z = -1.5 (within two standard errors alone);
    # together the mean offset is 1.5 sqrt(2) = 2.1 standard errors.
    rows = {
        "fake/figure": _Rows([10.0, 20.0], [0.0, 0.0], [0.3, 0.3]),
        "fake/a": _Rows([12.0], [0.75], [0.4]),
        "fake/b": _Rows([18.0], [0.75], [0.4]),
    }
    monkeypatch.setattr(_catalogue, "dataset", rows.__getitem__)
    pr._figure_cross_check("fake/figure", ("fake/a",))
    pr._figure_cross_check("fake/figure", ("fake/b",))
    with pytest.raises(DataError, match="together"):
        pr._figure_cross_check("fake/figure", ("fake/a", "fake/b"))


# -- the phase uncertainty of section 4.10 ---------------------------------------------


def _measured_axis() -> tuple[np.ndarray, np.ndarray]:
    """Return houlgate_1976's photon energies (eV) from 40 to 80 eV and the axis there.

    sigma(1 + beta)/(omega k), with the 3p cross-section samson_2002's total less
    mobus_1993's 3s (PIFS), both linear in photon energy. The excess left in it
    (satellites, and double ionisation from 43.39 eV) is positive, so the axis is high.
    """
    houlgate = dataset("houlgate_1976/fig1_3p")
    ev, beta = houlgate.abscissa_values(), houlgate.scaled_values()
    keep = (ev >= 40) & (ev <= 80)
    ev, beta = ev[keep], beta[keep]
    samson = dataset("samson_2002/ar_total")
    mobus = dataset("mobus_1993/pifs_3s")
    sigma = np.interp(ev, samson.abscissa_values(), samson.scaled_values())
    sigma = sigma - np.interp(ev, mobus.abscissa_values(), mobus.scaled_values())
    return ev, sigma * (1 + beta) / (ev * np.sqrt(ev - IP))


def _measured_bracket() -> tuple[float, float]:
    """Return the photon energies, eV, either side of the two lowest measured points."""
    ev, axis = _measured_axis()
    lowest = sorted(np.argsort(axis)[:2])
    assert lowest[1] == lowest[0] + 1
    return float(ev[lowest[0] - 1]), float(ev[lowest[1] + 1])


def _stored_sum(
    record: dict, short: np.ndarray, coulomb: float | np.ndarray
) -> np.ndarray:
    """Return R_0 e^{i delta_0} - 2 R_2 e^{i(sigma_2 - sigma_0 + delta_2)}.

    The short-range pieces from the stored record at electron energies ``short``,
    the Coulomb difference at ``coulomb``, written out as arg Gamma(3 - i/k) -
    arg Gamma(1 - i/k) = -atan(1/k) - atan(1/(2k)) (charge 1).
    """
    grid = np.asarray(record["energies"])
    pieces = {
        (name, wave): np.interp(short, grid, np.asarray(record[name][wave]))
        for name in ("radial_dipoles", "phase_shifts")
        for wave in ("0", "2")
    }
    k = np.sqrt(2 * np.asarray(coulomb))
    difference = -np.arctan(1 / k) - np.arctan(1 / (2 * k))
    return pieces["radial_dipoles", "0"] * np.exp(
        1j * pieces["phase_shifts", "0"]
    ) - 2 * pieces["radial_dipoles", "2"] * np.exp(
        1j * (difference + pieces["phase_shifts", "2"])
    )


def _stored_minimum(record: dict) -> float:
    """Return the electron energy, eV, of the stored calculation's minimum on the axis.

    |D|^2 on the axis is proportional to |sum|^2 / k; scanned at 0.0005 eV from 40 to
    80 eV of photon energy.
    """
    ev = np.arange(40.0, 80.0, 0.0005) - IP
    energy = ev * EV
    return float(
        ev[
            np.argmin(
                np.abs(_stored_sum(record, energy, energy)) ** 2 / np.sqrt(energy)
            )
        ]
    )


def test_the_measured_minimum_lies_where_a_parabola_puts_it():
    # Regression: the interval's ends, the points either side of the two lowest
    # (34.28 and 36.55 eV of photoelectron energy).
    below, above = _measured_bracket()
    assert below - IP == pytest.approx(31.99, abs=0.01, rel=0)
    assert above - IP == pytest.approx(39.91, abs=0.01, rel=0)
    # Independent consistency: the parabola through the three lowest points has its
    # vertex inside the interval (at 35.46 eV), and so does the stored calculation's
    # minimum (35.83 eV).
    ev, axis = _measured_axis()
    lowest = int(np.argmin(axis))
    a, b, _ = np.polyfit(ev[lowest - 1 : lowest + 2], axis[lowest - 1 : lowest + 2], 2)
    vertex = -b / (2 * a)
    assert a > 0
    assert below < vertex < above
    assert below - IP < _stored_minimum(_stored()) < above - IP


def _consistency_expected(x: float, delta: float, beta: float, spread: float) -> float:
    """Return the larger change of arg(1 - 2x e^{i Delta}) that moves the calculation's
    beta onto the measured one, over beta +- its uncertainty.

    beta(x, Delta) = (2x^2 - 4x cos Delta)/(1 + 2x^2). Keep Delta: the real roots of
    2(1 - b) y^2 - 4 cos(Delta) y - b = 0 (numpy.roots), the one nearer x; keep x:
    cos Delta' = (2x^2 - b(1 + 2x^2))/(4x), Delta' on the side of Delta. 2001 values
    of b, and the edges where the roots meet: y = cos(Delta)/(1 - b) where the
    discriminant vanishes, Delta' = 0 or pi where cos Delta' = +-1.
    """
    calculated = 1 - 2 * x * cmath.exp(1j * delta)
    c = math.cos(delta)

    def change(y: float, angle: float) -> float:
        return abs(cmath.phase((1 - 2 * y * cmath.exp(1j * angle)) / calculated))

    keep_delta, keep_x = [], []
    for b in np.linspace(beta - spread, beta + spread, 2001):
        roots = [
            r.real
            for r in np.roots([2 * (1 - b), -4 * c, -b])
            if abs(r.imag) < 1e-9 * max(1, abs(r))
        ]
        if roots:
            keep_delta.append(change(min(roots, key=lambda r: abs(r - x)), delta))
        cosine = (2 * x * x - b * (1 + 2 * x * x)) / (4 * x)
        if abs(cosine) <= 1:
            side = 1 if math.remainder(delta, 2 * math.pi) >= 0 else -1
            keep_x.append(change(x, side * math.acos(cosine)))
    for sign in (1, -1):
        edge = (1 + sign * math.sqrt(1 + 8 * c * c)) / 2
        if beta - spread < edge < beta + spread:
            keep_delta.append(change(c / (1 - edge), delta))
        edge = (2 * x * x + sign * 4 * x) / (1 + 2 * x * x)
        if beta - spread < edge < beta + spread:
            keep_x.append(change(x, 0.0 if sign == -1 else math.pi))
    return max(keep_delta + keep_x)


def test_the_phase_uncertainty_follows_section_4_10(argon):
    record = _stored()
    tong = pr.amplitudes("Ar", source="calculated", potential="tong_2005")
    muller = _muller()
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
    # Independent: the displacement term. The stored short-range pieces are displaced
    # by every Delta from the calculated minimum to the measured interval (Delta = the
    # measured less the calculated), taken at e - Delta (held at threshold below it),
    # with the Coulomb difference at e; a scan at 0.0005 eV.
    below, above = (e - IP for e in _measured_bracket())
    calculated = _stored_minimum(record)
    lower, upper = (below - calculated) * EV, (above - calculated) * EV
    displacement = []
    for e in energy:
        step = np.append(np.arange(lower, upper, 0.0005 * EV), upper)
        shifted = np.clip(e - step, 0, None)
        ratio = _stored_sum(record, shifted, e) / _stored_sum(record, np.array([e]), e)
        displacement.append(float(np.max(np.abs(np.angle(ratio)))))
    # Independent: the consistency of the calculation's beta with the measured one.
    houlgate = dataset("houlgate_1976/fig1_3p")
    consistency = []
    for e in energy:
        r0, d0, r2, d2 = _stored_pieces(record, e)
        ev = e / EV + IP
        consistency.append(
            _consistency_expected(
                r2 / r0,
                _coulomb(2, e) + d2 - _coulomb(0, e) - d0,
                float(
                    np.interp(ev, houlgate.abscissa_values(), houlgate.scaled_values())
                ),
                float(
                    np.interp(
                        ev, houlgate.abscissa_values(), houlgate.standard_uncertainty()
                    )
                ),
            )
        )
    expected = np.max(
        [np.full(len(energy), floor), sensitivity, displacement, consistency], axis=0
    )
    # The module scans the displacement at 0.001 eV and the stored grid, this test at
    # 0.0005 eV, and the module samples beta at 201 values, this test at 2001, both with
    # the reality edges: the largest differences lie at the ends of the windows and at
    # the edges, which both evaluate, and between samples the phase changes by less
    # than 0.002 rad (at most 2 rad/eV near threshold over 0.0005 eV; the consistency
    # change over a step of 2u/200 away from an edge).
    assert argon.phase_uncertainties == pytest.approx(expected, abs=2e-3, rel=0)
    # The consistency term dominates everywhere: from 1.30 rad at the first energy to
    # 0.93 rad at the last, against a displacement of 0.36 rad at most and a
    # sensitivity of 0.22 to 0.26 rad.
    assert np.all(np.asarray(consistency) > np.maximum(displacement, sensitivity))
    assert argon.phase_uncertainties[0] == pytest.approx(
        consistency[0], abs=2e-3, rel=0
    )
    assert float(argon.phase_uncertainty(_omega(20.5))) == pytest.approx(
        float(np.interp(20.5 * EV - argon.threshold_au, energy, expected)),
        abs=2e-3,
        rel=0,
    )


def test_a_construction_without_a_real_solution_gives_nothing():
    # With Delta = pi/2 the discriminant of the x construction is 8 b (1 - b), negative
    # for b near 1.5: only the Delta construction moves the calculation onto beta.
    x, beta, spread = -3.0, 1.5, 0.01
    term = pr._consistency_at(x, math.pi / 2, beta, spread)
    assert term == pytest.approx(
        _consistency_expected(x, math.pi / 2, beta, spread), abs=1e-6, rel=0
    )


def test_no_real_solution_at_all_refuses_the_table():
    # With x = 0.1 and Delta = pi/2, beta near 1.9 is out of both constructions' reach.
    with pytest.raises(DataError, match=r"20\.00 eV neither"):
        pr._consistency(
            np.array([19.0, 20.0]),
            np.array([-3.0, 0.1]),
            np.array([math.pi / 2, math.pi / 2]),
            np.array([1.5, 1.9]),
            np.array([0.01, 0.01]),
        )


# -- the inputs the builder refuses ----------------------------------------------------


def test_a_raster_figure_without_an_approval_is_refused(monkeypatch, fresh_argon):
    entry: dict = dict(pr._recommended_configuration()["Ar"])  # type: ignore[arg-type]
    entry["approved_figures"] = {}
    configuration = {**pr._recommended_configuration(), "Ar": entry}
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: configuration)
    with pytest.raises(DataError, match="approved_figures"):
        pr.amplitudes("Ar")


def test_a_raster_dataset_in_any_input_needs_an_approval(monkeypatch, fresh_argon):
    # Data rule 8 holds for every dataset the builder reads, not only the asymmetry
    # parameter: here a raster dataset named as the resonance.
    entry: dict = dict(pr._recommended_configuration()["Ar"])  # type: ignore[arg-type]
    entry["resonance"] = "bachau_1990/fig1a_W2_L2"
    configuration = {**pr._recommended_configuration(), "Ar": entry}
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: configuration)
    with pytest.raises(DataError, match="bachau_1990/fig1a_W2_L2: values read from"):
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
