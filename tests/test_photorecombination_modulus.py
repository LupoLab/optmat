# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The measured modulus alone, and argon's refused amplitude (OEP 12, Q13).

The maintainer's decision on Q13 (2026-12-22): ``modulus(gas)`` serves the measured
modulus on the axis with no phase, for helium, neon and argon (neon's in
tests/test_photorecombination_neon.py); ``amplitudes("Ar")`` refuses, and argon's
measured modulus with the calculated phase is returned only by name,
``amplitudes("Ar", source="calculated_phase")``, status ``comparison``.

Independent checks, recomputed here from the curated datasets: helium's modulus from
samson_1994 through the identity of section 4.5 written out in SI; its range (the
threshold and the last sample below sakamoto_2010's first resonance) and its
uncertainty (half samson_1994's stated relative uncertainty); the numbers the decision
rests on (the calculated beta against the measured one in standard uncertainties, the
ratio of the measured modulus to the calculated one, the stated phase uncertainties).
Equality checks, which hold by construction and pin that the two tables share one
implementation: the modulus tables against the complex tables' moduli. The refusals and
their messages; the synthetic table's checks.
"""

import math
from pathlib import Path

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
    M_E,
)
from optmat.exceptions import ArgumentError, DataError, UnavailableModelError
from optmat.gas import photorecombination as pr
from optmat.gas.gases import Gas

EV = E_CHARGE / AU_ENERGY
"""Hartree per eV."""
ROUNDING = 1e-12
"""Relative tolerance of a quantity formed from the same inputs in a few floating
operations (exp, log, sqrt, interpolation) along two paths: many orders above double
rounding, many below any physical difference."""
EQUAL = 1e-14
"""Relative tolerance of the modulus tables against the complex tables' moduli: the
same function of the same arrays, so equal but for the last bits of the complex
amplitude's modulus (a sum of squares and a square root, two or three ulp)."""
HELIUM_IP = float(dataset("nist_asd_2026/ie_He_I").scaled_values()[0])
"""Helium's first ionisation energy, eV."""


def _omega(ev):
    """Return photon energies in eV as angular frequencies, rad/s."""
    return np.asarray(ev, dtype=float) * E_CHARGE / HBAR


@pytest.fixture
def fresh_tables():
    """Clear the cached measured tables before and after a test that patches them."""
    pr._measured_table.cache_clear()
    pr._modulus_table.cache_clear()
    yield
    pr._measured_table.cache_clear()
    pr._modulus_table.cache_clear()


def _argon_entry() -> dict:
    """Return a copy of argon's configuration, to patch."""
    entry = pr._recommended_configuration()["Ar"]
    assert isinstance(entry, dict)
    return dict(entry)


def _named() -> pr.MeasuredTable:
    table = pr.amplitudes("Ar", source="calculated_phase")
    assert isinstance(table, pr.MeasuredTable)
    return table


def _samson_below_resonance() -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Return samson_1994's rows below sakamoto_2010's first resonance (eV, Mb, rel)."""
    measured = dataset("samson_1994/measured")
    resonance = float(dataset("sakamoto_2010/excess_He").abscissa_values()[0])
    x = measured.abscissa_values()
    below = x < resonance
    values = measured.scaled_values()
    relative = measured.standard_uncertainty() / values
    return x[below], values[below], relative[below], resonance


def _samson_log_log(ev: np.ndarray) -> np.ndarray:
    """Interpolate samson_1994 in log-log between its rows, written out, in Mb."""
    x, y, _, _ = _samson_below_resonance()
    out = []
    for e in np.atleast_1d(ev):
        i = min(max(int(np.searchsorted(x, e, side="right")) - 1, 0), len(x) - 2)
        t = (math.log(e) - math.log(x[i])) / (math.log(x[i + 1]) - math.log(x[i]))
        out.append(math.exp(math.log(y[i]) + t * (math.log(y[i + 1]) - math.log(y[i]))))
    return np.array(out)


# -- what the modulus table is ---------------------------------------------------------


@pytest.mark.parametrize("gas", ["He", "Ar"])
def test_the_modulus_table_has_no_phase(gas):
    table = pr.modulus(gas)
    assert isinstance(table, pr.ModulusTable)
    assert not isinstance(table, pr.RecombinationTable)
    for name in ("amplitude", "amplitude_au", "phase", "phase_uncertainty"):
        assert not hasattr(table, name)
    assert table.identity.status == "provisional"
    assert "no calculated quantity enters it" in table.identity.status_reason
    assert table.identity.name == f"photorecombination/{gas}/{table.subshell}/modulus"
    assert table.identity.kind == "photorecombination_modulus"
    assert table.identity_record()["extras"]["conventions"] == pr.CONVENTIONS
    # No calculated table is among its sources.
    for record in ("tong_2005", "muller_1999", "mcgreevy_1977"):
        assert record not in table.identity.sources


def test_the_subshells_and_thresholds_are_the_measured_ones():
    helium, argon = pr.modulus("He"), pr.modulus("Ar")
    assert (helium.subshell, helium.electrons) == ("1s", 2)
    assert (argon.subshell, argon.electrons) == ("3p", 6)
    assert (helium.angular_momentum, argon.angular_momentum) == (0, 1)
    # g = N / (2l + 1) = 2 for both closed shells (section 4.5).
    assert helium.occupancy == argon.occupancy == 2
    assert helium.threshold == pytest.approx(HELIUM_IP * E_CHARGE, rel=ROUNDING, abs=0)
    ar_ip = float(dataset("nist_asd_2026/ie_Ar_I").scaled_values()[0])
    assert argon.threshold == pytest.approx(ar_ip * E_CHARGE, rel=ROUNDING, abs=0)
    assert helium.gaps == () and argon.gaps == ()


# -- helium: the identity of section 4.5 against samson_1994 ---------------------------


def test_helium_runs_from_threshold_to_the_last_sample_below_the_resonance():
    x, _, _, resonance = _samson_below_resonance()
    helium = pr.modulus("He")
    # samson_1994's first row lies at or below the threshold, so the table starts at
    # the threshold itself (excluded); its last below the 2snp resonance is 59 eV.
    assert x[0] <= HELIUM_IP
    assert x[-1] == 59.0
    assert resonance > x[-1]
    ((low, high),) = helium.intervals
    to_ev = HBAR / E_CHARGE
    assert low * to_ev == pytest.approx(HELIUM_IP, rel=ROUNDING, abs=0)
    assert high * to_ev == pytest.approx(59.0, rel=ROUNDING, abs=0)
    assert helium.limits[0] == ""
    assert "sakamoto_2010/excess_He" in helium.limits[1]
    assert "59.00 eV" in helium.limits[1]
    with pytest.raises(ArgumentError, match="at or below the threshold"):
        helium.modulus(_omega(HELIUM_IP))
    with pytest.raises(UnavailableModelError, match="ends at its last sample below"):
        helium.modulus(_omega(59.5))


@pytest.mark.parametrize("ev", [24.6, 25.0, 30.0, 45.0, 50.0, 58.9])
def test_helium_modulus_is_samsons_cross_section_through_the_identity(ev):
    # |D|^2 = sigma (1 + beta) hbar / (16 pi^3 g alpha m_e omega k), beta = 2 for an
    # s shell, g = 2, written out in SI with samson_1994 interpolated here.
    helium = pr.modulus("He")
    omega = _omega(ev)
    k = math.sqrt(2 * M_E * (ev - HELIUM_IP) * E_CHARGE) / HBAR
    sigma = float(_samson_log_log(np.array([ev]))[0]) * 1e-22
    expected = math.sqrt(
        sigma * 3 * HBAR / (16 * math.pi**3 * 2 * pr.ALPHA * M_E * omega * k)
    )
    assert float(helium.modulus(omega)) == pytest.approx(expected, rel=ROUNDING, abs=0)
    assert float(helium.cross_section(omega)) == pytest.approx(
        sigma, rel=ROUNDING, abs=0
    )
    assert float(helium.asymmetry_parameter(omega)) == 2.0
    assert float(helium.wavevector(omega)) == pytest.approx(k, rel=ROUNDING, abs=0)
    # The atomic-unit forms are the same quantities.
    omega_au = ev * EV
    assert float(helium.modulus_au(omega_au)) * BOHR_RADIUS**2.5 == pytest.approx(
        expected, rel=ROUNDING, abs=0
    )
    assert float(helium.cross_section_au(omega_au)) * BOHR_RADIUS**2 == pytest.approx(
        sigma, rel=ROUNDING, abs=0
    )
    # The uncertainty: half the stated relative uncertainty of the cross-section
    # (section 4.10 with beta exact), linear in photon energy.
    x, _, relative, _ = _samson_below_resonance()
    assert float(helium.modulus_uncertainty(omega)) == pytest.approx(
        float(np.interp(ev, x, relative)) / 2, rel=ROUNDING, abs=0
    )


def test_helium_equals_its_recommended_table_where_both_exist():
    helium, recommended = pr.modulus("He"), pr.amplitudes("He")
    assert isinstance(recommended, pr.MeasuredTable)
    ((low, high),) = recommended.intervals
    omega = np.linspace(low, high, 2001)
    assert helium.modulus(omega) == pytest.approx(
        np.abs(recommended.amplitude(omega)), rel=EQUAL, abs=0
    )
    assert helium.modulus_uncertainty(omega) == pytest.approx(
        recommended.modulus_uncertainty(omega), rel=EQUAL, abs=0
    )
    assert helium.cross_section(omega) == pytest.approx(
        recommended.cross_section(omega), rel=EQUAL, abs=0
    )


def test_argon_equals_the_named_table_everywhere():
    argon, named = pr.modulus("Ar"), _named()
    assert argon.intervals == named.intervals
    ((low, high),) = argon.intervals
    omega = np.linspace(low, high, 2001)
    assert argon.modulus(omega) == pytest.approx(
        np.abs(named.amplitude(omega)), rel=EQUAL, abs=0
    )
    for name in ("modulus_uncertainty", "cross_section", "asymmetry_parameter"):
        assert getattr(argon, name)(omega) == pytest.approx(
            getattr(named, name)(omega), rel=EQUAL, abs=0
        )
    # The array shape is kept.
    grid = omega[:6].reshape(2, 3)
    assert argon.modulus(grid).shape == (2, 3)
    assert argon.modulus_uncertainty(grid).shape == (2, 3)


def test_building_argons_modulus_reads_no_calculation(fresh_tables, monkeypatch):
    # (fresh_tables first, so that the patches are undone before it clears the caches.)
    # The modulus needs neither the calculated table nor any term of the phase
    # uncertainty (the measured minimum is not an input of the modulus).
    expected = pr.modulus("Ar").modulus(_omega([16.54, 21.22, 25.99]))
    pr._modulus_table.cache_clear()

    def forbidden(*_args, **_kwargs):
        raise AssertionError("called in building the modulus table")

    for name in (
        "_calculated_table",
        "_measured_table",
        "_displacement",
        "_consistency",
        "_calculated_minimum",
        "_measured_minimum",
    ):
        monkeypatch.setattr(pr, name, forbidden)
    rebuilt = pr.modulus("Ar")
    assert rebuilt.modulus(_omega([16.54, 21.22, 25.99])) == pytest.approx(
        expected, rel=EQUAL, abs=0
    )


# -- the decision: argon's complex amplitude is refused --------------------------------


def test_argons_amplitude_is_refused_with_the_decision():
    with pytest.raises(UnavailableModelError) as refused:
        pr.amplitudes("Ar")
    reason = str(refused.value)
    entry = pr._recommended_configuration()["Ar"]
    assert isinstance(entry, dict)
    assert reason.startswith("Ar has no recommended photorecombination table: ")
    assert str(entry["decision"]) in reason
    assert "2026-12-22" in reason and "Q13" in reason
    assert 'modulus("Ar")' in reason
    assert 'amplitudes("Ar", source="calculated_phase")' in reason


def test_the_named_table_is_the_comparison_and_takes_its_own_potential():
    named = _named()
    assert named.identity.status == "comparison"
    assert named.identity.name == "photorecombination/Ar/3p/calculated_phase"
    assert pr.amplitudes("Ar", source="calculated_phase", potential="muller_1999") is (
        named
    )
    with pytest.raises(UnavailableModelError, match="'muller_1999' only, not 'tong_"):
        pr.amplitudes("Ar", source="calculated_phase", potential="tong_2005")


@pytest.mark.parametrize(
    ("gas", "match"),
    [
        ("He", r'served with its phase in the recommended table, amplitudes\("He"\)'),
        ("Ne", r'no complex amplitude of any kind.*modulus\("Ne"\)'),
        ("Kr", "4p subshell"),
        ("Xe", "5p subshell"),
    ],
)
def test_the_named_keyword_refuses_every_other_gas(gas, match):
    with pytest.raises(UnavailableModelError, match="kept for comparison") as refused:
        pr.amplitudes(gas, source="calculated_phase")
    assert refused.match(match)


def test_the_reasons_of_the_decision_hold(fresh_tables):
    # Recomputed here, not pinned: what the decision's text says in words.
    named = _named()
    muller = pr.amplitudes("Ar", source="calculated", potential="muller_1999")
    tong = pr.amplitudes("Ar", source="calculated", potential="tong_2005")
    assert isinstance(muller, pr.CalculatedTable)
    assert isinstance(tong, pr.CalculatedTable)
    ((low, high),) = named.intervals
    omega = np.linspace(low, high, 501)
    beta = named.asymmetry_parameter(omega)
    spread = np.interp(
        omega / AU_ANGULAR_FREQUENCY,
        named.asymmetry_energies,
        named.asymmetry_uncertainties,
    )
    # "several standard uncertainties above the measured one", everywhere.
    excess = muller.asymmetry_parameter(omega) - beta
    assert np.all(excess / spread > 2.5)
    # "departing from the measured one by tens of per cent", in both potentials.
    for calculated in (muller, tong):
        ratio = np.abs(named.amplitude(omega)) / np.abs(calculated.amplitude(omega))
        assert ratio.min() < 0.7 and ratio.max() > 1.3
    # "about a radian or more, against hundredths of a radian for helium's".
    assert named.phase_uncertainty(omega).min() > 0.9
    helium = pr.amplitudes("He")
    assert isinstance(helium, pr.MeasuredTable)
    ((h_low, h_high),) = helium.intervals
    assert helium.phase_uncertainty(np.linspace(h_low, h_high, 501)).max() < 0.03


# -- the gases without a modulus, and what is not a rare gas ---------------------------


@pytest.mark.parametrize(
    ("gas", "match"),
    [
        ("Kr", r"holland_1982.*no measured partial cross-section of its 4p"),
        ("Xe", r"holland_1982.*no measured partial cross-section of its 5p"),
    ],
)
def test_the_other_rare_gases_have_no_modulus(gas, match):
    with pytest.raises(
        UnavailableModelError,
        match=f"^{gas} has no measured photorecombination modulus",
    ) as refused:
        pr.modulus(gas)
    assert refused.match(match)


@pytest.mark.parametrize(
    ("gas", "match"),
    [
        ("N2", "is a molecule"),
        ("H", r"hydrogenic\(charge=1\)"),
        ("He+", r"hydrogenic\(charge=2\)"),
        ("Ar+", "OEP 11"),
    ],
)
def test_molecules_and_ions_have_no_modulus(gas, match):
    with pytest.raises(UnavailableModelError, match=match):
        pr.modulus(gas)


def test_a_gas_without_a_reason_is_a_data_error(monkeypatch):
    configuration = {
        key: value
        for key, value in pr._recommended_configuration().items()
        if key != "no_modulus"
    }
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: configuration)
    with pytest.raises(DataError, match=r"no reason why Kr .*\[no_modulus\]"):
        pr.modulus("Kr")


def test_a_channel_without_its_electrons_is_a_data_error(monkeypatch, fresh_tables):
    channel = pr._calculated_configuration()["Ar"]
    assert isinstance(channel, dict)
    configuration = {
        **pr._calculated_configuration(),
        "Ar": {key: value for key, value in channel.items() if key != "electrons"},
    }
    monkeypatch.setattr(pr, "_calculated_configuration", lambda: configuration)
    with pytest.raises(DataError, match="must both describe the channel"):
        pr.modulus("Ar")


def test_an_unknown_decision_is_a_data_error(monkeypatch, fresh_tables):
    entry = _argon_entry()
    entry["amplitude"] = "maybe"
    configuration = {**pr._recommended_configuration(), "Ar": entry}
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: configuration)
    with pytest.raises(
        DataError, match="'recommended', 'comparison' or 'none', got 'maybe'"
    ):
        pr.amplitudes("Ar")


def test_the_decision_is_the_configurations(monkeypatch, fresh_tables):
    # Set to "recommended", argon's table E is returned by default, provisional, and
    # the named keyword refuses it: the code holds no gas's decision.
    entry = _argon_entry()
    entry["amplitude"] = "recommended"
    configuration = {**pr._recommended_configuration(), "Ar": entry}
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: configuration)
    table = pr.amplitudes("Ar")
    assert isinstance(table, pr.MeasuredTable)
    assert table.identity.status == "provisional"
    assert table.identity.name == "photorecombination/Ar/3p/recommended"
    with pytest.raises(UnavailableModelError, match="kept for comparison"):
        pr.amplitudes("Ar", source="calculated_phase")


def test_an_s_shell_cross_section_above_threshold_names_its_start(
    monkeypatch, fresh_tables
):
    # Referred to a threshold below samson_1994's first sample, helium's modulus
    # starts at that sample, with the reason.
    first = float(dataset("samson_1994/measured").abscissa_values()[0])
    monkeypatch.setattr(pr, "_threshold_au", lambda _key: (first - 1.0) * EV)
    table = pr.modulus("He")
    assert table.energy_range[0] == pytest.approx(1.0 * EV, rel=ROUNDING, abs=0)
    assert "starts at its first sample" in table.limits[0]
    with pytest.raises(UnavailableModelError, match="starts at its first sample"):
        table.modulus(_omega(first - 0.5))


# -- the synthetic table: its checks and its gaps --------------------------------------


def _synthetic(**changes) -> pr.ModulusTable:
    """Return a synthetic p-shell modulus table on 0.05 to 0.35 hartree."""
    photon = 0.58 + np.array([0.0, 0.1, 0.2, 0.3, 0.4])
    arguments = {
        "material": "Ar",
        "subshell": "3p",
        "electrons": 6,
        "threshold_au": 0.58,
        "energy_range": (0.05, 0.35),
        "cross_section_energies": photon,
        "cross_sections": np.array([10.0, 8.0, 5.0, 3.0, 2.0]),
        "cross_section_uncertainties": np.array([0.03, 0.03, 0.04, 0.05, 0.05]),
        "asymmetry_energies": photon,
        "asymmetries": np.array([0.5, 0.8, 1.2, 0.2, -0.4]),
        "asymmetry_uncertainties": np.array([0.05, 0.05, 0.1, 0.1, 0.1]),
        "sources": ("synthetic",),
    }
    arguments.update(changes)
    return pr.ModulusTable(**arguments)


def test_a_synthetic_modulus_follows_the_identity():
    table = _synthetic()
    energy = np.array([0.05, 0.13, 0.2, 0.31, 0.35])
    omega_au = table.threshold_au + energy
    sigma = np.exp(
        np.interp(
            np.log(omega_au),
            np.log(table.cross_section_energies),
            np.log(table.cross_sections),
        )
    )
    beta = np.interp(omega_au, table.asymmetry_energies, table.asymmetries)
    left = (
        16
        * math.pi**3
        * 2
        * pr.ALPHA
        * omega_au
        * np.sqrt(2 * energy)
        * table.modulus_au(omega_au) ** 2
    )
    assert left == pytest.approx(sigma * (1 + beta), rel=ROUNDING, abs=0)
    u_sigma = np.interp(
        omega_au, table.cross_section_energies, [0.03] * 2 + [0.04] + [0.05] * 2
    )
    u_beta = np.interp(omega_au, table.asymmetry_energies, [0.05] * 2 + [0.1] * 3)
    assert table.modulus_uncertainty(omega_au * AU_ANGULAR_FREQUENCY) == pytest.approx(
        0.5 * np.hypot(u_sigma, u_beta / (1 + beta)), rel=ROUNDING, abs=0
    )


def test_a_gap_of_the_modulus_is_refused_and_listed():
    table = _synthetic(modulus_gaps=((0.1, 0.12, "a resonance"),))
    (gap,) = table.gaps
    assert (gap.quantity, gap.reason) == ("amplitude", "a resonance")
    assert gap.lower == pytest.approx(
        (0.58 + 0.1) * AU_ANGULAR_FREQUENCY, rel=ROUNDING, abs=0
    )
    assert len(table.intervals) == 2
    inside = (table.threshold_au + 0.11) * AU_ANGULAR_FREQUENCY
    for call in (
        table.modulus,
        table.modulus_uncertainty,
        table.cross_section,
        table.asymmetry_parameter,
        table.wavevector,
    ):
        with pytest.raises(UnavailableModelError, match="in a gap of the table: a res"):
            call(inside)


def test_a_table_without_limits_refuses_beyond_its_range_plainly():
    beyond = (0.58 + 0.38) * AU_ANGULAR_FREQUENCY
    with pytest.raises(UnavailableModelError, match=r"qualified intervals .* rad/s$"):
        _synthetic().modulus(beyond)
    with pytest.raises(ArgumentError, match="must be finite"):
        _synthetic().modulus(np.array([np.nan]))


@pytest.mark.parametrize(
    ("changes", "match"),
    [
        ({"energy_range": (-0.01, 0.35)}, "the range must be finite"),
        ({"energy_range": (0.2, 0.1)}, "the range must be finite"),
        ({"energy_range": (0.05, math.inf)}, "the range must be finite"),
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
        ({"asymmetries": np.array([0.5, 0.8, np.nan, 0.2, -0.4])}, "asymmetry param"),
        ({"modulus_gaps": ((0.2, 0.1, "x"),)}, "gaps must be disjoint"),
        ({"modulus_gaps": ((0.3, 0.4, "x"),)}, "gaps must be disjoint"),
        ({"electrons": 7}, "7 electrons in a subshell of l = 1"),
        ({"subshell": "3x"}, "3x"),
        ({"threshold_au": 0.0}, "the threshold must be finite and positive"),
    ],
)
def test_an_inconsistent_modulus_table_is_a_data_error(changes, match):
    with pytest.raises(DataError, match=match):
        _synthetic(**changes)


def test_a_modulus_table_may_start_at_the_threshold():
    # Unlike table E, whose phase starts above it, the modulus may start at the
    # threshold (excluded): helium's does.
    table = _synthetic(energy_range=(0.0, 0.35))
    assert table.intervals[0][0] == pytest.approx(
        0.58 * AU_ANGULAR_FREQUENCY, rel=ROUNDING, abs=0
    )
    assert float(table.modulus_au(0.58 + 1e-6)) > 0


def test_the_gallery_and_the_manual_name_the_modulus():
    root = Path(__file__).resolve().parents[1]
    page = " ".join(
        (root / "docs" / "photorecombination.md").read_text(encoding="utf-8").split()
    )
    assert 'pr.modulus("Ar")' in page
    assert 'source="calculated_phase"' in page
    gallery = (
        root / "docs" / "gallery" / "ionisation" / "plot_photorecombination_argon.py"
    )
    assert 'pr.modulus("Ar")' in gallery.read_text(encoding="utf-8")


def _page() -> str:
    root = Path(__file__).resolve().parents[1]
    return " ".join(
        (root / "docs" / "photorecombination.md").read_text(encoding="utf-8").split()
    )


def test_the_manual_prints_the_modulus_tables_numbers():
    page = _page()
    argon = pr.modulus("Ar")
    for ev in (16.54, 18.0, 21.22, 23.0, 25.99):
        omega = _omega(ev)
        row = (
            f"| {ev:.2f} | {float(argon.modulus(omega)):.3e} | "
            f"{100 * float(argon.modulus_uncertainty(omega)):.1f} % | "
            f"{float(argon.asymmetry_parameter(omega)):.2f} |"
        )
        assert row in page
    helium = pr.modulus("He")
    ((_, high),) = helium.intervals
    assert f"from its threshold to {high * HBAR / E_CHARGE:.2f} eV" in page
    low = float(helium.modulus_uncertainty(_omega(30.0)))
    top = float(helium.modulus_uncertainty(_omega(55.0)))
    assert f"{100 * low:.2f} % to 48 eV and {100 * top:.2f} % from 49 eV" in page


def _coulomb_s(energy: float) -> float:
    """Return the s wave's Coulomb phase arg Gamma(1 - i/k), Z = 1, electron energy."""
    return float(mp.arg(mp.gamma(1 - 1j / math.sqrt(2 * energy))))


def test_the_manual_prints_the_reasons_of_the_decision(fresh_tables):
    page = _page()
    named = _named()
    muller = pr.amplitudes("Ar", source="calculated", potential="muller_1999")
    tong = pr.amplitudes("Ar", source="calculated", potential="tong_2005")
    assert isinstance(muller, pr.CalculatedTable)
    assert isinstance(tong, pr.CalculatedTable)
    ((low, high),) = named.intervals
    # A grid of 4001 points: beta's nodes are 0.2 to 1.3 eV apart, so the extremes of
    # the excess and of its ratio to the uncertainty (both piecewise smooth) are found
    # to far better than the two printed digits.
    omega = np.linspace(low, high, 4001)
    spread = np.interp(
        omega / AU_ANGULAR_FREQUENCY,
        named.asymmetry_energies,
        named.asymmetry_uncertainties,
    )
    excess = muller.asymmetry_parameter(omega) - named.asymmetry_parameter(omega)
    z = excess / spread
    assert f"lies {excess.min():.2f} to {excess.max():.2f} above" in page
    assert f"{z.min():.1f} to {z.max():.1f} standard uncertainties" in page
    ratios = []
    for calculated in (muller, tong):
        ratios.append(
            [
                float(abs(named.amplitude(_omega(ev))))
                / float(abs(calculated.amplitude(_omega(ev))))
                for ev in (16.54, 21.22, 25.99)
            ]
        )
    (m1, m2, m3), (t1, t2, t3) = ratios
    assert (
        f"is {m1:.2f} at 16.54 eV, {m2:.2f} at 21.22 eV and {m3:.2f} at 25.99" in page
    )
    assert f"(Tong and Lin's: {t1:.2f}, {t2:.2f} and {t3:.2f})" in page
    phase = named.phase_uncertainty(omega)
    helium = pr.amplitudes("He")
    assert isinstance(helium, pr.MeasuredTable)
    ((h_low, h_high),) = helium.intervals
    h_phase = helium.phase_uncertainty(np.linspace(h_low, h_high, 2001))
    assert (
        f"{phase.min():.2f} to {phase.max():.2f} rad across the range, against "
        f"helium's {h_phase.min():.3f} to {h_phase.max():.3f} rad"
    ) in page
    # The phase's change over the range, unwrapped on the grid (whose steps, far
    # below pi, leave no doubt about the branch), and the part of it that the exact
    # Coulomb phase gives.
    unwrapped = np.unwrap(named.phase(omega))
    change = unwrapped[-1] - unwrapped[0]
    ends = (
        low / AU_ANGULAR_FREQUENCY - named.threshold_au,
        high / AU_ANGULAR_FREQUENCY - named.threshold_au,
    )
    coulomb = _coulomb_s(ends[1]) - _coulomb_s(ends[0])
    assert np.max(np.abs(np.diff(unwrapped))) < 0.1
    assert f"Of its change of {change:.2f} rad" in page
    assert f"which is exact, gives {coulomb:.2f} rad, two thirds" in page
    assert round(coulomb / change * 3) == 2


def test_the_registry_of_gases_is_the_rare_gases():
    # The lookup's refusals rest on this set; a new rare gas would need its reason.
    assert set(pr._RARE_GASES) == {Gas.He, Gas.Ne, Gas.Ar, Gas.Kr, Gas.Xe}
