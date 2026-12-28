# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Neon's measured modulus, ``modulus("Ne")``, and its refused amplitude (OEP 12).

Neon has a modulus table and no complex amplitude of any kind (the maintainer's
decisions on Q13 and Q39, 2026-12-22): its one calculated phase fails the gate. The
modulus is bizau_1995's 2p partial cross-section with the measured asymmetry parameter:
Dehmer et al.'s printed points where they exist, and Codling et al.'s digitised figure
everywhere else (the maintainer's decision on Q53: printed points take precedence, data
rule 8). The table refuses 42 to 54 eV, over the 2s -> np and doubly excited resonances.

Independent checks, recomputed here from the curated datasets without the module's
interpolation: the identity of section 4.5 written out in SI; the nodes (the printed
points in place of the figure's within its abscissa uncertainty, nothing inside the
gap); the range, the gap and its margins; V10 against the two replaced figure points;
the cost of linear interpolation against the compiled curve's shape; the comparison
with that curve and with Tong and Lin's one-electron table (reported only). The
refusals and their messages; the configuration's branches.
"""

import itertools
import math
import tomllib
from pathlib import Path

import numpy as np
import pytest

from optmat._catalogue import dataset
from optmat.constants import AU_ENERGY, BOHR_RADIUS, E_CHARGE, HBAR, M_E
from optmat.exceptions import DataError, UnavailableModelError
from optmat.gas import photorecombination as pr
from optmat.gas.gases import Gas

ROOT = Path(__file__).resolve().parents[1]
EV = E_CHARGE / AU_ENERGY
"""Hartree per eV."""
ROUNDING = 1e-12
"""Relative tolerance of a quantity formed from the same inputs in a few floating
operations (exp, log, sqrt, interpolation) along two paths: many orders above double
rounding, many below any physical difference."""
NEON_IP = float(dataset("nist_asd_2026/ie_Ne_I").scaled_values()[0])
"""Neon's first ionisation energy (the 2P3/2 threshold), eV."""
FIGURE = "codling_1976/fig1_2p"
PRINTED = "dehmer_1975/ne_2p"
GAP = (42.0, 54.0)
"""The gap of neon's table, eV, as configured (checked against the configuration)."""


def _omega(ev):
    """Return photon energies in eV as angular frequencies, rad/s."""
    return np.asarray(ev, dtype=float) * E_CHARGE / HBAR


def _entry() -> dict:
    entry = pr._recommended_configuration()["Ne"]
    assert isinstance(entry, dict)
    return dict(entry)


@pytest.fixture
def fresh_tables():
    """Clear the cached tables before and after a test that patches them."""
    pr._measured_table.cache_clear()
    pr._modulus_table.cache_clear()
    yield
    pr._measured_table.cache_clear()
    pr._modulus_table.cache_clear()


def _patched(monkeypatch, **changes) -> None:
    """Replace neon's configuration with one changed as given."""
    configuration = {**pr._recommended_configuration(), "Ne": {**_entry(), **changes}}
    monkeypatch.setattr(pr, "_recommended_configuration", lambda: configuration)


def _in_gap(ev: np.ndarray) -> np.ndarray:
    return (ev > GAP[0]) & (ev < GAP[1])


def _sigma_nodes() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return bizau_1995's 2p rows outside the gap (eV, Mb, relative uncertainty)."""
    measured = dataset("bizau_1995/ne_2p")
    x, y = measured.abscissa_values(), measured.scaled_values()
    relative = measured.standard_uncertainty() / y
    keep = ~_in_gap(x)
    return x[keep], y[keep], relative[keep]


def _beta_nodes() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return neon's beta nodes, formed here: printed points first, nothing in the gap.

    Every printed point is a node; a figure point within 0.76 eV of one (the figure's
    abscissa uncertainty, TC-1192) gives way to it; no point inside the gap is a node.
    """
    figure, printed = dataset(FIGURE), dataset(PRINTED)
    fx, px = figure.abscissa_values(), printed.abscissa_values()
    far = np.array([np.min(np.abs(px - x)) > 0.76 for x in fx])
    x = np.concatenate((fx[far], px))
    beta = np.concatenate((figure.scaled_values()[far], printed.scaled_values()))
    spread = np.concatenate(
        (figure.standard_uncertainty()[far], printed.standard_uncertainty())
    )
    order = np.argsort(x)
    x, beta, spread = x[order], beta[order], spread[order]
    keep = ~_in_gap(x)
    return x[keep], beta[keep], spread[keep]


def _piecewise(ev: float, x: np.ndarray, y: np.ndarray, *, log: bool) -> float:
    """Interpolate between neighbouring nodes, written out (log-log or linear)."""
    i = min(max(int(np.searchsorted(x, ev, side="right")) - 1, 0), len(x) - 2)
    f = math.log if log else (lambda v: v)
    t = (f(ev) - f(x[i])) / (f(x[i + 1]) - f(x[i]))
    if log:
        return math.exp(math.log(y[i]) + t * (math.log(y[i + 1]) - math.log(y[i])))
    return float(y[i] + t * (y[i + 1] - y[i]))


def _modulus_si(ev: float, sigma_mb: float, beta: float) -> float:
    """Return |D| in m^(5/2) by section 4.5 in SI, g = 2 (a closed p shell)."""
    omega = float(_omega(ev))
    k = math.sqrt(2 * M_E * (ev - NEON_IP) * E_CHARGE) / HBAR
    return math.sqrt(
        sigma_mb
        * 1e-22
        * (1 + beta)
        * HBAR
        / (16 * math.pi**3 * 2 * pr.ALPHA * M_E * omega * k)
    )


# -- what the table is -----------------------------------------------------------------


def test_neons_modulus_table_is_measured_and_has_no_phase():
    neon = pr.modulus("Ne")
    assert isinstance(neon, pr.ModulusTable)
    for name in ("amplitude", "amplitude_au", "phase", "phase_uncertainty"):
        assert not hasattr(neon, name)
    assert neon.identity.status == "provisional"
    assert neon.identity.name == "photorecombination/Ne/2p/modulus"
    assert (neon.subshell, neon.electrons, neon.occupancy) == ("2p", 6, 2)
    assert neon.threshold == pytest.approx(NEON_IP * E_CHARGE, rel=ROUNDING, abs=0)
    assert set(neon.identity.sources) == {
        "bizau_1995",
        "sakamoto_2010",
        "codling_1976",
        "dehmer_1975",
        "nist_asd_2026",
    }
    # The digitised figure enters by the maintainer's recorded approval.
    ((figure, approval),) = neon.approved_figures
    assert figure == FIGURE
    assert "2026-12-22" in approval and "cross-checked" in approval
    reason = neon.identity.status_reason
    assert "no calculated quantity enters it" in reason
    assert "experimental problems with low-energy electrons" in reason
    assert "first three points could not be read" in reason


def test_the_gap_is_the_configured_one():
    ((lower, upper, _),) = pr._entry_gaps(_entry())
    assert (lower, upper) == GAP


# -- the identity of section 4.5, written out ------------------------------------------


@pytest.mark.parametrize(
    "ev", [22.41, 24.0, 26.86, 30.0, 35.0, 40.81, 41.5, 54.0, 60.0, 80.0, 102.8]
)
def test_neons_modulus_is_the_measurements_through_the_identity(ev):
    neon = pr.modulus("Ne")
    sx, sy, srel = _sigma_nodes()
    bx, by, beta_u = _beta_nodes()
    sigma = _piecewise(ev, sx, sy, log=True)
    beta = _piecewise(ev, bx, by, log=False)
    omega = _omega(ev)
    expected = _modulus_si(ev, sigma, beta)
    assert float(neon.modulus(omega)) == pytest.approx(expected, rel=ROUNDING, abs=0)
    assert float(neon.modulus_au(ev * EV)) * BOHR_RADIUS**2.5 == pytest.approx(
        expected, rel=ROUNDING, abs=0
    )
    assert float(neon.cross_section(omega)) == pytest.approx(
        sigma * 1e-22, rel=ROUNDING, abs=0
    )
    assert float(neon.asymmetry_parameter(omega)) == pytest.approx(
        beta, rel=ROUNDING, abs=ROUNDING
    )
    # Section 4.10: half the quadrature sum of the relative uncertainties, each
    # interpolated linearly in photon energy.
    u_sigma = _piecewise(ev, sx, srel, log=False)
    u_beta = _piecewise(ev, bx, beta_u, log=False)
    assert float(neon.modulus_uncertainty(omega)) == pytest.approx(
        0.5 * math.hypot(u_sigma, u_beta / (1 + beta)), rel=ROUNDING, abs=0
    )


def test_the_nodes_put_printed_points_first_and_none_in_the_gap():
    neon = pr.modulus("Ne")
    bx, by, beta_u = _beta_nodes()
    assert neon.asymmetry_energies / EV == pytest.approx(bx, rel=ROUNDING, abs=0)
    assert np.array_equal(neon.asymmetries, by)
    assert np.array_equal(neon.asymmetry_uncertainties, beta_u)
    # Dehmer et al.'s 26.86 and 40.81 eV replace the figure's 26.36 and 40.38 eV; their
    # 48.37 eV lies inside the gap and is not a node, nor the figure's 44.70 eV.
    printed = dataset(PRINTED).abscissa_values()
    assert np.sum(np.isin(bx, printed)) == 2
    assert _in_gap(printed).sum() == 1
    figure = dataset(FIGURE).abscissa_values()
    replaced = figure[[np.min(np.abs(printed - x)) <= 0.76 for x in figure]]
    assert replaced == pytest.approx([26.363, 40.379], rel=0, abs=1e-9)
    assert not np.any(np.isin(replaced, bx))
    assert np.any(_in_gap(figure)) and not np.any(_in_gap(bx))
    sx, _, _ = _sigma_nodes()
    assert neon.cross_section_energies / EV == pytest.approx(sx, rel=ROUNDING, abs=0)
    # bizau_1995's rows at 42 and 54 eV, the gap's edges, are nodes; 44 to 52 eV not.
    assert {42.0, 54.0} <= set(sx)
    assert not np.any(_in_gap(sx))


def test_the_replacement_distance_is_the_figures_abscissa_uncertainty():
    # The configured 0.76 eV is the figure's stated abscissa uncertainty, in its record.
    entry = _entry()
    assert entry["asymmetry_printed"] == PRINTED
    assert entry["printed_within_ev"] == 0.76
    record = (ROOT / "src/optmat/data/sources/codling_1976.toml").read_text(
        encoding="utf-8"
    )
    assert "0.76 eV together" in " ".join(record.split())
    assert "codling_1976" in str(entry["printed_within_reason"])


# -- the range, the lower limit and the gap ------------------------------------------


def test_neon_runs_from_the_figures_first_point_to_its_last():
    neon = pr.modulus("Ne")
    figure = dataset(FIGURE).abscissa_values()
    to_ev = HBAR / E_CHARGE
    (low, gap_low), (gap_high, high) = neon.intervals
    assert low * to_ev == pytest.approx(figure[0], rel=ROUNDING, abs=0)
    assert high * to_ev == pytest.approx(figure[-1], rel=ROUNDING, abs=0)
    assert (gap_low * to_ev, gap_high * to_ev) == pytest.approx(
        GAP, rel=ROUNDING, abs=0
    )
    # The lower limit is the configuration's, at the figure's first point; its reason
    # says what is doubtful there.
    assert _entry()["start_ev"] == figure[0]
    assert "configured lower limit" in neon.limits[0]
    assert "low-energy electrons" in neon.limits[0]
    assert "102.89 eV" in neon.limits[1]
    with pytest.raises(UnavailableModelError, match="low-energy electrons"):
        neon.modulus(_omega(22.0))
    with pytest.raises(UnavailableModelError, match="ends at its last point"):
        neon.modulus(_omega(103.5))


def test_the_lower_limit_is_one_line_of_configuration(monkeypatch, fresh_tables):
    reference = pr.modulus("Ne")
    above = _omega([26.9, 30.0, 41.0, 60.0, 100.0])
    expected = reference.modulus(above)
    pr._modulus_table.cache_clear()
    _patched(monkeypatch, start_ev=26.363)
    later = pr.modulus("Ne")
    assert later.intervals[0][0] * HBAR / E_CHARGE == pytest.approx(
        26.363, rel=ROUNDING, abs=0
    )
    # Above the new start nothing changes: the nodes below it stay nodes.
    assert np.array_equal(later.modulus(above), expected)
    with pytest.raises(UnavailableModelError, match="configured lower limit"):
        later.modulus(_omega(25.0))


def test_a_lower_limit_below_the_data_gives_way_to_them(monkeypatch, fresh_tables):
    _patched(monkeypatch, start_ev=20.0)
    neon = pr.modulus("Ne")
    assert "asymmetry parameter starts at its first point" in neon.limits[0]
    assert neon.intervals[0][0] * HBAR / E_CHARGE == pytest.approx(
        dataset(FIGURE).abscissa_values()[0], rel=ROUNDING, abs=0
    )


def test_the_gap_is_refused_with_its_reason_and_listed():
    neon = pr.modulus("Ne")
    (gap,) = neon.gaps
    assert gap.quantity == "amplitude"
    assert (gap.lower * HBAR / E_CHARGE, gap.upper * HBAR / E_CHARGE) == pytest.approx(
        GAP, rel=ROUNDING, abs=0
    )
    for ev in (42.5, 45.0, 48.37, 53.9):
        for call in (
            neon.modulus,
            neon.modulus_uncertainty,
            neon.cross_section,
            neon.asymmetry_parameter,
            neon.wavevector,
        ):
            with pytest.raises(UnavailableModelError, match="in a gap of the table"):
                call(_omega(ev))
    # The edges themselves are served (the gap is open).
    assert np.all(neon.modulus(_omega([42.0, 54.0])) > 0)


def test_the_gap_covers_the_structure_with_its_margins():
    # The 2s -> np resonances, in the gap with more than the figure's 0.76 eV abscissa
    # uncertainty on each side; the numbers the reason quotes are the dataset's.
    rows = dataset("sakamoto_2010/resonance_2s_Ne").abscissa_values()
    assert rows.min() - GAP[0] > 0.76 and GAP[1] - rows.max() > 0.76
    reason = pr.modulus("Ne").gaps[0].reason
    assert f"{rows.min():.2f} to {rows.max():.2f} eV" in reason
    # The averaged gap that optmat.gas.euv declares over the same structure (TC-1113)
    # lies inside it; its lower bound is 1 eV below Chan et al.'s lowest structure.
    with (ROOT / "src/optmat/data/gas/euv/Ne.toml").open("rb") as handle:
        euv = tomllib.load(handle)
    (structure,) = [g for g in euv["gaps"] if isinstance(g["lower"], float)]
    assert GAP[0] <= structure["lower"] and structure["upper"] <= GAP[1]
    assert "43.735 eV" in reason and "53 eV" in reason
    # bizau_1995's warning, 44 to 49 eV, lies inside it.
    assert GAP[0] < 44.0 and GAP[1] > 49.0


def test_a_resonance_outside_the_gaps_is_a_data_error(monkeypatch, fresh_tables):
    gaps = [{"lower_ev": 42.0, "upper_ev": 46.0, "reason": "too narrow"}]
    _patched(monkeypatch, gaps=gaps)
    with pytest.raises(DataError, match="every resonance must lie inside a gap"):
        pr.modulus("Ne")


# -- V10: the replaced figure points held out ----------------------------------------


def test_v10_the_replaced_figure_points_against_the_table():
    # Fixed before the comparison (OEP 12, V10): the modulus the held-out beta gives,
    # with the same cross-section, should differ from the table's by at most the two
    # asymmetry parameters' combined uncertainty,
    # (1/2) hypot(u_T / (1 + beta_T), u_H / (1 + beta_H)). The held-out points are the
    # two figure points that Dehmer et al.'s printed ones replaced (Q53). Found: 0.04 at
    # 26.36 eV, and 1.17 at 40.38 eV, where the two measurements differ by 1.1 standard
    # uncertainties in beta. V10 is NOT met by its letter there; the maintainer accepts
    # it (2026-12-22) and the table is provisional. The bounds below make a change of
    # data revisit that statement: the first below one, the second above one and both
    # below two.
    neon = pr.modulus("Ne")
    figure = dataset(FIGURE)
    fx = figure.abscissa_values()
    bx, by, beta_u = _beta_nodes()
    ratios = []
    for i in (3, 7):
        ev, beta_h, u_h = (
            fx[i],
            figure.scaled_values()[i],
            figure.standard_uncertainty()[i],
        )
        beta_t, u_t = (
            _piecewise(ev, bx, by, log=False),
            _piecewise(ev, bx, beta_u, log=False),
        )
        shift = abs(math.sqrt((1 + beta_h) / (1 + beta_t)) - 1)
        combined = 0.5 * math.hypot(u_t / (1 + beta_t), u_h / (1 + beta_h))
        # The same shift from the table's own modulus.
        table = float(neon.modulus(_omega(ev)))
        held = table * math.sqrt(
            (1 + beta_h) / (1 + float(neon.asymmetry_parameter(_omega(ev))))
        )
        assert abs(held / table - 1) == pytest.approx(shift, rel=1e-9, abs=0)
        ratios.append(shift / combined)
    low, high = ratios
    assert round(low, 2) == 0.04 and round(high, 2) == 1.17
    assert low < 1 < high < 2
    assert f"held out, moves the modulus by {high:.2f} of the combined" in (
        neon.identity.status_reason
    )
    assert (
        f"move the modulus by {low:.2f} (26.36 eV) and **{high:.2f}** (40.38 eV)"
        in (_page())
    )
    # The two measurements at 40.81 eV: the printed point against the figure's own
    # points (linear between its neighbours), in standard uncertainties of beta.
    printed = dataset(PRINTED)
    at = printed.abscissa_values()[1]
    near = _piecewise(at, fx, figure.scaled_values(), log=False)
    spread = _piecewise(at, fx, figure.standard_uncertainty(), log=False)
    z = (near - printed.scaled_values()[1]) / math.hypot(
        spread, printed.standard_uncertainty()[1]
    )
    assert 1.0 < z < 1.2


# -- the compiled curve: interpolation cost and comparison ---------------------------


def _interpolation_cost() -> tuple[float, float, float]:
    """Return the cost of linear interpolation, against the compiled curve's shape.

    For each interval between neighbouring nodes inside the compiled curve's span, the
    largest departure of the curve (linear between its 2 eV rows) from its own chord
    between the two nodes, over the table's stated beta uncertainty there, on a grid
    of 20001 points per interval (the departures are piecewise linear, so their
    maximum lies on a row of the curve, which the grid meets to 1e-3 eV). Returns the
    largest ratio on the served range, the largest inside the gap, and the largest
    inside the gap's middle, 44.98 to 48.83 eV, outside a narrower gap.
    """
    curve = dataset("wuilleumier_1979/ne_2p_beta")
    wx, wb = curve.abscissa_values(), curve.scaled_values()
    bx, _, beta_u = _beta_nodes()
    served = gap = narrow = 0.0
    for a, c in itertools.pairwise(bx):
        if a < wx[0] or c > wx[-1]:
            continue
        e = np.linspace(a, c, 20001)
        chord = np.interp(e, [a, c], np.interp([a, c], wx, wb))
        ratio = np.abs(np.interp(e, wx, wb) - chord) / np.interp(e, bx, beta_u)
        inside = _in_gap(e)
        served = max(served, float(np.max(ratio[~inside], initial=0)))
        gap = max(gap, float(np.max(ratio[inside], initial=0)))
        outside_narrow = inside & ((e < 44.979) | (e > 48.832))
        narrow = max(narrow, float(np.max(ratio[outside_narrow], initial=0)))
    return served, gap, narrow


def test_the_cost_of_linear_interpolation_is_below_a_tenth_of_the_uncertainty():
    # The rule: the cost is not added to the uncertainty unless it exceeds a tenth of
    # it somewhere on the table. Found: 0.084 of it at most (at 42 eV), so it is not
    # added. Inside the gap it reaches 0.32 (near 44 eV): with a gap only over the
    # 2s -> np series (44.98 to 48.83 eV) the served range would exceed a tenth, one
    # reason for the gap's width. Below 32.37 eV no curve measures the cost.
    served, gap, narrow = _interpolation_cost()
    assert served < 0.1
    assert round(served, 3) == 0.084
    assert gap > 0.1 and narrow > 0.1


def test_the_compiled_curve_against_the_table():
    # Reported, not a criterion: the compiled curve (wuilleumier_1979, a check, not
    # independent of Codling et al.) in place of the table's beta, at its rows on the
    # served range, in units of the stated modulus uncertainty.
    neon = pr.modulus("Ne")
    curve = dataset("wuilleumier_1979/ne_2p_beta")
    x, beta = curve.abscissa_values(), curve.scaled_values()
    keep = ((x >= 30) & (x <= GAP[0])) | ((x >= GAP[1]) & (x <= 102.895))
    omega = _omega(x[keep])
    ratio = np.sqrt((1 + beta[keep]) / (1 + neon.asymmetry_parameter(omega))) - 1
    worst = np.max(np.abs(ratio) / neon.modulus_uncertainty(omega))
    page = _page()
    assert (
        f"{100 * ratio.min():+.1f} to {100 * ratio.max():+.1f} %, at most "
        f"{worst:.2f} of the stated uncertainty"
    ) in page


# -- comparisons and the manual's numbers ----------------------------------------------


def _page() -> str:
    return " ".join(
        (ROOT / "docs" / "photorecombination.md").read_text(encoding="utf-8").split()
    )


MANUAL_ENERGIES = (22.41, 24.0, 26.86, 30.0, 35.0, 40.81, 54.0, 60.0, 80.0, 102.89)


def test_the_manual_prints_neons_numbers():
    page = _page()
    neon = pr.modulus("Ne")
    for ev in MANUAL_ENERGIES:
        omega = _omega(ev)
        row = (
            f"| {ev:.2f} | {float(neon.modulus(omega)):.3e} | "
            f"{100 * float(neon.modulus_uncertainty(omega)):.1f} % | "
            f"{float(neon.asymmetry_parameter(omega)):.2f} |"
        )
        assert row in page
    first, second = (
        float(neon.modulus_uncertainty(_omega(e))) for e in (22.405, 23.386)
    )
    assert f"{100 * first:.0f} % at its first point" in page
    assert f"{100 * second:.0f} % at the second" in page
    # The status reason states the same two numbers.
    reason = neon.identity.status_reason
    assert f"{100 * first:.0f} % at the first point" in reason
    assert f"{100 * second:.0f} % at the second" in reason


def test_tong_and_lins_table_against_the_measured_modulus():
    # A comparison only (the manual): the one-electron modulus in Tong and Lin's
    # potential over the measured one, on each interval, on 4001 points.
    neon = pr.modulus("Ne")
    calculated = pr.amplitudes("Ne", source="calculated", potential="tong_2005")
    page = _page()
    for low, high in neon.intervals:
        omega = np.linspace(low, high, 4001)
        ratio = np.abs(calculated.amplitude(omega)) / neon.modulus(omega)
        assert f"{ratio.min():.2f} to {ratio.max():.2f}" in page


# -- the refusals of neon's complex amplitude ------------------------------------------


def test_neons_amplitude_is_refused_with_the_decision():
    entry = _entry()
    assert entry["amplitude"] == "none"
    with pytest.raises(UnavailableModelError) as refused:
        pr.amplitudes("Ne")
    reason = str(refused.value)
    assert reason.startswith("Ne has no recommended photorecombination table: ")
    assert str(entry["decision"]) in reason
    assert 'modulus("Ne")' in reason
    assert "fails the gate on the threshold phase for the s wave" in reason
    assert 'amplitudes("Ne", source="calculated", potential="tong_2005")' in reason
    with pytest.raises(UnavailableModelError, match="kept for comparison") as named:
        pr.amplitudes("Ne", source="calculated_phase")
    assert str(entry["decision"]) in str(named.value)
    assert 'modulus("Ne")' in str(named.value)
    # The decision's ground: the one calculated phase fails for both waves.
    calculated = pr.amplitudes("Ne", source="calculated", potential="tong_2005")
    assert isinstance(calculated, pr.CalculatedTable)
    assert not any(result.passed for result in calculated.gate)


def test_a_gas_without_table_e_has_none_to_build(fresh_tables):
    with pytest.raises(DataError, match="amplitude = 'none' has a modulus table"):
        pr._measured_table(Gas.Ne)


def test_building_neons_modulus_reads_no_calculation(fresh_tables, monkeypatch):
    expected = pr.modulus("Ne").modulus(_omega([22.41, 40.81, 60.0]))
    pr._modulus_table.cache_clear()

    def forbidden(*_args, **_kwargs):
        raise AssertionError("called in building the modulus table")

    for name in ("_calculated_table", "_measured_table", "_calculated"):
        monkeypatch.setattr(pr, name, forbidden)
    rebuilt = pr.modulus("Ne")
    assert np.array_equal(rebuilt.modulus(_omega([22.41, 40.81, 60.0])), expected)


def test_neon_has_left_the_gases_without_a_modulus():
    reasons = pr._recommended_configuration()["no_modulus"]
    assert isinstance(reasons, dict)
    assert set(reasons) == {"Kr", "Xe"}
