# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""V9 of OEP 11: argon's ladder against Schultze et al.'s yields across a focus.

``tools/ladder_yields.py`` fits the focus and prints the comparison the manual quotes
(docs/ions.md, V9). These tests recompute those numbers at the fitted grid point, and
check that the point is the best of its neighbours, without repeating the whole grid.
"""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

from optmat import _catalogue

ROOT = Path(__file__).parents[2]


def _tool():
    path = ROOT / "tools" / "ladder_yields.py"
    spec = importlib.util.spec_from_file_location("ladder_yields", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("ladder_yields", module)
    spec.loader.exec_module(module)
    return module


T = _tool()
PEAKS = np.geomspace(1e15, 3e16, 61)  # the fit's grid (tools/ladder_yields.py, fit)
WIDTHS = np.arange(8.0, 30.01, 0.5)
BEST = (int(np.argmin(np.abs(PEAKS - 1.36e16))), int(np.argmin(np.abs(WIDTHS - 14.5))))


@pytest.fixture(scope="module")
def computed():
    wavelength, fwhm = T.parameters()
    models = T.ladder(wavelength)
    rates = T.rate_table(models)
    state = T.populations(rates, fwhm)
    positions, data = T.measured()
    return models, rates, state, positions, data, fwhm


def test_the_curated_yields():
    # The six series of Figure 2: 41 positions from -20 to 20 um (Ar3+ has none at
    # -20), the shares of Ar5+ dominant at the centre, as the paper says (p. 4).
    positions, data = T.measured()
    assert positions.tolist() == list(range(-19, 21))
    centre = int(np.argmin(np.abs(positions)))
    assert int(np.argmax(data[:, centre])) == 4  # Ar5+
    sizes = [
        len(_catalogue.dataset(f"schultze_2011/fig2_Ar{q}+").values) for q in T.CHARGES
    ]
    assert sizes == [41, 41, 40, 41, 41, 41]


def test_the_pulse_period_gives_the_stated_fwhm():
    # sin^4(pi t / T) is half its peak at the two times 48 fs apart: to rounding.
    fwhm = 48e-15
    period = T.pulse_period(fwhm)
    t = np.array([0.5 - fwhm / period / 2, 0.5 + fwhm / period / 2])
    assert np.sin(np.pi * t) ** 4 == pytest.approx([0.5, 0.5], rel=1e-12, abs=1e-15)


def test_the_rate_equations_conserve_the_atoms(computed):
    _, _, state, _, _, _ = computed
    np.testing.assert_allclose(state.sum(axis=0), 1.0, rtol=0, atol=1e-12)
    assert state.min() >= 0.0
    # The lowest intensity of the table leaves the neutral; the highest leaves no
    # neutral and puts most atoms in Ar5+ or above.
    assert state[0, 0] > 0.999
    assert state[0, -1] < 1e-6
    assert state[5:, -1].sum() > 0.5


def test_v9_the_fitted_focus(computed):
    # A regression pin of the tool's output, not an independent check: the manual's
    # numbers at the fitted grid point (1.36e16 W/cm2, 14.5 um, with Mironov et al.'s
    # coefficients for stages 3 to 6), to the printed rounding (half a unit of the last
    # digit printed). With Hartree's formula they were 1.61e16 W/cm2, 14.0 um, rms
    # 0.045 and Ar5+/Ar6+ 8.58 (TC-1162); the measured ratio is 4.07.
    _, _, state, positions, data, _ = computed
    peak, width = PEAKS[BEST[0]], WIDTHS[BEST[1]]
    assert f"{peak:.3g}" == "1.36e+16"
    model = T.focal_yields(state, peak, width, positions)
    assert T.misfit(model, data) == pytest.approx(0.047, rel=0, abs=0.0005)
    centre = int(np.argmin(np.abs(positions)))
    shares = T.shares(model)[:, centre]
    np.testing.assert_allclose(
        shares, [0.000, 0.000, 0.002, 0.257, 0.672, 0.069], rtol=0, atol=0.0005
    )
    assert model[4, centre] / model[5, centre] == pytest.approx(9.73, rel=0, abs=0.005)
    adk = T.focal_yields(state, 7.4e15, 15.0, positions)
    assert T.misfit(adk, data) == pytest.approx(0.162, rel=0, abs=0.0005)


def test_v9_the_fit_is_the_best_of_its_neighbours(computed):
    # An independent check of the pin above: the grid's best point is no worse than
    # the eight around it, a check of the fit without its 2745 evaluations.
    _, _, state, positions, data, _ = computed
    i, j = BEST

    def at(a, b):
        return T.misfit(T.focal_yields(state, PEAKS[a], WIDTHS[b], positions), data)

    best = at(i, j)
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            if (di, dj) != (0, 0):
                assert at(i + di, j + dj) >= best


def test_v9_where_the_rates_are_held(computed):
    # A regression pin: at the fitted peak the third stage reaches twice its
    # barrier-suppression field with 10 % of the atoms still Ar2+, and the first with
    # 3.3 % still neutral: at the centre of the focus those rates are held (the manual
    # says so). Two digits.
    models, rates, _, _, _, fwhm = computed
    held = T.held_shares(models, rates, fwhm, PEAKS[BEST[0]])
    assert [f"{h:.1e}" for h in held] == [
        "3.3e-02",
        "2.4e-19",
        "1.0e-01",
        "1.3e-05",
        "0.0e+00",
        "0.0e+00",
    ]


def _refit(rates, fwhm, factors, positions, data):
    scaled = rates.copy()
    for stage, factor in factors.items():
        scaled[stage - 1] *= factor
    state = T.populations(scaled, fwhm)
    peak, width, rms = T.fit(state, positions, data)
    model = T.focal_yields(state, peak, width, positions)
    centre = int(np.argmin(np.abs(positions)))
    return peak, width, rms, float(model[4, centre] / model[5, centre])


def test_v9_the_last_stage_with_its_rate_doubled(computed):
    # Ar5+ to Ar6+ at the centre: 4.07 measured (the curated data, an independent
    # value), 9.73 in the model. A regression pin of the tool: with Ar+5's rate doubled
    # again and the focus refitted, 4.85 at 1.36e16 W/cm2 and 14.5 um, and the shares
    # fit better (rms 0.041). Printed rounding.
    _, rates, _, positions, data, fwhm = computed
    centre = int(np.argmin(np.abs(positions)))
    assert data[4, centre] / data[5, centre] == pytest.approx(4.07, rel=0, abs=0.005)
    peak, width, rms, ratio = _refit(rates, fwhm, {6: 2.0}, positions, data)
    assert (f"{peak:.3g}", width) == ("1.36e+16", 14.5)
    assert rms == pytest.approx(0.041, rel=0, abs=0.0005)
    assert ratio == pytest.approx(4.85, rel=0, abs=0.005)


def test_v9_does_not_tell_the_later_rates_apart_at_the_factor(computed):
    # A regression pin of the tool: the profiles do not discriminate at the factor 5
    # (docs/ions.md, V9): with the rates of stages 3 to 6 all divided by 5 and the
    # focus refitted, the shares fit better than the shipped ladder's (rms 0.044
    # against 0.047), at 2.02e16 W/cm2.
    _, rates, _, positions, data, fwhm = computed
    peak, _, rms, _ = _refit(
        rates, fwhm, {3: 0.2, 4: 0.2, 5: 0.2, 6: 0.2}, positions, data
    )
    assert f"{peak:.3g}" == "2.02e+16"
    assert rms == pytest.approx(0.044, rel=0, abs=0.0005)
    shipped = T.misfit(
        T.focal_yields(computed[2], PEAKS[BEST[0]], WIDTHS[BEST[1]], positions), data
    )
    assert rms < shipped


def test_the_integrator_against_a_closed_form():
    # One stage whose rate goes as the field squared, w = a F^2: under the sin^2
    # envelope w(t) = a F0^2 sin^4(pi t / T), whose integral over the pulse is
    # a F0^2 3T/8, so the neutral left is exp(-3 a F0^2 T / 8). The interpolation is
    # exact for a power law in log-log, each step multiplies by exp(-w dt), and the
    # midpoint sum of a periodic smooth integrand is exact to rounding. What remains is
    # the rate set to zero below the table's lowest field F_min: it removes at most
    # a F_min^2 T from the integral (3.5e-6 here; found 4.8e-8), the tolerance.
    fwhm = 48e-15
    period = T.pulse_period(fwhm)
    a = 1.0 / (T._peak_field(np.array([1e15]))[0] ** 2 * 3 * period / 8)
    rates = np.zeros((6, T.FIELDS.size))
    rates[0] = a * T.FIELDS**2
    state = T.populations(rates, fwhm)
    expected = np.exp(-3 * a * T._peak_field(T.INTENSITIES) ** 2 * period / 8)
    bound = a * T.FIELDS[0] ** 2 * period
    np.testing.assert_allclose(state[0], expected, rtol=0, atol=bound)
    np.testing.assert_allclose(state[1], 1 - expected, rtol=0, atol=bound)
    # A zero rate is floored at 1e-300 before its logarithm: nothing measurable moves.
    assert np.all(state[2:] < 1e-290)


def test_the_integrator_for_two_equal_stages():
    # Two stages with the same rate: P1 = W exp(-W), W the integral of the rate. The
    # update moves the higher stage first, a splitting of order w dt: at most 1e-3 of
    # the largest share with W up to 8 and 4000 steps.
    fwhm = 48e-15
    period = T.pulse_period(fwhm)
    a = 1.0 / (T._peak_field(np.array([1e15]))[0] ** 2 * 3 * period / 8)
    rates = np.zeros((6, T.FIELDS.size))
    rates[0] = rates[1] = a * T.FIELDS**2
    state = T.populations(rates, fwhm)
    total = 3 * a * T._peak_field(T.INTENSITIES) ** 2 * period / 8
    keep = total < 8
    np.testing.assert_allclose(
        state[1][keep], (total * np.exp(-total))[keep], rtol=0, atol=1e-3
    )
