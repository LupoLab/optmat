# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""V9 of OEP 11: argon's ladder against Schultze et al.'s yields across a focus.

``tools/ladder_yields.py`` fits the focus and prints the comparison the manual quotes
(docs/ions.md, V9). These tests recompute those numbers at the fitted grid point, and
check that the point is the best of its neighbours, without repeating the whole grid.
"""

import importlib.util
import math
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
BEST = (int(np.argmin(np.abs(PEAKS - 1.61e16))), int(np.argmin(np.abs(WIDTHS - 14.0))))


@pytest.fixture(scope="module")
def computed():
    wavelength, fwhm = T._parameters()  # pyright: ignore[reportPrivateUsage]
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
    # The manual's numbers at the fitted grid point (1.61e16 W/cm2, 14.0 um), to the
    # printed rounding (half a unit of the last digit printed).
    _, _, state, positions, data, _ = computed
    peak, width = PEAKS[BEST[0]], WIDTHS[BEST[1]]
    assert f"{peak:.3g}" == "1.61e+16"
    model = T.focal_yields(state, peak, width, positions)
    assert T.misfit(model, data) == pytest.approx(0.045, rel=0, abs=0.0005)
    centre = int(np.argmin(np.abs(positions)))
    shares = T.shares(model)[:, centre]
    np.testing.assert_allclose(
        shares, [0.000, 0.000, 0.003, 0.267, 0.653, 0.076], rtol=0, atol=0.0005
    )
    assert model[4, centre] / model[5, centre] == pytest.approx(8.58, rel=0, abs=0.005)
    adk = T.focal_yields(state, 7.4e15, 15.0, positions)
    assert T.misfit(adk, data) == pytest.approx(0.173, rel=0, abs=0.0005)


def test_v9_the_fit_is_the_best_of_its_neighbours(computed):
    # The grid's best point is no worse than the eight around it: a check of the fit
    # without its 2745 evaluations.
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
    # At the fitted peak the third stage reaches twice its barrier-suppression field
    # with 23 % of the atoms still Ar2+, and the first with 3.9 % still neutral: at the
    # centre of the focus those rates are held (the manual says so). Two digits.
    models, rates, _, _, _, fwhm = computed
    held = T.held_shares(models, rates, fwhm, PEAKS[BEST[0]])
    assert [f"{h:.1e}" for h in held] == [
        "3.9e-02",
        "4.7e-17",
        "2.3e-01",
        "1.8e-02",
        "0.0e+00",
        "0.0e+00",
    ]


def test_v9_the_last_stage_inside_its_factor(computed):
    # The ratio of Ar5+ to Ar6+ at the centre, 4.07 measured, is 8.58 in the model and
    # 4.27 with Ar+5's rate doubled: the factor needed is inside the stage's factor 5.
    _, rates, _, positions, data, fwhm = computed
    centre = int(np.argmin(np.abs(positions)))
    assert data[4, centre] / data[5, centre] == pytest.approx(4.07, rel=0, abs=0.005)
    scaled = rates.copy()
    scaled[5] *= 2.0
    again = T.focal_yields(
        T.populations(scaled, fwhm), PEAKS[BEST[0]], WIDTHS[BEST[1]], positions
    )
    assert again[4, centre] / again[5, centre] == pytest.approx(4.27, rel=0, abs=0.005)
    assert math.isfinite(float(again.sum()))
