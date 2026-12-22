# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Codling et al. (1976) Fig. 1: neon's 2p beta digitised from the scan (TC-1192).

The maintainer approved the figure as neon's measured beta for a modulus table on
condition that it is cross-checked against the tabulated points there are and looks
reasonable. The cross-check below uses argon's criteria, fixed before the result was
seen: every |z| at most 2, and the weighted mean offset within two of its standard
errors, for each check dataset and for all together. The extraction itself is
reproduced in the library lane (``tests/test_extraction.py``); the figure's plotting
check reads the page and is in the library lane too.
"""

import csv
import importlib.util
import math
import os
import re
import sys
from pathlib import Path

import numpy as np
import pytest

from optmat import constants
from optmat._catalogue import dataset
from optmat.datasets import data_file
from optmat.gas import photorecombination as pr

FIGURE = "codling_1976/fig1_2p"
DEHMER = "dehmer_1975/ne_2p"
COMPILED = "wuilleumier_1979/ne_2p_beta"
TOOLS = Path(__file__).resolve().parents[1] / "tools" / "extract"


def _figure() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return the digitised photon energies (eV), beta and its uncertainty."""
    figure = dataset(FIGURE)
    return (
        figure.abscissa_values(),
        figure.scaled_values(),
        figure.standard_uncertainty(),
    )


def _comparison(
    key: str, *, own_uncertainty: bool, low: float = 0.0
) -> tuple[np.ndarray, np.ndarray]:
    """Return the offsets (figure less tabulated) and their uncertainties.

    The figure's beta is interpolated linearly in photon energy, with the larger of its
    two neighbours' uncertainties, at each tabulated energy inside the figure (and at
    or above ``low``). The uncertainty is that and the tabulated one in quadrature, or
    the figure's alone where the tabulation states none (``own_uncertainty``).
    """
    x, beta, spread = _figure()
    table = dataset(key)
    at = table.abscissa_values()
    inside = (at >= max(x[0], low)) & (at <= x[-1])
    offsets, uncertainties = [], []
    for e, value, u in zip(
        at[inside],
        table.scaled_values()[inside],
        table.standard_uncertainty()[inside],
        strict=True,
    ):
        above = min(max(int(np.searchsorted(x, e)), 1), len(x) - 1)
        mine = max(spread[above - 1], spread[above])
        offsets.append(float(np.interp(e, x, beta)) - value)
        uncertainties.append(mine if own_uncertainty else math.hypot(mine, u))
    return np.array(offsets), np.array(uncertainties)


def _passes(offsets: np.ndarray, uncertainties: np.ndarray) -> tuple[float, float]:
    """Assert argon's criteria; return the largest |z| and the mean offset in SEs."""
    z = offsets / uncertainties
    weights = 1 / uncertainties**2
    mean = float(np.sum(weights * offsets) / np.sum(weights))
    standard_error = 1 / math.sqrt(float(np.sum(weights)))
    assert np.all(np.abs(z) <= 2)
    assert abs(mean) <= 2 * standard_error
    return float(np.max(np.abs(z))), mean / standard_error


def test_the_figure_is_a_raster_check_with_its_fifteen_circles():
    figure = dataset(FIGURE)
    assert figure.digitised == "raster"
    assert figure.use == "check"
    x, _, spread = _figure()
    assert len(x) == 15
    assert np.all(np.diff(x) > 0)
    assert np.all(spread > 0)


def _energies_read() -> np.ndarray:
    """Return the photoelectron energy read at each circle, from its printed cell."""
    path = data_file(
        "photoelectron_asymmetry_parameter", "Ne/codling_1976__fig1_2p.csv"
    )
    with path.open(newline="", encoding="utf-8") as handle:
        cells = [row["printed"] for row in csv.DictReader(handle)]
    energies = []
    for cell in cells:
        found = re.search(r"photoelectron energy (\S+) eV", cell)
        assert found is not None, cell
        energies.append(float(found.group(1)))
    return np.array(energies)


def test_the_photon_energy_is_the_electron_energy_above_the_2p32_threshold():
    # x less the energy read is ie_Ne_I within their rounding: half a unit of the energy
    # read's last digit (0.005 eV) and of x's (0.0005 eV), added.
    threshold = float(dataset("nist_asd_2026/ie_Ne_I").scaled_values()[0])
    x, _, _ = _figure()
    assert x - _energies_read() == pytest.approx(threshold, abs=0.0055)


def test_the_figure_passes_its_cross_check_against_dehmer_et_al():
    # Three points of an independent experiment with a line source (TC-1192).
    offsets, uncertainties = _comparison(DEHMER, own_uncertainty=False)
    assert len(offsets) == 3
    worst, mean = _passes(offsets, uncertainties)
    # Regression: the values the register reports, to their printed digits.
    assert worst == pytest.approx(1.11, abs=0.005)
    assert mean == pytest.approx(0.47, abs=0.005)


def test_the_figure_against_the_compiled_curve_in_its_own_uncertainty():
    # Wuilleumier and Krause's curve states no uncertainty, so z is in units of the
    # figure's alone; from 30 eV, its first row, to the figure's last point. It is not
    # independent: Codling et al. is one of its sources (TC-1192).
    offsets, uncertainties = _comparison(COMPILED, own_uncertainty=True, low=30.0)
    assert len(offsets) == 36
    worst, mean = _passes(offsets, uncertainties)
    assert worst == pytest.approx(1.07, abs=0.005)
    assert mean == pytest.approx(-0.12, abs=0.005)


def test_the_figure_passes_with_every_check_together():
    dehmer = _comparison(DEHMER, own_uncertainty=False)
    compiled = _comparison(COMPILED, own_uncertainty=True, low=30.0)
    _passes(
        np.concatenate([dehmer[0], compiled[0]]),
        np.concatenate([dehmer[1], compiled[1]]),
    )


def test_the_figure_looks_reasonable():
    x, beta, spread = _figure()
    # The reality bounds of beta for one electron of a closed p shell.
    assert np.all((beta >= -1) & (beta <= 2))
    # Smooth against its own error bars: each interior point within two combined
    # uncertainties of the line through its two neighbours.
    weight = (x[1:-1] - x[:-2]) / (x[2:] - x[:-2])
    line = beta[:-2] + weight * (beta[2:] - beta[:-2])
    combined = np.sqrt(
        spread[1:-1] ** 2
        + ((1 - weight) * spread[:-2]) ** 2
        + (weight * spread[2:]) ** 2
    )
    z = (beta[1:-1] - line) / combined
    assert np.max(np.abs(z)) <= 2
    # Regression: the largest, at 74.93 eV, the value the register reports.
    assert np.max(np.abs(z)) == pytest.approx(0.75, abs=0.005)


def test_tong_and_lin_beta_against_the_figure_is_reported():
    # Reported only (TC-1192): the one-electron beta of Tong and Lin's potential lies
    # above the figure near threshold and close to it above 29 eV.
    x, beta, spread = _figure()
    table = pr.amplitudes("Ne", source="calculated", potential="tong_2005")
    calculated = table.asymmetry_parameter(x * constants.E_CHARGE / constants.HBAR)
    near = x < 29
    difference = calculated - beta
    assert np.all(difference[near] > 0)
    # The printed ranges, to their digits (0.24 to 0.39; at most 2.4 and 0.32).
    assert difference[near].min() == pytest.approx(0.235, abs=0.005)
    assert difference[near].max() == pytest.approx(0.39, abs=0.005)
    assert np.max(difference[near] / spread[near]) == pytest.approx(2.42, abs=0.005)
    assert np.max(np.abs(difference[~near])) == pytest.approx(0.32, abs=0.005)


def _script():
    """Return the extraction script as a module (it imports its neighbours)."""
    if str(TOOLS) not in sys.path:
        sys.path.insert(0, str(TOOLS))
    spec = importlib.util.spec_from_file_location(
        "extract_codling_1976", TOOLS / "codling_1976.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.library
def test_the_plotted_points_of_other_measurements_check_the_calibration():
    if "GROUP_LIBRARY" not in os.environ:
        pytest.skip("set GROUP_LIBRARY to read the figure")
    script = _script()
    reading = script.read()
    worst_x, worst_y, differences = script.plotting(reading)
    # Dehmer et al.'s three filled circles against their printed kinetic energies and
    # beta, and the triangle against the 87.3 eV the text prints (TC-1192); the
    # largest differences are the figure's plotting uncertainty, to the digits the
    # register prints.
    assert len(differences) == 4
    assert worst_x == pytest.approx(0.71, abs=0.005)
    assert worst_y == pytest.approx(0.017, abs=0.0005)
    # The filled circles against the photon energies of dehmer_1975/ne_2p: each read
    # energy above ie_Ne_I lies within the abscissa's stated uncertainty of the line's
    # photon energy, and each beta within the beta's digitising and plotting share.
    abscissa, ordinate = script.uncertainties(reading)
    threshold = float(dataset("nist_asd_2026/ie_Ne_I").scaled_values()[0])
    dehmer = dataset(DEHMER)
    for (column, row), photon, value in zip(
        reading.dehmer, dehmer.abscissa_values(), dehmer.scaled_values(), strict=True
    ):
        assert abs(float(reading.x_axis(column)) + threshold - photon) <= abscissa
        assert abs(float(reading.y_axis(row)) - value) <= ordinate
