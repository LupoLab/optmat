# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Polyimide: Wolf, Birken and Kunz (1992), Table 3, and the sum of its atoms."""

import math
import warnings

import numpy as np
import pytest

from optmat import _catalogue
from optmat.constants import E_CHARGE, HBAR, C
from optmat.exceptions import ModelRangeWarning
from optmat.solid.models import scattering
from optmat.solid.models.registry import model

HC = 2 * math.pi * HBAR * C / E_CHARGE  # eV m
DECREMENT = "wolf_1992/eps1_decrement_polyimide"
IMAGINARY = "wolf_1992/eps2_polyimide"


def _sum():
    # Kapton's composition, which the paper uses for PIQ 13 (p. 7323), at the paper's
    # density: the paper's own extension above 1570 eV.
    entry = {
        "composition": {"C": 22, "H": 10, "N": 2, "O": 5},
        "bulk_density": "wolf_1992/mass_density_polyimide",
        "status": "untested",
        "status_reason": "a comparison",
    }
    return scattering._build("polyimide", entry)


def _ratios(low: float, high: float) -> tuple[np.ndarray, np.ndarray]:
    """Return the sum over the printed rows, minus 1, for 1 - Re eps and Im eps."""
    out = []
    summed = _sum()
    for key, part in ((DECREMENT, lambda e: 1 - e.real), (IMAGINARY, np.imag)):
        dataset = _catalogue.dataset(key)
        energy = dataset.abscissa_values()
        keep = (energy >= low) & (energy <= high)
        epsilon = summed.permittivity(HC / energy[keep], warn=False)
        out.append(part(epsilon) / dataset.scaled_values()[keep] - 1)
    return out[0], out[1]


def test_the_table_is_the_measured_range_of_film_p86a():
    m = model("table/polyimide")
    assert m.status == "untested"
    low, high = m.wavelength_range
    # 40-1350 eV, the rows from 40.88 to 1326.0 eV.
    assert HC / high == pytest.approx(40.88, rel=1e-12, abs=0.0)
    assert HC / low == pytest.approx(1326.0, rel=1e-12, abs=0.0)
    with pytest.warns(ModelRangeWarning):
        m.permittivity(HC / 30.0)


def test_a_printed_row_is_the_permittivity():
    # At a row the table passes through the printed values (300.3 eV: 2.723 and
    # 4.446, x 0.001); exact up to round-off.
    epsilon = complex(model("table/polyimide").permittivity(HC / 300.3))
    assert 1 - epsilon.real == pytest.approx(2.723e-3, rel=1e-9, abs=0.0)
    assert epsilon.imag == pytest.approx(4.446e-3, rel=1e-9, abs=0.0)


def test_the_two_excluded_cells_are_outliers_of_their_neighbours():
    # Printed Im eps: 71.68, 60.09, 63.82 at 50.60, 51.58, 52.73 eV and 0.0581,
    # 0.5500, 0.0501 at 1076, 1096, 1122 eV. Elsewhere Im eps falls with energy away
    # from the edges; these two break that, by -13 % and by ten times.
    dataset = _catalogue.dataset(IMAGINARY)
    assert set(dataset.excluded_rows) == {"51.58", "1096.0"}
    assert "51.58" not in dataset.rows
    assert len(dataset) == len(_catalogue.dataset(DECREMENT)) - 2 == 231
    energy = dataset.abscissa_values()
    values = dataset.scaled_values()
    for low, high in ((45.0, 280.0), (600.0, 1350.0)):
        smooth = (energy > low) & (energy < high)
        assert np.all(np.diff(values[smooth]) < 0), (low, high)


def test_the_sum_of_the_atoms_above_the_edges():
    # From 560 to 1350 eV the sum at 1.40 g/cm^3 is within 2.3 % of 1 - Re eps and 3.3 %
    # of Im eps (measured: 2.27 % at 805 eV, 3.22 % at 894.6 eV, near the structure at
    # 850 eV the paper attributes to the normalisation at the Ni 2p edge), inside the
    # errors the paper states there (4 % to 13 %). Asserted: 3 % and 4 %.
    decrement, imaginary = _ratios(560.0, 1350.0)
    assert np.abs(decrement).max() < 0.03
    assert np.abs(imaginary).max() < 0.04


def test_the_extension_above_the_measured_range_is_the_sum():
    # The rows from 1358 to 2000 eV are the paper's extension by Henke et al.'s factors
    # at 1.40 g/cm^3. The held (later) factors reproduce them to 2.2 % (1 - Re eps,
    # 1496 eV; the dispersion integral of the revised factors) and 0.6 % (Im eps,
    # 1815 eV). Asserted: 3 % and 1 %.
    decrement, imaginary = _ratios(1350.0, 2000.0)
    assert np.abs(decrement).max() < 0.03
    assert np.abs(imaginary).max() < 0.01


def test_the_sum_fails_below_the_carbon_edge_and_at_the_edges():
    # From 50 to 280 eV the sum differs from the measurement by up to 10.9 %
    # (1 - Re eps, 272.8 eV) and 10.5 % (Im eps, 158.9 eV), more than the 2 % to 8 %
    # the paper states; at the C 1s edge (300 eV) by 38 %. Asserted: the differences
    # exceed the paper's errors somewhere in each region, so no interval there could
    # qualify.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        below_decrement, below_imaginary = _ratios(50.0, 280.0)
        edge_decrement, edge_imaginary = _ratios(295.0, 310.0)
    assert np.abs(below_decrement).max() > 0.08
    assert np.abs(below_imaginary).max() > 0.08
    assert np.abs(edge_decrement).max() > 0.3
    assert np.abs(edge_imaginary).max() > 0.3
