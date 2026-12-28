# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""A sputtered alumina film: Sinha et al. (2016), Table I, against the other models."""

import math

import numpy as np
import pytest

from optmat import _catalogue
from optmat.constants import E_CHARGE, HBAR, C
from optmat.solid.models import scattering
from optmat.solid.models.registry import model

HC = 2 * math.pi * HBAR * C / E_CHARGE  # eV m
DELTA = "sinha_2016/delta_Al2O3"
KAPPA = "sinha_2016/k_Al2O3"
DENSITY = "sinha_2016/mass_density_Al2O3"
EDGE = (72.0, 76.0)  # eV: the 9 rows at aluminium's L2,3 edge, 72.51-75.14 eV


def _measured() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return the energies (eV), delta and k of the table, in the same row order."""
    delta = _catalogue.dataset(DELTA)
    kappa = _catalogue.dataset(KAPPA)
    assert delta.rows == kappa.rows
    return delta.abscissa_values(), delta.scaled_values(), kappa.scaled_values()


def _ratios(index: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return measured delta and k over those of ``index``, minus 1."""
    _, delta, kappa = _measured()
    return delta / (1 - np.real(index)) - 1, kappa / np.imag(index) - 1


def _away_from_the_edge() -> np.ndarray:
    energy, _, _ = _measured()
    return (energy < EDGE[0]) | (energy > EDGE[1])


def test_the_table_and_the_film_density():
    energy, delta, kappa = _measured()
    assert len(energy) == 21
    assert energy.min() == pytest.approx(61.99, rel=1e-12, abs=0.0)
    assert energy.max() == pytest.approx(206.64, rel=1e-12, abs=0.0)
    assert np.all((delta > 0) & (kappa > 0))
    assert _catalogue.dataset(DENSITY).scaled_values()[0] == pytest.approx(
        2.93, rel=1e-12, abs=0.0
    )


def test_the_sum_of_the_atoms_at_the_film_density_is_not_the_film():
    # Henke et al.'s factors for Al2O3 at the film's 2.93 g/cm^3 (the paper's own
    # Henke columns, which the held files reproduce to 0.3 % away from 72.71 eV).
    # Away from the edge the measured delta is -3.8 % (206.64 eV) to +29.6 % (103.32
    # eV) from the sum, k -7.7 % (177.12 eV) to +34.1 % (61.99 eV); the paper reads
    # 5-33 % above and blames the density and the AlOx phase. The film is above the
    # sum in 11 of the 12 rows for delta and 10 for k. Asserted: above in most rows,
    # and by more than 20 % in delta and 30 % in k somewhere, so the sum does not
    # describe this film to tens of per cent.
    entry = {
        "composition": {"Al": 2, "O": 3},
        "bulk_density": DENSITY,
        "status": "untested",
        "status_reason": "a comparison",
    }
    summed = scattering._build("Al2O3_amorphous", entry)
    energy, _, _ = _measured()
    delta, kappa = _ratios(summed.refractive_index(HC / energy, warn=False))
    away = _away_from_the_edge()
    assert np.median(delta[away]) > 0
    assert np.median(kappa[away]) > 0
    assert np.abs(delta[away]).max() > 0.2
    assert np.abs(kappa[away]).max() > 0.3


def test_the_film_does_not_test_the_evaporated_film_table():
    # table/Al2O3_amorphous (Hagemann et al. 1974, evaporated, density not printed):
    # the sputtered film's delta is below its 1 - n at every row, by 4.3 % (177.12 eV)
    # to 39.5 % (73.58 eV); k differs by -13.1 % (73.58 eV) to +41.7 % (206.64 eV).
    # Two films of different density and stoichiometry, neither with a stated
    # uncertainty: the second measurement confirms no interval of the table, which
    # stays untested. Asserted: delta below everywhere, k apart by more than 30 %
    # somewhere.
    table = model("table/Al2O3_amorphous")
    assert table.status == "untested"
    energy, _, _ = _measured()
    delta, kappa = _ratios(table.refractive_index(HC / energy))
    assert np.all(delta < 0)
    assert np.abs(kappa).max() > 0.3
