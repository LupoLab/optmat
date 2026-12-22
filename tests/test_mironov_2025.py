# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The normalisation of Mironov et al.'s structure coefficients (TC-1099).

Their Eq. (8) prints the asymptote ``2 C sqrt(kappa) (kappa r)^(n* - 1) e^(-kappa r)``;
their rate Eq. (6), their Hartree formula Eq. (11) and their Table III follow
``kappa^(3/2)`` in its place, so that ``2 C`` is ADK's ``C_n*l*`` (Ammosov et al. 1986,
Eq. (3)). These tests hold the evidence.
"""

import math

import pytest
from scipy.optimize import brentq

from optmat.constants import AU_ENERGY, E_CHARGE
from optmat.datasets import sources
from optmat.gas.ionisation import hartree_coefficient_squared
from optmat.gas.ions import ionisation_stage


def _value(source: str, dataset_id: str) -> float:
    (dataset,) = [d for d in sources()[source].datasets if d.id == dataset_id]
    return float(dataset.scaled_values()[0])


def _sigma(source: str, dataset_id: str) -> float:
    (dataset,) = [d for d in sources()[source].datasets if d.id == dataset_id]
    return float(dataset.standard_uncertainty()[0])


def _eq11(n_star: float, l: float) -> float:  # noqa: E741 - the paper's symbol
    """Mironov et al.'s Eq. (11), as printed (p. 5): C_n*l, not its square."""
    return math.sqrt(
        2 ** (2 * n_star - 2)
        / (n_star * math.gamma(n_star + l + 1) * math.gamma(n_star - l))
    )


def _kappa(dataset_id: str) -> float:
    energy = _value("nist_asd_2026", dataset_id) * E_CHARGE / AU_ENERGY
    return math.sqrt(2 * energy)


@pytest.mark.parametrize(("n_star", "l"), [(1.0, 0.0), (1.4, 1.0), (2.3, 1.0)])
def test_eq_11_is_adks_eq_19_halved(n_star, l):  # noqa: E741
    # ADK's |C_n*l*|^2 (optmat's hartree_coefficient_squared) carries 2^(2 n*);
    # Eq. (11) carries 2^(2 n* - 2): the coefficient is half ADK's. Rounding only.
    adk = math.sqrt(hartree_coefficient_squared(n_star, l))
    assert _eq11(n_star, l) == pytest.approx(adk / 2, rel=1e-14, abs=0.0)


def test_the_hydrogen_like_ion_has_c_equal_to_one_with_kappa_to_three_halves():
    # A hydrogen-like 1s orbital is 2 Z^(3/2) e^(-Z r) Y_00, with kappa = Z, n* = 1.
    # Matched to 2 C kappa^p (kappa r)^0 e^(-kappa r), C = Z^(3/2 - p): one for any Z
    # with p = 3/2, as Eq. (11) gives (and Table III for Ar17+, 1.0), and Z with the
    # printed p = 1/2 (18 for Ar17+). Eq. (6) with C = 1 is hydrogen's exact static
    # rate, 4/F exp(-2/3F) (I_p = 1/2, B_00 = 1).
    def coefficient(z: float, p: float) -> float:
        # The tail's amplitude 2 Z^(3/2) over 2 kappa^p, at kappa = Z.
        return 2 * z**1.5 / (2 * z**p)

    for z in (1.0, 2.0, 18.0):
        assert coefficient(z, 1.5) == pytest.approx(_eq11(1.0, 0.0), rel=1e-15, abs=0.0)
        assert coefficient(z, 0.5) == pytest.approx(z, rel=1e-15, abs=0.0)
    assert _eq11(1.0, 0.0) == 1.0
    field = 0.05
    eq6 = 4 * _eq11(1.0, 0.0) ** 2 * 0.5 * (2 / field) * math.exp(-2 / (3 * field))
    assert eq6 == pytest.approx(
        4 / field * math.exp(-2 / (3 * field)), rel=1e-15, abs=0.0
    )


@pytest.mark.parametrize(
    ("ion", "charge", "energy"),
    [("Ar+", 2, "ie_Ar_II"), ("Ar+2", 3, "ie_Ar_III"), ("Ar+3", 4, "ie_Ar_IV")],
)
def test_table_iii_hartree_and_adk_columns_are_eq_11_at_one_n_star(ion, charge, energy):
    # The Hartree column (l = 1) and the ADK column (l* = n* - 1) of Table III are
    # Eq. (11) at one n*, within what their three printed digits allow: half a unit in
    # the last digit of each moves its n* by the amounts summed below. (Beyond Ar+3
    # the Hartree value passes through a maximum near the n* in question and does not
    # fix it.) For Ar+ that n* is 1.383 (I_p near 28.4 eV), not the 1.403 of NIST's
    # 27.630 eV: the energy the table used is not stated.
    hartree = _value("mironov_2025", f"hartree_{ion}")
    adk = _value("mironov_2025", f"adk_{ion}")
    nist = charge / _kappa(energy)

    def root(f, target: float) -> float:
        return brentq(lambda n: f(n) - target, nist - 0.15, nist + 0.15)

    def eq11_l(n: float) -> float:
        return _eq11(n, 1.0)

    def eq11_lstar(n: float) -> float:
        return _eq11(n, n - 1.0)

    n_hartree = root(eq11_l, hartree)
    n_adk = root(eq11_lstar, adk)
    digits = abs(root(eq11_l, hartree + 5e-4) - n_hartree)
    digits += abs(root(eq11_lstar, adk + 5e-4) - n_adk)
    assert abs(n_hartree - n_adk) < digits
    if ion == "Ar+":
        assert abs(n_hartree - nist) > 0.015


@pytest.mark.parametrize(("gas", "energy"), [("Ar", "ie_Ar_I"), ("Ar+", "ie_Ar_II")])
def test_the_exact_column_read_with_kappa_to_three_halves_meets_the_handbook(
    gas, energy
):
    # ADK's C = 2 C (this paper) if Eq. (8) reads kappa^(3/2); 2 C kappa if it reads
    # sqrt(kappa) as printed. The handbook's numerical coefficients, converted to ADK's
    # Eq. (3) by Ammosov et al. (ammosov_1986, Table II), are the independent values.
    exact = _value("mironov_2025", f"exact_{gas}")
    handbook = _value("ammosov_1986", f"handbook_{gas}")
    error = _sigma("ammosov_1986", f"handbook_{gas}")
    three_halves = 2 * exact
    printed = 2 * exact * _kappa(energy)
    assert abs(three_halves - handbook) < abs(printed - handbook)
    if gas == "Ar+":
        # Where the readings differ by 43 % (kappa = 1.425), the kappa^(3/2) reading is
        # inside the handbook's stated error (1.828 against 1.73 +- 0.15) and the
        # printed one far outside it (2.605).
        assert abs(three_halves - handbook) < error
        assert abs(printed - handbook) > 5 * error


@pytest.mark.parametrize(
    ("ion", "printed"),
    [("Ar+2", "0.842"), ("Ar+3", "0.876"), ("Ar+4", "0.772"), ("Ar+5", "0.689")],
)
def test_the_coefficients_argons_later_stages_read(ion, printed):
    # The values the rate models of Ar+2 to Ar+5 now rest on (TC-1197): the dataset
    # holds the exact column of Table III as printed (the strings here were read from
    # the table's image, p. 17, rows of ion charge 2 to 5, configurations 3p4 to 3p1),
    # and it reaches the stage record doubled, in ADK's normalisation (TC-1099).
    # Exact: a string and a doubling.
    (dataset,) = [
        d for d in sources()["mironov_2025"].datasets if d.id == f"exact_{ion}"
    ]
    assert dataset.values[0] == printed
    assert float(dataset.scaled_values()[0]) == float(printed)
    assert dataset.parameters["approximation"] == "exact"
    assert dataset.parameters["orbital"] == "3p"
    stage = ionisation_stage("Ar", int(ion[-1]) + 1)
    assert stage.initial == ion
    coefficient = stage.structure_coefficient
    assert coefficient is not None
    assert coefficient.value == 2 * float(printed)
