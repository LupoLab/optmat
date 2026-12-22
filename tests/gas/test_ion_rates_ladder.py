# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The stages after the second and the ladder (OEP 11, phase 4).

The parentage of the p shell, the untested models of Ne+2 to Ne+5 and Ar+2 to Ar+5,
the ion's term (Q11), the default refused (Q13), the ladder with ``allow_untested``
(V8 for its first stage), the range in frequency (V15) and the cost of dropping the
memory of terms (V16).
"""

import math
import warnings
from fractions import Fraction
from math import comb
from pathlib import Path

import numpy as np
import pytest

from optmat import _catalogue
from optmat.constants import AU_ANGULAR_FREQUENCY, AU_ENERGY, AU_FIELD, HBAR, C
from optmat.exceptions import (
    ArgumentError,
    DataError,
    ModelRangeWarning,
    UnavailableModelError,
)
from optmat.gas import ionisation_rates
from optmat.gas.ionisation import hartree_coefficient_squared
from optmat.gas.ionisation_rates import (
    HIGHER_STAGE_MODEL,
    IonisationRateModel,
    ionisation_ladder,
    ionisation_rate_model,
    tong_lin_factor,
    tunnelling_rate_au,
)
from optmat.gas.ions import (
    ionisation_stage,
    p_hole_channels,
    p_shell_channels,
    p_shell_ground_term,
    p_shell_terms,
)

HIGHER = [
    (gas, stage, f"{gas}+{stage - 1}") for gas in ("Ne", "Ar") for stage in (3, 4, 5, 6)
]
_TERM_SIZE = {"S": 1, "P": 3, "D": 5}


def _size(term: str) -> int:
    """The number of states of an LS term, (2S + 1)(2L + 1)."""
    return int(term[:-1]) * _TERM_SIZE[term[-1]]


def _higher(ion: str, wavelength: float = 800e-9, **kwargs) -> IonisationRateModel:
    return ionisation_rate_model(ion, wavelength, HIGHER_STAGE_MODEL, **kwargs)


# ------------------------------------------------------------------------------------
# The parentage of the p shell, computed from Slater determinants
# ------------------------------------------------------------------------------------


@pytest.mark.parametrize("electrons", range(7))
def test_the_terms_of_each_p_shell_fill_its_determinants(electrons):
    # Each projector's trace, an integer, is its term's (2S + 1)(2L + 1), and the
    # terms together hold the C(6, n) determinants.
    terms = p_shell_terms(electrons)
    for term, states in terms.items():
        assert states == _size(term)
    assert sum(terms.values()) == comb(6, electrons)
    assert terms == p_shell_terms(6 - electrons)  # a shell and its holes


def test_hunds_rules_give_the_ground_terms_nist_lists():
    # The ground level of every initial ion of the later stages is in the term
    # Hund's rules give its outer shell.
    for gas, stage, _ in HIGHER:
        ground = ionisation_stage(gas, stage - 1).terms[0]
        electrons = 7 - stage
        assert ground.term.removesuffix("*") == p_shell_ground_term(electrons)
    with pytest.raises(ValueError, match="0 to 6"):
        p_shell_ground_term(7)


@pytest.mark.parametrize("electrons", range(1, 7))
def test_the_coefficients_count_the_electrons(electrons):
    # For every term of p^n the coefficients sum to n (each electron leaves some term),
    # and a statistical ion has twice as many |m| = 1 electrons as m = 0 ones in every
    # channel: rotational invariance, to rounding.
    for term in p_shell_terms(electrons):
        coefficients = p_shell_channels(electrons, term)
        assert sum(coefficients.values()) == pytest.approx(electrons, abs=1e-12)
        for (m, left), value in coefficients.items():
            if m == 0:
                assert coefficients[1, left] == pytest.approx(2 * value, abs=1e-12)


@pytest.mark.parametrize("electrons", range(1, 7))
def test_the_parentage_sum_rule(electrons):
    # Summed over the initial terms with their sizes, the shares of each final term
    # are (7 - n) times its size: sum_a c_a c_a^dagger on p^(n-1) is the number of
    # holes, 6 - (n - 1). A check independent of any table of coefficients.
    received: dict[str, float] = {}
    for term in p_shell_terms(electrons):
        for (_, left), value in p_shell_channels(electrons, term).items():
            received[left] = received.get(left, 0.0) + _size(term) * value
    for left, value in received.items():
        assert value == pytest.approx((7 - electrons) * _size(left), abs=1e-10)


def test_p5_agrees_with_the_hole_coefficients_of_phase_3():
    # Two routes: the Slater determinants here, and the Clebsch-Gordan coefficients of
    # p_hole_channels averaged over the three sublevels of the hole (the statistical
    # ion of OEP 11, equation 7, at P0 = 1/3). Rounding only.
    mean: dict[tuple[int, str], float] = {}
    for hole in (-1, 0, 1):
        for key, value in p_hole_channels(hole).items():
            mean[key] = mean.get(key, 0.0) + value / 3
    got = p_shell_channels(5)
    assert set(got) == set(mean)
    for key, value in mean.items():
        assert got[key] == pytest.approx(value, abs=1e-12)


def test_the_selection_rules_of_the_parentage():
    # A quartet and one electron couple to triplets and quintets only: p3 4S reaches
    # 3P alone. A singlet of p4 has no parentage in p3 4S. OEP 11, section 4.5.
    assert {left for _, left in p_shell_channels(3)} == {"3P"}
    for singlet in ("1D", "1S"):
        assert "4S" not in {left for _, left in p_shell_channels(4, singlet)}
    assert {left for _, left in p_shell_channels(4)} == {"4S", "2D", "2P"}
    assert {left for _, left in p_shell_channels(1)} == {"1S"}


# The squared coefficients of fractional parentage, |<l^(n-1) T' | l^n T>|^2, derived by
# hand (no table of them is in the group library):
# - p1, p2, p3 4S, p4 1S, p6: one parent is allowed by the coupling of S and L (4S
#   needs a triplet, 1S of p4 needs L = 1 and S = 1/2), so 1.
# - p5 2P: a single hole; every state of p4 receives the same weight (two electrons
#   can be added to it), so a parent's share is its number of states over 15:
#   3P 9/15, 1D 5/15, 1S 1/15.
# - p3 2D: its stretched state (M_L = 2, M_S = 1/2) is the determinant |1+ 1- 0+|.
#   Removing 0+ leaves |1+ 1-|, pure 1D; removing 1- leaves |1+ 0+|, pure 3P (M_S = 1);
#   removing 1+ leaves |1- 0+|, half 3P and half 1D. So 3P 3/2 and 1D 3/2 of 3: 1/2
#   each.
# - p3 2P: the sum rule sum_T dim(T) n c^2(T -> T') = (7 - n) dim(T') over the terms of
#   p3, with 4S -> 3P = 1 and 2D's halves, gives 3P 1/2, 1D 5/18, 1S 2/9.
# - p4 1D: its stretched state (M_L = 2, M_S = 0) is |1+ 1- 0+ 0-|. Removing 0+ or 0-
#   leaves a state of M_L = 2, pure 2D; removing 1+ or 1- leaves |1- 0+ 0-| or
#   |1+ 0+ 0-|, each half 2D(M_L = 1) and half 2P (lowering |1+ 1- 0-| gives
#   2D(M_L = 1) = (-|1- 0+ 0-| + |1+ 1- -1-|)/sqrt 2). So 2D 3 and 2P 1 of 4.
# - p4 3P: the sum rule over the terms of p4 gives 4S 1/3, then 2D 5/12 and 2P 1/4.
# The coefficients of p_shell_channels are n c^2, a third of them at m = 0.
FRACTIONAL_PARENTAGE = {
    (1, "2P"): {"1S": Fraction(1)},
    (2, "3P"): {"2P": Fraction(1)},
    (2, "1D"): {"2P": Fraction(1)},
    (2, "1S"): {"2P": Fraction(1)},
    (3, "4S"): {"3P": Fraction(1)},
    (3, "2D"): {"3P": Fraction(1, 2), "1D": Fraction(1, 2)},
    (3, "2P"): {"3P": Fraction(1, 2), "1D": Fraction(5, 18), "1S": Fraction(2, 9)},
    (4, "3P"): {"4S": Fraction(1, 3), "2D": Fraction(5, 12), "2P": Fraction(1, 4)},
    (4, "1D"): {"2D": Fraction(3, 4), "2P": Fraction(1, 4)},
    (4, "1S"): {"2P": Fraction(1)},
    (5, "2P"): {"3P": Fraction(3, 5), "1D": Fraction(1, 3), "1S": Fraction(1, 15)},
    (6, "1S"): {"2P": Fraction(1)},
}


def test_every_coefficient_against_the_fractional_parentage():
    # Every term of p1 to p6 and every channel, to rounding (1e-12).
    assert {(n, t) for n in range(1, 7) for t in p_shell_terms(n)} == set(
        FRACTIONAL_PARENTAGE
    )
    for (n, term), parents in FRACTIONAL_PARENTAGE.items():
        got = p_shell_channels(n, term)
        assert set(got) == {(m, t) for t in parents for m in (0, 1)}
        for parent, share in parents.items():
            assert got[0, parent] == pytest.approx(n * share / 3, rel=0, abs=1e-12)
            assert got[1, parent] == pytest.approx(2 * n * share / 3, rel=0, abs=1e-12)


def test_the_parentage_refuses():
    with pytest.raises(ValueError, match="1 to 6"):
        p_shell_channels(0)
    with pytest.raises(ValueError, match="not a term of p3"):
        p_shell_channels(3, "3P")


# ------------------------------------------------------------------------------------
# The untested models
# ------------------------------------------------------------------------------------


@pytest.mark.parametrize(("gas", "stage", "ion"), HIGHER)
def test_a_later_stage_is_untested_and_built_from_its_stage(gas, stage, ion):
    model = _higher(ion)
    record = ionisation_stage(gas, stage)
    electrons = 7 - stage
    assert (model.gas, model.charge, model.status) == (ion, stage, "untested")
    assert model.electrons == 0.5 * electrons  # eta = 1/2 (Q4)
    if gas == "Ne":
        assert (model.structure, model.structure_coefficient) == ("hartree", None)
    else:  # Mironov et al.'s Hartree-Fock coefficient, Hartree's shape (TC-1200)
        assert model.structure == "hartree_scaled"
        assert model.structure_coefficient is not None
    assert (model.static_correction, model.static_constants) == ("tong-lin", (9.0,))
    assert (model.coulomb, model.uncertainty_factor) == ("frequency", 5.0)
    assert sum(c.weight for c in model.channels) == pytest.approx(1.0, abs=1e-12)
    lowest = min(c.ionization_energy for c in model.channels)
    assert lowest == pytest.approx(record.ionization_energy, rel=1e-15, abs=0.0)
    # Each channel at the lowest level of its term, from the stage's levels.
    levels: dict[str, float] = {}
    for level in record.terms:
        term = level.term.removesuffix("*")
        levels[term] = min(levels.get(term, math.inf), level.energy)
    for channel in model.channels:
        term = channel.label.split(",")[0]
        expected = record.ionization_energy + levels[term]
        assert channel.ionization_energy == pytest.approx(expected, rel=1e-15, abs=0.0)
    assert "initial_term" in model.reasons
    assert model.identity.status == "untested"


def _mironov_adk(ion: str) -> float:
    """Mironov et al.'s Table III coefficient of an ion, doubled (ADK's, TC-1099)."""
    return 2 * float(_catalogue.dataset(f"mironov_2025/exact_{ion}").scaled_values()[0])


@pytest.mark.parametrize("ion", [ion for _, _, ion in HIGHER])
def test_a_later_stage_against_a_direct_sum(ion):
    # The static rate of the statistical ion against the sum over its channels written
    # out with the public one-electron formulas: N_eff sum_c (c/n) w_|m|(I_c) S(I_c),
    # with Hartree's coefficient at each channel's energy, for argon times the constant
    # that makes it Mironov et al.'s value (read from the dataset) at the stage's
    # energy (TC-1200). An independent check of the code path. Rounding only (1e-12).
    model = _higher(ion, math.inf)
    gas, _, charge_in = ion.partition("+")
    stage = int(charge_in) + 1
    electrons = 7 - stage
    record = ionisation_stage(gas, stage)
    levels: dict[str, float] = {}
    for level in record.terms:
        term = level.term.removesuffix("*")
        levels[term] = min(levels.get(term, math.inf), level.energy)
    # Below twice the barrier-suppression field, where the correction holds.
    fields = np.array([0.3, 0.8, 1.6]) * model.barrier_suppression_field / AU_FIELD
    total = np.zeros_like(fields)
    scale = 1.0
    if gas == "Ar":
        ground = stage / math.sqrt(2 * record.ionization_energy / AU_ENERGY)
        scale = _mironov_adk(ion) ** 2 / hartree_coefficient_squared(ground, ground - 1)
    for (m, term), coefficient in p_shell_channels(electrons).items():
        energy = (record.ionization_energy + levels[term]) / AU_ENERGY
        n_star = stage / math.sqrt(2 * energy)
        squared = scale * hartree_coefficient_squared(n_star, n_star - 1)
        w = tunnelling_rate_au(fields, energy, squared, 1, m, float(stage))
        s = tong_lin_factor(fields, energy, 9.0, float(stage))
        total += 0.5 * coefficient * w * s
    got = model.instantaneous_rate(fields * AU_FIELD) / AU_ANGULAR_FREQUENCY
    np.testing.assert_allclose(got, total, rtol=1e-12, atol=0)


@pytest.mark.parametrize("ion", ["Ar+2", "Ar+3", "Ar+4", "Ar+5"])
def test_the_channel_rule_of_argons_later_stages(ion):
    # One coefficient per ion (Mironov et al.), carried to the channels with Hartree's
    # dependence on the energy: every channel's static rate over the one-electron rate
    # with Hartree's coefficient at its own energy is the same constant, and that
    # constant times Hartree's formula at the stage's NIST energy is Mironov et al.'s
    # value in ADK's normalisation. Ar+2's channels to 2D and 2P are the ones at other
    # energies; for an ion in 1D or 2D (initial_term) every channel is. Rounding only.
    gas, _, charge_in = ion.partition("+")
    stage = int(charge_in) + 1
    record = ionisation_stage(gas, stage)
    ground = record.n_star
    expected = _mironov_adk(ion) ** 2 / hartree_coefficient_squared(ground, ground - 1)
    initial = {"Ar+2": "1D", "Ar+3": "2D", "Ar+4": "1D", "Ar+5": None}[ion]
    for term in (None, initial):
        model = _higher(ion, math.inf, initial_term=term)
        field = np.array([0.8 * model.barrier_suppression_field])
        rates = model.channel_rates(field)
        for channel, rate in zip(model.channels, rates, strict=True):
            energy = channel.ionization_energy_au
            n_star = stage / math.sqrt(2 * energy)
            bare = tunnelling_rate_au(
                field / AU_FIELD,
                energy,
                hartree_coefficient_squared(n_star, n_star - 1),
                1,
                channel.m,
                float(stage),
            ) * tong_lin_factor(field / AU_FIELD, energy, 9.0, float(stage))
            per = model.electrons * channel.weight * bare
            got = rate / AU_ANGULAR_FREQUENCY / per
            np.testing.assert_allclose(got, expected, rtol=1e-12, atol=0)
    assert model.structure_coefficient == pytest.approx(
        math.sqrt(expected), rel=1e-15, abs=0.0
    )


# The digests of the later stages' models at 800 nm and in a static field, as on main
# before argon took Mironov et al.'s coefficients (TC-1200). Regression pins: neon's
# must not move; argon's must have moved, and are pinned at their new values.
NEON_DIGESTS = {
    "Ne+2": (
        "bb8b973f53c0f6136f04c1eeb319b0d5a17d476b44ae643d8f7d5c5a10f5e210",
        "5ffc888e128765cf04182c442fdfbadd5279ab21c4f283b22d5e398e563bfbed",
    ),
    "Ne+3": (
        "320d6026cd8d13b4e4d0fd15d70e1f99f3bfb72a1793067adc6a998b287a965e",
        "eef8138ef0525789288141414edcc272749aa296a6956e4c8037c50501727eec",
    ),
    "Ne+4": (
        "73922d134175852d6d3d6919a004ab22aa1b51184704d561813a45deebdecc8d",
        "b3e534c6ef14eac18cbd92c3da3cb3da36c18f46378511947613fa2f8d0fe327",
    ),
    "Ne+5": (
        "989352a15f6b9ec96e58de1a75bd2aa007cbaaafeeb092cc4e4a6336ff72dd65",
        "6662f137267adcbc6aac470f72d3b2d70b923cfbf14ab0f2f2f2f62b72381c44",
    ),
}
ARGON_DIGESTS_800NM = {  # (on main with Hartree's formula, now)
    "Ar+2": (
        "f35c9ed4f1df61d8ab7e5fc83eaa2dfd8c26bf45338a6c2a2d50a7f4bc6fe946",
        "9dc2d5c173498fc75a927305b3b84f9b24842d610e75180b8327f4562660524e",
    ),
    "Ar+3": (
        "b357939c5717ebd10aafac40417cc8dfcc37a5213541c5589602ce329a6ab971",
        "a73182c7447c343fce627c0119d696de2e835ab995defbd477f8769b8e00cb7a",
    ),
    "Ar+4": (
        "d9971aa19bf76eb544266c50989c0c487cbf2ee7ff568b3ef3004a26067f9b3f",
        "ea87534aa8d88766d07d8c9fc22d119191fdc8ddd42991d6cb03ad92e8d5f5dd",
    ),
    "Ar+5": (
        "03c4d207fcbae15ed79036d7daf106de0c46ef53df0add375f458b2384940527",
        "738e2d2814e248c89e72bc259b1f3503938422443efc0f273126bc8807cc53a8",
    ),
}
# Neon's static rates on main at 0.3, 1 and 2 times each ion's barrier-suppression
# field (s^-1), a regression pin: 1e-12 is rounding in the sum over channels.
NEON_STATIC_RATES = {
    "Ne+2": (0.31186161930677075, 17179372335554.451, 3125331063671510.5),
    "Ne+3": (0.06922947504428038, 29897536627015.14, 4245980133549928.5),
    "Ne+4": (0.0014930087520838011, 14880623866230.97, 3169669724305172.0),
    "Ne+5": (4.457620857969178e-05, 5943789340185.233, 1770414524186180.0),
}


@pytest.mark.parametrize("ion", list(NEON_DIGESTS))
def test_neons_later_stages_are_unchanged(ion):
    # The maintainer's decision moved argon only: neon's models keep Hartree's formula,
    # their reasons and their digests (OEP 11, Part II, phase 4 continued).
    at_800, static = NEON_DIGESTS[ion]
    assert _higher(ion).identity.digest == at_800
    model = _higher(ion, math.inf)
    assert model.identity.digest == static
    fields = np.array([0.3, 1.0, 2.0]) * model.barrier_suppression_field
    np.testing.assert_allclose(
        model.instantaneous_rate(fields), NEON_STATIC_RATES[ion], rtol=1e-12, atol=0
    )


@pytest.mark.parametrize("ion", list(ARGON_DIGESTS_800NM))
def test_argons_later_stages_have_new_digests(ion):
    before, now = ARGON_DIGESTS_800NM[ion]
    digest = _higher(ion).identity.digest
    assert digest != before
    assert digest == now
    assert "mironov_2025" in _higher(ion).identity.sources


@pytest.mark.parametrize(
    ("ion", "stage", "ratio"),
    [
        ("Ar+2", 3, "1.194"),
        ("Ar+3", 4, "1.414"),
        ("Ar+4", 5, "1.494"),
        ("Ar+5", 6, "1.576"),
    ],
)
def test_argons_reasons_print_the_coefficient_the_model_uses(ion, stage, ratio):
    # The reasons quote the printed coefficient, its double, NIST's energy and the
    # ratio to Hartree's formula there: each recomputed from the data, to the digits
    # printed.
    model = _higher(ion)
    text = model.reasons["structure_coefficient"]
    factor = model.structure_coefficient
    assert factor is not None
    printed = _catalogue.dataset(f"mironov_2025/exact_{ion}").values[0]
    record = ionisation_stage("Ar", stage)
    assert f"{factor:.3f}" == ratio
    assert f"Table III, {printed};" in text
    assert f"{_mironov_adk(ion):.3f} in ADK's normalisation" in text
    assert f"{record.ionization_energy_ev:.4f} eV" in text
    assert f"{ratio} times Hartree's formula" in text
    assert f"({factor**2:.2f} in the rate" in text
    # The citation names the factor and the dataset it comes from.
    assert f"times a factor {factor:.6g}: mironov_2025/exact_{ion}" in model.citation


def test_an_untested_model_is_never_a_default():
    # Q13: the later ions have no default; the refusal names the model to ask for.
    for ion in ("Ar+2", "Ne+5"):
        with pytest.raises(UnavailableModelError, match="'tunnelling' \\(untested\\)"):
            ionisation_rate_model(ion, 800e-9)
    # The last ions: their next electron is an s electron, outside the model's form.
    with pytest.raises(UnavailableModelError, match=r"s electron \(3s2\)"):
        _higher("Ar+6")
    with pytest.raises(UnavailableModelError, match=r"s electron \(2s2\)"):
        ionisation_rate_model("Ne+6", 800e-9)


def test_the_initial_term_moves_the_channels():
    # Q11: Ar+2 in 1D, 1.737 eV above its ground level, ionises to the doublets of
    # Ar+3 only, each channel lower by that energy.
    ground = _higher("Ar+2")
    singlet = _higher("Ar+2", initial_term="1D")
    record = ionisation_stage("Ar", 2)
    (above,) = [lv.energy for lv in record.terms if lv.label == "1D<2>"]
    by_label = {c.label.split(",")[0]: c.ionization_energy for c in ground.channels}
    assert {c.label.split(",")[0] for c in singlet.channels} == {"2D", "2P"}
    for channel in singlet.channels:
        assert channel.label.endswith("(from 1D)")
        expected = by_label[channel.label.split(",")[0]] - above
        assert channel.ionization_energy == pytest.approx(expected, rel=1e-15, abs=0.0)
    assert "1.7370 eV" in singlet.reasons["initial_term"]
    assert singlet.identity.digest != ground.identity.digest
    assert _higher("Ar+2", initial_term="3P") == ground


def test_the_initial_term_is_refused_where_it_does_not_apply():
    with pytest.raises(ArgumentError, match="not a term"):
        _higher("Ar+2", initial_term="4S")
    for species in ("Ar", "He+"):
        with pytest.raises(ArgumentError, match="initial term"):
            ionisation_rate_model(species, 800e-9, initial_term="1D")
    with pytest.raises(ArgumentError, match="initial term"):
        ionisation_rate_model("Ar+", 800e-9, initial_term="2P")
    with pytest.raises(ArgumentError, match="alignment"):
        _higher("Ar+2", alignment=0.5)


# ------------------------------------------------------------------------------------
# V15: the range of a later stage's rate
# ------------------------------------------------------------------------------------


@pytest.mark.parametrize(("gas", "stage", "ion"), HIGHER)
def test_a_later_stage_warns_above_its_photon_fraction(gas, stage, ion):
    # V15 for every later stage: omega / I_p <= 0.225, the shortest wavelength
    # 2 pi hbar c / (0.225 I_p) from the stage's NIST energy (135.27 nm for Ar+2, 34.89
    # nm for Ne+5); one warning a percent below it, none a percent above.
    model = _higher(ion)
    energy = ionisation_stage(gas, stage).ionization_energy
    shortest = 2 * math.pi * HBAR * C / (0.225 * energy)
    assert model.wavelength_range[0] == pytest.approx(shortest, rel=1e-12, abs=0.0)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        model.at_wavelength(shortest * 1.01)
    with pytest.warns(ModelRangeWarning, match="0.225"):
        model.at_wavelength(shortest * 0.99)


def test_the_shortest_wavelengths_of_the_later_stages():
    # The values the manual quotes, to their printed digits.
    got = {ion: _higher(ion).wavelength_range[0] * 1e9 for _, _, ion in HIGHER}
    assert f"{got['Ar+2']:.2f}" == "135.27"
    assert f"{got['Ne+5']:.2f}" == "34.89"


# ------------------------------------------------------------------------------------
# The ladder: V8, allow_untested (Q13)
# ------------------------------------------------------------------------------------


@pytest.mark.parametrize("gas", ["Ne", "Ar"])
def test_the_ladder_of_six_stages(gas):
    ladder = ionisation_ladder(gas, 1030e-9, stages=6, allow_untested=True)
    assert len(ladder) == 6
    # V8: the first stage bit for bit, the second as asked of the ion.
    assert ladder[0] == ionisation_rate_model(gas, 1030e-9)
    assert (
        ladder[0].identity.digest == ionisation_rate_model(gas, 1030e-9).identity.digest
    )
    assert ladder[1] == ionisation_rate_model(f"{gas}+", 1030e-9)
    for stage, model in enumerate(ladder[2:], start=3):
        assert model == _higher(f"{gas}+{stage - 1}", 1030e-9)
        assert model.charge == stage
    fields = np.array([1e10, 3e10])  # inside the neutrals' fitted range
    np.testing.assert_array_equal(
        ladder[0].cycle_averaged_rate(fields),
        ionisation_rate_model(gas, 1030e-9).cycle_averaged_rate(fields),
    )


def test_the_ladder_refuses_the_untested_stages_unless_allowed():
    with pytest.raises(UnavailableModelError, match="the rate of stage 3 of Ar is"):
        ionisation_ladder("Ar", 800e-9, stages=3)
    with pytest.raises(UnavailableModelError, match="rates of stages 3 to 6 of Ne are"):
        ionisation_ladder("Ne", 800e-9, stages=6)
    first, second, third = ionisation_ladder(
        "Ar", 800e-9, stages=3, alignment="as-made", allow_untested=True
    )
    assert second == ionisation_rate_model("Ar+", 800e-9, alignment="as-made")
    assert third == _higher("Ar+2")
    assert first == ionisation_rate_model("Ar", 800e-9)
    # allow_untested changes nothing where no stage is untested.
    assert ionisation_ladder("He", 800e-9, allow_untested=True) == ionisation_ladder(
        "He", 800e-9
    )


@pytest.mark.parametrize(("gas", "stages"), [("Ar", 7), ("He", 3)])
def test_the_ladder_refuses_stages_beyond_the_gas(gas, stages):
    with pytest.raises(UnavailableModelError, match="optmat gives stages 1 to"):
        ionisation_ladder(gas, 800e-9, stages=stages, allow_untested=True)


# ------------------------------------------------------------------------------------
# V16: the cost of dropping the memory of terms
# ------------------------------------------------------------------------------------


def _left_shares(model, amplitude):
    """The shares of the terms of the next ion among the events of a cycle."""
    components = model.alignment_components(amplitude, cycle_averaged=True)
    shares: dict[str, np.ndarray] = {}
    weights = (model.alignment, 1 - model.alignment)
    for weight, channels, rates in zip(
        weights, components.channels, components.channel_rates, strict=True
    ):
        for channel, rate in zip(channels, rates, strict=True):
            term = channel.label.split(",")[0]
            shares[term] = shares.get(term, 0.0) + weight * rate
    total = sum(shares.values())
    return {term: value / total for term, value in shares.items()}


def memory_of_terms(gas: str, alignment: str, fields_au: np.ndarray) -> np.ndarray:
    """V16: the third stage's rate from the terms the second leaves, over the ground's.

    At 800 nm and each amplitude: the shares of 3P, 1D and 1S among the second
    stage's events of a cycle (its cycle-averaged channel rates, at the alignment),
    and the third stage's cycle-averaged rate of an ion in each term, mixed by those
    shares and divided by that of the ion in its ground term.
    """
    amplitude = fields_au * AU_FIELD
    shares = _left_shares(
        ionisation_rate_model(f"{gas}+", 800e-9, alignment=alignment), amplitude
    )
    rates = {
        term: _higher(f"{gas}+2", initial_term=term).cycle_averaged_rate(amplitude)
        for term in shares
    }
    mixed = sum(shares[term] * rates[term] for term in shares)
    return mixed / rates["3P"]


# The manual's table (docs/ions.md, "V16"): fields in au, ratios to two decimals.
V16_FIELDS = {
    "Ar": np.array([0.08, 0.1, 0.15, 0.2, 0.3]),
    "Ne": np.array([0.15, 0.2, 0.3, 0.4, 0.5]),
}
V16_TABLE = {
    ("Ar", "averaged"): [0.97, 0.98, 1.03, 1.07, 1.09],
    ("Ar", "as-made"): [0.88, 0.94, 1.09, 1.18, 1.19],
    ("Ar", "statistical"): [0.98, 0.99, 1.02, 1.04, 1.06],
    ("Ne", "averaged"): [0.97, 0.96, 0.98, 1.02, 1.06],
    ("Ne", "as-made"): [0.83, 0.83, 0.95, 1.07, 1.14],
    ("Ne", "statistical"): [0.98, 0.97, 0.98, 1.01, 1.04],
}


@pytest.mark.parametrize(("gas", "alignment"), list(V16_TABLE))
def test_v16_the_memory_of_terms(gas, alignment):
    # An observation (OEP 11, V16) whose outcome the manual prints: this recomputes
    # it, to the printed rounding (half a unit of the second decimal).
    # Every field is inside both stages' fitted ranges: no warning is raised.
    ratios = memory_of_terms(gas, alignment, V16_FIELDS[gas])
    np.testing.assert_allclose(ratios, V16_TABLE[gas, alignment], rtol=0, atol=0.005)


def test_v16_stays_inside_a_factor_1_25():
    # What enters the uncertainty factor (Q5): over the fields of the table and the
    # three alignments the memory of terms moves the third stage's rate by at most a
    # factor 1.21 (Ne+2, as made, at 0.15 and 0.2 au); 1.25 bounds it with margin.
    worst = max(
        float(np.max(np.abs(np.log(memory_of_terms(g, a, V16_FIELDS[g])))))
        for g, a in V16_TABLE
    )
    assert math.exp(worst) < 1.25


def test_the_uncertainty_factor_of_the_later_stages():
    # Q5: the factors named in the reasons, in quadrature, inside the factor 5 kept as
    # proposed: eta 2, the static correction 2, the coefficient and the memory of terms
    # (V16, 1.21). The rounded values the reasons print, to their digit. Neon (Hartree's
    # formula, reasons unchanged): the coefficient 2.2 for Ne+, up to 2.5 for argon's
    # ions against Mironov et al. Argon (Mironov et al.'s coefficient, TC-1200): the one
    # test in hand, their Ar+ against Ammosov et al.'s handbook value, 1.828 against
    # 1.73, in the rate (from the datasets).
    def quadrature(*factors):
        return math.exp(math.sqrt(sum(math.log(f) ** 2 for f in factors)))

    assert round(quadrature(2, 2, 2.2), 1) == 3.5  # the proposal's base, Q5
    assert round(quadrature(2, 2, 2.5, 1.21), 1) == 3.9
    assert round(2 * 2 * 2.5 * 1.21) == 12
    handbook = float(_catalogue.dataset("ammosov_1986/handbook_Ar+").scaled_values()[0])
    share = (_mironov_adk("Ar+") / handbook) ** 2
    assert (
        f"{_mironov_adk('Ar+'):.3f}, {handbook:.2f}, {share:.2f}" == "1.828, 1.73, 1.12"
    )
    assert round(quadrature(2, 2, 1.12, 1.21), 1) == 2.7
    assert round(2 * 2 * 1.12 * 1.21, 1) == 5.4
    for ion in ("Ar+2", "Ar+5", "Ne+5"):
        assert _higher(ion).uncertainty_factor == 5.0
    assert "factor 1.12 in the rate" in _higher("Ar+2").reasons["uncertainty_factor"]
    assert "up to 2.5 for argon" in _higher("Ne+2").reasons["uncertainty_factor"]


def test_the_manual_prints_the_v16_table():
    # docs/ions.md holds V16_TABLE's rows as printed, two decimals.
    page = (Path(__file__).parents[2] / "docs" / "ions.md").read_text(encoding="utf-8")
    names = {"averaged": "averaged", "as-made": "as made", "statistical": "statistical"}
    ions_ = {"Ar": "Ar⁺", "Ne": "Ne⁺"}
    for (gas, alignment), row in V16_TABLE.items():
        cells = " | ".join(f"{value:.2f}" for value in row)
        assert f"| {ions_[gas]} {names[alignment]} | {cells} |" in page


# ------------------------------------------------------------------------------------
# The builder's checks of a later stage's entry
# ------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("changes", "match"),
    [
        # The stage the entry names must be the one that ionises the ion.
        ({"charge": 4}, "charge 4 is not the stage that ionises Ar\\+2"),
        # Its energy must be the stage record's own.
        (
            {"ionization_energy": "nist_asd_2026/ie_Ar_II"},
            "is not the energy of the stage's record",
        ),
        # An option the class does not have.
        ({"coulomb": "static-field"}, "coulomb = 'static-field' is not one of"),
        # A structure the later stages do not take.
        ({"structure": "tong_2002"}, "structure = 'tong_2002' is not one of the later"),
        # A coefficient that is not the stage record's (another ion's).
        (
            {"structure_coefficient": "mironov_2025/exact_Ar+3"},
            "is not the structure coefficient of the stage's record",
        ),
    ],
)
def test_a_later_stages_entry_is_checked(changes, match):
    by_key = ionisation_rates._catalogue.by_key()  # pyright: ignore[reportPrivateUsage]
    entry = dict(ionisation_rates._ions_table()["Ar+2"]["tunnelling"]) | changes  # pyright: ignore[reportPrivateUsage]
    with pytest.raises(DataError, match=match):
        ionisation_rates._build_ion("Ar+2", "tunnelling", entry, by_key)  # pyright: ignore[reportPrivateUsage]


def test_a_shell_that_is_not_a_p_shell_is_refused():
    # The form holds for an ion whose outer shell is a p shell; Ar6+'s is 3s2.
    assert ionisation_rates._p_electrons("3s2.3p4", "an entry") == 4  # pyright: ignore[reportPrivateUsage]
    assert ionisation_rates._p_electrons("2p", "an entry") == 1  # pyright: ignore[reportPrivateUsage]
    with pytest.raises(DataError, match="'3s2', is not a p shell"):
        ionisation_rates._p_electrons("2p6.3s2", "an entry")  # pyright: ignore[reportPrivateUsage]


def test_a_ground_level_outside_hunds_term_is_refused(monkeypatch):
    # NIST's ground level of each ion is in the term Hund's rules give (tested above
    # for every ion); the builder checks it all the same. Here the rule is made to
    # answer wrongly, so that the check is seen to act.
    monkeypatch.setattr(ionisation_rates, "p_shell_ground_term", lambda _: "1S")
    by_key = ionisation_rates._catalogue.by_key()  # pyright: ignore[reportPrivateUsage]
    entry = dict(ionisation_rates._ions_table()["Ar+2"]["tunnelling"])  # pyright: ignore[reportPrivateUsage]
    with pytest.raises(DataError, match="the ion's ground level is not in 1S, p4's"):
        ionisation_rates._build_ion("Ar+2", "tunnelling", entry, by_key)  # pyright: ignore[reportPrivateUsage]


@pytest.mark.parametrize("electrons", [-1, 7])
def test_a_p_shell_holds_at_most_six_electrons(electrons):
    with pytest.raises(ValueError, match="a p shell holds 0 to 6 electrons"):
        p_shell_terms(electrons)


@pytest.mark.parametrize("ion", ["Kr+", "He+2"])
def test_an_ion_outside_the_ladders_is_refused_with_what_there_is(ion):
    # An ion of a gas without a ladder, or the bare nucleus: the refusal says which
    # stages have rates.
    with pytest.raises(UnavailableModelError, match="the first six of neon and argon"):
        ionisation_rate_model(ion, 800e-9)
