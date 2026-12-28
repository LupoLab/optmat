# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Ne+ and Ar+ (OEP 11, phase 3): the structure coefficient, the static correction and
the channels.

The checks of OEP 11's section 8 made here are V18's script (the coefficient computed in
the curated potential, which must give hydrogen's 2p coefficient), V6 (the static rate
of one electron of Ar+ against Zhang et al.'s, which chooses the static correction) and
V7 (the table of channels).
"""

import importlib.util
import math
import sys
import tomllib
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from optmat import _catalogue
from optmat.constants import AU_ANGULAR_FREQUENCY, AU_ENERGY, AU_FIELD
from optmat.exceptions import UnavailableModelError
from optmat.gas.ionisation_rates import (
    AlignedIonisationRateModel,
    IonisationRateModel,
    ionisation_rate_model,
    tong_lin_factor,
    tunnelling_rate_au,
    zhang_factor,
)
from optmat.gas.ions import (
    ION_STRUCTURE_FILE,
    _clebsch_gordan,  # pyright: ignore[reportPrivateUsage]
    computed_structure_coefficient,
    ionisation_stage,
    p_hole_channels,
)

_TOOL = Path(__file__).parents[2] / "tools" / "ion_structure_coefficients.py"


def _tool():
    spec = importlib.util.spec_from_file_location("ion_structure_coefficients", _TOOL)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def tool():
    return _tool()


@pytest.fixture(scope="module")
def computed(tool):
    # The records as the data file holds them: ``ions`` and ``checks``.
    return tomllib.loads(tool.render(tool.compute()))


def _parts(model):
    """Return a model's C_l and Zhang et al.'s three constants (or its one alpha)."""
    assert model.structure_coefficient is not None
    padded = (*model.static_constants, 0.0, 0.0, 0.0)
    return model.structure_coefficient, (padded[0], padded[1], padded[2])


def _values(key):
    return np.asarray(_catalogue.dataset(key).scaled_values(), dtype=float)


# ------------------------------------------------------------------------------------
# V18: the script
# ------------------------------------------------------------------------------------


def test_the_script_gives_hydrogens_2p_coefficient(tool):
    # V18: 2/sqrt(3) for hydrogen's 2p, a closed form the script does not use; 1e-10
    # is the integration's accuracy with a margin (it gives about 3e-14).
    assert abs(tool.hydrogen_check()) < 1e-10


def test_the_stored_coefficients_are_the_scripts(tool, computed):
    # The file is what the script computes now, to the tool's staleness tolerance.
    with ION_STRUCTURE_FILE.open("rb") as handle:
        stored = tomllib.load(handle)
    assert tool.stale(stored, computed) == []
    assert tool.main(["--check"]) == 0
    # A residual (the tail read at two radii, 1e-9 to 1e-11) is rounding, and its
    # digits differ between platforms: it is held to its bound, not to its digits. A
    # value is held to its digits.
    moved = {s: {k: dict(v) for k, v in computed[s].items()} for s in computed}
    moved["ions"]["Ar+"]["radius_spread"] *= 3.0
    assert tool.stale(stored, moved) == []
    moved["ions"]["Ar+"]["radius_spread"] = 1e-7
    moved["ions"]["Ar+"]["coefficient_tong"] *= 1 + 1e-6
    assert tool.stale(stored, moved) == [
        "ions.Ar+.coefficient_tong",
        "ions.Ar+.radius_spread",
    ]


@pytest.mark.parametrize("ion", ["Ne+", "Ar+"])
def test_the_orbital_is_the_valence_p(computed, ion):
    record = computed["ions"][ion]
    stage = ionisation_stage(ion[:-1], 2)
    # The orbital's energy in the potential within 0.2 % of NIST's ionisation energy:
    # the right orbital was found (the next p orbital is bound by less than half).
    assert -record["energy_hartree"] == pytest.approx(
        stage.ionization_energy / AU_ENERGY, rel=2e-3, abs=0.0
    )
    # The tail matched at 35 and 50 bohr agrees to 1e-8: the Coulomb asymptote holds.
    assert record["radius_spread"] < 1e-8


@pytest.mark.parametrize(("ion", "handbook"), [("Ne+", "Ne+"), ("Ar+", "Ar+")])
def test_the_coefficients_against_the_handbook(ion, handbook):
    # OEP 11, section 4.3: within the stated uncertainty of Ammosov et al.'s value.
    coefficient = computed_structure_coefficient(ion)
    dataset = _catalogue.dataset(f"ammosov_1986/handbook_{handbook}")
    value = float(dataset.scaled_values()[0])
    sigma = float(dataset.standard_uncertainty()[0])
    adk = math.sqrt(coefficient.kappa_l_squared)
    assert abs(adk - value) <= sigma
    assert coefficient.normalisation == "tong_2002"
    assert coefficient.status == "provisional"
    assert coefficient == ionisation_stage(ion[:-1], 2).structure_coefficient


@pytest.mark.parametrize(("gas", "excess"), [("Ar", 0.16), ("Ne", 0.40)])
def test_the_neutrals_printed_coefficients_lie_above_the_far_asymptote(
    computed, gas, excess
):
    # Q16: the same calculation for the neutrals' orbitals gives C_l below Tong et
    # al.'s printed values, by 16 % (Ar) and 40 % (Ne) in the rate (C_l squared), to
    # the digits the status reason prints.
    printed = float(_catalogue.dataset(f"tong_2002/cl_{gas}").scaled_values()[0])
    ratio = (printed / computed["checks"][gas]["coefficient_tong"]) ** 2
    assert ratio - 1 == pytest.approx(excess, rel=0, abs=0.01)
    assert f"{round(100 * excess)} % ({gas})" in (
        computed_structure_coefficient("Ar+").status_reason
    )


def test_only_ne_plus_and_ar_plus_have_a_computed_coefficient():
    with pytest.raises(UnavailableModelError, match="Ne\\+ and Ar\\+"):
        computed_structure_coefficient("He+")


def test_the_whittaker_series_against_its_closed_form(tool):
    # W_{nu, 1/2}(z) for nu = 1 is exactly z e^{-z/2} (the hydrogen 1s tail with l = 0
    # the series terminates): the series and its derivative to rounding.
    for z in (5.0, 20.0, 80.0):
        w, dw = tool.whittaker(1.0, 0, z)
        assert w == pytest.approx(z * math.exp(-z / 2), rel=1e-13, abs=0.0)
        assert dw == pytest.approx((1 - z / 2) * math.exp(-z / 2), rel=1e-12, abs=0.0)


# ------------------------------------------------------------------------------------
# V6: the static one-electron rate of Ar+, which chooses the static correction
# ------------------------------------------------------------------------------------

_TABLE = "zhang_2014/tableX_tonglin_Ar+"
_POTENTIALS = ("zhang_2014/tableX_gsz_Ar+", "zhang_2014/tableX_muller_Ar+")
_GATE = 1.5  # V6's factor, set before the comparison (OEP 11, section 8)


def _table():
    dataset = _catalogue.dataset(_TABLE)
    fields = np.asarray(dataset.abscissa_values(), dtype=float) / AU_FIELD
    return fields, _values(_TABLE)  # the full rate: the record's scale is 2


def _one_electron_ratios(correction):
    # V6's quantity, from the formulas directly: w_0(F; I_p) S(F) with the model's
    # coefficient and correction, no electrons, weights or alignment.
    stage = ionisation_stage("Ar", 2)
    energy = stage.ionization_energy / AU_ENERGY
    model = ionisation_rate_model("Ar+", math.inf, model=correction)
    coefficient, constants = _parts(model)
    squared = coefficient**2 / stage.kappa ** (2 * stage.n_star + 1)
    fields, rates = _table()
    bare = tunnelling_rate_au(fields, energy, squared, 1, 0, 2.0)
    if model.static_correction == "zhang":
        factor = zhang_factor(fields, energy, constants, 2.0)
        limit = 4.5
    else:
        factor = tong_lin_factor(fields, energy, model.static_constants[0], 2.0)
        limit = 2.0
    inside = fields <= limit * energy**2 / 8 * (1 + 1e-12)
    fields, rates, bare, factor = (
        fields[inside],
        rates[inside],
        bare[inside],
        factor[inside],
    )
    # The same through the rate model, one channel at the ground-term energy.
    single = IonisationRateModel.from_parameters(
        "Ar+",
        math.inf,
        ionization_energy=stage.ionization_energy,
        orbital_l=1,
        electrons=1.0,
        structure="tong_2002",
        structure_coefficient=model.structure_coefficient,
        static_correction=model.static_correction,  # pyright: ignore[reportArgumentType]
        static_constants=model.static_constants,
        charge=2,
    )
    routed = single.instantaneous_rate(fields * AU_FIELD) / AU_ANGULAR_FREQUENCY
    np.testing.assert_allclose(routed, bare * factor, rtol=1e-12, atol=0)  # rounding
    return bare * factor / rates, fields / (energy**2 / 8)


def test_v6_zhangs_factor_passes_and_is_the_default():
    ratios, fields = _one_electron_ratios("default")
    assert len(ratios) == 15  # every tabulated field: the table ends at 3.07 F_b
    assert np.all((ratios <= _GATE) & (ratios >= 1 / _GATE))
    # Section 4.3's numbers: 1.39 at 0.58 F_b, then 0.82 to 0.95 (printed digits).
    assert ratios[0] == pytest.approx(1.39, rel=0, abs=0.005)
    assert min(ratios[1:]) == pytest.approx(0.82, rel=0, abs=0.005)
    assert max(ratios[1:]) == pytest.approx(0.95, rel=0, abs=0.006)
    assert fields[0] == pytest.approx(0.58, rel=0, abs=0.005)
    model = ionisation_rate_model("Ar+", 800e-9)
    assert (model.static_correction, model.status) == ("zhang", "provisional")


def test_v6_tong_and_lins_constant_fails_and_is_kept_untested():
    ratios, fields = _one_electron_ratios("tong-lin")
    assert fields[-1] <= 2.0  # to the correction's limit, 2 F_b
    assert np.any(ratios < 1 / _GATE)
    # Section 4.3: 0.65 and 0.57 below F_b, then 0.62 rising to 0.86.
    np.testing.assert_allclose(ratios[:2], [0.65, 0.57], rtol=0, atol=0.006)
    assert ratios[2] == pytest.approx(0.62, rel=0, abs=0.005)
    assert ratios[-1] == pytest.approx(0.86, rel=0, abs=0.005)
    assert np.all(np.diff(ratios[1:]) > 0)
    model = ionisation_rate_model("Ar+", 800e-9, model="tong-lin")
    assert model.status == "untested"
    for value in ("0.65", "0.57", "0.62", "0.86"):
        assert value in model.status_reason


def test_the_spread_of_the_three_potentials():
    # Section 4.3: Zhang et al.'s rates in the GSZ and Muller potentials are 0.76 to
    # 1.10 of those in Tong and Lin's, the uncertainty of the potential.
    _, reference = _table()
    ratios = np.concatenate([_values(key) / reference for key in _POTENTIALS])
    assert ratios.min() == pytest.approx(0.76, rel=0, abs=0.006)
    assert ratios.max() == pytest.approx(1.10, rel=0, abs=0.005)
    assert (
        "0.76 to 1.10"
        in ionisation_rate_model("Ar+", 800e-9).reasons["static_correction"]
    )


def test_ne_plus_takes_tong_and_lins_constant():
    model = ionisation_rate_model("Ne+", 800e-9)
    alpha = float(_values("tong_2005/alpha_Ne+")[0])
    assert (model.static_correction, model.static_constants) == ("tong-lin", (alpha,))
    assert (model.status, model.uncertainty_factor) == ("provisional", 3.0)


# ------------------------------------------------------------------------------------
# V7: the table of channels
# ------------------------------------------------------------------------------------

# OEP 11, equation (7): the coefficients of w_|m|(I_T), as printed; the thing checked.
_EQUATION_7 = {
    0: {(0, "1D"): 2 / 3, (0, "1S"): 1 / 3, (1, "3P"): 3, (1, "1D"): 1},
    1: {
        (0, "3P"): 3 / 2,
        (0, "1D"): 1 / 2,
        (1, "3P"): 3 / 2,
        (1, "1D"): 7 / 6,
        (1, "1S"): 1 / 3,
    },
}
_STATISTICAL = {"3P": 3 / 5, "1D": 1 / 3, "1S": 1 / 15}


def test_the_clebsch_gordan_coefficients():
    # The values the OEP's argument rests on, and orthonormality, to rounding.
    one = Fraction(1)
    zero = Fraction(0)
    squares = [
        _clebsch_gordan(one, zero, one, zero, Fraction(big_l), zero) ** 2
        for big_l in (0, 1, 2)
    ]
    np.testing.assert_allclose(squares, [1 / 3, 0, 2 / 3], rtol=0, atol=1e-15)
    for big_l in (0, 1, 2):
        for other in (0, 1, 2):
            total = sum(
                _clebsch_gordan(
                    one, Fraction(m), one, Fraction(-m), Fraction(big_l), zero
                )
                * _clebsch_gordan(
                    one, Fraction(m), one, Fraction(-m), Fraction(other), zero
                )
                for m in (-1, 0, 1)
            )
            assert total == pytest.approx(float(big_l == other), rel=0, abs=1e-15)
    half = Fraction(1, 2)
    assert _clebsch_gordan(half, half, half, -half, zero, zero) == pytest.approx(
        math.sqrt(0.5), rel=1e-15, abs=0.0
    )
    assert _clebsch_gordan(one, one, one, one, Fraction(2), zero) == 0.0
    assert _clebsch_gordan(one, Fraction(2), one, -one, one, one) == 0.0


@pytest.mark.parametrize("hole", [-1, 0, 1])
def test_the_coefficients_are_equation_7(hole):
    # V7: computed from the Clebsch-Gordan coefficients, against (7), 1e-12.
    got = p_hole_channels(hole)
    expected = _EQUATION_7[abs(hole)]
    assert set(got) == set(expected)
    for key, value in expected.items():
        assert got[key] == pytest.approx(value, rel=0, abs=1e-12)
    assert sum(got.values()) == pytest.approx(5.0, rel=0, abs=1e-12)  # five electrons


def test_every_sublevel_gives_the_statistical_shares():
    # V7: the mean over the three sublevels of the hole is the statistical share of
    # each term, 3/5, 1/3 and 1/15, by rotational invariance.
    for term, share in _STATISTICAL.items():
        mean = (
            sum(
                sum(v for (m, t), v in p_hole_channels(hole).items() if t == term)
                for hole in (-1, 0, 1)
            )
            / 3
        )
        assert mean / 5 == pytest.approx(share, rel=0, abs=1e-12)


def _two_hole_channels(m_hole: int, spin_hole: int) -> dict[tuple[int, str], float]:
    """Derive the channel coefficients from the Slater determinants of two p holes.

    Independent of the Clebsch-Gordan coefficients: the six spin-orbitals (m, s) of a
    p shell, the fifteen antisymmetric two-hole states (the determinants of p^4 by
    particle-hole symmetry), L^2 and S^2 built from the one-particle ladder operators,
    and the terms as the eigenspaces of L^2 + 10 S^2 (3P at 2 + 20, 1D at 6, 1S at 0).
    Removing each of the five electrons in turn from an ion with its hole at
    (``m_hole``, ``spin_hole``) leaves one determinant; its projection on each term,
    summed over the electrons with the same |m|, is the coefficient of w_|m|(I_T).
    """
    orbitals = [(m, s) for m in (-1, 0, 1) for s in (1, -1)]  # s: twice m_s
    size = len(orbitals)

    def one_particle(kind: str) -> np.ndarray:
        op = np.zeros((size, size))
        for j, (m, s) in enumerate(orbitals):
            if kind == "lz":
                op[j, j] = m
            elif kind == "sz":
                op[j, j] = s / 2
            elif kind == "l+" and m < 1:
                op[orbitals.index((m + 1, s)), j] = math.sqrt(2 - m * (m + 1))
            elif kind == "s+" and s == -1:
                op[orbitals.index((m, 1)), j] = 1.0
        return op

    eye = np.eye(size)

    def two_particle(op: np.ndarray) -> np.ndarray:
        return np.kron(op, eye) + np.kron(eye, op)

    def squared(z: np.ndarray, raising: np.ndarray) -> np.ndarray:
        lowering = raising.T
        return z @ z + (raising @ lowering + lowering @ raising) / 2

    l_squared = squared(
        two_particle(one_particle("lz")), two_particle(one_particle("l+"))
    )
    s_squared = squared(
        two_particle(one_particle("sz")), two_particle(one_particle("s+"))
    )
    pairs = [(i, j) for i in range(size) for j in range(i + 1, size)]
    basis = np.zeros((size * size, len(pairs)))  # the antisymmetric two-hole states
    for k, (i, j) in enumerate(pairs):
        basis[i * size + j, k] = math.sqrt(0.5)
        basis[j * size + i, k] = -math.sqrt(0.5)
    casimir = basis.T @ (l_squared + 10 * s_squared) @ basis
    values, vectors = np.linalg.eigh(casimir)
    terms = {"3P": 22.0, "1D": 6.0, "1S": 0.0}
    projectors = {}
    dimensions = []
    for term, value in terms.items():
        chosen = vectors[:, np.abs(values - value) < 1e-9]
        projectors[term] = chosen @ chosen.T
        dimensions.append(chosen.shape[1])
    assert dimensions == [9, 5, 1]  # (2S + 1)(2L + 1): the fifteen states, all placed
    hole = orbitals.index((m_hole, spin_hole))
    coefficients: dict[tuple[int, str], float] = {}
    for removed, (m, _) in enumerate(orbitals):
        if removed == hole:
            continue
        state = np.zeros(len(pairs))
        state[pairs.index((min(hole, removed), max(hole, removed)))] = 1.0
        for term, projector in projectors.items():
            share = float(state @ projector @ state)
            if share > 1e-12:
                key = (abs(m), term)
                coefficients[key] = coefficients.get(key, 0.0) + share
    return coefficients


@pytest.mark.parametrize("hole", [-1, 0, 1])
@pytest.mark.parametrize("spin", [1, -1])
def test_the_coefficients_from_the_determinants_of_p4(hole, spin):
    # V7, independently of the Clebsch-Gordan coefficients and of (7): the channels
    # derived from the two-hole determinants equal p_hole_channels, 1e-12 (rounding of
    # an eigen-decomposition of a 15 x 15 matrix of small integers).
    derived = _two_hole_channels(hole, spin)
    got = p_hole_channels(hole)
    assert set(derived) == set(got)
    for key, value in derived.items():
        assert got[key] == pytest.approx(value, rel=0, abs=1e-12)


def test_each_sublevel_of_the_electron_gives_9_5_1_when_statistical():
    # At P0 = 1/3 the electrons of each |m| leave the three terms in the ratio of
    # their multiplicities, 9 : 5 : 1: (1, 5/9, 1/9) for m = 0 and (2, 10/9, 2/9) for
    # |m| = 1, the two sublevels. A wrong split between |m| = 0 and 1 that kept each
    # orientation's sums would pass the statistical shares and fail this.
    expected = {
        0: {"3P": 1.0, "1D": 5 / 9, "1S": 1 / 9},
        1: {"3P": 2.0, "1D": 10 / 9, "1S": 2 / 9},
    }
    for ion in ("Ne+", "Ar+"):
        model = ionisation_rate_model(ion, 800e-9, alignment="statistical")
        sums: dict[tuple[int, str], float] = {}
        for channel in model.channels:
            # "hole along: 1D, |m| = 0": the term after the orientation
            key = (channel.m, channel.label.split(": ")[-1].split(",")[0])
            sums[key] = sums.get(key, 0.0) + 5 * channel.weight
        for m, shares in expected.items():
            for term, value in shares.items():
                assert sums.get((m, term), 0.0) == pytest.approx(
                    value, rel=0, abs=1e-12
                )
    mean = {}
    for hole in (-1, 0, 1):
        for key, value in p_hole_channels(hole).items():
            mean[key] = mean.get(key, 0.0) + value / 3
    for m, shares in expected.items():
        for term, value in shares.items():
            assert mean.get((m, term), 0.0) == pytest.approx(value, rel=0, abs=1e-12)


def test_a_bad_hole_is_refused():
    with pytest.raises(ValueError, match="m = -1, 0 or 1"):
        p_hole_channels(2)


@pytest.mark.parametrize("ion", ["Ne+", "Ar+"])
def test_the_weights_are_equation_7_over_five(ion):
    # V7: each orientation's weights times five are (7)'s coefficients and sum to
    # one; the model's channels are those weighted by P0 and 1 - P0.
    model = ionisation_rate_model(ion, 800e-9)
    assert isinstance(model, AlignedIonisationRateModel)
    stage = ionisation_stage(ion[:-1], 2)
    lowest = {}
    for level in stage.terms:
        if level.term not in lowest or level.energy < lowest[level.term]:
            lowest[level.term] = level.energy
    for hole, channels in enumerate(model.orientations):
        assert sum(c.weight for c in channels) == pytest.approx(1.0, rel=0, abs=1e-12)
        for channel in channels:
            term = channel.label.split(",")[0]
            assert 5 * channel.weight == pytest.approx(
                _EQUATION_7[hole][channel.m, term], rel=0, abs=1e-12
            )
            assert channel.ionization_energy == pytest.approx(
                stage.ionization_energy + lowest[term], rel=1e-15, abs=0.0
            )
    p0 = model.alignment
    expected = [p0 * c.weight for c in model.orientations[0]] + [
        (1 - p0) * c.weight for c in model.orientations[1]
    ]
    assert [c.weight for c in model.channels] == expected
    assert model.electrons == 2.5  # 5 eta, eta = 1/2 (Q4)


def test_a_statistical_ion_against_a_direct_sum():
    # V7: the static rate of an ion with statistical sublevels, P0 = 1/3, against the
    # sum over (7) written out here with the one-electron formulas, at 1e-12.
    model = ionisation_rate_model("Ar+", math.inf, alignment="statistical")
    stage = ionisation_stage("Ar", 2)
    energies = {"3P": 0.0, "1D": 0.0, "1S": 0.0}
    for level in stage.terms:
        if level.j in {"2", "0"} and level.term in {"1D", "1S"}:
            energies[level.term] = level.energy
    fields = np.array([0.06, 0.1, 0.13, 0.2, 0.4])
    total = np.zeros_like(fields)
    for hole, p_hole in ((0, 1 / 3), (1, 2 / 3)):
        for (m, term), coefficient in _EQUATION_7[hole].items():
            energy = (stage.ionization_energy + energies[term]) / AU_ENERGY
            kappa = math.sqrt(2 * energy)
            c_l, constants = _parts(model)
            squared = c_l**2 / kappa ** (2 * 2 / kappa + 1)
            w = tunnelling_rate_au(fields, energy, squared, 1, m, 2.0)
            s = zhang_factor(fields, energy, constants, 2.0)
            total += 0.5 * p_hole * coefficient * w * s  # eta = 1/2
    got = model.instantaneous_rate(fields * AU_FIELD) / AU_ANGULAR_FREQUENCY
    np.testing.assert_allclose(got, total, rtol=1e-12, atol=0)
