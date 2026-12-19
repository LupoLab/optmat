# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Ne+ and Ar+ (OEP 11, phase 3): the rate as the mixture of the two orientations of
the hole, the cycle-averaged drain, the ladder and the range.

The checks of OEP 11's section 8 made here are V21 (one route for an aligned ion), V22
(W and L by orientation), V8 (the first stage through the ladder) and V15 (the range of
an ion's rate); and the estimate of section 4.4, reproduced from the channel table.
"""

import dataclasses
import math
import warnings

import numpy as np
import pytest

from optmat.constants import AU_ANGULAR_FREQUENCY, AU_ENERGY, AU_FIELD, E_CHARGE
from optmat.exceptions import (
    ArgumentError,
    DataError,
    ModelRangeWarning,
    OptmatError,
    UnavailableModelError,
)
from optmat.gas import ionisation_rates
from optmat.gas.ionisation_rates import (
    AlignedIonisationRateModel,
    AlignmentComponents,
    IonisationRateModel,
    _log_cycle_averages,  # pyright: ignore[reportPrivateUsage]
    coulomb_factor,
    cycle_average_factor,
    ionisation_ladder,
    ionisation_rate_model,
    short_range_rate_au,
    tong_lin_factor,
    tunnelling_rate_au,
    zhang_factor,
)
from optmat.gas.ions import (
    DEFAULT_SHARE,
    alignment_probability,
    computed_structure_coefficient,
    ionisation_stage,
    p_hole_channels,
)

_QUADRATURE = 3e-5
"""The accuracy of the class's quadrature over a cycle (TC-828), and of a comparison
with an independent average over a cycle."""


def _aligned(ion, wavelength, **kwargs) -> AlignedIonisationRateModel:
    model = ionisation_rate_model(ion, wavelength, **kwargs)
    assert isinstance(model, AlignedIonisationRateModel)
    return model


def _fields(model, low=0.3, high=2.0, n=7):
    """Fields from ``low`` to ``high`` times the barrier-suppression field, V/m."""
    return np.linspace(low, high, n) * model.barrier_suppression_field


# ------------------------------------------------------------------------------------
# V21: one route
# ------------------------------------------------------------------------------------


@pytest.mark.parametrize("ion", ["Ne+", "Ar+"])
@pytest.mark.parametrize("wavelength", [270e-9, 800e-9, 1030e-9])
def test_half_alignment_is_half_the_sum_of_the_components(ion, wavelength):
    # V21: the model at P0 = 0.5 against half the sum of its components, 1e-12
    # (rounding: the model is the mixture by construction).
    model = _aligned(ion, wavelength, alignment=0.5)
    fields = _fields(model, high=1.999)  # Ne+'s Tong-Lin factor holds to 2 F_b
    for cycle_averaged in (False, True):
        parts = model.alignment_components(fields, cycle_averaged)
        rate = (
            model.cycle_averaged_rate(fields)
            if cycle_averaged
            else model.instantaneous_rate(fields)
        )
        np.testing.assert_allclose(
            rate, 0.5 * parts.rate.sum(axis=0), rtol=1e-12, atol=0
        )
        np.testing.assert_allclose(
            model.energy_loss_rate(fields, cycle_averaged=cycle_averaged),
            0.5 * parts.energy_loss.sum(axis=0),
            rtol=1e-12,
            atol=0,
        )
    parts = model.alignment_components(fields)
    np.testing.assert_allclose(
        model.channel_rates(fields),
        0.5 * np.concatenate(parts.channel_rates),
        rtol=1e-12,
        atol=0,
    )


def test_the_mixing_gives_seven_eighths_not_six_sevenths():
    # V21's synthetic case (section 4.4): two orientations with the same static rate
    # F^4 and rates with the frequency F^2 and F^4, each normalised by the class's
    # quadrature (3e-5) before the mixing. At the peak their instantaneous rates are
    # 3/4 and 1; the mixture is 7/8. Normalising the mixed sum gives 6/7.
    peak = np.array([1.0])

    def log_terms(power):
        return lambda f: (4 * np.log(f), power * np.log(f))

    instantaneous = []
    for power in (2, 4):
        log_static, log_enhanced = _log_cycle_averages(log_terms(power), peak)
        instantaneous.append(float(np.exp(log_static - log_enhanced)[0]))
    np.testing.assert_allclose(instantaneous, [3 / 4, 1.0], rtol=0, atol=_QUADRATURE)
    parts = AlignmentComponents(
        labels=("along", "across"),
        rate=np.array(instantaneous),
        energy_loss=np.zeros(2),
        channel_rates=(np.zeros(1), np.zeros(1)),
        channels=((), ()),
        cycle_averaged=False,
    )
    mixed, _ = parts.mix(0.5)
    assert float(mixed) == pytest.approx(7 / 8, rel=0, abs=_QUADRATURE)

    def mixed_sum(f):
        return (4 * np.log(f), np.log(0.5 * f**2 + 0.5 * f**4))

    log_static, log_enhanced = _log_cycle_averages(mixed_sum, peak)
    wrong = float(np.exp(log_static - log_enhanced)[0])
    assert wrong == pytest.approx(6 / 7, rel=0, abs=_QUADRATURE)
    assert abs(wrong - 7 / 8) > 100 * _QUADRATURE


def test_the_mixture_refuses_an_alignment_outside_zero_and_one():
    parts = _aligned("Ar+", 800e-9).alignment_components(5e10)
    for bad in (-0.1, 1.1, math.nan):
        with pytest.raises(ArgumentError, match="probability"):
            parts.mix(bad)
    rate, loss = parts.mix(np.array([0.0, 1.0]))
    np.testing.assert_array_equal(rate, parts.rate[::-1].ravel())
    np.testing.assert_array_equal(loss, parts.energy_loss[::-1].ravel())


# ------------------------------------------------------------------------------------
# V22: W and L by orientation
# ------------------------------------------------------------------------------------


def _levels(ion):
    stage = ionisation_stage(ion[:-1], 2)
    lowest = {}
    for level in stage.terms:
        if level.term not in lowest or level.energy < lowest[level.term]:
            lowest[level.term] = level.energy
    return {t: stage.ionization_energy + e for t, e in lowest.items()}


def _static_direct(model, fields_au, hole):
    """W and L of one orientation in a static field, written out from (7)."""
    rate = np.zeros_like(fields_au)
    loss = np.zeros_like(fields_au)
    for (m, term), coefficient in p_hole_channels(hole).items():
        energy_j = _levels(str(model.gas))[term]
        energy = energy_j / AU_ENERGY
        kappa = math.sqrt(2 * energy)
        squared = model.structure_coefficient**2 / kappa ** (2 * 2 / kappa + 1)
        w = tunnelling_rate_au(fields_au, energy, squared, 1, m, 2.0)
        if model.static_correction == "zhang":
            s = zhang_factor(fields_au, energy, model.static_constants, 2.0)
        else:
            s = tong_lin_factor(fields_au, energy, model.static_constants[0], 2.0)
        channel = 0.5 * coefficient * w * s * AU_ANGULAR_FREQUENCY  # eta = 1/2
        rate += channel
        loss += energy_j * channel
    return rate, loss


@pytest.mark.parametrize("ion", ["Ne+", "Ar+"])
@pytest.mark.parametrize("p0", [1.0, 0.0, alignment_probability("averaged")])
def test_static_w_and_l_against_a_direct_sum(ion, p0):
    # V22: W, L and L/W at P0 = 1, 0 and 0.539 against the sum over each bracket of
    # (7) with its energies, in a static field, 1e-12 (rounding).
    model = _aligned(ion, math.inf, alignment=p0)
    fields_au = _fields(model, n=5) / AU_FIELD
    w_along, l_along = _static_direct(model, fields_au, 0)
    w_across, l_across = _static_direct(model, fields_au, 1)
    rate = p0 * w_along + (1 - p0) * w_across
    loss = p0 * l_along + (1 - p0) * l_across
    fields = fields_au * AU_FIELD
    np.testing.assert_allclose(
        model.instantaneous_rate(fields), rate, rtol=1e-12, atol=0
    )
    np.testing.assert_allclose(model.energy_loss_rate(fields), loss, rtol=1e-12, atol=0)
    np.testing.assert_allclose(
        model.energy_per_event(fields), loss / rate, rtol=1e-12, atol=0
    )
    parts = model.alignment_components(fields)
    np.testing.assert_allclose(parts.rate, [w_along, w_across], rtol=1e-12, atol=0)
    np.testing.assert_allclose(
        parts.energy_loss, [l_along, l_across], rtol=1e-12, atol=0
    )


def _cycle_average(function, amplitude, nodes=1200):
    """(2/pi) times the integral of function(F cos phi) on [0, pi/2], Gauss-Legendre."""
    x, weights = np.polynomial.legendre.leggauss(nodes)
    phi = (x + 1) * math.pi / 4
    values = function(np.outer(amplitude, np.cos(phi)))
    return (2 / math.pi) * (math.pi / 4) * values @ weights


def _orientation_sums(model, hole):
    """B, B_0 and L_B of one orientation at finite frequency, from the formulas.

    ``B = sum_c p_c Q w_sr S / cycle_average_factor`` and its static limit ``B_0 =
    sum_c p_c w_stat S`` (the class's sums, OEP 1 and TC-828), written out with the
    module's public functions; ``L_B`` is ``B`` with each channel times its energy.
    Fields in atomic units, any shape.
    """
    omega = model.omega_au
    terms = []
    for (m, term), coefficient in p_hole_channels(hole).items():
        energy_j = _levels(str(model.gas))[term]
        energy = energy_j / AU_ENERGY
        kappa = math.sqrt(2 * energy)
        squared = model.structure_coefficient**2 / kappa ** (2 * 2 / kappa + 1)
        terms.append((coefficient / 5, m, energy, energy_j, squared))

    def correction(f, energy):
        if model.static_correction == "zhang":
            return zhang_factor(f, energy, model.static_constants, 2.0)
        return tong_lin_factor(f, energy, model.static_constants[0], 2.0)

    def b(f):
        return sum(
            p
            * short_range_rate_au(f, omega, e, c2, 1, m)
            * coulomb_factor(f, omega, e, model.coulomb, 2.0)
            / cycle_average_factor(f, e)
            * correction(f, e)
            for p, m, e, _, c2 in terms
        )

    def b0(f):
        return sum(
            p * tunnelling_rate_au(f, e, c2, 1, m, 2.0) * correction(f, e)
            for p, m, e, _, c2 in terms
        )

    def lb(f):
        return sum(
            p
            * ej
            * short_range_rate_au(f, omega, e, c2, 1, m)
            * coulomb_factor(f, omega, e, model.coulomb, 2.0)
            / cycle_average_factor(f, e)
            * correction(f, e)
            for p, m, e, ej, c2 in terms
        )

    return b, b0, lb


@pytest.mark.parametrize("ion", ["Ne+", "Ar+"])
def test_w_and_l_at_finite_frequency_against_a_direct_sum(ion):
    # V22 at 800 nm: each orientation's rates and drains against the sums over its
    # bracket of (7), with the averages over a cycle by an independent quadrature;
    # 3e-5, the accuracy of the class's quadrature, which both the instantaneous rate
    # (through a_0/a) and the cycle-averaged values carry. The instantaneous rate is
    # N_eff B a_0/a and the cycle-averaged N_eff B a_0 (TC-828); the drains are those
    # times the mean energy of an instantaneous event, and of a cycle's events.
    model = _aligned(ion, 800e-9)
    amplitudes = _fields(model, low=0.5, high=1.5, n=3)
    f = amplitudes / AU_FIELD
    instantaneous = model.alignment_components(amplitudes)
    averaged = model.alignment_components(amplitudes, cycle_averaged=True)
    for hole in (0, 1):
        b, b0, lb = _orientation_sums(model, hole)
        a0 = _cycle_average(b0, f) / b0(f)
        a = _cycle_average(b, f) / b(f)
        rate = 2.5 * b(f) * a0 / a * AU_ANGULAR_FREQUENCY
        np.testing.assert_allclose(
            instantaneous.rate[hole], rate, rtol=_QUADRATURE, atol=0
        )
        np.testing.assert_allclose(
            instantaneous.energy_loss[hole] / instantaneous.rate[hole],
            lb(f) / b(f),
            rtol=1e-12,
            atol=0,
        )  # the energy of an instantaneous event: no quadrature in it
        np.testing.assert_allclose(
            averaged.rate[hole],
            2.5 * b(f) * a0 * AU_ANGULAR_FREQUENCY,
            rtol=_QUADRATURE,
            atol=0,
        )
        # The mean energy of a cycle's events: the average of the instantaneous L
        # over that of the instantaneous W, both N_eff (B a_0/a)(F cos phi) weighted.
        orientation = model.orientation_models[hole]
        mean = _cycle_average(orientation.energy_loss_rate, amplitudes) / (
            _cycle_average(orientation.instantaneous_rate, amplitudes)
        )
        np.testing.assert_allclose(
            averaged.energy_loss[hole] / averaged.rate[hole],
            mean,
            rtol=_QUADRATURE,
            atol=0,
        )
        np.testing.assert_allclose(
            averaged.channel_rates[hole].sum(axis=0),
            averaged.rate[hole],
            rtol=1e-12,
            atol=0,
        )
    assert averaged.cycle_averaged
    assert not instantaneous.cycle_averaged
    assert averaged.labels == ("along", "across")
    assert averaged.channels == model.orientations


@pytest.mark.parametrize("ion", ["Ne+", "Ar+"])
def test_an_orientation_at_finite_frequency_is_its_own_model(ion):
    # V22 at 800 nm: each component is the model of its bracket's channels alone,
    # built here from the class with the weights of (7) over five, 1e-12.
    model = _aligned(ion, 800e-9)
    fields = _fields(model, n=5)
    parts = model.alignment_components(fields)
    for k, channels in enumerate(model.orientations):
        alone = IonisationRateModel(
            gas=model.gas,
            wavelength=800e-9,
            model="check",
            channels=channels,
            orbital_l=1,
            structure="tong_2002",
            structure_coefficient=model.structure_coefficient,
            electrons=2.5,
            coulomb=model.coulomb,
            static_correction=model.static_correction,
            static_constants=model.static_constants,
            channel_sum=model.channel_sum,
            averaging=model.averaging,
            uncertainty_factor=math.nan,
            charge=2,
        )
        np.testing.assert_allclose(
            parts.rate[k], alone.instantaneous_rate(fields), rtol=1e-12, atol=0
        )
        np.testing.assert_allclose(
            parts.energy_loss[k], alone.energy_loss_rate(fields), rtol=1e-12, atol=0
        )


def test_energy_per_event_is_formed_after_the_mixing():
    # V22 and section 4.4: L/W of the mixture, which differs from the mixture of the
    # two orientations' energies of an event; and the terms take energy beyond the
    # ground term's.
    model = _aligned("Ar+", 800e-9)
    fields = np.array([0.1 * AU_FIELD])
    parts = model.alignment_components(fields)
    rate, loss = parts.mix(model.alignment)
    np.testing.assert_allclose(
        model.energy_per_event(fields), loss / rate, rtol=1e-12, atol=0
    )
    per_event = parts.energy_loss / parts.rate
    weighted = model.alignment * per_event[0] + (1 - model.alignment) * per_event[1]
    ground = min(c.ionization_energy for c in model.channels)
    above, wrong = (float((e - ground)[0]) / E_CHARGE for e in (loss / rate, weighted))
    assert 0 < above < wrong
    # The hole along the field takes more than 1 eV above the ground term, the hole
    # across it less than 0.15 eV (section 4.4: 1.25 and 0.09 eV in its estimate).
    assert float(per_event[0, 0] - ground) / E_CHARGE > 1.0
    assert float(per_event[1, 0] - ground) / E_CHARGE < 0.15


def test_at_zero_field():
    # V22: W and L are zero, and the energy of an event is the lowest channel's.
    model = _aligned("Ar+", 800e-9)
    ground = min(c.ionization_energy for c in model.channels)
    for cycle_averaged in (False, True):
        parts = model.alignment_components([0.0, 0.0], cycle_averaged)
        assert not parts.rate.any()
        assert not parts.energy_loss.any()
        assert not model.energy_loss_rate(0.0, cycle_averaged=cycle_averaged)
    assert not model.instantaneous_rate(0.0)
    assert float(model.energy_per_event(0.0)) == ground
    # Where the rates underflow the energy is still defined.
    assert math.isfinite(float(model.energy_per_event(1e5)))


# ------------------------------------------------------------------------------------
# The cycle-averaged drain of every stage (OEP 11, section 4.6)
# ------------------------------------------------------------------------------------


def test_neutral_argons_mean_energy_of_a_cycle():
    # Section 4.6: for neutral argon at 800 nm the mean energy of a cycle's events
    # differs from energy_per_event at the amplitude by less than 0.001 eV between
    # 2 and 4e10 V/m.
    argon = ionisation_rate_model("Ar", 800e-9)
    amplitudes = np.linspace(2e10, 4e10, 5)
    mean = argon.energy_loss_rate(amplitudes, cycle_averaged=True) / (
        argon.cycle_averaged_rate(amplitudes)
    )
    assert np.max(np.abs(mean - argon.energy_per_event(amplitudes))) < 1e-3 * E_CHARGE
    # The definition: the cycle-averaged rate times the average of the instantaneous
    # drain over that of the instantaneous rate, 3e-5 (the quadrature).
    ratio = _cycle_average(argon.energy_loss_rate, amplitudes) / _cycle_average(
        argon.instantaneous_rate, amplitudes
    )
    np.testing.assert_allclose(mean, ratio, rtol=_QUADRATURE, atol=0)
    # The instantaneous drain is today's.
    np.testing.assert_array_equal(
        argon.energy_loss_rate(amplitudes),
        np.tensordot(
            [c.ionization_energy for c in argon.channels],
            argon.channel_rates(amplitudes),
            axes=1,
        ),
    )
    assert float(argon.energy_loss_rate(0.0, cycle_averaged=True)) == 0.0


# ------------------------------------------------------------------------------------
# The estimate of section 4.4, from the channel table
# ------------------------------------------------------------------------------------

# OEP 11, section 4.4: in units of the rate of one m = 0 electron to the ground term,
# with the static rate (6), Tong and Lin's S with alpha = 8, equal C_kappa_l and no eta.
_ESTIMATE = {
    0.100: (0.24, 0.83, 1.13, 1.43),
    0.1289: (0.33, 0.91, 1.20, 1.49),
    0.200: (0.58, 1.12, 1.39, 1.66),
}


@pytest.mark.parametrize("field", sorted(_ESTIMATE))
def test_the_estimate_of_section_4_4(field):
    # The table, with NIST's term energies where the estimate took Hassouneh et al.'s
    # (1.73 and 4.12 eV against 1.737 and 4.124): to the printed digits.
    levels = _levels("Ar+")
    ground = levels["3P"] / AU_ENERGY
    squared = computed_structure_coefficient("Ar+").kappa_l_squared
    f = np.array(field)
    unit = tunnelling_rate_au(f, ground, squared, 1, 0, 2.0) * tong_lin_factor(
        f, ground, 8.0, 2.0
    )
    brackets = []
    for hole in (0, 1):
        total = 0.0
        for (m, term), coefficient in p_hole_channels(hole).items():
            energy = levels[term] / AU_ENERGY
            total += (
                coefficient
                * tunnelling_rate_au(f, energy, squared, 1, m, 2.0)
                * tong_lin_factor(f, energy, 8.0, 2.0)
            )
        brackets.append(total / unit)
    a = DEFAULT_SHARE
    for p0, printed in zip(
        (a, (2 + 3 * a) / 9, 1 / 3, (4 - 3 * a) / 9), _ESTIMATE[field], strict=True
    ):
        value = float(p0 * brackets[0] + (1 - p0) * brackets[1])
        assert value == pytest.approx(printed, rel=0, abs=0.0051)


# ------------------------------------------------------------------------------------
# The alignment through the interface
# ------------------------------------------------------------------------------------


@pytest.mark.parametrize("ion", ["Ne+", "Ar+"])
def test_the_default_alignment_is_averaged(ion):
    # Q3: averaged, (2 + 3a)/9 with a = 0.95.
    model = _aligned(ion, 800e-9)
    assert model.alignment == alignment_probability("averaged") == (2 + 3 * 0.95) / 9
    assert model.share == DEFAULT_SHARE
    assert _aligned(ion, 800e-9, alignment="averaged") == model
    made = _aligned(ion, 800e-9, alignment="as-made", share=0.9)
    assert (made.alignment, made.share) == (0.9, 0.9)
    assert _aligned(ion, 800e-9, share=1.0).alignment == 5 / 9


def test_the_alignment_moves_the_rate_between_the_orientations():
    fields = np.array([1e11])
    models = [_aligned("Ar+", 800e-9, alignment=p) for p in (1.0, 0.5, 0.0)]
    rates = [float(m.instantaneous_rate(fields)[0]) for m in models]
    assert rates[0] < rates[1] < rates[2]
    span = models[1].alignment_range(fields)
    (w_one, _), (w_zero, _) = span.any_state
    assert (float(w_one[0]), float(w_zero[0])) == pytest.approx(
        (rates[0], rates[2]), rel=1e-12, abs=0.0
    )
    (w_made, _), (w_half, _) = span.free_motion
    parts = models[1].alignment_components(fields)
    a = span.share
    assert float(w_made[0]) == pytest.approx(
        float(parts.mix(a)[0][0]), rel=1e-15, abs=0.0
    )
    assert float(w_half[0]) == pytest.approx(
        float(parts.mix((4 - 3 * a) / 9)[0][0]), rel=1e-15, abs=0.0
    )


def test_alignment_is_refused_where_the_rate_does_not_depend_on_it():
    for species in ("Ar", "He+", "He"):
        with pytest.raises(ArgumentError, match="alignment"):
            ionisation_rate_model(species, 800e-9, alignment=0.5)
        with pytest.raises(ArgumentError, match="share"):
            ionisation_rate_model(species, 800e-9, share=0.9)
    with pytest.raises(ArgumentError):
        ionisation_rate_model("Ar+", 800e-9, alignment=1.5)


def test_with_parameters_on_an_aligned_ion():
    model = _aligned("Ar+", 800e-9)
    moved = model.with_parameters(alignment="statistical")
    expected = _aligned("Ar+", 800e-9, alignment="statistical")
    fields = np.array([6e10, 1.2e11])
    np.testing.assert_array_equal(
        moved.instantaneous_rate(fields), expected.instantaneous_rate(fields)
    )
    assert moved.status == "user"
    assert moved.base == model.identity.digest
    shifted = model.with_parameters(ionization_energy=28.0 * E_CHARGE)
    assert isinstance(shifted, AlignedIonisationRateModel)
    assert min(c.ionization_energy for c in shifted.channels) == 28.0 * E_CHARGE
    gaps = [c.ionization_energy - 28.0 * E_CHARGE for c in shifted.orientations[0]]
    expected_gaps = [
        c.ionization_energy - min(c.ionization_energy for c in model.channels)
        for c in model.orientations[0]
    ]
    np.testing.assert_allclose(gaps, expected_gaps, rtol=0, atol=1e-30)
    assert math.isnan(shifted.uncertainty_factor)
    eta = model.with_parameters(electrons=5.0)
    np.testing.assert_allclose(
        eta.instantaneous_rate(fields),
        2 * model.instantaneous_rate(fields),
        rtol=1e-12,
        atol=0,
    )  # eta = 1 doubles the rate (Q4)
    for derived in ("channels", "orientations"):
        with pytest.raises(OptmatError, match="derived"):
            model.with_parameters(**{derived: ()})


def test_the_aligned_model_checks_itself():
    model = _aligned("Ar+", 800e-9)
    with pytest.raises(ValueError, match="alignment"):
        dataclasses.replace(model, alignment=1.5)
    with pytest.raises(ValueError, match="share"):
        dataclasses.replace(model, share=-1.0)
    with pytest.raises(ValueError, match="mixed"):
        dataclasses.replace(model, alignment=0.2)
    halved = tuple(
        dataclasses.replace(c, weight=c.weight / 2) for c in model.orientations[0]
    )
    with pytest.raises(ValueError, match="sum to 1"):
        dataclasses.replace(model, orientations=(halved, model.orientations[1]))


def test_a_circular_rate_is_refused_for_an_aligned_ion():
    with pytest.raises(UnavailableModelError, match="circularly"):
        _aligned("Ar+", 800e-9).circular_rate(1e11)


def test_the_point_of_the_table():
    # The one electron left along the field cannot leave the ground term: no channel
    # of the hole along the field removes m = 0 to 3P (Brown and van der Hart 2013).
    along, across = _aligned("Ar+", 800e-9).orientations
    assert {(c.m, c.label.split(",")[0]) for c in along} == {
        (1, "3P"),
        (0, "1D"),
        (1, "1D"),
        (0, "1S"),
    }
    assert (0, "3P") in {(c.m, c.label.split(",")[0]) for c in across}


def test_the_ground_term_model_for_comparison():
    # Q2: the ground term alone stays available, with every channel at its energy.
    model = _aligned("Ar+", 800e-9, model="ground-term")
    assert model.status == "comparison"
    energies = {c.ionization_energy for c in model.channels}
    assert energies == {ionisation_stage("Ar", 2).ionization_energy}
    fields = np.array([1e11])
    assert model.instantaneous_rate(fields) > _aligned(
        "Ar+", 800e-9
    ).instantaneous_rate(fields)


def test_the_identity_of_an_aligned_ion():
    model = _aligned("Ar+", 800e-9)
    record = model.identity_record()
    assert (
        record["versions"]["optmat.gas.ionisation_rates.AlignedIonisationRateModel"]
        == 1
    )
    assert record["fields"]["alignment"] == model.alignment
    # A channel's m is in the record only where it is not zero, as for the neutrals.
    assert {"m" in c for c in record["fields"]["channels"]} == {True, False}
    assert all(c.get("m", 0) in {0, 1} for c in record["fields"]["channels"])
    other = _aligned("Ar+", 800e-9, alignment=0.5)
    assert other.identity.digest != model.identity.digest
    assert model.identity.name == "rate/default/Ar+@800nm"
    neutral = ionisation_rate_model("Ar", 800e-9).identity_record()
    assert all("m" not in c for c in neutral["fields"]["channels"])


def test_an_aligned_ion_at_another_wavelength():
    model = _aligned("Ar+", 800e-9)
    moved = model.at_wavelength(400e-9)
    assert isinstance(moved, AlignedIonisationRateModel)
    assert moved.orientation_models[0].wavelength == 400e-9
    assert moved == _aligned("Ar+", 400e-9)


def test_a_field_above_the_range_warns_once_and_is_held():
    model = _aligned("Ne+", 800e-9)
    beyond = 3 * model.barrier_suppression_field
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        held = model.instantaneous_rate([beyond, model.maximum_field])
        parts = model.alignment_components(beyond)
        loss = model.energy_loss_rate(beyond)
    assert [w.category for w in caught] == [ModelRangeWarning] * 3
    assert held[0] == held[1]
    assert float(loss) == pytest.approx(
        float(model.energy_loss_rate(model.maximum_field)), rel=1e-15, abs=0.0
    )
    assert parts.rate.shape == (2,)


@pytest.mark.parametrize(
    ("changes", "match"),
    [
        ({"static_constants": "zhang_2014/no_such_table"}, "unknown dataset"),
        ({"terms": "fine-structure"}, "by-term"),
    ],
)
def test_a_term_channel_entry_is_checked(changes, match):
    by_key = ionisation_rates._catalogue.by_key()  # pyright: ignore[reportPrivateUsage]
    entry = dict(ionisation_rates._ions_table()["Ar+"]["default"]) | changes  # pyright: ignore[reportPrivateUsage]
    with pytest.raises(DataError, match=match):
        ionisation_rates._build_ion("Ar+", "default", entry, by_key)  # pyright: ignore[reportPrivateUsage]


def test_an_untested_default_of_ar_plus_is_refused():
    # Q13: Tong and Lin's constant fails V6 and so cannot be the default.
    by_key = ionisation_rates._catalogue.by_key()  # pyright: ignore[reportPrivateUsage]
    entry = dict(ionisation_rates._ions_table()["Ar+"]["tong-lin"])  # pyright: ignore[reportPrivateUsage]
    with pytest.raises(DataError, match="validated or provisional"):
        ionisation_rates._build_ion("Ar+", "default", entry, by_key)  # pyright: ignore[reportPrivateUsage]


# ------------------------------------------------------------------------------------
# V8: the ladder
# ------------------------------------------------------------------------------------


@pytest.mark.parametrize("gas", ["He", "Ne", "Ar"])
@pytest.mark.parametrize("wavelength", [800e-9, 1030e-9, math.inf])
def test_the_first_stage_through_the_ladder_is_todays_model(gas, wavelength):
    # V8: bit for bit, the same model and the same rates.
    first, second = ionisation_ladder(gas, wavelength)
    today = ionisation_rate_model(gas, wavelength)
    assert first == today
    assert first.identity.digest == today.identity.digest
    fields = np.array([1e10, 3e10, 6e10])
    np.testing.assert_array_equal(
        first.cycle_averaged_rate(fields), today.cycle_averaged_rate(fields)
    )
    np.testing.assert_array_equal(
        first.instantaneous_rate(fields), today.instantaneous_rate(fields)
    )
    assert second == ionisation_rate_model(f"{gas}+", wavelength)


def test_the_ladder_passes_the_alignment_to_the_second_stage_only():
    first, second = ionisation_ladder("Ar", 800e-9, alignment="as-made", share=0.9)
    assert first == ionisation_rate_model("Ar", 800e-9)
    assert isinstance(second, AlignedIonisationRateModel)
    assert second.alignment == 0.9
    (only,) = ionisation_ladder("Ne", 800e-9, stages=1)
    assert only == ionisation_rate_model("Ne", 800e-9)
    assert ionisation_ladder("Ar", 800e-9)[1] == second.with_alignment(
        "averaged", DEFAULT_SHARE
    )


@pytest.mark.parametrize(
    ("kwargs", "error", "match"),
    [
        ({"stages": 3}, UnavailableModelError, "phase 4"),
        ({"stages": 0}, ArgumentError, "positive integer"),
        ({"stages": True}, ArgumentError, "positive integer"),
    ],
)
def test_the_ladder_refuses(kwargs, error, match):
    with pytest.raises(error, match=match):
        ionisation_ladder("Ar", 800e-9, **kwargs)


def test_the_ladder_refuses_an_alignment_for_helium():
    with pytest.raises(ArgumentError, match="alignment"):
        ionisation_ladder("He", 800e-9, alignment=0.5)


# ------------------------------------------------------------------------------------
# V15: the range of an ion's rate
# ------------------------------------------------------------------------------------


@pytest.mark.parametrize(("ion", "shortest_nm"), [("Ar+", 199), ("Ne+", 135)])
def test_an_ion_warns_above_0_225_of_its_energy_and_not_below(ion, shortest_nm):
    # V15: omega/I_p <= 0.225, from 199 nm for Ar+ and 135 nm for Ne+ (section 4.3),
    # one warning for the mixture.
    model = _aligned(ion, 800e-9)
    assert model.wavelength_range[0] * 1e9 == pytest.approx(shortest_nm, rel=0, abs=0.5)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _aligned(ion, model.wavelength_range[0] * 1.001)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _aligned(ion, model.wavelength_range[0] * 0.999)
    assert [w.category for w in caught] == [ModelRangeWarning]
    assert "0.225" in str(caught[0].message)


# ------------------------------------------------------------------------------------
# The cycle-averaged drain, against values recorded before it was restructured
# ------------------------------------------------------------------------------------

# Recorded from this module before the evaluation of the cycle-averaged channel rates
# was restructured to evaluate each channel sum once: the restructuring is exact, and
# these pin that it changed no value. 1e-12 relative: the arithmetic is the same, so
# only a platform's libm could move the last digits.
_RESTRUCTURED = 1e-12
_RECORDED_FIELDS = [30000000000.0, 60000000000.0, 100000000000.0, 150000000000.0]
_RECORDED = {
    ("Ar+", 8e-07): {
        "drain": [
            9.195467699617881e-11,
            1.014751819749924e-05,
            0.000974037500924671,
            0.006079499228085259,
        ],
        "energy_loss": [
            [
                9.734115175932423e-12,
                2.723203160939122e-06,
                0.0004263331504433747,
                0.0034680530314048644,
            ],
            [
                1.8804376731622579e-10,
                1.8824127336611664e-05,
                0.00161412571775221,
                0.009131430325410538,
            ],
        ],
        "along": [
            [
                1001316.2652842832,
                160612590660.10886,
                19730829421378.656,
                146667302553973.16,
            ],
            [
                1096681.91777135,
                390992442778.38007,
                59673162647190.85,
                448136888990543.94,
            ],
            [
                18485.28165423296,
                11274841942.806314,
                2681143938262.995,
                28700632111454.777,
            ],
            [
                10731.288782921065,
                23491973580.934544,
                8964716216867.785,
                113068148459040.52,
            ],
        ],
        "across": [
            [
                41080581.64180912,
                3845293838468.1543,
                303522826485164.44,
                1590939301121453.5,
            ],
            [500780.670174106, 80428722042.14993, 9876822802825.496, 73438903752212.42],
            [
                822721.8823183473,
                293692432693.10004,
                44806564049825.18,
                336584835553317.25,
            ],
            [
                21571.80668503701,
                13174150758.465998,
                3131602579137.648,
                33532275267468.195,
            ],
            [
                108.69152660092313,
                405847789.2061831,
                241424460333.66632,
                4363870341124.5864,
            ],
        ],
    },
    ("Ne+", 8e-07): {
        "drain": [
            1.184686929738754e-20,
            1.4849928035232288e-11,
            3.1898170431022365e-07,
            5.311630358110965e-05,
        ],
        "energy_loss": [
            [
                4.029481410550943e-22,
                1.2082070082736092e-12,
                5.649315701663096e-08,
                1.5937014108798497e-05,
            ],
            [
                2.5221090407800153e-20,
                3.0792662247461106e-11,
                6.257454282557476e-07,
                9.656679850658172e-05,
            ],
        ],
        "along": [
            [
                5.5230378683398134e-05,
                110956.54216288845,
                3381949995.122208,
                717191742851.7032,
            ],
            [
                5.660176986709064e-06,
                66150.54374437436,
                4550933709.422734,
                1403051595739.9348,
            ],
            [
                5.554744070961651e-08,
                1081.0340106038004,
                115572715.38445447,
                51622615138.56679,
            ],
            [
                3.3172254142861924e-09,
                553.9609039802441,
                166330201.3248511,
                122075022887.10623,
            ],
        ],
        "across": [
            [
                0.0038107609456371084,
                4581596.032832981,
                89820003660.98157,
                13151380566262.248,
            ],
            [
                2.753205513918169e-05,
                55442.9141188608,
                1692533681.7198532,
                358875191308.02655,
            ],
            [
                4.2323421154348935e-06,
                49581.72918870212,
                3416352987.651705,
                1053107006044.7208,
            ],
            [
                6.461005654918187e-08,
                1260.4177131640138,
                134959532.28624484,
                60273133059.36203,
            ],
            [
                1.9463080610440377e-11,
                5.39067175934282,
                2512735.006122022,
                2671469920.120737,
            ],
        ],
    },
    ("Ar+", 4e-07): {
        "drain": [
            9.65415847687176e-09,
            2.7925811005506134e-05,
            0.0010832224648383668,
            0.0055050941754154585,
        ],
        "energy_loss": [
            [
                1.6369768160254652e-09,
                9.024756151609362e-06,
                0.0005096451575401928,
                0.0032448785020180973,
            ],
            [
                1.9023635839547547e-08,
                5.001499559379513e-05,
                0.0017535477516808112,
                0.008146551046735267,
            ],
        ],
        "along": [
            [
                127858463.50417617,
                475330638858.44434,
                22444756567595.207,
                133263668012562.3,
            ],
            [
                216820700.93053147,
                1306448100031.2927,
                70581577212133.3,
                415297703559588.75,
            ],
            [
                4753278.007819231,
                43307886023.92837,
                3398831008179.6475,
                27564072897665.895,
            ],
            [
                5593750.170693714,
                112017218512.2233,
                12226898396406.01,
                112285485921401.77,
            ],
        ],
        "across": [
            [
                4054641152.9007087,
                9959619107121.182,
                323799026010983.25,
                1401280894402556.8,
            ],
            [
                63935495.59920172,
                238252276800.4871,
                11256184256312.92,
                66934076081702.74,
            ],
            [
                162634976.18365046,
                982285380492.4973,
                53095670310908.336,
                312884906605291.25,
            ],
            [
                5546261.069989264,
                50654421714.01104,
                3977253372196.4136,
                32304856061690.94,
            ],
            [
                74196.04110653598,
                2242428624.3532343,
                355120688520.8896,
                4515855436380.608,
            ],
        ],
    },
}
_RECORDED_NEUTRAL = [
    2.0025684932970774e-11,
    3.3857897276943603e-07,
    5.406837798605356e-05,
    0.0007530666060743797,
]


@pytest.mark.parametrize(("ion", "wavelength"), list(_RECORDED))
def test_the_cycle_averaged_drain_is_the_recorded_one(ion, wavelength):
    model = ionisation_rate_model(ion, wavelength)
    recorded = _RECORDED[(ion, wavelength)]
    drain = model.energy_loss_rate(_RECORDED_FIELDS, cycle_averaged=True)
    np.testing.assert_allclose(drain, recorded["drain"], rtol=_RESTRUCTURED, atol=0)
    parts = model.alignment_components(_RECORDED_FIELDS, cycle_averaged=True)
    np.testing.assert_allclose(
        parts.energy_loss, recorded["energy_loss"], rtol=_RESTRUCTURED, atol=0
    )
    for rates, key in zip(parts.channel_rates, ("along", "across"), strict=True):
        np.testing.assert_allclose(rates, recorded[key], rtol=_RESTRUCTURED, atol=0)
    # The components' drains are the orientations' own, formed the same way.
    for loss, orientation in zip(
        parts.energy_loss, model.orientation_models, strict=True
    ):
        np.testing.assert_array_equal(
            loss, orientation.energy_loss_rate(_RECORDED_FIELDS, cycle_averaged=True)
        )


def test_neutral_argons_cycle_averaged_drain_is_the_recorded_one():
    model = ionisation_rate_model("Ar", 800e-9)
    fields = [f * 0.4 for f in _RECORDED_FIELDS]
    np.testing.assert_allclose(
        model.energy_loss_rate(fields, cycle_averaged=True),
        _RECORDED_NEUTRAL,
        rtol=_RESTRUCTURED,
        atol=0,
    )
