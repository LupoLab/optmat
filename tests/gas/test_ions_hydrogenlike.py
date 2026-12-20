# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""He+ (OEP 11, phase 2): the rate by scaling, the exact polarizability, the cubic
response, and the charge in the rate model with the first stage untouched.

The checks of OEP 11's section 8 are named where they are made: V1, V2, V4, V5 (for
He+), V12, V15 and V17.
"""

import dataclasses
import math
import platform
import warnings

import numpy as np
import pytest
from scipy import integrate, special

from optmat.constants import (
    AU_ANGULAR_FREQUENCY,
    AU_ENERGY,
    AU_FIELD,
    AU_POLARIZABILITY,
    E_CHARGE,
    HBAR,
    C,
)
from optmat.datasets import datasets
from optmat.exceptions import DataError, ModelRangeWarning, UnavailableModelError
from optmat.gas import ionisation_rates, ionisation_validation
from optmat.gas.euv import MB_PER_INVERSE_EV
from optmat.gas.ionisation_rates import (
    Channel,
    IonisationRateModel,
    ionisation_rate_model,
)
from optmat.gas.ions import (
    HELIUM_NUCLEUS_MASS_RATIO,
    HydrogenLikeModel,
    hydrogen_continuum_density_au,
    hydrogen_like_cross_section,
    hydrogen_like_dipole_sum,
    hydrogen_like_ionization_energy,
    hydrogen_like_lines,
    hydrogen_like_polarizability,
    hydrogen_like_structure_coefficient,
    hydrogen_line_strengths,
    ion_default,
    ion_hyperpolarizability,
    ion_models,
    polarizability_band,
)
from optmat.gas.models.registry import default_model, model, models, refractivity


def _dataset(key):
    (dataset,) = [d for d in datasets() if d.key == key]
    return dataset


def _omega_au(wavelength):
    return 2 * math.pi * C / wavelength / AU_ANGULAR_FREQUENCY


def _hydrogen(wavelength):
    """Hydrogen's model with the default's form (TC-833's candidate, ``frequency``)."""
    return ionisation_validation.hydrogen_model(wavelength, "frequency")


def _scaled_ion(wavelength, **changes):
    """He+ as hydrogen scaled exactly: I_p = 2 hartree, C_l = 2 Z^(3/2)."""
    alpha = float(_dataset("tong_2005/alpha_H").scaled_values()[0])
    settings = {
        "ionization_energy": 2.0 * AU_ENERGY,
        "orbital_l": 0,
        "electrons": 1.0,
        "structure": "tong_2002",
        "structure_coefficient": hydrogen_like_structure_coefficient(2),
        "coulomb": "frequency",
        "static_constants": (alpha,),
        "charge": 2,
    } | changes
    return IonisationRateModel.from_parameters("He+ scaled", wavelength, **settings)


# ------------------------------------------------------------------------------------
# The first stage untouched
# ------------------------------------------------------------------------------------

# The rates of the default at 800 nm, recorded before the charge was added to the
# class (commit 985cdec), at 1e10, 3e10 and 6e10 V/m: cycle averaged, instantaneous.
RECORDED = {
    "He": (
        ("0x1.1445e65287918p-16", "0x1.8dddc04c077dep+22", "0x1.4e3b8674b1fe8p+38"),
        ("0x1.ca09a61093b0dp-14", "0x1.1637520f2aab9p+25", "0x1.7409d3b6fae18p+40"),
    ),
    "Ne": (
        ("0x1.f384d7f7c2dd3p-5", "0x1.b690ad74489ecp+28", "0x1.9d8d4b2572653p+41"),
        ("0x1.80d2d20692ed0p-2", "0x1.18eacb062ac7ap+31", "0x1.9e866ba5f9f60p+43"),
    ),
    "Ar": (
        ("0x1.8a32a2b7fbaebp+18", "0x1.6bb57cf133da7p+40", "0x1.0e4f8a9261186p+48"),
        ("0x1.fad99036c0470p+20", "0x1.7437eaacf325cp+42", "0x1.969084f61b9f6p+49"),
    ),
}


@pytest.mark.parametrize("gas", sorted(RECORDED))
def test_the_neutral_rates_are_what_they_were(gas):
    # OEP 11, section 10 (V8's first stage): bit for bit where the values were
    # recorded (macOS on arm64, as tests/test_golden_models.py's digests); elsewhere
    # another libm's exp and log may differ in the last bits, within 1e-12 relative,
    # far below any difference the charge could make.
    rate = ionisation_rate_model(gas, 800e-9)
    fields = np.array([1e10, 3e10, 6e10])
    averaged, instantaneous = RECORDED[gas]
    now = (rate.cycle_averaged_rate(fields), rate.instantaneous_rate(fields))
    for values, recorded in zip(now, (averaged, instantaneous), strict=True):
        expected = np.array([float.fromhex(h) for h in recorded])
        if (platform.system(), platform.machine()) == ("Darwin", "arm64"):
            np.testing.assert_array_equal(values, expected)
        else:
            np.testing.assert_allclose(values, expected, rtol=1e-12, atol=0)
    assert rate.charge == 1


def test_a_neutral_record_has_no_charge_and_an_ion_has_one():
    # The field added for the ions stays out of a neutral's identity, so its digest
    # is the one tests/data/golden_models.json recorded before the field existed.
    assert (
        "charge" not in ionisation_rate_model("Ar", 800e-9).identity_record()["fields"]
    )
    ion = ionisation_rate_model("He+", 800e-9)
    assert ion.identity_record()["fields"]["charge"] == 2
    one = _scaled_ion(800e-9)
    assert one.identity.digest != dataclasses.replace(one, charge=3).identity.digest


@pytest.mark.parametrize("charge", [0, -1, True])
def test_the_charge_is_a_positive_integer(charge):
    with pytest.raises(ValueError, match="positive integer"):
        _scaled_ion(800e-9, charge=charge)


def test_a_fractional_charge_is_refused():
    # By the annotations during the tests (beartype), by the check without them.
    with pytest.raises((TypeError, ValueError)):
        _scaled_ion(800e-9, charge=1.5)


def test_the_barrier_suppression_field_carries_the_charge():
    ion = ionisation_rate_model("He+", 800e-9)
    energy = ion.channels[0].ionization_energy_au
    # I_p^2 / 4Z, Z = 2: 0.5 au with I_p = 2 hartree, a little less with NIST's.
    assert ion.barrier_suppression_field == pytest.approx(
        energy**2 / 8 * AU_FIELD, rel=1e-15, abs=0.0
    )
    assert ion.maximum_field == pytest.approx(2 * ion.barrier_suppression_field)


# ------------------------------------------------------------------------------------
# V15: the range in frequency
# ------------------------------------------------------------------------------------


def test_an_ion_warns_above_omega_over_ip_of_0_225_and_not_below():
    ion = ionisation_rate_model("He+", 800e-9)
    energy = ion.channels[0].ionization_energy
    edge = 2 * math.pi * HBAR * C / (0.225 * energy)
    shortest, longest = ion.wavelength_range
    # The edge from the definition, to rounding; 101 nm for He+ (OEP 11, 4.3).
    assert shortest == pytest.approx(edge, rel=1e-9, abs=0.0)
    assert 101e-9 < shortest < 101.5e-9
    assert math.isinf(longest)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ion.at_wavelength(shortest * (1 + 1e-9))
        ionisation_rate_model("He+", 270e-9)
    with pytest.warns(ModelRangeWarning, match=r"above 0\.225"):
        ion.at_wavelength(shortest * (1 - 1e-9))
    with pytest.warns(ModelRangeWarning, match=r"above 0\.225"):
        ionisation_rate_model("He+", 100e-9)


def test_a_neutral_keeps_its_350_nm():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ionisation_rate_model("Ar", 351e-9)
        ionisation_rate_model("He", 351e-9)
    for gas in ("He", "Ar"):
        with pytest.warns(ModelRangeWarning, match="below the shortest wavelength"):
            ionisation_rate_model(gas, 349e-9)
    assert ionisation_rate_model("He", 800e-9).wavelength_range == (350e-9, math.inf)


def test_a_custom_ion_has_the_scaled_range():
    # 0.225 of 2 hartree: 101.2 nm for the exact energy.
    with pytest.warns(ModelRangeWarning, match="He\\+ scaled"):
        _scaled_ion(100e-9)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _scaled_ion(102e-9)


# ------------------------------------------------------------------------------------
# V1: the rate of He+ is hydrogen's model, scaled
# ------------------------------------------------------------------------------------

WAVELENGTHS = (400e-9, 800e-9, 1030e-9)


@pytest.mark.parametrize("wavelength", [*WAVELENGTHS, math.inf])
def test_the_scaled_ion_is_four_times_hydrogen_at_an_eighth_of_the_field(wavelength):
    # OEP 11, V1: 1e-12, the model being covariant (n*, gamma, F/F_0, omega/I_p and
    # the argument of S unchanged), with only rounding left.
    ion = _scaled_ion(wavelength)
    hydrogen = _hydrogen(4 * wavelength)
    # From a hundredth of the barrier-suppression field (0.5 au for the ion) to the
    # end of Tong and Lin's range, 2 F_b.
    fields = np.geomspace(0.03, 1.0, 13) * AU_FIELD
    for method in ("cycle_averaged_rate", "instantaneous_rate", "circular_rate"):
        np.testing.assert_allclose(
            getattr(ion, method)(fields),
            4 * getattr(hydrogen, method)(fields / 8),
            rtol=1e-12,
            atol=0,
            err_msg=method,
        )
    np.testing.assert_allclose(
        ion.channel_rates(fields), 4 * hydrogen.channel_rates(fields / 8), rtol=1e-12
    )
    np.testing.assert_allclose(
        ion.energy_per_event(fields),
        4 * hydrogen.energy_per_event(fields / 8),
        rtol=1e-12,
    )
    assert ion.keldysh(8e10) == pytest.approx(
        hydrogen.keldysh(1e10), rel=1e-12, abs=0.0
    )
    assert ion.maximum_field == pytest.approx(
        8 * hydrogen.maximum_field, rel=1e-12, abs=0.0
    )


def test_the_curated_ion_is_the_scaled_model_with_the_tabulated_energy():
    # The curated He+ takes hydrogen's alpha, C_l = 2 Z^(3/2), one electron and the
    # default's form: with its energy set to exactly four of hydrogen's, it is the
    # scaled model to rounding (V1); with NIST's it is a different model.
    curated = ionisation_rate_model("He+", 800e-9)
    exact = curated.with_parameters(ionization_energy=2.0 * AU_ENERGY)
    fields = np.geomspace(0.03, 1.0, 7) * AU_FIELD
    np.testing.assert_allclose(
        exact.cycle_averaged_rate(fields),
        4 * _hydrogen(3.2e-6).cycle_averaged_rate(fields / 8),
        rtol=1e-12,
    )
    assert curated.channels[0].ionization_energy / E_CHARGE == pytest.approx(
        54.4177655282, rel=1e-12, abs=0.0
    )
    assert curated.structure_coefficient == pytest.approx(
        4 * math.sqrt(2), rel=1e-15, abs=0.0
    )
    assert curated.static_constants == (6.0,)
    assert (curated.orbital_l, curated.electrons, curated.coulomb) == (
        0,
        1.0,
        "frequency",
    )


# ------------------------------------------------------------------------------------
# V2: against the one-electron calculations of hydrogen, scaled
# ------------------------------------------------------------------------------------

# TC-833's ranges of the geometric means, by Keldysh parameter at the peak: below 1,
# 1 to 2 (with 1.4 at hydrogen's 400 nm), above 2. The geometric means are printed to
# two figures, so each bound is widened by its last digit's half.
RANGES = {(0, 1): (0.915, 1.035), (1, 2): (0.755, 1.445), (2, 99): (0.365, 0.835)}


@pytest.fixture(scope="module")
def hydrogen_comparisons():
    return ionisation_validation.hydrogen_yields("frequency")


def _ion_yields(comparison, rate):
    """He+'s yields in each calculation's pulse scaled: a quarter of the wavelength,
    64 times the intensity, the same number of cycles (a quarter of the duration)."""
    dataset = ionisation_validation._by_key()[comparison.reference]
    cycles = ionisation_validation.HYDROGEN_YIELDS[comparison.reference]
    fwhm = ionisation_validation._parameter(dataset, "pulse_fs") * 1e-15 / 4
    # Hydrogen's 400 nm is He+ at 100 nm, omega/I_p = 0.228, just beyond the range
    # (OEP 11, 4.3): the comparison is made there on purpose, without the warning.
    return np.array(
        [
            ionisation_validation.pulse_yield(rate, 64 * peak, fwhm, cycles=cycles)
            for peak in comparison.x
        ]
    )


def test_the_scaled_ion_reproduces_hydrogen_in_every_scaled_pulse(hydrogen_comparisons):
    # The yield of a pulse is hydrogen's in the scaled pulse (OEP 11, 4.2): with the
    # energy in the exact ratio the scaling adds nothing. 1e-10: the trapezoid sums
    # over the same samples in scaled time, so only rounding differs.
    for comparison in hydrogen_comparisons:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ModelRangeWarning)
            ion = _scaled_ion(comparison.wavelength / 4)
        np.testing.assert_allclose(
            _ion_yields(comparison, ion), comparison.predicted, rtol=1e-10, atol=0
        )


def test_he_plus_against_hydrogen_scaled_keeps_tc_833s_ratios(hydrogen_comparisons):
    # V2: the curated He+ (NIST's energy) against the calculations of hydrogen read
    # as He+'s; the ratios are TC-833's, and the tabulated energy moves them by less
    # than 1 % (its effect on the rate is 0.25 % at 0.3 au, less in the yield).
    seen = {key: [] for key in RANGES}
    for comparison in hydrogen_comparisons:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ModelRangeWarning)
            ion = ionisation_rate_model("He+", comparison.wavelength / 4)
        predicted = _ion_yields(comparison, ion)
        keep = comparison.expected < 0.75
        np.testing.assert_allclose(
            predicted[keep], comparison.predicted[keep], rtol=1e-2
        )
        gamma = _hydrogen(comparison.wavelength).keldysh(
            ionisation_validation.amplitude(comparison.x)
        )
        ratio = predicted / comparison.expected
        for low, high in RANGES:
            chosen = keep & (gamma >= low) & (gamma < high)
            if np.any(chosen):
                seen[low, high].append(float(np.exp(np.mean(np.log(ratio[chosen])))))
    for key, (lowest, highest) in RANGES.items():
        assert lowest <= min(seen[key]) and max(seen[key]) <= highest, (key, seen[key])
    # The factor 1.4 for gamma <= 2 and 2.7 above (OEP 11, Q5) cover them.
    up_to_two = seen[0, 1] + seen[1, 2]
    assert max(*up_to_two, 1 / min(up_to_two)) <= 1.4 * 1.035
    assert 1 / min(seen[2, 99]) <= 2.7 * 1.01


def test_he_plus_states_its_uncertainty_and_its_reasons():
    ion = ionisation_rate_model("He+", 800e-9)
    assert ion.status == "validated"
    assert ion.uncertainty_factor == 1.4
    assert "2.7" in ion.reasons["uncertainty_factor"]
    assert "TC-833" in ion.status_reason
    assert ion.energy_kind == "adiabatic"
    assert "2 Z^(3/2)" in ion.citation


# ------------------------------------------------------------------------------------
# Q13 and the refusals
# ------------------------------------------------------------------------------------


def test_an_ion_without_a_rate_is_refused_with_the_reason():
    # Ar+6 (3s2) has no rate; Ar+3 has an untested one but no default (phase 4).
    with pytest.raises(UnavailableModelError, match="no ionisation rate of Ar\\+6"):
        ionisation_rate_model("Ar+6", 800e-9)
    with pytest.raises(UnavailableModelError, match="Ar\\+3 has no default"):
        ionisation_rate_model("Ar+3", 800e-9)
    with pytest.raises(
        DataError, match="no ionisation-rate model 'ppt_ilkov' of He\\+"
    ):
        ionisation_rate_model("He+", 800e-9, "ppt_ilkov")


def _entry(**changes):
    entry = dict(ionisation_rates._ions_table()["He+"]["default"])
    return entry | changes


def test_an_untested_default_of_an_ion_is_refused():
    # OEP 11, Q13: an untested model is never a default.
    by_key = ionisation_rates._catalogue.by_key()
    bad = _entry(status="untested", status_reason="no reference")
    with pytest.raises(DataError, match="validated or provisional"):
        ionisation_rates._build_ion("He+", "default", bad, by_key)
    named = ionisation_rates._build_ion("He+", "scaled", bad, by_key)
    assert named.status == "untested"


@pytest.mark.parametrize(
    ("changes", "match"),
    [
        ({"form": "closed-shell"}, "form"),
        ({"ionization_energy": "nist_asd_2026/ie_He_I"}, "not an ionisation energy"),
        ({"ionization_energy": "tong_2005/alpha_H"}, "not an ionisation energy"),
    ],
)
def test_an_ion_entry_is_checked(changes, match):
    by_key = ionisation_rates._catalogue.by_key()
    with pytest.raises(DataError, match=match):
        ionisation_rates._build_ion("He+", "default", _entry(**changes), by_key)


def test_an_ion_energy_in_hartree_is_read():
    by_key = ionisation_rates._catalogue.by_key()
    energy = ionisation_rates._ion_energy(by_key, "H", "tong_2005/ip_H")
    assert energy == pytest.approx(0.5 * AU_ENERGY, rel=1e-12, abs=0.0)


def test_the_kind_of_an_energy():
    ion = ionisation_rate_model("He+", 800e-9)
    assert ion.with_parameters(ionization_energy=2 * AU_ENERGY).energy_kind == (
        "not stated"
    )
    assert _scaled_ion(800e-9).energy_kind == "not stated"
    assert dataclasses.replace(ion, sources={}).energy_kind == "not stated"


def test_a_channel_of_the_ion_names_its_energy():
    (channel,) = ionisation_rate_model("He+", 800e-9).channels
    assert channel == Channel(
        "the bare nucleus", channel.ionization_energy, 1.0, "nist_asd_2026/ie_He_II"
    )


# ------------------------------------------------------------------------------------
# V17: the energy with the reduced mass
# ------------------------------------------------------------------------------------


def test_the_reduced_mass_energy_of_he_plus_against_nist():
    # V17: 3e-4 relative, the relativistic term (Z alpha)^2 = 2.1e-4 with a margin;
    # the difference is 4.5e-5.
    nist = float(_dataset("nist_asd_2026/ie_He_II").scaled_values()[0]) * E_CHARGE
    energy = hydrogen_like_ionization_energy(2, HELIUM_NUCLEUS_MASS_RATIO)
    assert energy == pytest.approx(nist, rel=3e-4, abs=0.0)
    assert abs(energy / nist - 1) == pytest.approx(4.5e-5, abs=0.05e-5)
    assert hydrogen_like_ionization_energy(1) == pytest.approx(0.5 * AU_ENERGY)


@pytest.mark.parametrize(
    ("charge", "ratio"), [(0, math.inf), (True, math.inf), (2, 0.0)]
)
def test_the_scaling_refuses_a_bad_charge_or_mass(charge, ratio):
    with pytest.raises(ValueError, match=r"must be (a )?positive"):
        hydrogen_like_ionization_energy(charge, ratio)


# ------------------------------------------------------------------------------------
# V4: hydrogen's oscillator distribution
# ------------------------------------------------------------------------------------


def test_the_sums_of_hydrogen():
    # V4: 1, 9/2 and 319/12 to 1e-8, the accuracy asked of the quadrature (the
    # distribution gives 1e-12).
    assert hydrogen_like_dipole_sum(0) == pytest.approx(1.0, abs=1e-8)
    assert hydrogen_like_dipole_sum(-2) == pytest.approx(9 / 2, abs=1e-8)
    assert hydrogen_like_dipole_sum(-4) == pytest.approx(319 / 12, abs=1e-8)


def test_the_sums_of_he_plus_scale():
    # S(0) is the one electron at any charge and mass; S(-2) is 9/(2 Z^4) with an
    # infinite mass and (1 + m_e/M)^2 larger in energy^-2 with the reduced mass.
    assert hydrogen_like_dipole_sum(0, 2, HELIUM_NUCLEUS_MASS_RATIO) == pytest.approx(
        1.0, abs=1e-8
    )
    assert hydrogen_like_dipole_sum(-2, 2) == pytest.approx(9 / 32, abs=1e-9)
    with pytest.raises(ValueError, match="k <= 0"):
        hydrogen_like_dipole_sum(1)


def test_the_lines_hold_0_565_and_the_continuum_0_435():
    # OEP 11, 4.2: 0.5650 and 0.4350, to the four figures printed.
    lines = float(np.sum(hydrogen_line_strengths(np.arange(2, 200001))))
    continuum, _ = integrate.quad(
        lambda energy: float(hydrogen_continuum_density_au(energy)),
        0.5,
        np.inf,
        epsabs=1e-13,
        epsrel=1e-12,
    )
    assert lines == pytest.approx(0.5650, abs=5e-5)
    assert continuum == pytest.approx(0.4350, abs=5e-5)
    assert lines + continuum == pytest.approx(1.0, abs=1e-5)  # the lines above 2e5


def _radial(n, l, r):  # noqa: E741 - l is the orbital's symbol
    """A bound radial function of hydrogen, normalised by quadrature here."""
    rho = 2 * r / n
    shape = (
        rho**l * np.exp(-rho / 2) * special.eval_genlaguerre(n - l - 1, 2 * l + 1, rho)
    )
    norm, _ = integrate.quad(
        lambda x: (
            (
                (2 * x / n) ** l
                * np.exp(-x / n)
                * special.eval_genlaguerre(n - l - 1, 2 * l + 1, 2 * x / n)
            )
            ** 2
            * x**2
        ),
        0,
        np.inf,
        epsabs=0,
        epsrel=1e-13,
        limit=200,
    )
    return shape / math.sqrt(norm)


@pytest.mark.parametrize("n", [2, 3, 4, 6])
def test_the_line_strengths_from_the_radial_integrals(n):
    # The strengths from first principles: the radial functions are checked to solve
    # the radial equation (by finite differences, 1e-6 at a step of 1e-4), and
    # f_n = (2/3)(E_n - E_1) |<R_10|r|R_n1>|^2 by quadrature, to 1e-10.
    r = np.linspace(0.5, 20.0, 9)
    h = 1e-4
    psi = _radial(n, 1, r)
    second = (_radial(n, 1, r + h) - 2 * psi + _radial(n, 1, r - h)) / h**2
    first = (_radial(n, 1, r + h) - _radial(n, 1, r - h)) / (2 * h)
    # -(1/2)(R'' + 2R'/r) + [l(l+1)/2r^2 - 1/r] R = -R/(2n^2), l = 1.
    residual = (
        -0.5 * (second + 2 * first / r) + (1 / r**2 - 1 / r) * psi + psi / (2 * n**2)
    )
    assert np.max(np.abs(residual)) < 1e-6 * np.max(np.abs(psi))
    dipole, _ = integrate.quad(
        lambda x: _radial(1, 0, x) * x * _radial(n, 1, x) * x**2,
        0,
        np.inf,
        epsabs=0,
        epsrel=1e-13,
        limit=200,
    )
    strength = 2 / 3 * 0.5 * (1 - 1 / n**2) * dipole**2
    assert float(hydrogen_line_strengths(n)) == pytest.approx(
        strength, rel=1e-10, abs=0.0
    )


def test_the_lines_meet_the_continuum_at_threshold():
    # n^3 f_n -> g(1/2) = (2^8/3) e^-4: 1/n relative at n = 1e5.
    n = 1e5
    assert n**3 * float(hydrogen_line_strengths(n)) == pytest.approx(
        float(hydrogen_continuum_density_au(0.5)), rel=1e-4, abs=0.0
    )
    assert float(hydrogen_continuum_density_au(0.5)) == pytest.approx(
        2**8 / 3 * math.exp(-4), rel=1e-15, abs=0.0
    )
    np.testing.assert_array_equal(hydrogen_continuum_density_au([0.0, 0.49]), [0, 0])
    with pytest.raises(ValueError, match="n >= 2"):
        hydrogen_line_strengths(1)


def test_the_cross_sections_at_threshold():
    # OEP 11, 4.2: 6.304 Mb for hydrogen with the manual's conversion, 109.76 Mb eV
    # per unit of g, and 1.576 Mb for He+ at 54.4 eV (sigma_Z = sigma_H / Z^2).
    hydrogen = float(hydrogen_like_cross_section(0.5 * AU_ENERGY, 1)) / 1e-22
    assert hydrogen == pytest.approx(6.304, abs=5e-4)
    per_ev = float(hydrogen_continuum_density_au(0.5)) * E_CHARGE / AU_ENERGY
    # The two conversions agree to the five figures euv.py prints.
    assert hydrogen == pytest.approx(MB_PER_INVERSE_EV * per_ev, rel=1e-4, abs=0.0)
    helium = float(hydrogen_like_cross_section(2.0 * AU_ENERGY, 2)) / 1e-22
    assert helium == pytest.approx(hydrogen / 4, rel=1e-14, abs=0.0)
    assert helium == pytest.approx(1.576, abs=5e-4)
    assert float(hydrogen_like_cross_section(1.9 * AU_ENERGY, 2)) == 0.0


def test_the_lines_of_he_plus():
    energies, strengths = hydrogen_like_lines(2, 3)
    np.testing.assert_allclose(
        energies / AU_ENERGY, 4 * 0.5 * (1 - 1 / np.arange(2, 5) ** 2), rtol=1e-15
    )
    np.testing.assert_array_equal(strengths, hydrogen_line_strengths(np.arange(2, 5)))
    # 40.8 eV, the first line (OEP 11, 4.2).
    assert energies[0] / E_CHARGE == pytest.approx(40.8, abs=0.05)
    with pytest.raises(ValueError, match="at least 1"):
        hydrogen_like_lines(2, 0)


# ------------------------------------------------------------------------------------
# The exact polarizability of He+
# ------------------------------------------------------------------------------------


def test_he_plus_statically_and_at_270_nm():
    # 9/32 exactly (Boyle et al.'s 9/2 over Z^4), and 0.28424 au at 270 nm
    # (OEP 11, 4.2); 1e-12, the distribution's accuracy.
    static, uv = hydrogen_like_polarizability([math.inf, 270e-9], 2) / AU_POLARIZABILITY
    assert static == pytest.approx(9 / 32, rel=1e-12, abs=0.0)
    assert uv == pytest.approx(0.28424, abs=5e-6)
    # The scaling against hydrogen: alpha_Z(omega) = alpha_H(omega / Z^2) / Z^4.
    np.testing.assert_allclose(
        hydrogen_like_polarizability([270e-9, 800e-9], 2),
        hydrogen_like_polarizability([1080e-9, 3200e-9], 1) / 16,
        rtol=1e-12,
    )
    with pytest.raises(ValueError, match="below the first line"):
        hydrogen_like_polarizability(30e-9, 2)


def test_the_registry_model_of_he_plus():
    helium = model("exact/He+")
    # The harmonic band's entry is the other (OEP 11, phase 7); the default stays.
    assert models("He+") == {"exact/He+": helium, "euv/He+": model("euv/He+")}
    assert default_model("He+") is helium
    assert ion_default("He+") == "exact/He+"
    assert ion_models()["exact/He+"] is helium
    assert isinstance(helium, HydrogenLikeModel)
    assert (helium.status, helium.kind, helium.electrons) == ("validated", "theory", 1)
    # The reduced mass: 4.1e-4 above 9/32 (OEP 11, 4.2), the first line at 40.81 eV.
    assert helium.static / AU_POLARIZABILITY / (9 / 32) - 1 == pytest.approx(
        4.11e-4, abs=0.01e-4
    )
    assert helium.first_line / E_CHARGE == pytest.approx(40.811, abs=5e-4)
    assert helium.wavelength_range[0] == pytest.approx(
        2 * math.pi * HBAR * C / helium.first_line, rel=1e-9, abs=0.0
    )
    np.testing.assert_allclose(
        helium.polarizability([800e-9, math.inf]),
        hydrogen_like_polarizability([800e-9, math.inf], 2, HELIUM_NUCLEUS_MASS_RATIO),
        rtol=1e-15,
    )
    with pytest.warns(ModelRangeWarning, match="exact/He\\+"):
        helium.polarizability(29e-9)


def test_an_ion_has_no_density_and_no_index():
    helium = model("exact/He+")
    for call in (helium.refractivity, helium.refractive_index):
        with pytest.raises(UnavailableModelError, match="no equation of state"):
            call(800e-9)
    with pytest.raises(UnavailableModelError, match="no equation of state"):
        refractivity("He+", 800e-9)


def test_the_ions_without_a_model():
    # Ne+ and Ar+ to Ar+3 have band models since OEP 11, phase 5, and Ar+4 to Ar+6
    # untested models since phase 6; Ne+4 has no value in hand.
    assert models("Ne+4") == {}
    with pytest.raises(UnavailableModelError, match="Ne\\+4"):
        default_model("Ne+4")


def test_the_uncertainty_of_he_plus():
    # Relativity, (Z alpha_fs)^2 = 2.1e-4, and the charged pair's dipole, 2.7e-4:
    # 4.9e-4 at zero frequency, widened by E_1^2 / (E_1^2 - omega^2) towards the line.
    helium = ion_models()["exact/He+"]
    assert isinstance(helium, HydrogenLikeModel)  # the registry's type is Model
    assert helium.relative_uncertainty == pytest.approx(4.87e-4, abs=0.01e-4)
    wavelength = np.array([math.inf, 800e-9, 40e-9])
    u = helium.polarizability_uncertainty(wavelength)
    np.testing.assert_array_equal(np.imag(u), 0.0)
    line = helium.first_line / AU_ENERGY
    widening = line**2 / (line**2 - _omega_au(wavelength) ** 2)
    np.testing.assert_allclose(
        np.real(u),
        helium.relative_uncertainty * helium.polarizability(wavelength) * widening,
        rtol=1e-15,
    )


# ------------------------------------------------------------------------------------
# V5 for He+: the exact curve inside the band of two sum rules
# ------------------------------------------------------------------------------------


def test_the_exact_he_plus_lies_inside_the_band():
    # V5: an inequality, from 2000 to 140 nm and on to the end of the rate's range;
    # rounding only (1e-12 of the value). 0.54 of the way up (OEP 11, 4.7).
    wavelength = np.geomspace(2000e-9, 101e-9, 40)
    for mass_ratio in (math.inf, HELIUM_NUCLEUS_MASS_RATIO):
        exact = hydrogen_like_polarizability(wavelength, 2, mass_ratio)
        static = float(hydrogen_like_polarizability(math.inf, 2, mass_ratio))
        line = float(hydrogen_like_lines(2, 1, mass_ratio)[0][0])
        low, high = polarizability_band(wavelength, static, line, 1.0)
        assert np.all(low <= exact * (1 + 1e-12))
        assert np.all(exact <= high * (1 + 1e-12))
        where = (exact - low) / (high - low)
        assert np.all((where > 0.53) & (where < 0.55))


def test_the_band_refuses_what_it_cannot_bound():
    with pytest.raises(ValueError, match="positive"):
        polarizability_band(800e-9, 0.0, 1.0, 1.0)
    with pytest.raises(ValueError, match="below the first line"):
        polarizability_band(25e-9, 9 / 32 * AU_POLARIZABILITY, 1.5 * AU_ENERGY, 1.0)


# ------------------------------------------------------------------------------------
# V12: the cubic response of He+
# ------------------------------------------------------------------------------------


def test_the_static_cubic_response_of_he_plus():
    # V12: exactly 10665/8192, Boyle et al.'s 10665/8 for hydrogen over Z^10.
    response = ion_hyperpolarizability("He+")
    assert response.gamma3 == 10665 / 8192
    assert response.band == (response.gamma3, response.gamma3)
    assert response.support == (math.inf, math.inf)
    assert response.status == "validated"
    # The reduced mass and the charged pair's dipole (1.5e-3) with relativity
    # (2.1e-4), absolute.
    assert response.uncertainty == pytest.approx(2.24e-3, abs=0.01e-3)
    assert "0.74 %" in response.reasons["comparison"]
    # The ions of neon and argon have Tarazkar et al.'s values since OEP 11, phase 5;
    # krypton's ions are not covered.
    with pytest.raises(UnavailableModelError, match="Kr\\+"):
        ion_hyperpolarizability("Kr+")


def test_the_derivative_of_he_plus():
    # Against a central difference at 1e-6 relative in frequency: truncation
    # (1e-12 of the curvature) and rounding (1e-10 of the value over 1e-6) under 1e-7.
    helium = ion_models()["exact/He+"]
    assert isinstance(helium, HydrogenLikeModel)  # the registry's type is Model
    wavelength = np.array([800e-9, 200e-9, 40e-9])
    omega = 2 * math.pi * C / wavelength
    step = 1e-6 * omega
    difference = (
        helium.polarizability(2 * math.pi * C / (omega + step))
        - helium.polarizability(2 * math.pi * C / (omega - step))
    ) / (2 * step)
    derivative = helium.dpolarizability_domega(wavelength)
    np.testing.assert_array_equal(np.imag(derivative), 0.0)
    np.testing.assert_allclose(np.real(derivative), difference, rtol=1e-7)
