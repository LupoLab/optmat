# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Measured ionisation and carrier dynamics of silica and sapphire (TC-1211 to TC-1217).

Each check compares curated values with another number the same paper prints, or pins a
comparison the register states. The extraction is reproduced in the library lane
(``tests/test_extraction.py``).
"""

import math
from collections.abc import Mapping

import pytest

from optmat._catalogue import dataset, source
from optmat.constants import C

ELEMENTARY_CHARGE = 1.602176634e-19  # C (exact, SI)
ELECTRON_MASS = 9.1093837e-31  # kg (CODATA 2022, to the digits needed here)


def _value(key: str) -> float:
    """Return the one value of a dataset, in its unit."""
    (value,) = dataset(key).scaled_values()
    return float(value)


def _coefficients(source_id: str) -> dict[str, float]:
    """Return the coefficients of a record's one formula."""
    (formula,) = source(source_id).formulas
    coefficients = formula["coefficients"]
    assert isinstance(coefficients, Mapping)
    return {str(name): float(value) for name, value in coefficients.items()}


def _omega(wavelength_m: float) -> float:
    return 2 * math.pi * C / wavelength_m


def test_temnovs_coefficient_is_a_rate_per_volume_and_gives_the_printed_density():
    # sigma_6 I^6 integrated over a Gaussian pulse (50 fs taken as the FWHM), whose
    # sixth power has the integral FWHM sqrt(pi / (24 ln 2)), against the density over
    # effective mass the text prints at 12 TW/cm^2, 1.4e19 cm^-3 (p. 3).
    found = dataset("temnov_2006/sigma6_lin_Al2O3")
    assert found.unit == "s-1 cm9/W6"
    pulse_fs = found.parameters["pulse_fs"]
    assert isinstance(pulse_fs, int)
    duration = pulse_fs * 1e-15
    effective = duration * math.sqrt(math.pi / (24 * math.log(2)))
    density = _value("temnov_2006/sigma6_lin_Al2O3") * 12e12**6 * effective
    assert density == pytest.approx(
        1.30e19, abs=0.005e19
    )  # the register's three digits
    # The stated uncertainty of sigma_6 is half a decade.
    assert abs(math.log10(density / 1.4e19)) < 0.5


@pytest.mark.parametrize("material", ["Al2O3", "SiO2"])
def test_temnovs_printed_ratios_are_those_of_the_table(material):
    circular = _value(f"temnov_2006/sigma6_circ_{material}")
    linear = _value(f"temnov_2006/sigma6_lin_{material}")
    ratio = _value(f"temnov_2006/polarization_ratio_{material}")
    # Half a unit of the ratio's last printed digit.
    assert circular / linear == pytest.approx(ratio, abs=0.005)


@pytest.mark.parametrize("material", ["Al2O3", "SiO2"])
def test_temnovs_thresholds_scale_as_the_sixth_root_of_the_coefficient(material):
    # p. 4: I_lin / I_circ at threshold is about (sigma_circ / sigma_lin)^(1/6).
    linear = dataset(f"temnov_2006/threshold_lin_{material}")
    circular = dataset(f"temnov_2006/threshold_circ_{material}")
    measured = linear.scaled_values()[0] / circular.scaled_values()[0]
    spread = measured * math.hypot(
        linear.standard_uncertainty()[0] / linear.scaled_values()[0],
        circular.standard_uncertainty()[0] / circular.scaled_values()[0],
    )
    expected = _value(f"temnov_2006/polarization_ratio_{material}") ** (1 / 6)
    assert abs(measured - expected) < spread


def test_suns_mean_is_that_of_the_four_printed_values():
    values = dataset("sun_2005/collision_times").scaled_values()
    assert len(values) == 4
    # The mean, 1.725 fs, is printed to 0.1 fs.
    assert values.mean() == pytest.approx(
        _value("sun_2005/collision_time_mean"), abs=0.05
    )


def test_suns_equation_gives_the_printed_value_and_a_second_root():
    coefficients = _coefficients("sun_2005")
    absorbance = -math.log(coefficients["transmittance"])
    shift = coefficients["D"]
    index = 1.453  # fused silica at 800 nm; the paper prints no n0
    half = 2 * math.pi * index * shift / absorbance  # (1 + x^2)/x = 2 half
    omega = _omega(800e-9)
    roots = [(half + sign * math.sqrt(half**2 - 1)) / omega * 1e15 for sign in (1, -1)]
    printed = dataset("sun_2005/collision_times").scaled_values()[0]
    assert roots[0] == pytest.approx(printed, abs=0.05)  # printed to 0.1 fs
    assert roots[1] == pytest.approx(0.13, abs=0.005)  # TC-1212's two digits
    # The Drude relation of temnov_2006 (p. 3), with collisions in phase and
    # absorption alike: tau = 2 dPhi / (omega ln(I0/I)), dPhi = 2 pi D.
    drude = 4 * math.pi * shift / (omega * absorbance) * 1e15
    assert drude == pytest.approx(1.05, abs=0.005)  # TC-1212's three digits


def test_the_quoted_copy_of_suns_value_agrees_with_the_original():
    copy = dataset("jing_2012/tau_c_sun")
    assert copy.reproduced_from == ("sun_2005",)
    assert copy.values == dataset("sun_2005/collision_time_mean").values


def test_shans_times_and_mass_give_the_printed_mobilities():
    mass = _value("shan_2003/polaron_mass") * ELECTRON_MASS
    room = ELEMENTARY_CHARGE * _value("shan_2003/scattering_time_room") * 1e-15 / mass
    cold = ELEMENTARY_CHARGE * _value("shan_2003/scattering_time_40K") * 1e-12 / mass
    # p. 4: about 600 and as high as 30 000 cm^2/(V s), one significant digit each.
    assert room * 1e4 == pytest.approx(600, abs=50)
    assert cold * 1e4 == pytest.approx(30_000, abs=5_000)


def test_the_cooled_electrons_of_sapphire_are_not_the_plasmas():
    # TC-1214: 95 fs in equilibrium with the lattice, 1.2 fs after an intense pulse.
    cooled = _value("shan_2003/scattering_time_room")
    hot = _value("temnov_2006/collision_time_Al2O3")
    assert cooled / hot == pytest.approx(80, abs=1)
    assert "carriers" in dataset("shan_2003/scattering_time_room").parameters


def test_silicas_six_photon_coefficients_differ_as_the_register_says():
    # TC-1217, per unit volume in s^-1 cm^9/W^6. Lenzner prints cm^-3 ps^-1
    # (cm^2/TW)^6: 1e12 per second, 1e-72 per W^6. Mero prints cm^9 fs^5/J^6, and
    # s^5/J^6 is s^-1/W^6: 1e-75.
    temnov = _value("temnov_2006/sigma6_lin_SiO2")
    lenzner = _value("lenzner_1998/sigma6_SiO2") * 1e12 * 1e-72
    mero = _value("mero_2005/beta_m_SiO2") * 1e-75
    keldysh = _value("jing_2012/sigma6_keldysh_limit")
    # The tolerances are the rounding of the register's numbers.
    assert temnov / lenzner == pytest.approx(1.25e5, abs=0.005e5)
    assert temnov / mero == pytest.approx(760, abs=5)
    assert temnov / keldysh == pytest.approx(3.4, abs=0.05)


def test_the_quoted_copies_of_li_et_al_disagree_as_the_register_says():
    # TC-1217: per atom in couairon_2005, per volume in jing_2012; 2.1e22 cm^-3.
    per_volume = _value("couairon_2005/sigma6_li") * 2.1e22
    assert per_volume / _value("jing_2012/sigma6_li") == pytest.approx(
        1e7, rel=0.1, abs=0.0
    )


def test_quartz_and_fused_silica_are_kept_apart():
    assert dataset("mouskeftaras_2012/self_trapping_time").material == "SiO2_quartz"
    assert dataset("temnov_2006/carrier_lifetime_SiO2").material == "SiO2"


def test_queres_record_holds_a_model_and_no_dataset():
    record = source("quere_2001")
    assert record.datasets == ()
    (formula,) = record.formulas
    assert formula["material"] == "MgO"
    # TC-1216: the model's collision rate, 0.77 fs^-1, is a time of 1.30 fs.
    rate = _coefficients("quere_2001")["omega_c"]
    assert 1 / rate == pytest.approx(1.30, abs=0.005)
