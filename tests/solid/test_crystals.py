# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The crystals' recommended models.

TC-545, TC-546, TC-1095, TC-1212, TC-1234, TC-1241 and TC-1242.
"""

import csv
import dataclasses
import json
from collections.abc import Mapping
from pathlib import Path

import numpy as np
import pytest

from optmat._catalogue import source
from optmat.conditions import vacuum_wavelength_from_standard_air
from optmat.datasets import data_file, datasets
from optmat.exceptions import ModelRangeWarning, OptmatError
from optmat.solid.birefringence import birefringence
from optmat.solid.models.formulas import FormulaModel
from optmat.solid.models.registry import default_model, default_reason, model
from optmat.solid.pair_fitting import absolute

SNAPSHOT = Path(__file__).parents[1] / "data" / "solprop_solids.json"

# Each formula against its own paper's table, relative to the paper's medium (the model
# with its reference gas removed). Five-decimal tables are reproduced to half a unit of
# the fifth decimal (5.1e-6 with the formula's own rounding); the rows listed are the
# papers' own unexplained departures, recorded in the register (TC-546).
_TABLES = [
    ("daimon_2002/sellmeier_20C", "daimon_2002/n_20C", 2e-6, ()),
    ("daimon_2002/sellmeier_25C", "daimon_2002/n_25C", 2e-6, ()),
    ("malitson_1963/sellmeier", "malitson_1963/computed_24C", 5.1e-6, (253.7, 365.0)),
    ("dodge_1984/sellmeier_o", "dodge_1984/n_o_19C", 5.1e-6, ()),
    ("dodge_1984/sellmeier_e", "dodge_1984/n_e_19C", 5.1e-6, ()),
    # 0.334148 um sits on a rounding edge (5.4e-6); 0.486133 um is printed 1.4e-5 high.
    ("malitson_1964/sellmeier", "malitson_1964/computed_25C", 5.5e-6, (486.1,)),
    (
        "malitson_1962/sellmeier_o",
        "malitson_1962/computed_o_24C",
        5.1e-6,
        (3243.9, 3266.8, 3302.6, 3330.3, 3422.0, 3507.0),
    ),
    # With the first pole at 0.0500 um, not the printed 0.500 (TC-1236).
    (
        "ramachandran_1947/sellmeier_o",
        "ramachandran_1947/computed_o",
        1e-5,
        (1848.7, 2141.9),
    ),
    (
        "ramachandran_1947/sellmeier_e",
        "ramachandran_1947/computed_e",
        1.4e-5,
        (656.3,),
    ),
]


def _dataset(key):
    return next(d for d in datasets() if d.key == key)


@pytest.mark.parametrize(("formula", "table", "tolerance", "outliers"), _TABLES)
def test_each_formula_reproduces_its_paper(formula, table, tolerance, outliers):
    chosen = model(formula)
    assert isinstance(chosen, FormulaModel)
    relative = dataclasses.replace(chosen, air=None)
    data = _dataset(table)
    wavelength = data.vacuum_wavelength()
    residual = np.real(relative.refractive_index(wavelength, warn=False))
    residual = residual - data.scaled_values()
    # The outliers are named by their printed (air) wavelength, within 0.5 nm.
    printed = data.abscissa_values()
    printed_nm = printed * (1e3 if data.abscissa_unit == "um" else 1.0)
    skip = np.zeros(wavelength.shape, dtype=bool)
    for nm in outliers:
        skip |= np.abs(printed_nm - nm) < 0.5
    assert skip.sum() == len(outliers)
    assert np.max(np.abs(residual[~skip])) < tolerance


def test_the_recommendations_are_absolute():
    # Each recommended formula carries its reference gas, which raises n by the gas's
    # refractivity times n: 3.7-6.5e-4 across the crystals' ranges (TC-546).
    for material, axis in [("CaF2", None), ("MgF2", "o"), ("BaF2", None)]:
        chosen = default_model(material, axis)
        assert isinstance(chosen, FormulaModel)
        assert chosen.air is not None
    calcium = default_model("CaF2")
    assert isinstance(calcium, FormulaModel)
    assert calcium.reference_gas == "nitrogen"
    assert "Daimon" in default_reason("CaF2")


def test_an_anisotropic_crystal_needs_its_axis():
    with pytest.raises(OptmatError, match="give the axis"):
        default_model("MgF2")
    assert default_model("MgF2", "e").axis == "e"
    # Sapphire has both rays since TC-651.
    assert default_model("sapphire", "e").axis == "e"


def test_solprop_uses_the_coefficients_as_absolute_indices():
    # solprop's CaF2, MgF2 and BaF2 are these papers' coefficients evaluated as
    # absolute indices at vacuum wavelengths; optmat's recommended models are higher by
    # the reference gas's refractivity times n (3.7-6.5e-4; TC-545, TC-546).
    # Sapphire is a different formula (Dodge's handbook formula at 20 C), so its
    # difference also holds that of the formulas (TC-546).
    snapshot = json.loads(SNAPSHOT.read_text(encoding="utf-8"))["models"]
    pairs = {
        ("CaF2", "daimon"): (None, 3.8e-4, 6.6e-4),
        ("MgF2", "dodge-o"): ("o", 3.6e-4, 4.6e-4),
        ("BaF2", "malitson"): (None, 3.8e-4, 4.5e-4),
        ("Al2O3", "malitson-o"): ("o", 4.4e-4, 6.5e-4),
    }
    for entry in snapshot:
        key = (entry["material"], entry["source"])
        if key not in pairs:
            continue
        axis, low, high = pairs[key]
        chosen = default_model(entry["material"], axis)
        wavelength = np.asarray(entry["wavelength_m"])
        start, stop = chosen.wavelength_range
        inside = (wavelength >= start) & (wavelength <= stop)
        ours = np.real(chosen.refractive_index(wavelength[inside]))
        difference = ours - np.asarray(entry["n"])[inside]
        assert low < difference.min() and difference.max() < high, key


def _bbo_index(axis, wavelength):
    return float(np.real(default_model("BBO", axis).refractive_index(wavelength)))


def test_bbo_reproduces_the_type_one_shg_angle_of_800_nm():
    # Consistent with the paper's nominal 29.2 degree type I cut for 800 nm SHG
    # (p. 1413), within the 0.2 degrees its angles are stated to hold over 0.8-1.74 um
    # (p. 1416); and pinned at 29.226 degrees (29.211 under the absolute reading) as
    # a regression (TC-1095).
    n_fundamental = _bbo_index("o", 800e-9)
    n_o, n_e = _bbo_index("o", 400e-9), _bbo_index("e", 400e-9)
    sin2 = (n_fundamental**-2 - n_o**-2) / (n_e**-2 - n_o**-2)
    theta = np.degrees(np.arcsin(np.sqrt(sin2)))
    assert theta == pytest.approx(29.2, abs=0.2)
    assert theta == pytest.approx(29.226, abs=0.002)


def test_bbo_loses_its_birefringence_at_4_62_um():
    # n_o = n_e at 4.62 um, as printed (p. 1415): negative uniaxial below it,
    # positive above.
    assert _bbo_index("o", 4.60e-6) > _bbo_index("e", 4.60e-6)
    assert _bbo_index("o", 4.64e-6) < _bbo_index("e", 4.64e-6)


def test_bbo_needs_its_axis():
    with pytest.raises(OptmatError, match="give the axis"):
        default_model("BBO")


def _yag_residual():
    # Zelmon's formula as printed (the reference air removed) minus his Table 1.
    chosen = model("zelmon_1998/sellmeier")
    assert isinstance(chosen, FormulaModel)
    data = _dataset("zelmon_1998/n_21C")
    relative = dataclasses.replace(chosen, air=None)
    index = np.real(relative.refractive_index(data.vacuum_wavelength(), warn=False))
    return data.abscissa_values(), index - data.scaled_values()


def test_yag_formula_follows_its_measured_table():
    # The paper states a difference below 2e-4 at any wavelength (p. 4934); one row,
    # 2.5 um, exceeds it, by less than half a unit of the table's last digit (5e-5).
    # The pinned maximum and rms are TC-1211's, to their printed digits.
    wavelength_um, residual = _yag_residual()
    assert residual.size == 46
    beyond = np.abs(residual) >= 2e-4
    assert wavelength_um[beyond].tolist() == [2.5]
    assert residual[beyond][0] == pytest.approx(-2.19e-4, abs=5e-7)
    assert np.sqrt(np.mean(residual**2)) == pytest.approx(8.6e-5, abs=5e-7)


def test_yag_is_absolute_over_its_measured_range():
    # Relative to room air at the 21 C of the measurements (TC-1211): making it absolute
    # raises n by the air's refractivity (2.67-2.77e-4) times n (1.70-1.86).
    chosen = default_model("YAG")
    assert isinstance(chosen, FormulaModel)
    assert chosen.name == "zelmon_1998/sellmeier"
    assert chosen.reference_gas == "air"
    assert chosen.air is not None
    assert chosen.air.temperature == pytest.approx(294.15)
    measured = _dataset("zelmon_1998/n_21C").vacuum_wavelength()
    # The range is written to six digits, just outside the first and last rows.
    assert chosen.wavelength_range == pytest.approx(
        (measured.min(), measured.max()), rel=3e-6, abs=0
    )
    relative = dataclasses.replace(chosen, air=None)
    raised = np.real(
        chosen.refractive_index(measured, warn=False)
        - relative.refractive_index(measured, warn=False)
    )
    assert raised.min() > 4.5e-4 and raised.max() < 5.2e-4


def test_yag_dispersion_zero_lies_in_the_measurements_gap():
    # The manual states 1.605 um, between the table's points at 1.2 and 2.3 um.
    chosen = default_model("YAG")
    assert chosen.gvd(1.604e-6) > 0 > chosen.gvd(1.606e-6)


def _yvo4_as_printed(axis):
    chosen = default_model("YVO4", axis)
    assert isinstance(chosen, FormulaModel)
    return dataclasses.replace(chosen, air=None)


@pytest.mark.parametrize(
    ("axis", "expected"),
    [("o", (-3.9e-4, -1.0e-4, 0.3e-4, 2.0e-4)), ("e", (-9.3e-4, -0.8e-4, -0.8e-4, 0))],
)
def test_yvo4_against_an_undoped_crystal(axis, expected):
    # Shi et al.'s four laser lines at 20 C minus Zelmon et al.'s formula, as printed:
    # the differences the register and the manual state, to their last digit (TC-1230).
    data = _dataset(f"shi_2001/n_{axis}_20C")
    index = _yvo4_as_printed(axis).refractive_index(data.vacuum_wavelength())
    difference = data.scaled_values() - np.real(index)
    assert difference == pytest.approx(expected, abs=6e-6)


def test_yvo4_birefringence_is_positive_and_agrees_with_the_undoped_crystal():
    wavelength = np.linspace(0.401e-6, 5.0e-6, 200)
    n_o, n_e = (
        np.real(default_model("YVO4", axis).refractive_index(wavelength))
        for axis in ("o", "e")
    )
    assert np.all(n_e > n_o)
    # Shi et al.'s birefringence within the 6e-4 the manual states (TC-1234).
    rays = [_dataset(f"shi_2001/n_{axis}_20C") for axis in ("o", "e")]
    measured = rays[1].scaled_values() - rays[0].scaled_values()
    printed = [
        np.real(_yvo4_as_printed(axis).refractive_index(data.vacuum_wavelength()))
        for axis, data in zip(("o", "e"), rays, strict=True)
    ]
    assert np.max(np.abs(measured - (printed[1] - printed[0]))) < 6e-4


def test_yvo4_group_index_at_1064_nm():
    # Liang et al. 2011 (p. 3742) print the group indices that Zelmon et al.'s formulas
    # give, to 4 decimals: an independent evaluation of the coefficients (TC-1230).
    for axis, printed in (("o", 1.9984), ("e", 2.2221)):
        group = _yvo4_as_printed(axis).group_index(1064e-9)
        assert group == pytest.approx(printed, abs=5e-5)


def test_yvo4_infrared_index():
    # The printed formulas worked out by hand (TC-1230), at 4 and 5 um in air: they pin
    # the infrared term, which the comparisons below 1.6 um do not. Rounded to 1e-5.
    # 5 um is the end of the range, whose rounding (5001.36 nm) it can pass: no warning.
    wavelength = vacuum_wavelength_from_standard_air(np.array([4e-6, 5e-6]))
    for axis, expected in (("o", (1.89546, 1.86126)), ("e", (2.08400, 2.04044))):
        chosen = _yvo4_as_printed(axis)
        index = np.real(chosen.refractive_index(wavelength, warn=False))
        assert index == pytest.approx(expected, abs=6e-6)


def test_yvo4_infrared_birefringence_against_a_channelled_spectrum():
    # Luo et al. 2006, Table 1 (p. 618): fringe orders and wavelengths (um) of a 737 um
    # plate. As printed they contradict the model; 6 orders lower they agree to 1e-3
    # (TC-1235).
    order = np.array([74, 60, 50, 41, 35])
    wavelength = np.array([2.16291, 2.68263, 3.23633, 3.95938, 4.62903])
    n_o, n_e = (
        np.real(default_model("YVO4", axis).refractive_index(wavelength * 1e-6))
        for axis in ("o", "e")
    )
    assert np.all(order * wavelength / 737 - (n_e - n_o) > 0.016)
    assert (order - 6) * wavelength / 737 == pytest.approx(n_e - n_o, abs=1e-3)


def test_yvo4_is_absolute():
    # Relative to room air at 23 C (inferred, TC-1230): making it absolute raises n by
    # the air's refractivity (2.65-2.76e-4) times n (1.86-2.38).
    for axis in ("o", "e"):
        chosen = default_model("YVO4", axis)
        assert isinstance(chosen, FormulaModel)
        assert chosen.reference_gas == "air"
        assert chosen.air is not None
        assert chosen.air.temperature == pytest.approx(296.15)
        wavelength = np.linspace(*chosen.wavelength_range, 50)
        raised = np.real(
            chosen.refractive_index(wavelength, warn=False)
            - _yvo4_as_printed(axis).refractive_index(wavelength, warn=False)
        )
        assert raised.min() > 4.9e-4 and raised.max() < 6.6e-4


def test_sato_equation_8_is_misprinted():
    # The paper's own indices at 1.1 and 1.3 um (Table 4, printed to 3 decimals) decide
    # the form of Eq. (8): B/(L - C), not the printed B L/(L - C^2), L = lambda^2
    # (TC-1233). 1e-3 is one unit of Table 4's last digit.
    formulas = {f["id"]: f for f in source("sato_2014").formulas}
    square = np.array([1.064, 1.342]) ** 2
    for axis, table in (("o", (1.958, 1.950)), ("e", (2.167, 2.156))):
        printed = formulas[f"sellmeier_undoped_{axis}"]["coefficients"]
        assert isinstance(printed, dict)
        a, b, c, d = (float(printed[name]) for name in "ABCD")
        read = np.sqrt(a + b / (square - c) - d * square)
        as_printed = np.sqrt(a + b * square / (square - c**2) - d * square)
        assert read == pytest.approx(table, abs=1e-3)
        assert as_printed[1] - table[1] > 7e-3


def test_shi_extraordinary_coefficient_at_140_c_is_misprinted():
    # 0.017202 for 0.107202 (TC-1231): only the latter gives Table 1's indices, to half
    # a unit of their fourth decimal (6e-5 with the coefficients' own rounding).
    (formula,) = (
        f for f in source("shi_2001").formulas if f["id"] == "sellmeier_e_140C"
    )
    printed = formula["coefficients"]
    assert isinstance(printed, dict)
    assert printed["B"] == "0.017202"
    a, c, d = (float(printed[name]) for name in "ACD")
    data = _dataset("shi_2001/n_e_140C")
    square = data.abscissa_values() ** 2
    corrected = np.sqrt(a + 0.107202 / (square - c) - d * square)
    assert corrected == pytest.approx(data.scaled_values(), abs=6e-5)


def _calcite_residual(key):
    """Return a calcite dataset minus the model as printed, and the wavelengths (m)."""
    data = _dataset(key)
    chosen = default_model("CaCO3", str(data.parameters["axis"]))
    assert isinstance(chosen, FormulaModel)
    wavelength = data.vacuum_wavelength()
    index = dataclasses.replace(chosen, air=None).refractive_index(
        wavelength, warn=False
    )
    return data.scaled_values() - np.real(index), wavelength


@pytest.mark.parametrize("axis", ["o", "e"])
def test_calcite_against_three_prisms(axis):
    # The agreement the manual and the register state (TC-1241).
    fitted, _ = _calcite_residual(f"martens_1901/n_{axis}")
    assert np.max(np.abs(fitted)) < 1.4e-4
    for source_id in ("gifford_1902", "carvallo_1900"):
        residual, wavelength = _calcite_residual(f"{source_id}/n_{axis}")
        assert np.max(np.abs(residual)) < 3e-4
        assert np.max(np.abs(residual[wavelength > 300e-9])) < 1e-4
        # Both prisms lie above the model in the ultraviolet, which follows Martens, but
        # for Gifford's last o line, 209.9 nm.
        assert np.all(residual[(wavelength > 214e-9) & (wavelength < 300e-9)] > 0)


@pytest.mark.parametrize("axis", ["o", "e"])
def test_calcite_lines_set_aside_do_not_fit_their_wavelengths(axis):
    # The lines excluded for a wavelength that does not belong to the index are off by
    # more than twice any other line (TC-1238, TC-1239).
    gifford, _ = _calcite_residual(f"gifford_1902/n_{axis}_set_aside")
    carvallo, _ = _calcite_residual(f"carvallo_1900/n_{axis}_set_aside")
    # Carvallo's first set-aside line has an illegible digit instead, and the second o
    # line (313 nm) an index that is probably misprinted, 2.8e-4 high.
    if axis == "o":
        assert carvallo[1] == pytest.approx(2.75e-4, abs=1e-6)
        carvallo = np.delete(carvallo, 1)
    assert np.all(np.abs([*gifford, *carvallo[1:]]) > 5.5e-4)


def test_calcite_birefringence_against_a_direct_measurement():
    # Smartt & Steel 1959, Table IV (p. 712), 20 C: retardation of plates, not prisms.
    # The air's index multiplies the difference too: 5e-5 (TC-1241, TC-1278).
    data = _dataset("smartt_1959/birefringence_CaCO3")
    assert len(data.rows) == 6
    difference = birefringence("CaCO3", data.vacuum_wavelength())
    residual = absolute(data) - difference
    # Measured at 20 C less the model at 18 C, whose change over 2 K is about 2e-5; the
    # printed digit is 1e-6 (TC-1278).
    assert np.min(residual) == pytest.approx(0.48e-5, abs=1e-7)
    assert np.max(residual) == pytest.approx(2.82e-5, abs=1e-7)


def test_mgf2_vacuum_ultraviolet_index_against_dodge():
    # Laporte's n_o against Dodge's formula extrapolated below 202.6 nm, as the manual
    # states it (TC-1244): no disagreement within the data's 1.5e-3 from 140 to 200 nm,
    # and a failure of the extrapolation towards the cutoff.
    data = _dataset("laporte_1983/n_o_25C")
    wavelength = data.vacuum_wavelength()
    with pytest.warns(ModelRangeWarning):
        formula = np.real(default_model("MgF2", "o").refractive_index(wavelength))
    difference = data.scaled_values() - formula
    smooth = wavelength > 139e-9
    assert np.max(np.abs(difference[smooth])) < 2.5e-3
    assert np.mean(difference[smooth]) == pytest.approx(-0.64e-3, abs=1e-5)
    assert difference[0] == pytest.approx(0.0854, abs=1e-4)


def test_mgf2_the_two_vacuum_ultraviolet_sources():
    # Williams minus Laporte (interpolated), as the manual states it (TC-1244).
    laporte, williams = (
        _dataset(key) for key in ("laporte_1983/n_o_25C", "williams_1979/n_o")
    )
    wavelength = williams.vacuum_wavelength()
    difference = williams.scaled_values() - np.interp(
        wavelength, laporte.vacuum_wavelength(), laporte.scaled_values()
    )
    near = wavelength < 122e-9
    middle = (wavelength > 122e-9) & (wavelength < 201e-9)
    assert np.all((difference[near] > -0.026) & (difference[near] < -0.021))
    assert np.max(np.abs(difference[middle])) < 4.6e-3


def test_mgf2_absorption_of_williamss_crystal():
    # alpha = 4 pi k / lambda (1/cm) at 160, 180 and 190 nm: 4 to 8 times the ordinary
    # ray's in Steinmetz et al. 1967, Table I, which is why k is only a check (TC-1243).
    data = _dataset("williams_1979/k")
    wavelength = data.vacuum_wavelength()
    alpha = 4 * np.pi * data.scaled_values() / wavelength / 100
    chosen = [int(np.argmin(np.abs(wavelength - w))) for w in (160e-9, 180e-9, 190e-9)]
    ratio = alpha[chosen] / np.array([0.142, 0.034, 0.015])
    assert np.all((ratio > 4) & (ratio < 9))
    assert data.use == "check"


def _laporte_index(formula, energy):
    """Return n of Laporte et al.'s Eq. (1), energy in eV."""
    printed = formula["coefficients"]
    assert isinstance(printed, Mapping)
    c = {str(k): float(str(v)) for k, v in printed.items()}
    near = c["E_o"] ** 2 - energy**2
    square = (
        1
        + c["a"] * near / (near**2 + (c["gamma"] * energy) ** 2)
        + c["b"] / (c["E_1"] ** 2 - energy**2)
    )
    return np.sqrt(square)


def test_mgf2_dispersion_equation_holds_laportes_indices():
    # Eq. (1) with Table 5's parameters, at the six temperatures (TC-1242). The computed
    # indices of Table 4, the last item of the 'printed' column at the five low
    # temperatures, are reproduced to 7e-5 (four decimals, and the parameters'
    # rounding); the measured ones lie up to 3.13e-3 from the fit.
    paper = source("laporte_1983")
    for formula in paper.formulas:
        label = str(formula["id"]).removeprefix("dispersion_")
        data = paper.dataset(f"n_o_{label}")
        fitted = _laporte_index(formula, 1239.8521 / (data.vacuum_wavelength() * 1e9))
        assert np.max(np.abs(data.scaled_values() - fitted)) < 3.2e-3
        if label != "25C":
            path = data_file("refractive_index", f"MgF2/laporte_1983__n_o_{label}.csv")
            with path.open(encoding="utf-8") as handle:
                rows = [row["printed"] for row in csv.DictReader(handle)]
            computed = [float(row.split(" | ")[2]) for row in rows]
            assert fitted == pytest.approx(computed, abs=7e-5)


def test_alpha_bbo_has_data_but_no_recommended_model():
    # One doubtful set of indices (TC-1245, TC-1246), 0.016-0.024 below beta-BBO's.
    with pytest.raises(OptmatError):
        default_model("alpha-BBO", "o")
    for axis, low, high in (("o", -0.018, -0.015), ("e", -0.024, -0.019)):
        data = _dataset(f"zhou_2000/n_{axis}")
        beta = default_model("BBO", axis).refractive_index(data.vacuum_wavelength())
        difference = data.scaled_values() - np.real(beta)
        assert np.all((low < difference) & (difference < high))


def test_alpha_bbo_digits():
    # Liu et al. 2004, Table 1, print the differences n_o - n_e of the same indices at
    # these lines (nm), to the fifth decimal (TC-1245); and dispersion is normal.
    printed = {632.8: 0.12151, 546.1: 0.12345, 404.7: 0.12902, 365.0: 0.13242}
    index = {}
    for axis in ("o", "e"):
        data = _dataset(f"zhou_2000/n_{axis}")
        values = data.scaled_values()
        assert np.all(np.diff(values[np.argsort(data.vacuum_wavelength())]) < 0)
        index[axis] = dict(zip(data.abscissa_values(), values, strict=True))
    for line, difference in printed.items():
        assert index["o"][line] - index["e"][line] == pytest.approx(
            difference, abs=1e-6
        )


def test_alpha_bbo_text_indices_are_a_suppliers_formula():
    # Zhou et al.'s n at 532 nm (p. 87) against CASIX's formulas as Appel et al. 2002
    # print them (Eqs. 15-16): equal to the last digit, so no measurement (TC-1245).
    square = 0.532**2
    for (a, b, c, d), text in (
        ((2.7471, 0.01878, 0.01822, 0.01354), 1.67755),
        ((2.3174, 0.01224, 0.01667, 0.01516), 1.53592),
    ):
        assert np.sqrt(a + b / (square - c) - d * square) == pytest.approx(
            text, abs=5e-6
        )
