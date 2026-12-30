# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The crystals' recommended models (TC-545, TC-546, TC-1095, TC-1242)."""

import csv
import dataclasses
import json
from collections.abc import Mapping
from pathlib import Path

import numpy as np
import pytest

from optmat.datasets import data_file, datasets, sources
from optmat.exceptions import ModelRangeWarning, OptmatError
from optmat.solid.models.formulas import FormulaModel
from optmat.solid.models.registry import default_model, default_reason, model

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
    source = sources()["laporte_1983"]
    for formula in source.formulas:
        label = str(formula["id"]).removeprefix("dispersion_")
        data = source.dataset(f"n_o_{label}")
        fitted = _laporte_index(formula, 1239.8521 / (data.vacuum_wavelength() * 1e9))
        assert np.max(np.abs(data.scaled_values() - fitted)) < 3.2e-3
        if label != "25C":
            path = data_file("refractive_index", f"MgF2/laporte_1983__n_o_{label}.csv")
            with path.open(encoding="utf-8") as handle:
                rows = [row["printed"] for row in csv.DictReader(handle)]
            computed = [float(row.split(" | ")[2]) for row in rows]
            assert fitted == pytest.approx(computed, abs=7e-5)
