# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The crystal records: the loader on synthetic sources, and BBO's record (OEP 9)."""

import json
from typing import Any

import numpy as np
import pytest

from optmat import _catalogue
from optmat.datasets import load_source
from optmat.exceptions import DataError, OptmatError, UnavailableModelError
from optmat.materials import Material, material
from optmat.solid import crystal as crystal_module
from optmat.solid._crystal_records import read_coefficients
from optmat.solid.crystal import crystal_bundle, load_crystal
from optmat.solid.models.registry import default_model
from optmat.solid.point_groups import expand


def close(expected):
    """Match to rounding, in pm/V."""
    return pytest.approx(expected, rel=1e-12, abs=1e-12)


# Synthetic datasets: (id, quantity, unit, material, points, uncertainty, parameters).
D = "second_order_coefficient"
RATIO = "second_order_coefficient_ratio"
TO_KDP = {
    "reference_material": "KDP",
    "reference_component": "d36",
    "reference_frame": "kdp",
}


def relative(component, sign):
    return {"relative_to": component, "relative_sign": sign}


DATASETS = [
    ("d22", D, "pm/V", {}, {"component": "d22"}),
    ("d33_signed", D, "pm/V", {}, {"component": "d33", "sign": "measured"}),
    ("chi", D, "pm/V", {}, {"component": "d22", "convention": "chi2"}),
    ("si", D, "m/V", {}, {"component": "d22"}),
    ("esu", D, "esu", {}, {"component": "d22", "esu_to_m_per_v": 4.2e-4}),
    ("d33", D, "pm/V", {}, {"component": "d33", "temperature_k": 295}),
    ("d11", D, "pm/V", {}, {"component": "d11", "frame": "turned"}),
    (
        "d11_signed",
        D,
        "pm/V",
        {},
        {"component": "d11", "frame": "turned", "sign": "measured"},
    ),
    (
        "scaled",
        D,
        "pm/V",
        {},
        {
            "component": "d22",
            "reference_material": "KDP",
            "reference_component": "d36",
            "reference_value": "0.39",
        },
    ),
    ("other", D, "pm/V", {"material": "KDP"}, {"component": "d22"}),
    ("plain", D, "pm/V", {"abscissa": "none"}, {"component": "d22"}),
    ("mixed", D, "pm/V", {"abscissa": "none"}, {"component": "d22", "process": "sfg"}),
    ("r31", RATIO, "1", {}, {"component": "d31"}),
    ("r31_signed", RATIO, "1", {}, {"component": "d31", "sign": "measured"}),
    ("r31_kdp", RATIO, "1", {}, {"component": "d31", "reference_material": "KDP"}),
    ("r31_852", RATIO, "1", {}, {"component": "d31", "reference_wavelength_nm": 852}),
    ("r31_chi", RATIO, "1", {}, {"component": "d31", "convention": "chi2"}),
    (
        "r31_turned",
        RATIO,
        "1",
        {},
        {
            "component": "d31",
            "sign": "measured",
            "reference_component": "d11",
            "reference_frame": "turned",
        },
    ),
    ("r31_foreign", RATIO, "1", {}, {"component": "d31", "reference_frame": "foreign"}),
    ("r31_text", RATIO, "1", {}, {"component": "d31", "reference_wavelength_nm": "x"}),
    ("r31_zero", RATIO, "1", {}, {"component": "d31"}),
    ("r33_signed", RATIO, "1", {}, {"component": "d33", "sign": "measured"}),
    (
        "r33_d15",
        RATIO,
        "1",
        {},
        {"component": "d33", "sign": "measured", "reference_component": "d15"},
    ),
    ("d15", D, "pm/V", {}, {"component": "d15"}),
    ("foreign", D, "pm/V", {}, {"component": "d22", "frame": "foreign"}),
    ("misnamed", D, "pm/V", {}, {"component": "d_22"}),
    ("zero", D, "pm/V", {}, {"component": "d33"}),
    (
        "scalar",
        D,
        "pm/V",
        {"abscissa": "none"},
        {"component": "d22", "wavelengths_nm": 1064},
    ),
    (
        "deff",
        "effective_second_order_coefficient",
        "pm/V",
        {"abscissa": "none"},
        {},
    ),
    ("tpm", "phase_matching_temperature", "K", {"abscissa": "none"}, {}),
    # Another crystal's reference: KDP, of point group -42m.
    ("kdp", D, "pm/V", {"material": "KDP"}, {"component": "d36", "frame": "kdp"}),
    ("kdp_d14", D, "pm/V", {"material": "KDP"}, {"component": "d14", "frame": "kdp"}),
    ("kdp_3m", D, "pm/V", {"material": "KDP"}, {"component": "d36"}),
    ("kdp_nan", D, "pm/V", {"material": "KDP"}, {"component": "d36", "frame": "kdp"}),
    (
        "kdp_bound",
        D,
        "pm/V",
        {"material": "KDP"},
        {"component": "d36", "frame": "kdp", "bound": "upper"},
    ),
    ("to_kdp", RATIO, "1", {}, {"component": "d22"} | TO_KDP),
    (
        "to_kdp_1313",
        RATIO,
        "1",
        {},
        {"component": "d22", "reference_wavelength_nm": 1313} | TO_KDP,
    ),
    (
        "to_kdp_3m",
        RATIO,
        "1",
        {},
        {"component": "d22"} | TO_KDP | {"reference_frame": "paper"},
    ),
    # A sign relative to another coefficient.
    ("same", D, "pm/V", {}, {"component": "d33"} | relative("d31", "+")),
    ("opposite", D, "pm/V", {}, {"component": "d33"} | relative("d31", "-")),
    (
        "same_ratio",
        RATIO,
        "1",
        {},
        {"component": "d33"} | relative("d31", "+"),
    ),
    # x = -Y, y = +X: the source's d11 is -d22 of the setting.
    (
        "turned_sign",
        D,
        "pm/V",
        {},
        {"component": "d33", "frame": "turned"} | relative("d11", "-"),
    ),
    ("to_d15", D, "pm/V", {}, {"component": "d33"} | relative("d15", "+")),
    ("of_d15", D, "pm/V", {}, {"component": "d15"} | relative("d31", "+")),
]
VALUES = {"r31": "0.02", "r31_signed": "-0.02", "r31_kdp": "0.02", "r31_852": "0.02"}
VALUES |= {"r31_chi": "0.02", "r31_turned": "-0.02", "r31_foreign": "0.02"}
VALUES |= {
    "r33_d15": "0.02",
    "r31_text": "0.02",
    "r31_zero": "0",
    "zero": "0",
    "r33_signed": "0.02",
}
VALUES |= {"kdp": "0.39", "kdp_nan": "0.39", "to_kdp": "2.5", "to_kdp_1313": "2.5"}
VALUES |= {"d33": "0.05", "d33_signed": "0.05", "d11_signed": "2.0", "si": "2.0e-12"}


def _lines(values):
    return "".join(f"{key} = {json.dumps(value)}\n" for key, value in values.items())


def _source(tmp_path):
    frames = [
        ("paper", "3m", ["+X", "+Y", "+Z"]),
        ("turned", "3m", ["-Y", "+X", "+Z"]),
        ("foreign", "mm2", ["+X", "+Y", "+Z"]),
        ("kdp", "-42m", ["+X", "+Y", "+Z"]),
    ]
    text = 'citation = "A. Demo, J. Test 1, 1 (2000)"\nkind = "measurement"\n'
    for name, group, setting in frames:
        text += "[[frames]]\n" + _lines(
            {
                "id": name,
                "point_group": group,
                "axes": ["x", "y", "z"],
                "setting": setting,
                "page": "p. 1",
                "senses": "not stated",
                "register": "TC-1",
            }
        )
    for name, quantity, unit, entry, parameters in DATASETS:
        value = VALUES.get(name, "2.0")
        plain = entry.get("abscissa") == "none"
        points = [["1", "" if plain else "1.064", value]]
        if not plain:
            points.append(["2", "0.852", "2.3"])
        fields = {
            "id": name,
            "material": "BBO",
            "quantity": quantity,
            "unit": unit,
            "abscissa": "wavelength",
            "abscissa_unit": "" if plain else "um",
            "points": points,
        }
        common: dict[str, Any] = {"frame": "paper", "process": "shg", "sign": "unknown"}
        if quantity == D:
            common["convention"] = "d"
        elif quantity == RATIO:
            common |= {
                "reference_material": "BBO",
                "reference_component": "d22",
                "reference_frame": "paper",
            }
        else:
            common |= {
                "interaction": "ooe",
                "theta_deg": 22.9,
                "phi_deg": 90,
                "temperature_k": 293,
                "walk_off": "not included",
            }
        if plain:
            common["wavelengths_nm"] = [1064, 1064, 532]
        text += "[[datasets]]\n" + _lines(fields | entry)
        text += "[datasets.parameters]\n" + _lines(common | parameters)
        if name in {"zero", "r31_zero"}:
            text += "[datasets.uncertainty]\nabsolute = 0.1\n"
        elif name not in {"r31_kdp", "kdp_nan"}:
            text += "[datasets.uncertainty]\nrelative = 0.05\n"
    path = tmp_path / "demo_2000.toml"
    path.write_text(text, encoding="utf-8")
    return load_source(path)


@pytest.fixture
def load(tmp_path, monkeypatch):
    """Return a loader of a BBO record with some of its entries replaced."""
    source = _source(tmp_path)
    monkeypatch.setattr(_catalogue, "source", {"demo_2000": source}.__getitem__)
    monkeypatch.setattr(
        _catalogue, "dataset", lambda key: source.dataset(key.split("/")[1])
    )
    empty = {"state": "unavailable", "reason": "none", "register": "TC-1"}

    def loader(top=None, **coefficients):
        record = {
            "point_group": "3m",
            "axis_models": [default_model("BBO", a).name for a in "ooe"],
            "temperature_k": 293.15,
            "kleinman_rule": "permutation_mean",
        } | (top or {})
        text = _lines(record) + "[frame]\n"
        text += _lines(
            {
                "axis_names": ["o", "o", "e"],
                "setting": ["+x", "+y", "+z"],
                "source": "TC-1",
            }
        )
        for axis, component in (("Z", "d22"), ("Y", "d31")):
            text += "[[senses]]\n" + _lines(
                {
                    "freedom": f"180 deg about {axis}",
                    "fixed_by": component,
                    "statement": f"{component} > 0",
                    "source": "TC-1",
                }
            )
        for name in ("d22", "d31", "d33", "d15"):
            entry = coefficients.get(name, empty)
            text += f"[coefficients.{name}]\n" + _lines(entry)
        path = tmp_path / "BBO.toml"
        path.write_text(text, encoding="utf-8")
        return load_crystal(path)

    return loader


def value(dataset, **fields):
    entry = {
        "state": "value",
        "dataset": f"demo_2000/{dataset}",
        "wavelength_nm": 1064,
        "sign": "convention",
        "sense": "+",
    }
    return entry | fields


CHOSEN = {"sign": "chosen", "reason": "as d31", "register": "TC-2"}


def coefficient(bundle, name):
    (found,) = [c for c in bundle.data.coefficients if c.component == name]
    return found


def test_a_value_is_converted_to_si_once(load):
    d22 = coefficient(load(d22=value("d22")), "d22")
    assert d22.value == 2.0 * 1e-12
    assert d22.uncertainty / 1e-12 == close(0.1)
    assert (d22.sign, d22.level, d22.method) == (
        "convention",
        "not stated",
        "absolute",
    )
    assert d22.wavelengths == (pytest.approx(1064e-9, rel=1e-12, abs=0),)
    assert d22.source == "demo_2000/d22"
    assert np.isnan(d22.temperature)


@pytest.mark.parametrize(
    ("dataset", "expected"), [("chi", 1.0), ("si", 2.0), ("plain", 2.0)]
)
def test_conventions_and_units(load, dataset, expected):
    d22 = coefficient(load(d22=value(dataset)), "d22")
    assert d22.value / 1e-12 == close(expected)


def test_a_row_is_found_across_units(load):
    # 0.852 um and 852 nm are not the same float.
    d22 = coefficient(load(d22=value("d22", wavelength_nm=852)), "d22")
    assert d22.value / 1e-12 == close(2.3)


def test_a_ratio_is_multiplied_by_its_reference(load):
    # The ratio's entry may come before its reference's: d22 and d31 are read in order
    # of need, not of the file.
    bundle = load(d22=value("d22"), d31=value("r31", times="d22"))
    d31 = coefficient(bundle, "d31")
    assert d31.value / 1e-12 == close(0.04)
    # Two independent 5 % uncertainties.
    assert d31.uncertainty / d31.value == close(0.05 * np.sqrt(2))
    assert d31.method == "relative to d22"
    assert d31.source == "demo_2000/r31; demo_2000/d22"


def test_a_scaled_value_says_so(load):
    assert coefficient(load(d22=value("scaled")), "d22").method == (
        "relative to KDP d36 = 0.39"
    )


def test_a_known_sign_follows_the_map_and_an_unknown_one_the_record(load):
    # x = -Y, y = +X: the source's d11 is -d22 of the setting.
    unknown = coefficient(load(d22=value("d11")), "d22")
    assert unknown.value / 1e-12 == close(2.0)
    with pytest.raises(DataError, match="sense '\\+' contradicts"):
        load(d22=value("d11_signed"))
    # A chosen sign can be negative.
    bundle = load(d33=value("d33", sense="-", **CHOSEN))
    d33 = coefficient(bundle, "d33")
    assert d33.value / 1e-12 == close(-0.05)
    assert (d33.sign, d33.register, d33.temperature) == ("chosen", "TC-2", 295.0)


@pytest.mark.parametrize("sense", ["+", "-"])
def test_a_sign_that_nothing_measures_is_chosen_not_a_convention(load, sense):
    given = {"d22": value("d22"), "d31": value("r31", times="d22")}
    d15 = value("d15", **CHOSEN)
    with pytest.raises(DataError, match="d33 fixes no sense of the frame"):
        load(**given, d15=d15, d33=value("d33", sense=sense))
    bundle = load(**given, d15=d15, d33=value("d33", sense=sense, **CHOSEN))
    assert bundle.status == bundle.data.status == "provisional"


def test_an_unknown_sign_leaves_a_magnitude(load):
    unknown = coefficient(load(d33=value("d33", sign="unknown")), "d33")
    assert (unknown.sign, unknown.value / 1e-12) == ("unknown", close(0.05))
    with pytest.raises(DataError, match="d33: a value of unknown sign is a magnitude"):
        load(d33=value("d33", sign="unknown", sense="-"))


def test_a_measured_sign_is_kept(load):
    d33 = coefficient(load(d33=value("d33_signed", sign="measured")), "d33")
    assert d33.value / 1e-12 == close(0.05)
    assert d33.sign == "measured"


def test_a_known_sign_of_a_ratio_is_relative_to_its_reference(load):
    with pytest.raises(DataError, match="contradicts"):
        load(d22=value("d22"), d31=value("r31_signed", times="d22"))


@pytest.mark.parametrize(
    ("entry", "message"),
    [
        (value("deff"), "effective_second_order_coefficient.*never an input"),
        (value("tpm"), "phase_matching_temperature.*never an input"),
        (value("esu"), "esu"),
        (value("other"), "is for KDP"),
        (value("d33"), "gives d33"),
        (value("d22", wavelength_nm=1313), "no single value at 1313"),
        (value("plain", wavelength_nm=852), "no single value at 852"),
        (value("d22", sign="measured"), "source does not measure"),
        (value("d22", sense="up"), "sense"),
        (value("d22", times="d33"), "is not a ratio"),
        (value("r31"), "times"),
        (value("d22", colour="red"), "unknown keys"),
        (value("d22", **(CHOSEN | {"register": ""})), "TC-"),
        (value("foreign"), "point group mm2, not 3m"),
        (value("misnamed"), "d_22"),
        (value("scalar"), "wavelengths_nm"),
        (value("absent"), "no dataset 'demo_2000/absent'"),
        (value("d22", wavelength_nm="1064a"), "wavelength_nm is a number"),
        ({"state": "neglected", "reason": "small", "register": "x"}, "TC-"),
        ({"state": "unavailable", "reason": "x", "value": 1.0}, "unknown keys"),
        ({"dataset": "demo_2000/d22"}, "state"),
        ({"state": "value", "dataset": "demo_2000/d22"}, "lacks"),
    ],
)
def test_a_malformed_entry_is_refused(load, entry, message):
    with pytest.raises(DataError, match=f"BBO d22: .*{message}"):
        load(d22=entry)


@pytest.mark.parametrize(
    ("entry", "message"),
    [
        (value("r31", times="d15"), "d15 has no value"),
        (value("r31", times="d33"), "relative to BBO d22, not d33"),
        (value("r31_kdp", times="d22"), "relative to KDP d22"),
        (value("r31_852", times="d22"), "measured at 852 nm"),
        (value("r31_foreign", times="d22"), "point group mm2, not 3m"),
        (value("r31_text", times="d22"), "reference_wavelength_nm is a number"),
    ],
)
def test_a_ratio_to_something_else_is_refused(load, entry, message):
    coefficients = {"d22": value("d22"), "d33": value("d33", **CHOSEN)}
    with pytest.raises(DataError, match=f"BBO d31: .*{message}"):
        load(d31=entry, **coefficients)


def test_other_processes_keep_all_their_wavelengths(load):
    d22 = coefficient(load(d22=value("mixed")), "d22")
    assert np.allclose(d22.wavelengths, (1064e-9, 1064e-9, 532e-9), rtol=1e-12, atol=0)


@pytest.mark.parametrize(
    ("top", "message"),
    [
        ({"point_group": "mm2"}, "materials.toml says 3m"),
        ({"notes": "x"}, "unknown keys"),
        ({"temperature_k": "293"}, "temperature_k is a number"),
        ({"temperature_k": True}, "temperature_k is a number"),
    ],
)
def test_a_malformed_record_is_refused(load, top, message):
    with pytest.raises(DataError, match=message):
        load(top)


RECORD = """point_group = "3m"
axis_models = []
temperature_k = 293.15
kleinman_rule = "permutation_mean"
senses = []
[frame]
axis_names = ["o", "o", "e"]
setting = ["+x", "+y", "+z"]
[coefficients]
"""


@pytest.mark.parametrize(
    ("old", "new", "message"),
    [
        ('point_group = "3m"\n', "", "lacks \\['point_group'\\]"),
        ('setting = ["+x", "+y", "+z"]\n', "", "frame lacks \\['setting'\\]"),
        ("[frame]\n", '[frame]\ncolour = "red"\n', "frame has unknown keys"),
        ("senses = []", 'senses = [{freedom = "x", why = "y"}]', "sense has unknown"),
        ("senses = []", "senses = [3]", "sense is a table"),
    ],
)
def test_a_malformed_table_is_refused(tmp_path, old, new, message):
    path = tmp_path / "BBO.toml"
    path.write_text(RECORD.replace(old, new), encoding="utf-8")
    with pytest.raises(DataError, match=f"BBO.toml: .*{message}"):
        load_crystal(path)


def test_an_entry_that_is_no_table_is_refused():
    entries: Any = {"d22": 3}
    with pytest.raises(DataError, match="BBO d22: an entry is a table"):
        read_coefficients("BBO", "3m", entries)


def test_a_ratio_is_the_same_in_either_convention(load):
    d31 = coefficient(load(d22=value("d22"), d31=value("r31_chi", times="d22")), "d31")
    assert d31.value / 1e-12 == close(0.04)


def test_a_ratio_to_a_reversed_label_takes_its_sign(load):
    # x = -Y: the source's d11 is -d22, so d31 = -0.02 d11 = +0.02 d22.
    bundle = load(d22=value("d22"), d31=value("r31_turned", times="d22"))
    assert coefficient(bundle, "d31").value / 1e-12 == close(0.04)


def test_a_printed_zero_keeps_its_uncertainty(load):
    d33 = coefficient(load(d33=value("zero", **CHOSEN)), "d33")
    assert (d33.value, d33.uncertainty / 1e-12) == (0.0, close(0.1))
    ratio = value("r31_zero", times="d22", **CHOSEN)
    with pytest.raises(DataError, match="d31 fixes the sense"):
        load(d22=value("d22"), d31=ratio)


def test_a_ratios_sign_is_known_no_better_than_its_references(load):
    ratio = value("r33_signed", times="d22", sign="measured")
    kept = load(d22=value("d22"), d33=ratio)
    assert coefficient(kept, "d33").sign == "measured"
    # Relative to d15, whose own sign is only chosen, it is no more than chosen.
    with pytest.raises(DataError, match="the sign of d15 is only chosen"):
        load(
            d15=value("d15", **CHOSEN),
            d33=value("r33_d15", times="d15", sign="measured"),
        )


# A reference in another crystal.


def test_a_ratio_to_another_crystal_is_multiplied_by_its_dataset(load):
    d22 = coefficient(load(d22=value("to_kdp", times="demo_2000/kdp")), "d22")
    assert d22.value / 1e-12 == close(0.975)
    # Two independent 5 % uncertainties.
    assert d22.uncertainty / d22.value == close(0.05 * np.sqrt(2))
    assert d22.method == "relative to KDP d36"
    assert d22.source == "demo_2000/to_kdp; demo_2000/kdp"


def test_a_reference_without_an_uncertainty_leaves_none(load):
    d22 = coefficient(load(d22=value("to_kdp", times="demo_2000/kdp_nan")), "d22")
    assert d22.value / 1e-12 == close(0.975)
    assert np.isnan(d22.uncertainty)


def test_a_reference_at_another_wavelength_is_a_registered_decision(load):
    entry = value("to_kdp_1313", times="demo_2000/kdp")
    with pytest.raises(DataError, match="no single value at 1313 nm"):
        load(d22=entry)
    decided = {"times_wavelength_nm": 1064, "times_register": "TC-9"}
    d22 = coefficient(load(d22=entry | decided), "d22")
    assert d22.value / 1e-12 == close(0.975)
    assert d22.method == "relative to KDP d36 at 1064 nm (TC-9)"
    # The same for a reference in the crystal itself.
    d31 = coefficient(
        load(d22=value("d22"), d31=value("r31_852", times="d22", **decided)), "d31"
    )
    assert d31.value / 1e-12 == close(0.04)
    assert d31.method == "relative to d22 at 1064 nm (TC-9)"


@pytest.mark.parametrize(
    ("entry", "message"),
    [
        (value("to_kdp", times="demo_2000/kdp_d14"), "relative to KDP d36, not.*d14"),
        (value("to_kdp", times="demo_2000/d22"), "relative to KDP d36, not BBO d22"),
        (value("to_kdp", times="demo_2000/kdp_3m"), "point group 3m, not -42m"),
        (value("to_kdp_3m", times="demo_2000/kdp"), "point group 3m, not -42m"),
        (value("to_kdp", times="demo_2000/kdp_bound"), "gives only an upper bound"),
        (value("to_kdp", times="demo_2000/to_kdp"), "is a ratio"),
        (value("to_kdp", times="demo_2000/absent"), "no dataset"),
        (
            value("to_kdp", times="demo_2000/kdp", times_wavelength_nm=1064),
            "times_wavelength_nm and times_register",
        ),
        (
            value("to_kdp", times="demo_2000/kdp", times_register="TC-9"),
            "times_wavelength_nm and times_register",
        ),
        (
            value("d22", times_wavelength_nm=1064, times_register="TC-9"),
            "without 'times'",
        ),
        (
            value(
                "to_kdp",
                times="demo_2000/kdp",
                times_wavelength_nm=1064,
                times_register="x",
            ),
            "TC-n",
        ),
        (
            value("to_kdp", times="demo_2000/kdp", sign="measured"),
            "source does not measure",
        ),
    ],
)
def test_a_reference_that_does_not_fit_is_refused(load, entry, message):
    with pytest.raises(DataError, match=f"BBO d22: .*{message}"):
        load(d22=entry)


# A sign measured by another source.

SIGNED = {"d22": value("d22"), "d31": value("r31", times="d22")}


def evidence(name, **fields):
    return {"sign": "measured", "sign_source": f"demo_2000/{name}"} | fields


@pytest.mark.parametrize(
    ("name", "sense"),
    [("same", "+"), ("same_ratio", "+"), ("opposite", "-"), ("turned_sign", "+")],
)
def test_a_sign_may_have_its_own_source(load, name, sense):
    entry = value("d33", **evidence(name, sense=sense))
    d33 = coefficient(load(**SIGNED, d33=entry), "d33")
    assert d33.value / 1e-12 == close(0.05 if sense == "+" else -0.05)
    assert d33.sign == "measured"
    assert d33.source == f"demo_2000/d33; demo_2000/{name}"
    with pytest.raises(DataError, match=r"d33: the sense .* contradicts"):
        load(**SIGNED, d33=entry | {"sense": "-" if sense == "+" else "+"})


@pytest.mark.parametrize(
    ("entry", "message"),
    [
        (evidence("of_d15"), "gives the sign of d15"),
        (evidence("to_d15"), "the sign of d15 is chosen, not a convention"),
        (evidence("d33"), "states no relative sign"),
        (evidence("kdp"), "is for KDP"),
        (evidence("same") | CHOSEN, "sign_source.*measured"),
        (evidence("absent"), "no dataset"),
    ],
)
def test_evidence_that_does_not_fit_is_refused(load, entry, message):
    with pytest.raises(DataError, match=f"BBO d33: .*{message}"):
        load(**SIGNED, d15=value("d15", **CHOSEN), d33=value("d33", **entry))


def test_evidence_relative_to_a_coefficient_without_a_value_is_refused(load):
    with pytest.raises(DataError, match="d33: d31 has no value"):
        load(d22=value("d22"), d33=value("d33", **evidence("same")))


def test_the_status_is_the_least_trusted_parts(load):
    measured = load(
        d22=value("d22"),
        d31=value("r31", times="d22"),
        d33=value("d33", **CHOSEN),
        d15={"state": "neglected", "reason": "small", "register": "TC-3"},
    )
    assert measured.status == "provisional"
    assert "the sign of d33 is chosen (TC-2)" in measured.status_reason
    assert measured.identity.sources == ("demo_2000", "tamosauskas_2018")
    line = measured.source("conservative")
    assert "A. Demo, J. Test 1, 1 (2000)" in line


# BBO's own record.


def test_bbo_has_a_frame_and_a_tensor():
    bbo = crystal_bundle("BBO")
    assert crystal_bundle("beta-BaB2O4") is bbo
    assert bbo.identity.name == "crystal/BBO"
    assert bbo.identity.sources == ("shoji_1999", "tamosauskas_2018")
    assert bbo.frame.point_group == material("BBO").point_group == "3m"
    assert {c.component: (c.state, c.sign) for c in bbo.data.coefficients} == {
        "d22": ("value", "convention"),
        "d31": ("value", "convention"),
        "d33": ("value", "chosen"),
        "d15": ("value", "chosen"),
    }
    assert [s.fixed_by for s in bbo.frame.senses] == ["d22", "d31"]


def test_bbos_tensors():
    # Shoji et al.'s 2.2 pm/V and ratios 0.018, 0.019 and 0.012 at 1.064 um.
    bbo = crystal_bundle("BBO")
    printed = {(1, 1): 2.2, (2, 0): 0.0396, (2, 2): 0.0418, (0, 4): 0.0264}
    for entry, expected in printed.items():
        assert bbo.data.d[entry] / 1e-12 == close(expected)
    conservative = bbo.conservative.d / 1e-12
    assert conservative[1, 1] == close(2.2)
    assert conservative[2, 2] == close(0.0418)
    # The permutation mean (2 d15 + d31) / 3.
    assert conservative[2, 0] == close(0.0308)
    assert conservative[0, 4] == close(0.0308)
    # The dielectric axes are the setting's.
    np.testing.assert_array_equal(bbo.dielectric_d("data"), bbo.data.d)
    d22 = coefficient(bbo, "d22")
    assert d22.wavelengths == (pytest.approx(1064e-9, rel=1e-12, abs=0),)
    assert d22.uncertainty / 1e-12 == close(0.11)  # the printed 5 %


def test_bbos_tensor_is_provisional_and_says_why():
    bbo = crystal_bundle("BBO")
    assert bbo.status == bbo.data.status == bbo.conservative.status == "provisional"
    reason = bbo.data.status_reason
    for name in ("d33", "d15"):
        assert f"the sign of {name} is chosen (TC-" in reason
    for name in ("d31", "d33", "d15"):
        assert f"the uncertainty of {name} is not stated" in reason
    assert "d22" not in reason


def _d_eff(d, theta, phi, waves):
    """Return e . d : a b in pm/V, a and b each "o" or "e"; angles in degrees."""
    t, p = np.radians(theta), np.radians(phi)
    vectors = {
        "o": np.array([np.sin(p), -np.cos(p), 0.0]),
        "e": np.array([-np.cos(t) * np.cos(p), -np.cos(t) * np.sin(p), np.sin(t)]),
    }
    a, b = (vectors[w] for w in waves)
    return float(np.einsum("i,ijk,j,k", vectors["e"], expand(d), a, b)) / 1e-12


@pytest.mark.parametrize(
    ("which", "mixed"), [("data", 0.0396), ("conservative", 0.0308)]
)
@pytest.mark.parametrize("walk_off", [False, True])
def test_kleins_effective_coefficients(which, mixed, walk_off):
    # Held out: no coefficient of BBO's comes from Klein et al. (2003). Their equations
    # take theta alone, Shoji et al.'s theta + rho; TC-1213 states both.
    d = crystal_bundle("BBO").dielectric_d(which)
    rho = {"oo": 3.2, "oe": 3.95} if walk_off else {"oo": 0.0, "oe": 0.0}  # p. 164

    def compared(name, waves, phi):
        """Return ours, and its excess in units of their uncertainty."""
        dataset = _catalogue.dataset(f"klein_2003/{name}")
        theta = float(str(dataset.parameters["theta_deg"])) + rho[waves]
        ours = abs(_d_eff(d, theta, phi, waves))
        sigma = float(dataset.standard_uncertainty()[0])
        return ours, (ours - float(dataset.scaled_values()[0])) / sigma

    ours, excess = compared("deff_II_XZ", "oe", 0)
    assert ours == pytest.approx(1.421 if walk_off else 1.563, abs=0.001)
    assert abs(excess) < 1.2
    # Two registered differences, asserted so that a change is noticed.
    for phi in (90, 270):  # which of the two cuts was measured is not stated
        ours, excess = compared("deff_I_YZ", "oo", phi)
        assert ours == pytest.approx(1.976 if walk_off else 2.027, abs=0.018)
        assert 2.4 < excess < 3.6
    ours, excess = compared("deff_I_XZ", "oo", 0)
    assert ours == close(mixed * np.sin(np.radians(22.88 + rho["oo"])))
    assert -4.5 < excess < -4


@pytest.mark.parametrize("which", ["data", "conservative"])
def test_the_chosen_sign_of_d33_decides_eee_where_d22_vanishes(which):
    # phi = 0, theta = 60 deg: OEP 9, section 4.5, printed to 0.001 pm/V.
    d = crystal_bundle("BBO").dielectric_d(which)
    assert _d_eff(d, 60, 0, "ee") == pytest.approx(0.047, abs=0.0005)
    opposite = d.copy()
    opposite[2, 2] *= -1
    assert _d_eff(opposite, 60, 0, "ee") == pytest.approx(-0.007, abs=0.0005)


def test_bbos_rays_are_the_recommended_ones():
    bbo = crystal_bundle("BBO")
    o, e = default_model("BBO", "o"), default_model("BBO", "e")
    digests = [m.identity.digest for m in bbo.axis_models]
    assert digests == [m.identity.digest for m in (o, o, e)]
    assert bbo.axis_models[0] is bbo.axis_models[1]
    assert bbo.temperature == 293.15
    with pytest.raises(DataError, match="no temperature dependence"):
        bbo.at_temperature(300.0)


def test_bbo_keeps_its_pinned_phase_matching_angle():
    n = np.sqrt(np.real(crystal_bundle("BBO").principal_permittivity([800e-9, 400e-9])))
    sin2 = (n[0, 0] ** -2 - n[1, 0] ** -2) / (n[1, 2] ** -2 - n[1, 0] ** -2)
    # A regression pin of the linear models, not an independent check (TC-1095).
    assert np.degrees(np.arcsin(np.sqrt(sin2))) == pytest.approx(29.226, abs=0.002)


@pytest.mark.parametrize(
    ("group", "message"),
    [
        ("", "no crystal record.*if it has no inversion centre"),
        ("-3m", "centrosymmetric"),
        ("432", "allows no quadratic tensor"),
    ],
)
def test_a_crystal_without_a_record_says_why(monkeypatch, group, message):
    entry = Material("KDP", "KDP", "crystal", "X", "uniaxial", ("o", "e"), (), group)
    monkeypatch.setattr(crystal_module, "material", lambda name: entry)
    with pytest.raises(UnavailableModelError, match=message):
        crystal_bundle("KDP")


@pytest.mark.parametrize("name", ["SiO2", "Ar", "Au"])
def test_a_medium_that_is_not_a_crystal_says_so(name):
    with pytest.raises(UnavailableModelError, match="not a crystal"):
        crystal_bundle(name)


def test_an_unknown_crystal_is_refused():
    with pytest.raises(OptmatError, match="unknown material"):
        crystal_bundle("unobtainium")
