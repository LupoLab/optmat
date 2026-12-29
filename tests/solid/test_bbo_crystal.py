# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The crystal records: the loader on synthetic sources, and BBO's record (OEP 9)."""

import json

import numpy as np
import pytest

from optmat import _catalogue
from optmat.datasets import load_source
from optmat.exceptions import DataError, OptmatError, UnavailableModelError
from optmat.materials import Material, material
from optmat.solid import crystal as crystal_module
from optmat.solid.crystal import crystal_bundle, load_crystal
from optmat.solid.models.registry import default_model

ROUNDING = {"rel": 1e-12, "abs": 1e-12}  # on values in pm/V of order 0.01 to 1

# Synthetic datasets: (id, quantity, unit, material, points, uncertainty, parameters).
D = "second_order_coefficient"
RATIO = "second_order_coefficient_ratio"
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
    (
        "deff",
        "effective_second_order_coefficient",
        "pm/V",
        {"abscissa": "none"},
        {},
    ),
    ("tpm", "phase_matching_temperature", "K", {"abscissa": "none"}, {}),
]
VALUES = {"r31": "0.02", "r31_signed": "-0.02", "r31_kdp": "0.02", "r31_852": "0.02"}
VALUES |= {"d33": "0.05", "d33_signed": "0.05", "d11_signed": "2.0", "si": "2.0e-12"}


def _lines(values):
    return "".join(f"{key} = {json.dumps(value)}\n" for key, value in values.items())


def _source(tmp_path):
    frames = [("paper", ["+X", "+Y", "+Z"]), ("turned", ["-Y", "+X", "+Z"])]
    text = 'citation = "A. Demo, J. Test 1, 1 (2000)"\nkind = "measurement"\n'
    for name, setting in frames:
        text += "[[frames]]\n" + _lines(
            {
                "id": name,
                "point_group": "3m",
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
        common = {"frame": "paper", "process": "shg", "sign": "unknown"}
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
        if name != "r31_kdp":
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
    assert d22.uncertainty / 1e-12 == pytest.approx(0.1, **ROUNDING)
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
    assert d22.value / 1e-12 == pytest.approx(expected, **ROUNDING)


def test_a_row_is_found_across_units(load):
    # 0.852 um and 852 nm are not the same float.
    d22 = coefficient(load(d22=value("d22", wavelength_nm=852)), "d22")
    assert d22.value / 1e-12 == pytest.approx(2.3, **ROUNDING)


def test_a_ratio_is_multiplied_by_its_reference(load):
    # The ratio's entry may come before its reference's: d22 and d31 are read in order
    # of need, not of the file.
    bundle = load(d22=value("d22"), d31=value("r31", times="d22"))
    d31 = coefficient(bundle, "d31")
    assert d31.value / 1e-12 == pytest.approx(0.04, **ROUNDING)
    # Two independent 5 % uncertainties.
    assert d31.uncertainty / d31.value == pytest.approx(0.05 * np.sqrt(2), rel=1e-12)
    assert d31.method == "relative to d22"
    assert d31.source == "demo_2000/r31; demo_2000/d22"


def test_a_scaled_value_says_so(load):
    assert coefficient(load(d22=value("scaled")), "d22").method == (
        "relative to KDP d36 = 0.39"
    )


def test_a_known_sign_follows_the_map_and_an_unknown_one_the_record(load):
    # x = -Y, y = +X: the source's d11 is -d22 of the setting.
    unknown = coefficient(load(d22=value("d11")), "d22")
    assert unknown.value / 1e-12 == pytest.approx(2.0, **ROUNDING)
    with pytest.raises(DataError, match="sense '\\+' contradicts"):
        load(d22=value("d11_signed"))
    # A chosen sign can be negative.
    bundle = load(d33=value("d33", sense="-", **CHOSEN))
    d33 = coefficient(bundle, "d33")
    assert d33.value / 1e-12 == pytest.approx(-0.05, **ROUNDING)
    assert (d33.sign, d33.register, d33.temperature) == ("chosen", "TC-2", 295.0)


def test_a_measured_sign_is_kept(load):
    d33 = coefficient(load(d33=value("d33_signed", sign="measured")), "d33")
    assert d33.value / 1e-12 == pytest.approx(0.05, **ROUNDING)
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
    ],
)
def test_a_malformed_record_is_refused(load, top, message):
    with pytest.raises(DataError, match=message):
        load(top)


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


def test_bbo_has_a_frame_and_no_tensor_yet():
    bbo = crystal_bundle("BBO")
    assert crystal_bundle("beta-BaB2O4") is bbo
    assert bbo.identity.name == "crystal/BBO"
    assert bbo.frame.point_group == material("BBO").point_group == "3m"
    assert bbo.status == "provisional"
    assert "no quadratic tensor is curated" in bbo.status_reason
    assert {c.component: c.state for c in bbo.data.coefficients} == dict.fromkeys(
        ("d22", "d31", "d33", "d15"), "unavailable"
    )
    for numbers in (lambda: bbo.data.d, lambda: bbo.dielectric_d("conservative")):
        with pytest.raises(DataError, match="no value is curated"):
            numbers()
    assert [s.fixed_by for s in bbo.frame.senses] == ["d22", "d31"]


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
        ("", "no crystal record"),
        ("-3m", "centrosymmetric"),
        ("432", "allows no quadratic tensor"),
    ],
)
def test_a_crystal_without_a_record_says_why(monkeypatch, group, message):
    entry = Material("KDP", "KDP", "crystal", "X", "uniaxial", ("o", "e"), (), group)
    monkeypatch.setattr(crystal_module, "material", lambda name: entry)
    with pytest.raises(UnavailableModelError, match=message):
        crystal_bundle("KDP")


def test_an_unknown_crystal_is_refused():
    with pytest.raises(OptmatError, match="unknown material"):
        crystal_bundle("unobtainium")
