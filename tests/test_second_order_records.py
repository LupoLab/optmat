# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Source records of second-order coefficients: their frames and parameters (OEP 9)."""

import json
from typing import Any

import pytest

from optmat.datasets import load_source
from optmat.exceptions import DataError

FRAME = {
    "id": "paper",
    "point_group": "3m",
    "axes": ["x", "y", "z"],
    "setting": ["+X", "+Y", "+Z"],
    "page": "p. 1",
    "senses": "not stated",
    "register": "TC-1",
}
COEFFICIENT = {
    "component": "d22",
    "frame": "paper",
    "convention": "d",
    "process": "shg",
    "sign": "unknown",
}
RATIO = {
    "component": "d31",
    "frame": "paper",
    "process": "shg",
    "sign": "unknown",
    "reference_material": "BBO",
    "reference_component": "d22",
    "reference_frame": "paper",
}
EFFECTIVE = {
    "process": "shg",
    "wavelengths_nm": [1064, 1064, 532],
    "interaction": "ooe",
    "frame": "paper",
    "temperature_k": "not stated",
    "walk_off": "not included",
    "theta_deg": 22.88,
    "phi_deg": 90,
}
MATCHING = {
    "process": "shg",
    "wavelengths_nm": [1064, 1064, 532],
    "interaction": "ooe",
    "theta_deg": 90,
    "phi_deg": 0,
}


def _table(values):
    # A JSON scalar or array of the values used here is also a TOML one.
    return "".join(
        f"{k} = {json.dumps(v)}\n" for k, v in values.items() if v is not None
    )


def _record(
    tmp_path,
    parameters=COEFFICIENT,
    quantity="second_order_coefficient",
    *,
    unit="pm/V",
    abscissa="wavelength",
    frames=(FRAME,),
    **change,
):
    """Write a record of one dataset; a change to None drops the parameter."""
    wavelength = abscissa == "wavelength"
    record = tmp_path / "demo_2000.toml"
    record.write_text(
        'citation = "demo"\nkind = "measurement"\n'
        + "".join(f"[[frames]]\n{_table(frame)}" for frame in frames)
        + '[[datasets]]\nid = "d22"\nmaterial = "BBO"\n'
        + f'quantity = "{quantity}"\nunit = "{unit}"\nabscissa = "{abscissa}"\n'
        + f'abscissa_unit = "{"nm" if wavelength else ""}"\n'
        + f'points = [["1", "{"1064" if wavelength else ""}", "2.2"]]\n'
        + f"[datasets.parameters]\n{_table({**parameters, **change})}",
        encoding="utf-8",
    )
    return record


def test_a_coefficient_and_its_frame_load(tmp_path):
    source = load_source(_record(tmp_path))
    frame = source.frames["paper"]
    assert (frame.point_group, frame.setting) == ("3m", ("+X", "+Y", "+Z"))
    assert frame.axes == ("x", "y", "z")
    assert source.dataset("d22").parameters["frame"] == "paper"


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"frame": "other"}, "undeclared frame"),
        ({"process": "thg"}, "unknown process"),
        ({"convention": "T"}, "unknown convention"),
        # "chosen" is a status of the tensor, never of a source.
        ({"sign": "chosen"}, "unknown sign"),
        ({"reference_value": "0.39"}, "reference_material"),
        ({"sign": None}, "must state"),
        ({"temperature_k": "room"}, "temperature_k"),
        ({"bound": "about"}, "upper"),
        ({"relative_to": "d31"}, "relative_to and relative_sign"),
        ({"relative_sign": "+"}, "relative_to and relative_sign"),
        ({"relative_to": "d31", "relative_sign": "same"}, "relative_sign"),
        ({"relative_to": "31", "relative_sign": "+"}, "relative_to '31'"),
        ({"temperature_k": True}, "temperature_k"),
        ({"component": "d27"}, "component 'd27'"),
        ({"component": "d_22"}, "component 'd_22'"),
        ({"component": 22}, "component 22"),
    ],
)
def test_a_malformed_coefficient_is_refused(tmp_path, change, message):
    with pytest.raises(DataError, match=message):
        load_source(_record(tmp_path, **change))


@pytest.mark.parametrize(
    ("process", "waves"),
    [
        ("shg", [1064, 1064, 532]),
        ("sfg", [1064, 532, 354.67]),
        ("sfg", [532, 1064, 354.67]),
        # The pump first, then the wave it is mixed with, then the generated one.
        ("dfg", [532, 1550, 810]),
        ("opa", [532, 1550, 810]),
        ("opa", [532, 810, 1550]),
    ],
)
def test_three_waves_in_their_order_load(tmp_path, process, waves):
    record = _record(tmp_path, abscissa="none", process=process, wavelengths_nm=waves)
    assert load_source(record).dataset("d22").parameters["wavelengths_nm"] == waves


@pytest.mark.parametrize(
    ("process", "waves"),
    [
        ("shg", [532, 1064, 1064]),
        ("shg", [1064, 532, 1064]),
        # Energy is conserved, but these are two different inputs.
        ("shg", [800, 1200, 480]),
        ("sfg", [354.67, 532, 1064]),
        ("dfg", [1550, 810, 532]),
        ("dfg", [1550, 532, 810]),
        ("opa", [1550, 810, 532]),
    ],
)
def test_three_waves_out_of_order_are_refused(tmp_path, process, waves):
    record = _record(tmp_path, abscissa="none", process=process, wavelengths_nm=waves)
    with pytest.raises(DataError, match=f"wavelengths_nm.*{process}"):
        load_source(record)


@pytest.mark.parametrize(
    "waves",
    [
        # Micrometres, one wavelength, and a set that does not conserve energy.
        [1.064, 1.064, 0.532],
        1064,
        [1064],
        [1064, 1064, 523],
        [1064, 1064, "532"],
        [1064, 1064, 0],
    ],
)
def test_malformed_wavelengths_are_refused(tmp_path, waves):
    record = _record(tmp_path, abscissa="none", wavelengths_nm=waves)
    with pytest.raises(DataError, match="lists the inputs' wavelengths"):
        load_source(record)


@pytest.mark.parametrize("process", ["sfg", "dfg", "opa"])
def test_one_wavelength_describes_only_second_harmonic_generation(tmp_path, process):
    with pytest.raises(DataError, match=f"{process} states wavelengths_nm"):
        load_source(_record(tmp_path, process=process))


def test_the_wavelengths_are_stated_once(tmp_path):
    with pytest.raises(DataError, match="both an abscissa and wavelengths_nm"):
        load_source(_record(tmp_path, wavelengths_nm=[1064, 1064, 532]))


def test_a_scaled_coefficient_states_its_whole_reference(tmp_path):
    reference = {
        "reference_material": "KDP",
        "reference_component": "d36",
        "reference_value": "0.39",
    }
    loaded = load_source(_record(tmp_path, **reference)).dataset("d22")
    assert loaded.parameters["reference_value"] == "0.39"
    for change, message in (
        ({"reference_material": "KTPP"}, "unknown reference_material 'KTPP'"),
        ({"reference_component": "d63x"}, "reference_component 'd63x'"),
        ({"reference_value": "about 0.4"}, "reference_value"),
        ({"reference_value": "nan"}, "reference_value"),
    ):
        with pytest.raises(DataError, match=message):
            load_source(_record(tmp_path, **(reference | change)))


def test_a_reference_frame_has_its_own_crystals_point_group(tmp_path):
    kdp = RATIO | {"reference_material": "KDP", "reference_component": "d36"}
    with pytest.raises(DataError, match="point group 3m, but KDP is -42m"):
        load_source(_record(tmp_path, kdp, "second_order_coefficient_ratio", unit="1"))


def test_a_relative_sign_is_kept(tmp_path):
    relative = {"relative_to": "d31", "relative_sign": "-"}
    loaded = load_source(_record(tmp_path, **relative)).dataset("d22")
    assert loaded.parameters["relative_sign"] == "-"


def test_an_observable_has_no_relative_sign(tmp_path):
    kind = {"quantity": "effective_second_order_coefficient", "abscissa": "none"}
    relative = {"relative_to": "d31", "relative_sign": "-"}
    with pytest.raises(DataError, match="relative_sign"):
        load_source(_record(tmp_path, EFFECTIVE, **kind, **relative))


def test_esu_needs_its_conversion(tmp_path):
    with pytest.raises(DataError, match="esu_to_m_per_v"):
        load_source(_record(tmp_path, unit="esu"))
    for factor in ("4.19e-4", 0, -4.19e-4, True):
        with pytest.raises(DataError, match="esu_to_m_per_v"):
            load_source(_record(tmp_path, unit="esu", esu_to_m_per_v=factor))
    record = _record(tmp_path, unit="esu", esu_to_m_per_v=4.19e-4)
    assert load_source(record).dataset("d22").unit == "esu"


def test_a_value_without_an_abscissa_states_its_wavelengths(tmp_path):
    with pytest.raises(DataError, match="wavelengths_nm"):
        load_source(_record(tmp_path, abscissa="none"))
    record = _record(tmp_path, abscissa="none", wavelengths_nm=[1064, 1064, 532])
    assert len(load_source(record).dataset("d22")) == 1


def test_a_ratio_names_a_declared_reference_frame(tmp_path):
    ratio = (RATIO, "second_order_coefficient_ratio")
    assert load_source(_record(tmp_path, *ratio, unit="1")).dataset("d22").unit == "1"
    with pytest.raises(DataError, match="undeclared frame 'other'"):
        load_source(_record(tmp_path, *ratio, unit="1", reference_frame="other"))


@pytest.mark.parametrize(
    ("parameters", "quantity", "unit"),
    [
        (EFFECTIVE, "effective_second_order_coefficient", "pm/V"),
        (MATCHING, "phase_matching_temperature", "C"),
    ],
)
def test_an_observable_states_its_direction(tmp_path, parameters, quantity, unit):
    kind = {"quantity": quantity, "unit": unit, "abscissa": "none"}
    assert len(load_source(_record(tmp_path, parameters, **kind)).datasets) == 1
    in_plane = {"theta_deg": None, "phi_deg": None, "plane": "YZ", "angle_deg": 22.88}
    assert len(load_source(_record(tmp_path, parameters, **kind, **in_plane)).datasets)
    changes: tuple[tuple[dict[str, Any], str], ...] = (
        ({"phi_deg": None}, "direction"),
        ({"phi_deg": "90"}, "phi_deg"),
        (in_plane | {"plane": "ZX'"}, "plane"),
        ({"interaction": "qqq"}, "interaction 'qqq'"),
        ({"interaction": "oo"}, "interaction 'oo'"),
        ({"interaction": "oxe"}, "interaction 'oxe'"),
    )
    for change, message in changes:
        with pytest.raises(DataError, match=message):
            load_source(_record(tmp_path, parameters, **kind, **change))


def test_an_effective_coefficient_states_its_whole_reference(tmp_path):
    kind = {
        "quantity": "effective_second_order_coefficient",
        "abscissa": "none",
        "reference_material": "KDP",
    }
    with pytest.raises(DataError, match="reference_material"):
        load_source(_record(tmp_path, EFFECTIVE, **kind))


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"setting": ["+X", "+Y", "-Z"]}, "left-handed"),
        ({"point_group": "3n"}, "unknown point group"),
        ({"axes": ["x", "y"]}, "three axes"),
        ({"page": None}, "lacks"),
        ({"note": "x"}, "unknown keys"),
        ({"page": " "}, "page"),
        ({"senses": ""}, "senses"),
        ({"register": "1201"}, "register"),
        # BBO is 3m in the materials' registry.
        ({"point_group": "mm2"}, "point group mm2.*3m"),
    ],
)
def test_a_malformed_frame_is_refused(tmp_path, change, message):
    with pytest.raises(DataError, match=message):
        load_source(_record(tmp_path, frames=[{**FRAME, **change}]))


def test_a_frame_is_declared_once(tmp_path):
    with pytest.raises(DataError, match="duplicate frame"):
        load_source(_record(tmp_path, frames=(FRAME, FRAME)))


def test_frames_are_checked_before_the_datasets_are_read(tmp_path):
    with pytest.raises(DataError, match="undeclared frame"):
        load_source(_record(tmp_path, frame="other", frames=()), defer=True)


def test_third_order_records_keep_their_own_processes(tmp_path):
    third = {"process": "shg", "convention": "T", "part": "total"}
    record = _record(tmp_path, third, "hyperpolarizability", unit="au")
    with pytest.raises(DataError, match="unknown process"):
        load_source(record)
