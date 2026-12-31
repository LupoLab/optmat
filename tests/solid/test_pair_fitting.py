# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The fit of a paired model, on synthetic data whose truth is known (OEP 14)."""

import dataclasses
import hashlib
import json
import runpy
import tomllib
from pathlib import Path

import numpy as np
import pytest

from optmat.conditions import State, air_refractivity
from optmat.datasets import Uncertainty, datasets
from optmat.exceptions import DataError
from optmat.solid import pair_fitting
from optmat.solid.models.formulas import published_model
from optmat.solid.models.paired import birefringence_formula, from_record
from optmat.solid.pair_fitting import (
    TemperatureRelation,
    absolute,
    dumps,
    fit,
    load_config,
)

T0 = 292.15  # the base formula's temperature, K
TRUTH = {"A": 1.5e-3, "B": 1.03e-2, "C": 1.1e-2, "D": 4e-3, "E": 400.0}
RELATION = TemperatureRelation(
    constant=-1.0e-6,
    slope_um2=-0.2e-6,
    quadratic=1 / 900,
    zero_k=273.15,
    relative_sigma=0.2,
    source="synthetic_1999",
)
AIR = {"index_medium": "air", "air_temperature_k": 293.15}
CONFIG = """
material = "MgF2"
axis = "e"
description = "synthetic"
range_nm = [220.0, 2000.0]
temperature_k = 292.15
specimen = 3e-3
floor = [[220.0, 2000.0, 1e-6]]

[model]
base = "dodge_1984/sellmeier_o"
infrared_pole_um2 = 400.0
start = { A = 1e-3, B = 8e-3, C = 1.3e-2, D = 1e-3 }

[temperature]
constant = -1.0e-6
slope_um2 = -0.2e-6
quadratic = 1.1111111111111112e-3
zero_k = 273.15
relative_sigma = 0.2
source = "synthetic_1999"

[[fitted]]
key = "synthetic/visible"

[[fitted]]
key = "synthetic/infrared"
range_nm = [600.0, 2000.0]
sigma = 3e-6
scale_sigma = 5e-4

[[fitted]]
key = "synthetic/ultraviolet"
sigma = 2.5e-5
scale_sigma = 1e-3

[[held_out]]
key = "synthetic/check"
sigma = 5e-6
"""


def air_index(wavelength, temperature=293.15):
    return 1 + air_refractivity(1 / wavelength, State(101325.0, temperature))


def temperature_term(um, kelvin):
    t = kelvin - 273.15
    return -(1.0e-6 + 0.2e-6 * um**2) * t * (1 + t / 900)


@pytest.fixture(scope="module")
def template():
    return next(d for d in datasets("MgF2") if d.key == "dodge_1984/birefringence_19C")


def made(template, name, wavelength, value, parameters, **changes):
    """Return a synthetic birefringence dataset, in vacuum wavelengths."""
    count = len(wavelength)
    fields = {
        "source": "synthetic",
        "id": name,
        "use": "primary",
        "scale": 1.0,
        "abscissa_unit": "m",
        "wavelength_medium": "vacuum",
        "uncertainty": Uncertainty(),
        "rows": tuple(f"r{i}" for i in range(count)),
        "abscissae": tuple(repr(float(x)) for x in wavelength),
        "values": tuple(repr(float(x)) for x in value),
        "sigmas": ("",) * count,
        "columns": {},
        "excluded_rows": {},
        "parameters": {"axes": ["e", "o"]} | parameters,
    }
    return dataclasses.replace(template, **(fields | changes))


def synthetic(template, *, scales=(0.0, 0.0, 0.0), warming=1.0, noise=None):
    """Return the four datasets, as their authors would print them."""
    draw = noise or (lambda sigma, n: np.zeros(n))
    out = []
    for name, span, count, kelvin, scale, sigma, extra in (
        # In air, in the reversed order of the axes.
        ("visible", (430e-9, 670e-9), 13, 293.15, 0.0, 1e-6, {}),
        ("infrared", (600e-9, 2000e-9), 30, 295.15, scales[0], 3e-6, {}),
        ("ultraviolet", (195e-9, 302e-9), 10, T0, scales[1], 2.5e-5, {}),
        ("check", (310e-9, 430e-9), 8, 273.15, scales[2], 5e-6, {}),
    ):
        wavelength = np.linspace(*span, count)
        um = wavelength * 1e6
        change = temperature_term(um, kelvin) - temperature_term(um, T0)
        value = birefringence_formula(TRUTH, wavelength) * (1 + scale)
        value = value + warming * change + draw(sigma, count)
        parameters = {"temperature_k": kelvin} | AIR | extra
        value = value / air_index(wavelength)
        if name == "visible":
            parameters["axes"] = ["o", "e"]
            value = -value
            changes = {"uncertainty": Uncertainty(absolute=1e-6, level="1 sigma")}
        else:
            changes = {}
        out.append(made(template, name, wavelength, value, parameters, **changes))
    return out


@pytest.fixture
def configured(tmp_path, curated, template):
    """Return a function that serves synthetic data and loads a configuration."""

    def use(text=CONFIG, data=None):
        curated(*(data or synthetic(template)))
        path = tmp_path / "MgF2_e.toml"
        path.write_text(text, encoding="utf-8")
        return load_config(path)

    return use


def test_the_fit_recovers_the_coefficients(configured):
    result = fit(configured())
    for name, value in TRUTH.items():
        # Exact data and priors at their centres: the minimum is the truth. The
        # coefficients are correlated to 0.9999, so rounding (1e-16/1e-2) grows.
        assert result.coefficients[name] == pytest.approx(value, rel=1e-6, abs=0)
    assert result.chi2 < 1e-10
    assert result.dof == 13 + 30 + 10 - 4
    assert set(result.scales) == {"synthetic/infrared", "synthetic/ultraviolet"}
    assert max(map(abs, result.scales.values())) < 1e-8
    assert result.temperature_factor == pytest.approx(1, abs=1e-6)


def test_the_fit_recovers_scale_factors_and_the_warming(configured, template):
    truth = (4e-4, -8e-4, 0.0)
    result = fit(configured(data=synthetic(template, scales=truth, warming=1.1)))
    # Each prior pulls its factor to the centre by less than the factor's own sigma.
    sigma = np.sqrt(np.diag(result.covariance))
    got = [*result.scales.values(), result.temperature_factor - 1]
    for value, expected, width in zip(got, (*truth[:2], 0.1), sigma[4:], strict=True):
        assert abs(value - expected) < width
    # The scale of the infrared set is held by the visible one, which has none.
    assert result.scales["synthetic/infrared"] == pytest.approx(4e-4, abs=1e-4)
    um = np.linspace(0.43, 2.0, 50) * 1e-6
    fitted = birefringence_formula(result.coefficients, um)
    assert np.max(np.abs(fitted - birefringence_formula(TRUTH, um))) < 1.5e-6


def test_the_covariance_is_the_scatter_of_repeated_fits(configured, template, curated):
    # 300 fits of noisy data, the factors drawn from their priors: the scatter of the
    # birefringence is the propagated sigma. The scatter of 300 has a standard error
    # of 4 %, and the Birge factor (never below 1) raises sigma by about 4 %.
    rng = np.random.default_rng(14)
    wavelength = np.array([230e-9, 310e-9, 589e-9, 1e-6, 2e-6])
    config = configured()
    truth = birefringence_formula(TRUTH, wavelength)
    pulls, chi2 = [], []
    for _ in range(300):
        data = synthetic(
            template,
            scales=(rng.normal(0, 5e-4), rng.normal(0, 1e-3), 0.0),
            warming=rng.normal(1, 0.2),
            noise=lambda sigma, n: rng.normal(0, sigma, n),
        )
        curated(*data)
        result = fit(config)
        model = from_record(json.loads(dumps(result)))
        bare = dataclasses.replace(model, floor=((0.0, 1.0, 0.0),))
        sigma, _ = bare.birefringence_sigma(wavelength)
        deviation = birefringence_formula(result.coefficients, wavelength) - truth
        pulls.append(deviation / sigma)
        chi2.append(result.chi2 / result.dof)
    assert np.std(pulls, axis=0) == pytest.approx(1, abs=0.15)
    assert np.abs(np.mean(pulls, axis=0)).max() < 0.2
    assert np.mean(chi2) == pytest.approx(1, abs=0.05)


@pytest.mark.parametrize("wavelength", [250e-9, 589e-9, 2e-6])
def test_one_retardation_gives_one_birefringence_in_either_medium(template, wavelength):
    # A plate of 5 mm shows m waves of retardation at a vacuum wavelength:
    # m lambda = Delta n L. An author who inserts the wavelength in air prints
    # Delta n / n_air (OEP 14, section 4.2).
    truth, length = 9.1e-3, 5e-3
    waves = truth * length / wavelength
    in_air = wavelength / air_index(wavelength)
    printed = {
        "vacuum": waves * wavelength / length,
        "air": waves * in_air / length,
    }
    assert printed["vacuum"] / printed["air"] - 1 > 2.6e-4
    for medium, value in printed.items():
        data = made(
            template,
            medium,
            np.array([wavelength]),
            np.array([value]),
            {"index_medium": medium, "air_temperature_k": 293.15},
        )
        assert absolute(data) == pytest.approx([truth], rel=1e-15, abs=0)


def test_a_medium_not_stated_is_not_guessed(template):
    data = made(template, "x", np.array([1e-6]), [0.01], {"index_medium": "not stated"})
    with pytest.raises(DataError, match="states no medium"):
        absolute(data)
    index = next(d for d in datasets("MgF2") if d.key == "dodge_1984/n_o_19C")
    with pytest.raises(DataError, match="is a refractive_index"):
        absolute(index)


def test_the_temperature_relation():
    um = np.array([0.4, 2.0])
    expected = temperature_term(um, 295.15) - temperature_term(um, T0)
    # rounding of a difference of terms near 4e-5
    assert RELATION.change(um * 1e-6, 295.15, T0) == pytest.approx(expected, abs=1e-19)
    assert np.all(RELATION.change(um * 1e-6, T0, T0) == 0)


HELD = CONFIG[CONFIG.index("[[held_out]]") :]
PRISM = """
[[held_out]]
key = "dodge_1984/n_e_19C"
minus = "dodge_1984/n_o_19C"
range_nm = [400.0, 2000.0]
"""


def test_a_held_out_set_is_compared_before_and_after_its_scale(configured, template):
    data = synthetic(template, scales=(0.0, 0.0, 2e-3))
    entry = fit(configured(data=data)).held_out[0]
    size = birefringence_formula(TRUTH, np.linspace(310e-9, 430e-9, 8))
    assert entry.key == "synthetic/check"
    assert entry.points == 8
    assert entry.stated == 5e-6
    assert entry.before[0] == pytest.approx(
        2e-3 * np.sqrt(np.mean(size**2)), rel=1e-4, abs=0
    )
    assert entry.before[1] == pytest.approx(2e-3 * size.max(), rel=1e-4, abs=0)
    # The prior of 3e-3 pulls it by (5e-6/1.2e-2/3e-3)^2/8 = 0.2 %.
    assert entry.scale == pytest.approx(2e-3, rel=4e-3, abs=0)
    assert entry.after[1] < 2e-7
    assert entry.passes


@pytest.mark.parametrize(
    ("scale", "sigma", "passes"),
    [(2e-3, "5e-6", True), (4e-3, "5e-6", False)],
)
def test_the_rule_bounds_the_scale(configured, template, scale, sigma, passes):
    data = synthetic(template, scales=(0.0, 0.0, scale))
    text = CONFIG.replace("sigma = 5e-6", f"sigma = {sigma}")
    assert fit(configured(text, data)).held_out[0].passes is passes


@pytest.mark.parametrize(("ratio", "passes"), [(1.9, True), (2.1, False)])
def test_the_rule_bounds_the_residual(configured, template, ratio, passes):
    # Alternating residuals of one size, which no scale factor can absorb.
    data = synthetic(template)
    signs = np.resize([1.0, -1.0], len(data[3]))
    values = data[3].scaled_values() + ratio * 5e-6 * signs
    data[3] = dataclasses.replace(data[3], values=tuple(map(repr, values.tolist())))
    entry = fit(configured(data=data)).held_out[0]
    assert entry.after[0] / entry.stated == pytest.approx(ratio, rel=0.01, abs=0)
    assert entry.passes is passes


def test_two_indices_make_a_birefringence(configured, template):
    # Dodge's two index columns against his birefringence column, which is their
    # difference as he printed it: the same reduction must give the same values.
    config = configured(CONFIG.replace(HELD, PRISM))
    base = published_model(config.base)
    pair = pair_fitting._observations(  # pyright: ignore[reportPrivateUsage]
        config.held_out[0], config, base
    )
    column = absolute(template)
    wavelength = template.vacuum_wavelength()
    keep = (wavelength >= 400e-9) & (wavelength <= 2e-6)
    assert np.array_equal(pair.wavelength, wavelength[keep])
    # rounding: his column is the difference of the printed indices, near 1.4
    assert pair.value == pytest.approx(column[keep], abs=1e-15)
    # His accuracy for each index, a bound of 2e-5, in quadrature.
    both = np.hypot(2e-5 / np.sqrt(3), 2e-5 / np.sqrt(3))
    assert pair.sigma == pytest.approx(both, rel=1e-12, abs=0)


def test_a_row_can_be_set_aside(configured, template):
    data = synthetic(template)
    values = list(data[3].values)
    values[2] = "0.02"
    data[3] = dataclasses.replace(data[3], values=tuple(values))
    bad = fit(configured(data=data)).held_out[0]
    assert not bad.passes
    text = CONFIG + 'exclude = { r2 = "a misprint" }\n'
    entry = fit(configured(text, data)).held_out[0]
    assert entry.points == 7
    assert entry.passes


def test_an_assumed_temperature_stands_in_for_one_not_stated(configured, template):
    data = synthetic(template)
    parameters = dict(data[2].parameters) | {"temperature_k": "not stated"}
    data[2] = dataclasses.replace(data[2], parameters=parameters)
    with pytest.raises(DataError, match="ultraviolet: states no temperature"):
        fit(configured(data=data))
    text = CONFIG.replace("sigma = 2.5e-5", "sigma = 2.5e-5\ntemperature_k = 292.15")
    result = fit(configured(text, data))
    assert result.coefficients["C"] == pytest.approx(TRUTH["C"], rel=1e-6, abs=0)
    with pytest.raises(DataError, match="states its own temperature"):
        fit(configured(text))


def test_without_a_relation_the_data_must_be_at_one_temperature(configured, template):
    start = CONFIG.index("[temperature]")
    text = CONFIG[:start] + CONFIG[CONFIG.index("[[fitted]]") :]
    with pytest.raises(DataError, match=r"at 293.15 K, not 292.15 K"):
        fit(configured(text))
    # The ultraviolet set alone is at the fit's temperature.
    one = text[: text.index("[[fitted]]")] + '[[fitted]]\nkey = "synthetic/ultraviolet"'
    result = fit(configured(one + "\nsigma = 1e-6\n"))
    assert result.temperature_factor == 1
    assert result.covariance.shape == (4, 4)
    assert result.held_out == ()
    assert "synthetic_1999" not in json.loads(dumps(result))["sources"]


def test_the_stored_record_rebuilds_the_model(configured, tmp_path):
    result = fit(configured())
    record = json.loads(dumps(result))
    text = (tmp_path / "MgF2_e.toml").read_bytes()
    assert record["config_sha256"] == hashlib.sha256(text).hexdigest()
    assert record["parameters"] == [
        *("A", "B", "C", "D"),
        "scale synthetic/infrared",
        "scale synthetic/ultraviolet",
        "temperature_factor",
    ]
    assert record["held_out"][0]["passes"] is True
    model = from_record(record)
    assert dict(model.coefficients) == dict(result.coefficients)
    assert np.array_equal(model.covariance, result.covariance[:4, :4])
    assert model.identity.sources == ("dodge_1984", "synthetic", "synthetic_1999")
    assert model.temperature == T0
    assert model.wavelength_range == pytest.approx((220e-9, 2e-6), rel=1e-15, abs=0)


def test_a_declared_status_reaches_the_model(configured):
    text = 'status = "provisional"\nstatus_reason = "a check fails"\n' + CONFIG
    model = from_record(json.loads(dumps(fit(configured(text)))))
    assert (model.status, model.status_reason) == ("provisional", "a check fails")


@pytest.mark.parametrize(
    ("old", "new", "message"),
    [
        ('description = "synthetic"', "shape = 1", "unknown keys .*shape"),
        ("infrared_pole_um2", "pole = 1.0\ninfrared_pole_um2", "unknown keys .*pole"),
        ("zero_k = ", "extra = 1.0\nzero_k = ", "unknown keys .*extra"),
        ("scale_sigma = 5e-4", "offset = 1.0", "unknown keys .*offset"),
        ("synthetic/check", "synthetic/none", "unknown dataset synthetic/none"),
        (
            "sigma = 5e-6\n",
            'sigma = 5e-6\nminus = "synthetic/none"\n',
            "unknown dataset synthetic/none",
        ),
        ("dodge_1984/sellmeier_o", "dodge_1984/none", "no solid formula"),
        ("synthetic/ultraviolet", "synthetic/infrared", "fitted twice"),
        (", D = 1e-3 }", " }", "start needs A, B, C and D"),
        ("[[220.0, 2000.0, 1e-6]]", "[[220.0, 900.0, 1e-6]]", "floor does not cover"),
        (
            "[[220.0, 2000.0, 1e-6]]",
            "[[220.0, 300.0, 1e-5], [400.0, 2000.0, 1e-6]]",
            "floor does not cover",
        ),
    ],
)
def test_malformed_configurations_are_refused(configured, old, new, message):
    with pytest.raises(DataError, match=message):
        configured(CONFIG.replace(old, new, 1))


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"sigma": None}, "without an uncertainty"),
        ({"exclude": {"r99": "?"}}, "no row r99"),
        ({"key": "dodge_1984/n_o_19C"}, "is a refractive_index"),
        ({"key": "synthetic/calcite"}, "of CaCO3, not MgF2"),
        ({"key": "synthetic/check", "minus": "dodge_1984/n_o_19C"}, "two indices"),
        (
            {"key": "dodge_1984/n_o_19C", "minus": "dodge_1984/n_o_19C"},
            "axes o and o",
        ),
        (
            {"key": "synthetic/n_e", "minus": "dodge_1984/n_o_19C"},
            "not one series",
        ),
        ({"range_nm": (5000.0, 6000.0)}, "no points"),
    ],
)
def test_unusable_datasets_are_refused(configured, template, changes, message):
    index = next(d for d in datasets("MgF2") if d.key == "dodge_1984/n_e_19C")
    parameters = {"axes": ["e", "o"], "index_medium": "vacuum", "temperature_k": T0}
    extra = [
        dataclasses.replace(
            template,
            source="synthetic",
            id="calcite",
            material="CaCO3",
            parameters=parameters,
        ),
        dataclasses.replace(
            index,
            source="synthetic",
            id="n_e",
            parameters=dict(index.parameters) | {"temperature_k": 300.0},
        ),
    ]
    config = configured(data=[*synthetic(template), *extra])
    options = dataclasses.replace(config.held_out[0], **changes)
    with pytest.raises(DataError, match=message):
        fit(dataclasses.replace(config, held_out=(options,)))


def test_the_tool_stores_a_named_configuration(
    configured, tmp_path, monkeypatch, capsys
):
    configured()
    monkeypatch.setattr(pair_fitting, "PAIR_DIRECTORY", tmp_path)
    path = Path(__file__).parents[2] / "tools" / "fit" / "run_pair.py"
    tool = runpy.run_path(str(path))
    monkeypatch.setitem(tool["main"].__globals__, "STORED_DIRECTORY", tmp_path / "out")
    tool["main"]("MgF2_e")
    record = json.loads((tmp_path / "out" / "MgF2_e.json").read_text(encoding="utf-8"))
    assert from_record(record).name == "fit/MgF2_e"
    printed = capsys.readouterr().out
    assert "synthetic/check" in printed
    assert "passes" in printed


def test_every_curated_pair_is_current():
    # None is stored before Phase 3; each one must match its configuration.
    for path in pair_fitting.PAIR_DIRECTORY.glob("*.toml"):
        stored = pair_fitting.STORED_DIRECTORY / f"{path.stem}.json"
        record = json.loads(stored.read_text(encoding="utf-8"))
        assert record["config_sha256"] == load_config(path.stem).digest
        assert tomllib.loads(path.read_text(encoding="utf-8"))["material"]
