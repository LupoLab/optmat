# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Crystal frames and bundles, on synthetic tensors: no coefficient here is curated."""

import dataclasses
import pickle
import subprocess
import sys

import numpy as np
import pytest

from optmat.exceptions import ArgumentError, DataError, ModelRangeWarning
from optmat.solid import point_groups
from optmat.solid.crystal import CrystalBundle, CrystalFrame, Sense
from optmat.solid.models.formulas import FormulaModel
from optmat.solid.models.registry import default_model, model
from optmat.solid.quadratic import Coefficient, QuadraticTensor

HALF_Z = Sense("180 deg about Z", "d22", "+Y is where d22 > 0")
HALF_Y = Sense("180 deg about Y", "d31", "+Z is where d31 > 0")
MM2_SENSES = (
    Sense("180 deg about X", "d32", "+Z is where d32 > 0"),
    Sense("90 deg about Z", "physical", "X is along a", "a source"),
)


def pm(value):
    return value / 1e-12


FIXING = {"BBO": {"d22", "d31"}, "LBO": {"d32"}}
"""The coefficients whose signs settle the senses of the frames below."""


def tensor(material, group, **values):
    return QuadraticTensor(
        material,
        f"quadratic/{material}",
        group,
        tuple(
            Coefficient(
                name,
                "value",
                v * 1e-12,
                sign="convention" if name in FIXING[material] else "measured",
                uncertainty=0.0,
                source="synthetic/test",
                wavelengths=(1064e-9,),
            )
            for name, v in values.items()
        ),
    )


BBO = tensor("BBO", "3m", d22=2.0, d31=0.04, d33=0.05, d15=0.03)
LBO = tensor("LBO", "mm2", d31=0.7, d32=0.8, d33=0.05, d15=0.6, d24=0.9)


def bbo_frame(**changes):
    fields = {
        "material": "BBO",
        "point_group": "3m",
        "axis_names": ("o", "o", "e"),
        "setting": ("+x", "+y", "+z"),
        "senses": (HALF_Z, HALF_Y),
    }
    return CrystalFrame(**(fields | changes))


def lbo_frame(**changes):
    # OEP 9, section 4.5: X, Y, Z = a, b, c; dielectric x = +a, y = +c, z = -b.
    fields = {
        "material": "LBO",
        "point_group": "mm2",
        "axis_names": ("x", "y", "z"),
        "setting": ("+x", "-z", "+y"),
        "senses": MM2_SENSES,
        "crystallographic": ("+a", "+c", "-b"),
    }
    return CrystalFrame(**(fields | changes))


def bbo_models():
    o, e = default_model("BBO", "o"), default_model("BBO", "e")
    return (o, o, e)


def bundle(**changes):
    fields = {
        "frame": bbo_frame(),
        "axis_models": bbo_models(),
        "data": BBO,
        "rule": "permutation_mean",
        "temperature": 293.15,
    }
    return CrystalBundle.from_parts(**(fields | changes))


def lbo_models():
    terms = {"B": (1.4,), "C": (0.01,)}
    return tuple(
        dataclasses.replace(
            FormulaModel.sellmeier("LBO", terms, (300e-9, 2e-6), name=f"user/{a}"),
            axis=a,
        )
        for a in "xyz"
    )


# The frame.


def test_the_columns_of_the_frames_map_are_the_settings_axes():
    rotation = lbo_frame().setting_to_dielectric
    # Z, the polar axis, lies along the dielectric +y.
    np.testing.assert_array_equal(rotation @ [0, 0, 1], [0, 1, 0])
    np.testing.assert_array_equal(rotation @ [0, 1, 0], [0, 0, -1])
    np.testing.assert_array_equal(bbo_frame().setting_to_dielectric, np.eye(3))


@pytest.mark.parametrize(
    ("make", "changes", "message"),
    [
        (bbo_frame, {"axis_names": ("o", "e", "e")}, "ordinary, ordinary, extra"),
        (bbo_frame, {"axis_names": ("o", "o", "o")}, "ordinary, ordinary, extra"),
        (bbo_frame, {"axis_names": ("e", "e", "o")}, "ordinary, ordinary, extra"),
        (bbo_frame, {"axis_names": ("x", "x", "z")}, "ordinary, ordinary, extra"),
        (bbo_frame, {"setting": ("+x", "-z", "+y")}, "optic axis"),
        (bbo_frame, {"setting": ("-x", "-y", "+z")}, "optic axis"),
        (bbo_frame, {"senses": (HALF_Z,)}, "180 deg about Y"),
        (bbo_frame, {"senses": (HALF_Z, HALF_Y, MM2_SENSES[0])}, "180 deg about X"),
        (lbo_frame, {"axis_names": ("x", "x", "z")}, "three different"),
        (lbo_frame, {"setting": ("+x", "+z", "+y")}, "left-handed"),
        (lbo_frame, {"setting": ("+a", "-c", "+b")}, "signed axis"),
        (lbo_frame, {"crystallographic": ("+a", "+c", "+b")}, "left-handed"),
        (lbo_frame, {"crystallographic": ("+x", "+y", "+z")}, "signed axis"),
        (bbo_frame, {"axis_names": ("o", "e")}, "three axis names"),
    ],
)
def test_a_frame_that_does_not_fit_the_crystal_is_refused(make, changes, message):
    with pytest.raises(DataError, match=message):
        make(**changes)


def test_a_cubic_crystal_has_one_axis_model():
    fields = {
        "point_group": "-43m",
        "senses": (Sense("90 deg about Z", "d14", "d14 > 0"),),
    }
    assert bbo_frame(axis_names=("", "", ""), **fields).point_group == "-43m"
    with pytest.raises(DataError, match="one model for all three"):
        bbo_frame(axis_names=("o", "o", "e"), **fields)


@pytest.mark.parametrize("group", ["1", "2", "m"])
def test_a_monoclinic_or_triclinic_crystal_is_refused(group):
    with pytest.raises(ArgumentError, match="not fixed by its symmetry"):
        bbo_frame(point_group=group, senses=())


@pytest.mark.parametrize(
    ("sense", "message"),
    [
        (Sense("180 deg about Z", "d31", "x"), "does not reverse d31"),
        (Sense("180 deg about Z", "d11", "x"), "does not reverse d11"),
        (Sense("180 deg about Z", "physical", "x"), "needs a source"),
        (Sense("180 deg about Z", "d22", ""), "needs a statement"),
    ],
)
def test_a_sense_that_fixes_nothing_is_refused(sense, message):
    with pytest.raises(DataError, match=message):
        bbo_frame(senses=(sense, HALF_Y))


# The bundle.


def test_lbos_polar_axis_becomes_the_dielectric_y():
    frame = lbo_frame()
    crystal = CrystalBundle.from_parts(
        frame, lbo_models(), LBO, "permutation_mean", 293.0
    )
    d = pm(crystal.dielectric_d("data"))
    # OEP 9, section 4.5, with the dielectric component on the left. The transposed
    # map gives an equally invariant tensor with every sign reversed.
    expected = {
        (1, 0): 0.7,  # d21 = d31
        (1, 2): 0.8,  # d23 = d32
        (1, 1): 0.05,  # d22 = d33
        (0, 5): 0.6,  # d16 = d15
        (2, 3): 0.9,  # d34 = d24
    }
    full = np.zeros((3, 6))
    for index, number in expected.items():
        full[index] = number
    np.testing.assert_allclose(d, full, rtol=0, atol=1e-12)

    rotation = frame.setting_to_dielectric
    tensor_ = pm(crystal.dielectric_chi2("data"))
    for element in point_groups.elements("mm2"):
        rotated = rotation @ element @ rotation.T
        np.testing.assert_allclose(
            point_groups.transform(tensor_, rotated), tensor_, rtol=0, atol=1e-12
        )


def test_the_conservative_tensor_and_its_departure():
    crystal = bundle()
    assert pm(crystal.conservative.d[2, 0]) == pytest.approx(0.1 / 3, abs=1e-12)
    assert crystal.conservative.rule == "permutation_mean"
    np.testing.assert_allclose(
        pm(crystal.departure),
        pm(BBO.d) - pm(crystal.conservative.d),
        rtol=0,
        atol=1e-12,
    )
    assert pm(crystal.departure[2, 0]) == pytest.approx(0.02 / 3, abs=1e-12)
    np.testing.assert_allclose(
        pm(crystal.dielectric_d("conservative")),
        pm(crystal.conservative.d),
        rtol=0,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        pm(crystal.dielectric_chi2("data")), pm(BBO.chi2), rtol=0, atol=1e-12
    )
    with pytest.raises(ArgumentError, match="'data' or 'conservative'"):
        crystal.dielectric_d("kleinman")


def test_a_shared_axis_is_one_object_also_after_an_override_and_a_pickle():
    o, _, e = bbo_models()
    twin = dataclasses.replace(o)  # an equal digest, another object
    original = bundle(axis_models=(o, twin, e))
    changed = original.with_parameters(axis_models=(twin, o, e))
    for crystal in (original, changed, pickle.loads(pickle.dumps(original))):
        assert crystal.axis_models[0] is crystal.axis_models[1]
    assert changed.identity.base == original.identity.digest


def test_an_override_records_the_parts_own_digest():
    original = bundle()
    other = BBO.with_parameters(
        coefficients=tensor(
            "BBO", "3m", d22=2.5, d31=0.04, d33=0.05, d15=0.03
        ).coefficients
    )
    changed = original.with_parameters(data=other)
    assert changed.status == "user"
    assert changed.modified == (("data", other.identity.digest),)
    assert pm(changed.conservative.d[1, 1]) == pytest.approx(2.5, abs=1e-12)
    o, _, e = bbo_models()
    narrow = o.with_parameters(intervals=((300e-9, 1e-6),))
    models = original.with_parameters(axis_models=(narrow, narrow, e))
    digests = [m.identity.digest for m in (narrow, narrow, e)]
    assert models.modified == (("axis_models", ", ".join(digests)),)


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"data": tensor("BBO", "6mm", d31=0.1, d33=0.1, d15=0.1)}, "point group"),
        ({"data": dataclasses.replace(BBO, material="LBO")}, "is for LBO"),
        ({"axis_models": bbo_models()[::-1]}, "needs a BBO model of axis 'o'"),
        ({"axis_models": lbo_models()}, "needs a BBO model"),
        ({"axis_models": bbo_models()[1:]}, "three axis models"),
        ({"rule": "mean"}, "unknown Kleinman rule"),
        ({"rule": "preferred:d31,d32"}, "user/BBO: .*no coefficient d32"),
        ({"temperature": 0.0}, "temperature"),
        (
            {"data": tensor("BBO", "3m", d22=-2.0, d31=0.04, d33=0.05, d15=0.03)},
            "d22 fixes the sense",
        ),
    ],
)
def test_parts_that_do_not_belong_together_are_refused(changes, message):
    with pytest.raises((DataError, ArgumentError), match=message):
        bundle(**changes)


def test_a_sense_needs_the_convention_as_its_sign():
    d22 = dataclasses.replace(BBO.coefficients[0], sign="measured")
    data = dataclasses.replace(BBO, coefficients=(d22, *BBO.coefficients[1:]))
    with pytest.raises(DataError, match="d22 fixes the sense"):
        bundle(data=data)


def test_only_a_sign_that_fixes_a_sense_is_a_convention():
    d33 = dataclasses.replace(BBO.coefficients[2], sign="convention")
    message = "d33 fixes no sense of the frame"
    with pytest.raises(DataError, match=message):
        bundle(data=_with("d33", d33))
    with pytest.raises(DataError, match=message):
        bundle().with_parameters(data=_with("d33", d33))
    # A sense that a physical property settles makes no sign a convention.
    d32 = Sense("180 deg about X", "physical", "+Z is polar", "a source")
    frame = lbo_frame(senses=(d32, MM2_SENSES[1]))
    with pytest.raises(DataError, match="d32 fixes no sense"):
        bundle(frame=frame, data=LBO, axis_models=lbo_models())


def test_a_derived_tensor_keeps_the_status_of_its_signs():
    # Kleinman symmetry ties d15 to d31, whose sign is the convention.
    derived = BBO.kleinman("permutation_mean")
    assert {c.component: c.sign for c in derived.coefficients}["d15"] == "convention"
    assert bundle(data=derived).data is derived


def test_a_rule_passes_on_only_the_signs_it_joins():
    # Kleinman symmetry joins d15 to d31; it leaves d33, whose sign settles nothing.
    d33 = dataclasses.replace(BBO.coefficients[2], sign="convention")
    derived = _with("d33", d33).kleinman("permutation_mean")
    with pytest.raises(DataError, match="BBO: d33 fixes no sense of the frame"):
        bundle(data=derived)


def _unlabelled(axis_model):
    return dataclasses.replace(axis_model, axis="")


def test_axes_of_different_names_never_share_a_model_object():
    x, _, z = lbo_models()
    one = _unlabelled(x)
    with pytest.raises(DataError, match="'x' and 'y' share one model object"):
        bundle(frame=lbo_frame(), data=LBO, axis_models=(one, one, z))
    # Equal but separate objects are the biaxial crystal that the frame declares.
    apart = bundle(
        frame=lbo_frame(), data=LBO, axis_models=(one, dataclasses.replace(one), z)
    )
    assert len({id(m) for m in apart.axis_models}) == 3
    with pytest.raises(DataError, match="'x' and 'y' share one model object"):
        apart.with_parameters(axis_models=(one, one, z))


def test_ordinary_and_extraordinary_never_share_a_model_object():
    terms = {"B": (1.4,), "C": (0.01,)}
    one = FormulaModel.sellmeier("BBO", terms, (300e-9, 2e-6), name="user/n")
    with pytest.raises(DataError, match="'o' and 'e' share one model object"):
        bundle(axis_models=(one, one, one))
    # The two ordinary axes always share theirs, also when given as two objects.
    twin = dataclasses.replace(one)
    built = bundle(axis_models=(one, twin, dataclasses.replace(one)))
    assert built.axis_models[0] is built.axis_models[1]
    assert built.axis_models[2] is not built.axis_models[0]


def _with(name, coefficient):
    kept = (coefficient if c.component == name else c for c in BBO.coefficients)
    return dataclasses.replace(BBO, coefficients=tuple(kept))


def test_a_sense_is_not_fixed_through_a_tied_component():
    # d21 = -d22 in 3m: a positive d21 would put d22 > 0 along -Y.
    d21 = dataclasses.replace(BBO.coefficients[0], component="d21")
    with pytest.raises(DataError, match=r"d22 fixes the sense.*must name it"):
        bundle(data=_with("d22", d21))


def test_a_neglected_coefficient_fixes_no_sense():
    d31 = Coefficient("d31", "neglected", reason="small", register="TC-1")
    with pytest.raises(DataError, match=r"d31 fixes the sense.*cannot be neglected"):
        bundle(data=_with("d31", d31))


def test_two_different_models_of_one_axis_are_refused():
    o, _, e = bbo_models()
    other = o.with_parameters(intervals=((300e-9, 1e-6),))
    with pytest.raises(DataError, match="two models of axis 'o'"):
        bundle(axis_models=(o, other, e))


def test_a_model_that_names_no_axis_serves_any():
    o, _, e = bbo_models()
    plain = dataclasses.replace(o, axis="")
    assert bundle(axis_models=(plain, plain, e)).axis_models[0] is plain


def test_every_part_enters_the_digest():
    o, _, e = bbo_models()
    narrow = o.with_parameters(intervals=((300e-9, 1e-6),))
    bundles = [
        bundle(),
        bundle(axis_models=(narrow, narrow, e)),
        bundle(data=tensor("BBO", "3m", d22=2.1, d31=0.04, d33=0.05, d15=0.03)),
        bundle(frame=bbo_frame(crystallographic_note="another cell")),
        bundle(
            frame=bbo_frame(senses=(HALF_Z, Sense("180 deg about Y", "d31", "d31 > 0")))
        ),
    ]
    # A caller's own model states no temperature, so the bundle's is the only one.
    terms = {"B": (1.4,), "C": (0.01,)}
    n = FormulaModel.sellmeier("BBO", terms, (300e-9, 2e-6), name="user/n")
    own = (n, n, dataclasses.replace(n))
    bundles += [bundle(axis_models=own, temperature=t) for t in (293.15, 300.0)]
    assert len({b.identity.digest for b in bundles}) == len(bundles)
    assert bundle().identity.sources == ("tamosauskas_2018",)
    assert bundle().identity.name == "user/BBO"
    # The conservative rule is a part too, though only one exists today.
    assert bundle().identity_record()["fields"]["rule"] == "permutation_mean"


REBUILD = """
from optmat.solid.crystal import CrystalBundle, CrystalFrame, Sense
from optmat.solid.models.registry import default_model
from optmat.solid.quadratic import Coefficient, QuadraticTensor

names = {"d22": "convention", "d31": "convention", "d33": "measured", "d15": "measured"}
frame = CrystalFrame(
    "BBO", "3m", ("o", "o", "e"), ("+x", "+y", "+z"),
    (Sense("180 deg about Z", "d22", "d22 > 0"),
     Sense("180 deg about Y", "d31", "d31 > 0")),
)
data = QuadraticTensor("BBO", "t", "3m", tuple(
    Coefficient(n, "value", 1e-12, sign=sign, source="synthetic/test")
    for n, sign in names.items()))
o, e = default_model("BBO", "o"), default_model("BBO", "e")
digest = CrystalBundle.from_parts(
    frame, (o, o, e), data, "permutation_mean", 293.15).identity.digest
"""


def test_the_digest_is_the_same_in_another_process():
    # A pickle carries the cached identity, so a round trip would only copy the text.
    here = {}
    exec(REBUILD, here)
    there = subprocess.run(
        [sys.executable, "-c", f"{REBUILD}\nprint(digest)"],
        capture_output=True,
        check=True,
        text=True,
    )
    assert there.stdout.strip() == here["digest"]


@pytest.mark.parametrize("shape", [(), (2,), (2, 3)])
def test_the_principal_permittivity(shape):
    wavelength = np.full(shape, 800e-9)
    eps = bundle().principal_permittivity(wavelength)
    o, _, e = bbo_models()
    assert eps.shape == (*shape, 3)
    np.testing.assert_array_equal(eps[..., 1], o.permittivity(wavelength))
    np.testing.assert_array_equal(eps[..., 2], e.permittivity(wavelength))


def test_the_permittivity_warns_out_of_range():
    with pytest.warns(ModelRangeWarning):
        bundle().principal_permittivity(10e-6)


def test_a_shared_model_is_evaluated_once(monkeypatch):
    calls = []
    permittivity = type(bbo_models()[0]).permittivity

    def counted(self, wavelength):
        calls.append(self.name)
        return permittivity(self, wavelength)

    monkeypatch.setattr(type(bbo_models()[0]), "permittivity", counted)
    crystal = bundle()
    crystal.principal_permittivity(800e-9)
    assert calls == [crystal.axis_models[0].name, crystal.axis_models[2].name]


def test_an_integer_temperature_is_the_same_crystal():
    # A caller's own formula states no temperature, so any is accepted.
    terms = {"B": (1.4,), "C": (0.01,)}
    n = FormulaModel.sellmeier("BBO", terms, (300e-9, 2e-6), name="user/n")
    own = (n, n, dataclasses.replace(n))
    whole, real = (bundle(axis_models=own, temperature=t) for t in (293, 293.0))
    assert isinstance(whole.temperature, float)
    assert whole.identity.digest == real.identity.digest


def test_a_bundle_stays_at_its_models_temperature():
    crystal = bundle()
    assert crystal.at_temperature(293.15) is crystal
    with pytest.raises(DataError, match="no temperature dependence"):
        crystal.at_temperature(300)
    assert crystal.validity.temperature_range == (293.15, 293.15)
    assert crystal.validity.wavelength_intervals == bbo_models()[0].intervals


def test_a_fixed_formula_holds_only_at_the_temperature_of_its_source():
    # The Sellmeier formulas of BBO state 293.15 K and have no temperature dependence.
    with pytest.raises(DataError, match=r"sellmeier_o is at 293\.15 K.*400"):
        bundle(temperature=400.0)
    o, _, e = bbo_models()
    narrow = o.with_parameters(intervals=((300e-9, 1e-6),))
    with pytest.raises(DataError, match=r"is at 293\.15 K"):
        bundle(axis_models=(narrow, narrow, e), temperature=400.0)


def _thermal(axis, intervals):
    warm = model("leviton_2008/sellmeier")
    assert isinstance(warm, FormulaModel)
    moved = dataclasses.replace(warm, material="BBO", axis=axis, temperature=280.0)
    return moved.with_parameters(intervals=intervals)


def test_a_bundle_moves_with_models_that_depend_on_temperature():
    o = _thermal("o", ((400e-9, 1e-6), (1.2e-6, 2e-6)))
    e = _thermal("e", ((500e-9, 1.5e-6),))
    # Neither range contains the other, so each bound comes from another axis.
    o = dataclasses.replace(o, temperature_range=(100.0, 295.0))
    e = dataclasses.replace(e, temperature_range=(150.0, 310.0))
    crystal = bundle(axis_models=(o, o, e), temperature=280.0)
    warm = crystal.at_temperature(290.0)
    assert warm.temperature == 290.0
    assert warm.axis_models[0] is warm.axis_models[1]
    third = warm.axis_models[2]
    assert isinstance(third, FormulaModel) and third.temperature == 290.0
    assert warm.identity.digest != crystal.identity.digest
    # Where both axes are qualified, and the temperatures both sources support.
    assert crystal.validity.wavelength_intervals == ((500e-9, 1e-6), (1.2e-6, 1.5e-6))
    assert crystal.validity.temperature_range == (150.0, 295.0)
    with pytest.raises(DataError, match="is at 280"):
        bundle(axis_models=(o, o, e), temperature=290.0)


def test_a_model_without_a_temperature_method_cannot_move():
    # A tabulated metal, relabelled: its class has no at_temperature at all.
    table = dataclasses.replace(default_model("Au"), material="BBO")
    crystal = bundle(
        axis_models=(table, table, dataclasses.replace(table)), temperature=293.0
    )
    assert crystal.validity.temperature_range == (293.0, 293.0)
    with pytest.raises(DataError, match="no temperature dependence"):
        crystal.at_temperature(300.0)


def test_the_source_line_ends_with_the_digest():
    crystal = bundle()
    line = crystal.source("conservative")
    assert line.endswith(f"optmat crystal_bundle {crystal.identity.digest}")
    assert "\n" not in line
    assert "synthetic/test" in line
    assert "1064 nm" in line
    assert "permutation_mean" in line
    assert "d22 convention" in line
    assert crystal.source("data") != line
    changed = crystal.with_parameters(data=BBO)
    assert changed.source("data").endswith(changed.identity.digest)


def test_the_source_line_cites_curated_records_and_says_what_is_missing():
    d22 = dataclasses.replace(BBO.coefficients[0], source="tamosauskas_2018/x")
    d33 = Coefficient("d33", "unavailable", reason="none")
    data = dataclasses.replace(
        BBO, coefficients=(d22, BBO.coefficients[1], d33, BBO.coefficients[3])
    )
    line = bundle(data=data).source("data")
    assert "Tamo" in line
    assert "d33 unavailable" in line
