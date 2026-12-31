# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The quadratic tensor on synthetic coefficients: no number here is curated data."""

import dataclasses
import itertools
import math
from typing import Any

import numpy as np
import pytest

from optmat.constants import EPS0
from optmat.exceptions import ArgumentError, DataError, OptmatError
from optmat.solid import point_groups
from optmat.solid.quadratic import (
    KLEINMAN_RULES,
    Coefficient,
    QuadraticTensor,
    component_index,
    tensor_status,
)

# Coefficients are compared in pm/V, where they are of order 0.01 to 1. In m/V they are
# below pytest.approx's default absolute tolerance (1e-12), and any test would pass.


def close(expected):
    """Match to rounding, in pm/V."""
    return pytest.approx(expected, rel=1e-12, abs=1e-12)


def pm(value):
    return value / 1e-12


def value(component, pm_per_v, sign="measured", **fields):
    given: dict[str, Any] = {"source": "synthetic/test", "uncertainty": 0.0}
    if sign == "chosen":
        given |= {"reason": "a choice", "register": "TC-1"}
    given |= fields
    return Coefficient(component, "value", pm_per_v * 1e-12, sign=sign, **given)


def neglected(component):
    return Coefficient(component, "neglected", reason="small", register="TC-1")


def unavailable(component):
    return Coefficient(component, "unavailable", reason="none", register="TC-1")


def trigonal(**changes):
    coefficients = {
        "d22": value("d22", 2.0),
        "d31": value("d31", -0.04),
        "d33": value("d33", 0.05),
        "d15": value("d15", -0.03),
    } | changes
    return QuadraticTensor(
        "BBO", "quadratic/demo", "3m", tuple(coefficients.values()), status="validated"
    )


def test_component_names():
    assert component_index("d22") == (1, 1)
    assert component_index("d15") == (0, 4)
    for name in ("d41", "d17", "22", "chi22", "d222"):
        with pytest.raises(ArgumentError, match="not a contracted component"):
            component_index(name)


def test_four_coefficients_give_the_whole_3m_tensor():
    expected = [
        [0, 0, 0, 0, -0.03, -2.0],
        [-2.0, 2.0, 0, -0.03, 0, 0],
        [-0.04, -0.04, 0.05, 0, 0, 0],
    ]
    np.testing.assert_allclose(pm(trigonal().d), expected, rtol=0, atol=1e-12)
    np.testing.assert_array_equal(
        trigonal().states != "forbidden", point_groups.allowed("3m")
    )
    assert np.all(trigonal().d[~point_groups.allowed("3m")] == 0)


def test_chi2_is_twice_d():
    # A field along Y in 3m: P_Y = 2 eps0 d22 E^2 (OEP 9, section 8), with d22 = 2 pm/V,
    # and P_Z = 2 eps0 d32 E^2, with d32 = d31 = -0.04 pm/V.
    field = np.array([0.0, 1e8, 0.0])  # V/m
    p = EPS0 * np.einsum("ijk,j,k->i", trigonal().chi2, field, field)
    assert p[1] == pytest.approx(2 * EPS0 * 2e-12 * 1e16, rel=1e-12, abs=0)
    assert p[2] == pytest.approx(2 * EPS0 * -0.04e-12 * 1e16, rel=1e-12, abs=0)
    assert p[0] == 0


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"d22": value("d11", 2.0)}, "d11 is forbidden"),
        ({"d15": value("d21", 0.1)}, "do not determine"),  # d21 is -d22
        ({"d15": value("d22", 0.1)}, "named twice"),
    ],
)
def test_coefficients_that_do_not_fit_the_group_are_refused(changes, message):
    with pytest.raises(DataError, match=message):
        trigonal(**changes)


@pytest.mark.parametrize(
    ("fields", "message"),
    [
        ({"state": "guessed"}, "unknown state"),
        ({"sign": "likely"}, "unknown sign"),
        ({"source": ""}, "needs a source"),
        ({"value": math.nan}, "finite"),
        ({"uncertainty": -1e-13}, "uncertainty"),
        ({"state": "neglected"}, "no value"),
        ({"state": "neglected", "value": 0.0}, "needs a reason"),
        ({"state": "unavailable", "value": 0.0}, "needs a reason"),
        ({"sign": "chosen"}, "needs a reason"),
    ],
)
def test_a_malformed_coefficient_is_refused(fields, message):
    good = {"state": "value", "value": 1e-12, "sign": "measured", "source": "a/b"}
    with pytest.raises(DataError, match=f"d22.*{message}"):
        Coefficient("d22", **(good | fields))


def test_the_states_stay_distinct():
    tensor = trigonal(d33=unavailable("d33"), d15=neglected("d15"))
    assert tensor.states[2, 2] == "unavailable"
    assert tensor.states[0, 4] == tensor.states[1, 3] == "neglected"
    assert tensor.states[1, 1] == tensor.states[0, 5] == "value"
    assert tensor.states[0, 0] == "forbidden"
    assert trigonal(d15=neglected("d15")).d[0, 4] == 0


@pytest.mark.parametrize("get", ["d", "chi2", "kleinman"])
def test_a_missing_value_or_sign_gives_no_numbers(get):
    def numbers(tensor):
        found = getattr(tensor, get)
        return found(KLEINMAN_RULES[0]) if callable(found) else found

    with pytest.raises(DataError, match="no value is curated for d33"):
        numbers(trigonal(d33=unavailable("d33")))
    with pytest.raises(DataError, match="sign of d33"):
        numbers(trigonal(d33=value("d33", 0.05, "unknown")))


def test_the_kleinman_form_is_fully_symmetric():
    derived = trigonal().kleinman("permutation_mean")
    full = pm(point_groups.expand(derived.d))
    for order in itertools.permutations(range(3)):
        np.testing.assert_allclose(np.transpose(full, order), full, rtol=0, atol=1e-12)
    assert derived.rule == "permutation_mean"
    assert derived.identity.name == "quadratic/demo/permutation_mean"
    assert trigonal().rule == ""


def test_the_permutation_mean_weights_d15_twice():
    data = trigonal(d31=value("d31", 0.0396), d15=value("d15", 0.0264))
    derived = data.kleinman("permutation_mean")
    # (2 x 0.0264 + 0.0396) / 3 pm/V (OEP 9, 4.4)
    assert pm(derived.d[2, 0]) == close(0.0308)
    assert pm(derived.d[0, 4]) == close(0.0308)
    assert pm(derived.d[1, 1]) == close(2.0)


def test_a_neglected_coefficient_joins_the_mean():
    data = trigonal(d31=value("d31", 0.03), d15=neglected("d15"))
    derived = data.kleinman("permutation_mean")
    assert pm(derived.d[2, 0]) == close(0.01)
    assert pm(derived.d[0, 4]) == close(0.01)
    assert derived.states[0, 4] == "value"
    alone = trigonal(d33=neglected("d33")).kleinman("permutation_mean")
    assert alone.states[2, 2] == "neglected"


def test_a_neglected_coefficient_has_no_uncertainty_to_miss():
    d31 = value("d31", 0.03, uncertainty=0.003e-12)
    joined = trigonal(d31=d31, d15=neglected("d15")).kleinman("permutation_mean")
    # d31 enters with weight 1/3; the rule moved it by 0.02 pm/V.
    expected = math.hypot(0.003 / 3, 0.02)
    found = {c.component: pm(c.uncertainty) for c in joined.coefficients}
    assert found["d31"] == close(expected)
    assert found["d15"] == close(expected)


def test_a_convention_that_the_rule_reverses_gives_way_to_the_measured_sign():
    # d31 = d15 = (0.01 - 2 x 0.03) / 3 pm/V: d15's measured sign decides.
    data = trigonal(d31=value("d31", 0.01, "convention"), d15=value("d15", -0.03))
    joined = data.kleinman("permutation_mean")
    signs = {c.component: c.sign for c in joined.coefficients}
    assert signs["d31"] == signs["d15"] == "measured"


def test_a_coefficient_kleinman_symmetry_forbids_becomes_zero():
    # In 422, d14 = -d25 and d36 = 0: the mean over the permutations of xyz is zero.
    data = QuadraticTensor("X", "demo", "422", (value("d14", 1.5, uncertainty=0.0),))
    derived = data.kleinman("permutation_mean")
    assert np.all(derived.d == 0)
    assert pm(derived.coefficients[0].uncertainty) == close(1.5)


def test_joined_entries_share_one_uncertainty_and_the_least_trusted_sign():
    data = trigonal(
        d31=value("d31", 0.0396, "convention", uncertainty=0.003e-12),
        d15=value("d15", 0.0264, "chosen", uncertainty=0.0015e-12),
    )
    derived = {c.component: c for c in data.kleinman("permutation_mean").coefficients}
    # The linear sum (2 x 0.0015 + 0.003) / 3 = 0.002 with the larger departure,
    # 0.0396 - 0.0308 = 0.0088 pm/V, in quadrature.
    for name in ("d31", "d15"):
        assert derived[name].sign == "chosen"
        assert derived[name].register == "TC-1"
        assert pm(derived[name].uncertainty) == close(math.hypot(0.002, 0.0088))
    assert derived["d33"].sign == "measured"
    unstated = trigonal(d15=value("d15", 0.0264, uncertainty=math.nan))
    (d31,) = [
        c
        for c in unstated.kleinman("permutation_mean").coefficients
        if c.component == "d31"
    ]
    assert math.isnan(d31.uncertainty)


def test_joined_entries_keep_only_the_conditions_they_share():
    data = trigonal(
        d31=value("d31", 0.04, wavelengths=(1064e-9,), temperature=293.0),
        d15=value("d15", 0.03, wavelengths=(1064e-9,), temperature=300.0),
    )
    joined = data.kleinman("permutation_mean").coefficients[1]
    assert joined.component == "d31"
    assert joined.wavelengths == (1064e-9,)
    assert math.isnan(joined.temperature)
    assert joined.source == "synthetic/test"


def test_a_tensor_cannot_claim_an_unknown_rule():
    with pytest.raises(DataError, match="unknown Kleinman rule 'bogus'"):
        dataclasses.replace(trigonal(), rule="bogus")


def test_an_unknown_rule_is_refused():
    with pytest.raises(ArgumentError, match="unknown Kleinman rule 'mean'"):
        trigonal().kleinman("mean")


def test_the_status_of_a_tensor():
    assert tensor_status(trigonal().coefficients) == ("validated", "")
    assert tensor_status((neglected("d33"),)) == ("validated", "")
    status, reason = tensor_status(
        (
            value("d22", 2.0, uncertainty=math.nan),
            value("d31", 0.04, "chosen", register="TC-7"),
            unavailable("d33"),
        )
    )
    assert status == "provisional"
    assert "the uncertainty of d22 is not stated" in reason
    assert "the sign of d31 is chosen (TC-7)" in reason
    assert "no value is curated for d33 (TC-1)" in reason
    assert tensor_status((value("d22", 2.0, "unknown"),))[0] == "provisional"
    assert tensor_status((unavailable("d22"), unavailable("d31"))) == (
        "provisional",
        "no quadratic tensor is curated (TC-1)",
    )
    bare = Coefficient("d22", "unavailable", reason="none")
    assert tensor_status((bare,))[1] == "no quadratic tensor is curated"


def test_a_derived_tensor_takes_the_status_of_its_coefficients():
    data = trigonal(d15=value("d15", -0.03, "chosen"))
    derived = data.kleinman("permutation_mean")
    assert derived.status == "provisional"
    assert "d31" in derived.status_reason
    assert trigonal().kleinman("permutation_mean").status == "validated"


def test_with_parameters_gives_a_user_tensor_with_its_base():
    curated = trigonal()
    changed = curated.with_parameters(
        coefficients=(value("d22", 2.5), *curated.coefficients[1:])
    )
    assert changed.status == "user"
    assert changed.identity.base == curated.identity.digest
    assert pm(changed.d[1, 1]) == close(2.5)
    with pytest.raises(OptmatError, match="no input point_group"):
        curated.with_parameters(point_group="mm2")


def test_the_kleinman_form_of_a_user_tensor_is_a_user_tensor():
    curated = trigonal()
    changed = curated.with_parameters(coefficients=curated.coefficients)
    derived = changed.kleinman("permutation_mean")
    assert derived.status == "user"
    assert derived.identity.base == curated.identity.digest
    assert derived.modified == changed.modified


def test_an_override_of_a_derived_tensor_is_no_longer_derived():
    derived = trigonal().kleinman("permutation_mean")
    changed = derived.with_parameters(coefficients=trigonal().coefficients)
    assert changed.rule == ""


def test_an_integer_and_the_same_float_give_one_digest():
    fields = {"component": "d22", "state": "value", "source": "synthetic/test"}
    whole = Coefficient(
        **fields, value=1, uncertainty=0, wavelengths=(1, 2), temperature=293
    )
    decimal = Coefficient(
        **fields, value=1.0, uncertainty=0.0, wavelengths=(1.0, 2.0), temperature=293.0
    )
    assert whole == decimal
    digests = {trigonal(d22=c).identity.digest for c in (whole, decimal)}
    assert len(digests) == 1


def test_the_digest_changes_with_a_value_a_state_and_a_sign():
    tensors = [
        trigonal(),
        trigonal(d15=value("d15", -0.031)),
        trigonal(d15=neglected("d15")),
        trigonal(d15=value("d15", -0.03, "convention")),
        trigonal().kleinman("permutation_mean"),
    ]
    assert len({t.identity.digest for t in tensors}) == len(tensors)
    assert trigonal().identity.digest == trigonal().identity.digest
    assert trigonal().identity.sources == ()
    record = dataclasses.replace(trigonal().coefficients[0], source="shoji_1999/d22")
    assert trigonal(d22=record).identity.sources == ("shoji_1999",)
    assert set(trigonal().identity_record()["versions"]) >= {
        "optmat.solid.quadratic",
        "optmat.solid.point_groups",
    }


def orthorhombic(**changes):
    coefficients = {
        "d31": value("d31", -0.96, uncertainty=0.02e-12),
        "d32": value("d32", 1.04, "convention", uncertainty=0.07e-12),
        "d33": value("d33", 0.06, "chosen"),
        "d15": value("d15", -0.90, uncertainty=0.2e-12),
        "d24": value("d24", 0.98, "chosen", uncertainty=0.2e-12),
    } | changes
    return QuadraticTensor("LBO", "quadratic/demo", "mm2", tuple(coefficients.values()))


PREFERRED = "preferred:d31,d32"


def test_a_preferred_coefficient_gives_the_joined_one_its_value():
    derived = orthorhombic().kleinman(PREFERRED)
    c = {k.component: k for k in derived.coefficients}
    assert pm(c["d15"].value) == pm(c["d31"].value) == close(-0.96)
    assert pm(c["d24"].value) == pm(c["d32"].value) == close(1.04)
    assert pm(c["d33"].value) == close(0.06)
    # The convention is d32's own; d24's chosen sign does not enter.
    assert c["d32"].sign == c["d24"].sign == "convention"
    assert c["d31"].sign == c["d15"].sign == "measured"
    assert derived.rule == PREFERRED
    assert derived.identity.name == f"quadratic/demo/{PREFERRED}"


def test_the_preferred_form_is_fully_symmetric():
    chi2 = orthorhombic().kleinman(PREFERRED).chi2 / 1e-12
    for order in itertools.permutations(range(3)):
        # rounding of numbers of order one, in pm/V
        np.testing.assert_allclose(np.transpose(chi2, order), chi2, rtol=0, atol=1e-12)


def test_the_uncertainty_holds_the_change_made_to_the_other_coefficient():
    c = {k.component: k for k in orthorhombic().kleinman(PREFERRED).coefficients}
    # d31's own 0.02 with the 0.06 pm/V that d15 moves by; d15's own does not enter.
    expected = math.hypot(0.02, 0.06)
    assert pm(c["d31"].uncertainty) == pm(c["d15"].uncertainty) == close(expected)
    assert pm(c["d33"].uncertainty) == close(0.0)


def test_the_sources_are_those_of_the_preferred_coefficient():
    data = orthorhombic(
        d31=value("d31", -0.96, source="a/d31"), d15=value("d15", -0.9, source="b/d15")
    )
    c = {k.component: k for k in data.kleinman(PREFERRED).coefficients}
    assert c["d31"].source == c["d15"].source == "a/d31"


def test_joined_does_not_depend_on_the_rule():
    data = orthorhombic()
    assert data.joined("d15") == ("d31", "d15")
    assert data.kleinman(PREFERRED).joined("d15") == ("d31", "d15")


def test_a_forbidden_coefficient_stays_zero_under_a_preference():
    # Kleinman symmetry forbids d14 in 422; there is nothing to prefer.
    data = QuadraticTensor("demo", "quadratic/demo", "422", (value("d14", 0.3),))
    with pytest.raises(ArgumentError, match="d14 has nothing to be preferred to"):
        data.kleinman("preferred:d14")


def test_a_forbidden_coefficient_beside_a_preferred_pair():
    # Point group 4: d14 is forbidden by Kleinman symmetry, d31 and d15 are joined.
    names = {"d14": 0.3, "d15": 0.5, "d31": 0.4, "d33": 0.7}
    data = QuadraticTensor(
        "demo", "quadratic/demo", "4", tuple(value(n, v) for n, v in names.items())
    )
    derived = {k.component: k for k in data.kleinman("preferred:d31").coefficients}
    assert pm(derived["d14"].value) == close(0.0)
    assert pm(derived["d14"].uncertainty) == close(0.3)
    assert pm(derived["d15"].value) == close(0.4)
    assert pm(derived["d33"].value) == close(0.7)


@pytest.mark.parametrize(
    ("rule", "message"),
    [
        ("preferred", "unknown Kleinman rule"),
        ("preferred:", "unknown Kleinman rule"),
        ("preferred:d31,,d32", "unknown Kleinman rule"),
        ("preferred:d31,d32,", "unknown Kleinman rule"),
        ("preferred:,d31,d32", "unknown Kleinman rule"),
        ("preferred:d31", "one of d32, d24"),
        ("preferred:d31,d15", "one of d31, d15"),
        ("preferred:d32,d31", "in the tensor's order: preferred:d31,d32"),
        ("preferred:d31,d31,d32", "in the tensor's order"),
        ("preferred:d31,d32,d33", "d33 has nothing to be preferred to"),
        ("preferred:d31,d99", "no coefficient d99"),
        ("mean:d31,d32", "unknown Kleinman rule"),
    ],
)
def test_a_preference_that_does_not_suit_the_tensor_is_refused(rule, message):
    with pytest.raises(ArgumentError, match=message):
        orthorhombic().kleinman(rule)


def test_another_crystals_preference_is_refused():
    with pytest.raises(ArgumentError, match="no coefficient d32"):
        trigonal().kleinman(PREFERRED)


def test_a_neglected_coefficient_cannot_be_preferred():
    data = orthorhombic(d31=neglected("d31"))
    with pytest.raises(ArgumentError, match="d31 is neglected"):
        data.kleinman(PREFERRED)


def test_a_tensor_cannot_claim_a_rule_that_does_not_suit_it():
    data = orthorhombic()
    with pytest.raises(DataError, match="nothing to be preferred to"):
        dataclasses.replace(data, rule="preferred:d31,d32,d33")
