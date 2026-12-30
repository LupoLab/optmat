# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

import itertools

import numpy as np
import pytest

from optmat.exceptions import ArgumentError
from optmat.materials import CENTROSYMMETRIC_POINT_GROUPS
from optmat.materials import POINT_GROUPS as ALL_POINT_GROUPS
from optmat.solid.point_groups import (
    CONTRACTED,
    POINT_GROUPS,
    allowed,
    contract,
    elements,
    expand,
    invariant_projector,
    residual_freedom,
    transform,
)

# Rotation matrices and group averages of entries of order one: rounding only.
ATOL = 1e-12

# Boyd, Nonlinear Optics, Table 1.5.2 and Fig. 1.5.3: the number
# of independent elements of d_il.
COMPONENTS = {
    **{"1": 18, "2": 8, "m": 10, "222": 3, "mm2": 5, "4": 4, "-4": 4, "422": 1},
    **{"4mm": 3, "-42m": 2, "3": 6, "32": 2, "3m": 4, "6": 4, "-6": 2, "622": 1},
    **{"6mm": 3, "-6m2": 1, "23": 1, "-43m": 1},
}
FREE = [g for g in POINT_GROUPS if g not in {"1", "2", "m"}]


def _rz(degrees):
    c, s = np.cos(np.deg2rad(degrees)), np.sin(np.deg2rad(degrees))
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


def _invariant(group, seed=1):
    entries = np.random.default_rng(seed).normal(size=18)
    return expand((invariant_projector(group) @ entries).reshape(3, 6))


def _maps_onto_itself(group, rotation):
    """Whether ``R g R^T`` is an element for every element ``g``."""
    return all(
        any(
            np.allclose(rotation @ g @ rotation.T, h, atol=ATOL)
            for h in elements(group)
        )
        for g in elements(group)
    )


def _index(component):
    return int(component[1]) - 1, int(component[2]) - 1


def test_expansion_and_contraction_are_inverse():
    d = np.arange(18.0).reshape(3, 6)
    full = expand(d)
    np.testing.assert_array_equal(contract(full), d)
    np.testing.assert_array_equal(full, np.swapaxes(full, 1, 2))
    assert CONTRACTED == ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


def test_every_group_that_allows_a_tensor_is_listed():
    assert set(POINT_GROUPS) == ALL_POINT_GROUPS - CENTROSYMMETRIC_POINT_GROUPS - {
        "432"  # no centre, but no quadratic tensor either
    }


@pytest.mark.parametrize("group", POINT_GROUPS)
def test_the_projector_gives_the_invariant_tensors(group):
    projector = invariant_projector(group)
    np.testing.assert_allclose(projector @ projector, projector, atol=ATOL)
    assert np.trace(projector) == pytest.approx(COMPONENTS[group], abs=1e-9)
    full = _invariant(group)
    for element in elements(group):
        np.testing.assert_allclose(transform(full, element), full, atol=ATOL)


# The nonvanishing entries d_il in the setting (Boyd, Table 1.5.2).
PATTERNS = {
    "222": "14 25 36",
    "mm2": "15 24 31 32 33",
    "4": "14 15 24 25 31 32 33",
    "-4": "14 15 24 25 31 32 36",
    "422": "14 25",
    "4mm": "15 24 31 32 33",
    "-42m": "14 25 36",
    "3": "11 12 14 15 16 21 22 24 25 26 31 32 33",
    "32": "11 12 14 25 26",
    "3m": "15 16 21 22 24 31 32 33",
    "6": "14 15 24 25 31 32 33",
    "-6": "11 12 16 21 22 26",
    "622": "14 25",
    "6mm": "15 24 31 32 33",
    "-6m2": "16 21 22",
    "23": "14 25 36",
    "-43m": "14 25 36",
}


@pytest.mark.parametrize("group", FREE)
def test_the_pattern_of_each_group_in_its_setting(group):
    found = {f"{row + 1}{column + 1}" for row, column in np.argwhere(allowed(group))}
    assert found == set(PATTERNS[group].split())


def test_the_allowed_entries_of_bbos_group():
    # OEP 9, section 4.3: the mirror normal to X.
    np.testing.assert_array_equal(
        allowed("3m"),
        np.array([[0, 0, 0, 0, 1, 1], [1, 1, 0, 1, 0, 0], [1, 1, 1, 0, 0, 0]], bool),
    )
    assert np.argwhere(allowed("-6m2")).tolist() == [[0, 5], [1, 0], [1, 1]]


@pytest.mark.parametrize("group", FREE)
def test_each_freedom_keeps_the_group_and_changes_its_tensor(group):
    full = _invariant(group)
    for freedom in residual_freedom(group):
        assert np.linalg.det(freedom.rotation) == pytest.approx(1.0)
        assert _maps_onto_itself(group, freedom.rotation), freedom.name
        change = np.abs(transform(full, freedom.rotation) - full).max()
        assert change > 1e-3, freedom.name  # the entries are of order one


def _closure(generators, projector):
    """Return the distinct actions on the invariant tensors of a set of rotations."""
    actions = [projector]
    frontier = [projector]
    while frontier:
        products = [g @ a for a, g in itertools.product(frontier, generators)]
        frontier = []
        for product in products:
            if not any(np.allclose(product, a, atol=1e-9) for a in actions):
                actions.append(product)
                frontier.append(product)
    return actions


def _action(group, rotation):
    projector = invariant_projector(group)
    columns = [
        contract(transform(expand(column.reshape(3, 6)), rotation)).ravel()
        for column in projector.T
    ]
    return np.array(columns).T


@pytest.mark.parametrize("group", FREE)
def test_the_freedoms_are_all_there_are(group):
    # Every proper rotation of a cube, and of a 24-fold prism about Z, that maps the
    # group onto itself acts on its tensors as a product of the listed ones. A
    # continuous freedom is represented by the prism's 15 degree step.
    cube = [
        np.array(signs)[:, None] * np.eye(3)[list(order)]
        for order in itertools.permutations(range(3))
        for signs in itertools.product([1.0, -1.0], repeat=3)
    ]
    flip = np.diag([1.0, -1.0, -1.0])
    prism = [_rz(15 * n) @ f for n in range(24) for f in (np.eye(3), flip)]
    generators = [
        _action(group, _rz(15) if f.continuous else f.rotation)
        for f in residual_freedom(group)
    ]
    reached = _closure(generators, invariant_projector(group))
    for rotation in [*cube, *prism]:
        if np.linalg.det(rotation) > 0 and _maps_onto_itself(group, rotation):
            action = _action(group, rotation)
            assert any(np.allclose(action, a, atol=1e-9) for a in reached)


@pytest.mark.parametrize(
    ("group", "name", "reversed_", "kept"),
    [
        ("3m", "180 deg about Z", {"d22"}, {"d31", "d33", "d15"}),
        ("3m", "180 deg about Y", {"d31", "d33", "d15"}, {"d22"}),
        ("mm2", "180 deg about X", {"d31", "d32", "d33", "d15", "d24"}, set()),
        ("-42m", "90 deg about Z", {"d14", "d36"}, set()),
    ],
)
def test_what_a_freedom_reverses(group, name, reversed_, kept):
    (freedom,) = [f for f in residual_freedom(group) if f.name == name]
    full = _invariant(group)
    before, after = contract(full), contract(transform(full, freedom.rotation))
    for component in reversed_:
        assert after[_index(component)] == pytest.approx(-before[_index(component)])
    for component in kept:
        assert after[_index(component)] == pytest.approx(before[_index(component)])


def test_only_three_groups_leave_a_continuous_rotation():
    # The tensors of 4 and 6 do not change under any rotation about Z.
    continuous = {g for g in FREE if any(f.continuous for f in residual_freedom(g))}
    assert continuous == {"3", "-4", "-6"}
    assert [f.name for f in residual_freedom("4")] == ["180 deg about X"]
    assert residual_freedom("422") == ()


def test_shared_arrays_are_read_only():
    arrays = [
        invariant_projector("3m"),
        elements("3m")[1],
        residual_freedom("3m")[0].rotation,
    ]
    assert not any(array.flags.writeable for array in arrays)


@pytest.mark.parametrize("group", ["-3m", "nonsense"])
def test_an_unknown_group_is_refused(group):
    with pytest.raises(ArgumentError, match="no quadratic tensor is listed"):
        elements(group)


def test_a_monoclinic_groups_freedom_is_not_defined():
    with pytest.raises(ArgumentError, match="monoclinic"):
        residual_freedom("m")
