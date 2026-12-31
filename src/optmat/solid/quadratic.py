# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""A crystal's second-order response as a contracted :math:`d` tensor (OEP 9).

The convention is that of Boyd's *Nonlinear Optics* (4th ed., 2020, Eqs. 1.5.22 to
1.5.25):

.. math::

   P_i^{(2)} = \epsilon_0 \sum_{jk} \chi^{(2)}_{ijk} E_j E_k, \qquad
   \chi^{(2)}_{ijk} = 2 d_{ijk},

in SI, with :math:`d` in m/V. The contracted :math:`d_{il}` has the columns
:math:`(xx, yy, zz, yz, xz, xy)`. The factor of two is applied in
:attr:`QuadraticTensor.chi2` and nowhere else.

A tensor is built from its point group and **named independent coefficients**
(``d22``, ``d31``, ...), in the group's setting (:mod:`optmat.solid.point_groups`). The
symmetry gives every other entry: ``d21 = -d22`` in :math:`3m`. Each coefficient is in
one of three states, which are kept apart from each other and from an entry that
symmetry forbids:

- ``value``: a value, with its source;
- ``neglected``: set to zero on purpose, with the reason;
- ``unavailable``: no value is curated. The tensor then reports its pattern and
  states, but gives no numbers.

What is known of a value's sign is stated beside it: ``measured``, ``convention`` (the
sign defines the sense of an axis), ``chosen`` (nothing measures it, and the choice is
stated) or ``unknown`` (the value is a magnitude, and the tensor gives no numbers).

The Kleinman-symmetric tensor, which a propagation code needs, is a model derived from
the data by a named rule (:meth:`QuadraticTensor.kleinman`), never the data themselves.
"""

import functools
import itertools
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Any, ClassVar, Final

import numpy as np
from jaxtyping import Float

from optmat.exceptions import ArgumentError, DataError
from optmat.identity import Identified, Status, source_ids
from optmat.solid import point_groups

__all__ = [
    "COEFFICIENT_STATES",
    "EVALUATION_VERSION",
    "KLEINMAN_RULES",
    "SIGNS",
    "Coefficient",
    "QuadraticTensor",
    "check_rule",
    "component_index",
    "tensor_status",
]

EVALUATION_VERSION: Final = 1
"""Raised whenever this module's evaluation changes its output."""

COEFFICIENT_STATES: Final = ("value", "neglected", "unavailable")
"""The states of a named coefficient."""

SIGNS: Final = ("measured", "convention", "chosen", "unknown")
"""What may be known of a coefficient's sign, the most trusted first."""

KLEINMAN_RULES: Final = ("permutation_mean", "preferred")
"""The rules that derive a Kleinman-symmetric tensor. ``permutation_mean`` averages
:math:`d_{ijk}` over the six permutations of :math:`ijk`. ``preferred`` gives every
entry that the symmetry joins the value of one of them, and names those coefficients:
``"preferred:d31,d32"`` (:func:`check_rule`)."""

_PREFERRED: Final = "preferred:"


def component_index(component: str) -> tuple[int, int]:
    """Return the zero-based row and column of a contracted component.

    Parameters
    ----------
    component : str
        ``d``, the row (1 to 3) and the contracted column (1 to 6): ``"d15"``.

    Returns
    -------
    tuple of int
        The row and column of the 3x6 array.

    Raises
    ------
    ArgumentError
        If the name is not a contracted component.

    Examples
    --------
    >>> component_index("d22"), component_index("d15")
    ((1, 1), (0, 4))
    """
    if (
        len(component) != 3
        or component[0] != "d"
        or component[1] not in "123"
        or component[2] not in "123456"
    ):
        msg = f"{component!r} is not a contracted component, such as 'd22'"
        raise ArgumentError(msg)
    return int(component[1]) - 1, int(component[2]) - 1


@dataclass(frozen=True)
class Coefficient:
    """One named independent coefficient of a quadratic tensor.

    Attributes
    ----------
    component : str
        The contracted component in the tensor's frame, such as ``"d22"``.
    state : str
        One of :data:`COEFFICIENT_STATES`.
    value : float
        The coefficient, m/V; 0 unless ``state`` is ``"value"``.
    sign : str
        One of :data:`SIGNS`. The value of an ``"unknown"`` sign is a magnitude.
    uncertainty : float
        The standard uncertainty, m/V; NaN where none is stated.
    level : str
        The confidence level the source states for its uncertainty, or
        ``"not stated"``: ``uncertainty`` then takes it as one standard deviation.
    wavelengths : tuple of float
        The vacuum wavelengths of the interaction it was measured in, m; the
        fundamental alone for second-harmonic generation.
    temperature : float
        The temperature it was measured at, K; NaN where none is stated.
    method : str
        How it was obtained, such as ``"absolute"``.
    source : str
        The dataset, ``"<source>/<dataset>"``, or another account of where a value
        comes from.
    reason : str
        Why it is neglected or unavailable, or why its sign was chosen.
    register : str
        The register entry of that reason, for a curated coefficient.
    notes : str
        Anything else a reader needs, such as the spread of the measurements.
    """

    component: str
    state: str
    value: float = 0.0
    sign: str = "unknown"
    uncertainty: float = math.nan
    level: str = "not stated"
    wavelengths: tuple[float, ...] = ()
    temperature: float = math.nan
    method: str = ""
    source: str = ""
    reason: str = ""
    register: str = ""
    notes: str = ""

    def __post_init__(self) -> None:
        """Check the state, the sign and what each of them must state.

        Numbers become floats, so that 293 and 293.0 give one digest.

        Raises
        ------
        DataError
            If any of them is unknown or lacks its source or reason, or the numbers
            are not meaningful.
        """
        for name in ("value", "uncertainty", "temperature"):
            object.__setattr__(self, name, float(getattr(self, name)))
        object.__setattr__(self, "wavelengths", tuple(map(float, self.wavelengths)))
        component_index(self.component)
        problem = ""
        if self.state not in COEFFICIENT_STATES:
            problem = f"unknown state {self.state!r}"
        elif self.sign not in SIGNS:
            problem = f"unknown sign status {self.sign!r}"
        elif not math.isfinite(self.value):
            problem = "the value must be finite"
        elif self.sign == "unknown" and self.value < 0:
            problem = "a value of unknown sign is a magnitude, not negative"
        elif self.uncertainty < 0:
            problem = "the uncertainty must not be negative"
        elif self.state != "value" and self.value != 0:
            problem = f"a coefficient that is {self.state} has no value"
        elif self.state == "value" and not self.source:
            problem = "a value needs a source"
        elif (self.state != "value" or self.sign == "chosen") and not self.reason:
            what = "chosen sign" if self.state == "value" else self.state
            problem = f"{what}: needs a reason"
        if problem:
            msg = f"{self.component}: {problem}"
            raise DataError(msg)


@functools.cache
def _influence(point_group: str, names: tuple[str, ...]) -> np.ndarray:
    """Return how each entry of the tensor depends on each named coefficient.

    Parameters
    ----------
    point_group : str
        The point group.
    names : tuple of str
        The named components.

    Returns
    -------
    numpy.ndarray
        The 18xn matrix ``M`` with ``d.ravel() = M @ values``.

    Raises
    ------
    DataError
        If a component is forbidden or named twice, or the named components do not
        determine an invariant tensor.
    """
    if len(set(names)) != len(names):
        msg = f"a component is named twice in {list(names)}"
        raise DataError(msg)
    allowed = point_groups.allowed(point_group)
    for name in names:
        if not allowed[component_index(name)]:
            msg = f"{name} is forbidden by the symmetry of {point_group}"
            raise DataError(msg)
    # The singular vectors of the projector's unit singular values span the invariant
    # tensors; the named entries pick one of them if and only if they are a basis.
    u, s, _ = np.linalg.svd(point_groups.invariant_projector(point_group))
    basis = u[:, s > 0.5]
    picked = basis[[_flat(name) for name in names]]
    if picked.shape[0] != basis.shape[1] or np.linalg.matrix_rank(picked) < len(names):
        msg = f"{point_group} has {basis.shape[1]} independent components, which "
        msg += f"{list(names)} do not determine"
        raise DataError(msg)
    influence = basis @ np.linalg.inv(picked)
    # The weights are 0, 1 and -1 (and 1/2 for a tie of two): 1e-12 is rounding.
    influence[np.abs(influence) < 1e-12] = 0.0
    influence.setflags(write=False)
    return influence


@functools.cache
def _permutation_mean() -> np.ndarray:
    """Return the matrix that averages a tensor over the permutations of its indices.

    Returns
    -------
    numpy.ndarray
        An 18x18 matrix acting on the flattened contracted tensor.
    """
    columns = []
    for unit in np.eye(18):
        full = point_groups.expand(unit.reshape(3, 6))
        orders = itertools.permutations(range(3))
        mean = np.mean([np.transpose(full, order) for order in orders], axis=0)
        columns.append(point_groups.contract(mean).ravel())
    matrix = np.array(columns).T
    matrix.setflags(write=False)
    return matrix


def _mean_weights(point_group: str, names: tuple[str, ...]) -> np.ndarray:
    """Return the weight of each coefficient in each entry of the permutation mean.

    Parameters
    ----------
    point_group : str
        The point group.
    names : tuple of str
        The named components.

    Returns
    -------
    numpy.ndarray
        An 18xn matrix.
    """
    weights = _permutation_mean() @ _influence(point_group, names)
    # The weights are multiples of 1/6: anything below 1e-12 is rounding, and
    # would count a coefficient that does not enter.
    weights[np.abs(weights) < 1e-12] = 0.0
    return weights


def _preferred(rule: str) -> tuple[str, ...]:
    """Return the coefficients a rule prefers.

    Parameters
    ----------
    rule : str
        The rule.

    Returns
    -------
    tuple of str
        Their components; empty for the permutation mean.

    Raises
    ------
    ArgumentError
        If the rule is unknown.
    """
    names = tuple(rule.removeprefix(_PREFERRED).split(","))
    if rule == "permutation_mean":
        return ()
    if not rule.startswith(_PREFERRED) or not all(names):
        msg = f"unknown Kleinman rule {rule!r}; known: permutation_mean, and "
        msg += "preferred:<components>, such as preferred:d31,d32"
        raise ArgumentError(msg)
    return names


def check_rule(
    rule: str, point_group: str, coefficients: Sequence[Coefficient]
) -> None:
    """Check that a Kleinman rule suits a tensor.

    A preference names exactly one coefficient, with a value, of each set that Kleinman
    symmetry joins, in the order of the tensor's coefficients, so that one tensor has
    one form of its rule.

    Parameters
    ----------
    rule : str
        ``"permutation_mean"``, or ``"preferred:"`` with the components, separated by
        commas.
    point_group : str
        The tensor's point group.
    coefficients : sequence of Coefficient
        The tensor's named coefficients.

    Raises
    ------
    ArgumentError
        If the rule is unknown or does not suit the tensor.
    """
    preferred = _preferred(rule)
    if not preferred:
        return
    names = tuple(c.component for c in coefficients)
    states = {c.component: c.state for c in coefficients}
    weights = _mean_weights(point_group, names)
    sets = {
        tuple(n for n, w in zip(names, weights[_flat(name)], strict=True) if w != 0)
        for name in names
    }
    joined = [s for s in sets if len(s) > 1]
    problem = ""
    for name in preferred:
        if name not in names:
            problem = problem or f"the tensor has no coefficient {name}"
        elif not any(name in s for s in joined):
            problem = problem or f"{name} has nothing to be preferred to"
        elif states[name] == "neglected":
            problem = problem or f"{name} is neglected, so it cannot be preferred"
    ordered = [name for name in names if name in preferred]
    if not problem and list(preferred) != ordered:
        problem = "name each coefficient once, in the tensor's order: "
        problem += _PREFERRED + ",".join(ordered)
    for one in sorted(joined, key=lambda s: names.index(s[0])):
        if not problem and len(set(one) & set(preferred)) != 1:
            problem = f"it must prefer exactly one of {', '.join(one)}"
    if problem:
        msg = f"the Kleinman rule {rule!r} does not suit the tensor: {problem}"
        raise ArgumentError(msg)


def _flat(component: str) -> int:
    """Return a component's place in the flattened contracted tensor.

    Parameters
    ----------
    component : str
        The component.

    Returns
    -------
    int
        The row-major index, 0 to 17.
    """
    row, column = component_index(component)
    return 6 * row + column


def _joined(texts: Sequence[str]) -> str:
    """Join the distinct texts that are not empty.

    Parameters
    ----------
    texts : sequence of str
        The texts.

    Returns
    -------
    str
        The texts in order, separated by semicolons.
    """
    return "; ".join(dict.fromkeys(t for t in texts if t))


def tensor_status(coefficients: Sequence[Coefficient]) -> tuple[Status, str]:
    """Return the status a curated tensor of these coefficients has.

    Parameters
    ----------
    coefficients : sequence of Coefficient
        The coefficients.

    Returns
    -------
    status : str
        ``"validated"`` if every value has a measured or conventional sign and a
        stated uncertainty and none is unavailable, else ``"provisional"``.
    reason : str
        What is missing, by coefficient, with its register entry.
    """
    if all(c.state == "unavailable" for c in coefficients):
        entries = _joined([c.register for c in coefficients])
        reason = "no quadratic tensor is curated" + (f" ({entries})" if entries else "")
        return "provisional", reason
    problems = []
    for c in coefficients:
        entry = f" ({c.register})" if c.register else ""
        if c.state == "unavailable":
            problems.append(f"no value is curated for {c.component}{entry}")
        if c.state != "value":
            continue
        if c.sign in {"chosen", "unknown"}:
            problems.append(f"the sign of {c.component} is {c.sign}{entry}")
        if math.isnan(c.uncertainty):
            problems.append(f"the uncertainty of {c.component} is not stated")
    return ("provisional", "; ".join(problems)) if problems else ("validated", "")


@dataclass(frozen=True)
class QuadraticTensor(Identified):
    """The :math:`d` tensor of a crystal, in its point group's setting.

    Attributes
    ----------
    material : str
        The material's id.
    name : str
        The tensor's name, ``"quadratic/<material>"``.
    point_group : str
        The point group, one of :data:`~optmat.solid.point_groups.POINT_GROUPS`.
    coefficients : tuple of Coefficient
        The named coefficients, one per independent component of the group.
    rule : str
        The rule that derived the tensor from data, as :func:`check_rule` takes it;
        empty for the data.
    """

    IDENTITY_KIND: ClassVar[str] = "quadratic_tensor"
    EVALUATION_VERSION: ClassVar[int] = 1
    EVALUATES_THROUGH: ClassVar[tuple[str, ...]] = (
        "optmat.solid.quadratic",
        "optmat.solid.point_groups",
    )
    INPUTS: ClassVar[tuple[str, ...]] = ("coefficients",)

    material: str
    name: str
    point_group: str
    coefficients: tuple[Coefficient, ...]
    rule: str = ""

    def __post_init__(self) -> None:
        """Check the rule, and that the named coefficients determine the tensor.

        Raises
        ------
        DataError
            If the coefficients do not determine the tensor, or the rule is unknown or
            does not suit them.
        """
        super().__post_init__()
        self._matrix()
        if self.rule:
            try:
                check_rule(self.rule, self.point_group, self.coefficients)
            except ArgumentError as exc:
                msg = f"{self.name}: {exc}"
                raise DataError(msg) from exc

    def _identity_label(self) -> tuple[str, str, tuple[str, ...]]:
        """Return the tensor's name, material and source records.

        Returns
        -------
        tuple
            ``(name, material, sources)``.
        """
        return self.name, self.material, source_ids(*(c.source for c in self._values()))

    def _override(self, changes: Mapping[str, Any]) -> "QuadraticTensor":
        """Return the tensor with other coefficients, which no rule derived.

        Parameters
        ----------
        changes : Mapping
            The new coefficients.

        Returns
        -------
        QuadraticTensor
            The rebuilt tensor.
        """
        return replace(self, rule="", **changes)

    def _values(self) -> list[Coefficient]:
        """Return the coefficients that have a value.

        Returns
        -------
        list of Coefficient
            Those whose state is ``"value"``.
        """
        return [c for c in self.coefficients if c.state == "value"]

    def _matrix(self) -> np.ndarray:
        """Return how each entry depends on each coefficient.

        Returns
        -------
        numpy.ndarray
            The 18xn matrix of :func:`_influence`.

        Raises
        ------
        DataError
            If the coefficients do not determine the tensor.
        """
        try:
            return _influence(
                self.point_group, tuple(c.component for c in self.coefficients)
            )
        except DataError as exc:
            msg = f"{self.name}: {exc}"
            raise DataError(msg) from exc

    @property
    def states(self) -> np.ndarray:
        """The state of each entry of the contracted tensor.

        Returns
        -------
        numpy.ndarray
            A 3x6 array of ``"forbidden"``, ``"value"``, ``"neglected"`` and
            ``"unavailable"``.
        """
        states = np.full(18, "forbidden", dtype=object)
        for entry, weights in enumerate(self._matrix()):
            used = {
                c.state
                for c, weight in zip(self.coefficients, weights, strict=True)
                if weight != 0
            }
            for state in ("neglected", "value", "unavailable"):  # the last one wins
                if state in used:
                    states[entry] = state
        return states.reshape(3, 6)

    def _numbers(self) -> Float[np.ndarray, " n"]:
        """Return the coefficients' values.

        Returns
        -------
        numpy.ndarray
            The values, m/V; 0 for a neglected coefficient.

        Raises
        ------
        DataError
            If a coefficient is unavailable or its sign is unknown.
        """
        missing = [c.component for c in self.coefficients if c.state == "unavailable"]
        if missing:
            msg = f"{self.name}: no value is curated for {', '.join(missing)}"
            raise DataError(msg)
        unsigned = [c.component for c in self._values() if c.sign == "unknown"]
        if unsigned:
            msg = f"{self.name}: the sign of {', '.join(unsigned)} is not known"
            raise DataError(msg)
        return np.array([c.value for c in self.coefficients])

    @property
    def d(self) -> Float[np.ndarray, "3 6"]:
        """The contracted tensor.

        It raises :class:`~optmat.exceptions.DataError` if a coefficient is
        unavailable or its sign is unknown.

        Returns
        -------
        numpy.ndarray
            :math:`d_{il}`, m/V, with the columns :math:`(xx, yy, zz, yz, xz, xy)`.
        """
        return (self._matrix() @ self._numbers()).reshape(3, 6)

    @property
    def chi2(self) -> Float[np.ndarray, "3 3 3"]:
        r"""The full susceptibility :math:`\chi^{(2)}_{ijk} = 2 d_{ijk}`.

        Returns
        -------
        numpy.ndarray
            The tensor, m/V, symmetric in its last two indices.
        """
        return 2 * point_groups.expand(self.d)

    def kleinman(self, rule: str) -> "QuadraticTensor":
        """Return the Kleinman-symmetric tensor that a rule derives from this one.

        Entries the symmetry joins become one number. Its sign is known as well as the
        least trusted sign that enters it; a convention the rule reverses gives way to
        the measured sign that outweighed it. Its uncertainty is the weighted **linear**
        sum of theirs (coefficients measured against one reference share its error),
        combined in quadrature with the largest change the rule made to any of them;
        it is NaN where one of theirs is. A neglected coefficient enters as zero, and
        only through that change. Under a preference only the preferred coefficient
        enters, but the change made to the others counts all the same.

        Parameters
        ----------
        rule : str
            ``"permutation_mean"``, or a preference such as ``"preferred:d31,d32"``
            (:data:`KLEINMAN_RULES`).

        Returns
        -------
        QuadraticTensor
            The derived tensor. A tensor with status ``"user"`` gives another.

        Raises
        ------
        ArgumentError
            If the rule is unknown or does not suit the tensor (:func:`check_rule`).
        """
        check_rule(rule, self.point_group, self.coefficients)
        weights = self._weights(rule)
        derived = (weights @ self._numbers()).reshape(3, 6)
        coefficients = tuple(
            self._joined_coefficient(c, weights[_flat(c.component)], derived, rule)
            for c in self.coefficients
        )
        status, reason = self.status, self.status_reason
        if status != "user":
            status, reason = tensor_status(coefficients)
        return replace(
            self,
            name=f"{self.name}/{rule}",
            coefficients=coefficients,
            rule=rule,
            status=status,
            status_reason=reason,
        )

    def _weights(self, rule: str = "permutation_mean") -> np.ndarray:
        """Return the weight of each coefficient in each entry of the symmetric tensor.

        Parameters
        ----------
        rule : str, optional
            A rule that suits the tensor; the permutation mean by default.

        Returns
        -------
        numpy.ndarray
            An 18xn matrix.
        """
        names = tuple(c.component for c in self.coefficients)
        mean = _mean_weights(self.point_group, names)
        weights = mean.copy()
        for name in _preferred(rule):
            # The entries the symmetry joins are equal, up to a sign, in the mean:
            # scaled to one in its own entry, the preferred coefficient is all of them.
            row, column = _flat(name), names.index(name)
            weights[:, mean[row] != 0] = 0.0
            weights[:, column] = mean[:, column] / mean[row, column]
        return weights

    def joined(self, component: str) -> tuple[str, ...]:
        """Return the coefficients that Kleinman symmetry makes one with a component.

        Parameters
        ----------
        component : str
            One of the named coefficients.

        Returns
        -------
        tuple of str
            Those with a weight in it, itself included unless the symmetry forbids it.
        """
        row = self._weights()[_flat(component)]
        pairs = zip(self.coefficients, row, strict=True)
        return tuple(c.component for c, weight in pairs if weight != 0)

    def _joined_coefficient(
        self,
        coefficient: Coefficient,
        weights: Float[np.ndarray, " n"],
        derived: Float[np.ndarray, "3 6"],
        rule: str,
    ) -> Coefficient:
        """Return one coefficient of the Kleinman-symmetric tensor.

        Parameters
        ----------
        coefficient : Coefficient
            The coefficient of the data.
        weights : numpy.ndarray
            The weight of each of the data's coefficients in the derived one.
        derived : numpy.ndarray
            The derived tensor, m/V.
        rule : str
            The rule, for the method.

        Returns
        -------
        Coefficient
            The derived coefficient.
        """
        # A coefficient the symmetry sets to zero has no weight in itself, but the
        # change made to it still counts, as does the change made to one that another
        # was preferred to.
        entering = [
            (c, abs(weight))
            for c, weight in zip(self.coefficients, weights, strict=True)
            if weight != 0
        ] or [(coefficient, 0.0)]
        values = [c for c, _ in entering if c.state == "value"]
        if not values:
            return coefficient
        counted = {coefficient.component, *self.joined(coefficient.component)}
        change = max(
            abs(c.value - derived[component_index(c.component)])
            for c in self.coefficients
            if c.component in counted
        )
        # What neglecting a coefficient does is in the change; it has no uncertainty.
        spread = sum(weight * c.uncertainty for c, weight in entering if c in values)

        sign = max((c.sign for c in values), key=SIGNS.index)
        # A convention makes its own coefficient positive. Where the rule reverses it,
        # a coefficient of measured sign outweighed it: the sign is that measurement's.
        if sign == "convention" and any(
            c.sign == "convention"
            and c.value * derived[component_index(c.component)] < 0
            for c in values
        ):
            sign = "measured"
        wavelengths = {c.wavelengths for c in values}
        temperatures = {c.temperature for c in values}
        return Coefficient(
            component=coefficient.component,
            state="value",
            value=float(derived[component_index(coefficient.component)]),
            sign=sign,
            uncertainty=float(np.hypot(spread, change)),
            level=_joined([c.level for c in values]),
            wavelengths=wavelengths.pop() if len(wavelengths) == 1 else (),
            temperature=temperatures.pop() if len(temperatures) == 1 else math.nan,
            method=f"Kleinman symmetry, {rule}",
            source=_joined([c.source for c in values]),
            reason=_joined([c.reason for c in values]),
            register=_joined([c.register for c in values]),
            notes=_joined([c.notes for c in values]),
        )
