# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""A crystal's axes, and the bundle of its linear models and quadratic tensor (OEP 9).

Three frames are kept apart, each right-handed:

- the **dielectric frame** :math:`(x, y, z)`: the principal axes of the permittivity,
  in which a propagation code works. For a uniaxial crystal :math:`z` is the optic axis,
  and :math:`x` and :math:`y` are the setting's :math:`X` and :math:`Y`;
- the **setting** :math:`(X, Y, Z)` of the point group
  (:mod:`optmat.solid.point_groups`), to which the names of the coefficients
  (``d22``, ``d31``) belong;
- the **crystallographic axes** :math:`a, b, c` of the unit cell.

A :class:`CrystalFrame` holds the maps between them and says how the senses that the
setting leaves open are fixed. A :class:`CrystalBundle` joins the frame with one linear
model per dielectric axis and the quadratic tensor, under one digest. Build one for any
crystal from its parts with :meth:`CrystalBundle.from_parts`; :func:`crystal_bundle`
gives the curated ones, from the records in :data:`CRYSTALS_DIRECTORY`.
"""

import contextlib
import dataclasses
import functools
import math
import tomllib
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, ClassVar, Final

import numpy as np
from jaxtyping import Float
from numpy.typing import ArrayLike

from optmat import _catalogue
from optmat._axes import signed_axes
from optmat.exceptions import ArgumentError, DataError, UnavailableModelError
from optmat.identity import Identified, Status, source_ids
from optmat.materials import CENTROSYMMETRIC_POINT_GROUPS, material
from optmat.solid import SOLID_DATA_DIRECTORY, point_groups
from optmat.solid._crystal_records import check_table, number, read_coefficients
from optmat.solid.models.base import Model
from optmat.solid.models.registry import model
from optmat.solid.quadratic import (
    QuadraticTensor,
    check_rule,
    component_index,
    tensor_status,
)

__all__ = [
    "CRYSTALS_DIRECTORY",
    "EVALUATION_VERSION",
    "CrystalBundle",
    "CrystalFrame",
    "CrystalValidity",
    "Sense",
    "crystal_bundle",
    "load_crystal",
]

EVALUATION_VERSION: Final = 1
"""Raised whenever this module's evaluation changes its output."""

_CUBIC: Final = frozenset({"23", "-43m"})
_ORTHORHOMBIC: Final = frozenset({"222", "mm2"})
_PHYSICAL: Final = "physical"

CRYSTALS_DIRECTORY: Final = SOLID_DATA_DIRECTORY / "crystals"
"""The crystal records, ``<material>.toml``."""

_RECORD_KEYS: Final = frozenset(
    {
        "point_group",
        "axis_models",
        "temperature_k",
        "kleinman_rule",
        "frame",
        "senses",
        "coefficients",
    }
)

_FRAME_KEYS: Final = frozenset({"axis_names", "setting"})
_FRAME_OPTIONS: Final = frozenset(
    {"crystallographic", "crystallographic_note", "index_order", "source"}
)
_SENSE_KEYS: Final = frozenset({"freedom", "fixed_by", "statement"})

_TRUST: Final[tuple[Status, ...]] = (
    "validated",
    "comparison",
    "provisional",
    "untested",
    "user",
)
"""The statuses, the most trusted first, for a bundle's."""


@dataclass(frozen=True)
class Sense:
    """How one rotation that a point group's setting leaves open is settled.

    Attributes
    ----------
    freedom : str
        The rotation, by its name in
        :func:`~optmat.solid.point_groups.residual_freedom`.
    fixed_by : str
        The coefficient whose positive sign settles it, such as ``"d22"``, or
        ``"physical"`` where a property of the crystal does.
    statement : str
        What it fixes, in words.
    source : str
        The source or register entry it rests on; needed for ``"physical"``.
    """

    freedom: str
    fixed_by: str
    statement: str
    source: str = ""


@dataclass(frozen=True)
class CrystalFrame:
    """The axes of one crystal.

    Attributes
    ----------
    material : str
        The material's id.
    point_group : str
        The point group. The triclinic and monoclinic groups are refused: their
        dielectric axes turn with the wavelength.
    axis_names : tuple of str
        The axis of the linear model for each of the dielectric :math:`x, y, z`:
        ``("o", "o", "e")`` for a uniaxial crystal, three names for a biaxial one and
        three equal ones for a cubic one.
    setting : tuple of str
        The dielectric axis that each of the setting's :math:`X, Y, Z` lies along,
        with its sense: ``("+x", "+y", "+z")`` where the frames coincide, as they must
        for a uniaxial crystal.
    senses : tuple of Sense
        How each rotation that the setting leaves open is settled.
    crystallographic : tuple of str
        The crystallographic axis that each dielectric axis lies along, such as
        ``("+a", "+c", "-b")``; empty where the cell's axes are not orthogonal, and
        ``crystallographic_note`` then relates them.
    crystallographic_note : str
        The relation to the unit cell, in words.
    index_order : str
        For a biaxial crystal, the order of the indices that names the dielectric axes,
        with its wavelength and temperature.
    source : str
        The register entry or source of the frame.
    """

    material: str
    point_group: str
    axis_names: tuple[str, ...]
    setting: tuple[str, ...]
    senses: tuple[Sense, ...]
    crystallographic: tuple[str, ...] = ()
    crystallographic_note: str = ""
    index_order: str = ""
    source: str = ""

    def __post_init__(self) -> None:
        """Check the maps, the optical symmetry and the senses.

        Raises
        ------
        DataError
            If a map is malformed or left-handed, the axis models or the setting do not
            suit the point group, or a sense is missing or fixes nothing.
        """
        where = f"{self.material} frame"
        freedoms = point_groups.residual_freedom(self.point_group)
        signed_axes(self.setting, "xyz", where)
        if self.crystallographic:
            signed_axes(self.crystallographic, "abc", where)
        self._check_optics(where)
        named = [sense.freedom for sense in self.senses]
        expected = [freedom.name for freedom in freedoms]
        if sorted(named) != sorted(expected):
            msg = f"{where}: {self.point_group} leaves open {expected or 'nothing'}, "
            msg += f"but the senses settle {named or 'nothing'}"
            raise DataError(msg)
        by_name = {freedom.name: freedom for freedom in freedoms}
        for sense in self.senses:
            self._check_sense(sense, by_name[sense.freedom], where)

    def _check_optics(self, where: str) -> None:
        """Check that the axis models and the setting suit the point group.

        Parameters
        ----------
        where : str
            The frame, for error messages.

        Raises
        ------
        DataError
            If they do not.
        """
        names = self.axis_names
        if len(names) != 3:
            msg = f"{where}: a frame has three axis names, not {len(names)}"
            raise DataError(msg)
        problem = ""
        if self.point_group in _CUBIC:
            if len(set(names)) != 1:
                problem = "is cubic: one model for all three axes"
        elif self.point_group in _ORTHORHOMBIC:
            if len(set(names)) != 3:
                problem = "is biaxial: three different axis models"
        elif tuple(names) != ("o", "o", "e"):
            problem = "is uniaxial: the ordinary, ordinary, extraordinary axis models"
        elif tuple(self.setting) != ("+x", "+y", "+z"):
            problem = "is uniaxial: z is the optic axis Z, and x and y are X and Y"
        if problem:
            msg = f"{where}: {self.point_group} {problem}, not {names} on "
            msg += f"{self.setting}"
            raise DataError(msg)

    def _check_sense(
        self, sense: Sense, freedom: point_groups.Freedom, where: str
    ) -> None:
        """Check that a sense settles its rotation.

        Parameters
        ----------
        sense : Sense
            The sense.
        freedom : Freedom
            The rotation it names.
        where : str
            The frame, for error messages.

        Raises
        ------
        DataError
            If it says nothing, or names a coefficient that the rotation does not
            reverse.
        """
        problem = ""
        if not sense.statement:
            problem = "needs a statement"
        elif sense.fixed_by == _PHYSICAL:
            problem = "" if sense.source else "needs a source for a physical property"
        elif not _reverses(self.point_group, freedom, sense.fixed_by):
            problem = f"does not reverse {sense.fixed_by}, which cannot settle it"
        if problem:
            msg = f"{where}: {sense.freedom} {problem}"
            raise DataError(msg)

    @property
    def setting_to_dielectric(self) -> Float[np.ndarray, "3 3"]:
        """The rotation from the setting to the dielectric frame.

        Returns
        -------
        numpy.ndarray
            The matrix whose **columns** are the setting's axes in the dielectric
            frame: ``v_dielectric = R @ v_setting``.
        """
        return signed_axes(self.setting, "xyz", self.material).T


def _reverses(group: str, freedom: point_groups.Freedom, component: str) -> bool:
    """Whether a rotation reverses a component of every tensor the group allows.

    Parameters
    ----------
    group : str
        The point group.
    freedom : Freedom
        The rotation.
    component : str
        The contracted component.

    Returns
    -------
    bool
        True if it changes sign; False also for a forbidden component.
    """
    index = component_index(component)
    if not point_groups.allowed(group)[index]:
        return False
    for column in point_groups.invariant_projector(group).T:
        before = column.reshape(3, 6)
        after = point_groups.contract(
            point_groups.transform(point_groups.expand(before), freedom.rotation)
        )
        # The projector's entries are of order one: 1e-9 is far above rounding.
        if abs(after[index] + before[index]) > 1e-9:
            return False
    return True


@dataclass(frozen=True)
class CrystalValidity:
    """Where every axis model of a crystal may be used.

    Attributes
    ----------
    wavelength_intervals : tuple of tuple of float
        The vacuum wavelengths all of the models are qualified for, m.
    temperature_range : tuple of float
        The temperatures they all support, K; one temperature twice where a model
        does not depend on it.
    """

    wavelength_intervals: tuple[tuple[float, float], ...]
    temperature_range: tuple[float, float]


def _moved(axis_model: Model, temperature: float) -> Model:
    """Return an axis model at another temperature.

    Parameters
    ----------
    axis_model : Model
        The model.
    temperature : float
        The temperature, K.

    Returns
    -------
    Model
        The model there.

    Raises
    ------
    DataError
        If the model does not depend on temperature.
    """
    move = getattr(axis_model, "at_temperature", None)
    if move is None:
        msg = f"{axis_model.name} has no temperature dependence"
        raise DataError(msg)
    return move(temperature)


def _temperature(axis_model: Model) -> float | None:
    """Return the temperature a linear model holds at, where it is stated.

    Parameters
    ----------
    axis_model : Model
        The model.

    Returns
    -------
    float or None
        The model's own temperature, K, or that of the curated formula it is named
        after; None if neither states one.
    """
    own = getattr(axis_model, "temperature", None)
    if own is not None:
        return own
    source_id, _, formula_id = axis_model.name.partition("/")
    try:
        formulas = {f["id"]: f for f in _catalogue.source(source_id).formulas}
    except KeyError:  # a caller's own model
        return None
    parameters = formulas.get(formula_id, {}).get("parameters")
    stated = (
        parameters.get("temperature_k") if isinstance(parameters, Mapping) else None
    )
    return float(stated) if isinstance(stated, int | float) else None


@dataclass(frozen=True)
class CrystalBundle(Identified):
    """A crystal's linear models, frame and quadratic tensor, with one digest.

    Attributes
    ----------
    name : str
        ``"crystal/<material>"`` for a curated crystal, ``"user/<material>"`` for one
        built from parts.
    frame : CrystalFrame
        The axes.
    axis_models : tuple of Model
        The linear model of each dielectric axis :math:`x, y, z`. Axes of one name
        share one object and axes of different names never do, so that a code can tell a
        uniaxial crystal by identity.
    data : QuadraticTensor
        The tensor as measured, in the setting.
    rule : str
        The rule that gives :attr:`conservative`, as
        :func:`~optmat.solid.quadratic.check_rule` takes it.
    temperature : float
        The temperature the axis models hold at, K.
    """

    IDENTITY_KIND: ClassVar[str] = "crystal_bundle"
    EVALUATION_VERSION: ClassVar[int] = 1
    EVALUATES_THROUGH: ClassVar[tuple[str, ...]] = (
        "optmat.solid.crystal",
        "optmat.solid.quadratic",
        "optmat.solid.point_groups",
    )
    INPUTS: ClassVar[tuple[str, ...]] = ("axis_models", "data")

    name: str
    frame: CrystalFrame
    axis_models: tuple[Model, ...]
    data: QuadraticTensor
    rule: str
    temperature: float

    def __post_init__(self) -> None:
        """Check that the parts belong together, and share each axis's model.

        Raises
        ------
        DataError
            If a model or the tensor is of another material, axis or point group, two
            axes of one name have different models, a model is at another temperature,
            or the temperature is not positive.
        """
        super().__post_init__()
        # An integer temperature is the same crystal, so it must have the same digest.
        object.__setattr__(self, "temperature", float(self.temperature))
        if not (math.isfinite(self.temperature) and self.temperature > 0):
            msg = f"{self.name}: the temperature must be positive, in K"
            raise DataError(msg)
        self._check_models()
        self._check_tensor()

    def _check_models(self) -> None:
        """Check the axis models, and give the axes of one name one object.

        Raises
        ------
        DataError
            If a model does not belong to its axis, or serves two axes of different
            names.
        """
        if len(self.axis_models) != 3:
            msg = f"{self.name}: a crystal has three axis models, "
            msg += f"not {len(self.axis_models)}"
            raise DataError(msg)
        material = self.frame.material
        shared: dict[str, Model] = {}
        for axis, axis_model in zip(
            self.frame.axis_names, self.axis_models, strict=True
        ):
            # A model that names no axis (a caller's Sellmeier formula) serves any.
            if axis_model.material != material or axis_model.axis not in {"", axis}:
                msg = f"{self.name}: needs a {material} model of axis {axis!r}, not "
                msg += f"{axis_model.name} ({axis_model.material}, "
                msg += f"{axis_model.axis!r})"
                raise DataError(msg)
            own = _temperature(axis_model)
            if own is not None and own != self.temperature:
                msg = f"{self.name}: {axis_model.name} is at {own} K, the crystal at "
                msg += f"{self.temperature} K"
                raise DataError(msg)
            first = shared.setdefault(axis, axis_model)
            if first.identity.digest != axis_model.identity.digest:
                msg = f"{self.name}: two models of axis {axis!r}, {first.name} and "
                msg += axis_model.name
                raise DataError(msg)
        # The digest does not see which axes share an object, so the frame alone must
        # say it: a code may tell the optic class by the identity of the objects.
        axes: dict[int, str] = {}
        for axis, axis_model in shared.items():
            other = axes.setdefault(id(axis_model), axis)
            if other != axis:
                msg = f"{self.name}: the axes {other!r} and {axis!r} share one model "
                msg += f"object, {axis_model.name}; give each its own"
                raise DataError(msg)
        models = tuple(shared[axis] for axis in self.frame.axis_names)
        object.__setattr__(self, "axis_models", models)

    def _check_tensor(self) -> None:
        """Check the tensor's crystal, the rule and the signs that fix the senses.

        Raises
        ------
        DataError
            If the tensor is of another crystal, a sign does not fix its sense, or a
            sign that fixes none is called a convention.
        ArgumentError
            If the rule is unknown or does not suit the tensor.
        """
        frame, data = self.frame, self.data
        if (data.material, data.point_group) != (frame.material, frame.point_group):
            msg = f"{self.name}: {data.name} is for {data.material}, point group "
            msg += f"{data.point_group}, not {frame.material}, {frame.point_group}"
            raise DataError(msg)
        try:
            check_rule(self.rule, data.point_group, data.coefficients)
        except ArgumentError as exc:
            msg = f"{self.name}: {exc}"
            raise ArgumentError(msg) from exc
        named = {c.component: c for c in data.coefficients}
        fixes = [s.fixed_by for s in frame.senses if s.fixed_by != _PHYSICAL]
        for fixing in fixes:
            c = named.get(fixing)
            problem = ""
            if c is None:  # only tied to a named one, perhaps with the other sign
                problem = f"{data.name} must name it"
            elif c.state == "neglected":
                problem = "it cannot be neglected"
            elif c.state == "value" and (c.sign != "convention" or c.value <= 0):
                problem = "it is positive, with the sign status 'convention'"
            if problem:
                msg = f"{self.name}: {fixing} fixes the sense of an axis, so {problem}"
                raise DataError(msg)
        # In a tensor derived by a Kleinman rule, a coefficient joined to one that fixes
        # a sense has that one's sign. The others are as in the data.
        inherited = {
            c.component
            for c in data.coefficients
            if data.rule and set(data.joined(c.component)) & set(fixes)
        }
        loose = [
            c.component
            for c in data.coefficients
            if c.sign == "convention" and c.component not in {*fixes, *inherited}
        ]
        if loose:
            msg = f"{self.name}: {', '.join(loose)} fixes no sense of the frame, so "
            msg += "its sign is no convention: it is measured, chosen or unknown"
            raise DataError(msg)

    @classmethod
    def from_parts(
        cls,
        frame: CrystalFrame,
        axis_models: Sequence[Model],
        data: QuadraticTensor,
        rule: str,
        temperature: float,
    ) -> "CrystalBundle":
        """Return the bundle of a crystal from a caller's own parts.

        Parameters
        ----------
        frame : CrystalFrame
            The axes.
        axis_models : sequence of Model
            The linear model of each dielectric axis :math:`x, y, z`.
        data : QuadraticTensor
            The tensor, in the setting.
        rule : str
            The rule for :attr:`conservative`: ``"permutation_mean"``, or a preference
            such as ``"preferred:d31,d32"``
            (:data:`~optmat.solid.quadratic.KLEINMAN_RULES`).
        temperature : float
            The temperature the models hold at, K. It must be the one each model or its
            source's formula states; for a model that states none (a caller's Sellmeier
            formula, a table) it is the caller's own statement, which nothing checks.

        Returns
        -------
        CrystalBundle
            The bundle, named ``user/<material>``, with status ``user``.
        """
        return cls(
            f"user/{frame.material}", frame, tuple(axis_models), data, rule, temperature
        )

    def _identity_label(self) -> tuple[str, str, tuple[str, ...]]:
        """Return the bundle's name, material and the source records of its parts.

        Returns
        -------
        tuple
            ``(name, material, sources)``.
        """
        parts = (*self.axis_models, self.data)
        sources = {source for part in parts for source in part.identity.sources}
        return self.name, self.frame.material, tuple(sorted(sources))

    def with_parameters(self, **changes: Any) -> "CrystalBundle":
        """Return the bundle with other axis models or another tensor (OEP 1, 6.3).

        Parameters
        ----------
        **changes
            ``axis_models``, ``data`` or both.

        Returns
        -------
        CrystalBundle
            The bundle, with status ``user``. Its ``identity.modified`` names each new
            part by the part's own digest, and ``identity.base`` is this bundle's.
        """
        changed = super().with_parameters(**changes)
        modified = dict(changed.modified)
        if "axis_models" in changes:
            digests = [m.identity.digest for m in changed.axis_models]
            modified["axis_models"] = ", ".join(digests)
        if "data" in changes:
            modified["data"] = changed.data.identity.digest
        return dataclasses.replace(changed, modified=tuple(sorted(modified.items())))

    @functools.cached_property
    def conservative(self) -> QuadraticTensor:
        """The Kleinman-symmetric tensor that :attr:`rule` derives from the data.

        Returns
        -------
        QuadraticTensor
            The tensor, in the setting.
        """
        return self.data.kleinman(self.rule)

    @property
    def departure(self) -> Float[np.ndarray, "3 6"]:
        """What the Kleinman rule removed from the data.

        Returns
        -------
        numpy.ndarray
            ``data.d - conservative.d``, m/V, in the setting.
        """
        return self.data.d - self.conservative.d

    def _tensor(self, which: str) -> QuadraticTensor:
        """Return one of the two tensors.

        Parameters
        ----------
        which : str
            ``"data"`` or ``"conservative"``.

        Returns
        -------
        QuadraticTensor
            The tensor.

        Raises
        ------
        ArgumentError
            For another name.
        """
        if which not in {"data", "conservative"}:
            msg = f"{self.name}: the tensor is 'data' or 'conservative', not {which!r}"
            raise ArgumentError(msg)
        return self.data if which == "data" else self.conservative

    def dielectric_chi2(self, which: str) -> Float[np.ndarray, "3 3 3"]:
        r"""Return the susceptibility in the dielectric frame.

        Parameters
        ----------
        which : str
            ``"data"``, or ``"conservative"`` for the Kleinman-symmetric tensor.

        Returns
        -------
        numpy.ndarray
            :math:`\chi^{(2)}_{ijk} = 2 d_{ijk}`, m/V.
        """
        return point_groups.transform(
            self._tensor(which).chi2, self.frame.setting_to_dielectric
        )

    def dielectric_d(self, which: str) -> Float[np.ndarray, "3 6"]:
        """Return the contracted tensor in the dielectric frame.

        Parameters
        ----------
        which : str
            ``"data"``, or ``"conservative"`` for the Kleinman-symmetric tensor.

        Returns
        -------
        numpy.ndarray
            :math:`d_{il}`, m/V, with the columns :math:`(xx, yy, zz, yz, xz, xy)` of
            the dielectric axes.
        """
        full = point_groups.expand(self._tensor(which).d)
        return point_groups.contract(
            point_groups.transform(full, self.frame.setting_to_dielectric)
        )

    def principal_permittivity(self, wavelength: ArrayLike | float) -> np.ndarray:
        """Return the permittivity along each dielectric axis.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m. The models warn outside their ranges.

        Returns
        -------
        numpy.ndarray
            The complex relative permittivity at :attr:`temperature`, with the axes
            :math:`x, y, z` last.
        """
        # A model shared by two axes is evaluated, and warns, once.
        models = {id(m): m for m in self.axis_models}
        values = {key: m.permittivity(wavelength) for key, m in models.items()}
        return np.stack([values[id(m)] for m in self.axis_models], axis=-1)

    def at_temperature(self, temperature: float) -> "CrystalBundle":
        """Return the crystal at another temperature; its tensor does not change.

        It raises :class:`~optmat.exceptions.DataError` where an axis model does not
        depend on temperature.

        Parameters
        ----------
        temperature : float
            The temperature, K.

        Returns
        -------
        CrystalBundle
            The bundle with every axis model at that temperature.
        """
        if temperature == self.temperature:
            return self
        moved = {id(m): _moved(m, temperature) for m in self.axis_models}
        return dataclasses.replace(
            self,
            axis_models=tuple(moved[id(m)] for m in self.axis_models),
            temperature=float(temperature),
        )

    @property
    def validity(self) -> CrystalValidity:
        """Where all of the axis models hold.

        Returns
        -------
        CrystalValidity
            The joint wavelengths, m, and temperatures, K.
        """
        joint = self.axis_models[0].intervals
        for axis_model in self.axis_models[1:]:
            overlaps = [
                (max(a[0], b[0]), min(a[1], b[1]))
                for a in joint
                for b in axis_model.intervals
            ]
            joint = tuple(o for o in overlaps if o[0] < o[1])
        ranges = [
            getattr(m, "temperature_range", None)
            or (self.temperature, self.temperature)
            for m in self.axis_models
        ]
        return CrystalValidity(
            wavelength_intervals=joint,
            temperature_range=(max(r[0] for r in ranges), min(r[1] for r in ranges)),
        )

    def source(self, which: str) -> str:
        """Return one line saying where a tensor comes from, for a run's record.

        Parameters
        ----------
        which : str
            ``"data"`` or ``"conservative"``.

        Returns
        -------
        str
            The citations, the wavelengths of the measurements, what is known of each
            sign, and at the end this bundle's digest.
        """
        tensor = self._tensor(which)
        values = [c for c in tensor.coefficients if c.state == "value"]
        texts = dict.fromkeys(t for c in values for t in c.source.split("; "))
        nanometres = sorted({w * 1e9 for c in values for w in c.wavelengths})
        signs = [
            f"{c.component} {c.sign if c.state == 'value' else c.state}"
            for c in tensor.coefficients
        ]
        parts = [
            f"{self.frame.material} d tensor, {which}"
            + (f" ({tensor.rule})" if tensor.rule else ""),
            *dict.fromkeys(_citation(t) for t in texts),
            *(
                [f"at {', '.join(f'{w:.6g}' for w in nanometres)} nm"]
                * bool(nanometres)
            ),
            f"signs: {', '.join(signs)}",
            f"optmat crystal_bundle {self.identity.digest}",
        ]
        return "; ".join(" ".join(part.split()) for part in parts)


def _citation(text: str) -> str:
    """Return the citation of a curated dataset's source, or the text itself.

    Parameters
    ----------
    text : str
        ``"<source>/<dataset>"``, or a caller's own account of a source.

    Returns
    -------
    str
        The citation.
    """
    for source_id in source_ids(text):
        with contextlib.suppress(KeyError):  # not a curated source
            return _catalogue.source(source_id).citation
    return text


def _least_trusted(parts: Sequence[Identified]) -> tuple[Status, str]:
    """Return the status of a curated bundle of these parts.

    Parameters
    ----------
    parts : sequence of Identified
        The parts.

    Returns
    -------
    status : str
        The least trusted of their statuses.
    reason : str
        The reasons of the parts that have it.
    """
    worst = _TRUST[max(_TRUST.index(part.status) for part in parts)]
    reasons = dict.fromkeys(p.status_reason for p in parts if p.status == worst)
    return worst, "; ".join(r.rstrip(".") for r in reasons if r)


def load_crystal(path: Path) -> CrystalBundle:
    """Load one crystal record.

    Parameters
    ----------
    path : pathlib.Path
        The record, ``data/solid/crystals/<material>.toml``.

    Returns
    -------
    CrystalBundle
        The crystal. Its status is the least trusted of its parts'.

    Raises
    ------
    DataError
        If the record is malformed, or disagrees with the materials' registry or the
        datasets it names.
    """
    with path.open("rb") as handle:
        record = tomllib.load(handle)
    name = path.stem
    try:
        check_table(record, "the record", _RECORD_KEYS)
        check_table(record["frame"], "frame", _FRAME_KEYS, _FRAME_OPTIONS)
        for sense in record["senses"]:
            check_table(sense, "sense", _SENSE_KEYS, frozenset({"source"}))
        temperature = number(record["temperature_k"], "temperature_k")
    except DataError as exc:
        msg = f"{path.name}: {exc}"
        raise DataError(msg) from exc
    group = record["point_group"]
    if group != material(name).point_group:
        msg = f"{path.name}: point group {group}, but materials.toml says "
        msg += material(name).point_group
        raise DataError(msg)
    fields: dict[str, Any] = {
        key: tuple(value) if isinstance(value, list) else value
        for key, value in record["frame"].items()
    }
    frame = CrystalFrame(
        material=name,
        point_group=group,
        senses=tuple(Sense(**sense) for sense in record["senses"]),
        **fields,
    )
    coefficients = read_coefficients(name, record["coefficients"])
    status, reason = tensor_status(coefficients)
    data = QuadraticTensor(
        name,
        f"quadratic/{name}",
        group,
        coefficients,
        status=status,
        status_reason=reason,
    )
    axis_models = tuple(model(axis_model) for axis_model in record["axis_models"])
    status, reason = _least_trusted((*axis_models, data))
    return CrystalBundle(
        name=f"crystal/{name}",
        frame=frame,
        axis_models=axis_models,
        data=data,
        rule=record["kleinman_rule"],
        temperature=temperature,
        status=status,
        status_reason=reason,
    )


@functools.cache
def _curated(name: str) -> CrystalBundle:
    """Load a curated crystal once.

    Parameters
    ----------
    name : str
        The material's id.

    Returns
    -------
    CrystalBundle
        The crystal.
    """
    return load_crystal(CRYSTALS_DIRECTORY / f"{name}.toml")


def crystal_bundle(name: str) -> CrystalBundle:
    """Return a curated crystal: its axes, linear models and quadratic tensor.

    Parameters
    ----------
    name : str
        The material's id or an alias, such as ``"BBO"``.

    Returns
    -------
    CrystalBundle
        The crystal.

    Raises
    ------
    UnavailableModelError
        If no crystal record is curated for the material.

    Examples
    --------
    >>> crystal_bundle("BBO").frame.axis_names
    ('o', 'o', 'e')
    """
    entry = material(name)
    if (CRYSTALS_DIRECTORY / f"{entry.id}.toml").is_file():
        return _curated(entry.id)
    group = entry.point_group
    if entry.kind != "crystal":
        why = f"it is a {entry.kind}, not a crystal"
    elif group in CENTROSYMMETRIC_POINT_GROUPS:
        why = f"point group {group} is centrosymmetric, so it has no second-order "
        why += "response"
    elif group == "432":
        why = "point group 432 allows no quadratic tensor"
    else:
        why = "no crystal record is curated for it; if it has no inversion centre, "
        why += "build one with CrystalBundle.from_parts"
    msg = f"{entry.id}: {why}"
    raise UnavailableModelError(msg)
