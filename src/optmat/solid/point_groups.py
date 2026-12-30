# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""The noncentrosymmetric point groups, and what they allow of a quadratic tensor.

Each group is given by its generators, as proper or improper rotation matrices, in one
fixed *setting* :math:`(X, Y, Z)`, a right-handed Cartesian frame (OEP 9, section 4.3):

- the principal (highest-order) axis is :math:`Z`; for :math:`\bar{4}`,
  :math:`\bar{4}2m` and :math:`\bar{4}3m` it is a four-fold inversion axis, and for
  :math:`222` and :math:`23` a two-fold axis;
- a mirror of :math:`3m`, :math:`4mm`, :math:`6mm`, :math:`\bar{6}m2` and :math:`mm2`
  is normal to :math:`X` (and, in :math:`mm2`, a second one to :math:`Y`);
- a two-fold axis normal to :math:`Z` (:math:`32`, :math:`422`, :math:`\bar{4}2m`,
  :math:`622`, :math:`222`) lies along :math:`X`;
- the two-fold axis of :math:`2` and the mirror normal of :math:`m` are along
  :math:`Y`.

A rank-3 tensor :math:`d_{ijk}`, symmetric in :math:`jk`, is invariant under the group
when :math:`d_{ijk} = R_{ia} R_{jb} R_{kc} d_{abc}` for every element :math:`R`. The
invariant tensors form a linear subspace; its projector is the group average of
:math:`R \otimes R \otimes R`. An entry that every invariant tensor leaves at zero is
**forbidden** by symmetry. The patterns agree with Boyd, *Nonlinear Optics*, 4th ed.
(2020), Table 1.5.2 and Fig. 1.5.3.

A setting leaves some rotations open: they map the group onto itself but change the
tensor's coefficients, so a crystal's frame must say how each is settled
(:func:`residual_freedom`).

The contracted index :math:`l` of :math:`d_{il}` follows the order
:math:`(xx, yy, zz, yz, xz, xy)`.
"""

import functools
import itertools
from dataclasses import dataclass
from typing import Final

import numpy as np
from jaxtyping import Float

from optmat.exceptions import ArgumentError

__all__ = [
    "CONTRACTED",
    "EVALUATION_VERSION",
    "POINT_GROUPS",
    "Freedom",
    "allowed",
    "contract",
    "elements",
    "expand",
    "invariant_projector",
    "residual_freedom",
    "transform",
]

EVALUATION_VERSION: Final = 1
"""Raised whenever this module's evaluation changes its output."""

CONTRACTED: Final[tuple[tuple[int, int], ...]] = (
    (0, 0),
    (1, 1),
    (2, 2),
    (1, 2),
    (0, 2),
    (0, 1),
)
"""The index pair :math:`(j, k)` of each contracted column, zero-based."""


def _rotation_z(order: int) -> np.ndarray:
    """Return the proper rotation by 2 pi / order about z.

    Parameters
    ----------
    order : int
        The order of the axis.

    Returns
    -------
    numpy.ndarray
        The 3x3 rotation.
    """
    angle = 2 * np.pi / order
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


_E: Final = np.eye(3)
_MX: Final = np.diag([-1.0, 1.0, 1.0])  # the mirror normal to x
_MY: Final = np.diag([1.0, -1.0, 1.0])  # the mirror normal to y
_MZ: Final = np.diag([1.0, 1.0, -1.0])  # the mirror normal to z
_C2X: Final = np.diag([1.0, -1.0, -1.0])
_C2Y: Final = np.diag([-1.0, 1.0, -1.0])
_S4Z: Final = -_rotation_z(4)  # rotation by 90 degrees about z, then inversion
_C3_111: Final = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])

POINT_GROUPS: Final[dict[str, tuple[np.ndarray, ...]]] = {
    "1": (_E,),
    "2": (_C2Y,),  # monoclinic, two-fold axis along y
    "m": (_MY,),  # monoclinic, mirror normal to y
    "222": (_C2X, _C2Y),
    "mm2": (_MX, _MY),
    "4": (_rotation_z(4),),
    "-4": (_S4Z,),
    "422": (_rotation_z(4), _C2X),
    "4mm": (_rotation_z(4), _MX),
    "-42m": (_S4Z, _C2X),
    "3": (_rotation_z(3),),
    "32": (_rotation_z(3), _C2X),
    "3m": (_rotation_z(3), _MX),
    "6": (_rotation_z(6),),
    "-6": (_rotation_z(3), _MZ),
    "622": (_rotation_z(6), _C2X),
    "6mm": (_rotation_z(6), _MX),
    "-6m2": (_rotation_z(3), _MZ, _MX),
    "23": (_rotation_z(2), _C3_111),
    "-43m": (_S4Z, _C3_111),
}
"""The generators of each noncentrosymmetric point group in this module's setting.

The cubic group 432 is noncentrosymmetric but allows no quadratic tensor; it and the
centrosymmetric groups are not listed.
"""


@dataclass(frozen=True, eq=False)
class Freedom:
    """A rotation of the axes that a point group's setting leaves open.

    Attributes
    ----------
    name : str
        The rotation, such as ``"180 deg about Z"``.
    rotation : numpy.ndarray
        The 3x3 rotation; for a continuous freedom, one example of it.
    continuous : bool
        Whether every angle about the axis is open, and not this rotation alone.
    """

    name: str
    rotation: Float[np.ndarray, "3 3"]
    continuous: bool = False


def _freedom(name: str, rotation: np.ndarray, *, continuous: bool = False) -> Freedom:
    """Return a freedom whose rotation is read-only.

    Parameters
    ----------
    name : str
        The rotation's name.
    rotation : numpy.ndarray
        The rotation.
    continuous : bool, optional
        Whether every angle is open.

    Returns
    -------
    Freedom
        The freedom.
    """
    rotation = rotation.copy()
    rotation.setflags(write=False)
    return Freedom(name, rotation, continuous)


_HALF_X: Final = _freedom("180 deg about X", _C2X)
_HALF_Y: Final = _freedom("180 deg about Y", _C2Y)
_HALF_Z: Final = _freedom("180 deg about Z", _rotation_z(2))
_QUARTER_Z: Final = _freedom("90 deg about Z", _rotation_z(4))
_THIRD_111: Final = _freedom("120 deg about [111]", _C3_111)
_ANY_Z: Final = _freedom("any rotation about Z", _rotation_z(24), continuous=True)

_FREEDOMS: Final[dict[str, tuple[Freedom, ...]]] = {
    "222": (_QUARTER_Z, _THIRD_111),
    "mm2": (_HALF_X, _QUARTER_Z),
    "3": (_ANY_Z, _HALF_X),
    "-4": (_ANY_Z, _HALF_X),
    "-6": (_ANY_Z, _HALF_X),
    "4": (_HALF_X,),
    "6": (_HALF_X,),
    "3m": (_HALF_Z, _HALF_Y),
    "32": (_HALF_Z,),
    "-6m2": (_HALF_Z,),
    "4mm": (_HALF_X,),
    "6mm": (_HALF_X,),
    "-42m": (_QUARTER_Z,),
    "23": (_QUARTER_Z,),
    "-43m": (_QUARTER_Z,),
    "422": (),
    "622": (),
}


def residual_freedom(group: str) -> tuple[Freedom, ...]:
    """Return the rotations that a group's setting leaves open.

    They generate every proper rotation that maps the group onto itself and can change
    a coefficient of its quadratic tensor. A rotation that changes none is not listed:
    any rotation about :math:`Z` keeps the tensors of :math:`4` and :math:`6`.

    Parameters
    ----------
    group : str
        A key of :data:`POINT_GROUPS`.

    Returns
    -------
    tuple of Freedom
        The generators; empty where the setting settles every sign.

    Raises
    ------
    ArgumentError
        For an unknown group, or for ``1``, ``2`` and ``m``, whose dielectric axes
        their symmetry does not fix.

    Examples
    --------
    >>> [f.name for f in residual_freedom("3m")]
    ['180 deg about Z', '180 deg about Y']
    """
    _known(group)
    if group not in _FREEDOMS:
        msg = f"the axes of point group {group!r} (triclinic or monoclinic) are not "
        msg += "fixed by its symmetry"
        raise ArgumentError(msg)
    return _FREEDOMS[group]


def _known(group: str) -> None:
    """Refuse a group that is not listed.

    Parameters
    ----------
    group : str
        The point group.

    Raises
    ------
    ArgumentError
        If it is not a key of :data:`POINT_GROUPS`.
    """
    if group not in POINT_GROUPS:
        msg = f"no quadratic tensor is listed for point group {group!r}; known: "
        msg += ", ".join(POINT_GROUPS)
        raise ArgumentError(msg)


@functools.cache
def elements(group: str) -> tuple[np.ndarray, ...]:
    """Return every element of a point group, generated from its generators.

    Parameters
    ----------
    group : str
        A key of :data:`POINT_GROUPS` (Hermann-Mauguin, ``-`` for the bar).

    Returns
    -------
    tuple of numpy.ndarray
        The distinct 3x3 orthogonal matrices.

    Raises
    ------
    ArgumentError
        For an unknown group.

    Examples
    --------
    >>> len(elements("3m")), len(elements("mm2")), len(elements("-43m"))
    (6, 4, 24)
    """
    _known(group)
    found = [np.eye(3)]
    frontier = [np.eye(3)]
    while frontier:
        new = []
        for a, g in itertools.product(frontier, POINT_GROUPS[group]):
            product = g @ a
            if not any(np.allclose(product, b, atol=1e-12) for b in found):
                found.append(product)
                new.append(product)
        frontier = new
    for element in found:
        element.setflags(write=False)
    return tuple(found)


def expand(d: Float[np.ndarray, "3 6"]) -> Float[np.ndarray, "3 3 3"]:
    """Return the full tensor :math:`d_{ijk}` of a contracted :math:`d_{il}`.

    Parameters
    ----------
    d : numpy.ndarray
        The contracted tensor, columns :math:`(xx, yy, zz, yz, xz, xy)`.

    Returns
    -------
    numpy.ndarray
        The full tensor, symmetric in its last two indices.
    """
    full = np.zeros((3, 3, 3))
    for column, (j, k) in enumerate(CONTRACTED):
        full[:, j, k] = d[:, column]
        full[:, k, j] = d[:, column]
    return full


def contract(full: Float[np.ndarray, "3 3 3"]) -> Float[np.ndarray, "3 6"]:
    """Return the contracted :math:`d_{il}` of a tensor symmetric in jk.

    Parameters
    ----------
    full : numpy.ndarray
        The full tensor :math:`d_{ijk}`.

    Returns
    -------
    numpy.ndarray
        The contracted tensor.
    """
    return np.stack([full[:, j, k] for j, k in CONTRACTED], axis=1)


def transform(
    full: Float[np.ndarray, "3 3 3"], rotation: Float[np.ndarray, "3 3"]
) -> Float[np.ndarray, "3 3 3"]:
    """Return :math:`R_{ia} R_{jb} R_{kc} d_{abc}`.

    Parameters
    ----------
    full : numpy.ndarray
        The full tensor in the old frame.
    rotation : numpy.ndarray
        The orthogonal matrix whose columns are the old basis vectors in the new frame.

    Returns
    -------
    numpy.ndarray
        The tensor in the new frame.
    """
    return np.einsum("ia,jb,kc,abc->ijk", rotation, rotation, rotation, full)


@functools.cache
def invariant_projector(group: str) -> np.ndarray:
    """Return the projector onto the group's invariant contracted tensors.

    Parameters
    ----------
    group : str
        A key of :data:`POINT_GROUPS`.

    Returns
    -------
    numpy.ndarray
        An 18x18 matrix acting on the flattened contracted tensor (row-major 3x6).
    """
    columns = []
    for n in range(18):
        unit = np.zeros(18)
        unit[n] = 1.0
        full = expand(unit.reshape(3, 6))
        average = np.mean([transform(full, r) for r in elements(group)], axis=0)
        columns.append(contract(average).ravel())
    projector = np.array(columns).T
    projector[np.abs(projector) < 1e-12] = 0.0
    projector.setflags(write=False)
    return projector


def allowed(group: str) -> np.ndarray:
    """Return which contracted entries the group allows to be nonzero.

    Parameters
    ----------
    group : str
        A key of :data:`POINT_GROUPS`.

    Returns
    -------
    numpy.ndarray
        A 3x6 boolean array; False marks a symmetry-forbidden entry.

    Examples
    --------
    >>> allowed("3m").astype(int)
    array([[0, 0, 0, 0, 1, 1],
           [1, 1, 0, 1, 0, 0],
           [1, 1, 1, 0, 0, 0]])
    """
    return np.any(invariant_projector(group) != 0, axis=1).reshape(3, 6)
