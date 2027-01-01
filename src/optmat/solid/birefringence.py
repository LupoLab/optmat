# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The birefringence of a crystal, from the recommended models of its axes (OEP 14).

For two principal axes a and b of a crystal the phase birefringence is
Delta n = n_a - n_b, both indices absolute and at one vacuum wavelength, and the group
birefringence is the same difference of the group indices,
Delta n_g = Delta n - lambda dDelta n/dlambda. For a uniaxial crystal optmat uses
n_e - n_o, which is positive for MgF2 and negative for calcite.

A plate of thickness L that holds both axes in its face retards one ray against the
other by Delta n L/lambda waves, and delays its pulse by Delta n_g L/c. The accuracy is
that of the difference of the two models: an error common to both indices cancels, and
independent errors add in quadrature. The functions return no uncertainty; the manual
page *The window crystals* says what is known for each crystal. LBO's formulas state no
medium and are taken as absolute (TC-1258).
"""

import numpy as np
from jaxtyping import Float
from numpy.typing import ArrayLike

from optmat.exceptions import ArgumentError
from optmat.materials import material as registered
from optmat.solid.models.base import Model
from optmat.solid.models.registry import default_model

__all__ = ["birefringence", "group_birefringence"]


def _pair(material: str, axes: tuple[str, str] | None) -> tuple[Model, Model]:
    """Return the recommended models of two axes of a crystal.

    Parameters
    ----------
    material : str
        The material's id or an alias.
    axes : tuple of str or None
        The two axes, in the order of the difference.

    Returns
    -------
    tuple of Model
        The models of the first and the second axis.

    Raises
    ------
    ArgumentError
        If the material is isotropic, the axes of a biaxial crystal are not given, or
        they are not two different axes of the material.
    """
    crystal = registered(material)
    # default_model ignores the axis of an isotropic material, and the difference would
    # be a silent zero.
    if crystal.optics == "isotropic":
        msg = f"{crystal.id} is isotropic: it has no birefringence"
        raise ArgumentError(msg)
    if axes is None:
        if crystal.optics == "biaxial":
            msg = f"{crystal.id} is biaxial: give the two axes, of "
            msg += ", ".join(crystal.axes)
            raise ArgumentError(msg)
        axes = ("e", "o")
    if len(axes) != 2 or axes[0] == axes[1] or not set(axes) <= set(crystal.axes):
        msg = f"axes {axes!r} are not two different ones of {crystal.id}'s "
        msg += ", ".join(crystal.axes)
        raise ArgumentError(msg)
    return default_model(crystal.id, axes[0]), default_model(crystal.id, axes[1])


def birefringence(
    material: str,
    wavelength: ArrayLike | float,
    axes: tuple[str, str] | None = None,
) -> Float[np.ndarray, "*shape"]:
    """Return the phase birefringence n_a - n_b of a crystal.

    Parameters
    ----------
    material : str
        The material's id or an alias.
    wavelength : array_like or float
        Vacuum wavelength, m; a NaN, a missing value, gives NaN. Each axis's model warns
        (:class:`~optmat.exceptions.ModelRangeWarning`) outside its own range.
    axes : tuple of str, optional
        The axes (a, b), in the order of the difference; ``("e", "o")`` by default for
        a uniaxial crystal, and required for a biaxial one.

    Returns
    -------
    numpy.ndarray
        The signed difference of the real, absolute indices of the two recommended
        models, dimensionless.

    Raises
    ------
    ArgumentError
        If the material is isotropic, the axes of a biaxial crystal are not given, the
        axes are not two different ones of the material, or a wavelength is zero,
        negative or infinite.
    OptmatError
        If the material is unknown, or has no recommended model of an axis.

    Examples
    --------
    >>> print(f"{birefringence('MgF2', 800e-9):.5f}")
    0.01169
    >>> print(f"{birefringence('calcite', 800e-9):.4f}")
    -0.1667
    """
    first, second = _pair(material, axes)
    return np.asarray(
        np.real(first.refractive_index(wavelength))
        - np.real(second.refractive_index(wavelength))
    )


def group_birefringence(
    material: str,
    wavelength: ArrayLike | float,
    axes: tuple[str, str] | None = None,
) -> Float[np.ndarray, "*shape"]:
    """Return the group birefringence n_g,a - n_g,b of a crystal.

    Parameters
    ----------
    material : str
        The material's id or an alias.
    wavelength : array_like or float
        Vacuum wavelength, m; a NaN, a missing value, gives NaN. Each axis's model warns
        (:class:`~optmat.exceptions.ModelRangeWarning`) outside its own range.
    axes : tuple of str, optional
        The axes (a, b), in the order of the difference; ``("e", "o")`` by default for
        a uniaxial crystal, and required for a biaxial one.

    Returns
    -------
    numpy.ndarray
        The signed difference of the group indices of the two recommended models,
        dimensionless: Delta n - lambda dDelta n/dlambda. Over a plate of thickness L
        the pulse along a lags that along b by this times L/c.

    Raises
    ------
    ArgumentError
        If the material is isotropic, the axes of a biaxial crystal are not given, the
        axes are not two different ones of the material, or a wavelength is zero,
        negative or infinite.
    OptmatError
        If the material is unknown, or has no recommended model of an axis.

    Examples
    --------
    >>> print(f"{group_birefringence('MgF2', 800e-9):.5f}")
    0.01205
    """
    first, second = _pair(material, axes)
    return np.asarray(first.group_index(wavelength) - second.group_index(wavelength))
