# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""A refractive index at one temperature, and a relation that moves it to others.

Many crystals have a Sellmeier formula at room temperature from one paper and the change
of each index with temperature from another. :class:`ThermoOpticModel` joins the two:

.. math::

    n(\lambda, T) = n_0(\lambda) + (a \lambda + b)(\Delta T + q \Delta T^2),
    \qquad \Delta T = T - T_0,

with :math:`n_0` the base formula, which holds at :math:`T_0`. With :math:`q = 0` it is
a constant :math:`\mathrm{d}n/\mathrm{d}T` at each wavelength.
"""

import dataclasses
import math
import warnings
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import ClassVar

import numpy as np
from jaxtyping import Complex, Float

from optmat.constants import C
from optmat.exceptions import DataError, ModelRangeWarning
from optmat.solid.models.base import Model, complex_index

__all__ = ["ThermoOpticModel"]

_UM = 1e-6


@dataclass(frozen=True)
class ThermoOpticModel(Model):
    """A base formula with a relation for the change of its index with temperature.

    Attributes
    ----------
    base_model : Model
        The formula at the reference temperature, which is its own ``temperature``.
    terms : dict of str to tuple of float
        One value each: ``slope``, a in 1/(K um), and ``constant``, b in 1/K, which give
        the change per kelvin at a vacuum wavelength in um; and ``quadratic``, q in 1/K,
        optional.
    temperature : float
        The temperature the model is evaluated at, K.
    temperature_range : tuple of float
        The temperatures its source supports, K.
    """

    base_model: Model | None = None
    terms: Mapping[str, tuple[float, ...]] = field(default_factory=dict, repr=False)
    temperature: float = math.nan
    temperature_range: tuple[float, float] = (math.nan, math.nan)

    EVALUATION_VERSION: ClassVar[int] = 1
    INPUTS: ClassVar[tuple[str, ...]] = ("intervals", "terms")

    def __post_init__(self) -> None:
        """Check the base formula, the terms and the ranges.

        Raises
        ------
        DataError
            If the base formula is missing, is of another material or axis, states no
            temperature or does not cover every interval of this model; if a term is
            missing or unknown; or if the reference temperature is outside the
            temperature range.
        """
        super().__post_init__()
        base = self.base_model
        problem = ""
        if base is None:
            problem = "needs a base formula"
        elif isinstance(base, ThermoOpticModel):
            problem = f"has the base {base.name}, which is itself a thermo-optic model"
        elif (base.material, base.axis) != (self.material, self.axis):
            problem = f"has the base {base.name}, of another material or axis"
        elif getattr(base, "temperature", None) is None:
            problem = f"has the base {base.name}, which states no temperature"
        elif not all(
            any(b[0] <= own[0] and own[1] <= b[1] for b in base.intervals)
            for own in self.intervals
        ):
            problem = "has wavelengths beyond its base formula's"
        elif (
            not {"slope", "constant"}
            <= set(self.terms)
            <= {"slope", "constant", "quadratic"}
        ) or any(len(values) != 1 for values in self.terms.values()):
            problem = "needs one slope and one constant, and at most one quadratic term"
        else:
            low, high = self.temperature_range
            if not low <= self.reference_temperature <= high:
                problem = f"has its base formula at {self.reference_temperature} K, "
                problem += f"outside {low}-{high} K"
        if problem:
            msg = f"{self.name}: {problem}"
            raise DataError(msg)

    @property
    def reference_temperature(self) -> float:
        """The temperature the base formula holds at.

        Returns
        -------
        float
            The base formula's ``temperature``, K.
        """
        return float(getattr(self.base_model, "temperature", math.nan))

    def _sources(self) -> tuple[str, ...]:
        """Return the source records of the relation and of the base formula.

        Returns
        -------
        tuple of str
            The ids, each once.
        """
        assert self.base_model is not None
        sources = (*super()._sources(), *self.base_model.identity.sources)
        return tuple(dict.fromkeys(sources))

    def at_temperature(self, temperature: float) -> Model:
        """Return the model at another temperature.

        Parameters
        ----------
        temperature : float
            The temperature, K, within :attr:`temperature_range`.

        Returns
        -------
        ThermoOpticModel
            The same relation evaluated at ``temperature`` (typed as its base, for the
            runtime type checker).

        Warns
        -----
        ModelRangeWarning
            If ``temperature`` is outside the range its source supports.
        """
        low, high = self.temperature_range
        if not low <= temperature <= high:
            msg = f"{self.name} evaluated at {temperature} K, outside {low}-{high} K"
            warnings.warn(msg, ModelRangeWarning, stacklevel=2)
        return dataclasses.replace(self, temperature=float(temperature))

    def _interval(self) -> float:
        """Return the temperature interval the relation multiplies.

        Returns
        -------
        float
            The interval dT + q dT^2, K.
        """
        change = self.temperature - self.reference_temperature
        (quadratic,) = self.terms.get("quadratic", (0.0,))
        return change + quadratic * change**2

    def _index(
        self, omega: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        """Return the index at the model's temperature.

        Parameters
        ----------
        omega : numpy.ndarray
            Angular frequency, rad/s.

        Returns
        -------
        numpy.ndarray
            The complex index.
        """
        assert self.base_model is not None
        (slope,), (constant,) = self.terms["slope"], self.terms["constant"]
        per_kelvin = slope * (2 * math.pi * C / omega / _UM) + constant
        base = complex_index(self.base_model._permittivity(omega))
        return np.asarray(base + per_kelvin * self._interval())

    def _permittivity(
        self, omega: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        """Return epsilon = n^2 at the model's temperature.

        Parameters
        ----------
        omega : numpy.ndarray
            Angular frequency, rad/s.

        Returns
        -------
        numpy.ndarray
            The permittivity.
        """
        return np.asarray(self._index(omega) ** 2)

    def _dpermittivity_domega(
        self, omega: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        """Return d epsilon / d omega at the model's temperature.

        Parameters
        ----------
        omega : numpy.ndarray
            Angular frequency, rad/s.

        Returns
        -------
        numpy.ndarray
            The derivative, s/rad.
        """
        assert self.base_model is not None
        base = complex_index(self.base_model._permittivity(omega))
        dbase = self.base_model._dpermittivity_domega(omega) / (2 * base)
        (slope,) = self.terms["slope"]
        # d lambda / d omega = -lambda / omega.
        dlam = -(2 * math.pi * C / omega / _UM) / omega
        return np.asarray(
            2 * self._index(omega) * (dbase + slope * dlam * self._interval())
        )
