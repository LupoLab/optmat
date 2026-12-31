# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""One axis of a crystal as another axis's model plus a fitted birefringence (OEP 14).

A birefringence measured directly is known far better than the difference of two
measured indices. :class:`PairedModel` keeps that accuracy: with
:math:`\tilde n_b` the model of the base axis (the ordinary one, say),

.. math::

    \tilde n_a = \tilde n_b + \Delta n, \qquad
    \Delta n(\lambda) = A + \frac{B \lambda^2}{\lambda^2 - C}
    + \frac{D \lambda^2}{\lambda^2 - E},

with :math:`\lambda` the vacuum wavelength in um. Everything is absolute and at one
temperature. :math:`\Delta n` is an interpolation formula; its terms are not to be read
as oscillators. It is real, so the paired axis has the absorption of its base: the model
is for ranges where the crystal is transparent and dichroism is negligible. An error of
the base common to both axes cancels in the birefringence.

The pairs are fitted by :mod:`optmat.solid.pair_fitting` (``tools/fit/run_pair.py``) and
stored in ``data/solid/models/paired/<name>.json``. They are named ``fit/<name>``, as
the other fits are.
"""

import dataclasses
import functools
import json
import math
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any, ClassVar, Final

import numpy as np
from jaxtyping import Complex, Float
from numpy.typing import ArrayLike

from optmat.constants import C
from optmat.exceptions import DataError, OptmatError
from optmat.identity import parse_status
from optmat.solid import SOLID_DATA_DIRECTORY
from optmat.solid.models._defaults import curated
from optmat.solid.models._temperature import stated_temperature
from optmat.solid.models.base import Model, complex_index
from optmat.solid.models.formulas import published_model

__all__ = [
    "COEFFICIENTS",
    "FREE",
    "PairedModel",
    "birefringence_formula",
    "birefringence_gradient",
    "from_record",
    "paired_models",
]

COEFFICIENTS: Final = ("A", "B", "C", "D", "E")
"""The coefficients of the birefringence: A, B and D dimensionless, C and E in um^2."""
FREE: Final = COEFFICIENTS[:4]
"""The fitted ones; E is fixed at the infrared pole of the base formula."""

_UM = 1e-6
_NM = 1e-9


def birefringence_formula(
    coefficients: Mapping[str, float], wavelength: Float[np.ndarray, "*shape"]
) -> Float[np.ndarray, "*shape"]:
    """Return the birefringence A + B L/(L - C) + D L/(L - E), L = lambda^2.

    Parameters
    ----------
    coefficients : Mapping of str to float
        The coefficients of :data:`COEFFICIENTS`.
    wavelength : numpy.ndarray
        Vacuum wavelength, m.

    Returns
    -------
    numpy.ndarray
        The birefringence, dimensionless.

    Examples
    --------
    >>> terms = {"A": 0.001, "B": 0.01, "C": 0.01, "D": 0.0, "E": 100.0}
    >>> print(f"{birefringence_formula(terms, np.array(500e-9)):.6f}")
    0.011417
    """
    square = (wavelength / _UM) ** 2
    return np.asarray(
        coefficients["A"]
        + coefficients["B"] * square / (square - coefficients["C"])
        + coefficients["D"] * square / (square - coefficients["E"])
    )


def birefringence_gradient(
    coefficients: Mapping[str, float], wavelength: Float[np.ndarray, " n"]
) -> Float[np.ndarray, "4 n"]:
    """Return the derivatives of the birefringence by A, B, C and D.

    Parameters
    ----------
    coefficients : Mapping of str to float
        The coefficients of :data:`COEFFICIENTS`.
    wavelength : numpy.ndarray
        Vacuum wavelengths, m.

    Returns
    -------
    numpy.ndarray
        One row per coefficient of :data:`FREE`.
    """
    square = (wavelength / _UM) ** 2
    ultraviolet = square / (square - coefficients["C"])
    return np.array(
        [
            np.ones_like(square),
            ultraviolet,
            coefficients["B"] * ultraviolet / (square - coefficients["C"]),
            square / (square - coefficients["E"]),
        ]
    )


def _overlap(
    base: Model, birefringence_range: tuple[float, float], name: str
) -> tuple[tuple[float, float], ...]:
    """Return the intervals a base model and a birefringence share.

    Parameters
    ----------
    base : Model
        The base model.
    birefringence_range : tuple of float
        The range of the birefringence, vacuum wavelength, m.
    name : str
        The pair, for messages.

    Returns
    -------
    tuple of tuple of float
        The shared intervals, m.

    Raises
    ------
    DataError
        If they share none.
    """
    low, high = birefringence_range
    shared = tuple(
        (max(low, first), min(high, last))
        for first, last in base.intervals
        if max(low, first) < min(high, last)
    )
    if not shared:
        msg = f"{name}: the birefringence and {base.name} have no wavelength in common"
        raise DataError(msg)
    return shared


@dataclass(frozen=True)
class PairedModel(Model):
    """One axis of a crystal: a base axis's model plus a fitted birefringence.

    Attributes
    ----------
    base_model : Model
        The model of the base axis, at this model's temperature.
    coefficients : dict of str to float
        A, B and D (dimensionless), C and E (um^2) of the birefringence
        n(this axis) - n(base axis).
    birefringence_range : tuple of float
        The range the birefringence is fitted for, vacuum wavelength, m. The model's
        own range is its overlap with the base's.
    temperature : float
        The temperature of both axes, K.
    data_sources : tuple of str
        The source records of the birefringence.
    covariance : numpy.ndarray
        The covariance of A, B, C and D.
    reduced_chi2 : float
        The fit's reduced chi-squared.
    floor : tuple of tuple of float
        A systematic uncertainty of the birefringence by wavelength,
        ``(low, high, sigma)``, m and dimensionless: what the covariance does not show.
    specimen : float
        The relative variation of the birefringence between crystals, one sigma.

    Its overrides are the base model, the coefficients (any subset, merged into the
    fit's) and the birefringence's range. The model's range is rebuilt from them, and
    the stated uncertainties are dropped. An override of this axis does not change the
    base axis's own model, nor the reverse.
    """

    base_model: Model | None = None
    coefficients: Mapping[str, float] = field(default_factory=dict, repr=False)
    birefringence_range: tuple[float, float] = (math.nan, math.nan)
    temperature: float = math.nan
    data_sources: tuple[str, ...] = ()
    covariance: Float[np.ndarray, "4 4"] = field(
        default_factory=lambda: np.full((4, 4), math.nan), repr=False
    )
    reduced_chi2: float = math.nan
    floor: tuple[tuple[float, float, float], ...] = field(default=(), repr=False)
    specimen: float = math.nan

    EVALUATION_VERSION: ClassVar[int] = 1
    INPUTS: ClassVar[tuple[str, ...]] = (
        "base_model",
        "birefringence_range",
        "coefficients",
    )
    DERIVED: ClassVar[tuple[str, ...]] = (
        *Model.DERIVED,
        "covariance",
        "floor",
        "intervals",
        "reduced_chi2",
        "specimen",
    )

    def __post_init__(self) -> None:
        """Check the base model, its temperature, the coefficients and the range.

        Raises
        ------
        DataError
            If the base model is missing, is not of another axis of the same material,
            or is at another temperature or states none; if a coefficient is missing,
            unknown or not finite, or puts a pole in the model's range; if the floor or
            the specimen's variation is negative or infinite; or if the range is not the
            overlap of the base's and the birefringence's.
        """
        super().__post_init__()
        base = self.base_model
        if base is None:
            msg = f"{self.name}: a paired model needs a base model"
            raise DataError(msg)
        problem = ""
        at = stated_temperature(base)
        if base.material != self.material:
            problem = f"has the base {base.name}, of another material"
        elif not base.axis or base.axis == self.axis:
            problem = f"has the base {base.name}, not another axis of {self.material}"
        elif at is None:
            problem = f"has the base {base.name}, which states no temperature"
        elif at != self.temperature:
            problem = f"has the base {base.name} at {at} K, not {self.temperature} K"
        elif unusable := self._unusable_numbers():
            problem = unusable
        elif self.intervals != _overlap(base, self.birefringence_range, self.name):
            problem = "has a range that is not the overlap of its base's and its "
            problem += "birefringence's"
        else:
            low, high = self.wavelength_range
            for name in ("C", "E"):
                pole = math.sqrt(max(self.coefficients[name], 0.0))
                if low / _UM <= pole <= high / _UM:
                    problem = f"has a pole at {pole:g} um, in its range"
        if problem:
            msg = f"{self.name}: {problem}"
            raise DataError(msg)

    def _unusable_numbers(self) -> str:
        """Return what is wrong with the coefficients or the uncertainties.

        Returns
        -------
        str
            The problem, empty if there is none.
        """
        if set(self.coefficients) != set(COEFFICIENTS):
            return f"needs the coefficients {', '.join(COEFFICIENTS)}"
        if not all(map(math.isfinite, self.coefficients.values())):
            return "needs finite coefficients"
        if not all(math.isfinite(sigma) and sigma >= 0 for *_, sigma in self.floor):
            return "needs a floor that is finite, not negative"
        if self.specimen < 0 or math.isinf(self.specimen):  # NaN: none is stated
            return "needs a specimen term that is finite, not negative"
        return ""

    def _sources(self) -> tuple[str, ...]:
        """Return the source records of the base and of the birefringence.

        Returns
        -------
        tuple of str
            The ids, each once.
        """
        assert self.base_model is not None
        sources = (*self.base_model.identity.sources, *self.data_sources)
        return tuple(dict.fromkeys(sources))

    def _override(self, changes: Mapping[str, Any]) -> "PairedModel":
        """Return the pair with some inputs changed, its range rebuilt.

        Parameters
        ----------
        changes : Mapping
            Inputs to new values; ``coefficients`` names any of them.

        Returns
        -------
        PairedModel
            The rebuilt model.

        Raises
        ------
        OptmatError
            If ``coefficients`` names one the birefringence does not have.
        """
        changed = dict(changes)
        new = changed.get("coefficients", {})
        unknown = sorted(set(new) - set(COEFFICIENTS))
        if unknown:
            msg = f"{self.name} has no coefficient {', '.join(unknown)}"
            raise OptmatError(msg)
        changed["coefficients"] = dict(self.coefficients) | {
            k: float(v) for k, v in new.items()
        }
        base = changed.get("base_model", self.base_model)
        span = changed.get("birefringence_range", self.birefringence_range)
        changed["intervals"] = _overlap(base, span, self.name)
        return super()._override(changed)

    def _stated_uncertainty(self) -> Mapping[str, Any]:
        """Return the uncertainties, which an override drops.

        Returns
        -------
        Mapping
            The covariance, the reduced chi-squared and the specimen's variation, NaN,
            and no floor.
        """
        return {
            "covariance": np.full((4, 4), math.nan),
            "reduced_chi2": math.nan,
            "floor": (),
            "specimen": math.nan,
        }

    def birefringence(
        self, wavelength: ArrayLike | float, *, warn: bool = True
    ) -> Float[np.ndarray, "*shape"]:
        """Return the birefringence n(this axis) - n(base axis).

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m.
        warn : bool, optional
            Warn outside the model's range; True by default.

        Returns
        -------
        numpy.ndarray
            The signed difference of the absolute indices, to full precision.

        Raises
        ------
        ArgumentError
            If a wavelength is not positive and finite.
        """
        omega = self._omega(wavelength, warn=warn)
        vacuum = np.asarray(2 * math.pi * C / omega)
        return birefringence_formula(self.coefficients, vacuum)

    def birefringence_sigma(
        self, wavelength: ArrayLike | float
    ) -> tuple[Float[np.ndarray, "*shape"], Float[np.ndarray, "*shape"]]:
        """Return the two one-sigma uncertainties of the birefringence.

        They are kept apart because they answer different questions: how well the
        measured crystals' birefringence is known, and how far another crystal may be
        from them. For an arbitrary piece, combine them in quadrature. Neither is the
        uncertainty of the index, which is the base model's own.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m.

        Returns
        -------
        tuple of numpy.ndarray
            The fit's, its covariance and its systematic floor in quadrature; and the
            specimen's, its relative variation times the birefringence. Both are of the
            birefringence itself, dimensionless. Both are NaN outside the model's range
            or the wavelengths of the floor, and for a model with overrides.
        """
        omega = self._omega(wavelength, warn=False)
        vacuum = np.atleast_1d(np.asarray(2 * math.pi * C / omega))
        floor = np.full(vacuum.shape, math.nan)
        for low, high, sigma in self.floor:
            # 1e-12: the rounding of a band's edge between nm, m and rad/s.
            inside = (vacuum >= low * (1 - 1e-12)) & (vacuum <= high * (1 + 1e-12))
            floor[inside] = np.fmax(floor[inside], sigma)
        floor[np.atleast_1d(self.outside(wavelength))] = math.nan
        gradient = birefringence_gradient(self.coefficients, vacuum.ravel())
        variance = np.einsum("in,ij,jn->n", gradient, self.covariance, gradient)
        fit = np.sqrt(variance.reshape(vacuum.shape) + floor**2)
        size = np.abs(birefringence_formula(self.coefficients, vacuum))
        specimen = np.where(np.isnan(floor), math.nan, self.specimen * size)
        shape = np.shape(omega)
        return fit.reshape(shape), specimen.reshape(shape)

    def _permittivity(
        self, omega: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        """Return epsilon = (n_b + Delta n)^2.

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

    def _index(
        self, omega: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        """Return n_b + Delta n.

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
        base = complex_index(self.base_model._permittivity(omega))
        vacuum = np.asarray(2 * math.pi * C / omega)
        return np.asarray(base + birefringence_formula(self.coefficients, vacuum))

    def _dpermittivity_domega(
        self, omega: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        """Return d epsilon / d omega.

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
        square = (2 * math.pi * C / omega / _UM) ** 2
        # d/dL of L/(L - P) is -P/(L - P)^2, and dL/d omega = -2 L/omega.
        slope = sum(
            2 * self.coefficients[size] * pole * square / (square - pole) ** 2
            for size, pole in (
                ("B", self.coefficients["C"]),
                ("D", self.coefficients["E"]),
            )
        )
        return np.asarray(2 * self._index(omega) * (dbase + slope / omega))


def from_record(record: Mapping[str, Any]) -> PairedModel:
    """Build a paired model from its stored record.

    Parameters
    ----------
    record : Mapping
        The record :func:`optmat.solid.pair_fitting.dumps` writes.

    Returns
    -------
    PairedModel
        The model, named ``fit/<name>``.

    Raises
    ------
    DataError
        If the base formula does not exist, or the model refuses it or the
        coefficients.
    """
    name = f"fit/{record['name']}"
    try:
        base = published_model(record["base"])
    except KeyError as exc:
        msg = f"{name}: no solid formula named {record['base']!r}"
        raise DataError(msg) from exc
    low, high = (float(v) * _NM for v in record["range_nm"])
    intervals = _overlap(base, (low, high), name)
    sources = tuple(str(s) for s in record["sources"])
    standing: dict[str, Any] = {}
    if "status" in record:
        status, reason = parse_status(record, name, default="comparison")
        standing = {"status": status, "status_reason": reason}
    return PairedModel(
        material=str(record["material"]),
        name=name,
        citation=(
            f"optmat fit {record['name']} (OEP 14): {base.citation}, plus a "
            f"birefringence from {', '.join(sources)}"
        ),
        wavelength_range=(intervals[0][0], intervals[-1][1]),
        kind="fitted",
        axis=str(record["axis"]),
        intervals=intervals,
        base_model=base,
        coefficients={str(k): float(v) for k, v in record["coefficients"].items()},
        birefringence_range=(low, high),
        temperature=float(record["temperature_k"]),
        data_sources=sources,
        # The scale factors of the datasets follow the coefficients.
        covariance=np.asarray(record["covariance"], dtype=float)[:4, :4],
        reduced_chi2=record["chi2"] / record["dof"],
        floor=tuple(
            (float(a) * _NM, float(b) * _NM, float(sigma))
            for a, b, sigma in record["floor"]
        ),
        specimen=float(record["specimen"]),
        **standing,
    )


@functools.cache
def paired_models() -> dict[str, PairedModel]:
    """Return every stored pair as a model, named ``fit/<name>``.

    Returns
    -------
    dict of str to PairedModel
        The models. A recommended one gives the recommendation's reason, then the one
        its configuration declares, if any: a held-out set that fails is named there.
    """
    out = {}
    for path in sorted((SOLID_DATA_DIRECTORY / "models" / "paired").glob("*.json")):
        pair = from_record(json.loads(path.read_text(encoding="utf-8")))
        out[pair.name] = pair
    stated = curated(out)
    for name, pair in out.items():
        reason = stated[name].status_reason
        if pair.status_reason not in reason:
            both = f"{reason}; {pair.status_reason}"
            stated[name] = dataclasses.replace(stated[name], status_reason=both)
    return stated
