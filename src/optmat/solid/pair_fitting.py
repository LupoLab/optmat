# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Fitting the birefringence of a paired model to the curated data (OEP 14).

The fit is weighted least squares on the birefringence between two axes of a crystal
(:mod:`optmat.solid.models.paired`). The base axis's model is not changed.

- **Medium:** a birefringence relative to air is multiplied by the index of that air
  (:func:`absolute`). A source whose medium is not stated is refused: an inference is
  the curator's, recorded in the source's record.
- **Temperature:** the data are compared at their own temperature. The model, which
  holds at the fit's, is moved there with one published relation for the change of the
  birefringence (:class:`TemperatureRelation`). One factor, common to all the data and
  with the relation's relative uncertainty as its prior, scales it, so that its error
  enters the covariance as what it is: correlated between the points.
- **Thickness:** a dataset may carry a factor (1 + s) on the birefringence, with a
  prior, for the plate's thickness.
- **Pole:** the infrared pole E is fixed; A, B, C and D are fitted.

**Held-out data** follow the rule of OEP 14, section 8. Each source gets one scale
factor for its crystal, with a prior of :data:`HELD_OUT_SCALE`, from all its sets
together: a source entered in two windows has one factor, so that it cannot absorb a
disagreement that depends on the wavelength. A set passes if that factor lies within the
prior's width and the set's own rms residual after it is below :data:`HELD_OUT_RATIO`
times the source's stated error. A model with a set that fails is
``provisional``, unless its configuration declares a status with a reason that names the
source: the maintainers' decision.
The sets are taken to the fit's temperature with the relation as published, so that the
fit does not adjust them. A held-out set shares no row with the fit, and one from a
source that is also fitted needs a stated reason: a paper may print its measurements
twice, as two indices and as their difference.

The configuration is ``data/solid/pairs/<name>.toml``; ``tools/fit/run_pair.py`` stores
the result as ``data/solid/models/paired/<name>.json``.
"""

import hashlib
import json
import math
import tomllib
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Final

import numpy as np
from jaxtyping import Bool, Float
from scipy import optimize

from optmat import _catalogue
from optmat.datasets import Dataset
from optmat.exceptions import DataError
from optmat.materials import as_material
from optmat.solid import SOLID_DATA_DIRECTORY
from optmat.solid.fitting import air_index
from optmat.solid.models._temperature import stated_temperature
from optmat.solid.models.base import Model
from optmat.solid.models.formulas import published_model
from optmat.solid.models.paired import (
    FREE,
    birefringence_formula,
    birefringence_gradient,
)

__all__ = [
    "EDGE",
    "HELD_OUT_RATIO",
    "HELD_OUT_SCALE",
    "PAIR_DIRECTORY",
    "STORED_DIRECTORY",
    "HeldOut",
    "PairConfig",
    "PairOptions",
    "PairResult",
    "TemperatureRelation",
    "absolute",
    "dumps",
    "fit",
    "load_config",
]

PAIR_DIRECTORY: Final = SOLID_DATA_DIRECTORY / "pairs"
"""The configurations."""
STORED_DIRECTORY: Final = SOLID_DATA_DIRECTORY / "models" / "paired"
"""The stored results."""
HELD_OUT_SCALE: Final = 3e-3
"""The prior (one sigma) of a held-out source's scale factor: how far the birefringence
of two crystals differs."""
HELD_OUT_RATIO: Final = 2.0
"""The largest rms residual of a held-out set that passes, over its stated error."""
EDGE: Final = 5e-4
"""How far, relative, a window must stay clear of a point it leaves out: more than the
2.8e-4 between a wavelength in air and in vacuum, so that "to 2000 nm" cannot drop a row
printed at 2.000 um in air."""


@dataclass(frozen=True)
class PairOptions:
    """How one curated dataset enters a fit, or is compared with it.

    Attributes
    ----------
    key : str
        ``source/dataset`` of a ``birefringence``; or, with ``minus``, of the refractive
        index of one axis.
    minus : str
        The index of the other axis, from the same series of measurements, which is
        subtracted; empty for a ``birefringence``.
    range_nm : tuple of float
        The vacuum-wavelength window used, nm. A window that ends less than
        :data:`EDGE` short of a point is refused.
    sigma : float or None
        The uncertainty used where the dataset states none, of the absolute
        birefringence; refused where it states one for every point.
    stated_error : float or None
        For a held-out set, the stated error of the birefringence that the rule
        compares with, where it is not the rms of the points' uncertainties (two
        indices whose errors the source does not call independent, say).
    scale_sigma : float or None
        The prior (one sigma) of the dataset's scale factor in the fit; None for no
        factor. A held-out source always has :data:`HELD_OUT_SCALE`.
    temperature_k : float or None
        The temperature assumed, K, where the source states none.
    exclude : dict of str to str
        Rows set aside, each with the reason.
    independent : str
        For a held-out set from a source that is also fitted: why it is no copy of the
        fitted data. Empty otherwise.
    """

    key: str
    minus: str = ""
    range_nm: tuple[float, float] = (0.0, math.inf)
    sigma: float | None = None
    stated_error: float | None = None
    scale_sigma: float | None = None
    temperature_k: float | None = None
    exclude: Mapping[str, str] = field(default_factory=dict)
    independent: str = ""


@dataclass(frozen=True)
class TemperatureRelation:
    """How a birefringence changes with temperature.

    The birefringence at t = T - ``zero_k`` differs from that at t = 0 by
    (``constant`` + ``slope_um2`` lambda^2) t (1 + ``quadratic`` t), lambda in um.

    Attributes
    ----------
    constant : float
        The change per kelvin at zero wavelength, 1/K.
    slope_um2 : float
        Its term in the square of the wavelength, 1/(K um^2).
    quadratic : float
        The relative growth of the coefficient with temperature, 1/K.
    zero_k : float
        The temperature t counts from, K.
    relative_sigma : float
        The relative uncertainty of the change: the prior of the fitted factor.
    source : str
        The source record of the relation.
    """

    constant: float
    slope_um2: float
    quadratic: float
    zero_k: float
    relative_sigma: float
    source: str

    def change(
        self, wavelength: Float[np.ndarray, " n"], temperature: float, reference: float
    ) -> Float[np.ndarray, " n"]:
        """Return the birefringence at one temperature less that at another.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelengths, m.
        temperature, reference : float
            The two temperatures, K.

        Returns
        -------
        numpy.ndarray
            The change from ``reference`` to ``temperature``.
        """
        first, second = temperature - self.zero_k, reference - self.zero_k
        interval = (first - second) * (1 + self.quadratic * (first + second))
        per_kelvin = self.constant + self.slope_um2 * (wavelength * 1e6) ** 2
        return np.asarray(per_kelvin * interval)


@dataclass(frozen=True)
class PairConfig:
    """The configuration of a paired model's fit.

    Attributes
    ----------
    name : str
        The configuration's name (its file stem).
    material : str
        The material's id.
    axis : str
        The axis the model gives; the birefringence is its index less the base's.
    base : str
        The base axis's published formula, ``<source>/<formula>``.
    description : str
        What the fit is and why.
    range_nm : tuple of float
        The range the birefringence is stated for, vacuum wavelength, nm.
    temperature_k : float
        The temperature of the model, K, which is that of the base.
    infrared_pole_um2 : float
        The fixed pole E, um^2.
    start : dict of str to float
        The starting values of A, B, C and D.
    relation : TemperatureRelation or None
        The temperature relation; None where all the data are at the fit's temperature.
    fitted, held_out : tuple of PairOptions
        The datasets fitted, and those only compared.
    floor : tuple of tuple of float
        The systematic uncertainty by wavelength, ``(low, high, sigma)``, nm.
    specimen : float
        The relative variation of the birefringence between crystals, one sigma.
    status, status_reason : str
        The status the model declares, and why; empty for none.
    digest : str
        The configuration file's SHA-256.
    """

    name: str
    material: str
    axis: str
    base: str
    description: str
    range_nm: tuple[float, float]
    temperature_k: float
    infrared_pole_um2: float
    start: Mapping[str, float]
    relation: TemperatureRelation | None
    fitted: tuple[PairOptions, ...]
    held_out: tuple[PairOptions, ...]
    floor: tuple[tuple[float, float, float], ...]
    specimen: float
    status: str = ""
    status_reason: str = ""
    digest: str = ""


def _known(entry: Mapping[str, Any], allowed: set[str], where: str) -> None:
    """Refuse a table with keys it does not have.

    Parameters
    ----------
    entry : Mapping
        The table.
    allowed : set of str
        Its keys.
    where : str
        The table, for messages.

    Raises
    ------
    DataError
        If the table has another key.
    """
    unknown = sorted(set(entry) - allowed)
    if unknown:
        msg = f"{where}: unknown keys {unknown}"
        raise DataError(msg)


def _options(entry: Mapping[str, Any], where: str) -> PairOptions:
    """Read one dataset's options.

    Parameters
    ----------
    entry : Mapping
        The ``[[fitted]]`` or ``[[held_out]]`` entry.
    where : str
        The configuration, for messages.

    Returns
    -------
    PairOptions
        The options.

    Raises
    ------
    DataError
        If the entry has unknown keys or names an unknown dataset.
    """
    numbers = ("sigma", "stated_error", "scale_sigma", "temperature_k")
    _known(
        entry,
        {"key", "minus", "range_nm", "exclude", "note", "independent", *numbers},
        where,
    )
    low, high = entry.get("range_nm", (0.0, math.inf))
    options = PairOptions(
        key=str(entry["key"]),
        minus=str(entry.get("minus", "")),
        range_nm=(float(low), float(high)),
        exclude={str(k): str(v) for k, v in entry.get("exclude", {}).items()},
        independent=str(entry.get("independent", "")),
        **{name: float(entry[name]) for name in numbers if name in entry},
    )
    known = _catalogue.by_key()
    for key in filter(None, (options.key, options.minus)):
        if key not in known:
            msg = f"{where}: unknown dataset {key}"
            raise DataError(msg)
    return options


def _infrared_pole(base: Model) -> float:
    """Return the largest pole of a Sellmeier formula.

    Parameters
    ----------
    base : Model
        The formula.

    Returns
    -------
    float
        The pole, um^2; NaN for a model without fixed poles.
    """
    terms = getattr(base, "terms", {})
    poles = (*terms.get("C", ()), *(v**2 for v in terms.get("L", ())))
    return max(poles, default=math.nan)


def _check_uncertainties(config: PairConfig) -> None:
    """Check the sizes of a configuration's uncertainties.

    Parameters
    ----------
    config : PairConfig
        The configuration.

    Raises
    ------
    DataError
        If the floor, the specimen's variation or the relation's relative uncertainty is
        negative or not finite (zero is allowed: a relation known exactly has no fitted
        factor), or a dataset's uncertainty, stated error or prior is not positive.
    """
    relation = config.relation
    sizes = [("specimen", config.specimen)]
    sizes += [(f"floor of {a}-{b} nm", sigma) for a, b, sigma in config.floor]
    if relation is not None:
        sizes.append(("relative_sigma", relation.relative_sigma))
    for what, size in sizes:
        if not (math.isfinite(size) and size >= 0):
            msg = f"{config.name}: {what} is {size}, and must be finite, not negative"
            raise DataError(msg)
    for options in (*config.fitted, *config.held_out):
        for what in ("sigma", "stated_error", "scale_sigma"):
            size = getattr(options, what)
            if size is not None and not (math.isfinite(size) and size > 0):
                msg = f"{config.name}: {options.key}: {what} is {size}, and must be "
                msg += "finite and positive"
                raise DataError(msg)


def _check(config: PairConfig) -> None:
    """Check what a configuration's tables state together.

    Parameters
    ----------
    config : PairConfig
        The configuration.

    Raises
    ------
    DataError
        If the base formula does not exist, or is of another material, at another
        temperature or has another infrared pole; if a starting value is missing, a
        dataset is fitted twice (in either place of a difference) or has a held-out
        set's option; if an uncertainty is negative or not finite; or if the floor does
        not cover the range.
    """
    try:
        base = published_model(config.base)
    except KeyError as exc:
        msg = f"{config.name}: no solid formula named {config.base!r}"
        raise DataError(msg) from exc
    at = stated_temperature(base)
    problem = ""
    if base.material != config.material:
        problem = f"the base is of {base.material}, not {config.material}"
    elif at != config.temperature_k:
        problem = f"the base is at {at} K, not {config.temperature_k} K"
    elif not math.isclose(config.infrared_pole_um2, _infrared_pole(base), rel_tol=1e-6):
        problem = f"infrared_pole_um2 {config.infrared_pole_um2} is not the base's "
        problem += f"largest, {_infrared_pole(base)}"
    elif any(o.stated_error is not None for o in config.fitted):
        problem = "only a held-out set has a stated_error"
    elif any(o.independent for o in config.fitted):
        problem = "only a held-out set is independent of the fit"
    if problem:
        msg = f"{config.name}: {problem}"
        raise DataError(msg)
    if set(config.start) != set(FREE):
        msg = f"{config.name}: start needs A, B, C and D"
        raise DataError(msg)
    _check_uncertainties(config)
    keys = [key for o in config.fitted for key in (o.key, o.minus) if key]
    if len(set(keys)) != len(keys):
        msg = f"{config.name}: a dataset is fitted twice"
        raise DataError(msg)
    reached, high = config.range_nm
    for first, last, _ in sorted(config.floor):
        if first <= reached:
            reached = max(reached, last)
    if reached < high:
        msg = f"{config.name}: the floor does not cover the range"
        raise DataError(msg)


def load_config(name: str | Path) -> PairConfig:
    """Load the configuration of a paired model's fit.

    Parameters
    ----------
    name : str or pathlib.Path
        The name (``data/solid/pairs/<name>.toml``) or a path.

    Returns
    -------
    PairConfig
        The configuration.

    Raises
    ------
    DataError
        If it is malformed or names an unknown dataset or formula.
    """
    path = Path(name)
    if path.suffix != ".toml":
        path = PAIR_DIRECTORY / f"{name}.toml"
    raw = path.read_bytes()
    record = tomllib.loads(raw.decode("utf-8"))
    where = path.name
    texts = ("material", "axis", "description", "status", "status_reason")
    tables = ("model", "temperature", "fitted", "held_out", "floor", "range_nm")
    _known(record, {*texts, *tables, "temperature_k", "specimen"}, where)
    model = record["model"]
    _known(model, {"base", "infrared_pole_um2", "start"}, f"{where} [model]")
    relation = None
    if "temperature" in record:
        names = set(TemperatureRelation.__dataclass_fields__)
        _known(record["temperature"], names, f"{where} [temperature]")
        relation = TemperatureRelation(**record["temperature"])
    low, high = record["range_nm"]
    config = PairConfig(
        name=path.stem,
        material=as_material(record["material"]),
        axis=str(record["axis"]),
        base=str(model["base"]),
        description=str(record.get("description", "")),
        range_nm=(float(low), float(high)),
        temperature_k=float(record["temperature_k"]),
        infrared_pole_um2=float(model["infrared_pole_um2"]),
        start={str(k): float(v) for k, v in model["start"].items()},
        relation=relation,
        fitted=tuple(_options(e, where) for e in record["fitted"]),
        held_out=tuple(_options(e, where) for e in record.get("held_out", [])),
        floor=tuple((float(a), float(b), float(s)) for a, b, s in record["floor"]),
        specimen=float(record["specimen"]),
        status=str(record.get("status", "")),
        status_reason=str(record.get("status_reason", "")),
        digest=hashlib.sha256(raw).hexdigest(),
    )
    _check(config)
    return config


def _medium_index(dataset: Dataset) -> Float[np.ndarray, " n"]:
    """Return the index of the medium a dataset's values are relative to.

    The values times it are absolute, and so are their uncertainties.

    Parameters
    ----------
    dataset : Dataset
        An index or a birefringence.

    Returns
    -------
    numpy.ndarray
        The index at each wavelength; 1 in vacuum.

    Raises
    ------
    DataError
        If the medium is not stated, or the air is not at a room temperature.
    """
    medium = dataset.parameters.get("index_medium")
    if medium not in {"air", "vacuum"}:
        msg = f"{dataset.key}: states no medium, air or vacuum"
        raise DataError(msg)
    given = dataset.parameters
    air = given.get("air_temperature_k", given.get("temperature_k"))
    # The loader checks this for a birefringence, not for an index.
    if medium == "air" and isinstance(air, int | float) and not 273.15 <= air <= 323.15:
        msg = f"{dataset.key}: relative to air at {air} K, which is no room temperature"
        raise DataError(msg)
    return air_index(dataset, dataset.vacuum_wavelength())


def absolute(dataset: Dataset) -> Float[np.ndarray, " n"]:
    """Return a measured birefringence as the difference of two absolute indices.

    A birefringence is relative to air when it is the difference of two indices relative
    to air, or when the wavelength in air was inserted in a retardation. Either way it
    is multiplied by the index of that air, about 1.00027 (OEP 14, section 4.2).

    Parameters
    ----------
    dataset : Dataset
        A ``birefringence``, with ``parameters.index_medium`` ``air`` or ``vacuum``.

    Returns
    -------
    numpy.ndarray
        The absolute birefringence, in the order of the dataset's axes.

    Raises
    ------
    DataError
        If the dataset is of another quantity or its medium is not stated.
    """
    if dataset.quantity != "birefringence":
        msg = f"{dataset.key}: is a {dataset.quantity}, not a birefringence"
        raise DataError(msg)
    return dataset.scaled_values() * _medium_index(dataset)


def _subtracted(
    first: Dataset, second: Dataset
) -> tuple[Float[np.ndarray, " n"], Float[np.ndarray, " n"]]:
    """Return the difference of the indices of two axes, and its uncertainty.

    Parameters
    ----------
    first, second : Dataset
        The indices, at the same wavelengths and conditions.

    Returns
    -------
    tuple of numpy.ndarray
        The absolute birefringence, and the two stated uncertainties, made absolute
        too, in quadrature.

    Raises
    ------
    DataError
        If they are not two indices, or differ in more than the axis.
    """
    if {first.quantity, second.quantity} != {"refractive_index"}:
        msg = f"{first.key} minus {second.key}: not the difference of two indices"
        raise DataError(msg)
    conditions = [
        {k: v for k, v in d.parameters.items() if k != "axis"} | {"of": d.material}
        for d in (first, second)
    ]
    if conditions[0] != conditions[1] or not np.array_equal(
        first.vacuum_wavelength(), second.vacuum_wavelength()
    ):
        msg = f"{first.key} and {second.key} are not one series of measurements: their "
        msg += "wavelengths or their conditions differ"
        raise DataError(msg)
    medium = _medium_index(first)  # the second's too: the conditions are the same
    sigma = np.hypot(first.standard_uncertainty(), second.standard_uncertainty())
    value = first.scaled_values() * medium - second.scaled_values() * medium
    return value, sigma * medium


def _temperature(dataset: Dataset, options: PairOptions, config: PairConfig) -> float:
    """Return the temperature of a dataset's crystal.

    Parameters
    ----------
    dataset : Dataset
        The dataset.
    options : PairOptions
        Its options, which may assume a temperature.
    config : PairConfig
        The configuration.

    Returns
    -------
    float
        The temperature, K.

    Raises
    ------
    DataError
        If neither or both state one, or it is not the fit's and there is no relation.
    """
    stated = dataset.parameters.get("temperature_k")
    given = options.temperature_k
    if isinstance(stated, int | float):
        if given is not None:
            msg = f"{dataset.key}: states its own temperature, {stated} K"
            raise DataError(msg)
        given = float(stated)
    if given is None:
        msg = f"{dataset.key}: states no temperature; set temperature_k in the config"
        raise DataError(msg)
    if config.relation is None and given != config.temperature_k:
        msg = f"{dataset.key}: at {given} K, not {config.temperature_k} K, and the "
        msg += "configuration has no [temperature] relation"
        raise DataError(msg)
    return given


@dataclass(frozen=True)
class _Observations:
    """The points of one dataset: absolute, of the model's axis less the base's."""

    key: str
    wavelength: Float[np.ndarray, " n"]
    value: Float[np.ndarray, " n"]
    sigma: Float[np.ndarray, " n"]
    change: Float[np.ndarray, " n"]
    """The published change from the fit's temperature to the dataset's."""
    scale_sigma: float | None
    rows: frozenset[tuple[str, str]]
    """The key and the row of every value used, of both indices of a difference."""


def _window(dataset: Dataset, options: PairOptions) -> Bool[np.ndarray, " n"]:
    """Return which points of a dataset are used.

    Parameters
    ----------
    dataset : Dataset
        The dataset.
    options : PairOptions
        Its options: the window and the rows set aside.

    Returns
    -------
    numpy.ndarray
        True for each point used.

    Raises
    ------
    DataError
        If a row to set aside does not exist, the window has no points, or it ends just
        short of one.
    """
    wavelength = dataset.vacuum_wavelength()
    for row in options.exclude:
        if row not in dataset.rows:
            msg = f"{dataset.key}: has no row {row} to set aside"
            raise DataError(msg)
    low, high = options.range_nm
    # 1e-12: a point on the window's edge, rounded between nm and m, is inside.
    keep = wavelength >= low * 1e-9 * (1 - 1e-12)
    keep &= wavelength <= high * 1e-9 * (1 + 1e-12)
    allowed = np.array([row not in options.exclude for row in dataset.rows])
    near = wavelength >= low * 1e-9 * (1 - EDGE)
    near &= wavelength <= high * 1e-9 * (1 + EDGE)
    for i in np.flatnonzero(near & ~keep & allowed):
        msg = f"{dataset.key}: row {dataset.rows[i]}, at {wavelength[i] * 1e9:.2f} nm, "
        msg += f"is just outside {low}-{high} nm (in vacuum); move the window's edge"
        raise DataError(msg)
    keep &= allowed
    if not np.any(keep):
        msg = f"{dataset.key}: no points in {low}-{high} nm"
        raise DataError(msg)
    return keep


def _operands(options: PairOptions) -> tuple[Dataset, ...]:
    """Return the datasets an entry uses: a birefringence, or two indices.

    Parameters
    ----------
    options : PairOptions
        The entry.

    Returns
    -------
    tuple of Dataset
        The one or the two.
    """
    keys = filter(None, (options.key, options.minus))
    return tuple(_catalogue.dataset(key) for key in keys)


def _origins(options: PairOptions) -> set[str]:
    """Return the sources that an entry's values come from.

    Parameters
    ----------
    options : PairOptions
        The entry.

    Returns
    -------
    set of str
        The sources of its datasets, and those they reproduce.
    """
    return {
        source for d in _operands(options) for source in (d.source, *d.reproduced_from)
    }


def _check_roles(config: PairConfig) -> None:
    """Check that the fit's data may be fitted, and the held-out data test it.

    Parameters
    ----------
    config : PairConfig
        The configuration.

    Raises
    ------
    DataError
        If a dataset recorded for comparison is fitted, a copy is fitted beside its
        original or another copy, or a held-out set is from a source that is also
        fitted and the configuration does not say why it is independent.
    """
    for options in config.fitted:
        beside = set().union(*(_origins(o) for o in config.fitted if o is not options))
        for d in _operands(options):
            if d.use == "check":
                msg = f"{d.key}: is recorded to be compared, not fitted"
                raise DataError(msg)
            if copied := sorted(beside.intersection(d.reproduced_from)):
                msg = f"{d.key}: a copy, fitted beside {', '.join(copied)}"
                raise DataError(msg)
    fitted = set().union(*(_origins(o) for o in config.fitted))
    for options in config.held_out:
        shared = sorted(fitted & _origins(options))
        if shared and not options.independent:
            msg = f"{config.name}: {options.key} is held out and data are also fitted, "
            msg += f"from {', '.join(shared)}: say in independent why it is no copy"
            raise DataError(msg)


def _observations(
    options: PairOptions, config: PairConfig, base: Model
) -> _Observations:
    """Build a dataset's observations.

    Parameters
    ----------
    options : PairOptions
        How the dataset enters.
    config : PairConfig
        The configuration.
    base : Model
        The base model.

    Returns
    -------
    _Observations
        The points inside the window.

    Raises
    ------
    DataError
        If a dataset is excluded from use, of another material or of other axes, or a
        point has no uncertainty, or every point has one and the configuration gives
        another.
    """
    dataset: Dataset = _catalogue.dataset(options.key)
    where = dataset.key
    if dataset.material != config.material:
        msg = f"{where}: of {dataset.material}, not {config.material}"
        raise DataError(msg)
    operands = _operands(options)
    for operand in operands:
        if operand.use == "excluded":
            msg = f"{operand.key}: is excluded from use by its record"
            raise DataError(msg)
    if options.minus:
        other = operands[1]
        value, sigma = _subtracted(dataset, other)
        axes = (str(dataset.parameters["axis"]), str(other.parameters["axis"]))
    else:
        value = absolute(dataset)
        sigma = dataset.standard_uncertainty() * _medium_index(dataset)
        first, second = dataset.parameters["axes"]  # pyright: ignore[reportGeneralTypeIssues]
        axes = (str(first), str(second))
    if axes == (base.axis, config.axis):
        value = -value
    elif axes != (config.axis, base.axis):
        msg = f"{where}: axes {axes[0]} and {axes[1]}, not {config.axis} and "
        msg += base.axis
        raise DataError(msg)
    wavelength = dataset.vacuum_wavelength()
    if options.sigma is not None:
        if np.all(np.isfinite(sigma)):
            msg = f"{where}: states its own uncertainty; remove sigma from the config"
            raise DataError(msg)
        sigma = np.where(np.isfinite(sigma), sigma, options.sigma)
    keep = _window(dataset, options)
    if not np.all(np.isfinite(sigma[keep]) & (sigma[keep] > 0)):
        msg = f"{where}: points without an uncertainty; set sigma in the config"
        raise DataError(msg)
    temperature = _temperature(dataset, options, config)
    change = np.zeros(len(wavelength))
    if config.relation is not None:
        change = config.relation.change(wavelength, temperature, config.temperature_k)
    return _Observations(
        key=where,
        wavelength=wavelength[keep],
        value=value[keep],
        sigma=sigma[keep],
        change=change[keep],
        scale_sigma=options.scale_sigma,
        rows=frozenset(
            (operand.key, row)
            for operand in operands
            for row in np.array(operand.rows)[keep].tolist()
        ),
    )


@dataclass(frozen=True)
class HeldOut:
    """A held-out dataset against the fitted birefringence.

    Attributes
    ----------
    key : str
        The dataset, and the one subtracted from it, if any.
    range_nm : tuple of float
        The window compared, nm.
    points : int
        The points compared.
    before, after : tuple of float
        The rms and the largest size of the residuals, as the data stand and after the
        scale factor.
    scale : float
        The scale factor of the source's crystal, less one: the same for all its sets.
    stated : float
        The source's stated error: that of the configuration, or the rms of the points'
        uncertainties.
    passes : bool
        Whether the set passes the rule of OEP 14, section 8.
    """

    key: str
    range_nm: tuple[float, float]
    points: int
    before: tuple[float, float]
    after: tuple[float, float]
    scale: float
    stated: float
    passes: bool


def _size(residual: np.ndarray) -> tuple[float, float]:
    """Return the rms and the largest size of some residuals.

    Parameters
    ----------
    residual : numpy.ndarray
        The residuals.

    Returns
    -------
    tuple of float
        The two.
    """
    return float(np.sqrt(np.mean(residual**2))), float(np.max(np.abs(residual)))


def _crystal_scale(
    sets: Sequence[_Observations], coefficients: Mapping[str, float]
) -> float:
    """Return the scale factor of a held-out source's crystal, less one.

    Parameters
    ----------
    sets : sequence of _Observations
        The points of all the source's held-out sets.
    coefficients : Mapping of str to float
        The fitted coefficients.

    Returns
    -------
    float
        The least-squares factor with its prior: linear, so in closed form.
    """
    product, square = 0.0, 1 / HELD_OUT_SCALE**2
    for observed in sets:
        model = birefringence_formula(coefficients, observed.wavelength)
        residual = observed.value - observed.change - model
        product += float(np.sum(model * residual / observed.sigma**2))
        square += float(np.sum((model / observed.sigma) ** 2))
    return product / square


def _compare(
    options: PairOptions,
    observed: _Observations,
    coefficients: Mapping[str, float],
    scale: float,
) -> HeldOut:
    """Compare one held-out dataset with the fitted birefringence.

    Parameters
    ----------
    options : PairOptions
        The dataset's options.
    observed : _Observations
        Its points.
    coefficients : Mapping of str to float
        The fitted coefficients.
    scale : float
        The scale factor of the source's crystal, less one.

    Returns
    -------
    HeldOut
        The comparison.
    """
    model = birefringence_formula(coefficients, observed.wavelength)
    residual = observed.value - observed.change - model
    before, after = _size(residual), _size(residual - scale * model)
    stated = options.stated_error
    if stated is None:
        stated = _size(observed.sigma)[0]
    return HeldOut(
        key=options.key + (f" minus {options.minus}" if options.minus else ""),
        range_nm=options.range_nm,
        points=len(model),
        before=before,
        after=after,
        scale=scale,
        stated=stated,
        passes=abs(scale) <= HELD_OUT_SCALE and after[0] < HELD_OUT_RATIO * stated,
    )


@dataclass(frozen=True)
class PairResult:
    """A fitted birefringence with its statistics.

    Attributes
    ----------
    config : PairConfig
        The configuration.
    coefficients : dict of str to float
        A, B, C and D, fitted, and E, fixed.
    scales : dict of str to float
        The fitted scale factor of each dataset that has one, less one.
    temperature_factor : float
        The factor on the published change with temperature; 1 where it is not fitted.
    parameters : tuple of str
        The unknowns, in the order of the covariance.
    covariance : numpy.ndarray
        Their covariance, Birge-scaled when the reduced chi-squared exceeds 1.
    chi2 : float
        The total chi-squared, priors included.
    dof : int
        Degrees of freedom.
    residuals : dict of str to tuple
        The points, the chi-squared, and the rms and largest residual of each fitted
        dataset.
    held_out : tuple of HeldOut
        The comparison with each held-out dataset.
    """

    config: PairConfig
    coefficients: Mapping[str, float]
    scales: Mapping[str, float]
    temperature_factor: float
    parameters: tuple[str, ...]
    covariance: Float[np.ndarray, "p p"]
    chi2: float
    dof: int
    residuals: Mapping[str, tuple[int, float, float, float]]
    held_out: tuple[HeldOut, ...]


class _Problem:
    """The weighted residuals of a fit and their exact Jacobian.

    The unknowns are A, B, C and D, then each scale factor less one, then the
    temperature factor less one. A prior is one more residual.

    Parameters
    ----------
    config : PairConfig
        The configuration.
    observed : sequence of _Observations
        The fitted datasets' points.
    """

    def __init__(self, config: PairConfig, observed: Sequence[_Observations]) -> None:
        self.observed = observed
        self.infrared_pole = config.infrared_pole_um2
        self.priors = {
            f"scale {o.key}": o.scale_sigma for o in observed if o.scale_sigma
        }
        relation = config.relation
        moved = any(np.any(o.change) for o in observed)
        if relation is not None and relation.relative_sigma > 0 and moved:
            self.priors["temperature_factor"] = relation.relative_sigma
        self.names = (*FREE, *self.priors)

    def coefficients(self, x: np.ndarray) -> dict[str, float]:
        """Return the coefficients of a vector of the unknowns.

        Parameters
        ----------
        x : numpy.ndarray
            The unknowns.

        Returns
        -------
        dict of str to float
            A to D, and the fixed E.
        """
        free = dict(zip(FREE, map(float, x), strict=False))
        return free | {"E": self.infrared_pole}

    def raw(self, x: np.ndarray) -> list[np.ndarray]:
        """Return each dataset's residuals, model less data, not weighted.

        Parameters
        ----------
        x : numpy.ndarray
            The unknowns.

        Returns
        -------
        list of numpy.ndarray
            One array per dataset.
        """
        values = dict(zip(self.names, x, strict=True))
        coefficients = self.coefficients(x)
        warming = 1 + values.get("temperature_factor", 0.0)
        return [
            birefringence_formula(coefficients, o.wavelength)
            * (1 + values.get(f"scale {o.key}", 0.0))
            + warming * o.change
            - o.value
            for o in self.observed
        ]

    def residuals(self, x: np.ndarray) -> np.ndarray:
        """Return the weighted residuals of the data, then the priors'.

        Parameters
        ----------
        x : numpy.ndarray
            The unknowns.

        Returns
        -------
        numpy.ndarray
            The residuals.
        """
        parts = [r / o.sigma for r, o in zip(self.raw(x), self.observed, strict=True)]
        widths = np.array(list(self.priors.values()))
        return np.concatenate([*parts, x[len(FREE) :] / widths])

    def jacobian(self, x: np.ndarray) -> np.ndarray:
        """Return the derivatives of :meth:`residuals` by the unknowns.

        Parameters
        ----------
        x : numpy.ndarray
            The unknowns.

        Returns
        -------
        numpy.ndarray
            One row per residual.
        """
        coefficients = self.coefficients(x)
        blocks = []
        for o in self.observed:
            block = np.zeros((len(o.wavelength), len(x)))
            gradient = birefringence_gradient(coefficients, o.wavelength)
            factor = 1.0
            for column, name in enumerate(self.names):
                if name == f"scale {o.key}":
                    factor += x[column]
                    block[:, column] = birefringence_formula(coefficients, o.wavelength)
                elif name == "temperature_factor":
                    block[:, column] = o.change
            block[:, : len(FREE)] = factor * gradient.T
            blocks.append(block / o.sigma[:, None])
        priors = np.zeros((len(self.priors), len(x)))
        priors[:, len(FREE) :] = np.diag([1 / s for s in self.priors.values()])
        return np.concatenate([*blocks, priors])


def fit(config: PairConfig) -> PairResult:
    """Fit the birefringence of a configuration, and compare the held-out data.

    Parameters
    ----------
    config : PairConfig
        The configuration.

    Returns
    -------
    PairResult
        The coefficients, their covariance and the statistics.

    Raises
    ------
    DataError
        If a dataset cannot be used, a row is both fitted and held out, the points are
        too few or do not determine every unknown, or the solver does not converge.
    """
    _check_roles(config)
    base = published_model(config.base)
    problem = _Problem(config, [_observations(o, config, base) for o in config.fitted])
    held = [_observations(o, config, base) for o in config.held_out]
    for h in held:
        for o in problem.observed:
            if shared := {key for key, _ in h.rows & o.rows}:
                msg = f"{config.name}: rows of {', '.join(sorted(shared))} are both "
                msg += "fitted and held out"
                raise DataError(msg)
    points = sum(len(o.value) for o in problem.observed)
    if points <= len(FREE):
        msg = (
            f"{config.name}: {points} points cannot determine {len(FREE)} coefficients"
        )
        raise DataError(msg)
    x0 = np.array([config.start[k] for k in FREE] + [0.0] * len(problem.priors))
    # The natural scale of each unknown: its own size, or its prior's width.
    size = [max(abs(config.start[k]), 1e-3) for k in FREE]
    solution = optimize.least_squares(
        problem.residuals,
        x0,
        jac=problem.jacobian,  # pyright: ignore[reportArgumentType]
        x_scale=np.array(size + list(problem.priors.values())),
        xtol=1e-15,
        ftol=1e-15,
        gtol=1e-15,
    )
    if not solution.success:
        msg = f"{config.name}: the fit did not converge: {solution.message}"
        raise DataError(msg)
    x = solution.x
    chi2 = float(solution.fun @ solution.fun)
    dof = len(solution.fun) - len(x)
    # From the singular values of the Jacobian with columns of unit length: the
    # coefficients are correlated to 0.9999, and forming its square would lose digits.
    jacobian = problem.jacobian(x)
    length = np.linalg.norm(jacobian, axis=0)
    length[length == 0] = 1.0  # an unknown without effect, which the rank shows
    # The pseudo-inverse would drop a free direction and state a small uncertainty.
    rank = np.linalg.matrix_rank(jacobian / length)
    if rank < len(x):
        msg = f"{config.name}: the data do not determine the {len(x)} unknowns "
        msg += f"({', '.join(problem.names)}): only {rank} combinations of them"
        raise DataError(msg)
    inverse = np.linalg.pinv(jacobian / length) / length[:, None]
    covariance = inverse @ inverse.T * max(chi2 / dof, 1.0)
    coefficients = problem.coefficients(x)
    values = dict(zip(problem.names, map(float, x), strict=True))
    sources = [o.key.split("/")[0] for o in config.held_out]
    crystals = {
        name: _crystal_scale(
            [h for h, s in zip(held, sources, strict=True) if s == name], coefficients
        )
        for name in sources
    }
    residuals = {}
    for o, raw in zip(problem.observed, problem.raw(x), strict=True):
        part = float(np.sum((raw / o.sigma) ** 2))
        residuals[o.key] = (len(raw), part, *_size(raw))
    return PairResult(
        config=config,
        coefficients=coefficients,
        scales={
            o.key: values[f"scale {o.key}"] for o in problem.observed if o.scale_sigma
        },
        temperature_factor=1 + values.get("temperature_factor", 0.0),
        parameters=problem.names,
        covariance=covariance,
        chi2=chi2,
        dof=dof,
        residuals=residuals,
        held_out=tuple(
            _compare(options, observed, coefficients, crystals[source])
            for options, observed, source in zip(
                config.held_out, held, sources, strict=True
            )
        ),
    )


def dumps(result: PairResult) -> str:
    """Serialise a fit's result as JSON text.

    Parameters
    ----------
    result : PairResult
        The result.

    Returns
    -------
    str
        Indented JSON, which :func:`optmat.solid.models.paired.from_record` reads: the
        coefficients at full precision, the covariance, the statistics, the comparison
        with the held-out data and the configuration's digest.

    Raises
    ------
    DataError
        If a held-out set fails and the configuration declares a status without naming
        its source in the reason.
    """
    config = result.config
    sources = [o.key.split("/")[0] for o in config.fitted]
    if config.relation is not None:
        sources.append(config.relation.source)
    record: dict[str, Any] = {
        "name": config.name,
        "material": config.material,
        "axis": config.axis,
        "base": config.base,
        "config_sha256": config.digest,
        "temperature_k": config.temperature_k,
        "range_nm": list(config.range_nm),
        "sources": list(dict.fromkeys(sources)),
        "coefficients": dict(result.coefficients),
        "parameters": list(result.parameters),
        "covariance": result.covariance.tolist(),
        "scales": dict(result.scales),
        "temperature_factor": result.temperature_factor,
        "chi2": result.chi2,
        "dof": result.dof,
        "floor": [list(band) for band in config.floor],
        "specimen": config.specimen,
        "residuals": {k: list(v) for k, v in result.residuals.items()},
        "held_out": [
            asdict(h) | {"range_nm": [_finite(v) for v in h.range_nm]}
            for h in result.held_out
        ],
    }
    failed = [h.key for h in result.held_out if not h.passes]
    if config.status:
        unnamed = [k for k in failed if k.split("/")[0] not in config.status_reason]
        if unnamed:
            msg = (
                f"{config.name}: the status_reason of {config.status!r} does not name "
            )
            msg += f"held-out data that fail: {', '.join(unnamed)}"
            raise DataError(msg)
        record |= {"status": config.status, "status_reason": config.status_reason}
    elif failed:
        reason = (
            f"held-out data fail the rule of OEP 14, section 8: {', '.join(failed)}"
        )
        record |= {"status": "provisional", "status_reason": reason}
    return json.dumps(record, indent=1, allow_nan=False) + "\n"


def _finite(value: float) -> float | None:
    """Return a number, or None where a window is open, which JSON can hold.

    Parameters
    ----------
    value : float
        The number.

    Returns
    -------
    float or None
        The number, None if infinite.
    """
    return value if math.isfinite(value) else None
