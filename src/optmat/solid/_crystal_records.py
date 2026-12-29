# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The coefficients of a crystal record, read from the curated datasets (OEP 9).

A record's ``[coefficients.<component>]`` entry names a dataset, a wavelength and what
is known of the sign. This is the one place where a printed value becomes SI, where
``chi2`` becomes ``d``, where a ratio is multiplied by its reference and where a
source's axis labels are mapped to the setting's.
"""

import math
import re
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any, Final

import numpy as np

from optmat import _catalogue
from optmat._axes import signed_axes
from optmat.datasets import Dataset, SourceFrame
from optmat.exceptions import DataError
from optmat.solid import point_groups
from optmat.solid.quadratic import Coefficient, component_index

__all__ = ["read_coefficients"]

_REASONED: Final = frozenset({"state", "reason", "register"})
_REQUIRED: Final = frozenset({"state", "dataset", "wavelength_nm", "sign", "sense"})
_OPTIONAL: Final = frozenset({"times", "reason", "register", "notes"})
_UNITS: Final[dict[str, float]] = {"pm/V": 1e-12, "m/V": 1.0, "1": 1.0}
_COEFFICIENT: Final = "second_order_coefficient"
_RATIO: Final = "second_order_coefficient_ratio"
_ENTRY: Final = re.compile(r"TC-\d+")


@dataclass(frozen=True)
class _Row:
    """One value of a dataset, in the setting of the crystal's point group.

    Attributes
    ----------
    value : float
        The value, m/V, or a ratio.
    relative : float
        Its relative standard uncertainty; NaN where none is stated.
    wavelengths : tuple of float
        The vacuum wavelengths, m.
    """

    value: float
    relative: float
    wavelengths: tuple[float, ...]


def read_coefficients(
    material: str, entries: Mapping[str, Mapping[str, Any]]
) -> tuple[Coefficient, ...]:
    """Return the coefficients of a crystal record.

    Parameters
    ----------
    material : str
        The crystal's material id.
    entries : mapping
        The record's ``[coefficients]`` tables, by component.

    Returns
    -------
    tuple of Coefficient
        The coefficients, in the record's order.

    Raises
    ------
    DataError
        If an entry is malformed, or does not suit the dataset it names.
    """
    found: dict[str, Coefficient] = {}
    # A ratio needs its reference, so the entries that name one are read last.
    for name in sorted(entries, key=lambda n: "times" in entries[n]):
        try:
            found[name] = _coefficient(material, name, entries[name], found)
        except DataError as exc:
            msg = f"{material} {name}: {exc}"
            raise DataError(msg) from exc
    return tuple(found[name] for name in entries)


def _coefficient(
    material: str,
    name: str,
    entry: Mapping[str, Any],
    found: Mapping[str, Coefficient],
) -> Coefficient:
    """Return one coefficient.

    Parameters
    ----------
    material : str
        The crystal's material id.
    name : str
        The component, in the setting.
    entry : mapping
        Its entry.
    found : mapping
        The coefficients read so far.

    Returns
    -------
    Coefficient
        The coefficient.

    Raises
    ------
    DataError
        If the entry is malformed.
    """
    _check_entry(entry)
    register = str(entry.get("register", ""))
    if entry["state"] != "value":
        return Coefficient(
            name, str(entry["state"]), reason=str(entry["reason"]), register=register
        )
    dataset = _catalogue.dataset(entry["dataset"])
    _check_dataset(dataset, material, ratio="times" in entry)
    row = _row(dataset, float(entry["wavelength_nm"]))
    parameters = dataset.parameters
    frames = _catalogue.source(dataset.source).frames
    component, turn = _in_setting(
        str(parameters["component"]), frames[str(parameters["frame"])]
    )
    if component != name:
        msg = f"{dataset.key} gives {component} of the setting"
        raise DataError(msg)
    value, relative, method = turn * row.value, row.relative, _method(parameters)
    sources = [dataset.key]
    if "times" in entry:
        reference = _reference(dataset, material, entry, found, frames)
        value *= reference.value * reference.turn
        relative = math.hypot(relative, reference.relative)
        method = f"relative to {entry['times']}"
        sources.append(reference.source)
    sense = 1.0 if entry["sense"] == "+" else -1.0
    if parameters["sign"] == "unknown":
        value = sense * abs(value)
    elif value * sense < 0:
        msg = f"the sense {entry['sense']!r} contradicts the sign {dataset.key} states"
        raise DataError(msg)
    if entry["sign"] == "measured" and parameters["sign"] != "measured":
        msg = f"the source does not measure the sign of {dataset.key}"
        raise DataError(msg)
    temperature = parameters.get("temperature_k")
    return Coefficient(
        component=name,
        state="value",
        value=value,
        sign=str(entry["sign"]),
        uncertainty=abs(value) * relative,
        level=dataset.uncertainty.level,
        wavelengths=row.wavelengths,
        temperature=(
            float(temperature) if isinstance(temperature, int | float) else math.nan
        ),
        method=method,
        source="; ".join(sources),
        reason=str(entry.get("reason", "")),
        register=register,
        notes=str(entry.get("notes", "")),
    )


def _check_entry(entry: Mapping[str, Any]) -> None:
    """Check an entry's keys, its sense and its register entry.

    Parameters
    ----------
    entry : mapping
        The entry.

    Raises
    ------
    DataError
        If a key is missing or unknown, the sense is not a sign, or a decision has no
        register entry.
    """
    if "state" not in entry:
        msg = "an entry needs its state"
        raise DataError(msg)
    value = entry["state"] == "value"
    required = _REQUIRED if value else _REASONED
    unknown = set(entry) - required - (_OPTIONAL if value else frozenset())
    if unknown:
        msg = f"unknown keys {sorted(unknown)}"
        raise DataError(msg)
    if not required <= set(entry):
        msg = f"the entry lacks {sorted(required - set(entry))}"
        raise DataError(msg)
    if value and entry["sense"] not in {"+", "-"}:
        msg = f"the sense is '+' or '-', not {entry['sense']!r}"
        raise DataError(msg)
    decided = not value or entry["sign"] == "chosen"
    if decided and not _ENTRY.fullmatch(str(entry.get("register", ""))):
        msg = "a decision names its register entry, TC-n"
        raise DataError(msg)


def _check_dataset(dataset: Dataset, material: str, *, ratio: bool) -> None:
    """Check that a dataset can give a coefficient.

    Parameters
    ----------
    dataset : Dataset
        The dataset.
    material : str
        The crystal's material id.
    ratio : bool
        Whether the entry multiplies it by a reference.

    Raises
    ------
    DataError
        If it is of another quantity, material or unit.
    """
    problem = ""
    if dataset.quantity not in {_COEFFICIENT, _RATIO}:
        problem = f"is a {dataset.quantity}: a check of a tensor, never an input"
    elif dataset.material != material:
        problem = f"is for {dataset.material}"
    elif dataset.unit not in _UNITS:
        problem = f"is in {dataset.unit}, which is not converted"
    elif ratio and dataset.quantity != _RATIO:
        problem = "is not a ratio, so nothing multiplies it"
    elif not ratio and dataset.quantity == _RATIO:
        problem = "is a ratio: name the coefficient it multiplies with 'times'"
    if problem:
        msg = f"{dataset.key} {problem}"
        raise DataError(msg)


def _row(dataset: Dataset, wavelength_nm: float) -> _Row:
    """Return a dataset's value at one wavelength, in SI and as ``d``.

    Parameters
    ----------
    dataset : Dataset
        The dataset.
    wavelength_nm : float
        The vacuum wavelength, nm: the first of the interaction's.

    Returns
    -------
    _Row
        The value.

    Raises
    ------
    DataError
        If the dataset has no value there, or several.
    """
    wavelength = wavelength_nm * 1e-9
    if dataset.abscissa == "none":
        stated: Any = dataset.parameters["wavelengths_nm"]
        given = tuple(float(w) * 1e-9 for w in stated)
        at = np.full(len(dataset), given[0])
        # Second-harmonic generation is described by its fundamental alone.
        wavelengths = given[:1] if dataset.parameters["process"] == "shg" else given
    else:
        at = dataset.vacuum_wavelength()
        wavelengths = (wavelength,)
    # 0.852 um and 852 nm are not the same float; 1e-6 is far below any two rows' gap.
    (rows,) = np.nonzero(np.isclose(at, wavelength, rtol=1e-6, atol=0))
    if len(rows) != 1:
        msg = f"{dataset.key} has no single value at {wavelength_nm:g} nm"
        raise DataError(msg)
    printed = float(dataset.scaled_values()[rows[0]])
    half = 0.5 if dataset.parameters.get("convention") == "chi2" else 1.0
    return _Row(
        value=printed * _UNITS[dataset.unit] * half,
        relative=float(dataset.standard_uncertainty()[rows[0]]) / abs(printed),
        wavelengths=wavelengths,
    )


def _in_setting(component: str, frame: SourceFrame) -> tuple[str, float]:
    """Return a source's component by its name in the setting.

    Parameters
    ----------
    component : str
        The component, in the source's axes.
    frame : SourceFrame
        Those axes.

    Returns
    -------
    component : str
        The component of the setting that it is.
    sign : float
        1, or -1 where the map reverses it.
    """
    unit = np.zeros((3, 6))
    unit[component_index(component)] = 1.0
    # The rows of the map are the source's axes in the setting, so its transpose takes
    # a vector from the source's axes to the setting's.
    to_setting = signed_axes(frame.setting, "XYZ", frame.id).T
    turned = point_groups.contract(
        point_groups.transform(point_groups.expand(unit), to_setting)
    )
    ((row, column),) = np.argwhere(turned != 0)
    return f"d{row + 1}{column + 1}", float(turned[row, column])


def _method(parameters: Mapping[str, object]) -> str:
    """Return how a coefficient was obtained.

    Parameters
    ----------
    parameters : mapping
        The dataset's parameters.

    Returns
    -------
    str
        ``"absolute"``, or the reference it was scaled to.
    """
    if "reference_value" not in parameters:
        return "absolute"
    return (
        f"relative to {parameters['reference_material']} "
        f"{parameters['reference_component']} = {parameters['reference_value']}"
    )


@dataclass(frozen=True)
class _Reference:
    """The coefficient that a ratio multiplies.

    Attributes
    ----------
    value : float
        Its value, m/V.
    turn : float
        -1 where the source's label of it is reversed in the setting, else 1.
    relative : float
        Its relative standard uncertainty.
    source : str
        Its datasets.
    """

    value: float
    turn: float
    relative: float
    source: str


def _reference(
    dataset: Dataset,
    material: str,
    entry: Mapping[str, Any],
    found: Mapping[str, Coefficient],
    frames: Mapping[str, SourceFrame],
) -> _Reference:
    """Return the coefficient a ratio multiplies.

    Parameters
    ----------
    dataset : Dataset
        The ratio.
    material : str
        The crystal's material id.
    entry : mapping
        The ratio's entry in the crystal record.
    found : mapping
        The coefficients read so far.
    frames : mapping
        The frames of the ratio's source.

    Returns
    -------
    _Reference
        The reference.

    Raises
    ------
    DataError
        If the entry names another coefficient than the ratio's reference, one with no
        value, or one at another wavelength.
    """
    times, parameters = str(entry["times"]), dataset.parameters
    component, turn = _in_setting(
        str(parameters["reference_component"]),
        frames[str(parameters["reference_frame"])],
    )
    reference = found.get(times)
    if reference is None or reference.state != "value":
        msg = f"{times} has no value for {dataset.key} to multiply"
        raise DataError(msg)
    if (parameters["reference_material"], component) != (material, times):
        msg = f"{dataset.key} is relative to {parameters['reference_material']} "
        msg += f"{component}, not {times}"
        raise DataError(msg)
    stated: Any = parameters.get("reference_wavelength_nm", entry["wavelength_nm"])
    if not math.isclose(reference.wavelengths[0], stated * 1e-9, rel_tol=1e-6):
        msg = f"the reference of {dataset.key} was measured at {stated:g} nm, "
        msg += f"{times} is at {reference.wavelengths[0] * 1e9:g} nm"
        raise DataError(msg)
    return _Reference(
        value=reference.value,
        turn=turn,
        relative=reference.uncertainty / abs(reference.value),
        source=reference.source,
    )
