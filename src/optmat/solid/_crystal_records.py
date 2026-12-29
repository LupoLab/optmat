# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The coefficients of a crystal record, read from the curated datasets (OEP 9).

A record's ``[coefficients.<component>]`` entry names a dataset, a wavelength and what
is known of the sign. This is the one place where a printed value becomes SI, where
``chi2`` becomes ``d``, where a ratio is multiplied by its reference and where a
source's axis labels are mapped to the setting's.

A ratio's reference, ``times``, is a coefficient of the same crystal, or the dataset of
another crystal's (its key contains ``/``). A magnitude may take its sign from another
paper, ``sign_source``: a dataset that states the sign of the component relative to a
coefficient whose own sign is the frame's convention.
"""

import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Any, Final

import numpy as np

from optmat import _catalogue
from optmat._axes import signed_axes
from optmat.datasets import Dataset, SourceFrame
from optmat.exceptions import DataError, OptmatError
from optmat.materials import material as registered
from optmat.solid import point_groups
from optmat.solid.quadratic import Coefficient, component_index

__all__ = ["check_table", "number", "read_coefficients"]

_REASONED: Final = frozenset({"state", "reason", "register"})
_REQUIRED: Final = frozenset({"state", "dataset", "wavelength_nm", "sign", "sense"})
_OPTIONAL: Final = frozenset(
    {
        "times",
        "times_wavelength_nm",
        "times_register",
        "sign_source",
        "reason",
        "register",
        "notes",
    }
)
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
    uncertainty : float
        Its standard uncertainty, in the value's unit; NaN where none is stated.
    wavelengths : tuple of float
        The vacuum wavelengths, m.
    """

    value: float
    uncertainty: float
    wavelengths: tuple[float, ...]


def check_table(
    table: object,
    what: str,
    required: frozenset[str],
    optional: frozenset[str] = frozenset(),
) -> None:
    """Check the keys of a record's table.

    Parameters
    ----------
    table : object
        What the record holds.
    what : str
        What it is, for error messages.
    required, optional : frozenset of str
        The keys it must and may have.

    Raises
    ------
    DataError
        If it is not a table, or a key is missing or unknown.
    """
    if not isinstance(table, Mapping):
        msg = f"{what} is a table, not {table!r}"
        raise DataError(msg)
    unknown = set(table) - required - optional
    if unknown:
        msg = f"{what} has unknown keys {sorted(unknown)}"
        raise DataError(msg)
    if not required <= set(table):
        msg = f"{what} lacks {sorted(required - set(table))}"
        raise DataError(msg)


def number(value: object, what: str) -> float:
    """Return a record's number as a float.

    Parameters
    ----------
    value : object
        What the record holds.
    what : str
        What it is, for error messages.

    Returns
    -------
    float
        The number.

    Raises
    ------
    DataError
        If it is not a number.
    """
    if isinstance(value, bool) or not isinstance(value, int | float):
        msg = f"{what} is a number, not {value!r}"
        raise DataError(msg)
    return float(value)


def read_coefficients(
    material: str, group: str, entries: Mapping[str, Any]
) -> tuple[Coefficient, ...]:
    """Return the coefficients of a crystal record.

    Parameters
    ----------
    material : str
        The crystal's material id.
    group : str
        Its point group, whose setting the components refer to.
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
    for name in sorted(
        entries, key=lambda n: isinstance(entries[n], Mapping) and "times" in entries[n]
    ):
        try:
            found[name] = _coefficient(material, group, name, entries[name], found)
        except OptmatError as exc:
            msg = f"{material} {name}: {exc}"
            raise DataError(msg) from exc
    # The evidence for a sign may be relative to any coefficient, so it comes last.
    for name in entries:
        if "sign_source" in entries[name]:
            try:
                found[name] = _with_sign(material, group, entries[name], name, found)
            except OptmatError as exc:
                msg = f"{material} {name}: {exc}"
                raise DataError(msg) from exc
    return tuple(found[name] for name in entries)


def _coefficient(
    material: str,
    group: str,
    name: str,
    entry: Any,
    found: Mapping[str, Coefficient],
) -> Coefficient:
    """Return one coefficient.

    Parameters
    ----------
    material : str
        The crystal's material id.
    group : str
        Its point group.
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
    dataset = _dataset(str(entry["dataset"]))
    _check_dataset(dataset, material)
    if ("times" in entry) != (dataset.quantity == _RATIO):
        msg = f"{dataset.key} "
        msg += (
            "is a ratio: name the coefficient it multiplies with 'times'"
            if dataset.quantity == _RATIO
            else "is not a ratio, so nothing multiplies it"
        )
        raise DataError(msg)
    wavelength_nm = number(entry["wavelength_nm"], "wavelength_nm")
    row = _row(dataset, wavelength_nm)
    parameters = dataset.parameters
    frames = _catalogue.source(dataset.source).frames
    component, turn = _in_setting(
        str(parameters["component"]), frames[str(parameters["frame"])], group
    )
    if component != name:
        msg = f"{dataset.key} gives {component} of the setting"
        raise DataError(msg)
    value, uncertainty, method = turn * row.value, row.uncertainty, _method(parameters)
    sources = [dataset.key]
    if "times" in entry:
        reference, reference_turn = _reference(
            dataset, material, group, entry, found, frames
        )
        # Absolute, not relative, so that a printed zero keeps its uncertainty.
        uncertainty = math.hypot(
            value * reference.uncertainty, reference.value * uncertainty
        )
        value *= reference.value * reference_turn
        method = f"relative to {reference.method or entry['times']}"
        if "times_wavelength_nm" in entry:
            method += f" at {entry['times_wavelength_nm']:g} nm"
            method += f" ({entry['times_register']})"
        sources.append(reference.source)
    sense = 1.0 if entry["sense"] == "+" else -1.0
    if parameters["sign"] == "unknown":
        # Coefficient refuses "-" for a sign that the record leaves unknown.
        value = sense * abs(value) + 0.0  # no negative zero
    elif value * sense < 0:
        msg = f"the sense {entry['sense']!r} contradicts the sign {dataset.key} states"
        raise DataError(msg)
    if (
        entry["sign"] == "measured"
        and parameters["sign"] != "measured"
        and "sign_source" not in entry
    ):
        msg = f"the source does not measure the sign of {dataset.key}"
        raise DataError(msg)
    temperature = parameters.get("temperature_k")
    return Coefficient(
        component=name,
        state="value",
        value=value,
        sign=str(entry["sign"]),
        uncertainty=uncertainty,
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


def _check_entry(entry: Any) -> None:
    """Check an entry's keys, its sense and its register entry.

    Parameters
    ----------
    entry : mapping
        The entry.

    Raises
    ------
    DataError
        If a key is missing or unknown, the sense is not a sign, a decision has no
        register entry, or a key is given without the one it belongs to.
    """
    if not isinstance(entry, Mapping) or "state" not in entry:
        msg = f"an entry is a table with its state, not {entry!r}"
        raise DataError(msg)
    value = entry["state"] == "value"
    check_table(
        entry,
        "the entry",
        _REQUIRED if value else _REASONED,
        _OPTIONAL if value else frozenset(),
    )
    if value and entry["sense"] not in {"+", "-"}:
        msg = f"the sense is '+' or '-', not {entry['sense']!r}"
        raise DataError(msg)
    decided = not value or entry["sign"] == "chosen"
    if decided and not _ENTRY.fullmatch(str(entry.get("register", ""))):
        msg = "a decision names its register entry, TC-n"
        raise DataError(msg)
    elsewhere = {"times_wavelength_nm", "times_register"} & set(entry)
    if elsewhere and len(elsewhere) != 2:
        msg = "a reference at another wavelength has both times_wavelength_nm and "
        msg += "times_register"
        raise DataError(msg)
    if elsewhere and "times" not in entry:
        msg = "times_wavelength_nm is given without 'times'"
        raise DataError(msg)
    if elsewhere and not _ENTRY.fullmatch(str(entry["times_register"])):
        msg = "times_register is a register entry, TC-n"
        raise DataError(msg)
    if "sign_source" in entry and entry["sign"] != "measured":
        msg = "a sign_source is the evidence for a sign that is 'measured'"
        raise DataError(msg)


def _with_sign(
    material: str,
    group: str,
    entry: Mapping[str, Any],
    name: str,
    found: Mapping[str, Coefficient],
) -> Coefficient:
    """Return a coefficient with the source that measured its sign.

    Parameters
    ----------
    material : str
        The crystal's material id.
    group : str
        Its point group.
    entry : mapping
        The coefficient's entry, with a ``sign_source``.
    name : str
        The component, in the setting.
    found : mapping
        All the coefficients.

    Returns
    -------
    Coefficient
        The coefficient, with that source beside its own.

    Raises
    ------
    DataError
        If the evidence is for another coefficient, is relative to one whose sign is
        not the frame's convention, or contradicts the entry's sense.
    """
    dataset = _dataset(str(entry["sign_source"]))
    _check_dataset(dataset, material)
    parameters = dataset.parameters
    if "relative_to" not in parameters:
        msg = f"{dataset.key} states no relative sign"
        raise DataError(msg)
    frame = _catalogue.source(dataset.source).frames[str(parameters["frame"])]
    component, turn = _in_setting(str(parameters["component"]), frame, group)
    other, other_turn = _in_setting(str(parameters["relative_to"]), frame, group)
    if component != name:
        msg = f"{dataset.key} gives the sign of {component}"
        raise DataError(msg)
    reference = found.get(other)
    if reference is None or reference.state != "value" or reference.value == 0:
        msg = f"{other} has no value for the sign in {dataset.key} to be relative to"
        raise DataError(msg)
    # A sign that is itself measured or chosen could rest on this one.
    if reference.sign != "convention":
        msg = f"the sign of {other} is {reference.sign}, not a convention, so "
        msg += f"{dataset.key} does not settle this one"
        raise DataError(msg)
    measured = 1.0 if parameters["relative_sign"] == "+" else -1.0
    measured *= turn * other_turn * math.copysign(1.0, reference.value)
    if measured != (1.0 if entry["sense"] == "+" else -1.0):
        msg = f"the sense {entry['sense']!r} contradicts the sign {dataset.key} "
        msg += f"measures relative to {other}"
        raise DataError(msg)
    coefficient = found[name]
    return replace(coefficient, source=f"{coefficient.source}; {dataset.key}")


def _dataset(key: str) -> Dataset:
    """Return a dataset by its key.

    Parameters
    ----------
    key : str
        ``<source>/<dataset>``.

    Returns
    -------
    Dataset
        The dataset.

    Raises
    ------
    DataError
        If there is none.
    """
    try:
        return _catalogue.dataset(key)
    except KeyError as exc:
        msg = f"no dataset {key!r}"
        raise DataError(msg) from exc


def _check_dataset(dataset: Dataset, material: str) -> None:
    """Check that a dataset can give a coefficient.

    Parameters
    ----------
    dataset : Dataset
        The dataset.
    material : str
        The material it must be for.

    Raises
    ------
    DataError
        If it is of another quantity, material or unit, or a bound.
    """
    problem = ""
    if dataset.quantity not in {_COEFFICIENT, _RATIO}:
        problem = f"is a {dataset.quantity}: a check of a tensor, never an input"
    elif dataset.material != material:
        problem = f"is for {dataset.material}"
    elif "bound" in dataset.parameters:
        article = {"upper": "an", "lower": "a"}[str(dataset.parameters["bound"])]
        problem = f"gives only {article} {dataset.parameters['bound']} bound"
    elif dataset.unit not in _UNITS:
        problem = f"is in {dataset.unit}, which is not converted"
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
        stated = dataset.parameters["wavelengths_nm"]
        if not isinstance(stated, Sequence) or isinstance(stated, str) or not stated:
            msg = f"{dataset.key}: wavelengths_nm is a list, not {stated!r}"
            raise DataError(msg)
        given = tuple(number(w, "wavelengths_nm") * 1e-9 for w in stated)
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
    # A ratio is the same in both conventions.
    absolute = dataset.quantity == _COEFFICIENT
    half = absolute and dataset.parameters["convention"] == "chi2"
    unit = _UNITS[dataset.unit] * (0.5 if half else 1.0)
    return _Row(
        value=printed * unit,
        uncertainty=float(dataset.standard_uncertainty()[rows[0]]) * unit,
        wavelengths=wavelengths,
    )


def _in_setting(component: str, frame: SourceFrame, group: str) -> tuple[str, float]:
    """Return a source's component by its name in the setting.

    Parameters
    ----------
    component : str
        The component, in the source's axes.
    frame : SourceFrame
        Those axes.
    group : str
        The crystal's point group.

    Returns
    -------
    component : str
        The component of the setting that it is.
    sign : float
        1, or -1 where the map reverses it.

    Raises
    ------
    DataError
        If the axes are mapped to another group's setting.
    """
    if frame.point_group != group:
        msg = f"the frame {frame.id!r} is of point group {frame.point_group}, "
        msg += f"not {group}"
        raise DataError(msg)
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


def _reference(
    dataset: Dataset,
    material: str,
    group: str,
    entry: Mapping[str, Any],
    found: Mapping[str, Coefficient],
    frames: Mapping[str, SourceFrame],
) -> tuple[Coefficient, float]:
    """Return the coefficient a ratio multiplies.

    Parameters
    ----------
    dataset : Dataset
        The ratio.
    material : str
        The crystal's material id.
    group : str
        Its point group.
    entry : mapping
        The ratio's entry in the crystal record.
    found : mapping
        The coefficients read so far.
    frames : mapping
        The frames of the ratio's source.

    Returns
    -------
    reference : Coefficient
        The reference. The ``method`` of one in another crystal is its name there; it is
        empty for one of the same crystal.
    turn : float
        -1 where the source's label of it is reversed in the setting, else 1.

    Raises
    ------
    DataError
        If the entry names another coefficient than the ratio's reference, one with no
        value, or one at another wavelength; or if it calls the ratio's sign measured
        while the reference's is not known.
    """
    times, parameters = str(entry["times"]), dataset.parameters
    stated = number(
        entry.get(
            "times_wavelength_nm",
            parameters.get("reference_wavelength_nm", entry["wavelength_nm"]),
        ),
        "reference_wavelength_nm",
    )
    frame = frames[str(parameters["reference_frame"])]
    if "/" in times:
        return _foreign_reference(dataset, times, stated, frame)
    component, turn = _in_setting(str(parameters["reference_component"]), frame, group)
    reference = found.get(times)
    if reference is None or reference.state != "value":
        msg = f"{times} has no value for {dataset.key} to multiply"
        raise DataError(msg)
    if (parameters["reference_material"], component) != (material, times):
        msg = f"{dataset.key} is relative to {parameters['reference_material']} "
        msg += f"{component}, not {times}"
        raise DataError(msg)
    if (
        entry["sign"] == "measured"
        and "sign_source" not in entry
        and reference.sign not in {"measured", "convention"}
    ):
        msg = f"the sign of {times} is only {reference.sign}, so a sign relative to it "
        msg += "is not measured"
        raise DataError(msg)
    if not math.isclose(reference.wavelengths[0], stated * 1e-9, rel_tol=1e-6):
        msg = f"the reference of {dataset.key} was measured at {stated:g} nm, "
        msg += f"{times} is at {reference.wavelengths[0] * 1e9:g} nm"
        raise DataError(msg)
    return replace(reference, method=""), turn


def _foreign_reference(
    ratio: Dataset, key: str, wavelength_nm: float, frame: SourceFrame
) -> tuple[Coefficient, float]:
    """Return the coefficient of another crystal that a ratio multiplies.

    Parameters
    ----------
    ratio : Dataset
        The ratio.
    key : str
        The reference's dataset.
    wavelength_nm : float
        The vacuum wavelength to take it at, nm.
    frame : SourceFrame
        The axes in which the ratio's source names it.

    Returns
    -------
    reference : Coefficient
        The reference, with its name in ``method``.
    turn : float
        -1 where the two sources' labels of it are opposite, else 1.

    Raises
    ------
    DataError
        If the dataset is not of the ratio's reference, or cannot give a coefficient.
    """
    parameters = ratio.parameters
    crystal = str(parameters["reference_material"])
    group = registered(crystal).point_group
    component, turn = _in_setting(str(parameters["reference_component"]), frame, group)
    dataset = _dataset(key)
    if dataset.quantity == _RATIO:
        msg = f"{key} is a ratio, not the value of a reference"
        raise DataError(msg)
    given = f"{dataset.material} {dataset.parameters.get('component')}"
    if dataset.material == crystal:
        _check_dataset(dataset, crystal)
        own = _catalogue.source(dataset.source).frames[str(dataset.parameters["frame"])]
        found, own_turn = _in_setting(str(dataset.parameters["component"]), own, group)
        given = f"{crystal} {found}"
        turn *= own_turn
    if given != f"{crystal} {component}":
        msg = f"{ratio.key} is relative to {crystal} {component}, not {given}"
        raise DataError(msg)
    row = _row(dataset, wavelength_nm)
    reference = Coefficient(
        component,
        "value",
        abs(row.value),
        uncertainty=row.uncertainty,
        wavelengths=row.wavelengths,
        method=given,
        source=key,
    )
    return reference, turn * math.copysign(1.0, row.value)
