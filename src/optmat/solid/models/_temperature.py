# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The temperature a solid's model holds at, where it or its record states one."""

from collections.abc import Mapping

from optmat import _catalogue
from optmat.solid.models.base import Model


def stated_temperature(axis_model: Model) -> float | None:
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
