# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Every dispersion model of a gas, and the recommended one.

Models come from five places: the fits (``models.fitted``), their compact forms
(``models.compact``, OEP 2), the published formulas of the source records
(``models.formulas``), the refractiveindex.info comparison entries (``comparison``) and
the ions' models (``optmat.gas.ions`` and, in the harmonic band,
``models.euv_ions``; OEP 11). The recommended model of each gas is
chosen, with its reason, in ``data/gas/defaults.toml``; an ion's, in
``optmat.gas.ions``.
"""

import functools
from collections.abc import Callable
from typing import Final

import numpy as np
from jaxtyping import Complex, Float
from numpy.typing import ArrayLike

from optmat.conditions import ONE_ATM_0C, State
from optmat.exceptions import OptmatError
from optmat.gas.comparison import database_models
from optmat.gas.gases import Gas, as_gas
from optmat.gas.ions import ion_default, ion_models
from optmat.gas.models._defaults import DEFAULTS_FILE
from optmat.gas.models._defaults import defaults as _defaults
from optmat.gas.models.base import Model
from optmat.gas.models.compact import compact_models
from optmat.gas.models.euv import SpectralStructure, euv_entries, euv_entry
from optmat.gas.models.euv_ions import ion_euv_entries
from optmat.gas.models.fitted import fitted_model, fitted_models
from optmat.gas.models.formulas import published_model, published_models
from optmat.materials import materials

__all__ = [
    "DEFAULTS_FILE",
    "default_model",
    "model",
    "models",
    "refractive_index",
    "refractivity",
    "spectral_structure",
]


_LOOKUPS: Final[dict[str, Callable[[str], Model]]] = {
    "fit": fitted_model,
    "compact": lambda name: compact_models()[name],
    "refractiveindex.info": lambda name: database_models()[name],
    "euv": lambda name: ion_euv_entries().get(name) or euv_entry(name),
    "exact": lambda name: ion_models()[name],
    "sum-rule-band": lambda name: ion_models()[name],
    "series-bracket": lambda name: ion_models()[name],
    "single-value": lambda name: ion_models()[name],
}
"""How a name of each prefix is found; any other name is a published formula's
(``<source>/<formula>``). A fit reads only its own record."""


@functools.cache
def _all_models() -> dict[str, Model]:
    """Return every model by name.

    Returns
    -------
    dict of str to Model
        Fitted, compact, published, comparison and EUV models, and the ions'.
    """
    return {
        **fitted_models(),
        **compact_models(),
        **published_models(),
        **database_models(),
        **euv_entries(),
        **ion_models(),
        **ion_euv_entries(),
    }


def _is_ion(species: Gas | str) -> bool:
    """Return whether a species is a material of kind ``ion``.

    Parameters
    ----------
    species : Gas or str
        The species.

    Returns
    -------
    bool
        True for ``He+`` and the other ions of the material registry.
    """
    if isinstance(species, Gas):
        return False
    known = materials()
    return str(species) in known and known[str(species)].kind == "ion"


def models(gas: Gas | str) -> dict[str, Model]:
    """Return every model of a gas, by name.

    Parameters
    ----------
    gas : Gas or str
        The species: a gas, or an ion (``He+``).

    Returns
    -------
    dict of str to Model
        The fitted models (``fit/<gas>``), the compact models of the molecules
        (``compact/<gas>``), the published formulas (``<source>/<formula>``), the
        refractiveindex.info entries and the complex index above the first resonance
        of the noble gases (``euv/<gas>``); for an ion, its models (``exact/He+``,
        ``sum-rule-band/<ion>``, ``series-bracket/Ar+4``, ``single-value/<ion>``, and
        ``euv/He+`` in the harmonic band), none for an ion optmat has no model of yet.

    Examples
    --------
    >>> "fit/Ar" in models("Ar")
    True
    >>> list(models("He+"))
    ['exact/He+', 'euv/He+']
    """
    if _is_ion(gas):
        ions = {**ion_models(), **ion_euv_entries()}
        return {name: m for name, m in ions.items() if m.gas == str(gas)}
    wanted = as_gas(gas)
    return {name: m for name, m in _all_models().items() if m.gas is wanted}


def model(name: str) -> Model:
    """Return a model by name.

    Parameters
    ----------
    name : str
        ``fit/<gas>``, ``compact/<gas>``, ``euv/<gas>``, ``<source>/<formula>``,
        ``refractiveindex.info/<gas>/<entry>``, or an ion's ``exact/<ion>``,
        ``sum-rule-band/<ion>``, ``series-bracket/<ion>``, ``single-value/<ion>`` or
        ``euv/<ion>``.

    Returns
    -------
    Model
        The model.

    Raises
    ------
    OptmatError
        If no model has that name.
    """
    # Only the registry that holds the name is consulted, and a fit or a published
    # formula reads only its own record (TC-810).
    lookup = _LOOKUPS.get(name.split("/", 1)[0], published_model)
    try:
        return lookup(name)
    except KeyError as exc:
        msg = f"no model named {name!r}"
        raise OptmatError(msg) from exc


def default_model(gas: Gas | str) -> Model:
    """Return the recommended model of a gas.

    Parameters
    ----------
    gas : Gas or str
        The species: a gas, or an ion.

    Returns
    -------
    Model
        The model ``data/gas/defaults.toml`` names for a gas; an ion's, which
        :mod:`optmat.gas.ions` names (``exact/He+``, ``sum-rule-band/<ion>``).

    Raises
    ------
    OptmatError
        If no model is recommended for the gas (TC-733).
    UnavailableModelError
        If the species is an ion optmat has no polarizability of yet.

    Examples
    --------
    >>> default_model("He").name
    'fit/He'
    >>> default_model("He+").name
    'exact/He+'
    """
    if _is_ion(gas):
        return model(ion_default(str(gas)))
    choice = _defaults().get(as_gas(gas))
    if choice is None:
        msg = f"no dispersion model is recommended for {as_gas(gas).value} yet"
        raise OptmatError(msg)
    return model(choice[0])


def refractivity(
    gas: Gas | str,
    wavelength: ArrayLike | float,
    state: State = ONE_ATM_0C,
    *,
    model_name: str | None = None,
) -> Float[np.ndarray, "*shape"]:
    """Return ``n - 1`` of a gas: the one-call entry point.

    Parameters
    ----------
    gas : Gas or str
        The species.
    wavelength : array_like or float
        Vacuum wavelength, m.
    state : State, optional
        Pressure and temperature (real-gas density, Lorentz-Lorenz with the virial
        term); 0 degrees C and 1 atm by default.
    model_name : str, optional
        A model by name; the recommended one by default.

    Returns
    -------
    numpy.ndarray
        ``n - 1``, the shape of ``wavelength``.

    Warns
    -----
    ModelRangeWarning
        Outside the model's range.

    Examples
    --------
    >>> from optmat.conditions import State
    >>> f"{float(refractivity('Ar', 800e-9, State(101325.0, 293.15))) * 1e7:.2f}"
    '2605.28'
    """
    chosen = default_model(gas) if model_name is None else model(model_name)
    return chosen.refractivity(wavelength, state)


def refractive_index(
    gas: Gas | str,
    wavelength: ArrayLike | float,
    state: State = ONE_ATM_0C,
    *,
    model_name: str | None = None,
) -> Complex[np.ndarray, "*shape"]:
    """Return the complex refractive index of a gas: the entry point for absorption.

    Parameters
    ----------
    gas : Gas or str
        The species.
    wavelength : array_like or float
        Vacuum wavelength, m.
    state : State, optional
        Pressure and temperature (real-gas density, Lorentz-Lorenz with the virial
        term); 0 degrees C and 1 atm by default.
    model_name : str, optional
        A model by name; the recommended one by default.

    Returns
    -------
    numpy.ndarray
        ``n`` (complex; ``Im n > 0`` is absorption, zero for a transparent model), the
        shape of ``wavelength``.

    Warns
    -----
    ModelRangeWarning
        Outside the model's range.

    Examples
    --------
    >>> n = refractive_index("Ar", 800e-9)
    >>> f"{float(n.real - 1) * 1e7:.2f} {float(n.imag):.1f}"
    '2796.77 0.0'
    """
    chosen = default_model(gas) if model_name is None else model(model_name)
    return chosen.refractive_index(wavelength, state)


def spectral_structure(gas: Gas | str) -> SpectralStructure:
    """Return the resonance structure of an EUV entry, evaluating nothing.

    The lowest listed line, the thresholds, every pole, step and knot of the model, its
    gaps and its qualified intervals, with a digest (OEP 10, section 6). It warns of
    nothing and evaluates no polarizability, so a propagation code can test its grid
    against it.

    Parameters
    ----------
    gas : Gas or str
        A gas with an entry ``euv/<gas>``: He, Ne, Ar, Kr or Xe; or an ion with one:
        He+ (OEP 11, phase 7).

    Returns
    -------
    SpectralStructure
        The record of ``euv/<gas>``.

    Raises
    ------
    OptmatError
        If the species has no EUV entry.

    Examples
    --------
    >>> s = spectral_structure("Ar")
    >>> f"{s.first_resonance.energy_ev:.3f} eV, {s.thresholds[0].energy_ev:.4f} eV"
    '11.624 eV, 15.7596 eV'
    """
    species = str(gas) if _is_ion(gas) else as_gas(gas).value
    entry = model(f"euv/{species}")
    return entry.structure  # pyright: ignore[reportAttributeAccessIssue]
