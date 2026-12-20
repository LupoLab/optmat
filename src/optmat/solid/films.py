# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""The optics of a plane stack of films: amplitudes, powers, sensitivities (OEP 10).

Layers :math:`j = 1 \dots m` of complex index :math:`n_j` (from a model of the solid
registry) and thickness :math:`d_j` lie between vacuum, from which a plane wave
arrives at the angle of incidence :math:`\theta_0`, and an exit medium: vacuum (a
free-standing film) or a substrate. The interfaces are sharp, the media isotropic and
homogeneous; nothing is said about roughness. Fields vary as :math:`e^{-i\omega t}`, so
an absorbing medium has :math:`\operatorname{Im} n > 0`.

With :math:`k_0 = \omega / c` and :math:`q = \sin\theta_0`, the normal component of
the wavevector in medium :math:`j` is :math:`k_0\kappa_j`, :math:`\kappa_j = (n_j^2 -
q^2)^{1/2}` with :math:`\operatorname{Im}\kappa_j \ge 0`, and the admittance of a
medium is :math:`\xi_j = \kappa_j / c_j`, :math:`c_j = 1` for s (the transverse
electric field) and :math:`n_j^2` for p (the transverse magnetic field). The amplitudes
of one interface are :math:`r_{ij} = (\xi_i - \xi_j)/(\xi_i + \xi_j)` and
:math:`t_{ij} = 2\xi_i/(\xi_i + \xi_j)`; in this convention :math:`r_p = -r_s` at
normal incidence, and :math:`t_p` is the ratio of the magnetic fields.

The stack's amplitudes are *defined* by the Airy recursion from the exit side inwards,
:math:`\rho_j = (r_{j-1,j} + \rho_{j+1}E_j)/(1 + r_{j-1,j}\rho_{j+1}E_j)`,
:math:`E_j = e^{2ik_0\kappa_j d_j}`, but are *computed* in the admittance form of OEP
10, section 4.5, in which every quantity is an entire function of :math:`\kappa_j^2`:

.. math::

   Y_j = \frac{\tfrac12(1+E_j)\,Y_{j+1} - i(\kappa_j^2/c_j)k_0d_j\psi_j}
              {\tfrac12(1+E_j) - i c_j k_0 d_j\psi_j Y_{j+1}}, \qquad
   r = \frac{\xi_0 - Y_1}{\xi_0 + Y_1}, \qquad
   t = \frac{2\xi_0}{\xi_0 + Y_1}\prod_j\frac{e^{i\phi_j}}
       {\tfrac12(1+E_j) - i c_j k_0 d_j\psi_j Y_{j+1}},

with :math:`Y_{m+1} = \xi_{m+1}`, :math:`\phi_j = k_0\kappa_j d_j` and :math:`\psi_j =
(E_j - 1)/(2i\phi_j)`. Only decaying exponentials appear, so a layer of any thickness
is finite, and nothing is divided by :math:`\kappa_j`, so a layer's critical angle
(:math:`\kappa_j = 0`, where the recursion is 0/0) is an ordinary point. The powers
are :math:`R = |r|^2`, :math:`T = |t|^2\operatorname{Re}\xi_{m+1}/\operatorname{Re}
\xi_0` and :math:`A = 1 - R - T`. The first-order sensitivities of :math:`\ln T`,
:math:`R` and the phase of the transmission relative to the same thickness of vacuum,
:math:`t\,e^{-ik_0\kappa_0 D}`, to every thickness and to the real and imaginary parts
of every model's index, are the exact derivatives of the same form; with the inputs'
standard uncertainties they give the film's uncertainty (section 4.7 of the OEP).

The film data (``data/solid/films.toml``) give, per material, the surface layer that
must be stated (aluminium's oxide, which has no default) and the kind of each model's
index uncertainty per interval: ``stated``, ``spread`` or ``none``.
"""

import functools
import math
import tomllib
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any, ClassVar, Final, Literal

import numpy as np
from jaxtyping import Bool, Complex, Float
from numpy.typing import ArrayLike

from optmat import _catalogue, _validity
from optmat.constants import E_CHARGE, HBAR, C
from optmat.datasets import Dataset
from optmat.exceptions import ArgumentError, DataError, ModelRangeWarning
from optmat.identity import FrozenMapping, Identified
from optmat.materials import as_material, materials
from optmat.solid import SOLID_DATA_DIRECTORY
from optmat.solid.models import registry
from optmat.solid.models.base import Model
from optmat.solid.models.scattering import ScatteringFactorModel
from optmat.solid.models.tabulated import Segment, _segment_points

__all__ = [
    "EVALUATION_VERSION",
    "FILMS_FILE",
    "QUALIFYING_SPAN",
    "Amplitudes",
    "Component",
    "FilmUncertainty",
    "IndexUncertainty",
    "Layer",
    "Powers",
    "Sensitivities",
    "Stack",
    "SurfaceLayer",
    "index_uncertainty",
    "metal_after_oxidation",
    "metal_before_oxidation",
    "scattering_factor_qualification",
    "surface_layer",
]

EVALUATION_VERSION: Final = 1
"""Raised whenever the stack optics or the index uncertainties change their output."""

FILMS_FILE: Final = SOLID_DATA_DIRECTORY / "films.toml"
"""The film data: required surface layers and the kinds of index uncertainty."""

_SMALL_PHASE: Final = 0.5
"""Below this |phi| the entire functions are summed from their series (|2 phi| < 1)."""

_SERIES_TERMS: Final = 24
"""Terms of each series: the next term is below 1e-24 of the first for |phi| < 0.5."""

_KINDS: Final = frozenset({"stated", "spread", "none"})

type Polarization = Literal["s", "p"]


# --------------------------------------------------------------------------------------
# The film data


@dataclass(frozen=True)
class SurfaceLayer:
    """The surface layer that forms on a material and must be stated (OEP 10, Q7).

    Attributes
    ----------
    material : str
        The metal it forms on.
    layer_material : str
        The surface layer's material (``Al2O3_amorphous`` for aluminium).
    model : str
        The model of the solid registry that gives its index.
    metal_atoms_per_formula : int
        Atoms of the metal per formula unit of the layer (2 for Al2O3), which fixes how
        much metal a layer of oxide consumes.
    reported : tuple of str
        The thicknesses reported in the sources in hand, each with its source and page.
    reason : str
        Why the layer has no default.
    """

    material: str
    layer_material: str
    model: str
    metal_atoms_per_formula: int
    reported: tuple[str, ...]
    reason: str


@dataclass(frozen=True)
class _UncertaintyEntry:
    """One interval of a model's index uncertainty (the film data).

    Attributes
    ----------
    model : str
        The model's name.
    range_nm : tuple of float
        The vacuum wavelengths it covers, nm.
    kind : str
        ``stated``, ``spread`` or ``none``.
    datasets : tuple of tuple of str
        For ``stated``, the pair (real, imaginary) whose stated uncertainty is the
        model's; for ``spread``, the pairs of the other curated sources.
    reason : str
        Why.
    """

    model: str
    range_nm: tuple[float, float]
    kind: str
    datasets: tuple[tuple[str, str], ...]
    reason: str


def _parse_surface(material: str, entry: Mapping[str, Any]) -> SurfaceLayer:
    """Return one material's surface layer from the film data.

    Parameters
    ----------
    material : str
        The material's id.
    entry : Mapping
        Its ``[surface_layers.<material>]`` table.

    Returns
    -------
    SurfaceLayer
        The record.
    """
    reported = tuple(
        f"{r['range_nm'][0]}-{r['range_nm'][1]} nm per face: {r['statement']} "
        f"({r['source']}, {r['where']})"
        for r in entry["reported"]
    )
    return SurfaceLayer(
        material=as_material(material),
        layer_material=as_material(str(entry["material"])),
        model=str(entry["model"]),
        metal_atoms_per_formula=int(entry["metal_atoms_per_formula"]),
        reported=reported,
        reason=str(entry["reason"]),
    )


def _parse_uncertainty(entry: Mapping[str, Any]) -> _UncertaintyEntry:
    """Return one interval of a model's index uncertainty from the film data.

    Parameters
    ----------
    entry : Mapping
        One ``[[index_uncertainty]]`` table.

    Returns
    -------
    _UncertaintyEntry
        The record.

    Raises
    ------
    DataError
        If the kind is unknown, the range is not increasing, or a ``stated`` or
        ``spread`` entry names no datasets.
    """
    kind = str(entry["kind"])
    low, high = (float(v) for v in entry["range_nm"])
    pairs = tuple((str(a), str(b)) for a, b in entry.get("datasets", ()))
    where = f"{FILMS_FILE.name}: {entry['model']} {low}-{high} nm"
    if kind not in _KINDS or not 0 < low < high:
        msg = f"{where}: kind is one of {sorted(_KINDS)}, over an increasing range"
        raise DataError(msg)
    if (kind == "stated" and len(pairs) != 1) or (kind == "spread" and not pairs):
        msg = (
            f"{where}: a stated kind names one pair of datasets, a spread at least one"
        )
        raise DataError(msg)
    return _UncertaintyEntry(
        model=str(entry["model"]),
        range_nm=(low, high),
        kind=kind,
        datasets=pairs,
        reason=str(entry["reason"]),
    )


@functools.cache
def _film_data() -> tuple[dict[str, SurfaceLayer], tuple[_UncertaintyEntry, ...]]:
    """Return the film data: surface layers by material, and the index uncertainties.

    Returns
    -------
    tuple
        The surface layers and the uncertainty intervals.
    """
    record = tomllib.loads(FILMS_FILE.read_text(encoding="utf-8"))
    surfaces = {
        as_material(name): _parse_surface(name, entry)
        for name, entry in record.get("surface_layers", {}).items()
    }
    entries = tuple(_parse_uncertainty(e) for e in record.get("index_uncertainty", ()))
    return surfaces, entries


def surface_layer(material: str) -> SurfaceLayer | None:
    """Return the surface layer that must be stated on a material, if any.

    Parameters
    ----------
    material : str
        The material's id or an alias.

    Returns
    -------
    SurfaceLayer or None
        The record, or None if the material needs none.

    Examples
    --------
    >>> surface_layer("Al").layer_material
    'Al2O3_amorphous'
    >>> surface_layer("Au") is None
    True
    """
    return _film_data()[0].get(as_material(material))


def _consumed(
    oxide: Sequence[float],
    oxide_density: float,
    metal_density: float,
    material: str,
) -> float:
    """Return the metal thickness that oxide layers consume.

    Parameters
    ----------
    oxide : sequence of float
        The oxide's thickness on each oxidised face, m.
    oxide_density : float
        The oxide's number density of formula units, m^-3.
    metal_density : float
        The metal's number density of atoms, m^-3.
    material : str
        The metal.

    Returns
    -------
    float
        The metal thickness consumed, m.

    Raises
    ------
    ArgumentError
        If the metal forms no curated surface layer, or an argument is negative or
        not finite.
    """
    surface = surface_layer(material)
    if surface is None:
        msg = f"{as_material(material)} forms no curated surface layer"
        raise ArgumentError(msg)
    values = [*oxide, oxide_density, metal_density]
    if not all(math.isfinite(v) and v >= 0 for v in values) or metal_density == 0:
        msg = "oxide thicknesses and densities must be finite and >= 0, m and m^-3"
        raise ArgumentError(msg)
    ratio = surface.metal_atoms_per_formula * oxide_density / metal_density
    return math.fsum(oxide) * ratio


def metal_after_oxidation(
    thickness: float,
    oxide: Sequence[float],
    *,
    oxide_density: float,
    metal_density: float,
    material: str = "Al",
) -> float:
    """Return the metal left in a foil whose nominal thickness was before oxidation.

    An oxide of thickness d_ox replaces a metal thickness d_ox a N_ox / N_metal, with
    a the metal atoms per formula unit (2 for Al2O3), N_ox the oxide's number density
    of formula units and N_metal the metal's of atoms (OEP 10, section 4.7). The
    density of an oxide grown in air is not curated: both densities are the caller's.

    Parameters
    ----------
    thickness : float
        The metal's thickness before oxidation, m.
    oxide : sequence of float
        The oxide's thickness on each oxidised face, m (two for a free-standing foil).
    oxide_density : float
        The oxide's number density of formula units, m^-3.
    metal_density : float
        The metal's number density of atoms, m^-3, > 0.
    material : str, optional
        The metal; aluminium by default.

    Returns
    -------
    float
        The metal thickness left, m.

    Raises
    ------
    ArgumentError
        If the metal forms no curated surface layer, an argument is negative or not
        finite, or the oxide would consume more than the metal.

    Examples
    --------
    >>> round(metal_after_oxidation(200e-9, [5e-9, 5e-9], oxide_density=2.0e28,
    ...                             metal_density=6.0e28) * 1e9, 4)
    193.3333
    """
    left = thickness - _consumed(oxide, oxide_density, metal_density, material)
    if not math.isfinite(thickness) or left < 0:
        msg = "the oxide would consume more than the metal"
        raise ArgumentError(msg)
    return left


def metal_before_oxidation(
    thickness: float,
    oxide: Sequence[float],
    *,
    oxide_density: float,
    metal_density: float,
    material: str = "Al",
) -> float:
    """Return the metal a foil had before oxidation, from the metal left.

    The inverse of :func:`metal_after_oxidation`, for a nominal thickness that is the
    metal left after oxidation.

    Parameters
    ----------
    thickness : float
        The metal's thickness after oxidation, m, >= 0.
    oxide : sequence of float
        The oxide's thickness on each oxidised face, m.
    oxide_density : float
        The oxide's number density of formula units, m^-3.
    metal_density : float
        The metal's number density of atoms, m^-3, > 0.
    material : str, optional
        The metal; aluminium by default.

    Returns
    -------
    float
        The metal thickness before oxidation, m.

    Raises
    ------
    ArgumentError
        If the metal forms no curated surface layer, or an argument is negative or not
        finite.

    Examples
    --------
    >>> round(metal_before_oxidation(190e-9, [5e-9, 5e-9], oxide_density=2.0e28,
    ...                              metal_density=6.0e28) * 1e9, 4)
    196.6667
    """
    if not (math.isfinite(thickness) and thickness >= 0):
        msg = "the metal's thickness must be finite and >= 0, m"
        raise ArgumentError(msg)
    return thickness + _consumed(oxide, oxide_density, metal_density, material)


# --------------------------------------------------------------------------------------
# The index uncertainty of a model


@dataclass(frozen=True)
class IndexUncertainty:
    """The standard uncertainty of a model's n and k at some wavelengths.

    Attributes
    ----------
    n, k : numpy.ndarray
        The standard uncertainties of n and k; NaN where the kind is ``none``.
    kind : numpy.ndarray
        ``stated`` (the source's own uncertainty), ``spread`` (half the range of the
        curated sources where they overlap, labelled as a spread) or ``none``, per
        wavelength.
    """

    n: Float[np.ndarray, "*shape"]
    k: Float[np.ndarray, "*shape"]
    kind: np.ndarray


def _interpolated(
    wavelength: np.ndarray, knots: np.ndarray, values: np.ndarray
) -> np.ndarray:
    """Return values interpolated linearly in log wavelength, NaN outside the knots.

    Parameters
    ----------
    wavelength : numpy.ndarray
        Where, m.
    knots : numpy.ndarray
        The tabulated wavelengths, m, increasing.
    values : numpy.ndarray
        The values there.

    Returns
    -------
    numpy.ndarray
        The interpolated values.
    """
    with np.errstate(invalid="ignore", divide="ignore"):
        x = np.log(wavelength)
    return np.interp(x, np.log(knots), values, left=math.nan, right=math.nan)


def _pair(real: str, imaginary: str, material: str, entry: _UncertaintyEntry) -> tuple:
    """Return a dataset pair's wavelengths and complex index.

    Parameters
    ----------
    real, imaginary : str
        The datasets' keys.
    material : str
        The model's material.
    entry : _UncertaintyEntry
        The interval.

    Returns
    -------
    tuple of numpy.ndarray
        Vacuum wavelengths, m, and n + ik.
    """
    # The whole of the pair, so that a wavelength near the end of the entry's range
    # is interpolated between the pair's neighbouring points.
    segment = Segment(real, imaginary, (0.0, math.inf), entry.reason)
    return _segment_points(segment, material, FILMS_FILE.name)


def _dataset(key: str) -> Dataset:
    """Return a curated dataset by key.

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
    except KeyError:
        msg = f"{FILMS_FILE.name}: no dataset {key!r}"
        raise DataError(msg) from None


def _stated(
    entry: _UncertaintyEntry, model: Model, wavelength: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Return u(n) and u(k) from the stated uncertainty of the model's datasets.

    A stated uncertainty of the permittivity is carried to n and k through
    dN = d epsilon / (2N), its two parts taken as independent.

    Parameters
    ----------
    entry : _UncertaintyEntry
        A ``stated`` interval.
    model : Model
        The model.
    wavelength : numpy.ndarray
        Vacuum wavelengths, m.

    Returns
    -------
    tuple of numpy.ndarray
        The standard uncertainties of n and k.
    """
    real, imaginary = (_dataset(key) for key in entry.datasets[0])
    parts = []
    for dataset in (real, imaginary):
        order = np.argsort(dataset.vacuum_wavelength())
        parts.append(
            _interpolated(
                wavelength,
                dataset.vacuum_wavelength()[order],
                dataset.standard_uncertainty()[order],
            )
        )
    first, second = parts
    if real.quantity == "permittivity_real":
        inverse = 1 / (2 * model.refractive_index(wavelength, warn=False))
        a, b = np.real(inverse), np.imag(inverse)
        return np.hypot(a * first, b * second), np.hypot(b * first, a * second)
    return first, second


def _spread(
    entry: _UncertaintyEntry, model: Model, wavelength: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Return half the range of n and of k over the model and the other sources.

    Parameters
    ----------
    entry : _UncertaintyEntry
        A ``spread`` interval.
    model : Model
        The model.
    wavelength : numpy.ndarray
        Vacuum wavelengths, m.

    Returns
    -------
    tuple of numpy.ndarray
        Half the range of n and of k over the model and the sources that reach each
        wavelength; NaN where none of the other sources reaches.
    """
    values = [model.refractive_index(wavelength, warn=False)]
    for real, imaginary in entry.datasets:
        knots, index = _pair(real, imaginary, model.material, entry)
        values.append(
            _interpolated(wavelength, knots, np.real(index))
            + 1j * _interpolated(wavelength, knots, np.imag(index))
        )
    stack = np.stack(values)
    n, k = np.real(stack), np.imag(stack)
    # The model and every other source that reaches the wavelength; a wavelength no
    # other source reaches has no spread.
    reached = np.any(np.isfinite(n[1:]) & np.isfinite(k[1:]), axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        half_n = (np.nanmax(n, axis=0) - np.nanmin(n, axis=0)) / 2
        half_k = (np.nanmax(k, axis=0) - np.nanmin(k, axis=0)) / 2
    return np.where(reached, half_n, math.nan), np.where(reached, half_k, math.nan)


def index_uncertainty(model: Model, wavelength: ArrayLike | float) -> IndexUncertainty:
    """Return the standard uncertainty of a model's index, as the film data state it.

    Each interval of the film data gives one kind (OEP 10, section 4.7): ``stated``,
    the uncertainty its source states (a bound read as a uniform distribution);
    ``spread``, half the range of n and of k between the model and the other curated
    sources named, where they overlap, labelled as a spread and not a stated
    uncertainty; ``none``. A model or a wavelength that no interval covers has none.
    The error of an index is taken as fully correlated across the wavelengths of one
    interval.

    Parameters
    ----------
    model : Model
        A model of the solid registry.
    wavelength : array_like or float
        Vacuum wavelengths, m.

    Returns
    -------
    IndexUncertainty
        The uncertainties u(n), u(k) and the kind at each wavelength.

    Examples
    --------
    >>> from optmat.solid.models.registry import model
    >>> index_uncertainty(model("table/Al2O3_amorphous"), 50e-9).kind
    array('none', dtype='<U6')
    """
    wavelength = _validity.checked_wavelength(wavelength, model.name, static=False)
    u_n = np.full(wavelength.shape, math.nan)
    u_k = np.full(wavelength.shape, math.nan)
    kind = np.full(wavelength.shape, "none", dtype="<U6")
    for entry in _film_data()[1]:
        if entry.model != model.name or entry.kind == "none":
            continue
        low, high = entry.range_nm
        inside = (wavelength >= low * 1e-9) & (wavelength <= high * 1e-9)
        if not np.any(inside):
            continue
        rule = _stated if entry.kind == "stated" else _spread
        first, second = rule(entry, model, wavelength[inside])
        quantified = np.isfinite(first + second)
        u_n[inside] = np.where(quantified, first, math.nan)
        u_k[inside] = np.where(quantified, second, math.nan)
        kind[inside] = np.where(quantified, entry.kind, "none")
    return IndexUncertainty(n=u_n, k=u_k, kind=kind)


# --------------------------------------------------------------------------------------
# Layers and stacks


def _resolve(material: str | Model, model: str | Model | None) -> Model:
    """Return the model a layer or a substrate uses.

    Parameters
    ----------
    material : str or Model
        A material's id or alias, a registry model's name (``<prefix>/<name>``), or a
        model.
    model : str or Model or None
        For a material, a model of it, by name or as an object; its registry default
        if None.

    Returns
    -------
    Model
        The model.

    Raises
    ------
    ArgumentError
        If a model is given twice, belongs to another material or describes an axis
        of an anisotropic crystal.
    OptmatError
        If no model has the name, or the material has no recommended model.
    """
    if isinstance(material, Model) or "/" in material:
        if model is not None:
            msg = "give a material with a model, or a model alone, not two models"
            raise ArgumentError(msg)
        chosen = material if isinstance(material, Model) else registry.model(material)
    else:
        wanted = as_material(material)
        if materials()[wanted].optics != "isotropic":
            msg = f"{wanted} is anisotropic: a film is an isotropic medium"
            raise ArgumentError(msg)
        if model is None:
            chosen = registry.default_model(wanted)
        else:
            chosen = model if isinstance(model, Model) else registry.model(model)
        if chosen.material != wanted:
            msg = f"{chosen.name} is a model of {chosen.material}, not of {wanted}"
            raise ArgumentError(msg)
    if chosen.axis:
        msg = f"{chosen.name} describes one axis: a film is an isotropic medium"
        raise ArgumentError(msg)
    return chosen


def _length(value: float | None, what: str, *, optional: bool) -> float | None:
    """Return a thickness or its uncertainty, checked.

    Parameters
    ----------
    value : float or None
        The value, m.
    what : str
        What it is, for the error.
    optional : bool
        Whether None is allowed.

    Returns
    -------
    float or None
        The value as a float.

    Raises
    ------
    ArgumentError
        If it is negative or not finite (or None where it is required).
    """
    if value is None and optional:
        return None
    if value is None or not (math.isfinite(value) and value >= 0):
        msg = f"a layer's {what} must be finite and >= 0, m"
        raise ArgumentError(msg)
    return float(value)


# ---- OEP 10, phase 4: scattering-factor layers (their density and qualification)


def _at_density(
    model: Model, mass_density: float | Literal["bulk"] | None
) -> tuple[Model, float | None]:
    """Return a layer's model at its density, and the density.

    Parameters
    ----------
    model : Model
        The layer's model.
    mass_density : float or "bulk" or None
        The layer's density, kg/m^3.

    Returns
    -------
    tuple
        The model (a scattering-factor model at the density, else unchanged) and the
        density (None for a model that takes none).

    Raises
    ------
    ArgumentError
        If a scattering-factor model has no density or ``"bulk"`` where none is
        curated, another model is given one, or the density is not finite and
        positive.
    """
    if not isinstance(model, ScatteringFactorModel):
        if mass_density is not None:
            msg = (
                f"{model.name} is not a scattering-factor model: its index does not "
                "take a density"
            )
            raise ArgumentError(msg)
        return model, None
    if mass_density is None:
        msg = (
            f"{model.name}: a scattering-factor layer needs its mass_density, kg/m^3 "
            "(a film's density is not the bulk value; 'bulk' takes the curated one "
            "where there is one; OEP 10, Q9)"
        )
        raise ArgumentError(msg)
    if mass_density == "bulk":
        if not math.isfinite(model.mass_density):
            msg = f"{model.name} has no curated bulk density: give the film's, kg/m^3"
            raise ArgumentError(msg)
        return model, model.mass_density
    density = float(mass_density)
    if density == model.mass_density:
        return model, density
    return model.with_parameters(mass_density=density), density


QUALIFYING_SPAN: Final = 1.1
"""The least ratio of the end energies of a qualified interval (OEP 10, Q11).

A run of agreement narrower than 10 % in energy is taken as a crossing of two curves
that differ, not as agreement: near an edge the two indices cross, and a run of two
or three grid points there qualifies nothing."""


def scattering_factor_qualification(
    model: ScatteringFactorModel, measured: Model
) -> tuple[tuple[float, float], ...]:
    """Return the energies where a scattering-factor model agrees with measured data.

    The rule of OEP 10, Q11: at each energy of the model's own grid in the measured
    model's range, both ``|n - n_measured|`` and ``|k - k_measured|`` lie within the
    measured model's uncertainty (:func:`index_uncertainty`, stated or spread; an
    energy with none fails). An interval is a run of consecutive agreeing grid
    energies spanning at least :data:`QUALIFYING_SPAN` in ratio.

    Parameters
    ----------
    model : ScatteringFactorModel
        The model, at the density the comparison is for.
    measured : Model
        The measured constants of the same material.

    Returns
    -------
    tuple of tuple of float
        The intervals, eV, increasing.
    """
    energy = model.energy
    wavelength = 2 * math.pi * HBAR * C / E_CHARGE / energy
    low, high = measured.wavelength_range
    inside = (wavelength >= low) & (wavelength <= high)
    energy, wavelength = energy[inside], wavelength[inside]
    index = model.refractive_index(wavelength, warn=False)
    reference = measured.refractive_index(wavelength, warn=False)
    u = index_uncertainty(measured, wavelength)
    difference = np.asarray(index) - np.asarray(reference)
    agree = (np.abs(np.real(difference)) <= u.n) & (np.abs(np.imag(difference)) <= u.k)
    out = []
    start = None
    for i, flag in enumerate([*agree.tolist(), False]):
        if flag and start is None:
            start = i
        elif not flag and start is not None:
            if energy[i - 1] / energy[start] >= QUALIFYING_SPAN:
                out.append((float(energy[start]), float(energy[i - 1])))
            start = None
    return tuple(out)


# ---- end of phase 4's scattering-factor layers


@dataclass(frozen=True, init=False)
class Layer:
    """One film of a stack: a model of the solid registry and a thickness.

    Parameters
    ----------
    material : str or Model
        A material's id or alias (its registry default model is used unless ``model``
        names another), a registry model's name such as ``"table/Al2O3_amorphous"``,
        or a model object.
    thickness : float
        The thickness, m, finite and >= 0; zero is a stated absence (an oxide of zero
        thickness is a statement, and its sensitivity is still given).
    model : str or Model, optional
        For a material, the model of it to use, by name or as an object.
    thickness_uncertainty : float, optional
        The standard uncertainty of the thickness, m; unquantified if not given.
    mass_density : float or "bulk", optional
        The film's mass density, kg/m^3, required for a scattering-factor model
        (``henke/<material>``, OEP 10, Q9) and refused for any other: a film's density
        is not the bulk value. ``"bulk"`` takes the model's curated bulk density, and
        is refused where none is curated.

    Attributes
    ----------
    model : Model
        The model that gives the layer's index (a scattering-factor model at the
        layer's density).
    thickness : float
        The thickness, m.
    thickness_uncertainty : float or None
        Its standard uncertainty, m, or None.
    mass_density : float or None
        The density of a scattering-factor layer, kg/m^3; None for any other.

    Raises
    ------
    ArgumentError
        If the thickness or its uncertainty is negative or not finite, the model is
        given twice or belongs to another material, the material is anisotropic, or
        the density is missing, refused or not finite and positive.
    OptmatError
        If no model has the name, or the material has no recommended model.

    Examples
    --------
    >>> Layer("Al", 200e-9).model.name
    'table/Al'
    >>> Layer("table/Al2O3_amorphous", 5e-9, thickness_uncertainty=1e-9).material
    'Al2O3_amorphous'
    """

    model: Model
    thickness: float
    thickness_uncertainty: float | None
    mass_density: float | None = None

    def __init__(
        self,
        material: str | Model,
        thickness: float,
        *,
        model: str | Model | None = None,
        thickness_uncertainty: float | None = None,
        mass_density: float | Literal["bulk"] | None = None,
    ) -> None:
        chosen = _resolve(material, model)
        chosen, density = _at_density(chosen, mass_density)
        object.__setattr__(self, "model", chosen)
        object.__setattr__(self, "mass_density", density)
        object.__setattr__(
            self, "thickness", _length(thickness, "thickness", optional=False)
        )
        object.__setattr__(
            self,
            "thickness_uncertainty",
            _length(thickness_uncertainty, "thickness uncertainty", optional=True),
        )

    @property
    def material(self) -> str:
        """The layer's material.

        Returns
        -------
        str
            The material id of its model.
        """
        return self.model.material

    @property
    def label(self) -> str:
        """A short description, for names and messages.

        Returns
        -------
        str
            ``<model name> <thickness> nm``.
        """
        label = f"{self.model.name} {self.thickness * 1e9:.6g} nm"
        if self.mass_density is None:
            return label
        return f"{label} at {self.mass_density:.6g} kg/m^3"


@dataclass(frozen=True)
class Component:
    """One input's signed contribution, or one input's sensitivity, at each wavelength.

    Attributes
    ----------
    ln_transmittance : numpy.ndarray
        For ln T.
    reflectance : numpy.ndarray
        For R.
    phase : numpy.ndarray
        For the phase of the relative transmission, rad.
    """

    ln_transmittance: Float[np.ndarray, "*shape"]
    reflectance: Float[np.ndarray, "*shape"]
    phase: Float[np.ndarray, "*shape"]


@dataclass(frozen=True)
class Sensitivities:
    """The first-order sensitivities of ln T, R and the phase to every input.

    The inputs are named ``thickness/<i>`` (the i-th layer from the incidence side,
    counting from 0; per m) and ``n/<model>`` and ``k/<model>`` (the real and
    imaginary parts of a model's index), a model shared by several layers or by the
    substrate being one input whose sensitivities add.

    Attributes
    ----------
    inputs : Mapping of str to Component
        Each input's derivatives of ln T, R and the phase (rad).
    """

    inputs: Mapping[str, Component]


@dataclass(frozen=True)
class FilmUncertainty:
    """The standard uncertainty of ln T, R and the phase, with its components.

    Attributes
    ----------
    ln_transmittance, reflectance, phase : numpy.ndarray
        The combined standard uncertainties, inputs taken as independent; NaN at a
        wavelength where an input that matters has no uncertainty.
    components : Mapping of str to Component
        Each input's signed contribution (sensitivity times standard uncertainty);
        NaN where that input has no uncertainty and matters, zero where it does not
        matter.
    unquantified : tuple of str
        The inputs with no uncertainty at one or more of the wavelengths.
    """

    ln_transmittance: Float[np.ndarray, "*shape"]
    reflectance: Float[np.ndarray, "*shape"]
    phase: Float[np.ndarray, "*shape"]
    components: Mapping[str, Component]
    unquantified: tuple[str, ...]


@dataclass(frozen=True)
class Powers:
    """The powers of a stack for unpolarised light: the mean of s and p.

    Attributes
    ----------
    reflectance, transmittance, absorptance : numpy.ndarray
        R, T and A = 1 - R - T.
    """

    reflectance: Float[np.ndarray, "*shape"]
    transmittance: Float[np.ndarray, "*shape"]
    absorptance: Float[np.ndarray, "*shape"]


@dataclass(frozen=True)
class Amplitudes:
    """What a stack does to a plane wave of one polarisation.

    Attributes
    ----------
    stack : Stack
        The stack; its ``identity`` names every model, thickness and
        uncertainty with one digest.
    wavelength : numpy.ndarray
        The vacuum wavelengths, m, broadcast against the angle.
    angle : numpy.ndarray
        The angle of incidence from the normal, rad.
    polarization : str
        ``s`` or ``p``.
    reflection, transmission : numpy.ndarray
        The complex amplitudes r and t (of the transverse electric field for s, of
        the transverse magnetic field for p; for a stack in vacuum t is also the ratio
        of the electric fields).
    reflectance, transmittance, absorptance : numpy.ndarray
        R = abs(r)^2, T = abs(t)^2 Re xi_exit / Re xi_0 and A = 1 - R - T.
    ln_transmittance : numpy.ndarray
        ln T, finite where T underflows.
    relative_transmission : numpy.ndarray
        t exp(-i k0 kappa_0 D), D the total thickness: the transmission against the
        same thickness of vacuum, which multiplies a propagated spectral amplitude.
    outside : tuple of numpy.ndarray
        For each layer, then the substrate if any, where its model is outside its
        qualified intervals (the values are still returned).
    sensitivities : Sensitivities
        The derivatives of ln T, R and the phase to every input.
    uncertainty : FilmUncertainty
        Their standard uncertainty and its components.
    """

    stack: "Stack"
    wavelength: Float[np.ndarray, "*shape"]
    angle: Float[np.ndarray, "*shape"]
    polarization: str
    reflection: Complex[np.ndarray, "*shape"]
    transmission: Complex[np.ndarray, "*shape"]
    reflectance: Float[np.ndarray, "*shape"]
    transmittance: Float[np.ndarray, "*shape"]
    absorptance: Float[np.ndarray, "*shape"]
    ln_transmittance: Float[np.ndarray, "*shape"]
    relative_transmission: Complex[np.ndarray, "*shape"]
    outside: tuple[Bool[np.ndarray, "*shape"], ...]
    sensitivities: Sensitivities = field(repr=False)
    uncertainty: FilmUncertainty = field(repr=False)


# --------------------------------------------------------------------------------------
# The admittance form


def _psi(phi: np.ndarray, e2: np.ndarray) -> np.ndarray:
    """Return psi = (e^{2i phi} - 1) / (2i phi), entire in phi, 1 at phi = 0.

    Parameters
    ----------
    phi : numpy.ndarray
        The layer's phase thickness.
    e2 : numpy.ndarray
        The factor e^{2i phi}.

    Returns
    -------
    numpy.ndarray
        The function psi.
    """
    z = 2j * phi
    series = np.zeros_like(z)
    term = np.ones_like(z)
    for k in range(_SERIES_TERMS):
        series = series + term
        term = term * z / (k + 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        direct = (e2 - 1) / z
    return np.where(np.abs(phi) < _SMALL_PHASE, series, direct)


def _scaled_sinc_slope(
    phi: np.ndarray, s: np.ndarray, a: np.ndarray, b: np.ndarray
) -> np.ndarray:
    """Return e^{i phi} d(sin phi / phi)/ds, s = phi^2: entire, -1/6 at s = 0.

    d(sin phi / phi)/ds = (cos phi - sin phi / phi) / (2s), so with
    a = e^{i phi} cos phi and b = e^{i phi} sin phi / phi the scaled slope is
    (a - b) / (2s), and near s = 0 e^{i phi} times
    sum_{k >= 1} (-1)^k k s^{k-1} / (2k + 1)!.

    Parameters
    ----------
    phi : numpy.ndarray
        The layer's phase thickness.
    s : numpy.ndarray
        The square of the phase thickness, phi^2.
    a, b : numpy.ndarray
        (1 + e^{2i phi}) / 2 and psi.

    Returns
    -------
    numpy.ndarray
        The scaled slope.
    """
    series = np.zeros_like(s)
    power = np.ones_like(s)
    factorial = 6.0
    for k in range(1, _SERIES_TERMS):
        series = series + (-1) ** k * k * power / factorial
        power = power * s
        factorial *= (2 * k + 2) * (2 * k + 3)
    with np.errstate(divide="ignore", invalid="ignore"):
        direct = (a - b) / (2 * s)
    return np.where(np.abs(phi) < _SMALL_PHASE, np.exp(1j * phi) * series, direct)


def _kappa(squared: np.ndarray) -> np.ndarray:
    """Return the root of kappa^2 with Im kappa >= 0 (Re kappa >= 0 where Im is 0).

    Parameters
    ----------
    squared : numpy.ndarray
        The square kappa^2.

    Returns
    -------
    numpy.ndarray
        The root kappa.
    """
    root = np.sqrt(squared.astype(complex))
    return np.where(np.imag(root) < 0, -root, root)


@dataclass(frozen=True)
class _Solution:
    """The amplitudes of one polarisation and their derivatives to every parameter.

    Parameters are ordered: the layers' indices, the layers' thicknesses, then the
    substrate's index (if any). Index derivatives are complex derivatives d/dN.
    """

    r: np.ndarray
    t: np.ndarray
    ln_abs_t: np.ndarray
    exit_admittance: np.ndarray
    dr: np.ndarray
    dlnt: np.ndarray
    dexit: np.ndarray


def _medium(
    n: np.ndarray, kappa0_squared: np.ndarray, polarization: Polarization
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return kappa^2, c and dc/dN of a medium.

    kappa^2 = n^2 - sin^2 theta_0 is formed as (n - 1)(n + 1) + cos^2 theta_0, which
    keeps its precision at grazing incidence, where both terms are small.

    Parameters
    ----------
    n : numpy.ndarray
        The complex index.
    kappa0_squared : numpy.ndarray
        The square of cos theta_0.
    polarization : {"s", "p"}
        The polarisation: c is 1 for s and n^2 for p.

    Returns
    -------
    tuple of numpy.ndarray
        The square kappa^2, c and dc/dN.
    """
    squared = (n - 1) * (n + 1) + kappa0_squared
    if polarization == "p":
        return squared, n**2, 2 * n
    return squared, np.ones_like(n), np.zeros_like(n)


@dataclass(frozen=True)
class _Layer:
    """One layer's terms in the admittance form, and their scaled derivatives."""

    numerator: np.ndarray
    denominator: np.ndarray
    gdn: np.ndarray
    gdd: np.ndarray
    phi: np.ndarray


def _layer(
    thickness: float,
    y: np.ndarray,
    dy: np.ndarray,
    own: tuple[int, int],
    k0: np.ndarray,
    medium: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
) -> _Layer:
    """Return one layer's numerator and denominator of Y_j, and their derivatives.

    Both are scaled by e^{i phi} (so only decaying exponentials appear); their
    derivatives are scaled alike, so dY = (g dN D - N g dD) / D^2 holds with the
    scaled terms, and d ln(1/D) = -g dD / D. The layer's own index and thickness act
    through s = phi^2 (on cos phi and sin phi / phi), through kappa^2 k0 d / c and
    through c k0 d; every other parameter through Y_{j+1}.

    Parameters
    ----------
    thickness : float
        The layer's thickness, m.
    y, dy : numpy.ndarray
        Y_{j+1} and its derivatives to every parameter.
    own : tuple of int
        The positions of the layer's index and thickness among the parameters.
    k0 : numpy.ndarray
        The vacuum wavenumber omega / c, 1/m.
    medium : tuple of numpy.ndarray
        The layer's complex index, and its kappa^2, c and dc/dN.

    Returns
    -------
    _Layer
        The terms.
    """
    n, squared, c, dc = medium
    depth = k0 * thickness
    phi = depth * _kappa(squared)
    s = depth**2 * squared
    e2 = np.exp(2j * phi)
    a = (1 + e2) / 2
    b = _psi(phi, e2)
    slope = _scaled_sinc_slope(phi, s, a, b)
    ratio = squared / c
    numerator = a * y - 1j * ratio * depth * b
    denominator = a - 1j * c * depth * b * y
    # d s, d(kappa^2 k0 d / c) and d(c k0 d) with respect to the index and thickness.
    partials = {
        own[0]: (
            2 * depth**2 * n,
            depth * (2 * n * c - squared * dc) / c**2,
            depth * dc,
        ),
        own[1]: (2 * k0 * depth * squared, k0 * ratio, k0 * c),
    }
    gdn = a * dy
    gdd = -1j * c * depth * b * dy
    for p, (ds, dratio, dproduct) in partials.items():
        g_cos, g_sinc = -b / 2 * ds, slope * ds
        gdn[p] += g_cos * y - 1j * dratio * b - 1j * ratio * depth * g_sinc
        gdd[p] += g_cos - 1j * dproduct * b * y - 1j * c * depth * g_sinc * y
    return _Layer(numerator, denominator, gdn, gdd, phi)


def _solve(
    index: np.ndarray,
    thickness: np.ndarray,
    exit_index: np.ndarray | None,
    k0: np.ndarray,
    kappa0: np.ndarray,
    polarization: Polarization,
) -> _Solution:
    """Return the amplitudes and their derivatives, by the admittance form.

    Parameters
    ----------
    index : numpy.ndarray
        The layers' complex indices, shape (m, *shape).
    thickness : numpy.ndarray
        The layers' thicknesses, m, shape (m,).
    exit_index : numpy.ndarray or None
        The substrate's complex index, or None for vacuum.
    k0 : numpy.ndarray
        The vacuum wavenumber omega / c, 1/m.
    kappa0 : numpy.ndarray
        The cosine of theta_0 (the incidence medium is vacuum), > 0.
    polarization : {"s", "p"}
        The polarisation.

    Returns
    -------
    _Solution
        The amplitudes and their derivatives.
    """
    m = len(thickness)
    shape = np.shape(k0)
    kappa0_squared = kappa0**2
    dy = np.zeros((2 * m + (exit_index is not None), *shape), dtype=complex)
    dexit = np.zeros(shape, dtype=complex)
    if exit_index is None:
        y = kappa0.astype(complex)
    else:
        squared, c, dc = _medium(exit_index, kappa0_squared, polarization)
        kappa = _kappa(squared)
        y = kappa / c
        with np.errstate(divide="ignore", invalid="ignore"):
            # The square-root singularity of total reflection at the exit's critical
            # angle (OEP 10, section 4.5).
            dexit = exit_index / (kappa * c) - kappa * dc / c**2
        dy[2 * m] = dexit
    exit_admittance = y
    dlnt = np.zeros_like(dy)
    t = np.ones(shape, dtype=complex)
    ln_abs_t = np.zeros(shape)
    for j in range(m - 1, -1, -1):
        medium = (index[j], *_medium(index[j], kappa0_squared, polarization))
        terms = _layer(thickness[j], y, dy, (j, m + j), k0, medium)
        dy = (
            terms.gdn * terms.denominator - terms.numerator * terms.gdd
        ) / terms.denominator**2
        dlnt -= terms.gdd / terms.denominator
        t = t * np.exp(1j * terms.phi) / terms.denominator
        ln_abs_t += -np.imag(terms.phi) - np.log(np.abs(terms.denominator))
        y = terms.numerator / terms.denominator
    total = kappa0 + y
    r = (kappa0 - y) / total
    dr = -2 * kappa0 * dy / total**2
    dlnt -= dy / total
    t = t * 2 * kappa0 / total
    ln_abs_t += np.log(2 * kappa0) - np.log(np.abs(total))
    return _Solution(r, t, ln_abs_t, exit_admittance, dr, dlnt, dexit)


def _angles(
    angle: ArrayLike | float | None, grazing_angle: ArrayLike | float | None
) -> tuple[np.ndarray, np.ndarray]:
    """Return the angle of incidence and cos theta_0, from either angle.

    Parameters
    ----------
    angle : array_like or float or None
        The angle of incidence from the normal, rad, in [0, pi/2).
    grazing_angle : array_like or float or None
        The angle from the surface, rad, in (0, pi/2].

    Returns
    -------
    tuple of numpy.ndarray
        The angle of incidence and its cosine (the sine of the grazing angle, to full
        precision at grazing incidence).

    Raises
    ------
    ArgumentError
        If both are given, or an angle is out of its range.
    """
    if angle is not None and grazing_angle is not None:
        msg = "give the angle of incidence or the grazing angle, not both"
        raise ArgumentError(msg)
    if grazing_angle is not None:
        graze = np.asarray(grazing_angle, dtype=float)
        if not np.all((graze > 0) & (graze <= math.pi / 2)):
            msg = "a grazing angle is in (0, pi/2], rad"
            raise ArgumentError(msg)
        return np.asarray(math.pi / 2 - graze), np.asarray(np.sin(graze))
    theta = np.asarray(0.0 if angle is None else angle, dtype=float)
    if not np.all((theta >= 0) & (theta < math.pi / 2)):
        msg = (
            "an angle of incidence is in [0, pi/2) rad: grazing and beyond are refused"
        )
        raise ArgumentError(msg)
    return theta, np.asarray(np.cos(theta))


def _input_names(models: Sequence[Model]) -> list[str]:
    """Return a name for each distinct model, unique even if two share a name.

    Parameters
    ----------
    models : sequence of Model
        The distinct models.

    Returns
    -------
    list of str
        Their names, with a digest prefix where a name repeats.
    """
    names = [m.name for m in models]
    return [
        name if names.count(name) == 1 else f"{name}@{m.identity.digest[:12]}"
        for name, m in zip(names, models, strict=True)
    ]


def _contribution(sensitivity: np.ndarray, uncertainty: np.ndarray) -> np.ndarray:
    """Return a signed contribution: zero where the input does not matter.

    Parameters
    ----------
    sensitivity : numpy.ndarray
        The derivative.
    uncertainty : numpy.ndarray
        The input's standard uncertainty, NaN where it has none.

    Returns
    -------
    numpy.ndarray
        The sensitivity times the uncertainty.
    """
    return np.where(sensitivity == 0, 0.0, sensitivity * uncertainty)


def _reshaped(result: Amplitudes, shape: tuple[int, ...]) -> Amplitudes:
    """Return a result computed on flat arrays with every array in the given shape.

    Parameters
    ----------
    result : Amplitudes
        The flat result.
    shape : tuple of int
        The broadcast shape of the wavelengths and the angles.

    Returns
    -------
    Amplitudes
        The result in that shape.
    """

    def component(c: Component) -> Component:
        """Return one component reshaped.

        Parameters
        ----------
        c : Component
            The flat component.

        Returns
        -------
        Component
            The reshaped component.
        """
        return Component(
            c.ln_transmittance.reshape(shape),
            c.reflectance.reshape(shape),
            c.phase.reshape(shape),
        )

    unc = result.uncertainty
    arrays = (
        "wavelength",
        "angle",
        "reflection",
        "transmission",
        "reflectance",
        "transmittance",
        "absorptance",
        "ln_transmittance",
        "relative_transmission",
    )
    return replace(
        result,
        **{name: getattr(result, name).reshape(shape) for name in arrays},
        outside=tuple(o.reshape(shape) for o in result.outside),
        sensitivities=Sensitivities(
            FrozenMapping(
                {k: component(c) for k, c in result.sensitivities.inputs.items()}
            )
        ),
        uncertainty=FilmUncertainty(
            ln_transmittance=unc.ln_transmittance.reshape(shape),
            reflectance=unc.reflectance.reshape(shape),
            phase=unc.phase.reshape(shape),
            components=FrozenMapping(
                {k: component(c) for k, c in unc.components.items()}
            ),
            unquantified=unc.unquantified,
        ),
    )


@dataclass(frozen=True)
class Stack(Identified):
    """A plane stack of films on a substrate or free-standing, lit from vacuum.

    Attributes
    ----------
    layers : sequence of Layer
        The films, the incidence side first (kept as a tuple).
    substrate : Model or None
        The exit medium's model (a material, a model name or a model may be given),
        or None for vacuum (a free-standing film).

    Raises
    ------
    ArgumentError
        If a face exposed to vacuum of a material that forms a surface layer
        (aluminium) has none stated (OEP 10, Q7: an oxide of zero thickness is a
        statement and is accepted).

    Examples
    --------
    >>> oxide = Layer("table/Al2O3_amorphous", 5e-9)
    >>> foil = Stack([oxide, Layer("Al", 200e-9), oxide])
    >>> a = foil.amplitudes(20.66e-9, warn=False)   # 60 eV, normal incidence
    >>> round(float(a.transmittance), 3)
    0.425
    """

    IDENTITY_KIND: ClassVar[str] = "film_stack"
    EVALUATION_VERSION: ClassVar[int] = EVALUATION_VERSION

    layers: Sequence[Layer]
    substrate: Model | str | None = None

    def __post_init__(self) -> None:
        """Resolve the substrate, and refuse an unstated surface layer.

        Raises
        ------
        ArgumentError
            If a surface layer is not stated.
        """
        object.__setattr__(self, "layers", tuple(self.layers))
        if self.substrate is not None:
            object.__setattr__(self, "substrate", _resolve(self.substrate, None))
        super().__post_init__()
        self._check_surfaces()

    @property
    def exit_model(self) -> Model | None:
        """The substrate's model, or None for vacuum.

        Returns
        -------
        Model or None
            The model.
        """
        return self.substrate if isinstance(self.substrate, Model) else None

    def _check_surfaces(self) -> None:
        """Refuse a face exposed to vacuum whose material forms an unstated layer.

        Raises
        ------
        ArgumentError
            If a surface layer is missing.
        """
        exposed = []
        if self.layers:
            exposed.append(self.layers[0].material)
            if self.exit_model is None:
                exposed.append(self.layers[-1].material)
        elif self.exit_model is not None:
            exposed.append(self.exit_model.material)
        for material in exposed:
            surface = surface_layer(material)
            if surface is not None:
                msg = (
                    f"{material} has a face exposed to vacuum with no surface layer: "
                    f"state its {surface.layer_material} as a Layer "
                    f"({surface.model!r}), zero thickness allowed; there is no "
                    "default (OEP 10, Q7)"
                )
                raise ArgumentError(msg)

    def _identity_label(self) -> tuple[str, str, tuple[str, ...]]:
        """Return the stack's name, materials and sources.

        Returns
        -------
        tuple
            ``(name, material, sources)``.
        """
        parts = [layer.label for layer in self.layers]
        exit_model = self.exit_model
        parts.append(f"on {exit_model.name}" if exit_model else "free-standing")
        models = [layer.model for layer in self.layers]
        models += [exit_model] if exit_model else []
        material = "|".join(dict.fromkeys(m.material for m in models))
        sources = sorted({s for m in models for s in m.identity.sources})
        return f"stack[{', '.join(parts)}]", material, tuple(sources)

    def _models(self) -> tuple[list[Model], list[str]]:
        """Return the distinct models of the stack and their input names.

        Returns
        -------
        tuple
            The models (layers first, then the substrate) and their names.
        """
        found: dict[str, Model] = {}
        for layer in self.layers:
            found.setdefault(layer.model.identity.digest, layer.model)
        exit_model = self.exit_model
        if exit_model is not None:
            found.setdefault(exit_model.identity.digest, exit_model)
        models = list(found.values())
        return models, _input_names(models)

    def amplitudes(
        self,
        wavelength: ArrayLike | float,
        angle: ArrayLike | float | None = None,
        *,
        grazing_angle: ArrayLike | float | None = None,
        polarization: str = "s",
        warn: bool = True,
    ) -> Amplitudes:
        """Return the stack's amplitudes, powers, sensitivities and uncertainty.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelengths, m, any shape.
        angle : array_like or float, optional
            The angle of incidence from the normal, rad, in [0, pi/2), broadcast
            against the wavelengths; 0 by default.
        grazing_angle : array_like or float, optional
            Instead of ``angle``, the angle from the surface, rad, in (0, pi/2].
        polarization : {"s", "p"}, optional
            The transverse electric (s) or transverse magnetic (p) wave; s by default.
        warn : bool, optional
            Warn (:class:`~optmat.exceptions.ModelRangeWarning`) where a layer's model
            is outside its qualified intervals; True by default. ``outside`` says where
            either way.

        Returns
        -------
        Amplitudes
            The result.

        Raises
        ------
        ArgumentError
            If a wavelength is not positive and finite, an angle is out of its range
            or both angles are given, or the polarisation is not s or p.
        """
        if polarization not in {"s", "p"}:
            msg = f"polarization is 's' or 'p', not {polarization!r}"
            raise ArgumentError(msg)
        wavelength = _validity.checked_wavelength(wavelength, "films", static=False)
        theta, kappa0 = _angles(angle, grazing_angle)
        shape = np.broadcast_shapes(wavelength.shape, theta.shape)
        # The work is done on flat arrays (no 0-d arithmetic), reshaped at the end.
        size = math.prod(shape)
        wl = np.broadcast_to(wavelength, shape).reshape(size)
        k0 = 2 * math.pi / wl
        kappa0 = np.broadcast_to(kappa0, shape).reshape(size)
        exit_model = self.exit_model
        evaluated = [layer.model for layer in self.layers]
        evaluated += [exit_model] if exit_model else []
        outside = tuple(m.outside(wl) for m in evaluated)
        if warn and any(np.any(o) for o in outside):
            names = sorted(
                {m.name for m, o in zip(evaluated, outside, strict=True) if np.any(o)}
            )
            msg = (
                f"films: {', '.join(names)} evaluated outside the range its source "
                "supports; see Amplitudes.outside"
            )
            warnings.warn(msg, ModelRangeWarning, stacklevel=2)
        indices = {
            m.identity.digest: np.asarray(
                m.refractive_index(wl, warn=False), dtype=complex
            )
            for m in evaluated
        }
        index = np.array(
            [indices[layer.model.identity.digest] for layer in self.layers],
            dtype=complex,
        ).reshape((len(self.layers), size))
        thickness = np.array([layer.thickness for layer in self.layers], dtype=float)
        exit_index = indices[exit_model.identity.digest] if exit_model else None
        wave: Polarization = "p" if polarization == "p" else "s"
        solution = _solve(index, thickness, exit_index, k0, kappa0, wave)
        theta = np.broadcast_to(theta, shape).reshape(size)
        result = self._result(solution, (wl, theta, kappa0, k0), polarization, outside)
        return _reshaped(result, shape)

    def _result(
        self,
        solution: _Solution,
        geometry: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
        polarization: str,
        outside: tuple[np.ndarray, ...],
    ) -> Amplitudes:
        """Return the result from the solution: powers, sensitivities, uncertainty.

        Parameters
        ----------
        solution : _Solution
            The amplitudes and their derivatives.
        geometry : tuple of numpy.ndarray
            The broadcast wavelengths, angles, cos theta_0 and omega / c.
        polarization : str
            ``s`` or ``p``.
        outside : tuple of numpy.ndarray
            Where each model is outside its intervals.

        Returns
        -------
        Amplitudes
            The result.
        """
        wavelength, theta, kappa0, k0 = geometry
        r, t = solution.r, solution.t
        real_exit = np.real(solution.exit_admittance)
        with np.errstate(divide="ignore"):
            ln_t = 2 * solution.ln_abs_t + np.log(real_exit) - np.log(kappa0)
        transmittance = np.abs(t) ** 2 * real_exit / kappa0
        reflectance = np.abs(r) ** 2
        total = math.fsum(layer.thickness for layer in self.layers)
        relative = t * np.exp(-1j * k0 * kappa0 * total)
        inputs = self._sensitivities(solution, r, k0 * kappa0, real_exit)
        return Amplitudes(
            stack=self,
            wavelength=np.asarray(wavelength),
            angle=np.asarray(theta),
            polarization=polarization,
            reflection=r,
            transmission=t,
            reflectance=reflectance,
            transmittance=transmittance,
            absorptance=1 - reflectance - transmittance,
            ln_transmittance=ln_t,
            relative_transmission=relative,
            outside=outside,
            sensitivities=Sensitivities(FrozenMapping(inputs)),
            uncertainty=self._uncertainty(inputs, wavelength),
        )

    def _sensitivities(
        self,
        solution: _Solution,
        r: np.ndarray,
        vacuum_phase: np.ndarray,
        real_exit: np.ndarray,
    ) -> dict[str, Component]:
        """Return the sensitivities of ln T, R and the phase to every input.

        Parameters
        ----------
        solution : _Solution
            The amplitudes and their derivatives.
        r : numpy.ndarray
            The reflection amplitude.
        vacuum_phase : numpy.ndarray
            The vacuum path's phase per unit thickness, k0 cos theta_0, 1/m.
        real_exit : numpy.ndarray
            Re xi of the exit medium.

        Returns
        -------
        dict of str to Component
            By input name.
        """
        m = len(self.layers)
        out: dict[str, Component] = {}
        for i in range(m):
            dlnt, dr = solution.dlnt[m + i], solution.dr[m + i]
            out[f"thickness/{i}"] = Component(
                2 * np.real(dlnt),
                2 * np.real(np.conj(r) * dr),
                np.imag(dlnt) - vacuum_phase,
            )
        models, names = self._models()
        position = {model.identity.digest: k for k, model in enumerate(models)}
        shape = np.shape(r)
        dlnt_model = np.zeros((len(models), *shape), dtype=complex)
        dr_model = np.zeros((len(models), *shape), dtype=complex)
        dexit_model = np.zeros((len(models), *shape), dtype=complex)
        for i, layer in enumerate(self.layers):
            k = position[layer.model.identity.digest]
            dlnt_model[k] += solution.dlnt[i]
            dr_model[k] += solution.dr[i]
        exit_model = self.exit_model
        if exit_model is not None:
            k = position[exit_model.identity.digest]
            dlnt_model[k] += solution.dlnt[2 * m]
            dr_model[k] += solution.dr[2 * m]
            with np.errstate(divide="ignore", invalid="ignore"):
                dexit_model[k] = solution.dexit / real_exit
        for k, name in enumerate(names):
            dlnt, dr, dexit = dlnt_model[k], dr_model[k], dexit_model[k]
            # n is the real part of the complex variable N, k the imaginary: d/dk is
            # i d/dN for the holomorphic r and ln t; Re xi_exit is not holomorphic.
            out[f"n/{name}"] = Component(
                2 * np.real(dlnt) + np.real(dexit),
                2 * np.real(np.conj(r) * dr),
                np.imag(dlnt),
            )
            out[f"k/{name}"] = Component(
                -2 * np.imag(dlnt) - np.imag(dexit),
                -2 * np.imag(np.conj(r) * dr),
                np.real(dlnt),
            )
        return out

    def _uncertainty(
        self, inputs: Mapping[str, Component], wavelength: np.ndarray
    ) -> FilmUncertainty:
        """Return the combined uncertainty and its components (OEP 10, Q6).

        Parameters
        ----------
        inputs : Mapping of str to Component
            The sensitivities.
        wavelength : numpy.ndarray
            The broadcast wavelengths, m.

        Returns
        -------
        FilmUncertainty
            The uncertainty.
        """
        shape = wavelength.shape
        standard: dict[str, np.ndarray] = {}
        for i, layer in enumerate(self.layers):
            given = layer.thickness_uncertainty
            standard[f"thickness/{i}"] = np.full(
                shape, math.nan if given is None else given
            )
        models, names = self._models()
        for model, name in zip(models, names, strict=True):
            index = index_uncertainty(model, wavelength)
            standard[f"n/{name}"] = index.n
            standard[f"k/{name}"] = index.k
        components = {
            name: Component(
                _contribution(sens.ln_transmittance, standard[name]),
                _contribution(sens.reflectance, standard[name]),
                _contribution(sens.phase, standard[name]),
            )
            for name, sens in inputs.items()
        }
        finite = np.isfinite(wavelength)
        unquantified = tuple(
            name for name, u in standard.items() if np.any(np.isnan(u) & finite)
        )

        def combined(part: str) -> np.ndarray:
            """Return the root sum of squares of one quantity's components.

            Parameters
            ----------
            part : str
                ``ln_transmittance``, ``reflectance`` or ``phase``.

            Returns
            -------
            numpy.ndarray
                NaN wherever a component is NaN.
            """
            squares = [getattr(c, part) ** 2 for c in components.values()]
            return np.sqrt(np.sum(squares, axis=0)) if squares else np.zeros(shape)

        return FilmUncertainty(
            ln_transmittance=combined("ln_transmittance"),
            reflectance=combined("reflectance"),
            phase=combined("phase"),
            components=FrozenMapping(components),
            unquantified=unquantified,
        )

    def unpolarized(
        self,
        wavelength: ArrayLike | float,
        angle: ArrayLike | float | None = None,
        *,
        grazing_angle: ArrayLike | float | None = None,
        warn: bool = True,
    ) -> Powers:
        """Return the powers for unpolarised light: the mean of s and p.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelengths, m.
        angle : array_like or float, optional
            The angle of incidence, rad, in [0, pi/2); 0 by default.
        grazing_angle : array_like or float, optional
            Instead, the angle from the surface, rad, in (0, pi/2].
        warn : bool, optional
            Warn where a layer's model is outside its intervals; True by default.

        Returns
        -------
        Powers
            R, T and A.

        Raises
        ------
        ArgumentError
            As :meth:`amplitudes`.

        Examples
        --------
        >>> mirror = Stack([], substrate="Au")
        >>> R = mirror.unpolarized(4.0e-9, grazing_angle=0.02, warn=False).reflectance
        >>> 0.5 < float(R) < 1
        True
        """
        s = self.amplitudes(
            wavelength, angle, grazing_angle=grazing_angle, polarization="s", warn=warn
        )
        p = self.amplitudes(
            wavelength, angle, grazing_angle=grazing_angle, polarization="p", warn=False
        )
        return Powers(
            reflectance=np.asarray((s.reflectance + p.reflectance) / 2),
            transmittance=np.asarray((s.transmittance + p.transmittance) / 2),
            absorptance=np.asarray((s.absorptance + p.absorptance) / 2),
        )
