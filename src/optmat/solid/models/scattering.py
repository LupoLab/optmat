# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Scattering-factor models: the complex index of a solid from its atoms (OEP 10).

Henke et al. give the index of a material whose atoms scatter independently from the
atomic forward-scattering factors :math:`f_1 + if_2` of its elements and their number
densities :math:`N_q` (Henke, Gullikson and Davis 1993, Eq. 3 and Eqs. 17-18):

.. math::

   n + ik = 1 - \frac{r_e\lambda^2}{2\pi}\sum_q N_q (f_{1q} - i f_{2q}),

in this package's convention (:math:`k \ge 0` absorbs; their :math:`n = 1 - \delta - i
\beta` has :math:`k = \beta`). A model ``henke/<material>`` holds a composition (atoms
of each element per formula unit), the mass of each atom (henke_1993's Table I) and a
mass density, from which :math:`N_q = \rho\,n_q / \sum_p n_p m_p`. The factors are
CXRO's files (``data/external/henke``); the sum over the elements is tabulated on the
union of their energy grids, interpolated linearly in energy for :math:`f_1` and in log
energy and log :math:`f_2` for :math:`f_2`, from the highest energy at which every file
gives :math:`f_1` to 30 keV. Outside that the model has no value (NaN).

**Density** (OEP 10, Q9). The index is linear in the density, which for a film is not
the bulk value. A model carries the bulk density where a citable one is curated
(``mass_density``, kg/m^3, with its dataset), and none (NaN) otherwise, when it cannot
be evaluated until one is given (``with_parameters(mass_density=...)``, or the
``mass_density`` of a :class:`optmat.solid.films.Layer`, which requires it).

**Where it holds** (OEP 10, section 4.7 and Q11). The independent-atom picture fails
near absorption edges and in the valence region (for aluminium the index is wrong by
tens of per cent from 40 to at least 100 eV). There is no energy above which it is
qualified: a model is qualified only in the intervals where a comparison with measured
constants of the same material holds for both n and k within the measured constants'
stated or spread uncertainty. With such intervals its status is ``comparison``;
without, ``untested``, and every evaluation warns. The model's
:attr:`~ScatteringFactorModel.qualified` holds them;
:attr:`~optmat.solid.models.base.Model.intervals` is the range in which the model has
values. The configuration is ``data/solid/scattering_factors.toml``.
"""

import functools
import math
import tomllib
import warnings
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any, ClassVar, Final

import numpy as np
from jaxtyping import Complex, Float
from numpy.typing import ArrayLike

from optmat import _catalogue, _validity
from optmat.constants import CLASSICAL_ELECTRON_RADIUS, E_CHARGE, HBAR, C
from optmat.exceptions import ArgumentError, DataError, ModelRangeWarning
from optmat.identity import parse_status
from optmat.materials import as_material
from optmat.solid import SOLID_DATA_DIRECTORY
from optmat.solid.models._defaults import curated
from optmat.solid.models.base import Model
from optmat.solid.models.tabulated import HENKE_DIRECTORY

__all__ = [
    "SCATTERING_FACTORS_FILE",
    "ScatteringFactorModel",
    "scattering_factor_models",
]

SCATTERING_FACTORS_FILE: Final = SOLID_DATA_DIRECTORY / "scattering_factors.toml"
"""The scattering-factor models' configuration: composition, density, qualification."""

_MASS_UNITS: Final = {"g": 1e-3, "kg": 1.0}
"""Factors from an atom mass's unit to kg."""

_DENSITY_UNITS: Final = {"kg/m3": 1.0, "g/cm3": 1e3}
"""Factors from a mass density's unit to kg/m^3."""

_ATOM_DENSITY_UNITS: Final = {"m-3": 1.0, "cm-3": 1e6}
"""Factors from an atom density's unit to m^-3."""

_NO_F1: Final = -9000.0
"""CXRO writes f1 = -9999 where it gives none."""

_HC_EV_M: Final = 2 * math.pi * HBAR * C / E_CHARGE
"""h c / e, eV m: the vacuum wavelength of a photon of 1 eV."""


@dataclass(frozen=True)
class ScatteringFactorModel(Model):
    """A solid's complex index from its atoms' scattering factors (OEP 10, Q9-Q13).

    Attributes
    ----------
    composition : tuple of tuple
        ``(element, atoms per formula unit)``, the element as CXRO's file names it
        (``"Zr"`` reads ``zr.nff``).
    atom_mass : tuple of float
        The mass of one atom of each element, kg (henke_1993's Table I).
    mass_density : float
        The mass density, kg/m^3; NaN where none is curated, and the model then
        refuses to be evaluated.
    density_source : str
        The dataset the density comes from, or empty.
    energy : numpy.ndarray
        The photon energies of the tabulated sum, eV, increasing.
    f1, f2 : numpy.ndarray
        The sums over the formula unit of the atoms' f1 and f2 (electrons) there.
    qualified : tuple of tuple of float
        The vacuum-wavelength intervals, m, in which a comparison with measured
        constants qualifies the model; empty where none is held.
    comparison : str
        The model of measured constants the qualification rests on, or empty.
    """

    composition: tuple[tuple[str, float], ...] = ()
    atom_mass: tuple[float, ...] = ()
    mass_density: float = math.nan
    density_source: str = ""
    energy: Float[np.ndarray, " n"] = field(
        default_factory=lambda: np.zeros(0), repr=False
    )
    f1: Float[np.ndarray, " n"] = field(default_factory=lambda: np.zeros(0), repr=False)
    f2: Float[np.ndarray, " n"] = field(default_factory=lambda: np.zeros(0), repr=False)
    qualified: tuple[tuple[float, float], ...] = ()
    comparison: str = ""

    EVALUATION_VERSION: ClassVar[int] = 1
    INPUTS: ClassVar[tuple[str, ...]] = ("mass_density",)
    DERIVED: ClassVar[tuple[str, ...]] = ("wavelength_range",)

    def _override(self, changes: Mapping[str, Any]) -> "ScatteringFactorModel":
        """Return the model at another density; a caller's density has no source.

        Parameters
        ----------
        changes : Mapping
            ``mass_density``, kg/m^3.

        Returns
        -------
        ScatteringFactorModel
            The rebuilt model.

        Raises
        ------
        ArgumentError
            If the density is not finite and positive.
        """
        density = float(changes["mass_density"])
        if not (math.isfinite(density) and density > 0):
            msg = f"{self.name}: a mass density is finite and > 0, kg/m^3"
            raise ArgumentError(msg)
        return super()._override({"mass_density": density, "density_source": ""})

    def _sources(self) -> tuple[str, ...]:
        """Return the source records the model rests on.

        Returns
        -------
        tuple of str
            The record henke_1993 and the density's source, where it has one.
        """
        head = self.density_source.split("/")[0]
        return (
            ("henke_1993", head) if head and head != "henke_1993" else ("henke_1993",)
        )

    @property
    def formula_mass(self) -> float:
        """The mass of one formula unit, kg.

        Returns
        -------
        float
            The sum of the atoms' masses weighted by the composition.
        """
        return math.fsum(
            count * mass
            for (_, count), mass in zip(self.composition, self.atom_mass, strict=True)
        )

    def outside(self, wavelength: ArrayLike | float) -> np.ndarray:
        """Return where wavelengths lie outside every qualified interval.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            True outside :attr:`qualified`: everywhere when it is empty.
        """
        return _validity.outside(np.asarray(wavelength, dtype=float), self.qualified)

    def _omega(self, wavelength: ArrayLike | float, *, warn: bool) -> np.ndarray:
        """Convert vacuum wavelengths to angular frequencies, warning where unqualified.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m.
        warn : bool
            Warn where a wavelength lies outside every qualified interval.

        Returns
        -------
        numpy.ndarray
            Angular frequency, rad/s.
        """
        wavelength = _validity.checked_wavelength(wavelength, self.name, static=False)
        if warn and np.any(self.outside(wavelength)):
            where = (
                f"{_validity.describe(self.qualified)}, where a comparison with "
                f"measured constants ({self.comparison}) qualifies it"
                if self.qualified
                else "any qualified interval: it has none, being untested against "
                "measured constants"
            )
            msg = (
                f"{self.name} ({self.material}) evaluated outside {where} (OEP 10, Q11)"
            )
            warnings.warn(msg, ModelRangeWarning, stacklevel=3)
        return np.asarray(2 * math.pi * C / wavelength)

    def _index_and_slope(self, omega: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return n + ik and d(n + ik)/d omega; NaN outside the tabulated energies.

        Parameters
        ----------
        omega : numpy.ndarray
            Angular frequency, rad/s.

        Returns
        -------
        tuple of numpy.ndarray
            The complex index and its derivative, s/rad.

        Raises
        ------
        ArgumentError
            If the model has no density.
        """
        if not math.isfinite(self.mass_density):
            msg = (
                f"{self.name} has no curated density: give one, as "
                "with_parameters(mass_density=...) in kg/m^3 or a Layer's "
                "mass_density (OEP 10, Q9)"
            )
            raise ArgumentError(msg)
        energy = np.asarray(omega, dtype=float) * HBAR / E_CHARGE
        inside = (energy >= self.energy[0]) & (energy <= self.energy[-1])
        e = np.where(inside, energy, self.energy[0])
        last = self.energy.size - 2
        i = np.clip(np.searchsorted(self.energy, e, side="right") - 1, 0, last)
        e0, e1 = self.energy[i], self.energy[i + 1]
        slope1 = (self.f1[i + 1] - self.f1[i]) / (e1 - e0)
        f1 = self.f1[i] + slope1 * (e - e0)
        slope2 = np.log(self.f2[i + 1] / self.f2[i]) / np.log(e1 / e0)
        f2 = self.f2[i] * np.exp(slope2 * np.log(e / e0))
        units = self.mass_density / self.formula_mass
        # n + ik = 1 - A (f1 - i f2) / E^2, A = r_e (h c / e)^2 N / (2 pi).
        a = CLASSICAL_ELECTRON_RADIUS * _HC_EV_M**2 * units / (2 * math.pi)
        index = 1 - a * (f1 - 1j * f2) / e**2
        # d/dE of f/E^2, then dE/d omega = hbar / e.
        df = slope1 - 1j * f2 * slope2 / e
        slope = -a * (df / e**2 - 2 * (f1 - 1j * f2) / e**3) * HBAR / E_CHARGE
        return (
            np.where(inside, index, complex(math.nan, math.nan)),
            np.where(inside, slope, complex(math.nan, math.nan)),
        )

    def _permittivity(
        self, omega: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        """Return epsilon = (n + ik)^2.

        Parameters
        ----------
        omega : numpy.ndarray
            Angular frequency, rad/s.

        Returns
        -------
        numpy.ndarray
            The permittivity; NaN outside the tabulated energies.
        """
        index, _ = self._index_and_slope(omega)
        return np.asarray(index**2)

    def _dpermittivity_domega(
        self, omega: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        """Return d epsilon / d omega = 2 (n + ik) d(n + ik)/d omega.

        Parameters
        ----------
        omega : numpy.ndarray
            Angular frequency, rad/s.

        Returns
        -------
        numpy.ndarray
            The derivative, s/rad.
        """
        index, slope = self._index_and_slope(omega)
        return np.asarray(2 * index * slope)


def _dataset_value(key: str, quantity: str, material: str, where: str) -> tuple:
    """Return a one-value dataset's scaled value and unit, checked.

    Parameters
    ----------
    key : str
        ``<source>/<dataset>``.
    quantity : str
        The quantity it must hold.
    material : str
        The material it must be of.
    where : str
        The configuration entry, for messages.

    Returns
    -------
    tuple
        The value, the unit and the dataset.

    Raises
    ------
    DataError
        If there is no such dataset or it is not one value of the quantity.
    """
    try:
        dataset = _catalogue.dataset(key)
    except KeyError:
        msg = f"{where}: no dataset {key!r}"
        raise DataError(msg) from None
    if (
        dataset.quantity != quantity
        or dataset.material != material
        or len(dataset) != 1
    ):
        msg = f"{where}: {key} is not one {quantity} of {material}"
        raise DataError(msg)
    return float(dataset.scaled_values()[0]), dataset.unit, dataset


@functools.cache
def _factors(element: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return CXRO's file of an element where it gives f1: energy (eV), f1, f2.

    Parameters
    ----------
    element : str
        The element's symbol.

    Returns
    -------
    tuple of numpy.ndarray
        The energies, increasing, and f1 and f2 there.

    Raises
    ------
    DataError
        If the energies do not increase or an f2 is not positive.
    """
    table = np.loadtxt(HENKE_DIRECTORY / f"{element.lower()}.nff", skiprows=1)
    given = table[table[:, 1] > _NO_F1]
    energy, f1, f2 = given[:, 0], given[:, 1], given[:, 2]
    if np.any(np.diff(energy) <= 0) or np.any(f2 <= 0):
        msg = f"{element.lower()}.nff: the energies must increase and f2 be positive"
        raise DataError(msg)
    return energy, f1, f2


def _summed(
    composition: tuple[tuple[str, float], ...],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return the composition's summed factors on the union of the files' grids.

    Parameters
    ----------
    composition : tuple of tuple
        ``(element, atoms per formula unit)``.

    Returns
    -------
    tuple of numpy.ndarray
        Energies, eV, from the highest first energy with f1 to the lowest last
        energy, and the summed f1 and f2 there.
    """
    files = [_factors(element) for element, _ in composition]
    low = max(e[0] for e, _, _ in files)
    high = min(e[-1] for e, _, _ in files)
    grid = np.unique(np.concatenate([e for e, _, _ in files]))
    grid = grid[(grid >= low) & (grid <= high)]
    f1 = np.zeros_like(grid)
    f2 = np.zeros_like(grid)
    for (energy, g1, g2), (_, count) in zip(files, composition, strict=True):
        f1 += count * np.interp(grid, energy, g1)
        f2 += count * np.exp(np.interp(np.log(grid), np.log(energy), np.log(g2)))
    return grid, f1, f2


def _density(entry: Mapping[str, Any], material: str, mass: float, where: str) -> float:
    """Return a configured bulk density, kg/m^3, or NaN where none is named.

    Parameters
    ----------
    entry : Mapping
        The model's configuration.
    material : str
        The material.
    mass : float
        The mass of one formula unit, kg.
    where : str
        The entry, for messages.

    Returns
    -------
    float
        The mass density, kg/m^3: a ``mass_density`` dataset's, or an ``atom_density``
        dataset's (atoms of a one-element material) times the atom's mass.

    Raises
    ------
    DataError
        If the dataset is of another kind or unit.
    """
    key = str(entry.get("bulk_density", ""))
    if not key:
        return math.nan
    try:
        quantity = _catalogue.dataset(key).quantity
    except KeyError:
        msg = f"{where}: no dataset {key!r}"
        raise DataError(msg) from None
    if quantity == "atom_density":
        value, unit, dataset = _dataset_value(key, quantity, material, where)
        composition = entry["composition"]
        if dataset.parameters.get("counts") != "atoms" or len(composition) != 1:
            msg = f"{where}: {key} counts atoms of a one-element material only"
            raise DataError(msg)
        return value * _ATOM_DENSITY_UNITS[unit] * mass
    value, unit, _ = _dataset_value(key, "mass_density", material, where)
    return value * _DENSITY_UNITS[unit]


def _build(material: str, entry: Mapping[str, Any]) -> ScatteringFactorModel:
    """Build one scattering-factor model from its configuration.

    Parameters
    ----------
    material : str
        The material's id.
    entry : Mapping
        Its ``[models.<material>]`` table.

    Returns
    -------
    ScatteringFactorModel
        The model, its status declared by the configuration.

    Raises
    ------
    DataError
        If the status does not match the qualification, or a dataset is unusable.
    """
    where = f"{SCATTERING_FACTORS_FILE.name}: {material}"
    composition = tuple(
        (str(element), float(count)) for element, count in entry["composition"].items()
    )
    masses = []
    for element, _ in composition:
        value, unit, _ = _dataset_value(
            f"henke_1993/atom_mass_{element}", "atom_mass", element, where
        )
        masses.append(value * _MASS_UNITS[unit])
    formula_mass = math.fsum(
        c * m for (_, c), m in zip(composition, masses, strict=True)
    )
    energy, f1, f2 = _summed(composition)
    qualified = tuple(
        (_HC_EV_M / float(high), _HC_EV_M / float(low))
        for low, high in reversed(entry.get("qualified_ev", ()))
    )
    status, reason = parse_status(entry, where, default="untested")
    if (status == "comparison") != bool(qualified):
        msg = f"{where}: a model with qualified intervals is comparison, else untested"
        raise DataError(msg)
    return ScatteringFactorModel(
        material=material,
        name=f"henke/{material}",
        citation=(
            "optmat's sum of Henke et al.'s atomic scattering factors (CXRO's files; "
            f"{_catalogue.source('henke_1993').citation})"
        ),
        wavelength_range=(_HC_EV_M / energy[-1], _HC_EV_M / energy[0]),
        kind="scattering_factors",
        composition=composition,
        atom_mass=tuple(masses),
        mass_density=_density(entry, material, formula_mass, where),
        density_source=str(entry.get("bulk_density", "")),
        energy=energy,
        f1=f1,
        f2=f2,
        qualified=qualified,
        comparison=str(entry.get("comparison", "")),
        status=status,
        status_reason=reason,
    )


@functools.cache
def scattering_factor_models() -> dict[str, ScatteringFactorModel]:
    """Return every configured scattering-factor model, named ``henke/<material>``.

    Returns
    -------
    dict of str to ScatteringFactorModel
        The models.

    Examples
    --------
    >>> zr = scattering_factor_models()["henke/Zr"]
    >>> zr.status, zr.qualified
    ('untested', ())
    """
    record = tomllib.loads(SCATTERING_FACTORS_FILE.read_text(encoding="utf-8"))
    out = {}
    for name, entry in record["models"].items():
        material = as_material(name)
        out[f"henke/{material}"] = _build(material, entry)
    return curated(out)
