# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""The ions of the rare gases (OEP 11).

This module holds what optmat gives for an ion as a species. Its sections:

- **Hydrogen-like energies and scaling.** One electron bound to a nucleus of charge
  :math:`Z` is hydrogen with lengths scaled by :math:`1/Z`, times by :math:`1/Z^2`,
  energies and frequencies by :math:`Z^2` and fields by :math:`Z^3`. Every quantity of
  the ion follows from hydrogen's by its dimensions (OEP 11, equations 1 to 3):

  .. math::

     w_Z(F, \omega) = Z^2\, w_\mathrm{H}(F/Z^3, \omega/Z^2), \quad
     \alpha_Z(\omega) = Z^{-4}\, \alpha_\mathrm{H}(\omega/Z^2), \quad
     \gamma_Z = Z^{-10}\, \gamma_\mathrm{H}, \quad
     \sigma_Z(\omega) = Z^{-2}\, \sigma_\mathrm{H}(\omega/Z^2).

  The powers of the polarizabilities follow from the energy of the ion in a static
  field, :math:`E = E_0 - \tfrac12\alpha F^2 - \tfrac1{24}\gamma F^4`, which scales as
  :math:`Z^2` with :math:`F` as :math:`Z^3` (Boyle et al. 1966, eq. 5, print the series
  of a hydrogen-like atom: :math:`E_2 = -9/4Z^4`, :math:`E_4 = -3555/64Z^{10}`). The
  rate of He+ is built from this scaling by
  :func:`optmat.gas.ionisation_rates.ionisation_rate_model` (TC-1098).
- **He+'s polarizability and oscillator distribution.** Hydrogen's distribution in
  closed form, its sums, the cross-section and the exact polarizability below the first
  line, the registry model ``exact/He+``, and the band that two sum rules give any ion
  (OEP 11, equation 8; TC-1099).
- **He+'s cubic response**: the exact static value (TC-1100).

The nuclear mass enters through the reduced mass :math:`\mu = m_e M/(m_e + M)`:
lengths grow by :math:`1 + m_e/M` and energies fall by the same factor, so that a
polarizability grows by :math:`(1 + m_e/M)^3`. The functions take the nuclear mass as
``mass_ratio``, :math:`M/m_e`, infinite by default; the registry model of He+ uses the
alpha particle's (:data:`HELIUM_NUCLEUS_MASS_RATIO`).

References
----------
- L. L. Boyle, A. D. Buckingham, R. L. Disch and D. A. Dunmur, "Higher polarizability
  of the helium atom", J. Chem. Phys. 45, 1318 (1966).
- X. M. Tong and C. D. Lin, "Empirical formula for static field ionization rates of
  atoms and molecules by lasers in the barrier-suppression regime", J. Phys. B 38,
  2593 (2005).
"""

import functools
import math
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import ClassVar, Final

import numpy as np
from jaxtyping import Complex, Float
from numpy.typing import ArrayLike
from scipy import constants as _constants

from optmat.conditions import ONE_ATM_0C, State
from optmat.constants import AU_ANGULAR_FREQUENCY, AU_ENERGY, AU_POLARIZABILITY, C
from optmat.exceptions import UnavailableModelError
from optmat.gas.models.base import Model
from optmat.identity import Status

__all__ = [
    "HELIUM_NUCLEUS_MASS_RATIO",
    "HydrogenLikeModel",
    "IonHyperpolarizability",
    "hydrogen_continuum_density_au",
    "hydrogen_like_cross_section",
    "hydrogen_like_dipole_sum",
    "hydrogen_like_ionization_energy",
    "hydrogen_like_lines",
    "hydrogen_like_polarizability",
    "hydrogen_like_structure_coefficient",
    "hydrogen_line_strengths",
    "ion_default",
    "ion_hyperpolarizability",
    "ion_models",
    "polarizability_band",
]


# ------------------------------------------------------------------------------------
# Hydrogen-like energies and scaling (OEP 11, section 4.2)
# ------------------------------------------------------------------------------------

HELIUM_NUCLEUS_MASS_RATIO: Final[float] = _constants.physical_constants[
    "alpha particle-electron mass ratio"
][0]
"""The mass of the helium-4 nucleus over the electron's (CODATA, from scipy).

The nucleus of He+ is an alpha particle: :math:`m_e/M = 1.371 \\times 10^{-4}`.
"""

_FINE_STRUCTURE: Final[float] = _constants.fine_structure
"""The fine-structure constant, CODATA: relativity enters at :math:`(Z\\alpha)^2`."""


def _scales(charge: int, mass_ratio: float) -> tuple[float, float]:
    """Return the factors by which a hydrogen-like ion's energies and lengths scale.

    Parameters
    ----------
    charge : int
        Nuclear charge :math:`Z`, >= 1.
    mass_ratio : float
        Nuclear mass over the electron's, > 0; ``inf`` for an infinite mass.

    Returns
    -------
    tuple of float
        :math:`Z^2/(1 + m_e/M)` for the energies (hartree per hartree of hydrogen with
        an infinite mass) and :math:`(1 + m_e/M)/Z` for the lengths (bohr per bohr).

    Raises
    ------
    ValueError
        If the charge is not a positive integer or the mass ratio is not positive.
    """
    if isinstance(charge, bool) or not (isinstance(charge, int) and charge >= 1):
        msg = f"the charge must be a positive integer, not {charge!r}"
        raise ValueError(msg)
    if not mass_ratio > 0:
        msg = f"the mass ratio must be positive, not {mass_ratio!r}"
        raise ValueError(msg)
    recoil = 1 + 1 / mass_ratio
    return charge**2 / recoil, recoil / charge


def hydrogen_like_ionization_energy(charge: int, mass_ratio: float = math.inf) -> float:
    r"""Return the ionisation energy of a hydrogen-like ion in its ground state.

    :math:`I = Z^2/2` hartree with an infinite nuclear mass, divided by
    :math:`1 + m_e/M` with the reduced mass. Relativity, which the Schrödinger
    equation leaves out, moves it by a part in :math:`(Z\alpha)^2`.

    Parameters
    ----------
    charge : int
        Nuclear charge :math:`Z`, >= 1.
    mass_ratio : float, optional
        Nuclear mass over the electron's, > 0; infinite by default.

    Returns
    -------
    float
        The energy, J.

    Examples
    --------
    He+ with the alpha particle's mass, in eV (NIST tabulates 54.41776 eV):

    >>> from optmat.constants import E_CHARGE
    >>> energy = hydrogen_like_ionization_energy(2, HELIUM_NUCLEUS_MASS_RATIO)
    >>> f"{energy / E_CHARGE:.4f}"
    '54.4153'
    """
    energy, _ = _scales(charge, mass_ratio)
    return 0.5 * energy * AU_ENERGY


def hydrogen_like_structure_coefficient(charge: int) -> float:
    r"""Return the asymptotic coefficient of the 1s orbital, in Tong et al.'s form.

    The 1s orbital :math:`(Z^3/\pi)^{1/2} e^{-Zr}` is :math:`C_{\kappa l}
    \kappa^{3/2} (\kappa r)^{n^*-1} e^{-\kappa r} Y_{00}` with :math:`\kappa = Z`,
    :math:`n^* = 1` and :math:`|C_{\kappa l}|^2 = 4`, the value of hydrogen
    (TC-833). Tong, Zhao and Lin's :math:`C_l = C_{\kappa l}\,\kappa^{n^*+1/2}`
    (the form of :class:`optmat.gas.ionisation_rates.IonisationRateModel`) is then
    :math:`2 Z^{3/2}`.

    Parameters
    ----------
    charge : int
        Nuclear charge :math:`Z`, >= 1.

    Returns
    -------
    float
        :math:`C_l`, atomic units: 2 for hydrogen, :math:`4\sqrt2` for He+.

    Examples
    --------
    >>> f"{hydrogen_like_structure_coefficient(2):.4f}"
    '5.6569'
    """
    _scales(charge, math.inf)
    return 2.0 * charge**1.5


# ------------------------------------------------------------------------------------
# He+'s polarizability and oscillator distribution (OEP 11, sections 4.2 and 4.7)
# ------------------------------------------------------------------------------------

_LINES: Final = 2000
"""Lines of hydrogen summed one by one; the rest, n > 2000, as a band of density g(1/2).

The density of the lines' strength per unit energy, :math:`n^3 f_n`, tends to the
continuum's at threshold (tested), and the lines above 2000 span 1.2e-7 hartree below
it: treated as one strength at the band's centre, they are exact to a part in 1e10 of
the sums.
"""

_CONTINUUM_NODES: Final = 96
"""Gauss-Legendre nodes of the continuum, in :math:`t = k/(1+k)` on [0, 1].

The sums S(0), S(-2), S(-4) are exact to 1e-13 with 64 nodes; 96 leave a margin.
"""


def hydrogen_line_strengths(n: ArrayLike) -> Float[np.ndarray, " *shape"]:
    r"""Return the oscillator strengths of hydrogen's lines from the ground state.

    The lines :math:`1s \to np` at :math:`E_n = \tfrac12(1 - 1/n^2)` hartree have

    .. math::

       f_n = \frac{2^8\, n^5\, (n-1)^{2n-4}}{3\, (n+1)^{2n+4}},

    the strengths of the dipole transitions from 1s to the np levels of the Coulomb
    problem, :math:`f_n = \tfrac23 (E_n - E_1)\, |\langle R_{10}|r|R_{n1}\rangle|^2`
    (the angular factor :math:`|\langle Y_{00}|\cos\theta|Y_{10}\rangle|^2 = 1/3`). It
    is OEP 11's equation (4), a textbook result whose source is wanted (the manual page
    *wanted*); optmat does not rest on that source. The tests compute the radial
    integrals of the first lines by quadrature, and hold the whole distribution, with
    :func:`hydrogen_continuum_density_au`, to its three exact sums (OEP 11, V4):
    :math:`S(0) = 1`, the one electron; :math:`S(-2) = 9/2`, Boyle et al.'s exact
    polarizability; and :math:`S(-4) = 319/12`.

    Parameters
    ----------
    n : array_like
        Principal quantum numbers of the upper levels, >= 2.

    Returns
    -------
    numpy.ndarray
        The strengths, dimensionless, the shape of ``n``.

    Raises
    ------
    ValueError
        If any ``n`` is below 2.

    Examples
    --------
    Lyman alpha:

    >>> f"{float(hydrogen_line_strengths(2)):.4f}"
    '0.4162'
    """
    levels = np.asarray(n, dtype=float)
    if np.any(levels < 2):
        msg = "the upper level of a line from 1s has n >= 2"
        raise ValueError(msg)
    log = (
        8 * math.log(2)
        + 5 * np.log(levels)
        + (2 * levels - 4) * np.log(levels - 1)
        - math.log(3)
        - (2 * levels + 4) * np.log(levels + 1)
    )
    return np.asarray(np.exp(log))


def hydrogen_continuum_density_au(
    energy_au: ArrayLike,
) -> Float[np.ndarray, " *shape"]:
    r"""Return the oscillator-strength density of hydrogen's continuum, per hartree.

    With the photon energy :math:`E = \tfrac12(1 + k^2)` hartree and the
    photoelectron's momentum :math:`k`,

    .. math::

       g_\mathrm{H}(E) = \frac{df}{dE} = \frac{2^8}{3}\,
       \frac{\exp[-(4/k)\arctan k]}{(1+k^2)^4\,(1 - e^{-2\pi/k})},

    the continuation of :func:`hydrogen_line_strengths` through the threshold
    (:math:`n = i/k`, :math:`dE = dn/n^3`), which it meets: :math:`n^3 f_n \to (2^8/3)
    e^{-4}`, the density at :math:`k = 0`. Derived, as the lines are, and tested by
    the same sums.

    Parameters
    ----------
    energy_au : array_like
        Photon energy, hartree.

    Returns
    -------
    numpy.ndarray
        :math:`g`, per hartree, the shape of ``energy_au``; zero below the threshold,
        1/2 hartree.

    Examples
    --------
    At threshold, :math:`(2^8/3) e^{-4}`:

    >>> f"{float(hydrogen_continuum_density_au(0.5)):.5f}"
    '1.56293'
    """
    energy = np.asarray(energy_au, dtype=float)
    above = energy >= 0.5
    k = np.sqrt(np.maximum(2 * energy - 1, 0.0))
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        # arctan(k)/k -> 1 and 1 - exp(-2 pi/k) -> 1 as k -> 0.
        ratio = np.where(k > 0, np.arctan(k) / np.where(k > 0, k, 1.0), 1.0)
        opening = np.where(k > 0, -np.expm1(-2 * np.pi / np.where(k > 0, k, 1.0)), 1.0)
        density = 2**8 / 3 * np.exp(-4 * ratio) / (1 + k**2) ** 4 / opening
    return np.asarray(np.where(above, density, 0.0))


@functools.cache
def _hydrogen_distribution() -> tuple[np.ndarray, np.ndarray]:
    """Return hydrogen's oscillator distribution as strengths at energies.

    The lines n = 2 to 2000 one by one, the lines above as one strength at the centre
    of the band they fill below the threshold, and the continuum at the nodes of a
    Gauss-Legendre rule (each node's weight times its density): any sum over the
    distribution of a function smooth on [3/8, inf) is then a finite sum.

    Returns
    -------
    tuple of numpy.ndarray
        Energies (hartree) and strengths, read-only.
    """
    n = np.arange(2, _LINES + 1, dtype=float)
    line_energies = 0.5 * (1 - 1 / n**2)
    lines = hydrogen_line_strengths(n)
    # The lines above the last: their density n^3 f_n is the continuum's at threshold.
    edge = 0.5 * (1 - 1 / (_LINES + 0.5) ** 2)
    band_energy = 0.5 * (edge + 0.5)
    band = (0.5 - edge) * float(hydrogen_continuum_density_au(0.5))
    x, w = np.polynomial.legendre.leggauss(_CONTINUUM_NODES)
    t = (x + 1) / 2
    k = t / (1 - t)
    continuum_energies = 0.5 * (1 + k**2)
    # dE = k dk, dk = dt / (1 - t)^2, dt = dx / 2.
    continuum = (
        hydrogen_continuum_density_au(continuum_energies) * k / (1 - t) ** 2 * w / 2
    )
    energies = np.concatenate([line_energies, [band_energy], continuum_energies])
    strengths = np.concatenate([lines, [band], continuum])
    energies.flags.writeable = False
    strengths.flags.writeable = False
    return energies, strengths


def hydrogen_like_lines(
    charge: int, count: int, mass_ratio: float = math.inf
) -> tuple[Float[np.ndarray, " n"], Float[np.ndarray, " n"]]:
    r"""Return the first lines of a hydrogen-like ion from its ground state.

    The energies of hydrogen's lines times :math:`Z^2/(1 + m_e/M)`, with hydrogen's
    oscillator strengths, which the scaling leaves unchanged (OEP 11, equation 3).

    Parameters
    ----------
    charge : int
        Nuclear charge :math:`Z`, >= 1.
    count : int
        The number of lines, n = 2 to ``count + 1``, >= 1.
    mass_ratio : float, optional
        Nuclear mass over the electron's, > 0; infinite by default.

    Returns
    -------
    tuple of numpy.ndarray
        The photon energies of the lines, J, and their oscillator strengths.

    Raises
    ------
    ValueError
        If ``count`` is below 1.

    Examples
    --------
    The first line of He+, in eV:

    >>> from optmat.constants import E_CHARGE
    >>> energies, strengths = hydrogen_like_lines(2, 1, HELIUM_NUCLEUS_MASS_RATIO)
    >>> f"{float(energies[0]) / E_CHARGE:.3f} {float(strengths[0]):.4f}"
    '40.811 0.4162'
    """
    if count < 1:
        msg = f"count must be at least 1, not {count}"
        raise ValueError(msg)
    energy, _ = _scales(charge, mass_ratio)
    n = np.arange(2, count + 2, dtype=float)
    return 0.5 * (1 - 1 / n**2) * energy * AU_ENERGY, hydrogen_line_strengths(n)


def hydrogen_like_cross_section(
    photon_energy: ArrayLike, charge: int, mass_ratio: float = math.inf
) -> Float[np.ndarray, " *shape"]:
    r"""Return the photoionisation cross-section of a hydrogen-like ion.

    :math:`\sigma = (\pi e^2 \hbar/2\varepsilon_0 m_e c)\, g(E)`, the continuum's
    oscillator-strength density :math:`g` per unit energy, with hydrogen's density
    scaled to the ion, :math:`g_Z(E) = s^{-1} g_\mathrm{H}(E/s)` with :math:`s =
    Z^2/(1 + m_e/M)`: :math:`\sigma_Z(\omega) = Z^{-2}\sigma_\mathrm{H}(\omega/Z^2)`
    with an infinite nuclear mass (OEP 11, equation 3). It is the absorption of the
    ion above its threshold; the lines below are not in it.

    Parameters
    ----------
    photon_energy : array_like
        Photon energy, J.
    charge : int
        Nuclear charge :math:`Z`, >= 1.
    mass_ratio : float, optional
        Nuclear mass over the electron's, > 0; infinite by default.

    Returns
    -------
    numpy.ndarray
        The cross-section, m\ :sup:`2`, the shape of ``photon_energy``; zero below the
        threshold.

    Examples
    --------
    At the threshold of hydrogen, in megabarn:

    >>> from optmat.constants import AU_ENERGY
    >>> f"{float(hydrogen_like_cross_section(0.5 * AU_ENERGY, 1)) / 1e-22:.3f}"
    '6.304'
    """
    energy_scale, _ = _scales(charge, mass_ratio)
    reduced = np.asarray(photon_energy, dtype=float) / AU_ENERGY / energy_scale
    # g_Z(E) dE = g_H(E / s) dE / s: the density per joule of the ion.
    density = hydrogen_continuum_density_au(reduced) / energy_scale / AU_ENERGY
    conversion = (
        math.pi
        * _constants.e**2
        * _constants.hbar
        / (2 * _constants.epsilon_0 * _constants.m_e * C)
    )
    return np.asarray(conversion * density)


def hydrogen_like_dipole_sum(
    k: int, charge: int = 1, mass_ratio: float = math.inf
) -> float:
    r"""Return a dipole sum :math:`S(k) = \sum_n f_n E_n^k + \int g(E) E^k\, dE`.

    Over the lines and the continuum of a hydrogen-like ion from its ground state, in
    atomic units: :math:`S(0) = 1`, the one electron (Thomas-Reiche-Kuhn), and
    :math:`S(-2) = \alpha(0)`. For hydrogen with an infinite mass :math:`S(-2) = 9/2`
    and :math:`S(-4) = 319/12`, to 1e-12.

    Parameters
    ----------
    k : int
        The power, <= 0 (the sums with :math:`k \ge 1` diverge or are not
        represented: the continuum falls as :math:`E^{-7/2}`).
    charge : int, optional
        Nuclear charge :math:`Z`, >= 1; 1 by default.
    mass_ratio : float, optional
        Nuclear mass over the electron's, > 0; infinite by default.

    Returns
    -------
    float
        :math:`S(k)`, in hartree\ :sup:`k`.

    Raises
    ------
    ValueError
        If ``k`` is positive.

    Examples
    --------
    >>> f"{hydrogen_like_dipole_sum(-2):.10f}"
    '4.5000000000'
    """
    if k > 0:
        msg = f"S(k) is represented for k <= 0, not {k}"
        raise ValueError(msg)
    energy_scale, _ = _scales(charge, mass_ratio)
    energies, strengths = _hydrogen_distribution()
    return float(np.sum(strengths * (energies * energy_scale) ** k))


def _hydrogen_like_polarizability_au(
    omega_au: Float[np.ndarray, " *shape"], charge: int, mass_ratio: float
) -> Float[np.ndarray, " *shape"]:
    r"""Return the polarizability below the first line, atomic units.

    Parameters
    ----------
    omega_au : numpy.ndarray
        Angular frequency, hartree, below the first line.
    charge : int
        Nuclear charge, >= 1.
    mass_ratio : float
        Nuclear mass over the electron's.

    Returns
    -------
    numpy.ndarray
        :math:`\\alpha`, atomic units.
    """
    energy_scale, length_scale = _scales(charge, mass_ratio)
    energies, strengths = _hydrogen_distribution()
    reduced = np.asarray(omega_au, dtype=float) / energy_scale
    terms = strengths / (energies**2 - reduced[..., None] ** 2)
    # alpha ~ e^2 a^2 / E_h: lengths squared over an energy.
    return np.asarray(np.sum(terms, axis=-1) * length_scale**2 / energy_scale)


def _hydrogen_like_derivative_au(
    omega_au: Float[np.ndarray, " *shape"], charge: int, mass_ratio: float
) -> Float[np.ndarray, " *shape"]:
    """Return d alpha / d omega below the first line, atomic units.

    Parameters
    ----------
    omega_au : numpy.ndarray
        Angular frequency, hartree, below the first line.
    charge : int
        Nuclear charge, >= 1.
    mass_ratio : float
        Nuclear mass over the electron's.

    Returns
    -------
    numpy.ndarray
        ``d alpha / d omega``, atomic units.
    """
    energy_scale, length_scale = _scales(charge, mass_ratio)
    energies, strengths = _hydrogen_distribution()
    reduced = np.asarray(omega_au, dtype=float) / energy_scale
    terms = (
        2
        * reduced[..., None]
        * strengths
        / (energies**2 - reduced[..., None] ** 2) ** 2
    )
    return np.asarray(np.sum(terms, axis=-1) * length_scale**2 / energy_scale**2)


def _first_line_au(charge: int, mass_ratio: float) -> float:
    """Return the energy of the first line, hartree.

    Parameters
    ----------
    charge : int
        Nuclear charge, >= 1.
    mass_ratio : float
        Nuclear mass over the electron's.

    Returns
    -------
    float
        :math:`(3/8) Z^2/(1 + m_e/M)`.
    """
    energy_scale, _ = _scales(charge, mass_ratio)
    return 0.375 * energy_scale


def hydrogen_like_polarizability(
    wavelength: ArrayLike, charge: int, mass_ratio: float = math.inf
) -> Float[np.ndarray, " *shape"]:
    r"""Return the exact polarizability of a hydrogen-like ion below its first line.

    The sum over hydrogen's distribution (:func:`hydrogen_line_strengths`,
    :func:`hydrogen_continuum_density_au`),

    .. math::

       \alpha_\mathrm{H}(\omega) = \sum_n \frac{f_n}{E_n^2 - \omega^2}
       + \int \frac{g_\mathrm{H}(E)}{E^2 - \omega^2}\, dE,

    scaled to the ion, :math:`\alpha_Z(\omega) = Z^{-4}\alpha_\mathrm{H}(\omega/Z^2)`
    (OEP 11, equation 2), and with the reduced mass :math:`(1 + m_e/M)^3
    \alpha(\omega (1 + m_e/M))`. Accurate to 1e-12 of itself; what it leaves out is
    relativity, :math:`(Z\alpha_\mathrm{fs})^2`, and is stated by the registry model
    (:class:`HydrogenLikeModel`).

    Parameters
    ----------
    wavelength : array_like
        Vacuum wavelength, m, longer than the first line's; ``inf`` is static.
    charge : int
        Nuclear charge :math:`Z`, >= 1.
    mass_ratio : float, optional
        Nuclear mass over the electron's, > 0; infinite by default.

    Returns
    -------
    numpy.ndarray
        Polarizability, C m\ :sup:`2`/V, the shape of ``wavelength``.

    Raises
    ------
    ValueError
        If a wavelength is at or below the first line's.

    Examples
    --------
    He+ statically, :math:`9/32` atomic units, and at 270 nm:

    >>> from optmat.constants import AU_POLARIZABILITY
    >>> alpha = hydrogen_like_polarizability([float("inf"), 270e-9], 2)
    >>> [f"{a / AU_POLARIZABILITY:.5f}" for a in alpha]
    ['0.28125', '0.28424']
    """
    omega = _omega_au(np.asarray(wavelength, dtype=float))
    if np.any(omega >= _first_line_au(charge, mass_ratio)):
        msg = "the polarizability is given below the first line only"
        raise ValueError(msg)
    return np.asarray(
        _hydrogen_like_polarizability_au(omega, charge, mass_ratio) * AU_POLARIZABILITY
    )


def _omega_au(wavelength: Float[np.ndarray, " *shape"]) -> Float[np.ndarray, " *shape"]:
    """Return the photon energy in hartree of a vacuum wavelength (0 for ``inf``).

    Parameters
    ----------
    wavelength : numpy.ndarray
        Vacuum wavelength, m.

    Returns
    -------
    numpy.ndarray
        ``omega`` in atomic units.
    """
    return np.asarray(2 * np.pi * C / wavelength / AU_ANGULAR_FREQUENCY)


def polarizability_band(
    wavelength: ArrayLike, static: float, first_line: float, electrons: float
) -> tuple[Float[np.ndarray, " *shape"], Float[np.ndarray, " *shape"]]:
    r"""Return the band in which the polarizability of an ion lies below its first line.

    Below the first allowed line :math:`E_1` every oscillator strength is positive,
    and with the static value :math:`\alpha(0) = S(-2)` and the number of electrons
    :math:`N = S(0)` (OEP 11, equation 8):

    .. math::

       \frac{\alpha(0)}{1 - \omega^2\alpha(0)/N} \le \alpha(\omega)
       \le \frac{\alpha(0)}{1 - \omega^2/E_1^2}.

    The upper bound holds term by term, since every :math:`E_n \ge E_1`. For the
    lower, :math:`\alpha(\omega)/\alpha(0)` is the mean of :math:`1/(1 - \omega^2 x)`
    over :math:`x = 1/E_n^2` with the weights :math:`f_n/E_n^2`; the function is
    convex, so the mean is at least its value at the mean of :math:`x`,
    :math:`S(-4)/S(-2)`, which is at least :math:`S(-2)/S(0)` (Cauchy-Schwarz).

    Parameters
    ----------
    wavelength : array_like
        Vacuum wavelength, m, longer than the first line's; ``inf`` is static.
    static : float
        The static polarizability, C m\ :sup:`2`/V, > 0.
    first_line : float
        The photon energy of the first allowed line, J, > 0.
    electrons : float
        The number of electrons, :math:`S(0)`, > 0.

    Returns
    -------
    tuple of numpy.ndarray
        The lower and the upper bound, C m\ :sup:`2`/V, the shape of ``wavelength``.

    Raises
    ------
    ValueError
        If an input is not positive, or a wavelength is at or below the first line's
        or the lower bound's pole.

    Examples
    --------
    He+ at 800 nm, in atomic units (the exact value is 0.28159):

    >>> from optmat.constants import AU_ENERGY, AU_POLARIZABILITY
    >>> low, high = polarizability_band(
    ...     800e-9, 9 / 32 * AU_POLARIZABILITY, 1.5 * AU_ENERGY, 1.0)
    >>> f"{float(low) / AU_POLARIZABILITY:.5f} {float(high) / AU_POLARIZABILITY:.5f}"
    '0.28151 0.28166'
    """
    if not (static > 0 and first_line > 0 and electrons > 0):
        msg = "the static value, the first line and the electrons must be positive"
        raise ValueError(msg)
    omega = _omega_au(np.asarray(wavelength, dtype=float))
    static_au = static / AU_POLARIZABILITY
    line_au = first_line / AU_ENERGY
    lower_pole = omega**2 * static_au / electrons
    upper_pole = (omega / line_au) ** 2
    if np.any(upper_pole >= 1) or np.any(lower_pole >= 1):
        msg = "the band holds below the first line (and the lower bound's pole) only"
        raise ValueError(msg)
    return np.asarray(static / (1 - lower_pole)), np.asarray(static / (1 - upper_pole))


@dataclass(frozen=True)
class HydrogenLikeModel(Model):
    r"""The exact polarizability of a hydrogen-like ion below its first line.

    A model of the registry (``exact/He+``) whose value is
    :func:`hydrogen_like_polarizability` with the nucleus's mass. An ion has no
    equation of state: the model gives the polarizability of one ion, and
    :meth:`refractivity` and :meth:`refractive_index`, which need a density, refuse;
    a consumer weights the polarizability by its own population of ions.

    Attributes
    ----------
    charge : int
        Nuclear charge :math:`Z`.
    mass_ratio : float
        Nuclear mass over the electron's.
    relative_uncertainty : float
        The relative size of what the model leaves out, at zero frequency: relativity,
        :math:`(Z\alpha_\mathrm{fs})^2`, and the coupling of the field to the
        relative coordinate of a charged pair, :math:`2 m_e/(M + m_e)` (TC-1099).
    sources : dict of str to str
        Where each part comes from.
    reasons : dict of str to str
        Why each choice was made.
    """

    charge: int = 1
    mass_ratio: float = math.inf
    relative_uncertainty: float = 0.0
    sources: Mapping[str, str] = field(default_factory=dict, repr=False)
    reasons: Mapping[str, str] = field(default_factory=dict, repr=False)

    IDENTITY_KIND: ClassVar[str] = "gas_refractive"
    EVALUATION_VERSION: ClassVar[int] = 1
    INPUTS: ClassVar[tuple[str, ...]] = ()

    @property
    def static(self) -> float:
        """The static polarizability.

        Returns
        -------
        float
            C m^2/V.
        """
        return float(self.polarizability(math.inf))

    @property
    def first_line(self) -> float:
        """The photon energy of the first line, the end of the model's range.

        Returns
        -------
        float
            J.
        """
        return _first_line_au(self.charge, self.mass_ratio) * AU_ENERGY

    @property
    def electrons(self) -> int:
        """The number of electrons, :math:`S(0)`.

        Returns
        -------
        int
            1.
        """
        return 1

    def _sources(self) -> tuple[str, ...]:
        """Return the source records the model rests on.

        Returns
        -------
        tuple of str
            None: the model is derived (its formulas are tested by their sums).
        """
        return ()

    def _polarizability(
        self, wavelength: Float[np.ndarray, "*shape"]
    ) -> Float[np.ndarray, "*shape"]:
        """Return the polarizability, without a range check.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            C m^2/V.
        """
        omega = _omega_au(wavelength)
        return np.asarray(
            _hydrogen_like_polarizability_au(omega, self.charge, self.mass_ratio)
            * AU_POLARIZABILITY
        )

    def _dcomplex_polarizability_domega(
        self, wavelength: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        """Return d alpha / d omega, analytically, without a range check.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            C m^2 V^-1 s, complex.
        """
        omega = _omega_au(wavelength)
        derivative = _hydrogen_like_derivative_au(omega, self.charge, self.mass_ratio)
        return np.asarray(
            derivative * AU_POLARIZABILITY / AU_ANGULAR_FREQUENCY, dtype=complex
        )

    def polarizability_uncertainty(
        self, wavelength: ArrayLike | float
    ) -> Complex[np.ndarray, "*shape"]:
        r"""Return the uncertainty of the complex polarizability.

        The real part is the relative size of what the model leaves out
        (:attr:`relative_uncertainty`) times the polarizability, widened towards the
        first line by :math:`E_1^2/(E_1^2 - \omega^2)`, the factor by which a shift of
        every level by the same fraction moves the sum there. The imaginary part is
        zero: the ion does not absorb below its first line.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m; ``inf`` is static.

        Returns
        -------
        numpy.ndarray
            ``u.real`` and ``u.imag``, the uncertainties of the two parts, C
            m\ :sup:`2`/V, the shape of ``wavelength``.

        Warns
        -----
        ModelRangeWarning
            Outside the model's range.
        """
        alpha = self.polarizability(wavelength)
        omega = _omega_au(np.asarray(wavelength, dtype=float))
        line = _first_line_au(self.charge, self.mass_ratio)
        widening = line**2 / (line**2 - omega**2)
        return np.asarray(
            self.relative_uncertainty * np.abs(alpha) * widening, dtype=complex
        )

    def _refused(self) -> UnavailableModelError:
        """Return the error of a quantity that needs a density.

        Returns
        -------
        UnavailableModelError
            The error, with the reason.
        """
        return UnavailableModelError(
            f"{self.name}: an ion has no equation of state, so no density and no "
            "refractive index; weight the polarizability of one ion by the population "
            "of ions"
        )

    def refractivity(
        self,
        wavelength: ArrayLike | float,  # noqa: ARG002 - the signature of the base class
        state: State = ONE_ATM_0C,  # noqa: ARG002
        *,
        ideal: bool = False,  # noqa: ARG002
        warn: bool = True,  # noqa: ARG002
    ) -> Float[np.ndarray, "*shape"]:
        """Refuse: an ion has no density of its own.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m.
        state : State, optional
            Ignored.
        ideal : bool, optional
            Ignored.
        warn : bool, optional
            Ignored.

        Returns
        -------
        numpy.ndarray
            Never.

        Raises
        ------
        UnavailableModelError
            Always.
        """
        raise self._refused()

    def refractive_index(
        self,
        wavelength: ArrayLike | float,  # noqa: ARG002 - the signature of the base class
        state: State = ONE_ATM_0C,  # noqa: ARG002
        *,
        ideal: bool = False,  # noqa: ARG002
        warn: bool = True,  # noqa: ARG002
    ) -> Complex[np.ndarray, "*shape"]:
        """Refuse: an ion has no density of its own.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m.
        state : State, optional
            Ignored.
        ideal : bool, optional
            Ignored.
        warn : bool, optional
            Ignored.

        Returns
        -------
        numpy.ndarray
            Never.

        Raises
        ------
        UnavailableModelError
            Always.
        """
        raise self._refused()


def _helium_ion_model() -> HydrogenLikeModel:
    """Return the registry model of He+.

    Returns
    -------
    HydrogenLikeModel
        ``exact/He+``, validated.
    """
    charge, mass_ratio = 2, HELIUM_NUCLEUS_MASS_RATIO
    line = _first_line_au(charge, mass_ratio) * AU_ENERGY
    shortest = 2 * math.pi * _constants.hbar * C / line
    uncertainty = (charge * _FINE_STRUCTURE) ** 2 + 2 / (mass_ratio + 1)
    return HydrogenLikeModel(
        gas="He+",
        name="exact/He+",
        citation=(
            "Hydrogen's oscillator distribution in closed form, scaled to Z = 2 with "
            "the reduced mass of the alpha particle (optmat; OEP 11, section 4.2)"
        ),
        wavelength_range=(shortest, math.inf),
        kind="theory",
        charge=charge,
        mass_ratio=mass_ratio,
        relative_uncertainty=uncertainty,
        sources={
            "distribution": (
                "derived: hydrogen's lines and continuum (optmat.gas.ions), tested by "
                "S(0) = 1, S(-2) = 9/2, S(-4) = 319/12 (TC-1099)"
            ),
            "mass_ratio": "CODATA alpha particle-electron mass ratio (scipy.constants)",
        },
        reasons={
            "scaling": (
                "One electron in the field of a nucleus of charge Z is hydrogen with "
                "lengths / Z, energies x Z^2: alpha_Z(omega) = alpha_H(omega/Z^2)/Z^4 "
                "(OEP 11, equation 2; TC-1099)."
            ),
            "reduced_mass": (
                "With the reduced mass lengths grow by 1 + m_e/M and energies fall by "
                "the same factor: the static value is larger by 4.1e-4, and the first "
                "line is at 40.811 eV (TC-1099)."
            ),
            "uncertainty": (
                "Left out: relativity, of order (Z alpha_fs)^2 = 2.1e-4, and the "
                "coupling of the field to the relative coordinate of a charged pair, "
                "whose dipole is -e r (1 + m_e/(M + m_e)): 2 m_e/(M + m_e) = 2.7e-4 "
                "in the polarizability, an open question (TC-1099). Their sum, "
                "4.9e-4, widened towards the first line."
            ),
        },
        status="validated",
        status_reason=(
            "Exact: hydrogen's distribution scaled to the ion, every frequency below "
            "the first line (OEP 11, section 4.1; TC-1099)."
        ),
    )


@functools.cache
def ion_models() -> dict[str, HydrogenLikeModel]:
    """Return the registry models of the ions, by name.

    Returns
    -------
    dict of str to HydrogenLikeModel
        ``exact/He+``.

    Examples
    --------
    >>> sorted(ion_models())
    ['exact/He+']
    """
    model = _helium_ion_model()
    return {model.name: model}


_ION_DEFAULTS: Final = {"He+": "exact/He+"}
"""The recommended polarizability model of each ion that has one."""


def ion_default(ion: str) -> str:
    """Return the name of an ion's recommended polarizability model.

    Parameters
    ----------
    ion : str
        The ion.

    Returns
    -------
    str
        The model's name in the registry.

    Raises
    ------
    UnavailableModelError
        For an ion optmat has no polarizability of yet.

    Examples
    --------
    >>> ion_default("He+")
    'exact/He+'
    """
    if ion not in _ION_DEFAULTS:
        msg = (
            f"no polarizability of {ion}: optmat gives He+'s; those of the other "
            "ions of neon and argon are to come (OEP 11, phases 5 and 6)"
        )
        raise UnavailableModelError(msg)
    return _ION_DEFAULTS[ion]


# ------------------------------------------------------------------------------------
# He+'s cubic response (OEP 11, section 4.8)
# ------------------------------------------------------------------------------------

_HYDROGEN_GAMMA: Final = 10665 / 8
"""Hydrogen's static hyperpolarizability, atomic units, exactly.

Boyle et al. (1966), p. 4: the fourth-order term of a hydrogen-like atom's energy in a
static field, :math:`E_4 = -3555/64\\,Z^{-10}`, gives :math:`\\gamma_\\mathrm{H} =
10665/8` a.u. with :math:`E = E_0 - \\tfrac12\\alpha F^2 - \\tfrac1{24}\\gamma F^4`
(their eq. 6; the record ``boyle_1966`` notes it).
"""


@dataclass(frozen=True)
class IonHyperpolarizability:
    r"""The cubic response of an ion: a static value with its band and uncertainty.

    Shelton and Rice's Taylor-series :math:`\gamma`, in atomic units, as every
    hyperpolarizability in optmat. It is one number with a band, not the fitted
    dispersion of a gas (OEP 11, section 6).

    Attributes
    ----------
    ion : str
        The ion.
    gamma3 : float
        The static value, atomic units.
    band : tuple of float
        :math:`(\gamma(0), \gamma(\lambda_\mathrm{min}))`: the values between which the
        response lies on :attr:`support`, atomic units.
    support : tuple of float
        The vacuum wavelengths on which :attr:`band` holds, m: ``(inf, inf)`` where
        only the static limit is given.
    uncertainty : float
        Absolute, atomic units: the response changes sign along a series of ions, so
        no relative uncertainty is stated.
    status : str
        ``validated``, ``provisional`` or ``untested``.
    status_reason : str
        Why.
    sources : dict of str to str
        Where each number comes from.
    reasons : dict of str to str
        Why each choice was made.
    """

    ion: str
    gamma3: float
    band: tuple[float, float]
    support: tuple[float, float]
    uncertainty: float
    status: Status
    status_reason: str
    sources: Mapping[str, str] = field(default_factory=dict)
    reasons: Mapping[str, str] = field(default_factory=dict)


def ion_hyperpolarizability(ion: str) -> IonHyperpolarizability:
    r"""Return the cubic response of an ion.

    He+ is hydrogen scaled: :math:`\gamma_Z = \gamma_\mathrm{H}/Z^{10}` (OEP 11,
    equation 2), with Boyle et al.'s exact :math:`\gamma_\mathrm{H} = 10665/8`, so
    10665/8192 = 1.3019 a.u. at zero frequency. Its dispersion would follow from
    hydrogen's, whose curated sum rules (``bishop_1996``) are not yet extracted: only
    the static limit is given. The other ions are to come (OEP 11, phase 5).

    Parameters
    ----------
    ion : str
        The ion: ``"He+"``.

    Returns
    -------
    IonHyperpolarizability
        Its static value, band and uncertainty.

    Raises
    ------
    UnavailableModelError
        For an ion whose cubic response optmat does not give.

    Examples
    --------
    >>> response = ion_hyperpolarizability("He+")
    >>> response.gamma3 == 10665 / 8192, response.status
    (True, 'validated')
    """
    if ion != "He+":
        msg = (
            f"no cubic response of {ion!r}: optmat gives He+'s; the other ions of "
            "helium, neon and argon are to come (OEP 11, phase 5)"
        )
        raise UnavailableModelError(msg)
    charge, mass_ratio = 2, HELIUM_NUCLEUS_MASS_RATIO
    gamma = _HYDROGEN_GAMMA / charge**10
    # Left out: the reduced mass, gamma ~ lengths^4 / energies^3, (1 + m_e/M)^7, and
    # the charged pair's dipole, (1 + m_e/(M + m_e))^4; relativity, (Z alpha_fs)^2.
    recoil = (1 + 1 / mass_ratio) ** 7 * (1 + 1 / (mass_ratio + 1)) ** 4 - 1
    uncertainty = gamma * (recoil + (charge * _FINE_STRUCTURE) ** 2)
    return IonHyperpolarizability(
        ion="He+",
        gamma3=gamma,
        band=(gamma, gamma),
        support=(math.inf, math.inf),
        uncertainty=uncertainty,
        status="validated",
        status_reason=(
            "Exact at zero frequency: hydrogen's 10665/8 a.u. (Boyle et al. 1966) over "
            "Z^10 (OEP 11, sections 4.1 and 4.8; TC-1100)."
        ),
        sources={
            "gamma3": "boyle_1966 (hydrogen's exact value, p. 4), scaled by Z^-10",
        },
        reasons={
            "infinite_mass": (
                "The value is that of an infinite nuclear mass, 10665/8192 exactly; "
                "the reduced mass and the charged pair's dipole would raise it by "
                "1.5e-3, relativity moves it by a part in (Z alpha_fs)^2 = 2.1e-4: "
                "together the uncertainty, 2.2e-3 a.u. (TC-1100)."
            ),
            "dispersion": (
                "Only the static limit: the dispersion follows from hydrogen's by "
                "equation 2 of OEP 11, and hydrogen's dispersion sum rules "
                "(bishop_1996) are not yet extracted (TC-1100)."
            ),
            "comparison": (
                "Tarazkar et al.'s multiconfiguration cubic response (tarazkar_2016, "
                "Table II, n2 = 0.107e-9 cm2/TW with their 8.28e-23 cm2/W per a.u.) "
                "gives 1.292 a.u., 0.74 % low, where the printed rounding allows "
                "0.47 %: the method's error for one electron (TC-1100)."
            ),
        },
    )
