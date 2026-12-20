# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""The ions' complex polarizability in the harmonic band, as registry entries.

OEP 11, phase 7 (first part): He+ exactly, as the registry entry ``euv/He+``, of the
form OEP 10 gives the noble gases' entries ``euv/<gas>``
(:mod:`optmat.gas.models.euv`): a qualified interval, ``lines`` and ``series`` gaps, a
structure record with every pole and step, a support mask, the absorption
cross-section and an uncertainty by component, so that a propagation code treats the
neutral's entry and the ion's alike.

The distribution is hydrogen's (OEP 11, equation 4; :mod:`optmat.gas.ions`), scaled to
the ion with its reduced mass as for ``exact/He+``: :math:`\alpha_Z(\omega) = (L^2/s)
\,\alpha_\mathrm{H}(\omega/s)` with :math:`s = Z^2/(1 + m_e/M)` and :math:`L = (1 +
m_e/M)/Z` (OEP 11, equations 2 and 3). In hydrogen's units,

.. math::

   \alpha_\mathrm{H}(x) = \sum_{n=2}^{2000} \frac{f_n}{E_n^2 - x^2}
   + \int_{E_b}^{1/2} \frac{\bar g(E)}{E^2 - x^2}\,dE
   + \mathrm{P}\!\!\int_{1/2}^{\infty} \frac{g(E)}{E^2 - x^2}\,dE
   + \frac{i\pi}{2x}\,g(x),

with the lines :math:`f_n` of :func:`~optmat.gas.ions.hydrogen_line_strengths`, the
continuum :math:`g` of :func:`~optmat.gas.ions.hydrogen_continuum_density_au`, and the
members above :math:`n = 2000` as a band of their mean density :math:`\bar g` from
:math:`E_b = \tfrac12[1 - (2000.5)^{-2}]` to the threshold. :math:`\bar g` is the
analytic continuation of the continuum's density without its factor :math:`1 -
e^{-2\pi/k}`: with :math:`u = 1 - 2E`,

.. math::

   \bar g(E) = \frac{2^8}{3}\,\frac{e^{-4A(u)}}{(2E)^4}, \qquad
   A(u) = \sum_{m \ge 0} \frac{u^m}{2m + 1}
   = \frac{\operatorname{artanh}\sqrt u}{\sqrt u}
   = \frac{\arctan\sqrt{-u}}{\sqrt{-u}},

so that :math:`\bar g(E_n) = n^3 f_n` exactly (tested), and :math:`g = \bar g/(1 -
e^{-2\pi/k})` joins it at the threshold with every derivative: the factor's departure
from one, :math:`e^{-2\pi/k}`, is flat there. The band is the midpoint rule of the sum
over the members above 2000, exact to :math:`O(2000^{-4})`. The density is therefore
smooth through the threshold: the model has no step there, and its only step, the
band's lower end :math:`E_b`, lies inside the ``series`` gap.

The principal value is taken in :math:`t = k/(1 + k)`, :math:`E = \tfrac12(1 + k^2)`,
on two Gauss-Legendre panels that meet at the frequency, with the pole subtracted:
:math:`\mathrm P\!\int_0^1 \Phi(t)/(t - t_x)\,dt = \int_0^1 [\Phi(t) - \Phi(t_x)]/(t -
t_x)\,dt + \Phi(t_x)\ln[(1 - t_x)/t_x]`. Below the threshold the integral is regular.
The frequency derivative is analytic: that of the principal value is integrated by
parts onto the density's slope, :math:`\frac{d}{dx}\mathrm P\!\int g/(E^2 - x^2)\,dE =
x\,\mathrm P\!\int (g'/E - g/E^2)/(E^2 - x^2)\,dE + 2x\,g(\tfrac12)/(1/4 - x^2)`.
"""

import functools
import math
import warnings
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from typing import ClassVar, Final

import numpy as np
from jaxtyping import Complex, Float
from numpy.typing import ArrayLike
from scipy import constants as _constants

from optmat import _validity
from optmat.conditions import ONE_ATM_0C, State
from optmat.constants import AU_ANGULAR_FREQUENCY, AU_POLARIZABILITY, EPS0, C
from optmat.exceptions import (
    ArgumentError,
    ModelAbsorptionWarning,
    ModelRangeWarning,
    UnavailableModelError,
)
from optmat.gas.euv import EV_PER_HARTREE
from optmat.gas.ions import (
    HELIUM_NUCLEUS_MASS_RATIO,
    hydrogen_continuum_density_au,
    hydrogen_line_strengths,
    ion_models,
)
from optmat.gas.models import euv_uncertainty
from optmat.gas.models.base import Model
from optmat.gas.models.euv import (
    Gap,
    SingularPoint,
    SpectralLine,
    SpectralStructure,
    Support,
    Threshold,
    _classify,
    _masks,
    _support,
    _unqualified,
    _wavelength,
)
from optmat.gas.models.oscillator import angular_frequency_au

__all__ = [
    "Completion",
    "HydrogenLikeEUVModel",
    "ion_euv_entries",
]

_COUNT: Final = 2000
"""The members of the series carried as poles, n = 2 to 2000; the rest are a band of
their mean density, exact to O(2000^-4) of the sums."""

_NODES: Final = 64
"""Gauss-Legendre nodes per panel in ``t``: the principal value agrees with QUADPACK's
Cauchy-weighted quadrature to a few parts in 1e15 from 10 meV above the threshold to
100 times it (tested)."""

_BAND_NODES: Final = 8
"""Gauss-Legendre nodes on the band of the members above 2000, 1.25e-7 of hydrogen's
hartree wide: every frequency that is evaluated outside the ``series`` gap is at least
the guard, 2e-4, away, where the rule is exact to rounding (its error falls as the
ratio of width to distance to the 16th power)."""

_SERIES_TERMS: Final = 12
"""Terms of the series of A(u) and A'(u) used where |u| < 0.01, where the closed forms
cancel: the next term is below 1e-24."""

_SERIES_LIMIT: Final = 0.01

_CHUNK: Final = 256
"""Frequencies evaluated together, bounding the memory (256 x 2000 terms)."""

_EXTENT: Final = 0.01
"""The estimated relative size of what the model leaves out at which its qualified
interval ends: the photoelectron's retardation and relativity, of order 2 alpha_fs^2 E
(hartree), reach 1 % at about 2.6 keV for He+ (a declared choice; TC-1164)."""

_GUARD_FACTOR: Final = 2.0
"""The guard above the threshold, in standard uncertainties of the threshold's
position: no frequency at which the real ion may still be below its limit is
qualified (TC-1164)."""

_RESOLVED_FACTOR: Final = 2.0
"""A line is resolved, and belongs to the ``lines`` gap, while its distance to the next
exceeds this many standard uncertainties of its position; the members above are not
resolved at the model's accuracy and belong to the ``series`` gap (TC-1164)."""

_FINE_STRUCTURE: Final[float] = _constants.fine_structure

_SOURCE: Final = "optmat.gas.ions (closed form)"


# ------------------------------------------------------------------------------------
# Hydrogen's distribution, in hydrogen's units (Z = 1, infinite nuclear mass)
# ------------------------------------------------------------------------------------


def _arctan_ratio(u: Float[np.ndarray, "*shape"]) -> Float[np.ndarray, "*shape"]:
    r"""Return :math:`A(u) = \sum_m u^m/(2m+1)`.

    Parameters
    ----------
    u : numpy.ndarray
        :math:`1 - 2E`, at most 1/4.

    Returns
    -------
    numpy.ndarray
        :math:`A`: :math:`\operatorname{artanh}\sqrt u/\sqrt u` above zero,
        :math:`\arctan\sqrt{-u}/\sqrt{-u}` below, by its series where
        :math:`|u| < 0.01`.
    """
    u = np.asarray(u, dtype=float)
    small = np.abs(u) < _SERIES_LIMIT
    # Where the series is used, the closed form is evaluated at a harmless u = -1.
    safe = np.where(small, -1.0, u)
    root = np.sqrt(np.abs(safe))
    # artanh only where u > 0 (at most 1/4, so its root is at most 1/2).
    inverse = np.where(
        safe > 0, np.arctanh(np.where(safe > 0, root, 0.0)), np.arctan(root)
    )
    m = np.arange(_SERIES_TERMS)
    series = np.sum(u[..., None] ** m / (2 * m + 1), axis=-1)
    return np.asarray(np.where(small, series, inverse / root))


def _arctan_ratio_slope(
    u: Float[np.ndarray, "*shape"],
) -> Float[np.ndarray, "*shape"]:
    r"""Return :math:`dA/du = [1/(1 - u) - A]/2u`.

    Parameters
    ----------
    u : numpy.ndarray
        :math:`1 - 2E`, at most 1/4.

    Returns
    -------
    numpy.ndarray
        The slope, by its series :math:`\sum_m m u^{m-1}/(2m+1)` where
        :math:`|u| < 0.01`.
    """
    u = np.asarray(u, dtype=float)
    small = np.abs(u) < _SERIES_LIMIT
    safe = np.where(small, -1.0, u)
    closed = (1 / (1 - safe) - _arctan_ratio(safe)) / (2 * safe)
    m = np.arange(1, _SERIES_TERMS + 1)
    series = np.sum(m * u[..., None] ** (m - 1) / (2 * m + 1), axis=-1)
    return np.asarray(np.where(small, series, closed))


def _mean_density(energy: Float[np.ndarray, "*shape"]) -> Float[np.ndarray, "*shape"]:
    r"""Return :math:`\bar g(E)`, the lines' mean density per hartree.

    Parameters
    ----------
    energy : numpy.ndarray
        Photon energy, hartree, between 3/8 and 1/2.

    Returns
    -------
    numpy.ndarray
        :math:`\bar g`: :math:`n^3 f_n` at :math:`E_n`, the continuum's density at the
        threshold.
    """
    energy = np.asarray(energy, dtype=float)
    return np.asarray(
        2**8
        / 3
        * np.exp(-4 * _arctan_ratio(np.asarray(1 - 2 * energy)))
        / (2 * energy) ** 4
    )


def _density(energy: Float[np.ndarray, "*shape"]) -> Float[np.ndarray, "*shape"]:
    """Return the continuum's density per hartree, :mod:`optmat.gas.ions`'s.

    Parameters
    ----------
    energy : numpy.ndarray
        Photon energy, hartree.

    Returns
    -------
    numpy.ndarray
        :math:`g`, zero below the threshold.
    """
    return np.asarray(hydrogen_continuum_density_au(energy))


def _density_slope(energy: Float[np.ndarray, "*shape"]) -> Float[np.ndarray, "*shape"]:
    r"""Return :math:`dg/dE` of the continuum, per hartree squared.

    :math:`\ln g = \ln(2^8/3) - 4A(u) - 4\ln 2E - \ln(1 - e^{-2\pi/k})`, so
    :math:`g'/g = 8A'(u) - 4/E + (2\pi/k^3)/(e^{2\pi/k} - 1)`.

    Parameters
    ----------
    energy : numpy.ndarray
        Photon energy, hartree, at or above the threshold.

    Returns
    -------
    numpy.ndarray
        The slope.
    """
    energy = np.asarray(energy, dtype=float)
    k = np.sqrt(np.maximum(2 * energy - 1, 0.0))
    opened = k > 0
    safe = np.where(opened, k, 1.0)
    a = 2 * np.pi / safe
    # (2 pi / k^3) / (e^a - 1) without overflow, and its limit zero at the threshold.
    opening = np.where(opened, a / safe**2 * np.exp(-a) / -np.expm1(-a), 0.0)
    logarithmic = (
        8 * _arctan_ratio_slope(np.asarray(1 - 2 * energy)) - 4 / energy + opening
    )
    return np.asarray(_density(energy) * logarithmic)


def _panel(
    lower: Float[np.ndarray, " n"], upper: Float[np.ndarray, " n"]
) -> tuple[Float[np.ndarray, "n m"], Float[np.ndarray, "n m"]]:
    """Return Gauss-Legendre nodes and weights on panels.

    Parameters
    ----------
    lower, upper : numpy.ndarray
        The panels' ends.

    Returns
    -------
    tuple of numpy.ndarray
        Nodes and weights, one row per panel.
    """
    x, w = np.polynomial.legendre.leggauss(_NODES)
    half = (upper - lower) / 2
    return (lower + half)[:, None] + half[:, None] * x, half[:, None] * w


@functools.cache
def _poles() -> tuple[np.ndarray, np.ndarray]:
    """Return the members carried as poles, read-only.

    Returns
    -------
    tuple of numpy.ndarray
        Energies (hartree) and strengths, n = 2 to 2000.
    """
    n = np.arange(2, _COUNT + 1, dtype=float)
    energies = 0.5 * (1 - 1 / n**2)
    strengths = np.array(hydrogen_line_strengths(n))
    energies.flags.writeable = False
    strengths.flags.writeable = False
    return energies, strengths


@functools.cache
def _band() -> tuple[np.ndarray, np.ndarray, float]:
    """Return the band of the members above the last pole, read-only.

    Returns
    -------
    tuple
        The nodes (hartree), the weights times the mean density there, and the
        band's lower end, :math:`E_b = (1 - 2000.5^{-2})/2`.
    """
    lower = 0.5 * (1 - 1 / (_COUNT + 0.5) ** 2)
    x, w = np.polynomial.legendre.leggauss(_BAND_NODES)
    half = (0.5 - lower) / 2
    nodes = lower + half * (x + 1)
    weighted = half * w * _mean_density(nodes)
    nodes.flags.writeable = False
    weighted.flags.writeable = False
    return nodes, weighted, lower


@functools.cache
def _continuum_nodes() -> tuple[np.ndarray, np.ndarray]:
    r"""Return a rule for integrals over the continuum, read-only.

    Returns
    -------
    tuple of numpy.ndarray
        Energies (hartree) and weights, with :math:`\int_{1/2}^\infty h\,dE \approx
        \sum_j w_j h(E_j)` for an ``h`` smooth on the continuum: two panels in
        :math:`t = k/(1+k)`, :math:`dE = k\,dk = k\,dt/(1-t)^2`.
    """
    t, w = _panel(np.array([0.0, 0.5]), np.array([0.5, 1.0]))
    t, w = t.ravel(), w.ravel()
    k = t / (1 - t)
    energies = 0.5 * (1 + k**2)
    weights = w * k / (1 - t) ** 2
    energies.flags.writeable = False
    weights.flags.writeable = False
    return energies, weights


type _Density = Callable[[np.ndarray], np.ndarray]


def _stretched(energy: np.ndarray) -> np.ndarray:
    """Return the continuum's density times ``2E - 1``, the strengths' component.

    Parameters
    ----------
    energy : numpy.ndarray
        Photon energy, hartree.

    Returns
    -------
    numpy.ndarray
        :math:`k^2 g(E)`.
    """
    return (2 * energy - 1) * _density(energy)


def _tilted(energy: np.ndarray) -> np.ndarray:
    """Return :math:`g'/E - g/E^2`, for the derivative of the principal value.

    Parameters
    ----------
    energy : numpy.ndarray
        Photon energy, hartree.

    Returns
    -------
    numpy.ndarray
        Twice the slope of :math:`g/2E`.
    """
    return _density_slope(energy) / energy - _density(energy) / energy**2


def _principal_value(
    x: Float[np.ndarray, " n"], density: _Density
) -> Float[np.ndarray, " n"]:
    r"""Return :math:`\mathrm P\!\int_{1/2}^\infty h(E)/(E^2 - x^2)\,dE`, x > 1/2.

    In :math:`t = k/(1+k)`, with :math:`q = \sqrt{2x - 1}`: :math:`1/(E^2 - x^2) =
    2/[(k - q)(k + q)(E + x)]` and :math:`dE = k\,dk`, so the integrand is
    :math:`\phi(k)/(k - q)` with :math:`\phi = 2kh/[(k + q)(E + x)]`, and
    :math:`\phi\,dk/(k - q) = \Phi(t)\,dt/(t - t_q)` with :math:`\Phi = \phi\,(1 -
    t_q)/(1 - t)` and :math:`\Phi(t_q) = h(x)/2x`. The pole is subtracted, and the
    two panels meet at :math:`t_q`.

    Parameters
    ----------
    x : numpy.ndarray
        Photon energies, hartree, above 1/2.
    density : callable
        :math:`h(E)`, smooth on the continuum.

    Returns
    -------
    numpy.ndarray
        The principal value.
    """
    q = np.sqrt(2 * x - 1)
    tq = q / (1 + q)
    anchor = density(x) / (2 * x)
    total = anchor * np.log((1 - tq) / tq)
    for lower, upper in ((np.zeros_like(tq), tq), (tq, np.ones_like(tq))):
        t, w = _panel(lower, upper)
        k = t / (1 - t)
        energy = 0.5 * (1 + k**2)
        phi = 2 * k * density(energy) / ((k + q[:, None]) * (energy + x[:, None]))
        values = phi * (1 - tq[:, None]) / (1 - t)
        total = total + np.sum((values - anchor[:, None]) / (t - tq[:, None]) * w, 1)
    return total


def _below(
    x: Float[np.ndarray, " n"], density: _Density, *, power: int
) -> Float[np.ndarray, " n"]:
    r"""Return :math:`\int_{1/2}^\infty h(E)/(E^2 - x^2)^p\,dE` below the threshold.

    Parameters
    ----------
    x : numpy.ndarray
        Photon energies, hartree, below 1/2.
    density : callable
        :math:`h(E)`.
    power : int
        :math:`p`, 1 or 2.

    Returns
    -------
    numpy.ndarray
        The integral.
    """
    energies, weights = _continuum_nodes()
    values = weights * density(energies)
    return np.sum(values / (energies**2 - x[:, None] ** 2) ** power, axis=1)


def _response(
    x: Float[np.ndarray, " n"],
) -> tuple[
    Complex[np.ndarray, " n"], Complex[np.ndarray, " n"], Complex[np.ndarray, " n"]
]:
    r"""Return hydrogen's :math:`\alpha`, :math:`d\alpha/dx` and the strengths' term.

    At a pole of the lines, or of the band's rule inside the ``series`` gap, the
    values are infinite or NaN; the caller masks them.

    Parameters
    ----------
    x : numpy.ndarray
        Photon energies, hartree.

    Returns
    -------
    tuple of numpy.ndarray
        :math:`\alpha_\mathrm{H}(x)` and :math:`\alpha_\mathrm{H}'(x)`, complex, and
        :math:`J(x)`, the response to the continuum's density times :math:`2E - 1`.
    """
    poles, strengths = _poles()
    band_nodes, band_weights, _ = _band()
    above = x > 0.5
    low, high = x[~above], x[above]
    imaginary = np.zeros_like(x)
    imaginary_slope = np.zeros_like(x)
    with np.errstate(divide="ignore", invalid="ignore"):
        distance = poles**2 - x[:, None] ** 2
        band = band_nodes**2 - x[:, None] ** 2
        real = np.sum(strengths / distance, axis=1) + np.sum(band_weights / band, 1)
        slope = (
            2
            * x
            * (
                np.sum(strengths / distance**2, axis=1)
                + np.sum(band_weights / band**2, 1)
            )
        )
        extra = np.zeros_like(x)
        real[~above] += _below(low, _density, power=1)
        slope[~above] += 2 * low * _below(low, _density, power=2)
        extra[~above] = _below(low, _stretched, power=1)
        boundary = 2 * float(_density(np.array(0.5))) / (0.25 - high**2)
        real[above] += _principal_value(high, _density)
        slope[above] += high * (boundary + _principal_value(high, _tilted))
        extra[above] = _principal_value(high, _stretched)
        g = _density(high)
        imaginary[above] = np.pi * g / (2 * high)
        imaginary_slope[above] = np.pi / 2 * (_density_slope(high) / high - g / high**2)
    extra_imaginary = np.where(above, (2 * x - 1) * imaginary, 0.0)
    return (
        real + 1j * imaginary,
        slope + 1j * imaginary_slope,
        extra + 1j * extra_imaginary,
    )


def _scaled(value: np.ndarray, factor: float) -> np.ndarray:
    """Return a complex array times a real factor, each part on its own.

    At a pole a part is infinite, and a complex product would spill NaN (infinity
    times the zero of the factor's imaginary part) into the other.

    Parameters
    ----------
    value : numpy.ndarray
        Complex values.
    factor : float
        The real factor.

    Returns
    -------
    numpy.ndarray
        The scaled values, complex.
    """
    scaled = np.empty(np.shape(value), dtype=complex)
    scaled.real, scaled.imag = np.real(value) * factor, np.imag(value) * factor
    return scaled


def _dipole_sum(order: float, *, stretched: bool = False) -> float:
    r"""Return hydrogen's :math:`S(k) = \sum f E^k + \int g E^k\,dE`.

    Parameters
    ----------
    order : float
        :math:`k`, at most 0.
    stretched : bool, optional
        The continuum's alone, weighted by :math:`2E - 1` (the strengths' component).

    Returns
    -------
    float
        The sum, atomic units.
    """
    energies, strengths = _poles()
    band_nodes, band_weights, _ = _band()
    nodes, weights = _continuum_nodes()
    if stretched:
        return float(np.sum(weights * _stretched(nodes) * nodes**order))
    return float(
        np.sum(strengths * energies**order)
        + np.sum(band_weights * band_nodes**order)
        + np.sum(weights * _density(nodes) * nodes**order)
    )


def _continuum_strength(lower: float, upper: float) -> float:
    r"""Return the continuum's strength between two energies above the threshold.

    Parameters
    ----------
    lower, upper : float
        Photon energies, hartree, above 1/2.

    Returns
    -------
    float
        :math:`\int g\,dE`, by Gauss-Legendre in ``t``.
    """
    ends = np.sqrt(2 * np.array([lower, upper]) - 1)
    t_ends = ends / (1 + ends)
    t, w = _panel(t_ends[:1], t_ends[1:])
    k = t / (1 - t)
    return float(np.sum(w * _density(0.5 * (1 + k**2)) * k / (1 - t) ** 2))


# ------------------------------------------------------------------------------------
# The registry entry
# ------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Completion:
    r"""The oscillator strength outside an ion's absorption intervals (OEP 11, 4.9).

    The real part of the polarizability is a sum over the whole distribution, so a
    model of the harmonic band qualifies its complex value only where the strength
    outside its absorption intervals is recorded and the whole satisfies the two sum
    rules.

    Attributes
    ----------
    lines : str
        What the strength below the absorption intervals is.
    continuum : str
        What the strength above them, and in the guard, is.
    strength : float
        The oscillator strength outside the absorption intervals, in the model's
        normalisation.
    sources : tuple of str
        Where each part comes from.
    thomas_reiche_kuhn : tuple of float
        :math:`S(0)` of the whole distribution and its target.
    static_polarizability : tuple of float
        :math:`S(-2)` of the whole distribution and its target :math:`\alpha(0)`,
        atomic units.
    varied : str
        The range over which the completion was varied, and the result.
    """

    lines: str
    continuum: str
    strength: float
    sources: tuple[str, ...]
    thomas_reiche_kuhn: tuple[float, float]
    static_polarizability: tuple[float, float]
    varied: str


@dataclass(frozen=True)
class HydrogenLikeEUVModel(Model):
    r"""A hydrogen-like ion's complex polarizability in the harmonic band (OEP 11).

    The registry entry ``euv/He+``: hydrogen's oscillator distribution, every line and
    the continuum, scaled to the ion with its reduced mass, with the interface of the
    noble gases' entries (:class:`~optmat.gas.models.euv.EUVModel`): a qualified
    interval, the ``lines`` and ``series`` gaps, a structure record, a support mask,
    the absorption cross-section and an uncertainty by component. Its classification
    of frequencies is the gases' entries', from the structure record and the interval
    alone.

    Below the first line the value is that of ``exact/He+`` (to 1e-10, the band of the
    high members) and the entry is outside its interval, as a gas's entry is below its
    first resonance. An ion has no equation of state: :meth:`refractivity` and
    :meth:`refractive_index` refuse.

    Attributes
    ----------
    charge : int
        Nuclear charge :math:`Z`.
    mass_ratio : float
        Nuclear mass over the electron's.
    structure : SpectralStructure
        The lines, threshold, singular points and gaps.
    absorption_intervals : tuple of tuple of float
        Where the cross-section is a model of the ion, vacuum wavelength, m: the
        qualified interval (OEP 11, section 6, *absorption*).
    completion : Completion
        The strength outside the absorption intervals and the two sum rules.
    sources : dict of str to str
        Where each part comes from.
    reasons : dict of str to str
        Why each choice was made.

    Examples
    --------
    >>> from optmat.gas.models.registry import model
    >>> m = model("euv/He+")
    >>> m.status, [g.kind for g in m.gaps]
    ('validated', ['lines', 'series'])
    >>> m.support([29e-9, 20e-9]).kind.tolist()
    ['lines', 'qualified']
    """

    charge: int = field(kw_only=True)
    mass_ratio: float = field(kw_only=True)
    structure: SpectralStructure = field(kw_only=True, repr=False)
    absorption_intervals: tuple[tuple[float, float], ...] = field(
        kw_only=True, repr=False
    )
    completion: Completion = field(kw_only=True, repr=False)
    sources: Mapping[str, str] = field(default_factory=dict, kw_only=True, repr=False)
    reasons: Mapping[str, str] = field(default_factory=dict, kw_only=True, repr=False)

    EVALUATION_VERSION: ClassVar[int] = 1
    INPUTS: ClassVar[tuple[str, ...]] = ()
    DERIVED: ClassVar[tuple[str, ...]] = ("intervals", "wavelength_range")

    def __post_init__(self) -> None:
        """Check that the absorption intervals hold the qualified ones.

        Raises
        ------
        ValueError
            If a qualified interval lies outside every absorption interval.
        """
        super().__post_init__()
        held = all(
            any(low <= a and b <= high for low, high in self.absorption_intervals)
            for a, b in self.intervals
        )
        if not held:
            msg = (
                f"{self.name}: the absorption intervals must contain the qualified "
                "ones (OEP 11, section 6)"
            )
            raise ValueError(msg)

    # ---- The scaling -------------------------------------------------------------

    @property
    def _recoil(self) -> float:
        """The reduced mass's factor.

        Returns
        -------
        float
            :math:`1 + m_e/M`.
        """
        return 1 + 1 / self.mass_ratio

    @property
    def _energy_scale(self) -> float:
        """The ion's hartree per hydrogen's.

        Returns
        -------
        float
            :math:`s = Z^2/(1 + m_e/M)`.
        """
        return self.charge**2 / self._recoil

    @property
    def _polarizability_scale(self) -> float:
        """The ion's polarizability per hydrogen's.

        Returns
        -------
        float
            :math:`L^2/s = (1 + m_e/M)^3/Z^4`.
        """
        return self._recoil**3 / self.charge**4

    @property
    def _relativity(self) -> float:
        r"""The relative size of relativity and the radiative terms.

        Returns
        -------
        float
            :math:`(Z\alpha_\mathrm{fs})^2`.
        """
        return (self.charge * _FINE_STRUCTURE) ** 2

    @property
    def _pair(self) -> float:
        """The excess of the pair's dipole about its centre of mass.

        Returns
        -------
        float
            :math:`2m_e/(M + m_e)`.
        """
        return 2 / (self.mass_ratio + 1)

    # ---- The interface of the noble gases' entries -------------------------------

    @property
    def gaps(self) -> tuple[Gap, ...]:
        """The gaps, by energy (:class:`~optmat.gas.models.euv.Gap`).

        Returns
        -------
        tuple of Gap
            The ``lines`` and ``series`` gaps.
        """
        return self.structure.gaps

    @property
    def absorbing(self) -> bool:
        """Whether the model has an imaginary part: it has, above the threshold.

        Returns
        -------
        bool
            True.
        """
        return True

    def _classes(
        self, wavelength: Float[np.ndarray, "*shape"]
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return each wavelength's class, its gap's index and whether it is singular.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        tuple of numpy.ndarray
            As :meth:`optmat.gas.models.euv.EUVModel.support` reads them.
        """
        return _classify(self.structure, self.intervals, wavelength)

    def support(self, wavelength: ArrayLike | float) -> Support:
        """Return where the entry is a model of the ion, evaluating nothing.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m; ``inf`` is the static limit (outside).

        Returns
        -------
        Support
            The mask, the class, what the absorption is and the singular points, each
            the shape of ``wavelength``.

        Raises
        ------
        ArgumentError
            If a wavelength is zero or negative.
        """
        wavelength = _validity.checked_wavelength(wavelength, self.name, static=True)
        return _support(self.structure, self.intervals, wavelength)

    def _check_range(self, wavelength: Float[np.ndarray, "*shape"]) -> None:
        """Warn when any wavelength is not strictly inside the qualified interval.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.
        """
        msg = _unqualified(
            self.structure, self.intervals, wavelength, f"{self.name} ({self.gas})"
        )
        if msg is not None:
            warnings.warn(msg, ModelRangeWarning, stacklevel=3)

    def polarizability(
        self, wavelength: ArrayLike | float, *, warn: bool = True
    ) -> Float[np.ndarray, "*shape"]:
        """Return the real part of the polarizability, between the lines too.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m; ``inf`` is the static limit.
        warn : bool, optional
            Warn (:class:`~optmat.exceptions.ModelRangeWarning`) outside the
            qualified interval, naming the gap, and
            (:class:`~optmat.exceptions.ModelAbsorptionWarning`) where the imaginary
            part is not negligible; True by default.

        Returns
        -------
        numpy.ndarray
            Polarizability, C m^2/V (the real part; NaN in the ``series`` gap and at a
            pole or step), the shape of ``wavelength``.

        Raises
        ------
        ArgumentError
            If a wavelength is zero or negative.

        Warns
        -----
        ModelRangeWarning
            If ``warn`` and any wavelength is not strictly inside the qualified
            interval.
        ModelAbsorptionWarning
            If ``warn`` and ``|Im alpha / Re alpha|`` exceeds
            :attr:`~optmat.gas.models.base.Model.absorption_warning_threshold` at any
            wavelength where the absorption is given.
        """
        wavelength = _validity.checked_wavelength(wavelength, self.name, static=True)
        if warn:
            self._check_range(wavelength)
        real = np.asarray(self._polarizability(wavelength))
        if warn:
            imaginary = np.imag(self._complex_polarizability(wavelength))
            with np.errstate(invalid="ignore"):
                strong = np.abs(imaginary) > self.absorption_warning_threshold * np.abs(
                    real
                )
            if np.any(strong):
                msg = (
                    f"{self.name} ({self.gas}) absorbs at the requested wavelengths; "
                    "the real part alone leaves the absorption out "
                    "(use complex_polarizability)"
                )
                warnings.warn(msg, ModelAbsorptionWarning, stacklevel=2)
        return real

    def absorption_cross_section(
        self, wavelength: ArrayLike | float, *, warn: bool = True
    ) -> Float[np.ndarray, "*shape"]:
        r"""Return the absorption cross-section, ``omega Im alpha / (eps0 c)``.

        The photoionisation cross-section of the ion with its reduced mass:
        hydrogen's scaled, :math:`\sigma_Z(\omega) = (1 + m_e/M)\,
        \sigma_\mathrm{H}(\omega/s)/s` in atomic units.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m.
        warn : bool, optional
            Warn outside the qualified interval.

        Returns
        -------
        numpy.ndarray
            Cross-section per ion, m^2; NaN in the ``lines`` and ``series`` gaps and at
            a pole or step, zero below the first line, the shape of ``wavelength``.

        Raises
        ------
        ArgumentError
            If a wavelength is zero or negative.
        """
        alpha = self.complex_polarizability(wavelength, warn=warn)
        omega = 2 * np.pi * C / np.asarray(wavelength, dtype=float)
        return np.asarray(omega * np.imag(alpha) / (EPS0 * C))

    # ---- Evaluation ----------------------------------------------------------------

    def _reduced(self, wavelength: np.ndarray) -> np.ndarray:
        r"""Return hydrogen's photon energies, flat.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            :math:`x = \omega/s`, hartree of hydrogen. A wavelength that is not a
            stored pole but converts to a pole's energy exactly is moved one unit in
            the last place to the side it lies on, so that its value is the finite
            one next to the pole.
        """
        flat = np.ravel(np.asarray(wavelength, dtype=float))
        x = np.ravel(angular_frequency_au(flat)) / self._energy_scale
        poles, _ = _poles()
        stored = np.array([line.wavelength for line in self.structure.lines])
        coincident = np.isin(x, poles) & ~np.isin(flat, stored)
        if np.any(coincident):
            k = np.argmax(x[coincident, None] == poles[None, :], axis=1)
            below = flat[coincident] > stored[k]
            x[coincident] = np.nextafter(x[coincident], np.where(below, 0.0, np.inf))
        return x

    def _evaluate(
        self, wavelength: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        r"""Return hydrogen's response at the entry's reduced energies, flat.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        tuple of numpy.ndarray
            :math:`\alpha_\mathrm{H}`, :math:`\alpha_\mathrm{H}'` and :math:`J`,
            evaluated by chunks of frequencies.
        """
        x = self._reduced(wavelength)
        parts = [_response(x[i : i + _CHUNK]) for i in range(0, max(x.size, 1), _CHUNK)]
        alpha, slope, extra = (np.concatenate(p) for p in zip(*parts, strict=True))
        return alpha, slope, extra

    def _complex_polarizability(
        self, wavelength: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        """Return the complex polarizability, NaN where the absorption is not given.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            C m^2/V (complex).
        """
        alpha, _, _ = self._evaluate(wavelength)
        value = _scaled(alpha, self._polarizability_scale * AU_POLARIZABILITY)
        none, _ = _masks(self.structure, self.intervals, wavelength)
        value[none] = complex(math.nan, math.nan)
        return value.reshape(np.shape(wavelength))

    def _polarizability(
        self, wavelength: Float[np.ndarray, "*shape"]
    ) -> Float[np.ndarray, "*shape"]:
        """Return the real part, given between the lines; NaN in the series gap.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            C m^2/V.
        """
        alpha, _, _ = self._evaluate(wavelength)
        value = np.real(alpha) * self._polarizability_scale * AU_POLARIZABILITY
        _, none = _masks(self.structure, self.intervals, wavelength)
        value[none] = math.nan
        return value.reshape(np.shape(wavelength))

    def _dcomplex_polarizability_domega(
        self, wavelength: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        """Return d alpha / d omega, analytically; NaN where alpha is not given.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            C m^2 V^-1 s (complex).
        """
        _, slope, _ = self._evaluate(wavelength)
        scale = self._polarizability_scale / self._energy_scale
        value = _scaled(slope, scale * AU_POLARIZABILITY / AU_ANGULAR_FREQUENCY)
        none, _ = _masks(self.structure, self.intervals, wavelength)
        value[none] = complex(math.nan, math.nan)
        return value.reshape(np.shape(wavelength))

    # ---- The uncertainty ---------------------------------------------------------

    def polarizability_uncertainty(
        self,
        wavelength: ArrayLike | float,
        *,
        correlation_length: float | None = None,
        warn: bool = True,
    ) -> euv_uncertainty.PolarizabilityUncertainty:
        r"""Return the standard uncertainty of the complex polarizability, by component.

        The model leaves out three things, each one signed component (TC-1164):

        - ``energies``: relativity and the radiative terms, which move the levels by a
          part in :math:`(Z\alpha_\mathrm{fs})^2`: a common shift of every energy by
          that fraction at fixed dipole matrix elements,
          :math:`-(Z\alpha_\mathrm{fs})^2(\alpha + \omega\,d\alpha/d\omega)`;
        - ``strengths``: their effect on the strengths, :math:`(Z\alpha_\mathrm{fs})^2`
          of every bound strength and, in the continuum, :math:`2\alpha_\mathrm{fs}^2 E`
          (hartree; the photoelectron's retardation and relativity, equal to
          :math:`(Z\alpha_\mathrm{fs})^2` at the threshold): an estimate of order,
          not a computed correction;
        - ``pair``: the :math:`2m_e/(M + m_e)` by which the dipole of the electron
          and nucleus about their centre of mass exceeds the electron's (OEP 11,
          Part II, phase 2), :math:`2m_e/(M + m_e)\,\alpha`.

        Each is a single parameter, so the components are fully correlated between
        frequencies; there is no offset.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m, positive and finite.
        correlation_length : float, optional
            Accepted for the interface of the gases' entries, and checked; the
            distribution has no measured continuum, so it changes nothing.
        warn : bool, optional
            Warn where a wavelength is not strictly inside the qualified interval.

        Returns
        -------
        PolarizabilityUncertainty
            The standard uncertainties of the two parts (C m^2/V; NaN in the
            ``series`` gap, the imaginary part's in the ``lines`` gap too; both
            infinite at a stored pole or step), their correlation, the three
            components, a zero offset and an infinite correlation length.

        Raises
        ------
        ArgumentError
            If a wavelength is not positive and finite, or the correlation length is
            not.

        Warns
        -----
        ModelRangeWarning
            If ``warn`` and any wavelength is not strictly inside the qualified
            interval.

        Examples
        --------
        >>> from optmat.gas.models.registry import model
        >>> m = model("euv/He+")
        >>> u = m.polarizability_uncertainty(20e-9)
        >>> sorted(u.components)
        ['energies', 'pair', 'strengths']
        >>> bool(u.real < 1e-3 * abs(m.complex_polarizability(20e-9)))
        True
        """
        if correlation_length is not None:
            euv_uncertainty.checked_length(float(correlation_length))
        wavelength = _validity.checked_wavelength(wavelength, self.name, static=False)
        if warn:
            self._check_range(wavelength)
        shape = np.shape(wavelength)
        flat = np.ravel(wavelength)
        alpha, slope, extra = self._evaluate(flat)
        x = self._reduced(flat)
        scale = self._polarizability_scale * AU_POLARIZABILITY
        # At a stored point the parts are infinite: they are replaced below.
        with np.errstate(invalid="ignore"):
            parts = (
                -self._relativity * (alpha + _scaled(slope, 1.0) * x),
                self._relativity * (alpha + extra),
                self._pair * alpha,
            )
            re = np.stack([np.real(p) for p in parts], axis=1) * scale
            im = np.stack([np.imag(p) for p in parts], axis=1) * scale
        names = ("energies", "strengths", "pair")
        none, real_none = _masks(self.structure, self.intervals, flat)
        _, _, singular = self._classes(flat)
        re[real_none] = math.nan
        im[none] = math.nan
        real = np.sqrt(np.sum(re**2, axis=1))
        imag = np.sqrt(np.sum(im**2, axis=1))
        real[singular], imag[singular] = math.inf, math.inf
        with np.errstate(divide="ignore", invalid="ignore"):
            correlation = np.sum(re * im, axis=1) / (real * imag)
        correlation[~np.isfinite(correlation)] = math.nan
        full = np.empty(re.shape, dtype=complex)
        full.real, full.imag = re, im
        return euv_uncertainty.PolarizabilityUncertainty(
            real=real.reshape(shape),
            imag=imag.reshape(shape),
            correlation=correlation.reshape(shape),
            components={n: full[:, i].reshape(shape) for i, n in enumerate(names)},
            offset=np.zeros(shape, dtype=complex),
            correlation_length=math.inf,
        )

    def dipole_sum(
        self, order: float, *, correlation_length: float | None = None
    ) -> euv_uncertainty.DipoleSum:
        r"""Return a dipole sum :math:`S(k)` of the distribution, with its uncertainty.

        :math:`S(k) = (1 + m_e/M)\,s^k\,S_\mathrm{H}(k)`: with the reduced mass the
        strengths of the electron's coordinate relative to the nucleus sum to
        :math:`1 + m_e/M`, and :math:`S(-2)` is the static polarizability of
        ``exact/He+``. The uncertainty has the components of
        :meth:`polarizability_uncertainty`: :math:`(k + 1)(Z\alpha_\mathrm{fs})^2
        S(k)` for the energies (the strengths move with them), the strengths' and the
        pair's.

        Parameters
        ----------
        order : float
            ``k``, at most 0.
        correlation_length : float, optional
            Accepted for the interface of the gases' entries, and checked; it changes
            nothing.

        Returns
        -------
        DipoleSum
            The sum (atomic units) and its standard uncertainty.

        Raises
        ------
        ArgumentError
            If the order is positive, or the correlation length is not positive and
            finite.

        Examples
        --------
        >>> from optmat.gas.models.registry import model
        >>> s = model("euv/He+").dipole_sum(0)
        >>> f"{s.value:.6f}"
        '1.000137'
        """
        if not float(order) <= 0:
            msg = f"{self.name}: S(k) is represented for k <= 0, not {order}"
            raise ArgumentError(msg)
        if correlation_length is not None:
            euv_uncertainty.checked_length(float(correlation_length))
        order = float(order)
        scale = self._recoil * self._energy_scale**order
        value = scale * _dipole_sum(order)
        stretched = scale * _dipole_sum(order, stretched=True)
        parts = (
            (order + 1) * self._relativity * value,
            self._relativity * (value + stretched),
            self._pair * value,
        )
        return euv_uncertainty.DipoleSum(
            order=order,
            value=value,
            uncertainty=math.sqrt(sum(p**2 for p in parts)),
            offset=0.0,
            correlation_length=math.inf,
        )

    # ---- An ion has no density ----------------------------------------------------

    def _sources(self) -> tuple[str, ...]:
        """Return the source records the model rests on.

        Returns
        -------
        tuple of str
            None: the distribution is derived, and tested by its sums.
        """
        return ()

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
        wavelength: ArrayLike | float,
        state: State = ONE_ATM_0C,
        *,
        ideal: bool = False,
        warn: bool = True,
    ) -> Float[np.ndarray, "*shape"]:
        """Refuse: an ion has no density of its own.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m; not used.
        state : State, optional
            Not used.
        ideal : bool, optional
            Not used.
        warn : bool, optional
            Not used.

        Returns
        -------
        numpy.ndarray
            Never.

        Raises
        ------
        UnavailableModelError
            Always.
        """
        del wavelength, state, ideal, warn
        raise self._refused()

    def refractive_index(
        self,
        wavelength: ArrayLike | float,
        state: State = ONE_ATM_0C,
        *,
        ideal: bool = False,
        warn: bool = True,
    ) -> Complex[np.ndarray, "*shape"]:
        """Refuse: an ion has no density of its own.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m; not used.
        state : State, optional
            Not used.
        ideal : bool, optional
            Not used.
        warn : bool, optional
            Not used.

        Returns
        -------
        numpy.ndarray
            Never.

        Raises
        ------
        UnavailableModelError
            Always.
        """
        del wavelength, state, ideal, warn
        raise self._refused()


# ------------------------------------------------------------------------------------
# The entry of He+
# ------------------------------------------------------------------------------------


def _resolved(energies_ev: np.ndarray, sigma_ev: np.ndarray) -> int:
    """Return how many lines, from the first, are resolved at the model's accuracy.

    Parameters
    ----------
    energies_ev : numpy.ndarray
        The lines' positions, ascending, eV.
    sigma_ev : numpy.ndarray
        Their standard uncertainties, eV.

    Returns
    -------
    int
        The number of lines before the first whose distance to the next is at most
        :data:`_RESOLVED_FACTOR` standard uncertainties of its position.
    """
    spacing = np.diff(energies_ev)
    unresolved = spacing <= _RESOLVED_FACTOR * sigma_ev[:-1]
    return int(np.argmax(unresolved))


def _helium_ion_entry() -> HydrogenLikeEUVModel:
    """Build the registry entry ``euv/He+``.

    Returns
    -------
    HydrogenLikeEUVModel
        He+ in the harmonic band, validated.
    """
    charge, mass_ratio = 2, HELIUM_NUCLEUS_MASS_RATIO
    recoil = 1 + 1 / mass_ratio
    scale = charge**2 / recoil
    relativity = (charge * _FINE_STRUCTURE) ** 2
    poles, strengths = _poles()
    energies_ev = poles * scale * EV_PER_HARTREE
    sigma_ev = relativity * energies_ev
    listed = _resolved(energies_ev, sigma_ev)
    lines = tuple(
        SpectralLine(
            wavelength=float(_wavelength(e)),
            energy_ev=float(e),
            strength=float(recoil * f),
            kind="exact" if i < listed else "continued",
            source=_SOURCE,
            strength_sigma=float(relativity * recoil * f),
            energy_sigma_ev=float(s),
        )
        for i, (e, f, s) in enumerate(
            zip(energies_ev, strengths, sigma_ev, strict=True)
        )
    )
    threshold_ev = 0.5 * scale * EV_PER_HARTREE
    threshold_sigma = relativity * threshold_ev
    threshold = Threshold(
        wavelength=float(_wavelength(threshold_ev)),
        energy_ev=threshold_ev,
        label="He2+",
        sigma_ev=threshold_sigma,
        sources=(),
    )
    _, _, band_lower = _band()
    band_ev = band_lower * scale * EV_PER_HARTREE
    singular = (
        *(
            SingularPoint(
                wavelength=x.wavelength,
                energy_ev=x.energy_ev,
                kind="pole",
                source=_SOURCE,
                energy_sigma_ev=x.energy_sigma_ev,
            )
            for x in lines
        ),
        SingularPoint(
            wavelength=float(_wavelength(band_ev)),
            energy_ev=band_ev,
            kind="step",
            source=f"{_SOURCE}: the band of the members above n = {_COUNT}",
        ),
    )
    guard_ev = _GUARD_FACTOR * threshold_sigma
    onset = float(_wavelength(threshold_ev + guard_ev))
    last = lines[listed - 1]
    gaps = (
        Gap(
            lower=last.wavelength,
            upper=lines[0].wavelength,
            kind="lines",
            real_part=True,
            absorption="none",
            reason=(
                "the lines, which carry no widths: the real part between them is "
                "given, the absorption is not"
            ),
            sources=(_SOURCE,),
        ),
        Gap(
            lower=onset,
            upper=last.wavelength,
            kind="series",
            real_part=False,
            absorption="none",
            reason=(
                "from the last line resolved at the model's accuracy to the threshold "
                "and the guard above it: lines closer than the uncertainty of their "
                f"positions, and above n = {_COUNT} a band of their mean density"
            ),
            sources=(_SOURCE,),
        ),
    )
    highest_ev = _EXTENT / (2 * _FINE_STRUCTURE**2) * EV_PER_HARTREE
    intervals = ((float(_wavelength(highest_ev)), onset),)
    structure = SpectralStructure(
        gas="He+",
        model="euv/He+",
        first_resonance=lines[0],
        thresholds=(threshold,),
        lines=lines,
        singular_points=singular,
        gaps=gaps,
        intervals=intervals,
        last_measured=math.nan,
        guard_ev=guard_ev,
        knot_eta=math.nan,
    )
    inside = _continuum_strength(
        (threshold_ev + guard_ev) / EV_PER_HARTREE / scale,
        highest_ev / EV_PER_HARTREE / scale,
    )
    total = _dipole_sum(0.0)
    static = ion_models()["exact/He+"].polarizability(math.inf)
    completion = Completion(
        lines=(
            f"the closed form: every line n = 2 to {_COUNT} as a pole and the members "
            "above as a band of their mean density"
        ),
        continuum=(
            "the closed form: the continuum in the guard above the threshold and above "
            "the qualified interval, to infinity"
        ),
        strength=recoil * (total - inside),
        sources=(_SOURCE,),
        thomas_reiche_kuhn=(recoil * total, recoil),
        static_polarizability=(
            recoil * scale**-2 * _dipole_sum(-2.0),
            float(static) / AU_POLARIZABILITY,
        ),
        varied=(
            "nothing: the strength outside the interval is the closed form, not a "
            "completion of unknown strength, so there is no range to vary; its "
            "uncertainty is the model's (polarizability_uncertainty)"
        ),
    )
    return HydrogenLikeEUVModel(
        gas="He+",
        name="euv/He+",
        citation=(
            "Hydrogen's oscillator distribution in closed form, every line and the "
            "continuum, scaled to Z = 2 with the reduced mass of the alpha particle "
            "(optmat; OEP 11, sections 4.2 and 4.9)"
        ),
        wavelength_range=intervals[0],
        kind="theory",
        intervals=intervals,
        charge=charge,
        mass_ratio=mass_ratio,
        structure=structure,
        absorption_intervals=intervals,
        completion=completion,
        sources={
            "distribution": (
                "derived: hydrogen's lines and continuum (optmat.gas.ions), tested by "
                "S(0) = 1 + m_e/M and S(-2) = alpha(0) of exact/He+ (TC-1163)"
            ),
            "mass_ratio": "CODATA alpha particle-electron mass ratio (scipy.constants)",
        },
        reasons={
            "form": (
                "OEP 10's registry form, so that a propagation code treats the "
                "neutral's entry and the ion's alike (OEP 11, section 6; TC-1163)."
            ),
            "gaps": (
                "Lines resolved while their spacing exceeds twice the uncertainty of "
                "their positions, (Z alpha_fs)^2 E; the threshold guarded by twice its "
                "own (TC-1164)."
            ),
            "extent": (
                "Qualified up to where the photoelectron's retardation and relativity, "
                "2 alpha_fs^2 E, reach 1 % (TC-1164)."
            ),
            "uncertainty": (
                "Relativity and the radiative terms, (Z alpha_fs)^2 in the energies "
                "and the strengths, growing as 2 alpha_fs^2 E in the continuum; the "
                "pair's dipole, 2 m_e/(M + m_e) (TC-1164)."
            ),
        },
        status="validated",
        status_reason=(
            "Exact: hydrogen's distribution scaled to the ion, the value of exact/He+ "
            "continued above the first line, with its uncertainty stated by component "
            "(OEP 11, section 4.9; TC-1163)."
        ),
    )


@functools.cache
def ion_euv_entries() -> dict[str, HydrogenLikeEUVModel]:
    """Return the ions' entries in the harmonic band, by name.

    Returns
    -------
    dict of str to HydrogenLikeEUVModel
        ``euv/He+``. The entries of Ne+ and Ar+ wait for their data (OEP 11,
        section 4.9; phase 7, first part).

    Examples
    --------
    >>> list(ion_euv_entries())
    ['euv/He+']
    """
    entry = _helium_ion_entry()
    return {entry.name: entry}
