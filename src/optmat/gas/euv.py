# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Build the complex polarizability from photoabsorption (the extreme ultraviolet).

Above its first resonance an atom absorbs, and its polarizability is complex. Both parts
follow from the dipole oscillator-strength distribution, the discrete lines
:math:`(E_i, f_i)` and the continuum density
:math:`g(E) = \mathrm{d}f/\mathrm{d}E` above the ionisation threshold :math:`I`:

.. math::

   \mathrm{Re}\,\alpha(\omega) = \sum_i \frac{f_i}{E_i^2 - \omega^2}
   + \mathcal{P}\!\int_I^\infty \frac{g(E)}{E^2 - \omega^2}\,\mathrm{d}E,
   \qquad
   \mathrm{Im}\,\alpha(\omega) = \frac{\pi}{2\omega}\,g(\omega),

in atomic units (the Kramers-Kronig pair of the causal response; the lines contribute
delta functions to the imaginary part, which are left out). The continuum is measured
as a photoionisation cross section, :math:`\sigma = (\pi e^2\hbar/2\varepsilon_0 m_e c)
\,g(E)`, 109.76 Mb per eV\ :sup:`-1`. The same distribution gives the dipole sums
:math:`S(k) = \sum_i f_i E_i^k + \int g(E) E^k\,\mathrm{d}E`: the Thomas-Reiche-Kuhn sum
:math:`S(0)` is the number of electrons and :math:`S(-2)` the static polarizability,
which test the data.

Between its tabulated energies the density is a power law (linear in log-log); beyond
the last it falls as :math:`E^{-7/2}`, the nonrelativistic asymptote. The principal
value is evaluated segment by segment, with the pole term of the segments near
:math:`\omega` taken out analytically (OEP 10, section 7), and the dipole sums in
closed form.

The refractive index of the dilute gas is :math:`n = 1 + N\alpha/2\varepsilon_0`: above
threshold :math:`\mathrm{Re}\,n - 1` becomes negative and :math:`\mathrm{Im}\,n` is the
absorption index. For comparison, Henke's atomic scattering factors give
:math:`\alpha = -(f_1 - i f_2)/\omega^2` in atomic units: Henke et al. write
:math:`n = 1 - \delta - i\beta` with :math:`\beta \propto f_2 > 0`, the opposite sign
convention to the package's :math:`\mathrm{Im}\,n > 0` for absorption.

The registry entries ``euv/<gas>`` (:mod:`optmat.gas.models.euv`) are built from the
same distribution as :func:`euv_model`.
"""

import csv
import functools
import math
import tomllib
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any, Final

import numpy as np
from jaxtyping import Complex, Float

from optmat import _catalogue
from optmat.conditions import ONE_ATM_0C, State
from optmat.constants import (
    AU_ANGULAR_FREQUENCY,
    AU_ENERGY,
    AU_POLARIZABILITY,
    E_CHARGE,
    EPS0,
    HBAR,
    M_E,
    C,
)
from optmat.datasets import DATA_DIRECTORY
from optmat.exceptions import ArgumentError, DataError
from optmat.gas import GAS_DATA_DIRECTORY
from optmat.gas.eos import number_density
from optmat.gas.gases import Gas, as_gas

__all__ = [
    "EVALUATION_VERSION",
    "EV_PER_HARTREE",
    "MB_PER_INVERSE_EV",
    "ComplexModel",
    "Construction",
    "ContinuumPart",
    "Line",
    "OscillatorDistribution",
    "ThresholdValue",
    "constrained",
    "construction",
    "euv_model",
    "nist_line_accuracy",
    "nist_resonance_lines",
]

EVALUATION_VERSION: Final = 1
"""Raised whenever the evaluation of a distribution changes its output (the registry
entries evaluate through this module)."""

EV_PER_HARTREE: Final = AU_ENERGY / E_CHARGE
"""Electronvolts per hartree."""

MB_PER_INVERSE_EV: Final = (
    np.pi * E_CHARGE**2 * HBAR / (2 * EPS0 * M_E * C) / E_CHARGE / 1e-22
)
"""Photoionisation cross section (Mb) per unit ``df/dE`` (1/eV), 109.761:
``pi e^2 hbar / (2 eps0 m_e c)``, per eV and in units of 1e-22 m^2."""

_EV_PER_INVERSE_CM: Final = 2 * math.pi * HBAR * C / E_CHARGE * 100
"""Photon energy (eV) of one inverse centimetre, ``h c``."""

_TAIL_EXPONENT: Final = 3.5

_GAUSS_ORDER: Final = 8
"""Gauss-Legendre nodes per segment. A segment is integrated directly only where the
frequency lies more than one segment width from it, so that the pole lies outside the
Bernstein ellipse of parameter 3 + 2 sqrt 2 = 5.83 and the rule's relative error is
below 5.83^-16 = 6e-13 of the segment's contribution; nearer, its pole term is taken
out analytically."""

_TAIL_RATIO: Final = 1.25
"""The ``E^-3.5`` tail is integrated on segments whose ends differ by this ratio, so
that a tail segment's near zone (one width either side) stays above 0.75 times its
lower end."""

_TAIL_DECADES: Final = 4
"""The tail is integrated on segments up to ``10^4`` times the last tabulated energy,
as in the released construction, and beyond that in closed form."""

_CHUNK: Final = 128
"""Frequencies evaluated together against every segment, bounding the memory."""


@dataclass(frozen=True)
class _Segments:
    """The continuum as power-law segments, with Gauss-Legendre nodes on each.

    Attributes
    ----------
    lower, upper : numpy.ndarray
        Segment ends, hartree.
    lower_density, upper_density : numpy.ndarray
        ``g`` at the ends, per hartree: the tabulated values themselves, so that
        neighbouring segments share them bit for bit.
    exponent : numpy.ndarray
        ``p`` with ``g = g_lower (E / E_lower)^p`` on the segment.
    nodes : numpy.ndarray
        The nodes (segments x order), hartree.
    weights : numpy.ndarray
        The quadrature weights at the nodes, hartree.
    node_density : numpy.ndarray
        ``g`` at the nodes, per hartree.
    far_start : float
        Where the closed-form remainder of the tail begins, hartree.
    """

    lower: np.ndarray
    upper: np.ndarray
    lower_density: np.ndarray
    upper_density: np.ndarray
    exponent: np.ndarray
    nodes: np.ndarray
    weights: np.ndarray
    node_density: np.ndarray
    far_start: float


def _phi(x: np.ndarray) -> np.ndarray:
    """Return ``expm1(x) / x``, 1 at 0, accurate for small ``x``.

    Parameters
    ----------
    x : numpy.ndarray
        The argument.

    Returns
    -------
    numpy.ndarray
        The value.
    """
    small = np.abs(x) < 1e-8
    safe = np.where(small, 1.0, x)
    return np.where(small, 1.0 + x / 2, np.expm1(safe) / safe)


@dataclass(frozen=True)
class OscillatorDistribution:
    r"""A dipole oscillator-strength distribution: discrete lines and a continuum.

    Between its tabulated energies the continuum density is a power law (linear in
    log-log), from the first tabulated energy, where it starts with a step, to the last,
    beyond which it falls as :math:`E^{-7/2}`. The principal-value integral of the
    polarizability is evaluated segment by segment: with Gauss-Legendre nodes where the
    frequency is more than a segment width away, and nearer with the pole term
    :math:`g_s(\omega)\ln|(b-\omega)/(a-\omega)|` taken out analytically, so that the
    behaviour at the tabulated energies is that of the interpolant and not of a grid
    (OEP 10, section 7). Exactly at a line or at the threshold both parts are NaN.

    Attributes
    ----------
    gas : Gas
        The species.
    name : str
        What the distribution is built from.
    line_energies : numpy.ndarray
        Discrete line energies, hartree.
    line_strengths : numpy.ndarray
        Their oscillator strengths.
    continuum_energies : numpy.ndarray
        Photon energies of the continuum samples, hartree, increasing from the
        threshold.
    continuum_density : numpy.ndarray
        ``df/dE`` at those energies, per hartree, positive.
    """

    gas: Gas
    name: str
    line_energies: Float[np.ndarray, " n_lines"] = field(repr=False)
    line_strengths: Float[np.ndarray, " n_lines"] = field(repr=False)
    continuum_energies: Float[np.ndarray, " n_continuum"] = field(repr=False)
    continuum_density: Float[np.ndarray, " n_continuum"] = field(repr=False)

    def __post_init__(self) -> None:
        """Check the tables.

        Raises
        ------
        ValueError
            If the continuum energies do not increase, a density is not positive, or
            the tables disagree in length.
        """
        if np.any(np.diff(self.continuum_energies) <= 0):
            msg = f"{self.name}: continuum energies must increase"
            raise ValueError(msg)
        if len(self.line_energies) != len(self.line_strengths) or len(
            self.continuum_energies
        ) != len(self.continuum_density):
            msg = f"{self.name}: tables of unequal length"
            raise ValueError(msg)
        if not np.all(np.asarray(self.continuum_density) > 0):
            # The interpolation is linear in log-log.
            msg = f"{self.name}: continuum densities must be positive"
            raise ValueError(msg)

    @property
    def threshold(self) -> float:
        """The ionisation threshold, the first continuum energy, hartree.

        Returns
        -------
        float
            The threshold.
        """
        return float(self.continuum_energies[0])

    @functools.cached_property
    def _segments(self) -> _Segments:
        """The tabulated segments and the tail's, with their quadrature nodes.

        Returns
        -------
        _Segments
            The segments.
        """
        energies = np.asarray(self.continuum_energies, dtype=float)
        density = np.asarray(self.continuum_density, dtype=float)
        last_e, last_g = energies[-1], density[-1]
        # A tabulated segment wider than the tail's ratio is split, its power law
        # kept, so that the rule's error stays at rounding (the 1/(E + omega) part
        # is smooth on each piece).
        ratio = energies[1:] / energies[:-1]
        table_p = np.log(density[1:] / density[:-1]) / np.log(ratio)
        parts = np.maximum(
            1, np.ceil(np.log(ratio) / math.log(_TAIL_RATIO) - 1e-9).astype(int)
        )
        owner = np.repeat(np.arange(len(ratio)), parts)
        step = np.arange(owner.size) - np.repeat(np.cumsum(parts) - parts, parts)
        fraction = step / parts[owner]
        split_e = energies[owner] * ratio[owner] ** fraction
        split_g = density[owner] * ratio[owner] ** (fraction * table_p[owner])
        count = math.ceil(_TAIL_DECADES * math.log(10) / math.log(_TAIL_RATIO))
        tail_e = last_e * _TAIL_RATIO ** np.arange(1, count + 1)
        tail_g = last_g * (tail_e / last_e) ** -_TAIL_EXPONENT
        ends = np.concatenate([split_e, [last_e], tail_e])
        values = np.concatenate([split_g, [last_g], tail_g])
        lower, upper = ends[:-1], ends[1:]
        lower_g, upper_g = values[:-1], values[1:]
        exponent = np.concatenate([table_p[owner], np.full(count, -_TAIL_EXPONENT)])
        x, w = np.polynomial.legendre.leggauss(_GAUSS_ORDER)
        half = (upper - lower) / 2
        nodes = (lower + half)[:, None] + half[:, None] * x[None, :]
        return _Segments(
            lower=lower,
            upper=upper,
            lower_density=lower_g,
            upper_density=upper_g,
            exponent=exponent,
            nodes=nodes,
            weights=half[:, None] * w[None, :],
            node_density=lower_g[:, None]
            * np.exp(exponent[:, None] * np.log(nodes / lower[:, None])),
            far_start=float(tail_e[-1]),
        )

    def density(self, omega: Float[np.ndarray, " n"]) -> Float[np.ndarray, " n"]:
        """Return the continuum density ``df/dE`` at photon energies.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree.

        Returns
        -------
        numpy.ndarray
            ``g``, per hartree: zero at and below the threshold (where it steps),
            the power-law interpolant inside the table, the ``E^-3.5`` tail beyond.
        """
        density, _ = self._density_and_slope(np.atleast_1d(np.asarray(omega, float)))
        return density

    def _density_and_slope(self, omega: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return ``g`` and ``dg/dE``, from the segment that holds each energy.

        At a tabulated energy the segment above it is used.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree.

        Returns
        -------
        tuple of numpy.ndarray
            The density (per hartree) and its slope (per hartree squared); zero at
            and below the threshold.
        """
        seg = self._segments
        above = omega > self.threshold
        index = np.searchsorted(seg.lower, omega, side="right") - 1
        index = np.clip(index, 0, len(seg.lower) - 1)
        p = np.where(omega > seg.far_start, -_TAIL_EXPONENT, seg.exponent[index])
        with np.errstate(divide="ignore", invalid="ignore"):
            g = seg.lower_density[index] * np.exp(p * np.log(omega / seg.lower[index]))
            slope = p * g / omega
        return np.where(above, g, 0.0), np.where(above, slope, 0.0)

    def sum_rule(self, k: float) -> float:
        """Return the dipole sum ``S(k)``, in closed form.

        Parameters
        ----------
        k : float
            The order; the integral converges for ``k < 2.5`` with the ``E^-3.5`` tail.

        Returns
        -------
        float
            ``sum_i f_i E_i^k + int g(E) E^k dE``, atomic units.
        """
        energies = np.asarray(self.continuum_energies, dtype=float)
        density = np.asarray(self.continuum_density, dtype=float)
        lower = energies[:-1]
        span = np.log(energies[1:] / lower)
        q = np.log(density[1:] / density[:-1]) / span + k + 1
        # int_a^b g_a (E/a)^p E^k dE = g_a a^(k+1) ln(b/a) phi((p+k+1) ln(b/a)).
        inside = np.sum(density[:-1] * lower ** (k + 1) * span * _phi(q * span))
        tail = density[-1] * energies[-1] ** (k + 1) / (_TAIL_EXPONENT - k - 1)
        lines = np.sum(self.line_strengths * self.line_energies**k)
        return float(lines + inside + tail)

    def _near_pairs(self, omega: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return the (frequency, segment) pairs closer than one segment width.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree, ascending.

        Returns
        -------
        tuple of numpy.ndarray
            Indices into ``omega`` and into the segments.
        """
        seg = self._segments
        width = seg.upper - seg.lower
        first = np.searchsorted(omega, seg.lower - width, side="left")
        last = np.searchsorted(omega, seg.upper + width, side="right")
        counts = last - first
        segment = np.repeat(np.arange(len(seg.lower)), counts)
        offsets = np.arange(int(np.sum(counts))) - np.repeat(
            np.cumsum(counts) - counts, counts
        )
        return np.repeat(first, counts) + offsets, segment

    def _continuum_real(self, omega: np.ndarray, *, derivative: bool) -> np.ndarray:
        """Return the continuum's principal-value integral, or its omega derivative.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree, ascending and non-negative.
        derivative : bool
            Return ``d/d omega`` of the integral instead of the integral.

        Returns
        -------
        numpy.ndarray
            ``P int g(E) / (E^2 - omega^2) dE``, or its derivative, atomic units.
        """
        seg = self._segments
        near_f, near_s = self._near_pairs(omega)
        near = np.zeros((len(omega), len(seg.lower)), dtype=bool)
        near[near_f, near_s] = True
        weighted = (seg.weights * seg.node_density)[None]
        e2 = (seg.nodes**2)[None]
        result = np.empty_like(omega)
        with np.errstate(divide="ignore", invalid="ignore"):
            for start in range(0, len(omega), _CHUNK):
                w = omega[start : start + _CHUNK, None, None]
                inverse = 1.0 / (e2 - w * w)
                term = weighted * inverse
                if derivative:
                    term = term * (2 * w * inverse)
                term = np.where(near[start : start + _CHUNK, :, None], 0.0, term)
                result[start : start + _CHUNK] = term.sum(axis=(1, 2))
        result += self._near_terms(omega, near_f, near_s, derivative=derivative)
        result += self._far_tail(omega, derivative=derivative)
        return result

    def _near_terms(
        self,
        omega: np.ndarray,
        frequency: np.ndarray,
        segment: np.ndarray,
        *,
        derivative: bool,
    ) -> np.ndarray:
        r"""Return the near segments' contributions, with the pole term taken out.

        With :math:`1/(E^2-\omega^2) = [1/(E-\omega) - 1/(E+\omega)]/2\omega`, the
        singular part is :math:`\mathrm{P}\!\int_a^b g/(E-\omega) = \int_a^b
        [g(E)-g_s(\omega)]/(E-\omega) + g_s(\omega)\ln|(b-\omega)/(a-\omega)|`, with
        :math:`g_s` the segment's power law continued to :math:`\omega`. Its derivative,
        by parts, is :math:`g(a)/(a-\omega) - g(b)/(b-\omega) + \mathrm{P}\!\int_a^b
        g'/(E-\omega)`, taken out the same way. A logarithm or an end term at an end
        equal to :math:`\omega` is dropped, and so is an end term at an end shared
        with another near segment: across a continuous end the neighbouring segment
        carries the same term with the opposite sign.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree.
        frequency, segment : numpy.ndarray
            The near pairs.
        derivative : bool
            Return the derivative's contributions instead.

        Returns
        -------
        numpy.ndarray
            The contributions summed per frequency.
        """
        seg = self._segments
        w = omega[frequency]
        a, b = seg.lower[segment], seg.upper[segment]
        ga, gb = seg.lower_density[segment], seg.upper_density[segment]
        p = seg.exponent[segment]
        nodes, weights = seg.nodes[segment], seg.weights[segment]
        g = seg.node_density[segment]
        with np.errstate(divide="ignore", invalid="ignore"):
            g_w = np.where(
                w == a, ga, np.where(w == b, gb, ga * np.exp(p * np.log(w / a)))
            )
            span = np.where(b == w, 0.0, np.log(np.abs(b - w))) - np.where(
                a == w, 0.0, np.log(np.abs(a - w))
            )
            offset = nodes - w[:, None]
            at_node = offset == 0
            plus = nodes + w[:, None]
            if derivative:
                slope_w = p * g_w / w
                curvature_w = p * (p - 1) * g_w / w**2
                slope = p[:, None] * g / nodes
                ratio = np.where(
                    at_node, curvature_w[:, None], (slope - slope_w[:, None]) / offset
                )
                # An end shared with a neighbouring near segment carries the same
                # term with the opposite sign there (the density is continuous):
                # both are left out, so that nothing large cancels next to a knot.
                key = frequency * len(seg.lower) + segment
                shared_low = (segment > 0) & np.isin(key - 1, key)
                shared_high = (segment < len(seg.lower) - 1) & np.isin(key + 1, key)
                ends = np.where((a == w) | shared_low, 0.0, ga / (a - w)) - np.where(
                    (b == w) | shared_high, 0.0, gb / (b - w)
                )
                singular = ends + (weights * ratio).sum(axis=1) + slope_w * span
                regular = -(weights * g / plus**2).sum(axis=1)
                value_singular = (
                    weights
                    * np.where(at_node, slope_w[:, None], (g - g_w[:, None]) / offset)
                ).sum(axis=1) + g_w * span
                value_regular = (weights * g / plus).sum(axis=1)
                value = (value_singular - value_regular) / (2 * w)
                contribution = -value / w + (singular - regular) / (2 * w)
            else:
                ratio = np.where(
                    at_node, (p * g_w / w)[:, None], (g - g_w[:, None]) / offset
                )
                singular = (weights * ratio).sum(axis=1) + g_w * span
                regular = (weights * g / plus).sum(axis=1)
                contribution = (singular - regular) / (2 * w)
        return np.bincount(frequency, weights=contribution, minlength=len(omega))

    def _far_tail(self, omega: np.ndarray, *, derivative: bool) -> np.ndarray:
        r"""Return the tail beyond the last tail segment, in closed form.

        :math:`\int_X^\infty g_X (E/X)^{-7/2}/(E^2-\omega^2)\,\mathrm{d}E =
        g_X X^{-1} \sum_m (\omega/X)^{2m}/(2m + 9/2)`, to three terms, which is
        exact to 1e-16 of the whole for photon energies below the last tabulated
        energy times 1000.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree.
        derivative : bool
            Return ``d/d omega`` instead.

        Returns
        -------
        numpy.ndarray
            The remainder, atomic units.
        """
        seg = self._segments
        x = seg.far_start
        g_x = float(seg.upper_density[-1])
        u = (omega / x) ** 2
        if derivative:
            return g_x / x * (2 * omega / x**2) * (1 / 6.5 + 2 * u / 8.5)
        return g_x / x * (1 / 4.5 + u / 6.5 + u**2 / 8.5)

    def _on_finite(self, omega: np.ndarray, *, derivative: bool) -> np.ndarray:
        """Return the continuum's real part (or its derivative), NaN where omega is.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree; NaN passes through.
        derivative : bool
            Return ``d/d omega`` instead.

        Returns
        -------
        numpy.ndarray
            The principal-value integral, atomic units.

        Raises
        ------
        ArgumentError
            If an energy is negative or infinite.
        """
        if np.any((omega < 0) | np.isinf(omega)):
            msg = f"{self.name}: photon energies must be finite and not negative"
            raise ArgumentError(msg)
        result = np.full(len(omega), np.nan)
        given = np.flatnonzero(~np.isnan(omega))
        order = given[np.argsort(omega[given], kind="stable")]
        result[order] = self._continuum_real(omega[order], derivative=derivative)
        return result

    def _singular(self, omega: np.ndarray) -> np.ndarray:
        """Return where a photon energy equals a line or the threshold exactly.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree.

        Returns
        -------
        numpy.ndarray
            True at a pole or at the step.
        """
        return np.isin(omega, self.line_energies) | (omega == self.threshold)

    def complex_polarizability_au(
        self, omega: Float[np.ndarray, " n"]
    ) -> tuple[Float[np.ndarray, " n"], Float[np.ndarray, " n"]]:
        """Return the real and imaginary parts of the polarizability.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree, non-negative; exactly at a discrete line or at
            the threshold both parts are NaN.

        Returns
        -------
        tuple of numpy.ndarray
            ``Re alpha`` and ``Im alpha``, atomic units.
        """
        omega = np.atleast_1d(np.asarray(omega, dtype=float))
        real = self._on_finite(omega, derivative=False)
        with np.errstate(divide="ignore", invalid="ignore"):
            lines = np.sum(
                self.line_strengths[:, None]
                / (self.line_energies[:, None] ** 2 - omega[None, :] ** 2),
                axis=0,
            )
        real = real + lines
        g, _ = self._density_and_slope(omega)
        with np.errstate(divide="ignore", invalid="ignore"):
            imaginary = np.where(g > 0, np.pi / (2 * omega) * g, 0.0)
        singular = self._singular(omega) | np.isnan(omega)
        return np.where(singular, np.nan, real), np.where(singular, np.nan, imaginary)

    def dcomplex_polarizability_domega_au(
        self, omega: Float[np.ndarray, " n"], *, knot_eta: float
    ) -> tuple[Float[np.ndarray, " n"], Float[np.ndarray, " n"]]:
        r"""Return the frequency derivative of both parts, analytically.

        Within a relative distance ``knot_eta`` of a tabulated energy above the
        threshold (a knot, where the slope of the density jumps and the derivative of
        the real part diverges logarithmically) the mean of the derivatives at
        relative distances :math:`\pm\eta` is returned (OEP 10, section 4.4).

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree, non-negative; exactly at a line or at the
            threshold both parts are NaN.
        knot_eta : float
            The relative distance from a knot within which the two sides' mean is
            returned, positive.

        Returns
        -------
        tuple of numpy.ndarray
            ``d Re alpha / d omega`` and ``d Im alpha / d omega``, atomic units
            (hartree^-1 times those of alpha).

        Raises
        ------
        ArgumentError
            If ``knot_eta`` is not positive and finite.
        """
        if not (np.isfinite(knot_eta) and knot_eta > 0):
            msg = f"{self.name}: knot_eta must be positive and finite"
            raise ArgumentError(msg)
        omega = np.atleast_1d(np.asarray(omega, dtype=float))
        knots = np.asarray(self.continuum_energies[1:], dtype=float)
        index = np.clip(np.searchsorted(knots, omega), 1, len(knots) - 1)
        nearest = np.where(
            np.abs(knots[index - 1] - omega) < np.abs(knots[index] - omega),
            knots[index - 1],
            knots[index],
        )
        close = np.abs(omega - nearest) <= knot_eta * nearest
        below = np.where(close, nearest * (1 - knot_eta), omega)
        above = np.where(close, nearest * (1 + knot_eta), omega)
        real, imaginary = self._derivative(below)
        if np.any(close):
            real_above, imag_above = self._derivative(above[close])
            real[close] = (real[close] + real_above) / 2
            imaginary[close] = (imaginary[close] + imag_above) / 2
        singular = self._singular(omega)
        return np.where(singular, np.nan, real), np.where(singular, np.nan, imaginary)

    def _derivative(self, omega: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return the derivative of both parts, pointwise.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree.

        Returns
        -------
        tuple of numpy.ndarray
            ``d Re alpha / d omega`` and ``d Im alpha / d omega``, atomic units.
        """
        real = self._on_finite(omega, derivative=True)
        with np.errstate(divide="ignore", invalid="ignore"):
            real = real + np.sum(
                2
                * omega[None, :]
                * self.line_strengths[:, None]
                / (self.line_energies[:, None] ** 2 - omega[None, :] ** 2) ** 2,
                axis=0,
            )
            g, slope = self._density_and_slope(omega)
            imaginary = np.where(g > 0, np.pi / 2 * (slope / omega - g / omega**2), 0.0)
        return real, imaginary

    # ---- OEP 10, phase 2: the response to a relative change of the table ----------

    @functools.cached_property
    def _segment_owner(self) -> tuple[np.ndarray, np.ndarray]:
        """Return each segment's tabulated interval and its log-width.

        Returns
        -------
        tuple of numpy.ndarray
            The index ``i`` of the tabulated interval ``[E_i, E_i+1]`` that holds the
            segment (-1 for a tail segment, beyond the last tabulated energy), and
            ``ln(E_i+1 / E_i)`` (1 for a tail segment).
        """
        seg = self._segments
        energies = np.asarray(self.continuum_energies, dtype=float)
        middle = np.sqrt(seg.lower * seg.upper)
        owner = np.searchsorted(energies, middle) - 1
        owner = np.where(middle > energies[-1], -1, owner)
        safe = np.clip(owner, 0, len(energies) - 2)
        span = np.where(owner < 0, 1.0, np.log(energies[safe + 1] / energies[safe]))
        return owner, span

    def _relative_change(
        self, energy: np.ndarray, owner: np.ndarray, weights: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray]:
        """Return a relative change of the table, interpolated, and its slope.

        Parameters
        ----------
        energy : numpy.ndarray
            Energies, hartree (any shape ``s``).
        owner : numpy.ndarray
            The tabulated interval each energy is taken on (the shape of ``energy``;
            -1 beyond the last tabulated energy), continued linearly in ``ln E``
            outside it.
        weights : numpy.ndarray
            The relative changes at the tabulated energies (table x perturbations).

        Returns
        -------
        tuple of numpy.ndarray
            ``epsilon`` and ``d epsilon / dE`` (shape ``s`` x perturbations): linear
            in ``ln E`` between two tabulated energies, constant beyond the last.
        """
        energies = np.asarray(self.continuum_energies, dtype=float)
        safe = np.clip(owner, 0, len(energies) - 2)
        low, high = energies[safe], energies[safe + 1]
        span = np.log(high / low)
        t = np.log(energy / low) / span
        tail = (owner < 0)[..., None]
        w_low, w_high = weights[safe], weights[safe + 1]
        epsilon = np.where(
            tail, weights[-1], w_low * (1 - t)[..., None] + w_high * t[..., None]
        )
        slope = np.where(tail, 0.0, (w_high - w_low) / (span * energy)[..., None])
        return epsilon, slope

    def continuum_response_au(
        self,
        omega: Float[np.ndarray, " n"],
        weights: Float[np.ndarray, "table m"],
        orders: tuple[float, ...] = (-2.0,),
    ) -> tuple[Complex[np.ndarray, "n m"], Float[np.ndarray, "k m"]]:
        r"""Return the response of the polarizability to relative changes of the table.

        A change :math:`\epsilon_i` of the tabulated density :math:`g_i`, relative, at
        each tabulated energy, interpolated linearly in :math:`\ln E` as the density
        itself is (a power law on a segment times a linear function of
        :math:`\ln E`), and constant beyond the last tabulated energy, changes the
        polarizability by :math:`\delta\alpha = \alpha[g\,\epsilon]` to first order.
        This returns that derivative for several changes at once, evaluated by the
        same segments and rule as :meth:`complex_polarizability_au`, with the pole
        term of :math:`g\epsilon` taken out next to the frequency (OEP 10, section
        4.3). It is exact to first order in :math:`\epsilon`: the response of the
        log-log interpolant to a relative change of its nodes.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree, positive and finite; NaN passes through.
        weights : numpy.ndarray
            Relative changes at the tabulated energies, one column per change (the
            rows in the order of :attr:`continuum_energies`).
        orders : tuple of float, optional
            The dipole sums ``S(k)`` whose response is returned, ``k < 2.5``;
            ``S(-2)`` by default.

        Returns
        -------
        tuple of numpy.ndarray
            The complex response of the polarizability (frequencies x changes, atomic
            units; NaN at the threshold, where the density steps, and where ``omega``
            is NaN), and the response of each ``S(k)`` (orders x changes).

        Raises
        ------
        ArgumentError
            If ``weights`` does not have one row per tabulated energy, or an energy
            is not positive and finite.
        """
        weights = np.asarray(weights, dtype=float)
        energies = np.asarray(self.continuum_energies, dtype=float)
        if weights.ndim != 2 or weights.shape[0] != len(energies):
            msg = f"{self.name}: weights need one row per tabulated energy"
            raise ArgumentError(msg)
        omega = np.atleast_1d(np.asarray(omega, dtype=float))
        if np.any((omega <= 0) | np.isinf(omega)):
            msg = f"{self.name}: photon energies must be positive and finite"
            raise ArgumentError(msg)
        seg = self._segments
        owner, _ = self._segment_owner
        node_owner = np.broadcast_to(owner[:, None], seg.nodes.shape)
        node_change, _ = self._relative_change(seg.nodes, node_owner, weights)
        weighted = (seg.weights * seg.node_density)[..., None] * node_change
        # S(k): the rule is exact to rounding on every segment (no pole), and the
        # closed-form remainder beyond the last tail segment changes with the last row.
        far_x = seg.far_start
        g_x = float(seg.upper_density[-1])
        moment = np.array(
            [
                np.einsum("skm,sk->m", weighted, seg.nodes ** float(k))
                + weights[-1] * (g_x * far_x ** (k + 1) / (_TAIL_EXPONENT - 1 - k))
                for k in orders
            ]
        ).reshape(len(orders), weights.shape[1])
        result = np.full((len(omega), weights.shape[1]), np.nan, dtype=complex)
        given = np.flatnonzero(~np.isnan(omega))
        order = given[np.argsort(omega[given], kind="stable")]
        w_sorted = omega[order]
        real = self._response_real(w_sorted, weighted.reshape(-1, weights.shape[1]))
        real += self._response_near(w_sorted, weights)
        u = (w_sorted / far_x) ** 2
        real += (g_x / far_x * (1 / 4.5 + u / 6.5 + u**2 / 8.5))[:, None] * weights[-1]
        # The imaginary part is local: pi g(omega) epsilon(omega) / (2 omega).
        g, _ = self._density_and_slope(w_sorted)
        at = np.clip(np.searchsorted(energies, w_sorted, side="right") - 1, 0, None)
        at_owner = np.where(at >= len(energies) - 1, -1, at)
        change, _ = self._relative_change(w_sorted, at_owner, weights)
        imaginary = (np.pi * g / (2 * w_sorted))[:, None] * change
        step = (w_sorted == self.threshold)[:, None]
        result[order] = np.where(step, np.nan, real + 1j * imaginary)
        return result, moment

    def _response_real(self, omega: np.ndarray, weighted: np.ndarray) -> np.ndarray:
        """Return the far segments' part of the real response.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree, ascending.
        weighted : numpy.ndarray
            ``w g epsilon`` at every node (nodes x changes).

        Returns
        -------
        numpy.ndarray
            Frequencies x changes, atomic units.
        """
        seg = self._segments
        near_f, near_s = self._near_pairs(omega)
        near = np.zeros((len(omega), len(seg.lower)), dtype=bool)
        near[near_f, near_s] = True
        e2 = (seg.nodes**2).ravel()
        result = np.empty((len(omega), weighted.shape[1]))
        for start in range(0, len(omega), _CHUNK):
            w = omega[start : start + _CHUNK, None]
            kernel = 1.0 / (e2[None, :] - w * w)
            mask = np.repeat(near[start : start + _CHUNK], _GAUSS_ORDER, axis=1)
            kernel = np.where(mask, 0.0, kernel)
            result[start : start + _CHUNK] = kernel @ weighted
        return result

    def _response_near(self, omega: np.ndarray, weights: np.ndarray) -> np.ndarray:
        r"""Return the near segments' part of the real response, pole term taken out.

        As :meth:`_near_terms` for the density :math:`g\epsilon`, which is smooth on
        each segment: the subtracted value at :math:`\omega` is the segment's
        :math:`g\epsilon` continued there, and at a node equal to :math:`\omega` the
        limit is its slope.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree, ascending.
        weights : numpy.ndarray
            Relative changes at the tabulated energies (table x changes).

        Returns
        -------
        numpy.ndarray
            Frequencies x changes, atomic units.
        """
        seg = self._segments
        owner, _ = self._segment_owner
        frequency, segment = self._near_pairs(omega)
        w = omega[frequency]
        a, b = seg.lower[segment], seg.upper[segment]
        ga, gb = seg.lower_density[segment], seg.upper_density[segment]
        p = seg.exponent[segment]
        nodes, rule = seg.nodes[segment], seg.weights[segment]
        g = seg.node_density[segment]
        own = owner[segment]
        node_change, _ = self._relative_change(
            nodes, np.broadcast_to(own[:, None], nodes.shape), weights
        )
        change_w, slope_w = self._relative_change(w, own, weights)
        with np.errstate(divide="ignore", invalid="ignore"):
            g_w = np.where(
                w == a, ga, np.where(w == b, gb, ga * np.exp(p * np.log(w / a)))
            )
            span = np.where(b == w, 0.0, np.log(np.abs(b - w))) - np.where(
                a == w, 0.0, np.log(np.abs(a - w))
            )
            offset = nodes - w[:, None]
            at_node = (offset == 0)[..., None]
            ge = g[..., None] * node_change
            ge_w = (g_w[:, None] * change_w)[:, None, :]
            limit = ((p * g_w / w)[:, None] * change_w + g_w[:, None] * slope_w)[
                :, None, :
            ]
            ratio = np.where(at_node, limit, (ge - ge_w) / offset[..., None])
            singular = (
                np.einsum("pk,pkm->pm", rule, ratio) + ge_w[:, 0, :] * span[:, None]
            )
            regular = np.einsum("pk,pkm->pm", rule / (nodes + w[:, None]), ge)
            contribution = (singular - regular) / (2 * w)[:, None]
        result = np.zeros((len(omega), weights.shape[1]))
        np.add.at(result, frequency, contribution)
        return result


def constrained(
    distribution: OscillatorDistribution,
    region_max: float,
    target: tuple[float, float],
) -> tuple[OscillatorDistribution, float]:
    """Scale the continuum below an energy so that one dipole sum takes a target value.

    Typically the measured continuum near threshold is scaled, within its stated
    uncertainty, to the static polarizability ``S(-2)`` of an ab initio calculation, the
    simplest of Kumar and Meath's constrained distributions; the higher-energy data are
    left as they are, and the Thomas-Reiche-Kuhn sum ``S(0)`` is kept as a check.

    Parameters
    ----------
    distribution : OscillatorDistribution
        The measured distribution.
    region_max : float
        The continuum below this energy (hartree) is scaled.
    target : tuple of float
        ``(k, value)``: the sum ``S(k)`` to meet.

    Returns
    -------
    tuple
        The scaled distribution and the factor applied.

    Raises
    ------
    DataError
        If the target does not respond to scaling, or a secant step requires a
        non-positive or non-finite continuum scale. The local iteration is intended
        for adjustments within the measured uncertainty, not arbitrary targets.
    """
    k, value = target
    below = distribution.continuum_energies < region_max

    def scaled_by(factor: float) -> OscillatorDistribution:
        """Return the distribution with the region's continuum times ``factor``.

        Parameters
        ----------
        factor : float
            The scale.

        Returns
        -------
        OscillatorDistribution
            The scaled distribution.
        """
        return OscillatorDistribution(
            gas=distribution.gas,
            name=f"{distribution.name}, S({k:g}) constrained",
            line_energies=distribution.line_energies,
            line_strengths=distribution.line_strengths,
            continuum_energies=distribution.continuum_energies,
            continuum_density=distribution.continuum_density
            * np.where(below, factor, 1.0),
        )

    # S(k) is nearly linear in the factor (exactly, but for the log-log interpolation
    # across the split): a few secant steps meet the target to round-off.
    factors = [1.0, 1.01]
    residuals = [scaled_by(f).sum_rule(k) - value for f in factors]
    for _ in range(6):
        if abs(residuals[-1]) <= 1e-14 * abs(value) or factors[-1] == factors[-2]:
            break
        slope = (residuals[-1] - residuals[-2]) / (factors[-1] - factors[-2])
        if slope == 0:
            msg = "the constraint target does not respond to continuum scaling"
            raise DataError(msg)
        factor = factors[-1] - residuals[-1] / slope
        # Log-log interpolation requires a positive density at every sample (TC-736).
        if not np.isfinite(factor) or factor <= 0:
            msg = "the constraint iteration proposed an invalid continuum scale"
            raise DataError(msg)
        factors.append(factor)
        residuals.append(scaled_by(factors[-1]).sum_rule(k) - value)
    return scaled_by(factors[-1]), float(factors[-1])


def nist_resonance_lines(gas: Gas) -> list[tuple[float, float, str]]:
    """Return the ground-state J = 1 lines with oscillator strengths from the NIST file.

    Parameters
    ----------
    gas : Gas
        A noble gas with a ``data/external/nist_asd/<gas>_I_lines.tsv`` file.

    Returns
    -------
    list of tuple
        ``(energy in hartree, f, upper configuration)``, by increasing energy.
    """
    from optmat.gas.fitting import HARTREE_NM  # noqa: PLC0415 - it loads scipy.optimize

    path = DATA_DIRECTORY / "external" / "nist_asd" / f"{gas.value}_I_lines.tsv"
    lines = []
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            clean = {k: (v or "").strip('"[]+ ') for k, v in row.items() if k}
            if not clean.get("fik") or clean.get("J_k") != "1":
                continue
            if float(clean["Ei(cm-1)"] or "nan") != 0.0:
                continue
            wavelength = clean["ritz_wl_vac(nm)"] or clean["obs_wl_vac(nm)"]
            lines.append(
                (HARTREE_NM / float(wavelength), float(clean["fik"]), clean["conf_k"])
            )
    return sorted(lines)


def _rydberg_continuation(
    last: tuple[float, float], threshold: float, n_last: int, n_max: int
) -> list[tuple[float, float]]:
    """Continue a Rydberg series from its last listed member to ``n_max``.

    Parameters
    ----------
    last : tuple of float
        The last listed line's energy (hartree) and oscillator strength.
    threshold : float
        The series limit, hartree.
    n_last : int
        The last listed line's principal quantum number.
    n_max : int
        The last member to add.

    Returns
    -------
    list of tuple
        ``(energy, f)`` of the added members: constant quantum defect, ``f`` scaling as
        the inverse cube of the effective quantum number.
    """
    energy, strength = last
    n_star = 1.0 / np.sqrt(2.0 * (threshold - energy))
    n_eff = n_star + np.arange(1, n_max - n_last + 1)
    return list(
        zip(
            (threshold - 0.5 / n_eff**2).tolist(),
            (strength * (n_star / n_eff) ** 3).tolist(),
            strict=True,
        )
    )


@dataclass(frozen=True)
class ContinuumPart:
    """One source of the continuum, as the configuration names it.

    Attributes
    ----------
    energies_ev : numpy.ndarray
        Photon energies, eV, as the source gives them.
    density : numpy.ndarray
        ``df/dE`` there, per hartree.
    source : str
        The dataset key, or ``henke_1993/<element>`` for a scattering-factor file.
    measured : bool
        Whether it is a curated measurement (not the scattering factors).
    """

    energies_ev: np.ndarray
    density: np.ndarray
    source: str
    measured: bool


def _continuum_part(entry: Mapping[str, Any], gas: Gas) -> ContinuumPart:
    """Return one continuum source's energies and ``df/dE``.

    Parameters
    ----------
    entry : mapping
        ``{dataset = key}`` (a photoionisation cross section in Mb or a
        ``differential_oscillator_strength`` in 1/eV, photon energies in eV) or ``{henke
        = element}``, with optional ``min_ev`` and ``max_ev``, and ``exclude_rows``,
        rows of the dataset the model leaves out (the dataset is not changed).
    gas : Gas
        The species.

    Returns
    -------
    ContinuumPart
        Energies (eV) and densities (per hartree).

    Raises
    ------
    DataError
        If the dataset's quantity or units are not a continuum, or an excluded row is
        not in it.
    """
    low = float(entry.get("min_ev", 0.0))
    high = float(entry.get("max_ev", np.inf))
    if "henke" in entry:
        table = np.loadtxt(
            DATA_DIRECTORY / "external" / "henke" / f"{entry['henke']}.nff", skiprows=1
        )
        energy_ev, f2 = table[:, 0], table[:, 2]
        # Im alpha = f2 / omega^2 = pi g / (2 omega).
        density = 2.0 * f2 / (np.pi * energy_ev / EV_PER_HARTREE)
        source, measured = f"henke_1993/{entry['henke']}", False
        keep = np.ones(len(energy_ev), dtype=bool)
    else:
        dataset = _catalogue.by_key(gas)[str(entry["dataset"])]
        if dataset.abscissa_unit != "eV":
            msg = f"{dataset.key}: a continuum needs photon energies in eV"
            raise DataError(msg)
        energy_ev = dataset.abscissa_values()
        values = dataset.scaled_values()
        if dataset.quantity == "photoionization_cross_section" and dataset.unit == "Mb":
            per_ev = values / MB_PER_INVERSE_EV
        elif (
            dataset.quantity == "differential_oscillator_strength"
            and dataset.unit == "1/eV"
        ):
            per_ev = values
        else:
            msg = f"{dataset.key}: not a continuum in Mb or 1/eV"
            raise DataError(msg)
        density = per_ev * EV_PER_HARTREE
        excluded = [str(r) for r in entry.get("exclude_rows", ())]
        missing = sorted(set(excluded) - set(dataset.rows))
        if missing:
            msg = f"{dataset.key}: no rows {missing} to exclude"
            raise DataError(msg)
        keep = ~np.isin(np.array(dataset.rows), excluded)
        source, measured = dataset.key, True
    keep &= (energy_ev >= low) & (energy_ev <= high)
    return ContinuumPart(energy_ev[keep], density[keep], source, measured)


@dataclass(frozen=True)
class ComplexModel:
    """A constrained oscillator-strength distribution as a complex-index model.

    It has no qualified intervals: between the first line and the threshold its
    imaginary part is zero, where the registry entry ``euv/<gas>``
    (:mod:`optmat.gas.models.euv`) returns NaN.

    Attributes
    ----------
    gas : Gas
        The species.
    name : str
        ``euv/<gas>``.
    distribution : OscillatorDistribution
        The constrained distribution.
    chi0_au : float
        The magnetic susceptibility added to the electric polarizability.
    factor : float
        The scale applied to the measured continuum by the constraint.
    """

    gas: Gas
    name: str
    distribution: OscillatorDistribution = field(repr=False)
    chi0_au: float = 0.0
    factor: float = 1.0

    def polarizability_au(
        self, omega: Float[np.ndarray, " n"]
    ) -> Complex[np.ndarray, " n"]:
        """Return the complex refractive polarizability, atomic units.

        Parameters
        ----------
        omega : numpy.ndarray
            Photon energies, hartree.

        Returns
        -------
        numpy.ndarray
            ``Re alpha + chi_0 + i Im alpha`` (complex).
        """
        real, imaginary = self.distribution.complex_polarizability_au(omega)
        return (real + self.chi0_au) + 1j * imaginary

    def refractive_index(
        self,
        wavelength: Float[np.ndarray, "*shape"] | float,
        state: State = ONE_ATM_0C,
    ) -> Complex[np.ndarray, "*shape"]:
        """Return the complex refractive index at a state (Lorentz-Lorenz).

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m.
        state : State, optional
            Pressure and temperature; 0 degrees C and 1 atm by default.

        Returns
        -------
        numpy.ndarray
            ``n`` (complex; ``Im n > 0`` is absorption), the shape of ``wavelength``.
        """
        shape = np.shape(wavelength)
        flat = np.atleast_1d(np.asarray(wavelength, dtype=float)).ravel()
        omega = 2 * np.pi * C / flat / AU_ANGULAR_FREQUENCY
        alpha = self.polarizability_au(omega) * AU_POLARIZABILITY
        y = number_density(self.gas, state) * alpha / (3 * EPS0)
        return np.sqrt(1 + 3 * y / (1 - y)).reshape(shape)


@dataclass(frozen=True)
class Line:
    """A pole of a distribution, as the configuration builds it.

    Attributes
    ----------
    energy_ev : float
        Its energy, eV, as its source gives it (computed for a continued member).
    strength : float
        Its oscillator strength.
    kind : str
        ``measured`` (a listed line), ``continued`` (a member of a series continued
        beyond the listed ones), ``pseudo`` (one pole standing for the unlisted
        members, not a line position) or ``resonance`` (a resonance term above the
        threshold: an excess strength with no width and no absorption).
    source : str
        The dataset key, or the file it comes from.
    strength_sigma : float
        The standard uncertainty of the strength where its source states one (for a
        NIST line the limit of its accuracy grade, read as a standard uncertainty;
        for the pseudo-line the stated uncertainty of the discrete total), else NaN.
    energy_sigma_ev : float
        The standard uncertainty of the position, eV, where one is stated (NIST's
        uncertainty of the Ritz wavelength, or the printed resolution the
        configuration gives for a table), else NaN.
    grade : str
        NIST's accuracy grade of the strength, or empty.
    """

    energy_ev: float
    strength: float
    kind: str
    source: str
    strength_sigma: float = math.nan
    energy_sigma_ev: float = math.nan
    grade: str = ""


@dataclass(frozen=True)
class ThresholdValue:
    """An ionisation limit, from the curated energies.

    Attributes
    ----------
    label : str
        Which limit.
    energy_ev : float
        Its energy above the ground level of the atom, eV.
    sigma_ev : float
        Its standard uncertainty where every input states one, else NaN.
    sources : tuple of str
        The datasets it is computed from.
    """

    label: str
    energy_ev: float
    sigma_ev: float
    sources: tuple[str, ...]


@dataclass(frozen=True)
class Construction:
    """Everything a gas's EUV configuration builds, before it becomes a model.

    Attributes
    ----------
    gas : Gas
        The species.
    config : Mapping
        The configuration file, parsed.
    distribution : OscillatorDistribution
        The constrained distribution.
    factor : float
        The constraint's factor.
    chi0_au : float
        The magnetic susceptibility, atomic units.
    lines : tuple of Line
        Every pole, by energy, the same order as the distribution's lines.
    thresholds : tuple of ThresholdValue
        The ionisation limits; the first is where the continuum starts.
    continuum_energies_ev : numpy.ndarray
        The continuum's tabulated energies, eV, the threshold first.
    continuum_sources : tuple of str
        The source of each tabulated energy.
    last_measured_ev : float
        The last energy of the measured continuum, eV.
    """

    gas: Gas
    config: Mapping[str, Any] = field(repr=False)
    distribution: OscillatorDistribution = field(repr=False)
    factor: float
    chi0_au: float
    lines: tuple[Line, ...] = field(repr=False)
    thresholds: tuple[ThresholdValue, ...]
    continuum_energies_ev: np.ndarray = field(repr=False)
    continuum_sources: tuple[str, ...] = field(repr=False)
    last_measured_ev: float


def _sigma(dataset_key: str) -> tuple[float, float]:
    """Return a one-value dataset's value and standard uncertainty.

    Parameters
    ----------
    dataset_key : str
        The dataset.

    Returns
    -------
    tuple of float
        The value in the dataset's unit, and its standard uncertainty (NaN where none
        is stated).
    """
    dataset = _catalogue.dataset(dataset_key)
    return float(dataset.scaled_values()[0]), float(dataset.standard_uncertainty()[0])


def _threshold(entry: Mapping[str, Any]) -> ThresholdValue:
    """Return an ionisation limit the configuration names.

    Parameters
    ----------
    entry : mapping
        ``label`` and ``dataset`` (a first ionisation energy in eV), with ``level``
        (an ion level in cm^-1 above the ion's ground level, added) or
        ``hydrogenic_ion`` and ``n`` (a level of a one-electron ion from its ionisation
        energy, ``E_ion (1 - 1/n^2)``, added; ``n = 0`` for the bare nucleus, the
        whole ``E_ion``).

    Returns
    -------
    ThresholdValue
        The limit.
    """
    energy, sigma = _sigma(str(entry["dataset"]))
    sources = [str(entry["dataset"])]
    variance = sigma**2
    if "level" in entry:
        level, level_sigma = _sigma(str(entry["level"]))
        energy += level * _EV_PER_INVERSE_CM
        variance += (level_sigma * _EV_PER_INVERSE_CM) ** 2
        sources.append(str(entry["level"]))
    if "hydrogenic_ion" in entry:
        ion, ion_sigma = _sigma(str(entry["hydrogenic_ion"]))
        n = int(entry["n"])
        fraction = 1.0 if n == 0 else 1.0 - 1.0 / n**2
        energy += ion * fraction
        variance += (ion_sigma * fraction) ** 2
        sources.append(str(entry["hydrogenic_ion"]))
    return ThresholdValue(
        str(entry["label"]), energy, math.sqrt(variance), tuple(sources)
    )


def nist_line_accuracy(gas: Gas) -> dict[float, tuple[str, float]]:
    """Return the accuracy grade and relative wavelength uncertainty of each line.

    Parameters
    ----------
    gas : Gas
        A noble gas with a ``data/external/nist_asd/<gas>_I_lines.tsv`` file.

    Returns
    -------
    dict
        For each line :func:`nist_resonance_lines` returns, keyed by its energy in
        hartree: NIST's accuracy grade of the oscillator strength (``Acc``, as
        printed) and the uncertainty of the Ritz wavelength over the wavelength
        (``unc_ritz_wl``; NaN where none is given).
    """
    from optmat.gas.fitting import HARTREE_NM  # noqa: PLC0415 - it loads scipy.optimize

    path = DATA_DIRECTORY / "external" / "nist_asd" / f"{gas.value}_I_lines.tsv"
    accuracy = {}
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            clean = {k: (v or "").strip('"[]+ ') for k, v in row.items() if k}
            if not clean.get("fik") or clean.get("J_k") != "1":
                continue
            if float(clean["Ei(cm-1)"] or "nan") != 0.0:
                continue
            ritz = clean["ritz_wl_vac(nm)"]
            wavelength = ritz or clean["obs_wl_vac(nm)"]
            sigma = clean["unc_ritz_wl"] if ritz else ""
            accuracy[HARTREE_NM / float(wavelength)] = (
                (row.get("Acc") or "").strip('" '),
                float(sigma or "nan") / float(wavelength),
            )
    return accuracy


def _lines(
    config: Mapping[str, Any],
    gas: Gas,
    threshold_ev: float,
    uncertainty: Mapping[str, Any] | None = None,
) -> list[Line]:
    """Return the discrete lines a configuration names, below the threshold.

    Parameters
    ----------
    config : mapping
        The ``[lines]`` table: ``dataset`` (oscillator strengths against photon
        energies in eV) or, without it, the NIST lines; either optionally with ``total``
        (a dataset whose value is the summed strength to the ionisation limit) and
        ``pseudo_line_ev`` (where the unlisted remainder is placed), or
        ``rydberg_to_n`` and ``last_listed_n`` (the series continued to the
        threshold).
    gas : Gas
        The species.
    threshold_ev : float
        The series limit, eV.
    uncertainty : mapping, optional
        The ``[uncertainty]`` table: ``line_grades`` (the limit of each NIST accuracy
        grade, relative, read as a standard uncertainty) and
        ``line_position_sigma_ev`` (a table's printed resolution).

    Returns
    -------
    list of Line
        By increasing energy.
    """
    by_key = _catalogue.by_key(gas)
    accuracy = uncertainty or {}
    if "dataset" in config:
        listed = by_key[str(config["dataset"])]
        sigmas = listed.standard_uncertainty()
        # A table's line positions carry its printed resolution (OEP 10, section 4.3).
        position = float(accuracy.get("line_position_sigma_ev", math.nan))
        lines = [
            Line(float(e), float(f), "measured", listed.key, float(s), position)
            for e, f, s in zip(
                listed.abscissa_values(), listed.scaled_values(), sigmas, strict=True
            )
        ]
    else:
        grades = accuracy.get("line_grades", {})
        graded = nist_line_accuracy(gas)
        lines = []
        for e, f, _ in nist_resonance_lines(gas):
            grade, wavelength_sigma = graded[e]
            energy_ev = e * EV_PER_HARTREE
            lines.append(
                Line(
                    energy_ev,
                    f,
                    "measured",
                    f"nist_asd_2026 ({gas.value} I lines)",
                    f * float(grades[grade]) if grade in grades else math.nan,
                    energy_ev * wavelength_sigma,
                    grade,
                )
            )
    lines.sort(key=lambda line: line.energy_ev)
    if "total" in config:
        total = by_key[str(config["total"])]
        remainder = float(total.scaled_values()[0]) - sum(x.strength for x in lines)
        if remainder > 0:
            lines.append(
                Line(
                    float(config["pseudo_line_ev"]),
                    remainder,
                    "pseudo",
                    total.key,
                    float(total.standard_uncertainty()[0]),
                )
            )
    if "rydberg_to_n" in config:
        last = lines[-1]
        added = _rydberg_continuation(
            (last.energy_ev / EV_PER_HARTREE, last.strength),
            threshold_ev / EV_PER_HARTREE,
            int(config["last_listed_n"]),
            int(config["rydberg_to_n"]),
        )
        lines += [
            Line(e * EV_PER_HARTREE, f, "continued", last.source) for e, f in added
        ]
    return sorted(lines, key=lambda line: line.energy_ev)


def _resonances(entries: list[Mapping[str, Any]], gas: Gas) -> list[Line]:
    """Return the resonance terms a configuration names.

    Parameters
    ----------
    entries : list of mapping
        ``[[resonances]]`` tables: ``dataset`` (excess oscillator strengths against
        photon energies in eV) and ``rows``.
    gas : Gas
        The species.

    Returns
    -------
    list of Line
        Poles of kind ``resonance``.

    Raises
    ------
    DataError
        If a row is not in its dataset.
    """
    terms = []
    for entry in entries:
        dataset = _catalogue.by_key(gas)[str(entry["dataset"])]
        rows = [str(r) for r in entry["rows"]]
        missing = sorted(set(rows) - set(dataset.rows))
        if missing:
            msg = f"{dataset.key}: no rows {missing}"
            raise DataError(msg)
        energies, values = dataset.abscissa_values(), dataset.scaled_values()
        sigmas = dataset.standard_uncertainty()
        for row in rows:
            i = dataset.rows.index(row)
            terms.append(
                Line(
                    float(energies[i]),
                    float(values[i]),
                    "resonance",
                    dataset.key,
                    float(sigmas[i]),
                )
            )
    return terms


@functools.cache
def construction(gas: Gas | str) -> Construction:
    """Build a gas's distribution and structure from ``data/gas/euv/<gas>.toml``.

    The continuum starts at the first configured threshold, a curated ionisation
    energy, with the density of the first tabulated row there; rows at or below it
    are dropped (OEP 10, section 4.4).

    Parameters
    ----------
    gas : Gas or str
        The species.

    Returns
    -------
    Construction
        The constrained distribution and what the registry entry needs besides.

    Raises
    ------
    DataError
        If the configuration is malformed or refers to missing data.
    """
    gas = as_gas(gas)
    path = GAS_DATA_DIRECTORY / "euv" / f"{gas.value}.toml"
    with path.open("rb") as handle:
        config = tomllib.load(handle)
    thresholds = tuple(_threshold(t) for t in config["thresholds"])
    onset = thresholds[0].energy_ev
    lines = _lines(config.get("lines", {}), gas, onset, config.get("uncertainty"))
    lines += _resonances(config.get("resonances", []), gas)
    lines.sort(key=lambda line: line.energy_ev)
    parts = [_continuum_part(entry, gas) for entry in config["continuum"]]
    energies = np.concatenate([p.energies_ev for p in parts])
    density = np.concatenate([p.density for p in parts])
    sources = np.concatenate([[p.source] * len(p.energies_ev) for p in parts])
    order = np.argsort(energies, kind="stable")
    energies, density, sources = energies[order], density[order], sources[order]
    keep = energies > onset
    if not np.any(keep) or energies[0] > onset + 2.0:
        msg = f"{gas.value}: the continuum must start within 2 eV of {onset} eV"
        raise DataError(msg)
    # The first tabulated density, carried to the curated threshold: the
    # autoionising region of a heavier noble gas is not tabulated, and neon's and
    # helium's first rows lie within 0.04 eV of it (OEP 10, section 4.4).
    energies_ev = np.concatenate([[onset], energies[keep]])
    density = np.concatenate([[density[0]], density[keep]])
    sources = (str(sources[0]), *(str(s) for s in sources[keep]))
    measured = [p.energies_ev[-1] for p in parts if p.measured]
    distribution = OscillatorDistribution(
        gas=gas,
        name=f"euv/{gas.value}",
        line_energies=np.array([x.energy_ev for x in lines]) / EV_PER_HARTREE,
        line_strengths=np.array([x.strength for x in lines]),
        continuum_energies=energies_ev / EV_PER_HARTREE,
        continuum_density=density,
    )
    constraint = config["constraint"]
    target_data = _catalogue.by_key(gas)[str(constraint["dataset"])]
    row = target_data.rows.index(str(constraint["row"]))
    target = float(target_data.scaled_values()[row])
    order_k = float(constraint.get("k", constraint["row"]))
    constrained_distribution, factor = constrained(
        distribution,
        float(constraint["region_max_ev"]) / EV_PER_HARTREE,
        (order_k, target),
    )
    return Construction(
        gas=gas,
        config=config,
        distribution=constrained_distribution,
        factor=factor,
        chi0_au=float(config.get("chi0_au", 0.0)),
        lines=tuple(lines),
        thresholds=thresholds,
        continuum_energies_ev=energies_ev,
        continuum_sources=sources,
        last_measured_ev=float(max(measured)),
    )


def euv_model(gas: Gas | str) -> ComplexModel:
    """Build a gas's complex-index model from ``data/gas/euv/<gas>.toml``.

    Parameters
    ----------
    gas : Gas or str
        The species.

    Returns
    -------
    ComplexModel
        The constrained distribution as a model.

    Raises
    ------
    DataError
        If the configuration is malformed or refers to missing data.
    """
    built = construction(gas)
    return ComplexModel(
        gas=built.gas,
        name=f"euv/{built.gas.value}",
        distribution=built.distribution,
        chi0_au=built.chi0_au,
        factor=built.factor,
    )
