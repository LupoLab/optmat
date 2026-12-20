# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""A radial Schrödinger solver for one electron in a local potential (OEP 12, phase 2).

Hartree atomic units throughout. The radial function :math:`P(r) = r R(r)` of angular
momentum :math:`l` and energy :math:`E` obeys

.. math:: P'' = f P, \qquad f(r) = 2[V(r) - E] + l(l+1)/r^2,

which is integrated with Numerov's method on a uniform grid :math:`r_i = i h`, started
at the origin from the regular series :math:`P = r^{l+1}(1 + c_1 r + c_2 r^2)` of a
potential that behaves as :math:`-Z/r + V_0` there.

- **The bound orbital** (convention C1 of OEP 12): the eigenvalue is bracketed by the
  number of nodes of the outward solution on the grid and bisected to rounding; the
  orbital is the outward solution joined to an inward one at the outer turning point,
  normalised, and positive at large :math:`r`.
- **The continuum** (C2, C3): the regular outward solution, positive at the origin, is
  matched at one radius :math:`r_m` beyond the short-range part of the potential, by
  its value and derivative, to the energy-normalised Coulomb functions of the residual
  charge, :math:`\sqrt{2/\pi k}\,[\cos\delta\, F_l + \sin\delta\, G_l]`, which gives
  the short-range phase shift :math:`\delta` (modulo :math:`2\pi`, with a positive
  amplitude) and the normalisation. At :math:`k = 0` the Coulomb functions are replaced
  by their limits :math:`\sqrt{2r}\,J_{2l+1}(\sqrt{8Zr})` and
  :math:`-\sqrt{2r}\,Y_{2l+1}(\sqrt{8Zr})`.
- **The radial dipoles** (C5): the length form :math:`\int P_{nl}\, r\, P_{\varepsilon
  l'}\, dr`, and the velocity form :math:`\int P_{\varepsilon l'}\,(P_{nl}' \mp \ldots)
  \, dr`, which for a local potential is :math:`-(\varepsilon + |E_{nl}|)` times the
  length form (V6 of OEP 12).

The Coulomb functions come from ``mpmath`` (a development dependency), their
derivatives from the recurrence of Abramowitz and Stegun 14.2.2, checked against
``mpmath``'s numerical derivative in the tests. Nothing here is imported by the
package: the generated tables are data files (``build.py``).
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field

import numpy as np

VERSION = 1
"""The solver's version, recorded in every table it writes; raised whenever a change can
move its output."""


# -- potentials --------------------------------------------------------------------


@dataclass(frozen=True)
class Potential:
    r"""A local potential :math:`V(r)`, atomic units, with its behaviour at the ends.

    Attributes
    ----------
    name : str
        A label.
    nuclear_charge : float
        :math:`Z` of :math:`V \to -Z/r` at the origin.
    residual_charge : float
        The charge seen at large :math:`r`, where :math:`V \to -Z_\infty/r`.
    constant : float
        :math:`V_0` of :math:`V = -Z/r + V_0 + O(r)` at the origin, hartree.
    function : callable
        :math:`V(r)` for an array of positive radii, hartree.
    short_range : callable
        :math:`V(r) + Z_\infty/r`, the part the Coulomb functions do not hold.
    """

    name: str
    nuclear_charge: float
    residual_charge: float
    constant: float
    function: Callable[[np.ndarray], np.ndarray] = field(repr=False)
    short_range: Callable[[np.ndarray], np.ndarray] = field(repr=False)

    def __call__(self, r: np.ndarray) -> np.ndarray:
        """Return :math:`V(r)`, hartree."""
        return self.function(r)


def coulomb(charge: float) -> Potential:
    """Return the bare Coulomb potential :math:`-Z/r` (hydrogen-like)."""
    return Potential(
        name=f"coulomb Z={charge}",
        nuclear_charge=charge,
        residual_charge=charge,
        constant=0.0,
        function=lambda r: -charge / r,
        short_range=np.zeros_like,
    )


def tong_lin(zc: float, a: Sequence[float], name: str = "tong_lin") -> Potential:
    r"""Return Tong and Lin's potential, their Eq. (4) (``tong_2005``).

    .. math:: V(r) = -[Z_c + a_1 e^{-a_2 r} + a_3 r e^{-a_4 r} + a_5 e^{-a_6 r}]/r.

    Parameters
    ----------
    zc : float
        :math:`Z_c`, the asymptotic charge.
    a : sequence of float
        :math:`a_1, \ldots, a_6`.
    name : str, optional
        A label.

    Returns
    -------
    Potential
        With :math:`Z = Z_c + a_1 + a_5` and
        :math:`V_0 = a_1 a_2 - a_3 + a_5 a_6` from the expansion at the origin.
    """
    a1, a2, a3, a4, a5, a6 = (float(x) for x in a)

    def short(r: np.ndarray) -> np.ndarray:
        return (
            -(a1 * np.exp(-a2 * r) + a3 * r * np.exp(-a4 * r) + a5 * np.exp(-a6 * r))
            / r
        )

    return Potential(
        name=name,
        nuclear_charge=zc + a1 + a5,
        residual_charge=zc,
        constant=a1 * a2 - a3 + a5 * a6,
        function=lambda r: -zc / r + short(r),
        short_range=short,
    )


def muller(
    a: float, b: float, c: float, nuclear: float, name: str = "muller"
) -> Potential:
    r"""Return Muller's potential for argon with the attractive sign (``muller_1999``).

    .. math:: V(r) = -[1 + A e^{-Br} + (Z - 1 - A) e^{-Cr}]/r,

    with :math:`Z - 1 = 17` for argon, as Higuet et al. print it (their Eq. (1)); Muller
    prints the bracket over :math:`r` without the leading minus sign (his Eq. (1)).

    Parameters
    ----------
    a, b, c : float
        :math:`A`, :math:`B` and :math:`C`.
    nuclear : float
        :math:`Z`, 18 for argon.
    name : str, optional
        A label.

    Returns
    -------
    Potential
        With :math:`V_0 = AB + (Z - 1 - A)C`.
    """
    rest = nuclear - 1 - a

    def short(r: np.ndarray) -> np.ndarray:
        return -(a * np.exp(-b * r) + rest * np.exp(-c * r)) / r

    return Potential(
        name=name,
        nuclear_charge=nuclear,
        residual_charge=1.0,
        constant=a * b + rest * c,
        function=lambda r: -1.0 / r + short(r),
        short_range=short,
    )


# -- the grid ----------------------------------------------------------------------


@dataclass(frozen=True)
class Grid:
    """A uniform radial grid and the matching radius.

    Attributes
    ----------
    step : float
        :math:`h`, bohr.
    extent : float
        The outer edge, bohr, where the bound orbital is set to zero.
    matching : float
        The radius at which the continuum is matched to Coulomb functions, bohr; at
        most ``extent - 3 step``.
    """

    step: float
    extent: float
    matching: float

    @property
    def radii(self) -> np.ndarray:
        """The grid, ``r_i = i h`` from 0 to the extent, bohr."""
        n = round(self.extent / self.step)
        return np.arange(n + 1) * self.step

    @property
    def match_index(self) -> int:
        """The index of the matching radius."""
        return round(self.matching / self.step)

    def record(self) -> dict[str, float]:
        """Return the grid as a record for a table's provenance."""
        return {"step": self.step, "extent": self.extent, "matching": self.matching}


def _series(
    potential: Potential,
    l: int,  # noqa: E741 - the physicists' l
    energy: np.ndarray | float,
    r: float,
) -> np.ndarray:
    """Return the regular solution's series at a small radius, leading coefficient 1."""
    z = potential.nuclear_charge
    c1 = -z / (l + 1)
    c2 = (-2 * z * c1 + 2 * (potential.constant - np.asarray(energy))) / (
        2 * (2 * l + 3)
    )
    return r ** (l + 1) * (1 + c1 * r + c2 * r**2)


def _second_derivative_at_origin(potential: Potential, l: int) -> float:  # noqa: E741
    """Return P''(0) of the regular solution with leading coefficient 1."""
    if l == 0:
        return -2 * potential.nuclear_charge
    return 2.0 if l == 1 else 0.0


# -- the bound orbital -------------------------------------------------------------


def _nodes(potential: Potential, l: int, energy: float, grid: Grid) -> int:  # noqa: E741
    """Return the number of nodes of the outward solution on the whole grid."""
    r = grid.radii
    h2 = grid.step**2 / 12
    f = 2 * (potential(r[1:]) - energy) + l * (l + 1) / r[1:] ** 2
    f = np.concatenate(([0.0], f)).tolist()
    y_prev = 0.0
    y = float(_series(potential, l, energy, grid.step))
    w_prev = -h2 * _second_derivative_at_origin(potential, l)
    w = (1 - h2 * f[1]) * y
    nodes = 0
    big = 1e200
    for i in range(1, len(f) - 1):
        w_next = 2 * w - w_prev + 12 * h2 * f[i] * y
        y_next = w_next / (1 - h2 * f[i + 1])
        if y_next * y < 0:
            nodes += 1
        w_prev, w, y_prev, y = w, w_next, y, y_next
        if abs(y) > big:  # rescaling keeps the sign and the node count
            w_prev, w, y_prev, y = w_prev / big, w / big, y_prev / big, y / big
    return nodes


def _outward(
    potential: Potential,
    l: int,  # noqa: E741 - the physicists' l
    energy: float,
    grid: Grid,
    stop: int,
) -> np.ndarray:
    """Return the outward Numerov solution from the origin to index ``stop``."""
    r = grid.radii[: stop + 1]
    h2 = grid.step**2 / 12
    f = 2 * (potential(r[1:]) - energy) + l * (l + 1) / r[1:] ** 2
    f = np.concatenate(([0.0], f))
    y = np.zeros(stop + 1)
    y[1] = _series(potential, l, energy, grid.step)
    w_prev = -h2 * _second_derivative_at_origin(potential, l)
    w = (1 - h2 * f[1]) * y[1]
    fl = f.tolist()
    ys = y.tolist()
    for i in range(1, stop):
        w_next = 2 * w - w_prev + 12 * h2 * fl[i] * ys[i]
        ys[i + 1] = w_next / (1 - h2 * fl[i + 1])
        w_prev, w = w, w_next
    return np.array(ys)


def _inward(
    potential: Potential,
    l: int,  # noqa: E741 - the physicists' l
    energy: float,
    grid: Grid,
    stop: int,
) -> np.ndarray:
    """Return the inward Numerov solution from the grid's edge down to ``stop``."""
    r = grid.radii
    n = len(r) - 1
    h2 = grid.step**2 / 12
    f = (2 * (potential(r[1:]) - energy) + l * (l + 1) / r[1:] ** 2).tolist()
    f = [0.0, *f]
    ys = [0.0] * (n + 1)
    ys[n - 1] = 1e-300
    w_prev = 0.0
    w = (1 - h2 * f[n - 1]) * ys[n - 1]
    for i in range(n - 1, stop, -1):
        w_next = 2 * w - w_prev + 12 * h2 * f[i] * ys[i]
        ys[i - 1] = w_next / (1 - h2 * f[i - 1])
        w_prev, w = w, w_next
        if abs(ys[i - 1]) > 1e200:
            scale = 1e-200
            ys[i - 1 :] = [v * scale for v in ys[i - 1 :]]
            w_prev, w = w_prev * scale, w * scale
    return np.array(ys)


@dataclass(frozen=True)
class BoundState:
    """A bound orbital of a potential (C1).

    Attributes
    ----------
    n, l : int
        The principal and angular quantum numbers.
    energy : float
        The eigenvalue, hartree, negative.
    orbital : numpy.ndarray
        :math:`P_{nl}` on the grid, normalised, positive at large :math:`r`.
    kink : float
        The jump of the logarithmic derivative where the outward and inward solutions
        meet, per bohr: a measure of how far the eigenvalue is converged.
    """

    n: int
    l: int  # noqa: E741 - the physicists' l
    energy: float
    orbital: np.ndarray = field(repr=False)
    kink: float


def bound_state(potential: Potential, n: int, l: int, grid: Grid) -> BoundState:  # noqa: E741
    """Return the bound orbital ``nl`` of a potential.

    Parameters
    ----------
    potential : Potential
        The potential.
    n, l : int
        The orbital: the ``(n - l)``-th state of angular momentum ``l``.
    grid : Grid
        The grid; the orbital vanishes at its edge.

    Returns
    -------
    BoundState
        The eigenvalue and the orbital.

    Raises
    ------
    ValueError
        If the potential has no such state on the grid.
    """
    radial_nodes = n - l - 1
    z = potential.nuclear_charge
    low, high = -(z**2) / 2 - 1.0, -1e-9
    if _nodes(potential, l, low, grid) > radial_nodes or (
        _nodes(potential, l, high, grid) <= radial_nodes
    ):
        msg = f"{potential.name}: no {n}{'spdf'[l]} state on the grid"
        raise ValueError(msg)
    # The eigenvalue is where the outward solution gains its (radial_nodes + 1)-th node.
    while high - low > 4 * np.finfo(float).eps * abs(low):
        mid = 0.5 * (low + high)
        if mid in (low, high):
            break
        if _nodes(potential, l, mid, grid) <= radial_nodes:
            low = mid
        else:
            high = mid
    energy = 0.5 * (low + high)
    r = grid.radii
    f = 2 * (potential(r[1:]) - energy) + l * (l + 1) / r[1:] ** 2
    # Join at the outer classical turning point, where f turns positive for good.
    negative = np.nonzero(f < 0)[0]
    join = int(negative[-1]) + 1
    out = _outward(potential, l, energy, grid, join + 1)
    inw = _inward(potential, l, energy, grid, join - 1)
    scale = out[join] / inw[join]
    orbital = np.concatenate((out[: join + 1], scale * inw[join + 1 :]))
    h = grid.step
    kink = (out[join + 1] - out[join - 1]) / (2 * h * out[join]) - (
        inw[join + 1] - inw[join - 1]
    ) / (2 * h * inw[join])
    norm = math.sqrt(float(np.trapezoid(orbital**2, dx=h)))
    orbital = orbital / norm
    if orbital[-2] < 0:
        orbital = -orbital
    return BoundState(n=n, l=l, energy=energy, orbital=orbital, kink=float(kink))


def eigenvalues(
    potential: Potential,
    l: int,  # noqa: E741 - the physicists' l
    principal: Sequence[int],
    grid: Grid,
) -> dict[int, float]:
    """Return the eigenvalues of several states of one ``l``, hartree.

    Parameters
    ----------
    potential : Potential
        The potential.
    l : int
        The angular momentum.
    principal : sequence of int
        The principal quantum numbers.
    grid : Grid
        A grid wide enough to hold the most diffuse of them.

    Returns
    -------
    dict
        ``{n: E_n}``.
    """
    return {n: bound_state(potential, n, l, grid).energy for n in principal}


# -- the Coulomb functions ---------------------------------------------------------


def coulomb_functions(
    l: int,  # noqa: E741 - the physicists' l
    charge: float,
    k: float,
    r: float,
) -> tuple[float, float, float, float]:
    r"""Return the energy-normalised Coulomb functions and their radial derivatives.

    Parameters
    ----------
    l : int
        The partial wave.
    charge : float
        The attractive charge :math:`Z > 0`; :math:`\eta = -Z/k`.
    k : float
        The wavenumber, atomic units; 0 for the threshold.
    r : float
        The radius, bohr.

    Returns
    -------
    tuple of float
        :math:`\hat F = \sqrt{2/\pi k}\,F_l(\eta, kr)`, :math:`d\hat F/dr`,
        :math:`\hat G = \sqrt{2/\pi k}\,G_l(\eta, kr)` and :math:`d\hat G/dr`; at
        :math:`k = 0` their limits :math:`\sqrt{2r}\,J_{2l+1}(x)` and
        :math:`-\sqrt{2r}\,Y_{2l+1}(x)`, :math:`x = \sqrt{8Zr}`.
    """
    if k == 0:
        from scipy.special import jv, jvp, yv, yvp  # noqa: PLC0415

        order = 2 * l + 1
        x = math.sqrt(8 * charge * r)
        dx = math.sqrt(2 * charge / r)  # dx/dr
        root = math.sqrt(2 * r)
        f = root * jv(order, x)
        g = -root * yv(order, x)
        df = jv(order, x) / root + root * jvp(order, x) * dx
        dg = -(yv(order, x) / root + root * yvp(order, x) * dx)
        return float(f), float(df), float(g), float(dg)
    import mpmath as mp  # noqa: PLC0415 - development dependency

    with mp.workdps(20):
        eta = mp.mpf(-charge) / k
        rho = mp.mpf(k) * r
        out = []
        for function in (mp.coulombf, mp.coulombg):
            u = function(l, eta, rho)
            u1 = function(l + 1, eta, rho)
            # Abramowitz and Stegun 14.2.2, d/d(rho).
            du = (
                ((l + 1) ** 2 / rho + eta) * u - mp.sqrt((l + 1) ** 2 + eta**2) * u1
            ) / (l + 1)
            norm = mp.sqrt(2 / (mp.pi * k))
            out += [float(norm * u), float(norm * du * k)]
    return out[0], out[1], out[2], out[3]


# -- the continuum -----------------------------------------------------------------


@dataclass(frozen=True)
class Continuum:
    r"""The continuum of one partial wave on a grid of wavenumbers.

    Attributes
    ----------
    wave : int
        :math:`l'`.
    k : numpy.ndarray
        Wavenumbers, atomic units.
    phase_shift : numpy.ndarray
        :math:`\delta_{l'}`, rad, unwrapped along ``k`` from its principal value at the
        first point.
    length : numpy.ndarray
        The radial dipole :math:`R_{l'}` of the length form (C5), energy-normalised.
    velocity : numpy.ndarray
        The radial integral of the velocity form, the length form times
        :math:`-(\varepsilon - E_{nl})` for an exact solution.
    wronskian : numpy.ndarray
        The Wronskian of the two Coulomb functions at the matching radius, which is
        :math:`-2/\pi` for any :math:`k`: a check of the functions.
    """

    wave: int
    k: np.ndarray
    phase_shift: np.ndarray
    length: np.ndarray
    velocity: np.ndarray
    wronskian: np.ndarray


def _kernels(
    bound: BoundState, wave: int, grid: Grid, stop: int
) -> tuple[np.ndarray, np.ndarray]:
    """Return the integrands of the length and velocity forms, up to index ``stop``."""
    l = bound.l  # noqa: E741 - the physicists' l
    r = grid.radii
    h = grid.step
    orbital = bound.orbital[: stop + 1]
    # The derivative of the orbital, fourth order inside and second order at the ends.
    derivative = np.gradient(bound.orbital, h, edge_order=2)[: stop + 1]
    derivative[2:-2] = (
        bound.orbital[0 : stop - 3]
        - 8 * bound.orbital[1 : stop - 2]
        + 8 * bound.orbital[3:stop]
        - bound.orbital[4 : stop + 1]
    ) / (12 * h)
    with np.errstate(divide="ignore", invalid="ignore"):
        over_r = np.where(r[: stop + 1] > 0, orbital / r[: stop + 1], 0.0)
    if wave == l + 1:
        velocity_kernel = derivative - (l + 1) * over_r
    else:
        velocity_kernel = derivative + l * over_r
    return orbital * r[: stop + 1], velocity_kernel


def _integrate(
    potential: Potential, bound: BoundState, wave: int, k: np.ndarray, grid: Grid
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Integrate the continuum outward at every ``k`` to the matching radius.

    Returns
    -------
    tuple of numpy.ndarray
        The unnormalised length and velocity integrals, and the value and the radial
        derivative of the solution at the matching radius.
    """
    energy = k**2 / 2
    r = grid.radii
    h = grid.step
    h2 = h**2 / 12
    m = grid.match_index
    stop = m + 2
    potential_values = potential(r[1 : stop + 1])
    centrifugal = wave * (wave + 1) / r[1 : stop + 1] ** 2
    length_kernel, velocity_kernel = _kernels(bound, wave, grid, stop)
    y = _series(potential, wave, energy, h) * np.ones_like(k)
    f1 = 2 * (potential_values[0] - energy) + centrifugal[0]
    w_prev = -h2 * _second_derivative_at_origin(potential, wave) * np.ones_like(k)
    w = (1 - h2 * f1) * y
    f_now = f1
    length = length_kernel[1] * y
    velocity = velocity_kernel[1] * y
    stencil = np.zeros((5, len(k)))
    for i in range(1, stop):
        f_next = 2 * (potential_values[i] - energy) + centrifugal[i]
        w_next = 2 * w - w_prev + 12 * h2 * f_now * y
        y_next = w_next / (1 - h2 * f_next)
        # Trapezoidal sums: the integrands vanish at the origin and the orbital has
        # decayed by the matching radius, so the end corrections vanish.
        if i + 1 <= m:
            length += length_kernel[i + 1] * y_next
            velocity += velocity_kernel[i + 1] * y_next
        if i + 1 >= m - 2:
            stencil[i + 1 - (m - 2)] = y_next
        w_prev, w, y, f_now = w, w_next, y_next, f_next
    length *= h
    velocity *= h
    value = stencil[2]
    slope = (stencil[0] - 8 * stencil[1] + 8 * stencil[3] - stencil[4]) / (12 * h)
    return length, velocity, value, slope


def continuum(
    potential: Potential,
    bound: BoundState,
    wave: int,
    k: np.ndarray,
    grid: Grid,
) -> Continuum:
    """Return the radial dipoles and phase shifts of one partial wave.

    Parameters
    ----------
    potential : Potential
        The potential.
    bound : BoundState
        The bound orbital, on the same grid.
    wave : int
        The partial wave, ``bound.l + 1`` or ``bound.l - 1``.
    k : numpy.ndarray
        Wavenumbers, atomic units, non-negative and increasing.
    grid : Grid
        The grid.

    Returns
    -------
    Continuum
        The pieces at each wavenumber.

    Raises
    ------
    ValueError
        If the partial wave is not one a dipole reaches from the orbital.
    """
    l = bound.l  # noqa: E741 - the physicists' l
    if wave not in (l - 1, l + 1) or wave < 0:
        msg = f"partial wave {wave} is not reached from l = {l}"
        raise ValueError(msg)
    k = np.asarray(k, dtype=float)
    length, velocity, value, slope = _integrate(potential, bound, wave, k, grid)
    radius = grid.radii[grid.match_index]
    cos_part = np.empty_like(k)
    sin_part = np.empty_like(k)
    wronskian = np.empty_like(k)
    for j, kj in enumerate(k):
        f, df, g, dg = coulomb_functions(
            wave, potential.residual_charge, float(kj), radius
        )
        wr = f * dg - df * g
        cos_part[j] = (value[j] * dg - slope[j] * g) / wr
        sin_part[j] = (f * slope[j] - df * value[j]) / wr
        wronskian[j] = wr
    amplitude = np.hypot(cos_part, sin_part)
    shift = np.unwrap(np.arctan2(sin_part, cos_part))
    return Continuum(
        wave=wave,
        k=k,
        phase_shift=shift,
        length=length / amplitude,
        velocity=velocity / amplitude,
        wronskian=wronskian,
    )
