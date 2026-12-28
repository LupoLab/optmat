# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Photorecombination amplitudes: the conventions and the hydrogen-like atom (OEP 12).

The amplitude with which an electron returning along the polarisation axis recombines
into a valence orbital is the dipole matrix element

.. math::

   D_\mathrm{rec}(k) = \langle\phi_{nl0}|z|\psi^{(+)}_{k\hat{\mathbf z}}\rangle
   = \frac{1}{\sqrt{4\pi(2l+1)\,k}}
   \Big[\, l\, i^{\,l-1} e^{i\eta_{l-1}} R_{l-1}
   + (l+1)\, i^{\,l+1} e^{i\eta_{l+1}} R_{l+1} \Big],

with the outgoing scattering state :math:`\psi^{(+)}`, the real energy-normalised
radial dipoles :math:`R_{l'}` of the length form and the total phases
:math:`\eta_{l'} = \sigma_{l'} + \delta_{l'}`: the Coulomb phase
:math:`\sigma_{l'} = \arg\Gamma(l' + 1 - iZ/k)` and the short-range phase shift
:math:`\delta_{l'}`. The conventions C1 to C8 that fix every sign and factor are those
of OEP 12, section 4, and of the manual page *Photorecombination amplitudes*:

- C1: bound orbitals real, normalised, positive at large :math:`r`, Condon-Shortley
  spherical harmonics;
- C2, C3: continuum radial functions real, positive at the origin, normalised per unit
  energy, :math:`P_{\varepsilon l'} \to \sqrt{2/\pi k}\,\sin(kr + (Z/k)\ln 2kr -
  l'\pi/2 + \sigma_{l'} + \delta_{l'})`;
- C4: scattering states normalised to :math:`\delta^3(\mathbf k - \mathbf k')`;
- C5: the length form, matrix elements of the coordinate :math:`z`;
- C6: the photorecombination amplitude is the outgoing-wave one, :math:`D^{(+)}`;
- C7: the plane-wave amplitude of a hydrogen-like :math:`1s` orbital is
  :math:`+i\hat d(k)` for return along :math:`+z`;
- C8: :math:`D_\mathrm{rec}` multiplies the component :math:`e^{-i\omega t}` of the
  atom's dipole, so the group delay the atom adds is
  :math:`+d\arg D_\mathrm{rec}/d\omega`.

The photoionisation amplitude for emission in the same direction is
:math:`(-1)^{l+1} D_\mathrm{rec}` and has the same delay; the conjugate form
:math:`\langle\phi|z|\psi^{(-)}\rangle` that some papers print is
:math:`(-1)^{l+1} D_\mathrm{rec}^*`. The module returns :math:`D_\mathrm{rec}` only.

Every table gives the amplitude of one electron of the sublevel :math:`m = 0`, and the
cross-section of its subshell with the number of electrons it counts
(:attr:`~RecombinationTable.electrons`), joined by the identity

.. math:: 16\pi^3 g\,\alpha\,\omega k\,|D|^2 = \sigma\,(1 + \beta),
   \qquad g = N_{nl}/(2l+1).

:func:`modulus` returns the measured modulus on the axis alone, with no phase
(:class:`ModulusTable`, status ``provisional``), for helium, neon and argon: from a
measured cross-section and, for neon and argon, a measured asymmetry parameter, through
that identity; neon's has an interior gap over its resonances.
Helium has a recommended table (:class:`MeasuredTable`, status ``provisional``): the
same measured modulus with a published two-electron phase that passes the gate on the
threshold phase. Argon has none, by the maintainer's decision on OEP 12, Q13: its
measured modulus with the phase of the one-electron table in Muller's potential is
kept for comparison (status ``comparison``) and returned only by name. Neon has no
complex amplitude of any kind: its one calculated phase fails the gate.
:func:`amplitudes` refuses the recommended table of every gas but helium, with the
reason, and the analytic table of a hydrogen-like ion, :func:`hydrogenic`, is the
reference. :class:`PartialWaveTable` holds radial
dipoles and phase shifts on a grid of electron energy, and assembles the amplitude from
them.
The one-electron tables of He, Ne and Ar in curated potentials
(:class:`CalculatedTable`, status ``comparison``) are returned when asked for by
potential, each with the gate on its threshold phase recorded (:class:`ThresholdGate`).

SI at the interface: angular frequency in rad/s, energies in J, amplitudes in
m\ :sup:`5/2` (states normalised per unit wavevector in rad/m), cross-sections in
m\ :sup:`2`, energy-normalised radial dipoles in m J\ :sup:`-1/2`, phases in radians.
The ``_au`` methods take and return Hartree atomic units (photon energy in hartree).

Examples
--------
>>> from optmat.constants import HBAR, M_E
>>> h = hydrogenic()
>>> omega = 1.0001 * h.threshold / HBAR  # just above 13.6 eV, rad/s
>>> f"{float(h.cross_section(omega)) / 1e-22:.2f}"  # Mb
'6.30'
>>> d = h.amplitude(omega)  # m^(5/2), the amplitude of one electron
>>> beta = float(h.asymmetry_parameter(omega))
>>> left = 16 * math.pi**3 * h.occupancy * ALPHA * M_E * omega * h.wavevector(omega)
>>> bool(abs(left * abs(d) ** 2 / (HBAR * h.cross_section(omega) * (1 + beta)) - 1)
...      < 1e-12)
True
"""

import abc
import functools
import itertools
import json
import math
import re
import tomllib
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, ClassVar, Final, Literal, cast

import numpy as np
from jaxtyping import Complex, Float
from numpy.typing import ArrayLike

from optmat.constants import (
    AU_ANGULAR_FREQUENCY,
    AU_ENERGY,
    BOHR_RADIUS,
    E_CHARGE,
    EPS0,
    HBAR,
    C,
)
from optmat.exceptions import ArgumentError, DataError, UnavailableModelError
from optmat.gas import GAS_DATA_DIRECTORY
from optmat.gas.gases import Gas, as_gas
from optmat.identity import Identified, Status

if TYPE_CHECKING:
    from optmat.datasets import Dataset

__all__ = [
    "ALPHA",
    "CONVENTIONS",
    "EVALUATION_VERSION",
    "CalculatedTable",
    "Gap",
    "HydrogenicTable",
    "MeasuredTable",
    "ModulusTable",
    "PartialWaveTable",
    "RecombinationTable",
    "ThresholdGate",
    "amplitudes",
    "hydrogenic",
    "modulus",
    "plane_wave",
    "plane_wave_au",
]

EVALUATION_VERSION: Final = 1
"""The version of the assembly, the interpolation and the phase rules."""

CONVENTIONS: Final = (
    "OEP 12 C1-C8: length form; energy-normalised real radial functions, bound orbital "
    "positive at large r, continuum positive at the origin; Coulomb phase "
    "arg Gamma(l+1-iZ/k); outgoing-wave amplitude <phi|z|psi(+)>; time dependence "
    "exp(-i omega t); one electron of the sublevel m = 0"
)
"""The conventions every table of the module follows, recorded in its identity."""

ALPHA: Final = E_CHARGE**2 / (4 * math.pi * EPS0 * HBAR * C)
"""The fine-structure constant, from the CODATA constants of :mod:`optmat.constants`."""

_SQRT_AU_ENERGY: Final = math.sqrt(AU_ENERGY)
_AMPLITUDE_SI: Final = BOHR_RADIUS**2.5
"""An amplitude in m^(5/2) per atomic unit (OEP 12, section 4.9)."""
_RADIAL_SI: Final = BOHR_RADIUS / _SQRT_AU_ENERGY
"""An energy-normalised radial dipole in m J^(-1/2) per atomic unit."""
_ZERO_TOLERANCE: Final = 1e-12
"""Where the amplitude's modulus at a grid energy is at most this fraction of its
largest, it is taken to vanish there and that energy carries no phase."""
_EDGE_SLACK: Final = 1e-12
"""The relative rounding within which a photon energy at an end of a table is taken to
be that end."""
_MAX_PHASE_STEP: Final = math.pi / 2
"""The largest change of phase between neighbouring grid energies that the grid is
taken to resolve; a larger one is a gap of the phase (OEP 12, section 4.2)."""
_RARE_GASES: Final = (Gas.He, Gas.Ne, Gas.Ar, Gas.Kr, Gas.Xe)
_SOURCES: Final = ("recommended", "calculated", "calculated_phase")
_SUBSHELL: Final = re.compile(r"^([1-9][0-9]*)([spdf])$")
_ORBITAL_L: Final = {"s": 0, "p": 1, "d": 2, "f": 3}
_NO_TABLE: Final[dict[Gas, str]] = dict.fromkeys(
    (Gas.Kr, Gas.Xe),
    "no calculated table is built for it, so it has no phase that passes the gate on "
    "the threshold phase (OEP 12, section 7)",
)
"""Why a rare gas with no calculated table has no recommended one (OEP 12, section 7);
for He, Ne and Ar the reason names the calculated tables (phase 2)."""


@dataclass(frozen=True)
class Gap:
    """An interval of photon frequency that a table refuses, with the reason.

    Attributes
    ----------
    lower, upper : float
        Its ends, photon angular frequency, rad/s; the interval is open, and also
        excludes an end at which the amplitude vanishes.
    reason : str
        Why the table refuses it.
    quantity : str
        ``"amplitude"`` where everything is refused, or ``"phase"`` where only the
        phase is: the amplitude passes through or near zero there (OEP 12, 4.2).
    """

    lower: float
    upper: float
    reason: str
    quantity: Literal["amplitude", "phase"]


def _angular_l(subshell: str, where: str) -> int:
    """Return the orbital angular momentum of a subshell such as ``"3p"``.

    Parameters
    ----------
    subshell : str
        The subshell, ``<n><s|p|d|f>``.
    where : str
        The table, for the error.

    Returns
    -------
    int
        Its ``l``.

    Raises
    ------
    DataError
        If the subshell is malformed or has ``l >= n``.
    """
    match = _SUBSHELL.match(subshell)
    if match is None or _ORBITAL_L[match.group(2)] >= int(match.group(1)):
        msg = f"{where}: subshell {subshell!r} is not of the form 1s, 2p, 3d, ..."
        raise DataError(msg)
    return _ORBITAL_L[match.group(2)]


def _integer(value: object, minimum: int) -> bool:
    """Return whether a value is an integer (not a bool) of at least ``minimum``.

    Parameters
    ----------
    value : object
        The value.
    minimum : int
        The least value allowed.

    Returns
    -------
    bool
        True for an ``int`` of at least ``minimum``.
    """
    return isinstance(value, int) and not isinstance(value, bool) and value >= minimum


def _check_subshell(where: str, subshell: str, electrons: int) -> int:
    """Check a table's subshell and the number of electrons it counts.

    Parameters
    ----------
    where : str
        The table, for the error.
    subshell : str
        The subshell, ``<n><s|p|d|f>``.
    electrons : int
        The electrons the table's cross-section counts.

    Returns
    -------
    int
        The subshell's ``l``.

    Raises
    ------
    DataError
        If the subshell is malformed, or the number of electrons is not an integer
        between 1 and :math:`2(2l+1)`.
    """
    orbital = _angular_l(subshell, where)
    if not _integer(electrons, 1) or electrons > 2 * (2 * orbital + 1):
        msg = f"{where}: {electrons!r} electrons in a subshell of l = {orbital}"
        raise DataError(msg)
    return orbital


def _check_threshold(where: str, threshold_au: float) -> None:
    """Check that a table's threshold is finite and positive.

    Parameters
    ----------
    where : str
        The table, for the error.
    threshold_au : float
        The threshold, hartree.

    Raises
    ------
    DataError
        If it is not finite and positive.
    """
    if not (math.isfinite(threshold_au) and threshold_au > 0):
        msg = f"{where}: the threshold must be finite and positive, hartree"
        raise DataError(msg)


def _photon_intervals(
    threshold_au: float,
    energy_range: tuple[float, float],
    gaps: tuple[tuple[float, float, str], ...],
) -> tuple[tuple[float, float], ...]:
    """Return a table's qualified intervals of photon frequency.

    Parameters
    ----------
    threshold_au : float
        The threshold, hartree.
    energy_range : tuple of float
        The electron energies the table covers, hartree.
    gaps : tuple
        ``(lower, upper, reason)``: the electron energies refused inside the range,
        hartree, disjoint and ascending.

    Returns
    -------
    tuple of tuple of float
        Disjoint ``(low, high)`` intervals, rad/s, ascending.
    """
    low, high = energy_range
    edges = [low]
    for lower, upper, _ in gaps:
        edges += [lower, upper]
    edges.append(high)
    return tuple(
        (
            (threshold_au + edges[i]) * AU_ANGULAR_FREQUENCY,
            (threshold_au + edges[i + 1]) * AU_ANGULAR_FREQUENCY,
        )
        for i in range(0, len(edges), 2)
    )


def _checked_energy(
    name: str,
    threshold_au: float,
    energy_range: tuple[float, float],
    gaps: tuple[tuple[float, float, str], ...],
    omega_au: ArrayLike,
) -> np.ndarray:
    r"""Return the electron energy of photon energies, checked against a table.

    Parameters
    ----------
    name : str
        The table's name, for the errors.
    threshold_au : float
        The threshold, hartree.
    energy_range : tuple of float
        The electron energies the table covers, hartree; the highest may be infinite.
    gaps : tuple
        ``(lower, upper, reason)``: the electron energies refused inside the range,
        hartree, open intervals.
    omega_au : array_like
        Photon energies, hartree.

    Returns
    -------
    numpy.ndarray
        :math:`\varepsilon = \omega - I_p`, hartree, flattened to one dimension (the
        caller restores the input's shape).

    Raises
    ------
    ArgumentError
        If a photon energy is not finite, or is at or below the threshold.
    UnavailableModelError
        If one lies beyond the table or in a gap.
    """
    w = np.asarray(omega_au, dtype=float)
    if not np.all(np.isfinite(w)):
        msg = f"{name}: photon frequencies must be finite"
        raise ArgumentError(msg)
    energy = w - threshold_au
    if np.any(energy <= 0):
        msg = (
            f"{name}: a photon frequency at or below the threshold "
            f"({threshold_au * AU_ENERGY:.6g} J), where the electron's wavenumber "
            "k <= 0; the table applies no margin above it"
        )
        raise ArgumentError(msg)
    low, high = energy_range
    # An end of the table given back in rad/s may come back a rounding error outside
    # it; within that slack it is the end itself.
    slack = _EDGE_SLACK * (threshold_au + (high if math.isfinite(high) else 0))
    if np.any(energy < low - slack) or np.any(energy > high + slack):
        intervals = _photon_intervals(threshold_au, energy_range, gaps)
        msg = (
            f"{name}: a photon frequency beyond the table's qualified intervals "
            f"{intervals} rad/s"
        )
        raise UnavailableModelError(msg)
    energy = np.clip(energy, low, high)
    for lower, upper, reason in gaps:
        if np.any((energy > lower) & (energy < upper)):
            msg = f"{name}: a photon frequency in a gap of the table: {reason}"
            raise UnavailableModelError(msg)
    return np.atleast_1d(energy).ravel()


def _allowed_waves(l: int) -> tuple[int, ...]:  # noqa: E741 - the physicists' l
    """Return the partial waves a dipole reaches from a bound orbital of ``l``.

    Parameters
    ----------
    l : int
        The bound orbital's angular momentum.

    Returns
    -------
    tuple of int
        ``(l - 1, l + 1)``, or ``(1,)`` for an ``s`` orbital.
    """
    return (l + 1,) if l == 0 else (l - 1, l + 1)


def _coulomb_phase_au(l: int, k: np.ndarray, charge: int) -> np.ndarray:  # noqa: E741
    r"""Return the Coulomb phase :math:`\sigma_l = \arg\Gamma(l + 1 - iZ/k)`.

    Parameters
    ----------
    l : int
        The partial wave.
    k : numpy.ndarray
        The electron's wavenumber, atomic units, positive.
    charge : int
        The residual ion's charge :math:`Z`.

    Returns
    -------
    numpy.ndarray
        :math:`\sigma_l`, rad: the imaginary part of the principal branch of
        :math:`\ln\Gamma`, which is continuous in :math:`k` and vanishes as
        :math:`Z/k \to 0`. It diverges as :math:`-(Z/k)[\ln(Z/k) - 1]` at threshold.
    """
    from scipy.special import loggamma  # noqa: PLC0415 - loaded on first use

    return np.asarray(np.imag(loggamma(l + 1 - 1j * charge / k)), dtype=float)


def _coulomb_difference(
    waves: tuple[int, ...], k: np.ndarray, charge: int
) -> dict[int, np.ndarray]:
    r"""Return :math:`\sigma_{l'} - \sigma_{l_0}` for each wave, :math:`l_0` the lowest.

    Parameters
    ----------
    waves : tuple of int
        The partial waves, ascending.
    k : numpy.ndarray
        The electron's wavenumber, atomic units, non-negative.
    charge : int
        The residual ion's charge.

    Returns
    -------
    dict
        Each wave's phase relative to the lowest, rad: a sum of
        :math:`\arg(j - iZ/k) = -\arctan[Z/(jk)]`, finite at threshold (OEP 12, 4.8).
    """
    out = {}
    for wave in waves:
        steps = [np.arctan2(charge, j * k) for j in range(waves[0] + 1, wave + 1)]
        out[wave] = -np.sum(steps, axis=0) if steps else np.zeros_like(k)
    return out


@dataclass(frozen=True, eq=False)
class RecombinationTable(Identified):
    """A table of photorecombination amplitudes of one subshell (OEP 12, section 6).

    The amplitude is assembled from the radial dipole and the short-range phase shift
    of each partial wave and the Coulomb phase (section 4.2). A subclass supplies those
    pieces against electron energy; this class does the assembly, the cross-section and
    asymmetry parameter, the phase and the refusals, in atomic units inside and SI at
    the interface.
    """

    material: str = field(kw_only=True)
    subshell: str = field(kw_only=True)
    electrons: int = field(kw_only=True)
    charge: int = field(kw_only=True)
    threshold_au: float = field(kw_only=True)

    IDENTITY_KIND: ClassVar[str] = "photorecombination_amplitude"
    EVALUATION_VERSION: ClassVar[int] = EVALUATION_VERSION

    def __post_init__(self) -> None:
        """Take ownership, and check what every table declares.

        Raises
        ------
        DataError
            If the subshell is malformed, the number of electrons is not between 1 and
            :math:`2(2l+1)`, the residual charge is not a non-negative integer, or the
            threshold is not finite and positive.
        """
        super().__post_init__()
        where = f"photorecombination table {self.material} {self.subshell}"
        _check_subshell(where, self.subshell, self.electrons)
        if not _integer(self.charge, 0):
            msg = f"{where}: the residual charge must be a non-negative integer"
            raise DataError(msg)
        _check_threshold(where, self.threshold_au)

    # -- what a subclass supplies --------------------------------------------------

    @abc.abstractmethod
    def _energy_range_au(self) -> tuple[float, float]:
        """Return the electron energies the table covers, hartree.

        Returns
        -------
        tuple of float
            The lowest and the highest, inclusive; the highest may be infinite.
        """

    @abc.abstractmethod
    def _amplitude_gaps_au(self) -> tuple[tuple[float, float, str], ...]:
        """Return the gaps of the amplitude, electron energy, hartree.

        Returns
        -------
        tuple
            ``(lower, upper, reason)``, open intervals.
        """

    @abc.abstractmethod
    def _phase_gaps_au(self) -> tuple[tuple[float, float, str], ...]:
        """Return the gaps of the phase alone, electron energy, hartree.

        Returns
        -------
        tuple
            ``(lower, upper, reason)``.
        """

    @abc.abstractmethod
    def _pieces_au(
        self, energy: np.ndarray
    ) -> dict[int, tuple[np.ndarray, np.ndarray]]:
        """Return each partial wave's radial dipole and phase shift.

        Parameters
        ----------
        energy : numpy.ndarray
            Electron energies, hartree, within the table.

        Returns
        -------
        dict
            ``{l': (R, delta)}``: energy-normalised radial dipoles, atomic units, and
            short-range phase shifts, rad.
        """

    @abc.abstractmethod
    def _bracket_phase(self, energy: np.ndarray) -> np.ndarray:
        """Return the phase of the amplitude less the lowest wave's Coulomb phase.

        Parameters
        ----------
        energy : numpy.ndarray
            Electron energies, hartree, within the table and outside every gap.

        Returns
        -------
        numpy.ndarray
            The phase, rad, continuous in energy within each stretch the gaps of the
            phase leave.

        Raises
        ------
        UnavailableModelError
            If an energy lies in a gap of the phase.
        """

    # -- shared properties ---------------------------------------------------------

    @property
    def angular_momentum(self) -> int:
        """The bound orbital's angular momentum :math:`l`.

        Returns
        -------
        int
            0 for ``s``, 1 for ``p``.
        """
        return _angular_l(self.subshell, type(self).__name__)

    @property
    def partial_waves(self) -> tuple[int, ...]:
        """The partial waves the dipole reaches, ascending.

        Returns
        -------
        tuple of int
            ``(1,)`` for an ``s`` shell, ``(0, 2)`` for a ``p`` shell.
        """
        return _allowed_waves(self.angular_momentum)

    @property
    def occupancy(self) -> float:
        """The occupancy :math:`g = N_{nl}/(2l+1)` of the sublevel :math:`m = 0`.

        Returns
        -------
        float
            2 for a closed subshell, 1 for a hydrogen-like ion (OEP 12, 4.5).
        """
        return self.electrons / (2 * self.angular_momentum + 1)

    @property
    def threshold(self) -> float:
        r"""The threshold the table is referred to, J.

        Returns
        -------
        float
            The ionisation energy of the channel; the electron's energy is
            :math:`\hbar\omega` less it.
        """
        return self.threshold_au * AU_ENERGY

    @property
    def intervals(self) -> tuple[tuple[float, float], ...]:
        """The qualified intervals of photon frequency, rad/s.

        Returns
        -------
        tuple of tuple of float
            Disjoint ``(low, high)`` intervals, ascending, between which lie the gaps
            of the amplitude. An interval that starts at the threshold excludes it.
        """
        return _photon_intervals(
            self.threshold_au, self._energy_range_au(), self._amplitude_gaps_au()
        )

    @property
    def gaps(self) -> tuple[Gap, ...]:
        """The intervals refused, each with its reason.

        Returns
        -------
        tuple of Gap
            The gaps of the amplitude, then the gaps of the phase alone, in rad/s.
        """
        to_si = AU_ANGULAR_FREQUENCY  # rad/s per hartree of photon energy
        start = self.threshold_au
        amplitude = tuple(
            Gap((start + lower) * to_si, (start + upper) * to_si, reason, "amplitude")
            for lower, upper, reason in self._amplitude_gaps_au()
        )
        phase = tuple(
            Gap((start + lower) * to_si, (start + upper) * to_si, reason, "phase")
            for lower, upper, reason in self._phase_gaps_au()
        )
        return amplitude + phase

    # -- the energy axis and its refusals --------------------------------------------

    def _electron_energy(self, omega_au: ArrayLike) -> np.ndarray:
        r"""Return the electron energy of photon energies, checked against the table.

        Parameters
        ----------
        omega_au : array_like
            Photon energies, hartree.

        Returns
        -------
        numpy.ndarray
            :math:`\varepsilon = \omega - I_p`, hartree, flattened to one dimension
            (the caller restores the input's shape).

        Raises
        ------
        ArgumentError
            If a photon energy is not finite, or is at or below the threshold.
        UnavailableModelError
            If one lies beyond the table or in a gap of the amplitude.
        """
        return _checked_energy(
            self.identity.name,
            self.threshold_au,
            self._energy_range_au(),
            self._amplitude_gaps_au(),
            omega_au,
        )

    @staticmethod
    def _sign(direction: int) -> int:
        """Return the direction of the electron along the polarisation, checked.

        Parameters
        ----------
        direction : int
            +1 or -1.

        Returns
        -------
        int
            The direction.

        Raises
        ------
        ArgumentError
            If it is neither +1 nor -1.
        """
        if direction not in (1, -1) or isinstance(direction, bool):
            msg = f"direction must be +1 or -1, got {direction!r}"
            raise ArgumentError(msg)
        return int(direction)

    # -- the assembly ----------------------------------------------------------------

    def _assembled_au(self, energy: np.ndarray, direction: int) -> np.ndarray:
        r"""Return the amplitude on the axis at checked electron energies.

        Parameters
        ----------
        energy : numpy.ndarray
            Electron energies, hartree, positive and within the table.
        direction : int
            +1 or -1.

        Returns
        -------
        numpy.ndarray
            :math:`D_\mathrm{rec}`, atomic units: section 4.2 of OEP 12, with the
            parity :math:`(-1)^{l+1}` for return along :math:`-z`.
        """
        l = self.angular_momentum  # noqa: E741 - the physicists' l
        k = np.sqrt(2 * energy)
        total = np.zeros(energy.shape, dtype=complex)
        for wave, (radial, shift) in self._pieces_au(energy).items():
            weight = l if wave == l - 1 else l + 1
            eta = _coulomb_phase_au(wave, k, self.charge) + shift
            total += weight * 1j**wave * np.exp(1j * eta) * radial
        parity = (-1) ** (l + 1) if direction == -1 else 1
        return parity * total / np.sqrt(4 * math.pi * (2 * l + 1) * k)

    def amplitude_au(
        self, omega_au: ArrayLike, direction: int = 1
    ) -> Complex[np.ndarray, "*shape"]:
        r"""Return the photorecombination amplitude on the axis, atomic units.

        Parameters
        ----------
        omega_au : array_like
            Photon energy, hartree, above the threshold.
        direction : int, optional
            The sign of the electron's momentum along the polarisation, +1 or -1.

        Returns
        -------
        numpy.ndarray
            :math:`D_\mathrm{rec} = \langle\phi|z|\psi^{(+)}\rangle` of one
            electron of the sublevel :math:`m = 0`, :math:`a_0^{5/2}`, with the shape
            of ``omega_au``.

        Raises
        ------
        ArgumentError
            If a photon energy is not finite or is at or below the threshold, or the
            direction is not +1 or -1.
        UnavailableModelError
            If a photon energy lies beyond the table or in a gap of the amplitude.
        """
        sign = self._sign(direction)
        w = np.asarray(omega_au, dtype=float)
        return self._assembled_au(self._electron_energy(w), sign).reshape(w.shape)

    def amplitude(
        self, omega: ArrayLike, direction: int = 1
    ) -> Complex[np.ndarray, "*shape"]:
        r"""Return the photorecombination amplitude on the axis, SI.

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.
        direction : int, optional
            The sign of the electron's momentum along the polarisation, +1 or -1.

        Returns
        -------
        numpy.ndarray
            :math:`D_\mathrm{rec}` of one electron of the sublevel :math:`m = 0`,
            m\ :sup:`5/2` (states normalised per unit wavevector in rad/m), with the
            shape of ``omega``. It multiplies :math:`e^{-i\omega t}` (C8).

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold, or the
            direction is not +1 or -1.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap of the amplitude.
        """
        omega_au = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        return np.asarray(self.amplitude_au(omega_au, direction) * _AMPLITUDE_SI)

    def phase(
        self, omega: ArrayLike, direction: int = 1
    ) -> Float[np.ndarray, "*shape"]:
        r"""Return the phase of :meth:`amplitude`, continuous in energy.

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.
        direction : int, optional
            The sign of the electron's momentum along the polarisation, +1 or -1.

        Returns
        -------
        numpy.ndarray
            :math:`\arg D_\mathrm{rec}`, rad, with the shape of ``omega``: the
            argument of the whole complex sum, signs of the radial dipoles included,
            continuous in energy within each stretch between gaps of the phase. A
            multiple of :math:`2\pi` is immaterial; the phase of a stretch that
            follows a gap starts from its principal value, as the jump of :math:`\pi`
            across a zero of the amplitude is not bridged. Its derivative in
            :math:`\omega` is the group delay the atom adds (C8), s.

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold, or the
            direction is not +1 or -1.
        UnavailableModelError
            If a frequency lies beyond the table, in a gap of the amplitude, or in a
            gap of the phase, where the amplitude passes through or near zero.
        """
        sign = self._sign(direction)
        w = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        energy = self._electron_energy(w)
        k = np.sqrt(2 * energy)
        reference = _coulomb_phase_au(self.partial_waves[0], k, self.charge)
        shift = math.pi if sign == -1 and self.angular_momentum % 2 == 0 else 0.0
        return (reference + self._bracket_phase(energy) + shift).reshape(w.shape)

    def wavevector(self, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the electron's wavenumber at photon frequencies.

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`k = \sqrt{2 m_e (\hbar\omega - I_p)}/\hbar`, rad/m.

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap of the amplitude.
        """
        w = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        return (np.sqrt(2 * self._electron_energy(w)) / BOHR_RADIUS).reshape(w.shape)

    # -- what the pieces imply --------------------------------------------------------

    def cross_section_au(self, omega_au: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the photoionisation cross-section of the subshell, atomic units.

        Parameters
        ----------
        omega_au : array_like
            Photon energy, hartree, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`\sigma_{nl} = (4\pi^2\alpha\omega/3)(N_{nl}/(2l+1))
            [l R_{l-1}^2 + (l+1) R_{l+1}^2]`, :math:`a_0^2`, counting
            :attr:`electrons` electrons (OEP 12, 4.4).

        Raises
        ------
        ArgumentError
            If a photon energy is not finite or is at or below the threshold.
        UnavailableModelError
            If a photon energy lies beyond the table or in a gap of the amplitude.
        """
        w = np.asarray(omega_au, dtype=float)
        energy = self._electron_energy(w)
        l = self.angular_momentum  # noqa: E741 - the physicists' l
        total = np.zeros(energy.shape)
        for wave, (radial, _) in self._pieces_au(energy).items():
            total += (l if wave == l - 1 else l + 1) * radial**2
        omega = energy + self.threshold_au
        sigma = 4 * math.pi**2 * ALPHA * omega / 3 * self.occupancy * total
        return sigma.reshape(w.shape)

    def cross_section(self, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the photoionisation cross-section of the subshell, SI.

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`\sigma_{nl}`, m\ :sup:`2`, counting :attr:`electrons` electrons;
            by detailed balance it also fixes the recombination cross-section
            (OEP 12, 4.3).

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap of the amplitude.
        """
        omega_au = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        return np.asarray(self.cross_section_au(omega_au) * BOHR_RADIUS**2)

    def asymmetry_parameter(self, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the photoelectron asymmetry parameter for linear polarisation.

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`\beta`, dimensionless: the Cooper-Zare expression of OEP 12,
            section 4.4, 2 for an ``s`` shell.

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap of the amplitude, or the
            cross-section vanishes there, where :math:`\beta` is not defined.
        """
        w = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        energy = self._electron_energy(w)
        l = self.angular_momentum  # noqa: E741 - the physicists' l
        if l == 0:
            return np.full(w.shape, 2.0)
        pieces = self._pieces_au(energy)
        (low, shift_low), (high, shift_high) = pieces[l - 1], pieces[l + 1]
        k = np.sqrt(2 * energy)
        delta = (
            _coulomb_difference((l - 1, l + 1), k, self.charge)[l + 1]
            + shift_high
            - shift_low
        )
        denominator = (2 * l + 1) * (l * low**2 + (l + 1) * high**2)
        if np.any(denominator == 0):
            msg = (
                f"{self.identity.name}: the cross-section vanishes at a requested "
                "frequency, where the asymmetry parameter is not defined"
            )
            raise UnavailableModelError(msg)
        numerator = (
            l * (l - 1) * low**2
            + (l + 1) * (l + 2) * high**2
            - 6 * l * (l + 1) * low * high * np.cos(delta)
        )
        return (numerator / denominator).reshape(w.shape)

    def coulomb_phase(self, l: int, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:  # noqa: E741
        r"""Return the Coulomb phase of a partial wave.

        Parameters
        ----------
        l : int
            The partial wave, one of :attr:`partial_waves`.
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`\sigma_l = \arg\Gamma(l + 1 - iZ/k)`, rad, on the branch
            continuous in :math:`k` that vanishes as :math:`Z/k \to 0`.

        Raises
        ------
        ArgumentError
            If ``l`` is not a partial wave of the table, or a frequency is not finite
            or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap of the amplitude.
        """
        self._wave(l)
        w = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        k = np.sqrt(2 * self._electron_energy(w))
        return _coulomb_phase_au(l, k, self.charge).reshape(w.shape)

    def radial_dipole_au(
        self,
        l: int,  # noqa: E741 - the physicists' l
        omega_au: ArrayLike,
    ) -> Float[np.ndarray, "*shape"]:
        """Return the radial dipole of a partial wave, atomic units.

        Parameters
        ----------
        l : int
            The partial wave, one of :attr:`partial_waves`.
        omega_au : array_like
            Photon energy, hartree, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`R_l`, real and signed, energy-normalised (C2, C5), atomic units.

        Raises
        ------
        ArgumentError
            If ``l`` is not a partial wave of the table, or a photon energy is not
            finite or is at or below the threshold.
        UnavailableModelError
            If a photon energy lies beyond the table or in a gap of the amplitude.
        """
        self._wave(l)
        w = np.asarray(omega_au, dtype=float)
        return self._pieces_au(self._electron_energy(w))[l][0].reshape(w.shape)

    def radial_dipole(self, l: int, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:  # noqa: E741
        r"""Return the radial dipole of a partial wave, SI.

        Parameters
        ----------
        l : int
            The partial wave, one of :attr:`partial_waves`.
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`R_l`, real and signed, energy-normalised, m J\ :sup:`-1/2`.

        Raises
        ------
        ArgumentError
            If ``l`` is not a partial wave of the table, or a frequency is not finite
            or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap of the amplitude.
        """
        omega_au = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        return np.asarray(self.radial_dipole_au(l, omega_au) * _RADIAL_SI)

    def phase_shift(self, l: int, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:  # noqa: E741
        r"""Return the short-range phase shift of a partial wave.

        Parameters
        ----------
        l : int
            The partial wave, one of :attr:`partial_waves`.
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`\delta_l`, rad, continuous in energy (C3).

        Raises
        ------
        ArgumentError
            If ``l`` is not a partial wave of the table, or a frequency is not finite
            or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap of the amplitude.
        """
        self._wave(l)
        w = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        return self._pieces_au(self._electron_energy(w))[l][1].reshape(w.shape)

    def _wave(self, l: int) -> None:  # noqa: E741 - the physicists' l
        """Check that ``l`` is one of the table's partial waves.

        Parameters
        ----------
        l : int
            The partial wave asked for.

        Raises
        ------
        ArgumentError
            If it is not one of :attr:`partial_waves`.
        """
        if l not in self.partial_waves or isinstance(l, bool):
            msg = (
                f"{self.identity.name}: no partial wave {l!r}; the table's are "
                f"{self.partial_waves}"
            )
            raise ArgumentError(msg)

    def _identity_extras(self) -> Mapping[str, object]:
        """Return the conventions, which the record carries beside the fields.

        Returns
        -------
        Mapping
            ``{"conventions": CONVENTIONS}``.
        """
        return {"conventions": CONVENTIONS}


@dataclass(frozen=True, eq=False)
class HydrogenicTable(RecombinationTable):
    r"""The analytic table of a hydrogen-like ion's :math:`1s` orbital (OEP 12, 4.8).

    Built by :func:`hydrogenic`. The short-range phase shift vanishes, the total
    phase is :math:`\eta_1 = \arg\Gamma(2 - iZ/k)`, and the radial dipole is positive,
    :math:`R_1 = [3\sigma/(4\pi^2\alpha\omega)]^{1/2}` with

    .. math::

       \sigma = \frac{2^9\pi^2\alpha}{3Z^2} \Big(\frac{Z^2}{2\omega}\Big)^4\,
       \frac{\exp(-4\nu\,\mathrm{arccot}\,\nu)}{1 - \exp(-2\pi\nu)},
       \qquad \nu = Z/k,

    in atomic units. It is exact for the nonrelativistic atom with an infinitely heavy
    nucleus in the dipole approximation: the threshold is :math:`Z^2/2` hartree, not
    the measured ionisation energy, which the reduced mass lowers.

    It holds no field of its own: ``material``, ``subshell`` (``"1s"``), ``electrons``
    (1), ``charge`` (the nuclear charge :math:`Z`) and ``threshold_au``
    (:math:`Z^2/2`) are those of every table, and are checked to agree.
    """

    EVALUATION_VERSION: ClassVar[int] = EVALUATION_VERSION

    def __post_init__(self) -> None:
        """Take ownership, and check that the fields describe a hydrogen-like 1s.

        Raises
        ------
        DataError
            If the subshell is not ``1s``, the electrons are not 1, or the threshold
            is not :math:`Z^2/2` hartree.
        """
        super().__post_init__()
        if (
            self.subshell != "1s"
            or self.electrons != 1
            or self.threshold_au != self.charge**2 / 2
        ):
            msg = (
                f"a hydrogen-like table is the 1s of one electron with threshold "
                f"Z^2/2 hartree, got {self.subshell}, {self.electrons} electrons, "
                f"{self.threshold_au} hartree for Z = {self.charge}"
            )
            raise DataError(msg)

    @property
    def nuclear_charge(self) -> int:
        r"""The nuclear charge :math:`Z`: 1 for hydrogen, 2 for He\ :sup:`+`.

        Returns
        -------
        int
            :math:`Z`, which is also the residual charge.
        """
        return self.charge

    def _energy_range_au(self) -> tuple[float, float]:
        """Return the electron energies covered: every positive one.

        Returns
        -------
        tuple of float
            ``(0, inf)``, hartree.
        """
        return 0.0, math.inf

    def _amplitude_gaps_au(self) -> tuple[tuple[float, float, str], ...]:
        """Return the gaps of the amplitude: none.

        Returns
        -------
        tuple
            Empty.
        """
        return ()

    def _phase_gaps_au(self) -> tuple[tuple[float, float, str], ...]:
        """Return the gaps of the phase: none, the radial dipole is positive.

        Returns
        -------
        tuple
            Empty.
        """
        return ()

    def _pieces_au(
        self, energy: np.ndarray
    ) -> dict[int, tuple[np.ndarray, np.ndarray]]:
        """Return the radial dipole of section 4.8 and a vanishing phase shift.

        Parameters
        ----------
        energy : numpy.ndarray
            Electron energies, hartree, positive.

        Returns
        -------
        dict
            ``{1: (R_1, 0)}``, atomic units and rad.
        """
        z = self.charge
        omega = energy + self.threshold_au
        nu = z / np.sqrt(2 * energy)
        sigma = (
            2**9
            * math.pi**2
            * ALPHA
            / (3 * z**2)
            * (z**2 / (2 * omega)) ** 4
            * np.exp(-4 * nu * np.arctan(1 / nu))
            / -np.expm1(-2 * math.pi * nu)
        )
        radial = np.sqrt(3 * sigma / (4 * math.pi**2 * ALPHA * omega))
        return {1: (radial, np.zeros_like(energy))}

    def _bracket_phase(self, energy: np.ndarray) -> np.ndarray:
        r"""Return the phase of :math:`i R_1`, :math:`\pi/2` as :math:`R_1 > 0`.

        Parameters
        ----------
        energy : numpy.ndarray
            Electron energies, hartree.

        Returns
        -------
        numpy.ndarray
            :math:`\pi/2`, rad.
        """
        return np.full(energy.shape, math.pi / 2)

    def _identity_label(self) -> tuple[str, str, tuple[str, ...]]:
        """Return the table's name, material and sources: none, it is analytic.

        Returns
        -------
        tuple
            ``("photorecombination/hydrogenic/Z=<Z>", material, ())``.
        """
        return f"photorecombination/hydrogenic/Z={self.charge}", self.material, ()


@dataclass(frozen=True, eq=False, kw_only=True)
class PartialWaveTable(RecombinationTable):
    r"""Radial dipoles and phase shifts on a grid of electron energy.

    The amplitude, the cross-section and the asymmetry parameter are assembled from
    the pieces (OEP 12, sections 4.2 and 4.4), each interpolated linearly in electron
    energy :math:`\varepsilon = \hbar\omega - I_p` with :math:`I_p` the table's
    measured threshold. A table built by a caller has the status ``user``.

    The phase is that of the whole complex sum. On the grid it is unwrapped from the
    lowest energy upward. Where the amplitude vanishes at a grid energy (its modulus at
    most ``1e-12`` of its largest), or its phase changes by more than
    :math:`\pi/2` between two neighbouring grid energies, the amplitude passes through
    or near zero and the grid does not resolve its phase: those intervals are gaps of
    the phase, refused by :meth:`~RecombinationTable.phase` and not bridged by
    unwrapping.

    Attributes
    ----------
    material : str
        The species, or a label for a synthetic table.
    subshell : str
        The bound orbital, such as ``"3p"``.
    electrons : int
        :math:`N_{nl}`, the electrons the cross-section counts, at most
        :math:`2(2l+1)`.
    threshold_au : float
        The threshold the table is referred to, hartree, positive.
    energies : numpy.ndarray
        Electron energies of the grid, hartree, increasing from zero or above.
    radial_dipoles : Mapping of int to numpy.ndarray
        For each partial wave :math:`l \pm 1`, :math:`R_{l'}` at the grid's energies,
        energy-normalised, atomic units, real and signed (C1, C2, C5).
    phase_shifts : Mapping of int to numpy.ndarray
        For each partial wave, :math:`\delta_{l'}`, rad, continuous in energy (C3).
    potential : str
        The source record of the potential the pieces were calculated in, or a label.
    eigenvalue_au : float or None
        The potential's own binding energy of the orbital, hartree, where known.
    sources : tuple of str
        The source records the table rests on.
    amplitude_gaps : tuple of tuple
        ``(lower, upper, reason)``: open intervals of electron energy, hartree, inside
        the grid, where the table is refused.
    """

    EVALUATION_VERSION: ClassVar[int] = EVALUATION_VERSION

    energies: Float[np.ndarray, " n"]
    radial_dipoles: Mapping[int, Float[np.ndarray, " n"]]
    phase_shifts: Mapping[int, Float[np.ndarray, " n"]]
    potential: str = ""
    eigenvalue_au: float | None = None
    sources: tuple[str, ...] = ()
    amplitude_gaps: tuple[tuple[float, float, str], ...] = ()

    def __post_init__(self) -> None:
        """Take ownership, and check the grid and the pieces.

        Raises
        ------
        DataError
            If the fields every table declares are inconsistent, or the partial
            waves, the grid or the gaps are.
        """
        super().__post_init__()
        where = f"photorecombination table {self.material} {self.subshell}"
        waves = self.partial_waves
        if set(self.radial_dipoles) != set(waves) or set(self.phase_shifts) != set(
            waves
        ):
            msg = f"{where}: it needs the radial dipoles and phase shifts of {waves}"
            raise DataError(msg)
        grid = self.energies
        columns = [self.radial_dipoles[w] for w in waves]
        columns += [self.phase_shifts[w] for w in waves]
        if (
            grid.ndim != 1
            or len(grid) < 2
            or not np.all(np.isfinite(grid))
            or grid[0] < 0
            or np.any(np.diff(grid) <= 0)
            or any(c.shape != grid.shape or not np.all(np.isfinite(c)) for c in columns)
        ):
            msg = (
                f"{where}: the grid must be at least two finite electron energies, "
                "increasing from zero or above, with a finite value of each piece at "
                "each"
            )
            raise DataError(msg)
        edges = [float(grid[0])]
        for lower, upper, _ in self.amplitude_gaps:
            edges += [float(lower), float(upper)]
        edges.append(float(grid[-1]))
        if any(a >= b for a, b in itertools.pairwise(edges)):
            msg = f"{where}: its gaps must be disjoint, ascending and inside the grid"
            raise DataError(msg)

    @property
    def eigenvalue(self) -> float | None:
        """The potential's own binding energy of the orbital, J, where known.

        Returns
        -------
        float or None
            The binding energy, J.
        """
        return None if self.eigenvalue_au is None else self.eigenvalue_au * AU_ENERGY

    def _energy_range_au(self) -> tuple[float, float]:
        """Return the grid's span.

        Returns
        -------
        tuple of float
            The first and last grid energies, hartree.
        """
        return float(self.energies[0]), float(self.energies[-1])

    def _amplitude_gaps_au(self) -> tuple[tuple[float, float, str], ...]:
        """Return the gaps of the amplitude the table was built with.

        Returns
        -------
        tuple
            ``(lower, upper, reason)``, hartree.
        """
        return tuple((float(a), float(b), str(r)) for a, b, r in self.amplitude_gaps)

    def _pieces_au(
        self, energy: np.ndarray
    ) -> dict[int, tuple[np.ndarray, np.ndarray]]:
        """Return each wave's radial dipole and phase shift, interpolated linearly.

        Parameters
        ----------
        energy : numpy.ndarray
            Electron energies, hartree, within the grid.

        Returns
        -------
        dict
            ``{l': (R, delta)}``.
        """
        return {
            wave: (
                np.interp(energy, self.energies, self.radial_dipoles[wave]),
                np.interp(energy, self.energies, self.phase_shifts[wave]),
            )
            for wave in self.partial_waves
        }

    def _bracket(
        self, energy: np.ndarray, pieces: Mapping[int, tuple[np.ndarray, np.ndarray]]
    ) -> np.ndarray:
        r"""Return the complex sum of the waves less the lowest wave's Coulomb phase.

        Parameters
        ----------
        energy : numpy.ndarray
            Electron energies, hartree, non-negative.
        pieces : Mapping
            ``{l': (R, delta)}`` at those energies.

        Returns
        -------
        numpy.ndarray
            :math:`\sum_{l'} c_{l'} i^{l'} e^{i(\sigma_{l'} - \sigma_{l_0} +
            \delta_{l'})} R_{l'}`, finite at threshold.
        """
        l = self.angular_momentum  # noqa: E741 - the physicists' l
        waves = self.partial_waves
        relative = _coulomb_difference(waves, np.sqrt(2 * energy), self.charge)
        total = np.zeros(energy.shape, dtype=complex)
        for wave in waves:
            radial, shift = pieces[wave]
            weight = l if wave == l - 1 else l + 1
            total += weight * 1j**wave * np.exp(1j * (relative[wave] + shift)) * radial
        return total

    @functools.cached_property
    def _phase_grid(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return the unwrapped phase on the grid and where it is resolved.

        Returns
        -------
        tuple of numpy.ndarray
            The phase at each grid energy (rad, NaN where the amplitude vanishes), a
            boolean per node (the amplitude does not vanish) and a boolean per
            interval between nodes (the grid resolves the phase across it).
        """
        nodes = self._bracket(
            self.energies,
            {
                w: (self.radial_dipoles[w], self.phase_shifts[w])
                for w in self.partial_waves
            },
        )
        modulus = np.abs(nodes)
        alive = modulus > _ZERO_TOLERANCE * modulus.max()
        with np.errstate(divide="ignore", invalid="ignore"):
            steps = np.angle(nodes[1:] / nodes[:-1])
        resolved = alive[:-1] & alive[1:] & (np.abs(steps) <= _MAX_PHASE_STEP)
        phase = np.full(len(nodes), np.nan)
        for index in range(len(nodes)):
            if not alive[index]:
                continue
            if index > 0 and resolved[index - 1]:
                phase[index] = phase[index - 1] + steps[index - 1]
            else:
                phase[index] = np.angle(nodes[index])
        return phase, alive, resolved

    def _phase_gaps_au(self) -> tuple[tuple[float, float, str], ...]:
        """Return the runs of grid intervals across which the phase is not resolved.

        Returns
        -------
        tuple
            ``(lower, upper, reason)``, hartree.
        """
        _, alive, resolved = self._phase_grid
        gaps = []
        index = 0
        while index < len(resolved):
            if resolved[index]:
                index += 1
                continue
            start = index
            while index < len(resolved) and not resolved[index]:
                index += 1
            vanishes = not np.all(alive[start : index + 1])
            reason = (
                "the amplitude vanishes at a grid energy: its phase is not defined "
                "there and jumps by pi across it"
                if vanishes
                else "the phase changes by more than pi/2 between grid energies: the "
                "amplitude passes through or near zero and the grid does not resolve "
                "its phase"
            )
            gaps.append(
                (float(self.energies[start]), float(self.energies[index]), reason)
            )
        return tuple(gaps)

    def _bracket_phase(self, energy: np.ndarray) -> np.ndarray:
        """Return the unwrapped phase of the complex sum at checked energies.

        Parameters
        ----------
        energy : numpy.ndarray
            Electron energies, hartree, within the grid.

        Returns
        -------
        numpy.ndarray
            The phase, rad, on the branch of the grid's unwrapped phase.

        Raises
        ------
        UnavailableModelError
            If an energy lies in a gap of the phase.
        """
        phase, alive, resolved = self._phase_grid
        grid = self.energies
        # A grid energy given back in rad/s may come back a rounding error off its
        # node; within that slack it is the node, whose phase is defined.
        slack = _EDGE_SLACK * (self.threshold_au + float(grid[-1]))
        flat = energy.ravel()
        above = np.clip(np.searchsorted(grid, flat), 1, len(grid) - 1)
        nearest = np.where(
            grid[above] - flat < flat - grid[above - 1], above, above - 1
        )
        flat = np.where(np.abs(flat - grid[nearest]) <= slack, grid[nearest], flat)
        index = np.clip(
            np.searchsorted(self.energies, flat, side="right") - 1,
            0,
            len(self.energies) - 2,
        )
        # An energy is on a node, where the node's phase holds, or inside an interval,
        # where the grid's phase is interpolated as the guide to the branch.
        at_upper = flat == self.energies[index + 1]
        node = np.where(at_upper, index + 1, index)
        on_node = at_upper | (flat == self.energies[index])
        usable = np.where(on_node, alive[node], resolved[index])
        if not np.all(usable):
            msg = (
                f"{self.identity.name}: a photon frequency in a gap of the phase, "
                "where the amplitude passes through or near zero; the phase is "
                "refused there"
            )
            raise UnavailableModelError(msg)
        principal = np.angle(self._bracket(flat, self._pieces_au(flat)))
        lower, upper = self.energies[index], self.energies[index + 1]
        weight = (flat - lower) / (upper - lower)
        between = phase[index] + weight * (phase[index + 1] - phase[index])
        guide = np.where(on_node, phase[node], between)
        turns = np.round((guide - principal) / (2 * math.pi))
        return (principal + 2 * math.pi * turns).reshape(energy.shape)

    def _identity_label(self) -> tuple[str, str, tuple[str, ...]]:
        """Return the table's name, material and sources.

        Returns
        -------
        tuple
            ``("photorecombination/<material>/<subshell>/<potential>", material,
            sources)``.
        """
        label = self.potential or "user"
        return (
            f"photorecombination/{self.material}/{self.subshell}/{label}",
            self.material,
            tuple(self.sources),
        )


def hydrogenic(charge: int = 1) -> HydrogenicTable:
    r"""Return the analytic photorecombination table of a hydrogen-like ion.

    Parameters
    ----------
    charge : int, optional
        The nuclear charge: 1 for hydrogen, 2 for He\ :sup:`+`.

    Returns
    -------
    HydrogenicTable
        Its :math:`1s` table, exact for the nonrelativistic atom with an infinitely
        heavy nucleus, from the threshold :math:`Z^2/2` hartree upward; status
        ``validated``.

    Raises
    ------
    ArgumentError
        If the charge is not a positive integer.

    Examples
    --------
    >>> hydrogenic(2).identity.material, hydrogenic(2).electrons
    ('He+', 1)
    """
    if not _integer(charge, 1):
        msg = (
            "a hydrogen-like ion's nuclear charge must be a positive integer, "
            f"got {charge!r}"
        )
        raise ArgumentError(msg)
    return HydrogenicTable(
        material={1: "H", 2: "He+"}.get(charge, f"hydrogen-like Z={charge}"),
        subshell="1s",
        electrons=1,
        charge=charge,
        threshold_au=charge**2 / 2,
        status="validated",
        status_reason=(
            "analytic: the nonrelativistic hydrogen-like atom with an infinitely heavy "
            "nucleus in the dipole approximation (OEP 12, section 4.8)"
        ),
    )


def plane_wave_au(
    omega_au: ArrayLike, ionization_energy_au: ArrayLike, direction: int = 1
) -> Complex[np.ndarray, "*shape"]:
    r"""Return the plane-wave amplitude of a hydrogen-like 1s orbital, atomic units.

    Parameters
    ----------
    omega_au : array_like
        Photon energy, hartree, above the ionisation energy.
    ionization_energy_au : array_like
        The ionisation energy :math:`I_p = \kappa^2/2` that fixes the orbital,
        hartree, positive; broadcast with ``omega_au``.
    direction : int, optional
        The sign of the electron's momentum along the polarisation, +1 or -1.

    Returns
    -------
    numpy.ndarray
        :math:`\langle 1s|z|\mathbf k\rangle = \pm i\hat d(k)` with
        :math:`\hat d = 2^{7/2}\kappa^{5/2} k/[\pi (k^2 + \kappa^2)^3]` (C7), odd in
        the direction, :math:`a_0^{5/2}`.

    Raises
    ------
    ArgumentError
        If an energy is not finite, the ionisation energy is not positive, the photon
        energy is not above it, or the direction is not +1 or -1.

    Examples
    --------
    >>> complex(plane_wave_au(1.0, 0.5)).imag > 0
    True
    """
    sign = RecombinationTable._sign(direction)
    w = np.asarray(omega_au, dtype=float)
    ip = np.asarray(ionization_energy_au, dtype=float)
    if not (np.all(np.isfinite(w)) and np.all(np.isfinite(ip)) and np.all(ip > 0)):
        msg = (
            "plane_wave: the energies must be finite and the ionisation energy positive"
        )
        raise ArgumentError(msg)
    if np.any(w <= ip):
        msg = (
            "plane_wave: a photon energy at or below the ionisation energy, "
            "where k <= 0"
        )
        raise ArgumentError(msg)
    k = np.sqrt(2 * (w - ip))
    kappa = np.sqrt(2 * ip)
    d = 2**3.5 * kappa**2.5 * k / (math.pi * (k**2 + kappa**2) ** 3)
    return np.asarray(sign * 1j * d, dtype=complex)


def plane_wave(
    omega: ArrayLike, ionization_energy: ArrayLike, direction: int = 1
) -> Complex[np.ndarray, "*shape"]:
    r"""Return the plane-wave amplitude of a hydrogen-like 1s orbital, SI.

    Parameters
    ----------
    omega : array_like
        Photon angular frequency, rad/s, above the ionisation energy.
    ionization_energy : array_like
        The ionisation energy that fixes the orbital, J, positive; broadcast with
        ``omega``.
    direction : int, optional
        The sign of the electron's momentum along the polarisation, +1 or -1.

    Returns
    -------
    numpy.ndarray
        :math:`\pm i\hat d(k)` of C7, m\ :sup:`5/2`: the strong-field
        approximation's dipole in the convention of the tables, so that a ratio of a
        table's amplitude to it is formed in one convention (OEP 12, Q2).

    Raises
    ------
    ArgumentError
        If an energy is not finite, the ionisation energy is not positive, the photon
        energy is not above it, or the direction is not +1 or -1.
    """
    omega_au = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
    ip_au = np.asarray(ionization_energy, dtype=float) / AU_ENERGY
    return np.asarray(plane_wave_au(omega_au, ip_au, direction) * _AMPLITUDE_SI)


def _rare_gas(gas: Gas | str) -> Gas:
    """Return the rare gas a table is asked for, or refuse with the reason.

    Parameters
    ----------
    gas : Gas or str
        The species.

    Returns
    -------
    Gas
        One of He, Ne, Ar, Kr and Xe.

    Raises
    ------
    UnavailableModelError
        For a hydrogen-like ion (whose table is :func:`hydrogenic`), another ion or a
        molecule.
    OptmatError
        If ``gas`` names no species at all.
    """
    name = str(gas)
    if name in {"H", "He+"}:
        charge = 1 if name == "H" else 2
        msg = (
            f"{name} has no table here: its analytic table is "
            f"optmat.gas.photorecombination.hydrogenic(charge={charge})"
        )
        raise UnavailableModelError(msg)
    if name.endswith("+"):
        msg = (
            f"{name}: this module holds no ion other than a hydrogen-like one "
            "(hydrogenic(charge)); other ions belong to OEP 11"
        )
        raise UnavailableModelError(msg)
    species = as_gas(gas)
    if species not in _RARE_GASES:
        msg = (
            f"{species.value} is a molecule: its amplitude depends on orientation and "
            "on the nuclear geometry, and the module holds the rare gases only"
        )
        raise UnavailableModelError(msg)
    return species


def amplitudes(
    gas: Gas | str,
    source: str = "recommended",
    potential: str | None = None,
) -> RecombinationTable:
    """Return a gas's table of photorecombination amplitudes.

    ``amplitudes("He")`` returns helium's recommended table (:class:`MeasuredTable`,
    status ``provisional``): the measured cross-section of samson_1994 with the
    published phase shift of the 1skp 1P channel (mcgreevy_1977), from 25.13 to
    51.25 eV (OEP 12, phase 3). Every other gas is refused with the reason. Argon has
    no recommended complex amplitude, by the maintainer's decision on OEP 12, Q13: its
    measured modulus is :func:`modulus`, and its table of that modulus with the phase
    of the calculated table in Muller's potential (16.53 to 26.00 eV) is kept for
    comparison, status ``comparison``, and returned only by name,
    ``amplitudes("Ar", source="calculated_phase")``. Neon has no complex amplitude of
    any kind, by the same decision: its measured modulus is :func:`modulus`, and its
    one calculated phase fails the gate. A calculated table, one-electron
    and kept for comparison (status ``comparison``), is returned when asked for by
    name: He, Ne and Ar in Tong and Lin's potential (``"tong_2005"``) and Ar in
    Muller's (``"muller_1999"``). The analytic table of a hydrogen-like ion is
    :func:`hydrogenic`. No table asked for by name is ever returned in place of a
    recommended one.

    Parameters
    ----------
    gas : Gas or str
        The species: one of the rare gases He, Ne, Ar, Kr and Xe.
    source : str, optional
        ``"recommended"``, the measured modulus with a phase, where the maintainer has
        made one recommended; ``"calculated"``, a one-electron table in a named
        potential; or ``"calculated_phase"``, the measured modulus with a calculated
        table's phase where that table is kept for comparison (argon).
    potential : str or None, optional
        The source record of the potential of a calculated table, or of the phase of a
        ``"calculated_phase"`` table; it may be omitted where the gas has one.

    Returns
    -------
    RecombinationTable
        The recommended table or the ``"calculated_phase"`` table
        (:class:`MeasuredTable`), or the calculated table (:class:`CalculatedTable`),
        with its potential, the measured threshold, the potential's eigenvalue and the
        gate of each partial wave recorded.

    Raises
    ------
    ArgumentError
        If ``source`` is not one of the three, a potential is named for the
        recommended table, or a calculated table is asked for without a potential
        where the gas has two.
    UnavailableModelError
        For the recommended table of every gas but helium, or of helium if its phase
        failed the gate; for a calculated table of a gas with none, or in a potential
        the gas does not have; for a ``"calculated_phase"`` table of a gas with none,
        or in another potential; for a molecule; for an ion (a hydrogen-like one is
        :func:`hydrogenic`).
    OptmatError
        If ``gas`` names no species at all.

    Examples
    --------
    >>> table = amplitudes("Ar", source="calculated", potential="muller_1999")
    >>> table.identity.status, table.partial_waves, table.gate_passed
    ('comparison', (0, 2), True)
    >>> helium = amplitudes("He")
    >>> helium.identity.status, helium.identity.name
    ('provisional', 'photorecombination/He/1s/recommended')
    """
    if source not in _SOURCES:
        msg = f"source must be one of {_SOURCES}, got {source!r}"
        raise ArgumentError(msg)
    if source == "recommended" and potential is not None:
        msg = (
            "a potential selects a calculated table; the recommended table has none "
            "(pass source='calculated')"
        )
        raise ArgumentError(msg)
    species = _rare_gas(gas)
    if source == "calculated":
        return _calculated(species, potential)
    if source == "calculated_phase":
        return _calculated_phase(species, potential)
    entry = _measured_entry(species)
    decision = None if entry is None else _decision(entry)
    if decision == "recommended":
        return _measured_table(species)
    if entry is not None and decision == "comparison":
        msg = (
            f"{species.value} has no recommended photorecombination table: "
            f"{entry['decision']}. Its measured modulus on the axis is "
            f'modulus("{species.value}"); the measured modulus with the calculated '
            "phase is kept for comparison as "
            f'amplitudes("{species.value}", source="calculated_phase")'
        )
        raise UnavailableModelError(msg)
    if entry is not None:
        msg = (
            f"{species.value} has no recommended photorecombination table: "
            f"{entry['decision']}. Its measured modulus on the axis is "
            f'modulus("{species.value}"); {_no_recommended(species)}'
        )
        raise UnavailableModelError(msg)
    msg = (
        f"{species.value} has no recommended photorecombination table: "
        f"{_no_recommended(species)}. The module holds the analytic hydrogen-like "
        "table, hydrogenic(charge)"
    )
    raise UnavailableModelError(msg)


def modulus(gas: Gas | str) -> "ModulusTable":
    """Return a gas's measured modulus of the photorecombination amplitude.

    The modulus on the axis from measurement alone (:class:`ModulusTable`, status
    ``provisional``; OEP 12, section 4.5, and Q13): helium's from the threshold
    (24.587 eV) to 59.00 eV, from the cross-section of samson_1994; argon's from
    16.53 to 26.00 eV, from the cross-section of samson_2002 and the asymmetry
    parameter of holland_1982, continued from 24.80 eV by that digitised from
    houlgate_1976; neon's from 22.41 to 102.90 eV, from the 2p partial cross-section
    of bizau_1995 and the asymmetry parameter digitised from codling_1976, refused
    from 42 to 54 eV over the 2s -> np and doubly excited resonances (a gap). No
    calculated quantity enters it, and it has no phase. Krypton and xenon are refused
    with what each lacks.

    Parameters
    ----------
    gas : Gas or str
        The species: one of the rare gases He, Ne, Ar, Kr and Xe.

    Returns
    -------
    ModulusTable
        The table.

    Raises
    ------
    UnavailableModelError
        For a rare gas without the measurements, a molecule, or an ion (a
        hydrogen-like one is :func:`hydrogenic`, whose amplitude is exact).
    DataError
        If a measured input is refused: a dataset read from a figure's image
        without its recorded approval, or one that fails its cross-check (data rule 8).
    OptmatError
        If ``gas`` names no species at all.

    Examples
    --------
    >>> argon = modulus("Ar")
    >>> argon.identity.status, argon.identity.name, hasattr(argon, "phase")
    ('provisional', 'photorecombination/Ar/3p/modulus', False)
    >>> neon = modulus("Ne")
    >>> len(neon.intervals), [gap.quantity for gap in neon.gaps]
    (2, ['amplitude'])
    """
    species = _rare_gas(gas)
    if _measured_entry(species) is None:
        msg = (
            f"{species.value} has no measured photorecombination modulus: "
            f"{_no_modulus(species)}"
        )
        raise UnavailableModelError(msg)
    return _modulus_table(species)


# == OEP 12, phase 2: the calculated tables and the gate on the threshold phase ========

_CALCULATED_FILE: Final = GAS_DATA_DIRECTORY / "photorecombination.toml"
"""The gases, potentials and gate levels of the calculated tables."""
_CALCULATED_DIRECTORY: Final = GAS_DATA_DIRECTORY / "models" / "photorecombination"
_RECORD_FORMAT: Final = 1
"""The layout of the stored records that this module reads."""
_RENAMED_POTENTIALS: Final = {
    "higuet_2011": (
        "Muller's argon potential is selected by its own source record, "
        "potential='muller_1999'; higuet_2011 reproduces it and is the validator of "
        "the table (OEP 12, phase 2)"
    ),
}
"""Potential names that select nothing, with the name that does."""


@dataclass(frozen=True)
class ThresholdGate:
    r"""The gate on the threshold phase of one partial wave (OEP 12, V7).

    The short-range phase shift at threshold, :math:`\delta_{l'}(0)`, against
    :math:`\pi` times the quantum defect :math:`\mu` of NIST's levels of the Rydberg
    series it continues, modulo :math:`\pi` (measured levels for neon and argon; for
    helium NIST gives semi-empirical values, in square brackets). The defect is the
    (2J+1)-weighted mean over the levels of one configuration, each referred to its
    own ion core's threshold, and the scatter is :math:`\pi` times their weighted
    standard deviation.

    Attributes
    ----------
    wave : int
        The partial wave :math:`l'`.
    threshold_phase : float
        :math:`\delta_{l'}(0)` of the potential, rad.
    defect : float
        The weighted mean quantum defect :math:`\mu`.
    measured_phase : float
        :math:`\pi\mu` modulo :math:`\pi`, rad, in :math:`[0, \pi)`.
    scatter : float
        :math:`\pi` times the weighted standard deviation of the defects, rad.
    tolerance : float
        The gate, rad: 0.05 rad plus the scatter.
    distance : float
        :math:`|\delta_{l'}(0) - \pi\mu|` modulo :math:`\pi`, rad, in
        :math:`[0, \pi/2]`. For a published phase that starts above threshold (the
        gate of a recommended table, OEP 12 phase 3) it is the larger of the
        distances of :attr:`threshold_phase`, the linear extrapolation to threshold,
        and of the first published row, so it can exceed the distance recomputed from
        :attr:`threshold_phase` alone.
    passed : bool
        ``distance <= tolerance``.
    levels : tuple of str
        The curated NIST levels, ``nist_asd_2026/<dataset>``.
    """

    wave: int
    threshold_phase: float
    defect: float
    measured_phase: float
    scatter: float
    tolerance: float
    distance: float
    passed: bool
    levels: tuple[str, ...]


@dataclass(frozen=True, eq=False)
class CalculatedTable(PartialWaveTable):
    """A one-electron table in a curated potential, kept for comparison (table A).

    The radial dipoles and short-range phase shifts of the valence subshell, solved in
    a local potential from its source record by ``tools/photorecombination``, referred
    to the measured threshold (OEP 12, sections 6 and 7). Its status is
    ``comparison``: :func:`amplitudes` returns it only when asked for with
    ``source="calculated"``, never in place of a recommended table.

    Attributes
    ----------
    gate : tuple of ThresholdGate
        The gate on the threshold phase of each partial wave (V7).
    solver : str
        The solver script and its version, the grids, and the convergence and the
        agreement of the length and velocity forms that the build reached.
    """

    EVALUATION_VERSION: ClassVar[int] = EVALUATION_VERSION

    gate: tuple[ThresholdGate, ...] = ()
    solver: str = ""

    @property
    def gate_passed(self) -> bool:
        """Whether the phase of every partial wave passes the gate of V7.

        Returns
        -------
        bool
            True if each wave's threshold phase is within its tolerance.
        """
        return all(result.passed for result in self.gate)


@functools.cache
def _calculated_configuration() -> dict[str, object]:
    """Return the configuration of the calculated tables, parsed.

    Returns
    -------
    dict
        Its tables, by gas.
    """
    with _CALCULATED_FILE.open("rb") as handle:
        return tomllib.load(handle)


def _potentials(species: Gas) -> tuple[str, ...]:
    """Return the potentials a gas has a calculated table in.

    Parameters
    ----------
    species : Gas
        The gas.

    Returns
    -------
    tuple of str
        The potentials' source records, in the configuration's order.
    """
    entry = _calculated_configuration().get(species.value)
    if not isinstance(entry, dict):
        return ()
    return tuple(entry["potentials"])


def _gate(item: Mapping[str, object]) -> ThresholdGate:
    """Return a stored gate result.

    Parameters
    ----------
    item : Mapping
        One entry of a record's ``gate``.

    Returns
    -------
    ThresholdGate
        The result.
    """
    return ThresholdGate(
        wave=int(item["wave"]),  # type: ignore[arg-type]
        threshold_phase=float(item["threshold_phase"]),  # type: ignore[arg-type]
        defect=float(item["defect"]),  # type: ignore[arg-type]
        measured_phase=float(item["measured_phase"]),  # type: ignore[arg-type]
        scatter=float(item["scatter"]),  # type: ignore[arg-type]
        tolerance=float(item["tolerance"]),  # type: ignore[arg-type]
        distance=float(item["distance"]),  # type: ignore[arg-type]
        passed=bool(item["passed"]),
        levels=tuple(str(level) for level in item["levels"]),  # type: ignore[attr-defined]
    )


def _solver_description(record: Mapping[str, object]) -> str:
    """Return the solver, grids and convergence of a stored record, as text.

    Parameters
    ----------
    record : Mapping
        The stored record.

    Returns
    -------
    str
        One line the identity carries.
    """
    solver: dict = record["solver"]  # type: ignore[assignment]
    grid: dict = record["grid"]  # type: ignore[assignment]
    k: dict = record["wavenumbers"]  # type: ignore[assignment]
    check: dict = record["convergence"]  # type: ignore[assignment]
    velocity: dict = record["velocity_form"]  # type: ignore[assignment]
    worst_dipole = max(check["radial_dipoles"].values())
    worst_phase = max(check["phase_shifts"].values())
    return (
        f"{solver['script']} version {solver['version']}: Numerov, radial step "
        f"{grid['step']} bohr to {grid['extent']} bohr, matched to Coulomb functions "
        f"at {grid['matching']} bohr; wavenumbers 0 to {k['maximum']} by {k['step']} "
        f"atomic units; against step {check['grid']['step']} bohr matched at "
        f"{check['grid']['matching']} bohr the radial dipoles agree to "
        f"{worst_dipole:.1e} of their largest and the phase shifts to "
        f"{worst_phase:.1e} rad; the velocity form to {max(velocity.values()):.1e}"
    )


def _first_value(key: str) -> float:
    """Return the first value of a curated dataset, in its quantity's SI unit.

    Parameters
    ----------
    key : str
        The dataset, ``<source>/<id>``.

    Returns
    -------
    float
        Its first scaled value.
    """
    from optmat._catalogue import dataset  # noqa: PLC0415 - read when first asked

    return float(dataset(key).scaled_values()[0])


def _threshold_au(key: str) -> float:
    """Return a measured ionisation energy, curated in eV, in hartree.

    Parameters
    ----------
    key : str
        The dataset of the threshold, such as ``"nist_asd_2026/ie_Ar_I"``.

    Returns
    -------
    float
        The threshold, hartree.
    """
    return _first_value(key) * E_CHARGE / AU_ENERGY


@functools.cache
def _calculated_table(species: Gas, potential: str) -> CalculatedTable:
    """Return a stored calculated table.

    Parameters
    ----------
    species : Gas
        The gas.
    potential : str
        The potential's source record.

    Returns
    -------
    CalculatedTable
        The table of ``data/gas/models/photorecombination/<gas>_<potential>.json``.

    Raises
    ------
    DataError
        If the record is missing or holds another table or format.
    """
    path = _CALCULATED_DIRECTORY / f"{species.value}_{potential}.json"
    if not path.is_file():
        msg = (
            f"{path.name}: the calculated photorecombination table is missing; build it"
        )
        raise DataError(msg)
    record = json.loads(path.read_text(encoding="utf-8"))
    if (record.get("format"), record.get("gas"), record.get("potential")) != (
        _RECORD_FORMAT,
        species.value,
        potential,
    ):
        msg = f"{path.name} holds another table or format"
        raise DataError(msg)
    entry: dict = _calculated_configuration()[species.value]  # type: ignore[assignment]
    threshold_au = _threshold_au(record["threshold"])
    return CalculatedTable(
        material=species.value,
        subshell=record["subshell"],
        electrons=record["electrons"],
        charge=1,
        threshold_au=threshold_au,
        energies=np.asarray(record["energies"], dtype=float),
        radial_dipoles={
            int(w): np.asarray(v, dtype=float)
            for w, v in record["radial_dipoles"].items()
        },
        phase_shifts={
            int(w): np.asarray(v, dtype=float)
            for w, v in record["phase_shifts"].items()
        },
        potential=potential,
        eigenvalue_au=float(record["eigenvalue"]),
        sources=(potential, record["threshold"].partition("/")[0]),
        gate=tuple(_gate(item) for item in record["gate"]),
        solver=_solver_description(record),
        status="comparison",
        status_reason=str(entry["status_reason"]),
    )


def _calculated(species: Gas, potential: str | None) -> CalculatedTable:
    """Return the calculated table :func:`amplitudes` was asked for.

    Parameters
    ----------
    species : Gas
        A rare gas.
    potential : str or None
        The potential's source record, or None.

    Returns
    -------
    CalculatedTable
        The table.

    Raises
    ------
    ArgumentError
        If no potential is named and the gas has two.
    UnavailableModelError
        If the gas has no calculated table, or none in the potential named.
    """
    available = _potentials(species)
    if not available:
        named = f" in the potential {potential!r}" if potential is not None else ""
        msg = (
            f"{species.value} has no calculated photorecombination table{named}: the "
            "one-electron tables are built for He, Ne and Ar (OEP 12, phase 2)"
        )
        raise UnavailableModelError(msg)
    if potential is None:
        if len(available) > 1:
            msg = (
                f"{species.value} has calculated tables in the potentials "
                f"{list(available)}; name one with potential=..., no potential is a "
                "default"
            )
            raise ArgumentError(msg)
        potential = next(iter(available))
    if potential not in available:
        hint = _RENAMED_POTENTIALS.get(potential, "")
        msg = (
            f"{species.value} has no calculated photorecombination table in the "
            f"potential {potential!r}; its potentials are {list(available)}"
            + (f": {hint}" if hint else "")
        )
        raise UnavailableModelError(msg)
    return _calculated_table(species, potential)


def _gate_clause(species: Gas, potential: str) -> tuple[str, bool]:
    """Return what the gate of V7 says of one calculated table, and whether it passed.

    Parameters
    ----------
    species : Gas
        A rare gas with calculated tables.
    potential : str
        One of its potentials.

    Returns
    -------
    tuple
        The clause, and True if the phase of every partial wave passed the gate. A
        record that cannot be read gives a clause that says so, and False.
    """
    try:
        table = _calculated_table(species, potential)
    except DataError as error:
        return f"the table in the potential {potential} cannot be read ({error})", False
    failed = [result for result in table.gate if not result.passed]
    head = f"the phase calculated in the potential {potential}"
    if not failed:
        return f"{head} passes the gate on the threshold phase", True
    details = [
        f"by {result.distance:.3f} rad against {result.tolerance:.3g} rad"
        for result in failed
    ]
    if len(table.gate) == 1:
        return f"{head} fails the gate on the threshold phase, {details[0]}", False
    waves = " and ".join(
        f"the {'spdfghik'[result.wave]} wave, {detail}"
        for result, detail in zip(failed, details, strict=True)
    )
    return f"{head} fails the gate on the threshold phase for {waves}", False


def _no_recommended(species: Gas) -> str:
    """Return why a rare gas has no recommended table, naming the comparison.

    Parameters
    ----------
    species : Gas
        A rare gas.

    Returns
    -------
    str
        The reason, with the gate's verdict on each calculated table there is and the
        call that returns it.
    """
    available = _potentials(species)
    if not available:
        return _NO_TABLE[species]
    clauses = [_gate_clause(species, potential) for potential in available]
    verdicts = "; ".join(text for text, _ in clauses) + " (OEP 12, V7)"
    calls = " or ".join(
        f'amplitudes("{species.value}", source="calculated", potential="{p}")'
        for p in available
    )
    tables = "table is" if len(available) == 1 else "tables are"
    comparison = f"the one-electron {tables} available for comparison as {calls}"
    # Helium's recommended phase is a published one, so a failed calculated phase
    # alone does not explain its absence.
    if species is not Gas.He and not any(passed for _, passed in clauses):
        return f"no calculated phase passes the gate; {verdicts}; {comparison}"
    return f"no recommended table is configured for it; {verdicts}; {comparison}"


# == OEP 12, phase 3: the measured modulus and the recommended tables (table E) ========

_RECOMMENDED_FILE: Final = GAS_DATA_DIRECTORY / "photorecombination_recommended.toml"
"""The curated inputs of the recommended tables."""
_MEGABARN: Final = 1e-22
"""One megabarn, m^2."""
_NO_SAMPLE: Final = (
    "no sample between the last smooth point and the first resonance (OEP 12, "
    "section 5)"
)
_NO_PIECES: Final = (
    "a recommended table holds the measured modulus on the axis and a phase, not a "
    "pair of radial dipoles and phase shifts; the calculated table has them "
    "(OEP 12, section 6)"
)


@dataclass(frozen=True)
class _MeasuredCrossSection:
    r"""A measured cross-section of a subshell, below its first resonance.

    The samples below the first resonance are the nodes; between them the cross-section
    is interpolated linearly in the logarithms of cross-section and photon energy, the
    rule of :mod:`optmat.gas.euv`, and its relative uncertainty linearly in photon
    energy. A sample at or above the resonance, such as a measured point inside a
    window, is never a node (OEP 12, section 5).

    Attributes
    ----------
    energies : numpy.ndarray
        Photon energies of the nodes, hartree, increasing.
    values : numpy.ndarray
        The cross-section there, :math:`a_0^2`, counting the subshell's electrons.
    relative : numpy.ndarray
        Its relative uncertainty there, as stated (factor 1 where no level is stated).
    resonance : float
        The photon energy of the first resonance, hartree.
    """

    energies: np.ndarray
    values: np.ndarray
    relative: np.ndarray
    resonance: float

    def refusal(self, omega_au: np.ndarray) -> str | None:
        """Return why photon energies lie beyond the nodes, or None if none does.

        Parameters
        ----------
        omega_au : numpy.ndarray
            Photon energies, hartree.

        Returns
        -------
        str or None
            The reason for the first energy beyond the nodes.
        """
        low, high = float(self.energies[0]), float(self.energies[-1])
        if np.any(omega_au < low):
            return "below the first sample of the measured cross-section"
        if np.any((omega_au > high) & (omega_au < self.resonance)):
            return _NO_SAMPLE
        if np.any(omega_au > high):
            return (
                "at or above the first resonance, where the cross-section of the "
                "subshell is not the measured total (OEP 12, section 5)"
            )
        return None

    def __call__(self, omega_au: np.ndarray) -> np.ndarray:
        """Return the cross-section at photon energies within the nodes.

        Parameters
        ----------
        omega_au : numpy.ndarray
            Photon energies, hartree.

        Returns
        -------
        numpy.ndarray
            The cross-section, :math:`a_0^2`.

        Raises
        ------
        UnavailableModelError
            If an energy lies beyond the nodes, with the reason.
        """
        reason = self.refusal(omega_au)
        if reason is not None:
            msg = f"the measured cross-section: a photon energy {reason}"
            raise UnavailableModelError(msg)
        return np.exp(
            np.interp(np.log(omega_au), np.log(self.energies), np.log(self.values))
        )

    def uncertainty(self, omega_au: np.ndarray) -> np.ndarray:
        """Return the relative uncertainty, as stated, at photon energies.

        Parameters
        ----------
        omega_au : numpy.ndarray
            Photon energies, hartree, within the nodes.

        Returns
        -------
        numpy.ndarray
            The relative uncertainty, interpolated linearly in photon energy.
        """
        return np.interp(omega_au, self.energies, self.relative)


def _measured_cross_section(
    energies_ev: np.ndarray,
    values_mb: np.ndarray,
    relative: np.ndarray,
    resonance_ev: float,
) -> _MeasuredCrossSection:
    """Return a measured cross-section from its samples, below the first resonance.

    Parameters
    ----------
    energies_ev : numpy.ndarray
        The samples' photon energies, eV, increasing.
    values_mb : numpy.ndarray
        The cross-section, Mb.
    relative : numpy.ndarray
        Its relative uncertainty, as stated (factor 1 where no level is stated).
    resonance_ev : float
        The first resonance, eV: samples at or above it are dropped.

    Returns
    -------
    _MeasuredCrossSection
        The nodes, in atomic units.

    Raises
    ------
    DataError
        If fewer than two samples lie below the resonance, or one is not positive.
    """
    below = energies_ev < resonance_ev
    to_au = E_CHARGE / AU_ENERGY
    values = values_mb[below] * _MEGABARN / BOHR_RADIUS**2
    if below.sum() < 2 or np.any(values <= 0):
        msg = "a measured cross-section needs two positive samples below its resonance"
        raise DataError(msg)
    return _MeasuredCrossSection(
        energies=energies_ev[below] * to_au,
        values=values,
        relative=relative[below],
        resonance=resonance_ev * to_au,
    )


# The measured modulus on the axis and what it rests on (OEP 12, 4.5 and 4.10): the
# one implementation of the measured cross-section, the measured asymmetry parameter,
# the modulus the identity of section 4.5 gives from them, its relative uncertainty and
# the checks on their nodes, called by MeasuredTable and ModulusTable alike.


def _measured_shell(table: "MeasuredTable | ModulusTable") -> tuple[int, float]:
    """Return the subshell's ``l`` and the occupancy of its sublevel ``m = 0``.

    Parameters
    ----------
    table : MeasuredTable or ModulusTable
        The table whose measured inputs are used.

    Returns
    -------
    tuple
        :math:`l`, and :math:`g = N_{nl}/(2l+1)` (OEP 12, 4.5).
    """
    orbital = _angular_l(table.subshell, type(table).__name__)
    return orbital, table.electrons / (2 * orbital + 1)


def _check_measured(
    table: "MeasuredTable | ModulusTable",
    where: str,
    gaps: tuple[tuple[float, float, str], ...],
    *,
    from_threshold: bool,
) -> tuple[float, float]:
    """Check the range, the measured inputs' nodes and the gaps.

    Parameters
    ----------
    table : MeasuredTable or ModulusTable
        The table whose measured inputs are used.
    where : str
        The table, for the message.
    gaps : tuple
        ``(lower, upper, reason)``: electron energies, hartree, refused inside
        the range.
    from_threshold : bool
        Whether the range may start at the threshold (excluded) rather than above.

    Returns
    -------
    tuple of float
        The range's ends, electron energies, hartree.

    Raises
    ------
    DataError
        If the range is empty, infinite or starts below the threshold (or at it,
        unless ``from_threshold``); a set of nodes does not cover it, is not
        increasing or has a non-finite value; a cross-section is not positive; a
        ``p`` shell has no asymmetry parameter or an ``s`` shell has one; or the
        gaps are not disjoint, ascending and inside the range.
    """
    low, high = (float(e) for e in table.energy_range)
    if not ((low >= 0 if from_threshold else low > 0) and low < high < math.inf):
        msg = f"{where}: the range must be finite electron energies above threshold"
        raise DataError(msg)
    omega = (table.threshold_au + low, table.threshold_au + high)
    _check_nodes(
        where,
        "cross-section",
        table.cross_section_energies,
        (table.cross_sections, table.cross_section_uncertainties),
        omega,
    )
    if np.any(table.cross_sections <= 0):
        msg = f"{where}: the cross-section must be positive at every node"
        raise DataError(msg)
    p_shell = _measured_shell(table)[0] > 0
    if p_shell != (len(table.asymmetry_energies) > 0):
        msg = f"{where}: a p shell needs a measured asymmetry parameter, and only it"
        raise DataError(msg)
    if p_shell:
        _check_nodes(
            where,
            "asymmetry parameter",
            table.asymmetry_energies,
            (table.asymmetries, table.asymmetry_uncertainties),
            omega,
        )
    edges = [low]
    for lower, upper, _ in gaps:
        edges += [float(lower), float(upper)]
    edges.append(high)
    if any(a >= b for a, b in itertools.pairwise(edges)):
        msg = f"{where}: its gaps must be disjoint, ascending and inside the range"
        raise DataError(msg)
    return low, high


def _check_nodes(
    where: str,
    name: str,
    grid: np.ndarray,
    columns: tuple[np.ndarray, ...],
    span: tuple[float, float],
) -> None:
    """Check one set of nodes: increasing, finite, and covering a span.

    Parameters
    ----------
    where : str
        The table, for the message.
    name : str
        What the nodes hold.
    grid : numpy.ndarray
        The nodes' abscissae.
    columns : tuple of numpy.ndarray
        The values at the nodes.
    span : tuple of float
        The interval the nodes must cover, on the same axis.

    Raises
    ------
    DataError
        If they are fewer than two, not increasing, not finite, of the wrong
        shape, or do not cover the span.
    """
    if (
        grid.ndim != 1
        or len(grid) < 2
        or not np.all(np.isfinite(grid))
        or np.any(np.diff(grid) <= 0)
        or any(c.shape != grid.shape or not np.all(np.isfinite(c)) for c in columns)
        or grid[0] > span[0]
        or grid[-1] < span[1]
    ):
        msg = (
            f"{where}: the nodes of the {name} must be at least two finite, "
            "increasing abscissae covering the range, with a finite value at each"
        )
        raise DataError(msg)


def _explained(
    table: "MeasuredTable | ModulusTable",
    error: UnavailableModelError,
    omega_au: ArrayLike,
) -> UnavailableModelError:
    """Return a refusal with the reasons the table ends where it does.

    Parameters
    ----------
    table : MeasuredTable or ModulusTable
        The table whose measured inputs are used.
    error : UnavailableModelError
        The refusal of photon energies beyond the range or in a gap.
    omega_au : array_like
        The photon energies, hartree.

    Returns
    -------
    UnavailableModelError
        The refusal with the reason of each end that the energies pass
        (:attr:`limits`), or ``error`` itself if they pass none.
    """
    energy = np.asarray(omega_au, dtype=float) - table.threshold_au
    low, high = (float(e) for e in table.energy_range)
    below, above = table.limits
    reasons = [below] * bool(below and np.any(energy < low))
    reasons += [above] * bool(above and np.any(energy > high))
    if not reasons:
        return error
    return UnavailableModelError(f"{error}: {'; '.join(reasons)}")


def _table_cross_section(
    table: "MeasuredTable | ModulusTable", omega: np.ndarray
) -> np.ndarray:
    r"""Return the measured cross-section, interpolated in log-log.

    Parameters
    ----------
    table : MeasuredTable or ModulusTable
        The table whose measured inputs are used.
    omega : numpy.ndarray
        Photon energies, hartree, within the range.

    Returns
    -------
    numpy.ndarray
        :math:`\sigma`, :math:`a_0^2`.
    """
    grid = np.log(table.cross_section_energies)
    return np.exp(np.interp(np.log(omega), grid, np.log(table.cross_sections)))


def _measured_beta(
    table: "MeasuredTable | ModulusTable", omega: np.ndarray
) -> np.ndarray:
    r"""Return the measured asymmetry parameter, or 2 for an ``s`` shell.

    Parameters
    ----------
    table : MeasuredTable or ModulusTable
        The table whose measured inputs are used.
    omega : numpy.ndarray
        Photon energies, hartree, within the range.

    Returns
    -------
    numpy.ndarray
        :math:`\beta`, interpolated linearly in photon energy.
    """
    if _measured_shell(table)[0] == 0:
        return np.full(omega.shape, 2.0)
    return np.interp(omega, table.asymmetry_energies, table.asymmetries)


def _measured_modulus(
    table: "MeasuredTable | ModulusTable", energy: np.ndarray
) -> np.ndarray:
    r"""Return the measured modulus on the axis at checked electron energies.

    Parameters
    ----------
    table : MeasuredTable or ModulusTable
        The table whose measured inputs are used.
    energy : numpy.ndarray
        Electron energies, hartree, within the range.

    Returns
    -------
    numpy.ndarray
        :math:`|D_\mathrm{rec}|`, :math:`a_0^{5/2}` (OEP 12, 4.5).
    """
    omega = energy + table.threshold_au
    k = np.sqrt(2 * energy)
    weight = _table_cross_section(table, omega) * (1 + _measured_beta(table, omega))
    occupancy = _measured_shell(table)[1]
    return np.sqrt(weight / (16 * math.pi**3 * occupancy * ALPHA * omega * k))


def _measured_uncertainty(
    table: "MeasuredTable | ModulusTable", photon: np.ndarray
) -> np.ndarray:
    r"""Return the relative uncertainty of the modulus at checked photon energies.

    Parameters
    ----------
    table : MeasuredTable or ModulusTable
        The table whose measured inputs are used.
    photon : numpy.ndarray
        Photon energies, hartree, within the range.

    Returns
    -------
    numpy.ndarray
        :math:`\tfrac12[(\delta\sigma/\sigma)^2 + (\delta\beta/(1+\beta))^2]^{1/2}`
        (OEP 12, 4.10), the stated uncertainties interpolated linearly in photon
        energy.
    """
    relative = np.interp(
        photon, table.cross_section_energies, table.cross_section_uncertainties
    )
    if _measured_shell(table)[0] == 0:
        return relative / 2
    spread = np.interp(photon, table.asymmetry_energies, table.asymmetry_uncertainties)
    beta = _measured_beta(table, photon)
    return np.hypot(relative, spread / (1 + beta)) / 2


@dataclass(frozen=True, eq=False)
class MeasuredTable(RecombinationTable):
    r"""The measured modulus on the axis with a phase (table E).

    Helium's recommended table, and argon's table kept for comparison
    (``amplitudes("Ar", source="calculated_phase")``, OEP 12, Q13); the measured
    modulus alone is :class:`ModulusTable`.

    The modulus is the measured one through the identity of OEP 12, section 4.5,

    .. math:: |D_\mathrm{rec}| = \left[\frac{\sigma(1 + \beta)}
       {16\pi^3 g\,\alpha\,\omega k}\right]^{1/2},

    with the measured partial cross-section :math:`\sigma` (interpolated linearly in
    the logarithms of cross-section and photon energy) and, for a :math:`p` shell, the
    measured asymmetry parameter :math:`\beta` (linearly in photon energy); for an
    :math:`s` shell :math:`\beta = 2`. The phase is either that of a calculated table
    at the same electron energy (:attr:`phase_table`), or, for an :math:`s` shell,
    :math:`\sigma_{l'} + \pi/2 + \delta_{l'} + \arg R_{l'}` from a published phase shift
    interpolated linearly in electron energy (:attr:`phase_energies`,
    :attr:`bracket_phases`). The table holds no radial dipoles:
    :meth:`~RecombinationTable.radial_dipole` and
    :meth:`~RecombinationTable.phase_shift` raise, and
    :meth:`~RecombinationTable.cross_section` and :meth:`asymmetry_parameter` return
    the measurements the modulus rests on.

    Built by :func:`amplitudes`: helium's has the status ``provisional`` (OEP 12,
    section 7); argon's, ``comparison``, is returned only by name.

    Attributes
    ----------
    energy_range : tuple of float
        The electron energies the table covers, hartree: where the measurements and
        the phase all exist.
    cross_section_energies : numpy.ndarray
        Photon energies of the cross-section's nodes, hartree.
    cross_sections : numpy.ndarray
        The measured partial cross-section there, :math:`a_0^2`, counting
        :attr:`~RecombinationTable.electrons` electrons.
    cross_section_uncertainties : numpy.ndarray
        Its relative uncertainty there, as the source states it (a standard
        uncertainty where the source gives no confidence level).
    asymmetry_energies, asymmetries, asymmetry_uncertainties : numpy.ndarray
        Photon energies (hartree), the measured :math:`\beta` and its standard
        uncertainty; empty for an :math:`s` shell.
    phase_energies : numpy.ndarray
        Electron energies, hartree, of the nodes of :attr:`bracket_phases` and
        :attr:`phase_uncertainties`.
    bracket_phases : numpy.ndarray
        The phase less the Coulomb phase :math:`\sigma_{l'}`, rad, at those energies;
        empty when :attr:`phase_table` gives the phase.
    phase_uncertainties : numpy.ndarray
        The phase uncertainty of section 4.10 there, rad.
    phase_table : PartialWaveTable or None
        The calculated table whose phase the table takes, or None.
    phase_dataset : str
        The curated dataset of the published phase shift, or empty.
    gate : tuple of ThresholdGate
        The gate on the threshold phase of the phase used (V7).
    amplitude_gaps : tuple of tuple
        ``(lower, upper, reason)``: electron energies, hartree, refused inside the
        range.
    limits : tuple of str
        Why the table ends below and above.
    sources : tuple of str
        The source records the table rests on.
    approved_figures : tuple of tuple
        ``(dataset, approval)`` of each input read from a figure's image, with the
        recorded decision that admits it (data rule 8); part of the identity.
    """

    EVALUATION_VERSION: ClassVar[int] = EVALUATION_VERSION

    energy_range: tuple[float, float] = field(kw_only=True)
    cross_section_energies: Float[np.ndarray, " n"] = field(kw_only=True)
    cross_sections: Float[np.ndarray, " n"] = field(kw_only=True)
    cross_section_uncertainties: Float[np.ndarray, " n"] = field(kw_only=True)
    phase_energies: Float[np.ndarray, " m"] = field(kw_only=True)
    phase_uncertainties: Float[np.ndarray, " m"] = field(kw_only=True)
    bracket_phases: Float[np.ndarray, " m"] = field(
        kw_only=True, default_factory=lambda: np.empty(0)
    )
    asymmetry_energies: Float[np.ndarray, " b"] = field(
        kw_only=True, default_factory=lambda: np.empty(0)
    )
    asymmetries: Float[np.ndarray, " b"] = field(
        kw_only=True, default_factory=lambda: np.empty(0)
    )
    asymmetry_uncertainties: Float[np.ndarray, " b"] = field(
        kw_only=True, default_factory=lambda: np.empty(0)
    )
    phase_table: PartialWaveTable | None = field(kw_only=True, default=None)
    phase_dataset: str = field(kw_only=True, default="")
    gate: tuple[ThresholdGate, ...] = field(kw_only=True, default=())
    amplitude_gaps: tuple[tuple[float, float, str], ...] = field(
        kw_only=True, default=()
    )
    limits: tuple[str, str] = field(kw_only=True, default=("", ""))
    sources: tuple[str, ...] = field(kw_only=True, default=())
    approved_figures: tuple[tuple[str, str], ...] = field(kw_only=True, default=())

    def __post_init__(self) -> None:
        """Take ownership, and check that the inputs cover the range.

        Raises
        ------
        DataError
            If the fields every table declares are inconsistent; the range is empty or
            starts at or below threshold; a set of nodes does not cover it, is not
            increasing or has a non-finite value; a cross-section is not positive; the
            phase is given both ways or neither; a ``p`` shell has no asymmetry
            parameter or an ``s`` shell has one; or the gaps do not lie inside the
            range.
        """
        super().__post_init__()
        where = f"recommended photorecombination table {self.material} {self.subshell}"
        low, high = _check_measured(
            self, where, self.amplitude_gaps, from_threshold=False
        )
        p_shell = self.angular_momentum > 0
        if (self.phase_table is None) == (len(self.bracket_phases) == 0):
            msg = f"{where}: the phase comes from a calculated table or from its nodes"
            raise DataError(msg)
        if self.phase_table is None and p_shell:
            msg = f"{where}: a p shell takes its phase from a calculated table"
            raise DataError(msg)
        nodes = (self.phase_uncertainties,)
        if self.phase_table is None:
            nodes += (self.bracket_phases,)
        _check_nodes(where, "phase", self.phase_energies, nodes, (low, high))
        if self.phase_table is not None:
            table_low, table_high = self.phase_table._energy_range_au()
            if low < table_low or high > table_high:
                msg = f"{where}: the calculated table does not cover the range"
                raise DataError(msg)

    # -- what the base class asks for ------------------------------------------------

    def _energy_range_au(self) -> tuple[float, float]:
        """Return the range where the measurements and the phase all exist.

        Returns
        -------
        tuple of float
            The lowest and the highest electron energy, hartree.
        """
        return float(self.energy_range[0]), float(self.energy_range[1])

    def _amplitude_gaps_au(self) -> tuple[tuple[float, float, str], ...]:
        """Return the gaps of the measured modulus inside the range.

        Returns
        -------
        tuple
            ``(lower, upper, reason)``, hartree.
        """
        return tuple((float(a), float(b), str(r)) for a, b, r in self.amplitude_gaps)

    def _phase_gaps_au(self) -> tuple[tuple[float, float, str], ...]:
        """Return the gaps of the calculated phase that meet the range.

        Returns
        -------
        tuple
            ``(lower, upper, reason)``, hartree; none for a published phase.
        """
        if self.phase_table is None:
            return ()
        low, high = self._energy_range_au()
        return tuple(
            (lower, upper, reason)
            for lower, upper, reason in self.phase_table._phase_gaps_au()
            if upper > low and lower < high
        )

    def _pieces_au(
        self,
        energy: np.ndarray,  # noqa: ARG002 - the base class's signature
    ) -> dict[int, tuple[np.ndarray, np.ndarray]]:
        """Refuse: the table holds no radial dipoles or phase shifts.

        Parameters
        ----------
        energy : numpy.ndarray
            Electron energies, hartree.

        Raises
        ------
        UnavailableModelError
            Always.
        """
        msg = f"{self.identity.name}: {_NO_PIECES}"
        raise UnavailableModelError(msg)

    def _bracket_phase(self, energy: np.ndarray) -> np.ndarray:
        """Return the phase less the lowest wave's Coulomb phase.

        Parameters
        ----------
        energy : numpy.ndarray
            Electron energies, hartree, within the range and outside every gap.

        Returns
        -------
        numpy.ndarray
            The calculated table's, or the published nodes' interpolated linearly in
            electron energy, rad.

        Raises
        ------
        UnavailableModelError
            If an energy lies in a gap of the calculated table's phase.
        """
        if self.phase_table is not None:
            return self.phase_table._bracket_phase(energy)
        return np.interp(energy, self.phase_energies, self.bracket_phases)

    # -- the refusals, with the reasons the table ends ------------------------------

    def _electron_energy(self, omega_au: ArrayLike) -> np.ndarray:
        """Return the electron energy of photon energies, checked, with the reasons.

        Parameters
        ----------
        omega_au : array_like
            Photon energies, hartree.

        Returns
        -------
        numpy.ndarray
            Electron energies, hartree, flattened.

        Raises
        ------
        ArgumentError
            If a photon energy is not finite, or is at or below the threshold.
        UnavailableModelError
            If one lies beyond the table, with the reason it ends there, or in a gap.
        """
        try:
            return super()._electron_energy(omega_au)
        except UnavailableModelError as error:
            raise _explained(self, error, omega_au) from None

    def _phase_checked(self, energy: np.ndarray) -> np.ndarray:
        """Return the bracket phase, refusing an energy in a gap of the phase.

        Parameters
        ----------
        energy : numpy.ndarray
            Electron energies, hartree, within the range.

        Returns
        -------
        numpy.ndarray
            The phase less the lowest wave's Coulomb phase, rad.

        Raises
        ------
        UnavailableModelError
            If an energy lies in a gap of the phase.
        """
        for lower, upper, reason in self._phase_gaps_au():
            if np.any((energy > lower) & (energy < upper)):
                msg = (
                    f"{self.identity.name}: a photon frequency in a gap of the phase: "
                )
                raise UnavailableModelError(msg + reason)
        return self._bracket_phase(energy)

    # -- the modulus, the phase and the measurements -----------------------------------

    def amplitude_au(
        self, omega_au: ArrayLike, direction: int = 1
    ) -> Complex[np.ndarray, "*shape"]:
        r"""Return the amplitude on the axis, atomic units: modulus measured.

        Parameters
        ----------
        omega_au : array_like
            Photon energy, hartree, above the threshold.
        direction : int, optional
            The sign of the electron's momentum along the polarisation, +1 or -1.

        Returns
        -------
        numpy.ndarray
            :math:`D_\mathrm{rec}`, :math:`a_0^{5/2}`: the measured modulus with the
            phase of :meth:`phase`.

        Raises
        ------
        ArgumentError
            If a photon energy is not finite or is at or below the threshold, or the
            direction is not +1 or -1.
        UnavailableModelError
            If a photon energy lies beyond the table, in a gap of the modulus, or in
            a gap of the phase, where the phase is not defined.
        """
        sign = self._sign(direction)
        w = np.asarray(omega_au, dtype=float)
        energy = self._electron_energy(w)
        phase = self._phase_au(energy, sign)
        return (_measured_modulus(self, energy) * np.exp(1j * phase)).reshape(w.shape)

    def _phase_au(self, energy: np.ndarray, sign: int) -> np.ndarray:
        r"""Return the phase at checked electron energies.

        Parameters
        ----------
        energy : numpy.ndarray
            Electron energies, hartree, within the range.
        sign : int
            +1 or -1.

        Returns
        -------
        numpy.ndarray
            :math:`\arg D_\mathrm{rec}`, rad.
        """
        k = np.sqrt(2 * energy)
        reference = _coulomb_phase_au(self.partial_waves[0], k, self.charge)
        shift = math.pi if sign == -1 and self.angular_momentum % 2 == 0 else 0.0
        return reference + self._phase_checked(energy) + shift

    def phase(
        self, omega: ArrayLike, direction: int = 1
    ) -> Float[np.ndarray, "*shape"]:
        r"""Return the phase of :meth:`~RecombinationTable.amplitude`.

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.
        direction : int, optional
            The sign of the electron's momentum along the polarisation, +1 or -1.

        Returns
        -------
        numpy.ndarray
            :math:`\arg D_\mathrm{rec}`, rad: that of :attr:`phase_table` at the same
            electron energy, or :math:`\sigma_{l'} + \pi/2 + \delta_{l'} + \arg R_{l'}`
            from the published phase shift; continuous in energy within each stretch
            between gaps of the phase.

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold, or the
            direction is not +1 or -1.
        UnavailableModelError
            If a frequency lies beyond the table, in a gap of the modulus or in a gap
            of the phase.
        """
        sign = self._sign(direction)
        w = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        return self._phase_au(self._electron_energy(w), sign).reshape(w.shape)

    def cross_section_au(self, omega_au: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the measured partial cross-section, atomic units.

        Parameters
        ----------
        omega_au : array_like
            Photon energy, hartree, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`\sigma`, :math:`a_0^2`, counting
            :attr:`~RecombinationTable.electrons` electrons: the measurement the
            modulus rests on, interpolated linearly in the logarithms of cross-section
            and photon energy.

        Raises
        ------
        ArgumentError
            If a photon energy is not finite or is at or below the threshold.
        UnavailableModelError
            If a photon energy lies beyond the table or in a gap of the modulus.
        """
        w = np.asarray(omega_au, dtype=float)
        energy = self._electron_energy(w)
        return _table_cross_section(self, energy + self.threshold_au).reshape(w.shape)

    def asymmetry_parameter(self, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the measured asymmetry parameter, or 2 for an ``s`` shell.

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`\beta`, interpolated linearly in photon energy.

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap of the modulus.
        """
        w = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        energy = self._electron_energy(w)
        return _measured_beta(self, energy + self.threshold_au).reshape(w.shape)

    def modulus_uncertainty(self, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the relative uncertainty of the modulus (OEP 12, 4.10).

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`\tfrac12[(\delta\sigma/\sigma)^2 + (\delta\beta/(1+\beta))^2]^{1/2}`,
            with the measurements' stated uncertainties (each taken as a standard
            uncertainty where its source gives no confidence level), interpolated
            linearly in photon energy; no calculated quantity enters.

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap of the modulus.
        """
        w = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        photon = self._electron_energy(w) + self.threshold_au
        return _measured_uncertainty(self, photon).reshape(w.shape)

    def phase_uncertainty(self, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:
        """Return the uncertainty of the phase, rad (OEP 12, 4.10).

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            The largest of the threshold floor, the displacement term and the
            sensitivity at the nodes (for a ``p`` shell also the consistency of the
            calculation's asymmetry parameter with the measured one), interpolated
            linearly in electron energy: a bound from the largest of those
            differences, not a standard deviation.

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap of the modulus.
        """
        w = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        energy = self._electron_energy(w)
        uncertainty = np.interp(energy, self.phase_energies, self.phase_uncertainties)
        return uncertainty.reshape(w.shape)

    @property
    def calculation(self) -> "PartialWaveTable | Dataset":
        """The calculation the phase comes from.

        Returns
        -------
        PartialWaveTable or Dataset
            :attr:`phase_table`, or the curated dataset of the published phase shift.
        """
        if self.phase_table is not None:
            return self.phase_table
        from optmat._catalogue import dataset  # noqa: PLC0415 - read when first asked

        return dataset(self.phase_dataset)

    @property
    def gate_passed(self) -> bool:
        """Whether the phase passes the gate on the threshold phase (V7).

        Returns
        -------
        bool
            True if every partial wave's threshold phase is within its tolerance.
        """
        return all(result.passed for result in self.gate)

    def _identity_label(self) -> tuple[str, str, tuple[str, ...]]:
        """Return the table's name, material and sources.

        Returns
        -------
        tuple
            ``("photorecombination/<material>/<subshell>/<label>", material,
            sources)``, the label ``recommended`` or ``calculated_phase``.
        """
        return (
            f"photorecombination/{self.material}/{self.subshell}/{self._label()}",
            self.material,
            tuple(self.sources),
        )

    def _label(self) -> str:
        """Return the last part of the table's name: what asks for it.

        Returns
        -------
        str
            ``"calculated_phase"`` for a table kept for comparison (its source
            keyword in :func:`amplitudes`), else ``"recommended"``.
        """
        return "calculated_phase" if self.status == "comparison" else "recommended"


# -- the measured modulus alone (OEP 12, Q13) ---------------------------------------


@dataclass(frozen=True, eq=False)
class ModulusTable(Identified):
    r"""The measured modulus on the axis, with no phase (OEP 12, Q13).

    The modulus of the amplitude of one electron of the sublevel :math:`m = 0` for
    return along the polarisation axis, from the identity of OEP 12, section 4.5,

    .. math:: |D_\mathrm{rec}| = \left[\frac{\sigma(1 + \beta)}
       {16\pi^3 g\,\alpha\,\omega k}\right]^{1/2},

    with the measured partial cross-section :math:`\sigma` (interpolated linearly in
    the logarithms of cross-section and photon energy) and, for a :math:`p` shell, the
    measured asymmetry parameter :math:`\beta` (linearly in photon energy); for an
    :math:`s` shell :math:`\beta = 2`. No calculated quantity enters it, and it holds
    no phase: it has no ``amplitude``, ``amplitude_au``, ``phase`` or
    ``phase_uncertainty``. A consumer that needs a complex amplitude multiplies its
    own by a real factor formed from it; a phase attached to it is the consumer's own,
    not optmat's (manual page *Photorecombination amplitudes*). The modulus, the
    cross-section, :math:`\beta` and the modulus uncertainty are computed by the code
    that :class:`MeasuredTable` uses, from the same inputs.

    Built by :func:`modulus`; the status is ``provisional``.

    Attributes
    ----------
    material : str
        The gas.
    subshell : str
        The subshell, such as ``"3p"``.
    electrons : int
        :math:`N_{nl}`, the electrons :meth:`cross_section` counts.
    threshold_au : float
        The measured threshold the table is referred to, hartree.
    energy_range : tuple of float
        The electron energies the table covers, hartree; the lower end may be the
        threshold itself, which is excluded.
    cross_section_energies, cross_sections, cross_section_uncertainties : numpy.ndarray
        The measured cross-section's nodes as in :class:`MeasuredTable`.
    asymmetry_energies, asymmetries, asymmetry_uncertainties : numpy.ndarray
        The measured asymmetry parameter's nodes as in :class:`MeasuredTable`; empty
        for an :math:`s` shell.
    modulus_gaps : tuple of tuple
        ``(lower, upper, reason)``: electron energies, hartree, refused inside the
        range.
    limits : tuple of str
        Why the table ends below and above.
    sources : tuple of str
        The source records the table rests on.
    approved_figures : tuple of tuple
        ``(dataset, approval)`` of each input read from a figure's image, with the
        recorded decision that admits it (data rule 8); part of the identity.
    """

    IDENTITY_KIND: ClassVar[str] = "photorecombination_modulus"
    EVALUATION_VERSION: ClassVar[int] = EVALUATION_VERSION

    material: str = field(kw_only=True)
    subshell: str = field(kw_only=True)
    electrons: int = field(kw_only=True)
    threshold_au: float = field(kw_only=True)
    energy_range: tuple[float, float] = field(kw_only=True)
    cross_section_energies: Float[np.ndarray, " n"] = field(kw_only=True)
    cross_sections: Float[np.ndarray, " n"] = field(kw_only=True)
    cross_section_uncertainties: Float[np.ndarray, " n"] = field(kw_only=True)
    asymmetry_energies: Float[np.ndarray, " b"] = field(
        kw_only=True, default_factory=lambda: np.empty(0)
    )
    asymmetries: Float[np.ndarray, " b"] = field(
        kw_only=True, default_factory=lambda: np.empty(0)
    )
    asymmetry_uncertainties: Float[np.ndarray, " b"] = field(
        kw_only=True, default_factory=lambda: np.empty(0)
    )
    modulus_gaps: tuple[tuple[float, float, str], ...] = field(kw_only=True, default=())
    limits: tuple[str, str] = field(kw_only=True, default=("", ""))
    sources: tuple[str, ...] = field(kw_only=True, default=())
    approved_figures: tuple[tuple[str, str], ...] = field(kw_only=True, default=())

    def __post_init__(self) -> None:
        """Take ownership, and check the subshell, the range and the inputs.

        Raises
        ------
        DataError
            If the subshell is malformed or the number of electrons does not fit it;
            the threshold is not finite and positive; the range is empty, infinite or
            starts below the threshold; a set of nodes does not cover it, is not
            increasing or has a non-finite value; a cross-section is not positive; a
            ``p`` shell has no asymmetry parameter or an ``s`` shell has one; or the
            gaps do not lie inside the range.
        """
        super().__post_init__()
        where = f"photorecombination modulus {self.material} {self.subshell}"
        _check_subshell(where, self.subshell, self.electrons)
        _check_threshold(where, self.threshold_au)
        _check_measured(self, where, self.modulus_gaps, from_threshold=True)

    # -- what the table is ---------------------------------------------------------

    @property
    def angular_momentum(self) -> int:
        """The bound orbital's angular momentum :math:`l`.

        Returns
        -------
        int
            0 for ``s``, 1 for ``p``.
        """
        return _measured_shell(self)[0]

    @property
    def occupancy(self) -> float:
        """The occupancy :math:`g = N_{nl}/(2l+1)` of the sublevel :math:`m = 0`.

        Returns
        -------
        float
            2 for the closed subshells of the rare gases (OEP 12, 4.5).
        """
        return _measured_shell(self)[1]

    @property
    def threshold(self) -> float:
        r"""The threshold the table is referred to, J.

        Returns
        -------
        float
            The measured ionisation energy of the channel; the electron's energy is
            :math:`\hbar\omega` less it.
        """
        return self.threshold_au * AU_ENERGY

    @property
    def intervals(self) -> tuple[tuple[float, float], ...]:
        """The qualified intervals of photon frequency, rad/s.

        Returns
        -------
        tuple of tuple of float
            Disjoint ``(low, high)`` intervals, ascending, between which lie the gaps.
            An interval that starts at the threshold excludes it.
        """
        return _photon_intervals(self.threshold_au, self.energy_range, self._gaps_au())

    @property
    def gaps(self) -> tuple[Gap, ...]:
        """The intervals refused inside the range, each with its reason.

        Returns
        -------
        tuple of Gap
            In rad/s, each with ``quantity="amplitude"``: everything the table gives
            is refused there.
        """
        start = self.threshold_au
        return tuple(
            Gap(
                (start + lower) * AU_ANGULAR_FREQUENCY,
                (start + upper) * AU_ANGULAR_FREQUENCY,
                reason,
                "amplitude",
            )
            for lower, upper, reason in self._gaps_au()
        )

    def _gaps_au(self) -> tuple[tuple[float, float, str], ...]:
        """Return the gaps, electron energy, hartree.

        Returns
        -------
        tuple
            ``(lower, upper, reason)``.
        """
        return tuple((float(a), float(b), str(r)) for a, b, r in self.modulus_gaps)

    def _electron_energy(self, omega_au: ArrayLike) -> np.ndarray:
        """Return the electron energy of photon energies, checked, with the reasons.

        Parameters
        ----------
        omega_au : array_like
            Photon energies, hartree.

        Returns
        -------
        numpy.ndarray
            Electron energies, hartree, flattened.

        Raises
        ------
        ArgumentError
            If a photon energy is not finite, or is at or below the threshold.
        UnavailableModelError
            If one lies beyond the table, with the reason it ends there, or in a gap.
        """
        range_au = (float(self.energy_range[0]), float(self.energy_range[1]))
        try:
            return _checked_energy(
                self.identity.name,
                self.threshold_au,
                range_au,
                self._gaps_au(),
                omega_au,
            )
        except UnavailableModelError as error:
            raise _explained(self, error, omega_au) from None

    # -- the modulus and the measurements it rests on ------------------------------

    def modulus_au(self, omega_au: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the measured modulus on the axis, atomic units.

        Parameters
        ----------
        omega_au : array_like
            Photon energy, hartree, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`|D_\mathrm{rec}|` of one electron of the sublevel :math:`m = 0`,
            :math:`a_0^{5/2}`, with the shape of ``omega_au``.

        Raises
        ------
        ArgumentError
            If a photon energy is not finite or is at or below the threshold.
        UnavailableModelError
            If a photon energy lies beyond the table or in a gap.
        """
        w = np.asarray(omega_au, dtype=float)
        return _measured_modulus(self, self._electron_energy(w)).reshape(w.shape)

    def modulus(self, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the measured modulus on the axis, SI.

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`|D_\mathrm{rec}|` of one electron of the sublevel :math:`m = 0`,
            m\ :sup:`5/2` (states normalised per unit wavevector in rad/m), with the
            shape of ``omega``.

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap.
        """
        omega_au = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        return np.asarray(self.modulus_au(omega_au) * _AMPLITUDE_SI)

    def modulus_uncertainty(self, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the relative uncertainty of the modulus (OEP 12, 4.10).

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`\tfrac12[(\delta\sigma/\sigma)^2 + (\delta\beta/(1+\beta))^2]^{1/2}`,
            with the measurements' stated uncertainties (each taken as a standard
            uncertainty where its source gives no confidence level), interpolated
            linearly in photon energy.

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap.
        """
        w = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        photon = self._electron_energy(w) + self.threshold_au
        return _measured_uncertainty(self, photon).reshape(w.shape)

    def cross_section_au(self, omega_au: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the measured partial cross-section, atomic units.

        Parameters
        ----------
        omega_au : array_like
            Photon energy, hartree, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`\sigma`, :math:`a_0^2`, counting :attr:`electrons` electrons: the
            measurement the modulus rests on.

        Raises
        ------
        ArgumentError
            If a photon energy is not finite or is at or below the threshold.
        UnavailableModelError
            If a photon energy lies beyond the table or in a gap.
        """
        w = np.asarray(omega_au, dtype=float)
        energy = self._electron_energy(w)
        return _table_cross_section(self, energy + self.threshold_au).reshape(w.shape)

    def cross_section(self, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the measured partial cross-section, SI.

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`\sigma`, m\ :sup:`2`, counting :attr:`electrons` electrons.

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap.
        """
        omega_au = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        return np.asarray(self.cross_section_au(omega_au) * BOHR_RADIUS**2)

    def asymmetry_parameter(self, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the measured asymmetry parameter, or 2 for an ``s`` shell.

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`\beta`, interpolated linearly in photon energy.

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap.
        """
        w = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        energy = self._electron_energy(w)
        return _measured_beta(self, energy + self.threshold_au).reshape(w.shape)

    def wavevector(self, omega: ArrayLike) -> Float[np.ndarray, "*shape"]:
        r"""Return the electron's wavenumber at photon frequencies.

        Parameters
        ----------
        omega : array_like
            Photon angular frequency, rad/s, above the threshold.

        Returns
        -------
        numpy.ndarray
            :math:`k = \sqrt{2 m_e (\hbar\omega - I_p)}/\hbar`, rad/m.

        Raises
        ------
        ArgumentError
            If a frequency is not finite or is at or below the threshold.
        UnavailableModelError
            If a frequency lies beyond the table or in a gap.
        """
        w = np.asarray(omega, dtype=float) / AU_ANGULAR_FREQUENCY
        return (np.sqrt(2 * self._electron_energy(w)) / BOHR_RADIUS).reshape(w.shape)

    def _identity_label(self) -> tuple[str, str, tuple[str, ...]]:
        """Return the table's name, material and sources.

        Returns
        -------
        tuple
            ``("photorecombination/<material>/<subshell>/modulus", material,
            sources)``.
        """
        return (
            f"photorecombination/{self.material}/{self.subshell}/modulus",
            self.material,
            tuple(self.sources),
        )

    def _identity_extras(self) -> Mapping[str, object]:
        """Return the conventions, which the record carries beside the fields.

        Returns
        -------
        Mapping
            ``{"conventions": CONVENTIONS}``.
        """
        return {"conventions": CONVENTIONS}


@functools.cache
def _recommended_configuration() -> dict[str, object]:
    """Return the configuration of the recommended tables, parsed.

    Returns
    -------
    dict
        Its tables, by gas.
    """
    with _RECOMMENDED_FILE.open("rb") as handle:
        return tomllib.load(handle)


def _entry_cross_section(entry: Mapping[str, object]) -> _MeasuredCrossSection:
    """Return a gas's measured cross-section below its first resonance.

    Parameters
    ----------
    entry : Mapping
        The gas's configuration.

    Returns
    -------
    _MeasuredCrossSection
        The samples of the curated measurement below the first row of the resonance
        dataset; where the configuration lists ``gaps``, every sample outside them
        (and none ends the table at the resonance, which lies inside a gap).

    Raises
    ------
    DataError
        If the configuration lists gaps and a row of the resonance dataset lies
        outside them.
    """
    from optmat._catalogue import dataset  # noqa: PLC0415 - read when first asked

    measured = dataset(str(entry["cross_section"]))
    rows = dataset(str(entry["resonance"])).abscissa_values()
    resonance = float(rows[0])
    energies, values = measured.abscissa_values(), measured.scaled_values()
    relative = measured.standard_uncertainty() / values
    gaps = _entry_gaps(entry)
    if gaps:
        # The resonances lie inside the gaps and the table continues above them; a
        # sample inside a gap is never a node (OEP 12, section 5), so the
        # interpolation never runs across one where a sample lies on its edge.
        if not np.all(_inside(rows, gaps)):
            msg = (
                f"{entry['resonance']}: every resonance must lie inside a gap of the "
                "table where the configuration lists gaps"
            )
            raise DataError(msg)
        keep = ~_inside(energies, gaps)
        energies, values, relative = energies[keep], values[keep], relative[keep]
        resonance = math.inf
    return _measured_cross_section(energies, values, relative, resonance)


def _entry_gaps(entry: Mapping[str, object]) -> tuple[tuple[float, float, str], ...]:
    """Return the interior gaps a gas's configuration lists, in photon energy.

    Parameters
    ----------
    entry : Mapping
        The gas's configuration; ``gaps`` is a list of tables with ``lower_ev``,
        ``upper_ev`` and ``reason``.

    Returns
    -------
    tuple
        ``(lower, upper, reason)``, photon energies in eV; empty where none is listed.
    """
    listed = cast("list[dict[str, float | str]]", entry.get("gaps", []))
    return tuple(
        (float(gap["lower_ev"]), float(gap["upper_ev"]), str(gap["reason"]))
        for gap in listed
    )


def _inside(
    energies: np.ndarray, gaps: tuple[tuple[float, float, str], ...]
) -> np.ndarray:
    """Return which photon energies lie inside a gap (open intervals).

    Parameters
    ----------
    energies : numpy.ndarray
        Photon energies, in the unit of the gaps.
    gaps : tuple
        ``(lower, upper, reason)``.

    Returns
    -------
    numpy.ndarray
        True where an energy lies strictly between a gap's ends.
    """
    inside = np.zeros(energies.shape, dtype=bool)
    for lower, upper, _ in gaps:
        inside |= (energies > lower) & (energies < upper)
    return inside


def _published_gate(
    energies: np.ndarray, shifts: np.ndarray, measured: ThresholdGate, tolerance: float
) -> ThresholdGate:
    r"""Return the gate of V7 on a published phase shift that starts above threshold.

    The phase at threshold is taken as the linear extrapolation in electron energy
    from the first two rows. The distance is the larger of that extrapolation's and
    the first row's own from :math:`\pi\mu`, modulo :math:`\pi`: whichever way the
    phase runs below its first row, the gate counts the worse.

    Parameters
    ----------
    energies : numpy.ndarray
        Electron energies of the rows, hartree.
    shifts : numpy.ndarray
        The phase shift there, rad.
    measured : ThresholdGate
        A gate of the same wave, whose measured side (the defect, its scatter and the
        levels) is taken.
    tolerance : float
        The gate's 0.05 rad, to which the scatter is added.

    Returns
    -------
    ThresholdGate
        The result, with the extrapolation as ``threshold_phase``.
    """
    slope = (shifts[1] - shifts[0]) / (energies[1] - energies[0])
    extrapolated = float(shifts[0] - slope * energies[0])

    differences = (
        (value - measured.measured_phase) % math.pi
        for value in (extrapolated, float(shifts[0]))
    )
    worst = max(min(d, math.pi - d) for d in differences)
    allowed = tolerance + measured.scatter
    return ThresholdGate(
        wave=measured.wave,
        threshold_phase=extrapolated,
        defect=measured.defect,
        measured_phase=measured.measured_phase,
        scatter=measured.scatter,
        tolerance=allowed,
        distance=worst,
        passed=worst <= allowed,
        levels=measured.levels,
    )


def _kept_rows(entry: Mapping[str, object]) -> tuple[np.ndarray, np.ndarray, str]:
    """Return the published phase's rows up to its last used one, and the dataset.

    Parameters
    ----------
    entry : Mapping
        The gas's configuration.

    Returns
    -------
    tuple
        Wavenumbers (atomic units) and phase shifts (rad) of the rows used, and the
        dataset's key.
    """
    from optmat._catalogue import dataset  # noqa: PLC0415 - read when first asked

    key = str(entry["phase"])
    published = dataset(key)
    k = published.abscissa_values() * BOHR_RADIUS
    keep = k <= float(entry["phase_last"]) * (1 + _EDGE_SLACK)  # type: ignore[arg-type]
    return k[keep], published.scaled_values()[keep], key


def _sensitivity(
    entry: Mapping[str, object], k: np.ndarray, shifts: np.ndarray
) -> np.ndarray:
    """Return the largest difference of the other calculations at each row.

    Parameters
    ----------
    entry : Mapping
        The gas's configuration.
    k : numpy.ndarray
        The rows' wavenumbers, atomic units.
    shifts : numpy.ndarray
        The phase used there, rad.

    Returns
    -------
    numpy.ndarray
        The sensitivity of section 4.10, rad.

    Raises
    ------
    DataError
        If a comparison does not give a value at every row.
    """
    from optmat._catalogue import dataset  # noqa: PLC0415 - read when first asked

    spread = np.zeros(len(k))
    for key in entry["phase_comparisons"]:  # type: ignore[attr-defined]
        other = dataset(str(key))
        at = other.abscissa_values() * BOHR_RADIUS
        index = np.searchsorted(at, k)
        if np.any(index >= len(at)) or not np.allclose(at[index], k, rtol=1e-12):
            msg = f"{key}: the comparison has no value at every row of the phase used"
            raise DataError(msg)
        spread = np.maximum(spread, np.abs(other.scaled_values()[index] - shifts))
    return spread


def _measured_entry(species: Gas) -> dict[str, object] | None:
    """Return a gas's entry in the configuration of the measured tables, if any.

    Parameters
    ----------
    species : Gas
        A rare gas.

    Returns
    -------
    dict or None
        The entry, or None where the gas has none.
    """
    entry = _recommended_configuration().get(species.value)
    return entry if isinstance(entry, dict) else None


_DECISIONS: Final = ("recommended", "comparison", "none")
"""The values of a gas's ``amplitude`` in the configuration of the measured tables."""


def _decision(entry: Mapping[str, object]) -> str:
    """Return the maintainer's decision on a gas's complex amplitude (OEP 12, Q13).

    Parameters
    ----------
    entry : Mapping
        The gas's configuration.

    Returns
    -------
    str
        ``"recommended"`` (table E is the recommended table), ``"comparison"`` (table
        E is kept for comparison and returned only by name) or ``"none"`` (the gas has
        a modulus table and no table E at all).

    Raises
    ------
    DataError
        If ``amplitude`` is none of the three.
    """
    kind = entry.get("amplitude")
    if kind not in _DECISIONS:
        msg = (
            "the configuration of the measured photorecombination tables: amplitude "
            f"must be 'recommended', 'comparison' or 'none', got {kind!r}"
        )
        raise DataError(msg)
    return str(kind)


def _standing(entry: Mapping[str, object]) -> tuple[Status, str]:
    """Return the status of a gas's table E, as the configuration decides it.

    Parameters
    ----------
    entry : Mapping
        The gas's configuration.

    Returns
    -------
    tuple
        ``("provisional", reason)`` where ``amplitude = "recommended"``, or
        ``("comparison", reason)`` where ``amplitude = "comparison"`` (the table is
        then returned only by name); the reason is the entry's ``status_reason``.

    Raises
    ------
    DataError
        If ``amplitude`` is ``"none"`` (the gas has no table E) or not a decision.
    """
    kind = _decision(entry)
    if kind == "none":
        msg = (
            "the configuration of the measured photorecombination tables: a gas with "
            "amplitude = 'none' has a modulus table and no table E"
        )
        raise DataError(msg)
    reason = str(entry["status_reason"])
    return ("provisional" if kind == "recommended" else "comparison"), reason


@functools.cache
def _measured_table(species: Gas) -> MeasuredTable:
    """Return a gas's table E, as its configuration describes it.

    Parameters
    ----------
    species : Gas
        A gas with an entry in the configuration of the measured tables.

    Returns
    -------
    MeasuredTable
        Table E: with a published phase (an ``s`` shell, :func:`_published_phase_table`)
        or with a calculated table's phase (a ``p`` shell,
        :func:`_calculated_phase_table`); recommended or kept for comparison as the
        entry's ``amplitude`` says (:func:`_standing`).
    """
    entry: dict = _recommended_configuration()[species.value]  # type: ignore[assignment]
    if "phase_potential" in entry:
        return _calculated_phase_table(species, entry)
    return _published_phase_table(species, entry)


def _published_phase_table(species: Gas, entry: dict) -> MeasuredTable:
    """Return the recommended table of an ``s`` shell with a published phase.

    Parameters
    ----------
    species : Gas
        The gas.
    entry : Mapping
        Its configuration.

    Returns
    -------
    MeasuredTable
        Table E: the measured cross-section below the first resonance, the published
        phase shift from its first row to the last row used, with the sign of the
        radial dipole from the calculated table; on the range where both exist.

    Raises
    ------
    DataError
        If the sign of the calculated radial dipole changes on the range.
    UnavailableModelError
        If the published phase fails the gate on the threshold phase, with the reason.
    """
    status, reason = _standing(entry)
    approvals = _admitted(
        entry,
        (
            str(entry["cross_section"]),
            str(entry["resonance"]),
            str(entry["phase"]),
            *(str(name) for name in entry["phase_comparisons"]),
        ),
    )
    reference = _calculated_table(species, str(entry["sign"]))
    k, shifts, key = _kept_rows(entry)
    energies = k**2 / 2
    tolerance = float(_calculated_configuration()["gate"]["tolerance"])  # type: ignore[index]
    gate = _published_gate(energies, shifts, reference.gate[0], tolerance)
    if not gate.passed:
        msg = (
            f"{species.value} has no recommended photorecombination table: the "
            f"published phase {key} fails the gate on the threshold phase, by "
            f"{gate.distance:.3f} rad against {gate.tolerance:.3g} rad (OEP 12, V7)"
        )
        raise UnavailableModelError(msg)
    measured = _entry_cross_section(entry)
    threshold = reference.threshold_au
    low = float(energies[0])
    high = min(float(energies[-1]), float(measured.energies[-1]) - threshold)
    on_range = (reference.energies >= low) & (reference.energies <= high)
    signs = np.sign(reference.radial_dipoles[reference.partial_waves[0]][on_range])
    if signs.min() != signs.max():
        msg = f"{species.value}: the sign of the calculated radial dipole changes"
        raise DataError(msg)
    to_ev = AU_ENERGY / E_CHARGE
    limits = (
        f"the published phase starts at its row at k = {k[0]:g} (photon energy "
        f"{(threshold + low) * to_ev:.2f} eV) and is not extended to threshold "
        "(OEP 12, phase 3)",
        f"the published phase is used to its row at k = {k[-1]:g} (photon energy "
        f"{(threshold + float(energies[-1])) * to_ev:.2f} eV): "
        f"{entry['phase_last_reason']} (OEP 12, phase 3)",
    )
    if high < float(energies[-1]):
        limits = (
            limits[0],
            "the measured cross-section ends at its last sample below the first "
            f"resonance: {_NO_SAMPLE}",
        )
    return MeasuredTable(
        material=species.value,
        subshell=reference.subshell,
        electrons=reference.electrons,
        charge=reference.charge,
        threshold_au=threshold,
        energy_range=(low, high),
        cross_section_energies=measured.energies,
        cross_sections=measured.values,
        cross_section_uncertainties=measured.relative,
        phase_energies=energies,
        bracket_phases=math.pi / 2 + shifts + (math.pi if signs[0] < 0 else 0.0),
        phase_uncertainties=np.maximum(gate.distance, _sensitivity(entry, k, shifts)),
        phase_dataset=key,
        gate=(gate,),
        limits=limits,
        approved_figures=approvals,
        sources=tuple(
            dict.fromkeys(
                str(name).partition("/")[0]
                for name in (
                    entry["cross_section"],
                    entry["resonance"],
                    key,
                    *entry["phase_comparisons"],
                    entry["sign"],
                    reference.sources[-1],
                )
            )
        ),
        status=status,
        status_reason=reason,
    )


def _calculated_phase(species: Gas, potential: str | None) -> MeasuredTable:
    """Return a gas's measured modulus with a calculated phase, kept for comparison.

    Parameters
    ----------
    species : Gas
        A rare gas.
    potential : str or None
        The potential of the phase; None for the gas's own.

    Returns
    -------
    MeasuredTable
        The table, status ``comparison``.

    Raises
    ------
    UnavailableModelError
        If the gas has no such table (its own recommended table, or none at all), or
        the potential is not the one the table's phase is in.
    """
    entry = _measured_entry(species)
    decision = None if entry is None else _decision(entry)
    if entry is None or decision != "comparison":
        if entry is None:
            reason = _no_modulus(species)
        elif decision == "none":
            reason = (
                f"{entry['decision']}; its measured modulus on the axis is "
                f'modulus("{species.value}")'
            )
        else:
            reason = (
                "its measured modulus is served with its phase in the recommended "
                f'table, amplitudes("{species.value}")'
            )
        msg = (
            f"{species.value} has no measured photorecombination table with a "
            f"calculated phase kept for comparison: {reason}"
        )
        raise UnavailableModelError(msg)
    own = str(entry["phase_potential"])
    if potential is not None and potential != own:
        msg = (
            f"{species.value}: the measured modulus is kept for comparison with the "
            f"phase in the potential {own!r} only, not {potential!r}; the one-electron "
            f'tables are amplitudes("{species.value}", source="calculated", '
            "potential=...)"
        )
        raise UnavailableModelError(msg)
    return _measured_table(species)


def _no_modulus(species: Gas) -> str:
    """Return why a rare gas has no measured modulus, from the configuration.

    Parameters
    ----------
    species : Gas
        A rare gas without an entry in the configuration of the measured tables.

    Returns
    -------
    str
        The reason, as the configuration's ``[no_modulus]`` gives it.

    Raises
    ------
    DataError
        If the configuration gives none.
    """
    reasons = _recommended_configuration().get("no_modulus", {})
    reason = reasons.get(species.value) if isinstance(reasons, dict) else None
    if not reason:
        msg = (
            "the configuration of the measured photorecombination tables gives no "
            f"reason why {species.value} has no measured modulus ([no_modulus])"
        )
        raise DataError(msg)
    return str(reason)


@functools.cache
def _modulus_table(species: Gas) -> ModulusTable:
    """Return a gas's modulus table, from its measured inputs alone.

    Reads the curated datasets of the measured cross-section, the first resonance
    and, for a ``p`` shell, the measured asymmetry parameter and the ion's upper
    fine-structure level, each admitted under data rule 8 (:func:`_admitted`), and
    the measured threshold; no calculated table, phase or minimum is read.

    Parameters
    ----------
    species : Gas
        A gas with an entry in the configuration of the measured tables.

    Returns
    -------
    ModulusTable
        For an ``s`` shell, from the threshold (or the cross-section's first sample,
        if above it) to the last sample below the first resonance; for a ``p`` shell,
        on the range of :func:`_p_shell_inputs`, with its gaps.
    """
    entry = _measured_entry(species)
    channel = _calculated_configuration().get(species.value)
    electrons = channel.get("electrons") if isinstance(channel, dict) else None
    if entry is None or not isinstance(channel, dict) or not isinstance(electrons, int):
        msg = (
            f"{species.value}: the measured and the calculated configuration must both "
            "describe the channel, with its number of electrons"
        )
        raise DataError(msg)
    subshell = str(channel["subshell"])
    threshold = _threshold_au(str(channel["threshold"]))
    where = f"photorecombination modulus {species.value} {subshell}"
    p_shell = _check_subshell(where, subshell, electrons) > 0
    keys = (str(entry["cross_section"]), str(entry["resonance"]))
    if p_shell:
        keys = (*keys, *_asymmetry_inputs(entry), str(entry["upper_threshold"]))
    approvals = _admitted(entry, tuple(dict.fromkeys(keys)))
    if p_shell:
        inputs = _p_shell_inputs(entry, threshold)
        measured, asymmetry = inputs.cross_section, inputs.asymmetry
        energy_range, limits, gaps = inputs.energy_range, inputs.limits, inputs.gaps
    else:
        measured, asymmetry = _entry_cross_section(entry), (np.empty(0),) * 3
        gaps = ()
        first, last = float(measured.energies[0]), float(measured.energies[-1])
        to_ev = AU_ENERGY / E_CHARGE
        energy_range = (max(0.0, first - threshold), last - threshold)
        limits = (
            "the measured cross-section starts at its first sample, photon energy "
            f"{first * to_ev:.2f} eV"
            if first > threshold
            else "",
            "the measured cross-section ends at its last sample below the first "
            f"resonance ({entry['resonance']}), photon energy {last * to_ev:.2f} eV: "
            f"{_NO_SAMPLE}",
        )
    return ModulusTable(
        material=species.value,
        subshell=subshell,
        electrons=electrons,
        threshold_au=threshold,
        energy_range=energy_range,
        cross_section_energies=measured.energies,
        cross_sections=measured.values,
        cross_section_uncertainties=measured.relative,
        asymmetry_energies=asymmetry[0],
        asymmetries=asymmetry[1],
        asymmetry_uncertainties=asymmetry[2],
        modulus_gaps=gaps,
        limits=limits,
        approved_figures=approvals,
        sources=tuple(
            dict.fromkeys(
                key.partition("/")[0] for key in (*keys, str(channel["threshold"]))
            )
        ),
        status="provisional",
        status_reason=str(entry["modulus_status_reason"]),
    )


# -- a p shell: the measured asymmetry parameter and a calculated phase ---------------

_BETA_SAMPLES: Final = 201
"""Values of the measured asymmetry parameter across its uncertainty at which the
consistency term of the phase uncertainty is evaluated (with the reality edges)."""
_SCAN_STEP_EV: Final = 1e-3
"""The step, eV, of the scans for a minimum and over a displacement."""
_CHECK_LIMIT: Final = 2.0
"""The largest |z| of a figure's cross-check point, and the largest weighted mean offset
in standard errors (the maintainer's condition, fixed before the check)."""


def _admitted(
    entry: Mapping[str, object], keys: tuple[str, ...]
) -> tuple[tuple[str, str], ...]:
    r"""Check data rule 8 on every dataset a builder reads, and return the approvals.

    A dataset read from a figure's image (``digitised = "raster"``) enters a
    recommended table only if the configuration records its approval
    (``approved_figures``) and names the tabulated datasets it is cross-checked against
    (``figure_checks``), and only if it passes that cross-check
    (:func:`_figure_cross_check`).

    Parameters
    ----------
    entry : Mapping
        The gas's configuration.
    keys : tuple of str
        Every dataset the builder reads.

    Returns
    -------
    tuple
        ``(key, approval)`` of each raster dataset admitted, for the table's identity.

    Raises
    ------
    DataError
        If a raster dataset has no recorded approval or no cross-check, or fails it.
    """
    from optmat._catalogue import dataset  # noqa: PLC0415 - read when first asked

    approved: Mapping[str, str] = entry.get("approved_figures", {})  # type: ignore[assignment]
    checks: Mapping[str, list[str]] = entry.get("figure_checks", {})  # type: ignore[assignment]
    used = []
    for key in keys:
        if dataset(key).digitised != "raster":
            continue
        if not approved.get(key):
            msg = (
                f"{key}: values read from a figure's image enter a recommended table "
                "only by an approval recorded in its approved_figures (data rule 8)"
            )
            raise DataError(msg)
        _figure_cross_check(key, tuple(checks.get(key, ())))
        used.append((key, str(approved[key])))
    return tuple(used)


def _figure_cross_check(key: str, checks: tuple[str, ...]) -> None:
    r"""Cross-check a digitised figure against tabulated datasets, or refuse it.

    At each tabulated point (at the middle of its interval where it has an
    ``x_upper``), :math:`z` is the digitised value, interpolated linearly in the
    abscissa (held at the end point's value outside it) less the tabulated one, over
    the two standard uncertainties in quadrature, the digitised one the larger of its
    two neighbours'. The figure passes if every :math:`|z| \le 2` and the weighted mean
    offset, of each check dataset and of all the points together, lies within two of
    its standard errors.

    Parameters
    ----------
    key : str
        The digitised dataset.
    checks : tuple of str
        The tabulated datasets, on the same abscissa.

    Raises
    ------
    DataError
        If no check dataset is named, or the figure fails the check.
    """
    from optmat._catalogue import dataset  # noqa: PLC0415 - read when first asked

    if not checks:
        msg = (
            f"{key}: an approved figure must name the tabulated datasets it is "
            "cross-checked against (figure_checks)"
        )
        raise DataError(msg)
    figure = dataset(key)
    x, values, spread = (
        figure.abscissa_values(),
        figure.scaled_values(),
        figure.standard_uncertainty(),
    )
    offsets: list[np.ndarray] = []
    weights: list[np.ndarray] = []
    for check in checks:
        table = dataset(check)
        at = table.abscissa_values()
        if "x_upper" in table.columns:
            at = (at + table.column_values("x_upper")) / 2
        above = np.clip(np.searchsorted(x, at), 1, len(x) - 1)
        mine = np.maximum(spread[above - 1], spread[above])
        offset = np.interp(at, x, values) - table.scaled_values()
        combined = np.hypot(mine, table.standard_uncertainty())
        worst = float(np.max(np.abs(offset / combined)))
        mean, error = _weighted_mean(offset, combined)
        if worst > _CHECK_LIMIT or abs(mean) > _CHECK_LIMIT * error:
            msg = (
                f"{key} fails its cross-check against {check}: the largest |z| is "
                f"{worst:.2f} and the weighted mean offset {mean:+.3f} +- {error:.3f} "
                f"(at most {_CHECK_LIMIT:g} and {_CHECK_LIMIT:g} standard errors)"
            )
            raise DataError(msg)
        offsets.append(offset)
        weights.append(combined)
    mean, error = _weighted_mean(np.concatenate(offsets), np.concatenate(weights))
    if abs(mean) > _CHECK_LIMIT * error:
        msg = (
            f"{key} fails its cross-check against {', '.join(checks)} together: the "
            f"weighted mean offset is {mean:+.3f} +- {error:.3f}"
        )
        raise DataError(msg)


def _weighted_mean(offset: np.ndarray, uncertainty: np.ndarray) -> tuple[float, float]:
    """Return the inverse-variance weighted mean of offsets and its standard error.

    Parameters
    ----------
    offset, uncertainty : numpy.ndarray
        The offsets and their standard uncertainties.

    Returns
    -------
    tuple of float
        The mean and its standard error.
    """
    weight = uncertainty**-2.0
    return float(np.sum(weight * offset) / np.sum(weight)), float(
        np.sum(weight) ** -0.5
    )


def _asymmetry_inputs(entry: Mapping[str, object]) -> tuple[str, ...]:
    """Return the datasets of the measured asymmetry parameter the modulus rests on.

    Parameters
    ----------
    entry : Mapping
        The gas's configuration.

    Returns
    -------
    tuple of str
        The levels' datasets, the continuation (if any) and the printed points that
        take precedence (``asymmetry_printed``, if any).
    """
    levels: Mapping[str, float] = entry["asymmetry_levels"]  # type: ignore[assignment]
    continued = (
        (str(entry["asymmetry_continued"]),) if "asymmetry_continued" in entry else ()
    )
    printed = (str(entry["asymmetry_printed"]),) if "asymmetry_printed" in entry else ()
    return (*levels, *continued, *printed)


def _with_printed(
    entry: Mapping[str, object],
    omega: np.ndarray,
    beta: np.ndarray,
    spread: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    r"""Put a printed asymmetry parameter in place of a digitised one where it exists.

    Printed points take precedence over a figure (data rule 8): every point of the
    dataset ``asymmetry_printed`` is a node, and every point of the measured
    :math:`\beta` within ``printed_within_ev`` of one of them (the figure's stated
    abscissa uncertainty, ``printed_within_reason``) is dropped in its favour.

    Parameters
    ----------
    entry : Mapping
        The gas's configuration.
    omega, beta, spread : numpy.ndarray
        Photon energies (hartree), :math:`\beta` and its standard uncertainty.

    Returns
    -------
    tuple of numpy.ndarray
        The same, with the printed points in place, increasing in photon energy.
    """
    from optmat._catalogue import dataset  # noqa: PLC0415 - read when first asked

    printed = dataset(str(entry["asymmetry_printed"]))
    to_au = E_CHARGE / AU_ENERGY
    at = printed.abscissa_values() * to_au
    within = float(cast("float", entry["printed_within_ev"])) * to_au
    near = np.any(np.abs(omega[:, None] - at[None, :]) <= within, axis=1)
    order = np.argsort(np.concatenate((omega[~near], at)), kind="stable")
    return (
        np.concatenate((omega[~near], at))[order],
        np.concatenate((beta[~near], printed.scaled_values()))[order],
        np.concatenate((spread[~near], printed.standard_uncertainty()))[order],
    )


def _asymmetry_keys(entry: Mapping[str, object]) -> tuple[str, ...]:
    """Return every dataset of the measured asymmetry parameter a table E reads.

    Parameters
    ----------
    entry : Mapping
        The gas's configuration.

    Returns
    -------
    tuple of str
        The levels' datasets, the continuation (if any) and the dataset of the
        measured minimum, which only the phase uncertainty uses.
    """
    return (*_asymmetry_inputs(entry), str(entry["minimum_asymmetry"]))


def _measured_asymmetry(
    entry: Mapping[str, object], until: float
) -> tuple[np.ndarray, ...]:
    r"""Return the measured asymmetry parameter (admitted by :func:`_admitted`).

    OEP 12, section 4.7, refers the table to the lower fine-structure threshold and
    takes for :math:`\beta` the mean of the ion levels' asymmetry parameters weighted
    by their partial cross-sections at the same photon energy. No measured branching
    ratio is curated, so the weights are the levels' statistical weights
    (``asymmetry_levels``, :math:`2J+1`), and the mean is formed at the photon energies
    where every level is measured. Its uncertainty combines, in quadrature: the levels'
    uncertainties added linearly with the same weights (the levels share the
    normalisation, the polarisation and nearly the same angular correction, so they
    are taken as fully correlated, the larger of the possibilities); and the largest
    distance of a level's :math:`\beta` from the mean, which bounds how far the mean
    moves for any weights, since every weighted mean lies between the levels' values.
    One dataset of weight 1 (levels not resolved) is returned as it stands.

    Above the mean's last point, a dataset ``asymmetry_continued`` (if named)
    continues :math:`\beta` with its own points, up to its first at or above
    ``until``.

    Parameters
    ----------
    entry : Mapping
        The gas's configuration.
    until : float
        The photon energy, hartree, up to which a continuation is taken.

    Returns
    -------
    tuple of numpy.ndarray
        Photon energies (hartree), :math:`\beta` and its standard uncertainty.
    """
    from optmat._catalogue import dataset  # noqa: PLC0415 - read when first asked

    levels: Mapping[str, float] = entry["asymmetry_levels"]  # type: ignore[assignment]
    measured = [dataset(str(key)) for key in levels]
    weights = np.array([float(weight) for weight in levels.values()])
    weights = weights / np.sum(weights)
    common = measured[0].abscissa_values()
    for other in measured[1:]:
        common = np.intersect1d(common, other.abscissa_values())
    rows = [np.isin(level.abscissa_values(), common) for level in measured]
    values = np.array(
        [level.scaled_values()[row] for level, row in zip(measured, rows, strict=True)]
    )
    spreads = np.array(
        [
            level.standard_uncertainty()[row]
            for level, row in zip(measured, rows, strict=True)
        ]
    )
    beta = weights @ values
    spread = np.hypot(weights @ spreads, np.max(np.abs(values - beta), axis=0))
    ev = common
    if "asymmetry_continued" in entry:
        continued = dataset(str(entry["asymmetry_continued"]))
        x = continued.abscissa_values()
        above = np.flatnonzero(x > ev[-1])
        # Its points above the mean's last, up to and including the first at or above
        # ``until`` (all of them if none is).
        reach = int(np.searchsorted(x[above], until * AU_ENERGY / E_CHARGE)) + 1
        keep = above[:reach]
        ev = np.concatenate((ev, x[keep]))
        beta = np.concatenate((beta, continued.scaled_values()[keep]))
        spread = np.concatenate((spread, continued.standard_uncertainty()[keep]))
    return ev * E_CHARGE / AU_ENERGY, beta, spread


@dataclass(frozen=True)
class _PShellInputs:
    r"""The measured inputs of a ``p`` shell's modulus and the range they cover.

    Attributes
    ----------
    cross_section : _MeasuredCrossSection
        The measured cross-section below the first resonance.
    asymmetry : tuple of numpy.ndarray
        Photon energies (hartree), the measured :math:`\beta` and its standard
        uncertainty (:func:`_measured_asymmetry`).
    energy_range : tuple of float
        The electron energies covered, hartree.
    limits : tuple of str
        Why the range ends below and above.
    gaps : tuple of tuple
        ``(lower, upper, reason)``: electron energies, hartree, refused inside the
        range (the configuration's ``gaps``).
    """

    cross_section: _MeasuredCrossSection
    asymmetry: tuple[np.ndarray, ...]
    energy_range: tuple[float, float]
    limits: tuple[str, str]
    gaps: tuple[tuple[float, float, str], ...] = ()


def _p_shell_inputs(entry: Mapping[str, object], threshold: float) -> _PShellInputs:
    """Return a ``p`` shell's measured inputs, and the range where all exist.

    The range runs from the highest of the cross-section's first sample, the
    asymmetry parameter's first point with every level of the ion measured, the
    upper fine-structure threshold (OEP 12, section 4.7) and the configured lower
    limit ``start_ev`` (if any; its ``start_reason`` is given where it is the highest
    or ties), to the lower of the cross-section's last sample below the first
    resonance (or its last sample, where the configuration lists ``gaps``) and the
    asymmetry parameter's last point. Inside a configured gap nothing is served, and
    no point of the asymmetry parameter there is a node (as no sample of the
    cross-section is, :func:`_entry_cross_section`). Where ``asymmetry_printed`` is
    configured, its printed points replace the digitised ones near them
    (:func:`_with_printed`) before the gaps are applied. The datasets are not admitted
    here: the caller checks data rule 8 on every dataset it reads (:func:`_admitted`)
    first.

    Parameters
    ----------
    entry : Mapping
        The gas's configuration.
    threshold : float
        The measured threshold, hartree.

    Returns
    -------
    _PShellInputs
        The inputs, the range and the reasons it ends.
    """
    measured = _entry_cross_section(entry)
    omega, beta, spread = _measured_asymmetry(entry, float(measured.energies[-1]))
    if "asymmetry_printed" in entry:
        omega, beta, spread = _with_printed(entry, omega, beta, spread)
    to_ev = AU_ENERGY / E_CHARGE
    gaps = _entry_gaps(entry)
    if gaps:
        # A point inside a gap may lie on a resonance: never a node.
        keep = ~_inside(omega * to_ev, gaps)
        omega, beta, spread = omega[keep], beta[keep], spread[keep]
    wavenumber = _first_value(str(entry["upper_threshold"]))  # cm-1
    upper = threshold + 100 * wavenumber * 2 * math.pi * HBAR * C / AU_ENERGY
    starts = {
        "the measured cross-section starts at its first sample": float(
            measured.energies[0]
        ),
        "the measured asymmetry parameter starts at its first point with every level "
        "of the ion measured": float(omega[0]),
        "between the two fine-structure thresholds the amplitude is resonant, a gap "
        "of every table (OEP 12, section 4.7)": upper,
    }
    start_reason, start = max(starts.items(), key=lambda item: item[1])
    if "start_ev" in entry:
        configured = float(cast("float", entry["start_ev"])) / to_ev
        if configured >= start:
            start_reason, start = str(entry["start_reason"]), configured
    last = float(measured.energies[-1])
    sampled = (
        f"the measured cross-section ends at its last sample, photon energy "
        f"{last * to_ev:.2f} eV (OEP 12, phase 3)"
        if gaps
        else f"the measured cross-section ends at its last sample below the first "
        f"resonance ({entry['resonance']}), photon energy {last * to_ev:.2f} eV: "
        f"{entry['upper_reason']} (OEP 12, sections 4.7 and 5)"
    )
    ends = {
        sampled: last,
        "the measured asymmetry parameter ends at its last point, photon energy "
        f"{float(omega[-1]) * to_ev:.2f} eV (OEP 12, phase 3)": float(omega[-1]),
    }
    end_reason, end = min(ends.items(), key=lambda item: item[1])
    return _PShellInputs(
        cross_section=measured,
        asymmetry=(omega, beta, spread),
        energy_range=(start - threshold, end - threshold),
        limits=(
            f"{start_reason}, photon energy {start * to_ev:.2f} eV (OEP 12, phase 3)",
            end_reason,
        ),
        gaps=tuple(
            (lower / to_ev - threshold, upper / to_ev - threshold, reason)
            for lower, upper, reason in gaps
        ),
    )


def _calculated_minimum(table: PartialWaveTable, low: float, high: float) -> float:
    """Return the electron energy of the minimum of a table's modulus on the axis.

    Parameters
    ----------
    table : PartialWaveTable
        A calculated table.
    low, high : float
        The interval searched, electron energies, hartree.

    Returns
    -------
    float
        The energy, hartree, on a grid of 0.001 eV in the table's own interpolation.
    """
    step = _SCAN_STEP_EV * E_CHARGE / AU_ENERGY
    energy = np.arange(low, high + step / 2, step)
    modulus = np.abs(table.amplitude_au(energy + table.threshold_au))
    return float(energy[np.argmin(modulus)])


def _measured_minimum(
    entry: Mapping[str, object], omega: np.ndarray, beta: np.ndarray, threshold: float
) -> tuple[float, float]:
    r"""Return the interval holding the measured minimum of the modulus on the axis.

    The modulus squared on the axis is proportional to :math:`\sigma(1+\beta)/(\omega
    k)` (OEP 12, section 4.10), formed at the measured asymmetry parameter's points in
    the configuration's interval (``minimum_search``), with the subshell's
    cross-section the measured one less the curated cross-sections of the other
    channels there are (``minimum_subtract``), each interpolated linearly. The two
    lowest points must be neighbours; the minimum of a smooth curve through the points
    then lies between the points on either side of them.

    Parameters
    ----------
    entry : Mapping
        The gas's configuration.
    omega : numpy.ndarray
        Photon energies of the asymmetry parameter's points, hartree.
    beta : numpy.ndarray
        The measured asymmetry parameter there.
    threshold : float
        The threshold, hartree.

    Returns
    -------
    tuple of float
        The electron energies, hartree, of the points either side of the two lowest.

    Raises
    ------
    DataError
        If the two lowest points are not neighbours, or the interval holds them at
        its edge.
    """
    from optmat._catalogue import dataset  # noqa: PLC0415 - read when first asked

    to_au = E_CHARGE / AU_ENERGY
    low, high = (float(e) * to_au for e in entry["minimum_search"])  # type: ignore[attr-defined]
    inside = np.flatnonzero((omega >= low) & (omega <= high))
    total = dataset(str(entry["cross_section"]))
    cross_section = np.interp(
        omega[inside], total.abscissa_values() * to_au, total.scaled_values()
    )
    for key in entry["minimum_subtract"]:  # type: ignore[attr-defined]
        other = dataset(str(key))
        cross_section -= np.interp(
            omega[inside], other.abscissa_values() * to_au, other.scaled_values()
        )
    k = np.sqrt(2 * (omega[inside] - threshold))
    axis = cross_section * (1 + beta[inside]) / (omega[inside] * k)
    first, second = sorted(np.argsort(axis)[:2])
    if second != first + 1 or first == 0 or second == len(inside) - 1:
        msg = (
            "the measured minimum on the axis: the two lowest points must be "
            "neighbours inside the interval searched"
        )
        raise DataError(msg)
    below, above = inside[first - 1], inside[second + 1]
    return float(omega[below] - threshold), float(omega[above] - threshold)


def _displacement(
    table: PartialWaveTable, energy: np.ndarray, lower: float, upper: float
) -> np.ndarray:
    r"""Return the displacement term of OEP 12, section 4.10, at electron energies.

    Section 4.10's term is :math:`|\varphi(\varepsilon) - \varphi(\varepsilon -
    \Delta\varepsilon_\mathrm{min})|`, with :math:`\Delta\varepsilon_\mathrm{min}` the
    displacement from the calculated to the measured minimum on the axis, here
    anywhere from ``lower`` to ``upper`` (the measured minimum is in hand as an
    interval): the calculated curve moved by it puts its minimum on the measured one.
    The displacement is the potential's error, so it moves the short-range pieces, the
    radial dipoles :math:`R_{l'}` and the phase shifts :math:`\delta_{l'}`, which are
    taken at :math:`\varepsilon - \Delta`; every Coulomb phase :math:`\sigma_{l'}`,
    which is exact (section 4.10), stays at :math:`\varepsilon`. Below threshold the
    pieces are held at their values there. The term is the largest :math:`|\arg|` of the
    ratio of the displaced complex sum to the undisplaced one, over the window's ends,
    the table's grid energies inside it and a scan at 0.001 eV.

    Parameters
    ----------
    table : PartialWaveTable
        The calculated table of the phase.
    energy : numpy.ndarray
        Electron energies, hartree.
    lower, upper : float
        The least and the greatest displacement, hartree, signed: the measured
        minimum less the calculated one.

    Returns
    -------
    numpy.ndarray
        The term, rad.
    """
    step = _SCAN_STEP_EV * E_CHARGE / AU_ENERGY
    grid = table.energies
    term = np.empty(len(energy))
    for index, centre in enumerate(energy):
        low = max(centre - upper, float(grid[0]))
        high = centre - lower
        shifted = np.concatenate(
            (
                [low, high],
                grid[(grid > low) & (grid < high)],
                np.arange(low, high, step),
            )
        )
        displaced = table._bracket(
            np.full(shifted.shape, centre), table._pieces_au(shifted)
        )
        here = np.array([centre])
        undisplaced = table._bracket(here, table._pieces_au(here))
        term[index] = float(np.max(np.abs(np.angle(displaced / undisplaced))))
    return term


def _consistency_at(x: float, delta: float, beta: float, spread: float) -> float:
    r"""Return the consistency term of the relative phase at one energy.

    Section 4.10 bounds the relative part :math:`\arg(1 - 2x e^{i\Delta})` by the
    calculation's own :math:`\beta = (2x^2 - 4x\cos\Delta)/(1 + 2x^2)` against the
    measured one. Two constructions move the calculation onto the measurement: keep
    :math:`\Delta` and solve for :math:`x` (the root nearer the calculated :math:`x`),
    or keep :math:`x` and solve for :math:`\Delta` (the root nearer the calculated
    :math:`\Delta`). Each gives a change of the relative phase; each is maximised over
    the measured :math:`\beta \pm` its uncertainty, at :data:`_BETA_SAMPLES` values and
    at the reality edges inside that interval, where the construction's two roots meet.
    A construction with no real solution anywhere in the interval cannot reproduce
    the measurement and gives nothing: the term is then the other's.

    Parameters
    ----------
    x : float
        The calculated :math:`R_2/R_0`.
    delta : float
        The calculated :math:`\Delta = \eta_2 - \eta_0`, rad.
    beta, spread : float
        The measured asymmetry parameter and its standard uncertainty.

    Returns
    -------
    float
        The larger of the two constructions' changes, rad; NaN if neither has a real
        solution anywhere in the interval.
    """
    cosine = math.cos(delta)
    calculated = 1 - 2 * x * np.exp(1j * delta)
    samples = beta + spread * np.linspace(-1, 1, _BETA_SAMPLES)
    changes: list[float] = []
    # Keep Delta: 2(1 - b) y^2 - 4 cos(Delta) y - b = 0; the edges where its
    # discriminant 16 cos^2 + 8 b (1 - b) vanishes.
    root = math.sqrt(1 + 8 * cosine**2)
    edges = [b for b in ((1 - root) / 2, (1 + root) / 2) if abs(b - beta) < spread]
    values = np.concatenate((samples, edges))
    discriminant = 16 * cosine**2 + 8 * values * (1 - values)
    discriminant[_BETA_SAMPLES:] = 0.0
    real = discriminant >= 0
    linear = -4 * cosine
    with np.errstate(divide="ignore", invalid="ignore"):
        q = (
            -(linear + np.copysign(np.sqrt(np.where(real, discriminant, 0)), linear))
            / 2
        )
        roots = np.stack((q / (2 * (1 - values)), -values / q))
    roots = np.where(np.isfinite(roots), roots, np.inf)
    nearer = roots[np.argmin(np.abs(roots - x), axis=0), np.arange(len(values))]
    found = real & np.isfinite(nearer)
    if np.any(found):
        moved = 1 - 2 * nearer[found] * np.exp(1j * delta)
        changes.append(float(np.max(np.abs(np.angle(moved / calculated)))))
    # Keep x: cos(Delta') = (2 x^2 - b (1 + 2 x^2)) / (4 x); the edges where it is -1
    # or +1.
    edges = [
        b
        for b in ((2 * x**2 + sign * 4 * x) / (1 + 2 * x**2) for sign in (1, -1))
        if abs(b - beta) < spread
    ]
    values = np.concatenate((samples, edges))
    with np.errstate(divide="ignore", invalid="ignore"):
        cosines = (2 * x**2 - values * (1 + 2 * x**2)) / (4 * x)
    cosines[_BETA_SAMPLES:] = np.clip(np.round(cosines[_BETA_SAMPLES:]), -1, 1)
    found = np.abs(cosines) <= 1
    if np.any(found):
        sign = 1.0 if math.remainder(delta, 2 * math.pi) >= 0 else -1.0
        moved = 1 - 2 * x * np.exp(1j * sign * np.arccos(cosines[found]))
        changes.append(float(np.max(np.abs(np.angle(moved / calculated)))))
    return max(changes) if changes else math.nan


def _consistency(
    photon_ev: np.ndarray,
    x: np.ndarray,
    delta: np.ndarray,
    beta: np.ndarray,
    spread: np.ndarray,
) -> np.ndarray:
    r"""Return the consistency term of the relative phase (:func:`_consistency_at`).

    Parameters
    ----------
    photon_ev : numpy.ndarray
        Photon energies, eV, for the message.
    x, delta : numpy.ndarray
        The calculated :math:`R_2/R_0` and :math:`\eta_2 - \eta_0` there.
    beta, spread : numpy.ndarray
        The measured asymmetry parameter and its standard uncertainty there.

    Returns
    -------
    numpy.ndarray
        The term, rad.

    Raises
    ------
    DataError
        Where neither construction has a real solution: the calculation's :math:`x`
        and :math:`\Delta` cannot each be moved onto the measured :math:`\beta`, and
        the term is not defined; the table is refused rather than given a bound.
    """
    term = np.array(
        [
            _consistency_at(*values)
            for values in zip(x, delta, beta, spread, strict=True)
        ]
    )
    missing = np.flatnonzero(np.isnan(term))
    if len(missing):
        msg = (
            f"at a photon energy of {photon_ev[missing[0]]:.2f} eV neither R_2/R_0 nor "
            "eta_2 - eta_0 of the calculation can be moved onto the measured asymmetry "
            "parameter: the phase uncertainty of OEP 12, section 4.10, is not defined"
        )
        raise DataError(msg)
    return term


def _calculated_phase_table(species: Gas, entry: Mapping[str, object]) -> MeasuredTable:
    r"""Return the recommended table of a ``p`` shell, with a calculated phase.

    The modulus is the measured one: the measured cross-section below the first
    resonance and the measured asymmetry parameter (:func:`_measured_asymmetry`). The
    phase is the calculated
    table's (``phase_potential``) at the same electron energy (OEP 12, Q12), which must
    pass the gate on the threshold phase. Its uncertainty is, at the calculated
    table's grid energies, the largest of: the threshold floor (the larger of the
    partial waves' distances at the gate); the sensitivity (the largest difference
    from the other potentials' phases, ``phase_comparisons``); the displacement term,
    over the displacements from the calculated minimum to the interval holding the
    measured one, located with ``minimum_asymmetry`` (:func:`_measured_minimum`,
    :func:`_displacement`); and the
    consistency of the calculation's own :math:`\beta` with the measured one
    (:func:`_consistency`), which section 4.10 names among the bounds on the relative
    phase and which is added to its three stated terms as the conservative reading.
    Every dataset read is admitted by :func:`_admitted`.

    Parameters
    ----------
    species : Gas
        The gas.
    entry : Mapping
        Its configuration.

    Returns
    -------
    MeasuredTable
        Table E, from the highest of the measurements' first points and the upper
        fine-structure threshold to the lower of the cross-section's last sample
        below the first resonance and the asymmetry parameter's last point.

    Raises
    ------
    DataError
        If an input is refused (:func:`_admitted`, :func:`_measured_minimum`) or the
        consistency term is not defined (:func:`_consistency`).
    UnavailableModelError
        If the calculated phase fails the gate on the threshold phase.
    """
    from optmat._catalogue import dataset  # noqa: PLC0415 - read when first asked

    status, reason = _standing(entry)
    # Each dataset once: one may be read twice (a continuation and the minimum).
    keys = tuple(
        dict.fromkeys(
            (
                str(entry["cross_section"]),
                str(entry["resonance"]),
                *_asymmetry_keys(entry),
                str(entry["upper_threshold"]),
                *(str(key) for key in entry["minimum_subtract"]),  # type: ignore[attr-defined]
            )
        )
    )
    approvals = _admitted(entry, keys)
    potential = str(entry["phase_potential"])
    reference = _calculated_table(species, potential)
    if not reference.gate_passed:
        msg = (
            f"{species.value} has no recommended photorecombination table: the "
            f"calculated phase in the potential {potential} fails the gate on the "
            "threshold phase (OEP 12, V7)"
        )
        raise UnavailableModelError(msg)
    threshold = reference.threshold_au
    to_au = E_CHARGE / AU_ENERGY
    to_ev = AU_ENERGY / E_CHARGE
    inputs = _p_shell_inputs(entry, threshold)
    measured, (omega, beta, spread) = inputs.cross_section, inputs.asymmetry
    low, high = inputs.energy_range
    grid = reference.energies
    energies = np.concatenate(([low], grid[(grid > low) & (grid < high)], [high]))
    phase = reference._bracket_phase(energies)
    floor = max(result.distance for result in reference.gate)
    sensitivity = np.zeros(len(energies))
    for other in entry["phase_comparisons"]:  # type: ignore[attr-defined]
        compared = _calculated_table(species, str(other))._bracket_phase(energies)
        sensitivity = np.maximum(
            sensitivity, np.abs(np.angle(np.exp(1j * (phase - compared))))
        )
    search = tuple(float(e) * to_au - threshold for e in entry["minimum_search"])  # type: ignore[attr-defined]
    calculated = _calculated_minimum(reference, *search)
    # The measured minimum lies far above the table (OEP 12, section 4.6), where the
    # asymmetry parameter is a different dataset's (minimum_asymmetry).
    minimum = dataset(str(entry["minimum_asymmetry"]))
    below, above = _measured_minimum(
        entry,
        minimum.abscissa_values() * to_au,
        minimum.scaled_values(),
        threshold,
    )
    displacement = _displacement(
        reference, energies, below - calculated, above - calculated
    )
    pieces = reference._pieces_au(energies)
    s_wave, d_wave = reference.partial_waves
    relative = _coulomb_difference(
        reference.partial_waves, np.sqrt(2 * energies), reference.charge
    )
    consistency = _consistency(
        (threshold + energies) * to_ev,
        pieces[d_wave][0] / pieces[s_wave][0],
        relative[d_wave] + pieces[d_wave][1] - pieces[s_wave][1],
        np.interp(threshold + energies, omega, beta),
        np.interp(threshold + energies, omega, spread),
    )
    potentials = (potential, *entry["phase_comparisons"])  # type: ignore[misc]
    return MeasuredTable(
        material=species.value,
        subshell=reference.subshell,
        electrons=reference.electrons,
        charge=reference.charge,
        threshold_au=threshold,
        energy_range=(low, high),
        cross_section_energies=measured.energies,
        cross_sections=measured.values,
        cross_section_uncertainties=measured.relative,
        asymmetry_energies=omega,
        asymmetries=beta,
        asymmetry_uncertainties=spread,
        phase_energies=energies,
        phase_uncertainties=np.max(
            np.broadcast_arrays(floor, sensitivity, displacement, consistency), axis=0
        ),
        phase_table=reference,
        approved_figures=approvals,
        gate=reference.gate,
        amplitude_gaps=inputs.gaps,
        limits=inputs.limits,
        sources=tuple(
            dict.fromkeys(
                [str(name).partition("/")[0] for name in keys]
                + [str(p) for p in potentials]
                + [reference.sources[-1]]
            )
        ),
        status=status,
        status_reason=reason,
    )
