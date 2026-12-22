# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Strong-field ionisation rates of the noble gases (TC-652 to TC-662).

The rate at which an atom loses an electron in a linearly polarised field of amplitude
:math:`F` and angular frequency :math:`\omega` is built here from three factors, each
validated against its own references (the manual page *Ionisation rates*):

.. math::

   W(F, \omega) = N_\text{eff} \sum_c p_c\;
       w_c^\text{PPT}(F, \omega)\; S_c(F).

- :math:`w^\text{PPT}` is the rate of **one electron** in the orbital
  :math:`(l, m = 0)`: Perelomov, Popov and Terent'ev's rate in a short-range potential
  (their eq. 54) times a Coulomb factor (:func:`coulomb_factor`). The default's is
  Perelomov and Popov's (1967) static factor :math:`(2F_0/F)^{2n^*}`, eq. (42), times
  :math:`(1 + 2\gamma/e)^{-2n^* c s}` with :math:`s = n^*\omega/2I_p`, fitted to
  one-electron calculations (``frequency``; TC-831, TC-848). For :math:`\omega \to 0`
  it is the cycle average of the static tunnelling rate (:func:`tunnelling_rate_au`).
- :math:`S` is the correction of that rate at finite field, fitted by Tong and Lin
  (2005) or by Zhang, Lan and Lu (2014) to exact static rates of one electron in a model
  potential (:func:`tong_lin_factor`, :func:`zhang_factor`).
- :math:`N_\text{eff}` is the rate of the atom over that of the one electron, a
  constant per gas set from all-electron calculations and measurements (``data/gas/
  ionisation_rates.toml``). Its weak-field limit is 2, the two electrons of the
  :math:`m = 0` orbital (Tolstikhin, Madsen and Morishita 2014, section II G); at
  working fields it is 0.8 to 1.5: about 1 for argon, 1.35 for krypton, 1.5 for
  xenon, 1.47 for helium (TC-847, TC-848, TC-850).
- The sum is over the fine-structure levels :math:`c` of the ion a :math:`p` shell
  leaves, :math:`^2P_{3/2}` and :math:`^2P_{1/2}`, each with its own ionisation
  energy, with the weights :math:`p_c = 2/3` and :math:`1/3` of the :math:`m = 0`
  orbital.

Atomic units throughout the functions whose names end in ``_au``: :math:`\kappa =
\sqrt{2 I_p}`, :math:`n^* = Z/\kappa`, :math:`F_0 = \kappa^3`, and the Keldysh
parameter :math:`\gamma = \omega\kappa/F`. :class:`IonisationRateModel` takes and
returns SI: fields in V/m, rates in s\ :sup:`-1`, wavelengths in m.

**Two rates** are given, of the same model:

- the **cycle-averaged** rate as a function of the field's amplitude, which is what
  the theory defines (:meth:`IonisationRateModel.cycle_averaged_rate`);
- the **instantaneous** rate as a function of the field itself, for a calculation
  that resolves the carrier (:meth:`IonisationRateModel.instantaneous_rate`). Its
  average over a cycle is the cycle-averaged rate, to 4 %, at any Keldysh parameter
  (TC-662, TC-828), so that a pulse ionises the same fraction
  whichever rate is used; in a static field it is the static rate. It does not give
  the timing of the ionisation within the cycle at :math:`\gamma \gtrsim 1`.

**What is not here**, and why (the manual page has the evidence):

- the factor :math:`(1 + \gamma^2)^{-n^*}` that Ilkov, Decker and Chin (1992, eq. 8)
  and Bergé et al. (2007, eq. B14) carry in the Coulomb term. No paper derives it, and
  it makes the rate too low by 2 at :math:`\gamma = 1` and by 8 at :math:`\gamma = 3`
  against time-dependent Schrödinger calculations. It is available
  (``coulomb="ilkov"``), as is Popruzhenko et al.'s factor (``"popruzhenko"``), to
  reproduce rates computed with them;
- a Stark shift of the ionisation energy and a factor for the polarisation of the ion.
  For the active electron they are inside :math:`S`; for the rest of the atom they are
  inside :math:`N_\text{eff}`.

References
----------
- A. M. Perelomov, V. S. Popov and M. V. Terent'ev, "Ionization of atoms in an
  alternating electric field", Sov. Phys. JETP 23, 924 (1966).
- A. M. Perelomov and V. S. Popov, "Ionization of atoms in an alternating
  electrical field. III", Sov. Phys. JETP 25, 336 (1967).
- A. M. Perelomov, V. S. Popov and V. P. Kuznetsov, "Allowance for the Coulomb
  interaction in multiphoton ionization", Sov. Phys. JETP 27, 451 (1968).
- S. F. J. Larochelle, A. Talebpour and S. L. Chin, "Coulomb effect in
  multiphoton ionization of rare-gas atoms", J. Phys. B 31, 1215 (1998).
- X. M. Tong, Z. X. Zhao and C. D. Lin, "Theory of molecular tunneling ionization",
  Phys. Rev. A 66, 033402 (2002).
- X. M. Tong and C. D. Lin, "Empirical formula for static field ionization rates
  of atoms and molecules by lasers in the barrier-suppression regime", J. Phys. B 38,
  2593 (2005).
- Q. Zhang, P. Lan and P. Lu, "Empirical formula for over-barrier strong-field
  ionization", Phys. Rev. A 90, 043410 (2014).
- F. A. Ilkov, J. E. Decker and S. L. Chin, "Ionization of atoms in the tunnelling
  regime with experimental evidence using Hg atoms", J. Phys. B 25, 4005 (1992).
- L. Bergé, S. Skupin, R. Nuter, J. Kasparian and J.-P. Wolf, "Ultrashort
  filaments of light in weakly ionized, optically transparent media", Rep. Prog. Phys.
  70, 1633 (2007).
- S. V. Popruzhenko, V. D. Mur, V. S. Popov and D. Bauer, "Strong field ionization
  rate for arbitrary laser frequencies", Phys. Rev. Lett. 101, 193003 (2008).
- O. I. Tolstikhin, L. B. Madsen and T. Morishita, "Weak-field asymptotic theory
  of tunneling ionization in many-electron atomic and molecular systems", Phys. Rev. A
  89, 013421 (2014).
- M. V. Ammosov, N. B. Delone and V. P. Krainov, "Tunnel ionization of complex
  atoms and of atomic ions in an alternating electromagnetic field", Sov. Phys. JETP
  64, 1191 (1986).
"""

import dataclasses
import functools
import math
import tomllib
import warnings
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field, replace
from typing import Any, ClassVar, Final, Literal, get_args

import numpy as np
from jaxtyping import Float
from numpy.typing import ArrayLike
from scipy import special

from optmat import _catalogue
from optmat.constants import (
    AU_ANGULAR_FREQUENCY,
    AU_ENERGY,
    AU_FIELD,
    E_CHARGE,
    HBAR,
    C,
)
from optmat.datasets import Dataset
from optmat.exceptions import (
    ArgumentError,
    DataError,
    ModelRangeWarning,
    UnavailableModelError,
)
from optmat.gas import GAS_DATA_DIRECTORY
from optmat.gas.gases import Gas, as_gas
from optmat.gas.ionisation import (
    IonisationParameters,
    hartree_coefficient_squared,
    ionisation_parameters,
)
from optmat.gas.ions import (
    IonisationStage,
    charge_states,
    ionisation_stage,
    p_shell_channels,
    p_shell_ground_term,
)
from optmat.identity import Identified, parse_status, source_ids
from optmat.materials import materials

__all__ = [
    "EVALUATION_VERSION",
    "HIGHER_STAGE_MODEL",
    "IONISATION_RATES_FILE",
    "AlignedIonisationRateModel",
    "AlignmentComponents",
    "AlignmentRange",
    "Averaging",
    "Channel",
    "ChannelSum",
    "CoulombFactor",
    "IonisationRateModel",
    "StaticCorrection",
    "Structure",
    "channel_factor",
    "channel_function",
    "circular_enhancement",
    "circular_saddle_point",
    "coulomb_factor",
    "cycle_average",
    "cycle_average_factor",
    "ionisation_ladder",
    "ionisation_rate_coverage",
    "ionisation_rate_model",
    "ionisation_rate_models",
    "keldysh_parameter",
    "power_law_average",
    "ppt_exponent_function",
    "short_range_rate_au",
    "tong_lin_factor",
    "tunnelling_rate_au",
    "zhang_factor",
]

EVALUATION_VERSION: Final = 2
"""The version of this module's evaluation code, in the identity of every model that
evaluates through it; raised whenever the code changes its output (OEP 1, section 4.8).
"""

IONISATION_RATES_FILE: Final = GAS_DATA_DIRECTORY / "ionisation_rates.toml"
"""The named rate models and their constants per gas, each with its reason."""

CoulombFactor = Literal["static", "ilkov", "popruzhenko", "frequency"]
"""The Coulomb factor of the rate (:func:`coulomb_factor`)."""

StaticCorrection = Literal["tong-lin", "zhang", "none"]
"""The correction of the one-electron static rate at finite field."""

Averaging = Literal["consistent", "tunnelling"]
"""How the cycle-averaged and the instantaneous rate are related.

``consistent``: the average of the instantaneous rate over a cycle is the
cycle-averaged rate, at any Keldysh parameter (the averages over a cycle computed by
quadrature; TC-662, TC-828).
``tunnelling``: the two differ by the factor of the tunnelling limit,
:func:`cycle_average_factor`, as in the literature's forms.
"""

ChannelSum = Literal["integral", "sum"]
"""How the sum over the above-threshold channels is taken (:func:`channel_factor`)."""

Structure = Literal["tong_2002", "hartree", "hartree_scaled"]
"""Where the asymptotic coefficient of the orbital comes from.

``tong_2002``: a coefficient :math:`C_l` in Tong et al.'s normalisation, the same at
every channel. ``hartree``: Ammosov et al.'s eq. (19) with :math:`l^* = n^* - 1` at each
channel's energy. ``hartree_scaled``: the same formula times a constant factor on the
coefficient, so that its dependence on the channel's energy is Hartree's and its value
at one energy is another source's (OEP 11, the later stages of argon).
"""

_SERIES_LIMIT: Final = 1e-2
"""Keldysh parameter below which the functions of gamma come from their series.

The closed forms are differences of terms that agree to leading order, and lose
``eps / gamma^2`` of relative accuracy. The series are truncated at relative order
``gamma^6``, 1e-12 at the switch, so the two are equally accurate where they meet.
"""

_SLOPE_STEP: Final = 1e-3
"""Relative step of the field in the logarithmic slope that scales the average's nodes.

The slope only places the nodes of :func:`_log_cycle_averages`; its rounding error,
1e-16 x 30 / 1e-3 = 3e-12 for a logarithm of 30, moves the average by far less.
"""

_AVERAGE_NODES: Final = 32
"""Gauss-Legendre nodes of the average over a cycle (:func:`_log_cycle_averages`)."""

_AVERAGE_SPAN: Final = 5.0
"""The nodes span t sqrt(1 + s) in [0, 5], where the integrand has fallen to e^-25."""

_FREQUENCY_CONSTANT: Final = 5.25
"""The constant :math:`c` of the ``frequency`` Coulomb factor (:func:`coulomb_factor`).

Fitted to the one-electron ionised fractions of argon for one 10 fs pulse at 400, 800
and 1030 nm (``travers_2026_trecx``, yields below 0.75): the least root-mean-square
logarithm of model over calculation, a factor of 1.17 against 1.78 for the static
factor (TC-831).
"""

_SUM_BLOCK: Final = 256
"""Terms of the channel sum evaluated per block."""

_SUM_MAXIMUM: Final = 1 << 22
"""Most terms of the channel sum before it is refused."""

_ZHANG_RANGE: Final = (0.5, 4.5)
"""The range of F/F_b over which Zhang et al. fitted their factor."""

_TONG_LIN_MAXIMUM: Final = 2.0
"""F/F_b up to which Tong and Lin's factor holds (Zhang et al. 2014)."""

_MINIMUM_WAVELENGTH: Final = 350e-9
"""Shortest wavelength, m, at which the rates were compared with references (390 nm).

In the vacuum ultraviolet the rate fails: for argon at 140 nm it is an order of
magnitude above a time-dependent Schrödinger calculation (TC-653). It is the limit of a
neutral atom (a charge of one); an ion's is :data:`_MAXIMUM_PHOTON_FRACTION`.
"""

_MAXIMUM_PHOTON_FRACTION: Final = 0.225
"""Largest photon energy, as a fraction of the ionisation energy, of an ion's rate.

Argon's 350 nm (:data:`_MINIMUM_WAVELENGTH`) written in the variable the rate depends
on, omega / I_p, for every charge above one (OEP 11, Q15; TC-1102): the limit counts the
photons an ionisation takes, which the scaling of a hydrogen-like ion leaves unchanged.
101 nm for He+. The neutrals keep 350 nm.
"""


def keldysh_parameter(
    field_au: Float[np.ndarray, " *shape"], omega_au: float, ionization_energy_au: float
) -> Float[np.ndarray, " *shape"]:
    r"""Return the Keldysh parameter :math:`\gamma = \omega\kappa / F`.

    Perelomov et al. (1966), after eq. (1): the ratio of the field's frequency to the
    frequency of tunnelling, :math:`\omega_t = F/\kappa`.

    Parameters
    ----------
    field_au : numpy.ndarray
        Field amplitude, atomic units, > 0.
    omega_au : float
        Angular frequency of the field, atomic units, >= 0.
    ionization_energy_au : float
        Ionisation energy, hartree, > 0.

    Returns
    -------
    numpy.ndarray
        :math:`\gamma`, with the shape of ``field_au``.

    Examples
    --------
    Argon at 800 nm and 1e14 W/cm\ :sup:`2` (0.05338 au):

    >>> import numpy as np
    >>> gamma = keldysh_parameter(np.array(0.05338), 0.056954, 0.57916)
    >>> f"{float(gamma):.3f}"
    '1.148'
    """
    return np.asarray(omega_au * math.sqrt(2 * ionization_energy_au) / field_au)


def ppt_exponent_function(
    gamma: Float[np.ndarray, " *shape"],
) -> Float[np.ndarray, " *shape"]:
    r"""Return :math:`g(\gamma)` of the exponent of the rate.

    Perelomov et al. (1966), eq. (33):

    .. math::

       g(\gamma) = \frac{3}{2\gamma} \left[ \left(1 + \frac{1}{2\gamma^2}\right)
           \operatorname{arsinh}\gamma - \frac{\sqrt{1 + \gamma^2}}{2\gamma} \right],

    so that the rate is proportional to :math:`\exp[-(2F_0/3F)\, g(\gamma)]`. It is 1
    in the tunnelling limit, where it has the series :math:`1 - \gamma^2/10 +
    9\gamma^4/280` (their eq. 59 gives the first two terms).

    Parameters
    ----------
    gamma : numpy.ndarray
        Keldysh parameter, >= 0.

    Returns
    -------
    numpy.ndarray
        :math:`g(\gamma)`, in (0, 1].

    Examples
    --------
    >>> import numpy as np
    >>> f"{float(ppt_exponent_function(np.array(1.0))):.6f}"
    '0.922430'
    """
    gamma = np.asarray(gamma, dtype=float)
    small = gamma < _SERIES_LIMIT
    safe = np.where(small, 1.0, gamma)
    closed = (
        1.5
        / safe
        * ((1 + 0.5 / safe**2) * np.arcsinh(safe) - np.sqrt(1 + safe**2) / (2 * safe))
    )
    series = 1 - gamma**2 / 10 + 9 * gamma**4 / 280
    return np.asarray(np.where(small, series, closed))


def _alpha(gamma: Float[np.ndarray, " *shape"]) -> Float[np.ndarray, " *shape"]:
    r"""Return :math:`\alpha(\gamma)`, the decay constant of the channel sum.

    Perelomov et al. (1966), eq. (34): :math:`\alpha = 2[\operatorname{arsinh}\gamma
    - \gamma/\sqrt{1+\gamma^2}]`. Its
    series is :math:`(2/3)\gamma^3 (1 - 9\gamma^2/10 + 45\gamma^4/56)`.

    Parameters
    ----------
    gamma : numpy.ndarray
        Keldysh parameter, > 0.

    Returns
    -------
    numpy.ndarray
        :math:`\alpha(\gamma)`, > 0.
    """
    small = gamma < _SERIES_LIMIT
    closed = 2 * (np.arcsinh(gamma) - gamma / np.sqrt(1 + gamma**2))
    series = 2 / 3 * gamma**3 * (1 - 0.9 * gamma**2 + 45 / 56 * gamma**4)
    return np.asarray(np.where(small, series, closed))


def _beta(gamma: Float[np.ndarray, " *shape"]) -> Float[np.ndarray, " *shape"]:
    r"""Return :math:`\beta(\gamma) = 2\gamma/\sqrt{1 + \gamma^2}`.

    Perelomov et al. (1966), after eq. (55).

    Parameters
    ----------
    gamma : numpy.ndarray
        Keldysh parameter, > 0.

    Returns
    -------
    numpy.ndarray
        :math:`\beta(\gamma)`, in (0, 2).
    """
    return np.asarray(2 * gamma / np.sqrt(1 + gamma**2))


def channel_function(
    m: int, x: Float[np.ndarray, " *shape"]
) -> Float[np.ndarray, " *shape"]:
    r"""Return :math:`w_m(x)`, the weight of one above-threshold channel.

    Perelomov et al. (1966), eq. (56):

    .. math::

       w_m(x) = e^{-x^2} \int_0^x e^{y^2} (x^2 - y^2)^{|m|}\, dy.

    For :math:`m = 0` it is Dawson's integral. For any :math:`m` the integral is
    :math:`\tfrac{\sqrt\pi}{2} \tfrac{|m|!}{\Gamma(|m| + 3/2)} x^{2|m|+1}
    \,{}_1F_1(\tfrac12; |m| + \tfrac32; x^2)`, and Kummer's transformation,
    :math:`e^{-z}\,{}_1F_1(a; b; z) = {}_1F_1(b - a; b; -z)`, removes the exponential,
    so that nothing overflows at large :math:`x`.

    Parameters
    ----------
    m : int
        Magnetic quantum number; only :math:`|m|` enters.
    x : numpy.ndarray
        Argument, >= 0.

    Returns
    -------
    numpy.ndarray
        :math:`w_m(x)`, which rises as :math:`x^{2|m|+1}` and falls as
        :math:`|m|!/(2x)`.

    Examples
    --------
    >>> import numpy as np
    >>> f"{float(channel_function(0, np.array(1.0))):.6f}"
    '0.538080'
    """
    order = abs(m)
    x = np.asarray(x, dtype=float)
    if order == 0:
        return np.asarray(special.dawsn(x))
    prefactor = (
        math.sqrt(math.pi) * math.factorial(order) / (2 * math.gamma(order + 1.5))
    )
    return np.asarray(
        prefactor
        * x ** (2 * order + 1)
        * special.hyp1f1(order + 1.0, order + 1.5, -(x**2))
    )


def _channel_sum(
    m: int,
    alpha: Float[np.ndarray, " n"],
    beta: Float[np.ndarray, " n"],
    nu: Float[np.ndarray, " n"],
    tolerance: float,
) -> Float[np.ndarray, " n"]:
    r"""Return :math:`\sum_{n \ge \nu} e^{-\alpha(n - \nu)} w_m(\sqrt{\beta(n - \nu)})`.

    The sum of Perelomov et al.'s eq. (55), over the numbers of photons above the
    threshold :math:`\nu`. Past the maximum of :math:`w_m` the terms fall at least as
    fast as :math:`e^{-\alpha k}`, so the remainder after a term :math:`t` is below
    :math:`t/\alpha`; blocks of terms are added until that bound is below
    ``tolerance`` of the sum.

    Parameters
    ----------
    m : int
        Magnetic quantum number.
    alpha, beta : numpy.ndarray
        The functions of gamma, shape ``(n,)``.
    nu : numpy.ndarray
        Threshold in photons, shape ``(n,)``.
    tolerance : float
        Relative bound on the truncated remainder.

    Returns
    -------
    numpy.ndarray
        The sum, shape ``(n,)``.

    Raises
    ------
    DataError
        If the sum needs more than :data:`_SUM_MAXIMUM` terms (a Keldysh parameter
        below about 0.02; use the integral there).
    """
    offset = np.ceil(nu) - nu
    total = np.zeros_like(alpha)
    # w_m peaks below x = 2 (|m| + 1): the bound on the remainder holds past it.
    minimum = int(np.max(4 * (abs(m) + 1) ** 2 / beta)) + 2
    start = 0
    while start < _SUM_MAXIMUM:
        index = np.arange(start, start + _SUM_BLOCK, dtype=float)
        distance = offset[:, None] + index[None, :]
        terms = np.exp(-alpha[:, None] * distance) * channel_function(
            m, np.sqrt(beta[:, None] * distance)
        )
        total += terms.sum(axis=1)
        start += _SUM_BLOCK
        if start >= minimum and np.all(terms[:, -1] <= tolerance * alpha * total):
            return total
    msg = (
        f"the channel sum needs more than {_SUM_MAXIMUM} terms (smallest alpha "
        f"{float(np.min(alpha)):.2g}); use channel_sum='integral'"
    )
    raise DataError(msg)


def channel_factor(
    m: int,
    gamma: Float[np.ndarray, " *shape"],
    threshold: Float[np.ndarray, " *shape"] | None = None,
    *,
    tolerance: float = 1e-6,
) -> Float[np.ndarray, " *shape"]:
    r"""Return :math:`A_m(\omega, \gamma)`, the factor of the above-threshold channels.

    Perelomov et al. (1966), eq. (55):

    .. math::

       A_m(\omega, \gamma) = \frac{4}{\sqrt{3\pi}} \frac{1}{|m|!}
           \frac{\gamma^2}{1 + \gamma^2}
           \sum_{n \ge \nu} e^{-\alpha (n - \nu)}\, w_m\!\left(\sqrt{\beta (n - \nu)}
           \right),
       \qquad \nu = \frac{I_p}{\omega} \left(1 + \frac{1}{2\gamma^2}\right),

    which tends to 1 for :math:`\gamma \to 0`. With ``threshold`` (:math:`\nu`) the
    sum is taken term by term. It then has a step wherever :math:`\nu` passes an
    integer (a channel closes as the ponderomotive energy grows). Without it the sum is
    replaced by its integral over the number of photons, which is smooth:

    .. math::

       \int_0^\infty e^{-\alpha x}\, w_m(\sqrt{\beta x})\, dx
       = \frac{\sqrt\pi}{2}\, |m|!\, \frac{\beta^{|m|}}{(\alpha + \beta)^{|m| + 1}}
         \sqrt{\frac{\beta}{\alpha}}.

    The integral is within 10 % of the sum for :math:`\gamma < 1.5` and within 50 % up
    to :math:`\gamma = 3` (TC-654).

    Parameters
    ----------
    m : int
        Magnetic quantum number.
    gamma : numpy.ndarray
        Keldysh parameter, > 0.
    threshold : numpy.ndarray or None, optional
        :math:`\nu`, the threshold in photons, with the shape of ``gamma``: take the
        sum. None: take the integral.
    tolerance : float, optional
        Relative bound on the truncated remainder of the sum.

    Returns
    -------
    numpy.ndarray
        :math:`A_m`, with the shape of ``gamma``.

    Examples
    --------
    The tunnelling limit of the integral:

    >>> import numpy as np
    >>> f"{float(channel_factor(0, np.array(1e-3))):.4f}"
    '1.0000'
    """
    gamma = np.asarray(gamma, dtype=float)
    order = abs(m)
    alpha = _alpha(gamma)
    beta = _beta(gamma)
    if threshold is None:
        total = (
            0.5
            * math.sqrt(math.pi)
            * math.factorial(order)
            * beta**order
            / (alpha + beta) ** (order + 1)
            * np.sqrt(beta / alpha)
        )
    else:
        shape = gamma.shape
        total = _channel_sum(
            order,
            alpha.ravel(),
            beta.ravel(),
            np.broadcast_to(np.asarray(threshold, dtype=float), shape).ravel(),
            tolerance,
        ).reshape(shape)
    return np.asarray(
        4
        / math.sqrt(3 * math.pi)
        / math.factorial(order)
        * gamma**2
        / (1 + gamma**2)
        * total
    )


def _angular_factor(l: int, m: int) -> float:  # noqa: E741 - l is the orbital's symbol
    r"""Return :math:`f(l, m) = (2l+1)(l+|m|)! / (2^{|m|} |m|! (l-|m|)!)`.

    Perelomov et al. (1966), eq. (4).

    Parameters
    ----------
    l : int
        Orbital angular momentum, >= 0.
    m : int
        Magnetic quantum number, ``|m| <= l``.

    Returns
    -------
    float
        The angular factor.

    Raises
    ------
    ValueError
        If ``|m| > l``.
    """
    order = abs(m)
    if order > l:
        msg = f"|m| = {order} exceeds l = {l}"
        raise ValueError(msg)
    return (
        (2 * l + 1)
        * math.factorial(l + order)
        / (2**order * math.factorial(order) * math.factorial(l - order))
    )


def tunnelling_rate_au(
    field_au: Float[np.ndarray, " *shape"],
    ionization_energy_au: float,
    coefficient_squared: float,
    l: int,  # noqa: E741 - l is the orbital's symbol
    m: int = 0,
    charge: float = 1.0,
) -> Float[np.ndarray, " *shape"]:
    r"""Return the static tunnelling rate of one electron, to leading order.

    Perelomov et al. (1966), eq. (4):

    .. math::

       w_\text{stat}(F) = I_p\, |C_{\kappa l}|^2\, f(l, m)
           \left(\frac{2F_0}{F}\right)^{2n^* - |m| - 1}
           \exp\left(-\frac{2F_0}{3F}\right),

    with the orbital's asymptotic form :math:`\psi \to C_{\kappa l}\, \kappa^{3/2}
    (\kappa r)^{n^* - 1} e^{-\kappa r}\, Y_{lm}` (their eq. 6). Tong, Zhao and Lin's
    (2002) eq. (7) is the same rate with their coefficient :math:`C_l =
    C_{\kappa l}\, \kappa^{n^* + 1/2}`. It is exact for :math:`F \to 0` and too high at
    any field of practical interest: by 1.9 for argon at 0.64 of the barrier-suppression
    field (TC-655).

    Parameters
    ----------
    field_au : numpy.ndarray
        Static field, atomic units, > 0.
    ionization_energy_au : float
        Ionisation energy, hartree, > 0.
    coefficient_squared : float
        :math:`|C_{\kappa l}|^2`, in Perelomov et al.'s normalisation.
    l : int
        Orbital angular momentum of the electron.
    m : int, optional
        Its magnetic quantum number along the field.
    charge : float, optional
        Charge :math:`Z` of the ion left behind.

    Returns
    -------
    numpy.ndarray
        Rate, atomic units, with the shape of ``field_au``.

    Examples
    --------
    Hydrogen (:math:`C = 2`) gives :math:`(4/F) e^{-2/3F}`:

    >>> import numpy as np
    >>> w = tunnelling_rate_au(np.array(0.05), 0.5, 4.0, 0)
    >>> f"{float(w) / (4 / 0.05 * np.exp(-2 / 0.15)):.12f}"
    '1.000000000000'
    """
    return np.asarray(
        np.exp(
            _log_tunnelling_rate(
                np.asarray(field_au, dtype=float),
                ionization_energy_au,
                coefficient_squared,
                l,
                m,
                charge,
            )
        )
    )


def _log_tunnelling_rate(
    field_au: Float[np.ndarray, " *shape"],
    ionization_energy_au: float,
    coefficient_squared: float,
    l: int,  # noqa: E741 - l is the orbital's symbol
    m: int,
    charge: float,
) -> Float[np.ndarray, " *shape"]:
    """Return the logarithm of :func:`tunnelling_rate_au`.

    Parameters
    ----------
    field_au : numpy.ndarray
        Static field, atomic units, > 0.
    ionization_energy_au : float
        Ionisation energy, hartree.
    coefficient_squared : float
        ``|C_kappa l|^2``.
    l : int
        Orbital angular momentum.
    m : int
        Magnetic quantum number.
    charge : float
        Charge of the ion.

    Returns
    -------
    numpy.ndarray
        The logarithm of the rate in atomic units.
    """
    kappa = math.sqrt(2 * ionization_energy_au)
    n_star = charge / kappa
    ratio = 2 * kappa**3 / field_au
    return np.asarray(
        math.log(ionization_energy_au * coefficient_squared * _angular_factor(l, m))
        + (2 * n_star - abs(m) - 1) * np.log(ratio)
        - ratio / 3
    )


def cycle_average_factor(
    field_au: Float[np.ndarray, " *shape"], ionization_energy_au: float
) -> Float[np.ndarray, " *shape"]:
    r"""Return :math:`(3F/\pi F_0)^{1/2}`, the cycle average in the tunnelling limit.

    Perelomov et al. (1966), eq. (7): for :math:`\omega \ll \omega_t` the rate in a
    field of amplitude :math:`F` is the static rate at :math:`F` times this factor,
    the average of :math:`w_\text{stat}(F |\cos\omega t|)` over a cycle.

    Parameters
    ----------
    field_au : numpy.ndarray
        Field amplitude, atomic units, > 0.
    ionization_energy_au : float
        Ionisation energy, hartree, > 0.

    Returns
    -------
    numpy.ndarray
        The factor, with the shape of ``field_au``.

    Examples
    --------
    >>> import numpy as np
    >>> f"{float(cycle_average_factor(np.array(0.05), 0.5)):.6f}"
    '0.218510'
    """
    f0 = (2 * ionization_energy_au) ** 1.5
    return np.asarray(np.sqrt(3 * np.asarray(field_au, dtype=float) / (math.pi * f0)))


def power_law_average(
    slope: Float[np.ndarray, " *shape"],
) -> Float[np.ndarray, " *shape"]:
    r"""Return the average over a cycle of a rate that goes as a power of the field.

    For :math:`W \propto F^s`, the average of :math:`W(F|\cos\omega t|)` over a
    cycle is :math:`c(s)\, W(F)` with

    .. math::

       c(s) = \frac{2}{\pi} \int_0^{\pi/2} \cos^s\varphi\, d\varphi
            = \frac{\Gamma\!\left(\frac{s + 1}{2}\right)}
                   {\sqrt\pi\, \Gamma\!\left(\frac{s}{2} + 1\right)}
            \approx \sqrt{\frac{2}{\pi s}} .

    A rate that is steep in the field is a power law over the part of the cycle
    that contributes, with the local slope :math:`s = d\ln W/d\ln F`; for the
    tunnelling rate :math:`s \to 2F_0/3F` and :math:`c \to (3F/\pi F_0)^{1/2}`,
    Perelomov et al.'s (1966) eq. (7). :func:`cycle_average` adds the curvature.

    Parameters
    ----------
    slope : numpy.ndarray
        Logarithmic slope of the rate, > -1.

    Returns
    -------
    numpy.ndarray
        :math:`c(s)`, in (0, 1].

    Examples
    --------
    >>> import numpy as np
    >>> f"{float(power_law_average(np.array(2.0))):.4f}"
    '0.5000'
    """
    slope = np.asarray(slope, dtype=float)
    return np.asarray(
        np.exp(special.gammaln((slope + 1) / 2) - special.gammaln(slope / 2 + 1))
        / math.sqrt(math.pi)
    )


def cycle_average(
    slope: Float[np.ndarray, " *shape"], curvature: Float[np.ndarray, " *shape"]
) -> Float[np.ndarray, " *shape"]:
    r"""Return the average over a cycle of a rate, over the rate at the amplitude.

    With :math:`L(\ln F) = \ln W`, its slope :math:`s = L'` and its curvature
    :math:`q = L''`, and :math:`u = \ln|\cos\varphi|`,

    .. math::

       \frac{\overline{W}}{W(F)}
       = \frac{2}{\pi} \int_0^{\pi/2} e^{s u + q u^2/2 + \dots}\, d\varphi
       \approx c(s) \left[1 + \frac{q}{2}\, \frac{c''(s)}{c(s)}\right],

    with :math:`c` of :func:`power_law_average`, whose derivatives with respect to
    :math:`s` are the moments of :math:`u`. For the tunnelling rate :math:`q = -s`
    and the bracket is :math:`1 - 3/8s`. The average of the default model's
    instantaneous rate over a cycle is its cycle-averaged rate to 1 % up to the
    barrier-suppression field (TC-662). The models no longer use it: where the rate
    bends sharply the expansion fails, 24 % low for argon's average at twice the
    barrier-suppression field, and they average by quadrature instead (TC-828).

    Parameters
    ----------
    slope : numpy.ndarray
        :math:`d\ln W/d\ln F`, > 0.
    curvature : numpy.ndarray
        :math:`d^2\ln W/d(\ln F)^2`.

    Returns
    -------
    numpy.ndarray
        The ratio, in (0, 1].

    Examples
    --------
    A power law has no curvature:

    >>> import numpy as np
    >>> f"{float(cycle_average(np.array(2.0), np.array(0.0))):.4f}"
    '0.5000'
    """
    slope = np.asarray(slope, dtype=float)
    first = 0.5 * (special.digamma((slope + 1) / 2) - special.digamma(slope / 2 + 1))
    second = 0.25 * (
        special.polygamma(1, (slope + 1) / 2) - special.polygamma(1, slope / 2 + 1)
    )
    # c'' / c = (ln c)'^2 + (ln c)'': the mean square of u under the weight cos^s.
    bracket = 1 + 0.5 * np.asarray(curvature, dtype=float) * (first**2 + second)
    # The expansion is of use where its correction is small; where it is not (a
    # slope below 1, which no rate here has at a field that ionises) it is held.
    return np.asarray(power_law_average(slope) * np.maximum(bracket, 0.5))


def _log_sum_exp(terms: Float[np.ndarray, " c *shape"]) -> Float[np.ndarray, " *shape"]:
    """Return the logarithm of the sum of the exponentials over the first axis.

    The arithmetic of ``scipy.special.logsumexp(terms, axis=0)`` (SciPy 1.18), step by
    step, so that the result is the same to the last bit, without its dispatch, which
    costs some 70 µs a call, more than the rates' arithmetic on a few fields: the
    largest term is taken out of the sum (its ties counted), and a result that is not
    finite is the sum taken directly.

    Parameters
    ----------
    terms : numpy.ndarray
        Logarithms, shape ``(c, ...)``.

    Returns
    -------
    numpy.ndarray
        The logarithm of the sum over the first axis, shape ``(...)``.
    """
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        peak = np.max(terms, axis=0)
        ties = terms == peak
        count = np.sum(ties, axis=0, dtype=terms.dtype)
        rest = np.sum(np.exp(np.where(ties, -np.inf, terms) - peak), axis=0)
        rest = np.where(rest == 0, rest, rest / count)
        out = np.log1p(rest) + np.log(count) + peak
        finite = np.isfinite(out)
        if not np.all(finite):
            out = np.where(finite, out, np.log(np.sum(np.exp(terms), axis=0)))
    return np.asarray(out)


@functools.cache
def _average_rule() -> tuple[np.ndarray, np.ndarray]:
    """Return the nodes and weights of the average over a cycle, on t in [0, 5].

    Returns
    -------
    tuple of numpy.ndarray
        :data:`_AVERAGE_NODES` Gauss-Legendre nodes and weights scaled to
        :data:`_AVERAGE_SPAN`, read-only.
    """
    nodes, weights = np.polynomial.legendre.leggauss(_AVERAGE_NODES)
    nodes = (nodes + 1) * (_AVERAGE_SPAN / 2)
    weights = weights * (_AVERAGE_SPAN / 2)
    nodes.flags.writeable = False
    weights.flags.writeable = False
    return nodes, weights


def _log_cycle_averages(
    log_terms: Callable[[Float[np.ndarray, " n"]], tuple[np.ndarray, ...]],
    field_au: Float[np.ndarray, " n"],
    *,
    centre: tuple[np.ndarray, ...] | None = None,
    log_term: Callable[[int, Float[np.ndarray, " m"]], np.ndarray] | None = None,
) -> tuple[Float[np.ndarray, " n"], ...]:
    r"""Return the logarithms of the averages over a cycle of rates, over their peaks.

    For each rate :math:`W` of ``log_terms``, :math:`\overline{W}/W(F) = (2/\pi)
    \int_0^{\pi/2} W(F\cos\varphi)/W(F)\, d\varphi`. With :math:`\cos\varphi =
    e^{-t^2}` the integrand,
    :math:`W(F e^{-t^2})/W(F) \cdot 2t\,e^{-t^2}/(1 - e^{-2t^2})^{1/2}`, is smooth at
    :math:`t = 0` and falls as :math:`e^{-(1+s)t^2}` with the rate's logarithmic slope
    :math:`s`. Gauss-Legendre quadrature over :math:`t \sqrt{1 + s} \in [0, 5]`, with
    the slope of each rate (or 0 where it falls), integrates it to 3e-5 or better up to
    three times the maximum field of the noble gases' models (TC-828). Unlike the
    expansion of :func:`cycle_average`, it holds where the rate bends sharply, near
    the barrier-suppression field and above, and it is free of the rounding of a
    second difference.

    The nodes of each rate are its own, so each rate is evaluated alone at them, by
    ``log_term`` where given: at 32 nodes for each of two rates that is most of the
    work, and the expensive rate need not be evaluated at the nodes of the cheap one.

    Parameters
    ----------
    log_terms : callable
        Fields (atomic units, shape ``(m,)``) to a tuple of logarithms of rates, each
        of shape ``(m,)``.
    field_au : numpy.ndarray
        Amplitudes, atomic units, shape ``(n,)``, > 0.
    centre : tuple of numpy.ndarray, optional
        ``log_terms(field_au)``, where the caller has it.
    log_term : callable, optional
        ``(k, fields)`` to ``log_terms(fields)[k]``, the same numbers, evaluating that
        rate alone.

    Returns
    -------
    tuple of numpy.ndarray
        The logarithm of each rate's average over its value at the amplitude, shape
        ``(n,)``.
    """
    if centre is None:
        centre = log_terms(field_au)
    evaluate = log_term or (lambda k, fields: log_terms(fields)[k])
    above = log_terms(field_au * (1 + _SLOPE_STEP))
    nodes, weights = _average_rule()
    averages = []
    for k, log_peak in enumerate(centre):
        slope = (above[k] - log_peak) / math.log1p(_SLOPE_STEP)
        scale = 1 / np.sqrt(1 + np.maximum(slope, 0.0))
        t = scale[:, None] * nodes[None, :]
        square = t**2
        # dphi/dt for cos(phi) = exp(-t^2), whose limit at t = 0 is sqrt(2).
        cosine = np.exp(-square)
        jacobian = 2 * t * cosine / np.sqrt(-np.expm1(-2 * square))
        values = evaluate(k, (field_au[:, None] * cosine).ravel())
        ratio = np.exp(values.reshape(t.shape) - log_peak[:, None])
        average = (2 / math.pi) * scale * np.sum(weights * jacobian * ratio, axis=1)
        averages.append(np.log(average))
    return tuple(averages)


def short_range_rate_au(  # noqa: PLR0913 - the arguments of the formula
    field_au: Float[np.ndarray, " *shape"],
    omega_au: float,
    ionization_energy_au: float,
    coefficient_squared: float,
    l: int,  # noqa: E741 - l is the orbital's symbol
    m: int = 0,
    *,
    channel_sum: ChannelSum = "integral",
) -> Float[np.ndarray, " *shape"]:
    r"""Return the cycle-averaged rate of one electron in a short-range potential.

    Perelomov et al. (1966), eq. (54):

    .. math::

       w_{lm}(F, \omega) = I_p\, |C_{\kappa l}|^2 \sqrt{\frac{6}{\pi}}\, f(l, m)
           \left(\frac{F \sqrt{1 + \gamma^2}}{2F_0}\right)^{|m| + 3/2}
           A_m(\omega, \gamma)\,
           \exp\left[-\frac{2F_0}{3F}\, g(\gamma)\right].

    Ilkov et al. (1992) print the prefactor of their eq. (8) as
    :math:`(3/2\pi)^{1/2}`, which is half of this and does not reduce to their own
    eq. (2) (TC-656); Larochelle et al.'s eq. (10) and Bergé et al.'s (B14) agree with
    Perelomov et al.

    Parameters
    ----------
    field_au : numpy.ndarray
        Field amplitude, atomic units, > 0.
    omega_au : float
        Angular frequency, atomic units, > 0.
    ionization_energy_au : float
        Ionisation energy, hartree, > 0.
    coefficient_squared : float
        :math:`|C_{\kappa l}|^2`.
    l : int
        Orbital angular momentum of the electron.
    m : int, optional
        Its magnetic quantum number along the field.
    channel_sum : {"integral", "sum"}, optional
        How :func:`channel_factor` takes the sum over channels.

    Returns
    -------
    numpy.ndarray
        Rate, atomic units, with the shape of ``field_au``.

    Examples
    --------
    In the tunnelling limit it is the cycle average of the static rate without its
    Coulomb factor :math:`(2F_0/F)^{2n^*}`; for hydrogen at :math:`\gamma = 0.002`:

    >>> import numpy as np
    >>> field = np.array(0.05)
    >>> short = short_range_rate_au(field, 1e-4, 0.5, 4.0, 0)
    >>> static = tunnelling_rate_au(field, 0.5, 4.0, 0) / (2 / 0.05) ** 2
    >>> f"{float(short / (static * cycle_average_factor(field, 0.5))):.4f}"
    '1.0000'
    """
    return np.asarray(
        np.exp(
            _log_short_range_rate(
                np.asarray(field_au, dtype=float),
                omega_au,
                ionization_energy_au,
                coefficient_squared,
                l,
                m,
                channel_sum,
            )
        )
    )


def _log_short_range_rate(  # noqa: PLR0913, PLR0917 - the arguments of the formula
    field_au: Float[np.ndarray, " *shape"],
    omega_au: float,
    ionization_energy_au: float,
    coefficient_squared: float,
    l: int,  # noqa: E741 - l is the orbital's symbol
    m: int,
    channel_sum: str,
) -> Float[np.ndarray, " *shape"]:
    """Return the logarithm of :func:`short_range_rate_au`.

    The rate spans hundreds of decades over the fields of a pulse, and its exponential
    underflows where the product with the prefactor is still representable, so the
    rates are assembled as logarithms and exponentiated once.

    Parameters
    ----------
    field_au : numpy.ndarray
        Field amplitude, atomic units, > 0.
    omega_au : float
        Angular frequency, atomic units, > 0.
    ionization_energy_au : float
        Ionisation energy, hartree.
    coefficient_squared : float
        ``|C_kappa l|^2``.
    l : int
        Orbital angular momentum.
    m : int
        Magnetic quantum number.
    channel_sum : str
        ``integral`` or ``sum``.

    Returns
    -------
    numpy.ndarray
        The logarithm of the rate in atomic units.
    """
    return _log_short_range_strength(
        field_au,
        omega_au,
        ionization_energy_au,
        math.log(coefficient_squared * _angular_factor(l, m)),
        m,
        channel_sum,
    )


def _log_short_range_strength(
    field_au: Float[np.ndarray, " *shape"],
    omega_au: float,
    ionization_energy_au: float,
    log_strength: float,
    m: int,
    channel_sum: str,
) -> Float[np.ndarray, " *shape"]:
    r"""Return the logarithm of the short-range rate with its prefactor given.

    :func:`short_range_rate_au` with :math:`|C_{\kappa l}|^2 f(l, m)` replaced by
    :math:`e^\text{log\_strength}`: the orbital enters the rate only through that
    product, and a molecule's orbital through its structure factor
    (:mod:`optmat.gas.molecular_ionisation_rates`).

    Parameters
    ----------
    field_au : numpy.ndarray
        Field amplitude, atomic units, > 0.
    omega_au : float
        Angular frequency, atomic units, > 0.
    ionization_energy_au : float
        Ionisation energy, hartree.
    log_strength : float
        The logarithm of :math:`|C_{\kappa l}|^2 f(l, m)`.
    m : int
        Magnetic quantum number along the field.
    channel_sum : str
        ``integral`` or ``sum``.

    Returns
    -------
    numpy.ndarray
        The logarithm of the rate in atomic units.
    """
    order = abs(m)
    f0 = (2 * ionization_energy_au) ** 1.5
    gamma = keldysh_parameter(field_au, omega_au, ionization_energy_au)
    square = gamma**2
    if channel_sum == "integral" and not np.any(gamma < _SERIES_LIMIT):
        factor, exponent = _closed_forms(order, gamma, square)
    else:
        threshold = None
        if channel_sum == "sum":
            threshold = ionization_energy_au / omega_au * (1 + 0.5 / gamma**2)
        factor = channel_factor(m, gamma, threshold)
        exponent = ppt_exponent_function(gamma)
    return np.asarray(
        math.log(ionization_energy_au * math.sqrt(6 / math.pi))
        + log_strength
        + (order + 1.5) * (np.log(field_au / (2 * f0)) + 0.5 * np.log1p(square))
        + np.log(factor)
        - 2 * f0 / (3 * field_au) * exponent
    )


def _closed_forms(
    order: int,
    gamma: Float[np.ndarray, " *shape"],
    square: Float[np.ndarray, " *shape"],
) -> tuple[Float[np.ndarray, " *shape"], Float[np.ndarray, " *shape"]]:
    r"""Return :func:`channel_factor`'s integral and :func:`ppt_exponent_function`.

    Their closed forms, for Keldysh parameters all at or above
    :data:`_SERIES_LIMIT`, with :math:`\operatorname{arsinh}\gamma` and
    :math:`(1 + \gamma^2)^{1/2}` evaluated once for both: the same arithmetic,
    to the last bit, at a third less cost (the rates evaluate them some 34 times for
    each field, in their average over a cycle).

    Parameters
    ----------
    order : int
        :math:`|m|`.
    gamma : numpy.ndarray
        Keldysh parameter, >= :data:`_SERIES_LIMIT`.
    square : numpy.ndarray
        ``gamma**2``.

    Returns
    -------
    tuple of numpy.ndarray
        :math:`A_m(\omega, \gamma)` with the integral, and :math:`g(\gamma)`.
    """
    root = np.sqrt(1 + square)
    arsinh = np.arcsinh(gamma)
    alpha = 2 * (arsinh - gamma / root)
    beta = 2 * gamma / root
    total = (
        0.5
        * math.sqrt(math.pi)
        * math.factorial(order)
        * beta**order
        / (alpha + beta) ** (order + 1)
        * np.sqrt(beta / alpha)
    )
    factor = 4 / math.sqrt(3 * math.pi) / math.factorial(order) * square / (1 + square)
    exponent = 1.5 / gamma * ((1 + 0.5 / square) * arsinh - root / (2 * gamma))
    return np.asarray(factor * total), np.asarray(exponent)


def coulomb_factor(
    field_au: Float[np.ndarray, " *shape"],
    omega_au: float,
    ionization_energy_au: float,
    form: CoulombFactor = "static",
    charge: float = 1.0,
) -> Float[np.ndarray, " *shape"]:
    r"""Return the factor by which the Coulomb field of the ion raises the rate.

    Three forms are in the literature (TC-653), and a fourth is optmat's fit:

    ``static``
        :math:`Q = (2F_0/F)^{2n^*}`: Perelomov and Popov (1967), eq. (42), for linear
        polarisation, of which they write that "the dependence ... on the frequency
        has dropped out"; Perelomov, Popov and Kuznetsov (1968), eqs. (1) and (11), that
        it "does not depend on :math:`\gamma` at all". It holds while the Coulomb field
        does not distort the path of the electron under the barrier,
        :math:`\gamma \ll \gamma_k = 2I_p/n^*\omega` (their eq. 20; 22 for argon and 43
        for helium at 800 nm), and more exactly while :math:`n^*\omega/2I_p` is below a
        critical value that falls with :math:`\gamma` (their Table I; TC-670). It was
        the default until TC-848. Against time-dependent Schrödinger calculations of one
        electron it is the closest of the three below a Keldysh parameter of about 1
        but too high above it, by 1.1 to 1.7 for argon at 800 nm, 1.4 to 3.9 at 400
        nm, 1.75 to 2.2 for krypton and xenon at 800 nm and, with Tong and Lin's static
        correction, 1.1 to 1.5 for hydrogen at 1200 to 600 nm (TC-812, TC-824, TC-825,
        TC-827);
        for the helium atom it agrees with Parker et al. (2007) at 780 nm.
    ``ilkov``
        :math:`Q\,(1 + \gamma^2)^{-n^*}`: the form of Ilkov et al. (1992), eq. (8), and
        Bergé et al. (2007), eq. (B14), in which the field of the Coulomb factor is
        multiplied by :math:`\sqrt{1 + \gamma^2}` together with that of the short-range
        rate. No paper derives it.
    ``popruzhenko``
        :math:`Q\,(1 + 2\gamma/e)^{-2n^*}`: Popruzhenko et al. (2008), eq. (5), derived
        for any :math:`\gamma`. Against the one-electron calculations it is too low
        above :math:`\gamma \approx 1`, by 2 to 4.
    ``frequency``
        :math:`Q\,(1 + 2\gamma/e)^{-2n^* c s}` with :math:`s = n^*\omega/2I_p`, the
        parameter of the static factor's range of validity (Perelomov, Popov and
        Kuznetsov 1968), and :math:`c = 5.25` fitted to one-electron calculations of
        argon at 400, 800 and 1030 nm: an empirical form, not a derived one. Every
        first-order Coulomb correction of the theory depends on :math:`\gamma` alone;
        the calculations' excess over the static factor also grows with the frequency
        at fixed :math:`\gamma`, as a term of order :math:`s` would. It tends to the
        static factor as :math:`\omega \to 0` (TC-831). It is the default (TC-848).

    Parameters
    ----------
    field_au : numpy.ndarray
        Field amplitude, atomic units, > 0.
    omega_au : float
        Angular frequency, atomic units, >= 0.
    ionization_energy_au : float
        Ionisation energy, hartree, > 0.
    form : {"static", "ilkov", "popruzhenko", "frequency"}, optional
        The form.
    charge : float, optional
        Charge :math:`Z` of the ion left behind.

    Returns
    -------
    numpy.ndarray
        The factor, with the shape of ``field_au``.

    Raises
    ------
    ValueError
        If the form is not one of the four.

    Examples
    --------
    At :math:`\gamma = 1` the other two forms are below the static one:

    >>> import numpy as np
    >>> field, omega, energy = np.array(0.05), 0.05, 0.5
    >>> static = coulomb_factor(field, omega, energy)
    >>> f"{float(coulomb_factor(field, omega, energy, 'ilkov') / static):.4f}"
    '0.5000'
    >>> f"{float(coulomb_factor(field, omega, energy, 'popruzhenko') / static):.4f}"
    '0.3319'
    >>> f"{float(coulomb_factor(field, omega, energy, 'frequency') / static):.4f}"
    '0.7486'
    """
    return np.asarray(
        np.exp(
            _log_coulomb_factor(
                np.asarray(field_au, dtype=float),
                omega_au,
                ionization_energy_au,
                form,
                charge,
            )
        )
    )


def _log_coulomb_factor(
    field_au: Float[np.ndarray, " *shape"],
    omega_au: float,
    ionization_energy_au: float,
    form: str,
    charge: float,
) -> Float[np.ndarray, " *shape"]:
    """Return the logarithm of :func:`coulomb_factor`.

    Parameters
    ----------
    field_au : numpy.ndarray
        Field amplitude, atomic units, > 0.
    omega_au : float
        Angular frequency, atomic units.
    ionization_energy_au : float
        Ionisation energy, hartree.
    form : str
        ``static``, ``ilkov``, ``popruzhenko`` or ``frequency``.
    charge : float
        Charge of the ion.

    Returns
    -------
    numpy.ndarray
        The logarithm of the factor.

    Raises
    ------
    ValueError
        If the form is not one of the four.
    """
    kappa = math.sqrt(2 * ionization_energy_au)
    n_star = charge / kappa
    gamma = keldysh_parameter(field_au, omega_au, ionization_energy_au)
    static = 2 * n_star * np.log(2 * kappa**3 / field_au)
    static = np.asarray(static)
    if form == "static":
        return static
    if form == "ilkov":
        return np.asarray(static - n_star * np.log1p(gamma**2))
    if form == "popruzhenko":
        return np.asarray(static - 2 * n_star * np.log1p(2 * gamma / math.e))
    if form == "frequency":
        s = n_star * omega_au / (2 * ionization_energy_au)
        exponent = 2 * n_star * _FREQUENCY_CONSTANT * s
        return np.asarray(static - exponent * np.log1p(2 * gamma / math.e))
    msg = f"unknown Coulomb factor {form!r}; use one of {get_args(CoulombFactor)}"
    raise ValueError(msg)


def circular_saddle_point(gamma: ArrayLike) -> Float[np.ndarray, " *shape"]:
    r"""Return the saddle point :math:`\zeta_0(\gamma)` of a circularly polarised field.

    The root in :math:`(0, 1)` of Barth & Smirnova's (2013) eq. (94),

    .. math:: \operatorname{artanh} u = \frac{u}{1 - \zeta_0}, \qquad
       u = \sqrt{\frac{\zeta_0^2 + \gamma^2}{1 + \gamma^2}},

    found by bisection; :math:`\zeta_0 \approx \gamma^2/3` for :math:`\gamma \ll 1`
    (their Appendix F). It fixes the photon number of the most probable n-photon
    process, :math:`2 n_0/(1 + \zeta_0)`.

    Parameters
    ----------
    gamma : array_like
        Keldysh parameter, > 0.

    Returns
    -------
    numpy.ndarray
        :math:`\zeta_0`, with the shape of ``gamma``.

    Examples
    --------
    >>> f"{float(circular_saddle_point(0.05)) / (0.05**2 / 3):.4f}"
    '0.9984'
    """
    g = np.asarray(gamma, dtype=float)
    low = np.zeros_like(g)
    high = np.ones_like(g)
    for _ in range(80):
        middle = 0.5 * (low + high)
        u = np.sqrt((middle**2 + g**2) / (1 + g**2))
        # artanh u = ln(1 + u) - ln(1 - u^2)/2, with 1 - u^2 = (1 - zeta^2)/(1 + g^2):
        # finite where u rounds to 1 (g of 1e7 in a pulse's far wings).
        artanh = np.log1p(u) - 0.5 * (np.log1p(-(middle**2)) - np.log1p(g**2))
        positive = artanh > u / (1 - middle)
        low = np.where(positive, middle, low)
        high = np.where(positive, high, middle)
    return np.asarray(0.5 * (low + high))


def _log_circular_terms(
    field_au: Float[np.ndarray, " *shape"],
    omega_au: float,
    ionization_energy_au: float,
    l: int,  # noqa: E741 - l is the orbital's symbol
) -> Float[np.ndarray, " *shape"]:
    r"""Return the logarithm of the shell's rate in a circular field, short range.

    Barth & Smirnova's (2013) simple formulas, eqs. (97) and (100) to (105), without
    the factor :math:`|C_{\kappa l}|^2 I_p F/2F_0` common to every orbital: for an s
    orbital :math:`h^s e^{-(2F_0/3F) g}`, for a p shell the sum over its three
    orbitals :math:`(h^{p_+} + h^{p_-} + h^{p_0}) e^{-(2F_0/3F) g}`, the magnetic
    quantum numbers along the direction of propagation.

    Parameters
    ----------
    field_au : numpy.ndarray
        Magnitude of the turning field, atomic units, > 0.
    omega_au : float
        Angular frequency, atomic units, >= 0.
    ionization_energy_au : float
        Ionisation energy, hartree.
    l : int
        0 or 1.

    Returns
    -------
    numpy.ndarray
        The logarithm.

    Raises
    ------
    ValueError
        If ``l`` is neither 0 nor 1.
    """
    if l not in {0, 1}:
        msg = (
            f"the circular-polarisation rate is given for s and p orbitals, not l = {l}"
        )
        raise ValueError(msg)
    field = np.asarray(field_au, dtype=float)
    ratio = (2 * ionization_energy_au) ** 1.5 / field  # F_0 / F
    gamma = np.asarray(keldysh_parameter(field, omega_au, ionization_energy_au))
    # q = zeta_0 / gamma^2, finite at gamma = 0: below 1e-2 from Appendix F's series
    # (bisection cannot resolve zeta_0 ~ gamma^2/3 there in double precision).
    small = gamma < 1e-2
    safe = np.where(small, 1.0, gamma)
    zeta = np.where(small, gamma**2 / 3, circular_saddle_point(safe))
    q = np.where(small, (1 - 28 * gamma**2 / 45) / 3, zeta / safe**2)
    over = q * gamma  # zeta_0 / gamma
    g = 3 * q / (1 - zeta**2) * np.sqrt((1 + gamma**2) * (over**2 + 1))
    h_s = (1 - zeta) * np.sqrt(
        (1 + gamma**2) * (1 - zeta**2) / ((over**2 + 1) * (2 * over**2 + zeta**2 + 1))
    )
    if l == 0:
        prefactor = h_s
    else:
        root = np.sqrt((over**2 + 1) / (1 + gamma**2))
        h_pm = (
            h_s
            * 3
            * (1 + gamma**2)
            / (2 * (1 - zeta**2))
            * ((root - over) ** 2 + (root + over) ** 2)
        )
        h_0 = h_s * 1.5 / ratio * (1 - zeta) * np.sqrt((1 + gamma**2) / (over**2 + 1))
        prefactor = h_pm + h_0
    return np.asarray(np.log(prefactor) - 2 * ratio / 3 * g)


def circular_enhancement(
    field_au: ArrayLike,
    omega_au: float,
    ionization_energy_au: float,
    l: int,  # noqa: E741 - l is the orbital's symbol
) -> Float[np.ndarray, " *shape"]:
    r"""Return the rate of a shell in a circular field over its adiabatic limit.

    The short-range rate of Barth & Smirnova (2013, eqs. 100 to 105), summed over the
    shell's orbitals, at the frequency over the same at zero frequency and the same
    magnitude of the field: the factor by which the field's turning raises the rate
    above the static rate at its magnitude. It tends to 1 for :math:`\gamma \to 0`
    (TC-820).

    Parameters
    ----------
    field_au : array_like
        Magnitude of the turning field, atomic units, > 0.
    omega_au : float
        Angular frequency, atomic units.
    ionization_energy_au : float
        Ionisation energy, hartree.
    l : int
        0 (s) or 1 (p).

    Returns
    -------
    numpy.ndarray
        The factor, with the shape of ``field_au``.

    Examples
    --------
    Argon at 800 nm and 2e14 W/cm^2 (a turning field of 0.0534 au):

    >>> f"{float(circular_enhancement(0.0534, 0.05695, 0.5792, 1)):.3f}"
    '3.709'
    """
    return np.asarray(
        np.exp(
            _log_circular_enhancement(
                np.asarray(field_au, dtype=float), omega_au, ionization_energy_au, l
            )
        )
    )


def _log_circular_enhancement(
    field_au: Float[np.ndarray, " *shape"],
    omega_au: float,
    ionization_energy_au: float,
    l: int,  # noqa: E741 - l is the orbital's symbol
) -> Float[np.ndarray, " *shape"]:
    """Return the logarithm of :func:`circular_enhancement`.

    It stays finite where the factor itself overflows (weak fields, large Keldysh
    parameters), so that it can be added to the logarithm of a small static rate.

    Parameters
    ----------
    field_au : numpy.ndarray
        Magnitude of the turning field, atomic units, > 0.
    omega_au : float
        Angular frequency, atomic units.
    ionization_energy_au : float
        Ionisation energy, hartree.
    l : int
        0 (s) or 1 (p).

    Returns
    -------
    numpy.ndarray
        The logarithm of the factor.
    """
    return np.asarray(
        _log_circular_terms(field_au, omega_au, ionization_energy_au, l)
        - _log_circular_terms(field_au, 0.0, ionization_energy_au, l)
    )


def tong_lin_factor(
    field_au: Float[np.ndarray, " *shape"],
    ionization_energy_au: float,
    alpha: float,
    charge: float = 1.0,
) -> Float[np.ndarray, " *shape"]:
    r"""Return Tong and Lin's correction of the tunnelling rate at finite field.

    Tong and Lin (2005), eq. (2):

    .. math::

       S(F) = \exp\left(-\alpha\, \frac{Z^2}{I_p}\, \frac{F}{\kappa^3}\right),

    with :math:`\alpha` fitted to exact static rates of one electron in a model
    potential (their Table 2: 7 for He, 9 for Ne and Ar), relative to the tunnelling
    rate with Tong et al.'s (2002) coefficient :math:`C_l` and :math:`m = 0`. With
    :math:`\alpha = 9` it reproduces Zhang et al.'s (2014) exact rates of argon in Tong
    and Lin's potential within 7 % up to 1.7 times the barrier-suppression field
    (TC-655). The name "barrier
    suppression" misleads: the factor is 0.5 for argon at 0.64 of that field, and is
    needed at every field.

    Parameters
    ----------
    field_au : numpy.ndarray
        Field, atomic units, >= 0.
    ionization_energy_au : float
        Ionisation energy, hartree, > 0.
    alpha : float
        Tong and Lin's constant.
    charge : float, optional
        Charge :math:`Z` of the ion left behind.

    Returns
    -------
    numpy.ndarray
        The factor, in (0, 1].

    Examples
    --------
    Argon at 1e14 W/cm\ :sup:`2`:

    >>> import numpy as np
    >>> f"{float(tong_lin_factor(np.array(0.05338), 0.57916, 9.0)):.3f}"
    '0.514'
    """
    kappa = math.sqrt(2 * ionization_energy_au)
    return np.asarray(
        np.exp(
            -alpha
            * charge**2
            / ionization_energy_au
            * np.asarray(field_au, dtype=float)
            / kappa**3
        )
    )


def zhang_factor(
    field_au: Float[np.ndarray, " *shape"],
    ionization_energy_au: float,
    coefficients: tuple[float, float, float],
    charge: float = 1.0,
) -> Float[np.ndarray, " *shape"]:
    r"""Return Zhang, Lan and Lu's correction of the tunnelling rate.

    Zhang et al. (2014), eq. (8), with the sign their own Table IX requires (the
    equation is printed with a minus sign before the polynomial; TC-509):

    .. math::

       S(F) = \exp\left(a_1 x^2 + a_2 x + a_3\right), \qquad x = F / F_b,
       \quad F_b = \frac{I_p^2}{4 Z},

    fitted for :math:`0.5 \le x \le 4.5`. The polynomial is positive at small
    :math:`x` for every gas but neon, where a correction of a rate that is already
    exact must be 1; the factor is held at 1 there, which leaves a corner in the rate.

    Parameters
    ----------
    field_au : numpy.ndarray
        Field, atomic units, >= 0.
    ionization_energy_au : float
        Ionisation energy, hartree, > 0.
    coefficients : tuple of float
        :math:`a_1, a_2, a_3` (their Table XI).
    charge : float, optional
        Charge :math:`Z` of the ion left behind.

    Returns
    -------
    numpy.ndarray
        The factor, in (0, 1].

    Examples
    --------
    Argon at its barrier-suppression field:

    >>> import numpy as np
    >>> barrier = 0.57916**2 / 4
    >>> coefficients = (0.16178, -1.50441, 0.32127)
    >>> f"{float(zhang_factor(np.array(barrier), 0.57916, coefficients)):.3f}"
    '0.360'
    """
    a1, a2, a3 = coefficients
    x = np.asarray(field_au, dtype=float) * 4 * charge / ionization_energy_au**2
    return np.asarray(np.exp(np.minimum(a1 * x**2 + a2 * x + a3, 0.0)))


def _channel_energies(model: "IonisationRateModel") -> np.ndarray:
    """Return the ionisation energies of a model's channels.

    Parameters
    ----------
    model : IonisationRateModel
        The model.

    Returns
    -------
    numpy.ndarray
        The energies, J, in the order of its channels.
    """
    return np.array([c.ionization_energy for c in model.channels])


@dataclass(frozen=True)
class Channel:
    """One level of the ion that the ionisation can leave, with its weight.

    Attributes
    ----------
    label : str
        The level, as the source names it.
    ionization_energy : float
        Energy of the level above the atom's ground state, J.
    weight : float
        Share of the ionising orbital that leaves the ion in this level; the weights
        of a model's channels sum to 1.
    source : str
        The curated datasets the energy comes from.
    m : int
        The sublevel of the electron removed, about the field: 0 for every channel of a
        neutral; 0 or 1 for the channels of Ne+ and Ar+, whose rate depends on the
        alignment of the hole (OEP 11, section 4.4). The rate is that of tunnelling
        from :math:`|m|`.
    """

    label: str
    ionization_energy: float
    weight: float
    source: str
    m: int = 0

    @property
    def ionization_energy_au(self) -> float:
        """The channel's ionisation energy in hartree.

        Returns
        -------
        float
            ``ionization_energy / E_h``.
        """
        return self.ionization_energy / AU_ENERGY


@dataclass(frozen=True)
class IonisationRateModel(Identified):
    r"""The ionisation rate of a gas at one wavelength, in one named model.

    Built by :func:`ionisation_rate_model` from the curated parameters, or by
    :meth:`from_parameters` from a caller's; the attributes say what the model is made
    of. :meth:`~optmat.identity.Identified.with_parameters` rebuilds it with any of
    :attr:`INPUTS` changed (OEP 1, section 6.3). Every field is an amplitude or an
    instantaneous value of a **linearly polarised** field.

    Attributes
    ----------
    gas : Gas or str
        The gas, or a custom species' name.
    wavelength : float
        Vacuum wavelength of the field, m; ``math.inf`` for a static field.
    model : str
        The model's name in ``ionisation_rates.toml``, or ``"user"``.
    channels : tuple of Channel
        The levels of the ion and their weights.
    orbital_l : int
        Orbital angular momentum of the ionising electron; :math:`m = 0`.
    structure : str
        ``tong_2002``: the coefficient :math:`C_l` of Tong et al. (2002), Table II.
        ``hartree``: Ammosov et al.'s (1986) eq. (19) with :math:`l^* = n^* - 1`.
        ``hartree_scaled``: that formula times the square of
        :attr:`structure_coefficient` at every channel.
    structure_coefficient : float or None
        :math:`C_l` in Tong et al.'s normalisation for ``tong_2002``; for
        ``hartree_scaled``, the ratio of :math:`|C_{\kappa l}|` to Hartree's formula,
        the same at every channel; None for ``hartree``.
    electrons : float
        :math:`N_\text{eff}`, the rate of the atom over that of one electron.
    coulomb : str
        The Coulomb factor (:func:`coulomb_factor`).
    static_correction : str
        ``tong-lin``, ``zhang`` or ``none``.
    static_constants : tuple of float
        Tong and Lin's :math:`\alpha`, or Zhang et al.'s :math:`a_1, a_2, a_3`.
    channel_sum : str
        ``integral`` (smooth) or ``sum`` (:func:`channel_factor`).
    averaging : str
        ``consistent`` or ``tunnelling``: how the cycle-averaged and the
        instantaneous rate are related (:data:`Averaging`).
    uncertainty_factor : float
        The factor within which the rate is expected to be right between
        :math:`10^{-6}` of saturation and saturation, at the wavelengths of
        :attr:`wavelength_range`: a judgement from the comparisons of the manual page,
        not a statistical interval.
    sources : dict of str to str
        The curated dataset or decision behind each constant.
    reasons : dict of str to str
        Why each choice was made (from ``ionisation_rates.toml``).
    charge : int
        Charge :math:`Z` of the ion the electron leaves behind: 1 for a neutral atom,
        2 for He+ (OEP 11). It enters :math:`n^* = Z/\kappa`, the Coulomb factor, the
        static correction and the barrier-suppression field :math:`I_p^2/4Z`, and it
        sets the range in frequency: 350 nm for a charge of one, :math:`\omega/I_p \le
        0.225` above (:attr:`wavelength_range`).

    Examples
    --------
    >>> model = ionisation_rate_model("Ar", 800e-9)
    >>> f"{float(model.cycle_averaged_rate(2.744e10)):.3e}"  # 1e14 W/cm^2
    '6.112e+11'
    >>> f"{float(model.instantaneous_rate(2.744e10)):.3e}"
    '2.576e+12'
    """

    gas: Gas | str
    wavelength: float
    model: str
    channels: tuple[Channel, ...]
    orbital_l: int
    structure: str
    structure_coefficient: float | None
    electrons: float
    coulomb: str
    static_correction: str
    static_constants: tuple[float, ...]
    channel_sum: str
    averaging: str
    uncertainty_factor: float
    sources: Mapping[str, str] = field(default_factory=dict)
    reasons: Mapping[str, str] = field(default_factory=dict)
    charge: int = 1

    IDENTITY_KIND: ClassVar[str] = "ionisation_rate"
    EVALUATION_VERSION: ClassVar[int] = 1
    EVALUATES_THROUGH: ClassVar[tuple[str, ...]] = ("optmat.gas.ionisation_rates",)
    INPUTS: ClassVar[tuple[str, ...]] = (
        "averaging",
        "channel_sum",
        "channels",
        "coulomb",
        "electrons",
        "ionization_energy",
        "orbital_l",
        "static_constants",
        "static_correction",
        "structure",
        "structure_coefficient",
        "uncertainty_factor",
    )

    def _identity_label(self) -> tuple[str, str, tuple[str, ...]]:
        """Return the model's name, gas and source records.

        Returns
        -------
        tuple
            ``("rate/<model>/<gas>@<wavelength>", gas, sources)``, the wavelength
            in nm or ``static``.
        """
        at = (
            "static"
            if math.isinf(self.wavelength)
            else f"{self.wavelength * 1e9:.6g}nm"
        )
        name = f"rate/{self.model}/{self.gas}@{at}"
        return (
            name,
            str(self.gas),
            source_ids(*self.sources.values(), *(c.source for c in self.channels)),
        )

    def identity_record(self) -> dict[str, Any]:
        """Return the canonical record the digest is taken of.

        The charge and a channel's sublevel ``m`` were added for the ions (OEP 11). At
        one and at zero, the values every model had before they existed, they are left
        out of the record, so that a neutral's digest is the one it had before.

        Returns
        -------
        dict
            The record of :meth:`optmat.identity.Identified.identity_record`, without
            ``charge`` for a charge of one and without ``m`` for a channel's zero.
        """
        record = super().identity_record()
        if self.charge == 1:
            del record["fields"]["charge"]
        for channel in record["fields"]["channels"]:
            if channel["m"] == 0:
                del channel["m"]
        return record

    def __post_init__(self) -> None:
        r"""Check the settings.

        Raises
        ------
        ValueError
            If a setting is not one the model knows; the wavelength, the number of
            electrons, a channel's energy or a Tong-Lin constant is not positive; the
            orbital's l is negative; the charge is not a positive integer; or the
            weights do not sum to 1.

        Warns
        -----
        ModelRangeWarning
            Below 350 nm for a charge of one, and above :math:`\omega/I_p = 0.225` for
            a charge above one (:attr:`wavelength_range`).
        """
        super().__post_init__()
        for name, value, allowed in (
            ("coulomb", self.coulomb, get_args(CoulombFactor)),
            ("static_correction", self.static_correction, get_args(StaticCorrection)),
            ("channel_sum", self.channel_sum, get_args(ChannelSum)),
            ("averaging", self.averaging, get_args(Averaging)),
            ("structure", self.structure, get_args(Structure)),
        ):
            if value not in allowed:
                msg = f"{name} = {value!r} is not one of {allowed}"
                raise ValueError(msg)
        if not self.wavelength > 0:
            msg = f"the wavelength must be positive, not {self.wavelength!r}"
            raise ValueError(msg)
        if not self.electrons > 0:
            msg = f"electrons must be positive, not {self.electrons!r}"
            raise ValueError(msg)
        if self.orbital_l < 0:
            msg = f"orbital_l must not be negative, not {self.orbital_l}"
            raise ValueError(msg)
        if not self.channels or not all(c.ionization_energy > 0 for c in self.channels):
            msg = "every channel needs a positive ionisation energy"
            raise ValueError(msg)
        if not math.isclose(sum(c.weight for c in self.channels), 1.0, abs_tol=1e-12):
            msg = "the weights of the channels must sum to 1"
            raise ValueError(msg)
        expected = {"tong-lin": 1, "zhang": 3, "none": 0}[self.static_correction]
        if len(self.static_constants) != expected:
            msg = f"{self.static_correction} takes {expected} constants"
            raise ValueError(msg)
        if self.static_correction == "tong-lin" and not self.static_constants[0] > 0:
            msg = (
                f"Tong and Lin's alpha must be positive, not {self.static_constants[0]}"
            )
            raise ValueError(msg)
        if (self.structure == "hartree") != (self.structure_coefficient is None):
            msg = (
                "structure_coefficient goes with structure = 'tong_2002' or "
                "'hartree_scaled' only, and either needs one"
            )
            raise ValueError(msg)
        if isinstance(self.charge, bool) or not (
            isinstance(self.charge, int) and self.charge >= 1
        ):
            msg = f"the charge must be a positive integer, not {self.charge!r}"
            raise ValueError(msg)
        self._warn_outside_range()

    def _warn_outside_range(self) -> None:
        """Warn when the wavelength is outside :attr:`wavelength_range`.

        Warns
        -----
        ModelRangeWarning
            Below 350 nm for a charge of one; above omega / I_p = 0.225 for a charge
            above one (OEP 11, Q15).
        """
        if self.charge == 1 and self.wavelength < _MINIMUM_WAVELENGTH:
            warnings.warn(
                f"{self.wavelength * 1e9:.0f} nm is below the shortest wavelength, "
                f"{_MINIMUM_WAVELENGTH * 1e9:.0f} nm, at which the ionisation rates "
                "were compared with references",
                ModelRangeWarning,
                stacklevel=4,
            )
        if self.charge > 1 and self.wavelength < self.wavelength_range[0]:
            energy = min(c.ionization_energy_au for c in self.channels)
            warnings.warn(
                f"{self.wavelength * 1e9:.0f} nm is a photon of "
                f"{self.omega_au / energy:.3f} of the ionisation energy of "
                f"{self.gas}, above {_MAXIMUM_PHOTON_FRACTION}, the largest at which "
                "an ion's rate holds (OEP 11, Q15)",
                ModelRangeWarning,
                stacklevel=4,
            )

    @property
    def omega_au(self) -> float:
        """The angular frequency of the field in atomic units.

        Returns
        -------
        float
            ``2 pi c / wavelength`` over the atomic unit of angular frequency; 0 for a
            static field.
        """
        return 2 * math.pi * C / self.wavelength / AU_ANGULAR_FREQUENCY

    @property
    def wavelength_range(self) -> tuple[float, float]:
        r"""The wavelengths over which the model holds.

        For a charge of one, those over which the rates were compared with references:
        from 350 nm. For a charge above one, those at which the photon carries at most
        0.225 of the lowest channel's ionisation energy, argon's limit written in
        :math:`\omega/I_p` (OEP 11, Q15): from 101 nm for He+.

        Returns
        -------
        tuple of (float, float)
            The shortest and the longest wavelength, m (the longest is a static
            field).
        """
        if self.charge == 1:
            return (_MINIMUM_WAVELENGTH, math.inf)
        energy = min(c.ionization_energy for c in self.channels)
        shortest = 2 * math.pi * HBAR * C / (_MAXIMUM_PHOTON_FRACTION * energy)
        return (shortest, math.inf)

    @property
    def barrier_suppression_field(self) -> float:
        r"""The field at which the barrier falls to the lowest channel's level.

        :math:`F_b = I_p^2 / 4Z` in atomic units (Tong and Lin 2005, eq. 1, as
        :math:`\kappa^4/16Z`), with the model's charge :math:`Z`.

        Returns
        -------
        float
            The field, V/m.
        """
        energy = min(c.ionization_energy_au for c in self.channels)
        return energy**2 / (4 * self.charge) * AU_FIELD

    @property
    def maximum_field(self) -> float:
        """The largest field at which the static correction was fitted.

        Returns
        -------
        float
            V/m: twice the barrier-suppression field for Tong and Lin's factor, 4.5
            times for Zhang et al.'s, and the barrier-suppression field itself
            without a correction.
        """
        factor = {
            "tong-lin": _TONG_LIN_MAXIMUM,
            "zhang": _ZHANG_RANGE[1],
            "none": 1.0,
        }[self.static_correction]
        return factor * self.barrier_suppression_field

    @property
    def citation(self) -> str:
        """The references of the model as it is set.

        Returns
        -------
        str
            One line naming the papers of each factor.
        """
        coulomb = {
            "static": "Perelomov & Popov, Sov. Phys. JETP 25, 336 (1967), eq. (42), "
            "as in Larochelle et al., J. Phys. B 31, 1215 (1998), eq. (10)",
            "ilkov": "Ilkov et al., J. Phys. B 25, 4005 (1992), eq. (8); Bergé et "
            "al., Rep. Prog. Phys. 70, 1633 (2007), eq. (B14)",
            "frequency": "Perelomov & Popov, Sov. Phys. JETP 25, 336 (1967), eq. (42), "
            "as in Larochelle et al., J. Phys. B 31, 1215 (1998), eq. (10), times "
            "(1 + 2 gamma/e)^(-2 n* c s), s = n* omega/2 I_p, c = 5.25, optmat's fit "
            "to one-electron calculations (TC-831)",
            "popruzhenko": "Popruzhenko et al., Phys. Rev. Lett. 101, 193003 (2008), "
            "eq. (5)",
        }[self.coulomb]
        static = {
            "tong-lin": "; static correction of Tong & Lin, J. Phys. B 38, 2593 (2005)",
            "zhang": "; static correction of Zhang et al., Phys. Rev. A 90, 043410 "
            "(2014)",
            "none": "",
        }[self.static_correction]
        structure = {
            "tong_2002": "C_l of Tong et al., Phys. Rev. A 66, 033402 (2002)",
            "hartree": "C of Ammosov et al., Sov. Phys. JETP 64, 1191 (1986), eq. (19)",
            "hartree_scaled": "C of Ammosov et al., Sov. Phys. JETP 64, 1191 (1986), "
            "eq. (19), times a factor",
        }[self.structure]
        computed = self.sources.get("structure_coefficient", "tong_2002/")
        if self.structure == "hartree_scaled":
            # The factor and where it comes from (argon's later stages, OEP 11).
            structure += f" {self.structure_coefficient:.6g}: {computed}"
        if self.structure == "tong_2002" and "tong_2002/" not in computed:
            # A coefficient in Tong et al.'s form from elsewhere (He+'s, OEP 11).
            structure = (
                f"C_l = {self.structure_coefficient:.6g} in the form of Tong et al., "
                f"Phys. Rev. A 66, 033402 (2002): {computed}"
            )
        given = f"{self.sources['citation']}; " if "citation" in self.sources else ""
        return (
            f"{given}Perelomov, Popov & Terent'ev, Sov. Phys. JETP 23, 924 (1966), eq. "
            f"(54); Coulomb factor of {coulomb}{static}; {structure}; "
            f"{self.electrons:g} effective electrons (optmat, model {self.model!r})"
        )

    def keldysh(self, field_strength: ArrayLike) -> Float[np.ndarray, " *shape"]:
        r"""Return the Keldysh parameter of the lowest channel.

        Parameters
        ----------
        field_strength : array_like
            Field amplitude, V/m; its sign is ignored.

        Returns
        -------
        numpy.ndarray
            :math:`\gamma`, with the shape of ``field_strength``; ``inf`` at zero
            field.

        Examples
        --------
        >>> model = ionisation_rate_model("Ar", 800e-9)
        >>> f"{float(model.keldysh(2.744e10)):.3f}"
        '1.149'
        """
        amplitude = np.asarray(
            np.abs(np.asarray(field_strength, dtype=float)) / AU_FIELD
        )
        energy = min(c.ionization_energy_au for c in self.channels)
        with np.errstate(divide="ignore"):
            return keldysh_parameter(np.asarray(amplitude), self.omega_au, energy)

    def _coefficient_squared(self, energy_au: float) -> float:
        r"""Return :math:`|C_{\kappa l}|^2` of a channel.

        Tong et al.'s :math:`C_l` multiplies :math:`r^{n^*-1} e^{-\kappa r}` and
        Perelomov et al.'s :math:`C_{\kappa l}` multiplies :math:`\kappa^{3/2}
        (\kappa r)^{n^*-1} e^{-\kappa r}`, so :math:`|C_{\kappa l}|^2 = C_l^2 /
        \kappa^{2n^* + 1}`, :math:`n^* = Z/\kappa`. The same :math:`C_l` is used for
        both levels of the ion. Hartree's formula is evaluated at each channel's
        energy; ``hartree_scaled`` multiplies it by the square of the stored ratio.

        Parameters
        ----------
        energy_au : float
            The channel's ionisation energy, hartree.

        Returns
        -------
        float
            The coefficient squared.
        """
        kappa = math.sqrt(2 * energy_au)
        n_star = self.charge / kappa
        if self.structure_coefficient is None:
            return hartree_coefficient_squared(n_star, n_star - 1)
        if self.structure == "hartree_scaled":
            # Hartree's dependence on the channel's energy, times a constant factor.
            scale = self.structure_coefficient**2
            return scale * hartree_coefficient_squared(n_star, n_star - 1)
        return self.structure_coefficient**2 / kappa ** (2 * n_star + 1)

    def _log_static_correction(
        self, field_au: Float[np.ndarray, " n"], energy_au: float
    ) -> Float[np.ndarray, " n"]:
        """Return the logarithm of the static correction of a channel.

        Parameters
        ----------
        field_au : numpy.ndarray
            Field, atomic units, shape ``(n,)``.
        energy_au : float
            The channel's ionisation energy, hartree.

        Returns
        -------
        numpy.ndarray
            The logarithm of the factor, <= 0.
        """
        if self.static_correction == "tong-lin":
            (alpha,) = self.static_constants
            kappa = math.sqrt(2 * energy_au)
            # Tong and Lin's eq. (2), with Z^2 (exactly 1 for a neutral).
            return np.asarray(-alpha * self.charge**2 / energy_au * field_au / kappa**3)
        if self.static_correction == "zhang":
            a1, a2, a3 = self.static_constants
            return np.log(zhang_factor(field_au, energy_au, (a1, a2, a3), self.charge))
        return np.zeros_like(field_au)

    def _log_terms(
        self, field_au: Float[np.ndarray, " n"]
    ) -> tuple[Float[np.ndarray, " n"], Float[np.ndarray, " n"]]:
        """Return the logarithms of the channel sums, static and with the frequency.

        Parameters
        ----------
        field_au : numpy.ndarray
            Field, atomic units, shape ``(n,)``, > 0.

        Returns
        -------
        tuple of numpy.ndarray
            The logarithms of the sums over the channels of :meth:`_log_static_terms`
            and :meth:`_log_enhanced_terms`, shape ``(n,)``.
        """
        return self._log_term(0, field_au), self._log_term(1, field_au)

    def _log_term(
        self, which: int, field_au: Float[np.ndarray, " n"]
    ) -> Float[np.ndarray, " n"]:
        """Return one of the two logarithms of :meth:`_log_terms`, evaluating it alone.

        Parameters
        ----------
        which : int
            0, the static sum, or 1, the sum with the frequency.
        field_au : numpy.ndarray
            Field, atomic units, shape ``(n,)``, > 0.

        Returns
        -------
        numpy.ndarray
            The logarithm, shape ``(n,)``.
        """
        if which == 0:
            return _log_sum_exp(self._log_static_terms(field_au))
        return _log_sum_exp(self._log_enhanced_terms(field_au))

    def _log_static_term(
        self, channel: Channel, field_au: Float[np.ndarray, " n"]
    ) -> Float[np.ndarray, " n"]:
        """Return the logarithm of one channel's static term.

        Parameters
        ----------
        channel : Channel
            The channel.
        field_au : numpy.ndarray
            Field, atomic units, shape ``(n,)``, > 0.

        Returns
        -------
        numpy.ndarray
            The logarithm, shape ``(n,)``.
        """
        energy = channel.ionization_energy_au
        return (
            math.log(channel.weight)
            + _log_tunnelling_rate(
                field_au,
                energy,
                self._coefficient_squared(energy),
                self.orbital_l,
                channel.m,
                float(self.charge),
            )
            + self._log_static_correction(field_au, energy)
        )

    def _log_static_terms(
        self, field_au: Float[np.ndarray, " n"]
    ) -> Float[np.ndarray, " c n"]:
        """Return each channel's static term, as a logarithm.

        Parameters
        ----------
        field_au : numpy.ndarray
            Field, atomic units, shape ``(n,)``, > 0.

        Returns
        -------
        numpy.ndarray
            Shape ``(channels, n)``.
        """
        return np.stack([self._log_static_term(c, field_au) for c in self.channels])

    def _log_enhanced_terms(
        self, field_au: Float[np.ndarray, " n"]
    ) -> Float[np.ndarray, " c n"]:
        r"""Return each channel's term with the frequency, as a logarithm.

        The static rate of the atom's one electron is :math:`\sum_c p_c\,
        w_{\text{stat},c} S_c`. The second is :math:`\sum_c p_c\, w_{\text{stat},c}
        S_c E_c` with the enhancement of the rate by the field's frequency,

        .. math::

           E(F, \omega) = \frac{Q\, w^\text{sr}(F, \omega)}
               {w_\text{stat}(F)\, (3F/\pi F_0)^{1/2}},

        the cycle-averaged rate of the theory over its own tunnelling limit
        (Perelomov et al. 1966, eq. 7), which tends to 1 for :math:`\gamma \to 0`.

        Parameters
        ----------
        field_au : numpy.ndarray
            Field, atomic units, shape ``(n,)``, > 0.

        Returns
        -------
        numpy.ndarray
            Shape ``(channels, n)``; the static terms in a static field.
        """
        omega = self.omega_au
        if omega == 0:
            return self._log_static_terms(field_au)
        enhanced = []
        for channel in self.channels:
            energy = channel.ionization_energy_au
            squared = self._coefficient_squared(energy)
            log_cycle_averaged = _log_short_range_rate(
                field_au,
                omega,
                energy,
                squared,
                self.orbital_l,
                channel.m,
                self.channel_sum,
            ) + _log_coulomb_factor(
                field_au, omega, energy, self.coulomb, float(self.charge)
            )
            enhanced.append(
                math.log(channel.weight)
                + log_cycle_averaged
                - np.log(cycle_average_factor(field_au, energy))
                + self._log_static_correction(field_au, energy)
            )
        return np.stack(enhanced)

    def _log_channel_rates_au(
        self, field_au: Float[np.ndarray, " n"]
    ) -> Float[np.ndarray, " c n"]:
        """Return the logarithm of each channel's instantaneous rate, atomic units.

        Each channel's term times the one factor the model applies to their sum
        (N_eff and the averaging), so that the channel rates sum to the rate.

        Parameters
        ----------
        field_au : numpy.ndarray
            Field, atomic units, shape ``(n,)``, > 0.

        Returns
        -------
        numpy.ndarray
            Shape ``(channels, n)``.
        """
        enhanced = self._log_enhanced_terms(field_au)
        log_enhanced = _log_sum_exp(enhanced)
        total = self._log_rate_from(
            field_au, (self._log_term(0, field_au), log_enhanced), cycle_averaged=False
        )
        return enhanced + (total - log_enhanced)[None, :]

    def _log_rate_au(
        self, field_au: Float[np.ndarray, " n"], *, cycle_averaged: bool
    ) -> Float[np.ndarray, " n"]:
        r"""Return the logarithm of the rate, atomic units, at positive fields.

        With :math:`B = \sum_c p_c\, w_{\text{stat},c} S_c E_c` of
        :meth:`_log_terms`, its static limit :math:`B_0` (:math:`E = 1`) and their
        logarithmic slopes :math:`s = d\ln B/d\ln F` and :math:`s_0`:

        ``averaging = "consistent"``
            the cycle-averaged rate is :math:`N_\text{eff}\, B\, a_0` and the
            instantaneous rate :math:`N_\text{eff}\, B\, a_0/a`, with :math:`a`
            and :math:`a_0` the averages over a cycle of :math:`B` and :math:`B_0`
            over their values at the amplitude, by quadrature (TC-828);
        ``averaging = "tunnelling"``
            the cycle-averaged rate is :math:`N_\text{eff}\, B\, (3F/\pi
            F_0)^{1/2}`, the theory's own, and the instantaneous rate
            :math:`N_\text{eff}\, B`.

        Parameters
        ----------
        field_au : numpy.ndarray
            Field, atomic units, shape ``(n,)``, > 0.
        cycle_averaged : bool
            The rate against the amplitude, or the instantaneous rate.

        Returns
        -------
        numpy.ndarray
            The logarithm of the rate, shape ``(n,)``.
        """
        return self._log_rate_from(
            field_au, self._log_terms(field_au), cycle_averaged=cycle_averaged
        )

    def _log_rate_from(
        self,
        field_au: Float[np.ndarray, " n"],
        centre: tuple[np.ndarray, np.ndarray],
        *,
        cycle_averaged: bool,
    ) -> Float[np.ndarray, " n"]:
        """Return :meth:`_log_rate_au` from the channel sums at the fields.

        Parameters
        ----------
        field_au : numpy.ndarray
            Field, atomic units, shape ``(n,)``, > 0.
        centre : tuple of numpy.ndarray
            ``_log_terms(field_au)``, which a caller that has the channel terms
            already sums without evaluating them again.
        cycle_averaged : bool
            The rate against the amplitude, or the instantaneous rate.

        Returns
        -------
        numpy.ndarray
            The logarithm of the rate, shape ``(n,)``.
        """
        log_static, log_enhanced = centre
        log_rate = log_enhanced + math.log(self.electrons)
        if self.averaging == "tunnelling":
            if cycle_averaged:
                energy = min(c.ionization_energy_au for c in self.channels)
                log_rate = log_rate + np.log(cycle_average_factor(field_au, energy))
            return np.asarray(log_rate)
        if not cycle_averaged and self.omega_au == 0:
            # A static field: the rate itself.
            return np.asarray(log_static + math.log(self.electrons))
        log_static_average, log_average = _log_cycle_averages(
            self._log_terms, field_au, centre=centre, log_term=self._log_term
        )
        log_rate = log_rate + log_static_average
        if not cycle_averaged:
            log_rate = log_rate - log_average
        return np.asarray(log_rate)

    def _held(self, strength: np.ndarray, *, stacklevel: int) -> np.ndarray:
        """Return the fields at which to evaluate, warning of any above the range.

        Above :attr:`maximum_field` a statically corrected rate is held at its value
        there: the correction is extrapolated beyond its fit, and the rate would turn
        over (TC-816, TC-828). A model without a correction keeps its formula, which
        rises with the field.

        Parameters
        ----------
        strength : numpy.ndarray
            Magnitudes of the field, V/m.
        stacklevel : int
            The warning's stack level, at the caller of the public method.

        Returns
        -------
        numpy.ndarray
            The fields, those above the range replaced by its end where held.

        Warns
        -----
        ModelRangeWarning
            If a field exceeds :attr:`maximum_field`.
        """
        if not np.any(strength > self.maximum_field):
            return strength
        held = self.static_correction != "none"
        warnings.warn(
            f"fields above {self.maximum_field:.3g} V/m are beyond the range over "
            f"which the static correction ({self.static_correction}) of "
            f"{self.gas} was fitted"
            + ("; the rate is held at its value there" if held else ""),
            ModelRangeWarning,
            stacklevel=stacklevel,
        )
        return (
            np.asarray(np.minimum(strength, self.maximum_field)) if held else strength
        )

    def _rate(
        self, field_strength: ArrayLike, *, cycle_averaged: bool
    ) -> Float[np.ndarray, " *shape"]:
        """Return a rate in SI, zero at zero field, held above the fitted range.

        Parameters
        ----------
        field_strength : array_like
            Field, V/m.
        cycle_averaged : bool
            The rate against the amplitude, or the instantaneous rate.

        Returns
        -------
        numpy.ndarray
            Rate per atom, 1/s.
        """
        strength = np.asarray(np.abs(np.asarray(field_strength, dtype=float)))
        strength = self._held(strength, stacklevel=4)
        flat = strength.ravel() / AU_FIELD
        rate = np.zeros_like(flat)
        positive = flat > 0
        if np.any(positive):
            with np.errstate(under="ignore"):
                rate[positive] = np.exp(
                    self._log_rate_au(flat[positive], cycle_averaged=cycle_averaged)
                )
        return (rate * AU_ANGULAR_FREQUENCY).reshape(strength.shape)

    def cycle_averaged_rate(self, amplitude: ArrayLike) -> Float[np.ndarray, " *shape"]:
        r"""Return the rate averaged over a cycle of a field of constant amplitude.

        Parameters
        ----------
        amplitude : array_like
            Amplitude of the field, V/m, :math:`(2I/\varepsilon_0 c)^{1/2}` for an
            intensity :math:`I`; its sign is ignored.

        Returns
        -------
        numpy.ndarray
            Rate per atom, 1/s, with the shape of ``amplitude``; 0 at zero field.

        Warns
        -----
        ModelRangeWarning
            If a field exceeds :attr:`maximum_field`.

        Examples
        --------
        Helium at 800 nm and 1e15 W/cm\ :sup:`2`:

        >>> model = ionisation_rate_model("He", 800e-9)
        >>> f"{float(model.cycle_averaged_rate(8.68e10)):.3e}"
        '1.568e+13'
        """
        return self._rate(amplitude, cycle_averaged=True)

    def instantaneous_rate(
        self, field_strength: ArrayLike
    ) -> Float[np.ndarray, " *shape"]:
        r"""Return the rate at the instantaneous value of a carrier-resolved field.

        The cycle-averaged rate at an amplitude equal to the instantaneous field,
        divided by the average over a cycle that turned the rate into it: with the
        default ``averaging = "consistent"``, the model's own average
        (the average over a cycle, by quadrature, of its rate as a function of the
        field; TC-828); with ``averaging = "tunnelling"``, :func:`cycle_average_factor`
        (TC-733). The Keldysh parameter is that of the instantaneous field.

        Parameters
        ----------
        field_strength : array_like
            The field, V/m; its sign is ignored.

        Returns
        -------
        numpy.ndarray
            Rate per atom, 1/s, with the shape of ``field_strength``; 0 at zero field.

        Warns
        -----
        ModelRangeWarning
            If a field exceeds :attr:`maximum_field`.

        Examples
        --------
        >>> model = ionisation_rate_model("He", 800e-9)
        >>> f"{float(model.instantaneous_rate(8.68e10)):.3e}"
        '5.968e+13'
        """
        return self._rate(field_strength, cycle_averaged=False)

    def _positive_fields(
        self, field_strength: ArrayLike
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return the fields' magnitudes, their positive ones in atomic units, a mask.

        Parameters
        ----------
        field_strength : array_like
            Field, V/m; its sign is ignored.

        Returns
        -------
        tuple of numpy.ndarray
            ``|F|`` (V/m), the positive fields flattened (atomic units), and the mask
            of the positive ones in the flattened array.

        Warns
        -----
        ModelRangeWarning
            If a field exceeds :attr:`maximum_field`.
        """
        strength = np.asarray(np.abs(np.asarray(field_strength, dtype=float)))
        strength = self._held(strength, stacklevel=5)
        flat = strength.ravel() / AU_FIELD
        positive = flat > 0
        return strength, flat[positive], positive

    def circular_rate(self, field_strength: ArrayLike) -> Float[np.ndarray, " *shape"]:
        r"""Return the rate in a circularly polarised field of a given magnitude.

        The field of circular polarisation turns at constant magnitude :math:`F =
        (I/\varepsilon_0 c)^{1/2}`, so the rate is the same at every instant. Each
        channel's static rate (its tunnelling rate with its coefficient, the static
        correction and the effective number of electrons, as for linear
        polarisation) is multiplied by the factor by which the field's turning
        raises the shell's short-range rate, :func:`circular_enhancement` (Barth &
        Smirnova 2013), and by the model's Coulomb factor over its static limit. In
        a static field it is :meth:`instantaneous_rate` at the magnitude (TC-820).

        Parameters
        ----------
        field_strength : array_like
            Magnitude of the turning field, V/m.

        Returns
        -------
        numpy.ndarray
            Rate per atom, 1/s, with the shape of ``field_strength``; 0 at zero
            field.

        Warns
        -----
        ModelRangeWarning
            If a field exceeds :attr:`maximum_field`.

        Examples
        --------
        Argon at 800 nm, 2e14 W/cm^2 in circular polarisation, over the static rate
        at the same magnitude of the field:

        >>> model = ionisation_rate_model("Ar", 800e-9)
        >>> static = ionisation_rate_model("Ar", float("inf"))
        >>> field = (2e18 / (8.8541878128e-12 * 299792458.0)) ** 0.5
        >>> ratio = model.circular_rate(field) / static.instantaneous_rate(field)
        >>> f"{float(ratio):.2f}"
        '2.85'
        """
        if any(c.m != 0 for c in self.channels):
            # OEP 11, section 4.4: a circularly polarised field turns the axis about
            # which the sublevels of the hole are defined; that rate is not given.
            msg = (
                f"no rate of {self.gas} in a circularly polarised field: its channels "
                "remove electrons of given sublevels about a fixed field"
            )
            raise UnavailableModelError(msg)
        strength = np.asarray(np.abs(np.asarray(field_strength, dtype=float)))
        strength = self._held(strength, stacklevel=3)
        flat = strength.ravel() / AU_FIELD
        rate = np.zeros_like(flat)
        positive = flat > 0
        if np.any(positive):
            field = flat[positive]
            terms = []
            for channel in self.channels:
                energy = channel.ionization_energy_au
                log_term = (
                    math.log(channel.weight)
                    + _log_tunnelling_rate(
                        field,
                        energy,
                        self._coefficient_squared(energy),
                        self.orbital_l,
                        0,
                        float(self.charge),
                    )
                    + self._log_static_correction(field, energy)
                )
                if self.omega_au > 0:
                    log_term = (
                        log_term
                        + _log_circular_enhancement(
                            field, self.omega_au, energy, self.orbital_l
                        )
                        + _log_coulomb_factor(
                            field,
                            self.omega_au,
                            energy,
                            self.coulomb,
                            float(self.charge),
                        )
                        - _log_coulomb_factor(
                            field, 0.0, energy, "static", float(self.charge)
                        )
                    )
                terms.append(log_term)
            with np.errstate(under="ignore"):
                rate[positive] = self.electrons * np.exp(_log_sum_exp(np.stack(terms)))
        return (rate * AU_ANGULAR_FREQUENCY).reshape(strength.shape)

    def channel_rates(self, field_strength: ArrayLike) -> Float[np.ndarray, " c ..."]:
        """Return each channel's instantaneous rate; they sum to the rate.

        For a linearly polarised field: along an elliptical trajectory the
        instantaneous rate is a quasi-static approximation optmat does not validate.

        Parameters
        ----------
        field_strength : array_like
            The field, V/m; its sign is ignored.

        Returns
        -------
        numpy.ndarray
            Rates per atom, 1/s, shape ``(len(channels),) + shape(field)``; 0 at zero
            field.

        Warns
        -----
        ModelRangeWarning
            If a field exceeds :attr:`maximum_field`.

        Examples
        --------
        >>> argon = ionisation_rate_model("Ar", 800e-9)
        >>> argon.channel_rates([2e10, 5e10]).shape
        (2, 2)
        """
        strength, positive_au, positive = self._positive_fields(field_strength)
        out = np.zeros((len(self.channels), strength.size))
        if positive_au.size:
            with np.errstate(under="ignore"):
                out[:, positive] = np.exp(self._log_channel_rates_au(positive_au))
        return (out * AU_ANGULAR_FREQUENCY).reshape(
            (len(self.channels), *strength.shape)
        )

    def energy_loss_rate(
        self, field_strength: ArrayLike, cycle_averaged: bool = False
    ) -> Float[np.ndarray, " *shape"]:
        r"""Return the energy the ionisation takes from the field, per atom and second.

        ``L = sum_c I_c Gamma_c``, the quantity a consumer averages over a cycle
        beside the rate (OEP 1, section 4.6). For a linearly polarised field.

        With ``cycle_averaged=True`` the field is the amplitude, and :math:`L` is the
        cycle-averaged rate times the mean energy of the events of one cycle: the
        average over the cycle of the instantaneous :math:`L` over that of the
        instantaneous rate (OEP 11, section 4.6), each by the quadrature of
        :attr:`averaging` (3e-5). For neutral argon at 800 nm that energy differs
        from :meth:`energy_per_event` at the amplitude by less than 0.001 eV.

        Parameters
        ----------
        field_strength : array_like
            The field, V/m, or with ``cycle_averaged`` its amplitude; its sign is
            ignored.
        cycle_averaged : bool, optional
            False (the default): the instantaneous drain; True: the drain against
            the amplitude (OEP 11).

        Returns
        -------
        numpy.ndarray
            The energy-loss rate, W per atom, the shape of the field; 0 at zero field.

        Warns
        -----
        ModelRangeWarning
            If a field exceeds :attr:`maximum_field`.

        Examples
        --------
        >>> from optmat.constants import E_CHARGE
        >>> argon = ionisation_rate_model("Ar", 800e-9)
        >>> drain = argon.energy_loss_rate(3e10, cycle_averaged=True)
        >>> f"{float(drain / argon.cycle_averaged_rate(3e10)) / E_CHARGE:.3f} eV"
        '15.810 eV'
        """
        if cycle_averaged:
            rates = self._cycle_channel_rates(field_strength)
        else:
            rates = self.channel_rates(field_strength)
        return np.tensordot(_channel_energies(self), rates, axes=1)

    def _cycle_channel_rates(
        self, amplitude: ArrayLike
    ) -> Float[np.ndarray, " c *shape"]:
        r"""Return the cycle-averaged rate split by each channel's share of the events.

        :math:`\overline W\,\langle\Gamma_c\rangle / \sum_{c'} \langle\Gamma_{c'}
        \rangle`, the averages over a cycle of the instantaneous channel rates by
        the quadrature of :func:`_log_cycle_averages` (OEP 11, section 4.6).

        Parameters
        ----------
        amplitude : array_like
            The amplitude, V/m; its sign is ignored.

        Returns
        -------
        numpy.ndarray
            Rates per atom, 1/s, shape ``(len(channels),) + shape(amplitude)``; 0 at
            zero field. They sum to :meth:`cycle_averaged_rate`.

        Warns
        -----
        ModelRangeWarning
            If a field exceeds :attr:`maximum_field`.
        """
        strength, positive_au, positive = self._positive_fields(amplitude)
        out = np.zeros((len(self.channels), strength.size))

        def channels(fields: np.ndarray) -> tuple[np.ndarray, ...]:
            """Return the logarithms of the channels' rates, one array a channel.

            Parameters
            ----------
            fields : numpy.ndarray
                Positive field strengths, in atomic units.

            Returns
            -------
            tuple of numpy.ndarray
                The natural logarithm of each channel's rate, in atomic units.
            """
            return tuple(self._log_channel_rates_au(fields))

        with np.errstate(under="ignore", divide="ignore"):
            centre = channels(positive_au)
            averages = np.stack(
                _log_cycle_averages(channels, positive_au, centre=centre)
            )
            log_shares = np.stack(centre) + averages
            log_shares = log_shares - _log_sum_exp(log_shares)[None, :]
            log_total = self._log_rate_au(positive_au, cycle_averaged=True)
            out[:, positive] = np.exp(log_shares + log_total[None, :])
        return (out * AU_ANGULAR_FREQUENCY).reshape(
            (len(self.channels), *strength.shape)
        )

    def energy_per_event(
        self, field_strength: ArrayLike
    ) -> Float[np.ndarray, " *shape"]:
        """Return the mean ionisation energy of an event, ``L / Gamma``.

        The rate-weighted mean of the channels' energies, from the logarithms of
        their terms, so that it is defined where the rates underflow: the lowest
        channel's energy at zero field. For a linearly polarised field.

        Parameters
        ----------
        field_strength : array_like
            The field, V/m; its sign is ignored.

        Returns
        -------
        numpy.ndarray
            The energy, J, the shape of the field.

        Warns
        -----
        ModelRangeWarning
            If a field exceeds :attr:`maximum_field`.

        Examples
        --------
        >>> from optmat.constants import E_CHARGE
        >>> argon = ionisation_rate_model("Ar", 800e-9)
        >>> [f"{e / E_CHARGE:.3f}" for e in argon.energy_per_event([5e9, 5e10])]
        ['15.798', '15.814']
        """
        strength, positive_au, positive = self._positive_fields(field_strength)
        energies = np.array([c.ionization_energy for c in self.channels])
        out = np.full(strength.size, float(np.min(energies)))
        if positive_au.size:
            terms = self._log_event_weights(positive_au)
            weights = np.exp(terms - _log_sum_exp(terms)[None, :])
            out[positive] = np.tensordot(energies, weights, axes=1)
        return out.reshape(strength.shape)

    def _log_event_weights(
        self, field_au: Float[np.ndarray, " n"]
    ) -> Float[np.ndarray, " c n"]:
        """Return the logarithms of the channels' shares of the events, unnormalised.

        Parameters
        ----------
        field_au : numpy.ndarray
            Field, atomic units, shape ``(n,)``, > 0.

        Returns
        -------
        numpy.ndarray
            Each channel's term with the frequency (:meth:`_log_enhanced_terms`), shape
            ``(channels, n)``: the factors common to the channels cancel.
        """
        return self._log_enhanced_terms(field_au)

    @property
    def energy_kind(self) -> str:
        """The kind of the ionisation energies the exponent uses.

        Returns
        -------
        str
            ``adiabatic`` or ``vertical`` as the curated dataset states it (the two
            coincide for an atom or an atomic ion); ``not stated`` for a custom
            species or an overridden energy.
        """
        overridden = {name for name, _ in self.modified} & {
            "channels",
            "ionization_energy",
        }
        if overridden:
            return "not stated"
        if isinstance(self.gas, Gas):
            return ionisation_parameters(self.gas).ionization_energy_kind
        if self.status == "user" or "ionization_energy" not in self.sources:
            return "not stated"
        # A curated ion's energy names its dataset (OEP 11).
        dataset, _ = _value(_catalogue.by_key(), self.sources["ionization_energy"])
        return str(dataset.parameters["kind"])

    @classmethod
    def from_parameters(  # noqa: PLR0913 - the model's parameters
        cls,
        species: Gas | str,
        wavelength: float,
        *,
        ionization_energy: float,
        orbital_l: int,
        electrons: float,
        structure: Structure = "hartree",
        structure_coefficient: float | None = None,
        coulomb: CoulombFactor = "static",
        static_correction: StaticCorrection = "tong-lin",
        static_constants: tuple[float, ...] = (),
        channels: tuple[Channel, ...] | None = None,
        channel_sum: ChannelSum = "integral",
        averaging: Averaging = "consistent",
        uncertainty_factor: float = math.nan,
        citation: str = "",
        model: str = "user",
        sources: Mapping[str, str] | None = None,
        reasons: Mapping[str, str] | None = None,
        charge: int = 1,
    ) -> "IonisationRateModel":
        """Return a rate model from explicit parameters, checked as a curated one is.

        The curated models are built through it (:func:`ionisation_rate_model`).

        Parameters
        ----------
        species : Gas or str
            A curated gas, or a custom species' name, the identity's material.
        wavelength : float
            Vacuum wavelength of the field, m; ``math.inf`` for a static field.
        ionization_energy : float
            The lowest channel's ionisation energy, J. Given channels are moved to it,
            keeping their splittings.
        orbital_l : int
            The ionising orbital's l.
        electrons : float
            The effective number of electrons.
        structure : str, optional
            ``hartree`` (the default), or ``tong_2002`` or ``hartree_scaled`` with
            ``structure_coefficient``.
        structure_coefficient : float or None, optional
            Tong et al.'s C_l for ``tong_2002``; for ``hartree_scaled``, the ratio of
            the coefficient to Hartree's formula at every channel.
        coulomb : str, optional
            The Coulomb factor, ``static`` by default.
        static_correction : str, optional
            ``tong-lin`` (the default, with its alpha), ``zhang`` or ``none``.
        static_constants : tuple of float, optional
            The correction's constants.
        channels : tuple of Channel or None, optional
            The ion's levels and weights; one ground channel by default.
        channel_sum : str, optional
            ``integral`` or ``sum``.
        averaging : str, optional
            ``consistent`` or ``tunnelling``.
        uncertainty_factor : float, optional
            A stated uncertainty factor; NaN (none) by default.
        citation : str, optional
            Where the parameters come from.
        model : str, optional
            The model's name, ``"user"`` by default.
        sources : Mapping or None, optional
            The source of each constant.
        reasons : Mapping or None, optional
            Why each choice was made.
        charge : int, optional
            Charge :math:`Z` of the ion left behind, >= 1: 1 (the default) for a
            neutral atom, 2 for the second electron of helium (OEP 11).

        Returns
        -------
        IonisationRateModel
            The model, status ``user``.

        Raises
        ------
        ValueError
            As the model's checks do.

        Examples
        --------
        >>> from optmat.constants import E_CHARGE
        >>> model = IonisationRateModel.from_parameters(
        ...     "Ar*", 800e-9, ionization_energy=15.76 * E_CHARGE, orbital_l=1,
        ...     electrons=2.0, static_constants=(9.0,), citation="a test")
        >>> model.identity.material, model.identity.status
        ('Ar*', 'user')

        A hydrogen-like ion is hydrogen with lengths scaled by :math:`1/Z`, times by
        :math:`1/Z^2` and fields by :math:`Z^3`; with the energy and the structure
        coefficient scaled too, the model is hydrogen's, four times faster, at an
        eighth of the field (OEP 11, equation 1):

        >>> from optmat.constants import AU_ENERGY
        >>> common = dict(orbital_l=0, electrons=1.0, structure="tong_2002",
        ...               coulomb="frequency", static_constants=(6.0,))
        >>> hydrogen = IonisationRateModel.from_parameters(
        ...     "H", 3.2e-6, ionization_energy=0.5 * AU_ENERGY,
        ...     structure_coefficient=2.0, **common)
        >>> ion = IonisationRateModel.from_parameters(
        ...     "He+", 800e-9, ionization_energy=2.0 * AU_ENERGY,
        ...     structure_coefficient=2 * 2**1.5, charge=2, **common)
        >>> ratio = ion.cycle_averaged_rate(8e10) / hydrogen.cycle_averaged_rate(1e10)
        >>> f"{float(ratio):.9f}"
        '4.000000000'
        """
        ground = Channel("ground level of the ion", ionization_energy, 1.0, citation)
        given = (ground,) if channels is None else channels
        return cls(
            gas=_species(species),
            wavelength=wavelength,
            model=model,
            channels=_moved(given, ionization_energy),
            orbital_l=orbital_l,
            structure=structure,
            structure_coefficient=structure_coefficient,
            electrons=electrons,
            coulomb=coulomb,
            static_correction=static_correction,
            static_constants=tuple(static_constants),
            channel_sum=channel_sum,
            averaging=averaging,
            uncertainty_factor=uncertainty_factor,
            sources=({"citation": citation} if citation else {}) | dict(sources or {}),
            reasons=dict(reasons or {}),
            charge=charge,
        )

    def _override(self, changes: Mapping[str, Any]) -> "IonisationRateModel":
        """Return the model with some inputs changed, through :meth:`from_parameters`.

        Parameters
        ----------
        changes : Mapping
            Inputs to new values; ``ionization_energy`` moves every channel.

        Returns
        -------
        IonisationRateModel
            The rebuilt model.
        """
        inputs = {
            "orbital_l": self.orbital_l,
            "electrons": self.electrons,
            "structure": self.structure,
            "structure_coefficient": self.structure_coefficient,
            "coulomb": self.coulomb,
            "static_correction": self.static_correction,
            "static_constants": self.static_constants,
            "channels": self.channels,
            "channel_sum": self.channel_sum,
            "averaging": self.averaging,
            "uncertainty_factor": self.uncertainty_factor,
            "ionization_energy": min(c.ionization_energy for c in self.channels),
        } | dict(changes)
        return type(self).from_parameters(
            self.gas,
            self.wavelength,
            model=self.model,
            sources=self.sources,
            reasons=self.reasons,
            charge=self.charge,
            **inputs,
        )

    def _stated_uncertainty(self) -> Mapping[str, Any]:
        """Return the stated uncertainty an override drops.

        Returns
        -------
        Mapping
            ``uncertainty_factor`` to NaN.
        """
        return {"uncertainty_factor": math.nan}

    def at_wavelength(self, wavelength: float) -> "IonisationRateModel":
        """Return the same model at another wavelength.

        Parameters
        ----------
        wavelength : float
            Vacuum wavelength, m; ``math.inf`` for a static field.

        Returns
        -------
        IonisationRateModel
            The model at that wavelength.
        """
        return replace(self, wavelength=wavelength)


def _species(name: Gas | str) -> Gas | str:
    """Return a curated gas by its name, or a custom species' name as given.

    Parameters
    ----------
    name : Gas or str
        The species.

    Returns
    -------
    Gas or str
        The :class:`Gas` member it names, else the name.
    """
    try:
        return Gas(name)
    except ValueError:
        return str(name)


def _moved(channels: tuple[Channel, ...], lowest: float) -> tuple[Channel, ...]:
    """Return channels moved so the lowest has an energy, their splittings kept.

    Parameters
    ----------
    channels : tuple of Channel
        The channels.
    lowest : float
        The lowest channel's new ionisation energy, J.

    Returns
    -------
    tuple of Channel
        The channels, unchanged when the lowest already has it.
    """
    shift = lowest - min(c.ionization_energy for c in channels)
    if shift == 0:
        return channels
    return tuple(
        replace(c, ionization_energy=c.ionization_energy + shift) for c in channels
    )


def _value(by_key: Mapping[str, Dataset], reference: str) -> tuple[Dataset, int]:
    """Return a dataset and a row from ``source/dataset`` or ``source/dataset#row``.

    Parameters
    ----------
    by_key : mapping of str to Dataset
        The curated datasets.
    reference : str
        The reference.

    Returns
    -------
    tuple of (Dataset, int)
        The dataset and the index of the row.

    Raises
    ------
    DataError
        If the dataset or the row does not exist.
    """
    key, _, row = reference.partition("#")
    if key not in by_key:
        msg = f"ionisation_rates.toml names an unknown dataset {key!r}"
        raise DataError(msg)
    dataset = by_key[key]
    if not row:
        if len(dataset) != 1:
            msg = f"{key} has {len(dataset)} rows: name one as {key}#<row>"
            raise DataError(msg)
        return dataset, 0
    if row not in dataset.rows:
        msg = f"{key} has no row {row!r}"
        raise DataError(msg)
    return dataset, dataset.rows.index(row)


def _level_energy(dataset: Dataset, index: int) -> float:
    """Return the energy of an ion's level above its ground level, J.

    Parameters
    ----------
    dataset : Dataset
        A ``level_energy`` dataset.
    index : int
        The row.

    Returns
    -------
    float
        The energy, J.

    Raises
    ------
    DataError
        If the dataset is not a level energy in a unit the loader knows.
    """
    units = {"cm-1": 2 * math.pi * HBAR * C * 100, "eV": E_CHARGE}
    if dataset.quantity != "level_energy" or dataset.unit not in units:
        msg = f"{dataset.key} is not a level energy in cm-1 or eV"
        raise DataError(msg)
    return float(dataset.scaled_values()[index]) * units[dataset.unit]


def _channels(
    parameters: IonisationParameters,
    entry: Mapping[str, object],
    by_key: Mapping[str, Dataset],
) -> tuple[Channel, ...]:
    """Return the levels of the ion and their weights.

    Parameters
    ----------
    parameters : IonisationParameters
        The gas's curated parameters.
    entry : mapping
        The gas's table in a model of ``ionisation_rates.toml``.
    by_key : mapping of str to Dataset
        The curated datasets.

    Returns
    -------
    tuple of Channel
        One channel for an s shell or a model without fine structure; the two levels
        of the ion's ground term for a p shell.

    Raises
    ------
    DataError
        If the level is not of the gas's ion.
    """
    ground = Channel(
        label="ground level of the ion",
        ionization_energy=parameters.ionization_energy,
        weight=1.0,
        source=parameters.ionization_energy_source,
    )
    if "fine_structure_level" not in entry:
        return (ground,)
    reference = str(entry["fine_structure_level"])
    dataset, row = _value(by_key, reference)
    if dataset.material != f"{parameters.gas.value}+":
        msg = f"{dataset.key} is not a level of {parameters.gas.value}+"
        raise DataError(msg)
    # The m = 0 orbital of a p shell with either spin is sqrt(2/3) |J = 3/2> and
    # sqrt(1/3) |J = 1/2> of the hole it leaves (the Clebsch-Gordan coefficients of
    # l = 1 and s = 1/2 at m_j = 1/2), so the ion is left in 2P3/2 with weight 2/3.
    return (
        replace(ground, label="2P3/2", weight=2 / 3),
        Channel(
            label="2P1/2",
            ionization_energy=parameters.ionization_energy
            + _level_energy(dataset, row),
            weight=1 / 3,
            source=f"{parameters.ionization_energy_source} + {reference}",
        ),
    )


def _text(table: Mapping[str, object], name: str) -> dict[str, str]:
    """Return a sub-table of strings.

    Parameters
    ----------
    table : mapping
        A table of ``ionisation_rates.toml``.
    name : str
        The sub-table.

    Returns
    -------
    dict of str to str
        Its keys and values; empty when absent.
    """
    value = table.get(name, {})
    if not isinstance(value, Mapping):
        return {}
    return {str(k): str(v) for k, v in value.items()}  # pyright: ignore[reportUnknownVariableType]


def _build(
    gas: Gas,
    name: str,
    model: Mapping[str, object],
    by_key: Mapping[str, Dataset],
) -> IonisationRateModel:
    """Build a gas's model from its entry in ``ionisation_rates.toml``.

    Parameters
    ----------
    gas : Gas
        The gas.
    name : str
        The model's name.
    model : mapping
        The model's table.
    by_key : mapping of str to Dataset
        The curated datasets.

    Returns
    -------
    IonisationRateModel
        The model, at 800 nm.

    Raises
    ------
    DataError
        If the model does not cover the gas, or a constant it needs is not curated.
    """
    gases = model.get("gases", {})
    if not isinstance(gases, Mapping) or gas.value not in gases:
        msg = f"the ionisation-rate model {name!r} does not cover {gas.value}"
        raise DataError(msg)
    entry: Mapping[str, object] = gases[gas.value]  # pyright: ignore[reportUnknownVariableType]
    parameters = ionisation_parameters(gas)
    if parameters.orbital_l is None:
        msg = f"{gas.value} is not an atom: no rate model"
        raise DataError(msg)
    sources = {"ionization_energy": parameters.ionization_energy_source}
    structure = str(model["structure"])
    coefficient = None
    if structure != "hartree":
        tabulation = parameters.structure[structure]
        coefficient = float(tabulation.coefficients[parameters.orbital_l])
        sources["structure_coefficient"] = tabulation.source
    correction = str(model["static_correction"])
    constants: tuple[float, ...] = ()
    if correction == "tong-lin":
        if "tong_lin_alpha" in entry:
            constants = (float(str(entry["tong_lin_alpha"])),)
            sources["static_correction"] = f"ionisation_rates.toml ({name})"
        elif parameters.barrier_suppression_alpha is not None:
            constants = (parameters.barrier_suppression_alpha,)
            sources["static_correction"] = parameters.barrier_suppression_source
        else:
            msg = f"no Tong-Lin constant for {gas.value} in model {name!r}"
            raise DataError(msg)
    elif correction == "zhang":
        if parameters.barrier_suppression_zhang is None:
            msg = f"no Zhang constants for {gas.value}"
            raise DataError(msg)
        constants = parameters.barrier_suppression_zhang
        sources["static_correction"] = parameters.barrier_suppression_zhang_source
    channels = _channels(parameters, entry, by_key)
    if len(channels) > 1:
        sources["fine_structure_level"] = str(entry["fine_structure_level"])
    sources["electrons"] = f"ionisation_rates.toml ({name})"
    return IonisationRateModel.from_parameters(
        gas,
        800e-9,
        model=name,
        channels=channels,
        ionization_energy=min(c.ionization_energy for c in channels),
        orbital_l=parameters.orbital_l,
        structure=structure,  # pyright: ignore[reportArgumentType] - checked on construction
        structure_coefficient=coefficient,
        electrons=float(str(entry["electrons"])),
        coulomb=str(model["coulomb"]),  # pyright: ignore[reportArgumentType]
        static_correction=correction,  # pyright: ignore[reportArgumentType]
        static_constants=constants,
        channel_sum=str(model.get("channel_sum", "integral")),  # pyright: ignore[reportArgumentType]
        averaging=str(model.get("averaging", "consistent")),  # pyright: ignore[reportArgumentType]
        uncertainty_factor=float(str(entry.get("uncertainty_factor", math.nan))),
        sources=sources,
        reasons={**_text(model, "reasons"), **_text(entry, "reasons")},
    )


@functools.cache
def _models_table() -> dict[str, Mapping[str, Any]]:
    """Read the models of ``ionisation_rates.toml``.

    Returns
    -------
    dict of str to mapping
        Each model's table, by name.
    """
    with IONISATION_RATES_FILE.open("rb") as handle:
        table = tomllib.load(handle)
    return {str(name): model for name, model in table["models"].items()}


def _covered(name: str) -> tuple[Gas, ...]:
    """Return the gases a model covers.

    Parameters
    ----------
    name : str
        A model of ``ionisation_rates.toml``.

    Returns
    -------
    tuple of Gas
        Its gases, in the file's order.
    """
    return tuple(as_gas(gas) for gas in _models_table()[name]["gases"])


@functools.cache
def _rate_model(name: str, gas: Gas) -> IonisationRateModel:
    """Build one model of one gas, reading only the datasets it cites.

    Parameters
    ----------
    name : str
        A model of ``ionisation_rates.toml``.
    gas : Gas
        A gas it covers.

    Returns
    -------
    IonisationRateModel
        The model at 800 nm, with its status.
    """
    model = _models_table()[name]
    # The default is validated (Kr and Xe with their suggested constant, which
    # Wallace et al.'s yields test); the literature forms are kept for comparison.
    status, reason = parse_status(
        model, name, default="validated" if name == "default" else "comparison"
    )
    return replace(
        _build(gas, name, model, _catalogue.by_key()),
        status=status,
        status_reason=reason,
    )


@functools.cache
def _ions_table() -> dict[str, Mapping[str, Any]]:
    """Read the ions' models of ``ionisation_rates.toml``.

    Returns
    -------
    dict of str to mapping
        Each ion's models, by the ion's name (OEP 11).
    """
    with IONISATION_RATES_FILE.open("rb") as handle:
        table = tomllib.load(handle)
    return {str(ion): models for ion, models in table.get("ions", {}).items()}


def _ion_energy(by_key: Mapping[str, Dataset], ion: str, reference: str) -> float:
    """Return an ion's ionisation energy from its dataset, J.

    Parameters
    ----------
    by_key : mapping of str to Dataset
        The curated datasets.
    ion : str
        The ion.
    reference : str
        The dataset, ``source/dataset``.

    Returns
    -------
    float
        The energy, J.

    Raises
    ------
    DataError
        If the dataset is not an ionisation energy of the ion in eV or hartree.
    """
    dataset, row = _value(by_key, reference)
    units = {"eV": E_CHARGE, "hartree": AU_ENERGY}
    if (
        dataset.quantity != "ionization_energy"
        or dataset.material != ion
        or dataset.unit not in units
    ):
        msg = f"{reference} is not an ionisation energy of {ion} in eV or hartree"
        raise DataError(msg)
    return float(dataset.scaled_values()[row]) * units[dataset.unit]


def _build_ion(
    ion: str,
    name: str,
    entry: Mapping[str, Any],
    by_key: Mapping[str, Dataset],
    initial_term: str | None = None,
) -> IonisationRateModel:
    """Build an ion's model from its entry in ``ionisation_rates.toml``.

    Parameters
    ----------
    ion : str
        The ion.
    name : str
        The model's name.
    entry : mapping
        The model's table.
    by_key : mapping of str to Dataset
        The curated datasets.
    initial_term : str or None, optional
        For the form ``statistical-terms``: the term of the ion, its ground term when
        None (OEP 11, Q11).

    Returns
    -------
    IonisationRateModel
        The model at 800 nm, with its status.

    Raises
    ------
    DataError
        If the form is not one the builder knows (``hydrogen-like``,
        ``term-channels`` for Ne+ and Ar+, ``statistical-terms`` for the later
        stages), a dataset is not what the entry says, or a model named ``default``
        is not validated or provisional.
    """
    # Imported here: optmat.gas.ions builds on the rate model's neighbours.
    from optmat.gas.ions import hydrogen_like_structure_coefficient  # noqa: PLC0415

    where = f"ionisation_rates.toml (ions.{ion}.{name})"
    if entry.get("form") not in {"hydrogen-like", "term-channels", _STATISTICAL}:
        msg = f"{where}: form {entry.get('form')!r} is not one the builder knows"
        raise DataError(msg)
    status, reason = parse_status(entry, where, default="comparison")
    if name == "default" and status not in {"validated", "provisional"}:
        # OEP 11, Q13: an untested model is obtained by name, never as the default.
        msg = f"{where}: the default of an ion is validated or provisional"
        raise DataError(msg)
    if entry["form"] == _STATISTICAL:
        # The stages after the second (OEP 11, phase 4).
        model = _build_statistical_ion(ion, name, entry, by_key, where, initial_term)
        return replace(model, status=status, status_reason=reason)
    if entry["form"] == "term-channels":
        # Ne+ and Ar+ (OEP 11, phase 3).
        aligned = _build_aligned_ion(ion, name, entry, by_key, where)
        return replace(aligned, status=status, status_reason=reason)
    charge = int(entry["charge"])
    energy_key = str(entry["ionization_energy"])
    energy = _ion_energy(by_key, ion, energy_key)
    alpha_key = str(entry["tong_lin_alpha"])
    alpha_set, alpha_row = _value(by_key, alpha_key)
    channel = Channel("the bare nucleus", energy, 1.0, energy_key)
    model = IonisationRateModel.from_parameters(
        ion,
        800e-9,
        model=name,
        channels=(channel,),
        ionization_energy=energy,
        orbital_l=0,
        structure="tong_2002",
        structure_coefficient=hydrogen_like_structure_coefficient(charge),
        electrons=float(entry["electrons"]),
        coulomb=str(entry["coulomb"]),  # pyright: ignore[reportArgumentType] - checked on construction
        static_correction=str(entry["static_correction"]),  # pyright: ignore[reportArgumentType]
        static_constants=(float(alpha_set.scaled_values()[alpha_row]),),
        channel_sum=str(entry.get("channel_sum", "integral")),  # pyright: ignore[reportArgumentType]
        averaging=str(entry.get("averaging", "consistent")),  # pyright: ignore[reportArgumentType]
        uncertainty_factor=float(entry.get("uncertainty_factor", math.nan)),
        sources={
            "ionization_energy": energy_key,
            "static_correction": alpha_key,
            "structure_coefficient": (
                "2 Z^(3/2), the hydrogen-like 1s orbital (optmat.gas.ions)"
            ),
            "electrons": where,
        },
        reasons=_text(entry, "reasons"),
        charge=charge,
    )
    return replace(model, status=status, status_reason=reason)


@functools.cache
def _ion_rate_model(
    ion: str, name: str, initial_term: str | None = None
) -> IonisationRateModel:
    """Build one model of one ion, reading only the datasets it cites.

    Parameters
    ----------
    ion : str
        An ion of the table.
    name : str
        One of its models.
    initial_term : str or None, optional
        The ion's term, for the form ``statistical-terms``.

    Returns
    -------
    IonisationRateModel
        The model at 800 nm.
    """
    return _build_ion(
        ion, name, _ions_table()[ion][name], _catalogue.by_key(), initial_term
    )


def _ion_model(
    ion: str, model: str, initial_term: str | None = None
) -> IonisationRateModel:
    """Return an ion's named model, or refuse.

    Parameters
    ----------
    ion : str
        A material of kind ``ion``.
    model : str
        The model's name.
    initial_term : str or None, optional
        The ion's term, for the ions of the stages after the second.

    Returns
    -------
    IonisationRateModel
        The model at 800 nm.

    Raises
    ------
    UnavailableModelError
        If the ion has no rate model, or ``default`` is asked of an ion whose models
        are all untested (OEP 11, Q13).
    DataError
        If the ion has no model of that name.
    ArgumentError
        If an initial term is given for a model whose ion is taken in one state.
    """
    ions = _ions_table()
    if ion not in ions:
        msg = f"no ionisation rate of {ion}: " + _why_no_rate(ion)
        raise UnavailableModelError(msg)
    if model == "default" and "default" not in ions[ion]:
        named = ", ".join(
            f"{name!r} ({entry.get('status', 'comparison')})"
            for name, entry in ions[ion].items()
        )
        msg = (
            f"{ion} has no default ionisation rate: its models, {named}, are "
            "untested, and an untested model is never a default (OEP 11, Q13); ask "
            "for one by name"
        )
        raise UnavailableModelError(msg)
    if model not in ions[ion]:
        msg = f"no ionisation-rate model {model!r} of {ion}; it has {sorted(ions[ion])}"
        raise DataError(msg)
    if initial_term is not None and ions[ion][model].get("form") != _STATISTICAL:
        msg = (
            f"the ionisation rate of {ion} takes no initial term: initial_term applies "
            "to the ions of the stages after the second (OEP 11, Q11)"
        )
        raise ArgumentError(msg)
    return _ion_rate_model(ion, model, initial_term)


def ionisation_rate_coverage() -> dict[str, tuple[Gas, ...]]:
    """Return the gases each atomic rate model covers, building none of them.

    Returns
    -------
    dict of str to tuple of Gas
        Each model of :func:`ionisation_rate_models` and its gases, in file order,
        read from ``ionisation_rates.toml`` alone; the ``default`` model's are the
        atoms optmat gives an ionisation rate for.

    Examples
    --------
    >>> [gas.value for gas in ionisation_rate_coverage()["default"]]
    ['He', 'Ne', 'Ar', 'Kr', 'Xe']
    """
    return {name: _covered(name) for name in _models_table()}


@functools.cache
def ionisation_rate_models() -> dict[str, dict[Gas, IonisationRateModel]]:
    """Return every named model of every gas it covers, at 800 nm.

    Returns
    -------
    dict of str to dict of Gas to IonisationRateModel
        The models by name and gas; :meth:`IonisationRateModel.at_wavelength` moves
        one to another wavelength.
    """
    return {
        name: {gas: _rate_model(name, gas) for gas in _covered(name)}
        for name in _models_table()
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
        True for ``He+``, ``Ar+`` and the other ions of the material registry.
    """
    if isinstance(species, Gas):
        return False
    known = materials()
    return str(species) in known and known[str(species)].kind == "ion"


def ionisation_rate_model(
    gas: Gas | str,
    wavelength: float,
    model: str = "default",
    alignment: float | str | None = None,
    share: float | None = None,
    initial_term: str | None = None,
) -> IonisationRateModel:
    r"""Return the ionisation rate of a gas at a wavelength.

    Parameters
    ----------
    gas : Gas or str
        The gas, He, Ne, Ar, Kr or Xe, for the rate of its first electron; or an
        ion, ``He+``, ``Ne+`` to ``Ne+5`` or ``Ar+`` to ``Ar+5``, for the rate of
        its next (OEP 11).
    wavelength : float
        Vacuum wavelength of the field, m; ``math.inf`` for a static field.
    model : str, optional
        A model of ``data/gas/ionisation_rates.toml``. ``default`` is the validated
        one; the others reproduce forms of the literature, for comparison. An ion's
        ``default`` is the model it has when that is validated or provisional, never
        an untested one (OEP 11, Q13): He+'s is hydrogen's model scaled, validated;
        those of Ne+ and Ar+ are provisional. The ions of the later stages,
        ``Ne+2`` to ``Ne+5`` and ``Ar+2`` to ``Ar+5``, have no default: their one
        model, ``tunnelling``, is untested and is asked for by name.
    alignment : float, str or None, optional
        For Ne+ and Ar+: the probability :math:`P_0` that the hole lies along the
        field, or ``"averaged"`` (the default, :math:`(2 + 3a)/9`), ``"as-made"``
        (:math:`a`) or ``"statistical"`` (1/3) (OEP 11, Q3). Refused for any other
        species.
    share : float or None, optional
        For Ne+ and Ar+: the share :math:`a` of the ions made with the hole along the
        field, 0.95 by default (OEP 11, Q14). Refused for any other species.
    initial_term : str or None, optional
        For the ions of the later stages: the LS term the ion is in (``"1D"``), with
        statistical sublevels; its ground term when None (OEP 11, Q11). A
        population in several terms, shares :math:`p_T`, ionises at
        :math:`\sum_T p_T \Gamma_T`, and takes from the field
        :math:`\sum_T p_T L_T` (each term's ``energy_loss_rate``); its energy per
        event is the ratio of the two, not the share-weighted mean of each term's
        energy per event (OEP 11, section 4.4: mix the rates and the drains, then
        divide). Refused for any other species.

    Returns
    -------
    IonisationRateModel
        The model; for Ne+ and Ar+ an :class:`AlignedIonisationRateModel`.

    Raises
    ------
    ArgumentError
        If an alignment, a share or an initial term is given for a species whose
        rate does not depend on it, or is not one it can take.
    DataError
        If the model does not exist or does not cover the gas.
    UnavailableModelError
        If the species is an ion without a rate model, or ``default`` is asked of
        an ion whose models are untested.

    Warns
    -----
    ModelRangeWarning
        If the wavelength is below the range over which the rates were compared.

    Examples
    --------
    The static rate of helium at 0.1 au, in atomic units (Parker et al.'s two-electron
    calculation gives 2.94e-6):

    >>> import math
    >>> from optmat.constants import AU_ANGULAR_FREQUENCY, AU_FIELD
    >>> model = ionisation_rate_model("He", math.inf)
    >>> rate = model.instantaneous_rate(0.1 * AU_FIELD) / AU_ANGULAR_FREQUENCY
    >>> f"{float(rate):.2e}"
    '2.79e-06'

    He+ at 800 nm is hydrogen at 3.2 um:

    >>> helium_ion = ionisation_rate_model("He+", 800e-9)
    >>> helium_ion.charge, helium_ion.status, helium_ion.uncertainty_factor
    (2, 'validated', 1.4)
    """
    if _is_ion(gas):
        built = _ion_model(str(gas), model, initial_term)
        if isinstance(built, AlignedIonisationRateModel):
            if alignment is not None or share is not None:
                built = built.with_alignment(
                    "averaged" if alignment is None else alignment, share
                )
        else:
            _species_alignment(gas, alignment, share)
        return built.at_wavelength(wavelength)
    _species_alignment(gas, alignment, share)
    if initial_term is not None:
        msg = (
            f"the ionisation rate of {gas} takes no initial term: initial_term applies "
            "to the ions of the stages after the second (OEP 11, Q11)"
        )
        raise ArgumentError(msg)
    models = _models_table()
    if model not in models:
        msg = f"no ionisation-rate model {model!r}; the models are {sorted(models)}"
        raise DataError(msg)
    species = as_gas(gas)
    if species not in _covered(model):
        msg = f"the ionisation-rate model {model!r} does not cover {species.value}"
        raise DataError(msg)
    return _rate_model(model, species).at_wavelength(wavelength)


# ------------------------------------------------------------------------------------
# Ne+ and Ar+: the rate by orientation of the hole and the alignment (OEP 11, phase 3;
# sections 4.3, 4.4 and 6)
# ------------------------------------------------------------------------------------

_ORIENTATIONS: Final = ("along", "across")
"""The two orientations of the hole of Ne+ and Ar+, in the order of every array."""


@dataclass(frozen=True)
class AlignmentComponents:
    r"""The rate and the drain of Ne+ or Ar+ for each orientation of its hole.

    Returned by :meth:`AlignedIonisationRateModel.alignment_components`. With
    ``cycle_averaged=False`` the field was the instantaneous field and :attr:`rate`
    holds each orientation's instantaneous rate; with ``cycle_averaged=True`` it was
    the amplitude, :attr:`rate` holds the cycle-averaged rates and :attr:`energy_loss`
    each rate times the mean energy of a cycle's events (OEP 11, section 4.6).

    Attributes
    ----------
    labels : tuple of str
        ``("along", "across")``: the hole in :math:`m_h = 0`, and in :math:`|m_h| = 1`.
    rate : numpy.ndarray
        :math:`W_\parallel` and :math:`W_\perp`, 1/s per ion, shape ``(2,) +
        shape(E)``.
    energy_loss : numpy.ndarray
        :math:`L_\parallel` and :math:`L_\perp`, W per ion, the same shape:
        :math:`\sum_c I_c \Gamma_c` over each orientation's channels.
    channel_rates : tuple of numpy.ndarray
        Each orientation's channel rates, 1/s, shape ``(channels,) + shape(E)``; each
        sums to its rate. With ``cycle_averaged=True`` the cycle-averaged rate split
        by each channel's share of the events of a cycle.
    channels : tuple of tuple of Channel
        The channels of each orientation; the weights of each sum to 1.
    cycle_averaged : bool
        As asked.
    """

    labels: tuple[str, str]
    rate: Float[np.ndarray, " 2 *shape"]
    energy_loss: Float[np.ndarray, " 2 *shape"]
    channel_rates: tuple[np.ndarray, np.ndarray]
    channels: tuple[tuple[Channel, ...], tuple[Channel, ...]]
    cycle_averaged: bool

    def mix(
        self, alignment: ArrayLike
    ) -> tuple[Float[np.ndarray, " *shape"], Float[np.ndarray, " *shape"]]:
        r"""Return the rate and the drain of a mixture of the two orientations.

        OEP 11, equation (10): :math:`W = P_0 W_\parallel + (1 - P_0) W_\perp` and
        :math:`L = P_0 L_\parallel + (1 - P_0) L_\perp`. Each orientation's rate was
        normalised (its cycle average, its frequency dependence) before the mixing,
        and nothing is normalised after it (section 4.4): a population of the two
        ionises at the sum of what each does.

        Parameters
        ----------
        alignment : array_like
            :math:`P_0`, in [0, 1], a scalar or an array broadcast against the field.

        Returns
        -------
        tuple of numpy.ndarray
            ``(W, L)``, 1/s and W per ion.

        Raises
        ------
        ArgumentError
            If a probability is outside [0, 1].
        """
        p0 = np.asarray(alignment, dtype=float)
        if np.any((p0 < 0) | (p0 > 1)) or np.any(np.isnan(p0)):
            msg = "the alignment P0 is a probability in [0, 1]"
            raise ArgumentError(msg)
        rate = p0 * self.rate[0] + (1 - p0) * self.rate[1]
        loss = p0 * self.energy_loss[0] + (1 - p0) * self.energy_loss[1]
        return np.asarray(rate), np.asarray(loss)


@dataclass(frozen=True)
class AlignmentRange:
    r"""The rate and the drain of Ne+ or Ar+ at the extremes of its hole's alignment.

    Returned by :meth:`AlignedIonisationRateModel.alignment_range`. Neither range
    includes the model's ``uncertainty_factor`` (OEP 11, section 6).

    Attributes
    ----------
    free_motion : tuple of tuple of numpy.ndarray
        ``((W, L) at P0 = a, (W, L) at P0 = (4 - 3a)/9)``: the ions as made and half
        a spin-orbit period later, the extremes of the free motion of equation (9).
        A bound only while few ions have been ionised again (``history_limit``).
    any_state : tuple of tuple of numpy.ndarray
        ``((W, L) at P0 = 1, (W, L) at P0 = 0)``: a bound within the model for every
        state of the hole.
    share : float
        :math:`a`.
    """

    free_motion: tuple[tuple[np.ndarray, np.ndarray], tuple[np.ndarray, np.ndarray]]
    any_state: tuple[tuple[np.ndarray, np.ndarray], tuple[np.ndarray, np.ndarray]]
    share: float


def _mixed_channels(
    orientations: tuple[tuple[Channel, ...], tuple[Channel, ...]], alignment: float
) -> tuple[Channel, ...]:
    """Return the channels of a mixture of the two orientations, weighted by P0.

    Parameters
    ----------
    orientations : tuple of tuple of Channel
        The channels of the hole along and across the field, each summing to one.
    alignment : float
        :math:`P_0`.

    Returns
    -------
    tuple of Channel
        Those along, with their weights times :math:`P_0`, then those across, times
        :math:`1 - P_0`: the coefficients of OEP 11's equation (7) over five.
    """
    return tuple(
        replace(c, label=f"hole {label}: {c.label}", weight=share * c.weight)
        for label, share, channels in zip(
            _ORIENTATIONS, (alignment, 1 - alignment), orientations, strict=True
        )
        for c in channels
    )


@dataclass(frozen=True)
class AlignedIonisationRateModel(IonisationRateModel):
    r"""The rate of Ne+ or Ar+, the mixture of the two orientations of its hole.

    OEP 11, sections 4.4 and 6. The ion's hole lies along the field with probability
    :attr:`alignment`, :math:`P_0`. Each orientation is a rate model of its own
    (:attr:`orientation_models`), whose channels are the sublevels removed and the
    terms of the next ion that equation (7) gives, with the weights of (7) over five,
    and whose rate is normalised as any model's is. Every rate of this model is the
    mixture (10) of the two: ``instantaneous_rate``, ``cycle_averaged_rate``,
    ``channel_rates`` and :meth:`energy_loss_rate` are
    ``alignment_components(E).mix(P0)``, and ``energy_per_event`` is :math:`L/W`
    of the mixture (the methods of :class:`IonisationRateModel`). Its ``channels``
    are those of the two orientations, weighted by :math:`P_0` and :math:`1 - P_0`.

    Attributes
    ----------
    alignment : float
        :math:`P_0`, as given or as the name resolved (:data:`ALIGNMENT_NAMES
        <optmat.gas.ions.ALIGNMENT_NAMES>`).
    share : float
        :math:`a`, the share made along the field, from which the named alignments
        are resolved.
    orientations : tuple of tuple of Channel
        The channels of the hole along the field and across it; the weights of each
        sum to 1.

    Examples
    --------
    >>> argon_ion = ionisation_rate_model("Ar+", 800e-9)
    >>> round(argon_ion.alignment, 4), argon_ion.charge, argon_ion.status
    (0.5389, 2, 'provisional')
    >>> components = argon_ion.alignment_components(1.0e11)
    >>> ratio = components.rate[1] / components.rate[0]  # across over along
    >>> f"{float(ratio):.1f}"
    '3.7'
    """

    alignment: float = 1 / 3
    share: float = 0.95
    orientations: tuple[tuple[Channel, ...], tuple[Channel, ...]] = ((), ())

    EVALUATION_VERSION: ClassVar[int] = 1
    INPUTS: ClassVar[tuple[str, ...]] = (
        "alignment",
        *(name for name in IonisationRateModel.INPUTS if name != "channels"),
    )
    DERIVED: ClassVar[tuple[str, ...]] = ("channels", "orientations")

    def __post_init__(self) -> None:
        """Check the settings, and that the channels are the orientations' mixture.

        Raises
        ------
        ValueError
            As :class:`IonisationRateModel`'s checks do; if the alignment or the share
            is outside [0, 1], an orientation's weights do not sum to one, or the
            channels are not the orientations' mixed at the alignment.

        Warns
        -----
        ModelRangeWarning
            As :class:`IonisationRateModel`.
        """
        for name, value in (("alignment", self.alignment), ("share", self.share)):
            if not 0 <= value <= 1:
                msg = f"the {name} is in [0, 1], not {value!r}"
                raise ValueError(msg)
        for channels in self.orientations:
            if not math.isclose(sum(c.weight for c in channels), 1.0, abs_tol=1e-12):
                msg = "the weights of each orientation's channels must sum to 1"
                raise ValueError(msg)
        if tuple(self.channels) != _mixed_channels(self.orientations, self.alignment):
            msg = "the channels must be the orientations' mixed at the alignment"
            raise ValueError(msg)
        super().__post_init__()

    @classmethod
    def from_orientations(
        cls,
        orientations: tuple[tuple[Channel, ...], tuple[Channel, ...]],
        alignment: float,
        share: float,
        **fields: Any,
    ) -> "AlignedIonisationRateModel":
        """Return the model of two orientations mixed at an alignment.

        Parameters
        ----------
        orientations : tuple of tuple of Channel
            The channels of the hole along and across the field.
        alignment : float
            :math:`P_0`.
        share : float
            :math:`a`.
        **fields
            The other fields of :class:`IonisationRateModel`.

        Returns
        -------
        AlignedIonisationRateModel
            The model.
        """
        return cls(
            channels=_mixed_channels(orientations, alignment),
            alignment=alignment,
            share=share,
            orientations=orientations,
            **fields,
        )

    def with_alignment(
        self, alignment: float | str, share: float | None = None
    ) -> "AlignedIonisationRateModel":
        """Return the same model at another alignment, its status kept.

        Parameters
        ----------
        alignment : float or str
            :math:`P_0`, or a name of :data:`ALIGNMENT_NAMES
            <optmat.gas.ions.ALIGNMENT_NAMES>`.
        share : float or None, optional
            :math:`a`; the model's own when None.

        Returns
        -------
        AlignedIonisationRateModel
            The model at that alignment.

        Raises
        ------
        ArgumentError
            If the alignment or the share is not one.
        """
        from optmat.gas.ions import alignment_probability  # noqa: PLC0415

        a = self.share if share is None else share
        p0 = alignment_probability(alignment, a)
        return replace(
            self,
            alignment=p0,
            share=a,
            channels=_mixed_channels(self.orientations, p0),
        )

    @functools.cached_property
    def orientation_models(self) -> tuple[IonisationRateModel, IonisationRateModel]:
        """The rate models of the hole along the field and across it.

        Each has the channels of one bracket of OEP 11's equation (7), and the
        parameters of this model; their range warnings are this model's.

        Returns
        -------
        tuple of IonisationRateModel
            ``(along, across)``.
        """
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ModelRangeWarning)
            return tuple(  # pyright: ignore[reportReturnType] - two orientations
                IonisationRateModel(
                    gas=self.gas,
                    wavelength=self.wavelength,
                    model=f"{self.model} (hole {label})",
                    channels=channels,
                    orbital_l=self.orbital_l,
                    structure=self.structure,
                    structure_coefficient=self.structure_coefficient,
                    electrons=self.electrons,
                    coulomb=self.coulomb,
                    static_correction=self.static_correction,
                    static_constants=self.static_constants,
                    channel_sum=self.channel_sum,
                    averaging=self.averaging,
                    uncertainty_factor=self.uncertainty_factor,
                    sources=self.sources,
                    reasons=self.reasons,
                    charge=self.charge,
                    status=self.status,
                    status_reason=self.status_reason,
                )
                for label, channels in zip(
                    _ORIENTATIONS, self.orientations, strict=True
                )
            )

    def _log_mixed(self, log_along: np.ndarray, log_across: np.ndarray) -> np.ndarray:
        """Return the logarithm of the mixture of two logarithms of rates.

        Parameters
        ----------
        log_along, log_across : numpy.ndarray
            The logarithms of the two orientations' rates, broadcast together.

        Returns
        -------
        numpy.ndarray
            ``log(P0 exp(log_along) + (1 - P0) exp(log_across))``.
        """
        return np.logaddexp(
            _log_share(self.alignment) + log_along,
            _log_share(1 - self.alignment) + log_across,
        )

    def _log_rate_au(
        self, field_au: Float[np.ndarray, " n"], *, cycle_averaged: bool
    ) -> Float[np.ndarray, " n"]:
        """Return the logarithm of the mixture of the two orientations' rates.

        Parameters
        ----------
        field_au : numpy.ndarray
            Field, atomic units, shape ``(n,)``, > 0.
        cycle_averaged : bool
            The rate against the amplitude, or the instantaneous rate.

        Returns
        -------
        numpy.ndarray
            The logarithm of the rate, atomic units.
        """
        along, across = self.orientation_models
        return self._log_mixed(
            along._log_rate_au(field_au, cycle_averaged=cycle_averaged),
            across._log_rate_au(field_au, cycle_averaged=cycle_averaged),
        )

    def _log_channel_rates_au(
        self, field_au: Float[np.ndarray, " n"]
    ) -> Float[np.ndarray, " c n"]:
        r"""Return the logarithms of the instantaneous channel rates of the mixture.

        Parameters
        ----------
        field_au : numpy.ndarray
            Field, atomic units, shape ``(n,)``, > 0.

        Returns
        -------
        numpy.ndarray
            Those of the hole along the field plus :math:`\\log P_0`, then those
            across plus :math:`\\log(1 - P_0)`, shape ``(channels, n)``.
        """
        along, across = self.orientation_models
        return np.concatenate(
            [
                _log_share(self.alignment) + along._log_channel_rates_au(field_au),
                _log_share(1 - self.alignment) + across._log_channel_rates_au(field_au),
            ]
        )

    def _log_event_weights(
        self, field_au: Float[np.ndarray, " n"]
    ) -> Float[np.ndarray, " c n"]:
        """Return the logarithms of the channels' shares of the events, unnormalised.

        The instantaneous channel rates of the mixture: :math:`L/W` is formed after
        the mixing (OEP 11, section 4.4).

        Parameters
        ----------
        field_au : numpy.ndarray
            Field, atomic units, shape ``(n,)``, > 0.

        Returns
        -------
        numpy.ndarray
            Shape ``(channels, n)``.
        """
        return self._log_channel_rates_au(field_au)

    def energy_loss_rate(
        self, field_strength: ArrayLike, cycle_averaged: bool = False
    ) -> Float[np.ndarray, " *shape"]:
        r"""Return the energy drained, the mixture of the two orientations' drains.

        Each channel's energy is counted from the ion's ²P₃/₂ ground level, whatever
        level of its fine structure the ion is in; with the first stage's ²P₁/₂
        channel, which charges :math:`I_p + \Delta`, two stages over-count up to
        :math:`\Delta/3` per doubly ionised atom (see :func:`ionisation_ladder`).

        Parameters
        ----------
        field_strength : array_like
            The field, V/m, or with ``cycle_averaged`` its amplitude.
        cycle_averaged : bool, optional
            As :meth:`IonisationRateModel.energy_loss_rate`.

        Returns
        -------
        numpy.ndarray
            W per ion, the shape of the field; 0 at zero field.

        Warns
        -----
        ModelRangeWarning
            If a field exceeds :attr:`~IonisationRateModel.maximum_field`.
        """
        held = self._held(
            np.asarray(np.abs(np.asarray(field_strength, dtype=float))), stacklevel=3
        )
        along, across = self.orientation_models
        return np.asarray(
            self.alignment * along.energy_loss_rate(held, cycle_averaged)
            + (1 - self.alignment) * across.energy_loss_rate(held, cycle_averaged)
        )

    def alignment_components(
        self, field_strength: ArrayLike, cycle_averaged: bool = False
    ) -> AlignmentComponents:
        r"""Return the rate, the drain and the channel rates of each orientation.

        A code that follows the motion of the hole asks for them once and combines
        them with its own :math:`P_0(t)` by :meth:`AlignmentComponents.mix`, or uses
        them as the rates of :class:`~optmat.gas.ions.HoleMotion`.

        Parameters
        ----------
        field_strength : array_like
            The instantaneous field, V/m, or with ``cycle_averaged`` the amplitude;
            its sign is ignored.
        cycle_averaged : bool, optional
            False (the default) or True, as for :meth:`energy_loss_rate`.

        Returns
        -------
        AlignmentComponents
            The two orientations' values.

        Warns
        -----
        ModelRangeWarning
            If a field exceeds :attr:`~IonisationRateModel.maximum_field`.

        Examples
        --------
        >>> argon_ion = ionisation_rate_model("Ar+", 800e-9)
        >>> components = argon_ion.alignment_components([5e10, 1e11])
        >>> components.labels, components.rate.shape
        (('along', 'across'), (2, 2))
        """
        held = self._held(
            np.asarray(np.abs(np.asarray(field_strength, dtype=float))), stacklevel=3
        )
        models = self.orientation_models
        if cycle_averaged:
            rates = [m.cycle_averaged_rate(held) for m in models]
            channel_rates = [m._cycle_channel_rates(held) for m in models]
        else:
            rates = [m.instantaneous_rate(held) for m in models]
            channel_rates = [m.channel_rates(held) for m in models]
        # Each drain from its channel rates, as energy_loss_rate forms it.
        losses = [
            np.tensordot(_channel_energies(m), r, axes=1)
            for m, r in zip(models, channel_rates, strict=True)
        ]
        return AlignmentComponents(
            labels=_ORIENTATIONS,
            rate=np.stack(rates),
            energy_loss=np.stack(losses),
            channel_rates=(channel_rates[0], channel_rates[1]),
            channels=self.orientations,
            cycle_averaged=cycle_averaged,
        )

    def alignment_range(
        self, field_strength: ArrayLike, cycle_averaged: bool = False
    ) -> AlignmentRange:
        r"""Return the rate and the drain at the extremes of the alignment.

        Parameters
        ----------
        field_strength : array_like
            The instantaneous field, V/m, or with ``cycle_averaged`` the amplitude.
        cycle_averaged : bool, optional
            As for :meth:`alignment_components`.

        Returns
        -------
        AlignmentRange
            :math:`(W, L)` over the free motion, :math:`P_0 = a` and :math:`(4 -
            3a)/9`, and for any state, :math:`P_0 = 1` and 0.

        Warns
        -----
        ModelRangeWarning
            If a field exceeds :attr:`~IonisationRateModel.maximum_field`.

        Examples
        --------
        >>> argon_ion = ionisation_rate_model("Ar+", 800e-9)
        >>> span = argon_ion.alignment_range(1e11)
        >>> (made, _), (later, _) = span.free_motion
        >>> f"{float(later / made):.1f}"
        '3.0'
        """
        components = self.alignment_components(field_strength, cycle_averaged)
        a = self.share
        return AlignmentRange(
            free_motion=(components.mix(a), components.mix((4 - 3 * a) / 9)),
            any_state=(components.mix(1.0), components.mix(0.0)),
            share=a,
        )

    def _override(self, changes: Mapping[str, Any]) -> "AlignedIonisationRateModel":
        """Return the model with some inputs changed.

        Parameters
        ----------
        changes : Mapping
            Inputs to new values; ``ionization_energy`` moves every channel of both
            orientations, ``alignment`` is a probability or a name.

        Returns
        -------
        AlignedIonisationRateModel
            The rebuilt model.
        """
        from optmat.gas.ions import alignment_probability  # noqa: PLC0415

        given = dict(changes)
        alignment = alignment_probability(
            given.pop("alignment", self.alignment), self.share
        )
        along, across = self.orientations
        if "ionization_energy" in given:
            lowest = float(given.pop("ionization_energy"))
            shift = lowest - min(c.ionization_energy for c in self.channels)
            along, across = (
                tuple(
                    replace(c, ionization_energy=c.ionization_energy + shift)
                    for c in channels
                )
                for channels in (along, across)
            )
        fields = {
            f.name: getattr(self, f.name)
            for f in dataclasses.fields(IonisationRateModel)
            if f.init and f.name not in {"channels", "status", "status_reason"}
        } | given
        return type(self).from_orientations(
            (along, across), alignment, self.share, **fields
        )


def _log_share(share: float) -> float:
    """Return the logarithm of a probability, minus infinity at zero.

    Parameters
    ----------
    share : float
        A probability.

    Returns
    -------
    float
        ``log(share)``.
    """
    return math.log(share) if share > 0 else -math.inf


def _term_energies(ion: str, terms: str) -> list[tuple[str, float, str]]:
    """Return the terms of the next ion, with their energies above the ion's ground.

    Parameters
    ----------
    ion : str
        ``"Ne+"`` or ``"Ar+"``.
    terms : str
        ``"by-term"``: the lowest level of each term of the final ion, from its
        stage record; ``"ground"``: every term at the ground term's energy.

    Returns
    -------
    list of tuple
        ``(term, energy above the final ion's ground level in J, source)``.

    Raises
    ------
    DataError
        If ``terms`` is not one of the two.
    """
    from optmat.gas.ions import ionisation_stage  # noqa: PLC0415

    if terms not in {"by-term", "ground"}:
        msg = f"terms = {terms!r} is 'by-term' or 'ground'"
        raise DataError(msg)
    stage = ionisation_stage(ion.removesuffix("+"), 2)
    lowest: dict[str, tuple[float, str]] = {}
    for level in stage.terms:
        if level.term not in lowest or level.energy < lowest[level.term][0]:
            lowest[level.term] = (level.energy, level.source)
    ground_source = lowest["3P"][1]
    return [
        (
            term,
            energy if terms == "by-term" else 0.0,
            ground_source
            if terms == "ground" or source == ground_source
            else f"{ground_source} + {source}",
        )
        for term, (energy, source) in ((t, lowest[t]) for t in ("3P", "1D", "1S"))
    ]


def _orientation_channels(
    ion: str, energy: float, terms: str
) -> tuple[tuple[Channel, ...], tuple[Channel, ...]]:
    """Return the channels of the hole along and across the field.

    The coefficients of OEP 11's equation (7), computed from the Clebsch-Gordan
    coefficients by :func:`optmat.gas.ions.p_hole_channels`, over five.

    Parameters
    ----------
    ion : str
        ``"Ne+"`` or ``"Ar+"``.
    energy : float
        The ionisation energy of the stage, to the final ion's lowest level, J.
    terms : str
        ``"by-term"`` or ``"ground"`` (:func:`_term_energies`).

    Returns
    -------
    tuple of tuple of Channel
        ``(along, across)``, each ordered by term and then by :math:`|m|`.
    """
    from optmat.gas.ions import p_hole_channels  # noqa: PLC0415

    levels = _term_energies(ion, terms)
    orientations = []
    for hole in (0, 1):
        coefficients = p_hole_channels(hole)
        orientations.append(
            tuple(
                Channel(
                    label=f"{term}, |m| = {m}",
                    ionization_energy=energy + above,
                    weight=coefficients[m, term] / 5,
                    source=source,
                    m=m,
                )
                for term, above, source in levels
                for m in (0, 1)
                if (m, term) in coefficients
            )
        )
    return orientations[0], orientations[1]


def _build_aligned_ion(
    ion: str,
    name: str,
    entry: Mapping[str, Any],
    by_key: Mapping[str, Dataset],
    where: str,
) -> AlignedIonisationRateModel:
    """Build the model of Ne+ or Ar+ from its entry (form ``term-channels``).

    Parameters
    ----------
    ion : str
        ``"Ne+"`` or ``"Ar+"``.
    name : str
        The model's name.
    entry : mapping
        The model's table.
    by_key : mapping of str to Dataset
        The curated datasets.
    where : str
        The entry, for messages.

    Returns
    -------
    AlignedIonisationRateModel
        The model at 800 nm and the averaged alignment, its status not yet set.

    Raises
    ------
    DataError
        If a dataset is not what the entry says.
    """
    from optmat.gas.ions import (  # noqa: PLC0415
        DEFAULT_SHARE,
        alignment_probability,
        computed_structure_coefficient,
    )

    charge = int(entry["charge"])
    energy_key = str(entry["ionization_energy"])
    energy = _ion_energy(by_key, ion, energy_key)
    correction = str(entry["static_correction"])
    constants_key = str(entry["static_constants"])
    constants_set = by_key.get(constants_key)
    if constants_set is None:
        msg = f"{where}: unknown dataset {constants_key!r}"
        raise DataError(msg)
    constants = tuple(float(v) for v in constants_set.scaled_values())
    coefficient = computed_structure_coefficient(ion)
    orientations = _orientation_channels(ion, energy, str(entry["terms"]))
    eta = float(entry["eta"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ModelRangeWarning)
        return AlignedIonisationRateModel.from_orientations(
            orientations,
            alignment_probability("averaged", DEFAULT_SHARE),
            DEFAULT_SHARE,
            gas=ion,
            wavelength=800e-9,
            model=name,
            orbital_l=1,
            structure="tong_2002",
            structure_coefficient=coefficient.value,
            # The five electrons of the shell, each with its own sublevel and term,
            # times eta (OEP 11, Q4).
            electrons=5 * eta,
            coulomb=str(entry["coulomb"]),
            static_correction=correction,
            static_constants=constants,
            channel_sum=str(entry.get("channel_sum", "integral")),
            averaging=str(entry.get("averaging", "consistent")),
            uncertainty_factor=float(entry.get("uncertainty_factor", math.nan)),
            sources={
                "ionization_energy": energy_key,
                "static_correction": constants_key,
                "structure_coefficient": coefficient.source,
                "electrons": where,
                "channel_weights": (
                    "OEP 11 equation (7), from the Clebsch-Gordan coefficients "
                    "(optmat.gas.ions.p_hole_channels)"
                ),
            },
            reasons=_text(entry, "reasons"),
            charge=charge,
        )


def _species_alignment(
    species: Gas | str, alignment: float | str | None, share: float | None
) -> None:
    """Refuse an alignment or a share for a species whose rate does not depend on it.

    Parameters
    ----------
    species : Gas or str
        The species.
    alignment : float, str or None
        As given.
    share : float or None
        As given.

    Raises
    ------
    ArgumentError
        If either is given.
    """
    if alignment is not None or share is not None:
        msg = (
            f"the rate of {species} does not depend on the alignment of a hole: "
            "alignment and share apply to Ne+ and Ar+ (OEP 11, section 6)"
        )
        raise ArgumentError(msg)


def ionisation_ladder(
    gas: Gas | str,
    wavelength: float,
    stages: int = 2,
    alignment: float | str | None = None,
    share: float | None = None,
    allow_untested: bool = False,
) -> tuple[IonisationRateModel, ...]:
    r"""Return the rate models of the successive stages of a gas, the first first.

    The first element is :func:`ionisation_rate_model` of the neutral, to the last
    bit (OEP 11, V8); the second is that of its first ion, Ne+ or Ar+ at the given
    alignment, or He+. The third to the sixth, for neon and argon, are the untested
    models ``tunnelling`` of ``Ne+2`` to ``Ne+5`` and ``Ar+2`` to ``Ar+5``, each ion
    in its ground term with statistical sublevels; the ladder includes them only with
    ``allow_untested=True`` (OEP 11, Q13) and refuses them otherwise.

    Parameters
    ----------
    gas : Gas or str
        He, Ne or Ar.
    wavelength : float
        Vacuum wavelength, m; ``math.inf`` for a static field.
    stages : int, optional
        How many stages: 1 or 2 (the default) for helium, 1 to 6 for neon and argon.
    alignment : float, str or None, optional
        The alignment of the second stage of neon and argon (``"averaged"`` when
        None); refused for helium. The later stages take none.
    share : float or None, optional
        The share made along the field, for the second stage of neon and argon.
    allow_untested : bool, optional
        Whether to include the stages after the second, whose rates are untested;
        False by default.

    Returns
    -------
    tuple of IonisationRateModel
        One model per stage.

    Raises
    ------
    ArgumentError
        If ``stages`` is not a positive integer, or an alignment is given for helium.
    UnavailableModelError
        For more stages than the gas has in optmat, for a stage after the second
        without ``allow_untested``, or for a gas without ions in optmat.

    Warns
    -----
    ModelRangeWarning
        As each stage's model does.

    Notes
    -----
    Each stage counts its energies from the ground level of the species it ionises.
    The first stage of neon and argon charges :math:`I_p + \Delta` for the ion it
    leaves in ²P₁/₂, but the second stage counts from the ion's ²P₃/₂ level whatever
    level the ion is in. Over the two stages an atom whose ion was made in ²P₁/₂ is
    therefore charged :math:`\Delta` too much. That is about a third of the ions (the
    ²P₁/₂ channel's share of the first stage's events, 0.29 for argon at
    3e10 V/m and 800 nm), so at most :math:`\Delta/3` per doubly ionised atom:
    0.059 eV for argon and 0.032 eV for neon.

    The ladder carries the charge and nothing else (OEP 11, section 4.6): the terms in
    which a stage leaves the next ion are its channels, but the next stage starts
    from the ground term whatever they are (Q11; what that costs is the manual's V16).

    Examples
    --------
    >>> ladder = ionisation_ladder("Ar", 800e-9)
    >>> [model.gas for model in ladder]
    [<Gas.Ar: 'Ar'>, 'Ar+']
    >>> ladder = ionisation_ladder("Ar", 800e-9, stages=6, allow_untested=True)
    >>> [model.gas for model in ladder[2:]], {model.status for model in ladder[2:]}
    (['Ar+2', 'Ar+3', 'Ar+4', 'Ar+5'], {'untested'})
    """
    if isinstance(stages, bool) or not isinstance(stages, int) or stages < 1:
        msg = f"stages is a positive integer, not {stages!r}"
        raise ArgumentError(msg)
    species = as_gas(gas)
    names = charge_states(species)
    if stages >= len(names):
        msg = (
            f"optmat gives stages 1 to {len(names) - 1} of {species.value}, "
            f"not {stages}"
        )
        raise UnavailableModelError(msg)
    if stages > 2 and not allow_untested:  # the stages with a default model
        msg = (
            f"the {_stage_span(stages, species.value)} untested (OEP 11, Q13): "
            "pass allow_untested=True to include them"
        )
        raise UnavailableModelError(msg)
    ladder: list[IonisationRateModel] = [ionisation_rate_model(species, wavelength)]
    if stages >= 2:  # the second stage, the one with an alignment
        model = ionisation_rate_model(
            names[1], wavelength, alignment=alignment, share=share
        )
        ladder.append(model)
    ladder.extend(
        ionisation_rate_model(ion, wavelength, model=HIGHER_STAGE_MODEL)
        for ion in names[2:stages]
    )
    return tuple(ladder)


# ------------------------------------------------------------------------------------
# The stages after the second: the ion in one term, with statistical sublevels (OEP 11,
# phase 4; sections 4.5 and 6)
# ------------------------------------------------------------------------------------

_STATISTICAL: Final = "statistical-terms"
"""The form of ``ionisation_rates.toml`` of the ions of the stages after the second."""

HIGHER_STAGE_MODEL: Final = "tunnelling"
"""The name of the one rate model of ``Ne+2`` to ``Ne+5`` and ``Ar+2`` to ``Ar+5``.

The tunnelling formula alone, untested (OEP 11, section 4.5, Q13).
"""


_COULOMB_FACTORS: Final[dict[str, CoulombFactor]] = {
    "static": "static",
    "ilkov": "ilkov",
    "popruzhenko": "popruzhenko",
    "frequency": "frequency",
}
_CHANNEL_SUMS: Final[dict[str, ChannelSum]] = {"integral": "integral", "sum": "sum"}
_AVERAGINGS: Final[dict[str, Averaging]] = {
    "consistent": "consistent",
    "tunnelling": "tunnelling",
}
_DEFAULT_OPTIONS: Final = {"channel_sum": "integral", "averaging": "consistent"}


def _option[T: str](
    entry: Mapping[str, Any], key: str, options: Mapping[str, T], where: str
) -> T:
    """Return an entry's choice of a named option, checked against the options.

    Parameters
    ----------
    entry : mapping
        The model's table.
    key : str
        The option's key; ``channel_sum`` and ``averaging`` have defaults.
    options : mapping of str to str
        The values allowed, each to itself as its literal type.
    where : str
        The entry, for messages.

    Returns
    -------
    str
        The value.

    Raises
    ------
    DataError
        If the value is not one of the options.
    """
    value = entry.get(key, _DEFAULT_OPTIONS.get(key))
    if not isinstance(value, str) or value not in options:
        msg = f"{where}: {key} = {value!r} is not one of {sorted(options)}"
        raise DataError(msg)
    return options[value]


def _stage_span(stages: int, gas: str) -> str:
    """Return the later stages of a gas up to ``stages`` in words, with their verb.

    Parameters
    ----------
    stages : int
        The last stage asked for, 3 or more.
    gas : str
        The gas.

    Returns
    -------
    str
        ``"rate of stage 3 of Ar is"`` or ``"rates of stages 3 to 5 of Ar are"``.
    """
    if stages == 3:
        return f"rate of stage 3 of {gas} is"
    return f"rates of stages 3 to {stages} of {gas} are"


def _why_no_rate(ion: str) -> str:
    """Return why an ion has no ionisation rate in optmat.

    Parameters
    ----------
    ion : str
        An ion without a rate model.

    Returns
    -------
    str
        For the last ion of neon or argon, that its next electron is an s electron,
        outside the form of the later stages; otherwise, which ions have rates.
    """
    parent, _, charge = ion.partition("+")
    if parent in {"Ne", "Ar"} and charge == "6":
        configuration = ionisation_stage(parent, 6).terms[0].configuration
        return (
            f"its next electron is an s electron ({configuration}), outside the p "
            "shell that the later stages' model describes (OEP 11, section 4.5)"
        )
    return (
        "optmat gives the rates of the stages of helium (He and He+) and of the "
        "first six of neon and argon (OEP 11)"
    )


def _bare(term: str) -> str:
    """Return an LS term without NIST's mark of odd parity (``2D*`` to ``2D``).

    Parameters
    ----------
    term : str
        NIST's term.

    Returns
    -------
    str
        The term.
    """
    return term.removesuffix("*")


def _lowest_levels(levels: tuple[Any, ...]) -> dict[str, tuple[float, str]]:
    """Return the lowest level of each term of a configuration, with its source.

    Parameters
    ----------
    levels : tuple of optmat.gas.ions.IonLevel
        The levels of an ion's ground configuration.

    Returns
    -------
    dict of str to (float, str)
        Each term, without its parity mark, to its lowest level's energy above the
        ion's ground level, J, and that level's dataset.
    """
    lowest: dict[str, tuple[float, str]] = {}
    for level in levels:
        term = _bare(level.term)
        if term not in lowest or level.energy < lowest[term][0]:
            lowest[term] = (level.energy, level.source)
    return lowest


def _p_electrons(configuration: str, where: str) -> int:
    """Return the p electrons of an ion's outer shell from its ground configuration.

    Parameters
    ----------
    configuration : str
        NIST's configuration of the ion's ground level, ``3p4`` or ``2s2.2p2``.
    where : str
        The entry, for messages.

    Returns
    -------
    int
        The occupation of the last subshell, which is a p shell.

    Raises
    ------
    DataError
        If the outer subshell is not a p shell.
    """
    outer = configuration.rsplit(".", maxsplit=1)[-1]
    n, letter, count = outer[0], outer[1:2], outer[2:]
    if not n.isdigit() or letter != "p":
        msg = f"{where}: the ion's outer shell, {outer!r}, is not a p shell"
        raise DataError(msg)
    return int(count or 1)


_HARTREE_SOURCE: Final = (
    "optmat.gas.ionisation.hartree_coefficient_squared, l* = n* - 1"
)
"""The source of Hartree's coefficient, as the later stages' models name it."""


def _statistical_structure(
    entry: Mapping[str, Any], stage: IonisationStage, where: str
) -> tuple[Structure, float | None, str]:
    r"""Return a later stage's choice of structure coefficient.

    ``structure = "hartree"`` (neon): Hartree's formula with :math:`l^* = n^* - 1` at
    each channel's energy. ``structure = "hartree_scaled"`` (argon) with
    ``structure_coefficient``, a dataset key: the coefficient the stage record takes
    from that dataset (Mironov et al.'s Hartree-Fock value, in ADK's normalisation) at
    the stage's energy, carried to the other channels with Hartree's dependence on the
    energy, so the model stores its ratio to Hartree's formula there (OEP 11, Part II;
    TC-1200).

    Parameters
    ----------
    entry : mapping
        The model's table.
    stage : IonisationStage
        The stage that ionises the ion.
    where : str
        The entry, for messages.

    Returns
    -------
    tuple of (str, float or None, str)
        The structure, the ratio (None for ``hartree``) and the source.

    Raises
    ------
    DataError
        If the structure is neither, or the dataset is not the stage record's.
    """
    structure = entry.get("structure")
    if structure == "hartree":
        return "hartree", None, _HARTREE_SOURCE
    if structure != "hartree_scaled":
        msg = (
            f"{where}: structure = {structure!r} is not one of the later stages' "
            "('hartree', 'hartree_scaled')"
        )
        raise DataError(msg)
    key = str(entry.get("structure_coefficient"))
    coefficient = stage.structure_coefficient
    if (
        key != stage.sources["structure_coefficient"]
        or coefficient is None
        or coefficient.normalisation != "adk"
    ):
        msg = f"{where}: {key} is not the structure coefficient of the stage's record"
        raise DataError(msg)
    n_star = stage.n_star
    ratio = coefficient.value / math.sqrt(
        hartree_coefficient_squared(n_star, n_star - 1)
    )
    source = (
        f"{key} (x 2, ADK's normalisation, at {stage.ionization_energy_ev:.4f} eV), "
        "with the dependence on each channel's energy of "
        f"{_HARTREE_SOURCE}"
    )
    return "hartree_scaled", ratio, source


def _build_statistical_ion(
    ion: str,
    name: str,
    entry: Mapping[str, Any],
    by_key: Mapping[str, Dataset],
    where: str,
    initial_term: str | None,
) -> IonisationRateModel:
    r"""Build the model of an ion of a later stage (form ``statistical-terms``).

    The ion has :math:`n` electrons in its outer p shell and is in one LS term with
    statistical sublevels, its ground term unless another is named. Its channels are
    the sublevel removed and the term of the next ion left, with the coefficients of
    :func:`optmat.gas.ions.p_shell_channels` over :math:`n`, at the lowest level of
    each term; :math:`N_\text{eff} = n\eta`; the structure coefficient is Hartree's
    formula with :math:`l^* = n^* - 1` at each channel's energy (OEP 11, section 4.5).

    Parameters
    ----------
    ion : str
        ``"Ne+2"`` to ``"Ne+5"``, ``"Ar+2"`` to ``"Ar+5"``.
    name : str
        The model's name.
    entry : mapping
        The model's table.
    by_key : mapping of str to Dataset
        The curated datasets.
    where : str
        The entry, for messages.
    initial_term : str or None
        The ion's term; the ground term when None.

    Returns
    -------
    IonisationRateModel
        The model at 800 nm, its status not yet set.

    Raises
    ------
    DataError
        If the entry's charge is not the ion's, its energy is not the stage's, or the
        ion's ground configuration is not what the parentage assumes.
    ArgumentError
        If the initial term is not a term of the ion's ground configuration.
    """
    parent, _, _ = ion.partition("+")
    charge = int(entry["charge"])
    stage = ionisation_stage(parent, charge)
    if stage.initial != ion:
        msg = f"{where}: charge {charge} is not the stage that ionises {ion}"
        raise DataError(msg)
    energy_key = str(entry["ionization_energy"])
    if energy_key != stage.sources["ionization_energy"]:
        msg = f"{where}: {energy_key} is not the energy of the stage's record"
        raise DataError(msg)
    energy = _ion_energy(by_key, ion, energy_key)
    initial_levels = ionisation_stage(parent, charge - 1).terms
    electrons = _p_electrons(initial_levels[0].configuration, where)
    ground = p_shell_ground_term(electrons)
    if _bare(initial_levels[0].term) != ground:
        msg = f"{where}: the ion's ground level is not in {ground}, p{electrons}'s"
        raise DataError(msg)
    term = ground if initial_term is None else initial_term
    initial = _lowest_levels(initial_levels)
    if term not in initial:
        msg = (
            f"{term!r} is not a term of the ground configuration of {ion}: "
            f"{sorted(initial)}"
        )
        raise ArgumentError(msg)
    final = _lowest_levels(stage.terms)
    above, above_source = initial[term]
    suffix = "" if term == ground else f" (from {term})"
    channels: list[Channel] = []
    for (m, left), coefficient in sorted(
        p_shell_channels(electrons, term).items(),
        key=lambda item: (final[item[0][1]][0], item[0][0]),
    ):
        level, level_source = final[left]
        source = energy_key + (f" + {level_source}" if level else "")
        source += f" - {above_source}" if above else ""
        channels.append(
            Channel(
                label=f"{left}, |m| = {m}{suffix}",
                ionization_energy=energy + level - above,
                weight=coefficient / electrons,
                source=source,
                m=m,
            )
        )
    structure, coefficient, coefficient_source = _statistical_structure(
        entry, stage, where
    )
    eta = float(entry["eta"])
    reasons = _text(entry, "reasons")
    reasons["initial_term"] = (
        f"The ion in {term}, with its sublevels statistically populated: "
        + (
            "its ground term, the default. The term in which the previous stage left "
            "the ion is not carried (OEP 11, section 4.6, Q11)."
            if term == ground
            else f"{term} lies {above / E_CHARGE:.4f} eV above the ground level, so "
            "each channel's energy is that much less (OEP 11, Q11)."
        )
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ModelRangeWarning)
        return IonisationRateModel.from_parameters(
            ion,
            800e-9,
            model=name,
            channels=tuple(channels),
            ionization_energy=min(c.ionization_energy for c in channels),
            orbital_l=1,
            structure=structure,
            structure_coefficient=coefficient,
            electrons=electrons * eta,
            coulomb=_option(entry, "coulomb", _COULOMB_FACTORS, where),
            static_correction="tong-lin",
            static_constants=(float(entry["tong_lin_alpha"]),),
            channel_sum=_option(entry, "channel_sum", _CHANNEL_SUMS, where),
            averaging=_option(entry, "averaging", _AVERAGINGS, where),
            uncertainty_factor=float(entry.get("uncertainty_factor", math.nan)),
            sources={
                "ionization_energy": energy_key,
                "static_correction": f"{where}, tong_2005 (p. 2596)",
                "structure_coefficient": coefficient_source,
                "electrons": where,
                "channel_weights": (
                    "the parentage of the p shell, computed from Slater determinants "
                    "(optmat.gas.ions.p_shell_channels)"
                ),
            },
            reasons=reasons,
            charge=charge,
        )
