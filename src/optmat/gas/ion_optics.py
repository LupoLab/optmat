# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""The optics of the rare-gas ions at the driver, where a static value exists (OEP 11).

**The polarizability below the first line.** For an ion in its ground term, every
oscillator strength below its first allowed line :math:`E_1` is positive, and its
static polarizability :math:`\alpha(0) = S(-2)` and its number of electrons
:math:`N = S(0)` bound the dynamic polarizability on both sides (OEP 11, equation 8;
:func:`optmat.gas.ions.polarizability_band`):

.. math::

   \frac{\alpha(0)}{1 - \omega^2\alpha(0)/N} \le \alpha(\omega) \le
   \frac{\alpha(0)}{1 - \omega^2/E_1^2}.

:class:`SumRuleBandModel` is that band as a model of the registry,
``sum-rule-band/<ion>``: its value is the geometric mean of the two bounds and its
uncertainty their half-width, :math:`(\text{upper}/\text{lower} - 1)/2`, plus the
relative uncertainty of the static value (OEP 11, section 4.7 and Q5). The models are
those of Ne+, Ne2+, Ne3+, Ne6+, Ar+, Ar2+ and Ar3+, the ions whose static value Wang
et al. (2021) computed by coupled cluster (``wang_2021``, Table 3; TC-19, TC-1143),
with the first line from NIST (``nist_asd_2026``, ``level_<ion>_first_line``;
TC-1098). The static value is the mean over the sublevels of a P term, which is what a
gas of ions with statistical sublevels has; an ion with its hole along the field has a
value of its own, not in hand (OEP 11, section 4.7). An ion has no equation of state:
the models give the polarizability of one ion and refuse a refractive index. The
choices are TC-1146.

**The argon ions without a static value.** :class:`SingleValueModel` gives Ar5+ and
Ar6+ their one published value, Popmintchev et al.'s :math:`\alpha_{zz}` at 270 nm
(``single-value/<ion>``), and Ar4+, which has none, the middle of the bracket between
its neighbours (``series-bracket/Ar+4``), each with a judged uncertainty, from 270 nm
to zero frequency, ``untested`` and obtained by name (OEP 11, section 4.7 and Q12;
TC-1155, TC-1156).

**The cubic response.** :func:`tarazkar_cubic_response` gives the static second
hyperpolarizability of the ions of helium, neon and argon from Tarazkar, Romanov and
Levis's multiconfiguration cubic response (``tarazkar_2016``, Table II; TC-1145), with
the band from the static value to the value at the shortest wavelength they explored,
and the absolute uncertainty of OEP 11, Q5 (TC-1147). That wavelength is not printed,
so the band's support is not stated. :func:`optmat.gas.ions.ion_hyperpolarizability`
returns it for every ion but He+, whose value is exact.

References
----------
- K. Wang et al., "Static dipole polarizabilities of atoms and ions from Z = 1 to 20
  calculated within a single theoretical scheme", Eur. Phys. J. D 75, 46 (2021).
- M. Tarazkar, D. A. Romanov and R. J. Levis, "Nonlinear optical responses of multiply
  ionized noble gases: Dispersion and spin multiplicity effects", Phys. Rev. A 94,
  012514 (2016).
- D. Popmintchev et al., "Ultraviolet surprise: Efficient soft x-ray high-harmonic
  generation in multiply ionized plasmas", Science 350, 1225 (2015), supplementary
  materials.

Examples
--------
>>> from optmat.constants import AU_POLARIZABILITY
>>> argon_ion = band_models()["sum-rule-band/Ar+"]
>>> round(float(argon_ion.polarizability(800e-9)) / AU_POLARIZABILITY, 2)
6.88
>>> argon_ion.status
'validated'
"""

import functools
import math
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import ClassVar, Final, override

import numpy as np
from jaxtyping import Bool, Complex, Float
from numpy.typing import ArrayLike

from optmat import _catalogue
from optmat.conditions import ONE_ATM_0C, State
from optmat.constants import (
    AU_ANGULAR_FREQUENCY,
    AU_ENERGY,
    AU_POLARIZABILITY,
    HBAR,
    C,
)
from optmat.datasets import Dataset
from optmat.exceptions import UnavailableModelError
from optmat.gas.gases import Gas, info
from optmat.gas.ions import IonHyperpolarizability, polarizability_band
from optmat.gas.models.base import Model
from optmat.identity import Status

__all__ = [
    "BAND_IONS",
    "BRACKET_IONS",
    "SINGLE_VALUE_IONS",
    "SINGLE_VALUE_UNCERTAINTY",
    "STATIC_UNCERTAINTY_FLOOR",
    "SingleValueModel",
    "SumRuleBandModel",
    "band_models",
    "single_value_models",
    "tarazkar_cubic_response",
]

# ------------------------------------------------------------------------------------
# The band of two sum rules as a registry model (OEP 11, section 4.7; phase 5)
# ------------------------------------------------------------------------------------

BAND_IONS: Final[Mapping[str, tuple[Gas, int]]] = {
    "Ne+": (Gas.Ne, 1),
    "Ne+2": (Gas.Ne, 2),
    "Ne+3": (Gas.Ne, 3),
    "Ne+6": (Gas.Ne, 6),
    "Ar+": (Gas.Ar, 1),
    "Ar+2": (Gas.Ar, 2),
    "Ar+3": (Gas.Ar, 3),
}
"""The ions with a band model: their parent gas and charge (OEP 11, section 4.7).

They are the ions of neon and argon whose static polarizability ``wang_2021`` holds;
Ne4+, Ne5+, Ar4+, Ar5+ and Ar6+ have none (TC-1143).
"""

STATIC_UNCERTAINTY_FLOOR: Final[Mapping[str, float]] = {
    ion: 0.05 if ion == "Ar+" else 0.02 for ion in BAND_IONS
}
"""The least relative uncertainty of each ion's static value (OEP 11, Q5; TC-1146).

The uncertainty of a static value is the largest relative departure from it of the
other values its record quotes for that ion, and never less than this: 2 %, and 5 %
for Ar+, for which the record also quotes a measurement, 7.2(3) a.u., 5.4 % above the
calculation (OEP 11, section 4.7).
"""

_VALIDATED: Final = frozenset({"Ne+", "Ar+"})
"""The ions whose static value is tested against another calculation or a measurement
of that ion (OEP 11, section 4.1: calibrated at zero frequency); Ne2+, Ne6+ and Ar2+
are one calculation, compared at most with calculations at a lower level, and
``provisional`` (TC-1146)."""

_UNTESTED: Final[Mapping[str, str]] = {
    "Ne+3": (
        "One published calculation of the static value, Wang et al.'s, the only "
        "value there is: no independent test for the ion, so uncalibrated (OEP 11, "
        "section 4.1); never a default, obtained by name (Q13; TC-1146)."
    ),
    "Ar+3": (
        "One published calculation of the static value, and its only comparison, "
        "Popmintchev et al.'s alpha_zz at 270 nm, contradicts the band built on it "
        "(15 % below the lower bound): no independent test that holds, so "
        "uncalibrated (OEP 11, section 4.1 and V11); never a default, obtained by "
        "name (Q13; TC-1146)."
    ),
}
"""The ions whose band model is ``untested``, with the reason (TC-1146)."""

_CM1: Final = 2 * math.pi * HBAR * C * 100
"""One cm^-1 as an energy, J."""


@dataclass(frozen=True)
class SumRuleBandModel(Model):
    r"""The polarizability of an ion below its first line, from two sum rules' band.

    A model of the registry (``sum-rule-band/<ion>``). Its value is the geometric mean
    of the two bounds of :func:`optmat.gas.ions.polarizability_band`,

    .. math::

       \alpha(\omega) = \frac{\alpha(0)}
       {\sqrt{(1 - \omega^2\alpha(0)/N)\,(1 - \omega^2/E_1^2)}},

    which is :math:`\alpha(0)` at zero frequency and lies inside the band at every
    frequency below the first line, where the range ends. An ion has no equation of
    state: :meth:`refractivity` and :meth:`refractive_index` refuse, and a consumer
    weights :meth:`~optmat.gas.models.base.Model.polarizability` by its own population
    of ions.

    Attributes
    ----------
    static_value : float
        The static polarizability :math:`\alpha(0)`, C m\ :sup:`2`/V.
    line_energy : float
        The photon energy of the first allowed line :math:`E_1`, J.
    electron_count : int
        The number of electrons :math:`N`, the Thomas-Reiche-Kuhn sum :math:`S(0)`.
    static_relative_uncertainty : float
        The relative uncertainty of :attr:`static_value`.
    sources : dict of str to str
        Where each input comes from.
    reasons : dict of str to str
        Why each choice was made.
    """

    static_value: float = 0.0
    line_energy: float = math.inf
    electron_count: int = 1
    static_relative_uncertainty: float = 0.0
    sources: Mapping[str, str] = field(default_factory=dict, repr=False)
    reasons: Mapping[str, str] = field(default_factory=dict, repr=False)

    IDENTITY_KIND: ClassVar[str] = "gas_refractive"
    EVALUATION_VERSION: ClassVar[int] = 1
    INPUTS: ClassVar[tuple[str, ...]] = ()

    @property
    def static(self) -> float:
        """The static polarizability, the first input of the band.

        Returns
        -------
        float
            C m^2/V.
        """
        return self.static_value

    @property
    def first_line(self) -> float:
        """The photon energy of the first allowed line, the end of the model's range.

        Returns
        -------
        float
            J.
        """
        return self.line_energy

    @property
    def electrons(self) -> int:
        """The number of electrons, :math:`S(0)`.

        Returns
        -------
        int
            The ion's electrons.
        """
        return self.electron_count

    def _sources(self) -> tuple[str, ...]:
        """Return the source records the model rests on.

        Returns
        -------
        tuple of str
            ``nist_asd_2026`` (the first line) and ``wang_2021`` (the static value).
        """
        return ("nist_asd_2026", "wang_2021")

    def _poles(self) -> tuple[float, float]:
        r"""Return the two poles' coefficients, atomic units.

        Returns
        -------
        tuple of (float, float)
            :math:`a = \alpha(0)/N` and :math:`b = 1/E_1^2`: the lower bound's
            denominator is :math:`1 - a\omega^2`, the upper's :math:`1 - b\omega^2`.
        """
        return (
            self.static_value / AU_POLARIZABILITY / self.electron_count,
            (AU_ENERGY / self.line_energy) ** 2,
        )

    def _denominators(
        self, wavelength: Float[np.ndarray, "*shape"]
    ) -> Float[np.ndarray, "2 *shape"]:  # noqa: F821 - a jaxtyping axis
        r"""Return :math:`1 - a\omega^2` and :math:`1 - b\omega^2`, stacked.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            The lower and the upper bound's denominators, the first axis of length
            two.
        """
        omega = _omega(wavelength)
        a, b = self._poles()
        return np.stack([1 - a * omega**2, 1 - b * omega**2])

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
            C m^2/V; NaN at and beyond the first line, where the band does not hold.
        """
        lower, upper = self._denominators(wavelength)
        with np.errstate(invalid="ignore", divide="ignore"):
            value = self.static_value / np.sqrt(lower * upper)
        return np.asarray(np.where((lower > 0) & (upper > 0), value, np.nan))

    def _dcomplex_polarizability_domega(
        self, wavelength: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        r"""Return d alpha / d omega, analytically, without a range check.

        :math:`d\alpha/d\omega = \alpha\,[a\omega/(1 - a\omega^2) + b\omega/(1 -
        b\omega^2)]`.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            C m^2 V^-1 s, complex.
        """
        omega = _omega(wavelength)
        a, b = self._poles()
        lower, upper = self._denominators(wavelength)
        alpha = self._polarizability(wavelength)
        with np.errstate(invalid="ignore", divide="ignore"):
            slope = alpha * (a * omega / lower + b * omega / upper)
        return np.asarray(slope / AU_ANGULAR_FREQUENCY, dtype=complex)

    def bounds(
        self, wavelength: ArrayLike | float
    ) -> tuple[Float[np.ndarray, "*shape"], Float[np.ndarray, "*shape"]]:
        r"""Return the lower and upper bounds of the band.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m, longer than the first line's; ``inf`` is static.

        Returns
        -------
        tuple of numpy.ndarray
            The lower and the upper bound, C m\ :sup:`2`/V.

        Raises
        ------
        ValueError
            At or beyond the first line.
        """
        return polarizability_band(
            wavelength, self.static_value, self.line_energy, self.electron_count
        )

    def polarizability_uncertainty(
        self, wavelength: ArrayLike | float
    ) -> Complex[np.ndarray, "*shape"]:
        r"""Return the uncertainty of the complex polarizability.

        The real part is :math:`\alpha\,(h + u_0)`: the half-width of the band, :math:`h
        = (\text{upper}/\text{lower} - 1)/2`, plus the relative uncertainty of the
        static value, :math:`u_0` (OEP 11, section 4.7). The imaginary part is zero:
        the ion does not absorb below its first line.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m; ``inf`` is static.

        Returns
        -------
        numpy.ndarray
            ``u.real`` and ``u.imag``, the uncertainties of the two parts, C
            m\ :sup:`2`/V, the shape of ``wavelength``; NaN at and beyond the first
            line.

        Warns
        -----
        ModelRangeWarning
            Outside the model's range.
        """
        alpha = self.polarizability(wavelength)
        lower, upper = self._denominators(np.asarray(wavelength, dtype=float))
        with np.errstate(invalid="ignore", divide="ignore"):
            half_width = (lower / upper - 1) / 2
        return np.asarray(
            alpha * (half_width + self.static_relative_uncertainty), dtype=complex
        )

    def relative_half_width(
        self, wavelength: ArrayLike | float
    ) -> Float[np.ndarray, "*shape"]:
        r"""Return the half-width of the band over its centre's value, a fraction.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m; ``inf`` is static.

        Returns
        -------
        numpy.ndarray
            ``(upper / lower - 1) / 2``, without the static value's uncertainty.

        Raises
        ------
        ValueError
            At or beyond the first line.
        """
        low, high = self.bounds(wavelength)
        return np.asarray((high / low - 1) / 2)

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


def _omega(wavelength: Float[np.ndarray, "*shape"]) -> Float[np.ndarray, "*shape"]:
    """Return the angular frequency of a vacuum wavelength, atomic units.

    Parameters
    ----------
    wavelength : numpy.ndarray
        Vacuum wavelength, m; ``inf`` is zero frequency.

    Returns
    -------
    numpy.ndarray
        The angular frequency over the atomic unit.
    """
    return np.asarray(2 * np.pi * C / wavelength / AU_ANGULAR_FREQUENCY)


def _static(ion: str) -> tuple[float, float, str]:
    """Return an ion's static polarizability, its relative uncertainty and the spread.

    Parameters
    ----------
    ion : str
        One of :data:`BAND_IONS`.

    Returns
    -------
    tuple of (float, float, str)
        The CCSD(T) value of ``wang_2021`` (C m^2/V); the largest relative departure
        from it of the values the record quotes for the ion (``use = "reproduced"``),
        at least the ion's :data:`STATIC_UNCERTAINTY_FLOOR`; and a description of
        those values.
    """
    record = _catalogue.source("wang_2021")
    own = record.dataset(f"ccsdt_{ion}")
    value = _au_polarizability(own)
    quoted = [d for d in record.datasets if d.material == ion and d.use == "reproduced"]
    departures = [abs(_au_polarizability(d) / value - 1) for d in quoted]
    spread = max([STATIC_UNCERTAINTY_FLOOR[ion], *departures])
    text = ", ".join(
        f"{d.id} {_au_polarizability(d) / AU_POLARIZABILITY:g} a.u." for d in quoted
    )
    return value, spread, text or "none"


def _au_polarizability(dataset: Dataset) -> float:
    """Return a one-row static polarizability dataset in SI.

    Parameters
    ----------
    dataset : Dataset
        A ``polarizability`` dataset in atomic units (every ion's in ``wang_2021``).

    Returns
    -------
    float
        C m^2/V.
    """
    return float(dataset.scaled_values()[0]) * AU_POLARIZABILITY


def _first_line(ion: str) -> tuple[float, Dataset]:
    """Return the photon energy of an ion's first allowed line, J, and its dataset.

    The lowest electric-dipole line from the ground level (``level_<ion>_first_line``
    of ``nist_asd_2026``). For Ne6+ it is an intercombination line, weak but not zero,
    below the lowest line that keeps the multiplicity: the band is a bound only if
    every line lies at or above :math:`E_1`, so the lowest is taken (TC-1146).

    Parameters
    ----------
    ion : str
        One of :data:`BAND_IONS`.

    Returns
    -------
    tuple of (float, Dataset)
        The energy and the dataset.
    """
    dataset = _catalogue.dataset(f"nist_asd_2026/level_{ion}_first_line")
    return float(dataset.scaled_values()[0]) * _CM1, dataset


def _band_model(ion: str) -> SumRuleBandModel:
    """Return the band model of one ion.

    Parameters
    ----------
    ion : str
        One of :data:`BAND_IONS`.

    Returns
    -------
    SumRuleBandModel
        ``sum-rule-band/<ion>``.
    """
    gas, charge = BAND_IONS[ion]
    static, spread, quoted = _static(ion)
    line, line_dataset = _first_line(ion)
    electrons = info(gas).electrons - charge
    shortest = 2 * math.pi * HBAR * C / line
    status: Status = (
        "validated"
        if ion in _VALIDATED
        else "untested"
        if ion in _UNTESTED
        else "provisional"
    )
    reasons = {
        "band": (
            "Below the first line every oscillator strength is positive, so the "
            "static value and the number of electrons bound the polarizability: "
            "alpha(0)/(1 - w^2 alpha(0)/N) <= alpha(w) <= alpha(0)/(1 - w^2/E_1^2). "
            "The value is the bounds' geometric mean, its uncertainty their "
            "half-width plus the static value's (OEP 11, section 4.7 and Q7)."
        ),
        "static": (
            f"Wang et al.'s CCSD(T) value, the mean over the sublevels for a P term; "
            f"its uncertainty, {spread:.3g}, is the largest relative departure of the "
            f"values the record quotes ({quoted}), at least "
            f"{STATIC_UNCERTAINTY_FLOOR[ion]:g} (OEP 11, Q5)."
        ),
        "first_line": (
            f"NIST's lowest electric-dipole line from the ground level, "
            f"{line_dataset.parameters['configuration']} "
            f"{line_dataset.parameters['term']}<{line_dataset.parameters['j']}>; the "
            "band holds only if no line lies below it (OEP 11, section 4.7)."
        ),
        "sublevels": (
            "The mean over the sublevels, which a gas of ions with statistical "
            "sublevels has; an ion with its hole along the field responds with a "
            "value of its own, differing by twice the tensor part, which is not in "
            "hand and is outside the stated uncertainty (OEP 11, section 4.7)."
        ),
        "dispersion": (
            "The dispersion is bounded, not calibrated: no dynamic polarizability of "
            "the ion is curated. The half-width passes 10 % where a calculation is "
            "wanted (OEP 11, sections 4.7 and 5.3)."
        ),
    }
    if ion == "Ne+6":
        reasons["intercombination"] = (
            "The first line is the intercombination line to 2s2p 3P*<1> (13.85 eV), "
            "f_ik 6.6e-6 in NIST's lines file; the lowest line that keeps the "
            "multiplicity, to 1P*<1> at 26.65 eV, would narrow the band, but is not a "
            "bound (OEP 11, section 4.7; Part II, phase 1, question 2)."
        )
    if ion == "Ar+3":
        reasons["comparison"] = (
            "Popmintchev et al.'s alpha_zz at 270 nm, 3.03 a.u., lies below the lower "
            "bound, where no polarizability below the first line can lie; that row is "
            "contradicted, and the static value has no other test, so the model is "
            "untested (OEP 11, sections 4.1 and 4.7, and V11)."
        )
    if ion == "Ne+3":
        reasons["comparison"] = (
            "Wang et al. quote no other value of Ne3+, and none is curated: the "
            "static value is untested (OEP 11, section 4.1)."
        )
    status_reason = {
        "untested": _UNTESTED.get(ion, ""),
        "validated": (
            "Calibrated at zero frequency: the static value is compared with other "
            "calculations of the ion (and for Ar+ with a measurement); the dispersion "
            "is bounded, not calibrated (OEP 11, section 4.1; TC-1146)."
        ),
        "provisional": (
            "One coupled-cluster calculation of the static value, compared with "
            "other calculations of the ion, at most at a lower level, with no "
            "measurement; the dispersion is bounded, not calibrated (OEP 11, section "
            "4.1; TC-1146)."
        ),
    }[status]
    return SumRuleBandModel(
        gas=ion,
        name=f"sum-rule-band/{ion}",
        citation=(
            "Band of two sum rules (OEP 11, equation 8) from Wang et al.'s static "
            "polarizability (Eur. Phys. J. D 75, 46 (2021)) and NIST ASD's first line"
        ),
        wavelength_range=(shortest, math.inf),
        kind="theory",
        static_value=static,
        line_energy=line,
        electron_count=electrons,
        static_relative_uncertainty=spread,
        sources={
            "static": f"wang_2021/ccsdt_{ion}",
            "static_uncertainty": f"wang_2021: the reproduced datasets of {ion}",
            "first_line": line_dataset.key,
            "electrons": (
                f"the {info(gas).electrons} electrons of {gas.value} less {charge}"
            ),
        },
        reasons=reasons,
        status=status,
        status_reason=status_reason,
    )


@functools.cache
def band_models() -> dict[str, SumRuleBandModel]:
    """Return the band models of the ions with a static value, by name.

    Returns
    -------
    dict of str to SumRuleBandModel
        ``sum-rule-band/<ion>`` for each of :data:`BAND_IONS`.

    Examples
    --------
    >>> sorted(band_models())[:2]
    ['sum-rule-band/Ar+', 'sum-rule-band/Ar+2']
    """
    return {f"sum-rule-band/{ion}": _band_model(ion) for ion in BAND_IONS}


# ------------------------------------------------------------------------------------
# The cubic response of the ions (OEP 11, section 4.8; phase 5)
# ------------------------------------------------------------------------------------

_N2_PER_AU: Final = 8.28e-23
"""Tarazkar et al.'s conversion, n2 (cm^2/W) = 8.28e-23 gamma_DFWM (a.u.).

Their Eq. (5) (``tarazkar_2016``, p. 8); the density it implies is TC-256's inference.
"""

_CUBIC_UNCERTAINTY: Final[Mapping[str, float]] = {
    # OEP 11, Q5, in atomic units: for argon the disagreement between Tarazkar et al.
    # and their earlier calculation at 270 nm (popmintchev_2015) rounded up, or a
    # quarter of the response where the two agree; for neon, which has one
    # calculation, half the response for Ne+ and 1 for the small values of the higher
    # ions. The tests hold the argon numbers to the comparison (V20; TC-1147).
    "Ne+": 5.0,
    "Ne+2": 1.0,
    "Ne+3": 1.0,
    "Ne+4": 1.0,
    "Ne+5": 1.0,
    "Ne+6": 1.0,
    "Ar+": 100.0,
    "Ar+2": 15.0,
    "Ar+3": 20.0,
    "Ar+4": 4.0,
    "Ar+5": 4.0,
    "Ar+6": 4.0,
}
"""The absolute uncertainty of each ion's cubic response, a.u. (OEP 11, Q5)."""


def _gamma(dataset_id: str) -> float:
    """Return the gamma of one of Tarazkar et al.'s n2 datasets, a.u.

    Parameters
    ----------
    dataset_id : str
        A dataset of ``tarazkar_2016``.

    Returns
    -------
    float
        The n2 (cm^2/W) over the paper's 8.28e-23.
    """
    dataset = _catalogue.dataset(f"tarazkar_2016/{dataset_id}")
    return float(dataset.scaled_values()[0]) / _N2_PER_AU


def tarazkar_cubic_response(ion: str) -> IonHyperpolarizability:
    r"""Return an ion's cubic response from Tarazkar et al.'s Table II.

    The static value :math:`\gamma(0)` is the model's, ``untested``: one
    multiconfiguration calculation, for the ground term (for a P term the mean over
    the sublevels), with no independent test for the ion (OEP 11, sections 4.1 and
    4.8). The band runs to :math:`\gamma(\lambda_\mathrm{min})`, the value at the
    shortest wavelength the paper explored, about 100 nm above the ion's two-photon
    resonance. That wavelength is not printed, and the figures and the supplement that
    would give it are not curated, so the band's support is stated as ``(nan, inf)``:
    the band is not claimed at any finite wavelength until it is (OEP 11, Q10;
    TC-1147). The uncertainty is absolute, from OEP 11, Q5: the values change sign
    along the series.

    Parameters
    ----------
    ion : str
        ``"Ne+"`` to ``"Ne+6"`` or ``"Ar+"`` to ``"Ar+6"``.

    Returns
    -------
    IonHyperpolarizability
        The static value, band, support and uncertainty, atomic units.

    Raises
    ------
    UnavailableModelError
        For any other species.

    Examples
    --------
    >>> response = tarazkar_cubic_response("Ar+")
    >>> round(response.gamma3, 1), response.uncertainty, response.status
    (199.8, 100.0, 'untested')
    """
    if ion not in _CUBIC_UNCERTAINTY:
        msg = (
            f"no cubic response of {ion!r}: optmat gives those of He+ and of the ions "
            "of neon and argon (OEP 11, section 4.8)"
        )
        raise UnavailableModelError(msg)
    static = _gamma(f"n2_static_{ion}")
    shortest = _gamma(f"n2_lambda_min_{ion}")
    return IonHyperpolarizability(
        ion=ion,
        gamma3=static,
        band=(static, shortest),
        support=(math.nan, math.inf),
        uncertainty=_CUBIC_UNCERTAINTY[ion],
        status="untested",
        status_reason=(
            "One multiconfiguration cubic-response calculation (Tarazkar et al. "
            "2016), with no independent test of the ion (OEP 11, sections 4.1 and "
            "4.8; TC-1147)."
        ),
        sources={
            "gamma3": f"tarazkar_2016/n2_static_{ion}, over 8.28e-23 cm2/W per a.u.",
            "band": f"tarazkar_2016/n2_lambda_min_{ion}, the same conversion",
            "uncertainty": "OEP 11, Q5",
        },
        reasons={
            "static": (
                "Table II's static n2 read back with the paper's Eq. (5): the "
                "DFWM gamma for the ground term, for a P term the mean "
                "(gamma_xxxx + 2 gamma_zzzz)/3 over the sublevels; an ion with its "
                "hole along the field has a value of its own, not published."
            ),
            "support": (
                "lambda_min, about 100 nm above the two-photon resonance, is not "
                "printed; it is in the figures and the supplement, neither curated "
                "(the supplement is requested). Until then the band is stated "
                "without a support (NaN)."
            ),
            "uncertainty": (
                "Absolute, from the disagreement between Tarazkar et al. and their "
                "earlier calculation at 270 nm for argon, and a judgement for neon, "
                "which has one calculation (OEP 11, Q5)."
            ),
            "method": (
                "For one electron the method is 0.74 % low (He+ against its exact "
                "value), and for the closed-shell neutrals of the same table within "
                "about 1.3 % of optmat's fits; the open-shell ions have no such test "
                "(OEP 11, V12 and V20)."
            ),
        },
    )


# ------------------------------------------------------------------------------------
# The argon ions without a static value (OEP 11, section 4.7 and Q12; phase 6)
# ------------------------------------------------------------------------------------

SINGLE_VALUE_IONS: Final[Mapping[str, tuple[Gas, int]]] = {
    "Ar+5": (Gas.Ar, 5),
    "Ar+6": (Gas.Ar, 6),
}
r"""The ions whose one value is Popmintchev et al.'s at 270 nm: parent gas and charge.

No static polarizability of either is in hand; ``popmintchev_2015`` holds their
:math:`\alpha_{zz}` at 270 nm (Table S2; TC-1144), which is the model's value
(``single-value/<ion>``; OEP 11, section 4.7).
"""

BRACKET_IONS: Final[Mapping[str, tuple[Gas, int]]] = {"Ar+4": (Gas.Ar, 4)}
"""The ion with no published value, bracketed by its neighbours (OEP 11, Q12)."""

SINGLE_VALUE_UNCERTAINTY: Final = 0.20
"""The relative uncertainty of a single value at 270 nm (OEP 11, section 4.7 and Q5).

A judgement, not a statistical interval: the size of the one failure found among the
rows of Popmintchev et al.'s Table S2 that can be checked, Ar3+ 15 % below its band
(TC-1148), rounded up.
"""

_BRACKET_ENDS: Final[Mapping[str, tuple[str, str]]] = {
    # The static value of the ion below (Wang et al.'s CCSD(T)) and the value at 270
    # nm of the ion above (Popmintchev et al.): OEP 11, section 4.7 and Q12.
    "Ar+4": ("wang_2021/ccsdt_Ar+3", "popmintchev_2015/alpha_zz_270nm_Ar+5"),
}
"""Each bracketed ion's two ends: the dataset of the upper and of the lower value."""

_SINGLE_VALUE_TERMS: Final[Mapping[str, str]] = {
    "Ar+5": (
        "The ground term is 2P: alpha_zz is one component of the tensor, for a "
        "sublevel the table does not name, and not the mean over the sublevels, "
        "which differs from it by a tensor part that is not in hand (OEP 11, "
        "section 4.7)."
    ),
    "Ar+6": (
        "The ground term is 1S: there is no tensor part, and alpha_zz is the "
        "polarizability (OEP 11, section 4.7)."
    ),
}
"""What the 270 nm component means for each single-value ion's ground term."""


@dataclass(frozen=True)
class SingleValueModel(Model):
    r"""The polarizability of an ion with one value and no static value to test it.

    A model of the registry, ``untested``: ``single-value/<ion>`` for an ion whose one
    published value is a calculation at one wavelength, and ``series-bracket/<ion>``
    for an ion with no published value, whose value is the middle of the bracket its
    neighbours in the series give (OEP 11, section 4.7 and Q12). The value is the same
    at every wavelength of the range, which runs from the wavelength of the value to
    zero frequency: below the first line the polarizability rises with the frequency,
    so the static value lies below the value at 270 nm by at most the factor
    :math:`1 - \omega^2/E_1^2` of OEP 11's equation (8), and the stated uncertainty
    covers that factor where the first line lies above 10.3 eV. Shorter wavelengths
    warn (:class:`~optmat.exceptions.ModelRangeWarning`) and return the value; at and
    beyond the first line the value is NaN. An ion has no equation of state:
    :meth:`refractivity` and :meth:`refractive_index` refuse.

    Attributes
    ----------
    value : float
        The polarizability, C m\ :sup:`2`/V.
    relative_uncertainty : float
        The relative uncertainty of :attr:`value`, a judgement.
    line_energy : float
        The photon energy of the ion's first allowed line :math:`E_1`, J.
    electron_count : int
        The number of electrons of the ion.
    source_records : tuple of str
        The source records the model rests on.
    sources : dict of str to str
        Where each input comes from.
    reasons : dict of str to str
        Why each choice was made.
    """

    value: float = 0.0
    relative_uncertainty: float = 0.0
    line_energy: float = math.inf
    electron_count: int = 1
    source_records: tuple[str, ...] = ()
    sources: Mapping[str, str] = field(default_factory=dict, repr=False)
    reasons: Mapping[str, str] = field(default_factory=dict, repr=False)

    IDENTITY_KIND: ClassVar[str] = "gas_refractive"
    EVALUATION_VERSION: ClassVar[int] = 1
    INPUTS: ClassVar[tuple[str, ...]] = ()

    @property
    def first_line(self) -> float:
        """The photon energy of the ion's first allowed line.

        Returns
        -------
        float
            J.
        """
        return self.line_energy

    @property
    def electrons(self) -> int:
        """The number of electrons of the ion.

        Returns
        -------
        int
            The ion's electrons.
        """
        return self.electron_count

    def _sources(self) -> tuple[str, ...]:
        """Return the source records the model rests on.

        Returns
        -------
        tuple of str
            :attr:`source_records`.
        """
        return self.source_records

    def _below_line(
        self, wavelength: Float[np.ndarray, "*shape"]
    ) -> Bool[np.ndarray, "*shape"]:
        """Return where the frequency lies below the first line.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            True below the first line, the shape of ``wavelength``.
        """
        return np.asarray(_omega(wavelength) < self.line_energy / AU_ENERGY)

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
            C m^2/V: :attr:`value` below the first line, NaN at and beyond it.
        """
        return np.asarray(np.where(self._below_line(wavelength), self.value, np.nan))

    def _dcomplex_polarizability_domega(
        self, wavelength: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        """Return d alpha / d omega, without a range check: zero, the value being flat.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            C m^2 V^-1 s, complex: zero below the first line, NaN at and beyond it.
        """
        flat = np.where(self._below_line(wavelength), 0.0, np.nan)
        return np.asarray(flat, dtype=complex)

    def polarizability_uncertainty(
        self, wavelength: ArrayLike | float
    ) -> Complex[np.ndarray, "*shape"]:
        r"""Return the uncertainty of the complex polarizability.

        The real part is :attr:`value` times :attr:`relative_uncertainty`; the
        imaginary part is zero: the ion does not absorb below its first line.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m; ``inf`` is static.

        Returns
        -------
        numpy.ndarray
            ``u.real`` and ``u.imag``, C m\ :sup:`2`/V, the shape of ``wavelength``;
            NaN at and beyond the first line.

        Warns
        -----
        ModelRangeWarning
            Outside the model's range.
        """
        alpha = self.polarizability(wavelength)
        return np.asarray(alpha * self.relative_uncertainty, dtype=complex)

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

    @override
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

    @override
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


def _static_floor(wavelength: float, line: float) -> float:
    r"""Return the least ratio of the static value to the value at a wavelength.

    Below the first line, :math:`\alpha(0) \ge \alpha(\omega)\,(1 - \omega^2/E_1^2)`
    (OEP 11, equation (8), the upper bound read the other way).

    Parameters
    ----------
    wavelength : float
        Vacuum wavelength of the value, m.
    line : float
        The first line's photon energy, J.

    Returns
    -------
    float
        :math:`1 - \omega^2/E_1^2`.
    """
    photon = 2 * math.pi * HBAR * C / wavelength
    return 1 - (photon / line) ** 2


_UNTESTED_SINGLE: Final = (
    "One published calculation at one wavelength, Popmintchev et al.'s "
    "multiconfiguration alpha_zz at 270 nm, from a table whose one checkable failure "
    "is 15 % (Ar3+), with no static value of the ion to test it: uncalibrated (OEP "
    "11, sections 4.1 and 4.7); never a default, obtained by name (Q13)."
)


def _single_value_model(ion: str) -> SingleValueModel:
    """Return the single-value model of an ion, its value Popmintchev et al.'s.

    Parameters
    ----------
    ion : str
        One of :data:`SINGLE_VALUE_IONS`.

    Returns
    -------
    SingleValueModel
        ``single-value/<ion>``, ``untested``.
    """
    gas, charge = SINGLE_VALUE_IONS[ion]
    dataset = _catalogue.dataset(f"popmintchev_2015/alpha_zz_270nm_{ion}")
    wavelength = float(dataset.vacuum_wavelength()[0])
    line, line_dataset = _first_line(ion)
    floor = _static_floor(wavelength, line)
    return SingleValueModel(
        gas=ion,
        name=f"single-value/{ion}",
        citation=(
            "Popmintchev et al.'s alpha_zz at 270 nm (Science 350, 1225 (2015), "
            "supplementary materials, Table S2), with NIST ASD's first line"
        ),
        wavelength_range=(wavelength, math.inf),
        kind="theory",
        value=_au_polarizability(dataset),
        relative_uncertainty=SINGLE_VALUE_UNCERTAINTY,
        line_energy=line,
        electron_count=info(gas).electrons - charge,
        source_records=("nist_asd_2026", "popmintchev_2015"),
        sources={
            "value": dataset.key,
            "first_line": line_dataset.key,
            "uncertainty": "OEP 11, section 4.7 and Q5",
        },
        reasons={
            "value": (
                "No static polarizability of the ion is in hand; the one published "
                "value is Popmintchev et al.'s multiconfiguration alpha_zz at 270 nm, "
                "which the same group later called preliminary (OEP 11, section 4.7)."
            ),
            "term": _SINGLE_VALUE_TERMS[ion],
            "range": (
                "The same value from 270 nm to zero frequency: below the first line "
                "the static value lies below the value at 270 nm by at most the "
                f"factor 1 - w^2/E_1^2 = {floor:.3f} of OEP 11's equation (8), with "
                f"NIST's lowest electric-dipole line, "
                f"{line_dataset.parameters['configuration']} "
                f"{line_dataset.parameters['term']}<{line_dataset.parameters['j']}> "
                "(an intercombination line, the lowest and so the wider factor); "
                "shorter wavelengths, where the polarizability rises further, are "
                "outside the range."
            ),
            "uncertainty": (
                f"{SINGLE_VALUE_UNCERTAINTY:.0%}, a judgement: the size of the one "
                "failure found among the checkable rows of the same table, Ar3+ 15 % "
                "below its band, rounded up (OEP 11, Q5); it covers the factor of "
                "the range."
            ),
        },
        status="untested",
        status_reason=_UNTESTED_SINGLE,
    )


def _bracket_model(ion: str) -> SingleValueModel:
    """Return the bracket of an ion with no published value, between its neighbours.

    Parameters
    ----------
    ion : str
        One of :data:`BRACKET_IONS`.

    Returns
    -------
    SingleValueModel
        ``series-bracket/<ion>``, ``untested``: the middle of the bracket, with its
        half-width as the uncertainty.
    """
    gas, charge = BRACKET_IONS[ion]
    upper_key, lower_key = _BRACKET_ENDS[ion]
    upper_dataset = _catalogue.dataset(upper_key)
    lower_dataset = _catalogue.dataset(lower_key)
    upper = _au_polarizability(upper_dataset)
    lower = _au_polarizability(lower_dataset)
    wavelength = float(lower_dataset.vacuum_wavelength()[0])
    line, line_dataset = _first_line(ion)
    value = (upper + lower) / 2
    half = (upper - lower) / 2
    return SingleValueModel(
        gas=ion,
        name=f"series-bracket/{ion}",
        citation=(
            "The middle of the bracket between the static polarizability of the ion "
            "below (Wang et al., Eur. Phys. J. D 75, 46 (2021)) and the value at 270 "
            "nm of the ion above (Popmintchev et al., Science 350, 1225 (2015), "
            "supplementary materials)"
        ),
        wavelength_range=(wavelength, math.inf),
        kind="theory",
        value=value,
        relative_uncertainty=half / value,
        line_energy=line,
        electron_count=info(gas).electrons - charge,
        source_records=("nist_asd_2026", "popmintchev_2015", "wang_2021"),
        sources={
            "upper": upper_dataset.key,
            "lower": lower_dataset.key,
            "first_line": line_dataset.key,
            "rule": "OEP 11, section 4.7 and Q12",
        },
        reasons={
            "value": (
                f"No polarizability of {ion} is published. In every series in hand "
                "the polarizability falls as the charge rises, so it is expected "
                f"between its neighbours: {upper_dataset.key}, "
                f"{upper / AU_POLARIZABILITY:g} a.u., and {lower_dataset.key}, "
                f"{lower / AU_POLARIZABILITY:g} a.u. The value is the middle of that "
                f"bracket and its uncertainty the half-width, "
                f"{half / AU_POLARIZABILITY:.3g} a.u. (OEP 11, section 4.7 and Q12)."
            ),
            "expectation": (
                "An expectation from the trend of the series, not a bound: nothing "
                "constrains the ion's polarizability to lie between its neighbours'. "
                "Both ends are themselves untested: the ion below has one "
                "calculation of its static value, whose one comparison contradicts "
                "it; the ion above has one calculation at 270 nm (OEP 11, sections "
                "4.1 and 4.7)."
            ),
            "range": (
                "The one end is a static value and the other a value at 270 nm, so "
                "the bracket is stated from 270 nm to zero frequency, the same at "
                "every wavelength; shorter wavelengths are outside the range."
            ),
            "term": (
                "The ground term is 3P: the value stands for the mean over the "
                "sublevels; an ion with its hole along the field has a value of its "
                "own, not in hand (OEP 11, section 4.7)."
            ),
        },
        status="untested",
        status_reason=(
            "No published value: an expectation between the neighbours in the "
            "series, each end itself one untested calculation; never a default, "
            "obtained by name (OEP 11, sections 4.1 and 4.7, Q12 and Q13)."
        ),
    )


@functools.cache
def single_value_models() -> dict[str, SingleValueModel]:
    """Return the models of the argon ions without a static value, by name.

    Returns
    -------
    dict of str to SingleValueModel
        ``single-value/<ion>`` for each of :data:`SINGLE_VALUE_IONS` and
        ``series-bracket/<ion>`` for each of :data:`BRACKET_IONS`, all ``untested``.

    Examples
    --------
    >>> sorted(single_value_models())
    ['series-bracket/Ar+4', 'single-value/Ar+5', 'single-value/Ar+6']
    >>> single_value_models()["single-value/Ar+6"].status
    'untested'
    """
    singles = {
        f"single-value/{ion}": _single_value_model(ion) for ion in SINGLE_VALUE_IONS
    }
    brackets = {f"series-bracket/{ion}": _bracket_model(ion) for ion in BRACKET_IONS}
    return {**brackets, **singles}
