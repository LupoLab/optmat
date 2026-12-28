# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The complex index above the first resonance, as registry entries ``euv/<gas>``.

Each entry wraps the constrained oscillator-strength distribution of
:mod:`optmat.gas.euv` (OEP 10, part A) and records where it is a model of the
absorption and where it is not. Every frequency from the lowest listed line to the last
measured energy is in one of four classes (OEP 10, section 4.4):

- **qualified**: the continuum is measured and smooth on the scale of its tabulation;
- ``lines``: between the listed lines, where the distribution is a set of lines without
  widths: the real part is given (:meth:`EUVModel.polarizability`), the complex value
  is NaN;
- ``series``: from the last listed line to the first threshold, where one pole stands
  for infinitely many lines: neither part is a model, both are NaN;
- ``averaged``: where resonances exist that the data do not resolve: both parts are
  returned and flagged, the absorption a band ``mean`` or a ``background``.

A gap is closed: a frequency on its boundary belongs to it, and on the boundary of two
gaps to the one that returns less (``series``, then ``lines``, then ``averaged``). At a
pole of the model or at the step of its density the values are NaN; next to them they
are returned as computed, large and finite, and never inside a qualified interval.
:meth:`EUVModel.support` gives the class of each frequency without evaluating anything,
and :func:`optmat.gas.models.registry.spectral_structure` the whole record.
"""

import functools
import math
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, ClassVar, Final

import numpy as np
from jaxtyping import Bool, Complex, Float
from numpy.typing import ArrayLike

from optmat import _catalogue, _validity
from optmat.constants import (
    AU_ANGULAR_FREQUENCY,
    AU_POLARIZABILITY,
    E_CHARGE,
    EPS0,
    HBAR,
    C,
)
from optmat.exceptions import (
    ArgumentError,
    DataError,
    ModelAbsorptionWarning,
    ModelRangeWarning,
)
from optmat.gas import GAS_DATA_DIRECTORY, euv
from optmat.gas.gases import Gas, as_gas
from optmat.gas.models import euv_uncertainty
from optmat.gas.models.base import Model
from optmat.gas.models.oscillator import angular_frequency_au
from optmat.identity import canonical, parse_status, sha256_digest

__all__ = [
    "GAP_KINDS",
    "LINE_KINDS",
    "SINGULAR_KINDS",
    "SUPPORT_KINDS",
    "EUVModel",
    "ExcessStrength",
    "Gap",
    "SingularPoint",
    "SpectralLine",
    "SpectralStructure",
    "Support",
    "Threshold",
    "euv_entries",
    "euv_entry",
]

GAP_KINDS: Final = ("series", "lines", "averaged")
"""The kinds of gap, in the order in which a shared boundary is assigned."""

SUPPORT_KINDS: Final = ("qualified", "averaged", "series", "lines", "outside")
"""The class :meth:`EUVModel.support` gives a frequency."""

LINE_KINDS: Final = ("measured", "continued", "pseudo", "resonance", "exact")
"""The kinds of pole (:class:`SpectralLine`)."""

SINGULAR_KINDS: Final = ("pole", "step", "knot", "bound")
"""The kinds of singular point (:class:`SingularPoint`)."""

_GAP_ABSORPTION: Final = {"lines": ("none",), "series": ("none",)}
_AVERAGED_ABSORPTION: Final = ("mean", "background")


def _wavelength(energy_ev: float | np.ndarray) -> Any:
    """Return the vacuum wavelength of a photon energy, computed one way only.

    The angular frequency ``E e / hbar`` first and then ``2 pi c / omega``, so that a
    consumer's frequency grid that holds the same angular frequency converts to the
    same wavelength bit for bit.

    Parameters
    ----------
    energy_ev : float or numpy.ndarray
        Photon energy, eV.

    Returns
    -------
    float or numpy.ndarray
        Vacuum wavelength, m.
    """
    return 2 * np.pi * C / (np.asarray(energy_ev, dtype=float) * E_CHARGE / HBAR)


@dataclass(frozen=True)
class ExcessStrength:
    """The summed excess oscillator strength of the resonances listed in a gap.

    Attributes
    ----------
    value : float
        The summed strength.
    dataset : str
        The dataset that lists them.
    rows : tuple of str
        The rows summed.
    in_model : bool
        Whether the model carries them as resonance terms (in the real part outside
        the gap and in the sum rules); where it does not, the absorption of the gap
        lacks them.
    """

    value: float
    dataset: str
    rows: tuple[str, ...]
    in_model: bool


@dataclass(frozen=True)
class Gap:
    """An interval in which an EUV entry is not a model of the absorption.

    Closed: both ends belong to it.

    Attributes
    ----------
    lower, upper : float
        Its ends, vacuum wavelength, m.
    kind : str
        ``lines``, ``series`` or ``averaged`` (:data:`GAP_KINDS`).
    real_part : bool
        Whether the real part is given in it.
    absorption : str
        What the imaginary part is: ``none`` (not given: the complex value is NaN),
        ``mean`` (its integral over the gap is the atom's integrated strength there)
        or ``background`` (the smooth continuum under unresolved resonances, whose
        excess strength :attr:`excess_strength` records).
    reason : str
        Why it is a gap.
    sources : tuple of str
        The datasets, source records or papers it rests on.
    excess_strength : ExcessStrength or None
        For a background gap with listed resonances, their strength.
    """

    lower: float
    upper: float
    kind: str
    real_part: bool
    absorption: str
    reason: str
    sources: tuple[str, ...]
    excess_strength: ExcessStrength | None = None

    def __post_init__(self) -> None:
        """Check the fields.

        Raises
        ------
        ValueError
            If the ends are reversed, or the kind and absorption disagree.
        """
        if not self.lower < self.upper:
            msg = f"a gap needs lower < upper, got {self.lower}, {self.upper}"
            raise ValueError(msg)
        allowed = _GAP_ABSORPTION.get(self.kind, _AVERAGED_ABSORPTION)
        if self.kind not in GAP_KINDS or self.absorption not in allowed:
            msg = f"a {self.kind!r} gap cannot supply {self.absorption!r} absorption"
            raise ValueError(msg)


@dataclass(frozen=True)
class SpectralLine:
    """A pole of an EUV entry.

    Attributes
    ----------
    wavelength : float
        Its position, vacuum wavelength, m.
    energy_ev : float
        Its photon energy, eV, as the configuration gives it.
    strength : float
        Its oscillator strength.
    kind : str
        ``measured``, ``continued``, ``pseudo``, ``resonance`` or ``exact``
        (:data:`LINE_KINDS`): a listed line, a member of a series continued beyond the
        listed ones, the pole that stands for the unlisted members (its position is
        not a line position), a resonance term above the threshold (an excess strength
        with no width and no absorption), or a listed line of a closed form (a
        hydrogen-like ion's, OEP 11).
    source : str
        The dataset or file it comes from.
    strength_sigma : float
        The standard uncertainty of its strength: the dataset's where it states one,
        the limit of a NIST line's accuracy grade read as a standard uncertainty, the
        discrete total's for the pseudo-line; NaN where none is stated.
    energy_sigma_ev : float
        The standard uncertainty of its position, eV: NIST's uncertainty of the
        Ritz wavelength for a NIST line, the printed resolution for a line of a
        table (OEP 10, section 4.3); NaN for a continued member, a resonance term and
        the pseudo-line, whose position is integrated over instead. A hydrogen-like
        ion's lines, exact and continued, state the size of what the closed form
        leaves out, ``(Z alpha_fs)^2 E`` (OEP 11).
    """

    wavelength: float
    energy_ev: float
    strength: float
    kind: str
    source: str
    strength_sigma: float
    energy_sigma_ev: float = math.nan


@dataclass(frozen=True)
class Threshold:
    """An ionisation limit.

    Attributes
    ----------
    wavelength : float
        Its position, vacuum wavelength, m.
    energy_ev : float
        Its photon energy above the atom's ground level, eV.
    label : str
        Which limit (the ion's state).
    sigma_ev : float
        Its standard uncertainty, eV, where every input states one, else NaN.
    sources : tuple of str
        The datasets it is computed from.
    """

    wavelength: float
    energy_ev: float
    label: str
    sigma_ev: float
    sources: tuple[str, ...]


@dataclass(frozen=True)
class SingularPoint:
    """A point at which the model, or its frequency derivative, is singular.

    Attributes
    ----------
    wavelength : float
        Its position, vacuum wavelength, m: a requested wavelength equal to it bit for
        bit is the point.
    energy_ev : float
        Its photon energy, eV.
    kind : str
        ``pole`` (a line: the real part has a simple pole), ``step`` (where the
        density jumps: the real part diverges logarithmically), ``knot`` (a
        tabulated energy where the slope of the density jumps: the value is finite and
        the derivative of the real part diverges logarithmically) or ``bound`` (a
        resonance that is not in the model but is counted in its uncertainty as a
        bound, inside an ``averaged`` gap: the value is finite and the uncertainty of
        the real part has a simple pole).
    source : str
        The dataset or file it comes from.
    energy_sigma_ev : float
        The standard uncertainty of its position, eV: a step's is its threshold's, a
        pole's its line's; NaN where none is stated (a knot is a tabulated energy).
    """

    wavelength: float
    energy_ev: float
    kind: str
    source: str
    energy_sigma_ev: float = math.nan


@dataclass(frozen=True)
class Support:
    """Where an EUV entry's values are a model of the atom, per wavelength.

    Attributes
    ----------
    qualified : numpy.ndarray
        True only strictly inside a qualified interval: false on every boundary, in
        every gap, at every pole and step and within the guard above a step.
    kind : numpy.ndarray
        ``qualified``, ``averaged``, ``series``, ``lines`` or ``outside``
        (:data:`SUPPORT_KINDS`), the class of each wavelength.
    absorption : numpy.ndarray
        What the imaginary part is: ``model``, ``mean``, ``background`` or ``none``
        (not given).
    singular : numpy.ndarray
        True where the wavelength equals a stored pole or step bit for bit: there the
        complex value, the real part and the derivative are NaN.
    """

    qualified: Bool[np.ndarray, "*shape"]
    kind: np.ndarray
    absorption: np.ndarray
    singular: Bool[np.ndarray, "*shape"]


@dataclass(frozen=True)
class SpectralStructure:
    """The resonance structure of an EUV entry, with nothing evaluated.

    Attributes
    ----------
    gas : Gas or str
        The species: a gas, or an ion (``He+``; OEP 11).
    model : str
        The entry's name.
    first_resonance : SpectralLine
        The lowest listed line, whatever its strength.
    thresholds : tuple of Threshold
        Every limit of the ion the configuration names; the first is where the
        continuum starts.
    lines : tuple of SpectralLine
        Every pole of the model, by energy.
    singular_points : tuple of SingularPoint
        Every pole, step and knot, by energy.
    gaps : tuple of Gap
        The gaps, by energy.
    intervals : tuple of tuple of float
        The qualified intervals, open, vacuum wavelength, m, ascending.
    last_measured : float
        The last energy of the measured continuum, as a vacuum wavelength, m; above it
        the values are those of the scattering factors. NaN for an entry without a
        measured continuum (``euv/He+``).
    guard_ev : float
        The guard above a step that a qualified interval would otherwise follow, eV.
    knot_eta : float
        The relative distance from a knot within which the frequency derivative is the
        mean of the two sides; NaN for an entry without knots (``euv/He+``).
    """

    gas: Gas | str
    model: str
    first_resonance: SpectralLine
    thresholds: tuple[Threshold, ...]
    lines: tuple[SpectralLine, ...] = field(repr=False)
    singular_points: tuple[SingularPoint, ...] = field(repr=False)
    gaps: tuple[Gap, ...]
    intervals: tuple[tuple[float, float], ...]
    last_measured: float
    guard_ev: float
    knot_eta: float

    @functools.cached_property
    def digest(self) -> str:
        """The SHA-256 of the record's canonical form.

        Returns
        -------
        str
            64 hexadecimal digits.
        """
        return sha256_digest(canonical(self))


def _bound(
    value: Any, offset: Any, thresholds: Mapping[str, float], where: str
) -> float:
    """Return a gap bound the configuration gives, eV.

    Parameters
    ----------
    value : str or float
        A threshold's label, or an energy in eV.
    offset : float or None
        Added, eV.
    thresholds : Mapping
        The thresholds by label, eV.
    where : str
        The configuration, for errors.

    Returns
    -------
    float
        The bound, eV.

    Raises
    ------
    DataError
        If a label names no threshold.
    """
    if isinstance(value, str):
        if value not in thresholds:
            msg = f"{where}: no threshold labelled {value!r}"
            raise DataError(msg)
        energy = thresholds[value]
    else:
        energy = float(value)
    return energy + float(offset or 0.0)


def _averaged_gaps(
    built: euv.Construction, thresholds: Mapping[str, float]
) -> list[tuple[float, float, Gap]]:
    """Return the configured averaged gaps with their ends in eV.

    Parameters
    ----------
    built : Construction
        The gas's construction.
    thresholds : Mapping
        The thresholds by label, eV.

    Returns
    -------
    list of tuple
        ``(lower eV, upper eV, Gap)``, by energy.

    Raises
    ------
    DataError
        If a gap's excess-strength rows are not in its dataset.
    """
    where = f"data/gas/euv/{built.gas.value}.toml"
    gaps = []
    for entry in built.config.get("gaps", []):
        low = _bound(entry["lower"], entry.get("lower_plus_ev"), thresholds, where)
        high = _bound(entry["upper"], entry.get("upper_plus_ev"), thresholds, where)
        excess = None
        if "excess_strength" in entry:
            spec = entry["excess_strength"]
            dataset = _catalogue.dataset(str(spec["dataset"]))
            rows = tuple(str(r) for r in spec["rows"])
            missing = sorted(set(rows) - set(dataset.rows))
            if missing:
                msg = f"{where}: {dataset.key} has no rows {missing}"
                raise DataError(msg)
            values = dataset.scaled_values()
            excess = ExcessStrength(
                value=float(sum(values[dataset.rows.index(r)] for r in rows)),
                dataset=dataset.key,
                rows=rows,
                in_model=bool(spec["in_model"]),
            )
        gap = Gap(
            lower=float(_wavelength(high)),
            upper=float(_wavelength(low)),
            kind=str(entry["kind"]),
            real_part=True,
            absorption=str(entry["absorption"]),
            reason=str(entry["reason"]),
            sources=tuple(str(s) for s in entry["sources"]),
            excess_strength=excess,
        )
        if gap.kind != "averaged":
            msg = f"{where}: only averaged gaps are configured, not {gap.kind!r}"
            raise DataError(msg)
        gaps.append((low, high, gap))
    return sorted(gaps, key=lambda g: g[0])


def _qualified(
    start: float, end: float, gaps: Sequence[tuple[float, float, Gap]], where: str
) -> list[tuple[float, float]]:
    """Return the qualified intervals between the gaps, in eV.

    Parameters
    ----------
    start : float
        Where the first can begin (the top of the series gap), eV.
    end : float
        The last measured energy, eV.
    gaps : sequence of tuple
        The averaged gaps, ``(lower eV, upper eV, Gap)``, by energy.
    where : str
        The configuration, for errors.

    Returns
    -------
    list of tuple of float
        ``(low, high)`` eV, ascending.

    Raises
    ------
    DataError
        If a gap overlaps another or the series gap, or lies beyond the measured
        continuum.
    """
    intervals = []
    current = start
    for low, high, _ in gaps:
        if low < current or high > end:
            msg = (
                f"{where}: the averaged gap {low:.4f}-{high:.4f} eV overlaps another "
                f"gap or leaves the measured continuum ({start:.4f}-{end:.4f} eV)"
            )
            raise DataError(msg)
        if low > current:
            intervals.append((current, low))
        current = high
    if end > current:
        intervals.append((current, end))
    return intervals


def _bound_points(built: euv.Construction) -> list[SingularPoint]:
    """Return the resonances counted in the uncertainty as a bound, as singular points.

    Parameters
    ----------
    built : Construction
        The gas's construction.

    Returns
    -------
    list of SingularPoint
        One per pole of each ``[[uncertainty.bounds]]`` table, of kind ``bound``.
    """
    points = []
    for bound in built.config.get("uncertainty", {}).get("bounds", []):
        dataset = _catalogue.dataset(str(bound["dataset"]))
        for row in bound["rows"]:
            energy = float(dataset.abscissa_values()[dataset.rows.index(str(row))])
            points.append(
                SingularPoint(float(_wavelength(energy)), energy, "bound", dataset.key)
            )
    return points


def _structure(built: euv.Construction) -> SpectralStructure:
    """Return the structure record of a construction.

    Parameters
    ----------
    built : Construction
        The gas's construction.

    Returns
    -------
    SpectralStructure
        The record.

    Raises
    ------
    DataError
        If the structure is inconsistent: no listed line, or a step followed directly
        by a qualified interval without a guard.
    """
    where = f"data/gas/euv/{built.gas.value}.toml"
    structure = built.config.get("structure", {})
    guard = float(structure.get("guard_ev", 0.0))
    eta = float(structure["knot_eta"])
    by_label = {t.label: t.energy_ev for t in built.thresholds}
    onset = built.thresholds[0].energy_ev
    lines = tuple(
        SpectralLine(
            wavelength=float(_wavelength(x.energy_ev)),
            energy_ev=x.energy_ev,
            strength=x.strength,
            kind=x.kind,
            source=x.source,
            strength_sigma=x.strength_sigma,
            energy_sigma_ev=x.energy_sigma_ev,
        )
        for x in built.lines
    )
    listed = [x for x in lines if x.kind == "measured"]
    first, last = listed[0], listed[-1]
    averaged = _averaged_gaps(built, by_label)
    series_top = onset + guard
    if not (averaged and averaged[0][0] == onset) and guard <= 0:
        msg = f"{where}: a qualified interval would start at the step without a guard"
        raise DataError(msg)
    gaps = [
        Gap(
            lower=float(_wavelength(last.energy_ev)),
            upper=first.wavelength,
            kind="lines",
            real_part=True,
            absorption="none",
            reason="the listed lines, which carry no widths: the real part between "
            "them is given, the absorption is not",
            sources=tuple(dict.fromkeys(x.source for x in listed)),
        ),
        Gap(
            lower=float(_wavelength(series_top)),
            upper=last.wavelength,
            kind="series",
            real_part=False,
            absorption="none",
            reason="from the last listed line to the first threshold"
            + (" and the guard above its step" if guard > 0 else "")
            + ": infinitely many lines, which the model represents by "
            + (
                "one pseudo-line"
                if any(x.kind == "pseudo" for x in lines)
                else "a continued series"
            ),
            sources=(built.thresholds[0].sources[0],),
        ),
        *(g for _, _, g in averaged),
    ]
    intervals_ev = _qualified(series_top, built.last_measured_ev, averaged, where)
    knots = [
        SingularPoint(float(_wavelength(e)), float(e), "knot", s)
        for e, s in zip(
            built.continuum_energies_ev[1:], built.continuum_sources[1:], strict=True
        )
    ]
    singular = sorted(
        [
            *(
                SingularPoint(
                    x.wavelength, x.energy_ev, "pole", x.source, x.energy_sigma_ev
                )
                for x in lines
            ),
            SingularPoint(
                float(_wavelength(onset)),
                onset,
                "step",
                built.continuum_sources[0],
                built.thresholds[0].sigma_ev,
            ),
            *knots,
            *_bound_points(built),
        ],
        key=lambda p: p.energy_ev,
    )
    return SpectralStructure(
        gas=built.gas,
        model=f"euv/{built.gas.value}",
        first_resonance=first,
        thresholds=tuple(
            Threshold(
                wavelength=float(_wavelength(t.energy_ev)),
                energy_ev=t.energy_ev,
                label=t.label,
                sigma_ev=t.sigma_ev,
                sources=t.sources,
            )
            for t in built.thresholds
        ),
        lines=lines,
        singular_points=tuple(singular),
        gaps=tuple(sorted(gaps, key=lambda g: -g.upper)),
        intervals=tuple(
            (float(_wavelength(high)), float(_wavelength(low)))
            for low, high in reversed(intervals_ev)
        ),
        last_measured=float(_wavelength(built.last_measured_ev)),
        guard_ev=guard,
        knot_eta=eta,
    )


# ---- The classification an entry of the harmonic band shares (OEP 11, phase 7) ------


def _classify(
    structure: SpectralStructure,
    intervals: tuple[tuple[float, float], ...],
    wavelength: Float[np.ndarray, "*shape"],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return each wavelength's class, its gap's index and whether it is singular.

    Shared by the gases' entries and the ions' (:mod:`optmat.gas.models.euv_ions`):
    it reads only the structure record and the qualified intervals.

    Parameters
    ----------
    structure : SpectralStructure
        The entry's record (its gaps and singular points).
    intervals : tuple of tuple of float
        The entry's qualified intervals, m.
    wavelength : numpy.ndarray
        Vacuum wavelength, m.

    Returns
    -------
    tuple of numpy.ndarray
        The index into :data:`SUPPORT_KINDS`, the index into the gaps (-1 outside
        every gap), and the singular mask.
    """
    shape = np.shape(wavelength)
    flat = np.ravel(np.asarray(wavelength, dtype=float))
    kind = np.full(flat.shape, SUPPORT_KINDS.index("outside"))
    gap_index = np.full(flat.shape, -1)
    open_ = np.ones(flat.shape, dtype=bool)
    for gap_kind in GAP_KINDS:
        for i, gap in enumerate(structure.gaps):
            if gap.kind != gap_kind:
                continue
            inside = open_ & (flat >= gap.lower) & (flat <= gap.upper)
            kind[inside] = SUPPORT_KINDS.index(gap_kind)
            gap_index[inside] = i
            open_ &= ~inside
    for low, high in intervals:
        inside = open_ & (flat > low) & (flat < high)
        kind[inside] = SUPPORT_KINDS.index("qualified")
    stored = [
        p.wavelength for p in structure.singular_points if p.kind in {"pole", "step"}
    ]
    singular = np.isin(flat, stored)
    return kind.reshape(shape), gap_index.reshape(shape), singular.reshape(shape)


def _support(
    structure: SpectralStructure,
    intervals: tuple[tuple[float, float], ...],
    wavelength: Float[np.ndarray, "*shape"],
) -> Support:
    """Return the support of checked wavelengths (see :meth:`EUVModel.support`).

    Parameters
    ----------
    structure : SpectralStructure
        The entry's record.
    intervals : tuple of tuple of float
        The entry's qualified intervals, m.
    wavelength : numpy.ndarray
        Vacuum wavelength, m, already checked.

    Returns
    -------
    Support
        The mask, the class, what the absorption is and the singular points.
    """
    kind, gap_index, singular = _classify(structure, intervals, wavelength)
    names = np.array(SUPPORT_KINDS, dtype=object)[kind]
    absorption = np.full(np.shape(kind), "model", dtype=object)
    averaged = kind == SUPPORT_KINDS.index("averaged")
    absorption[averaged] = [structure.gaps[i].absorption for i in gap_index[averaged]]
    absorption[(kind == SUPPORT_KINDS.index("lines")) | singular] = "none"
    absorption[kind == SUPPORT_KINDS.index("series")] = "none"
    qualified = (kind == SUPPORT_KINDS.index("qualified")) & ~singular
    return Support(
        qualified=np.asarray(qualified),
        kind=np.asarray(names, dtype=object),
        absorption=absorption,
        singular=np.asarray(singular),
    )


def _unqualified(
    structure: SpectralStructure,
    intervals: tuple[tuple[float, float], ...],
    wavelength: Float[np.ndarray, "*shape"],
    entry: str,
) -> str | None:
    """Return the range warning's text, or None where every wavelength is qualified.

    The message names the first gap reached, with its kind, or says the wavelength is
    outside the gaps and intervals.

    Parameters
    ----------
    structure : SpectralStructure
        The entry's record.
    intervals : tuple of tuple of float
        The entry's qualified intervals, m.
    wavelength : numpy.ndarray
        Vacuum wavelength, m.
    entry : str
        The entry's name and species, as the message names them.

    Returns
    -------
    str or None
        The message.
    """
    kind, gap_index, singular = _classify(structure, intervals, wavelength)
    given = ~np.isnan(wavelength)
    unqualified = given & ((kind != SUPPORT_KINDS.index("qualified")) | singular)
    if not np.any(unqualified):
        return None
    in_gap = gap_index[unqualified & (gap_index >= 0)]
    if in_gap.size:
        gap = structure.gaps[int(in_gap[0])]
        where = (
            f"in its {gap.kind} gap {gap.lower * 1e9:.5g}-{gap.upper * 1e9:.5g} nm"
            f" (absorption: {gap.absorption})"
        )
    else:
        where = "outside its qualified intervals and gaps"
    return (
        f"{entry} evaluated {where}; qualified in "
        f"{_validity.describe(intervals)}, open intervals"
    )


def _masks(
    structure: SpectralStructure,
    intervals: tuple[tuple[float, float], ...],
    wavelength: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Return where the complex value and where the real part are NaN, flat.

    Parameters
    ----------
    structure : SpectralStructure
        The entry's record.
    intervals : tuple of tuple of float
        The entry's qualified intervals, m.
    wavelength : numpy.ndarray
        Vacuum wavelength, m.

    Returns
    -------
    tuple of numpy.ndarray
        NaN for both parts (``lines`` and ``series`` gaps, singular points), and NaN
        for the real part (``series`` gaps, singular points).
    """
    kind, _, singular = _classify(structure, intervals, wavelength)
    kind, singular = np.ravel(kind), np.ravel(singular)
    series = kind == SUPPORT_KINDS.index("series")
    lines = kind == SUPPORT_KINDS.index("lines")
    return series | lines | singular, series | singular


@dataclass(frozen=True)
class EUVModel(Model):
    """A gas's complex polarizability above the first resonance (OEP 10).

    Built from a measured oscillator-strength distribution (:mod:`optmat.gas.euv`),
    with qualified intervals and the gaps between them (:attr:`gaps`). The value is
    the refractive polarizability, with the magnetic term where the gas's
    configuration gives one. The refractivity virial term is not applied: it is
    curated at optical wavelengths.

    Attributes
    ----------
    distribution : OscillatorDistribution
        The constrained distribution.
    chi0_au : float
        The magnetic susceptibility added to the electric polarizability, atomic units.
    factor : float
        The scale the constraint applied to the measured continuum.
    structure : SpectralStructure
        The lines, thresholds, singular points and gaps.
    uncertainty_inputs : UncertaintyInputs
        What its uncertainty is computed from (OEP 10, section 4.3).

    Examples
    --------
    >>> from optmat.gas.models.registry import model
    >>> m = model("euv/Ar")
    >>> m.status
    'provisional'
    >>> [g.kind for g in m.gaps][:3]
    ['lines', 'series', 'averaged']
    """

    distribution: euv.OscillatorDistribution = field(kw_only=True, repr=False)
    chi0_au: float = field(kw_only=True, default=0.0)
    factor: float = field(kw_only=True, default=1.0)
    structure: SpectralStructure = field(kw_only=True, repr=False)
    uncertainty_inputs: euv_uncertainty.UncertaintyInputs = field(
        kw_only=True, repr=False
    )

    EVALUATION_VERSION: ClassVar[int] = 1
    EVALUATES_THROUGH: ClassVar[tuple[str, ...]] = (
        *Model.EVALUATES_THROUGH,
        "optmat.gas.euv",
        "optmat.gas.models.euv_uncertainty",
    )
    INPUTS: ClassVar[tuple[str, ...]] = ()
    DERIVED: ClassVar[tuple[str, ...]] = ("intervals", "wavelength_range")

    @property
    def gaps(self) -> tuple[Gap, ...]:
        """The gaps, by energy (:class:`Gap`).

        Returns
        -------
        tuple of Gap
            The ``lines`` and ``series`` gaps and the ``averaged`` ones.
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

    @property
    def refractivity_virial(self) -> float:  # pyright: ignore[reportIncompatibleVariableOverride]
        """The refractivity virial ratio, zero: it is curated at optical wavelengths.

        Returns
        -------
        float
            0, m^3/mol.
        """
        return 0.0

    def _sources(self) -> tuple[str, ...]:
        """Return the source records the model rests on.

        Returns
        -------
        tuple of str
            The records of its lines, continuum, thresholds and constraint.
        """
        names = {x.source.split("/")[0].split(" ")[0] for x in self.structure.lines}
        names |= {p.source.split("/")[0] for p in self.structure.singular_points}
        for t in self.structure.thresholds:
            names |= {s.split("/")[0] for s in t.sources}
        return tuple(sorted(names))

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
            The index into :data:`SUPPORT_KINDS`, the index into :attr:`gaps` (-1
            outside every gap), and the singular mask.
        """
        return _classify(self.structure, self.intervals, wavelength)

    def support(self, wavelength: ArrayLike | float) -> Support:
        """Return where the entry is a model of the atom, evaluating nothing.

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

        Examples
        --------
        >>> from optmat.gas.models.registry import model
        >>> s = model("euv/Ar").support([13.95e-9 * 0 + 88.9e-9, 50e-9])
        >>> s.kind.tolist(), s.qualified.tolist()
        (['lines', 'qualified'], [False, True])
        """
        wavelength = _validity.checked_wavelength(wavelength, self.name, static=True)
        return _support(self.structure, self.intervals, wavelength)

    def _check_range(self, wavelength: Float[np.ndarray, "*shape"]) -> None:
        """Warn when any wavelength is not strictly inside a qualified interval.

        The message names the first gap reached, with its kind, or says the
        wavelength is outside the gaps and intervals.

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

    def _omega_au(self, wavelength: np.ndarray) -> np.ndarray:
        """Return photon energies, hartree, flat.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            ``2 pi c / lambda`` in atomic units, flattened. A wavelength that is not
            a stored pole or step but converts to one's energy exactly is moved one
            unit in the last place to the side it lies on, so that its value is the
            finite one next to the point.
        """
        flat = np.ravel(np.asarray(wavelength, dtype=float))
        omega = np.ravel(angular_frequency_au(flat))
        d = self.distribution
        stored_au = np.append(d.line_energies, d.threshold)
        stored = np.append(
            [x.wavelength for x in self.structure.lines],
            self.structure.thresholds[0].wavelength,
        )
        coincident = np.isin(omega, stored_au) & ~np.isin(flat, stored)
        if np.any(coincident):
            k = np.argmax(omega[coincident, None] == stored_au[None, :], axis=1)
            below = flat[coincident] > stored[k]
            omega[coincident] = np.nextafter(
                omega[coincident], np.where(below, 0.0, np.inf)
            )
        return omega

    def _masks(self, wavelength: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return where the complex value and where the real part are NaN, flat.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        tuple of numpy.ndarray
            NaN for both parts (``lines`` and ``series`` gaps, singular points), and
            NaN for the real part (``series`` gaps, singular points).
        """
        return _masks(self.structure, self.intervals, wavelength)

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
        real, imaginary = self.distribution.complex_polarizability_au(
            self._omega_au(wavelength)
        )
        none, _ = self._masks(wavelength)
        alpha = ((real + self.chi0_au) + 1j * imaginary) * AU_POLARIZABILITY
        alpha[none] = complex(math.nan, math.nan)
        return alpha.reshape(np.shape(wavelength))

    def _polarizability(
        self, wavelength: Float[np.ndarray, "*shape"]
    ) -> Float[np.ndarray, "*shape"]:
        """Return the real part, given between the lines; NaN in a series gap.

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            C m^2/V.
        """
        real, _ = self.distribution.complex_polarizability_au(
            self._omega_au(wavelength)
        )
        _, none = self._masks(wavelength)
        value = (real + self.chi0_au) * AU_POLARIZABILITY
        value[none] = math.nan
        return value.reshape(np.shape(wavelength))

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
            qualified intervals, naming the gap, and
            (:class:`~optmat.exceptions.ModelAbsorptionWarning`) where the imaginary
            part is not negligible; True by default.

        Returns
        -------
        numpy.ndarray
            Polarizability, C m^2/V (the real part; NaN in a ``series`` gap and at a
            pole or step), the shape of ``wavelength``.

        Raises
        ------
        ArgumentError
            If a wavelength is zero or negative.

        Warns
        -----
        ModelRangeWarning
            If ``warn`` and any wavelength is not strictly inside a qualified interval.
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
                    "(use complex_polarizability or refractive_index)"
                )
                warnings.warn(msg, ModelAbsorptionWarning, stacklevel=2)
        return real

    def _dcomplex_polarizability_domega(
        self, wavelength: Float[np.ndarray, "*shape"]
    ) -> Complex[np.ndarray, "*shape"]:
        """Return d alpha / d omega, analytically; NaN where alpha is not given.

        Within the relative distance :attr:`SpectralStructure.knot_eta` of a knot the
        mean of the two sides at that distance (OEP 10, section 4.4).

        Parameters
        ----------
        wavelength : numpy.ndarray
            Vacuum wavelength, m.

        Returns
        -------
        numpy.ndarray
            C m^2 V^-1 s (complex).
        """
        real, imaginary = self.distribution.dcomplex_polarizability_domega_au(
            self._omega_au(wavelength), knot_eta=self.structure.knot_eta
        )
        none, _ = self._masks(wavelength)
        scale = AU_POLARIZABILITY / AU_ANGULAR_FREQUENCY
        value = (real + 1j * imaginary) * scale
        value[none] = complex(math.nan, math.nan)
        return value.reshape(np.shape(wavelength))

    def absorption_cross_section(
        self, wavelength: ArrayLike | float, *, warn: bool = True
    ) -> Float[np.ndarray, "*shape"]:
        """Return the absorption cross-section, ``omega Im alpha / (eps0 c)``.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m.
        warn : bool, optional
            Warn outside the qualified intervals (see
            :meth:`~optmat.gas.models.base.Model.complex_polarizability`).

        Returns
        -------
        numpy.ndarray
            Cross-section per atom, m^2; NaN in a ``lines`` or ``series`` gap and at a
            pole or step, zero below the threshold outside the gaps, the shape of
            ``wavelength``.

        Raises
        ------
        ArgumentError
            If a wavelength is zero or negative.

        Examples
        --------
        >>> from optmat.gas.models.registry import model
        >>> sigma = model("euv/He").absorption_cross_section(40e-9)
        >>> f"{float(sigma) * 1e22:.2f} Mb"
        '5.12 Mb'
        """
        alpha = self.complex_polarizability(wavelength, warn=warn)
        omega = 2 * np.pi * C / np.asarray(wavelength, dtype=float)
        return np.asarray(omega * np.imag(alpha) / (EPS0 * C))

    # ---- OEP 10, phase 2: the uncertainty ------------------------------------------

    def polarizability_uncertainty(
        self,
        wavelength: ArrayLike | float,
        *,
        correlation_length: float | None = None,
        warn: bool = True,
    ) -> euv_uncertainty.PolarizabilityUncertainty:
        """Return the standard uncertainty of the complex polarizability, by component.

        The least-variance estimator that takes the static polarizability as one more
        datum, with the pseudo-line's position integrated over and the known offset
        of the central value counted (OEP 10, section 4.3;
        :mod:`optmat.gas.models.euv_uncertainty`). It is an uncertainty of the atom's
        response only where :meth:`support` is ``qualified``; in an ``averaged`` gap
        it is that of the band mean or the background the gap supplies.

        Parameters
        ----------
        wavelength : array_like or float
            Vacuum wavelength, m, positive and finite.
        correlation_length : float, optional
            The correlation length of the continuum's relative error, in ``ln E``;
            the configuration's (1) by default.
        warn : bool, optional
            Warn (:class:`~optmat.exceptions.ModelRangeWarning`) where a wavelength is
            not strictly inside a qualified interval; True by default.

        Returns
        -------
        PolarizabilityUncertainty
            The standard uncertainties of the two parts (C m^2/V; NaN where a part is
            not given; both infinite at a stored pole or step; the real part's
            infinite at a stored ``bound`` point and at the first measured energy of
            a gas whose autoionising region is filled), their correlation, the
            components and the offset, each the shape of ``wavelength``.

        Raises
        ------
        ArgumentError
            If a wavelength is not positive and finite, or the correlation length is
            not.

        Warns
        -----
        ModelRangeWarning
            If ``warn`` and any wavelength is not strictly inside a qualified interval.

        Examples
        --------
        >>> from optmat.gas.models.registry import model
        >>> u = model("euv/He").polarizability_uncertainty(24.8e-9)  # 50 eV
        >>> bool(u.real < 1e-2 * abs(model("euv/He").complex_polarizability(24.8e-9)))
        True
        """
        length = euv_uncertainty.checked_length(
            self.uncertainty_inputs.correlation_length
            if correlation_length is None
            else float(correlation_length)
        )
        wavelength = _validity.checked_wavelength(wavelength, self.name, static=False)
        if warn:
            self._check_range(wavelength)
        shape = np.shape(wavelength)
        flat = np.ravel(wavelength)
        kind, _, singular = self._classes(flat)
        series = kind == SUPPORT_KINDS.index("series")
        lines = kind == SUPPORT_KINDS.index("lines")
        given = ~(series | singular | np.isnan(flat))
        names, components, offset = euv_uncertainty.evaluate(
            self, self._omega_au(flat[given]), length
        )
        # Each part scaled on its own: an infinite part times a complex scale would
        # spill NaN into the other.
        re_full = np.full((len(flat), len(names)), math.nan)
        im_full = np.full((len(flat), len(names)), math.nan)
        re_full[given] = np.real(components) * AU_POLARIZABILITY
        im_full[given] = np.imag(components) * AU_POLARIZABILITY
        re_shift = np.full(len(flat), math.nan)
        im_shift = np.full(len(flat), math.nan)
        re_shift[given] = np.real(offset) * AU_POLARIZABILITY
        im_shift[given] = np.imag(offset) * AU_POLARIZABILITY
        im_full[lines], im_shift[lines] = math.nan, math.nan
        full = np.empty(re_full.shape, dtype=complex)
        full.real, full.imag = re_full, im_full
        shift = np.empty(re_shift.shape, dtype=complex)
        shift.real, shift.imag = re_shift, im_shift
        real = np.sqrt(np.sum(re_full**2, axis=1) + re_shift**2)
        imag = np.sqrt(np.sum(im_full**2, axis=1) + im_shift**2)
        real[singular], imag[singular] = math.inf, math.inf
        # A resonance counted as a bound has no absorption in the model: only the real
        # part's uncertainty has a pole there.
        bound = [
            p.wavelength for p in self.structure.singular_points if p.kind == "bound"
        ]
        real[np.isin(flat, bound)] = math.inf
        with np.errstate(divide="ignore", invalid="ignore"):
            # An infinite part (the fill at the first measured energy) times a zero
            # component is NaN: the correlation is then not stated.
            covariance = np.sum(re_full * im_full, axis=1) + re_shift * im_shift
            correlation = covariance / (real * imag)
        correlation[~np.isfinite(correlation)] = math.nan
        return euv_uncertainty.PolarizabilityUncertainty(
            real=real.reshape(shape),
            imag=imag.reshape(shape),
            correlation=correlation.reshape(shape),
            components={n: full[:, i].reshape(shape) for i, n in enumerate(names)},
            offset=shift.reshape(shape),
            correlation_length=length,
        )

    def dipole_sum(
        self, order: float, *, correlation_length: float | None = None
    ) -> euv_uncertainty.DipoleSum:
        """Return a dipole sum ``S(k)`` of the distribution, with its uncertainty.

        The same estimator as :meth:`polarizability_uncertainty` (OEP 10, section
        4.3), for the moments that test the low-energy weighting of the distribution
        against ab initio values.

        Parameters
        ----------
        order : float
            ``k``, below 2.5 (the ``E^-3.5`` tail).
        correlation_length : float, optional
            In ``ln E``; the configuration's by default.

        Returns
        -------
        DipoleSum
            The sum of the electric distribution (atomic units) and its standard
            uncertainty.

        Raises
        ------
        ArgumentError
            If the order is not below 2.5, or the correlation length is not positive
            and finite.

        Examples
        --------
        >>> from optmat.gas.models.registry import model
        >>> s = model("euv/He").dipole_sum(-4)
        >>> round(s.value, 3), s.uncertainty < 0.01
        (1.544, True)
        """
        if not float(order) < euv._TAIL_EXPONENT - 1:
            msg = f"{self.name}: S(k) needs k < 2.5, got {order}"
            raise ArgumentError(msg)
        length = euv_uncertainty.checked_length(
            self.uncertainty_inputs.correlation_length
            if correlation_length is None
            else float(correlation_length)
        )
        return euv_uncertainty.dipole_sum(self, float(order), length)


def _entry(gas: Gas) -> EUVModel:
    """Build one gas's registry entry.

    Parameters
    ----------
    gas : Gas
        The species.

    Returns
    -------
    EUVModel
        The entry ``euv/<gas>``.
    """
    built = euv.construction(gas)
    structure = _structure(built)
    status, reason = parse_status(
        built.config, f"data/gas/euv/{gas.value}.toml", default="untested"
    )
    intervals = structure.intervals
    return EUVModel(
        gas=gas,
        name=f"euv/{gas.value}",
        citation=str(built.config["description"]),
        wavelength_range=(intervals[0][0], intervals[-1][1]),
        kind="distribution",
        intervals=intervals,
        distribution=built.distribution,
        chi0_au=built.chi0_au,
        factor=built.factor,
        structure=structure,
        uncertainty_inputs=euv_uncertainty.uncertainty_inputs(built),
        status=status,
        status_reason=reason,
    )


@functools.cache
def euv_entries() -> dict[str, EUVModel]:
    """Return every EUV entry, by name.

    Returns
    -------
    dict of str to EUVModel
        ``euv/<gas>`` for every gas with a configuration in ``data/gas/euv``.
    """
    gases = sorted(p.stem for p in (GAS_DATA_DIRECTORY / "euv").glob("*.toml"))
    return {f"euv/{g}": euv_entry(f"euv/{g}") for g in gases}


@functools.cache
def euv_entry(name: str) -> EUVModel:
    """Return one EUV entry by name, building only that gas.

    Parameters
    ----------
    name : str
        ``euv/<gas>``.

    Returns
    -------
    EUVModel
        The entry.

    Raises
    ------
    KeyError
        If no gas has an EUV configuration of that name.
    """
    prefix, _, gas = name.partition("/")
    path = GAS_DATA_DIRECTORY / "euv" / f"{gas}.toml"
    if prefix != "euv" or not path.is_file():
        raise KeyError(name)
    return _entry(as_gas(gas))
