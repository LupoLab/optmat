# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""The uncertainty of the EUV entries' complex polarizability (OEP 10, section 4.3).

The distribution of an entry ``euv/<gas>`` rests on ingredients :math:`p_j` with prior
standard uncertainties :math:`u_j`: the measured continuum (a relative error
:math:`\varepsilon(E)` correlated between two energies as
:math:`\exp(-|\ln E/E'|/\ell)`), the line strengths and positions, the discrete total,
scales on helium's continued series and resonance terms, the fill of the autoionising
region, the scattering factors above the last measured energy, and the static
polarizability :math:`\alpha_0` to which the measured continuum is constrained. With
:math:`a_j = \partial\alpha/\partial p_j` and :math:`g_j = \partial S(-2)/\partial p_j`,
the least-variance estimator that takes :math:`\alpha_0` as one more datum has the gain

.. math::

   K(\omega) = \frac{a(\omega)^{\mathsf T}\Sigma g}{V},\qquad
   V = g^{\mathsf T}\Sigma g + u^2(\alpha_0),

and components :math:`D_j = u_j (a_j - K g_j)` and :math:`u(\alpha_0) K`, whose squares
sum to :math:`a^{\mathsf T}\Sigma a - (a^{\mathsf T}\Sigma g)^2/V`. The continuum's
correlated error is expanded in independent modes first. The position of the
pseudo-line, uniform from the last listed line to the first threshold, is integrated
by a Gauss-Legendre rule through the same estimator, with the static readjustment
counted once; its mean and the difference of the released single-factor value from the
least-variance one are a known offset, counted in the uncertainty. The real and the
imaginary part each have their own gain (``K`` is complex).
"""

import math
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any, Final

import numpy as np
from jaxtyping import Complex, Float

from optmat import _catalogue
from optmat.exceptions import ArgumentError, DataError
from optmat.gas import euv

__all__ = [
    "EVALUATION_VERSION",
    "INGREDIENT_KINDS",
    "DipoleSum",
    "Ingredient",
    "PolarizabilityUncertainty",
    "UncertaintyInputs",
    "checked_length",
    "dipole_sum",
    "evaluate",
    "uncertainty_inputs",
]

EVALUATION_VERSION: Final = 1
"""Raised whenever the evaluation of an uncertainty changes its output."""

INGREDIENT_KINDS: Final = (
    "strength",
    "position",
    "scale",
    "bound",
    "fill",
    "tail",
    "reference",
)
"""The kinds of linear ingredient (:class:`Ingredient`), beside the continuum."""


@dataclass(frozen=True)
class Ingredient:
    """One linear ingredient of an EUV entry's uncertainty, as curated.

    Attributes
    ----------
    name : str
        Its name, the key of its component.
    kind : str
        :data:`INGREDIENT_KINDS`: ``strength`` (one line's oscillator strength,
        ``sigma`` absolute), ``position`` (one line's energy, ``sigma`` in eV),
        ``scale`` (one relative scale on several poles), ``bound`` (poles that are
        not in the model, ``sigma`` relative to their whole strength), ``fill`` (the
        density from the first threshold to the first measured energy, relative),
        ``tail`` (the density above the last measured energy, relative) or
        ``reference`` (the static polarizability the continuum is constrained to,
        atomic units).
    sigma : float
        The standard uncertainty, in the unit the kind gives.
    reading : str
        How the source's statement became a standard uncertainty: ``stated`` (a
        stated uncertainty, a level not stated read as one standard deviation),
        ``grade limit`` (a NIST grade's limit), ``resolution`` (a printed
        resolution), ``choice``, ``spread`` (the difference between two sources),
        ``bound`` (a uniform distribution) or ``computed``.
    source : str
        The dataset, record or reason it rests on.
    lines : tuple of int
        The indices of the model's poles it acts on, for ``strength``, ``position``
        and ``scale``.
    energies_ev : tuple of float
        For ``bound``: the poles' energies, eV; for ``fill``: the interval, eV.
    strengths : tuple of float
        For ``bound``: the poles' strengths.
    """

    name: str
    kind: str
    sigma: float
    reading: str
    source: str
    lines: tuple[int, ...] = ()
    energies_ev: tuple[float, ...] = ()
    strengths: tuple[float, ...] = ()


@dataclass(frozen=True)
class UncertaintyInputs:
    """Everything an EUV entry's uncertainty is computed from.

    Attributes
    ----------
    correlation_length : float
        The default correlation length ``ell`` of the continuum's relative error,
        in ``ln E``.
    node_energies_ev : numpy.ndarray
        The nodes of the continuum's relative error, eV, from the first threshold to
        the last measured energy.
    node_sigma : numpy.ndarray
        The continuum's relative standard uncertainty at each node.
    continuum_reading : str
        How it was read (see :attr:`Ingredient.reading`).
    continuum_source : str
        The datasets it comes from.
    normalisation_ev : float
        Where the lines share the continuum's normalisation, eV; NaN if they do not.
    position_nodes : int
        The Gauss-Legendre nodes over the pseudo-line's position; 0 without one.
    position_interval_ev : tuple of float
        The pseudo-line's interval, eV: the last listed line and the first threshold.
    measured_rows : int
        The tabulated energies of the distribution up to the last measured one; the
        scattering factors above.
    region_rows : int
        The tabulated energies the constraint scales (those below its upper end).
    ingredients : tuple of Ingredient
        The other linear ingredients.
    """

    correlation_length: float
    node_energies_ev: Float[np.ndarray, " nodes"] = field(repr=False)
    node_sigma: Float[np.ndarray, " nodes"] = field(repr=False)
    continuum_reading: str
    continuum_source: str
    normalisation_ev: float
    position_nodes: int
    position_interval_ev: tuple[float, float]
    measured_rows: int
    region_rows: int
    ingredients: tuple[Ingredient, ...] = field(repr=False)


@dataclass(frozen=True)
class PolarizabilityUncertainty:
    """The standard uncertainty of an EUV entry's complex polarizability.

    Attributes
    ----------
    real, imag : numpy.ndarray
        The standard uncertainties of the real and imaginary parts, C m^2/V, the shape
        of the wavelength: NaN where the part is not given (both in a ``series`` gap,
        the imaginary part in a ``lines`` gap); both infinite at a stored pole or step.
        The real part's is also infinite at two kinds of point where the value is
        finite: a stored ``bound`` point (a resonance not in the model, counted as a
        bound: helium's second complex, inside its ``averaged`` gap), and the first
        measured energy of argon, krypton, xenon and neon, which the structure record
        lists as a knot. There the fill, a constant density from the first threshold,
        stops, and its contribution diverges logarithmically; the point lies in the
        gas's ``averaged`` gap.
    correlation : numpy.ndarray
        The correlation between the two parts, per wavelength (NaN where either is
        not finite or zero).
    components : Mapping of str to numpy.ndarray
        One signed complex component per independent ingredient (C m^2/V): the
        continuum's modes, the other ingredients, the static polarizability and one
        per node of the rule over the pseudo-line's position. The sum of the
        products of the components at two wavelengths, real and imaginary parts
        taken separately, plus the products of the offsets, is the covariance.
    offset : numpy.ndarray
        The known offset of the central value from the least-variance estimate
        (complex, C m^2/V), counted in :attr:`real` and :attr:`imag` and fully
        correlated between wavelengths with its sign.
    correlation_length : float
        The correlation length used, in ``ln E``.
    """

    real: Float[np.ndarray, "*shape"]
    imag: Float[np.ndarray, "*shape"]
    correlation: Float[np.ndarray, "*shape"]
    components: Mapping[str, Complex[np.ndarray, "*shape"]] = field(repr=False)
    offset: Complex[np.ndarray, "*shape"]
    correlation_length: float


@dataclass(frozen=True)
class DipoleSum:
    """A dipole sum of an EUV entry's distribution, with its standard uncertainty.

    Attributes
    ----------
    order : float
        ``k`` of ``S(k)``.
    value : float
        The sum, atomic units (the electric polarizability's distribution, without
        the magnetic term).
    uncertainty : float
        Its standard uncertainty by the same estimator, offset included, atomic units.
    offset : float
        The known offset of the value from the least-variance estimate.
    correlation_length : float
        The correlation length used.
    """

    order: float
    value: float
    uncertainty: float
    offset: float
    correlation_length: float


def _relative_sigma(dataset_key: str) -> tuple[np.ndarray, np.ndarray]:
    """Return a continuum dataset's energies and relative standard uncertainties.

    Parameters
    ----------
    dataset_key : str
        The dataset.

    Returns
    -------
    tuple of numpy.ndarray
        Energies, eV, and the stated relative standard uncertainty at each (NaN where
        none is stated).
    """
    dataset = _catalogue.dataset(dataset_key)
    values = dataset.scaled_values()
    return dataset.abscissa_values(), dataset.standard_uncertainty() / np.abs(values)


def _continuum_inputs(
    built: euv.Construction, table: Mapping[str, Any], where: str
) -> tuple[np.ndarray, np.ndarray, str, str]:
    """Return the continuum's nodes and their relative standard uncertainties.

    Parameters
    ----------
    built : Construction
        The gas's construction.
    table : Mapping
        The ``[uncertainty]`` table.
    where : str
        The configuration, for errors.

    Returns
    -------
    tuple
        Node energies (eV), relative standard uncertainties, the reading and the
        source.

    Raises
    ------
    DataError
        If a continuum's accuracy is neither stated nor configured.
    """
    energies, sigmas, readings, sources = [], [], [], []
    for entry in table["continuum"]:
        e, s = _relative_sigma(str(entry["dataset"]))
        if "relative" in entry:
            s = np.full(len(e), float(entry["relative"]))
        if not np.all(np.isfinite(s)):
            msg = f"{where}: {entry['dataset']} states no accuracy and none is given"
            raise DataError(msg)
        energies.append(e)
        sigmas.append(s)
        readings.append(str(entry.get("reading", "stated")))
        sources.append(str(entry["dataset"]))
    measured_e, measured_s = np.concatenate(energies), np.concatenate(sigmas)
    low = math.log(built.thresholds[0].energy_ev)
    high = math.log(built.last_measured_ev)
    count = math.ceil((high - low) / float(table["node_spacing"]) - 1e-9) + 1
    nodes = np.exp(np.linspace(low, high, count))
    # Each node takes the stated accuracy of the measured row nearest it in ln E.
    nearest = np.argmin(np.abs(np.log(nodes[:, None] / measured_e[None, :])), axis=1)
    return nodes, measured_s[nearest], ", ".join(readings), ", ".join(sources)


def _tail_sigma(built: euv.Construction) -> tuple[float, str]:
    """Return the scattering factors' relative difference from the data at the join.

    Parameters
    ----------
    built : Construction
        The gas's construction.

    Returns
    -------
    tuple
        ``|g_henke / g_measured - 1|`` at the last measured energy, the scattering
        factors interpolated linearly in log-log, and the source.
    """
    entry = next(e for e in built.config["continuum"] if "henke" in e)
    henke = euv._continuum_part({"henke": entry["henke"]}, built.gas)
    last = built.last_measured_ev
    energies = built.continuum_energies_ev
    i = int(np.flatnonzero(energies == last)[0])
    measured = built.distribution.continuum_density[i] / built.factor
    log_g = np.interp(math.log(last), np.log(henke.energies_ev), np.log(henke.density))
    return abs(math.exp(log_g) / measured - 1.0), henke.source


def uncertainty_inputs(built: euv.Construction) -> UncertaintyInputs:
    """Return an EUV entry's uncertainty inputs from its configuration.

    Parameters
    ----------
    built : Construction
        The gas's construction (:func:`optmat.gas.euv.construction`).

    Returns
    -------
    UncertaintyInputs
        The inputs (OEP 10, section 4.3).

    Raises
    ------
    DataError
        If the configuration has no ``[uncertainty]`` table, or a line's strength or
        position, or the constraint's target, states no uncertainty.
    """
    where = f"data/gas/euv/{built.gas.value}.toml"
    if "uncertainty" not in built.config:
        msg = f"{where}: no [uncertainty] table"
        raise DataError(msg)
    table = built.config["uncertainty"]
    nodes, node_sigma, reading, source = _continuum_inputs(built, table, where)
    ingredients: list[Ingredient] = []
    lines = built.lines
    for i, line in enumerate(lines):
        if line.kind not in {"measured", "pseudo"}:
            continue
        label = f"line {line.energy_ev:.6g} eV"
        if not math.isfinite(line.strength_sigma):
            msg = f"{where}: the strength of the {label} states no uncertainty"
            raise DataError(msg)
        ingredients.append(
            Ingredient(
                name=f"{label} strength",
                kind="strength",
                sigma=line.strength_sigma,
                reading="grade limit" if line.grade else "stated",
                source=line.source,
                lines=(i,),
            )
        )
        if line.kind == "measured":
            if not math.isfinite(line.energy_sigma_ev):
                msg = f"{where}: the position of the {label} states no uncertainty"
                raise DataError(msg)
            ingredients.append(
                Ingredient(
                    name=f"{label} position",
                    kind="position",
                    sigma=line.energy_sigma_ev,
                    reading="resolution"
                    if "line_position_sigma_ev" in table
                    else "stated",
                    source=line.source,
                    lines=(i,),
                )
            )
    for scale in table.get("scales", []):
        members = tuple(i for i, x in enumerate(lines) if x.kind == scale["lines"])
        ingredients.append(
            Ingredient(
                name=f"{scale['lines']} scale",
                kind="scale",
                sigma=float(scale["relative"]),
                reading=str(scale["reading"]),
                source=str(scale["reason"]),
                lines=members,
            )
        )
    for bound in table.get("bounds", []):
        dataset = _catalogue.dataset(str(bound["dataset"]))
        rows = [dataset.rows.index(str(r)) for r in bound["rows"]]
        ingredients.append(
            Ingredient(
                name=f"bound {dataset.key}",
                kind="bound",
                # Uniform between nothing and the whole: its root mean square about
                # the model's value, nothing, is 1/sqrt(3) of the whole.
                sigma=1.0 / math.sqrt(3.0),
                reading="bound",
                source=str(bound["reason"]),
                energies_ev=tuple(float(dataset.abscissa_values()[r]) for r in rows),
                strengths=tuple(float(dataset.scaled_values()[r]) for r in rows),
            )
        )
    if "fill" in table:
        fill = table["fill"]
        low, high = float(fill["low"]), float(fill["high"])
        ingredients.append(
            Ingredient(
                name="fill",
                kind="fill",
                # Uniform between low and high times the present fill.
                sigma=(high - low) / math.sqrt(12.0),
                reading="choice",
                source=str(fill["reason"]),
                energies_ev=(
                    float(built.continuum_energies_ev[0]),
                    float(built.continuum_energies_ev[1]),
                ),
            )
        )
    if table.get("tail", False):
        sigma, henke = _tail_sigma(built)
        ingredients.append(
            Ingredient(
                name="tail", kind="tail", sigma=sigma, reading="computed", source=henke
            )
        )
    constraint = built.config["constraint"]
    target = _catalogue.dataset(str(constraint["dataset"]))
    row = target.rows.index(str(constraint["row"]))
    sigma0 = float(target.standard_uncertainty()[row])
    if not math.isfinite(sigma0):
        msg = f"{where}: the constraint's target states no uncertainty"
        raise DataError(msg)
    ingredients.append(
        Ingredient(
            name="static polarizability",
            kind="reference",
            sigma=sigma0,
            reading="stated",
            source=target.key,
        )
    )
    normalisation = table.get("normalisation", {})
    listed = [x for x in lines if x.kind == "measured"]
    pseudo = any(x.kind == "pseudo" for x in lines)
    return UncertaintyInputs(
        correlation_length=float(table["correlation_length"]),
        node_energies_ev=nodes,
        node_sigma=node_sigma,
        continuum_reading=reading,
        continuum_source=source,
        normalisation_ev=float(normalisation.get("energy_ev", math.nan)),
        position_nodes=int(table.get("position_nodes", 0)) if pseudo else 0,
        position_interval_ev=(
            (listed[-1].energy_ev, built.thresholds[0].energy_ev)
            if pseudo
            else (math.nan, math.nan)
        ),
        measured_rows=int(
            np.sum(built.continuum_energies_ev <= built.last_measured_ev)
        ),
        region_rows=int(
            np.sum(
                built.distribution.continuum_energies
                < float(constraint["region_max_ev"]) / euv.EV_PER_HARTREE
            )
        ),
        ingredients=tuple(ingredients),
    )


# ---- the estimator ----------------------------------------------------------------


@dataclass(frozen=True)
class _Linear:
    """The scaled sensitivities of the linear ingredients.

    Attributes
    ----------
    names : tuple of str
        One per column.
    values : numpy.ndarray
        ``u_j d(observable)/dp_j`` (observables x ingredients), complex for the
        polarizability, real for a dipole sum.
    static : numpy.ndarray
        ``u_j dS(-2)/dp_j`` (ingredients).
    sigma0 : float
        The standard uncertainty of the static polarizability, atomic units.
    """

    names: tuple[str, ...]
    values: np.ndarray
    static: np.ndarray
    sigma0: float


def _hats(energies: np.ndarray, nodes: np.ndarray) -> np.ndarray:
    """Return the linear-in-ln E interpolation functions of the nodes at energies.

    Parameters
    ----------
    energies : numpy.ndarray
        Energies, any positive unit.
    nodes : numpy.ndarray
        The nodes, the same unit, ascending.

    Returns
    -------
    numpy.ndarray
        Energies x nodes; constant beyond the first and the last node (the end
        nodes' functions are 1 there).
    """
    x = np.log(np.clip(energies, nodes[0], nodes[-1]))
    grid = np.log(nodes)
    return np.stack(
        [np.interp(x, grid, np.eye(len(nodes))[r]) for r in range(len(nodes))], axis=1
    )


def _modes(
    inputs: UncertaintyInputs, correlation_length: float
) -> tuple[np.ndarray, np.ndarray]:
    """Return the continuum's independent modes, on the nodes.

    Parameters
    ----------
    inputs : UncertaintyInputs
        The inputs.
    correlation_length : float
        ``ell``, in ``ln E``.

    Returns
    -------
    tuple of numpy.ndarray
        The modes as node values (nodes x modes), whose outer products sum to the
        prior covariance of the nodes, and their indices.
    """
    x = np.log(inputs.node_energies_ev)
    with np.errstate(divide="ignore"):
        correlation = np.exp(-np.abs(x[:, None] - x[None, :]) / correlation_length)
    sigma = inputs.node_sigma
    covariance = sigma[:, None] * correlation * sigma[None, :]
    eigenvalues, vectors = np.linalg.eigh(covariance)
    # The covariance is positive semi-definite; rounding can make its smallest
    # eigenvalues slightly negative, which carry nothing.
    modes = vectors * np.sqrt(np.clip(eigenvalues, 0.0, None))[None, :]
    return modes, np.arange(len(eigenvalues))


def _pole_terms(
    energies: np.ndarray, omega: np.ndarray, orders: tuple[float, ...]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return ``1/(E_k^2 - omega^2)``, its ``E_k`` derivative and ``E_k^k``.

    Parameters
    ----------
    energies : numpy.ndarray
        Pole energies, hartree.
    omega : numpy.ndarray
        Photon energies, hartree.
    orders : tuple of float
        The dipole sums.

    Returns
    -------
    tuple of numpy.ndarray
        The value and the derivative (frequencies x poles) and the sums' terms
        (orders x poles).
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        inverse = 1.0 / (energies[None, :] ** 2 - omega[:, None] ** 2)
        derivative = -2.0 * energies[None, :] * inverse**2
    powers = np.array([energies**k for k in orders]).reshape(len(orders), -1)
    return inverse, derivative, powers


def _fill_terms(
    density: float,
    low: float,
    high: float,
    omega: np.ndarray,
    orders: tuple[float, ...],
) -> tuple[np.ndarray, np.ndarray]:
    """Return the polarizability and dipole sums of a constant density on an interval.

    Parameters
    ----------
    density : float
        ``g``, per hartree.
    low, high : float
        The interval, hartree.
    omega : numpy.ndarray
        Photon energies, hartree.
    orders : tuple of float
        The dipole sums.

    Returns
    -------
    tuple of numpy.ndarray
        The complex polarizability (frequencies; the real part diverges
        logarithmically at either end) and the sums (orders).
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        real = (
            density
            / (2 * omega)
            * np.log(
                np.abs(
                    (high - omega) * (low + omega) / ((high + omega) * (low - omega))
                )
            )
        )
    inside = (omega > low) & (omega < high)
    imaginary = np.where(inside, np.pi * density / (2 * omega), 0.0)
    sums = np.array(
        [
            density
            * (
                math.log(high / low)
                if k == -1
                else (high ** (k + 1) - low ** (k + 1)) / (k + 1)
            )
            for k in orders
        ]
    )
    return real + 1j * imaginary, sums


def _ingredient(
    item: Ingredient,
    model: Any,
    omega: np.ndarray,
    orders: tuple[float, ...],
    poles: tuple[np.ndarray, np.ndarray, np.ndarray],
) -> tuple[np.ndarray, np.ndarray]:
    """Return one linear ingredient's scaled sensitivities.

    Parameters
    ----------
    item : Ingredient
        The ingredient (not the static polarizability).
    model : EUVModel
        The entry.
    omega : numpy.ndarray
        Photon energies, hartree.
    orders : tuple of float
        The dipole sums, ``S(-2)`` first.
    poles : tuple of numpy.ndarray
        :func:`_pole_terms` of the model's poles.

    Returns
    -------
    tuple of numpy.ndarray
        ``u dalpha/dp`` (frequencies, complex) and ``u dS(k)/dp`` (orders).
    """
    d = model.distribution
    hartree = euv.EV_PER_HARTREE
    inverse, derivative, powers = poles
    line_e, line_f = d.line_energies, d.line_strengths
    if item.kind in {"strength", "scale"}:
        k = np.array(item.lines, dtype=int)
        scale = item.sigma if item.kind == "strength" else item.sigma * line_f[k]
        weights = np.broadcast_to(scale, k.shape)
        return inverse[:, k] @ weights, powers[:, k] @ weights
    if item.kind == "position":
        k = item.lines[0]
        sigma_h = item.sigma / hartree
        order = np.array(orders)
        return (
            derivative[:, k] * line_f[k] * sigma_h,
            order * line_e[k] ** (order - 1) * line_f[k] * sigma_h,
        )
    if item.kind == "bound":
        e = np.array(item.energies_ev) / hartree
        f = np.array(item.strengths) * item.sigma
        b_inverse, _, b_powers = _pole_terms(e, omega, orders)
        return b_inverse @ f, b_powers @ f
    if item.kind == "fill":
        return _fill_terms(
            float(d.continuum_density[0]) * item.sigma,
            item.energies_ev[0] / hartree,
            item.energies_ev[1] / hartree,
            omega,
            orders,
        )
    # The tail: the density above the last measured energy, one relative scale.
    rows = np.arange(len(d.continuum_energies))
    tail = (rows >= model.uncertainty_inputs.measured_rows).astype(float)[:, None]
    response, sums = d.continuum_response_au(omega, tail * item.sigma, orders)
    return response[:, 0], sums[:, 0]


def _linear(
    model: Any, omega: np.ndarray, correlation_length: float, orders: tuple[float, ...]
) -> tuple[_Linear, _Linear]:
    """Return the scaled sensitivities of the polarizability and of the dipole sums.

    Parameters
    ----------
    model : EUVModel
        The entry.
    omega : numpy.ndarray
        Photon energies, hartree, positive and finite.
    correlation_length : float
        ``ell``.
    orders : tuple of float
        The dipole sums whose sensitivities are also returned.

    Returns
    -------
    tuple of _Linear
        For the polarizability (complex, frequencies x ingredients) and for the
        dipole sums (orders x ingredients), sharing the static row.
    """
    inputs: UncertaintyInputs = model.uncertainty_inputs
    d = model.distribution
    all_orders = (-2.0, *orders)
    hartree = euv.EV_PER_HARTREE
    table_ev = d.continuum_energies * hartree
    modes, index = _modes(inputs, correlation_length)
    # The continuum: one relative change per mode, on the table's energies; zero
    # above the last measured energy, where the scattering factors begin.
    measured = np.arange(len(table_ev)) < inputs.measured_rows
    hats = _hats(table_ev, inputs.node_energies_ev) * measured[:, None]
    weights = hats @ modes
    response, sums = d.continuum_response_au(omega, weights, all_orders)
    names = [f"continuum mode {i}" for i in index]
    columns = [response]
    sum_columns = [sums]
    line_e, line_f = d.line_energies, d.line_strengths
    inverse, derivative, powers = _pole_terms(line_e, omega, all_orders)
    if math.isfinite(inputs.normalisation_ev):
        # Every Chan line and the discrete total carry the continuum's relative
        # error at the normalisation energy.
        shared = np.array(
            [x.kind in {"measured", "pseudo"} for x in model.structure.lines]
        )
        at = _hats(np.array([inputs.normalisation_ev]), inputs.node_energies_ev) @ modes
        columns[0] = columns[0] + (inverse[:, shared] @ line_f[shared])[:, None] * at
        sum_columns[0] = (
            sum_columns[0] + (powers[:, shared] @ line_f[shared])[:, None] * at
        )
    poles = (inverse, derivative, powers)
    for item in inputs.ingredients:
        if item.kind == "reference":
            continue
        names.append(item.name)
        column, sum_column = _ingredient(item, model, omega, all_orders, poles)
        # One column, or several (one per pole of a bound), for every frequency
        # (none is possible: an empty request).
        columns.append(np.atleast_2d(np.asarray(column, dtype=complex).T).T)
        sum_columns.append(np.atleast_2d(np.asarray(sum_column, dtype=float).T).T)
    values = np.concatenate(columns, axis=1)
    moment = np.concatenate(sum_columns, axis=1)
    sigma0 = next(x.sigma for x in inputs.ingredients if x.kind == "reference")
    return (
        _Linear(tuple(names), values, moment[0], sigma0),
        _Linear(tuple(names), moment[1:], moment[0], sigma0),
    )


def _released_gain(
    model: Any, omega: np.ndarray, orders: tuple[float, ...]
) -> tuple[np.ndarray, np.ndarray, float]:
    """Return the released single-factor gain and the measured distribution's misfit.

    Parameters
    ----------
    model : EUVModel
        The entry.
    omega : numpy.ndarray
        Photon energies, hartree.
    orders : tuple of float
        The dipole sums.

    Returns
    -------
    tuple
        ``K_c`` for the polarizability (frequencies, complex) and for the sums
        (orders), and ``alpha_0 - S(-2)(p)`` of the measured distribution.
    """
    d = model.distribution
    region = np.arange(len(d.continuum_energies)) < model.uncertainty_inputs.region_rows
    response, sums = d.continuum_response_au(
        omega, region.astype(float)[:, None], (-2.0, *orders)
    )
    static = float(sums[0, 0])
    misfit = static * (1.0 - 1.0 / model.factor)
    return response[:, 0] / static, sums[1:, 0] / static, misfit


def _position(
    model: Any,
    omega: np.ndarray,
    gain: np.ndarray,
    orders: tuple[float, ...] = (),
    sum_gain: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return the pseudo-line's position integrated through an estimator.

    Parameters
    ----------
    model : EUVModel
        The entry.
    omega : numpy.ndarray
        Photon energies, hartree.
    gain : numpy.ndarray
        The gain the static readjustment is applied with (frequencies, complex).
    orders : tuple of float, optional
        Dipole sums, with ``sum_gain``.
    sum_gain : numpy.ndarray, optional
        Their gains.

    Returns
    -------
    tuple of numpy.ndarray
        For the polarizability: the mean shift (frequencies) and the components
        ``sqrt(w_k) (delta_k - mean)`` (frequencies x nodes); for the sums the same
        (orders, and orders x nodes). Empty without a pseudo-line.
    """
    inputs: UncertaintyInputs = model.uncertainty_inputs
    count = inputs.position_nodes
    if count == 0:
        zero = np.zeros(len(omega), dtype=complex)
        return (
            zero,
            np.zeros((len(omega), 0)),
            np.zeros(len(orders)),
            np.zeros((len(orders), 0)),
        )
    d = model.distribution
    k = next(i for i, x in enumerate(model.structure.lines) if x.kind == "pseudo")
    f, x0 = float(d.line_strengths[k]), float(d.line_energies[k])
    low, high = (e / euv.EV_PER_HARTREE for e in inputs.position_interval_ev)
    t, w = np.polynomial.legendre.leggauss(count)
    x = (low + high) / 2 + (high - low) / 2 * t
    w = w / 2
    with np.errstate(divide="ignore", invalid="ignore"):
        pole = (
            f / (x[None, :] ** 2 - omega[:, None] ** 2)
            - (f / (x0**2 - omega**2))[:, None]
        )
    static = f / x**2 - f / x0**2
    delta = pole - gain[:, None] * static[None, :]
    mean = delta @ w
    components = np.sqrt(w)[None, :] * (delta - mean[:, None])
    if not orders:
        return mean, components, np.zeros(0), np.zeros((0, count))
    sums = np.array([f * x**q - f * x0**q for q in orders])
    sums = sums - np.asarray(sum_gain)[:, None] * static[None, :]
    sum_mean = sums @ w
    return mean, components, sum_mean, np.sqrt(w)[None, :] * (sums - sum_mean[:, None])


def _estimate(linear: _Linear) -> tuple[np.ndarray, np.ndarray]:
    """Return the least-variance gain and the components of the linear ingredients.

    Parameters
    ----------
    linear : _Linear
        The scaled sensitivities.

    Returns
    -------
    tuple of numpy.ndarray
        ``K`` (observables) and the components (observables x ingredients, the
        static polarizability's last), complex (a dipole sum's imaginary parts are
        zero). A part whose sensitivities are not all finite
        (the fill's real part at the first measured energy, where it diverges
        logarithmically) is estimated without them and its first component is
        infinite, so that its uncertainty is.
    """
    real, imaginary = np.real(linear.values), np.imag(linear.values)
    real_bad = ~np.all(np.isfinite(real), axis=1)
    imaginary_bad = ~np.all(np.isfinite(imaginary), axis=1)
    clean = np.where(real_bad[:, None], 0.0, real) + 1j * np.where(
        imaginary_bad[:, None], 0.0, imaginary
    )
    variance = float(linear.static @ linear.static) + linear.sigma0**2
    gain = clean @ linear.static / variance
    components = clean - gain[:, None] * linear.static[None, :]
    result = np.concatenate([components, (gain * linear.sigma0)[:, None]], axis=1)
    # Set through the views: 1j * inf is not (0, inf) in complex arithmetic.
    result.real[real_bad, 0] = math.inf
    result.imag[imaginary_bad, 0] = math.inf
    return gain, result


def evaluate(
    model: Any, omega: np.ndarray, correlation_length: float
) -> tuple[tuple[str, ...], np.ndarray, np.ndarray]:
    """Return the components and the offset of the polarizability, atomic units.

    Parameters
    ----------
    model : EUVModel
        The entry.
    omega : numpy.ndarray
        Photon energies, hartree, positive and finite.
    correlation_length : float
        ``ell``, positive.

    Returns
    -------
    tuple
        The components' names, the components (frequencies x components, complex)
        and the offset (frequencies, complex).
    """
    linear, _ = _linear(model, omega, correlation_length, ())
    gain, components = _estimate(linear)
    released, _, misfit = _released_gain(model, omega, ())
    mean, position, _, _ = _position(model, omega, gain)
    names = (
        *linear.names,
        "static polarizability",
        *(f"position node {i}" for i in range(position.shape[1])),
    )
    offset = (released - gain) * misfit + mean
    return names, np.concatenate([components, position], axis=1), offset


def dipole_sum(model: Any, order: float, correlation_length: float) -> DipoleSum:
    """Return a dipole sum of an entry with its uncertainty.

    Parameters
    ----------
    model : EUVModel
        The entry.
    order : float
        ``k``, below 2.5.
    correlation_length : float
        ``ell``, positive.

    Returns
    -------
    DipoleSum
        The sum and its standard uncertainty.
    """
    omega = np.array([1.0])
    _, linear = _linear(model, omega, correlation_length, (order,))
    gain, components = _estimate(linear)
    _, released, misfit = _released_gain(model, omega, (order,))
    zero = np.zeros(1, dtype=complex)
    sum_gain = np.real(gain)
    _, _, mean, position = _position(model, omega, zero, (order,), sum_gain)
    offset = float((released[0] - sum_gain[0]) * misfit + mean[0])
    terms = np.real(components[0])
    variance = float(terms @ terms + position[0] @ position[0])
    return DipoleSum(
        order=float(order),
        value=model.distribution.sum_rule(order),
        uncertainty=math.sqrt(variance + offset**2),
        offset=offset,
        correlation_length=correlation_length,
    )


def checked_length(value: float) -> float:
    """Return a correlation length, checked.

    Parameters
    ----------
    value : float
        ``ell``.

    Returns
    -------
    float
        The same.

    Raises
    ------
    ArgumentError
        If it is not positive and finite.
    """
    if not (math.isfinite(value) and value > 0):
        msg = f"the correlation length must be positive and finite, got {value}"
        raise ArgumentError(msg)
    return value
