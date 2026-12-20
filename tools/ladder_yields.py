# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""V9 of OEP 11: argon's ladder against Schultze et al.'s yields across a focus.

Schultze et al. (2011) measured the yields of Ar1+ to Ar6+ in a detection volume they
scanned across the focus of 780 nm, 48 fs pulses (``schultze_2011``, Figure 2, curated
from its vector drawing). This script computes the same yields from
:func:`optmat.gas.ionisation_rates.ionisation_ladder` with ``stages=6`` and
``allow_untested=True``, by rate equations over the pulse and the focal volume, and
compares the shares of the charge states at each position: ratios between stages only,
since the measured yields are in arbitrary units (OEP 11, V9).

* **Pulse.** The field's envelope is :math:`\sin^2(\pi t/T)` on :math:`0 < t < T`, as
  the authors assume, with :math:`T` such that the intensity, :math:`\sin^4`, is 48 fs
  FWHM. Each stage's rate is its cycle-averaged rate at the envelope's amplitude.
* **Rate equations.** The populations of Ar to Ar6+ move up the ladder: in each step
  of :math:`T/4000` a population :math:`P_q` loses :math:`P_q(1 - e^{-w_{q+1}\,dt})`
  to the next stage, the highest first, so no population moves twice in a step. Ar6+
  is the last: optmat gives no rate of its 3s electrons.
* **Focus.** A Gaussian intensity profile in x and y with a peak intensity
  :math:`I_0` and a FWHM :math:`w` (the authors' assumption), uniform along the beam
  over the volume. The detection volume is the cylinder of the record: 13 um along x,
  10 um in diameter across, its axis along x. The yield at a position is the volume's
  average of the populations left at each local peak intensity.
* **Fit.** :math:`I_0` and :math:`w` are free, as for the authors' ADK calculation
  (which gave 7.4e15 W/cm2 and 15 um): they are chosen by least squares on the shares
  of Ar1+ to Ar6+ over every measured position, on a grid.

Usage::

    uv run python tools/ladder_yields.py

prints the fit and the comparison the manual (``docs/ions.md``, V9) quotes; with
``--perturb`` it refits the focus with stages' rates scaled by 5, 0.2 or 2 and prints
how little the comparison moves (:func:`perturbation_table`);
``tests/gas/test_ion_rates_v9.py`` recomputes those numbers at the fitted point.
"""

import math
import warnings
from collections.abc import Callable

import numpy as np

from optmat import _catalogue
from optmat.constants import EPS0, C
from optmat.exceptions import ModelRangeWarning
from optmat.gas.ionisation_rates import IonisationRateModel, ionisation_ladder

SOURCE = "schultze_2011"
CHARGES = (1, 2, 3, 4, 5, 6)
LENGTH_UM = 13.0  # the detection volume along x (the record's parameters)
DIAMETER_UM = 10.0  # its diameter across x
STEPS = 4000  # time steps over the pulse: w dt < 0.03 for every stage at 3e16 W/cm2
INTENSITIES = np.geomspace(1e13, 3e16, 241)  # W/cm2: the table of local peaks
FIELDS = np.geomspace(1e8, 6e11, 1500)  # V/m: the table of each stage's rate


def parameters() -> tuple[float, float]:
    """Return the wavelength (m) and the FWHM duration (s) the datasets state."""
    parameters = _catalogue.dataset(f"{SOURCE}/fig2_Ar1+").parameters
    wavelength_nm, pulse_fs = parameters["wavelength_nm"], parameters["pulse_fs"]
    if not isinstance(wavelength_nm, int | float) or not isinstance(
        pulse_fs, int | float
    ):
        msg = "the record states the wavelength and the duration as numbers"
        raise TypeError(msg)
    return float(wavelength_nm) * 1e-9, float(pulse_fs) * 1e-15


def pulse_period(fwhm: float) -> float:
    r"""Return :math:`T` of a :math:`\sin^2` field envelope whose intensity has a FWHM.

    Parameters
    ----------
    fwhm : float
        The FWHM of the intensity, s.

    Returns
    -------
    float
        The envelope's full length, s.
    """
    half = math.asin(2**-0.25) / math.pi  # sin^4(pi t / T) = 1/2
    return fwhm / (1 - 2 * half)


def ladder(wavelength: float) -> tuple[IonisationRateModel, ...]:
    """Return argon's six stages at a wavelength (the second averaged over the hole)."""
    return ionisation_ladder("Ar", wavelength, stages=6, allow_untested=True)


def rate_table(models: tuple[IonisationRateModel, ...]) -> np.ndarray:
    """Return each stage's cycle-averaged rate on :data:`FIELDS`, 1/s, shape (6, n).

    Above twice the barrier-suppression field a model holds its rate, with a
    ``ModelRangeWarning``, silenced here: :func:`held_shares` says how much of each
    ion is left when the pulse reaches that field.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ModelRangeWarning)
        return np.array([model.cycle_averaged_rate(FIELDS) for model in models])


def _peak_field(intensity: np.ndarray) -> np.ndarray:
    """Return the field amplitude, V/m, of an intensity, W/cm2."""
    return np.sqrt(2 * intensity * 1e4 / (C * EPS0))


def _evolve(
    rates: np.ndarray,
    fwhm: float,
    peaks: np.ndarray,
    record: Callable[[np.ndarray, np.ndarray], None] | None = None,
) -> np.ndarray:
    """Integrate the populations over the pulse at each local peak intensity.

    ``record(field, state)``, when given, is called after every step.
    """
    dt = pulse_period(fwhm) / STEPS
    peak_field = _peak_field(peaks)
    log_fields = np.log(FIELDS)
    log_rates = np.log(np.maximum(rates, 1e-300))
    state = np.zeros((7, peaks.size))
    state[0] = 1.0
    for step in range(STEPS):
        field = peak_field * math.sin(math.pi * (step + 0.5) / STEPS) ** 2
        inside = field > FIELDS[0]
        log_field = np.log(np.where(inside, field, FIELDS[0]))
        for q in range(5, -1, -1):  # the highest stage first
            log_w = np.interp(log_field, log_fields, log_rates[q])
            w = np.where(inside, np.exp(log_w), 0.0)
            moved = state[q] * -np.expm1(-w * dt)
            state[q] -= moved
            state[q + 1] += moved
        if record is not None:
            record(field, state)
    return state


def populations(rates: np.ndarray, fwhm: float) -> np.ndarray:
    """Return the populations of Ar to Ar6+ after the pulse, at each local peak.

    Parameters
    ----------
    rates : numpy.ndarray
        :func:`rate_table`'s rates, shape (6, len(FIELDS)), 1/s.
    fwhm : float
        The intensity's FWHM, s.

    Returns
    -------
    numpy.ndarray
        Shape (7, len(INTENSITIES)): the share of atoms in each charge state.
    """
    return _evolve(rates, fwhm, INTENSITIES)


def held_shares(
    models: tuple[IonisationRateModel, ...], rates: np.ndarray, fwhm: float, peak: float
) -> list[float]:
    """Return, per stage, the share of atoms in its initial ion when its rate is held.

    At a local peak intensity ``peak`` (W/cm2): the population of the ion each stage
    ionises at the first step whose field exceeds that stage's ``maximum_field``, or 0
    if the pulse never reaches it. A small share means holding the rate changes little.
    """
    limits = [model.maximum_field for model in models]
    found = [math.nan] * len(models)

    def record(field: np.ndarray, state: np.ndarray) -> None:
        for q, limit in enumerate(limits):
            if math.isnan(found[q]) and field[0] > limit:
                found[q] = float(state[q, 0])

    _evolve(rates, fwhm, np.array([peak]), record)
    return [0.0 if math.isnan(f) else f for f in found]


def focal_yields(
    state: np.ndarray, peak: float, fwhm_um: float, positions_um: np.ndarray
) -> np.ndarray:
    """Return the yields of Ar1+ to Ar6+ in the detection volume at each position.

    Parameters
    ----------
    state : numpy.ndarray
        :func:`populations`, shape (7, len(INTENSITIES)).
    peak : float
        The focus's peak intensity, W/cm2.
    fwhm_um : float
        The FWHM of its Gaussian profile in x and y, um.
    positions_um : numpy.ndarray
        The volume's centres along x, um.

    Returns
    -------
    numpy.ndarray
        Shape (6, len(positions_um)): the volume's mean share of each charge state.
    """
    radius = DIAMETER_UM / 2
    x = np.linspace(-LENGTH_UM / 2, LENGTH_UM / 2, 27)  # 0.5 um
    y = (np.arange(20) + 0.5) / 20 * DIAMETER_UM - radius  # 0.5 um, midpoints
    chord = 2 * np.sqrt(radius**2 - y**2)  # the cylinder's depth along the beam
    weight = chord / chord.sum() / x.size
    xx = positions_um[:, None, None] + x[None, :, None]
    rr2 = xx**2 + (y**2)[None, None, :]
    local = peak * np.exp(-4 * math.log(2) * rr2 / fwhm_um**2)
    log_local = np.log(np.maximum(local, INTENSITIES[0]))
    log_table = np.log(INTENSITIES)
    out = np.empty((len(CHARGES), positions_um.size))
    for index, q in enumerate(CHARGES):
        share = np.interp(log_local, log_table, state[q])
        share = np.where(local < INTENSITIES[0], 0.0, share)  # nothing ionised there
        out[index] = (share * weight[None, None, :]).sum(axis=(1, 2))
    return out


def measured() -> tuple[np.ndarray, np.ndarray]:
    """Return the measured positions (um, rounded to the 1 um grid) and yields.

    Returns
    -------
    tuple of numpy.ndarray
        The positions where every charge state has a point (Ar3+ has none at -20 um),
        and the yields, shape (6, n), in the figure's arbitrary unit.
    """
    series = {}
    for q in CHARGES:
        dataset = _catalogue.dataset(f"{SOURCE}/fig2_Ar{q}+")
        positions = np.round(dataset.abscissa_values() * 1e6).astype(int)
        series[q] = dict(zip(positions.tolist(), dataset.scaled_values(), strict=True))
    common = sorted(set.intersection(*(set(s) for s in series.values())))
    yields = np.array([[series[q][x] for x in common] for q in CHARGES])
    return np.array(common, dtype=float), yields


def shares(yields: np.ndarray) -> np.ndarray:
    """Return each charge state's share of Ar1+ to Ar6+ at each position (0 if none)."""
    total = yields.sum(axis=0, keepdims=True)
    return np.divide(yields, total, out=np.zeros_like(yields), where=total > 0)


def misfit(model: np.ndarray, data: np.ndarray) -> float:
    """Return the rms difference of the shares over every stage and position."""
    return float(np.sqrt(np.mean((shares(model) - shares(data)) ** 2)))


def fit(
    state: np.ndarray, positions: np.ndarray, data: np.ndarray
) -> tuple[float, float, float]:
    """Return the peak intensity, the FWHM and the rms misfit of the best grid point.

    The grid: 61 peak intensities from 1e15 to 3e16 W/cm2, evenly in log, and FWHM
    from 8 to 30 um in steps of 0.5 um.
    """
    best = (math.inf, 0.0, 0.0)
    for peak in np.geomspace(1e15, 3e16, 61):
        for width in np.arange(8.0, 30.01, 0.5):
            value = misfit(focal_yields(state, peak, width, positions), data)
            if value < best[0]:
                best = (value, float(peak), float(width))
    return best[1], best[2], best[0]


def outer_maximum(positions: np.ndarray, values: np.ndarray) -> float:
    """Return the mean |x| of the largest value on each side of the focus, um."""
    left = positions < 0
    right = positions > 0
    return float(
        (
            abs(positions[left][np.argmax(values[left])])
            + positions[right][np.argmax(values[right])]
        )
        / 2
    )


def main() -> None:
    """Fit the focus and print the comparison."""
    wavelength, fwhm = parameters()
    models = ladder(wavelength)
    rates = rate_table(models)
    state = populations(rates, fwhm)
    positions, data = measured()
    peak, width, rms = fit(state, positions, data)
    model = focal_yields(state, peak, width, positions)
    print(f"{wavelength * 1e9:g} nm, {fwhm * 1e15:g} fs")
    print(f"fit: I0 = {peak:.3g} W/cm2, FWHM = {width:.1f} um, rms of shares {rms:.3f}")
    held = held_shares(models, rates, fwhm, peak)
    print("share of atoms in the ion a stage ionises when its rate is held, at I0:")
    names = ["Ar", *(f"Ar{q}+" for q in range(1, 6))]
    print("  " + ", ".join(f"{n} {h:.1e}" for n, h in zip(names, held, strict=True)))
    adk = focal_yields(state, 7.4e15, 15.0, positions)
    print(
        f"at the authors' ADK focus (7.4e15 W/cm2, 15 um): rms {misfit(adk, data):.3f}"
    )
    centre = int(np.argmin(np.abs(positions)))
    m, d = shares(model), shares(data)
    print(
        "ion, share at x=0 (data, model), rms over x, outer maximum |x| (data, model)"
    )
    for index, q in enumerate(CHARGES):
        rms_q = float(np.sqrt(np.mean((m[index] - d[index]) ** 2)))
        line = f"Ar{q}+   {d[index, centre]:.3f}  {m[index, centre]:.3f}   {rms_q:.3f}"
        if q <= 4:
            line += (
                f"   {outer_maximum(positions, data[index]):.1f}"
                f"  {outer_maximum(positions, model[index]):.1f}"
            )
        print(line)
    print(f"Ar5+/Ar6+ at x=0: data {data[4, centre] / data[5, centre]:.2f}")
    for index, q in enumerate(CHARGES[:4]):
        left, right = side_maxima(positions, data[index])
        print(f"  measured Ar{q}+ maxima: {left:+.0f} and {right:+.0f} um")


PERTURBATIONS: tuple[tuple[str, dict[int, float]], ...] = (
    ("shipped", {}),
    *((f"stage {q} x 5", {q: 5.0}) for q in range(1, 7)),
    *((f"stage {q} x 0.2", {q: 0.2}) for q in range(1, 7)),
    ("stages 3-6 x 5", {3: 5.0, 4: 5.0, 5: 5.0, 6: 5.0}),
    ("stages 3-6 x 0.2", {3: 0.2, 4: 0.2, 5: 0.2, 6: 0.2}),
    ("stage 6 x 2", {6: 2.0}),
)
"""Changes of the rates tried by :func:`perturbation_table`: stage to factor."""


def side_maxima(positions: np.ndarray, values: np.ndarray) -> tuple[float, float]:
    """Return the positions of the largest value left and right of the focus, um."""
    left, right = positions < 0, positions > 0
    return (
        float(positions[left][np.argmax(values[left])]),
        float(positions[right][np.argmax(values[right])]),
    )


def perturbation_table() -> list[tuple[str, float, float, float, float, list[float]]]:
    """Refit the focus with one or several stages' rates scaled, and compare.

    For each entry of :data:`PERTURBATIONS`: the rates of the named stages times their
    factor, the populations recomputed, and the peak intensity and the FWHM refitted
    on :func:`fit`'s grid. Each row: its name, I0 (W/cm2), FWHM (um), the rms misfit of
    the shares, Ar5+/Ar6+ at the centre, and the outer maxima of Ar1+ to Ar4+ (um).
    """
    wavelength, fwhm = parameters()
    rates = rate_table(ladder(wavelength))
    positions, data = measured()
    centre = int(np.argmin(np.abs(positions)))
    rows = []
    for name, factors in PERTURBATIONS:
        scaled = rates.copy()
        for stage, factor in factors.items():
            scaled[stage - 1] *= factor
        state = populations(scaled, fwhm)
        peak, width, rms = fit(state, positions, data)
        model = focal_yields(state, peak, width, positions)
        ratio = float(model[4, centre] / model[5, centre])
        maxima = [outer_maximum(positions, model[i]) for i in range(4)]
        rows.append((name, peak, width, rms, ratio, maxima))
    return rows


def print_perturbations() -> None:
    """Print :func:`perturbation_table`, one line per change."""
    print("change, I0 (W/cm2), FWHM (um), rms, Ar5+/Ar6+ at x=0, outer maxima Ar1-4+")
    for name, peak, width, rms, ratio, maxima in perturbation_table():
        outer = ", ".join(f"{m:.1f}" for m in maxima)
        print(f"{name}: {peak:.3g}, {width:.1f}, {rms:.3f}, {ratio:.2f}, {outer}")


if __name__ == "__main__":
    import sys

    if "--perturb" in sys.argv:
        print_perturbations()
    else:
        main()
