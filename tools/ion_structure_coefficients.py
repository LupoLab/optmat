# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Compute the structure coefficients of Ne+ and Ar+ in their curated potentials.

    uv run python tools/ion_structure_coefficients.py [--check]

OEP 11, section 4.3 and V18. For each ion, the valence p orbital of Tong and Lin's
single-active-electron potential (``tong_2005``, Table 1, Eq. 4),

.. math::

   V(r) = -\frac{Z_c + a_1 e^{-a_2 r} + a_3 r e^{-a_4 r} + a_5 e^{-a_6 r}}{r},

is found by integrating :math:`u'' = [l(l+1)/r^2 + 2V - 2E]\,u` outwards from the
origin and inwards from :data:`START` bohr, where the potential is the Coulomb tail
:math:`-Z_c/r` to 1e-12, starting there on the decaying Coulomb (Whittaker) function
:math:`W_{\nu, l+1/2}(2\kappa r)`, :math:`\kappa = \sqrt{-2E}`, :math:`\nu =
Z_c/\kappa`. The energy is the one at which the two logarithmic derivatives meet, with
the orbital's number of radial nodes (0 for 2p, 1 for 3p). The orbital is normalised,
and its tail is :math:`u \to C_W W_{\nu, l+1/2}(2\kappa r)`, so that the radial
function tends to :math:`C_l r^{\nu-1} e^{-\kappa r}` with Tong, Zhao and Lin's
coefficient :math:`C_l = C_W (2\kappa)^\nu`, and :math:`|C_{\kappa l}| = C_l /
\kappa^{\nu+1/2}` in the normalisation of Ammosov, Delone and Krainov.

The same code run on hydrogen (:math:`Z_c = 1`, every :math:`a_i = 0`) must give the
2p coefficient :math:`2/\sqrt3` (V18's check on the script), and on the neutral atoms'
potentials of the same table it gives the coefficients beside which Tong et al.'s
printed ones are set (``tong_2002``; OEP 11 §4.3, Q16). The coefficient is also read
off the inward solution at 35 and 50 bohr: its spread over 35 to 70 bohr is what the
residual short-range potential leaves, and is written with it.

The result is written to ``src/optmat/data/gas/ion_structure.toml``; with ``--check``
it is compared with that file instead (a test does the same).
"""

import math
import sys
import tomllib
from pathlib import Path

import numpy as np
from scipy import integrate, linalg, optimize

from optmat import _catalogue
from optmat.constants import AU_ENERGY, E_CHARGE

OUTPUT = (
    Path(__file__).resolve().parents[1]
    / "src"
    / "optmat"
    / "data"
    / "gas"
    / "ion_structure.toml"
)
"""The data file the coefficients are written to."""

START = 70.0
"""Radius, bohr, at which the inward solution starts on the Coulomb function.

The short-range part of the potential there is below 1e-12 of the Coulomb tail for
both ions (Ar+: 1.011 e^(-0.551 r); Ne+: 0.043 e^(-0.401 r))."""

READ_AT = (35.0, 50.0, START)
"""Radii, bohr, at which the coefficient is read off the inward solution."""

ORIGIN = 1e-7
"""Radius, bohr, at which the outward solution starts on r^(l+1) (1 - Z r / (l+1)).

The neglected term is of relative order (Z r)^2, 3e-12 for argon's nuclear charge."""

RTOL = 1e-13
"""Relative tolerance of the integrations (DOP853)."""

TARGETS = {
    # The ions (written as data) and, as checks, hydrogen and the neutrals.
    "Ne+": ("tong_2005/potential_Ne+", 1, 0, "2p"),
    "Ar+": ("tong_2005/potential_Ar+", 1, 1, "3p"),
}
"""The ions: potential dataset, l, number of radial nodes, orbital."""

CHECKS = {
    "Ne": ("tong_2005/potential_Ne", 1, 0, "2p"),
    "Ar": ("tong_2005/potential_Ar", 1, 1, "3p"),
}
"""The neutral atoms in the potentials of the same table, beside tong_2002's C_l."""


def _parameters(key: str) -> tuple[float, ...]:
    """Return Z_c and a_1 ... a_6 of a curated potential."""
    dataset = _catalogue.dataset(key)
    values = dict(zip(dataset.rows, dataset.scaled_values(), strict=True))
    return tuple(
        float(values[k]) for k in ("Z_c", "a_1", "a_2", "a_3", "a_4", "a_5", "a_6")
    )


def _potential(r: np.ndarray | float, p: tuple[float, ...]) -> np.ndarray | float:
    """Return Tong and Lin's potential, Eq. (4), hartree."""
    zc, a1, a2, a3, a4, a5, a6 = p
    return (
        -(zc + a1 * np.exp(-a2 * r) + a3 * r * np.exp(-a4 * r) + a5 * np.exp(-a6 * r))
        / r
    )


def whittaker(nu: float, l: int, z: float) -> tuple[float, float]:  # noqa: E741
    r"""Return :math:`W_{\nu, l+1/2}(z)` and its derivative, from the asymptotic series.

    :math:`W_{k,m}(z) = e^{-z/2} z^{m+1/2} U(a, b, z)` with :math:`a = 1/2 + m - k`,
    :math:`b = 1 + 2m`, and :math:`U \sim z^{-a} \sum_n (a)_n (a-b+1)_n / n!
    (-z)^{-n}`, summed until a term is below 1e-18 of the sum (z >= 70 here).
    """
    m = l + 0.5
    a, b = 0.5 + m - nu, 1 + 2 * m
    total, slope, term = 0.0, 0.0, 1.0
    for n in range(200):
        total += term
        # d/dz of z^(-a-n) is -(a+n) z^(-a-n-1).
        slope += -(a + n) * term / z
        term *= (a + n) * (a - b + 1 + n) / ((n + 1) * (-z))
        if abs(term) < 1e-18 * abs(total):
            break
    else:  # pragma: no cover - the series converges at these arguments
        raise RuntimeError("the asymptotic series of U did not converge")
    u, du = z ** (-a) * total, z ** (-a) * slope
    front = math.exp(-z / 2) * z ** (m + 0.5)
    return front * u, front * (du + u * (-0.5 + (m + 0.5) / z))


def _first_guess(p: tuple[float, ...], l: int, nodes: int) -> float:  # noqa: E741
    """Return the orbital's energy from a finite-difference Hamiltonian, hartree."""
    # Three-point differences on a uniform grid: a guess within a few 1e-4, which the
    # matching below refines.
    h = 2e-3
    r = np.arange(1, int(60.0 / h)) * h
    diagonal = 1 / h**2 + l * (l + 1) / (2 * r**2) + _potential(r, p)
    off = np.full(r.size - 1, -0.5 / h**2)
    (energy,) = linalg.eigh_tridiagonal(
        diagonal, off, eigvals_only=True, select="i", select_range=(nodes, nodes)
    )
    return float(energy)


def _turning_point(energy: float, p: tuple[float, ...], l: int) -> float:  # noqa: E741
    """Return the outer classical turning point, bohr: where the orbital is largest.

    The two solutions are matched there, where neither is small and the logarithmic
    derivatives are far from a pole.
    """
    r = np.linspace(0.05, 60.0, 60000)
    allowed = l * (l + 1) / (2 * r**2) + _potential(r, p) < energy
    return float(r[np.nonzero(allowed)[0][-1]])


def _outward(
    energy: float,
    p: tuple[float, ...],
    l: int,  # noqa: E741
    match: float,
) -> np.ndarray:
    """Integrate u, u' and the integral of u^2 from the origin to ``match``."""
    z = p[0] + p[1] + p[5]  # the nuclear charge (tong_2005: Z_c + a_1 + a_5)
    r0 = ORIGIN
    u0 = r0 ** (l + 1) * (1 - z * r0 / (l + 1))
    du0 = (l + 1) * r0**l * (1 - z * r0 * (l + 2) / (l + 1) ** 2)

    def rhs(r: float, y: np.ndarray) -> list[float]:
        u, du, _ = y
        return [du, (l * (l + 1) / r**2 + 2 * (_potential(r, p) - energy)) * u, u * u]

    solution = integrate.solve_ivp(
        rhs,
        (r0, match),
        [u0, du0, 0.0],
        method="DOP853",
        rtol=RTOL,
        atol=1e-300,
        first_step=r0 / 10,
    )
    return solution.y[:, -1]


def _inward(
    energy: float,
    p: tuple[float, ...],
    l: int,  # noqa: E741
    match: float,
) -> tuple[np.ndarray, dict[float, float], float, float]:
    """Integrate from START inwards from the Coulomb function; read it at READ_AT."""
    kappa = math.sqrt(-2 * energy)
    nu = p[0] / kappa
    w, dw = whittaker(nu, l, 2 * kappa * START)

    def rhs(r: float, y: np.ndarray) -> list[float]:
        u, du, _ = y
        return [du, (l * (l + 1) / r**2 + 2 * (_potential(r, p) - energy)) * u, -u * u]

    radii = sorted({*READ_AT, match}, reverse=True)
    solution = integrate.solve_ivp(
        rhs,
        (START, match),
        [w, 2 * kappa * dw, 0.0],
        method="DOP853",
        rtol=RTOL,
        atol=1e-300,
        first_step=1e-3,
        t_eval=radii,
    )
    at = {float(r): y for r, y in zip(solution.t, solution.y.T, strict=True)}
    return at[match], {r: float(at[r][0]) for r in READ_AT if r != START}, kappa, nu


def _mismatch(energy: float, p: tuple[float, ...], l: int, match: float) -> float:  # noqa: E741
    """Return the difference of the two logarithmic derivatives at ``match``."""
    out = _outward(energy, p, l, match)
    inn, _, _, _ = _inward(energy, p, l, match)
    return out[1] / out[0] - inn[1] / inn[0]


def coefficient(p: tuple[float, ...], l: int, nodes: int) -> dict[str, float]:  # noqa: E741
    """Return the orbital's energy and its coefficients in both normalisations."""
    guess = _first_guess(p, l, nodes)
    match = _turning_point(guess, p, l)
    span = 1e-3 * abs(guess)
    energy = optimize.brentq(
        _mismatch,
        guess - span,
        guess + span,
        args=(p, l, match),
        xtol=1e-15,
        rtol=1e-15,
    )
    # A root, not a pole of the mismatch: the two derivatives agree there.
    if abs(_mismatch(energy, p, l, match)) > 1e-8:  # pragma: no cover - a guard
        raise RuntimeError(f"no eigenvalue near {guess} hartree")
    out = _outward(energy, p, l, match)
    inn, read, kappa, nu = _inward(energy, p, l, match)
    scale = inn[0] / out[0]
    norm = scale**2 * out[2] + inn[2]
    tail = 1 / math.sqrt(norm)  # C_W: the inward solution starts on W exactly
    tong = tail * (2 * kappa) ** nu
    # The coefficient read off the solution at 35 and 50 bohr, against W there.
    spread = max(
        abs(float(u) / whittaker(nu, l, 2 * kappa * r)[0] - 1) for r, u in read.items()
    )
    return {
        "energy_hartree": energy,
        "kappa": kappa,
        "n_star": nu,
        "coefficient_tong": tong,
        "coefficient_adk": tong / kappa ** (nu + 0.5),
        "radius_spread": spread,
        "match_radius_bohr": match,
    }


def hydrogen_check() -> float:
    """Return hydrogen's 2p coefficient over 2/sqrt(3), minus one (V18's check)."""
    result = coefficient((1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0), 1, 0)
    return result["coefficient_adk"] / (2 / math.sqrt(3)) - 1


def compute() -> dict[str, dict[str, float | str]]:
    """Return every ion's record, and the checks, as written to the data file."""
    out: dict[str, dict[str, float | str]] = {}
    for name, (key, l, nodes, orbital) in {**TARGETS, **CHECKS}.items():  # noqa: E741
        result = coefficient(_parameters(key), l, nodes)
        out[name] = {"potential": key, "orbital": orbital, "l": l, **result}
        out[name]["energy_ev"] = result["energy_hartree"] * AU_ENERGY / E_CHARGE
    out["H"] = {"orbital": "2p", "relative_error": hydrogen_check()}
    return out


def _format(value: float | str | int) -> str:
    """Return a TOML value: strings quoted, floats to their shortest repr."""
    if isinstance(value, str):
        return f'"{value}"'
    if isinstance(value, int):
        return str(value)
    return repr(float(value))


HEADER = """\
# The structure coefficients of Ne+ and Ar+ computed in their curated potentials
# (OEP 11, section 4.3 and V18; the register entry that introduced this file).
#
# WRITTEN BY tools/ion_structure_coefficients.py: do not edit; re-run the script. A
# test recomputes every value and compares.
#
# For each ion, the valence p orbital of Tong and Lin's potential (`potential`, the
# curated dataset of tong_2005 Table 1) is integrated outwards from the origin and
# inwards from 70 bohr on the Coulomb function; the energy is where the logarithmic
# derivatives meet (at `match_radius_bohr`). `coefficient_tong` is Tong, Zhao and
# Lin's C_l (the radial function tends to C_l r^(n*-1) exp(-kappa r), kappa and n* =
# Z_c/kappa from the orbital's own energy), the normalisation of the rate model's
# `structure_coefficient`; `coefficient_adk` is |C_kappa l| = C_l / kappa^(n*+1/2),
# Ammosov, Delone and Krainov's. `radius_spread` is the largest relative difference
# of the coefficient read off the solution at 35 and 50 bohr from the one at 70.
#
# [checks.*]: the neutral atoms in the potentials of the same table (beside Tong et
# al.'s printed C_l, tong_2002: Ne 2.10, Ar 2.44) and hydrogen's 2p, whose coefficient
# must be 2/sqrt(3) (`relative_error`).
"""


def render(records: dict[str, dict[str, float | str]]) -> str:
    """Return the data file's text."""
    lines = [HEADER]
    for name, record in records.items():
        table = f'ions."{name}"' if name in TARGETS else f'checks."{name}"'
        lines.append(f"[{table}]")
        lines.extend(f"{key} = {_format(value)}" for key, value in record.items())
        lines.append("")
    return "\n".join(lines)


STALE_TOLERANCE = 1e-9
"""Relative difference at which a stored value is stale.

The integrations are accurate to about 1e-12 (hydrogen's coefficient to 3e-14), and
their last digits move with the platform's arithmetic and the solver's steps; a change
of the potential or the method moves the values far more."""


RESIDUAL_BOUNDS = {"relative_error": STALE_TOLERANCE, "radius_spread": 1e-8}
"""The residuals of the file, each with the size it must stay below.

A residual is a difference that would be zero in exact arithmetic (hydrogen's
coefficient against its closed form; the tail's coefficient read at two radii), so its
digits are rounding and differ from one platform to the next: 1e-9 to 1e-11 here. It is
compared with its bound, stored and fresh alike, and not with the stored digits."""


def stale(stored: dict, fresh: dict) -> list[str]:
    """Return the keys at which the stored file differs from a fresh computation."""
    differing = []
    for section in ("ions", "checks"):
        if set(stored.get(section, {})) != set(fresh.get(section, {})):
            differing.append(section)
            continue
        for name, record in fresh[section].items():
            old = stored[section][name]
            for key, value in record.items():
                if key not in old:
                    differing.append(f"{section}.{name}.{key}")
                elif key in RESIDUAL_BOUNDS:
                    if max(abs(old[key]), abs(value)) > RESIDUAL_BOUNDS[key]:
                        differing.append(f"{section}.{name}.{key}")
                elif isinstance(value, float):
                    if not math.isclose(old[key], value, rel_tol=STALE_TOLERANCE):
                        differing.append(f"{section}.{name}.{key}")
                elif old[key] != value:
                    differing.append(f"{section}.{name}.{key}")
    return differing


def main(argv: list[str]) -> int:
    """Compute, print, and write or check the data file."""
    records = compute()
    for name, record in records.items():
        print(name, {k: v for k, v in record.items() if k != "potential"})
    if "--check" in argv:
        with OUTPUT.open("rb") as handle:
            stored = tomllib.load(handle)
        differing = stale(stored, tomllib.loads(render(records)))
        print("fresh" if not differing else f"STALE: {differing}")
        return 1 if differing else 0
    OUTPUT.write_text(render(records), encoding="utf-8")
    print(f"wrote {OUTPUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
