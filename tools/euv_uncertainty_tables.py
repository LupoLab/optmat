# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""The uncertainty of the EUV entries, per qualified interval: the manual's tables.

Writes the marker tables of the manual page *Above the first resonance*
(``docs/euv.md``); ``tests/test_euv_uncertainty.py`` checks that the page holds this
script's output. Nothing is fitted: the tables state what
:meth:`optmat.gas.models.euv.EUVModel.polarizability_uncertainty` returns (OEP 10,
section 4.3, *Statement per interval*).

* **Inputs:** each entry's ingredients, grouped (the continuum's nodes, the line
  strengths, the line positions, the discrete total, the scales, the bounds, the
  fill, the tail and the static polarizability), with their standard uncertainties,
  how each was read and its source.
* **Intervals:** for every qualified interval and the correlation lengths
  ``ell`` = 0.3, 1 (the default) and 3, the largest standard uncertainty of the real
  part (atomic units) and of the imaginary part relative to it, with the photon energy
  where each is reached, and the three groups that contribute most to the variance of
  the real part there, with their shares. The grid is 400 photon energies spaced
  evenly in ln E from the interval's ends moved inside it by a relative 1e-9: the
  largest values are at its ends, beside helium's guard above the first threshold and
  the edges of the averaged gaps for the others.
* **Coverage:** the held-out comparisons (OEP 10, section 8): Liu's ab initio complex
  polarizability of helium at 27-58 eV (``liu_1997``, no uncertainty stated), and the
  ab initio dipole sums S(-4) and S(-6) of helium, neon and argon, each as
  ``z = (model - validator) / sqrt(u_model^2 + u_validator^2)`` at the three
  correlation lengths.

Usage::

    uv run python tools/euv_uncertainty_tables.py [--update-docs]
"""

import argparse
import math
from collections.abc import Sequence
from pathlib import Path

import numpy as np

from optmat import _catalogue
from optmat.constants import AU_POLARIZABILITY, E_CHARGE, HBAR, C
from optmat.gas.models.euv import EUVModel
from optmat.gas.models.registry import model

ROOT = Path(__file__).resolve().parents[1]
PAGES = (ROOT / "docs/euv.md",)
GASES = ("He", "Ne", "Ar", "Kr", "Xe")
LIU = ("liu_1997/alpha_real", "liu_1997/alpha_imaginary")
SUMS = {
    "He": "puchalski_2016/cauchy_total",
    "Ne": "lesiuk_2020/cauchy_Ne",
    "Ar": "lesiuk_2023/cauchy_Ar",
}
"""The ab initio dipole sums held out from the construction (only S(-2) is used)."""
ORDERS = (-4, -6)
LENGTHS = (0.3, 1.0, 3.0)
"""The correlation lengths printed (OEP 10, Q3: 1 recommended, 0.3 and 3 beside it)."""
POINTS = 400
INSIDE = 1e-9
"""How far inside an interval its ends are sampled, relative (``qualified`` is false
on a boundary)."""


def entry(gas: str) -> EUVModel:
    """Return a gas's EUV entry."""
    result = model(f"euv/{gas}")
    assert isinstance(result, EUVModel)
    return result


def energy_ev(wavelength: np.ndarray | float) -> np.ndarray:
    """Return photon energies, eV, of vacuum wavelengths, m."""
    return 2 * math.pi * C / np.asarray(wavelength, dtype=float) * HBAR / E_CHARGE


def wavelength_m(energy: np.ndarray | float) -> np.ndarray:
    """Return vacuum wavelengths, m, of photon energies, eV."""
    return 2 * math.pi * C / (np.asarray(energy, dtype=float) * E_CHARGE / HBAR)


def groups(m: EUVModel) -> dict[str, str]:
    """Return the group of each component of an entry's uncertainty, by name."""
    lines = m.structure.lines
    result: dict[str, str] = {}
    for item in m.uncertainty_inputs.ingredients:
        if item.kind == "strength":
            pseudo = lines[item.lines[0]].kind == "pseudo"
            result[item.name] = "discrete total" if pseudo else "line strengths"
        elif item.kind == "position":
            result[item.name] = "line positions"
        elif item.kind == "reference":
            result[item.name] = "static polarizability"
        else:
            result[item.name] = item.name
    return result


def group_of(name: str, table: dict[str, str]) -> str:
    """Return the group of one component."""
    if name.startswith("continuum mode"):
        return "continuum"
    if name.startswith("position node"):
        return "pseudo-line position"
    return table[name]


def _range(values: Sequence[float], unit: str = "", scale: float = 1.0) -> str:
    low, high = min(values) * scale, max(values) * scale
    if math.isclose(low, high, rel_tol=1e-9, abs_tol=0.0):
        return f"{low:.3g}{unit}"
    return f"{low:.3g}-{high:.3g}{unit}"


def _table(header: Sequence[str], rows: Sequence[Sequence[str]]) -> str:
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(row) + " |" for row in rows]
    return "\n".join(lines)


def inputs_table(gas: str) -> str:
    """Return a gas's ingredients, grouped, as a Markdown table."""
    m = entry(gas)
    inputs = m.uncertainty_inputs
    table = groups(m)
    rows = [
        [
            "continuum",
            str(len(inputs.node_energies_ev)),
            f"{_range(list(inputs.node_sigma), ' %', 100)} (relative)",
            inputs.continuum_reading,
            f"`{inputs.continuum_source}`",
        ]
    ]
    collected: dict[str, list] = {}
    for item in inputs.ingredients:
        collected.setdefault(table[item.name], []).append(item)
    units = {
        "strength": "",
        "position": " eV",
        "scale": " (relative)",
        "bound": " of the whole",
        "fill": " of the present fill",
        "tail": " (relative)",
        "reference": " a.u.",
    }
    for name, items in collected.items():
        readings = ", ".join(sorted({x.reading for x in items}))
        sources = sorted({x.source for x in items})
        source = "; ".join(s if " " in s else f"`{s}`" for s in sources)
        rows.append(
            [
                name,
                str(len(items)),
                _range([x.sigma for x in items]) + units[items[0].kind],
                readings,
                source,
            ]
        )
    return _table(["Ingredient", "Count", "$u_j$", "Read as", "Source"], rows)


def interval_rows(gas: str) -> list[list[str]]:
    """Return a gas's rows of the interval table."""
    m = entry(gas)
    table = groups(m)
    rows = []
    for upper_wl, lower_wl in reversed(m.intervals):
        low, high = (float(energy_ev(x)) for x in (lower_wl, upper_wl))
        energy = np.exp(
            np.linspace(math.log(low) + INSIDE, math.log(high) - INSIDE, POINTS)
        )
        wavelength = wavelength_m(energy)
        imaginary = np.imag(m.complex_polarizability(wavelength))
        for length in LENGTHS:
            u = m.polarizability_uncertainty(wavelength, correlation_length=length)
            real = u.real / AU_POLARIZABILITY
            relative = u.imag / imaginary
            i, j = int(np.argmax(real)), int(np.argmax(relative))
            shares: dict[str, float] = {"offset": float(np.real(u.offset[i])) ** 2}
            for name, component in u.components.items():
                key = group_of(name, table)
                shares[key] = shares.get(key, 0.0) + float(np.real(component[i])) ** 2
            total = sum(shares.values())
            leading = sorted(shares.items(), key=lambda kv: -kv[1])[:3]
            rows.append(
                [
                    f"{low:.4g}-{high:.4g}",
                    f"{length:g}",
                    f"{real[i]:.3g} at {energy[i]:.4g}",
                    f"{100 * relative[j]:.3g} % at {energy[j]:.4g}",
                    ", ".join(f"{k} {100 * v / total:.0f} %" for k, v in leading),
                ]
            )
    return rows


def interval_table(gas: str) -> str:
    """Return a gas's per-interval statement as a Markdown table."""
    header = [
        "Interval (eV)",
        r"$\ell$",
        r"Largest $u(\operatorname{Re}\alpha)$ (a.u.) at (eV)",
        r"Largest $u(\operatorname{Im}\alpha)/\operatorname{Im}\alpha$ at (eV)",
        r"Leading shares of $u^2(\operatorname{Re}\alpha)$ there",
    ]
    return _table(header, interval_rows(gas))


def liu_z() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return helium against Liu's complex polarizability.

    Returns
    -------
    tuple of numpy.ndarray
        Liu's energies (eV), the model's complex polarizability there (a.u., without
        the magnetic term, as Liu's), Liu's, and ``z`` of the real and the imaginary
        part (lengths x energies).
    """
    m = entry("He")
    real, imaginary = (_catalogue.dataset(key) for key in LIU)
    energy = real.abscissa_values()
    wavelength = wavelength_m(energy)
    value = m.complex_polarizability(wavelength) / AU_POLARIZABILITY - m.chi0_au
    liu = real.scaled_values() + 1j * imaginary.scaled_values()
    z_real, z_imag = [], []
    for length in LENGTHS:
        u = m.polarizability_uncertainty(wavelength, correlation_length=length)
        z_real.append((value.real - liu.real) / (u.real / AU_POLARIZABILITY))
        z_imag.append((value.imag - liu.imag) / (u.imag / AU_POLARIZABILITY))
    return energy, value, liu, np.array(z_real), np.array(z_imag)


def sum_z(gas: str, order: int) -> tuple[float, float, float, float, list[float]]:
    """Return an entry's dipole sum against the ab initio value.

    Returns
    -------
    tuple
        The model's sum and its uncertainty at the default length, the ab initio sum
        and its uncertainty, and ``z`` at each length.
    """
    m = entry(gas)
    dataset = _catalogue.dataset(SUMS[gas])
    row = dataset.rows.index(str(order))
    value = float(dataset.scaled_values()[row])
    sigma = float(dataset.standard_uncertainty()[row])
    z = []
    for length in LENGTHS:
        s = m.dipole_sum(order, correlation_length=length)
        z.append((s.value - value) / math.hypot(s.uncertainty, sigma))
    s = m.dipole_sum(order)
    return s.value, s.uncertainty, value, sigma, z


def liu_table() -> str:
    """Return helium against Liu as a Markdown table."""
    energy, value, liu, z_real, z_imag = liu_z()
    rows = [
        [
            f"{e:g}",
            f"{v.real:.4f}",
            f"{w.real:.3f}",
            " / ".join(f"{x:+.1f}" for x in z_real[:, i]),
            f"{v.imag:.4f}",
            f"{w.imag:.3f}",
            " / ".join(f"{x:+.1f}" for x in z_imag[:, i]),
        ]
        for i, (e, v, w) in enumerate(zip(energy, value, liu, strict=True))
    ]
    lengths = " / ".join(f"{x:g}" for x in LENGTHS)
    header = [
        "Energy (eV)",
        r"$\operatorname{Re}\alpha$ model",
        "Liu",
        rf"$z$, $\ell$ = {lengths}",
        r"$\operatorname{Im}\alpha$ model",
        "Liu",
        rf"$z$, $\ell$ = {lengths}",
    ]
    return _table(header, rows)


def sum_table() -> str:
    """Return the dipole sums against the ab initio values as a Markdown table."""
    rows = []
    for gas, key in SUMS.items():
        for order in ORDERS:
            value, u, reference, sigma, z = sum_z(gas, order)
            rows.append(
                [
                    gas,
                    f"S({order})",
                    f"{value:.4f} ± {u:.4f}",
                    f"{reference:.4f} ± {sigma:.2g}",
                    f"`{key}`",
                    " / ".join(f"{x:+.2f}" for x in z),
                ]
            )
    lengths = " / ".join(f"{x:g}" for x in LENGTHS)
    header = [
        "Gas",
        "Sum",
        r"Model ($\ell$ = 1, a.u.)",
        "Ab initio",
        "Source",
        rf"$z$, $\ell$ = {lengths}",
    ]
    return _table(header, rows)


def tables() -> dict[str, str]:
    """Return every marker table of the page, by marker name."""
    result = {"euv-uncertainty-liu": liu_table(), "euv-uncertainty-sums": sum_table()}
    for gas in GASES:
        result[f"euv-uncertainty-inputs-{gas}"] = inputs_table(gas)
        result[f"euv-uncertainty-intervals-{gas}"] = interval_table(gas)
    return result


def main(argv: Sequence[str] | None = None) -> None:
    """Print the tables, or rewrite them in the manual page."""
    parser = argparse.ArgumentParser(description=(__doc__ or "").split("\n")[0])
    parser.add_argument("--update-docs", action="store_true")
    args = parser.parse_args(argv)
    result = tables()
    if not args.update_docs:
        for name, table in result.items():
            print(f"<!-- {name}:start -->\n{table}\n<!-- {name}:end -->\n")
        return
    pages = {path: path.read_text(encoding="utf-8") for path in PAGES}
    for name, table in result.items():
        start, end = f"<!-- {name}:start -->", f"<!-- {name}:end -->"
        matches = [path for path, text in pages.items() if start in text]
        if len(matches) != 1:
            raise ValueError(f"Expected one destination for {name}, got {matches}")
        path = matches[0]
        head, rest = pages[path].split(start, 1)
        _, tail = rest.split(end, 1)
        pages[path] = f"{head}{start}\n{table}\n{end}{tail}"
    for path, text in pages.items():
        path.write_text(text, encoding="utf-8")
        print(f"updated {path}")


if __name__ == "__main__":
    main()
