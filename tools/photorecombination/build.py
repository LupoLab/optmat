# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Generate the calculated photorecombination tables of OEP 12 (phase 2, table A).

    uv run python tools/photorecombination/build.py [<gas>[/<potential>] ...]

reads ``data/gas/photorecombination.toml`` and the curated data it names (the
potentials of ``tong_2005`` and ``muller_1999``, the thresholds and Rydberg levels of
``nist_asd_2026``), and for each gas and potential:

1. solves for the bound orbital and the continuum of each partial wave on the grid of
   electron wavenumbers (``solver.py``), with the radial dipoles in the length and the
   velocity form;
2. runs the gate of V7 for every partial wave before anything is built on a phase: the
   short-range phase shift at threshold against pi times the quantum defect of
   NIST's levels, modulo pi, within the tolerance plus the scatter of the defects
   over the levels;
3. repeats the solution on a second grid and matching radius, at every tenth
   wavenumber, for the convergence it records;
4. writes ``data/gas/models/photorecombination/<gas>_<potential>.json``.

With no argument every table is built (several minutes: the Coulomb functions are
evaluated with ``mpmath``). A test regenerates the tables and compares
(``tests/test_photorecombination_tables.py``).
"""

from __future__ import annotations

import importlib.util
import json
import math
import re
import sys
import tomllib
from pathlib import Path
from types import ModuleType
from typing import TYPE_CHECKING, Any, cast

import numpy as np

if TYPE_CHECKING:
    from optmat.datasets import Dataset

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "src" / "optmat" / "data"
CONFIGURATION = DATA / "gas" / "photorecombination.toml"
OUTPUT = DATA / "gas" / "models" / "photorecombination"
FORMAT = 1
"""The layout of the stored records."""


def _solver() -> ModuleType:
    """Load the solver beside this script, by path."""
    name = "photorecombination_solver"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(
        name, Path(__file__).with_name("solver.py")
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


solver = _solver()


def configuration() -> dict:
    """Return the configuration file, parsed."""
    with CONFIGURATION.open("rb") as handle:
        return tomllib.load(handle)


def _dataset(key: str) -> Dataset:
    from optmat._catalogue import dataset  # noqa: PLC0415

    return dataset(key)


def _hartree_per_ev() -> float:
    from optmat.constants import AU_ENERGY, E_CHARGE  # noqa: PLC0415

    return E_CHARGE / AU_ENERGY


def _cm_per_ev() -> float:
    from optmat.constants import E_CHARGE, HBAR, C  # noqa: PLC0415

    return E_CHARGE / (2 * math.pi * HBAR * C) / 100


def potential(gas: str, key: str) -> Any:
    """Return the solver's potential of a gas from its curated parameters.

    Parameters
    ----------
    gas : str
        The gas.
    key : str
        The potential's source record, as in the configuration.

    Returns
    -------
    Potential
        Built from the dataset of Tong and Lin's parameters, or from Muller's formula
        with its correction applied.
    """
    entry = configuration()[gas]["potentials"][key]
    if "parameters" in entry:
        d = _dataset(entry["parameters"])
        values = dict(zip(d.rows, d.scaled_values(), strict=True))
        return solver.tong_lin(
            float(values["Z_c"]),
            [float(values[f"a_{i}"]) for i in range(1, 7)],
            name=f"{key}/{gas}",
        )
    from optmat.datasets import sources  # noqa: PLC0415

    source, formula = entry["formula"].split("/")
    (record,) = [f for f in sources()[source].formulas if f["id"] == formula]
    coefficients = cast("dict[str, str]", record["coefficients"])
    c = {name: float(value) for name, value in coefficients.items()}
    if c["leading_sign"] != -1:
        msg = f"{entry['formula']}: the potential must be attractive"
        raise ValueError(msg)
    return solver.muller(
        c["A"], c["B"], c["C"], c["nuclear_charge"], name=f"{key}/{gas}"
    )


def rydberg_cm(gas: str) -> float:
    """Return the Rydberg constant of the gas's ion core, cm^-1 (reduced mass)."""
    from optmat.constants import AU_ENERGY, HBAR, M_E, N_A, C  # noqa: PLC0415
    from optmat.gas.eos import equation_of_state  # noqa: PLC0415

    infinite = AU_ENERGY / (2 * 2 * math.pi * HBAR * C) / 100
    core = equation_of_state(gas).molar_mass / N_A - M_E
    return infinite / (1 + M_E / core)


def threshold_cm(gas: str, core: str) -> float:
    """Return the threshold of an ion core, cm^-1 above the atom's ground level."""
    entry = configuration()[gas]
    limit = float(_dataset(entry["threshold"]).scaled_values()[0]) * _cm_per_ev()
    if core == "1/2":
        split = _dataset(f"nist_asd_2026/level_{gas}+_2P12")
        limit += float(split.scaled_values()[0])
    return limit


def defects(gas: str, wave: int) -> list[tuple[str, float, float]]:
    """Return the quantum defects of NIST's levels the gate compares with ``wave``.

    Returns
    -------
    list of tuple
        ``(dataset key, 2J + 1, mu)`` per level: each level referred to its own ion
        core's threshold, with the reduced-mass Rydberg constant.
    """
    rydberg = rydberg_cm(gas)
    out = []
    for key in configuration()[gas]["gate"][str(wave)]:
        d = _dataset(key)
        configuration_ = str(d.parameters["configuration"])
        found = re.search(r"(\d+)[spdf]$", configuration_)
        assert found is not None, key
        n = int(found.group(1))
        core_match = re.search(r"<(\d)/2>\)", configuration_)
        core = f"{core_match.group(1)}/2" if core_match else "ground"
        energy = float(d.scaled_values()[0])
        effective = math.sqrt(rydberg / (threshold_cm(gas, core) - energy))
        out.append((key, 2 * float(str(d.parameters["j"])) + 1, n - effective))
    return out


def gate(gas: str, wave: int, threshold_phase: float, tolerance: float) -> dict:
    """Return the result of V7 for one partial wave.

    Parameters
    ----------
    gas : str
        The gas.
    wave : int
        The partial wave.
    threshold_phase : float
        The calculated short-range phase shift at threshold, rad.
    tolerance : float
        The gate, rad, before the scatter is added.

    Returns
    -------
    dict
        The levels, the (2J+1)-weighted mean defect and pi times it modulo pi, the
        scatter (pi
        times the weighted standard deviation over the levels), the distance modulo pi
        and whether it is within the tolerance plus the scatter.
    """
    levels = defects(gas, wave)
    weights = np.array([w for _, w, _ in levels])
    mu = np.array([m for _, _, m in levels])
    mean = float(np.sum(weights * mu) / np.sum(weights))
    spread = float(
        math.pi * math.sqrt(np.sum(weights * (mu - mean) ** 2) / np.sum(weights))
    )
    measured = math.pi * (mean % 1.0)  # the phase is defined modulo pi
    distance = abs((threshold_phase - measured + math.pi / 2) % math.pi - math.pi / 2)
    allowed = tolerance + spread
    return {
        "wave": wave,
        "levels": [key for key, _, _ in levels],
        "defect": mean,
        "measured_phase": measured,
        "scatter": spread,
        "threshold_phase": threshold_phase,
        "distance": distance,
        "tolerance": allowed,
        "passed": bool(distance <= allowed),
    }


def stated_binding_ev(gas: str, key: str) -> float:
    """Return the binding energy the potential's source states, eV."""
    stated = configuration()[gas]["potentials"][key]["stated_binding"]
    if stated == "configuration average":
        # Muller: the (2J+1)-weighted mean of the two thresholds of the ion core.
        limit = (4 * threshold_cm(gas, "3/2") + 2 * threshold_cm(gas, "1/2")) / 6
        return limit / _cm_per_ev()
    d = _dataset(stated)
    return float(d.scaled_values()[0]) / _hartree_per_ev()


def _subshell(gas: str) -> tuple[int, int]:
    text = configuration()[gas]["subshell"]
    return int(text[:-1]), "spdf".index(text[-1])


def _waves(l: int) -> tuple[int, ...]:  # noqa: E741 - the physicists' l
    return (1,) if l == 0 else (l - 1, l + 1)


def solve(gas: str, key: str, grid: Any, k: np.ndarray) -> dict:
    """Return the bound state and the pieces of every partial wave on one grid."""
    n, l = _subshell(gas)  # noqa: E741
    pot = potential(gas, key)
    bound = solver.bound_state(pot, n, l, grid)
    waves = {w: solver.continuum(pot, bound, w, k, grid) for w in _waves(l)}
    return {"bound": bound, "waves": waves}


def build(gas: str, key: str, *, convergence: bool = True) -> dict:
    """Return the stored record of one gas in one potential.

    Parameters
    ----------
    gas : str
        The gas.
    key : str
        The potential's source record.
    convergence : bool, optional
        Repeat the solution on the second grid for the convergence it records.

    Returns
    -------
    dict
        The record (``FORMAT``).
    """
    config = configuration()
    settings = config["solver"]
    grid = solver.Grid(settings["step"], settings["extent"], settings["matching"])
    count = round(settings["wavenumber_max"] / settings["wavenumber_step"])
    k = np.arange(count + 1) * settings["wavenumber_step"]
    main = solve(gas, key, grid, k)
    bound = main["bound"]
    energies = k**2 / 2
    tolerance = config["gate"]["tolerance"]
    ev = 1 / _hartree_per_ev()
    record: dict = {
        "format": FORMAT,
        "gas": gas,
        "subshell": config[gas]["subshell"],
        "electrons": config[gas]["electrons"],
        "potential": key,
        "potential_data": config[gas]["potentials"][key].get("parameters")
        or config[gas]["potentials"][key]["formula"],
        "threshold": config[gas]["threshold"],
        "solver": {
            "script": "tools/photorecombination/solver.py",
            "version": solver.VERSION,
        },
        "grid": grid.record(),
        "wavenumbers": {
            "step": settings["wavenumber_step"],
            "maximum": settings["wavenumber_max"],
        },
        "eigenvalue": -bound.energy,
        "eigenvalue_ev": -bound.energy * ev,
        "eigenvalue_kink": bound.kink,
        "stated_binding_ev": stated_binding_ev(gas, key),
        "energies": energies.tolist(),
        "radial_dipoles": {},
        "phase_shifts": {},
        "velocity_form": {},
        "gate": [],
    }
    omega = energies - bound.energy  # photon energy from the potential's own eigenvalue
    for wave, piece in main["waves"].items():
        record["radial_dipoles"][str(wave)] = piece.length.tolist()
        record["phase_shifts"][str(wave)] = piece.phase_shift.tolist()
        # V6: the velocity form gives -omega R for an exact solution; the largest
        # difference, relative to the largest |R| of the wave.
        scale = float(np.max(np.abs(piece.length)))
        record["velocity_form"][str(wave)] = float(
            np.max(np.abs(-piece.velocity / omega - piece.length)) / scale
        )
        record["gate"].append(gate(gas, wave, float(piece.phase_shift[0]), tolerance))
    if convergence:
        check = solver.Grid(
            settings["check_step"], settings["extent"], settings["check_matching"]
        )
        other = solve(gas, key, check, k[::10])
        record["convergence"] = {
            "grid": check.record(),
            "eigenvalue": abs(other["bound"].energy - bound.energy),
            "radial_dipoles": {},
            "phase_shifts": {},
        }
        for wave, piece in main["waves"].items():
            second = other["waves"][wave]
            scale = float(np.max(np.abs(piece.length)))
            record["convergence"]["radial_dipoles"][str(wave)] = float(
                np.max(np.abs(second.length - piece.length[::10])) / scale
            )
            shift = second.phase_shift - piece.phase_shift[::10]
            shift -= 2 * math.pi * np.round(shift / (2 * math.pi))
            record["convergence"]["phase_shifts"][str(wave)] = float(
                np.max(np.abs(shift))
            )
    return record


def dumps(record: dict) -> str:
    """Return a record as the stored JSON text."""
    return json.dumps(record, indent=1, sort_keys=True) + "\n"


def main(arguments: list[str]) -> None:
    """Build and write the tables named, or all of them."""
    config = configuration()
    gases = [g for g in config if g not in {"solver", "gate"}]
    targets = arguments or [f"{g}/{p}" for g in gases for p in config[g]["potentials"]]
    for target in targets:
        gas, _, key = target.partition("/")
        for name in [key] if key else list(config[gas]["potentials"]):
            record = build(gas, name)
            OUTPUT.mkdir(parents=True, exist_ok=True)
            path = OUTPUT / f"{gas}_{name}.json"
            path.write_text(dumps(record), encoding="utf-8")
            print(f"{gas} {name}: eigenvalue {record['eigenvalue_ev']:.6f} eV")
            for result in record["gate"]:
                verdict = "passes" if result["passed"] else "FAILS"
                print(
                    f"  wave {result['wave']}: "
                    f"delta(0) {result['threshold_phase']:+.4f}, "
                    f"pi mu {result['measured_phase']:+.4f}, distance "
                    f"{result['distance']:.4f} against {result['tolerance']:.4f}: "
                    f"{verdict}"
                )
            print(f"  velocity form {record['velocity_form']}")
            print(f"  convergence {record['convergence']}")
            print(f"  wrote {path.relative_to(ROOT)}")


if __name__ == "__main__":
    main(sys.argv[1:])
