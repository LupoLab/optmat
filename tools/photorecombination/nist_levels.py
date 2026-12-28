# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Write the NIST levels of OEP 12's gate as ``nist_asd_2026`` datasets (TOML).

    uv run python tools/photorecombination/nist_levels.py > block.toml

reads the NIST files held as returned (``data/external/nist_asd/``) and prints, as
``[[datasets]]`` entries of the source record ``nist_asd_2026``, the levels with which
OEP 12 (section 5, V7) compares a calculated phase shift at threshold with the measured
quantum defects, and the ns thresholds of section 5:

- ``level_<Ne, Ar>+_2S12``: the ns.np6 2S<1/2> level of the ion, which added to the
  atom's first ionisation energy is the ns threshold;
- ``rydberg_He_1s<n>p_1P1``: helium's 1snp 1P<1> level of the highest n in the file;
- ``rydberg_<Ne, Ar>_<n><s|d>_c<core>_K<K>_J<J>``: every level of the configurations
  np5 n's and np5 n'd of the highest n for which the file lists every level (4 for s,
  12 for d), with both ion cores.

The strings are NIST's; ``tests/test_nist_asd.py`` checks them against the files. The
entries are appended to the record by hand from this output, once; re-running it
reproduces them.
"""

import csv
import re
from pathlib import Path

DIRECTORY = (
    Path(__file__).resolve().parents[2]
    / "src"
    / "optmat"
    / "data"
    / "external"
    / "nist_asd"
)
SHELL = {"Ne": "2p5", "Ar": "3p5"}
LEVELS_PER_CONFIGURATION = {"s": 4, "d": 12}
"""np5 n's has J = 2, 1 (2P3/2 core) and 0, 1 (2P1/2 core); np5 n'd has 8 + 4."""


def rows(gas: str, spectrum: str) -> list[dict[str, str]]:
    """Return a NIST levels file's rows (tab-delimited, every cell quoted)."""
    path = DIRECTORY / f"{gas}_{spectrum}_levels.tsv"
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quotechar='"'))


def configurations(gas: str) -> dict[tuple[str, int], list[dict[str, str]]]:
    """Return the levels of each np5 n's and n'd configuration, keyed by (l, n)."""
    pattern = re.compile(rf".*{SHELL[gas]}\.\(2P\*<([13])/2>\)\.(\d+)([sd])$")
    out: dict[tuple[str, int], list[dict[str, str]]] = {}
    for row in rows(gas, "I"):
        match = pattern.match(row["Configuration"])
        if match:
            out.setdefault((match.group(3), int(match.group(2))), []).append(row)
    return out


def complete(gas: str, wave: str) -> int:
    """Return the highest n whose configuration np5 n<wave> has every level."""
    full = [
        n
        for (shell, n), levels in configurations(gas).items()
        if shell == wave and len(levels) == LEVELS_PER_CONFIGURATION[wave]
    ]
    return max(full)


def _group(pattern: str, text: str) -> str:
    """Return the first group of a pattern that must match."""
    found = re.search(pattern, text)
    assert found is not None, (pattern, text)
    return found.group(1)


def _entry(
    ident: str, material: str, spectrum: str, row: dict[str, str], notes: str
) -> str:
    sigma = row["Uncertainty (cm-1)"]
    use = "check" if row["Prefix"] in {"[", "("} else "primary"
    reference = row["Reference"]
    keys = (
        f"NIST bibliographic keys {reference}."
        if reference
        else "NIST gives no bibliographic key for this level."
    )
    extra = (
        ""
        if sigma
        else (
            " NIST gives no uncertainty for this level: "
            "the sigma cell is empty as NIST's is."
        )
    )
    if use == "check":
        extra += (
            " NIST prints it in square brackets: 'determined by interpolation, "
            "extrapolation, or other semi-empirical procedure relying on some known "
            "experimental values' (levels help page)."
        )
    lines = [
        "[[datasets]]",
        f'id = "{ident}"',
        f'material = "{material}"',
        'quantity = "level_energy"',
        'unit = "cm-1"',
        'abscissa = "label"',
        f'use = "{use}"',
        f'points = [["1", "{spectrum}", "{row["Level (cm-1)"]}", "{sigma}"]]',
        f'notes = """{notes} {keys}{extra}"""',
        "[datasets.parameters]",
        f'configuration = "{row["Configuration"]}"',
        f'term = "{row["Term"]}"',
        f'j = "{row["J"]}"',
    ]
    if sigma:
        lines += ["[datasets.uncertainty]", "column = true", 'level = "not stated"']
    return "\n".join(lines)


def main() -> None:
    """Print the datasets."""
    blocks = []
    for gas, file in (("Ne", "Ne_II_levels.tsv"), ("Ar", "Ar_II_levels.tsv")):
        row = next(r for r in rows(gas, "II") if r["Term"] == "2S" and r["J"] == "1/2")
        notes = (
            f"The {row['Configuration']} 2S<1/2> level of {gas} II above the ion's "
            "ground level, cm^-1, from the levels form (queried 2026-09-28; "
            f"data/external/nist_asd/{file}): the ion's lowest level with a hole "
            "in the ns subshell, which added to the atom's first ionisation energy "
            "is the ns threshold of photoionisation (OEP 12, section 5)."
        )
        blocks.append(_entry(f"level_{gas}+_2S12", f"{gas}+", f"{gas} II", row, notes))
    helium = [
        r
        for r in rows("He", "I")
        if re.fullmatch(r"1s\.\d+p", r["Configuration"]) and r["Term"] == "1P*"
    ]
    top = max(helium, key=lambda r: int(r["Configuration"][3:-1]))
    n = top["Configuration"][3:-1]
    notes = (
        f"He I 1s.{n}p 1P*<1> above the ground level, cm^-1, from the levels form "
        "(queried 2026-10-07; data/external/nist_asd/He_I_levels.tsv): the highest "
        "member of the 1snp 1P series in the file, whose quantum defect against the "
        "file's limit is compared with the calculated p-wave phase shift at threshold "
        "(OEP 12, V7)."
    )
    blocks.append(_entry(f"rydberg_He_1s{n}p_1P1", "He", "He I", top, notes))
    for gas in ("Ne", "Ar"):
        for wave in ("s", "d"):
            n = complete(gas, wave)
            for row in configurations(gas)[(wave, n)]:
                core = _group(r"<([13])/2>", row["Configuration"])
                kk = _group(r"\[(\d)/2\]", row["Term"])
                ident = f"rydberg_{gas}_{n}{wave}_c{core}2_K{kk}2_J{row['J']}"
                notes = (
                    f"{gas} I {row['Configuration']} {row['Term']}<{row['J']}> above "
                    "the ground level, cm^-1, from the levels form "
                    "(queried 2026-10-07; "
                    f"data/external/nist_asd/{gas}_I_levels.tsv): a level of the "
                    f"configuration {SHELL[gas]} {n}{wave}, the highest n for which "
                    "the file lists every level, whose quantum defect against its own "
                    "ion core's threshold enters the comparison with the calculated "
                    f"{wave}-wave phase shift at threshold (OEP 12, V7)."
                )
                blocks.append(_entry(ident, gas, f"{gas} I", row, notes))
    print("\n\n".join(blocks))


if __name__ == "__main__":
    main()
