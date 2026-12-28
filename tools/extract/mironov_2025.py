# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Mironov et al. (2025): argon's C_n*l in three approximations (Table III).

Table III (``tbl_bcc8c2bd802b``, CSV; image checked, p. 17) lists, per argon ion charge
0-17 and configuration, C_n*l "exact" (from the Hartree-Fock asymptotic tail), in the
Hartree approximation (Eq. (11)) and in the ADK approximation (l -> l* = n* - 1), with
the relative errors of the last two. Charges 0 to 6 (Ar, 3p^6, ... Ar+6, 3s^2) are
curated materials (the last five since OEP 11, TC-1101); the coefficient is that of
the outer orbital, 3p (row l = 1) up to Ar+5 and 3s (row l = 0) for Ar+6.
The neutral atom's Hartree value, "1.0*", 'is set manually' (p. 17) and is not a
calculated coefficient: it is not written. The relative errors are not written.
"""

from _library import Point, number, table, write

DIRECTORY = "Mironov_2025_StrongFieldIonization"
TABLE = "tbl_bcc8c2bd802b"
TARGETS = {
    "0": "Ar",
    "1": "Ar+",
    "2": "Ar+2",
    "3": "Ar+3",
    "4": "Ar+4",
    "5": "Ar+5",
    "6": "Ar+6",
}
CONFIGS = {"0": "3p6", "1": "3p5", "2": "3p4", "3": "3p3", "4": "3p2", "5": "3p1"}
CONFIGS["6"] = "3s2"
COLUMNS = {2: "exact", 3: "hartree", 5: "adk"}


def _wave(config: str) -> str:
    """Return the partial wave of the outer orbital: 1 for 3p, 0 for 3s."""
    return {"p": "1", "s": "0"}[config[1]]


def extract() -> dict[str, list[Point]]:
    """Return C_n*l of Ar to Ar+6 in each approximation."""
    files: dict[str, list[Point]] = {}
    for cells in table(DIRECTORY, TABLE)[1:]:
        charge = cells[0].strip()
        if charge not in TARGETS:
            continue
        if cells[1].strip() != CONFIGS[charge]:
            msg = f"unexpected configuration in {cells!r}"
            raise ValueError(msg)
        target = TARGETS[charge]
        printed = " | ".join(cells)
        for column, name in COLUMNS.items():
            if cells[column].strip().endswith("*"):  # set by hand, not computed
                continue
            wave = _wave(CONFIGS[charge])
            files[f"{target}/mironov_2025__{name}_{target}.csv"] = [
                Point(wave, wave, number(cells[column]), "", printed)
            ]
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
