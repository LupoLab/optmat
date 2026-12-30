# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Rolle et al. (2014), Table II: sigma_5 and tau_rec of KDP.

Only the two rows the paper fits itself are taken; the others are Duchateau et al.'s
(2011). The library writes powers of ten without a caret ("10-59"); the table's image
shows 1.0 x 10^-59 s^-1 cm^10 W^-5 and 9000 fs (TC-1225).
"""

import re

from _library import Point, archive_table, number, write

DIRECTORY = "Rolle_2014_FilamentationUltrashortLaser"
SIGMA5 = "σ5 (s-1cm10W-5)"  # noqa: RUF001 (the cell as the library prints it)
TAU_REC = "τrec (fs)"
POWER = re.compile(r"([\d.]+) × 10(-?\d+)")  # noqa: RUF001 (as the library prints it)


def extract() -> dict[str, list[Point]]:
    """Return the two data files' points."""
    cells = archive_table(DIRECTORY, "tbl_II", label="Table II")
    rows = {row[0]: row[1] for row in cells}
    match = POWER.fullmatch(rows[SIGMA5])
    if match is None:
        msg = f"{DIRECTORY}: {rows[SIGMA5]!r} is not a power of ten"
        raise ValueError(msg)
    sigma5 = number(f"{match.group(1)}e{match.group(2)}")
    tau = rows[TAU_REC]
    return {
        "KDP/rolle_2014__model_sigma5_KDP.csv": [
            Point(row="800", x="800", value=sigma5, printed=rows[SIGMA5])
        ],
        "KDP/rolle_2014__model_recombination_time_KDP.csv": [
            Point(row="1", x="", value=number(tau), printed=tau)
        ],
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
