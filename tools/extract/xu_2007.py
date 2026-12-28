# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Xu et al. (2007), the table of p. 4: YAG's ablation threshold at 800 nm.

The table is laid out in rows: the pulse length (fs), the threshold F_th (J/cm2), and
gamma and N_e, which are calculated and not taken. The group library recorded no label
for it. Its four unresolved cells are the row headings in the first column, where the
Greek letters and units are garbled: the table's image reads tau (fs), F_th (J/cm2),
gamma and N_e (x10^21 cm^-3). Every value agrees with the image (TC-1200).
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Xu_2007_FemtosecondLaserAblation"
FILE = "YAG/xu_2007__damage_YAG.csv"
HEADINGS = ["s (fs)", "Fth (J/cm2)"]  # tau (fs) and F_th (J/cm2) in the image


def extract() -> dict[str, list[Point]]:
    """Return the data file's points."""
    cells = archive_table(
        DIRECTORY,
        "tbl_u1",
        label=None,
        checked=[(0, 0), (1, 0), (2, 0), (3, 0)],
    )
    if [row[0] for row in cells[:2]] != HEADINGS:
        msg = f"{DIRECTORY}: the first rows are not {HEADINGS}"
        raise ValueError(msg)
    return {
        FILE: [
            Point(row=tau, x=number(tau), value=number(f), printed=f"{tau} | {f}")
            for tau, f in zip(cells[0][1:], cells[1][1:], strict=True)
        ]
    }


def main() -> None:
    """Write the data file."""
    write(extract())


if __name__ == "__main__":
    main()
