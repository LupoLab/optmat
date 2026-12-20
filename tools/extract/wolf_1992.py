# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Wolf, Birken and Kunz (1992) Table 3: polyimide film P86a, 19.97-2000 eV.

Table 3 (pp. 7324-7325, pdf pp. 12-13, "Table 3" and its continuation) prints, in three
blocks of columns per page, E (eV), 1 - Re epsilon and Im epsilon, both "(0.001)": the
printed numbers are 1000 times the values (the datasets' scale). The rows are taken in
order of energy. The continuation repeats the last row of the first page (199.9 eV,
identical cells), which is kept once; the blank cells of the continuation are gaps of
the printed layout. The row id is the energy as printed.
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Wolf_1992_OpticalConstantsPolyimide"
TABLES = (("tbl_3", "Table 3"), ("tbl_3_cont", "Table 3"))
COLUMNS = ("decrement", "imaginary")
FILES = {
    "decrement": "polyimide/wolf_1992__eps1_decrement_polyimide.csv",
    "imaginary": "polyimide/wolf_1992__eps2_polyimide.csv",
}


def _rows() -> list[tuple[str, str, str]]:
    """Return ``(E, 1 - Re eps, Im eps)`` as printed, in order of energy."""
    found: dict[str, tuple[str, str, str]] = {}
    for table_id, label in TABLES:
        cells = archive_table(DIRECTORY, table_id, label=label)
        for row in cells[1:]:
            for block in range(3):
                energy, decrement, imaginary = row[3 * block : 3 * block + 3]
                if not energy:
                    if decrement or imaginary:
                        msg = f"{table_id}: values without an energy in {row}"
                        raise ValueError(msg)
                    continue
                printed = (number(energy), number(decrement), number(imaginary))
                if printed[0] in found and found[printed[0]] != printed:
                    msg = f"{table_id}: {energy} eV is printed twice, differently"
                    raise ValueError(msg)
                found[printed[0]] = printed
    return sorted(found.values(), key=lambda r: float(r[0]))


def extract() -> dict[str, list[Point]]:
    """Return the two data files' points."""
    rows = _rows()
    return {
        FILES["decrement"]: [Point(row=e, x=e, value=d, printed=d) for e, d, _ in rows],
        FILES["imaginary"]: [Point(row=e, x=e, value=i, printed=i) for e, _, i in rows],
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
