# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Laporte et al. (1983): the index of MgF2, 111-200 nm, -193 to 25 C.

- **Table 2** (p. 1065): the ordinary index at 25 C, and the extraordinary index the
  paper deduces from it and Chandrasekharan & Damany's birefringence. The two rows
  marked with a footnote are another paper's reference values and are left out.
- **Table 4** (p. 1066): the ordinary index at 0, -50, -100, -150 and -193 C. Its 25 C
  column repeats Table 2 and is compared with it here.

The ``sigma`` column holds the stated accuracy: 0.0015, and 0.003 below 120 nm. The
paper (p. 1063) says that it falls to 'about 0.002-0.003 when the cutoff was
approached' and not where; the 120 nm is optmat's choice (TC-1242).

LiF (Tables 1 and 3) is not extracted. Table 4 is markup only; its cells, and those of
Table 2 the library leaves unresolved, were compared with the images (TC-1242).
"""

from _library import Point, archive_html_table, archive_table, number, write

DIRECTORY = "Laporte_1983_VacuumultravioletRefractiveIndex"
SOURCE = "laporte_1983"
ROOM_CHECKED = ((0, 1), (0, 2), (0, 3), (25, 1))
# Table 4's temperatures (C), in its order: a measured and a computed column each.
TEMPERATURES = ("25", "0", "-50", "-100", "-150", "-193")


def _accuracy(wavelength: str) -> str:
    """Return the stated accuracy of the index at a wavelength in nm."""
    return "0.003" if float(wavelength) < 120 else "0.0015"


def extract() -> dict[str, list[Point]]:
    """Return the measured n_o at six temperatures and the deduced n_e at 25 C."""
    room = archive_table(DIRECTORY, "tbl_2", label="Table 2", checked=ROOM_CHECKED)[1:]
    files: dict[str, list[Point]] = {}
    for wavelength, n_o, n_e, other in room:
        if "a" in n_o:
            continue  # the footnote: "Values taken as a reference"
        printed = f"{wavelength} | {n_o} | {n_e} | {other}"
        for name, cell in (("n_o_25C", n_o), ("n_e_deduced_25C", n_e)):
            if cell != "-":
                sigma = _accuracy(wavelength) if name == "n_o_25C" else ""
                files.setdefault(f"MgF2/{SOURCE}__{name}.csv", []).append(
                    Point(wavelength, wavelength, number(cell), sigma, printed)
                )
    measured = {p.x: p.value for p in files[f"MgF2/{SOURCE}__n_o_25C.csv"]}

    table = archive_html_table(DIRECTORY, "tbl_4", label="Table 4", image_checked=True)
    rows = [row for row in table if len(row) == 1 + 2 * len(TEMPERATURES)]
    if len(rows) != 17:
        msg = f"unexpected layout of Table 4: {len(rows)} rows"
        raise ValueError(msg)
    for i, temperature in enumerate(TEMPERATURES):
        for row in rows:
            cell, computed = row[1 + 2 * i : 3 + 2 * i]
            if cell == "-":
                continue
            if temperature == "25":
                if measured[row[0]] != number(cell):
                    msg = f"Tables 2 and 4 differ at {row[0]} nm"
                    raise ValueError(msg)
                continue
            name = f"MgF2/{SOURCE}__n_o_{temperature.replace('-', 'm')}C.csv"
            files.setdefault(name, []).append(
                Point(
                    row[0],
                    row[0],
                    number(cell),
                    _accuracy(row[0]),
                    f"{row[0]} | {cell} | {computed}",
                )
            )
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
