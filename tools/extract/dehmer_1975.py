# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Dehmer et al. (1975), Table I: asymmetry parameters of the rare gases.

Table I (p. 1969) prints beta of the valence photoelectrons of He, Ne, Ar, Kr and Xe at
the resonance lines of a hollow-cathode lamp (Ne I 744 and 736 A, He I 584 A, Ne II
462 A, He II 304 A and, for neon, 256 A), each with its photon energy, the electron's
kinetic energy, the authors' value ('Present') and, at 744 to 584 A, the values of
Niehaus and Ruf and of Carlson and Jonas. Taken: every 'Present' value, and the argon
rows of the two other columns (reproduced, for the cross-check of argon's digitised
beta).

The group library holds the table only as its HTML reading (no cells, structure
unchecked), read with :func:`_library.archive_html_table`; every cell used was compared
with the table's image (TC-1180). The reading drops the braces of the image, which join
one value to several rows, and gets one of their spans wrong (it gives argon's 0.08 to
three rows; the image's brace covers all four rows at 744 and 736 A), so each value is
taken from the row that prints it and its rows are named here from the image:

- a value whose brace joins the 744 and 736 A rows (16.67 and 16.85 eV, unresolved by
  the lamp) is one row, at 16.67 eV with ``x_upper`` 16.85 eV;
- argon's 'Present' values join the two levels of the ion at every energy (the rows
  at 744 to 584 A by braces, those at 462 and 304 A as '2P3/2,1/2');
- Niehaus and Ruf's 0.26 +- 0.03 is braced over argon's 2P1/2 row at 736 A and its
  2P3/2 row at 744 A (both 0.91 eV), and Carlson and Jonas's '...' likewise: the value
  belongs to both rows.

Each cell ``0.89±0.04`` gives the value and its ``sigma`` (the standard deviation of
the least-squares fit, p. 1968); ``printed`` keeps the photon energy, the state and the
cell.
"""

from _library import Point, archive_html_table, number, write

DIRECTORY = "Dehmer_1975_WavelengthDependencePhotoelectron"
TABLE = ("tbl_I", "Table I")
PRESENT, NIEHAUS, CARLSON = "Present", "Niehaus and Ruf", "Carlson and Jonas"


def _cell(text: str) -> tuple[str, str]:
    """Return the value and the uncertainty of a ``0.89±0.04`` cell, as printed."""
    value, _, sigma = text.replace(" ", "").partition("\N{PLUS-MINUS SIGN}")
    return number(value), number(sigma)


def _rows() -> list[list[str]]:
    """Return the table's rows, checked against the header the image prints."""
    rows = archive_html_table(DIRECTORY, TABLE[0], label=TABLE[1], image_checked=True)
    header = rows[0]
    if not (header[5] == PRESENT and NIEHAUS in header[6] and CARLSON in header[7]):
        msg = f"Table I: unexpected header {header}"
        raise ValueError(msg)
    return rows


# (row, cell, ion, state, wavelength A, x eV, x_upper eV) of each value taken: the row
# counted from the header (0) in the library's reading, the cell within that row as the
# reading gives it (the spans drop cells from the rows they cover).
_Where = tuple[int, int, str, str, str, str, str]
PRESENT_CELLS: dict[str, tuple[_Where, ...]] = {
    "He/dehmer_1975__he_1s.csv": (
        (1, 5, "He", "2S1/2", "462", "26.86", ""),
        (2, 5, "He", "2S1/2", "304", "40.81", ""),
    ),
    "Ne/dehmer_1975__ne_2p.csv": (
        (3, 5, "Ne", "2P3/2,1/2", "462", "26.86", ""),
        (4, 5, "Ne", "2P3/2,1/2", "304", "40.81", ""),
        (5, 5, "Ne", "2P3/2,1/2", "256", "48.37", ""),
    ),
    "Ar/dehmer_1975__ar_3p.csv": (
        (7, 5, "Ar", "2P1/2", "736", "16.67", "16.85"),
        (10, 5, "Ar", "2P1/2", "584", "21.22", "21.22"),
        (12, 5, "Ar", "2P3/2,1/2", "462", "26.86", "26.86"),
        (13, 5, "Ar", "2P3/2,1/2", "304", "40.81", "40.81"),
    ),
    "Kr/dehmer_1975__kr_4p_2p12.csv": (
        (14, 5, "Kr", "2P1/2", "744", "16.67", "16.85"),
        (18, 5, "Kr", "2P1/2", "584", "21.22", "21.22"),
        (20, 5, "Kr", "2P1/2", "462", "26.86", "26.86"),
        (22, 5, "Kr", "2P1/2", "304", "40.81", "40.81"),
    ),
    "Kr/dehmer_1975__kr_4p_2p32.csv": (
        (16, 5, "Kr", "2P3/2", "744", "16.67", "16.85"),
        (19, 5, "Kr", "2P3/2", "584", "21.22", "21.22"),
        (21, 5, "Kr", "2P3/2", "462", "26.86", "26.86"),
        (23, 5, "Kr", "2P3/2", "304", "40.81", "40.81"),
    ),
    "Xe/dehmer_1975__xe_5p_2p12.csv": (
        (24, 5, "Xe", "2P1/2", "744", "16.67", "16.85"),
        (28, 5, "Xe", "2P1/2", "584", "21.22", "21.22"),
        (30, 5, "Xe", "2P1/2", "462", "26.86", "26.86"),
        (32, 5, "Xe", "2P1/2", "304", "40.81", "40.81"),
    ),
    "Xe/dehmer_1975__xe_5p_2p32.csv": (
        (26, 5, "Xe", "2P3/2", "744", "16.67", "16.85"),
        (29, 5, "Xe", "2P3/2", "584", "21.22", "21.22"),
        (31, 5, "Xe", "2P3/2", "462", "26.86", "26.86"),
        (33, 5, "Xe", "2P3/2", "304", "40.81", "40.81"),
    ),
}
# Argon's rows of the two other columns, by level (no x_upper: each is one line).
OTHER_CELLS: dict[str, tuple[_Where, ...]] = {
    "Ar/dehmer_1975__niehaus_2p12.csv": (
        (6, 6, "Ar", "2P1/2", "744", "16.67", ""),
        (7, 6, "Ar", "2P1/2", "736", "16.85", ""),
        (10, 6, "Ar", "2P1/2", "584", "21.22", ""),
    ),
    "Ar/dehmer_1975__niehaus_2p32.csv": (
        (7, 6, "Ar", "2P1/2", "736", "16.67", ""),
        (9, 5, "Ar", "2P3/2", "736", "16.85", ""),
        (11, 5, "Ar", "2P3/2", "584", "21.22", ""),
    ),
    "Ar/dehmer_1975__carlson_2p12.csv": (
        (6, 7, "Ar", "2P1/2", "744", "16.67", ""),
        (10, 7, "Ar", "2P1/2", "584", "21.22", ""),
    ),
    "Ar/dehmer_1975__carlson_2p32.csv": (
        (9, 6, "Ar", "2P3/2", "736", "16.85", ""),
        (11, 6, "Ar", "2P3/2", "584", "21.22", ""),
    ),
}
"""Niehaus and Ruf's 2P3/2 value at 16.67 eV is the braced 0.26 printed in the 2P1/2
row at 736 A (row 7); the reading names that row's state and wavelength, so the check
below is of the row that prints the cell."""


def _column(rows: list[list[str]], cells: tuple[_Where, ...]) -> list[Point]:
    """Return the values at the given cells, after checking each row's labels."""
    points = []
    for row, cell, ion, state, wavelength, x, x_upper in cells:
        found = rows[row]
        labels = (found[0], found[1], found[2])
        if ion not in labels[0] or f"2{_state(labels[1])}" != state.replace(",", ""):
            msg = f"Table I row {row}: {labels}, not {ion} {state}"
            raise ValueError(msg)
        if labels[2] != wavelength:
            msg = f"Table I row {row}: {labels[2]} A, not {wavelength} A"
            raise ValueError(msg)
        value, sigma = _cell(found[cell])
        extra = {"x_upper": x_upper} if x_upper else {}
        energies = f"{x}-{x_upper} eV" if x_upper and x_upper != x else f"{x} eV"
        points.append(
            Point(
                row=f"{x}",
                x=x,
                value=value,
                sigma=sigma,
                printed=f"{energies} | {found[cell]}",
                extra=extra,
            )
        )
    return points


def _state(markup: str) -> str:
    """Return a state's label from the reading's markup, ``^{2}P_{3/2,1/2}``."""
    for token in ("<eq>", "</eq>", "^{2}", "_{", "}", " ", "^2", "\\"):
        markup = markup.replace(token, "")
    return markup.replace(",", "")


def argon_points() -> list[tuple[float, float, float]]:
    """Return argon's 'Present' points as the figure of Houlgate et al. 1976 plots them.

    Each as (lowest kinetic energy, highest, beta): the kinetic energies Table I prints
    for the rows the value is braced over (0.73 to 1.09 eV at 744 and 736 A, 5.28 to
    5.46 eV at 584 A; one at 462 and at 304 A).
    """
    rows = _rows()
    groups = ((6, 7, 8, 9), (10, 11), (12,), (13,))
    values = (7, 10, 12, 13)
    points = []
    for group, row in zip(groups, values, strict=True):
        energies = [float(number(rows[r][4])) for r in group]
        beta, _ = _cell(rows[row][5])
        points.append((min(energies), max(energies), float(beta)))
    return points


def neon_points() -> list[tuple[float, float]]:
    """Return neon's 'Present' points as the figure of Codling et al. 1976 plots them.

    Each as (kinetic energy, beta): the kinetic energy Table I prints for the row, one
    per line (462, 304 and 256 A).
    """
    rows = _rows()
    cells = PRESENT_CELLS["Ne/dehmer_1975__ne_2p.csv"]
    values = _column(rows, cells)  # checks each row's ion, state and wavelength
    return [
        (float(number(rows[where[0]][4])), float(point.value))
        for where, point in zip(cells, values, strict=True)
    ]


def extract() -> dict[str, list[Point]]:
    """Return the 'Present' values of every gas and argon's comparison values."""
    rows = _rows()
    files = {name: _column(rows, cells) for name, cells in PRESENT_CELLS.items()}
    files |= {name: _column(rows, cells) for name, cells in OTHER_CELLS.items()}
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
