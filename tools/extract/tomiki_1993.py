# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Tomiki et al. (1993), Table I: the exciton shoulder of YAG's epsilon_2.

The table lists the maxima of three spectra side by side, each as a mark ("ws", a weak
shoulder) and an energy. Only the lowest entry of epsilon_2, which the paper assigns to
the exciton, is a curated quantity. The library holds the table only as markup; the
entry was compared with the table's image (TC-1209).
"""

from _library import Point, archive_html_table, number, write

DIRECTORY = "Tomiki_1993_OpticalSpectraY3Al5O12YAG"


def extract() -> dict[str, list[Point]]:
    """Return the data file's points."""
    rows = archive_html_table(DIRECTORY, "tbl_I", label="Table I", image_checked=True)
    header, first = rows[0], rows[1]
    # The first row: nothing in R(E), then "ws 7.00" in epsilon_2 and "ws 7.09" in the
    # loss function.
    if len(header) != 3 or "varepsilon_{2}" not in header[1] or len(first) != 6:
        msg = f"{DIRECTORY}: Table I does not have its three pairs of columns"
        raise ValueError(msg)
    mark, energy = first[2:4]
    if first[:2] != ["", ""] or mark != "ws":
        msg = f"{DIRECTORY}: Table I does not begin with epsilon_2's weak shoulder"
        raise ValueError(msg)
    point = Point("1", "", number(energy), printed=f"{mark} | {energy}")
    return {"YAG/tomiki_1993__exciton.csv": [point]}


def main() -> None:
    """Write the data file."""
    write(extract())


if __name__ == "__main__":
    main()
