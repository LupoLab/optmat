# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Rodriguez & Taylor (1998), Table 2: cross-phase n2 of four materials.

Table 2 (p. 860; group library ``tbl_2``) prints the nonlinear index measured from the
phase a pump pulse at 800 nm puts on a probe at 400 nm, ``3.49 ± 0.75`` in units of
10^-16 cm^2/W, and a calculated value, for fused silica, BK-7, and the o and e rays of
beta-BBO and KD*P. The two rays of a crystal are rows under a row that carries only the
crystal's name. Every measured value is taken, one dataset per material and ray.

The library marks one cell unresolved, the row label 'KD*P' (row 6, column 0, counted
from 0 with the header): compared with the table's image, it reads KD*P. Every cell of
the table was compared with the image.
"""

from _library import Point, archive_table, number, write

DIRECTORY = "Rodriguez_1998_MeasurementCrossphaseModulation"
PUMP_NM = "800"
# The first column as printed, row by row, and the data file of each row with a value.
ROWS = (
    ("SiO_{2}", "SiO2/rodriguez_1998__n2_xpm_SiO2.csv"),
    ("BK-7", "BK7/rodriguez_1998__n2_xpm_BK7.csv"),
    ("\\beta-BBO", None),
    ("o-ray", "BBO/rodriguez_1998__n2_xpm_BBO_o.csv"),
    ("e-ray", "BBO/rodriguez_1998__n2_xpm_BBO_e.csv"),
    ("KD*P", None),
    ("o-ray", "DKDP/rodriguez_1998__n2_xpm_DKDP_o.csv"),
    ("e-ray", "DKDP/rodriguez_1998__n2_xpm_DKDP_e.csv"),
)


def extract() -> dict[str, list[Point]]:
    """Return the measured cross-phase n2 of each material and ray."""
    rows = archive_table(DIRECTORY, "tbl_2", label="Table 2", checked=[(6, 0)])
    if rows[0] != ["Material", "n_{2}^{meas}", "n_{2}^{calc}"]:
        msg = f"Table 2: unexpected header {rows[0]}"
        raise ValueError(msg)
    if [cells[0] for cells in rows[1:]] != [label for label, _ in ROWS]:
        msg = f"Table 2: unexpected rows {[cells[0] for cells in rows[1:]]}"
        raise ValueError(msg)
    files = {}
    crystal = ""
    for cells, (label, name) in zip(rows[1:], ROWS, strict=True):
        if name is None:  # a crystal's name, above its two rays
            if cells[1] or cells[2]:
                msg = f"Table 2: values on the row of a crystal's name, {cells}"
                raise ValueError(msg)
            crystal = label.replace("\\beta", "beta") + " "
            continue
        if not label.endswith("-ray"):
            crystal = ""
        value, _, sigma = cells[1].partition("\N{PLUS-MINUS SIGN}")
        printed = crystal + " | ".join(cells)
        files[name] = [Point(label, PUMP_NM, number(value), number(sigma), printed)]
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
