# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""Extract Okhrimchuk et al. (2009), Table 2: multiphoton absorption and thresholds.

The group library holds the table only as markup, with each column of the body run
together in one cell ("61554610<sup>4</sup>Not reached4455"). :data:`ROWS` divides the
columns as the table's image shows them, and the script refuses the table unless the
pieces, put back together, are the library's cells. The multiphoton coefficients are
separate in the markup and are read from it, in the image's order (TC-1207).
"""

import re
from typing import NamedTuple

from _library import Point, archive_html_table, number, write

DIRECTORY = "Okhrimchuk_2009_CascadedNonlinearAbsorption"


class Row(NamedTuple):
    """One material's cells, divided as in the table's image."""

    material: str
    orders: str
    """The orders K, one digit per printed line of the material."""
    without: str
    """Threshold energy without the cylindrical lens, nJ."""
    with_lens: str
    """Threshold energy with the cylindrical lens, nJ."""
    intensity: str
    """Threshold intensity, 1e13 W/cm2."""


ROWS = (
    Row("YAG", "5", "61", "610", "4.8"),
    Row("YAG:Nd3+", "", "55", "580", "4.5"),
    Row("YAG:Cr4+", "", "46", "1200", "4-9"),
    Row("RbPb2Cl5:Dy3+", "", "", "9", "0.66"),
    Row("ZnSe:Cr2+", "", "104", "", "850"),  # 10^4, its superscript flattened
    Row("ZnSe-polycr.", "2", "Not reached", "Not reached", ""),
    Row("Fused silica", "56", "44", "460", "3.6"),
    Row("BK7", "345", "55", "550", "4.4"),
)
TIMES = "\N{MULTIPLICATION SIGN}"
COEFFICIENT = re.compile(rf"([\d.]+) {TIMES} 10(-\d+) cm(\d)/W(\d)")
COEFFICIENTS = (
    ("YAG", 5, -51),
    ("SiO2", 5, -51),
    ("SiO2", 6, -65),
    ("BK7", 3, -24),
    ("BK7", 4, -38),
    ("BK7", 5, -51),
)
"""Material, order and power of ten (the dataset's scale), down the image's column."""
DATASETS = {
    "YAG": ("YAG", "YAG"),
    "YAG:Nd3+": ("YAG", "YAG_Nd"),
    "YAG:Cr4+": ("YAG", "YAG_Cr"),
    "Fused silica": ("SiO2", "SiO2"),
    "BK7": ("BK7", "BK7"),
}
"""The rows curated: the material's id and the ending of the dataset's."""


def _body() -> list[str]:
    """Return the table's one body row, checked against the image's division."""
    rows = archive_html_table(DIRECTORY, "tbl_2", label="Table 2", image_checked=True)
    body = ["".join(cell.split()) for cell in rows[-1]]
    divided = ("".join("".join(column).split()) for column in zip(*ROWS, strict=True))
    for index, expected in zip((0, 1, 3, 4, 5), divided, strict=True):
        if body[index] != expected:
            msg = f"{DIRECTORY}: column {index} reads {body[index]!r}, not {expected!r}"
            raise ValueError(msg)
    return rows[-1]


def _coefficients(cell: str) -> dict[str, list[Point]]:
    """Return the files of the multiphoton absorption coefficients."""
    printed = list(COEFFICIENT.finditer(cell))
    files = {}
    for match, (material, order, power) in zip(printed, COEFFICIENTS, strict=True):
        mantissa, exponent, length, intensity = match.groups()
        # beta_K has the unit cm^(2K-3)/W^(K-1), so the unit repeats the order.
        found = (int(exponent), int(length), int(intensity))
        if found != (power, 2 * order - 3, order - 1):
            msg = f"{DIRECTORY}: {match.group()!r} is not {material}'s beta_{order}"
            raise ValueError(msg)
        files[f"{material}/okhrimchuk_2009__beta{order}_{material}.csv"] = [
            Point("800", "800", number(mantissa), printed=f"{order} | {match.group()}")
        ]
    return files


def extract() -> dict[str, list[Point]]:
    """Return the data files' points."""
    files = _coefficients(_body()[2])
    for row in ROWS:
        if row.material not in DATASETS:
            continue
        material, ending = DATASETS[row.material]
        # One dataset for each beam: the cylindrical lens makes it astigmatic.
        for focusing, energy in (
            ("spherical", row.without),
            ("astigmatic", row.with_lens),
        ):
            name = f"okhrimchuk_2009__threshold_energy_{ending}_{focusing}.csv"
            files[f"{material}/{name}"] = [
                Point("800", "800", number(energy), printed=energy)
            ]
        if row.material != "YAG:Cr4+":  # an interval, "4-9"
            files[f"{material}/okhrimchuk_2009__threshold_intensity_{ending}.csv"] = [
                Point("800", "800", number(row.intensity), printed=row.intensity)
            ]
    return files


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
