# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Extract Chandrasekharan & Damany (1968): birefringence in the ultraviolet.

- **Table I** (p. 940): sapphire, 36 minima, 161.4-321.1 nm.
- **Table II** (p. 940): MgF2, 30 minima, 150.1-335.3 nm.
- **Table III** (p. 941): synthetic quartz, 28 minima, 150.0-301.8 nm.

The rows are named by the order M of the minimum. The library holds Table I as markup
only and leaves two headings of the others unresolved; all were compared with the images
(TC-1281). The signs of the headings, and two misprints, are errata of the record.
"""

from _library import Point, archive_html_table, archive_table, number, write

DIRECTORY = "Chandrasekharan_1968_BirefringenceSapphireMagnesium"
SOURCE = "chandrasekharan_1968"
HEADINGS = ((0, 2), (0, 5))


def _points(rows: list[list[str]], count: int) -> list[Point]:
    """Return the points of a table set in two halves."""
    cells = [row[start : start + 3] for start in (0, 3) for row in rows]
    if len(cells) != count:
        msg = f"{len(cells)} minima, not {count}"
        raise ValueError(msg)
    return [
        Point(row[0], number(row[1]), number(row[2]), "", " | ".join(row))
        for row in cells
    ]


def extract() -> dict[str, list[Point]]:
    """Return the birefringence of the three crystals, as printed."""
    markup = archive_html_table(DIRECTORY, "tbl_I", label="Table I", image_checked=True)
    sapphire = [row for row in markup if len(row) == 6 and row[0].isdigit()]
    fluoride, quartz = (
        archive_table(DIRECTORY, name, label=label, checked=HEADINGS)[1:]
        for name, label in (("tbl_II", "Table II"), ("tbl_III", "Table III"))
    )
    return {
        f"{material}/{SOURCE}__birefringence_{material}.csv": _points(rows, count)
        for material, rows, count in (
            ("Al2O3", sapphire, 36),
            ("MgF2", fluoride, 30),
            ("SiO2_quartz", quartz, 28),
        )
    }


def main() -> None:
    """Write the data files."""
    write(extract())


if __name__ == "__main__":
    main()
