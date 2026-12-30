# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Shared helpers of the extraction scripts: read library tables, write data files.

Each ``tools/extract/<source>.py`` defines ``extract() -> dict[str, list[Point]]``
mapping a data file, ``<gas>/<source>__<dataset>.csv`` as the source record's ``file``
names it, to its points, taken from the extracted tables of the curators' paper
library, and a ``main()`` that writes them. The file lives in ``data/values/<family>/``,
the family of the quantity of the dataset that names it (:func:`path`). The
library-marked test re-runs every ``extract()`` and compares with the committed files,
so a file is always what its script makes of the library.

The library is a private collection of the papers. It has two forms, and a script
reads the one its paper was curated from.

- The earlier library, at ``$PAPER_LIBRARY``: each paper in a directory named by the
  source record's ``library`` key, with its tables extracted under ``tables/`` and the
  data files that go with the paper (supporting information, an author's data file, a
  database's table) kept byte for byte under ``data/NN/`` (paperextract's ``attach``,
  with the file's origin in the paper's ``extraction.json``). :func:`table` and
  :func:`attachment` read it.
- The research group's library, at ``$GROUP_LIBRARY``, which supersedes it for new
  sources: one archive per paper, ``<library>.zip``, with each table as
  ``tables/<id>.json`` (its label, its cells, and the cells on which the library's
  independent readings of the page disagree), and the original PDFs in the folder
  beside it, ``<name>-originals/<library>.pdf``. :func:`archive_table` and
  :func:`archive_original` read it. The table ids of the two libraries differ, so a
  script written for one does not read the other. :func:`archive_html_table` reads a
  group-library table that is held only as the library's HTML reading, with no cells.

Without either the committed files are the data, and nothing else in the package needs
them.
"""

import csv
import functools
import html.parser
import json
import os
import re
import tomllib
import zipfile
from collections.abc import Collection, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Final

from optmat.datasets import data_file

LIBRARY: Final = Path(os.environ.get("PAPER_LIBRARY", "PAPER_LIBRARY-is-not-set"))
"""The paper library (``$PAPER_LIBRARY``); a path that names the variable when unset."""
GROUP_LIBRARY: Final = Path(os.environ.get("GROUP_LIBRARY", "GROUP_LIBRARY-is-not-set"))
"""The group's library (``$GROUP_LIBRARY``); names the variable when unset."""
DATA: Final = Path(__file__).resolve().parents[2] / "src" / "optmat" / "data"
COLUMNS: Final = ("row", "x", "value", "sigma", "printed")


@dataclass(frozen=True)
class Point:
    """One extracted value: row id, the numbers as printed, and the raw cells."""

    row: str
    x: str
    value: str
    sigma: str = ""
    printed: str = ""
    extra: Mapping[str, str] = field(default_factory=dict)
    """The dataset's extra columns (``x_upper``, a per-row condition), as printed."""


def attachment(directory: str, name: str) -> Path:
    """Return a data file attached to a library paper, by its file name."""
    found = sorted((LIBRARY / directory).glob(f"data/*/{name}"))
    if len(found) != 1:
        msg = f"{directory}: {len(found)} attached files named {name!r}, not one"
        raise FileNotFoundError(msg)
    return found[0]


def table(directory: str, table_id: str) -> list[list[str]]:
    """Return a library table's rows (header first) as lists of cell strings."""
    path = LIBRARY / directory / "tables" / f"{table_id}.csv"
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.reader(handle))


class UnresolvedCellsError(ValueError):
    """A group-library table has cells or a structure its script has not checked."""


def archive_table(
    directory: str,
    table_id: str,
    *,
    label: str,
    checked: Collection[tuple[int, int]] = (),
    structure_checked: bool = False,
) -> list[list[str]]:
    """Return a group-library table's rows (header first) as lists of cell strings.

    ``label`` is the table's label as the paper prints it ("Table 2"). The archive's
    ids are positional, so the label is compared with the archive's own and a
    mismatch raises: a script then never reads another table after the paper has
    been processed again.

    The library marks the cells on which its independent readings of the page
    disagree, and a table whose row and column structure it could not confirm.
    Either raises :class:`UnresolvedCellsError` unless the script states that it
    compared them with the table's image: ``checked`` lists the marked cells
    (row, column, counted from zero with the header) and ``structure_checked``
    covers the structure. What the comparison found goes in the review register.
    """
    archive = GROUP_LIBRARY / f"{directory}.zip"
    with zipfile.ZipFile(archive) as handle:
        record = json.loads(handle.read(f"tables/{table_id}.json").decode("utf-8"))
    if record["label"] != label:
        msg = f"{directory}: {table_id} is {record['label']!r}, not {label!r}"
        raise ValueError(msg)
    unresolved = {(row, column) for row, column in record["unresolved_cells"]}
    missed = sorted(unresolved - set(checked))
    if missed:
        msg = f"{directory}: {table_id} has unresolved cells not checked: {missed}"
        raise UnresolvedCellsError(msg)
    if record["structure"] != "agreed" and not structure_checked:
        msg = f"{directory}: the structure of {table_id} is {record['structure']!r}"
        raise UnresolvedCellsError(msg)
    return [[str(cell) for cell in row] for row in record["cells"]]


class _HtmlRows(html.parser.HTMLParser):
    """Collect the text of each ``<td>``/``<th>`` cell, row by row."""

    def __init__(self) -> None:
        super().__init__()
        self.rows: list[list[str]] = []
        self._cell: list[str] | None = None

    def handle_starttag(
        self,
        tag: str,
        attrs: list[tuple[str, str | None]],  # noqa: ARG002 (the base's signature)
    ) -> None:
        if tag == "tr":
            self.rows.append([])
        elif tag in {"td", "th"}:
            self._cell = []

    def handle_endtag(self, tag: str) -> None:
        if tag in {"td", "th"} and self._cell is not None:
            self.rows[-1].append("".join(self._cell).strip())
            self._cell = None

    def handle_data(self, data: str) -> None:
        if self._cell is not None:
            self._cell.append(data)


def archive_html_table(
    directory: str, table_id: str, *, label: str | None, image_checked: bool = False
) -> list[list[str]]:
    """Return the rows of a group-library table that the library holds only as markup.

    Some tables come with no cells, only the library's HTML reading of the page (a
    table set in two halves side by side, say), with no cell-level marks: the library
    then cannot say which cells its readings disagree on, and its structure is not
    confirmed. Such a table is refused unless the script states ``image_checked``:
    that every cell it uses was compared with the table's image, as recorded in the
    review register. A table for which the library holds cells is refused here: it is
    read with :func:`archive_table`, whose checks this function must not bypass. Each
    ``<tr>`` gives one list of its cells' text, spans ignored; the script picks the
    rows and columns it needs.

    ``label`` is compared as in :func:`archive_table`. A table that the archive holds
    without a label takes ``None``; the script must then check that the layout is that
    of the table it expects.
    """
    archive = GROUP_LIBRARY / f"{directory}.zip"
    with zipfile.ZipFile(archive) as handle:
        record = json.loads(handle.read(f"tables/{table_id}.json").decode("utf-8"))
    if record["label"] != label:
        msg = f"{directory}: {table_id} is {record['label']!r}, not {label!r}"
        raise ValueError(msg)
    if record.get("cells"):
        msg = (
            f"{directory}: {table_id} has the library's cells; read it with "
            "archive_table, which checks its unresolved cells and structure"
        )
        raise ValueError(msg)
    if not image_checked:
        msg = f"{directory}: {table_id} is markup only; compare it with its image"
        raise UnresolvedCellsError(msg)
    parser = _HtmlRows()
    parser.feed(record["html"])
    return parser.rows


def archive_original(directory: str, suffix: str = "") -> Path:
    """Return the PDF of a group-library paper, or of a supplement of it.

    ``suffix`` names a supplement as the library does (``"si1"`` for the first).
    """
    originals = GROUP_LIBRARY.with_name(f"{GROUP_LIBRARY.name}-originals")
    name = f"{directory}.{suffix}.pdf" if suffix else f"{directory}.pdf"
    path = originals / name
    if not path.is_file():
        msg = f"{directory}: no original {name!r} beside the group library"
        raise FileNotFoundError(msg)
    return path


MINUS: Final = "\N{MINUS SIGN}"
_TIMES_POWER = re.compile(r"^\s*([-+]?[\d.]+)\s*\\times\s*10\^\{?([-+]?\d+)\}?\s*$")


def number(cell: str) -> str:
    r"""Return the number printed in a cell, exactly as printed.

    Strips whitespace and a trailing ``\times 10^{k}`` column factor (the caller's
    dataset scale accounts for it), turns a Unicode minus into ``-`` and drops a
    leading ``+``. Raises ``ValueError`` if what remains is not a plain number.
    """
    text = cell.strip().replace(MINUS, "-")
    match = _TIMES_POWER.match(text)
    if match:
        text = match.group(1)
    text = text.removeprefix("+")
    float(text)  # raises ValueError on anything that is not a plain number
    return text


@functools.cache
def _named() -> dict[str, tuple[str, tuple[str, ...]]]:
    """Return the quantity and extra columns of the dataset that names each file."""
    named = {}
    for record in sorted((DATA / "sources").glob("*.toml")):
        with record.open("rb") as handle:
            for entry in tomllib.load(handle).get("datasets", []):
                if "file" in entry:
                    columns = tuple(entry.get("columns", {}))
                    named[entry["file"]] = (entry["quantity"], columns)
    return named


def columns(relative: str) -> tuple[str, ...]:
    """Return a data file's columns: the five common ones, then the declared extras."""
    return COLUMNS + _named()[relative][1]


def path(relative: str) -> Path:
    """Return where a data file lives, ``data/values/<family>/<relative>``.

    The family is that of the quantity of the dataset whose record names the file;
    a file no dataset names is an error (add its dataset to the record first).
    """
    named = _named()
    if relative not in named:
        msg = f"no dataset names the file {relative!r}"
        raise KeyError(msg)
    return data_file(named[relative][0], relative)


def write(files: dict[str, list[Point]]) -> None:
    """Write each data file where :func:`path` puts it."""
    for relative, points in files.items():
        target = path(relative)
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            header = columns(relative)
            writer.writerow(header)
            for point in points:
                if set(point.extra) != set(header[len(COLUMNS) :]):
                    msg = f"{relative}: row {point.row!r} does not fill {header}"
                    raise ValueError(msg)
                writer.writerow(
                    [point.row, point.x, point.value, point.sigma, point.printed]
                    + [point.extra[name] for name in header[len(COLUMNS) :]]
                )
        print(f"wrote {len(points)} points to {target.relative_to(DATA)}")
