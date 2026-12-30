# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Every gallery figure is drawn within one code block.

sphinx-gallery saves and closes the open figures at the end of each ``# %%`` block, so
what a later block draws on them never reaches the page, and the build says nothing.
"""

import ast
import re
from pathlib import Path

import pytest

GALLERY = Path(__file__).parents[1] / "docs" / "gallery"
SCRIPTS = sorted(GALLERY.rglob("plot_*.py"))
MAKES_A_FIGURE = re.compile(r"plt\.(figure|subplots|subplot_mosaic)\(")


def drawn_too_late(text):
    """Return (line, name) of each figure or axes used after its own block."""
    starts = [n for n, line in enumerate(text.splitlines(), 1) if line[:4] == "# %%"]
    made, late = {}, []
    for statement in ast.parse(text).body:
        block = sum(start <= statement.lineno for start in starts)
        names = [node for node in ast.walk(statement) if isinstance(node, ast.Name)]
        late += [
            (node.lineno, node.id)
            for node in names
            if isinstance(node.ctx, ast.Load) and made.get(node.id, block) != block
        ]
        if isinstance(statement, ast.Assign) and MAKES_A_FIGURE.search(
            ast.unparse(statement.value)
        ):
            made |= {
                node.id: block for node in names if isinstance(node.ctx, ast.Store)
            }
    return late


@pytest.mark.parametrize("script", SCRIPTS, ids=lambda path: path.stem)
def test_a_figure_is_drawn_in_the_block_that_makes_it(script):
    assert drawn_too_late(script.read_text(encoding="utf-8")) == []


def test_a_later_block_is_noticed():
    text = "# %%\nfig, (a, b) = plt.subplots(2)\na.plot(x)\n# %%\nb.plot(x)\n"
    assert drawn_too_late(text) == [(5, "b")]
    assert drawn_too_late(text + "fig, b = plt.subplots()\nb.plot(x)\n") == [(5, "b")]
