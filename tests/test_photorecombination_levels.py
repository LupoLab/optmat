# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The NIST levels of OEP 12's gate, against the files held as returned (phase 2).

``tools/photorecombination/nist_levels.py`` writes the ns thresholds and the Rydberg
levels of the gate on the threshold phase as datasets of ``nist_asd_2026``; this checks
that the record holds exactly what it writes from the NIST files, and what the gate
needs of them.
"""

import contextlib
import importlib.util
import io
import sys
from pathlib import Path

import pytest

from optmat.datasets import DATA_DIRECTORY, sources

_TOOL = Path(__file__).resolve().parents[1] / "tools" / "photorecombination"
RECORD = DATA_DIRECTORY / "sources" / "nist_asd_2026.toml"


def _tool():
    key = "photorecombination_nist_levels"
    if key not in sys.modules:
        spec = importlib.util.spec_from_file_location(key, _TOOL / "nist_levels.py")
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        sys.modules[key] = module
        spec.loader.exec_module(module)
    return sys.modules[key]


def _written() -> str:
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        _tool().main()
    return out.getvalue()


def test_the_record_holds_what_the_tool_writes():
    written = _written()
    assert written.strip() in RECORD.read_text(encoding="utf-8")
    ids = [line.split('"')[1] for line in written.splitlines() if line.startswith("id =")]
    record = {d.id for d in sources()["nist_asd_2026"].datasets}
    assert set(ids) <= record
    assert len(ids) == 2 + 1 + 2 * (4 + 12)


@pytest.mark.parametrize(("gas", "wave", "n"), [("Ar", "s", 9), ("Ar", "d", 7),
                                                 ("Ne", "s", 10), ("Ne", "d", 10)])
def test_the_gate_uses_the_highest_complete_configuration(gas, wave, n):
    # The highest n for which the file lists every level of np5 n<wave>: 4 for s
    # (J = 2, 1 on the 2P3/2 core; 0, 1 on 2P1/2) and 12 for d.
    tool = _tool()
    assert tool.complete(gas, wave) == n
    levels = tool.configurations(gas)[(wave, n)]
    assert len(levels) == tool.LEVELS_PER_CONFIGURATION[wave]
    cores = sorted(level["Configuration"].split("<")[1][0] for level in levels)
    per_core = {"s": (2, 2), "d": (4, 8)}[wave]  # (2P1/2, 2P3/2)
    assert (cores.count("1"), cores.count("3")) == per_core


def test_the_ns_thresholds_are_the_ions_2s_levels():
    record = {d.id: d for d in sources()["nist_asd_2026"].datasets}
    for gas, configuration in (("Ne", "2s.2p6"), ("Ar", "3s.3p6")):
        level = record[f"level_{gas}+_2S12"]
        assert level.parameters["configuration"] == configuration
        assert (level.parameters["term"], level.parameters["j"]) == ("2S", "1/2")
        assert level.material == f"{gas}+"
        assert level.use == "primary"
