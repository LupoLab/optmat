# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""What ``amplitudes`` serves and refuses with the calculated tables (OEP 12, V16).

These tests need only the package and its stored records, not the development tools.
"""

import copy
import json

import pytest

from optmat._catalogue import dataset
from optmat.constants import AU_ENERGY, E_CHARGE
from optmat.exceptions import ArgumentError, DataError, UnavailableModelError
from optmat.gas import photorecombination as pr
from optmat.gas.gases import Gas

TABLES = [
    ("He", "tong_2005"),
    ("Ne", "tong_2005"),
    ("Ar", "tong_2005"),
    ("Ar", "muller_1999"),
]


def _table(gas: str, potential: str) -> pr.CalculatedTable:
    table = pr.amplitudes(gas, source="calculated", potential=potential)
    assert isinstance(table, pr.CalculatedTable)
    return table


_STORED = pr._CALCULATED_DIRECTORY
"""The stored records, before any test points the module elsewhere."""


def _record(gas: str, potential: str) -> dict:
    path = _STORED / f"{gas}_{potential}.json"
    return json.loads(path.read_text(encoding="utf-8"))


@pytest.mark.parametrize(("gas", "potential"), TABLES)
def test_v16_each_named_potential_returns_its_own_table(gas, potential):
    table = _table(gas, potential)
    record = _record(gas, potential)
    assert table.potential == potential
    assert table.identity.status == "comparison"
    assert table.identity.name == (
        f"photorecombination/{gas}/{record['subshell']}/{potential}"
    )
    assert set(table.identity.sources) == {potential, "nist_asd_2026"}
    # The measured threshold (NIST's first ionisation energy), not the eigenvalue.
    measured = dataset(f"nist_asd_2026/ie_{gas}_I").scaled_values()[0]
    assert table.threshold == pytest.approx(measured * E_CHARGE, rel=1e-15, abs=0)
    assert table.eigenvalue == pytest.approx(
        record["eigenvalue"] * AU_ENERGY, rel=1e-15, abs=0
    )
    assert table.electrons == {"He": 2, "Ne": 6, "Ar": 6}[gas]
    assert table.gaps == ()
    # The identity records the gate of every partial wave and the solver.
    assert tuple(g.wave for g in table.gate) == table.partial_waves
    assert "tools/photorecombination/solver.py version 1" in table.solver
    assert pr.amplitudes(gas, source="calculated", potential=potential) is table


@pytest.fixture
def helium_unconfigured(monkeypatch):
    """Helium with no recommended table configured, as after phase 2 (OEP 12)."""
    monkeypatch.setattr(pr, "_recommended_configuration", dict)


def test_v16_helium_without_its_recommended_table_names_the_comparison(
    helium_unconfigured,
):
    # Phase 3 configures helium's recommended table
    # (tests/test_photorecombination_measured.py); without it the refusal is phase 2's.
    with pytest.raises(UnavailableModelError) as refused:
        pr.amplitudes("He")
    reason = str(refused.value)
    assert "no recommended table is configured for it" in reason
    # Section 6: the failed gate, by 0.138 rad against 0.05 rad, and the call.
    assert "fails the gate on the threshold phase, by 0.138 rad against 0.05 rad" in (
        reason
    )
    assert 'amplitudes("He", source="calculated", potential="tong_2005")' in reason
    # One potential: it may be omitted.
    omitted = pr.amplitudes("He", source="calculated")
    assert isinstance(omitted, pr.CalculatedTable)
    assert omitted.potential == "tong_2005"


def test_v16_neon_names_its_comparison_table():
    # Neon has a measured modulus (modulus("Ne")) and no complex amplitude: no
    # calculated phase passes the gate; argon's refusal is tested in
    # tests/test_photorecombination_modulus.py, neon's decision in
    # tests/test_photorecombination_neon.py.
    with pytest.raises(UnavailableModelError, match="no calculated phase passes") as (
        refused
    ):
        pr.amplitudes("Ne")
    for potential in pr._potentials(Gas.Ne):
        call = f'amplitudes("Ne", source="calculated", potential="{potential}")'
        assert call in str(refused.value)


def test_v16_argon_unconfigured_reads_the_verdict(monkeypatch):
    # Without its configured table, argon's refusal says that a calculated phase
    # passes the gate and that none is configured, and does not claim a failure.
    monkeypatch.setattr(pr, "_recommended_configuration", dict)
    with pytest.raises(UnavailableModelError) as refused:
        pr.amplitudes("Ar")
    reason = str(refused.value)
    assert "no recommended table is configured for it" in reason
    assert "the potential muller_1999 passes the gate" in reason


def test_v16_argon_without_a_potential_lists_the_two():
    with pytest.raises(ArgumentError, match=r"\['tong_2005', 'muller_1999'\]"):
        pr.amplitudes("Ar", source="calculated")


@pytest.mark.parametrize(
    ("gas", "potential", "match"),
    [
        ("Ar", "higuet_2011", "potential='muller_1999'"),
        ("Ar", "nobody_2000", r"its potentials are \['tong_2005', 'muller_1999'\]$"),
        ("He", "muller_1999", r"its potentials are \['tong_2005'\]$"),
        ("Kr", "tong_2005", "built for He, Ne and Ar"),
        ("Xe", None, "built for He, Ne and Ar"),
    ],
)
def test_v16_a_potential_the_gas_does_not_have_is_refused(gas, potential, match):
    with pytest.raises(UnavailableModelError, match=match):
        pr.amplitudes(gas, source="calculated", potential=potential)


def test_a_missing_or_foreign_record_is_a_data_error(tmp_path, monkeypatch):
    monkeypatch.setattr(pr, "_CALCULATED_DIRECTORY", tmp_path)
    pr._calculated_table.cache_clear()
    try:
        with pytest.raises(DataError, match="missing"):
            pr._calculated_table(Gas.He, "tong_2005")
        record = _record("Ar", "tong_2005")
        (tmp_path / "He_tong_2005.json").write_text(
            json.dumps(record), encoding="utf-8"
        )
        with pytest.raises(DataError, match="another table"):
            pr._calculated_table(Gas.He, "tong_2005")
    finally:
        pr._calculated_table.cache_clear()


# -- the reason of the refusal, over any number of tables and gate results ------------


@pytest.fixture
def helium_with_a_second_potential(tmp_path, monkeypatch, helium_unconfigured):
    """Helium with a second calculated table, ``second_2030``, in a scratch directory.

    The second record is the stored one with its potential renamed and its gate set to
    pass; the configuration names both. Yields a function that rewrites the second
    record's gate verdict, or removes the record.
    """
    configuration: dict = copy.deepcopy(pr._calculated_configuration())
    configuration["He"]["potentials"]["second_2030"] = {}
    monkeypatch.setattr(pr, "_calculated_configuration", lambda: configuration)
    monkeypatch.setattr(pr, "_CALCULATED_DIRECTORY", tmp_path)
    stored = _record("He", "tong_2005")
    (tmp_path / "He_tong_2005.json").write_text(json.dumps(stored), encoding="utf-8")

    def second(passed: bool | None) -> None:
        path = tmp_path / "He_second_2030.json"
        if passed is None:
            path.unlink(missing_ok=True)
        else:
            record = copy.deepcopy(stored)
            record["potential"] = "second_2030"
            record["gate"][0]["passed"] = passed
            path.write_text(json.dumps(record), encoding="utf-8")
        pr._calculated_table.cache_clear()

    pr._calculated_table.cache_clear()
    yield second
    pr._calculated_table.cache_clear()


def _helium_reason() -> str:
    with pytest.raises(UnavailableModelError) as refused:
        pr.amplitudes("He")
    return str(refused.value)


def test_helium_with_two_failing_potentials_names_both(helium_with_a_second_potential):
    helium_with_a_second_potential(False)
    reason = _helium_reason()
    for potential in ("tong_2005", "second_2030"):
        assert (
            f"the phase calculated in the potential {potential} fails the gate on the "
            "threshold phase, by 0.138 rad against 0.05 rad"
        ) in reason
        assert f'potential="{potential}")' in reason
    assert "the one-electron tables are available" in reason


def test_helium_with_a_passing_potential_reads_the_verdict(
    helium_with_a_second_potential,
):
    # A calculated phase that passes the gate gives no recommended table unless one is
    # configured: the reason says so, and does not claim that it failed.
    helium_with_a_second_potential(True)
    reason = _helium_reason()
    assert "the potential second_2030 passes the gate" in reason
    assert "no recommended table is configured for it" in reason
    assert "the potential tong_2005 fails the gate" in reason


def test_a_missing_record_is_still_an_unavailable_model(helium_with_a_second_potential):
    # A record that cannot be read leaves the recommended table unavailable, with the
    # data error in the reason, rather than raising the data error itself.
    helium_with_a_second_potential(None)
    reason = _helium_reason()
    assert "the table in the potential second_2030 cannot be read" in reason
    assert "missing" in reason


def test_a_failing_wave_of_a_p_shell_is_named():
    reason = pr._no_recommended(Gas.Ar)
    assert (
        "the potential tong_2005 fails the gate on the threshold phase for the s wave"
    ) in reason
    assert "the potential muller_1999 passes the gate" in reason
