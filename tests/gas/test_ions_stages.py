# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The ionisation stages of helium, neon and argon (OEP 11; TC-1098, TC-1101)."""

import csv
import math

import pytest

from optmat import _catalogue
from optmat.constants import E_CHARGE, HBAR, C
from optmat.datasets import DATA_DIRECTORY, sources
from optmat.exceptions import UnavailableModelError
from optmat.gas import ions
from optmat.gas.gases import Gas
from optmat.gas.ionisation import hartree_coefficient_squared
from optmat.gas.ionisation_rates import ionisation_rate_model
from optmat.gas.ions import charge_states, ionisation_stage
from optmat.materials import materials

NIST = DATA_DIRECTORY / "external" / "nist_asd"
ROMAN = ("I", "II", "III", "IV", "V", "VI", "VII")
STAGES = {"He": 2, "Ne": 6, "Ar": 6}
ALL = [(gas, q) for gas, n in STAGES.items() for q in range(1, n + 1)]
CM1 = 2 * math.pi * HBAR * C * 100  # J per cm^-1


def _ie_rows() -> dict[str, list[str]]:
    # Both of NIST's ionisation-energy files: cells written ="...".
    rows: dict[str, list[str]] = {}
    for name in ("ionization_energies.csv", "ionization_energies_stages.csv"):
        with (NIST / name).open(newline="", encoding="utf-8") as handle:
            for row in csv.reader(handle):
                if row and row[0].startswith('="'):
                    cells = [c[2:-1] if c.startswith('="') else c for c in row]
                    rows[cells[1]] = cells
    return rows


def _levels(gas: str, charge: int) -> list[dict[str, str]]:
    path = NIST / f"{gas}_{ROMAN[charge]}_levels.tsv"
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quotechar='"'))


def test_the_charge_states_are_registered_ions():
    assert charge_states("He") == ("He", "He+", "He+2")
    assert charge_states(Gas.Ne) == ("Ne", "Ne+", *(f"Ne+{q}" for q in range(2, 7)))
    registry = materials()
    for gas in STAGES:
        neutral, *charged = charge_states(gas)
        assert registry[neutral].kind == "gas"
        assert all(registry[name].kind == "ion" for name in charged)


@pytest.mark.parametrize("gas", ["Kr", "Xe", "N2"])
def test_other_gases_are_refused(gas):
    # Krypton and xenon are outside OEP 11 (Q9); molecules have no ladder here.
    with pytest.raises(UnavailableModelError, match="helium, neon and argon"):
        charge_states(gas)
    with pytest.raises(UnavailableModelError, match="helium, neon and argon"):
        ionisation_stage(gas, 1)


@pytest.mark.parametrize(("gas", "stage"), [("He", 0), ("He", 3), ("Ar", 7)])
def test_a_stage_outside_the_range_is_refused(gas, stage):
    with pytest.raises(UnavailableModelError, match="has stages 1 to"):
        ionisation_stage(gas, stage)


@pytest.mark.parametrize(("gas", "stage"), ALL)
def test_a_stage_joins_two_neighbouring_charge_states(gas, stage):
    record = ionisation_stage(gas, stage)
    ladder = charge_states(gas)
    assert (record.initial, record.final) == ladder[stage - 1 : stage + 1]
    assert record.charge == stage
    assert record.gas == Gas(gas)
    assert record.n_star == pytest.approx(stage / record.kappa, rel=1e-15, abs=0.0)


@pytest.mark.parametrize(("gas", "stage"), ALL)
def test_the_energy_is_nists_to_the_next_ions_ground_level(gas, stage):
    record = ionisation_stage(gas, stage)
    row = _ie_rows()[f"{gas} {ROMAN[stage - 1]}"]
    # The printed value in eV, converted once: exact to rounding.
    assert record.ionization_energy_ev == pytest.approx(
        float(row[9]), rel=1e-15, abs=0.0
    )
    assert record.ionization_energy_sigma / E_CHARGE == pytest.approx(
        float(row[11]), rel=1e-15, abs=0.0
    )
    assert record.sources["ionization_energy"].endswith(f"ie_{gas}_{ROMAN[stage - 1]}")
    # The ionising shell is the last subshell of the initial ion's ground shells.
    n, l = record.orbital  # noqa: E741 - the orbital angular momentum
    last = row[5].split(".")[-1]
    assert (int(last[0]), "spdf".index(last[1])) == (n, l)
    if row[7] == "":
        assert record.terms == ()  # the bare nucleus
        return
    # NIST's ionized level is the first row of the final ion's levels file.
    ground = _levels(gas, stage)[0]
    level = record.terms[0]
    assert (level.term, level.j) == (ground["Term"], ground["J"])
    assert ground["Configuration"].endswith(level.configuration)
    assert (level.energy, level.energy_sigma) == (0.0, 0.0)
    assert level.source == record.sources["ionization_energy"]


@pytest.mark.parametrize(("gas", "stage"), ALL)
def test_the_terms_are_the_ground_configuration_of_the_final_ion(gas, stage):
    record = ionisation_stage(gas, stage)
    if not record.terms:
        assert (gas, stage) == ("He", 2)
        return
    rows = _levels(gas, stage)
    configuration = [r for r in rows if r["Configuration"] == rows[0]["Configuration"]]
    assert [(t.term, t.j) for t in record.terms] == sorted(
        ((r["Term"], r["J"]) for r in configuration),
        key=lambda tj: next(
            float(r["Level (cm-1)"]) for r in configuration if (r["Term"], r["J"]) == tj
        ),
    )
    for level, row in zip(record.terms[1:], configuration[1:], strict=True):
        # The printed value in cm^-1, converted once: exact to rounding.
        assert level.energy == pytest.approx(
            float(row["Level (cm-1)"]) * CM1, rel=1e-15, abs=0.0
        )
        assert level.energy_ev == pytest.approx(
            level.energy / E_CHARGE, rel=1e-15, abs=0.0
        )
        assert level.label == f"{row['Term']}<{row['J']}>"
        assert record.sources[f"terms[{record.terms.index(level)}]"] == level.source
    # p5 and p (two levels), p4, p3, p2 (five), s2 and s (one).
    shell = {1: 2, 2: 5, 3: 5, 4: 5, 5: 2, 6: 1}
    assert len(record.terms) == (1 if gas == "He" else shell[stage])


def test_the_first_stages_terms_are_the_rate_models_fine_structure():
    # Phase 3 builds the channels of the second stage from these terms; the first
    # stage's are those the neutral's rate model already uses (TC-659).
    for gas in ("Ne", "Ar"):
        (_, upper) = ionisation_stage(gas, 1).terms
        assert upper.source == f"nist_asd_2026/level_{gas}+_2P12"


def test_the_status_marks_nists_semi_empirical_and_ab_initio_values():
    provisional = {
        (gas, stage)
        for gas, stage in ALL
        if ionisation_stage(gas, stage).status == "provisional"
    }
    # NIST brackets the energies of Ne IV, Ar III, Ar IV, Ar V (semi-empirical) and
    # parenthesises He II's (ab initio); every level of the ground configurations used
    # is an evaluated datum (TC-1098).
    assert provisional == {("He", 2), ("Ne", 4), ("Ar", 3), ("Ar", 4), ("Ar", 5)}
    assert "ab initio" in ionisation_stage("He", 2).status_reason
    assert "semi-empirical" in ionisation_stage("Ar", 4).status_reason
    assert ionisation_stage("Ar", 2).status_reason == ""


@pytest.mark.parametrize("gas", ["He", "Ne", "Ar"])
def test_the_first_stage_has_the_rate_models_coefficient(gas):
    coefficient = ionisation_stage(gas, 1).structure_coefficient
    assert coefficient is not None
    model = ionisation_rate_model(gas, 800e-9)
    assert coefficient.value == model.structure_coefficient
    assert coefficient.normalisation == "tong_2002"
    assert coefficient.status == "validated"
    # The rate model's own conversion to ADK's normalisation, at the same energy.
    lowest = min(c.ionization_energy_au for c in model.channels)
    squared = model._coefficient_squared(lowest)  # pyright: ignore[reportPrivateUsage]
    assert coefficient.kappa_l_squared == pytest.approx(squared, rel=1e-12, abs=0.0)


@pytest.mark.parametrize("gas", ["He", "Ne", "Ar"])
def test_the_second_stage_has_its_rate_models_coefficient(gas):
    # OEP 11, phase 3: He+'s is the scaled hydrogen orbital, Ne+'s and Ar+'s are
    # computed in their potentials; each is the one its rate model uses.
    record = ionisation_stage(gas, 2)
    coefficient = record.structure_coefficient
    assert coefficient is not None
    model = ionisation_rate_model(f"{gas}+", 800e-9)
    assert coefficient.value == model.structure_coefficient
    assert coefficient.normalisation == "tong_2002"
    lowest = min(c.ionization_energy_au for c in model.channels)
    squared = model._coefficient_squared(lowest)  # pyright: ignore[reportPrivateUsage]
    # The stage's kappa is NIST's energy, the channel's the same dataset: rounding.
    assert coefficient.kappa_l_squared == pytest.approx(squared, rel=1e-12, abs=0.0)
    assert record.sources["structure_coefficient"] == coefficient.source
    expected = "validated" if gas == "He" else "provisional"
    assert coefficient.status == expected


@pytest.mark.parametrize("stage", [3, 4, 5, 6])
def test_the_later_stages_of_neon_take_hartrees_formula(stage):
    record = ionisation_stage("Ne", stage)
    coefficient = record.structure_coefficient
    assert coefficient is not None
    n_star = record.n_star
    expected = hartree_coefficient_squared(n_star, n_star - 1)
    assert coefficient.kappa_l_squared == pytest.approx(expected, rel=1e-15, abs=0.0)
    assert coefficient.value**2 == pytest.approx(expected, rel=1e-14, abs=0.0)
    assert (coefficient.normalisation, coefficient.status) == ("adk", "untested")


@pytest.mark.parametrize("stage", [3, 4, 5, 6])
def test_the_later_stages_of_argon_take_mironovs_hartree_fock_coefficient(stage):
    # The maintainer's decision (OEP 11, Part II, phase 4 continued; TC-1197): the
    # coefficient of the 3p orbital of the stage's initial ion from Table III of
    # Mironov et al., read from the curated dataset, twice the printed value in ADK's
    # normalisation (TC-1099). Exact: a doubling.
    record = ionisation_stage("Ar", stage)
    coefficient = record.structure_coefficient
    assert coefficient is not None
    key = f"mironov_2025/exact_{record.initial}"
    (dataset,) = [d for d in sources()["mironov_2025"].datasets if d.key == key]
    value = 2 * float(dataset.scaled_values()[0])
    assert coefficient.value == value
    assert coefficient.kappa_l_squared == value**2
    assert (coefficient.normalisation, coefficient.status) == ("adk", "untested")
    assert coefficient.source == record.sources["structure_coefficient"] == key
    assert "Mironov et al." in record.reasons["structure_coefficient"]


def test_a_coefficient_that_is_not_mironovs_hartree_fock_value_is_refused(
    monkeypatch,
):
    # The stage record takes the dataset only if it is the Hartree-Fock ("exact")
    # coefficient of the ion in the normalisation TC-1099 settled; here the Hartree
    # column is put in its place, so that the check is seen to act.
    real = _catalogue.dataset

    def swapped(key: str):
        return real("mironov_2025/hartree_Ar+2" if key.startswith("mironov") else key)

    monkeypatch.setattr(ions, "_dataset", swapped)
    with pytest.raises(
        UnavailableModelError, match=r"not Mironov et al\.'s Hartree-Fock"
    ):
        ionisation_stage("Ar", 3)


def test_hartrees_formula_against_mironovs_hartree_fock_coefficients():
    # An observation for the later stages' uncertainty (OEP 11 §4.5, Q5): Hartree's
    # formula with l* = n* - 1 at NIST's energy against Mironov et al.'s Hartree-Fock
    # coefficients of argon's ions, both in ADK's normalisation (twice theirs,
    # TC-1099). The ratio of the coefficients falls from 0.84 (Ar+2) to 0.63 (Ar+5);
    # the rate goes as its square. Bounds at the third digit, the table's.
    ratios = []
    # Hartree's formula is no longer the stages' coefficient (TC-1197): it is computed
    # here, at the stage's n*, and compared with the dataset.
    for stage in (3, 4, 5, 6):
        record = ionisation_stage("Ar", stage)
        (exact,) = [
            d
            for d in sources()["mironov_2025"].datasets
            if d.id == f"exact_{record.initial}"
        ]
        n_star = record.n_star
        hartree = math.sqrt(hartree_coefficient_squared(n_star, n_star - 1))
        ratios.append(hartree / (2 * float(exact.scaled_values()[0])))
    assert [round(r, 2) for r in ratios] == [0.84, 0.71, 0.67, 0.63]


def test_configuration_matching():
    # The levels form lists closed subshells the ionisation-energies form omits.
    assert ions._in_configuration("3s2.3p4", "3p4")  # pyright: ignore[reportPrivateUsage]
    assert ions._in_configuration("1s2.2s2", "2s2")  # pyright: ignore[reportPrivateUsage]
    assert ions._in_configuration("2p5", "2p5")  # pyright: ignore[reportPrivateUsage]
    # An s hole, an excited electron and a shorter string are other configurations.
    assert not ions._in_configuration("3s.3p5", "3p4")  # pyright: ignore[reportPrivateUsage]
    assert not ions._in_configuration("3s.3p4", "3p4")  # pyright: ignore[reportPrivateUsage]
    assert not ions._in_configuration("2p", "2s2.2p")  # pyright: ignore[reportPrivateUsage]
    assert not ions._in_configuration("(3P).3p4", "3p4")  # pyright: ignore[reportPrivateUsage]


# The manual's tables (docs/ions.md and docs/ionisation.md), rendered from the module.
DOCS = DATA_DIRECTORY.parents[2] / "docs"


def _section(page: str, marker: str) -> str:
    text = (DOCS / page).read_text(encoding="utf-8")
    start, end = f"<!-- {marker}:start -->\n", f"<!-- {marker}:end -->"
    return text[text.index(start) + len(start) : text.index(end)]


def _stage_table() -> str:
    lines = [
        "| Gas | Stage | Ion → ion | I_p (eV) | ± (eV) | Shell | n* "
        "| Structure coefficient | Status |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for gas, stage in ALL:
        record = ionisation_stage(gas, stage)
        n, l = record.orbital  # noqa: E741
        c = record.structure_coefficient
        coefficient = (
            "not chosen"
            if c is None
            else f"{c.value:.3f} ({c.normalisation}, {c.status})"
        )
        sigma = record.ionization_energy_sigma / E_CHARGE
        lines.append(
            f"| {gas} | {stage} | {record.initial} → {record.final} "
            f"| {record.ionization_energy_ev:.4f} | {sigma:.2g} | {n}{'spdf'[l]} "
            f"| {record.n_star:.3f} | {coefficient} | {record.status} |"
        )
    return "\n".join(lines) + "\n"


def _terms_table() -> str:
    lines = [
        "| Ion | Levels of the ground configuration, eV above the lowest |",
        "|---|---|",
    ]
    for gas, stage in ALL:
        record = ionisation_stage(gas, stage)
        if not record.terms:
            levels = "none: the bare nucleus"
        else:
            levels = ", ".join(
                f"{t.label} {t.energy_ev:.4f}" if t.energy else f"{t.label} 0"
                for t in record.terms
            )
        lines.append(f"| {record.final} | {levels} |")
    return "\n".join(lines) + "\n"


def _first_lines_table() -> str:
    lines = [
        "| Ion | Upper level | Energy (eV) | Dataset |",
        "|---|---|---|---|",
    ]

    def order(d) -> tuple[int, int, str]:
        element = d.material.split("+")[0]
        return ("HeNeAr".index(element), charge_states(element).index(d.material), d.id)

    datasets = sorted(
        (d for d in sources()["nist_asd_2026"].datasets if "first_line" in d.id),
        key=order,
    )
    for d in datasets:
        p = d.parameters
        energy = float(d.scaled_values()[0]) * CM1 / E_CHARGE
        lines.append(
            f"| {d.material} | {p['configuration']} {p['term']}<{p['j']}> "
            f"| {energy:.4f} | `{d.id}` |"
        )
    return "\n".join(lines) + "\n"


def _ion_parameters_table() -> str:
    lines = [
        "| Ion | Its ionisation (stage) | I_p (eV) | Source | n* | First line (eV) |",
        "|---|---|---|---|---|---|",
    ]
    by_id = {d.id: d for d in sources()["nist_asd_2026"].datasets}
    for gas, stage in ALL:
        if stage == 1:
            continue
        record = ionisation_stage(gas, stage)
        ion = record.initial
        first = by_id[f"level_{ion}_first_line"]
        energy = float(first.scaled_values()[0]) * CM1 / E_CHARGE
        same = by_id.get(f"level_{ion}_first_line_same_spin")
        line = f"{energy:.3f}"
        if same is not None:
            other = float(same.scaled_values()[0]) * CM1 / E_CHARGE
            line += f" ({other:.3f} keeping the multiplicity)"
        source = record.sources["ionization_energy"].split("/")[1]
        lines.append(
            f"| {ion} | {record.initial} → {record.final} ({stage}) "
            f"| {record.ionization_energy_ev:.4f} | {source} | {record.n_star:.3f} "
            f"| {line} |"
        )
    return "\n".join(lines) + "\n"


@pytest.mark.parametrize(
    ("page", "marker", "render"),
    [
        ("ions.md", "ion-stages", _stage_table),
        ("ions.md", "ion-terms", _terms_table),
        ("ions.md", "ion-first-lines", _first_lines_table),
        ("ionisation.md", "ion-parameters", _ion_parameters_table),
    ],
)
def test_the_manuals_tables_are_current(page, marker, render):
    assert _section(page, marker) == render()
