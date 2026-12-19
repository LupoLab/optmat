# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""The ions of helium, neon and argon (OEP 11).

A gas driven beyond its first ionisation passes through a ladder of ions. Each ion is
a material of its own (kind ``ion``): ``He+`` and ``He+2`` (the bare nucleus), ``Ne+``
and ``Ne+2`` to ``Ne+6``, ``Ar+`` and ``Ar+2`` to ``Ar+6`` (TC-1099). This module
describes the steps between them.

The *stage* :math:`q` removes the :math:`q`-th electron, X\ :sup:`(q-1)+` to
X\ :sup:`q+`, and the charge the electron leaves behind is :math:`Z = q`. Helium has two
stages and neon and argon six; krypton and xenon are not covered. For each stage
:func:`ionisation_stage` returns an :class:`IonisationStage`:

- the **ionisation energy**, from the lowest level of the initial ion to the lowest
  level of the final one (NIST ASD, ``nist_asd_2026``; TC-443, TC-1097);
- the **ionising shell**, the outer shell of the initial ion: 1s for helium, 2p for
  neon and 3p for argon at every stage;
- the **levels of the final ion's ground configuration** with their energies above its
  lowest level (:class:`IonLevel`): the terms and fine structure a stage can leave the
  next ion in (for neon and argon three terms after stages two to four, one after the
  first, fifth and sixth);
- the **structure coefficient** the stage's tunnelling rate would use, with its formula
  and normalisation (:class:`StructureCoefficient`), where one is chosen;
- a **status** for its spectroscopic data: ``validated`` where every value is NIST's
  evaluated datum, ``provisional`` where NIST marks one as semi-empirical or ab initio.

:func:`charge_states` lists the materials of the ladder, the neutral first.

The rates of the stages beyond the first are not provided here: the first stage's rate
is :func:`optmat.gas.ionisation_rates.ionisation_rate_model`, which takes the neutral
gases only.

Examples
--------
>>> charge_states("Ar")
('Ar', 'Ar+', 'Ar+2', 'Ar+3', 'Ar+4', 'Ar+5', 'Ar+6')
>>> stage = ionisation_stage("Ar", 2)
>>> stage.initial, stage.final, stage.charge, stage.orbital
('Ar+', 'Ar+2', 2, (3, 1))
>>> round(stage.ionization_energy_ev, 5)
27.62967
>>> [(level.label, round(level.energy_ev, 3)) for level in stage.terms]
[('3P<2>', 0.0), ('3P<1>', 0.138), ('3P<0>', 0.195), ('1D<2>', 1.737), ('1S<0>', 4.124)]
"""

import math
import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Final, Literal

from optmat import _catalogue
from optmat.constants import AU_ENERGY, E_CHARGE, HBAR, C
from optmat.datasets import Dataset
from optmat.exceptions import UnavailableModelError
from optmat.gas.gases import Gas, as_gas
from optmat.gas.ionisation import hartree_coefficient_squared, ionisation_parameters
from optmat.identity import Status

__all__ = [
    "IonLevel",
    "IonisationStage",
    "StructureCoefficient",
    "charge_states",
    "ionisation_stage",
]

# ----------------------------------------------------------------------------------
# The stage records (OEP 11, phase 1)
# ----------------------------------------------------------------------------------

_SOURCE: Final = "nist_asd_2026"
"""The record of the energies and levels (TC-443, TC-663, TC-1097)."""

_ROMAN: Final = ("I", "II", "III", "IV", "V", "VI", "VII")

_ELEMENTS: Final[Mapping[Gas, tuple[int, tuple[int, int]]]] = {
    # The number of stages covered and the ionising shell (n, l), the outer shell of
    # every initial ion of the ladder: 1s for helium; 2p and 3p for every stage of neon
    # and argon, whose ions from p6 to p1 keep an outer p electron (OEP 11 §4.5). The
    # tests check each shell against the ground shells NIST lists for the initial ion.
    Gas.He: (2, (1, 0)),
    Gas.Ne: (6, (2, 1)),
    Gas.Ar: (6, (3, 1)),
}

_CM1: Final = 2 * math.pi * HBAR * C * 100
"""One cm^-1 as an energy, J (h c times 100 cm/m)."""

_UNITS: Final[Mapping[str, float]] = {"eV": E_CHARGE, "cm-1": _CM1}

_SUBSHELL: Final = re.compile(r"^(\d+)([spdf])(\d*)$")


def _ion(gas: Gas, charge: int) -> str:
    """Return the material name of a gas's ion of a charge (TC-1099).

    Parameters
    ----------
    gas : Gas
        The parent gas.
    charge : int
        The charge, 0 for the neutral.

    Returns
    -------
    str
        ``"Ar"``, ``"Ar+"``, ``"Ar+2"``, ...
    """
    if charge == 0:
        return gas.value
    return f"{gas.value}+" + (str(charge) if charge > 1 else "")


def _species(gas: Gas | str) -> tuple[Gas, int]:
    """Return a covered gas and its number of stages.

    Parameters
    ----------
    gas : Gas or str
        A gas.

    Returns
    -------
    tuple of (Gas, int)
        The gas and the number of stages covered.

    Raises
    ------
    UnavailableModelError
        If the gas is not helium, neon or argon.
    """
    species = as_gas(gas)
    if species not in _ELEMENTS:
        msg = (
            f"no ionisation stages for {species.value}: optmat covers the ions of "
            "helium, neon and argon (OEP 11)"
        )
        raise UnavailableModelError(msg)
    return species, _ELEMENTS[species][0]


@dataclass(frozen=True)
class IonLevel:
    """A level of an ion's ground configuration.

    Attributes
    ----------
    configuration : str
        The configuration as the source prints it. NIST's ionisation-energies form
        omits closed subshells (``3p4``) where its levels form lists them
        (``3s2.3p4``).
    term : str
        The term, NIST's notation (``3P``, ``2P*`` with ``*`` for odd parity).
    j : str
        The total angular momentum, ``"2"`` or ``"3/2"``.
    energy : float
        The energy above the ion's lowest level, J; zero for that level.
    energy_sigma : float
        Its uncertainty, J, at a level NIST does not state; zero for the lowest level,
        which defines the zero, and NaN where NIST gives none.
    source : str
        The dataset key. For the lowest level, the ionisation energy whose final state
        it is.
    """

    configuration: str
    term: str
    j: str
    energy: float
    energy_sigma: float
    source: str

    @property
    def label(self) -> str:
        """The term and J, as NIST writes a level: ``3P<1>``.

        Returns
        -------
        str
            ``term<j>``.
        """
        return f"{self.term}<{self.j}>"

    @property
    def energy_ev(self) -> float:
        """The energy above the ion's lowest level, eV.

        Returns
        -------
        float
            :attr:`energy` over the elementary charge.
        """
        return self.energy / E_CHARGE


@dataclass(frozen=True)
class StructureCoefficient:
    r"""The asymptotic coefficient of the ionising orbital that a stage's rate uses.

    Attributes
    ----------
    value : float
        The coefficient in its normalisation.
    normalisation : {"tong_2002", "adk"}
        ``tong_2002``: Tong, Zhao & Lin's :math:`C_l`, which absorbs
        :math:`\kappa^{n^*+1/2}`; ``adk``: Ammosov, Delone & Krainov's
        :math:`C_{n^*l^*}` (their Eq. 3).
    kappa_l_squared : float
        :math:`|C_{\kappa l}|^2` of the rate of the manual's chapter (ADK's
        normalisation), whatever :attr:`normalisation` is:
        :math:`C_l^2 / \kappa^{2n^*+1}` from ``tong_2002``, the square from ``adk``.
    formula : str
        Where the value comes from.
    source : str
        The dataset key, or the function that computes it.
    status : str
        ``validated`` for the coefficient of a validated rate model; ``untested`` for
        a formula no calculation of the ion tests.
    status_reason : str
        Why.
    """

    value: float
    normalisation: Literal["tong_2002", "adk"]
    kappa_l_squared: float
    formula: str
    source: str
    status: Status
    status_reason: str


@dataclass(frozen=True)
class IonisationStage:
    """One ionisation stage of helium, neon or argon.

    Attributes
    ----------
    gas : Gas
        The parent gas.
    stage : int
        The stage ``q``: the removal of the ``q``-th electron.
    initial : str
        The material that ionises (``"Ar+"`` for argon's second stage).
    final : str
        The material it leaves (``"Ar+2"``).
    charge : int
        The charge the electron leaves behind, ``Z = q``.
    ionization_energy : float
        From the lowest level of the initial ion to the lowest level of the final
        one, J.
    ionization_energy_sigma : float
        Its uncertainty, J, at a level NIST does not state.
    orbital : tuple of (int, int)
        The ionising shell, ``(n, l)``.
    terms : tuple of IonLevel
        The levels of the final ion's ground configuration, lowest first; empty when
        the final state is a bare nucleus.
    structure_coefficient : StructureCoefficient or None
        The coefficient the stage's tunnelling rate uses, or None where none is chosen
        (``reasons["structure_coefficient"]`` says why).
    status : str
        ``validated`` when every energy and level is NIST's evaluated datum;
        ``provisional`` when NIST marks one as semi-empirical or ab initio.
    status_reason : str
        Which values NIST marks, where any are.
    sources : dict of str to str
        The dataset key of each quantity.
    reasons : dict of str to str
        Why each choice is what it is.
    """

    gas: Gas
    stage: int
    initial: str
    final: str
    charge: int
    ionization_energy: float
    ionization_energy_sigma: float
    orbital: tuple[int, int]
    terms: tuple[IonLevel, ...]
    structure_coefficient: StructureCoefficient | None
    status: Status
    status_reason: str
    sources: Mapping[str, str] = field(default_factory=dict)
    reasons: Mapping[str, str] = field(default_factory=dict)

    @property
    def ionization_energy_ev(self) -> float:
        """The ionisation energy, eV.

        Returns
        -------
        float
            :attr:`ionization_energy` over the elementary charge.
        """
        return self.ionization_energy / E_CHARGE

    @property
    def kappa(self) -> float:
        """``kappa = sqrt(2 I_p)`` in atomic units.

        Returns
        -------
        float
            The decay constant of the orbital's asymptotic tail, 1/a0.
        """
        return math.sqrt(2 * self.ionization_energy / AU_ENERGY)

    @property
    def n_star(self) -> float:
        """The effective principal quantum number ``Z / kappa``.

        Returns
        -------
        float
            ``charge / sqrt(2 I_p)`` with ``I_p`` in hartree.
        """
        return self.charge / self.kappa


def charge_states(gas: Gas | str) -> tuple[str, ...]:
    """Return the materials of a gas's ionisation ladder, the neutral first.

    Parameters
    ----------
    gas : Gas or str
        Helium, neon or argon.

    Returns
    -------
    tuple of str
        The names of the materials, of charge 0 to the last stage's (two for helium,
        six for neon and argon). The charge-``q`` member is the final species of stage
        ``q``.

    Raises
    ------
    UnavailableModelError
        If the gas is not helium, neon or argon.

    Examples
    --------
    >>> charge_states("He")
    ('He', 'He+', 'He+2')
    """
    species, stages = _species(gas)
    return tuple(_ion(species, charge) for charge in range(stages + 1))


def _dataset(key: str) -> Dataset:
    """Return one curated dataset of the record (TC-1097).

    Parameters
    ----------
    key : str
        ``source/dataset``.

    Returns
    -------
    Dataset
        The dataset.
    """
    return _catalogue.dataset(key)


def _energy(dataset: Dataset) -> tuple[float, float]:
    """Return a one-row energy and its uncertainty in J.

    Parameters
    ----------
    dataset : Dataset
        An ``ionization_energy`` or ``level_energy`` dataset in eV or cm^-1.

    Returns
    -------
    tuple of (float, float)
        The energy and its uncertainty (NaN when unstated), J.
    """
    factor = _UNITS[dataset.unit]
    return (
        float(dataset.scaled_values()[0]) * factor,
        float(dataset.standard_uncertainty()[0]) * factor,
    )


def _marked(dataset: Dataset) -> str:
    """Return how NIST marks a value, from the dataset's notes.

    Parameters
    ----------
    dataset : Dataset
        A dataset of the record.

    Returns
    -------
    str
        ``"semi-empirical"`` (NIST's square brackets), ``"ab initio"`` (parentheses)
        or an empty string. A marked value is a ``check`` dataset (TC-443).
    """
    if dataset.use != "check":
        return ""
    return "semi-empirical" if "square brackets" in dataset.notes else "ab initio"


def _subshells(configuration: str) -> list[str]:
    """Split a configuration into its subshells.

    Parameters
    ----------
    configuration : str
        NIST's configuration, ``3s2.3p4`` or ``2p5``.

    Returns
    -------
    list of str
        The subshells.
    """
    return configuration.split(".")


def _closed(subshell: str) -> bool:
    """Whether a subshell is full (``1s2``, ``2p6``).

    Parameters
    ----------
    subshell : str
        One subshell.

    Returns
    -------
    bool
        True when its occupation is ``2 (2 l + 1)``.
    """
    match = _SUBSHELL.match(subshell)
    if match is None:
        return False
    l = "spdf".index(match.group(2))  # noqa: E741 - the orbital angular momentum
    return int(match.group(3) or 1) == 2 * (2 * l + 1)


def _in_configuration(configuration: str, ground: str) -> bool:
    """Whether a level's configuration is the ground configuration.

    Parameters
    ----------
    configuration : str
        The level's, as NIST's levels form prints it (``3s2.3p4``).
    ground : str
        The ground configuration as the ionisation-energies form prints it (``3p4``),
        without its closed subshells.

    Returns
    -------
    bool
        True when the level's configuration is the ground one with closed subshells
        before it.
    """
    level, base = _subshells(configuration), _subshells(ground)
    if len(level) < len(base) or level[len(level) - len(base) :] != base:
        return False
    return all(_closed(s) for s in level[: len(level) - len(base)])


def _ground_level(state: str, key: str) -> IonLevel:
    """Read the final ion's lowest level from an ionisation energy's final state.

    Parameters
    ----------
    state : str
        NIST's ionized level, ``3p4 3P<2>``.
    key : str
        The ionisation energy's dataset key.

    Returns
    -------
    IonLevel
        The level, at zero energy.
    """
    configuration, level = state.split(" ")
    term, j = level.removesuffix(">").split("<")
    return IonLevel(configuration, term, j, 0.0, 0.0, key)


def _levels(ion: str, ground: IonLevel) -> tuple[IonLevel, ...]:
    """Return the levels of an ion's ground configuration, lowest first.

    Parameters
    ----------
    ion : str
        The ion's material name.
    ground : IonLevel
        Its lowest level.

    Returns
    -------
    tuple of IonLevel
        The lowest level, then the record's other levels of the ion in the same
        configuration, by energy.
    """
    others: list[IonLevel] = []
    for dataset in _catalogue.source(_SOURCE).datasets:
        if dataset.material != ion or dataset.quantity != "level_energy":
            continue
        parameters = dataset.parameters
        configuration = str(parameters["configuration"])
        if not _in_configuration(configuration, ground.configuration):
            continue
        energy, sigma = _energy(dataset)
        others.append(
            IonLevel(
                configuration,
                str(parameters["term"]),
                str(parameters["j"]),
                energy,
                sigma,
                dataset.key,
            )
        )
    return (ground, *sorted(others, key=lambda level: level.energy))


def _coefficient(
    species: Gas, stage: int, kappa: float, n_star: float
) -> tuple[StructureCoefficient | None, str]:
    """Choose a stage's structure coefficient (OEP 11 §4.3; TC-1100).

    Parameters
    ----------
    species : Gas
        The parent gas.
    stage : int
        The stage.
    kappa : float
        ``sqrt(2 I_p)``, atomic units.
    n_star : float
        ``Z / kappa``.

    Returns
    -------
    tuple of (StructureCoefficient or None, str)
        The coefficient, or None, and the reason.
    """
    if stage == 1:
        parameters = ionisation_parameters(species)
        tabulation = parameters.structure[str(parameters.default_structure)]
        orbital_l = int(str(parameters.orbital_l))
        value = float(tabulation.coefficients[orbital_l])
        reason = (
            "The coefficient of the neutral's default rate model: Tong, Zhao & Lin's "
            "C_l, with which Tong & Lin's static correction was fitted (TC-657)."
        )
        return (
            StructureCoefficient(
                value=value,
                normalisation="tong_2002",
                kappa_l_squared=value**2 / kappa ** (2 * n_star + 1),
                formula="Tong, Zhao & Lin 2002, Table II",
                source=tabulation.source,
                status="validated",
                status_reason="The coefficient of a validated rate model.",
            ),
            reason,
        )
    if stage == 2:
        reason = (
            "Not chosen: optmat has no rate model for this stage. OEP 11 §4.3 proposes "
            "the scaled hydrogen orbital for He+ and the coefficient computed in the "
            "curated potential for Ne+ and Ar+."
        )
        return None, reason
    squared = hartree_coefficient_squared(n_star, n_star - 1)
    reason = (
        "Hartree's formula with l* = n* - 1 (Ammosov, Delone & Krainov 1986, Eq. 19): "
        "no one-electron potential of the ion is curated (OEP 11 §4.3, §4.5)."
    )
    return (
        StructureCoefficient(
            value=math.sqrt(squared),
            normalisation="adk",
            kappa_l_squared=squared,
            formula="Ammosov, Delone & Krainov 1986, Eq. 19, l* = n* - 1",
            source="optmat.gas.ionisation.hartree_coefficient_squared",
            status="untested",
            status_reason=(
                "A formula: no calculation of this ion's orbital in hand tests it."
            ),
        ),
        reason,
    )


def ionisation_stage(gas: Gas | str, stage: int) -> IonisationStage:
    """Return one ionisation stage of helium, neon or argon.

    Parameters
    ----------
    gas : Gas or str
        Helium, neon or argon: the neutral parent, not an ion.
    stage : int
        The stage ``q``, 1 to 2 for helium and 1 to 6 for neon and argon: the removal of
        the ``q``-th electron.

    Returns
    -------
    IonisationStage
        The stage, its energies with their sources.

    Raises
    ------
    UnavailableModelError
        If the gas is not helium, neon or argon, or the stage is outside its range.

    Examples
    --------
    >>> stage = ionisation_stage("Ne", 6)
    >>> stage.initial, stage.final, round(stage.ionization_energy_ev, 3)
    ('Ne+5', 'Ne+6', 157.934)
    >>> [level.label for level in stage.terms]
    ['1S<0>']
    """
    species, stages = _species(gas)
    if not 1 <= stage <= stages:
        msg = f"{species.value} has stages 1 to {stages}, not {stage}"
        raise UnavailableModelError(msg)
    key = f"{_SOURCE}/ie_{species.value}_{_ROMAN[stage - 1]}"
    energy_dataset = _dataset(key)
    energy, sigma = _energy(energy_dataset)
    final = _ion(species, stage)
    state = str(energy_dataset.parameters["final_state"])
    terms: tuple[IonLevel, ...] = ()
    if state != "the bare nucleus":
        terms = _levels(final, _ground_level(state, key))
    marked = {
        k: _marked(_dataset(k)) for k in (key, *(level.source for level in terms[1:]))
    }
    marked = {k: v for k, v in marked.items() if v}
    status: Status = "provisional" if marked else "validated"
    status_reason = "; ".join(
        f"NIST's value of {k} is {how}" for k, how in sorted(marked.items())
    )
    kappa = math.sqrt(2 * energy / AU_ENERGY)
    coefficient, coefficient_reason = _coefficient(species, stage, kappa, stage / kappa)
    sources = {"ionization_energy": key}
    sources.update(
        {f"terms[{i}]": level.source for i, level in enumerate(terms) if i > 0}
    )
    if coefficient is not None:
        sources["structure_coefficient"] = coefficient.source
    reasons = {
        "ionization_energy": (
            "NIST ASD 5.12, from the lowest level of the initial ion to the lowest "
            "level of the final one (TC-443, TC-1097)."
        ),
        "terms": (
            "Every level of the final ion's ground configuration that NIST lists, "
            "above its lowest level (TC-663, TC-1097)."
        ),
        "structure_coefficient": coefficient_reason,
    }
    return IonisationStage(
        gas=species,
        stage=stage,
        initial=_ion(species, stage - 1),
        final=final,
        charge=stage,
        ionization_energy=energy,
        ionization_energy_sigma=sigma,
        orbital=_ELEMENTS[species][1],
        terms=terms,
        structure_coefficient=coefficient,
        status=status,
        status_reason=status_reason,
        sources=sources,
        reasons=reasons,
    )
