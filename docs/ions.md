# Ions of the rare gases

A gas driven beyond its first ionisation passes through a ladder of ions. optmat
describes the ions of helium, neon and argon in {mod}`optmat.gas.ions`. Each ion is a
material of its own, of kind `ion`: `He+` and `He+2` (the bare nucleus), `Ne+` and
`Ne+2` to `Ne+6`, `Ar+` and `Ar+2` to `Ar+6`. A charge above one is written `+q`, so
that `Ar+2` cannot be read as a dimer cation beside `N2+`; the molecular dications keep
the names `N2++` and `O2++` (TC-1100). Krypton and xenon are not covered.

The *stage* $q$ removes the $q$-th electron, X$^{(q-1)+}\to$ X$^{q+}$, and leaves the
charge $Z=q$ behind. Helium has two stages, neon and argon six.

```python
from optmat.gas.ions import charge_states, ionisation_stage

charge_states("Ar")  # ('Ar', 'Ar+', 'Ar+2', 'Ar+3', 'Ar+4', 'Ar+5', 'Ar+6')
stage = ionisation_stage("Ar", 2)  # Ar+ -> Ar+2
stage.ionization_energy  # J, to the lowest level of Ar+2
stage.terms  # the levels of Ar+2's ground configuration, IonLevel records
stage.orbital  # (3, 1): the 3p shell
stage.structure_coefficient  # None: no rate model of this stage yet
stage.status, stage.sources, stage.reasons
assert [level.label for level in stage.terms][:2] == ["3P<2>", "3P<1>"]
```

## The stages

Each stage gives the ionisation energy from the lowest level of the initial ion to the
lowest level of the final one, from the NIST Atomic Spectra Database (TC-443,
TC-1098). The ionising shell is the outer shell of the initial ion: 1s for helium,
2p for neon and 3p for argon at every stage, since neon's and argon's ions from p⁶ to
p¹ all keep an outer p electron. The removal of an s electron of the same shell is
not described.

<!-- ion-stages:start -->
| Gas | Stage | Ion → ion | I_p (eV) | ± (eV) | Shell | n* | Structure coefficient | Status |
|---|---|---|---|---|---|---|---|---|
| He | 1 | He → He+ | 24.5874 | 2.5e-08 | 1s | 0.744 | 3.130 (tong_2002, validated) | validated |
| He | 2 | He+ → He+2 | 54.4178 | 1e-09 | 1s | 1.000 | not chosen | provisional |
| Ne | 1 | Ne → Ne+ | 21.5645 | 7e-06 | 2p | 0.794 | 2.100 (tong_2002, validated) | validated |
| Ne | 2 | Ne+ → Ne+2 | 40.9630 | 4e-05 | 2p | 1.153 | not chosen | validated |
| Ne | 3 | Ne+2 → Ne+3 | 63.4233 | 0.0003 | 2p | 1.389 | 1.732 (adk, untested) | validated |
| Ne | 4 | Ne+3 → Ne+4 | 97.1900 | 0.0025 | 2p | 1.497 | 1.636 (adk, untested) | provisional |
| Ne | 5 | Ne+4 → Ne+5 | 126.2470 | 0.012 | 2p | 1.641 | 1.500 (adk, untested) | validated |
| Ne | 6 | Ne+5 → Ne+6 | 157.9340 | 0.005 | 2p | 1.761 | 1.384 (adk, untested) | validated |
| Ar | 1 | Ar → Ar+ | 15.7596 | 5e-07 | 3p | 0.929 | 2.440 (tong_2002, validated) | validated |
| Ar | 2 | Ar+ → Ar+2 | 27.6297 | 0.00012 | 3p | 1.403 | not chosen | validated |
| Ar | 3 | Ar+2 → Ar+3 | 40.7350 | 0.012 | 3p | 1.734 | 1.410 (adk, untested) | provisional |
| Ar | 4 | Ar+3 → Ar+4 | 59.5800 | 0.18 | 3p | 1.911 | 1.239 (adk, untested) | provisional |
| Ar | 5 | Ar+4 → Ar+5 | 74.8400 | 0.17 | 3p | 2.132 | 1.033 (adk, untested) | provisional |
| Ar | 6 | Ar+5 → Ar+6 | 91.2900 | 0.01 | 3p | 2.316 | 0.874 (adk, untested) | validated |
<!-- ion-stages:end -->

The uncertainty is NIST's, at a confidence level NIST does not state. The structure
coefficient is the one the stage's tunnelling rate would use, with its normalisation
(TC-1101):

- **Stage one:** the coefficient of the neutral's default rate model, Tong, Zhao and
  Lin's $C_l$ ({doc}`ionisation_rates`).
- **Stage two:** none is chosen, since optmat has no rate model of He⁺, Ne⁺ or Ar⁺.
- **Stages three to six:** Hartree's formula with $l^*=n^*-1$ (Ammosov, Delone and
  Krainov 1986, Eq. 19), in their normalisation, at NIST's energy: no one-electron
  potential of these ions is curated, and nothing tests it (`untested`). For argon's
  ions the formula gives 0.84, 0.71, 0.67 and 0.63 of the Hartree-Fock coefficients of
  Ar²⁺ to Ar⁵⁺ that Mironov et al. tabulate (`mironov_2025`, whose normalisation is
  settled in TC-1099), and so 0.70 to 0.40 of the rate.

`StructureCoefficient.kappa_l_squared` gives $|C_{\kappa l}|^2$ of the manual's rate in
either normalisation.

## The levels the stages leave

A stage can leave the next ion in any level of its ground configuration. For neon and
argon the second, third and fourth stages leave an ion of p⁴, p³ or p² with three
terms; the first and fifth leave a ²P term with its fine structure, and the sixth an
s² ion with one level. `IonisationStage.terms` holds them, lowest first, with their
energies above the lowest level, from NIST's levels (TC-663, TC-1098). The lowest is
read from the ionisation energy's final state; NIST's ionisation-energies form omits
the closed subshells of a configuration that its levels form lists.

<!-- ion-terms:start -->
| Ion | Levels of the ground configuration, eV above the lowest |
|---|---|
| He+ | 2S<1/2> 0 |
| He+2 | none: the bare nucleus |
| Ne+ | 2P*<3/2> 0, 2P*<1/2> 0.0968 |
| Ne+2 | 3P<2> 0, 3P<1> 0.0797, 3P<0> 0.1141, 1D<2> 3.2038, 1S<0> 6.9125 |
| Ne+3 | 4S*<3/2> 0, 2D*<5/2> 5.1124, 2D*<3/2> 5.1179, 2P*<1/2> 7.7409, 2P*<3/2> 7.7417 |
| Ne+4 | 3P<0> 0, 3P<1> 0.0510, 3P<2> 0.1376, 1D<2> 3.7556, 1S<0> 7.9245 |
| Ne+5 | 2P*<1/2> 0, 2P*<3/2> 0.1620 |
| Ne+6 | 1S<0> 0 |
| Ar+ | 2P*<3/2> 0, 2P*<1/2> 0.1775 |
| Ar+2 | 3P<2> 0, 3P<1> 0.1379, 3P<0> 0.1947, 1D<2> 1.7370, 1S<0> 4.1244 |
| Ar+3 | 4S*<3/2> 0, 2D*<3/2> 2.6149, 2D*<5/2> 2.6309, 2P*<1/2> 4.3214, 2P*<3/2> 4.3435 |
| Ar+4 | 3P<0> 0, 3P<1> 0.0946, 3P<2> 0.2515, 1D<2> 2.0208, 1S<0> 4.7005 |
| Ar+5 | 2P*<1/2> 0, 2P*<3/2> 0.2737 |
| Ar+6 | 1S<0> 0 |
<!-- ion-terms:end -->

## Grades and status

Each quantity is sorted by the evidence behind it, and the grade is carried by the
`status` optmat's records already have, with its reason and the uncertainty:

| Grade | Meaning | `status` |
|---|---|---|
| exact | follows from the hydrogen atom by a scaling, or from an identity | `validated` |
| calibrated | a constant fitted to, or a value tested against, a calculation or measurement of that ion | `validated`, or `provisional` where the untested part dominates |
| uncalibrated | a formula, or one calculation, with no independent test for that ion | `untested` |
| spectroscopic | a measured or critically evaluated level, with the uncertainty of its record | `validated`; `provisional` where NIST marks the value |

The energies and levels of the stages are spectroscopic. A stage is `validated` when
every energy and level it holds is NIST's evaluated datum, and `provisional` when
NIST marks one: as semi-empirical (square brackets: the fourth stage of neon, the
third to fifth of argon) or as ab initio (parentheses: helium's second stage). The
structure coefficient carries a status of its own.

## The first lines

The polarizability of an ion below its first resonance is bounded by its static value,
its number of electrons and its first allowed line. `nist_asd_2026` holds, for each
ion, the upper level of its lowest electric-dipole line from the ground level
(`level_<ion>_first_line`). For Ne⁵⁺, Ne⁶⁺, Ar⁵⁺ and Ar⁶⁺ that line changes the
multiplicity and is weak, and the lowest line that keeps it is also held
(`level_<ion>_first_line_same_spin`; TC-1098).

<!-- ion-first-lines:start -->
| Ion | Upper level | Energy (eV) | Dataset |
|---|---|---|---|
| He+ | 2p 2P*<1/2> | 40.8130 | `level_He+_first_line` |
| Ne+ | 2s.2p6 2S<1/2> | 26.9105 | `level_Ne+_first_line` |
| Ne+2 | 2s.2p5 3P*<2> | 25.3287 | `level_Ne+2_first_line` |
| Ne+3 | 2s.2p4 4P<5/2> | 22.7961 | `level_Ne+3_first_line` |
| Ne+4 | 2s.2p3 3D*<1> | 21.8119 | `level_Ne+4_first_line` |
| Ne+5 | 2s.2p2 4P<1/2> | 12.4353 | `level_Ne+5_first_line` |
| Ne+5 | 2s.2p2 2D<3/2> | 22.1954 | `level_Ne+5_first_line_same_spin` |
| Ne+6 | 1s2.2s.2p 3P*<1> | 13.8500 | `level_Ne+6_first_line` |
| Ne+6 | 1s2.2s.2p 1P*<1> | 26.6506 | `level_Ne+6_first_line_same_spin` |
| Ar+ | 3s.3p6 2S<1/2> | 13.4798 | `level_Ar+_first_line` |
| Ar+2 | 3s.3p5 3P*<2> | 14.1095 | `level_Ar+2_first_line` |
| Ar+3 | 3s.3p4 4P<5/2> | 14.5760 | `level_Ar+3_first_line` |
| Ar+4 | 3s.3p3 3D*<1> | 15.0800 | `level_Ar+4_first_line` |
| Ar+5 | 3s.3p2 4P<1/2> | 12.4179 | `level_Ar+5_first_line` |
| Ar+5 | 3s.3p2 2D<3/2> | 16.4233 | `level_Ar+5_first_line_same_spin` |
| Ar+6 | 3s.3p 3P*<1> | 14.1225 | `level_Ar+6_first_line` |
| Ar+6 | 3s.3p 1P*<1> | 21.1668 | `level_Ar+6_first_line_same_spin` |
<!-- ion-first-lines:end -->

## What is refused

{func}`~optmat.gas.ions.charge_states` and {func}`~optmat.gas.ions.ionisation_stage`
raise {class}`~optmat.exceptions.UnavailableModelError` for a gas other than helium,
neon and argon, and for a stage outside one to two (helium) or one to six. No rate is
given for a stage beyond the first: the first stage's rate is
{func}`~optmat.gas.ionisation_rates.ionisation_rate_model`, which takes the neutral
gases only.

The proposal behind this page is {doc}`OEP 11 <oeps/oep-0011-rare-gas-ions>`.
