# Ions of the rare gases

Once a pulse saturates the first ionisation, the ions it has made ionise in turn and
add their own response to the medium. This page describes what optmat gives for the
ions of the rare gases ({doc}`OEP 11 <oeps/oep-0011-rare-gas-ions>`), stage by stage,
and what it refuses. The neutral's models are those of {doc}`ionisation_rates`; the
ion's rate is the same class with a charge above one.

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
stage.structure_coefficient  # computed in Ar+'s curated potential (phase 3)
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
| He | 2 | He+ → He+2 | 54.4178 | 1e-09 | 1s | 1.000 | 5.657 (tong_2002, validated) | provisional |
| Ne | 1 | Ne → Ne+ | 21.5645 | 7e-06 | 2p | 0.794 | 2.100 (tong_2002, validated) | validated |
| Ne | 2 | Ne+ → Ne+2 | 40.9630 | 4e-05 | 2p | 1.153 | 3.213 (tong_2002, provisional) | validated |
| Ne | 3 | Ne+2 → Ne+3 | 63.4233 | 0.0003 | 2p | 1.389 | 1.732 (adk, untested) | validated |
| Ne | 4 | Ne+3 → Ne+4 | 97.1900 | 0.0025 | 2p | 1.497 | 1.636 (adk, untested) | provisional |
| Ne | 5 | Ne+4 → Ne+5 | 126.2470 | 0.012 | 2p | 1.641 | 1.500 (adk, untested) | validated |
| Ne | 6 | Ne+5 → Ne+6 | 157.9340 | 0.005 | 2p | 1.761 | 1.384 (adk, untested) | validated |
| Ar | 1 | Ar → Ar+ | 15.7596 | 5e-07 | 3p | 0.929 | 2.440 (tong_2002, validated) | validated |
| Ar | 2 | Ar+ → Ar+2 | 27.6297 | 0.00012 | 3p | 1.403 | 3.582 (tong_2002, provisional) | validated |
| Ar | 3 | Ar+2 → Ar+3 | 40.7350 | 0.012 | 3p | 1.734 | 1.684 (adk, untested) | provisional |
| Ar | 4 | Ar+3 → Ar+4 | 59.5800 | 0.18 | 3p | 1.911 | 1.752 (adk, untested) | provisional |
| Ar | 5 | Ar+4 → Ar+5 | 74.8400 | 0.17 | 3p | 2.132 | 1.544 (adk, untested) | provisional |
| Ar | 6 | Ar+5 → Ar+6 | 91.2900 | 0.01 | 3p | 2.316 | 1.378 (adk, untested) | validated |
<!-- ion-stages:end -->

The uncertainty is NIST's, at a confidence level NIST does not state. The structure
coefficient is the one the stage's tunnelling rate would use, with its normalisation
(TC-1101):

- **Stage one:** the coefficient of the neutral's default rate model, Tong, Zhao and
  Lin's $C_l$ ({doc}`ionisation_rates`).
- **Stage two:** the coefficient of the ion's rate model: for He⁺ the scaled hydrogen
  orbital, $C_l = 2Z^{3/2}$ (below); for Ne⁺ and Ar⁺ the one computed in the ion's
  curated potential, `provisional` (below, TC-1140).
- **Stages three to six:** for argon, the Hartree-Fock coefficient of the initial ion's
  3p orbital that Mironov et al. tabulate (`mironov_2025`, Table III, the exact
  column), twice the printed value in Ammosov, Delone and Krainov's normalisation
  (TC-1099), by the maintainer's decision (TC-1200): 1.684, 1.752, 1.544 and 1.378 for
  Ar²⁺ to Ar⁵⁺. Hartree's formula with $l^*=n^*-1$ (Ammosov, Delone and Krainov 1986,
  Eq. 19) at NIST's energy gives 0.84, 0.71, 0.67 and 0.63 of them, and so 0.70 to
  0.40 of the rate. For neon, that formula, in their normalisation: no one-electron
  potential of these ions is curated, and no Hartree-Fock value is in hand. Nothing
  tests either (`untested`).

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
neon and argon, and for a stage outside one to two (helium) or one to six. A rate
is given for every stage, by
{func}`~optmat.gas.ionisation_rates.ionisation_rate_model`. The stages after the
second have one model each, `tunnelling`, which is untested and so has no default:
asking for an ion's default raises the same exception, and so does
{func}`~optmat.gas.ionisation_rates.ionisation_ladder` beyond the second stage unless
`allow_untested=True` (OEP 11, Q13; {ref}`the later stages <ion-later-stages>`).
An `alignment` or a `share` is refused for a species whose rate does not
depend on it: a neutral, He⁺ and the higher ions. An `initial_term` is refused for any
species but the ions of the later stages. The rate of Ne⁺ or Ar⁺ in a
circularly polarised field is refused, since its channels remove electrons of given
sublevels about a fixed field.

## He⁺: one electron, scaled from hydrogen

He⁺ has a single electron in the field of a nucleus of charge $Z = 2$. Every one of its
properties is hydrogen's at scaled arguments. In atomic units, with an infinite nuclear
mass, the Hamiltonian $-\tfrac12\nabla^2 - Z/r$ becomes hydrogen's when lengths are
measured in units of $1/Z$ and energies in units of $Z^2$, so

$$
w_Z(F, \omega) = Z^2\, w_\text{H}(F / Z^3, \omega / Z^2), \qquad
\alpha_Z(\omega) = \alpha_\text{H}(\omega / Z^2) / Z^4, \qquad
\gamma_Z = \gamma_\text{H} / Z^{10},
$$

and the photoionisation cross-section $\sigma_Z(\omega) = \sigma_\text{H}(\omega/Z^2)/Z^2$.
The ionisation energy is $Z^2/2$ hartree, the field that ionises it four times as fast
is $Z^3 = 8$ times hydrogen's, and the photon that matches hydrogen's $\omega/I_p$ has
four times the energy: He⁺ at 800 nm is hydrogen at 3.2 µm.

The nucleus has a finite mass $M$. With the reduced mass the energies are smaller by
$1 + m_e/M$ and the lengths larger by the same factor: the ionisation energy of ⁴He⁺ is
54.4153 eV against NIST's 54.4178 eV, which also holds the relativistic and QED terms
(a difference of 4.5e-5, under the $(Z\alpha_\text{fs})^2 = 2.1\times10^{-4}$ of
relativity; {func}`optmat.gas.ions.hydrogen_like_ionization_energy`).

## He⁺'s ionisation rate

`ionisation_rate_model("He+", wavelength)` is hydrogen's model with the default's form
(PPT with the frequency Coulomb factor, Tong and Lin's static correction with
hydrogen's $\alpha = 6$, one electron, $l = 0$) carried to $Z = 2$: the structure
coefficient of the hydrogen-like 1s orbital, $C_l = 2Z^{3/2}$, the charge in the
effective quantum number $n^* = Z/\kappa$, in the Coulomb factor and in the static
correction, and the barrier-suppression field $I_p^2/4Z$. The ionisation energy is
NIST's.

```python
import math

import numpy as np

from optmat.constants import AU_ENERGY, AU_FIELD
from optmat.gas.ionisation_rates import ionisation_rate_model

helium_ion = ionisation_rate_model("He+", 800e-9)
assert helium_ion.charge == 2 and helium_ion.status == "validated"
field = 0.3 * AU_FIELD  # 1.5e11 V/m, 3.2e15 W/cm^2
w = helium_ion.cycle_averaged_rate(field)  # 1/s
assert 1e10 < w < 1e12  # 5e10 per second
```

The model is covariant under the scaling: with the energy in the exact ratio four to
hydrogen's, it is four times hydrogen's model at an eighth of the field and a quarter
of the frequency, to rounding (OEP 11, V1). With NIST's energy it differs from that by
about 0.25 % at 0.3 a.u., more at weaker fields: that is the reduced mass and
relativity, and it is stated rather than tested.

```python
exact = helium_ion.with_parameters(ionization_energy=2 * AU_ENERGY)
assert exact.energy_kind == "not stated"
ratio = helium_ion.cycle_averaged_rate(field) / exact.cycle_averaged_rate(field)
assert abs(ratio - 1) < 0.004
```

Its validation is hydrogen's (TC-833): the one-electron calculations of hydrogen at
400 to 1600 nm, read as He⁺ at 100 to 400 nm and 64 times the intensity, give He⁺'s
yields. The geometric means of the model over the calculations are 0.92 to 1.03 where
the Keldysh parameter at the peak is below 1, 0.76 to 0.95 from 1 to 2 (1.4 at
hydrogen's 400 nm) and 0.37 to 0.83 above 2. The model is `validated` with an
uncertainty factor of 1.4 for $\gamma_K \le 2$; above 2 it is low by up to 2.7, which
its `reasons` state (OEP 11, Q5). No calculation of hydrogen at 1.1 to 4.1 µm, He⁺'s
280 nm to 1 µm, is in hand ({doc}`wanted`).

**The range.** A neutral's rate holds from 350 nm (argon's $\omega/I_p = 0.225$ at
15.76 eV); an ion's holds up to the same $\omega/I_p$, from 101 nm for He⁺, and warns
beyond (OEP 11, Q15). Hydrogen's 400 nm calculations sit at 0.228, just past it.

```python
shortest, longest = helium_ion.wavelength_range
assert 101e-9 < shortest < 101.5e-9 and math.isinf(longest)
assert ionisation_rate_model("Ar", 800e-9).wavelength_range[0] == 350e-9
```

**The default of an ion.** `model="default"` of an ion is its validated or provisional
model; an untested model is reached by name only, never as the default (OEP 11, Q13).
An ion with no rate yet raises `UnavailableModelError`.

## He⁺'s polarizability, exact below its first line

Hydrogen's oscillator distribution is known in closed form (OEP 11, eq. (4)). The line
$1s \to np$ has the strength $f_n = \tfrac23 (E_n - E_1)\lvert\langle R_{10}|r|R_{n1}\rangle\rvert^2$,

$$
f_n = \frac{2^8\, n^5 (n-1)^{2n-4}}{3\,(n+1)^{2n+4}},
$$

and the continuum, at $E = \tfrac12(1 + k^2)$ hartree, has the density

$$
\frac{df}{dE} = \frac{2^8}{3}\,
\frac{\exp[-(4/k)\arctan k]}{(1 + k^2)^4\,(1 - e^{-2\pi/k})}.
$$

The lines hold 0.5650 of the one electron and the continuum 0.4350; $n^3 f_n$ meets the
continuum's density at threshold. No source in hand states the two formulas, so optmat
derives them from the radial functions, checks the line strengths against the radial
integrals computed by quadrature, and checks the sums
$S(0) = 1$, $S(-2) = \alpha_\text{H} = 9/2$ and $S(-4) = 319/12$ to 1e-8 (OEP 11, V4);
the citation is {doc}`wanted`.

The registry model `exact/He+` is the sum over 2000 lines, a band for the rest below
threshold and a quadrature of the continuum, scaled to $Z = 2$ and to ⁴He's reduced mass
($\alpha$ larger by $(1 + m_e/M)^3$, 4.1e-4). It holds from zero frequency to the first
line, 40.81 eV (30.38 nm).

```python
from optmat.constants import AU_POLARIZABILITY
from optmat.gas.models.registry import default_model, model, models

exact_ion = model("exact/He+")
assert default_model("He+") is exact_ion
assert list(models("He+")) == ["exact/He+", "euv/He+"]  # euv/He+: the harmonic band
static = float(exact_ion.polarizability(math.inf)) / AU_POLARIZABILITY
assert abs(static / (9 / 32) - 1 - 4.1e-4) < 1e-5
uv = float(exact_ion.polarizability(270e-9)) / AU_POLARIZABILITY  # 0.2844 au
```

Its uncertainty, `polarizability_uncertainty`, is relativity's $(Z\alpha_\text{fs})^2$
with the $2m_e/M$ by which the pair's dipole about its centre of mass exceeds the
electron's, 4.9e-4 of the value, widened towards the line by
$E_1^2/(E_1^2 - \hbar^2\omega^2)$.

An ion is a constituent of a plasma, not a gas with an equation of state: the model's
`refractivity` and `refractive_index` raise `UnavailableModelError`. Multiply
`polarizability` by the ion's number density yourself.

**Above the first line** the distribution is available as plain functions of
{mod}`optmat.gas.ions`: `hydrogen_like_lines` gives the lines' energies and strengths and
`hydrogen_like_cross_section` the photoionisation cross-section, 1.576 Mb at He⁺'s
threshold (6.304 Mb for hydrogen at 13.6 eV), both normalised to $S(0) = 1$. The
registry form of the harmonic band is `euv/He+`, below.

**The band of two sum rules.** For an ion known only by its static polarizability
$\alpha_0$, its first line $E_1$ and its electrons $N$, the polarizability below the
line lies between $\alpha_0/(1 - \omega^2\alpha_0/N)$ and $\alpha_0/(1 - \omega^2/E_1^2)$
(OEP 11, eq. (8); `polarizability_band`). He⁺'s exact curve lies inside it from
2000 nm to 101 nm, 0.54 of the way from the lower edge to the upper (V5; the gallery's
{ref}`He⁺ exact inside its band <sphx_glr_auto_gallery_dispersion_plot_he_plus_band.py>`).

```python
from optmat.gas.ions import polarizability_band

low, high = polarizability_band(
    800e-9, exact_ion.static, exact_ion.first_line, exact_ion.electrons
)
assert low < exact_ion.polarizability(800e-9) < high
```

## He⁺ in the harmonic band: `euv/He+`

<!-- OEP 11, phase 7 (first part) -->

Above the first line He⁺ has a registry entry of the form the noble gases' `euv/<gas>`
entries have ({doc}`euv`): `euv/He+` ({mod}`optmat.gas.models.euv_ions`), asked for by
name. `default_model("He+")` is still `exact/He+`, and the two agree below the first line
to a few parts in $10^{14}$ (OEP 11, V4). The distribution is the closed form above,
scaled with the reduced mass: the lines $n = 2$ to 2000 as poles, the members above as a
band of their mean density $n^3 f_n$ (which joins the continuum's density at the
threshold with every derivative, so the threshold is not a step), and the continuum by a
principal value with the pole subtracted. $S(0) = 1 + m_e/M$ (the strengths of the
electron's coordinate relative to the nucleus) and $S(-2)$ is `exact/He+`'s static value,
both to a few parts in $10^{14}$ (V13 asks 1e-8). The cross-section is
$(1 + m_e/M)$ times `hydrogen_like_cross_section`, 1.575 Mb just above the threshold.

```python
from optmat.gas.models.registry import spectral_structure

ion = model("euv/He+")
alpha = ion.complex_polarizability(20e-9)  # 62 eV: C m^2/V, Im > 0
sigma = ion.absorption_cross_section(20e-9)  # m^2
assert ion.support([29e-9, 22.8e-9, 20e-9]).kind.tolist() == [
    "lines",
    "series",
    "qualified",
]
assert spectral_structure("He+") is ion.structure
assert ion.absorption_intervals == ion.intervals  # both coverages
assert abs(ion.dipole_sum(0).value - 1.000137) < 1e-6
```

It is exact as a model of the non-relativistic ion, and the structure record says where
that is a model of the real ion:

| Class | Where | Why |
|---|---|---|
| `outside` | below the first line, 40.81 eV | `exact/He+` is the model there |
| `lines` | from the first line to $n = 16$, 54.20 eV | the lines carry no widths: the real part is given between them, the complex value is NaN |
| `series` | from $n = 16$ to 23 meV above the threshold, 54.415 eV | above $n = 16$ the lines are closer than twice the uncertainty of their positions, $(Z\alpha_\text{fs})^2 E$; the guard is twice the threshold's, 11.6 meV |
| qualified | from there to 2555 eV (22.78 to 0.485 nm) | one interval; both coverages |
| `outside` | above 2555 eV | the photoelectron's retardation and relativity, $2\alpha_\text{fs}^2 E$, reach 1 % |

The record lists every line (`exact` for the 15 listed, `continued` above), the threshold
`He2+` and the band's lower end, the one step, inside the `series` gap. NIST's
ionisation energy and first line lie within one stated uncertainty of the model's.

**Its uncertainty** has three signed components (`polarizability_uncertainty`), each a
single parameter: `energies`, relativity and the radiative terms as a common shift of the
levels by $(Z\alpha_\text{fs})^2$; `strengths`, their effect on the strengths, the same
fraction for the bound part and $2\alpha_\text{fs}^2 E$ in the continuum (an estimate of
order); and `pair`, the pair's dipole, $2m_e/(M + m_e)$, as for `exact/He+`. They give
3.3e-4 of the real part and 6.7e-4 of the imaginary part at the threshold, and 1 % of
the imaginary part at the top of the interval. `dipole_sum(k)` carries the same
components. The status is `validated` (TC-1163, TC-1164).

**The completion** (OEP 11, section 4.9) is the closed form itself: `completion` records
the strength outside the interval, 0.566 of the electron's, with the two sum rules, and
there is nothing to vary. The entries of Ne⁺ and Ar⁺ in the harmonic band wait for their
cross-sections ({doc}`wanted`): this is phase 7's first part.

## He⁺'s cubic response

The static second hyperpolarizability of hydrogen is $\gamma_\text{H} = 10665/8$ a.u.
(Boyle et al., from the fourth-order Stark energy), so He⁺'s is $10665/8192 = 1.30188$
a.u. exactly (OEP 11, V12; {func}`optmat.gas.ions.ion_hyperpolarizability`). The
reduced mass and the pair's dipole would raise it by 1.5e-3 and relativity moves it
by $2.1\times10^{-4}$: together the stated uncertainty, 2.2e-3 a.u. Tarazkar et al.'s
coupled-cluster $n_2$ of He⁺ converts to 1.292 a.u., 0.74 % below the exact value: that
is their method's error for one electron (TC-1105), not a correction to optmat's.

```python
from optmat.gas.ions import ion_hyperpolarizability

cubic = ion_hyperpolarizability("He+")
assert cubic.gamma3 == 10665 / 8192 and cubic.status == "validated"
```

The value is static: the dispersion of hydrogen's $\gamma$ has been calculated but is
not curated. For the other ions, `ion_hyperpolarizability` raises
`UnavailableModelError`.

## Ne⁺ and Ar⁺: the structure coefficient and the static correction

The tunnelling rate of an ion's p electron needs the amplitude $C_l$ of the orbital's
tail, $C_l\,r^{n^*-1}e^{-\kappa r}$. For Ne⁺ and Ar⁺ optmat computes it in Tong and
Lin's single-active-electron potential of each ion (`tong_2005`, Table 1), with the
script `tools/ion_structure_coefficients.py`: the valence p orbital is integrated
outwards from the nucleus and inwards from the Coulomb function at 70 bohr, matched at
its outer turning point and normalised; $C_l$ is read from its tail. The script gives
hydrogen's 2p coefficient, $2/\sqrt3$, to 3e-14 (OEP 11, V18), and the results are the
data file `ion_structure.toml`, which a test recomputes (TC-1140).

| Ion | Orbital energy in the potential (eV) | $C_l$ (Tong, Zhao and Lin) | $\lvert C_{\kappa l}\rvert$ (ADK), NIST's energy | Ammosov et al.'s handbook |
|---|---|---|---|---|
| Ne⁺ | 40.959 | 3.213 | 1.292 | 1.37 ± 0.08 |
| Ar⁺ | 27.649 | 3.582 | 1.825 | 1.73 ± 0.15 |

Ar⁺'s lies 0.63 of the handbook's standard uncertainty above its value; Ne⁺'s is at the
edge of it, 0.97 of a standard uncertainty below (0.002 inside). They are
`provisional`: the same
calculation for the neutrals' orbitals gives $C_l$ of 2.27 (Ar) and 1.77 (Ne), against
Tong, Zhao and Lin's printed 2.44 and 2.10, 16 % and 40 % more in the rate, so the
printed coefficients of the neutrals are not those of the far asymptote (OEP 11, Q16).
The rate model holds the same $C_l$ for every channel, as it does for a neutral's two
levels: at the energies of the ¹D and ¹S channels $\lvert C_{\kappa l}\rvert^2 =
C_l^2/\kappa^{2n^*+1}$ is 0.920 and 0.831 of the ³P channel's for Ar⁺ (0.928 and 0.862
for Ne⁺), so those channels are 8 % and 17 % (Ne⁺: 7 % and 14 %) slower than with
$\lvert C_{\kappa l}\rvert$ held equal (OEP 11, sections 4.3 and 4.4, Q16).

```python
from optmat.gas.ions import computed_structure_coefficient

coefficient = computed_structure_coefficient("Ar+")
assert coefficient == ionisation_stage("Ar", 2).structure_coefficient
assert abs(coefficient.kappa_l_squared**0.5 - 1.825) < 1e-3  # ADK's normalisation
```

**The static correction of Ar⁺, chosen by V6.** Zhang et al. tabulate the static rate
of one electron of Ar⁺ in Tong and Lin's potential at fifteen fields from 0.58 to 3.07
times the barrier-suppression field $F_b = I_p^2/4Z$ (`zhang_2014`, Table X). The rate
of one p electron with $m = 0$ at the ground-term energy, with the computed coefficient,
over the table:

| Static correction | Below $F_b$ | From $F_b$ to the correction's limit | V6, a factor 1.5 at every field |
|---|---|---|---|
| Zhang et al.'s fitted factor (Table XI) | 1.39 at 0.58 $F_b$ | 0.82 to 0.95, to 3.07 $F_b$ | passes, as the reproduction of a fit |
| Tong and Lin's $\alpha = 8$ | 0.65 and 0.57 | 0.62 rising to 0.86, to 2 $F_b$ | fails |

At 0.58 $F_b$ Zhang et al.'s factor is 0.933, and the bare tunnelling formula is 1.49
times the table. Below 0.555 $F_b$ (0.0716 a.u., 3.68×10¹⁰ V/m, 1.8×10¹⁴ W/cm²), the
lower root of the factor's polynomial, the factor is held at one and the rate is the
bare tunnelling formula, about 1.5 above the trend of the table.

Ar⁺'s default therefore takes Zhang et al.'s factor, which is `provisional`, since the
rates it is compared with are the ones it was fitted to; Tong and Lin's constant is
kept by name, `tong-lin`, `untested`, with its ratios in its status reason (Q13, Q16).
Zhang et al.'s rates in two other potentials are 0.76 to 1.10 of those in Tong and
Lin's: that spread is the uncertainty of the potential. Ne⁺ takes Tong and Lin's
$\alpha = 8$ for Ne⁺, the only constant in hand; no static rate of Ne⁺ is curated to
test it ({doc}`wanted`).

## Ne⁺ and Ar⁺: the rate by orientation of the hole

Tunnelling from the closed shell of neon or argon removes an $m = 0$ electron in
preference, so the ion is made with its hole mostly along the field: a share
$a = 1/(1 + F/F_0)$, about 0.95 (OEP 11, section 4.4). The hole's orientation sets
which terms of the next ion the second electron can leave. In LS coupling the two
holes left are a superposition of the terms ³P, ¹D and ¹S, with the probabilities
of the Clebsch-Gordan coefficients ({func}`~optmat.gas.ions.p_hole_channels`); summed
over the five electrons of the shell, the rate of an ion whose hole lies along the
field with probability $P_0$ is OEP 11's equation (7),

$$
\begin{aligned}
W_2 ={}& P_0\Big[\tfrac23 w_0(I_D) + \tfrac13 w_0(I_S) + 3\,w_1(I_P) + w_1(I_D)\Big]\\
&+ (1 - P_0)\Big[\tfrac32 w_0(I_P) + \tfrac12 w_0(I_D) + \tfrac32 w_1(I_P)
+ \tfrac76 w_1(I_D) + \tfrac13 w_1(I_S)\Big],
\end{aligned}
$$

times $\eta = 1/2$ (Q4), with $w_{|m|}$ the rate of one electron of sublevel $m$ and
$I_T$ the energy to the lowest level of each term, from NIST. The one electron left
along the field cannot leave the next ion in its ground term. Each bracket sums to
five, and the mean over the three sublevels of the hole gives the statistical shares
3/5, 1/3 and 1/15 (V7).

`ionisation_rate_model("Ar+", wavelength)` returns an
{class}`~optmat.gas.ionisation_rates.AlignedIonisationRateModel`. Its two
`orientation_models` are the rate models of the two brackets, each normalised (its
frequency dependence and its cycle average) as any model is; every rate of the ion is
their mixture, $W = P_0 W_\parallel + (1 - P_0) W_\perp$ and $L = P_0 L_\parallel +
(1 - P_0) L_\perp$, with nothing normalised after the mixing, and the energy of an
event is $L/W$ formed last (OEP 11, equation (10), V21, V22). The channels carry the
sublevel `m` of the electron removed.

```python
from optmat.gas.ionisation_rates import ionisation_rate_model

argon_ion = ionisation_rate_model("Ar+", 800e-9)  # alignment="averaged" by default
assert argon_ion.status == "provisional" and argon_ion.uncertainty_factor == 2.5
assert abs(argon_ion.alignment - (2 + 3 * 0.95) / 9) < 1e-15
parts = argon_ion.alignment_components(1.0e11)  # the two orientations
w, drain = parts.mix(argon_ion.alignment)
assert abs(w / argon_ion.instantaneous_rate(1.0e11) - 1) < 1e-12
assert parts.rate[1] > 3 * parts.rate[0]  # the hole across the field ionises faster
```

**The alignment.** `alignment` is a probability $P_0$, or `"averaged"`, $(2 + 3a)/9 =
0.539$, the default (Q3), right for ions made over longer than the spin-orbit period;
`"as-made"`, $a$; or `"statistical"`, 1/3. `share` sets $a$ (0.95 by default, Q14).
Averaged over a cycle of amplitude 0.1 a.u. at 800 nm, the ion with its hole across the
field ionises 8.9 times faster than the ion with its hole along it; an event of the
second takes 1.28 eV more than the ground term's energy, one of the first 0.10 eV more. The dependence on
the alignment rests on OEP 11's estimate, which no many-electron calculation in hand
tests: the one published ratio of yields of the two sublevels of Ar⁺, four at 390 nm
and 4×10¹⁴ W/cm² (OEP 11, section 4.4), sits beside the model's 6.2 for the ratio of the
cycle-averaged rates there (V10, TC-1141). The named model `ground-term` puts every
channel at the ground term's energy, for comparison (Q2).

**The three ranges.** `alignment_range(E)` returns the rate and the drain at the
extremes of the free motion of the hole, $P_0 = a$ and $(4 - 3a)/9$, a bound only while
few ions have been ionised again; and at $P_0 = 1$ and 0, a bound within the model for
any state of the hole. Neither includes the uncertainty factor.

**The drain over a cycle.** `energy_loss_rate(E, cycle_averaged=True)`, for every stage,
is the cycle-averaged rate at the amplitude $E$ times the mean energy of the events of
one cycle (OEP 11, section 4.6). For neutral argon at 800 nm that energy differs from
`energy_per_event` at the amplitude by less than 0.001 eV.

```python
from optmat.constants import E_CHARGE

mean = argon_ion.energy_loss_rate(1.0e11, cycle_averaged=True) / (
    argon_ion.cycle_averaged_rate(1.0e11)
)
assert 27.63 < mean / E_CHARGE < 28.5  # eV: above the ground term's 27.63
```

**The range in frequency and the uncertainty.** An ion's rate holds up to
$\omega/I_p = 0.225$: from 199 nm for Ar⁺ and 135 nm for Ne⁺ (V15). The uncertainty
factor, a judgement (Q5), is 2.5 for Ar⁺ and 3 for Ne⁺. Ar⁺'s holds its static part,
1.4, and a factor 1.8 for the rest; Ne⁺'s holds the shortfall of 2 that Tong and Lin's
constant shows for Ar⁺ below the barrier, and 1.5 for the rest. Neither covers every part
at its extreme together. $\eta = 1$ doubles the rate: with the static part of Ar⁺ at its
low side, 0.82 of the table, that is a factor 2.4, which leaves 1.02 for the untested
frequency dependence and alignment; for Ne⁺ the shortfall and $\eta = 1$ both put the
model low, together a factor 3.5 to 4, outside 3.

**The ladder.** {func}`~optmat.gas.ionisation_rates.ionisation_ladder` returns the
models of the first two stages, the neutral's first and, to the last bit, today's
(V8); the alignment and share go to the second stage only. With `stages` up to six and
`allow_untested=True` it adds the later stages ({ref}`the later stages
<ion-later-stages>`). The energies of the second stage are counted from the ion's
²P₃/₂ ground level whatever level the ion is in, while the first stage charges
$I_p + \Delta$ for an ion left in ²P₁/₂. Over the two stages an atom whose ion was made in
²P₁/₂ is charged $\Delta$ too much: at most $\Delta/3$ per doubly ionised atom on
average, 0.059 eV for argon and 0.032 eV for neon.

```python
from optmat.gas.ionisation_rates import ionisation_ladder

neutral, ion = ionisation_ladder("Ar", 800e-9, alignment="as-made")
assert neutral == ionisation_rate_model("Ar", 800e-9) and ion.alignment == 0.95
```

## The hole of Ne⁺ and Ar⁺ moves

A hole along the field is not a stationary state of the ion: it is a superposition of
the levels ²P₃/₂ and ²P₁/₂, which beat at the spin-orbit splitting $\Delta$. For ions
made a time $\tau$ earlier with a share $a$ along the field,

$$
P_0(\tau) = \frac13 + \frac{3a - 1}{9}\big(1 + 2g\cos\Delta\tau\big)
$$

(OEP 11, equation (9); {func}`~optmat.gas.ions.hole_alignment`), from $a$ to $(4 -
3a)/9$ half a period later. The period is 23.3 fs for Ar⁺ and 42.7 fs for Ne⁺, from the
curated splittings. $g = 1$ when the two levels are populated in phase, as for ions made
in a burst short beside the period; for argon that is an assumption (Q14). The function
agrees with the evolution of the six states of the hole under $\mathbf l\cdot\mathbf s$
to 1e-12 (V19).

```python
from optmat.gas.ions import hole_alignment, hole_motion

motion = hole_motion("Ar+")
assert abs(motion.period - 23.3e-15) < 0.05e-15
assert abs(hole_alignment("Ar+", motion.period / 2, share=1.0) - 1 / 9) < 1e-15
```

**The ions that remain.** The rate removes ions with the hole across the field faster,
so the ions that remain are enriched in those along it. For any pulse,
{func}`~optmat.gas.ions.hole_motion` gives the right-hand side of the equation of the
hole's density matrix with loss and births, OEP 11's equation (11), reduced to five real
numbers per original atom; the consumer integrates it with the rates of
`alignment_components` (Q17). Every ion is made with full coherence, $g = 1$, as
OEP 11 keeps for (11); unlike `hole_alignment`, `hole_motion` takes no `coherence`. It reproduces (9) without loss, and the six-state
density matrix with loss, to 1e-8 (V23).

```python
state = motion.made  # one ion as made: (a, (1 - a)/2, 0, 0, (1 - a)/2)
rate = motion.derivative(state, rate_along=1e12, rate_across=1e13, birth_rate=0.0)
assert motion.alignment(state) == 0.95 and rate.shape == (5,)
```

**The average over the ions made, and its limit.** A consumer that keeps only one
complex number beside its populations can average $P_0$ over every ion made (OEP 11,
section 4.4). That average holds while few ions have been ionised again:
`history_limit`, 0.1 in the share $f_2$ ionised again (Q17). For two bursts of
ionisation half a spin-orbit period apart, with the estimate's rates, it gives the
doubly ionised share 0.4 to 6 % high for $f_2$ from 0.07 to 0.72 when the ions are
made in one burst and ionised in the other, and 1.4 to 38 % high for $f_2$ from 0.04 to
0.59 when each burst makes and ionises them; below $f_2 = 0.1$ it is within 4 %
(V23, TC-1142). Above the limit the consumer integrates the equation of the hole, or
reports its result as a sensitivity to the alignment and not as a bound.

not curated. For the ions of neon and argon see
{ref}`the cubic response of the ions of neon and argon <ion-cubic-response>`; for
any other species `ion_hyperpolarizability` raises `UnavailableModelError`.

(ion-later-stages)=
## The later stages: Ne²⁺ to Ne⁵⁺ and Ar²⁺ to Ar⁵⁺

The ions from p⁴ to p¹ ionise by the tunnelling formula of the neutrals and of Ne⁺ and
Ar⁺, with no calculation or measurement of the ion to test it: each has one model,
`tunnelling`, of status `untested` (OEP 11, section 4.5; TC-1158). It is never a
default, and is asked for by name:

```python
import pytest

from optmat.exceptions import UnavailableModelError
from optmat.gas.ionisation_rates import ionisation_rate_model

model = ionisation_rate_model("Ar+2", 800e-9, model="tunnelling")
assert (model.charge, model.status, model.electrons) == (3, "untested", 2.0)
with pytest.raises(UnavailableModelError, match="no default"):
    ionisation_rate_model("Ar+2", 800e-9)
```

**The terms and the channels.** The ion is taken in its ground term (³P for p⁴, ⁴S for
p³, ³P for p², ²P for p) with its sublevels statistically populated. An electron
removed from it leaves the next ion in one of the terms of its ground configuration, in
the shares of the shell's fractional parentage; those shares are the same whichever
sublevel the electron leaves, and a third of the electrons are in $m = 0$.
{func}`~optmat.gas.ions.p_shell_channels` computes them from the Slater determinants of
the six p spin-orbitals: from p⁴ ³P the shares of ⁴S, ²D and ²P are 1/3, 5/12 and 1/4,
and p³ ⁴S reaches ³P only. For p⁵ they reproduce the coefficients of Ne⁺ and Ar⁺
averaged over the hole. Each channel is charged the stage's energy to the lowest level
of its term (NIST); the fine structure of a term is left out.

```python
from optmat.gas.ions import p_shell_channels

shares = p_shell_channels(4)  # p4 3P: {(|m|, term of p3): coefficient}, summing to 4
assert round(shares[0, "2D"] + shares[1, "2D"], 4) == round(4 * 5 / 12, 4)
```

**The rest of the formula.** The structure coefficient is Hartree's formula with
$l^* = n^* - 1$ at each channel's energy, since no potential of these ions is curated.
For argon (TC-1200) that formula is multiplied by one factor per ion, the one that makes
it Mironov et al.'s Hartree-Fock coefficient at NIST's energy of the stage, 1.194,
1.414, 1.494 and 1.576 for Ar²⁺ to Ar⁵⁺ (`structure = "hartree_scaled"`); their rates
are 1.43, 2.00, 2.23 and 2.49 times what the formula alone gives, at every field and
wavelength. Mironov et al. give one coefficient per ion, for the ground state's
energy. Only Ar²⁺ has channels at other energies (to ²D and ²P of Ar³⁺, 2.6 and 4.3 eV
above ⁴S), and an ion in another term (`initial_term`). Those channels keep the
formula's dependence on the energy, as neon's do: holding the coefficient
$C_{\kappa l}$ equal over Ar²⁺'s channels would lower its rate by 1.8 %, and holding
Tong and Lin's $C_l$ equal, the convention of Ne⁺, Ar⁺ and the neutrals, by 3.5 %, at
its barrier-suppression field, and by less below it. Tong and Lin's static correction takes $\alpha = 9$, their suggestion for an electron of
a higher partial wave, outside the binding energies they examined (0.15 to 1.5 a.u.;
these ions bind by 1.5 to 5.8 a.u.); $N_\text{eff} = n/2$ for $n$ p electrons; the
frequency factor is the neutrals', carried over. The removal of an s electron is left
out, and so is any alignment of the ion: `alignment` is refused. Each model holds its
rate above twice its barrier-suppression field, with a warning, and warns at photon
energies above 0.225 of its ionisation energy (V15): below 135 nm for Ar²⁺, 35 nm for
Ne⁵⁺.

**The ion in another term (Q11).** `initial_term` takes the ion in another term of its
ground configuration, with statistical sublevels; each channel is then lower by that
term's energy. A population spread over terms, with shares $p_T$, ionises at
$\sum_T p_T \Gamma_T$ and takes from the field $\sum_T p_T L_T$, each term's
`energy_loss_rate`. Its energy per event is the ratio of the two sums. It is not the
share-weighted mean of each term's energy per event: mix the rates and the drains first,
then divide (section 4.4 of the proposal).

```python
singlet = ionisation_rate_model("Ar+2", 800e-9, model="tunnelling", initial_term="1D")
assert {c.label.split(",")[0] for c in singlet.channels} == {"2D", "2P"}  # no 4S
```

The ladder passes no term: each stage starts from the ground term whatever terms the
stage before left. What that costs the third stage (V16; TC-1160), at 800 nm, is the
ratio of the rate of the ions as the second stage leaves them (the shares of ³P, ¹D
and ¹S among its events of a cycle) to the rate from the ground term. The shares and
the third stage's rates are taken at the same field. In a pulse the ion is made at
lower fields than those at which it ionises again, so this is an estimate of the size,
not a calculation of the pulse:

| Field (a.u.), Ar | 0.08 | 0.10 | 0.15 | 0.20 | 0.30 |
|---|---|---|---|---|---|
| Ar⁺ averaged | 0.97 | 0.98 | 1.03 | 1.07 | 1.09 |
| Ar⁺ as made | 0.88 | 0.94 | 1.09 | 1.18 | 1.19 |
| Ar⁺ statistical | 0.98 | 0.99 | 1.02 | 1.04 | 1.06 |

| Field (a.u.), Ne | 0.15 | 0.20 | 0.30 | 0.40 | 0.50 |
|---|---|---|---|---|---|
| Ne⁺ averaged | 0.97 | 0.96 | 0.98 | 1.02 | 1.06 |
| Ne⁺ as made | 0.83 | 0.83 | 0.95 | 1.07 | 1.14 |
| Ne⁺ statistical | 0.98 | 0.97 | 0.98 | 1.01 | 1.04 |

Below the barrier the ground term overestimates the rate: an ion in ¹D cannot reach
the next ion's ⁴S and ionises more slowly. Above it, the lower binding of the excited
terms wins. The largest departure is a factor 1.21. It is computed for the third stage
only; the later stages' ions have longer histories of terms, whose cost is not
computed.

**The uncertainty (Q5).** A factor 5 for every later stage, a judgement (TC-1159),
kept by the maintainer when argon's stages took Mironov et al.'s coefficients
(TC-1200). Its named parts: $\eta$, 2; the static correction outside its range, 2; the
memory of terms, 1.21; and the structure coefficient. For neon, Hartree's formula gives
0.70, 0.50, 0.45 and 0.40 of Mironov et al.'s Hartree-Fock values in the rate for
argon's ions Ar²⁺ to Ar⁵⁺, and 2.2 times the value computed in Ne⁺'s potential. In
quadrature the four make 3.9; at their extremes together, 12. Neon's later stages are
probably low in the same way as argon's were, by the analogy of the two shells, but
no Hartree-Fock value of neon's ions is in hand, so their models are unchanged. For
argon, Mironov et al. state no accuracy of their coefficients beyond their stability
to 4 or 5 digits in the matching radius; the one test in hand is their coefficient of
Ar⁺, 1.828 against Ammosov et al.'s handbook value 1.73 ± 0.15, a factor 1.12 in the
rate, and nothing tests it for the later ions. In quadrature argon's parts make 2.7; at
their extremes together, 5.4. A sum in quadrature assumes independent errors of either
sign, and these are not. The factor is not symmetric about the model: $\alpha = 9$ is
set by analogy with a constant that gives about half of the static rate of Ar⁺, and
$\eta = 1/2$ is low if $\eta = 1$ is right, so the model is more likely low than high
(for neon, Hartree's coefficient points the same way). The rate is not corrected for
any of them.

**Against measured yields (V9; TC-1161, TC-1162).** Schultze et al. (2011) scanned a
detection volume, 13 µm long and 10 µm across, through the focus of 780 nm, 48 fs
pulses in argon and recorded Ar⁺ to Ar⁶⁺ on one scale (`schultze_2011`, Figure 2,
read from its vector drawing). Their intensity is not measured. `tools/ladder_yields.py`
solves the ladder's rate equations, `ionisation_ladder("Ar", 780e-9, stages=6,
allow_untested=True)`, over a sin² envelope and a Gaussian focus averaged over the
volume, and fits the peak intensity and the focal width to the shares of the charge
states at every position: ratios between stages only.

| | Data | optmat's ladder |
|---|---|---|
| Fitted focus | — | 1.36×10¹⁶ W/cm², 14.5 µm FWHM |
| rms difference of the shares | — | 0.047 |
| The ladder at the authors' fitted focus, 7.4×10¹⁵ W/cm², 15 µm (not their ADK model's misfit) | — | rms 0.162 |
| Outer maximum of Ar⁺, Ar²⁺, Ar³⁺, Ar⁴⁺ (µm; mean of the two sides) | 15.5, 12.5, 10.0, 5.0 | 17.0, 13.0, 9.0, 2.0 |
| Shares of Ar⁴⁺, Ar⁵⁺, Ar⁶⁺ at the centre | 0.18, 0.59, 0.15 | 0.26, 0.67, 0.07 |
| Ar⁵⁺/Ar⁶⁺ at the centre | 4.07 | 9.73 |

What was found:

- The outer maxima of Ar²⁺ and Ar³⁺ are within 1 µm of the measured ones, and Ar⁺'s
  within 1.5 µm. That is no closer than the data's own asymmetry: Ar⁺'s maximum is at
  −14 µm on one side and +17 µm on the other, averaged to 15.5 µm.
- Ar⁴⁺'s maximum is at 2.0 µm against 5.0 µm, and its share at the centre is 0.26
  against 0.18. Its measured 5.0 µm is not robust either: the left side is a plateau,
  0.2571 at −5 µm against 0.2549 at −7 µm.
- The last stage gives less than half the measured Ar⁶⁺ at the centre: Ar⁵⁺/Ar⁶⁺ is
  9.73 against 4.07, a factor 2.4. That is a miss. With Hartree's formula for stages 3
  to 6 the ratio was 8.58 at a fitted 1.61×10¹⁶ W/cm² and 14.0 µm, with rms 0.045
  (TC-1162), and doubling Ar⁵⁺'s rate alone then gave 4.15. Mironov et al.'s
  coefficients raise the rates of all four stages, by 1.43 to 2.49, and the fit lowers
  the peak intensity: Ar⁵⁺'s rate rises by only 1.11 relative to Ar⁴⁺'s, and the ratio
  moves away from the measured one (TC-1201). With Ar⁵⁺'s rate doubled again and the
  focus refitted, the ratio is 4.85 and the rms 0.041. The coefficients were not chosen
  for this comparison, and nothing is tuned to it.

**The profiles do not tell the rates apart at the factor 5.** The same fit with one or
more stages' rates scaled (`tools/ladder_yields.py --perturb`, refitting the peak
intensity and the width each time):

| Change of the rates | I₀ (W/cm²) | FWHM (µm) | rms of the shares | Ar⁵⁺/Ar⁶⁺ at the centre |
|---|---|---|---|---|
| none (the ladder as shipped) | 1.36×10¹⁶ | 14.5 | 0.047 | 9.73 |
| one stage × 5, each of the six in turn | 0.91 to 1.52×10¹⁶ | 13.0 to 17.0 | 0.044 to 0.063 | 2.74 to 194 |
| one stage × 0.2, each in turn | 1.21 to 1.70×10¹⁶ | 14.0 to 16.5 | 0.047 to 0.069 | 2.56 to 106 |
| stages 3 to 6 × 5 | 9.65×10¹⁵ | 15.5 | 0.061 | 24.3 |
| stages 3 to 6 × 0.2 | 2.02×10¹⁶ | 14.0 | 0.044 | 5.31 |
| stage 6 × 5 | 1.28×10¹⁶ | 15.5 | 0.044 | 2.74 |
| stage 6 × 2 | 1.36×10¹⁶ | 14.5 | 0.041 | 4.85 |

Every single-stage change by the factor moves the rms by at most 0.022, and dividing all
the later rates by 5, or multiplying the last stage's by 5, fits better than the
ladder. The outer maxima move by up to 2 µm, about the data's own asymmetry. For a Gaussian focus a charge state's shell lies where
the local peak reaches its saturation intensity,
$r_q^2 = (w^2/4\ln 2)\,\ln(I_0/I_{\mathrm{sat},q})$. Fitting $I_0$ and $w$ therefore
absorbs a common scale of the rates and a common stretch of their spacing in
$\ln I$, and leaves only the curvature of the spacing and the shares at the centre.
The one sensitive number, Ar⁵⁺/Ar⁶⁺ at the centre, is the one that disagrees.

Two more things limit the test. At the fitted peak the third stage passes twice its
barrier-suppression field with 10 % of the atoms still Ar²⁺, so at the centre of the
focus that rate is held. And the model leaves no Ar⁺ to Ar³⁺ at the centre, where 2 to
4 % of the ions are measured; Schultze et al. found the same with ADK. Neon has no
measured yields in optmat. Augst et al.'s appearance intensities at 1053 nm are not
used: they are printed only as figures, and they are thresholds of a count of ten ions.

(ion-band-models)=
## The polarizability of the ions of neon and argon: the band of two sum rules

Seven ions have a static polarizability from one coupled-cluster calculation,
Wang et al.'s (2021) CCSD(T): Ne⁺, Ne²⁺, Ne³⁺, Ne⁶⁺, Ar⁺, Ar²⁺ and Ar³⁺ (`wang_2021`;
TC-1143). For each, the registry model `sum-rule-band/<ion>`
({class}`~optmat.gas.ion_optics.SumRuleBandModel`) is
the band of two sum rules from that static value, the ion's first line and its
number of electrons (OEP 11, eq. (8)): its value is the geometric mean of the two
bounds, and it holds from zero frequency to the first line (TC-1146).

```python
import math

from optmat.constants import AU_POLARIZABILITY
from optmat.gas.models.registry import default_model, model

argon_ion = model("sum-rule-band/Ar+")
assert default_model("Ar+") is argon_ion and argon_ion.electrons == 17
low, high = argon_ion.bounds(270e-9)  # C m^2/V
alpha = argon_ion.polarizability(270e-9)  # the bounds' geometric mean
assert low < alpha < high
static = float(argon_ion.polarizability(math.inf)) / AU_POLARIZABILITY  # 6.834
u = argon_ion.polarizability_uncertainty(270e-9).real  # C m^2/V
```

<!-- ion-band-models:start -->
| Ion | Static (a.u.) | Its uncertainty | First line (eV) | Half-width at 800 nm | at 270 nm | `status` |
|---|---|---|---|---|---|---|
| Ne+ | 1.311 | 2 % | 26.91 | 0.14 % | 1.3 % | validated |
| Ne+2 | 0.8373 | 2.1 % | 25.33 | 0.17 % | 1.5 % | provisional |
| Ne+3 | 0.68325 | 2 % | 22.80 | 0.22 % | 2 % | untested |
| Ne+6 | 0.45 | 17 % | 13.85 | 0.62 % | 6 % | provisional |
| Ar+ | 6.834 | 5.4 % | 13.48 | 0.6 % | 5.9 % | validated |
| Ar+2 | 4.747 | 2 % | 14.11 | 0.56 % | 5.5 % | provisional |
| Ar+3 | 3.549 | 2 % | 14.58 | 0.53 % | 5.1 % | untested |
<!-- ion-band-models:end -->

**The uncertainty** (`polarizability_uncertainty`) is the band's half-width,
$(\text{upper}/\text{lower} - 1)/2$, plus the relative uncertainty of the static value
(OEP 11, section 4.7). That is the largest relative departure of the other values
Wang et al. quote for the ion, not less than 2 % and 5 % for Ar⁺ (OEP 11, Q5). For Ar⁺
the quoted measurement, 7.2(3) a.u., sets it; for Ne⁶⁺ the two quoted values are
both at the Hartree-Fock level, 4.7 % and 16.7 % above the coupled-cluster value,
and the second sets it.

**The first line** is NIST's lowest electric-dipole line from the ground level
(the table of first lines above). For Ne⁶⁺ it is the intercombination line
at 13.85 eV: the band is a bound only if no line lies below $E_1$, so the weak line is
taken, not the lowest line that keeps the multiplicity, at 26.65 eV, which would
narrow the band's half-width at 270 nm from 6 % to about 1.4 %.

**The status.** Ne⁺ and Ar⁺ are `validated`: their static value is tested against
other calculations of the ion, and Ar⁺'s against a measurement. Ne²⁺, Ne⁶⁺ and Ar²⁺
are `provisional`: one coupled-cluster calculation, compared with other calculations
of the ion, at most at a lower level. Ne³⁺ and Ar³⁺ are `untested`: one published
calculation with no independent test of the ion, Ne³⁺'s because it is the only value
there is, Ar³⁺'s because its one comparison contradicts it (below). For all seven the
dispersion is bounded, not calibrated: no dynamic polarizability of these ions is
curated.

**The defaults.** The model of Ne⁺, Ne²⁺, Ne⁶⁺, Ar⁺ and Ar²⁺ is the ion's recommended
model, `default_model(ion)`. An `untested` model is never a default (OEP 11, Q13):
`default_model("Ne+3")` and `default_model("Ar+3")` raise `UnavailableModelError`, and
the models are obtained by name.

```python
from optmat.exceptions import UnavailableModelError

untested = model("sum-rule-band/Ar+3")  # by name
assert untested.status == "untested"
try:
    default_model("Ar+3")
except UnavailableModelError:
    pass  # never a default
```

**The checks.** The neutral fits of helium, neon and argon, with each fit's own static
value and NIST's first odd $J = 1$ level, lie inside their bands from 2000 nm to 125
nm, 0.24 to 0.45 of the way from the lower bound to the upper (OEP 11, V5). Popmintchev
et al.'s multiconfiguration $\alpha_{zz}$ at 270 nm (`popmintchev_2015`, Table S2;
TC-1144) lies inside the band for Ar⁺ (7.18 a.u.) and Ar²⁺ (5.01 a.u.); for Ar³⁺ it
is 3.03 a.u., 15 % below the band's lower bound, where no polarizability below the
first line can lie, and the row is recorded as contradicted. Their neutral argon is
0.8 % above optmat's fit (V11; TC-1148). The value is the mean over the sublevels of a
P term, which a gas of ions with statistical sublevels has; an ion with its hole
along the field has a value of its own, which is not in hand.

The gallery's
{ref}`Ar⁺ in its band, beside the free electron <sphx_glr_auto_gallery_dispersion_plot_ar_plus_band.py>`
sets the model beside the polarizability of the electron the ion freed,
$-e^2/m_e\omega^2$: 1.3 % of it at 1030 nm, 2.2 % at 800 nm and 21 % at 270 nm.

**What is refused.** Ne⁴⁺, Ne⁵⁺, Ar⁴⁺, Ar⁵⁺ and Ar⁶⁺ have no static value in hand.
Ne⁴⁺ and Ne⁵⁺ have no value at all: `models` is empty for them and `default_model`
raises `UnavailableModelError`. Ar⁴⁺ to Ar⁶⁺ have untested models, obtained by name
({ref}`below <ion-single-value-models>`). Like He⁺'s, the band models give the
polarizability of one ion and refuse `refractivity` and `refractive_index`.

(ion-single-value-models)=
## The argon ions without a static value: one value, or a bracket

No static polarizability of Ar⁴⁺, Ar⁵⁺ or Ar⁶⁺ is in hand. For Ar⁵⁺ and Ar⁶⁺ the one
published value is Popmintchev et al.'s multiconfiguration $\alpha_{zz}$ at 270 nm
(`popmintchev_2015`, Table S2; TC-1144), which the same group later called
preliminary; for Ar⁴⁺ nothing is published. Each has an `untested` registry model
({class}`~optmat.gas.ion_optics.SingleValueModel`), which is never a default and is
obtained by name (OEP 11, section 4.7, Q12 and Q13; TC-1155, TC-1156):

<!-- ion-single-value-models:start -->
| Ion | Model | Value (a.u.) | Its uncertainty | First line (eV) | Range | `status` |
|---|---|---|---|---|---|---|
| Ar+4 | `series-bracket/Ar+4` | 3.005 | 18 % | 15.08 | 270 nm to static | untested |
| Ar+5 | `single-value/Ar+5` | 2.46 | 20 % | 12.42 | 270 nm to static | untested |
| Ar+6 | `single-value/Ar+6` | 2.21 | 20 % | 14.12 | 270 nm to static | untested |
<!-- ion-single-value-models:end -->

```python
from optmat.gas.models.registry import model

ar5 = model("single-value/Ar+5")  # by name; default_model("Ar+5") refuses
assert ar5.status == "untested"
alpha_ar5 = ar5.polarizability(800e-9)  # C m^2/V, per ion: the value at 270 nm
u_ar5 = ar5.polarizability_uncertainty(800e-9).real  # 20 % of it
ar4 = model("series-bracket/Ar+4")  # 3.0 +- 0.55 a.u.
```

**`single-value/Ar+5` and `single-value/Ar+6`.** The value is $\alpha_{zz}$ at 270 nm,
the same at every wavelength from 270 nm to zero frequency, with an uncertainty of
20 %. That is a judgement, not a statistical interval: the one failure found among the
rows of the same table that can be checked, Ar³⁺ 15 % below its band, rounded up
(OEP 11, Q5). Below the first line the polarizability rises with the frequency, so if
the value is right the static value lies below it by at most the factor
$1 - \omega^2/E_1^2$ of eq. (8): 0.863 for Ar⁵⁺ and 0.894 for Ar⁶⁺ with NIST's lowest
line, an intercombination line for both, which gives the wider factor. Both lie within
the 20 %, as they do for any first line above 10.3 eV. Shorter wavelengths, where the
polarizability rises further, are outside the range: the model warns there
(`ModelRangeWarning`) and returns the value, and at and beyond the first line it
returns NaN. Ar⁶⁺ has a ¹S ground term, so its $\alpha_{zz}$ is its polarizability;
Ar⁵⁺ has a ²P term, so its $\alpha_{zz}$ is one component for a sublevel the table does
not name, not the mean over the sublevels.

**A check of Ar⁶⁺ along its series.** Ar⁶⁺ continues the magnesium-like series Al⁺,
Si²⁺, P³⁺ and S⁴⁺, whose static values Wang et al. computed (Table 3; Cl⁵⁺ is not
in the table). Extended to $Z = 18$ with two power laws, $\alpha^{-1/3}$ and
$\alpha^{-1/4}$ against $Z$, each linearly through the last two members and
quadratically through the last three, the static values give 1.97 to 2.14 a.u., 0.89
to 0.97 of the model's 2.21 a.u. and so within its 20 %. With the factor of eq. (8)
they allow at most 2.21 to 2.39 a.u. at 270 nm, which holds Popmintchev et al.'s value
at its lower edge. The extrapolation depends on the form chosen; it is an observation,
not a test (TC-1157; `tools/ion_series_extrapolation.py`). No such series is in the
table for Ar⁵⁺.

**`series-bracket/Ar+4`.** In every series in hand the polarizability falls as the
charge rises, so Ar⁴⁺ is expected between its neighbours: the static value of Ar³⁺,
3.549 a.u. (`wang_2021`), and the value of Ar⁵⁺ at 270 nm, 2.46 a.u. The model is the
middle of that bracket, 3.0 a.u., with its half-width, 0.55 a.u. (18 %), as the
uncertainty, from 270 nm to zero frequency (OEP 11, Q12). It is an expectation from
the trend, not a bound, and both its ends are themselves untested: Ar³⁺'s static value
is one calculation whose one comparison contradicts it, and Ar⁵⁺'s is one calculation
at 270 nm. It is offered so that a propagation through the six stages has no hole at
the fourth; a consumer that cannot accept an expectation leaves Ar⁴⁺ out.

**V11.** The check compares the value at 270 nm with the band of the static value for
each ion with both: Ar⁺ and Ar²⁺ inside, Ar³⁺ 15 % below its lower bound and recorded
as contradicted ({ref}`above <ion-band-models>`; TC-1148). None of Ar⁴⁺ to Ar⁶⁺ has a
static value, so for them the check cannot be made, and the row of Ar³⁺ at 270 nm
enters no model, the bracket of Ar⁴⁺ included.

(ion-cubic-response)=
## The cubic response of the ions of neon and argon

{func}`~optmat.gas.ions.ion_hyperpolarizability` gives the ions of neon and argon,
Ne⁺ to Ne⁶⁺ and Ar⁺ to Ar⁶⁺, from Tarazkar et al.'s multiconfiguration cubic response
(`tarazkar_2016`, Table II; TC-1145), read back to atomic units with their conversion
$n_2 = 8.28\times10^{-23}\,\gamma$ (cm²/W). The value is the static $\gamma$, for the
ground term (for a P term the mean over the sublevels); the band runs from it to the
value at the shortest wavelength they explored, about 100 nm above the ion's
two-photon resonance. Each is `untested`: one calculation, with no independent test of
the ion (TC-1147).

```python
from optmat.gas.ions import ion_hyperpolarizability

cubic = ion_hyperpolarizability("Ar+")
cubic.gamma3  # 199.8 a.u., static
cubic.band  # (199.8, 417.1) a.u.: static, and near the two-photon resonance
assert cubic.status == "untested" and cubic.uncertainty == 100.0  # a.u., absolute
assert math.isnan(cubic.support[0])  # the band's shortest wavelength: not stated
```

The uncertainties are absolute, because the values change sign along the series (OEP
11, Q5): Ar⁺ ±100, Ar²⁺ ±15, Ar³⁺ ±20, Ar⁴⁺ to Ar⁶⁺ ±4, Ne⁺ ±5, Ne²⁺ to Ne⁶⁺ ±1 a.u.
For argon they cover the disagreement with the same group's earlier calculation at
270 nm (`popmintchev_2015`), which the later paper calls preliminary; for the
closed-shell neutrals the same table lies within 1.3 % of optmat's fits (V20).

**The band's support is not stated.** The shortest wavelength of each ion's band is
not printed: it is in the paper's figures and supplement, neither of which is curated
yet (the supplement has been requested; OEP 11, Q10). Until it is, `support` is
`(nan, inf)`, so that the band is not claimed at any finite wavelength; a consumer
that needs the response at the driver uses the band with that caveat.
