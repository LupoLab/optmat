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
stage.structure_coefficient  # None: not carried by this stage's record yet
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
- **Stage two:** the record carries none yet. The rate model of He⁺ uses the scaled
  hydrogen orbital (below); optmat has no rate model of Ne⁺ or Ar⁺.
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
neon and argon, and for a stage outside one to two (helium) or one to six. A rate
is given for the first stage of each gas and for He⁺, by
{func}`~optmat.gas.ionisation_rates.ionisation_rate_model`; for the other stages it
raises the same exception.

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
assert default_model("He+") is exact_ion and list(models("He+")) == ["exact/He+"]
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
threshold (6.304 Mb for hydrogen at 13.6 eV). The registry form of the harmonic band,
with its coverages, waits for OEP 10's and is OEP 11's phase 7.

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
not curated. For the ions of neon and argon see
{ref}`the cubic response of the ions of neon and argon <ion-cubic-response>`; for
any other species `ion_hyperpolarizability` raises `UnavailableModelError`.

(ion-band-models)=
## The polarizability of the ions of neon and argon: the band of two sum rules

Seven ions have a static polarizability from one coupled-cluster calculation,
Wang et al.'s (2021) CCSD(T): Ne⁺, Ne²⁺, Ne³⁺, Ne⁶⁺, Ar⁺, Ar²⁺ and Ar³⁺ (`wang_2021`;
TC-1150). For each, the registry model `sum-rule-band/<ion>`
({class}`~optmat.gas.ion_optics.SumRuleBandModel`) is
the band of two sum rules from that static value, the ion's first line and its
number of electrons (OEP 11, eq. (8)): its value is the geometric mean of the two
bounds, and it holds from zero frequency to the first line (TC-1153).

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
TC-1151) lies inside the band for Ar⁺ (7.18 a.u.) and Ar²⁺ (5.01 a.u.); for Ar³⁺ it
is 3.03 a.u., 15 % below the band's lower bound, where no polarizability below the
first line can lie, and the row is recorded as contradicted. Their neutral argon is
0.8 % above optmat's fit (V11; TC-1155). The value is the mean over the sublevels of a
P term, which a gas of ions with statistical sublevels has; an ion with its hole
along the field has a value of its own, which is not in hand.

The gallery's
{ref}`Ar⁺ in its band, beside the free electron <sphx_glr_auto_gallery_dispersion_plot_ar_plus_band.py>`
sets the model beside the polarizability of the electron the ion freed,
$-e^2/m_e\omega^2$: 1.3 % of it at 1030 nm, 2.2 % at 800 nm and 21 % at 270 nm.

**What is refused.** Ne⁴⁺, Ne⁵⁺, Ar⁴⁺, Ar⁵⁺ and Ar⁶⁺ have no static value in hand:
`models` is empty for them and `default_model` raises `UnavailableModelError`. Like
He⁺'s, the band models give the polarizability of one ion and refuse `refractivity`
and `refractive_index`.

(ion-cubic-response)=
## The cubic response of the ions of neon and argon

{func}`~optmat.gas.ions.ion_hyperpolarizability` gives the ions of neon and argon,
Ne⁺ to Ne⁶⁺ and Ar⁺ to Ar⁶⁺, from Tarazkar et al.'s multiconfiguration cubic response
(`tarazkar_2016`, Table II; TC-1152), read back to atomic units with their conversion
$n_2 = 8.28\times10^{-23}\,\gamma$ (cm²/W). The value is the static $\gamma$, for the
ground term (for a P term the mean over the sublevels); the band runs from it to the
value at the shortest wavelength they explored, about 100 nm above the ion's
two-photon resonance. Each is `untested`: one calculation, with no independent test of
the ion (TC-1154).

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
