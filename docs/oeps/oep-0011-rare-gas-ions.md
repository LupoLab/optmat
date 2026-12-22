# OEP 11 — Ions of helium, neon and argon: ionisation stages, rates and optical response

| | |
|---|---|
| **OEP** | 11 |
| **Title** | Ions of helium, neon and argon: ionisation stages, rates and optical response |
| **Author** | John Travers |
| **Drafting agent** | Fable 5.2 (2026-12-18) |
| **Status** | In progress |
| **Review status** | Reviewed |
| **Reviewers** | John Travers (human); GPT-6 (AI) |
| **Type** | Feature |
| **Created** | 2026-12-18 |
| **Resolution** | Accepted 2026-12-19 by John Travers in [#60](https://github.com/LupoLab/optmat/pull/60). Q1: the multiply charged ions are named `Ne+2` to `Ne+6` and `Ar+2` to `Ar+6`, as recommended, with `N2++` and `O2++` kept. Every other question is settled in the phase section 12 names for it. |
| **Requires** | OEP 10: the complex index above the first resonance as a model of the gas registry, the form the ions' response in the harmonic band takes (phase 7 only) |
| **Supersedes** | — |
| **Superseded-by** | — |
| **Implementation** | Opus 5.5 (AI), reviewed and integrated by Fable 5.2 (AI), for John Travers. Phase 1 on `feature/oep-0011-stages`; phase 2 on `feature/oep-0011-he-plus`; phase 3 on `feature/oep-0011-ion-rates`; phase 4 on `feature/oep-0011-ladder`; phase 5 on `feature/oep-0011-ion-optics`; phase 6 on `feature/oep-0011-argon-ions`; phase 7 (He⁺) on `feature/oep-0011-harmonic-band` |
| **Manual pages** | {doc}`../ions`; {doc}`../ionisation` (*The ions' parameters*); {doc}`../propagation` |

## Part I — Proposal

### 1. Abstract

optmat gives the rate at which a neutral gas loses its first electron, and the optical
response of the neutral. A pulse that drives high harmonics beyond saturation goes
further: in the published ultraviolet-driven sources argon reaches charges up to six,
the ions emit the highest harmonics, and the ions' own refractive index and absorption
enter the phase matching. This OEP proposes that optmat supply, for helium, neon and
argon:

- **The stages.** The ionisation energies of the first six stages (two for helium), with
  the terms of the ion each stage leaves and their energies.
- **The rates.** A rate model for each stage, in the form of today's first-stage model:
  He⁺ from hydrogen's rate by the scaling of a hydrogen-like ion; Ar⁺ with the static
  correction Zhang et al. fitted to their one-electron rates of that ion, because the
  constant Tong and Lin give for it falls short of those rates by up to a factor of
  two below the barrier; Ne⁺ with Tong and Lin's constant, which nothing in hand
  tests; the higher stages from the tunnelling formula alone, compared with measured
  yields. For an ion whose rate depends on where its hole lies, the model returns the
  rate and the energy it drains from the field for each orientation.
- **The optics.** The polarizability, the cubic response and the photoabsorption of the
  ions: He⁺ exactly at every frequency; every ion with a published static
  polarizability (Ne⁺, Ar⁺, Ar²⁺, Ar³⁺ and three higher neon ions) through a band that
  two sum rules bound below the ion's first line; the cubic response from the one
  published calculation of the series. In the harmonic band a measured or calculated
  cross-section gives the absorption where it was measured or calculated; the complex
  polarizability is given only where the oscillator strength outside that interval
  has a documented completion with its uncertainty, and is refused elsewhere.

Every quantity carries a status in optmat's existing vocabulary, the reasons for it and
an uncertainty stated in the interface. The proposal sorts the evidence into three
grades: *exact* (from hydrogen by a scaling), *calibrated* (tested against a
calculation or measurement of that ion) and *uncalibrated* (a formula or one
calculation, untested).

Three findings shape what a propagation code should ask for:

- **The rate of the second stage depends on where the first stage left the hole, and
  the hole moves.** Tunnelling removes the electron along the field, so about 95 % of
  the ions are made with their hole along the field. The one electron then left along
  the field cannot leave the doubly charged ion in its ground term (Brown and van der
  Hart 2013). The hole is not stationary: under spin-orbit coupling the probability
  that a hole made along the field is still there falls from 1 to 1/9 and returns,
  with a period of 23.3 fs in Ar⁺ and 42.7 fs in Ne⁺. Rohringer and Santra (2009)
  computed this motion for neon. By this proposal's own leading-order
  estimate, which no calculation in hand validates (section 4.4), Ar⁺ ionises at 0.2 to
  0.4 of the rate of an ion with statistical sublevels when it is made, at 1.2 to 1.3
  times that rate half a period later, and at about three quarters of it on average,
  between 3.5 and 14×10¹⁴ W/cm². The interface takes the probability as a declared
  input, a constant or a function of the time since the ion was made, and reports the
  range of the rate over the hole's motion.
- **Measured yields test the rates of the higher stages and cannot calibrate them.** An
  appearance intensity known to 25 % corresponds to a factor of four in the rate of
  the second stage and to more for each later one, and the published comparisons test
  the ratios between stages, not the rates (section 4.5).
- **The published polarizabilities of the argon ions at 270 nm are a check and not an
  anchor.** They are one component of the tensor where the static values are the mean,
  and the value for Ar³⁺ lies 15 % below its static value, which no dispersion allows
  (section 4.7).

### 2. Motivation and scope

**Who needs it.** solprop's proposal for high-harmonic generation
([solprop #1032](https://github.com/LupoLab/solprop/issues/1032)) propagates a driver
through a gas that it ionises several times over, and lists the ions among what it needs
from optmat:

- the rate of each stage, for the rate equations of the charge states, and the energy
  each event takes from the field;
- the ionisation energy of each stage, for the emission of each ion;
- the polarizability of each ion at the driver, for the linear polarisation the gas
  loses as its bound electrons leave;
- the cubic response of the ions, where the Kerr effect is weighted by the charge
  states;
- the complex polarizability of the ions in the harmonic band, for the dispersion and
  absorption of the harmonics in a gas that is no longer neutral.

solprop's plasma model has one stage today
([solprop #280](https://github.com/LupoLab/solprop/issues/280)). The size of the
optical terms is set by the driver's wavelength. Beside the freed electron's
polarizability, $-e^2/m\omega^2$, that of Ar⁺ is 1.3 % at 1030 nm, 2.2 % at 800 nm and
21 % at 270 nm. What the gas loses when an argon atom becomes Ar⁺ is the difference
$\alpha(\mathrm{Ar^+})-\alpha(\mathrm{Ar})$, which is −0.8 %, −1.4 % and −13 % of the
free electron's term at the same wavelengths (section 4.7). The ions' index is a
correction in the infrared and a first-order term in the ultraviolet. The same data
serve any model of a gas driven beyond single ionisation.

**In scope.**

- Helium, neon and argon.
- Stages one to six of neon and argon and both stages of helium: energies, terms,
  rates.
- The optics of He⁺, Ne⁺ and Ar⁺ in full. For the higher ions of neon and argon, what a
  published value supports: the static polarizability of Ne²⁺, Ne³⁺, Ne⁶⁺, Ar²⁺ and
  Ar³⁺, one untested value each for Ar⁵⁺ and Ar⁶⁺, and the cubic response of all of
  them.
- Linear polarisation of the field, as the first-stage rates are.

**Out of scope.**

- **One-electron potentials for Ar²⁺ and above.** The potentials of Ne⁺ and Ar⁺ are
  curated (TC-447); potentials fitted to the ground-state energies of higher ions are
  not data optmat can check, and none is proposed.
- **Solutions of the time-dependent Schrödinger equation.** optmat supplies parameters
  and rate models; the atom's response to a field is the atomic provider's.
- **Molecules and their ions.** The dications already in the registry (`N2++`, `O2++`)
  keep what they have.
- **Krypton and xenon ions**, except what costs nothing: their second ionisation
  energies and fine structure are curated, and the tabulated cubic response covers
  krypton's ions (Q9).
- **Excited and metastable ions as species.** The terms of the residual ion enter as
  channels of a rate, not as materials with their own optics.
- **Collisional processes**: recombination, electron-impact ionisation and the
  populations of a plasma in equilibrium.
- **Circular and elliptical polarisation.**

### 3. Context

**Ions are already materials.** The registry has a kind `ion` (TC-440): `He+`, `Ne+`,
`Ar+`, `Kr+` and `Xe+` and the molecular cations; two dications, `N2++` and `O2++`,
were added later. TC-440 considered a `charge` argument on the gas and rejected it,
because every loop over a gas's datasets would need a guard. This OEP keeps that
decision.

**What is curated for the ions.**

| Quantity | Ions | Record | Use today |
|---|---|---|---|
| Second ionisation energy | He⁺, Ne⁺, Ar⁺ | `nist_asd_2026` (TC-443), `hohm_2012` (TC-118) | the ion's energy, as a parameter |
| Fine structure of the ion's ground term | Ne⁺, Ar⁺ | `nist_asd_2026` | the channels of the first stage (TC-659) |
| The other levels of the ion | Ne⁺, Ar⁺ | the NIST query files kept with `nist_asd_2026` | none: only the fine-structure level is a dataset |
| Tong and Lin's $\alpha$ | Ne⁺, Ar⁺ | `tong_2005` (TC-447) | check |
| One-electron potentials | Ne⁺, Ar⁺ | `tong_2005`, `zhang_2014` | check (`tong_2005`), reproduced (`zhang_2014`) |
| Static one-electron rates in three potentials | Ar⁺ | `zhang_2014` (TC-509) | primary |
| Structure coefficients | Ne⁺, Ar⁺ | `ammosov_1986`; for Ar⁺ also `mironov_2025` (TC-450) | reproduced (the handbook values of `ammosov_1986`), check (the others) |
| Static polarizability, calculated | He⁺, Ne⁺, Ar⁺ | `wang_2021` (TC-19) | the ion's polarizability, as a parameter |
| Static polarizability, other values that paper quotes | He⁺, Ne⁺, Ar⁺: three calculations, and for Ar⁺ a measurement, 7.2(3) a.u. | `wang_2021` | reproduced |

Nothing is curated beyond the second stage, and no ion has a rate model, a dispersion,
a cubic response or an absorption. The table of `wang_2021` that holds the three
cations also holds static values for Ne²⁺, Ne³⁺, Ne⁶⁺, Ar²⁺ and Ar³⁺, which TC-19 did
not extract.

**The rates stop at the first electron.** The manual says so
({doc}`../user-guide/ionisation-theory`: "The models give the rate of the first
ionisation"). The formula functions of
`optmat.gas.ionisation_rates` already take the charge of the ion left behind, but
`IonisationRateModel` fixes it at one, and `ionisation_rate_model` accepts only the
neutral gases. The first-stage model is built in three parts, each tested against what
isolates it (the same chapter); section 4.3 asks which parts carry over.

**Atomic hydrogen is a test of the rate** (TC-833): one-electron calculations at 400,
600, 800 and 1600 nm are curated and compared with the model. It is a material named by
reference data, with no model of its own.

**The extreme ultraviolet.** `optmat.gas.euv` builds the complex polarizability of a
noble gas above its first resonance from an oscillator distribution, lines and a
continuum, constrained by sum rules ({doc}`../euv`). OEP 10 proposes to make that a
model of the gas registry. The ions' response in the harmonic band should take the same
form; this OEP depends on that form and not on its details.

**Open issues this touches.**

- [#12](https://github.com/LupoLab/optmat/issues/12), reference rates still wanted: it
  lists hydrogen at 400 nm and 1030 nm. He⁺ in the infrared needs hydrogen at four
  times the driver's wavelength (section 8), which extends that request.
- [#16](https://github.com/LupoLab/optmat/issues/16), the remaining cations'
  polarizabilities: this OEP adds the dispersion of the rare-gas cations and leaves the
  molecular ones there.
- [#17](https://github.com/LupoLab/optmat/issues/17), the molecules in the extreme
  ultraviolet: the same construction, other species.
- [#31](https://github.com/LupoLab/optmat/issues/31), papers and data wanted: section
  5.3 adds to the list.

### 4. Theory

Formulas for the rates are in atomic units, as in the manual's chapter; the interface
is SI, with the manual's conventions ({doc}`../conventions`): the polarizability
$\alpha$ in C m²/V per particle, the hyperpolarizability $\gamma$ as Shelton and Rice's
Taylor-series $\gamma$ in atomic units ({doc}`../user-guide/nonlinear-conventions`),
vacuum wavelengths. One atomic unit of polarizability is 1.6488×10⁻⁴¹ C m²/V. The
*stage* $q$ is the removal of the $q$-th electron, X$^{(q-1)+}\to$ X$^{q+}$, and $Z=q$
is the charge the electron leaves behind.

#### 4.1 Grades

The proposal sorts each quantity by the evidence behind it. The grades are vocabulary
of this document and of the manual page. In the interface they are carried by fields
optmat's models already have, `status` with its reason, `reasons` and the uncertainty,
so that a model makes one statement of its quality and not two.

| Grade | Meaning | `status` | Uncertainty |
|---|---|---|---|
| exact | Follows from the neutral hydrogen atom by a scaling, or from an identity, with no model in between | `validated` | The stated size of what the scaling omits |
| calibrated | A model with a constant fitted to, or a value tested against, a calculation or measurement *of that ion* | `validated`, the part no comparison reaches named in `reasons`; `provisional` where that part dominates | From the comparison |
| uncalibrated | A formula, or one published calculation, with no independent test for that ion | `untested`, with the reason | A declared judgement, wide, with the reason; never a statistical interval |

| Quantity | He⁺ | Ne⁺, Ar⁺ | Higher stages |
|---|---|---|---|
| Ionisation energy and terms | exact (and spectroscopic) | spectroscopic | spectroscopic |
| Rate | scaled from hydrogen: the same model as hydrogen's, with that model's error (section 4.3); `validated` | Ar⁺: its static one-electron part fitted to one calculation of that ion in one potential, with no independent test (section 4.3). Ne⁺: the shape of that part only, with a constant that the comparison for Ar⁺ contradicts. For both, the many-electron factor, the frequency dependence and the dependence on alignment uncalibrated; `provisional` | uncalibrated; `untested` |
| Polarizability at the driver | exact | calibrated at zero frequency; the dispersion bounded, not calibrated | Ne²⁺, Ne³⁺, Ne⁶⁺, Ar²⁺, Ar³⁺: one calculation at zero frequency, the dispersion bounded. Ar⁵⁺, Ar⁶⁺: uncalibrated. Ne⁴⁺, Ne⁵⁺, Ar⁴⁺: no value (section 4.7) |
| Cubic response | exact at zero frequency | uncalibrated | uncalibrated |
| Photoabsorption | exact | Ne⁺ measured from 40 to 71 eV; Ar⁺ calculated | none until a calculation for each ion is curated |
| Complex polarizability in the harmonic band | exact | none until the strength outside the measured or calculated interval has a documented completion (section 4.9) | none |

*Spectroscopic* means a measured or critically evaluated level, with the uncertainty of
its record. *Scaled from hydrogen* is not *exact*: the rate of He⁺ is identically
optmat's rate model of hydrogen, and that model has an error against hydrogen's exact
calculations.

#### 4.2 The hydrogen-like ion

For one electron bound to a nucleus of charge $Z$ in a field $F(t)$ along $z$, in
atomic units,

$$i\,\partial_t\psi=\Big[\tfrac12p^2-\frac{Z}{r}+F(t)\,z\Big]\psi .$$

With $\mathbf r=\boldsymbol\rho/Z$ and $t=\tau/Z^2$ this is the equation of hydrogen,

$$i\,\partial_\tau\psi=\Big[\tfrac12p_\rho^2-\frac{1}{\rho}
+\frac{F(\tau/Z^2)}{Z^3}\,\rho_z\Big]\psi .$$

Lengths scale as $1/Z$, times as $1/Z^2$, energies and frequencies as $Z^2$ and
fields as $Z^3$. An ion in a field of strength $F$ and frequency $\omega$ is hydrogen
in a field $F/Z^3$ at $\omega/Z^2$. Every quantity of the ion follows from the
corresponding one of hydrogen by its dimensions:

$$w_Z(F,\omega)=Z^2\,w_\mathrm H\!\Big(\frac{F}{Z^3},\frac{\omega}{Z^2}\Big),\tag{1}$$

$$\alpha_Z(\omega)=\frac{1}{Z^4}\,\alpha_\mathrm H\!\Big(\frac{\omega}{Z^2}\Big),
\qquad
\gamma_Z(\omega_1,\omega_2,\omega_3)=\frac{1}{Z^{10}}\,
\gamma_\mathrm H\!\Big(\frac{\omega_1}{Z^2},\frac{\omega_2}{Z^2},
\frac{\omega_3}{Z^2}\Big),\tag{2}$$

$$E_n^{(Z)}=Z^2E_n^\mathrm H,\quad f_n^{(Z)}=f_n^\mathrm H,\qquad
g_Z(E)=\frac{1}{Z^2}\,g_\mathrm H\!\Big(\frac{E}{Z^2}\Big),\qquad
\sigma_Z(\omega)=\frac{1}{Z^2}\,\sigma_\mathrm H\!\Big(\frac{\omega}{Z^2}\Big).\tag{3}$$

(1) holds for the instantaneous rate and for the cycle average; the yield of a pulse is
that of hydrogen in the scaled pulse, which lasts $Z^2$ times as long and has the same
number of cycles. The powers in (2)
follow from the energy of the atom in a static field, $E=E_0-\tfrac12\alpha
F^2-\tfrac1{24}\gamma F^4$, which scales as $Z^2$ with $F$ as $Z^3$. In (3) $f_n$ are
the oscillator strengths of the lines, $g=df/dE$ the continuum's, and $\sigma$ the
photoionisation cross-section, an area.

For He⁺, $Z=2$: the ion at a wavelength $\lambda$ and an intensity $I$ is hydrogen at
$4\lambda$ and $I/64$, with a rate four times hydrogen's.

**Hydrogen's oscillator distribution** is known in closed form. From the ground state,
with $E_n=\tfrac12(1-1/n^2)$ and, in the continuum, $E=\tfrac12(1+k^2)$,

$$f_n=\frac{2^8\,n^5\,(n-1)^{2n-4}}{3\,(n+1)^{2n+4}},\qquad
g_\mathrm H(E)=\frac{2^8}{3}\,
\frac{\exp\!\big[-(4/k)\arctan k\big]}{(1+k^2)^4\,\big(1-e^{-2\pi/k}\big)},\tag{4}$$

and the polarizability is that of `optmat.gas.euv`,

$$\alpha_\mathrm H(\omega)=\sum_n\frac{f_n}{E_n^2-\omega^2}
+\mathrm P\!\!\int\frac{g_\mathrm H(E)}{E^2-\omega^2}\,dE
+\frac{i\pi}{2\omega}\,g_\mathrm H(\omega).\tag{5}$$

(4) was checked here by its sums, evaluated numerically: the lines hold 0.5650 of the
oscillator strength and the continuum 0.4350, total 1.0000; $S(-2)=\sum f/E^2=4.5000$,
the static polarizability 9/2; $S(-4)=26.5833$, which is 319/12; and the
cross-section at threshold is 6.304 Mb with the manual's conversion. The formulas are
textbook results and their source record is to be made (section 5.3); the checks do not
depend on it.

For He⁺ this gives a static polarizability of 9/32 = 0.28125 a.u., lines at
$4E_n^\mathrm H$ (the first at 40.8 eV), a threshold at 54.4 eV with 1.576 Mb, and
0.28424 a.u. at 270 nm. The static cubic response of hydrogen is 10665/8 a.u. exactly
(on record in the notes of `boyle_1966`), so that of He⁺ is 10665/8192 = 1.3019 a.u.

**What the scaling omits.**

- *The nuclear mass.* With the reduced mass, lengths grow by $1+m_e/M$ and energies
  fall by the same factor: for ⁴He⁺ the polarizability is larger by 4.1×10⁻⁴ and the
  ionisation energy is 54.4153 eV, against the tabulated 54.41776 eV.
- *Relativity.* Its corrections are of order $(Z\alpha_\mathrm{fs})^2=2.1\times10^{-4}$.
  The value Wang et al. quote from another calculation, 0.28119, lies 2.1×10⁻⁴ below
  9/32.

Both are far below any other uncertainty in this proposal. The model of the
polarizability applies the reduced mass and states the relativistic term as its
uncertainty. The rate model takes the tabulated ionisation energy, with which its rate
differs from the scaled rate of hydrogen by 0.25 % at 0.3 a.u., by more below and by
less above.

#### 4.3 The tunnelling rate of an ion

The manual's rate for the first stage is

$$W(F,\omega)=N_\mathrm{eff}\sum_cp_c\,w_c(F,\omega)\,S_c(F),\qquad
w=Q\,w^\mathrm{sr},$$

with, for an electron bound by $I_p$ to an ion of charge $Z$,

$$\kappa=\sqrt{2I_p},\qquad n^*=\frac{Z}{\kappa},\qquad F_0=\kappa^3,\qquad
\gamma_\mathrm K=\frac{\omega\kappa}{F},\qquad F_b=\frac{I_p^2}{4Z}.$$

In the static limit one electron in the sublevel $m$ of an orbital $l$ ionises at

$$w_m(F;I_p)=I_p\,|C_{\kappa l}|^2\,f(l,m)\,
\Big(\frac{2F_0}{F}\Big)^{2n^*-|m|-1}e^{-2F_0/3F},\qquad
f(l,m)=\frac{(2l+1)\,(l+|m|)!}{2^{|m|}\,|m|!\,(l-|m|)!},\tag{6}$$

and the barrier-suppression factor is Tong and Lin's,
$S=\exp[-\alpha\,(Z^2/I_p)\,(F/\kappa^3)]$. Nothing in these expressions assumes
$Z=1$: the charge enters through $n^*$, $F_b$ and $S$. For Ar⁺ ($I_p$ = 27.62967 eV)
$\kappa=1.425$, $n^*=1.403$, $F_0=2.894$ and $F_b=0.1289$ a.u., which is 5.8×10¹⁴
W/cm². For a p orbital $f(1,0)=f(1,1)=3$, so an electron with $|m|=1$ ionises more
slowly than one with $m=0$ by the factor $F/2F_0$: 0.017 at 0.1 a.u. for Ar⁺.

**The model is covariant under the scaling of section 4.2.** $n^*$, $\gamma_\mathrm K$,
$F/F_0$, $\omega/I_p$ and the argument of $S$ are all unchanged by it. The model for
He⁺ with $Z=2$, $I_p$ four times hydrogen's, the structure coefficient of the scaled
orbital and hydrogen's $\alpha=6.0$ is therefore hydrogen's model in (1), identically,
and He⁺ needs no constant of its own. The scaled orbital has hydrogen's
$|C_{\kappa l}|^2=4$. As the `structure_coefficient` of the rate model, which is Tong
et al.'s $C_l$ and absorbs $\kappa^{n^*+1/2}$, that is $2Z^{3/2}=5.657$ where hydrogen
has 2.

He⁺ also inherits that model's error. Against one-electron calculations of hydrogen
the model is 0.92 to 1.03 of the reference below $\gamma_\mathrm K=1$; 0.76 to 0.95
between 1 and 2, with 1.4 at 400 nm; and 0.37 to 0.83 above 2, where the frequency
constant $c=5.25$, fitted to argon, overcorrects hydrogen (TC-833). Those are the
ratios for He⁺ at a quarter of each wavelength.

**What Tong and Lin's constants were fitted to.** They computed static rates of one
electron in a model potential by complex scaling, and chose $\alpha$ so that the
tunnelling rate times $S$ follows them from the tunnelling regime to above the barrier.
Their Table 2 gives $\alpha=8.0$ for Ne⁺ and for Ar⁺, beside 9.0 for neutral neon and
argon, 7.0 for helium and 6.0 for hydrogen. For other species they suggest 6 for an s
electron and 9 for higher partial waves, with which the rates of the cases they
examined agree "within 50%"; those cases bind by 0.15 to 1.5 a.u. The constants are
therefore statements about one electron in a model potential in a static field.

**The structure coefficient.** Tong and Lin's $\alpha$ multiplies a tunnelling rate
whose coefficient came from their own potential, and no curated record prints that
coefficient for an ion: `tong_2002` tabulates the neutrals, and `zhang_2014` does not
print it for Ar⁺. The candidates in hand, as $C$ in the normalisation of Ammosov,
Delone and Krainov, are:

| | Handbook value (`ammosov_1986`) | Their Eq. (11) | Hartree's formula, $l^*=n^*-1$ | Hartree's formula, $l=1$ | Computed here in Tong and Lin's potential |
|---|---|---|---|---|---|
| Ne⁺ | 1.37 ± 0.08 | 2.22 | 1.91 | 0.55 | 1.29 |
| Ar⁺ | 1.73 ± 0.15 | 2.25 | 1.72 | 0.87 | 1.82 |

Hartree's formula is optmat's `hartree_coefficient_squared`; the rate goes as $C^2$.
The last column is a calculation made for this proposal and not yet a record: the
valence p orbital of the curated potential, integrated from both ends, normalised, and
matched to the Coulomb function beyond 35 bohr. The same script gives hydrogen's 2p
coefficient, $2/\sqrt3$, to 3×10⁻⁹, and the orbital energies 27.649 eV for Ar⁺ and
40.959 eV for Ne⁺, beside the tabulated 27.630 and 40.963 eV. For Ar⁺ it agrees with the
handbook value and with Hartree's formula with $l^*=n^*-1$ within the handbook's
uncertainty. For Ne⁺ it agrees with the handbook value, and Hartree's formula with
$l^*=n^*-1$ is a factor 2.2 above it in the rate. The other reading of the formula,
with the true $l$, is lower by 4.4 (Ar⁺) and 5.5 (Ne⁺) in the rate than the computed
value.

Two cautions go with the computed column. First, a coefficient taken from the far
asymptote is not the number Tong et al. print. For the neutrals in the potentials of
the same paper the script gives $C_l=2.27$ for argon and 1.77 for neon, where
`tong_2002` prints 2.44 and 2.10, a difference of 15 % and 40 % in the rate. Theirs
come from the orbitals of a density-functional calculation and not from these
parametrised potentials, and the record does not say at what radii they were taken.
Second, a fifth number exists for Ar⁺: with a constant
$C_l=3.75$ in Tong and Lin's normalisation, Zhang et al.'s fitted formula follows
their tabulated rates within 0.90 to 1.05 from 0.95 to 3.1 times the
barrier-suppression field (TC-509), which is 1.91 in the normalisation of the table,
by the conversion the rate code uses, $|C_{\kappa l}|^2=C_l^2/\kappa^{2n^*+1}$. The
proposal is:

- the coefficient of Ne⁺ and of Ar⁺ is the one computed in the curated potential of
  each, by a script kept with the data, with the radius of the match and the
  difference from the handbook value in its record (phase 3). The values above are
  that calculation made once, to be repeated and reviewed there;
- the coefficient of every higher stage, which has no curated potential, is Hartree's
  formula with $l^*=n^*-1$, the choice the function documents. The factor 2.2 found
  for Ne⁺ is the measure in hand of what that formula can miss, and enters the
  uncertainty factor of those stages (Q5);
- each stage record states its coefficient with its formula or script and its
  normalisation.

**The direct comparison for Ar⁺.** Zhang et al. tabulate the static rate of one
electron of Ar⁺ in Tong and Lin's potential, by complex scaling, at fifteen fields
from 0.58 to 3.07 times $F_b$ (their Table X; the record `zhang_2014` holds it as
half-rates, and the rate is twice the tabulated number). The quantity compared is the
rate of one p electron with $m=0$ at the ground-term energy, $w_0(F;I_p)\,S(F)$ of
(6), with no count of electrons, no channel weights and no alignment. With optmat's
own functions, as the ratio of the model to the table:

| Coefficient | Tong and Lin's $S$, $\alpha=8$, to its limit of $2F_b$ | Zhang et al.'s fitted factor, all fifteen fields |
|---|---|---|
| Hartree's formula, 1.720 | 0.58 at 0.58 $F_b$, 0.51 at 0.95 $F_b$, then 0.55 rising to 0.76 | 1.23 at 0.58 $F_b$, then 0.73 to 0.85 |
| Computed in the potential, 1.824 | 0.65, 0.57, then 0.62 rising to 0.86 | 1.39, then 0.82 to 0.95 |
| Implied by the fit, 1.911 | 0.72, 0.63, then 0.68 rising to 0.94 | 1.52, then 0.90 to 1.05 |

Three things follow.

1. **Tong and Lin's constant does not reproduce these rates below the barrier.** With
   either coefficient this proposal can justify, the rate is 0.51 to 0.65 of the
   table at the two fields below $F_b$, and it stays outside a factor 1.5 up to
   1.2 to 1.4 times $F_b$. The fields at which the second stage of argon matters,
   0.10 to 0.20 a.u., are 0.8 to 1.6 times $F_b$.
2. **The coefficient does not explain it.** The coefficient that would make
   $\alpha=8$ exact is 2.26 and 2.41 at the two fields below the barrier and 1.92 to
   2.0 above $2F_b$: it is not one number. At a fixed coefficient the table asks for
   $\alpha$ near 3 to 5 below the barrier and 7.5 above it. Why Tong and Lin's fit
   gives 8 is not known here. Their own rates of Ar⁺ are a figure that is not
   digitised, so whether the two calculations agree is not known either (section 5.3).
3. **Zhang et al.'s factor follows the table, because it was fitted to it.** It is
   within a factor 1.4 at every field with the computed coefficient. It is high at
   the lowest field: its polynomial is held at one below about 0.55 $F_b$, where the
   bare tunnelling formula is already 1.5 above the table. That agreement is a
   reproduction of a fit and not a test of it.

The proposal for the static part is therefore:

- *Ar⁺:* Zhang et al.'s fitted factor (their Table XI, with the sign TC-509
  corrects), with the coefficient computed in the potential. Tong and Lin's
  $\alpha=8$ for Ar⁺ stays a `check` dataset, with the ratios above in its record as
  a contradiction between two sources. The factor was fitted from 0.5 to 4.5 times
  $F_b$, of which the table covers 0.58 to 3.07. Below about 0.55 $F_b$ the factor is
  one and the rate is the tunnelling formula's, which is 1.5 above the table at its
  lowest field; `reasons` say so.
- *Ne⁺:* Tong and Lin's $\alpha=8$, the only constant in hand, with the coefficient
  computed in the potential. No static rate of Ne⁺ is curated, so nothing tests it,
  and the same construction is low by up to a factor of two for Ar⁺. That factor
  enters the uncertainty factor of Ne⁺ (Q5) until a static calculation of Ne⁺ in its
  potential exists (V18).
- *What decides.* V6 is the gate, and Q16 records the choice. A static correction
  that fails V6 is not the default of its ion. It is kept by name, `untested`, with
  the measured ratios in its `reasons`.

**The calibration policy of the first stage, and how far it extends.**

| Part of the model | Tested, for the neutrals, against | For Ne⁺ and Ar⁺ | For the higher stages |
|---|---|---|---|
| The static rate and $S$ | Exact one-electron static rates | Ar⁺: fitted to Zhang et al.'s static rates in Tong and Lin's potential and so not tested by them; the spread of their three potentials, 0.76 to 1.10 of that one, is the uncertainty of the potential; Tong and Lin's $\alpha=8$ contradicted by the same rates below the barrier. Ne⁺: $\alpha=8$ only; no static rate of Ne⁺ is curated | Nothing. $\alpha=9$, outside the fitted range for the later stages |
| The frequency dependence, $c=5.25$ in $Q$ | One-electron time-dependent calculations of argon | Nothing in hand. The form is covariant and $c$ is a pure number, so it is carried over; a calculation of Ar⁺ in its curated potential would test it | Nothing |
| The many-electron factor $N_\mathrm{eff}$ | All-electron calculations and measured yields | Nothing isolates it. Published many-electron calculations of Ar⁺ give harmonic spectra and one ratio of ionisation yields (section 4.4), not rates | Measured yields, which test the ratios between stages only (section 4.5) |

The policy does not extend intact in any row. For the neutrals the static part is
tested against a calculation other than the one its constant was fitted to. For Ar⁺
the one calculation in hand is the one the factor was fitted to, so the static part
is *fitted* and has no independent test until V18's calculation exists. That is the
grade of section 4.1, and it is one step above Ne⁺, whose constant nothing in hand
supports.

**The range in frequency.** Today's model warns below 350 nm for every gas. The limit
was set on argon, where it is $\omega/I_p=0.225$, and its reason is a statement about
the number of photons an ionisation takes: at 140 nm the rate of argon is an order of
magnitude above a time-dependent calculation (TC-653). For an ion the limit is
therefore $\omega/I_p\le0.225$ (Q15): 101 nm for He⁺, 135 nm for Ne⁺ and 199 nm for
Ar⁺, and the corresponding wavelength for each later stage once its energy is curated.
The hydrogen comparisons reach $\omega/I_p=0.228$, so for He⁺ the whole range has a
reference. The neutrals keep their 350 nm. A driver at 270 nm is thus inside the range
of every ion's rate and outside that of the first stage of neutral argon, which the
ladder returns with today's warning.

**The many-electron factor.** For neutral neon and argon $N_\mathrm{eff}$ is 1.0, where
two electrons lie along the field: the value set from the all-electron references is
half the number of $m=0$ electrons. It is not half for every gas: the curated values
are 1.47 for helium's two electrons, 1.35 for krypton and 1.5 for xenon. Whether the
half belongs to the closed shells of neon and argon or to tunnelling from a p shell in
general is not known. For an ion, (7) of section 4.4 counts every electron with its own
sublevel and term; Q4 asks by what factor $\eta$ that sum is multiplied.

#### 4.4 The state the first stage leaves, and the terms of the next ion

**The ion is made aligned.** By (6) tunnelling from the closed shell removes an $m=0$
electron in preference, so the hole of Ne⁺ or Ar⁺ is mostly along the field: the ion is
mostly in the sublevel $M_L=0$ of its ²P term and not in a statistical mixture of the
three. The share is not one. The first stage removes an electron with $|m|=1$ with the
relative probability $4w_1/2w_0=F/F_0$, with the neutral's $F_0$, so the share of the
ions made with their hole along the field is

$$a=\frac{1}{1+F/F_0},$$

which is 0.96 to 0.94 for argon between 0.05 a.u. and its barrier-suppression field,
0.084 a.u., and 0.95 to 0.93 for neon between 0.10 and 0.157 a.u. Santra et al. quote
95 % for krypton from an earlier non-relativistic calculation. (6) holds in the
tunnelling regime. With an ultraviolet driver the neutral ionises by a few photons and
(6) does not give the share. Santra et al. report for krypton at 800 nm a ten-photon
cross-section ten times larger for $m_l=0$ than for $|m_l|=1$; no value for a
few-photon ionisation in the ultraviolet is in hand (Q14). Brown and van der Hart
(2012) take $M=0$ as the initial state of their calculation of Ar⁺ for the same
reason, and note that spin-orbit coupling, which they leave out, would populate
$M=1$.

**The terms the second electron can leave.** Take the ion with its hole in $m_h$, in LS
coupling and one configuration. Removing a second electron leaves two holes, and their
state is a superposition of the terms ³P, ¹D and ¹S of the $p^4$ ion, fixed by angular
momentum alone:

| Hole of the ion | Electron removed | Number | ³P | ¹D | ¹S |
|---|---|---|---|---|---|
| $m_h=0$ | $m=0$ | 1 | 0 | 2/3 | 1/3 |
| $m_h=0$ | $\lvert m\rvert=1$ | 4 | 3/4 | 1/4 | 0 |
| $\lvert m_h\rvert=1$ | $m=0$ | 2 | 3/4 | 1/4 | 0 |
| $\lvert m_h\rvert=1$ | $m=m_h$ | 1 | 0 | 1 | 0 |
| $\lvert m_h\rvert=1$ | $m=-m_h$ | 2 | 3/4 | 1/12 | 1/6 |

The first row is the point. Two holes in the same orbital are a spin singlet with an
even $L$, and $\langle1\,0\,1\,0|L\,0\rangle^2$ is 2/3 for $L=2$, 1/3 for $L=0$ and
zero for $L=1$. The one remaining electron along the field cannot leave the ion in
its ground term. Brown and van der Hart (2013) state this for Ar⁺: with $M=0$ the
emission of the $m=0$ electron leaves four electrons that couple to singlet spin only,
so the ³P threshold is open to that electron only for $M=1$. The rest of the table and
the rate below were derived for this proposal. Each sublevel's rows sum, over its five
electrons, to the statistical shares of the terms, 3/5, 1/3 and 1/15, as rotational
invariance requires; this was checked.

**The rate.** Let $P_0$ be the probability that the hole is in $m_h=0$, and $I_P$,
$I_D$, $I_S$ the ionisation energies to the three terms. Then

$$\begin{aligned}
W_2={}&P_0\Big[\tfrac23w_0(I_D)+\tfrac13w_0(I_S)+3\,w_1(I_P)+w_1(I_D)\Big]\\
&+(1-P_0)\Big[\tfrac32w_0(I_P)+\tfrac12w_0(I_D)+\tfrac32w_1(I_P)
+\tfrac76w_1(I_D)+\tfrac13w_1(I_S)\Big].
\end{aligned}\tag{7}$$

$W_2$ is linear in $P_0$. The spin of the hole does not enter, because the field does
not act on it, so (7) holds for a hole that is entangled with its spin, as the next
paragraph makes it. The factor $\eta$ of Q4 multiplies the whole.

**The energy drain, and the order of the operations.** Write the two brackets of (7)
as $W_\parallel$, the rate of an ion with its hole along the field, and $W_\perp$,
that of an ion with its hole across it. Each is a sum over channels, and each channel
leaves a term with its own ionisation energy, so each orientation also has an energy
drain, $L_\parallel=\sum_cI_c\Gamma_c$ over the channels of the first bracket and
$L_\perp$ over those of the second. For a population with the probability $P_0$,

$$W_2=P_0\,W_\parallel+(1-P_0)\,W_\perp,\qquad
L_2=P_0\,L_\parallel+(1-P_0)\,L_\perp,\tag{10}$$

and the energy of an event is $L_2/W_2$ where $W_2$ is not zero. Three points fix what
(10) means.

- *The two rates do not determine the drain.* The channels of the two orientations
  leave different terms. By the estimate below, at 0.100 a.u. an event of the ion
  with its hole along the field takes 1.25 eV more than the ground-term energy, and
  one of the ion with its hole across it 0.09 eV more. The model therefore returns
  $L$ beside $W$ for each orientation.
- *$W$ and $L$ are mixed separately, and the ratio is formed last.* For the averaged
  ion at that field (10) gives 0.22 eV above the ground term. Mixing the two energies
  of an event with the weights $P_0$ and $1-P_0$ would give 0.72 eV, because nine in
  ten of the events are of ions with their hole across the field, which ionise ten
  times faster.
- *Each orientation is normalised before the two are mixed.* Ions with the hole along
  the field and ions with it across are different initial states, and a population
  of both ionises at the sum of what each does. So every rate of a mixture is the
  same mixture of the rates of the two orientations, at any frequency. The
  frequency dependence and the factor that turns a cycle-averaged rate into an
  instantaneous one (TC-828) are ratios of sums over channels, and are applied to
  each orientation before the mixing. The other order, mixing the channel weights
  at a given $P_0$ and normalising the sum, does not give the mixture. Take two
  orientations with the same static rate, proportional to $F^4$ and with the cycle
  factor 3/8, whose rates with the frequency go as $F^2$ and $F^4$, with the cycle
  factors 1/2 and 3/8. Their instantaneous rates at the peak are 3/4 and 1 of a
  common unit, and an equal mixture ionises at 7/8. Normalising the mixed sum gives
  $(3/8)/(7/16)=6/7$. Today's class normalises the sum over its channels, which is
  harmless for the two fine-structure channels of a neutral and wrong for a mixture
  of orientations. (10) is exact for the static rate in either order, which is why a
  test in a static field cannot tell the two apart (V21).

**The hole moves.** A hole along the field is not a stationary state of the ion. In the
levels of the ²P term it is

$$|m_l=0,\,m_s=\tfrac12\rangle=\sqrt{2/3}\;|{}^2P_{3/2},\tfrac12\rangle
-\sqrt{1/3}\;|{}^2P_{1/2},\tfrac12\rangle ,$$

and the two levels differ in energy by the spin-orbit splitting $\Delta$. A time $\tau$
later the hole is still along the field with probability
$5/9+(4/9)\cos\Delta\tau$, and a hole made across the field is found along it with
probability $(2/9)(1-\cos\Delta\tau)$, averaged over its two spin orientations. For
ions made a time $\tau$ earlier, a share $a$ of them with the hole along the field,

$$P_0(\tau)=\frac13+\frac{3a-1}{9}\,\big(1+2g\cos\Delta\tau\big),\qquad g=1.\tag{9}$$

The factor $g$ is written in for what follows: it is 1 when the two levels are
populated in phase and 0 when they are not. (9) follows from the Clebsch-Gordan
coefficients, and was checked here against the evolution of the six states of the hole
under $\mathbf l\cdot\mathbf s$, to rounding. The period $2\pi/\Delta$ is 23.3 fs in
Ar⁺ and 42.7 fs in Ne⁺, from the curated splittings, 1431.58 and 780.42 cm⁻¹.

For $a=1$ the probability runs from 1 when the ion is made to **1/9** half a period
later (11.7 fs in Ar⁺, 21.4 fs in Ne⁺), below the statistical 1/3: the hole is then
mostly across the field. Four values of $P_0$ have a meaning:

| | $P_0$ | $a=1$ | $a=0.95$ |
|---|---|---|---|
| as made, $\tau=0$ | $a$ | 1 | 0.95 |
| averaged over a period, or $g=0$ | $(2+3a)/9$ | 5/9 | 0.539 |
| statistical: no memory of the first stage | 1/3 | 1/3 | 1/3 |
| half a period after it is made | $(4-3a)/9$ | 1/9 | 0.128 |

The statistical value is a reference and not an extreme of the motion.

This motion is in the literature. Rohringer and Santra computed the density matrix of
an ion made by a strong field and the motion of its hole. For neon, with the period
given here, the hole goes from prolate to oblate and returns to nearly a pure $2p_z$
hole, the two levels being "populated in phase" because the ionisation is over before
the spin-orbit motion has gone far. For xenon, whose period is 3.2 fs, the coherence
is suppressed. Santra et al. had found for krypton that the ion's density matrix is
nearly diagonal in the two levels ($g\approx0$), and that non-relativistic models of
the ionisation greatly overestimate the alignment of the ion. Neither
paper treats argon. Its period is nine optical cycles at 800 nm and twenty-six at
270 nm, so a half-cycle burst of ionisation is short beside it, as for neon; $g=1$ for
the ions of one burst is this proposal's assumption for argon, and no calculation in
hand tests it (Q14).

The first stage of optmat already resolves the two levels: its channels ²P₃/₂ and
²P₁/₂ carry the weights 2/3 and 1/3 (TC-659), the squares of the two amplitudes above.
The rate model gives the populations of the levels. (9) adds the phase between them,
which a rate does not have.

**An estimate for Ar⁺.** Take the terms of Ar²⁺ at 1.73 and 4.12 eV above its ground
level (the literature values in Hassouneh et al.'s Table I), $a=0.95$, and (7) with
the static rate (6) times $S$ with $\alpha=8$, the coefficient $C_{\kappa l}$ equal for
all channels and $\eta$ left out. In units of the rate of one $m=0$ electron to the
ground term:

| Field (a.u.) | Intensity (W/cm²) | as made | averaged | statistical | half a period later |
|---|---|---|---|---|---|
| 0.100 | 3.5×10¹⁴ | 0.24 | 0.83 | 1.13 | 1.43 |
| 0.129 ($F_b$) | 5.8×10¹⁴ | 0.33 | 0.91 | 1.20 | 1.49 |
| 0.200 | 1.4×10¹⁵ | 0.58 | 1.12 | 1.39 | 1.66 |
| *over the statistical* | | 0.21 to 0.42 | 0.74 to 0.81 | 1 | 1.26 to 1.19 |

Five things follow, if the estimate holds.

1. An ion with statistical sublevels ionises 2.4 to 4.7 times faster than the ion as
   it is made.
2. Half a period later the ion ionises faster than the statistical one. Over the
   motion of the hole the rate changes by a factor of 2.9 to 5.9.
3. Averaged over the motion the rate is about three quarters of the statistical one.
4. Whatever $P_0$, the energy an event takes from the field is that of the term it
   leaves, not that of the ground term: 0.9 to 1.4 eV more for the ion as made, 0.2 to
   0.6 eV more for the averaged one.
5. The ion as made leaves the next ion mostly in its singlet terms: the share of ³P is
   0.52 to 0.30 over these fields, against 0.88 to 0.69 for the averaged ion (section
   4.5).

**What the estimate rests on.** The table of terms is algebra, and (9) is the free
motion of the hole. The numbers are this proposal's own estimate, made with a
leading-order static rate. They move with choices:

- *The factor $S$.* Without it the first column is 0.22, 0.30 and 0.46, and its ratio
  to the statistical column 0.20 to 0.36. With Zhang et al.'s factor, which section
  4.3 proposes for Ar⁺, in place of Tong and Lin's, no entry of the table moves by
  more than 0.01: the factor is nearly common to the channels and cancels in the
  ratios.
- *What is held equal between channels.* Equal $C_{\kappa l}$ is used. Equal $C_l$ in
  Tong and Lin's normalisation, which today's code holds between the two
  fine-structure channels, lowers the ¹D channels by 8 % and the ¹S channels by 17 %.
- *The share $a$.* With $a=1$ the first column is 0.17, 0.26 and 0.52.
- *The term energies.* Brown and van der Hart's Table I gives 1.67 and 4.06 eV, with
  which the first column is 3 % higher. The levels are to be taken from NIST at
  curation.
- *The coherence.* With $g=0$ the rate is the averaged column at every time.
- *What is left out:* any dependence of the structure coefficient on the term; the
  coupling of the channels by the field; and the shift of the ion's sublevels by the
  field. The field separates $M_L=0$ from $\pm1$ by $\tfrac32\alpha_tF^2$, with
  $\alpha_t$ the tensor polarizability of the ion (section 4.7), which is not in hand.
  For a tensor part of 0.3 a.u. that is 0.12 eV at 0.1 a.u. and 0.49 eV at 0.2 a.u.,
  beside a spin-orbit splitting of 0.18 eV. While the field is that strong the hole
  may not move as (9) says.

**What the many-electron calculations say.**

- Brown and van der Hart (2013), at 390 nm and 4×10¹⁴ W/cm², find the ionisation
  yield of Ar⁺ four times greater for $M=1$ than for $M=0$, and quote five from a
  tunnelling formula. (7) gives 8.6 for the ratio of the rates of the two sublevels at
  that intensity (9.6 without $S$). At 390 nm $\gamma_\mathrm K=1.6$ for Ar⁺, outside
  the tunnelling regime, and a yield over a pulse is not a rate at its peak. Still,
  the one published number is half the estimate's. With a ratio of four the ion as
  made would ionise at 0.38 of the statistical rate where the estimate gives 0.23, and
  the averaged ion at 0.79 where the estimate gives 0.74.
- Hassouneh et al., at 800 nm and the same intensity, find the harmonic yield a
  hundred times greater for $M_L=1$, and attribute it to the ionisation probability.
  They recall factors of four for Ar⁺ and 26 for Ne⁺ in the harmonic yield at shorter
  wavelengths. A harmonic yield is not a rate, and no ratio of rates is derived from
  these here.
- Brown and van der Hart (2012) find that the first excited threshold, ¹D, dominates
  the harmonics of the $M=0$ ion, as the first row of the table says, and also that
  the lowest threshold must be kept because it shapes the structure leading to the
  others: the channels interfere, which (7) leaves out.

**The validator** is a many-electron calculation of the ionisation of Ar⁺ by sublevel
in the tunnelling regime. The R-matrix calculations at 800 nm of Hassouneh et al.
would serve if their deposited data include the ionisation yields; otherwise the
yields are to be requested (section 5.3). Until one is in hand the dependence on
alignment is graded uncalibrated, the model says so in `reasons`, and the default is
the averaged value, which is the least sensitive to the estimate (Q3, V10).

**What a consumer should use.**

- *Ions made over a time longer than the spin-orbit period* (23 fs for Ar⁺, 43 fs for
  Ne⁺): the averaged value, $(2+3a)/9$. This is the default.
- *A shorter pulse, while few ions have been ionised again.* No constant applies:
  $P_0$ falls from $a$ by 0.1 within 2.6 fs in Ar⁺ and 4.8 fs in Ne⁺. The consumer
  supplies $P_0$ at each time from (9) and its own record of when the ions were made.
  With $b(t')$ the rate at which they are made,

  $$P_0(t)=\frac13+\frac{3a-1}{9}\Big[1+2\,\mathrm{Re}\,
  \frac{c(t)}{\int^tb\,dt'}\Big],\qquad \dot c=i\Delta\,c+b,$$

  which is one complex number at each point beside the populations. This is an
  average over every ion that was made. The rate of the second stage acts on the ions
  that remain, and those with the hole across the field are removed faster, so the
  average is biased once an appreciable share has been ionised again.
- *Any pulse, with the ions that remain.* Let $\rho$ be the density matrix of the hole
  over its six states $|m_l,m_s\rangle$, with its trace equal to the population of
  the ion per original atom. With $H_\mathrm{so}$ the spin-orbit coupling, which
  separates the two levels by $\Delta$, $\Pi_\parallel$ and $\Pi_\perp$ the projectors on $m_l=0$ and on
  $|m_l|=1$, and the instantaneous rates of (10),

  $$\dot\rho=-i\,[H_\mathrm{so},\rho]-\tfrac12\{\Gamma,\rho\}+b(t)\,\rho_\mathrm{made},
  \qquad \Gamma=W_\parallel\Pi_\parallel+W_\perp\Pi_\perp,\qquad
  \rho_\mathrm{made}=\tfrac a2\,\Pi_\parallel+\tfrac{1-a}{4}\,\Pi_\perp.\tag{11}$$

  The next ion is made at the rate $\mathrm{Tr}(\Gamma\rho)$, and the energy drained
  is $L_\parallel\mathrm{Tr}(\Pi_\parallel\rho)+L_\perp\mathrm{Tr}(\Pi_\perp\rho)$.
  The rate is diagonal in $m_l$ because, for the same outgoing electron, the two
  components of a superposed hole leave the next ion with different $M_L$, so they
  do not interfere. By the symmetry about the field and between the two
  spin directions, $\rho$ has five independent real numbers: a 2×2 block for
  $m_j=\pm\tfrac12$ and the population of $m_j=\pm\tfrac32$. They replace the
  population of the ion and the complex number $c$. (11) was derived for this
  proposal. With $\Gamma=0$ it reproduces (9), which was checked numerically. It
  keeps the assumptions of (7) and of $g=1$, and adds none.
- *How far the average over the ions made can be trusted.* The two were compared for
  bursts 2 % of the spin-orbit period long, with the rates of the 0.100 a.u. row
  above (a calculation made for this proposal, not a record). Let $f_2$ be the share
  of the ions that have been ionised again.
  - Ions made in one burst and ionised again in a burst half a period later: the
    average over the ions made gives the doubly ionised share 0.4 % high at
    $f_2=0.07$, 2 % high at 0.34 and 6 % high at 0.72. The constant averaged value
    gives 0.60 to 0.79 of the exact share there, and the as-made value 0.17 to 0.30.
  - Ions made and ionised again in each of two bursts half a period apart: 1.4 % high
    at $f_2=0.04$, 2.8 % at 0.08, 8 % at 0.20, 23 % at 0.43 and 38 % at 0.59.

  The error has one sign, and in these cases it is at most two thirds of $f_2$. The
  consumer knows $f_2$ at each point from its populations. The proposed
  limit is $f_2\le0.1$ (Q17): below it the average over the ions made is within 4 %
  in the cases computed, far inside the uncertainty of the rate. Above it the
  consumer uses (11), or reports its result as a sensitivity to the alignment and
  not as a bound.
- *Three ranges, which mean different things.* Since $W_2$ is linear in $P_0$:
  - the rate lies between $W_\parallel$ and $W_\perp$ whatever the state of the hole.
    Within the model that is a bound, and it holds with depletion;
  - for ions made with the share $a$ and moving freely, it lies between its values
    at $P_0=a$ and at $P_0=(4-3a)/9$, the extremes of (9). That is a bound only
    while few ions have been ionised again, since the ions that remain are enriched
    in those with the hole along the field;
  - the values as made and averaged are two points inside that range. Comparing them
    is a sensitivity study. It does not bound the effect: at 0.100 a.u. they are
    0.24 and 0.83, and a burst half a period after the ions were made meets 1.43.

For Ne⁺ the same estimate follows when the terms of Ne²⁺ are curated.

#### 4.5 The higher stages

The ionising orbital is the outer p shell for all six stages of neon and argon. In
argon the configurations before and after the six stages are 3p⁶ → 3p⁵ → 3p⁴ → 3p³ →
3p² → 3p → 3s², and the ground terms run ¹S, ²P, ³P, ⁴S, ³P, ²P, ¹S. Stages two, three
and four each leave an ion with three terms in its ground configuration; the fifth and
sixth leave one. The removal of an s electron of the same shell, which leaves
3s3pⁿ, is left out. For Ar⁺ at 800 nm Hassouneh et al. find it below 1 % of the 3p
ionisation. For the fifth and sixth stages, where one or two p electrons remain, its
share is not known, and `reasons` name it.

The proposal for these stages is the formula of section 4.3 with:

- the ionisation energies and term energies from the NIST database; none beyond the
  second stage is in optmat today, and no number for them is given in this proposal;
- the structure coefficient from Hartree's formula with $l^*=n^*-1$, since no
  potential of these ions is curated (section 4.3), compared with the Hartree-Fock
  values Mironov et al. tabulate for argon's ions. The record `mironov_2025` notes a doubt about the normalisation as
  printed. Settling it is part of phase 1, because the comparison means nothing until
  it is;
- $\alpha=9$ in $S$, Tong and Lin's suggestion for a p electron, outside the range of
  binding energies they examined for the later stages;
- the shares of the residual terms from the coefficients of fractional parentage, for
  an initial ion in its ground term with statistical sublevels (Q2);
- $\eta$ as Q4 decides.

Nothing here is calibrated, and the frequency dependence is carried over from argon.

**What the fourth item assumes, and what it costs.** It drops two memories.

- *The alignment.* An open-shell ion made by tunnelling is aligned at every stage, not
  only after the first. Only the second stage takes the alignment as an input. For the
  sixth stage, whose initial ion has one p electron, an ion with that electron across
  the field ionises more slowly than one with it along the field by the factor
  $F/2F_0$ of section 4.3, so the assumption matters there as much as at the second
  stage.
- *The term.* By the estimate of section 4.4 the second stage leaves Ar²⁺ in the
  singlet terms ¹D and ¹S in 12 to 31 % of the events of an averaged ion, and in 48 to
  70 % of those of an ion as it is made. A singlet term of p⁴ has no parentage in the
  ⁴S ground term of p³: a quartet and one electron couple to triplets and quintets
  only. An ion in ¹D or ¹S therefore cannot ionise to the ground term of the next ion
  at all. It goes to the ²D and ²P terms. The third stage's model, which starts from
  the ground term, describes the wrong channels for those ions. The sign of the bias
  depends on whether ²D of the next ion lies further above its ⁴S than ¹D lies above
  ³P, which the term energies will show when they are curated. Its size is then
  computed with the algebra of (7), in phase 4 (V16).

The assumption is stated in `reasons`. Its cost enters the uncertainty factor once it
is computed (Q5), and Q11 asks whether a stage should accept the shares of the terms as
an input.

**What measured yields can and cannot do.** The logarithmic slope of (6) is
$d\ln w/d\ln F=2F_0/3F-(2n^*-1)$, which at the barrier-suppression field is
$(26/3)\,n^*+1$: 13.2 for Ar⁺, and 11.8 with $S$. The rate of the second stage thus
goes as the intensity to the power 6.6, and a factor of two in the rate is 11 % in
intensity. Augst et al. state their relative intensities to 25 % and their absolute
intensity to a factor of two. An appearance intensity known to 25 % corresponds to a
factor $1.25^{6.6}=4.3$ in the rate of the second stage, 3.7 with $S$. The slope grows
with $n^*$, and $n^*$ grows along the stages (Augst et al. 1991): for $n^*=2$ the same
25 % is a factor 7.7, for $n^*=2.5$ a factor 12.5. The factor for each stage follows
from its ionisation energy when it is curated. Three more things limit what the
measurements say:

- The absolute intensity of Augst et al., known to a factor of two, is a factor of
  about a hundred in the rate at that slope.
- Schultze et al. did not measure their intensity. It is the value at which a
  tunnelling model agrees best with their yields, so their comparison cannot test the
  magnitude of a tunnelling rate.
- An appearance intensity is defined by a detection threshold, ten ions in Augst et
  al. (1989).

The measured yields therefore test the ratios between stages: the spacing of the
appearance intensities, and the order and shape of the yield curves. They do not test
the magnitude of a rate and cannot calibrate one. The uncertainty factor of an
uncalibrated stage is not set by this test. It is built from named parts (Q5).

#### 4.6 What the rate equations need

For populations $p_Z$ with $\dot p_Z=w_{Z-1}p_{Z-1}-w_Zp_Z$ a propagation code needs,
for each stage: the cycle-averaged and instantaneous rates for a field; the energy the
ionisation drains from the field, $L=\sum_cI_c\Gamma_c$ over the channels, and the
energy per event, $L/W$ (section 4.4, point 4); and the maximum field to which the
model holds. All of these exist for the first stage (`cycle_averaged_rate`,
`instantaneous_rate`, `channel_rates`, `energy_per_event`, `energy_loss_rate`) and are
required of every stage. Two things are added for a stage whose rate depends on the
alignment of its initial ion.

- *$W$ and $L$ for each orientation.* A consumer that follows the motion of the hole
  combines them by (10) or uses them in (11). The two rates alone do not give the
  drain.
- *Both meanings of each.* For a carrier-resolved field, $W$ is the instantaneous rate
  and $L$ the sum over the channels' instantaneous rates, as `energy_loss_rate` is
  today. For an envelope, $W$ is the cycle-averaged rate at the amplitude, and $L$ is
  that rate times the mean energy of the events of one cycle, which is the average
  over the cycle of the instantaneous $L$ divided by that of the instantaneous $W$.
  Today's class has no cycle-averaged drain, and this definition is added to it for
  every stage. For neutral argon at 800 nm the mean energy of a cycle's events
  differs from `energy_per_event` at the amplitude by less than 0.001 eV between 2 and
  4×10¹⁰ V/m (checked with today's class), so nothing existing changes meaning.

The equations above carry the charge and nothing else. The alignment of each ion, the
time since it was made and the term in which it was left are a memory they do not
have. A stage's rate is computed for a declared alignment of its initial ion (the
second stage) or for statistical sublevels of the ground term (the later ones), and the
shares of its residual terms are reported but not passed to the next stage. Section
4.5 says what that assumes and Q11 asks whether a stage should accept the shares.

#### 4.7 The polarizability of an ion below its first resonance

**Two bounds.** For an ion in its ground term, at frequencies below its first allowed
line $E_1$, every oscillator strength is positive and

$$\alpha(\omega)=\sum_n\frac{f_n}{E_n^2-\omega^2},\qquad
S(k)=\sum_nf_n\,E_n^{\,k},\qquad S(0)=N,\quad S(-2)=\alpha(0),$$

with $N$ the number of electrons and the sums running over the lines and the
continuum. Then, in atomic units,

$$\frac{\alpha(0)}{1-\omega^2\,\alpha(0)/N}\;\le\;\alpha(\omega)\;\le\;
\frac{\alpha(0)}{1-\omega^2/E_1^2}.\tag{8}$$

The upper bound holds term by term, since every $E_n\ge E_1$. For the lower bound,
$\alpha(\omega)/\alpha(0)$ is the mean of $1/(1-\omega^2x)$ over $x=1/E_n^2$ with the
weights $f_n/E_n^2$. That function is convex, so the mean is at least its value at the
mean of $x$, which is $S(-4)/S(-2)$; and $S(-4)/S(-2)\ge S(-2)/S(0)$ by the
Cauchy-Schwarz inequality. Both bounds have the one-resonance form
$\alpha(0)/(1-\omega^2/\omega_0^2)$, with $\omega_0=E_1$ and with
$\omega_0=\sqrt{N/\alpha(0)}$, and the true curve is that form with
$\omega_0^2=S(-2)/S(-4)$ to second order in $\omega$.

The band needs three numbers: the static value, the first line and the number of
electrons. It was tested where the answer is known. The exact He⁺ of (5) lies inside
it from 1030 to 140 nm, 0.54 of the way from the lower bound to the upper. optmat's
fitted models of neutral helium, neon and argon lie inside it from 2000 nm to 120 nm
(123 nm for argon), at 0.33 to 0.43 of the way at 270 nm. The model's value is the
geometric mean of the two bounds, and its uncertainty their half-width,
$(\text{upper}/\text{lower}-1)/2$.

**The static values.** Wang et al. computed the static polarizabilities of the atoms
and ions to calcium by coupled cluster. For a P state they tabulate the mean over the
three sublevels (their Eq. (3)). Their Table 3 holds the cations optmat has curated
(TC-19) and higher ions that it has not. In atomic units:

| Ion | Ground term | Wang et al. | Other values quoted there |
|---|---|---|---|
| He⁺ | ²S | 0.2811 | 0.28119 |
| Ne⁺ | ²P | 1.3110 | 1.33, 1.306 |
| Ne²⁺ | ³P | 0.8373 | 0.82 |
| Ne³⁺ | ⁴S | 0.68325 | none |
| Ne⁶⁺ | ¹S | 0.4500 | 0.5251 and 0.471, both at the Hartree-Fock level |
| Ar⁺ | ²P | 6.834 | 6.84, 6.85; measured, 7.2(3) |
| Ar²⁺ | ³P | 4.747 | 4.78, 4.69 |
| Ar³⁺ | ⁴S | 3.549 | 3.60 |

The values of the higher ions were read for this proposal on the images of the table,
whose argon part the library marks unresolved; they are to be extracted and checked at
curation, with a register entry that extends TC-19. That each value is for the ground
term is presumed, and is to be confirmed then. The measured value of Ar⁺ is Bristow and
Glass's (1972), as Wang et al. quote it; it is already a dataset of `wang_2021`, with
no stated confidence level. It lies 5 % above the calculations, 1.2 of its own
uncertainties from them. The uncertainty of a static value is the spread of the values
its record holds and not less than 2 %; for Ar⁺ it is 5 %, which reaches the
measurement (Q5).

**The first lines.** For Ne⁺ and Ar⁺ the lowest level of even parity is
$ns\,np^6\ {}^2S$, at 26.91 and 13.48 eV: the NIST levels of the two ions are already
in the repository, queried for the fine structure, and these two are to become
datasets. For Ar²⁺ the lowest odd level in Brown and van der Hart's table is 3s3p⁵ ³P°
at 14.10 eV, to be confirmed against NIST. For the other ions the first line is to be
taken from NIST at curation; until it is, an ion has its lower bound only.

**The band of Ar⁺**, in atomic units:

| Driver (nm) | 1030 | 800 | 515 | 343 | 270 | 200 | 140 |
|---|---|---|---|---|---|---|---|
| Lower bound | 6.84 | 6.84 | 6.86 | 6.88 | 6.91 | 6.98 | 7.14 |
| Upper bound | 6.89 | 6.93 | 7.06 | 7.36 | 7.73 | 8.67 | 12.0 |
| Value | 6.86 | 6.88 | 6.96 | 7.12 | 7.31 | 7.78 | 9.26 |
| Half-width | 0.4 % | 0.6 % | 1.5 % | 3.5 % | 5.9 % | 12 % | 34 % |

The uncertainty of the static value is added to the half-width. Against the free
electron's polarizability, as $\alpha\,\omega^2$ in atomic units:

| Driver (nm) | 1030 | 800 | 515 | 343 | 270 | 200 | 140 |
|---|---|---|---|---|---|---|---|
| Ar⁺ | 0.013 | 0.022 | 0.054 | 0.13 | 0.21 | 0.40 | 0.98 |
| Ar⁺ less Ar | −0.008 | −0.014 | −0.034 | −0.079 | −0.13 | −0.26 | −0.71 |
| Ne⁺ | 0.0026 | 0.0043 | 0.010 | 0.023 | 0.038 | 0.070 | 0.15 |
| He⁺ (exact) | 0.0006 | 0.0009 | 0.002 | 0.005 | 0.008 | 0.015 | 0.031 |

The second row is what enters a propagation: the bound polarizability the gas loses
when an atom becomes an ion, $\alpha(\mathrm{Ar^+})-\alpha(\mathrm{Ar})$, with optmat's
model of neutral argon. In the infrared the half-width is below 1 % and the static
value is all that matters. At 343 nm its half-width is 3.5 % and at 270 nm 6 %. Below
about 215 nm it exceeds 10 %: there a calculation of the dynamic polarizability is
wanted (section 5.3), and the model's uncertainty says so. For Ne⁺ the half-width is
1.3 % at 270 nm and 5 % at 140 nm.

**The values at 270 nm are a check, not an anchor.** Popmintchev et al. give
$\alpha_{zz}$ at 270 nm by multiconfiguration self-consistent field: 12.06 a.u. for
Ar, and 7.18, 5.01, 3.03, 2.46 and 2.21 a.u. for Ar⁺, Ar²⁺, Ar³⁺, Ar⁵⁺ and Ar⁶⁺, with
no entry for Ar⁴⁺ (their Table S2). That is one component of the tensor, for a
sublevel the table does not name, where Wang et al. give the mean. For a P term the
ratio of such a value to a static mean is not a dispersion, and no resonance frequency
is derived from it. Against the band of the static mean:

| | Band at 270 nm (a.u.) | $\alpha_{zz}$ at 270 nm | |
|---|---|---|---|
| Ar | 11.96, optmat's model | 12.06 | 0.8 % above |
| Ar⁺ | 6.91 to 7.73 | 7.18 | inside, 0.33 of the way up |
| Ar²⁺ | 4.79 to 5.31 | 5.01 | inside, 0.43 of the way up |
| Ar³⁺ | at least 3.57 | 3.03 | 15 % below the lower bound |

Ar³⁺ has a ⁴S ground term and so no tensor part, and below its first line a
polarizability cannot be less than its static value. 3.03 is below every static value
in the record: 3.549, 3.60, and 3.713 at the Hartree-Fock level. That row was computed
with the smallest active space of the table, and its authors' later paper calls these
calculations preliminary (Tarazkar et al., p. 7). The row is curated as a comparison,
recorded as contradicted, and not used. The rows for Ar⁵⁺ and Ar⁶⁺ have no static
value to be checked against. They come from a table in which one of the four rows that
can be checked fails by 15 %.

**The higher ions of argon.**

- *Ar²⁺ and Ar³⁺:* the band (8) from the static value, as for Ar⁺. Ar³⁺ has its upper
  bound when its first line is curated.
- *Ar⁵⁺ and Ar⁶⁺:* the value at 270 nm, `untested`, with an uncertainty of 20 % as a
  judgement, the size of the one failure found, rounded up (Q5). If the value is
  right, the static value lies below it by at most the factor
  $1-\omega^2/E_1^2$ of (8), which is within the 20 % for a first line above 10.3 eV.
  Wang et al.'s table also holds the magnesium-like ions Si²⁺, P³⁺ and S⁴⁺, whose
  series Ar⁶⁺ continues; an extrapolation along it is a check of the 2.21 a.u., to be
  made at curation.
- *Ar⁴⁺:* no value is published. In every series in hand the polarizability falls as
  the charge rises, so it is expected between the static value of Ar³⁺ and the value
  of Ar⁵⁺, 3.55 and 2.46 a.u. That is an expectation and not a bound, and what the
  interface does with it is Q12.

**Neon.** Ne⁺, Ne²⁺, Ne³⁺ and Ne⁶⁺ have static values and so bands; Ne⁴⁺ and Ne⁵⁺ have
none, and nothing is published at another wavelength for any ion of neon. The bands
are narrow, so little is lost.

**An open shell.** An ion in a P term has a polarizability that depends on its
sublevel. In LS coupling

$$\alpha(M_L)=\alpha_s+\alpha_t\,\frac{3M_L^2-L(L+1)}{L(2L-1)},\qquad
\alpha(0)=\alpha_s-2\alpha_t,\quad\alpha(\pm1)=\alpha_s+\alpha_t\quad(L=1),$$

and the mean over the sublevels is the scalar part,
$\alpha_s=[\alpha(0)+2\alpha(\pm1)]/3$. The model publishes $\alpha_s$, which is what
Wang et al. tabulate and what a gas of ions with statistical sublevels has. An ion with
its hole along the field responds with $\alpha(0)$, which differs from the mean by
$2\alpha_t$. (8) holds for each sublevel with its own static value, but no static
value by sublevel and no tensor part is in hand for any of these ions; Popmintchev et
al.'s $\alpha_{zz}$ would give one if its sublevel were stated. The difference is
outside the stated uncertainty. `reasons` name it, and it is a paper to find (section
5.3). The same $\alpha_t$ sets the shift of the sublevels by the field in section 4.4.

#### 4.8 The cubic response

Tarazkar, Romanov and Levis computed the degenerate four-wave-mixing hyperpolarizability
of He, Ne, Ar and Kr and their ions to the sixth by multiconfiguration cubic response,
in the Taylor convention optmat uses (the record `tarazkar_2016`). Their Table II gives
the nonlinear index at zero frequency and at the shortest wavelength explored for each
species, $\lambda_\mathrm{min}$, which is about 100 nm above its two-photon resonance
and is not printed. With their conversion,
$n_2\,[\mathrm{cm^2/W}]=8.28\times10^{-23}\,\gamma\,[\mathrm{a.u.}]$, the values in
atomic units are

| | He⁺ | Ne⁺ | Ar⁺ | Ar²⁺ | Ar³⁺ | Ar⁴⁺ | Ar⁵⁺ | Ar⁶⁺ |
|---|---|---|---|---|---|---|---|---|
| $\gamma(0)$ | 1.29 | 9.7 | 200 | 51 | 12 | 2.4 | −0.56 | −3.2 |
| $\gamma(\lambda_\mathrm{min})$ | 1.67 | 13.6 | 417 | 87 | 14 | 3.2 | −1.9 | −7.4 |
| $\gamma$ at 270 nm, Popmintchev et al. | | | 512 | 57 | 34 | | −4.8 | −3.9 |

The table of Tarazkar et al. also holds Ne²⁺ to Ne⁶⁺: 1.6, −0.59, −0.11, −0.11 and
0.13 a.u. at zero frequency. Removing one electron reduces the response by 33 in
helium, 11 in neon and 5.8 in argon. The conversion states no density (TC-256). The
values are for the ground term of each ion. For a P term the paper takes the mean
$(\gamma_{xxxx}+2\gamma_{zzzz})/3$ over the sublevels, so, as for the polarizability,
an ion with its hole along the field has a value of its own that is not published.

- **He⁺ is a check of the method.** The exact value is 1.3019 a.u. (section 4.2). The
  computed one is 1.292, which is 0.74 % low, where the rounding of the printed index
  allows 0.47 %. The method's error for one electron is about 0.7 %.
- **Two calculations by the same authors disagree.** The third row is their earlier
  calculation, by the same method (Popmintchev et al.'s Table S2), which the later
  paper calls preliminary. A value at 270 nm should lie between the first two rows if
  270 nm lies between zero frequency and $\lambda_\mathrm{min}$, which is likely for
  an ion, whose two-photon resonance is deep in the ultraviolet, but cannot be checked
  because the wavelengths are not printed. It does for Ar²⁺ and Ar⁶⁺. It is 1.2 times
  the larger of the two for Ar⁺, 2.4 times for Ar³⁺ and 2.6 times for Ar⁵⁺. Ar³⁺ is
  the row whose polarizability is contradicted (section 4.7).
- **Accuracy.** The authors report convergence with the active space to within about
  5 % at 800 nm. That is one quantity at one wavelength. The disagreement above is the
  only measure in hand of the method's error for an open-shell ion: a quarter for Ar⁺
  and a factor of two to three for the small values. The uncertainty is stated in
  atomic units and not as a fraction, because the values change sign along the series
  (Q5).
- **Dispersion.** Between zero frequency and $\lambda_\mathrm{min}$ the response rises
  by a factor of 1.2 to 3.4. The wavelength dependence between them is in figures and
  in a supplement that is not in hand. For He⁺, (2) gives the dispersion from
  hydrogen's, for which Bishop and De Kee's sum rules are a curated record whose
  hydrogen entries were not extracted.

The proposal is, for each ion:

- the static value as the model's value, `untested`, and for He⁺ the exact static
  value;
- a band from $\gamma(0)$ to $\gamma(\lambda_\mathrm{min})$ for every wavelength longer
  than $\lambda_\mathrm{min}$, which is read from the paper's figures at curation or
  taken from the supplement;
- the values at 270 nm curated as a comparison and not used.

A driver in the ultraviolet thus gets the static value with a band that reaches the
value near the two-photon resonance, a factor of two for Ar⁺, and is not refused
(Q10). The object is not the fitted model of the neutrals, which has four parameters
and a covariance; section 6 describes it.

#### 4.9 Photoabsorption, and the ions in the harmonic band

Above the first line the polarizability is complex, and its imaginary part is the
photoabsorption cross-section: $\sigma=(\omega/\varepsilon_0c)\,\mathrm{Im}\,\alpha$ in
SI, or 109.76 Mb eV times $g$. The construction is that of `optmat.gas.euv`: lines, a
continuum, and the sum rules $S(0)=N$ for the $N$ electrons of the ion and
$S(-2)=\alpha(0)$, which tie the harmonic band to the static polarizability of section
4.7. The form is the one OEP 10 gives the neutrals, as that proposal stands when phase
7 starts; OEP 10 is itself a draft.

**A cross-section over an interval gives the absorption there and not the real
part.** The real part at a frequency $\omega$ is a sum over the whole spectrum,
$\mathrm{Re}\,\alpha(\omega)=\sum f/(E^2-\omega^2)$ with a principal value through the
continuum. Oscillator strength outside the measured interval changes it and leaves
every measured cross-section as it was. For Ne⁺ at 55 eV, in the middle of its
measured interval, a strength of one at 30 eV contributes −0.35 a.u. to the real part
and the same strength at 100 eV contributes +0.11 a.u.: two completions that agree on
every measured point differ by 0.45 a.u. for each unit of strength moved, where the
term of the free electrons the ion has lost, $-1/\omega^2$ each, is −0.24 a.u. A
harmonic field summed coherently along a medium depends on that real part. Each
model of an ion in the harmonic band therefore declares two coverages:

- *absorption*, the intervals on which the cross-section comes from a curated
  measurement or calculation;
- *complex response*, the intervals on which the real part is also qualified. That
  needs a documented **completion**: the oscillator strength outside the absorption
  intervals, as lines or pseudo-lines and a continuum with their sources, such that
  the whole distribution satisfies $S(0)=N$ and $S(-2)=\alpha(0)$ within their
  uncertainties, and an uncertainty of the real part obtained by varying the
  completion over what those constraints and the positions of the ion's levels
  admit. The uncertainty has the name and form OEP 10 gives the neutrals'.

Where the absorption is covered and the complex response is not, the model returns
the cross-section and refuses the complex polarizability: NaN in both parts, as in an
excluded interval, so that no consumer can use an unconstrained phase without asking
for it. A completion is never implied by a cross-section.

- **He⁺: exact**, from (3) and (4), at every frequency, lines included. Both
  coverages are the whole spectrum.
- **Ne⁺: measured, over part of the band.** Kjeldsen's review reports absolute
  cross-sections by Covington et al. from 40 to 71 eV, that is from the threshold at
  41 eV, with a resolution of 2 to 22 meV, and gives 10 to 20 % as the typical
  accuracy of the method. It adds that when an unknown fraction of the ions in the
  beam is metastable the cross-section is not absolute; whether that applies here is
  to be read in the primary paper, which is not in hand. The review also reports that
  the calculation compared there is almost a factor of two above the measurement at
  70 eV. Above 71 eV, where many harmonics of an ionised neon medium lie, nothing is
  curated: the model declares that interval excluded until a calculation is. With a
  cross-section over part of the spectrum the sum rules cannot be applied, and no
  completion is in hand: the strengths of the lines below 41 eV and the continuum
  above 71 eV are both missing. Ne⁺ therefore has absorption coverage from 41 to
  71 eV and no complex coverage in the harmonic band.
- **Ar⁺: calculated.** Hassouneh et al. give the cross-section in four R-matrix models
  that differ in the number of states of Ar²⁺ and of configurations. In the two
  smallest the Cooper minimum is at 59 and at 55 eV, and by the authors' account they
  differ by about 10 % at high energy and 50 % around the minimum. The cross-sections
  are printed as figures; the paper states that the data of its figures are deposited
  (its reference 50), and the deposit is the source to curate. The largest model is
  curated, with its difference from the others as the uncertainty. The review states
  that no cross-section of an argon ion had been measured at its date (2006); Brown
  and van der Hart cite a later experiment, to be requested. Its absorption coverage
  is the range of the deposited cross-section above the threshold, which is to be
  read from the deposit. Its complex coverage is none until a completion is made and
  recorded: the strength between the first line, 13.5 eV, and the threshold,
  27.6 eV, as pseudo-lines whose positions are varied over that interval; the
  continuum above the deposit's last energy and the inner shells, from a named
  source; and the two sum rules as the test (V13, V24). Whether the completion's
  uncertainty leaves a real part worth publishing is not known until it is made
  (Q18).
- **The higher argon ions: none.** Popmintchev et al. show opacities of argon from a
  radiative-atomic code with screened-hydrogenic levels: steady-state populations of all
  levels of all ions at electron temperatures of 4 to 12 eV, chosen to give integer mean
  charges. Those are not the cross-sections of ions in their ground states: the excited
  levels are populated and the charge states are mixed. They are not curated as an ion's
  absorption (Q8). The consumer asks for an absorption of each higher ion from an
  atomic-structure calculation that optmat names. This proposal names none, because
  none has been read; the review compares measurements with the Opacity Project's
  calculations and notes that their quality varies. That part of the request is
  therefore not delivered by this proposal. It becomes a curation with its own
  register entry (section 5.3), and until then the interface refuses the absorption of
  these ions.

**Between the first line and the threshold** the absorption of an ion is a set of lines
and autoionising resonances that a smooth continuum does not describe, as for the
neutrals. He⁺ carries its lines exactly. For Ne⁺ and Ar⁺ no curated source gives the
strengths of the lines, so the interval from the first line to the threshold, 26.9 to
41.0 eV in Ne⁺ and 13.5 to 27.6 eV in Ar⁺, is declared excluded through `intervals`,
and the model returns NaN there, as OEP 10's models do in such a gap. Carrying the
lines is the alternative deferred in section 11. A model with complex coverage above
the threshold still needs the strength of that interval, as the completion above
says. Excluding the interval from the output does not remove it from the sum.

**A consistency check.** The static polarizability computed from the curated
absorption and lines of an ion, by $S(-2)$, can be compared with the value of section
4.7. For He⁺ the two agree identically. For Ar⁺ the comparison needs a cross-section
over the whole spectrum and its lines, and measures how complete they are; for Ne⁺ it
cannot be made (V13).

### 5. Primary sources and data

#### 5.1 In hand: curated source records

| Record | Gives | Section |
|---|---|---|
| `nist_asd_2026` | Second ionisation energies and the fine structure of Ne⁺ and Ar⁺; He⁺'s as a check. The levels of Ne⁺ and Ar⁺ are kept as query files, from which the first even level of each is to become a dataset. To be extended by query: the energies of stages three to six of neon and argon, the terms, fine structure and first allowed line of each ion | 4.4, 4.5, 4.7 |
| `hohm_2012` | Second ionisation energies | 4.3 |
| `tong_2005` | $\alpha$ and the potentials of Ne⁺ and Ar⁺; $\alpha$ of hydrogen | 4.3 |
| `zhang_2014` | Static one-electron rates of Ar⁺ in three potentials; potentials of Ne⁺ and Ar⁺ | 4.3 |
| `scrinzi_1999` | Static rates by complex scaling: helium (a dataset) and hydrogen (a figure, not digitised) | 4.3, 8 |
| `ammosov_1986`, `mironov_2025` | Structure coefficients of the ions | 4.3, 4.5 |
| `wang_2021` | Static polarizabilities of He⁺, Ne⁺ and Ar⁺, with the other calculations it quotes and the measurement of Ar⁺ (datasets); in the same table, not extracted, Ne²⁺, Ne³⁺, Ne⁶⁺, Ar²⁺ and Ar³⁺ | 4.7 |
| `tarazkar_2016` | The ions' cubic response at zero frequency and near the two-photon resonance (its Table II; today only the neutrals' rows are datasets) | 4.8 |
| `bishop_1996` | Dispersion sum rules of hydrogen's hyperpolarizability (not yet extracted) | 4.8 |
| `boyle_1966` | Hydrogen's exact static values (in its notes) | 4.2 |
| `augst_1989`, `augst_1991` | Appearance intensities of the charge states of the rare gases at 1053 nm (figures only; nothing is a dataset) | 4.5 |
| The hydrogen rate references of TC-833 | One-electron yields of hydrogen at 400 to 1600 nm | 4.2, 8 |

#### 5.2 In the library, read for this proposal, not yet source records

| Paper | Gives | Read for |
|---|---|---|
| Popmintchev et al. 2015, supplement | $\alpha_{zz}$ and the nonlinear index of Ar and of Ar⁺, Ar²⁺, Ar³⁺, Ar⁵⁺, Ar⁶⁺ at 270 nm (Table S2); opacities of argon plasmas (Fig. S7) | The twelve values, on the table's image; the column's heading |
| Rohringer and Santra 2009 | The density matrix of an ion made by a strong field; the motion of the hole of Ne⁺ and Xe⁺ | The period of Ne⁺; when the two levels are populated in phase |
| Santra et al. 2006 | The alignment of Kr⁺ made by a strong field, with spin-orbit coupling | The share made along the field; the absence of coherence in krypton |
| Brown and van der Hart 2012 | The thresholds of Ar⁺ (Table I); the dominance of the ¹D channels for $M=0$ | The term energies, on the table's image |
| Brown and van der Hart 2013 | Harmonics and ionisation of Ar⁺ with $M=1$ and $M=0$ at 390 nm | That the ³P threshold is closed to the $m=0$ electron of $M=0$; the ratio of ionisation yields |
| Hassouneh et al. 2018 | Calculated photoionisation of Ar⁺ in four models; harmonic yields of its sublevels; the thresholds (Table I) | The minimum's positions, the factors between sublevels, the term energies, the data deposit |
| Kjeldsen 2006 | Review of measured photoionisation of ions | Ne⁺'s range; the absence of argon ions; the caveat on metastable ions |
| Schultze et al. 2011 | Yields of Ar⁺ to Ar⁶⁺ resolved across a focus, compared with a tunnelling model | That the six stages are measured, and that the intensity is fitted; the pulse is to be read at curation |

Numbers read in the library for this proposal, with the library's marks:

- Popmintchev et al.'s Table S2: no mark on the table.
- Wang et al.'s Table 3, the higher ions: the library holds the table in three parts
  and marks two of them, the one with argon among them, unresolved; the values were
  read on the images.
- Tarazkar et al.'s Table II: one header cell is marked unresolved; the values were
  read on the image, and the optmat record checked the table against its image.
- Brown and van der Hart's (2012) Table I: two row labels are marked unresolved; the
  values agree with the image.
- Hassouneh et al.'s Table I and Tong and Lin's Table 2: no mark.

The static polarizabilities of He⁺, Ne⁺ and Ar⁺ are those of optmat's curated datasets.
The levels of Ne⁺ and Ar⁺ are those of the NIST files in the repository.

#### 5.3 To be requested or made

- **From NIST, by query:** the ionisation energies of stages three to six of neon and
  argon; the terms and levels of the ground configuration of each ion; the first
  allowed line of each ion. No value for these is given in this proposal.
- **Covington et al.**, the absolute photoionisation of Ne⁺ that Kjeldsen reviews
  (its reference 27), and the measurements of Ne³⁺ and Ne⁴⁺ the review lists.
- **The photoionisation experiment on Ar⁺** that Brown and van der Hart cite (their
  2012 paper's reference 17).
- **The data deposit of Hassouneh et al.** (their reference 50): the cross-sections of
  Ar⁺, and the ionisation yields by sublevel if it holds them.
- **Many-electron ionisation yields or rates of Ar⁺ and Ne⁺ by sublevel** in the
  tunnelling regime, from the groups whose harmonic spectra are cited here; and the
  earlier calculation for Ne⁺ that Hassouneh et al. cite (their reference 13).
- **Bristow and Glass 1972**, the measurement of the polarizability of Ar⁺ that
  `wang_2021` reproduces (M. P. F. Bristow and I. I. Glass, Phys. Fluids 15, 2066), for
  its method and the level of its uncertainty.
- **The supplement of Tarazkar et al. 2016** (its tables of the dc Kerr and
  second-harmonic responses at several wavelengths), before phase 5.
- **The tensor polarizabilities of Ne⁺ and Ar⁺**, or static values by sublevel: the
  work Tarazkar et al. cite for the mean over the sublevels of a P term (their
  reference 37), or another.
- **Static polarizabilities of Ar⁴⁺, Ar⁵⁺, Ar⁶⁺, Ne⁴⁺ and Ne⁵⁺**, and **dynamic
  polarizabilities of Ar⁺ and Ar²⁺ below about 215 nm**, where the band exceeds 10 %:
  calculations.
- **A source for the hydrogen formulas (4)**, a textbook or the original papers.
- **One-electron calculations.** Time-dependent: hydrogen at 1.1 to 4.1 µm (He⁺ at 270
  to 1030 nm under the scaling), and Ar⁺ in its curated potential at 270 to 1030 nm.
  Static: Ne⁺ in its curated potential; Ar⁺ in its curated potential by a calculation
  other than Zhang et al.'s, as the independent test of its static part; Tong and
  Lin's Fig. 2, the errors of the tunnelling and corrected formulas for Ne⁺ and Ar⁺
  against the field, digitised, to learn whether their rates of Ar⁺ agree with Zhang
  et al.'s; hydrogen, by digitising Scrinzi et al.'s Fig. 1 or by recomputing it.
  The time-dependent ones can be made with the code behind the curated hydrogen yields
  of `travers_2026_trecx`, or with another one-electron solver.
- **Photoionisation cross-sections of Ar²⁺ to Ar⁶⁺ and Ne²⁺ to Ne⁶⁺** in their ground
  states from a named calculation, such as the Opacity Project's; a record of the data
  service, with the version and the query, is to be made.
- **For the completions of section 4.9:** the oscillator strengths of the lines of
  Ne⁺ and Ar⁺ between the first line and the threshold, and a cross-section of each
  above the last energy in hand and for the inner shells, each from a named
  calculation or evaluation.

### 6. Proposed interface

Names are provisional. No field named for the grades of section 4.1 is added: a model
states its quality through `status`, its reason, `reasons` and its uncertainty, as
every model of optmat does.

**The stages.**

```text
optmat.gas.ions

charge_states("Ar")        -> ("Ar", "Ar+", "Ar+2", "Ar+3", "Ar+4", "Ar+5", "Ar+6")
                           names of materials (Q1); the first is the neutral's

ionisation_stage("Ar", 2)  -> IonisationStage
    .initial, .final       "Ar+", "Ar+2"
    .charge                2: the charge the electron leaves behind
    .ionization_energy     J, from the lowest level of the initial ion to the lowest
                           level of the final one
    .orbital               the ionising shell, (n, l)
    .terms                 the terms of the final ion's ground configuration:
                           (label, energy above its lowest level in J, source)
    .structure_coefficient the value, with its formula and normalisation (section 4.3)
    .status, .status_reason, .sources, .reasons

hole_alignment("Ar+", delay, share=0.95, coherence=1.0)
                           -> P0 of equation (9); delay in s, scalar or array

hole_motion("Ar+", share=0.95) -> HoleMotion      equation (11)
    .splitting, .period    rad/s and s, from the curated fine structure
    .made                  the state of ions as they are made, per ion: five real
                           numbers, in a documented order
    .derivative(state, rate_along, rate_across, birth_rate)
                           the right-hand side of (11); rates in 1/s
    .population(state)     the ions that remain
    .alignment(state)      P0 among them
    .history_limit         0.1: the share ionised again, f2, above which the
                           average over the ions made is a sensitivity only (Q17)
```

**The rates.** The existing function and class, extended to an ion.

```text
optmat.gas.ionisation_rates

ionisation_rate_model("Ar+", wavelength, model="default", alignment="averaged")
    -> IonisationRateModel             today's class
       .charge                         2
       .channels                       Channel(label, ionization_energy, weight,
                                       source, m): one per orientation of the hole,
                                       sublevel removed and residual term
       .alignment                      P0, as given or as the name resolves
       .alignment_components(E, cycle_averaged=False) -> AlignmentComponents
           .labels                     ("along", "across")
           .rate                       1/s per ion, shape (2,) + shape(E): W of the
                                       ion with its hole along the field, and across
           .energy_loss                W per ion, same shape: L = sum of I_c Gamma_c
                                       over that orientation's channels
           .channel_rates              1/s, one array per orientation, shape
                                       (channels,) + shape(E); each sums to its rate
           .channels                   the Channel records of each orientation
           .cycle_averaged             as asked
           .mix(P0)                    (W, L) of equation (10); P0 scalar or an
                                       array broadcast against E
       .alignment_range(E, cycle_averaged=False) -> AlignmentRange
           .free_motion                (W, L) at P0 = a and at P0 = (4 - 3a)/9
           .any_state                  (W, L) at P0 = 1 and at P0 = 0
           .share                      a
       .status, .uncertainty_factor, .reasons
       cycle_averaged_rate, instantaneous_rate, channel_rates,
       energy_per_event, energy_loss_rate, maximum field: unchanged in meaning;
       energy_loss_rate gains cycle_averaged=False

ionisation_ladder("Ar", wavelength, stages=3, alignment="averaged",
                  allow_untested=False)
    -> tuple of IonisationRateModel, the first stage first
```

`alignment` is a number between 0 and 1, the probability $P_0$ that the hole of the
initial ion lies along the field, or one of three names: `"averaged"`, which is
$(2+3a)/9$; `"as-made"`, which is $a$; and `"statistical"`, which is 1/3. The share $a$
is 0.95 unless given (Q14). The argument applies to the second stage of neon and argon,
the one stage for which the dependence is worked out. It is refused, if given, for a
species whose stage has no such dependence in the model: a neutral, He⁺, and the ions
of the later stages, which are taken with statistical sublevels of their ground term
(section 4.5). In `ionisation_ladder` it is passed to the second stage only.

**What the two orientations mean, and the one route.** With `cycle_averaged=False`,
`E` is the instantaneous field: `rate` is each orientation's `instantaneous_rate` and
`energy_loss` its `energy_loss_rate`. With `cycle_averaged=True`, `E` is the amplitude:
`rate` is each orientation's `cycle_averaged_rate`, and `energy_loss` is that rate
times the mean energy of the events of one cycle (section 4.6). At zero field both are
zero, and `energy_per_event` returns the energy of the lowest channel, as today.

A model built with a given `alignment` is the mixture (10) of the same two
orientations: its `instantaneous_rate`, `cycle_averaged_rate`, `channel_rates` and
`energy_loss_rate` are `mix(P0)` of the components, with nothing normalised after
the mixing (section 4.4). There is therefore one route, and the model at $P_0=0.5$
agrees with half the sum of its components at any wavelength (V21). `energy_per_event`
is $L/W$ of the mixture. A code that follows the motion of the hole asks once for
`alignment_components` and combines them with its own $P_0(t)$, from `hole_alignment`
or the average of section 4.4 while $f_2$ is below `history_limit`, or uses them as the
rates of (11) through `hole_motion`.

`alignment_range` returns both ranges of section 4.4 under their own names, so that a
consumer cannot take one for the other. `any_state` is a bound within the model for
every state of the hole. `free_motion` is a bound only while few ions have been
ionised again. Neither includes the model's `uncertainty_factor`.

`ionisation_rate_model("Ar", ...)` is unchanged, and the ladder's first element is that
model, to the last bit.

**What changes in the class.** More than the charge:

- `Channel` gains `m`, the sublevel of the electron removed, 0 by default. Today's
  channels are all $m=0$.
- The channel weights keep their invariant, a sum of one. For an ion they are the
  coefficients of (7) at the declared $P_0$, divided by five (each bracket of (7) sums
  to five, the electrons of the shell), and $N_\mathrm{eff}=5\eta$ carries the count.
- A model whose rate depends on the alignment holds two component models, one for
  each bracket of (7), each an `IonisationRateModel` with its own channels, and
  evaluates every rate as their mixture. Today's single normalisation over the summed
  channels is kept inside each component and is not applied across them.
- `energy_loss_rate` gains `cycle_averaged=False`, for every stage, with the meaning
  of section 4.6.
- The static correction of a stage is named in its record. For Ar⁺ it is Zhang et
  al.'s factor, with its range of 0.5 to 4.5 times $F_b$; for Ne⁺ and the higher
  stages Tong and Lin's (section 4.3, Q16).
- `barrier_suppression_field` becomes $I_p^2/4Z$; today it is written for $Z=1$.
- `IonisationRateModel.from_parameters` gains `charge=1`.
- The range in frequency is $\omega/I_p\le0.225$ for a charge above one (section 4.3),
  with the warning of today's model outside it. The maximum field is defined as today,
  with the ion's $F_b$.
- `ionisation_rate_model` resolves a species that is a gas or one of the ions of this
  proposal. The functions that take a `Gas` are unchanged for a gas.

**The optics.**

```text
optmat.gas.models.registry

models("He+")   -> {"exact/He+": ...}
models("Ne+")   -> {"sum-rule-band/Ne+": ...}
models("Ar+")   -> {"sum-rule-band/Ar+": ...}
models("Ar+3")  -> {"sum-rule-band/Ar+3": ...}       lower bound only until its
                                                     first line is curated
models("Ar+5")  -> {"single-value/Ar+5": ...}        untested, and not a default

    .complex_polarizability(wavelength)     C m2/V, as every model of the registry
    .polarizability_uncertainty(wavelength) .real, .imag: the half-width of the band
                                            and the uncertainty of the static value,
                                            combined; the name and form OEP 10 proposes
    .static, .first_line, .electrons        the three inputs of the band
    .intervals, .absorbing, .status, .reasons   as every model

    in the harmonic band (phase 7), beside those:
    .intervals                              where complex_polarizability is qualified:
                                            both parts, with a completion
    .absorption_intervals                   where the cross-section is from a curated
                                            source; contains .intervals
    .absorption_cross_section(wavelength)   m2, on .absorption_intervals; the name
                                            OEP 10 proposes
    .completion                             None, or the record of the strength
                                            outside the absorption intervals: its
                                            lines and continuum, their sources, the
                                            two sum rules and the range varied

optmat.gas.ions

ion_hyperpolarizability("Ar+") -> IonHyperpolarizability
    .gamma3                 the static value, a.u.
    .band                   (gamma(0), gamma(lambda_min))
    .support                wavelengths longer than lambda_min
    .uncertainty            absolute, a.u.
    .status, .reasons
```

An ion has no equation of state, so its model gives the quantities of one particle.
`refractivity` and `refractive_index`, which need a density, are refused for an ion
with the registry's error; the consumer weights the polarizabilities by its own
populations. The cubic response of an ion is one number with a band, not the fitted
dispersion of a gas, so it is an object of its own and is not an entry of
`hyperpolarizability_models()`, whose keys remain gases. In the harmonic band the
ion's model is of the form OEP 10 gives the neutrals', under the same registry.

In the harmonic band `complex_polarizability` is finite only on `intervals`. On the
rest of `absorption_intervals` it returns NaN in both parts, with the registry's
warning naming the missing completion, and `absorption_cross_section` returns the
cross-section. A consumer that needs only the absorption asks for the
cross-section. One that sums fields coherently asks for the complex polarizability
and is refused where the real part is not constrained. `polarizability_uncertainty`
on `intervals` includes the spread over the admissible completions. After phase 7
as it stands, He⁺ has both coverages everywhere, Ne⁺ has absorption from 41 to 71 eV
and no complex coverage, and Ar⁺ has absorption over the range of the deposited
cross-section and complex coverage only if its completion is made (section 4.9).

**Uncertainty, and what is outside a range.**

- A rate carries `uncertainty_factor`, as today.
- A polarizability carries `polarizability_uncertainty`. Where the half-width of the
  band exceeds 10 % the value is still returned, with that uncertainty; `status` is a
  property of the model and does not change with the wavelength.
- A cubic response carries an absolute uncertainty.
- Outside a model's range the behaviour is the one its class has today: the rate model
  and the registry's models warn (`ModelRangeWarning`) and return the formula's value.
  NaN is returned only inside an excluded interval of the harmonic band, as OEP 10
  specifies for its gaps, and by `complex_polarizability` where only the absorption
  is covered.
- A species or quantity optmat does not have raises `UnavailableModelError` with the
  reason.
- Today the rate model named `"default"` is `validated` by construction. For an ion
  it is the one model the ion has, with the status that model earns: `validated` for
  He⁺ and `provisional` for Ne⁺ and Ar⁺. It never resolves to a model whose `status`
  is `untested`: the rates of the later stages are obtained by name, and the ladder
  includes them only with `allow_untested=True` (Q13).

### 7. Implementation strategies

**A. Ions as species of the existing machinery.** An ion is a material (it is already);
its rate is an `IonisationRateModel` with a charge and term channels; its optics are
models of the registry. A small module, `optmat.gas.ions`, holds the stage records and
the ladder.

- For: one class for all rates, so the calibration, the consistent averaging and the
  maximum field are shared and tested once; TC-440 already made this choice for data;
  the first stage is untouched.
- Against: the class changes in more than its charge (section 6: a sublevel on each
  channel, the count of electrons, the charge in the barrier-suppression field, the
  range); `ionisation_rate_model` and the registry accept species outside the `Gas`
  enumeration, which every caller of `as_gas` must tolerate, and a registry model of
  an ion lacks the methods that need a density; the alignment is a new argument on a
  public function.

**B. A `stage` argument on the parent gas.** `ionisation_rate_model("Ar", wavelength,
stage=2)`; ions are never named.

- For: the caller never spells an ion.
- Against: it is the `charge` argument TC-440 rejected, moved; it does not extend to
  the optics, where the ion is the species; a guard in every function.

**C. A separate bundle.** `ion_bundle("Ar", stages=6)` returns every stage's rate and
every ion's optics in classes of their own.

- For: nothing existing changes; one object for the consumer.
- Against: a second rate class to keep consistent with the first; the registry's
  identity and digests would be duplicated.

**Recommended: A**, with the ladder as the convenience C offers. It reuses what is
tested, follows a decision already on the register, and makes the ions' optics models
like any others, which OEP 10's form requires.

**The channel table.** Under any strategy the shares of section 4.4 are computed from
Clebsch-Gordan coefficients and coefficients of fractional parentage in code, with the
energies from data, and are not transcribed. A test holds them to the statistical
shares.

### 8. Verification and validation

A *test* has a tolerance fixed here, with what sets it. An *observation* has none: its
outcome is recorded in the manual whatever it is, and the table names the decision it
feeds. The last column is the phase of section 12.

| | Kind | Check | Against | Tolerance and its origin, or the decision fed | Phase |
|---|---|---|---|---|---|
| V1 | test | He⁺'s rate model | Four times hydrogen's model at $F/8$ and $\omega/4$, both with energies in the exact ratio 4 and the same $\lvert C_{\kappa l}\rvert^2$ | 10⁻¹²: the model is covariant, and only rounding remains. With the tabulated energy of He⁺ the rate differs from this by 0.25 % at 0.3 a.u., more below and less above; that is the effect of the reduced mass and of relativity on the energy, and is stated, not tested | 2 |
| V2 | test | He⁺'s rate | The curated one-electron calculations of hydrogen at 400 to 1600 nm, scaled: He⁺ at 100 to 400 nm | The ratios of TC-833, unchanged: 0.92 to 1.03 below $\gamma_\mathrm K=1$; 0.76 to 0.95, and 1.4 at 400 nm, between 1 and 2; 0.37 to 0.83 above 2. The scaling adds nothing, so any change is an error | 2 |
| V3 | observation | He⁺ in the infrared | Hydrogen at 1.1 to 4.1 µm, to be calculated (section 5.3); the static limit against Scrinzi et al.'s rates of hydrogen, to be digitised from their figure | The range the status of He⁺'s rate covers, and its uncertainty factor there (Q5) | 2, when the calculations exist |
| V4 | test | (4) and (5) | The sums of section 4.2: 1, 9/2 and 319/12 | 10⁻⁸, the accuracy of the quadrature | 2 |
| V5 | test | The band (8) | Cases where the answer is known: the exact He⁺ of (5) from 2000 to 140 nm; optmat's fitted models of neutral helium, neon and argon from 2000 nm to 125 nm, with each model's static value and the first odd level with $J=1$ of the NIST levels | The known curve lies between the bounds at every wavelength: an inequality, with no tolerance beyond rounding and the stated uncertainty of each fitted model | 2 for He⁺, 5 |
| V6 | test | The static one-electron rate of Ar⁺ | The rate of one p electron with $m=0$ at the ground-term energy, $w_0(F;I_p)\,S(F)$ of (6) with the model's coefficient and static correction and with no count of electrons, channel weights or alignment, against twice the tabulated half-rate of Zhang et al. in Tong and Lin's potential, at every tabulated field up to the correction's limit: $2F_b$ for Tong and Lin's factor, the end of the table for Zhang et al.'s | A factor 1.5 at every such field. The number was set before the comparison was made and is kept; its origin is that the three potentials differ by up to 1.3. It gates the default: a correction that fails is kept by name, `untested`, with its ratios in `reasons`. Known now (section 4.3): Tong and Lin's $\alpha=8$ fails, at 0.51 to 0.65 below $F_b$ with either coefficient; Zhang et al.'s factor passes, at 0.82 to 1.39 with the computed coefficient, and for it the check reproduces a fit and tests nothing. If no correction passes, the rate is `provisional`, the largest ratio enters its uncertainty factor and its static part is graded uncalibrated. The spread of the three potentials is recorded as the uncertainty of the potential | 3 |
| V7 | test | The channel table | The statistical shares 3/5, 1/3, 1/15 for every sublevel; the rate of a statistical ion against a direct sum; the weights against five | 10⁻¹², rounding | 3 |
| V8 | test | The first stage | Today's model through the ladder | Bit for bit | 3 |
| V9 | observation | The ladder | The measured yields of Ar⁺ to Ar⁶⁺ across a focus and the appearance intensities at 1053 nm, by rate equations over the focal volume. Both are figures, to be digitised | The ratios between stages only (section 4.5): the spacing of the appearance intensities and the order of the yield curves. It can reject a stage whose rate is wrong relative to its neighbours by more than the factor of section 4.5; it does not set an uncertainty factor | 4 |
| V10 | observation | The dependence on alignment | The ratio of the rates of the sublevels of Ar⁺ from a many-electron calculation in the tunnelling regime (section 4.4), when one is obtained; meanwhile the one published ratio of yields, four, beside the estimate's 8.6 | Q3 and Q4, and whether the alignment dependence leaves `reasons` as uncalibrated | 3, when the data exist |
| V11 | test | The static values against the values at 270 nm | For each ion with both, the 270 nm value against the band of the static value | Inside the band, or the 270 nm row is recorded as contradicted and unused. Known now: Ar⁺ and Ar²⁺ inside, Ar³⁺ 15 % below. For neutral argon the 270 nm value is 0.8 % above optmat's model, beside that model's stated uncertainty | 5, 6 |
| V12 | test | The cubic response of He⁺ | 10665/8192 | Exact, for optmat's value. The published calculation is 0.74 % low, which is recorded as the method's error for one electron | 2 |
| V13 | test | The absorption | $S(0)=N$ and $S(-2)=\alpha(0)$ | He⁺: 10⁻⁸. Ar⁺: with a completion, both within the stated uncertainties of $N$ and of $\alpha(0)$, which is the condition of its complex coverage (section 4.9); without one, an observation of how incomplete the cross-section is. Ne⁺: cannot be made | 7 |
| V14 | observation | The frequency dependence for an ion | A one-electron calculation of Ar⁺ in its curated potential, to be made | Whether $c$ is carried over, and the uncertainty factor of Ne⁺ and Ar⁺ | 3, when the calculation exists |
| V15 | test | The range of an ion's rate | The warning is raised for $\omega/I_p>0.225$ and not below; a neutral warns below 350 nm as today | Exact | 2, 3 |
| V16 | observation | The memory of terms | The rate of the third stage with the shares of the terms the second stage leaves, against the rate from the ground term | Q11, and the part of the uncertainty factor of section 4.5 | 4 |
| V17 | test | He⁺'s energy with the reduced mass | The NIST value | 3×10⁻⁴ relative: the size of the relativistic term, $(Z\alpha_\mathrm{fs})^2=2.1\times10^{-4}$, with a margin. The difference is 4.5×10⁻⁵ | 2 |
| V18 | observation | The static rate and the structure coefficient of Ne⁺ and Ar⁺ | A static calculation in the curated potential of each (section 5.3), and the script of section 4.3 for the coefficient, which must give $2/\sqrt3$ for hydrogen's 2p | The coefficient of section 4.3; the independent test of the static part of Ar⁺; whether Tong and Lin's constant holds for Ne⁺; and whether Ne⁺ leaves `provisional` | 3 |
| V19 | test | `hole_alignment` | The evolution of the six states of the hole under $\mathbf l\cdot\mathbf s$; the values 5/9 and 1/9 | 10⁻¹², rounding | 3 |
| V20 | observation | The cubic response of the ions | The neutrals of the same table against optmat's fits; the two calculations of the ions against each other | The absolute uncertainties of Q5 | 5 |
| V21 | test | One route for an aligned ion | The model built with `alignment=0.5` against half the sum of its `alignment_components`: the instantaneous rate, the cycle-averaged rate, the channel rates and the energy drain, at 270, 800 and 1030 nm and at fields from 0.3 to 2 $F_b$. The mixing routine alone on two synthetic orientations with a common static rate as $F^4$ and rates with the frequency as $F^2$ and $F^4$ | 10⁻¹², rounding: the model is the mixture by construction. The synthetic case must give 7/8 and not 6/7 (section 4.4). A test in a static field cannot tell the two orders apart and does not count | 3 |
| V22 | test | $W$ and $L$ by orientation | A direct sum over the channels of each bracket of (7), with their energies: $W$, $L$ and $L/W$ at $P_0=1$, 0 and 0.539 and at zero field, instantaneous and cycle-averaged; `energy_per_event` of the mixture against $L/W$ formed after the mixing | 10⁻¹² for the instantaneous values; 3×10⁻⁵, the accuracy of the class's quadrature over a cycle, for the cycle-averaged ones. At zero field $W$ and $L$ are zero and the energy per event is that of the lowest channel | 3 |
| V23 | test | `hole_motion` | With no loss, (9) at every delay. With loss, an integration of the six states of the hole. The average over the ions made against (11) for two bursts half a period apart, with $f_2$ from 0.01 to 0.6 | 10⁻⁸ for the first two, the accuracy of the integration. The third reproduces the errors of section 4.4 within a tenth of each and fixes `history_limit` (Q17) | 3 |
| V24 | test | The two coverages | A synthetic ion with a cross-section on an interval and two completions, both of which satisfy $S(0)=N$ and $S(-2)=\alpha(0)$: the cross-sections agree on the interval; the real parts differ by the analytic sum; `complex_polarizability` is NaN where no completion is recorded and finite where one is; the stated uncertainty of the real part covers the difference between the two; `absorption_cross_section` is the same in all three cases | 10⁻¹⁰ for the identities; the coverage is exact | 7 |

Nothing proposed is fitted to a measurement of an ion. The static factor of Ar⁺ was
fitted by its authors to their own calculation, which V6 reproduces and V18 tests.
Phase 6 has V11 as its check.
The observations V3, V10 and V14, and the static rates of V18, wait for data that do
not exist yet; the phases they are attached to can be merged without them, with the
status and `reasons` saying what has not been tested.

### 9. Documentation

- A manual page, *Ions of the rare gases*: the stages and their terms; the grades and
  the status each maps to; the scaling; the comparison of the two static corrections
  of Ar⁺ with the tabulated rates; the aligned ion, the motion of its hole and the
  channel table; the rate and the energy drain by orientation, the order of mixing
  and normalising, and the three ranges; the equation for the ions that remain and
  the limit of the average over the ions made; the band of the polarizability; the
  two coverages in the harmonic band; what is refused and why.
- {doc}`../ionisation_rates` and the theory chapter: the paragraph "The second
  electron" is replaced by a section on the stages, with the comparison of V9.
- {doc}`../ionisation`: the parameters of the ions, including the higher stages.
- {doc}`../nonlinear` and {doc}`../euv`: the ions' rows.
- {doc}`../propagation`: the ladder and the ions' models in the table of the surface,
  with an example.
- {doc}`../wanted`: the items of section 5.3.
- Gallery: the rates of the six stages of argon against intensity with their
  uncertainty factors; the rate of the second stage over the motion of the hole; the
  polarizability of Ar⁺ with its band beside the free electron's; He⁺ exact inside its
  band.

### 10. Compatibility and impact

- **Nothing existing changes value.** The neutral's rate, parameters and optics are
  untouched; V8 holds the first stage bit for bit.
- **The public surface grows**: `optmat.gas.ions`; `m` on `Channel`; `charge` on
  `from_parameters`; `alignment` on `ionisation_rate_model`; `alignment_components`
  and `alignment_range`; `cycle_averaged` on `energy_loss_rate`;
  `absorption_intervals` and `completion` on a model of the harmonic band; ion
  species accepted where only gases were. The snapshot of signatures records each.
- **New materials**: the multiply charged ions of neon and argon (Q1 for their names).
- **Vocabulary**: a quantity for a term's share of a rate channel if `level_energy`
  and the existing parameter kinds do not cover it.
- **Datasets change use, and new ones are extracted.** Tong and Lin's $\alpha$ of Ne⁺,
  marked `check`, becomes an input, and that of Ar⁺ stays a `check` with the
  contradiction of section 4.3 in its record. Zhang et al.'s coefficients for Ar⁺
  become an input. The coefficients computed in the two potentials are new datasets
  of optmat's own calculation, with their script. The ions' rows of Tarazkar et al.'s table, the
  static polarizabilities of the higher ions in `wang_2021` and the first even levels
  of Ne⁺ and Ar⁺ become datasets. The measured polarizability of Ar⁺, marked
  `reproduced`, enters an uncertainty. Each is a register entry.
- **Cost.** The rates are those of the first stage, a few times over. The exact He⁺
  polarizability is a sum and a quadrature, tabulated once.
- **For solprop.** A code that asks for one stage gets today's model. Seven things
  differ from what the request describes:
  - the rate of Ar⁺ is not calibrated by Tong and Lin's constant, as the request
    supposes: that constant is contradicted by the one-electron rates in hand, and
    the static part is a fit with no independent test (section 4.3);
  - for the second stage the model returns the rate and the energy drain of each
    orientation of the hole, mixed separately by (10); the as-made and averaged
    values are two points of a range and not its ends, and the average over the
    ions made holds while the share ionised again is below 0.1 (section 4.4);
  - in the harmonic band a cross-section gives absorption only. The complex
    polarizability of Ne⁺ is refused there, and that of Ar⁺ waits for a completion
    (section 4.9);
  - the probability that the hole lies along the field is a function of the time since
    the ion was made, not a constant; a consumer with a short pulse carries one
    complex number beside each population, or the five real numbers of (11) in
    place of the ion's population (section 4.4);
  - the request's model for Ne⁺ and Ar⁺ is one resonance through a static and an
    ultraviolet value. No ultraviolet value exists for Ne⁺, and the argon values at
    270 nm are one component of the tensor, so the band of section 4.7 is supplied in
    its place, and no value is interpolated for Ar⁴⁺;
  - the absorption of the higher argon ions from a named calculation is not delivered
    (section 4.9);
  - a driver below 350 nm is outside the range of the first stage of the neutral,
    which is today's model and warns; that range is not changed here.

### 11. Alternatives considered

- **One formula for every stage, with the ground-term energy and statistical
  weights**, the simplest extension. Rejected as the only offering: by the estimate of
  section 4.4 it differs from the rate of the ion as it is made by 2.4 to 4.7, and it
  takes the wrong energy from the field. The statistical ion remains available as
  `alignment="statistical"`.
- **A constant alignment only.** Rejected as the only offering: the hole moves on a
  time of 23 fs in Ar⁺, comparable with the pulses of interest, and the rate changes by
  a factor of three to six over that motion.
- **Fit the higher stages to measured yields.** Rejected: the intensities do not
  constrain the rates (section 4.5), and a fit would hide that.
- **Solve the ions' time-dependent Schrödinger equation in optmat.** Out of scope; the
  curated potentials and the reference yields are what optmat contributes to that.
- **Curate the plasma opacities as the ions' absorption.** Rejected: they are not
  properties of an ion (section 4.9).
- **One resonance through the static value and the value at 270 nm.** Rejected: the
  two are different components of the tensor for a P term, and for Ar³⁺, where they
  are the same quantity, the second is below the first (section 4.7).
- **An interpolated polarizability for Ar⁴⁺.** Rejected as a model: one of its two
  neighbours is the contradicted value. Q12 asks whether a bracket is worth offering.
- **A full dynamic polarizability for each ion from its own oscillator distribution**
  at the driver, as for the neutrals. Deferred: the lines of the open-shell ions and
  their strengths are a curation of their own. The band states what is known
  meanwhile, and phase 7 moves towards the full distribution.
- **The static polarizability at every wavelength.** Adequate in the infrared, and low
  by 6.5 % at 270 nm for Ar⁺ if the centre of the band is right; the band costs nothing.
- **A field for the grades.** Rejected: `status`, `reasons` and the uncertainty already
  say it, and two vocabularies of quality would have to be kept consistent.
- **Tong and Lin's constant as the static correction of Ar⁺.** Rejected as the
  default: it is 0.51 to 0.65 of the tabulated one-electron rates below the barrier
  (section 4.3). Kept by name for comparison.
- **The channel weights of (7) at a given $P_0$ handed to today's class as one list.**
  Rejected: the class normalises the sum over its channels, and the result is not the
  mixture of the two orientations at a finite frequency (section 4.4).
- **Only the two rates of the orientations, with one energy per event.** Rejected:
  the two orientations leave different terms, and the drain of a mixture is not
  fixed by its rate.
- **The complex polarizability wherever a cross-section exists, with the real part
  from the measured interval alone.** Rejected: the real part depends on strength
  outside the interval, and a coherent sum would use a phase nothing constrains
  (section 4.9).

### 12. Phases

Each phase can be merged alone; what a later one needs from an earlier is stated. The
checks of each are those of section 8, and the open questions each must settle are
named.

1. **Stages.** Materials for the multiply charged ions (Q1, Q6); the ionisation
   energies of stages three to six of neon and argon, the terms and fine structure of
   each residual ion and the first allowed line of each ion, from NIST;
   `charge_states` and `ionisation_stage`; the normalisation of the coefficients in
   `mironov_2025` settled; the manual's table. Settles Q1, Q6 and Q9.
2. **He⁺.** `charge` in the rate model and the range in $\omega/I_p$ (Q15); the rate by
   scaling; the exact polarizability below the first line as a registry model, and
   the oscillator distribution above it as functions of `optmat.gas.ions` until OEP
   10's registry form exists (phase 7); the static cubic response. V1, V2, V4, V5 for
   He⁺, V12, V15, V17; V3 when its calculations exist. Independent of phase 1.
3. **Ne⁺ and Ar⁺ rates.** Term channels, the sublevel on a channel and the alignment
   with `hole_alignment` and `hole_motion`; the structure coefficient computed in the
   curated potentials, first; then the static correction of each ion, chosen by V6
   for Ar⁺; the two orientations with their rates and drains, and the model as their
   mixture; `cycle_averaged` on `energy_loss_rate`. V6, V7, V8, V15, V18, V19, V21,
   V22, V23; V10 and V14 when their data exist. Settles Q2, Q3, Q4, Q14, Q16 and Q17,
   on the estimate if V10 has no data, and says so. Needs phase 1's term energies for
   two ions.
4. **The higher stages and the ladder.** The untested models; the comparison with
   measured yields, V9; the cost of dropping the memory of terms, V16. Settles Q11 and
   Q13, and the rates' part of Q5. Needs phases 1 and 3.
5. **Optics of the ions at the driver, where a static value exists.** The static
   polarizabilities of the higher ions extracted from `wang_2021`; the band models of
   Ne⁺, Ar⁺, Ne²⁺, Ne³⁺, Ne⁶⁺, Ar²⁺ and Ar³⁺; the cubic response, after the supplement
   of Tarazkar et al. has been requested. V5, V11, V20. Settles Q10 and the optics'
   part of Q5. Needs phase 1's first lines.
6. **The argon ions without a static value.** The values at 270 nm curated as
   comparisons, with Ar³⁺ recorded as contradicted; the single-value models of Ar⁵⁺
   and Ar⁶⁺; Ar⁴⁺ as Q12 decides. V11. Settles Q12.
7. **The harmonic band.** He⁺ exactly, as a registry model with both coverages; the
   absorption of Ar⁺ from the deposited cross-sections and of Ne⁺ from the measured
   ones, each with its excluded intervals and with no complex coverage; the
   completion of Ar⁺ and, if it passes V13, its complex coverage; the higher ions
   when a calculation is curated. V13, V24. Settles Q8 and Q18. Requires OEP 10's
   registry form, which is itself a draft, and the papers of section 5.3.

Phases 2 and 3 serve the first use, a driver that reaches the second stage. Q7 is
resolved in this document.

### 13. Open questions

Each question is settled in the phase section 12 names for it.

- **Q1. Names of the multiply charged ions.** `Ar2+` would read as the dimer cation
  beside the registry's `N2+`; repeated signs (`Ar++++++`) follow the two dications but
  do not scale. *Recommended:* `Ar+2` to `Ar+6`, with `Ar+` unchanged and the existing
  `N2++` and `O2++` kept. That leaves two spellings of a double charge in one registry,
  `Ar+2` and `N2++`; the alternative is to add `N2+2` and `O2+2` as the names and keep
  the old ones as aliases.
- **Q2. Channels by term, or the ground term only?** *Recommended:* by term for the
  second stage of neon and argon, where the shares are algebra and the energies
  spectroscopy; for the higher stages, by term with statistical parentage, `untested`.
  The ground term alone stays available for comparison.
- **Q3. The default alignment.** *Recommended:* `"averaged"`, $P_0=(2+3a)/9$, which is
  right for ions made over a time longer than the spin-orbit period and is the value
  least sensitive to the estimate of section 4.4; `alignment_range` gives the extremes
  of the free motion and the bound for any state of the hole. A code that follows
  pulses shorter than the period supplies $P_0(t)$, or integrates (11).
- **Q4. The many-electron factor of an ion.** For neutral neon and argon
  $N_\mathrm{eff}$ is half the number of electrons along the field; for helium, krypton
  and xenon it is not half. *Recommended:* $\eta=1/2$ on the whole of (7), so that
  $N_\mathrm{eff}=5/2$ with the weights of section 6, and the other choice, $\eta=1$,
  inside the uncertainty factor, until V10 decides.
- **Q5. The numbers of the uncertainties.** *Proposed, as judgements, each with its
  parts in `reasons`:*
  - *Rates.* He⁺: a factor 1.4 for $\gamma_\mathrm K\le2$, from the hydrogen comparison,
    with the factor 2.7 found above $\gamma_\mathrm K=2$ stated in `reasons`. Ar⁺: 2.5,
    beside 1.5 for neutral neon and argon, for the alignment as declared; the range
    over the motion of the hole is separate. Its static part contributes 1.4, the
    largest departure of the fitted factor from the table. Ne⁺: 3, of which a factor
    2 is the shortfall Tong and Lin's constant shows for Ar⁺ below the barrier.
    The later stages: 5, from $\eta$ (2), $S$ with $\alpha=9$ outside its fitted range
    (2, the shortfall found for Ar⁺) and the coefficient (2.2, what Hartree's formula
    misses for Ne⁺), which is 3.5 in quadrature, widened for the memory of terms until
    V16 gives its size.
  - *Polarizabilities.* The half-width of the band, combined with the spread of the
    static values in the record, not less than 2 %; 5 % for Ar⁺. Ar⁵⁺ and Ar⁶⁺: 20 %.
  - *Cubic responses, absolute, in atomic units.* Ar⁺ ±100; Ar²⁺ ±15; Ar³⁺ ±20; Ar⁴⁺ to
    Ar⁶⁺ ±4; Ne⁺ ±5; Ne²⁺ to Ne⁶⁺ ±1. For argon these are the disagreement between the
    two calculations, rounded up, and a quarter of the response where they agree. Neon
    has one calculation: half of the response for Ne⁺, as for Ar⁺, and ±1 for the
    small values of the higher ions.
- **Q6. Is the species the ion or the stage of the parent?** *Recommended:* the ion
  (strategy A), with the ladder for those who think in stages.
- **Q7. The centre of the band.** *Resolved:* the geometric mean of the two bounds of
  (8), from the static value, the first line and the number of electrons. The values
  at 270 nm are not used (section 4.7).
- **Q8. The higher ions' absorption.** *Recommended:* refuse it until a cross-section
  of each ion in its ground state is curated; do not publish the plasma opacities.
- **Q9. Krypton and xenon.** *Recommended:* out of this OEP. Their second energies and
  fine structure exist and krypton's ions are in the cubic-response table, but Tong and
  Lin give no constant for them and no polarizability of their ions is in hand.
- **Q10. The dispersion of the ions' cubic response.** *Recommended:* the static value,
  with a band that reaches the value at $\lambda_\mathrm{min}$ and a `support` that
  ends there; request the supplement before phase 5, and digitise the figures only if
  it cannot be had.
- **Q11. Should a stage accept the terms the previous one leaves?** The shares are
  computed already, and an ion in a singlet term cannot reach the ground term of the
  next ion (section 4.5). *Recommended:* the stage model accepts `initial_terms`, the
  shares of the terms of its initial ion, with the ground term as the default; the
  ladder passes nothing, and its `reasons` say so. V16 gives the size of what the
  default costs, and the recommendation is reviewed on it.
- **Q12. Ar⁴⁺, whose polarizability nobody has published.** Refuse it, or return the
  bracket between the static value of Ar³⁺ and the value of Ar⁵⁺, 3.0 ± 0.55 a.u.,
  `untested`? *Recommended:* the bracket, by name only, because a propagation through
  six stages otherwise has a hole at the fourth; the reason states that it is an
  expectation from the trend of the series.
- **Q13. What `model="default"` returns for an ion.** Today the default rate model is
  `validated`. *Recommended:* an ion's default is the model it has when that is
  `validated` or `provisional`; an `untested` model is never a default, is obtained by
  name, and enters the ladder only with `allow_untested=True`.
- **Q14. The share $a$, the coherence $g$ and the field.** *Recommended:* $a=0.95$ as
  the default of `hole_alignment`, with $a=1/(1+F/F_0)$ documented for a consumer that
  knows the field at which the ions were made; $g=1$ for neon and argon. The share for
  a neutral ionised by a few ultraviolet photons is not known. Whether the
  shift of the sublevels by the field stops the motion while the pulse is on, and what
  $g$ is for argon, are open: a density-matrix calculation of the kind Rohringer and
  Santra made for neon would answer both.
- **Q15. The range of an ion's rate in frequency.** *Recommended:* $\omega/I_p\le0.225$,
  argon's limit expressed in the scaled variable, for every charge above one. The
  neutrals keep 350 nm, which is the same number for argon and a stricter one for
  helium and neon.
- **Q16. The static correction of Ar⁺.** Tong and Lin's $\alpha=8$ fails V6 with every
  coefficient this proposal can justify, and Zhang et al.'s factor passes it only as
  the fit it is (section 4.3). *Recommended:* Zhang et al.'s factor with the
  coefficient computed in the potential, `provisional`, until the static calculation
  of V18 tests it; Tong and Lin's constant kept by name. Two things are open. Whether
  Tong and Lin's own rates of Ar⁺ agree with Zhang et al.'s, which their Fig. 2 would
  show. And whether the coefficient is the one of the far asymptote, as computed
  here, or one fitted nearer the barrier, as Tong et al.'s printed values for the
  neutrals appear to be: the two differ by 15 to 40 % in the rate for neutral argon
  and neon. Settled in phase 3.
- **Q17. The limit of the average over the ions made, and who integrates (11).**
  *Recommended:* `history_limit` of 0.1 in the share ionised again, from the two
  cases of section 4.4, reviewed when V23 has run more of them; `hole_motion` in
  optmat, so that a consumer does not derive the five-number form itself, with the
  integration left to the consumer. The alternative is to document (11) and ship
  nothing. Settled in phase 3.
- **Q18. The completion of Ar⁺, and whether to offer a real part at all.** A
  completion with pseudo-lines between 13.5 and 27.6 eV may leave an uncertainty of
  the real part as large as the real part near the threshold. *Recommended:* make
  it, record it, and publish the complex coverage only on the intervals where the
  spread over the admissible completions is below a stated fraction of the
  free-electron term, proposed as a quarter; elsewhere absorption only. For Ne⁺
  nothing is offered until a continuum above 71 eV and the lines are curated.
  Settled in phase 7.

### 14. References

Curated as source records unless marked (the record's id in brackets). References
marked † are in the library and were read for this proposal, but are not yet source
records; their citations are the library's.

1. X. M. Tong and C. D. Lin, "Empirical formula for static field ionization rates of
   atoms and molecules by lasers in the barrier-suppression regime," *J. Phys. B*
   **38**, 2593 (2005). doi:10.1088/0953-4075/38/15/001 [tong_2005]
2. Q. Zhang, P. Lan and P. Lu, "Empirical formula for over-barrier strong-field
   ionization," *Phys. Rev. A* **90**, 043410 (2014). doi:10.1103/PhysRevA.90.043410
   [zhang_2014]
3. A. Scrinzi, M. Geissler and T. Brabec, "Ionization Above the Coulomb Barrier,"
   *Phys. Rev. Lett.* **83**, 706 (1999). doi:10.1103/PhysRevLett.83.706 [scrinzi_1999]
4. M. V. Ammosov, N. B. Delone and V. P. Krainov, "Tunnel ionization of complex atoms
   and of atomic ions in an alternating electromagnetic field," *Sov. Phys. JETP*
   **64**, 1191 (1986). [ammosov_1986]
5. A. A. Mironov et al., "Strong-field ionization in particle-in-cell simulations,"
   arXiv:2501.11672v2 (2025). doi:10.48550/arXiv.2501.11672 [mironov_2025]
6. A. Kramida, Yu. Ralchenko, J. Reader and NIST ASD Team, NIST Atomic Spectra Database
   (version 5.12). doi:10.18434/T4W30F [nist_asd_2026]
7. U. Hohm and A. J. Thakkar, *J. Phys. Chem. A* **116**, 697 (2012).
   doi:10.1021/jp2094438 [hohm_2012]
8. K. Wang, X. Wang, Z. Fan, H.-Y. Zhao, L. Miao, G.-J. Yin, R. Moro and L. Ma, *Eur.
   Phys. J. D* **75**, 46 (2021). doi:10.1140/epjd/s10053-021-00054-2 [wang_2021]
9. M. Tarazkar, D. A. Romanov and R. J. Levis, "Nonlinear optical responses of multiply
   ionized noble gases: Dispersion and spin multiplicity effects," *Phys. Rev. A*
   **94**, 012514 (2016). doi:10.1103/physreva.94.012514 [tarazkar_2016]
10. D. M. Bishop and D. W. De Kee, "The frequency dependence of nonlinear optical
    processes," *J. Chem. Phys.* **104**, 9876 (1996). doi:10.1063/1.471752
    [bishop_1996]
11. L. L. Boyle, A. D. Buckingham, R. L. Disch and D. A. Dunmur, "Higher Polarizability
    of the Helium Atom," *J. Chem. Phys.* **45**, 1318 (1966). doi:10.1063/1.1727755
    [boyle_1966]
12. S. Augst, D. Strickland, D. D. Meyerhofer, S. L. Chin and J. H. Eberly, "Tunneling
    ionization of noble gases in a high-intensity laser field," *Phys. Rev. Lett.*
    **63**, 2212 (1989). doi:10.1103/physrevlett.63.2212 [augst_1989]
13. S. Augst, D. D. Meyerhofer, D. Strickland and S. L. Chin, "Laser ionization of noble
    gases by Coulomb-barrier suppression," *J. Opt. Soc. Am. B* **8**, 858 (1991).
    doi:10.1364/josab.8.000858 [augst_1991]
14. † Popmintchev et al., "Ultraviolet surprise: Efficient soft x-ray high-harmonic
    generation in multiply ionized plasmas," *Science* **350**, 1225 (2015), and its
    supplementary materials. doi:10.1126/science.aac9755
15. † Hassouneh et al., "Cooper minimum in singly ionized and neutral argon," *Phys.
    Rev. A* **98** (2018). doi:10.1103/physreva.98.043419
16. † Brown and van der Hart, "Influence of multiple ionization thresholds on harmonic
    generation from Ar⁺," *Phys. Rev. A* **86** (2012). doi:10.1103/physreva.86.063416
17. † Kjeldsen, "Photoionization cross sections of atomic ions from merged-beam
    experiments," *J. Phys. B: At. Mol. Opt. Phys.* **39**, R325 (2006).
    doi:10.1088/0953-4075/39/21/r01
18. † Schultze et al., "Spatially resolved measurement of ionization yields in the
    focus of an intense laser pulse," *New J. Phys.* **13**, 033001 (2011).
    doi:10.1088/1367-2630/13/3/033001
19. † Rohringer and Santra, "Multichannel coherence in strong-field ionization," *Phys.
    Rev. A* **79** (2009). doi:10.1103/physreva.79.053402
20. † Santra et al., "Spin-orbit effect on strong-field ionization of krypton," *Phys.
    Rev. A* **74** (2006). doi:10.1103/physreva.74.043403
21. † Brown and van der Hart, "Enhanced harmonic generation from Ar⁺ aligned with
    M=1," *Phys. Rev. A* **88** (2013). doi:10.1103/physreva.88.033419

The rate theory of the first stage, and the papers behind it, are cited through the
manual ({doc}`../user-guide/ionisation-theory`) and the register entries TC-655 to
TC-659 and TC-846 to TC-848. The papers of section 5.3 are named there by the works
that cite them and have no reference here, because none has been read.

## Part II — Implementation record

### Phase 1 — Stages

- **Scope:** Phase 1 of section 12, 2026-12-19, implemented by Opus 5.5 (AI) for John
  Travers, on `feature/oep-0011-stages`.
- **Delivered:**
  - From the NIST Atomic Spectra Database (version 5.12), queried 2026-12-19 and kept
    byte for byte in `data/external/nist_asd/` with their queries and checksums: the
    ionisation energies of Ne III to VI and Ar III to VI; the levels of He II, Ne III to
    VII and Ar III to VII; the lines from the ground level of He II, Ne II to VII and Ar
    II to VII. In `nist_asd_2026`, 51 datasets: the eight energies, the 26 levels of
    the ground configurations not yet curated, and the upper level of each ion's
    lowest dipole line from its ground level, with the lowest line that keeps the
    multiplicity where the first one changes it (TC-1098).
  - The materials `He+2`, `Ne+2` to `Ne+6` and `Ar+2` to `Ar+6` (Q1, Q6, Q9; TC-1100).
  - `src/optmat/gas/ions.py` (new): `charge_states`, `ionisation_stage` and the records
    `IonisationStage`, `IonLevel` and `StructureCoefficient` (TC-1101).
    `ionisation_stage(gas, stage).terms` holds the levels of the final ion's ground
    configuration for phase 3. No rate of a stage beyond the first.
  - The normalisation of `mironov_2025` settled: the table follows
    $\kappa^{3/2}$, and its coefficient is half of ADK's; its coefficients of Ar²⁺ to
    Ar⁶⁺ extracted (TC-1099).
  - Tests: `tests/gas/test_ions_stages.py`, `tests/test_mironov_2025.py`, and the
    stages' checks in `tests/test_nist_asd.py`.
  - The manual page {doc}`../ions`; the ions' parameters on {doc}`../ionisation`; the
    ladder on {doc}`../propagation`; the requests of section 5.3 on {doc}`../wanted`.
- **Deviations from the proposal:**
  - `He+2`, the bare nucleus, is a material too, so that the ladder names every
    population; section 6 names the ions of neon and argon only.
  - "The first allowed line" is read as the lowest electric-dipole line from the
    ground level whose upper level NIST does not mark as uncertain or relative. For
    Ne⁵⁺, Ne⁶⁺, Ar⁵⁺ and Ar⁶⁺ that line is an intercombination line, and the lowest line
    that keeps the multiplicity is held beside it; which one bounds the band of
    section 4.7 is phase 5's choice.
  - The structure coefficient of the second stage is left unset until phases 2 and 3
    choose one; stages three to six carry Hartree's formula, `untested`.
- **Decisions:** the stage's status (`provisional` where NIST marks an energy as
  semi-empirical or ab initio); the names (TC-1100).
- **Register entries:** TC-1098 to TC-1101.
- **Verification:** section 8 gives phase 1 no check of its own. Run: every stage's
  energy, final state and levels against NIST's kept files (to rounding); every level
  of the ground configurations and every first line re-derived from the kept files;
  the first stage's coefficient against the neutral's default rate model; Hartree's
  formula for the later stages; `mironov_2025`'s equation (11), its hydrogen row and
  its table read with $\kappa^{3/2}$ against Ammosov et al.'s formula and handbook
  value; the manual's tables against the module. All pass.
- **Checked against the primary:** the NIST values against the service's responses,
  which are themselves the primary; `mironov_2025`'s rows against the paper's table
  image. Not checked: the evaluations behind NIST's values.
- **Limitations:** NIST marks the energies of Ne³⁺, Ar²⁺, Ar³⁺ and Ar⁴⁺ as
  semi-empirical, with uncertainties up to 0.18 eV; Mironov et al.'s Hartree and ADK
  columns use an energy for Ar⁺ about 0.8 eV below NIST's (TC-1099); the removal of an
  s electron at the later stages is not described.
- **Open questions:** (1) whether `He+2` should be a material; (2) which first line
  bounds the band of the ions whose lowest line is an intercombination line; (3)
  whether a stage whose energy NIST marks should be `provisional`, or `validated` with
  NIST's uncertainty.
- **Handoff:** phase 3 reads the levels of Ne²⁺ and Ar²⁺ (and the fine structure of
  Ne⁺ and Ar⁺) from `ionisation_stage(gas, 2).terms` and `ionisation_stage(gas,
  1).terms`, and sets the second stage's coefficient. Phase 4 has Mironov et al.'s
  coefficients of Ar²⁺ to Ar⁶⁺ in ADK's normalisation (twice the table's) and the
  levels for V16. Phase 5 has the first lines in `nist_asd_2026`.

### Phase 2 — He⁺

- **Scope:** Phase 2 of section 12, 2026-12-19, implemented by Opus 5.5 (AI) for John
  Travers, on `feature/oep-0011-he-plus`.
- **Delivered:** `src/optmat/gas/ions.py` (new: the hydrogen-like energies and scaling,
  hydrogen's oscillator distribution, He⁺'s polarizability and the band of two sum
  rules, He⁺'s cubic response); `src/optmat/gas/ionisation_rates.py` (`charge`, the
  range in $\omega/I_p$, the ions' table and builder); `src/optmat/data/gas/ionisation_rates.toml`
  (`[ions."He+".default]`); `src/optmat/gas/models/registry.py` (`exact/He+`, ion
  species in `models` and `default_model`); `tests/gas/test_ions_hydrogenlike.py`;
  `tests/data/golden_models.json` (two records added, none changed) and
  `tests/data/public_api.json` (with `optmat.gas.ions` added to `tools/public_api.py`);
  `docs/ions.md` (He⁺'s sections), `docs/ionisation_rates.md`,
  `docs/user-guide/ionisation-theory.md`, `docs/propagation.md`, `docs/wanted.md`,
  `docs/gallery/dispersion/plot_he_plus_band.py`.
- **Deviations from the proposal:**
  - The uncertainty of `exact/He+` adds $2m_e/(M+m_e) = 2.7\times10^{-4}$ to
    relativity's $(Z\alpha_\text{fs})^2$: the induced dipole of the electron and
    nucleus about their centre of mass is the electron's times $1 + m_e/(M+m_e)$, so the
    polarizability exceeds the reduced-mass $(1+m_e/M)^3$ of section 4.2 by about
    $2m_e/M$. The value follows section 4.2; the term is in the uncertainty only
    (question 1 below). The cubic response's uncertainty treats it the same way.
  - `polarizability_uncertainty` of `exact/He+` returns a complex array, as the gases'
    models do, not OEP 10's uncertainty class, which does not exist yet.
  - `IonHyperpolarizability` is static: its `band` is the one exact value and its
    `support` infinite; the dispersion of hydrogen's $\gamma$ is not curated.
  - `optmat.gas.ions.ion_models` and `ion_default` hold the ions' polarizability
    models; `exact/He+` is reached through the registry like any other model, and an
    ion's model refuses `refractivity` and `refractive_index` (no equation of state).
  - `ionisation_rate_coverage` is unchanged: it lists gases.
- **Decisions:** Q15, $\omega/I_p \le 0.225$ for every charge above one, as
  recommended (TC-1102). Q13 for He⁺: its default is its validated model, and the
  builder refuses a default of an ion that is not validated or provisional (TC-1103).
  Q5 for He⁺: the factor 1.4 for $\gamma_K \le 2$, 2.7 above stated in `reasons`
  (TC-1103). The charge stays out of a neutral's identity record, so no digest moves
  (TC-1102).
- **Register entries:** TC-1102 to TC-1105.
- **Verification:** V1 (1e-12, four wavelengths and static), V2 (TC-833's ranges
  reproduced; the exact-ratio model gives hydrogen's yields to 1e-10), V4 (the three
  sums to 1e-8, line strengths against radial integrals to 1e-10), V5 for He⁺ (inside
  the band from 2000 to 101 nm, 0.53 to 0.55 of the way up), V12 (exactly), V15 (an ion
  warns above 0.225 and not below; a neutral keeps 350 nm), V17 (4.5e-5 against NIST);
  the default of He, Ne and Ar at 800 nm pinned bit for bit, and every model of every
  gas checked bitwise against the class before the change. V3 not run: its
  calculations do not exist.
- **Sources checked:** Boyle et al.'s fourth-order energy of hydrogen and Tarazkar et
  al.'s Table II against the library's copies (TC-1105); NIST's ionisation energy of
  He⁺ and CODATA's alpha-particle mass through their curated record and scipy. The
  formulas (4) have no source in hand; they are derived and tested, and listed in
  {doc}`../wanted`.
- **Limitations:** He⁺'s rate is untested at 280 nm to 1 µm (hydrogen at 1.1 to
  4.1 µm); the polarizability stops at the first line; the cubic response is static.
  The other ions raise `UnavailableModelError` for the rate, the polarizability and
  the cubic response.
- **Open questions:**
  1. Should `exact/He+` carry the $2m_e/M$ of the dipole about the centre of mass in
     its value (it is in the uncertainty)? For the maintainer; it moves no recommended
     value of a gas.
  2. `nist_asd_2026/ie_He_II` is marked `use = "check"` but is now a model's input;
     should its record say `input`? For the curation of phase 1 or the maintainer.
- **Handoff:** phase 7 builds He⁺'s harmonic-band registry form on
  `hydrogen_like_lines` and `hydrogen_like_cross_section`. Phases 3 and 4 add ions to
  `[ions]` in `ionisation_rates.toml`; `_build_ion` knows only the form `hydrogen-like`
  and will need a form for the many-electron ions. `polarizability_band` is the band
  of phase 5.

### Phase 3 — Ne⁺ and Ar⁺ rates

- **Scope:** Phase 3 of section 12, 2026-12-19, implemented by Opus 5.5 (AI) for John
  Travers, on `feature/oep-0011-ion-rates`. Argon and neon both delivered.
- **Delivered:** `tools/ion_structure_coefficients.py` and the file it writes,
  `src/optmat/data/gas/ion_structure.toml`; `src/optmat/gas/ions.py` (a section of its
  own: `computed_structure_coefficient`, `p_hole_channels`, `alignment_probability`,
  `spin_orbit_splitting`, `hole_alignment`, `hole_motion`, `HoleMotion`,
  `DEFAULT_SHARE`, `HISTORY_LIMIT`, `ALIGNMENT_NAMES`; the second stage's coefficient in
  the stage records); `src/optmat/gas/ionisation_rates.py` (`Channel.m`,
  `energy_loss_rate(..., cycle_averaged=False)`, the `alignment` and `share` of
  `ionisation_rate_model`, the builder's form `term-channels`, and a section of its own:
  `AlignedIonisationRateModel`, `AlignmentComponents`, `AlignmentRange`,
  `ionisation_ladder`); `src/optmat/data/gas/ionisation_rates.toml` (`ions."Ar+"`:
  `default`, `tong-lin`, `ground-term`; `ions."Ne+"`: `default`);
  `tests/gas/test_ion_rates_structure.py`, `tests/gas/test_ion_rates_mixture.py`,
  `tests/gas/test_ion_rates_hole.py`; `tests/gas/test_ions_stages.py` and
  `tests/gas/test_ions_hydrogenlike.py` (two tests that assumed no Ne⁺ rate and no
  second-stage coefficient, updated); `tests/data/public_api.json`; `docs/ions.md` (the
  stage table regenerated, three sections of its own), `docs/ionisation_rates.md`,
  `docs/propagation.md`, `docs/wanted.md`.
- **Deviations from the proposal:**
  - The aligned ion is `AlignedIonisationRateModel`, a subclass of
    `IonisationRateModel` with `alignment`, `share` and `orientations` (the two brackets'
    channels); its `orientation_models` are the two component models of section 6, and
    every rate is their mixture. Beyond section 6 it has `with_alignment` and
    `from_orientations`; `optmat.gas.ions` has `computed_structure_coefficient`,
    `p_hole_channels`, `alignment_probability` and `spin_orbit_splitting`.
  - `ionisation_ladder` gives the first two stages and refuses more; it has no
    `allow_untested` yet, since no stage up to the second has an untested default and
    the argument would do nothing (phase 4 adds both).
  - Each channel's energy is the lowest level of its term (³P₂, ¹D₂, ¹S₀), as section
    4.4's estimate takes them; the ³P fine structure is left out (question 7).
  - The rate model holds one $C_l$ for every channel, the class's convention for the
    neutrals' two levels, where the estimate of section 4.4 held $C_{\kappa l}$ equal
    (question 6).
  - The computed coefficients are a data file written by a script and checked by a test,
    not a source record.
  - With `cycle_averaged=True`, `AlignmentComponents.channel_rates` splits each
    orientation's cycle-averaged rate by each channel's share of a cycle's events; the
    proposal does not define them.
  - `circular_rate` refuses a model whose channels have $m \ne 0$ (Ne⁺, Ar⁺).
  - The comparison model `ground-term` of Q2 keeps the channels by sublevel with every
    term at the ground term's energy.
  - The ion models are not in `tests/data/golden_models.json`, as He⁺'s rate is not.
- **Decisions:** settled on the estimate, V10 having no data. Q2: by term, with
  `ground-term` for comparison. Q3: `"averaged"` by default. Q4: $\eta = 1/2$,
  $N_\mathrm{eff} = 5/2$. Q14: $a = 0.95$, $a = 1/(1+F/F_0)$ documented, $g = 1$. Q16:
  Zhang et al.'s factor with the computed coefficient for Ar⁺, provisional; Tong and
  Lin's $\alpha = 8$ kept as `tong-lin`, `untested`; Ne⁺ Tong and Lin's $\alpha = 8$,
  provisional. Q17: `history_limit` 0.1, `hole_motion` in optmat. Q5 for the rates of
  Ne⁺ and Ar⁺: 3 and 2.5. V6 passed for Zhang et al.'s factor (as the reproduction of a
  fit) and failed for Tong and Lin's, as section 4.3 expected.
- **Register entries:** TC-1140 to TC-1142.
- **Verification:** V6 (Zhang et al.'s factor 1.39 at 0.58 $F_b$, where the factor is
  0.933 and the bare formula 1.49 times the table, and 0.82 to 0.95 to 3.07 $F_b$, inside
  1.5; the factor is held at one below 0.555 $F_b$, 0.0716 a.u., the lower root of its
  polynomial; Tong and Lin's 0.65, 0.57, then 0.62 to 0.86 to 2 $F_b$,
  outside; the formulas and a one-channel model agree to 1e-12); V7 (1e-12; the
  coefficients also derived in the test, independently of the Clebsch-Gordan
  coefficients and of (7), from the fifteen two-hole determinants with $L^2$ and $S^2$
  built from the one-particle operators, for every sublevel and spin of the hole; and
  9 : 5 : 1 for each $|m|$ at $P_0 = 1/3$); V8 (the
  ladder's first stage is today's model, its digest and its rates identical, at 800 and
  1030 nm and statically; the neutrals' pinned rates untouched); V15 (199 and 135 nm, one
  warning); V18's script (hydrogen's $2/\sqrt3$ to 3e-14; the data file recomputed by a
  test; Ar⁺'s $|C_{\kappa l}|$ 0.63 of the handbook's standard uncertainty above its
  value, Ne⁺'s at the edge, 0.97 below); V19 (1e-12 against the six states); V21 (1e-12 at 270, 800 and 1030 nm, 0.3 to
  2 $F_b$; the synthetic case 7/8, the other order 6/7); V22 (static against direct sums
  to 1e-12; at 800 nm against sums of the public formulas with an independent
  quadrature, 3e-5; zero field); V23 (1e-8 without and with loss; the two burst cases of
  section 4.4 reproduced within a tenth of each figure or its printed rounding;
  `history_limit` fixed at 0.1, where the average is within 4 %). The estimate of
  section 4.4 is reproduced from the channel table to its printed digits. V10, V14 and
  V18's static rates not run: their data do not exist. Tests that compare the code with
  a transcription of its own formula: `test_the_coefficients_are_equation_7` and
  `test_the_weights_are_equation_7_over_five` (against (7) as printed, now also
  against the determinants), `test_a_statistical_ion_against_a_direct_sum` (the sum
  over (7) as printed, with the same public one-electron formulas); the direct sums of
  V22 and the estimate of section 4.4 take the code's own `p_hole_channels` and test
  the mixing and the summation, not the coefficients. The cycle-averaged drain and the
  cycle-averaged channel rates are pinned at 1e-12 to values recorded before the
  restructuring that evaluates each channel sum once.
- **Sources checked:** the potentials, the static corrections and Zhang et al.'s Tables
  X and XI through their curated records; the handbook coefficients
  (`ammosov_1986/handbook_Ne+`, `handbook_Ar+`) and Tong, Zhao and Lin's printed
  coefficients through theirs. No paper was read anew; the one published ratio of
  sublevel yields of Ar⁺ is cited from section 4.4.
- **Limitations:** the dependence on the alignment is uncalibrated (V10); the frequency
  dependence of the ions is carried over from argon untested (V14); Ne⁺'s static
  correction is untested (V18); the ³P fine structure of the next ion, the coupling of
  the channels by the field and the field's splitting of the sublevels are left out.
  The ion's own fine structure is left out of the energies: the second stage counts
  from ²P₃/₂ whatever level the ion is in, while the first stage charges
  $I_p + \Delta$ for ²P₁/₂, so two stages over-count at most $\Delta/3$ per doubly
  ionised atom, 0.059 eV for argon and 0.032 eV for neon. `hole_motion` makes every
  ion with full coherence, $g = 1$, as section 4.4 keeps for (11); `hole_alignment`
  takes `coherence`. The uncertainty factors do not cover every part at its extreme
  together (question 11). The cycle-averaged drain of Ar⁺ costs about 2.3 ms a field
  (question 12). `ionisation_ladder` stops at the second stage.
- **Open questions:**
  6. Should the channels of an ion hold $C_{\kappa l}$ equal, as the estimate did, rather
     than $C_l$? At the channels' energies $|C_{\kappa l}|^2 = C_l^2/\kappa^{2n^*+1}$
     of ¹D and ¹S is 0.920 and 0.831 of ³P's for Ar⁺ (0.928 and 0.862 for Ne⁺): the
     model's channels are 8 % and 17 % slower than with $C_{\kappa l}$ equal, as section
     4.4 says, and equal $C_{\kappa l}$ would make them 8.7 % and 20.3 % faster (Ne⁺
     7.7 % and 16.1 %). No recommended value of a gas moves either way.
  7. Should a term's channel take the centroid of its fine structure (0.07 eV above ³P₂
     in Ar²⁺) rather than its lowest level? And the ion's own: should the second stage
     count from the level the ion is in, so that the ²P₁/₂ ions the first stage makes
     (about a third: 0.29 of the events for argon at 3×10¹⁰ V/m and 800 nm) are not
     charged $\Delta$ twice, at most $\Delta/3$ per doubly ionised atom (0.059 eV Ar,
     0.032 eV Ne)? That needs the second stage's rate by level of the ion, which the
     model does not have.
  8. `zhang_2014/tableXI_Ar+` and `tong_2005/alpha_Ne+` are `use = "check"` and now a
     default's inputs, as `ie_He_II` (question 5's kind); should their records say so?
  9. The class's consistent averaging makes the average of the instantaneous rate over a
     cycle equal the cycle-averaged rate only to about 1 %; the cycle-averaged drain is
     therefore the cycle-averaged rate times the ratio of the two averages, as section
     4.6 defines it, not the average of the instantaneous drain. Is that the definition
     a consumer wants?
  10. V23's bursts are rectangular, with equal births in the two bursts of the second
      case; the proposal does not say. The figures of section 4.4 are reproduced with
      these choices.
  11. Q5's factors, kept as given, do not cover their parts at their extremes together.
      Ar⁺: 2.5 holds the static part's 1.4 and 1.8 for the rest; $\eta = 1$ (Q4) doubles
      the rate, and with the static part low (0.82 of the table) the two give 2/0.82 =
      2.4, which leaves 1.02 for the frequency dependence and the alignment. Ne⁺: 3 holds
      the shortfall of 2 and 1.5 for the rest; the shortfall and $\eta = 1$ both put the
      model low, 2 × 2 = 4, or 2/0.57 = 3.5 with Ar⁺'s ratio at 0.95 $F_b$. The
      `reasons` now say so. Should Q4's "$\eta = 1$ inside the uncertainty factor" be
      read as alone, or should the factors widen? Taken with every part at the
      extreme that puts the model low, they would be about 4.4 for Ar⁺ (2 × 1/0.82 ×
      1.8) and 6 for Ne⁺ (2 × 2 × 1.5).
  12. The cycle-averaged drain of Ar⁺ costs about 2.3 ms a field: 0.45 s for 200
      fields, beside 4 ms for the cycle-averaged rate and 23 ms for neutral argon's
      drain. Each channel's average over a cycle takes its own nodes, scaled by its own
      slope (TC-828), and each instantaneous rate needs its own average over a cycle
      under the consistent averaging, so the work is nested and not repeated.
      Evaluating each channel sum once gained 3 % (0.468 to 0.455 s);
      `alignment_components(..., cycle_averaged=True)` now forms the drains from the
      channel rates it has, which halves it (0.908 to 0.457 s for 200 fields). One node set per
      orientation would be 4.3 times faster (0.107 s) but moves the cycle-averaged
      channel rates by up to 2.6e-4 and the drain by 1e-6, so it was not taken. Should
      it be, as a change of the quadrature?
- **Handoff:** phase 4 extends `ionisation_ladder` beyond the second stage, adds
  `allow_untested`, and builds the higher stages, whose ions are taken with statistical
  sublevels; `p_hole_channels` gives the p⁵ shares only. Phase 5 edits other sections of
  `optmat.gas.ions` and `docs/ions.md`; this phase's are under their own banners and
  headings. The Ar⁺ and Ne⁺ rates are `AlignedIonisationRateModel`; `Channel.m` is
  dropped from identity records when zero, so no neutral's digest moved.

### Phase 4 — The higher stages and the ladder

- **Scope:** Phase 4 of section 12, 2026-12-20, implemented by Opus 5.5 (AI) for John
  Travers, on `feature/oep-0011-ladder`. Argon and neon both delivered; V9 for argon
  only.
- **Delivered:** `src/optmat/gas/ions.py` (a section of its own: `p_shell_terms`,
  `p_shell_ground_term`, `p_shell_channels`, the parentage of p^n from Slater
  determinants); `src/optmat/gas/ionisation_rates.py` (`initial_term` on
  `ionisation_rate_model`, the refusal of an ion's default when its models are untested,
  `allow_untested` and up to six stages on `ionisation_ladder`, and a section of its
  own: the form `statistical-terms`, `HIGHER_STAGE_MODEL`); `src/optmat/data/gas/ionisation_rates.toml`
  (`ions."Ne+2"` to `"Ne+5"` and `"Ar+2"` to `"Ar+5"`, one model `tunnelling` each,
  with reasons); `src/optmat/vocabulary.py`, `src/optmat/datasets.py`, `docs/data.md`
  and `docs/the-data/quantities.md` (the quantity `ionization_yield_profile`, the
  abscissa `position`); `src/optmat/data/sources/schultze_2011.toml`,
  `tools/extract/schultze_2011.py` and six data files; `tools/extract/_figure.py` (a
  group-library original accepted as a path); `tools/ladder_yields.py` (V9);
  `tests/gas/test_ion_rates_ladder.py`, `tests/gas/test_ion_rates_v9.py`;
  `tests/gas/test_ion_rates_mixture.py` and `tests/gas/test_ions_hydrogenlike.py` (two
  refusals that assumed no later-stage rate, updated); `tests/data/public_api.json`;
  `src/optmat/data/catalogue_index.json`; `docs/ions.md` (a section of its own, and the
  refusals and the ladder paragraphs), `docs/ionisation_rates.md`,
  `docs/user-guide/ionisation-theory.md` (the paragraph on the second electron),
  `docs/propagation.md`, `docs/wanted.md`;
  `docs/gallery/ionisation/plot_ion_ladder.py`; `changelog.d/oep-0011-ladder.added.md`.
- **Deviations from the proposal:**
  - Q11 asks for `initial_terms`, the shares of the terms. The model takes one
    `initial_term` instead: a model has one set of channels, and a population in several
    terms ionises at the sum of each term's model times its share, which the caller
    forms; its energy per event is the mixed drain over the mixed rate, not the mean of
    the terms' energies per event (section 4.4), as the docstring and the manual say.
    The ladder passes none.
  - V9 compares with Schultze et al.'s yields across a focus only. Augst et al.'s
    appearance intensities at 1053 nm are not used: they are printed only as figures of
    a scanned page, the threshold is a count of ten ions, which depends on the focal
    volume and the density, and the absolute intensity is uncertain by a factor 2. The
    paper is named on the *wanted* page for a tabulated form.
  - Section 10 foresaw a quantity for a term's share of a channel; none was needed (the
    shares are computed). A quantity for yields resolved in space was needed instead,
    `ionization_yield_profile` with the abscissa `position`, rather than widening
    `ionization_yield`, which is defined against intensity.
  - Part I's V9 row says the check "can reject a stage whose rate is wrong relative to
    its neighbours by more than the factor". That is not demonstrated, and the numbers
    suggest it cannot: with the focus refitted, scaling one stage's rate by 5 or 0.2
    moves the rms of the shares from 0.045 to between 0.046 and 0.066, and dividing the
    rates of stages 3 to 6 by 5 fits better (0.044). Part I is not edited.
- **Decisions:** Q13 as recommended: the later ions have no `default`; asking for one
  raises `UnavailableModelError`, naming the model `tunnelling`, which is obtained by
  name; the ladder includes stages 3 to 6 only with `allow_untested=True`. Q11 as
  recommended apart from the deviation above; V16 gives its size. Q5, the rates: the
  factor 5 is kept. Its parts, $\eta$ 2, $S$ 2, the coefficient 2.5 (the worst of
  argon's ions against Mironov et al.) and the memory of terms 1.21 (V16), make 3.9 in
  quadrature; at their extremes together they make 12. The parts are one-sided (the
  model is more likely low than high), which a sum in quadrature does not express, and
  the factor is not symmetric about the model; the reasons, the manual and TC-1159 say
  so, and the choice is open (question 6). Section 4.5 as
  written: NIST's energies and terms, Hartree with $l^*=n^*-1$, $\alpha=9$, parentage
  shares for a statistical ground term, $\eta = 1/2$, the frequency factor carried over,
  the s electron left out. `alignment` and `share` are refused for the later ions and go
  to the second stage only in the ladder.
- **Register entries:** TC-1158 to TC-1162 (the models' `reasons` cite OEP sections
  only, so renumbering moves no digest). The reasons are part of a model's identity:
  their revision after review (the factor's asymmetry, V16's scope) changed the digests
  of the eight later ions' models, all new in this phase, and of no other.
- **Verification:**
  - Parentage: each term's projector has trace (2S + 1)(2L + 1) and the terms hold
    C(6, n) determinants, p^n and p^(6-n) alike; the coefficients sum to n, with
    |m| = 1 twice m = 0; the sum over initial terms weighted by their sizes is the
    number of holes times the final term's size; for p⁵ they equal phase 3's
    `p_hole_channels` averaged over the hole (rounding only). Every coefficient of p¹ to
    p⁶ equals n times a squared coefficient of fractional parentage written out in the
    test and derived by hand in its comment (stretched states and the sum rule); no
    table of them is in the group library.
  - The models: untested, charge q, $N_\text{eff} = n/2$, Hartree, $\alpha = 9$,
    factor 5; each channel at NIST's lowest level of its term, the lowest at the
    stage's energy; the static rate against the channel sum written out with the public
    one-electron formulas, 1e-12, for Ar²⁺, Ar⁵⁺ and Ne³⁺; `initial_term` moves each
    channel by the term's energy and drops 4S for ¹D; the refusals.
  - V8: the ladder's first stage equals `ionisation_rate_model` of the neutral, its
    digest and its rates bit for bit, with six stages and `allow_untested=True`; the
    second equals the ion's model at the alignment asked.
  - V15: each of the eight later stages warns above $\omega/I_p = 0.225$ and not below,
    its limit $2\pi\hbar c/(0.225\,I_p)$ from NIST's energy: 135.27, 92.49, 73.63 and
    60.36 nm for Ar²⁺ to Ar⁵⁺, 86.88, 56.70, 43.65 and 34.89 nm for Ne²⁺ to Ne⁵⁺.
  - V16 (an observation): at 800 nm, the third stage's rate from the terms the second
    leaves (its cycle-averaged channel rates, at each alignment) over the rate from the
    ground term, 0.88 to 1.19 for argon at 0.08 to 0.3 a.u. and 0.83 to 1.14 for neon at
    0.15 to 0.5 a.u.; a factor 1.21 at most. It takes the second stage's shares of the
    terms and the third stage's rates at the same field, whereas in a pulse the ion is
    made at lower fields than those at which it ionises again; and it is computed for the
    third stage only, as the reasons of Ar³⁺ to Ar⁵⁺ and Ne³⁺ to Ne⁵⁺ say. The table is
    in the manual, and the test checks the page against it.
  - V9 (an observation): `tools/ladder_yields.py` solves the six stages' rate equations
    at 780 nm over a sin² envelope of 48 fs FWHM and a Gaussian focus averaged over the
    detection cylinder, and fits the peak intensity and the FWHM (61 × 45 grid) to the
    shares of Ar⁺ to Ar⁶⁺ at 40 positions: 1.61e16 W/cm², 14.0 µm, rms 0.045. The
    ladder at the authors' fitted focus gives 0.173; that is not their ADK model's
    misfit. The outer maxima of Ar⁺ to Ar³⁺ fall within 1 µm of the measured ones, no
    closer than the data's own asymmetry (Ar⁺ at −14 and +17 µm, averaged to 15.5).
    Ar⁴⁺ misses: 2.0 against 5.0 µm (itself a plateau), and 0.27 against 0.18 of the
    ions at the centre. Ar⁶⁺ misses: Ar⁵⁺/Ar⁶⁺ at the centre is 8.58 against 4.07, a
    factor 2.1, with the sign and size of the low Hartree coefficient of Ar⁵⁺ (0.40 of
    Mironov et al.'s in the rate); with Ar⁵⁺'s rate doubled and the focus refitted, 4.15
    (rms 0.040). `tools/ladder_yields.py --perturb` refits the focus with rates scaled:
    the profiles do not tell the rates apart at the factor 5 (the table is in the manual
    and TC-1162; the outer maxima move by up to 3 µm). For a Gaussian focus
    $r_q^2 = (w^2/4\ln 2)\ln(I_0/I_{\mathrm{sat},q})$, so the fitted $I_0$ and $w$
    absorb a common scale and stretch of the rates. The one sensitive number,
    Ar⁵⁺/Ar⁶⁺ at the centre, is the one that disagrees.
  - Tests independent of the code's own output: the parentage coefficients (derived by
    hand), the channel sum against the public one-electron formulas, V8's equality with
    `ionisation_rate_model`, V15's limits from NIST's energies, and the integrator
    against two closed forms (one stage with a rate going as the field squared, exactly;
    two equal stages, $W e^{-W}$, to 1e-3). Pinned to the code's or the tool's own
    output, as regression checks: the two V16 tests (the table and the page), the fitted
    focus and its numbers, the held shares, the doubled-rate ratio and the stages 3 to 6
    row of the perturbation table; `test_a_later_stage_against_a_direct_sum` tests the
    assembly of the channels only.
  - No existing model or golden record moved: the ion models are not in
    `golden_models.json`, no registry model was added, and the test files of phases 1 to
    3 pass unchanged apart from the two refusals named above. Run on this machine:
    those single test files with `-n 0`, the two modules' doctests, the snippets of the
    edited pages, the light tests of `tests/test_extraction.py`,
    `tests/test_catalogue_index.py` and `tests/test_package.py`; `ruff check` and
    `ruff format --check` on the repository, `basedpyright`, `numpydoc lint` of the
    package, `codespell`, `reuse lint`, `changelog-check`. Not run: the full suite, the
    library lane (the fresh extraction of `schultze_2011` against its files),
    coverage, the docs build.
- **Sources checked:** Schultze et al. (2011), pdf pp. 2 to 7, read in the group
  library, every quoted phrase confirmed, Figure 2 read from the original's vector
  drawing with its ticks (all read, the −20 µm tick within the frame's path) and labels
  checked, and the points overlaid on the page rendered at 6× (every marker crossed,
  within 0.016 pt). Their "1 to 35" for Ar⁺ to Ar⁵⁺ at the centre (p. 7) does not say
  from which measurement; the curated profile gives 1 to 28 at x = 0 and 1 to 24 over
  ±2 µm. Unresolved; Figure 1(b), not curated, may be its source. Mironov et al.'s coefficients and NIST's
  levels through their existing records, not re-read. Tong and Lin's suggestion of
  $\alpha = 9$ and Hassouneh et al.'s share of s-electron removal through section 4.3
  and 4.5 of this proposal and the `tong_2005` record, not re-read. Augst et al.'s
  records read; their papers not re-read.
- **Limitations:** the later stages are untested: no calculation or measurement of
  any of them tests a rate. V9 does not tell the rates apart at the factor 5, since
  the fitted focus absorbs a common scale and stretch; at the fitted peak the third stage passes twice its
  barrier-suppression field with 23 % of the atoms still Ar²⁺, so at the centre of the
  focus its rate is held. Neon has no measured yields. The ion is taken statistical in
  its ground term at every stage after the second; the term history and the alignment
  are forgotten (V16 sizes the first only, for the third stage). Fine structure, the s
  electrons and Ar⁶⁺'s and Ne⁶⁺'s further ionisation are left out.
- **Open questions:**
  1. Q11: is one `initial_term` per model acceptable, or should the model take the
     mapping of shares the question names?
  2. Q5: Hartree's coefficient is low for every argon ion, 0.70 to 0.40 of Mironov et
     al.'s Hartree-Fock value in the rate. Should argon's later stages take Mironov et
     al.'s coefficients (now `check`), which would raise their rates by 1.4 to 2.5, and
     narrow the factor? V9's one sensitive number bears on it: the last stage is low by
     a factor 2.1, with the sign and size of Ar⁵⁺'s coefficient (0.40), and doubling that
     rate brings the ratio to 4.15 against 4.07. That changes untested models only, but
     it is a change of value, so it is not made here.
  3. V9: is the row run with argon alone, or partly run until neon's yields are found?
     And is a raster reading of Augst et al.'s Figure 2, a scanned page, wanted for a
     second wavelength?
  4. The names of the new quantity and abscissa, `ionization_yield_profile` and
     `position`: accepted, or should `ionization_yield` be widened?
  5. Where a later stage's rate is held above twice its barrier-suppression field (the
     third stage at the centre of Schultze et al.'s focus), should the ladder say so
     beyond the model's warning, or should the range of $\alpha = 9$ be reconsidered for
     the later stages?
  6. Q5, the factor: it is not symmetric about the model, whose named parts all point
     low, and their product is 12. Adopt Mironov et al.'s coefficients (question 2),
     state an asymmetric factor, or widen it? The maintainer's decision; the factor
     stays 5 here.
  7. V9: since the profiles do not discriminate at the factor, should Part I's V9 row
     be reworded at the next revision, or another measurement (absolute yields against
     a measured intensity) be sought for the later stages?
- **Handoff:** the ladder is complete for helium, neon and argon. The later ions'
  models are of the form `statistical-terms`, built from the stage records and
  `p_shell_channels`; a calibration, if one comes, replaces `tunnelling` or adds a
  `default` beside it. `tools/ladder_yields.py` can rerun V9 for another ladder or
  another dataset of the same quantity. This phase's code is under its own banners in
  `optmat.gas.ions` and `optmat.gas.ionisation_rates`, and its manual text under its own
  heading.

### Phase 4, continued — Mironov et al.'s coefficients for argon's later stages (2026-12-22)

- **Scope:** the maintainer's decision of 2026-12-22 on phase 4's open questions 2 and
  6, implemented by Opus 5.5 (AI) for John Travers on
  `feature/oep-0011-mironov-coefficients`. Argon's later stages only; neon's, the
  neutrals', He⁺'s, Ne⁺'s and Ar⁺'s models do not change. It also records the
  maintainer's decision on phase 3's open question 6, which changes nothing.
- **Delivered:** `src/optmat/gas/ions.py` (the stage records of argon's stages 3 to 6
  read Mironov et al.'s coefficient from the curated dataset and refuse any other);
  `src/optmat/gas/ionisation_rates.py` (`structure = "hartree_scaled"`, and the check
  that a later stage's configuration names the stage record's coefficient);
  `src/optmat/data/gas/ionisation_rates.toml` (`ions."Ar+2"` to `"Ar+5"`: structure,
  description, status reason and reasons); `src/optmat/data/sources/mironov_2025.toml`
  (notes only) and `src/optmat/data/catalogue_index.json`;
  `tests/gas/test_ion_rates_ladder.py`, `tests/gas/test_ions_stages.py`,
  `tests/gas/test_ion_rates_v9.py`, `tests/test_mironov_2025.py`,
  `tests/test_ionisation_contracts.py`; `docs/ions.md`, `docs/ionisation_rates.md`,
  `docs/user-guide/ionisation-theory.md`, `docs/wanted.md`,
  `docs/gallery/ionisation/plot_ion_ladder.py` (its text);
  `changelog.d/oep-0011-mironov-coefficients.changed.md`.
- **Deviations from the proposal:**
  - Section 4.5 gives the later stages Hartree's formula with $l^*=n^*-1$, since no
    potential of these ions is curated. Argon's now take Mironov et al.'s Hartree-Fock
    coefficient of the 3p orbital (`mironov_2025`, Table III, the exact column), twice
    the printed value in ADK's normalisation (TC-1099): 1.684, 1.752, 1.544 and 1.378
    for Ar²⁺ to Ar⁵⁺, where the formula gives 0.84, 0.71, 0.67 and 0.63 of them. Part I
    is not edited.
  - Mironov et al. give one coefficient per ion. The model keeps the formula's
    dependence on each channel's energy and multiplies it by the one factor that makes
    it their value at NIST's energy of the stage (1.194, 1.414, 1.494, 1.576). The
    proposal has no rule for this.
- **Decisions:**
  - Phase 4's open question 2 (Q5, the coefficient): adopted, by the maintainer. The
    rates of Ar²⁺ to Ar⁵⁺ rise by 1.425, 2.001, 2.232 and 2.485 at every field and
    wavelength; phase 4's estimate of 1.4 to 2.5 holds. The ratio is the same
    everywhere because one constant multiplies every channel's $|C|^2$ and nothing else
    in the formula changes. The models stay `untested`, with no default.
  - Phase 4's open question 6 (Q5, the factor): kept at 5, by the maintainer. For
    argon its parts are now $\eta$ 2, $S$ 2, the memory of terms 1.21 and the
    coefficient: Mironov et al. state no accuracy beyond the stability of the match to
    4 or 5 digits, and the one test in hand is their Ar⁺ coefficient, 1.828, against
    Ammosov et al.'s handbook value 1.73 ± 0.15, a factor 1.12 in the rate. In
    quadrature 2.7; at the extremes together 5.4. The one-sided parts are now
    $\alpha = 9$ and $\eta$. Neon's reasons and factor are unchanged; its later stages
    are probably low as argon's were, and the manual says so.
  - Phase 3's open question 6, decided by the maintainer: the channels of Ne⁺ and Ar⁺
    keep one $C_l$ (Tong and Lin's normalisation), as implemented and as the neutrals'
    two fine-structure channels do; equal $C_{\kappa l}$ is not adopted. It is the
    neutral models' convention, so the first and second stages agree; neither
    convention is exact, since each channel's orbital decays with its own exponent but
    shares the inner part; and the spread is small beside what is untested in these
    models (the alignment, the frequency dependence). Recomputed from the models'
    channel energies, equal $C_{\kappa l}$ would make ¹D and ¹S 8.7 % and 20.3 % faster
    for Ar⁺, 7.7 % and 16.1 % for Ne⁺, as phase 3's report prints. Nothing changes.
    The later stages' channels follow a third convention, Hartree's formula at each
    channel's energy: for Ar²⁺'s channels to ²D and ²P it gives 1.074 and 1.120 of the
    ground channel's $|C|^2$, against 1 with $C_{\kappa l}$ equal and 0.926 and 0.884
    with $C_l$ equal. Holding $C_{\kappa l}$ equal would lower Ar²⁺'s rate by 1.8 %,
    holding $C_l$ equal by 3.5 %, at its barrier-suppression field; Ar³⁺ to Ar⁵⁺ in
    their ground terms reach one term and are the same under all three. Not changed.
  - The dataset's `use` stays `check`: it names a dataset's role in a fit, and the
    constants other rate models read are `check` too (`tong_2002`, `tong_2005`,
    `zhang_2014`). The record's notes say that models read it.
- **Register entries:** TC-1200 (the decision, the channels, the energies, the
  numbers), TC-1201 (V9 rerun), TC-1202 (phase 3's question 6). They supersede, for
  argon only, the coefficient of TC-1158, the factor's composition in TC-1159 and the
  numbers of TC-1162; those entries are not edited.
- **Verification:**
  - The coefficients: Table III read from the page image (p. 17) in the group
    library, rows of ion charge 2 to 5; the dataset holds the printed values, and a
    test checks them against the strings read and checks that the stage record holds
    twice them. Appendix A (pp. 16 and 17) read: the exact value is the coefficient of
    the asymptote of the numerical Hartree-Fock orbital, matched where its square is
    0.01 of its maximum, stable to 4 or 5 digits, and corrected by Eq. (A2) to the
    experimental ionisation energy.
  - The energies: Appendix A does not list the experimental energies Eq. (A2) uses;
    the paper takes ground-state energies from the NIST database (p. 8). The models
    take the coefficient at NIST's energy without carrying. The table's Hartree and ADK
    columns imply other energies: 28.49, 42.62, 59.15, 74.27 and 90.33 eV for Ar⁺ to
    Ar⁵⁺ against NIST's 27.63, 40.735, 59.58, 74.84 and 91.29 (within 0.05 eV from
    the printed digits). Had the exact column gone with those energies, carrying it to
    NIST's would change the rates by 0.99 to 1.06 ($C_l$ held) or 0.95 to 1.02
    (Hartree's shape held). Phase 1's report says the columns' energy of Ar⁺ is about
    0.8 eV below NIST's; it is 0.86 eV above. That report is not edited.
  - The rates: static at 0.3, 1 and 2 times the barrier-suppression field and
    cycle-averaged at 800 nm at the intensities of 0.5 and 1 times it, before and
    after, in TC-1200. A test writes the static rate of each of the four ions as the
    sum over channels with the public one-electron formulas and the coefficient read
    from the dataset (1e-12); another checks the channel rule channel by channel, in
    the ground term and in another initial term.
  - Neon: its models' static rates at three fields are pinned to main's and
    unchanged, and a test checks that each still takes Hartree's formula and cites no
    other source. On one machine its eight digests (static and at 800 nm) and those
    of its initial-term variants were compared before and after and are identical.
    No digest is pinned in a test: the full gate on a second platform showed that the
    digests of the later stages that leave more than one term differ between
    platforms, on main as here, because the channels' weights are computed in
    floating point and differ in the last digit (issue 85). The ion
    models are not in `golden_models.json`. `Structure` gains the value
    `hartree_scaled`; the public surface's snapshot, which does not record the values
    of a `Literal`, does not change.
  - V8 and V15: the tests pass unchanged. V16: unchanged by construction (a factor per
    ion cancels in its ratios); its tests pass unchanged.
  - V9 rerun (`tools/ladder_yields.py`, unchanged): I₀ 1.36×10¹⁶ W/cm², 14.5 µm, rms
    0.047 (0.045 before); at the authors' focus 0.162 (0.173); outer maxima of Ar⁺ to
    Ar⁴⁺ 17.0, 13.0, 9.0 and 2.0 µm against 15.5, 12.5, 10.0 and 5.0; Ar⁴⁺ at the
    centre 0.257 against 0.176; Ar⁵⁺/Ar⁶⁺ at the centre 9.73 against 4.07 (8.58
    before). The comparison is worse, not better. Phase 4's estimate of about 4.15
    raised Ar⁵⁺'s rate alone; the decision raises all four later rates, the fit lowers
    I₀, and Ar⁵⁺'s rate rises by only 1.11 relative to Ar⁴⁺'s. With Ar⁵⁺'s rate
    doubled again, 4.85 (rms 0.041). The perturbation table is in the manual and
    TC-1201: the profiles still do not tell the rates apart at the factor 5. Nothing
    was tuned to it.
  - The decision was first taken with phase 4's estimate of about 4.15 before the
    maintainer as support from this measurement. Shown the rerun, he confirmed the
    decision the same day on the other ground alone: a published Hartree-Fock
    calculation replaces a closed formula that lies below it for every argon ion. The
    measurement neither supports nor refutes the change.
  - Tests independent of the code's own output: the printed coefficients, the
    channel sum and the channel rule against the public one-electron formulas, the
    quadrature of the factor's parts from the datasets, the measured ratio 4.07, and
    the grid's best point against its neighbours. Regression pins: the V9 numbers and
    held shares, the doubled-rate and stages 3 to 6 rows, and neon's static rates.
  - Run: the touched test files one at a time with `-n 0`
    (`tests/gas/test_ion_rates_ladder.py`, `tests/gas/test_ions_stages.py`,
    `tests/gas/test_ion_rates_v9.py`, `tests/test_mironov_2025.py`,
    `tests/test_ionisation_contracts.py`), and `tests/gas/test_ions_hydrogenlike.py`,
    `tests/gas/test_ion_rates_mixture.py`,
    `tests/gas/test_ion_rates_structure.py`, `tests/test_overrides.py`,
    `tests/test_public_api.py`, `tests/test_tolerances.py`, `tests/test_register.py`,
    `tests/test_proposals.py`, `tests/test_docs_snippets.py`; the two modules'
    doctests; ruff, basedpyright, numpydoc, codespell, reuse and the changelog check.
    Not run: the full suite, the library lane, coverage, the docs build.
- **Sources checked:** Mironov et al., Table III, Appendix A, Eq. (11) and p. 8, read
  in the group library (the PDF's page image for the table). Ammosov et al.'s handbook
  value through the `ammosov_1986` record. NIST's energies through the stage records.
- **Limitations:** the later stages stay untested; one Hartree-Fock calculation, with
  no accuracy stated, replaces one formula. The channel rule is optmat's, not Mironov
  et al.'s. Which experimental energies Eq. (A2) used is not stated. Neon keeps a
  coefficient that is probably low.
- **Open questions:**
  8. V9 is further from the data at the centre (9.73 against 4.07): does that change
     the reading of V9, or of the static correction's $\alpha = 9$ at the later stages,
     whose held rate at the centre is now reached with 10 % of the atoms still Ar²⁺?
  9. Should neon's later stages take a computed or published Hartree-Fock coefficient
     when one is found (the *wanted* page asks for one), or Hartree's formula scaled by
     argon's ratios by analogy?
  10. Should the channel rule of the later stages (Hartree's shape) be brought in line
      with phase 3's decision ($C_l$ equal)? It moves Ar²⁺'s rate by 3.5 % at most and
      changes no other argon ion in its ground term.

### Phase 5 — The ions' optics at the driver, where a static value exists

- **Scope:** Phase 5 of section 12, 2026-12-19, implemented by Opus 5.5 (AI) for John
  Travers, on `feature/oep-0011-ion-optics`.
- **Delivered:** `src/optmat/gas/ion_optics.py` (new: `SumRuleBandModel`,
  `band_models`, `tarazkar_cubic_response`); `src/optmat/gas/ions.py` (`ion_models`
  and `_ION_DEFAULTS` take the band models, `ion_hyperpolarizability` the ions of neon
  and argon); `src/optmat/gas/models/registry.py` (the prefix `sum-rule-band`);
  `src/optmat/data/sources/wang_2021.toml` and `tools/extract/wang_2021.py` (Ne²⁺,
  Ne³⁺, Ne⁶⁺, Ar²⁺, Ar³⁺); `src/optmat/data/sources/tarazkar_2016.toml` and
  `tools/extract/tarazkar_2016.py` (the thirteen ions of helium, neon and argon, both
  columns); `src/optmat/data/sources/popmintchev_2015.toml` and
  `tools/extract/popmintchev_2015.py` (new; Table S2 from the group library);
  `tests/gas/test_ion_optics.py`; `tests/gas/test_ions_hydrogenlike.py` (two
  refusals moved to ions still without a value); `tests/data/golden_models.json`
  (fourteen records added, none changed) and `tests/data/public_api.json` (with
  `optmat.gas.ion_optics` added to `tools/public_api.py`); `docs/ions.md` (two
  sections, and the end of He⁺'s cubic response), `docs/propagation.md`,
  `docs/nonlinear.md`, `docs/wanted.md`, `docs/gallery/dispersion/plot_ar_plus_band.py`.
- **Deviations from the proposal:**
  - Popmintchev et al.'s Table S2, listed for phase 6, is curated here, because V11 and
    V20, which are this phase's checks, need it. Only its `check` datasets enter.
  - The `support` of the ions' cubic response is `(nan, inf)`, not a support that ends
    at $\lambda_\text{min}$ (Q10): the paper does not print $\lambda_\text{min}$, the
    supplement has not been obtained, and the figures are not digitised (question 4).
  - The band models' `polarizability_uncertainty` is a complex array, as He⁺'s is.
  - The static value's uncertainty is added to the half-width linearly (section 4.7,
    "added to"), which is the wider of the readings of Q5's "combined with".
  - Ne⁴⁺, Ne⁵⁺ and Ar⁴⁺ to Ar⁶⁺, which have no static value, have no polarizability
    model; they do have a cubic response, which is printed for them.
- **Decisions:** Q5 for the optics: the static value's uncertainty is the largest
  relative departure of the values its record quotes, at least 2 % and 5 % for Ar⁺;
  the cubic responses' absolute numbers as proposed (TC-1146, TC-1147). Q7 as resolved.
  Q10: the static value with a band to the value at $\lambda_\text{min}$, the support
  not stated until $\lambda_\text{min}$ is in hand (TC-1147). Phase 1's question 2:
  the first line of the band is the lowest electric-dipole line, an intercombination
  line where it is lowest (Ne⁶⁺): only it makes the band a bound (TC-1146). Statuses:
  Ne⁺ and Ar⁺ `validated`; Ne²⁺, Ne⁶⁺ and Ar²⁺ `provisional`; Ne³⁺ and Ar³⁺
  `untested`, by section 4.1's grades: one published calculation with no independent
  test of the ion, Ne³⁺'s being the only value there is and Ar³⁺'s one comparison
  contradicting it (TC-1146); the cubic responses `untested`. Q13: the five band
  models that are `validated` or `provisional` are their ions' defaults; Ne³⁺'s and
  Ar³⁺'s are obtained by name, and `ion_default` refuses with the model's name.
- **Register entries:** TC-1143 to TC-1148.
- **Verification:** V5 for the neutrals (He, Ne and Ar inside their bands from 2000 to
  125 nm, 0.24 to 0.45 of the way up); V11 (Ar⁺ and Ar²⁺ inside, Ar³⁺ 15 % below the
  lower bound, recorded as contradicted; neutral argon 0.84 % above optmat's fit); V20
  (the neutrals of Table II within 1.31 % of optmat's fits; the earlier calculation of
  argon's ions at 270 nm within each band widened by its uncertainty). The value as
  the bounds' geometric mean, the uncertainty, and the derivative against a central
  difference; no neutral model's record moved.
- **Sources checked:** Wang et al.'s Table 3, both parts, and the footnote list;
  Tarazkar et al.'s Table II, its caption, Eqs. (4) and (5), and the captions of Figs.
  9 and 10; Popmintchev et al.'s supplement, Table S2 and its conversion (p. 8): every
  cell against the images. NIST's first lines through their curated record (TC-1098).
  Bristow and Glass (1972) and Thakkar and Das (2001) are not published in the group
  library (the first disputed, the second's identity unconfirmed): leads only, nothing
  taken from them.
- **Limitations:** the dispersion is bounded, not calibrated; the half-width passes
  10 % between 216 and 202 nm for argon's ions; the static value is the sublevel mean, not that of
  an aligned ion; Ne⁶⁺'s uncertainty, 17 %, comes from Hartree-Fock values only; the
  cubic response has no support at finite wavelength.
- **Open questions:**
  1. Ne⁶⁺'s first line: the intercombination line (13.85 eV, $f\approx7\times10^{-6}$)
     is taken, which keeps the band a bound but makes it about four times wider at
     270 nm than the line that keeps the multiplicity (26.65 eV) would. Should the weak
     line be treated as a small, separately bounded term instead? For the maintainer.
  2. Should Ne²⁺, Ne⁶⁺ and Ar²⁺ also be `untested` (section 4.1: "one calculation,
     with no independent test")? Their second values are a quoted calculation (Ne²⁺),
     Hartree-Fock values (Ne⁶⁺), and quoted calculations with one calculation at 270 nm
     (Ar²⁺). Ne³⁺ and Ar³⁺ are `untested` already.
  3. Ne⁶⁺'s static uncertainty, 16.7 %, is set by a Hartree-Fock value against the
     coupled-cluster one; should the rule exclude values of a lower level than the
     model's?
  4. The support's short end of the ions' cubic response: wait for the supplement, or
     digitise Figs. 8 to 11 now (Q10)?
  5. Ar³⁺: Popmintchev et al.'s $\alpha_{zz}$ at 270 nm lies 15 % below the band's lower
     bound. Their component for an unnamed sublevel, or an error in their row? A
     correlated calculation is wanted.
- **Handoff:** phase 6 gives the bracket of Ar⁴⁺ (Q12) and the dispersion of Ar⁺ and
  Ar²⁺ from Popmintchev et al. if wanted: `popmintchev_2015` is curated, and Ar⁵⁺ and
  Ar⁶⁺'s $\alpha_{zz}$ are in it as `check`. A new ion with a static value is a row of
  `BAND_IONS` and of `_ION_DEFAULTS`.

### Phase 6 — The argon ions without a static value

- **Scope:** Phase 6 of section 12, 2026-12-19, implemented by Opus 5.5 (AI) for John
  Travers, on `feature/oep-0011-argon-ions`.
- **Delivered:** `src/optmat/gas/ion_optics.py` (a section of its own:
  `SingleValueModel`, `single_value_models`, `SINGLE_VALUE_IONS`, `BRACKET_IONS`,
  `SINGLE_VALUE_UNCERTAINTY`); `src/optmat/gas/ions.py` (`ion_models` takes the three
  models, `ion_default` refuses Ar⁴⁺ to Ar⁶⁺ naming the model);
  `src/optmat/gas/models/registry.py` (the prefixes `single-value` and
  `series-bracket`); `tools/ion_series_extrapolation.py` (new: the magnesium-like
  series extrapolated to Ar⁶⁺, an observation that writes nothing);
  `tests/gas/test_ion_single_values.py` (new); `tests/gas/test_ion_optics.py` and
  `tests/gas/test_ions_hydrogenlike.py` (three assertions that these ions had no model,
  moved to Ne⁴⁺ and Ne⁵⁺); `tests/data/golden_models.json` (six records added, none
  changed) and `tests/data/public_api.json`; `docs/ions.md` (a section of its own, and
  the sentence of phase 5's section that said these ions had no model),
  `docs/propagation.md`, `docs/wanted.md`; `changelog.d/oep-0011-argon-ions.added.md`.
- **Deviations from the proposal:**
  - The values at 270 nm, with Ar³⁺ recorded as contradicted, were curated by phase 5
    (TC-1144, TC-1148), which needed them for V11 and V20; this phase extracts nothing
    and leaves `popmintchev_2015` byte for byte.
  - Section 6 lists `.static`, `.first_line` and `.electrons` for the ions' models.
    `SingleValueModel` has `.value`, not `.static`, because its value is not a static
    value; `.first_line` and `.electrons` are as in the band models.
  - The single value is the same at every wavelength from 270 nm to zero frequency,
    which is the range of the model. Section 4.7 gives the value and the argument that
    20 % covers the static end; it does not say what the model returns away from 270
    nm. Shorter wavelengths warn and return the value; at and beyond the first line the
    value is NaN, as in the band models.
  - Ar⁴⁺'s model is named `series-bracket/Ar+4` (section 6 names none), and is of the
    same class, with the bracket's half-width as its relative uncertainty, over the
    same range.
  - The extrapolation of section 4.7 along the magnesium-like series is made by a tool
    script that reads `wang_2021`'s Table 3 through its extraction script; the values
    of Al⁺, Si²⁺, P³⁺ and S⁴⁺ are not curated, since those ions are not materials of
    optmat. The forms of the extrapolation are this phase's choice (question 3).
  - The new class overrides `refractivity` and `refractive_index` with
    `typing.override` rather than suppressing the unused-argument rule.
- **Decisions:** Q12, the bracket, by name only, as recommended: it agrees with phase
  5's precedent that an `untested` model is never a default, so nothing more
  conservative was needed (TC-1156). Ar⁵⁺ and Ar⁶⁺ `untested`, never defaults, with
  Q5's 20 % (TC-1155). The factor of eq. (8) is taken with NIST's lowest line, an
  intercombination line for both ions, which gives the wider factor (0.863 and 0.894;
  TC-1155).
- **Register entries:** TC-1155 to TC-1157.
- **Verification:** V11: the comparison for every ion with both values is phase 5's
  (TC-1148); for Ar⁴⁺ to Ar⁶⁺, which have no static value, it cannot be made, and a test
  holds that the record has none and that no model uses the contradicted row of Ar³⁺.
  Tests of the three models: the values, first lines and electrons as curated; Q12's
  3.0 ± 0.55 (the half-width, 0.5445, printed rounded up); the factor of eq. (8) within
  the 20 % and the threshold 10.27 eV; the flat value, zero derivative and the
  uncertainty from 2000 to 270 nm and statically; the warning below 270 nm and NaN
  beyond the first line; the refusals of an index; the defaults refused with the
  model's name; distinct identities; the manual's table. The extrapolation of Ar⁶⁺
  (TC-1157): 1.97 to 2.14 a.u. static, 0.89 to 0.97 of 2.21, within the 20 %. Run on
  this machine, each with `-n 0`: `tests/gas/test_ion_single_values.py` (22 passed),
  `tests/gas/test_ion_optics.py` (107), `tests/gas/test_ions_hydrogenlike.py` (51),
  `tests/test_golden_models.py` (673), `tests/test_model_identity.py`,
  `tests/test_registry.py`, `tests/test_tolerances.py`, `tests/test_public_api.py`,
  `tests/test_register.py`, `tests/test_docs_snippets.py`, `tests/test_proposals.py`,
  and the module's doctests; ruff, basedpyright, numpydoc, codespell, reuse and the
  release-note check. Not run here: the coverage gate, the docs build, the library
  lane; the orchestrator runs the full gate elsewhere.
- **Sources checked:** Wang et al.'s Table 3, the parts holding Al⁺, Si²⁺, P³⁺ and S⁴⁺
  (the second marked unresolved by the library), against the table images in the
  group library; NIST's first lines and Popmintchev et al.'s values through their
  curated records (TC-1098, TC-1144). No static value of Ar⁴⁺ to Ar⁶⁺ was found in the
  group library.
- **Limitations:** the three values rest on one calculation, or on none; Ar⁵⁺'s value
  is one component of the tensor of a ²P term for an unnamed sublevel, and Ar⁴⁺'s
  bracket mixes a static value with one at 270 nm; the 20 % and the bracket are
  judgements, not intervals; nothing is given below 270 nm but the value with a
  warning.
- **Open questions:**
  1. Should Ar⁵⁺'s uncertainty be wider than 20 %? Its $\alpha_{zz}$ is one component
     for an unnamed sublevel of a ²P term, and the tensor part, which section 4.7 puts
     outside the stated uncertainty of the band models, is not in hand.
  2. Is a flat value from 270 nm to zero frequency the form wanted, or should the
     model descend towards a static estimate, $\alpha_{270}(1-\omega_{270}^2/E_1^2)$,
     or carry the factor of eq. (8) as an asymmetric uncertainty? Both are inside the
     20 % at every wavelength of the range.
  3. The extrapolation of Ar⁶⁺ uses $\alpha^{-1/3}$ and $\alpha^{-1/4}$ in $Z$, linear
     and quadratic: is another form wanted before the observation is cited as a check?
     Popmintchev et al.'s 2.21 a.u. lies at the lower edge of what the four allow at
     270 nm with the intercombination line's factor.
  4. Ar⁴⁺'s bracket is stated from 270 nm to zero frequency, although its upper end is
     a static value and its lower end a value at 270 nm; is that the reading of Q12
     wanted?
- **Handoff:** phase 7 has no polarizability of Ar⁴⁺ to Ar⁶⁺ in the harmonic band: these
  models end at their first lines. A static value of any of the three, when one is
  curated, replaces its model by a band (a row of `BAND_IONS` and, if its status
  allows, of `_ION_DEFAULTS`), and makes V11 possible for it; the bracket of Ar⁴⁺ is
  then rebuilt from whichever ends exist, or withdrawn.

### Phase 7 (first part) — He⁺ in the harmonic band, as a registry entry

- **Scope:** Phase 7 (first part) of section 12, 2026-12-19, implemented by Opus 5.5
  (AI) for John Travers, on `feature/oep-0011-harmonic-band`. The first clause only:
  He⁺ exactly, as a registry model with both coverages. The absorption of Ar⁺ and Ne⁺,
  the completion of Ar⁺ and the higher ions are not done: neither the deposited
  cross-sections of Hassouneh et al. nor the measured ones of Covington et al. are in
  hand. They stay on the *wanted* page, and Q8 and Q18 are not settled.
- **Delivered:** `src/optmat/gas/models/euv_ions.py` (new: `HydrogenLikeEUVModel`,
  `Completion`, `ion_euv_entries`; the entry `euv/He+`);
  `src/optmat/gas/models/euv.py` (the classification, support, range message and masks
  of the entries moved into helpers that read only the structure record and the
  intervals, so that both classes use them, with no value or digest changed;
  `SpectralStructure.gas` takes an ion's name; the line kind `exact`);
  `src/optmat/gas/models/registry.py` (`model("euv/He+")`, `models("He+")`,
  `spectral_structure("He+")`); `tests/gas/test_ions_harmonic_band.py` (new);
  `tests/gas/test_ions_hydrogenlike.py` and `docs/ions.md` (`models("He+")` lists two
  models); `tests/test_polarizability_derivative.py` (`euv/He+`, which has no knots,
  is not skipped); `tests/data/golden_models.json` (two records added, none changed);
  `tests/data/public_api.json` (with `optmat.gas.models.euv_ions` added to
  `tools/public_api.py`); `docs/ions.md` (a section), `docs/euv.md`,
  `docs/propagation.md`, `docs/wanted.md`; `REGISTER.md`; a changelog fragment.
- **Deviations from the proposal:**
  - Section 4.9 says He⁺'s two coverages are "the whole spectrum". The entry qualifies
    less, in OEP 10's form: below the first line it is `outside` (`exact/He+` is the
    model there); between the lines (40.81 to 54.20 eV, n = 2 to 16) the real part is
    given and the complex value is NaN, as in a gas's `lines` gap; from n = 16 to 23 meV
    above the threshold it is a `series` gap; above 2555 eV it is `outside`. Both
    coverages are the same single interval, 22.78 to 0.485 nm. This is the
    conservative reading (question 2).
  - V24's synthetic ion with two completions is not built: no class of model has a
    completion other than the closed form yet, and a class written only for the test
    would test itself. The He⁺ part of V24 is tested: the two coverages are equal,
    `complex_polarizability` is finite on them, `absorption_cross_section` is the
    imaginary part's, and the completion's strength with the interval's adds up to S(0).
  - The entry is registered beside `ion_models()`, not in it: the ions' optical models
    below the first line stay as they were, and `models("He+")` and the registry list
    both.
- **Decisions:** the strengths with the reduced mass sum to $1 + m_e/M$, so that S(−2)
  is `exact/He+`'s static value and the cross-section is the imaginary part of the same
  polarizability (TC-1163; phase 2's functions differ, TC-1165). The status is
  `validated`, OEP 11's grade "exact", although `default_model("He+")` stays
  `exact/He+` (question 1). The gaps, the guard and the extent are declared judgements:
  a line's position has the uncertainty $(Z\alpha_\text{fs})^2E$, a line is listed
  while its spacing exceeds twice that, the guard is twice the threshold's,
  11.6 meV, and the interval ends where $2\alpha_\text{fs}^2E$ reaches 1 %
  (TC-1164). The uncertainty has three signed components, `energies`, `strengths` and
  `pair`, each a single parameter (TC-1164). `completion` records the closed form, with
  the strength outside the interval (0.566), the two sum rules and nothing varied.
- **Register entries:** TC-1163 to TC-1165.
- **Verification:** V13 for He⁺: S(0) = 1 + m_e/M and S(−2) = α(0) of `exact/He+` to a
  few parts in 10¹⁴ (asked: 10⁻⁸). V4 as the registry form states it: S(−4) is
  hydrogen's 319/12 scaled, and below the first line the value and the derivative agree
  with `exact/He+`, a different quadrature, to a few parts in 10¹⁴. V24 for He⁺ as
  above. Also: $n^3f_n$ equals the band's density at every line to 10⁻¹⁰; the principal
  values against QUADPACK's Cauchy weight to 10⁻¹³; the derivative and the density's
  slope against central differences; the cross-section against $(1 + m_e/M)$
  `hydrogen_like_cross_section` to 10⁻¹⁰; NIST's ionisation energy of He⁺ (54.41776 eV)
  and first line within one stated uncertainty of the model's (54.4153 and 40.8115 eV).
  `exact/He+` and every other golden record are unchanged.
- **Sources checked:** none new. NIST's values through their curated records
  (TC-1098); the distribution is phase 2's (TC-1104).
- **Limitations:** the uncertainty is an estimate of order, not a relativistic
  calculation; the absorption between the lines is refused, not modelled (the lines
  have natural widths only); the entry starts at the first line and ends at 2.6 keV.
- **Open questions:**
  1. `euv/He+` is `validated` but not a default (`exact/He+` is He⁺'s default and holds
     only below the first line). Should it be the default of He⁺ in the harmonic band,
     or `provisional` like the gases' entries, until the registry can name a default by
     region?
  2. Should the complex value between the resolved lines be qualified (zero absorption
     away from the lines), as section 4.9's "lines included" may intend, at the cost of
     the gases' form, where a `lines` gap refuses it?
  3. The factors of two for the listed lines and the guard, and the 1 % extent: are
     these the right judgements, or should the extent follow a stated non-dipole
     correction?
  4. Phase 2's `hydrogen_like_cross_section` and `hydrogen_like_dipole_sum` normalise
     S(0) = 1 with the reduced mass, while `exact/He+` and `euv/He+` correspond to
     $1 + m_e/M$ (TC-1165): should the functions state the other normalisation, which
     would move their values by 1.4×10⁻⁴?
  5. V24's synthetic part: build it with Ar⁺'s completion, when that exists, or with a
     test-only model now?
- **Handoff:** the second part of phase 7 needs the two datasets on the *wanted* page.
  An ion's entry with a measured or calculated cross-section is a new class beside
  `HydrogenLikeEUVModel`, using the helpers of `optmat.gas.models.euv` for its classes
  and `Completion` for its completion, and a row of `ion_euv_entries`.

## Part III — History

- 2026-12-18: Drafted.
- 2026-12-18: Tracking issue opened, [#57](https://github.com/LupoLab/optmat/issues/57).
- 2026-12-18: Reviewed by a fresh-context instance of Claude Fable 5.2, the model that
  drafted the proposal, working read-only and with no knowledge of the drafting
  session. Whether this counts as the AI review OEP 0 requires is left to the
  maintainers; the header's review fields are unchanged. The review made 23 findings.
- 2026-12-18: Revised in Draft against that review. Each finding was checked against
  the code, the curated data and the library, or recomputed, before it was acted on.
  The findings, under the reviewer's numbers, and the responses:
  - **R1.** The three named alignments were not limits: a hole made along the field
    oscillates between 1 and 1/9 under spin-orbit coupling, the statistical value is
    not an extreme, and the population when the ion is made is not 1. *Accepted.*
    Section 4.4 now gives the motion as equation (9), re-derived and checked
    numerically, with the share made along the field, the literature on the motion,
    what a consumer with a short or a long pulse should use, and the relation to the
    first stage's fine-structure channels. The shift of the sublevels by the field is
    recorded as open (Q14).
  - **R2.** The polarizability section misread both sources: the 270 nm values are
    $\alpha_{zz}$ and the static ones a mean; static values for higher ions and a
    measurement of Ar⁺ were already in the curated paper; the 270 nm value of Ar³⁺ is
    below its static value. *Accepted.* Section 4.7 is rewritten around a band
    bounded by two sum rules, equation (8), from the static value, the first line and
    the number of electrons. The 270 nm values are a check, the Ar³⁺ row is recorded
    as contradicted, and no value is interpolated for Ar⁴⁺ (Q12).
  - **R3.** The ratios 0.14 to 0.31 were the proposal's own estimate, unsourced, with
    undeclared choices and no validator. *Accepted.* The table is recomputed with
    the barrier-suppression factor and the share 0.95, is labelled as an estimate
    wherever it appears, lists what it depends on, and is set beside the published
    ratio of yields, which is half as large. A validator is named. Beyond the finding:
    the first row of the channel table is attributed to Brown and van der Hart 2013,
    who state it.
  - **R4.** The structure coefficient of the ions was undefined and the candidates
    differ by 2 to 12 in the rate. *Accepted.* Section 4.3 defines it, tabulates the
    candidates, has it computed in the curated potentials in phase 3, carries the
    factor 1.95 for Ne⁺ in its uncertainty, and moves the normalisation of
    `mironov_2025` to phase 1. The reviewer's reading of that record's columns was not
    adopted, since the record itself leaves the normalisation in doubt.
  - **R5.** Reusing the rate class needs more than a charge, and no range in
    wavelength was stated. *Accepted.* Section 6 lists the changes to the class and
    says which registry methods an ion lacks; section 4.3 sets the range as
    $\omega/I_p\le0.225$ (Q15) and states the accuracy of He⁺'s rate from TC-833.
  - **R6.** For the cubic response a second calculation was in hand, unused, and
    contradicts the stated uncertainty; a relative uncertainty is meaningless for
    values that change sign; the object is not the neutrals' fitted model.
    *Accepted.* Section 4.8 sets the two calculations side by side, takes absolute
    uncertainties from their disagreement, gives the ultraviolet driver the static
    value with a band to the value near the two-photon resonance, and section 6
    describes an object of its own.
  - **R7.** The factor of four holds for the second stage only, the absolute
    intensities are far less certain than 25 %, and the resolution of a test is not
    the uncertainty of a model. *Accepted.* Section 4.5 gives the slope as a formula
    in $n^*$, V9 tests ratios between stages, and the uncertainty factor is built from
    named parts (Q5). Factors for the later stages wait for their curated energies.
  - **R8.** The model of Ne⁺'s polarizability was not specified, and no ultraviolet
    value exists for it. *Accepted.* It is the band (8) from the static value and the
    first line, which is taken from the NIST levels already in the repository. The
    departure from the consumer's request is stated in section 10.
  - **R9.** What is delivered in the harmonic band is thin and partly unstated.
    *Accepted in part.* Section 4.9 now gives the coverage of each ion, the excluded
    intervals, the data deposit, the caveat on metastable ions, and says plainly that
    no calculation is named for the higher ions. No calculation was found to name, so
    that part of the request stays undelivered.
  - **R10.** The verification plan fixed few tolerances before the measurement.
    *Accepted.* Section 8 separates tests, each with a tolerance and its origin, from
    observations, each with the decision it feeds, attaches every check to a phase,
    and adds V15 to V20.
  - **R11.** The interface conflicted with existing vocabulary: a second quality
    field, "exact" for a modelled rate, three out-of-range conventions, a second way
    to state an uncertainty, `alignment` undefined for most stages. *Accepted.* The
    grades map onto `status` and `reasons`; He⁺'s rate is "scaled from hydrogen"; the
    out-of-range behaviour is the classes' own; the uncertainty of a polarizability
    takes OEP 10's name; `alignment` is defined for every stage. What `"default"`
    means for an ion is Q13.
  - **R12.** The ladder forgets the terms where the proposal says they matter.
    *Accepted in part.* Section 4.5 states what the ladder assumes about the alignment
    and the term of each ion. The reviewer's size and sign of the bias, a factor of
    three upward, were not adopted: a singlet term of p⁴ has no parentage in the
    ground term of p³, so those ions ionise to other terms, and the sign depends on
    energies not yet curated. The bias is computed in phase 4 (V16), and Q11 now
    recommends that a stage accept the shares.
  - **R13.** The table of what is curated had errors of use and attribution.
    *Accepted;* corrected against the source records.
  - **R14.** Statements about "the neutrals" were true of neon and argon only, and the
    rule of Q4 was not defined on (7). *Accepted;* corrected, and $\eta$ is defined on
    the whole of (7).
  - **R15.** The computed cubic response of He⁺ is not within the table's rounding.
    *Accepted;* 0.74 % is stated as the method's error for one electron.
  - **R16.** The motivation quoted the ion's polarizability where the difference from
    the neutral enters. *Accepted;* both are tabulated in section 4.7, and section 2
    gives both.
  - **R17.** The band was not tabulated, its first line not given, and its lower
    bound could be tightened. *Accepted;* the band of Ar⁺ is tabulated, the first
    lines come from the repository's NIST levels, and the suggested bound is adopted
    as the lower bound of (8).
  - **R18.** The term energies mixed references. *Accepted;* the estimate uses the
    literature values of Hassouneh et al.'s table, states the effect of the other
    published pair, and leaves the level energies to NIST at curation. The reviewer's
    values, given from memory, were not used.
  - **R19.** Questions and checks had no phase; no validator was named for section
    4.4; the form phase 2 ships before OEP 10 was unsaid. *Accepted;* sections 8, 12
    and 13 assign them, and section 4.4 names the validator.
  - **R20.** Sources were missing from section 5.3. *Accepted;* added.
  - **R21.** Small points: the s shell at the later stages, the spelling of the
    dications, the number of cycles of the scaled pulse. *Accepted.*
  - **R22.** Unclear passages. *Accepted;* each was rewritten or removed with the text
    it belonged to.
  - **R23.** Library flags met during the checks. *Noted;* section 5.2 states the
    library's mark on each table read.
- 2026-12-19: Independent AI review by GPT-6 (Codex), made with solprop's proposal
  and the companion proposals beside it and posted as five comments on pull request
  [#60](https://github.com/LupoLab/optmat/pull/60). The header records it: review
  status `In review`, reviewer `GPT-6 (AI)`. The human review is outstanding.
- 2026-12-19: Revised in Draft against that review. Each numerical claim of the
  review was recomputed before it was acted on, with optmat's own rate functions and
  curated data where they apply. The findings, under the reviewer's numbers, and the
  responses:
  - **1 (high).** V6 already fails: with Hartree's coefficient and Tong and Lin's
    $\alpha=8$ the one-electron static rate of Ar⁺ is 0.581 and 0.508 of Zhang et
    al.'s tabulated rates at the two fields below the barrier, outside the factor
    1.5; the residuals of Zhang et al.'s fit cannot establish the accuracy of Tong
    and Lin's factor. *Accepted.* Both ratios were reproduced to the digits given.
    The earlier origin of the tolerance, 0.81 from the coefficient the fit implies
    and 10 % of scatter, was wrong on both counts: it was not a comparison with Tong
    and Lin's factor, and the fit is 1.52 of the table at its lowest field. The
    coefficient was then computed in the curated potentials for this revision (1.82
    for Ar⁺, 1.29 for Ne⁺; the script gives hydrogen's 2p exactly), which lifts the
    ratios to 0.65 and 0.57 and does not remove the failure. Section 4.3 now holds
    the comparison for both static corrections and three coefficients. Ar⁺ takes
    Zhang et al.'s fitted factor, graded as fitted and untested; Tong and Lin's
    constant for Ar⁺ stays a check, recorded as contradicted. V6 is defined on the
    rate of one $m=0$ electron with no occupancy or alignment, gates the default, and
    states what follows a failure. The uncertainty factors of Ne⁺ and of the later
    stages now carry the factor of two (Q5), and Q16 records what is still open: why
    the two sources disagree, and which definition of the coefficient is meant.
  - **2 (high).** Mixing the channel weights before the finite-frequency
    normalisation does not give the mixture of the two orientations' rates (7/8
    against 6/7 in the reviewer's example), so the two interface routes could differ.
    *Accepted.* The example was checked, and the class's instantaneous rate was read:
    it normalises the sum over channels. Section 4.4 fixes the order: each
    orientation is normalised, then the two are mixed, because they are different
    initial states. Section 6 makes a model at a given alignment the mixture of two
    component models, so there is one route, and V21 tests it at finite frequency and
    on the reviewer's example.
  - **3 (high).** The two rates of the orientations do not determine the energy
    drain. *Accepted.* Equation (10) mixes $W$ and $L$ separately and forms $L/W$
    last; by the estimate, the averaged ion at 0.100 a.u. loses 0.22 eV above the
    ground term an event where mixing the two energies would give 0.72 eV.
    `alignment_components` returns the rate, the drain and the channel rates of each
    orientation, instantaneous or cycle-averaged, with both meanings defined
    (sections 4.6 and 6); `energy_loss_rate` gains a cycle-averaged form for every
    stage. V22 checks the endpoints, an intermediate value and zero field against a
    direct channel sum.
  - **4 (medium).** The average over the ions made ignores that the next stage acts
    on the survivors, and the as-made and averaged values miss the other extreme,
    1.43 at 0.100 a.u. *Accepted.* Section 4.4 adds equation (11), the density
    matrix of the hole with loss, which is exact within the model and costs five
    real numbers a point, and compares the two for bursts half a period apart: the
    average over the ions made is 1.4 % high in the doubly ionised share when 4 % of
    the ions have been ionised again and 23 % high at 43 %. The limit proposed is a
    share of 0.1 (Q17). `alignment_range` now returns the range of the free motion
    and the bound for any state of the hole under separate names, and the text says
    that comparing the as-made and averaged values is a sensitivity study. V23
    tests it.
  - **5 (high).** A cross-section over an interval fixes the absorption there and
    not the real part, so a support mask for the measured interval would let a
    coherent sum use an unconstrained phase. *Accepted.* Section 4.9 separates
    absorption coverage from complex coverage and defines the completion the second
    needs; the reviewer's formula gives 0.45 a.u. for a unit of strength moved from
    30 to 100 eV in Ne⁺ at 55 eV, beside 0.24 a.u. for a free electron. Section 6
    adds `absorption_intervals` and `completion`, and `complex_polarizability` is
    NaN where only the absorption is covered. Ne⁺ has no complex coverage in the
    harmonic band; Ar⁺ has it only if a completion is made and passes the sum rules
    (Q18). V24 holds the measured interval fixed and varies the completion.
  - Not done: no static rate of Ar⁺ or Ne⁺ was calculated, so nothing yet tests the
    static part of either independently. The numbers of sections 4.3 and 4.4 added
    in this revision are single calculations made for it, to be repeated as
    reviewed code in phase 3.
- 2026-12-19: Reviewed by John Travers (human), who is satisfied with the proposal as
  revised.
- 2026-12-19: Accepted by John Travers in
  [#60](https://github.com/LupoLab/optmat/pull/60). Settled at acceptance: Q1, the
  names `Ne+2` to `Ne+6` and `Ar+2` to `Ar+6` as recommended, with `N2++` and `O2++`
  kept. Every other question is settled in the phase section 12 names for it. The
  header reads `Accepted`, review status `Reviewed`.
- 2026-12-19: Implementation started. Phase 1 (stages) implemented by Opus 5.5 (AI) on
  `feature/oep-0011-stages`, reviewed and integrated by Fable 5.2 (AI); its report is in
  Part II. The header reads `In progress`.
- 2026-12-19: Phase 2 (He⁺: the rate by scaling, the exact polarizability, the static
  cubic response) implemented by Opus 5.5 (AI) on `feature/oep-0011-he-plus`, reviewed
  and integrated by Fable 5.2 (AI), which merged it with phase 1's module and manual
  page; its report is in Part II.
- 2026-12-20: Phase 3 (the rates of Ne⁺ and Ar⁺: channels by the final term, the
  dependence on the hole's alignment, the hole's motion between bursts, the structure
  coefficients computed in the curated potentials, and the ladder of stages)
  implemented by Opus 5.5 (AI) on `feature/oep-0011-ion-rates`, read by a
  fresh-context reviewer that derived the term weights and the hole's motion
  independently, and reviewed and integrated by Fable 5.2 (AI); its report is in
  Part II. No neutral's rate moves.
- 2026-12-20: Phase 5 (the ions' optics at the driver: the polarizability of the ions
  with a published static value as a band between two sum rules, and the static
  cubic response of one published calculation) implemented by Opus 5.5 (AI) on
  `feature/oep-0011-ion-optics`, reviewed and integrated by Fable 5.2 (AI), which
  recomputed the bounds of four ions and made the band models of Ne³⁺ and Ar³⁺
  `untested` and no defaults, each resting on one calculation with no independent
  test; its report is in Part II. Phase 4 is not yet implemented.
- 2026-12-20: Phase 6 (the argon ions without a static polarizability: Ar⁵⁺ and Ar⁶⁺ as
  their one published value at 270 nm, Ar⁴⁺ as the bracket between its neighbours, all
  `untested` and obtained by name) implemented by Opus 5.5 (AI) on
  `feature/oep-0011-argon-ions`, reviewed and integrated by Fable 5.2 (AI), which
  checked the three values and the bracket against the curated datasets; its report is
  in Part II.
- 2026-12-20: Phase 4 (rate models of Ar²⁺ to Ar⁵⁺ and Ne²⁺ to Ne⁵⁺ from the term
  parentage of the p shell, all `untested` and obtained by name; `ionisation_ladder` to
  six stages; argon's charge-state yields across a focus compared with Schultze et al.'s
  digitised figure, as an observation) implemented by Opus 5.5 (AI) on
  `feature/oep-0011-ladder`, reviewed by a fresh-context Opus 5.5 reviewer, which
  rebuilt the parentage and the static rates independently and found that the comparison
  of yields does not tell the rates apart at their stated factor, and integrated by
  Fable 5.2 (AI); its report is in Part II.
- 2026-12-20: Phase 7, first part (He⁺ in the harmonic band as the registry entry
  `euv/He+`, from the exact hydrogen-like oscillator strengths) implemented by Opus 5.5
  (AI) on `feature/oep-0011-harmonic-band`, reviewed and integrated by Fable 5.2 (AI),
  which recomputed the complex polarizability at five photon energies from 20 to 1000 eV
  with a separately written bound sum and principal-value integral, in agreement to
  1.4e-9; its report is in Part II. Ar⁺ and Ne⁺ in the harmonic band wait for their
  data.
- 2026-12-22: Phase 4's open questions 2 and 6 decided by John Travers: argon's later
  stages take Mironov et al.'s Hartree-Fock structure coefficients, a deviation from
  section 4.5, and the factor stays 5; phase 3's open question 6 decided: the channels
  of Ne⁺ and Ar⁺ keep one $C_l$. Implemented by Opus 5.5 (AI) on
  `feature/oep-0011-mironov-coefficients`; its report, "Phase 4, continued", is in
  Part II. The decision on the coefficients was confirmed after the V9 rerun, which
  does not support it (Ar⁵⁺/Ar⁶⁺ at the centre 9.73, from 8.58, against 4.07).
