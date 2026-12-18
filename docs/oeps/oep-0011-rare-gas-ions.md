# OEP 11 — Ions of helium, neon and argon: ionisation stages, rates and optical response

| | |
|---|---|
| **OEP** | 11 |
| **Title** | Ions of helium, neon and argon: ionisation stages, rates and optical response |
| **Author** | John Travers |
| **Drafting agent** | Fable 5.2 (2026-12-18) |
| **Status** | Draft |
| **Review status** | Not reviewed |
| **Reviewers** | — |
| **Type** | Feature |
| **Created** | 2026-12-18 |
| **Resolution** | — |
| **Requires** | OEP 10: the complex index above the first resonance as a model of the gas registry, the form the ions' response in the harmonic band takes (phase 7 only) |
| **Supersedes** | — |
| **Superseded-by** | — |
| **Implementation** | — |
| **Manual pages** | — |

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
  He⁺ from hydrogen's rate by the scaling of a hydrogen-like ion; Ne⁺ and Ar⁺ with the
  barrier-suppression constants Tong and Lin fitted for them; the higher stages from
  the tunnelling formula alone, compared with measured yields.
- **The optics.** The polarizability, the cubic response and the photoabsorption of the
  ions: He⁺ exactly at every frequency; Ne⁺ and Ar⁺ from published calculations through
  a one-resonance model; the higher argon ions from one published calculation at 270
  nm.

Every quantity carries one of three grades, *exact*, *calibrated* or *uncalibrated*,
and an uncertainty stated in the interface.

Two results of the derivations change what a propagation code should ask for:

- The rate of the second stage depends on the sublevel in which the first stage left
  the ion. Tunnelling removes the electron along the field, so the ion is born with its
  hole along the field. The remaining electron along the field cannot then leave the
  doubly charged ion in its ground term at all. For Ar⁺ the rate of an ion as it is
  born is 0.14 to 0.31 of that of an ion with statistical sublevels, between 3.5 and
  14×10¹⁴ W/cm² (section 4.4). The interface therefore takes the alignment of the ion
  as a declared input and reports the band between its limits.
- A measured appearance intensity known to 25 % constrains a tunnelling rate to a
  factor of about four (section 4.5). The measured yields of the higher stages test the
  rates; they cannot calibrate them.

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
20 % at 270 nm (section 4.7), so the ions' index is a correction in the infrared and a
first-order term in the ultraviolet. The same data serve any model of a gas driven
beyond single ionisation.

**In scope.**

- Helium, neon and argon.
- Stages one to six of neon and argon and both stages of helium: energies, terms,
  rates.
- The ions He⁺, Ne⁺ and Ar⁺ in full; Ar²⁺ to Ar⁶⁺ where a published value exists; the
  higher neon ions for their rates and cubic response only.
- Linear polarisation of the field, as the first-stage rates are.

**Out of scope.**

- **One-electron potentials for Ar²⁺ and above.** The potentials of Ne⁺ and Ar⁺ are
  curated (TC-447); potentials fitted to the ground-state energies of higher ions are
  not data optmat can check, and none is proposed.
- **Solutions of the time-dependent Schrödinger equation.** optmat supplies parameters
  and rate models; the atom's response to a field is the atomic provider's.
- **Molecules and their ions.** The dications already in the registry (N₂²⁺, O₂²⁺) keep
  what they have.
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
`Ar+`, `Kr+` and `Xe+`, the molecular cations, and two dications. TC-440 considered a
`charge` argument on the gas and rejected it, because every loop over a gas's datasets
would need a guard. This OEP keeps that decision.

**What is curated for the ions.**

| Quantity | Ions | Record | Use today |
|---|---|---|---|
| Second ionisation energy | He⁺, Ne⁺, Ar⁺ | `nist_asd_2026` (TC-443), `hohm_2012` (TC-118) | the ion's energy, as a parameter |
| Fine structure of the ion's ground term | Ne⁺, Ar⁺ | `nist_asd_2026` | the channels of the first stage (TC-659) |
| Tong and Lin's $\alpha$ | Ne⁺, Ar⁺ | `tong_2005` (TC-447) | check |
| One-electron potentials | Ne⁺, Ar⁺ | `tong_2005`, `zhang_2014` | check |
| Static one-electron rates in three potentials | Ar⁺ | `zhang_2014` (TC-509, TC-671) | check |
| Structure coefficients | Ne⁺, Ar⁺ | `ammosov_1986`; for Ar⁺ also `mironov_2025` (TC-450) | check |
| Static polarizability | He⁺, Ne⁺, Ar⁺ | `wang_2021` (TC-19) | the ion's polarizability, as a parameter |

Nothing is curated beyond the second stage, and no ion has a rate model, a dispersion,
a cubic response or an absorption.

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

| Grade | Meaning | Uncertainty, and how it is stated |
|---|---|---|
| exact | Follows from the neutral hydrogen atom by a scaling, or from an identity | That of the hydrogen quantity, plus the stated size of what the scaling omits; `sigma` or `uncertainty_factor` as for hydrogen |
| calibrated | A model with a constant fitted to, or a value tested against, a calculation or measurement *of that ion* | From that comparison; the part of the model no comparison reaches is named in `reasons` |
| uncalibrated | A formula, or one published calculation, with no independent test for that ion | A declared judgement, wide, with the reason; never a statistical interval |

| Quantity | He⁺ | Ne⁺, Ar⁺ | Higher stages |
|---|---|---|---|
| Ionisation energy and terms | exact (and spectroscopic) | spectroscopic | spectroscopic |
| Rate | exact | calibrated in its static one-electron part; the many-electron factor and the frequency dependence uncalibrated | uncalibrated |
| Polarizability at the driver | exact | calibrated at zero frequency (Ne⁺, Ar⁺) and at 270 nm (Ar⁺) | uncalibrated, argon only |
| Cubic response | exact at zero frequency | uncalibrated | uncalibrated |
| Photoabsorption | exact | Ne⁺ measured from 40 to 71 eV; Ar⁺ calculated | none until a calculation for each ion is curated |

*Spectroscopic* means a measured or critically evaluated level, with the uncertainty of
its record. The grade is a property of each model object and of each stage record.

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
that of hydrogen in the scaled pulse, which lasts $Z^2$ times as long. The powers in (2)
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

Both are far below any other uncertainty in this proposal. The model applies the
reduced mass and states the relativistic term as its uncertainty.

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
He⁺ with $Z=2$, $I_p$ four times hydrogen's, hydrogen's structure coefficient and
hydrogen's $\alpha=6.0$ is therefore hydrogen's model in (1), identically, and He⁺ needs
no constant of its own.

**What Tong and Lin's constants were fitted to.** They computed static rates of one
electron in a model potential by complex scaling, and chose $\alpha$ so that the
tunnelling rate times $S$ follows them from the tunnelling regime to above the barrier.
Their Table 2 gives $\alpha=8.0$ for Ne⁺ and for Ar⁺, beside 9.0 for the neutrals and
6.0 for hydrogen. For other species they suggest 6 for an s electron and 9 for higher
partial waves, with which the rates of the cases they examined agree "within 50%"; those
cases bind by 0.15 to 1.5 a.u. The constants are therefore statements about one electron
in a model potential in a static field.

**The calibration policy of the first stage, and how far it extends.**

| Part of the model | Tested, for the neutrals, against | For Ne⁺ and Ar⁺ | For the higher stages |
|---|---|---|---|
| The static rate and $S$ | Exact one-electron static rates | The same: Tong and Lin's $\alpha=8.0$, and for Ar⁺ Zhang et al.'s static rates in three potentials, whose spread is the uncertainty of the potential | Nothing. $\alpha=9$, outside the fitted range for the later stages |
| The frequency dependence, $c=5.25$ in $Q$ | One-electron time-dependent calculations of argon | Nothing in hand. The form is covariant and $c$ is a pure number, so it is carried over; a calculation of Ar⁺ in its curated potential would test it | Nothing |
| The many-electron factor $N_\mathrm{eff}$ | All-electron calculations and measured yields | Nothing isolates it. Published many-electron calculations of Ar⁺ give harmonic spectra, not rates | Measured yields, to a factor of about four (section 4.5) |

The policy extends in its first row only. This is why Ne⁺ and Ar⁺ are graded
*calibrated in the static one-electron part* and not simply *calibrated*.

For the neutrals $N_\mathrm{eff}$ is 1.0 for neon and argon, where counting the
electrons along the field gives two: the value set from the all-electron references is
half the count. Whether that
half belongs to the closed shell or to tunnelling from a p shell in general is not
known. Section 4.4 gives the count for the ions; Q4 asks what multiplies it.

#### 4.4 The state the first stage leaves, and the terms of the next ion

**The ion is born aligned.** By (6) tunnelling from the closed shell removes an $m=0$
electron in preference, so the hole of Ne⁺ or Ar⁺ is along the field: the ion is in the
sublevel $M_L=0$ of its ²P term and not in a statistical mixture of the three. Brown and
van der Hart take that sublevel as the initial state of their calculation for the same
reason.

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
its ground term. Each sublevel's rows sum, over its five electrons, to the statistical
shares of the terms, 3/5, 1/3 and 1/15, as rotational invariance requires; this was
checked.

**The rate.** Let $P_0$ be the probability that the hole is in $m_h=0$, and $I_P$,
$I_D$, $I_S$ the ionisation energies to the three terms. Then

$$\begin{aligned}
W_2={}&P_0\Big[\tfrac23w_0(I_D)+\tfrac13w_0(I_S)+3\,w_1(I_P)+w_1(I_D)\Big]\\
&+(1-P_0)\Big[\tfrac32w_0(I_P)+\tfrac12w_0(I_D)+\tfrac32w_1(I_P)
+\tfrac76w_1(I_D)+\tfrac13w_1(I_S)\Big].
\end{aligned}\tag{7}$$

Three values of $P_0$ have a meaning:

- **birth**, $P_0=1$: the ion as tunnelling leaves it;
- **dephased**, $P_0=5/9$: the hole along the field is the superposition
  $\sqrt{2/3}\,|{}^2P_{3/2}\rangle-\sqrt{1/3}\,|{}^2P_{1/2}\rangle$, which the spin-orbit
  splitting turns with a period of 23.3 fs in Ar⁺ and 42.7 fs in Ne⁺ (from the curated
  splittings, 1431.58 and 780.42 cm⁻¹). Averaged over that period, or over ions born at
  different times in a longer pulse, $P_0=(2/3)^2+(1/3)^2$;
- **statistical**, $P_0=1/3$: no memory of the first stage.

For Ar⁺, with the terms of Ar²⁺ at 1.67 and 4.06 eV above its ground term (the
literature values in Brown and van der Hart's Table I), (7) evaluated with optmat's
static rate (6), the structure coefficient held equal for the channels, gives, in units
of $w_0(I_P)$:

| Field (a.u.) | Intensity (W/cm²) | birth | dephased | statistical | birth / statistical |
|---|---|---|---|---|---|
| 0.100 | 3.5×10¹⁴ | 0.16 | 0.80 | 1.12 | 0.14 |
| 0.129 ($F_b$) | 5.8×10¹⁴ | 0.23 | 0.86 | 1.18 | 0.20 |
| 0.200 | 1.4×10¹⁵ | 0.41 | 1.01 | 1.31 | 0.31 |

Three things follow.

1. A model that puts one electron at the ground-term energy with statistical weights is
   close to the statistical column, and overstates the rate of the ion as it is born by
   a factor of three to seven.
2. The dephased ion is 0.71 to 0.77 of the statistical one. For pulses much longer
   than the spin-orbit period the correction is modest; for a few-cycle pulse it is
   not.
3. Whatever $P_0$, the energy an event takes from the field is that of the term it
   leaves, not that of the ground term.

**What this estimate is not.** It is first-order angular-momentum algebra with a
leading-order rate. It leaves out the coupling of the channels by the field, the
spin-orbit structure of the residual ion, and any dependence of the structure
coefficient on the term. The many-electron calculations show that the channels do
interfere: Brown and van der Hart find that the first excited threshold, ¹D, dominates
the harmonics of the $M=0$ ion, as the first row of the table says, and also that the
lowest threshold must be kept because it shapes the structure leading to the others.
Hassouneh et al. find the harmonic yield of the $M_L=1$ ion a hundred times that of the
$M_L=0$ ion at 800 nm and 4×10¹⁴ W/cm²; (7) gives a ratio of 9.2 between the *rates*
of the two sublevels there. A harmonic yield is not a rate, so the two numbers are
recorded side by side and nothing is concluded from them.

#### 4.5 The higher stages

The ionising orbital is the outer p shell for all six stages of neon and argon (3p⁶ →
3p⁵ → 3p⁴ → 3p³ → 3p² → 3p → 3s² in argon), and the ground terms run ¹S, ²P, ³P, ⁴S, ³P,
²P, ¹S. Stages two, three and four each leave an ion with three terms in its ground
configuration; the fifth and sixth leave one. The proposal for these stages is the
formula of section 4.3 with:

- the ionisation energies and term energies from the NIST database;
- a structure coefficient from the Hartree formula, compared with the Hartree-Fock
  values Mironov et al. tabulate for argon's ions (the record `mironov_2025` notes a
  doubt about the normalisation as printed, which must be settled first);
- $\alpha=9$ in $S$;
- the shares of the residual terms from the coefficients of fractional parentage, for
  an ion with statistical sublevels (Q2);
- $N_\mathrm{eff}$ as Q4 decides.

Nothing here is calibrated, and the frequency dependence is carried over from argon.

**What measured yields can and cannot do.** The logarithmic slope of (6) is
$d\ln w/d\ln F=2F_0/3F-(2n^*-1)$, which is 13 for Ar⁺ at $F_b$: the rate goes as the
intensity to the power 6.6. A factor of two in the rate is 11 % in intensity. Augst et
al. state their relative intensities to 25 % and their absolute intensity to a factor
of two. An appearance intensity known to 25 % therefore fixes the rate to a factor of
$1.25^{6.6}=4.3$ at best. The comparison with measured yields is a test at that level,
and the uncertainty factor of an uncalibrated stage is set by it (Q5).

#### 4.6 What the rate equations need

For populations $p_Z$ with $\dot p_Z=w_{Z-1}p_{Z-1}-w_Zp_Z$ a propagation code needs,
for each stage: the cycle-averaged and instantaneous rates for a field; the energy per
event, which is the weighted energy of the channels (section 4.4, point 3); and the
maximum field to which the model holds. All of these exist for the first stage
(`cycle_averaged_rate`, `instantaneous_rate`, `channel_rates`, `energy_per_event`,
`energy_loss_rate`) and are simply required of every stage.

The equations above carry the charge and nothing else. The alignment of each ion and
the term in which it was left are a memory they do not have: a stage's rate is computed
for a declared alignment of its initial ion, and the shares of its residual terms are
reported but not passed to the next stage (Q11).

#### 4.7 The polarizability of an ion below its first resonance

**One resonance.** For frequencies below the first allowed line $E_1$,

$$\alpha(\omega)=\sum_n\frac{f_n}{E_n^2-\omega^2}
=S(-2)+S(-4)\,\omega^2+\dots\;\approx\;
\frac{\alpha(0)}{1-\omega^2/\omega_0^2},\qquad
\omega_0^2=\frac{S(-2)}{S(-4)}\;\ge\;E_1^2 .\tag{8}$$

The one-resonance form reproduces the first two terms of the expansion exactly, and
its resonance cannot lie below the first line, because every term of $S(-4)$ is at most
$1/E_1^2$ times the same term of $S(-2)$. For He⁺ the form can be tested against (5):
with $\omega_0=44.78$ eV it is within 1.1×10⁻⁵ at 270 nm and 1.6×10⁻⁴ at 140 nm.

**Two published points fix it, badly.** For Ar⁺ the static value is 6.834 a.u. (Wang et
al., coupled cluster) and the value at 270 nm is 7.18 a.u. (Popmintchev et al.,
multiconfiguration self-consistent field, their Table S2). Their ratio, 1.051, gives
$\omega_0=20.9$ eV. But the dispersion to be measured is 5 %, and the two calculations
are different methods: an error of 3 % in the second value moves $\omega_0$ to 16.7 or
33.5 eV. The neutral in the same table, 12.06 a.u., is 0.8 % above optmat's argon model
at 270 nm (11.96 a.u.), which is a measure of that method's error for a closed shell.

The model therefore states a band and not only a curve:

- the central curve is (8) with $\omega_0$ from the two points, where they give a value
  above $E_1$;
- the band is bounded by $\omega_0=E_1$ (the most dispersion the sum rules allow) and
  $\omega_0\to\infty$ (none), combined with the uncertainty of the static value.

With the central curve the ratio of the ion's polarizability to the free electron's,
$\alpha\,\omega^2$ in atomic units, is

| Driver (nm) | 1030 | 800 | 515 | 343 | 270 | 200 | 140 |
|---|---|---|---|---|---|---|---|
| Ar⁺, $\alpha$ (a.u.) | 6.86 | 6.87 | 6.93 | 7.04 | 7.18 | 7.49 | 8.33 |
| Ar⁺, $\alpha\omega^2$ | 0.013 | 0.022 | 0.054 | 0.12 | 0.20 | 0.39 | 0.88 |
| He⁺, $\alpha\omega^2$ | 0.0006 | 0.0009 | 0.002 | 0.005 | 0.008 | 0.015 | 0.031 |

In the infrared the dispersion is below 1 % and the static value is all that matters.
Below about 200 nm the ion's term approaches the free electron's and the band is wider
than 10 %: there a calculation of the dynamic polarizability is wanted (section 5.3), and
the model says so through `status`.

**One published point.** For Ar²⁺ to Ar⁶⁺ only the values at 270 nm exist: 5.01, 3.03,
2.46 and 2.21 a.u. for Ar²⁺, Ar³⁺, Ar⁵⁺ and Ar⁶⁺, with no entry for Ar⁴⁺. The bound of
(8) still applies. Take as the first allowed line of Ar²⁺ the lowest odd level in Brown
and van der Hart's table, 3s3p⁵ ³P° at 14.10 eV (to be confirmed against NIST when the
levels are curated). Then the static value lies between 0.894 and 1 times the value at
270 nm, so the dispersion between 270 nm and the infrared is an uncertainty of at most
11 %; the same bound, with its own first line, applies to each higher ion. Ar⁴⁺ is
interpolated between its neighbours, 2.75 ± 0.29 a.u., the uncertainty being half their
difference. The method's own error is unknown: the grade is uncalibrated, and the stated
uncertainty is the larger of the band and 10 % (Q5).

**An open shell.** An ion in a P term has a polarizability that depends on its
sublevel. In LS coupling

$$\alpha(M_L)=\alpha_s+\alpha_t\,\frac{3M_L^2-L(L+1)}{L(2L-1)},\qquad
\alpha(0)=\alpha_s-2\alpha_t,\quad\alpha(\pm1)=\alpha_s+\alpha_t\quad(L=1),$$

and the mean over the sublevels is the scalar part,
$\alpha_s=[\alpha(0)+2\alpha(\pm1)]/3$. The model publishes $\alpha_s$. The ion as it is
born has its hole along the field and responds with $\alpha(0)$, which differs from the
mean by $2\alpha_t$; no tensor part is in hand for Ne⁺ or Ar⁺, and neither published
table says which component or mean it gives. That is part of the stated uncertainty and
a paper to find (section 5.3).

#### 4.8 The cubic response

Tarazkar, Romanov and Levis computed the degenerate four-wave-mixing hyperpolarizability
of He, Ne, Ar and Kr and their ions to the sixth by multiconfiguration cubic response,
in the Taylor convention optmat uses (the record `tarazkar_2016`). Their Table II gives
the nonlinear index at zero frequency and at one short wavelength for each species; with
their conversion, $n_2\,[\mathrm{cm^2/W}]=8.28\times10^{-23}\,\gamma\,[\mathrm{a.u.}]$,
the static values are

| | He⁺ | Ne⁺ | Ar⁺ | Ar²⁺ | Ar³⁺ | Ar⁴⁺ | Ar⁵⁺ | Ar⁶⁺ |
|---|---|---|---|---|---|---|---|---|
| $\gamma(0)$ (a.u.) | 1.29 | 9.7 | 200 | 51 | 12 | 2.4 | −0.56 | −3.2 |

Removing one electron reduces the response by 33 in helium, 11 in neon and 5.8 in argon.
The conversion states no density (TC-256). The values are for the ground term of each
ion; for a P term the paper takes the mean $(\gamma_{xxxx}+2\gamma_{zzzz})/3$ over the
sublevels.

- **He⁺ is a check of the method.** The exact value is 1.3019 a.u. (section 4.2); the
  computed one is 1.29, within the rounding of the table.
- **Accuracy.** The authors report convergence with the active space to within about
  5 % at 800 nm. No other calculation of an open-shell ion is in hand to compare with.
- **Dispersion.** The wavelength dependence is in figures and in a supplement that is
  not in hand. The second column of the table is at a wavelength that differs for each
  species and is not printed. For He⁺, (2) gives the dispersion from hydrogen's, for
  which Bishop and De Kee's sum rules are a curated record whose hydrogen entries were
  not extracted.

The proposal is the static value with its grade, He⁺ exact, the others uncalibrated,
and a `support` that ends where the static value stops being adequate (Q10).

#### 4.9 Photoabsorption, and the ions in the harmonic band

Above the first line the polarizability is complex, and its imaginary part is the
photoabsorption cross-section: $\sigma=(\omega/\varepsilon_0c)\,\mathrm{Im}\,\alpha$ in
SI, or 109.76 Mb eV times $g$. The construction is that of `optmat.gas.euv`: lines, a
continuum, and the sum rules $S(0)=N$ for the $N$ electrons of the ion and
$S(-2)=\alpha(0)$, which tie the harmonic band to the static polarizability of section
4.7.

- **He⁺: exact**, from (3) and (4), at every frequency.
- **Ne⁺: measured.** Kjeldsen's review reports absolute cross-sections by Covington et
  al. from 40 to 71 eV, with a resolution of 2 to 22 meV, and gives 10 to 20 % as the
  typical accuracy of the method. It also reports that the calculation compared there
  is almost a factor of two above the measurement at 70 eV. The primary paper is not
  in hand.
- **Ar⁺: calculated.** Hassouneh et al. give the cross-section in two R-matrix models,
  with the Cooper minimum at 59 and at 55 eV; by their account the models differ by
  about 10 % at high energy and 50 % around the minimum. The review states that no
  cross-section of an argon ion had been measured at its date (2006); Brown and van der
  Hart cite a later experiment, to be requested.
- **The higher argon ions.** Popmintchev et al. show opacities of argon from a
  radiative-atomic code with screened-hydrogenic levels: steady-state populations of all
  levels of all ions at electron temperatures of 4 to 12 eV, chosen to give integer mean
  charges. Those are not the cross-sections of ions in their ground states: the excited
  levels are populated and the charge states are mixed. They are not curated as an ion's
  absorption (Q8). What is proposed is a cross-section for each ion from a named
  atomic-structure calculation; the review compares measurements with the Opacity
  Project's and notes that the quality of those calculations varies.

**Between the first line and the threshold** the absorption of an ion is a set of lines
and autoionising resonances that a smooth continuum does not describe, as for the
neutrals. A model either carries the lines with their strengths or declares the
interval excluded through `intervals`, as the registry's models do.

**A consistency check, recorded and not required.** The static polarizability computed
from the curated absorption and lines of an ion, by $S(-2)$, can be compared with the
value of section 4.7. For He⁺ they agree identically; for Ar⁺ the difference measures
how complete the calculated absorption is.

### 5. Primary sources and data

#### 5.1 In hand: curated source records

| Record | Gives | Section |
|---|---|---|
| `nist_asd_2026` | Second ionisation energies and the fine structure of Ne⁺ and Ar⁺; He⁺'s as a check. To be extended by query: energies of stages three to six of neon and argon, and the terms and fine structure of each residual ion | 4.4, 4.5 |
| `hohm_2012` | Second ionisation energies | 4.3 |
| `tong_2005` | $\alpha$ and the potentials of Ne⁺ and Ar⁺; $\alpha$ of hydrogen | 4.3 |
| `zhang_2014` | Static one-electron rates of Ar⁺ in three potentials; potentials of Ne⁺ and Ar⁺ | 4.3 |
| `scrinzi_1999` | Static rates by complex scaling: helium (a dataset) and hydrogen (not yet extracted) | 4.3, 8 |
| `ammosov_1986`, `mironov_2025` | Structure coefficients of the ions | 4.3, 4.5 |
| `wang_2021` | Static polarizabilities of He⁺, Ne⁺, Ar⁺ | 4.7 |
| `tarazkar_2016` | The ions' static cubic response (its Table II; today only the neutrals' rows are datasets) | 4.8 |
| `bishop_1996` | Dispersion sum rules of hydrogen's hyperpolarizability (not yet extracted) | 4.8 |
| `boyle_1966` | Hydrogen's exact static values (in its notes) | 4.2 |
| `augst_1989`, `augst_1991` | Appearance intensities of the charge states of the rare gases at 1053 nm (figures only; nothing is a dataset) | 4.5 |
| The hydrogen rate references of TC-833 | One-electron yields of hydrogen at 400 to 1600 nm | 4.2, 8 |

#### 5.2 In the library, read for this proposal, not yet source records

| Paper | Gives | Read for |
|---|---|---|
| Popmintchev et al. 2015, supplement | Polarizability and nonlinear index of Ar and of Ar⁺, Ar²⁺, Ar³⁺, Ar⁵⁺, Ar⁶⁺ at 270 nm (Table S2); opacities of argon plasmas (Fig. S7) | The six values, re-read against the table's image |
| Hassouneh et al. 2018 | Calculated photoionisation of Ar⁺; harmonic yields of its sublevels | The minimum's positions and the factor between sublevels |
| Brown and van der Hart 2012 | The thresholds of Ar⁺ (Table I); the dominance of the ¹D channels | The term energies, re-read against the table's image |
| Kjeldsen 2006 | Review of measured photoionisation of ions | Ne⁺'s range; the absence of argon ions |
| Schultze et al. 2011 | Yields of Ar⁺ to Ar⁶⁺ resolved across a focus, compared with a tunnelling model | That the six stages are measured; the pulse is to be read at curation |

Numbers verified in the library for this draft: the six polarizabilities at 270 nm;
the static nonlinear indices of Table II of Tarazkar et al. (the library marks one cell
of that table unresolved; the optmat record checked the table against its image);
Tong and Lin's Table 2; Brown and van der Hart's Table I. The static polarizabilities
are those of optmat's curated datasets.

#### 5.3 To be requested or made

- **Covington et al.**, the absolute photoionisation of Ne⁺ that Kjeldsen reviews
  (its reference 27).
- **The photoionisation experiment on Ar⁺** that Brown and van der Hart cite (their
  reference 17).
- **The supplement of Tarazkar et al. 2016** (its tables of the dc Kerr and
  second-harmonic responses at several wavelengths).
- **The tensor polarizabilities of Ne⁺ and Ar⁺**: the work Tarazkar et al. cite for the
  mean over the sublevels of a P term (their reference 37), or another.
- **Dynamic polarizabilities of Ar⁺ and the higher argon ions between 140 and 300 nm**:
  a calculation, where the one-resonance band exceeds 10 %.
- **A source for the hydrogen formulas (4)**, a textbook or the original papers.
- **One-electron time-dependent calculations**: hydrogen at 1.1 to 4.1 µm (He⁺ at 270
  to 1030 nm under the scaling), and Ar⁺ in its curated potential at 270 to 1030 nm.
  These can be made with the code behind the curated hydrogen yields of
  `travers_2026_trecx`, or with another one-electron solver.
- **All-electron rates or yields of Ar⁺ by sublevel**, from the groups whose harmonic
  spectra are cited here.
- **Photoionisation cross-sections of Ar²⁺ to Ar⁶⁺ and Ne²⁺ to Ne⁶⁺** in their ground
  states from a named calculation, such as the Opacity Project's; a record of the data
  service, with the version and the query, is to be made.

### 6. Proposed interface

Names are provisional.

**The stages.**

```text
optmat.gas.ions

charge_states("Ar")        -> ("Ar", "Ar+", "Ar+2", "Ar+3", "Ar+4", "Ar+5", "Ar+6")

ionisation_stage("Ar", 2)  -> IonisationStage
    .initial, .final       "Ar+", "Ar+2"
    .charge                2: the charge the electron leaves behind
    .ionization_energy     J, ground level to ground level
    .orbital               the ionising shell, (n, l)
    .terms                 the terms of the final ion's ground configuration:
                           (label, energy above its ground level in J, source)
    .grade                 "exact" | "calibrated" | "uncalibrated"
    .sources, .reasons
```

**The rates.** The existing function and class, extended to an ion.

```text
optmat.gas.ionisation_rates

ionisation_rate_model("Ar+", wavelength, model="default", alignment="dephased")
    -> IonisationRateModel             today's class
       .charge                         2
       .channels                       Channel(label, ionization_energy, weight, source),
                                       one per sublevel removed and residual term
       .alignment                      "birth" | "dephased" | "statistical", or P0
       .alignment_band(E)              the rate at "birth" and at "statistical"
       .grade, .uncertainty_factor, .reasons
       cycle_averaged_rate, instantaneous_rate, channel_rates,
       energy_per_event, energy_loss_rate, maximum field: unchanged in meaning

ionisation_ladder("Ar", wavelength, stages=3, alignment="dephased")
    -> tuple of IonisationRateModel, the first stage first
```

`ionisation_rate_model("Ar", ...)` is unchanged. The ladder's first element is that
model, to the last bit. `IonisationRateModel.from_parameters` gains `charge=1`.
`alignment` is refused for a stage whose initial species has no sublevels (the neutral,
He⁺).

**The optics.**

```text
optmat.gas.models.registry

models("He+")   -> {"exact/He+": ...}
models("Ar+")   -> {"one-resonance/Ar+": ...}
models("Ar+3")  -> {"one-resonance/Ar+3": ...}

    .complex_polarizability(wavelength)    C m2/V, as every model of the registry
    .polarizability_band(wavelength)       the bounds of section 4.7
    .intervals, .absorbing, .status        as every model; "status" names where the
                                           band exceeds 10 %
    .grade, .reasons

optmat.gas.nonlinear

hyperpolarizability_models()["Ar+"]        gamma3, n2, gamma_si, support, as a gas's;
                                           .grade
```

In the harmonic band the ion's model is of the form OEP 10 gives the neutrals', under
the same registry.

**Uncertainty.** A rate carries `uncertainty_factor`, as today; a polarizability a
band; a cubic response a relative uncertainty. A species or quantity optmat does not
have raises the registry's error with the reason. A quantity outside a model's range
returns NaN and is never extrapolated.

### 7. Implementation strategies

**A. Ions as species of the existing machinery.** An ion is a material (it is already);
its rate is an `IonisationRateModel` with a charge and term channels; its optics are
models of the registry. A small module, `optmat.gas.ions`, holds the stage records and
the ladder.

- For: one class for all rates, so the calibration, the consistent averaging and the
  maximum field are shared and tested once; TC-440 already made this choice for data;
  the first stage is untouched.
- Against: `ionisation_rate_model` and the registry accept species outside the `Gas`
  enumeration, which every caller of `as_gas` must tolerate; the alignment is a new
  argument on a public function.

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

| | Check | Against | Tolerance, and what sets it |
|---|---|---|---|
| V1 | He⁺'s rate | Hydrogen's model in (1) | Rounding: the model is covariant |
| V2 | He⁺'s rate | One-electron calculations of hydrogen at four times the wavelength: the curated ones cover He⁺ from 100 to 400 nm | That of the hydrogen comparison (TC-833) |
| V3 | He⁺ in the infrared | Hydrogen at 3.2 and 4.1 µm, to be calculated; meanwhile exact static rates of hydrogen, once extracted | Recorded; the grade's range says where a time-dependent reference exists |
| V4 | (4) and (5) | The sums of section 4.2; 9/2; the reduced-mass energy against NIST | 10⁻⁸ for the sums; 5×10⁻⁵ for the energy, the relativistic term |
| V5 | The one-resonance form | (5) for He⁺ | 2×10⁻⁴ down to 140 nm, the value found here |
| V6 | The static rates of Ne⁺ and Ar⁺ | Tong and Lin's fitted curve; Zhang et al.'s rates of Ar⁺ in three potentials | The spread of the three potentials |
| V7 | The channel table | The statistical shares 3/5, 1/3, 1/15 for every sublevel; the rate of a statistical ion against a direct sum | Rounding |
| V8 | The first stage | Today's model through the ladder | Bit for bit |
| V9 | The ladder | The measured yields of Ar⁺ to Ar⁶⁺ across a focus, and the appearance intensities at 1053 nm, by rate equations over the focal volume | Recorded. A factor of four in rate is what the intensities allow (section 4.5) |
| V10 | The alignment | The rate ratio of the sublevels of Ar⁺ against the published many-electron calculations, when rates by sublevel are obtained | Recorded; it decides Q3 and Q4 |
| V11 | The polarizability | The neutral of the same published table against optmat's argon at 270 nm | Recorded: 0.8 % |
| V12 | The cubic response | He⁺ against 10665/8192; the neutrals of the same table against optmat's fits | 1 % for He⁺, the table's rounding; recorded for the neutrals |
| V13 | The absorption | $S(0)=N$ and $S(-2)=\alpha(0)$ for each ion with a curated cross-section | Identity for He⁺; recorded for the others |
| V14 | The frequency dependence for an ion | A one-electron calculation of Ar⁺ in its curated potential, to be made | Recorded; until then $c$ is carried over and the grade says so |

Nothing proposed is fitted to a measurement of an ion. V9 and V10 are comparisons whose
outcome is reported in the manual whatever it is.

### 9. Documentation

- A manual page, *Ions of the rare gases*: the stages and their terms; the grades; the
  scaling; the aligned ion and the channel table; the one-resonance band; what is
  refused and why.
- {doc}`../ionisation_rates` and the theory chapter: the paragraph "The second
  electron" is replaced by a section on the stages, with the comparison of V9.
- {doc}`../ionisation`: the parameters of the ions, including the higher stages.
- {doc}`../nonlinear` and {doc}`../euv`: the ions' rows.
- {doc}`../propagation`: the ladder and the ions' models in the table of the surface,
  with an example.
- {doc}`../wanted`: the items of section 5.3.
- Gallery: the rates of the six stages of argon against intensity with their bands; the
  polarizability of Ar⁺ with its band beside the free electron's; He⁺ exact beside its
  one-resonance form.

### 10. Compatibility and impact

- **Nothing existing changes value.** The neutral's rate, parameters and optics are
  untouched; V8 holds the first stage bit for bit.
- **The public surface grows**: `optmat.gas.ions`; `charge` on `from_parameters`;
  `alignment` on `ionisation_rate_model`; ion species accepted where only gases were.
  The snapshot of signatures records each.
- **New materials**: the multiply charged ions of neon and argon (Q1 for their names).
- **Vocabulary**: a quantity for a term's share of a rate channel if `level_energy`
  and the existing parameter kinds do not cover it.
- **Datasets marked `check` become inputs**: Tong and Lin's $\alpha$ of the ions, and
  the ions' rows of Tarazkar et al.'s table become datasets. Each change of use is a
  register entry.
- **Cost.** The rates are those of the first stage, a few times over. The exact He⁺
  polarizability is a sum and a quadrature, tabulated once.
- **For solprop.** A code that asks for one stage gets today's model. What it does with
  the alignment is its own choice, and optmat's default is a declared one.

### 11. Alternatives considered

- **One formula for every stage, with the ground-term energy and statistical
  weights**, the simplest extension. Rejected as the only
  offering: section 4.4 shows it wrong by three to seven for the second stage of an
  aligned ion. It remains available as `alignment="statistical"`.
- **Fit the higher stages to measured yields.** Rejected: the intensities do not
  constrain the rates well enough (section 4.5), and a fit would hide that.
- **Solve the ions' time-dependent Schrödinger equation in optmat.** Out of scope; the
  curated potentials and the reference yields are what optmat contributes to that.
- **Curate the plasma opacities as the ions' absorption.** Rejected: they are not
  properties of an ion (section 4.9).
- **A full dynamic polarizability for each ion from its own oscillator distribution**
  at the driver, as for the neutrals. Deferred: the lines of the open-shell ions and
  their strengths are a curation of their own; the one-resonance band is honest about
  what is known meanwhile, and phase 7 moves towards it.
- **The static polarizability at every wavelength.** Adequate in the infrared, and
  wrong by 5 % at 270 nm and more below; the band costs nothing.

### 12. Phases

Each phase can be merged alone; what a later one needs from an earlier is stated.

1. **Stages.** Materials for the multiply charged ions (Q1); the ionisation energies of
   stages three to six of neon and argon and the terms and fine structure of each
   residual ion, from NIST; `charge_states` and `ionisation_stage`; the manual's table.
2. **He⁺.** `charge` in the rate model; the rate by scaling; the exact polarizability
   and oscillator distribution; the static cubic response. V1, V2, V4, V5, V12.
   Independent of phase 1.
3. **Ne⁺ and Ar⁺ rates.** Term channels and the alignment; the constants of Tong and
   Lin as inputs. V6, V7, V8. Needs phase 1's term energies for two ions.
4. **The higher stages and the ladder.** The uncalibrated models; the comparison with
   measured yields, V9. Needs phases 1 and 3.
5. **Optics of Ne⁺ and Ar⁺ at the driver.** The one-resonance models with their bands;
   the cubic response. V11, V12.
6. **The higher argon ions at the driver.** The 270 nm values curated, Ar⁴⁺
   interpolated, each with its uncertainty.
7. **The harmonic band.** He⁺ exactly; Ne⁺ and Ar⁺ from curated cross-sections with
   their lines or excluded intervals; the higher ions when a calculation is curated.
   V13. Requires OEP 10's registry form and the papers of section 5.3.

Phases 2 and 3 serve the first use, a driver that reaches the second stage.

### 13. Open questions

- **Q1. Names of the multiply charged ions.** `Ar2+` would read as the dimer cation
  beside the registry's `N2+`; repeated signs (`Ar++++++`) follow the two dications but
  do not scale. *Recommended:* `Ar+2` to `Ar+6`, with `Ar+` unchanged and the existing
  `N2++` and `O2++` kept.
- **Q2. Channels by term, or the ground term only?** *Recommended:* by term for the
  second stage of neon and argon, where the shares are algebra and the energies
  spectroscopy; for the higher stages, by term with statistical parentage, marked
  uncalibrated. The ground term alone stays available for comparison.
- **Q3. The default alignment.** *Recommended:* `"dephased"`, with `alignment_band`
  giving the limits. A code that follows few-cycle pulses should ask for `"birth"`.
- **Q4. The many-electron factor of an ion.** The neutral's $N_\mathrm{eff}$ is
  half its count of electrons along the field. *Recommended:* multiply the ion's count
  by the same half and let the uncertainty factor cover the other choice, until V10
  decides.
- **Q5. The numbers of the uncertainties.** *Proposed, as judgements:* He⁺ as
  hydrogen; Ne⁺ and Ar⁺ a factor 2.5, beside 1.5 for the neutrals; the higher stages a
  factor 4, which is what V9 can test; 10 % as the floor for a polarizability from one
  calculation; 5 % plus the unknown method error, stated as 20 %, for the ions' cubic
  response.
- **Q6. Is the species the ion or the stage of the parent?** *Recommended:* the ion
  (strategy A), with the ladder for those who think in stages.
- **Q7. The centre of the one-resonance band.** From the two published points, or from
  the first line and the static value alone. *Recommended:* the two points where they
  give a resonance above the first line, the bounds as the band.
- **Q8. The higher ions' absorption.** *Recommended:* refuse it until a cross-section
  of each ion in its ground state is curated; do not publish the plasma opacities.
- **Q9. Krypton and xenon.** *Recommended:* out of this OEP. Their second energies and
  fine structure exist and krypton's ions are in the cubic-response table, but Tong and
  Lin give no constant for them and no polarizability of their ions is in hand.
- **Q10. The dispersion of the ions' cubic response.** *Recommended:* publish the
  static value with a `support` that ends where a 20 % rise is possible, and request
  the supplement; do not digitise the figures first.
- **Q11. Should the ladder carry the terms from stage to stage?** *Recommended:* no.
  The shares are reported; the next stage assumes the ground term with the declared
  alignment. A model with a memory of terms is a research question for the consumer.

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

The rate theory of the first stage, and the papers behind it, are cited through the
manual ({doc}`../user-guide/ionisation-theory`) and the register entries TC-655 to
TC-659 and TC-846 to TC-848. The papers of section 5.3 are named there by the works
that cite them and have no reference here, because none has been read.

## Part II — Implementation record

None yet.

## Part III — History

- 2026-12-18: Drafted.
- 2026-12-18: Tracking issue opened, [#57](https://github.com/LupoLab/optmat/issues/57).
