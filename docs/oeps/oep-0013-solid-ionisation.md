# OEP 13 — Ionisation of transparent solids: rates, avalanche laws and parameter sets

| | |
|---|---|
| **OEP** | 13 |
| **Title** | Ionisation of transparent solids: rates, avalanche laws and parameter sets |
| **Author** | Chris Brahms |
| **Drafting agent** | Opus 5.6 |
| **Status** | Draft |
| **Review status** | Not reviewed |
| **Reviewers** | — |
| **Type** | Feature |
| **Created** | 2026-12-28 |
| **Resolution** | — |
| **Requires** | — |
| **Supersedes** | — |
| **Superseded-by** | — |
| **Implementation** | — |
| **Manual pages** | — |

## Part I — Proposal

### 1. Abstract

A propagation code that models filamentation or white-light generation in a transparent
solid needs to know how fast a field creates carriers, how fast those carriers create
more, and with which material parameters. optmat holds curated inputs for this and no
model. This OEP proposes a module, `optmat.solid.ionisation`, with two photoionisation
rates behind one interface (a measured multiphoton power law and the Keldysh rate, the
latter bare or scaled to a measurement), three avalanche laws (none, a corrected simple
law and dynamical rate equations), and named parameter sets for fused silica, sapphire
and YAG that say which curated record each number comes from and how well founded it is.
Linear and circular light are covered, and any other polarisation is refused. optmat
supplies the laws and parameters; solprop integrates the carriers and computes their
effect on the pulse. Success is judged by agreement of the closed-form rate with direct
integration of the same theory and with Kane's tunnelling limit, by reproduction of the
measured rates each set is scaled to, and by the limits of the avalanche laws. The
proposal does not claim a predictive rate: with plausible masses and gaps the unscaled
rate changes by orders of magnitude, which is why the parameter sets matter as much as
the formula.

### 2. Motivation and scope

**The use.** solprop's
[SEP 5](https://github.com/LupoLab/solprop/blob/main/docs/dev/seps/sep-0005-solid-ionisation.md)
([solprop issue #116](https://github.com/LupoLab/solprop/issues/116)) adds
photoionisation, carrier dynamics and the resulting currents to propagation in bulk
solids. By decision D15 of its
[SEP 3](https://github.com/LupoLab/solprop/blob/main/docs/dev/seps/archive/sep-0003-optmat-materials.md),
optmat owns the solid rate models, their normalisation and their validation. SEP 5 names
that work, unwritten so far, as a condition of its acceptance (its §3.2). This OEP is
that work package.

**In scope:**

- the multiphoton rate from a measured coefficient;
- the Keldysh rate for a two-band solid, with its normalisation and its misprinted
  argument settled, bare or scaled to a measured rate;
- linear and circular polarisation;
- the heating power of a carrier (Drude), the impact threshold, and the avalanche laws;
- named parameter sets for fused silica, sapphire and undoped YAG;
- a constructor from explicit parameters, for any other solid.

**Out of scope:**

- the time integration of the carrier density, its depletion, trapping and diffusion,
  the plasma current and the energy taken from the pulse: these are solprop's;
- elliptical polarisation and polarisation that changes along a pulse. No published rate
  was found; the interface refuses it (Q5);
- rates resolved within the optical cycle;
- the dependence on crystal orientation;
- band gaps that move with excitation, defects, and memory between pulses;
- damage thresholds as a model. The curated thresholds are validators here;
- metals and semiconductors absorbing one photon.

### 3. Context

**What optmat has today.**

- {doc}`../silica` states that the data for multiphoton and field ionisation of silica
  are curated and that their models are next.
- The curated data are entries TC-325 to TC-392 and TC-543 to TC-651 of the review
  register. They include
  the multiphoton coefficients and avalanche coefficients of `lenzner_1998` (TC-601) and
  `mero_2005` (TC-603), and the inputs of the simulations of `couairon_2005`,
  `jing_2012`, `rethfeld_2004` and `stuart_1996`.
- The vocabulary has `band_gap`, `effective_mass`, `electron_collision_time`,
  `electron_trapping_time`, `avalanche_coefficient`, `atom_density`,
  `multiphoton_absorption_coefficient`, `multiphoton_ionization_cross_section` and
  `multiphoton_ionization_polarization_ratio`.
- `optmat.gas.ionisation_rates` is the pattern for a rate model: identity, status,
  sources, a stated reason per choice, overrides that mark the identity modified, and an
  uncertainty factor. `optmat.solid.bundle.silica_bundle` is the pattern for parameters
  that must not be mixed.

**Issues.**

- [#22](https://github.com/LupoLab/optmat/issues/22), ionisation and damage of the
  solids. This OEP covers its rates and avalanche coefficients. Its damage thresholds
  against pulse length remain data.
- [#24](https://github.com/LupoLab/optmat/issues/24), further solids. YAG's index is
  needed to turn an intensity into a field.
- [#21](https://github.com/LupoLab/optmat/issues/21), two-photon absorption of the
  solids. Where two photons cross the gap, that absorption and this ionisation are the
  same process, and a consumer must not count both (section 4.7).
- [solprop #282](https://github.com/LupoLab/solprop/issues/282), avalanche with delayed
  heating, which the third avalanche law serves.
- The tracking issue of this OEP is named in Part III.

**Prior OEPs.** [OEP 1](archive/oep-0001-propagation-interface.md) fixed identity,
overrides and bundles for a propagation code; the same contract is used here.

**A change of boundary.** SEP 5 as written leaves the avalanche law with solprop and
only its coefficients with optmat. This OEP places the law with optmat: it is a rate
as much as photoionisation is, with the same material parameters, and its threshold must
be consistent with the gap and masses of the photoionisation rate. SEP 5 needs a
matching revision (Q9).

### 4. Theory

Units are SI. Symbols: $\omega$ the angular frequency, $\lambda$ the vacuum wavelength,
$n_0$ the refractive index at $\lambda$, $\Delta$ the gap, $m_e^*$ and $m_h$ the electron
and hole masses, $m_r = (1/m_e^* + 1/m_h)^{-1}$ the reduced mass, $m_D$ the mass in the
Drude response, $\tau_c$ the collision time.

#### 4.1 The field argument

Every law takes one number, the **amplitude**
$A = \big(\sum_i |a_i|^2\big)^{1/2}$, where
$E_i(t) = \mathrm{Re}[a_i e^{-i\omega t}]$. Then for every polarisation

$$
I = \tfrac12 n_0 \varepsilon_0 c A^2 .
$$

For linear light $A$ is the peak field. For circular light the field turns with constant
magnitude $A/\sqrt2$. This differs from optmat's gas interface, whose `circular_rate`
takes that constant magnitude. The difference is deliberate, since a consumer then uses
one amplitude for intensity, heating and rate. It is a factor $2^{N/2}$ in an $N$-photon
rate if mistaken, so the docstrings and the manual state it.

The field is the one **inside** the medium. Rates are averaged over an optical cycle,
per volume, in m⁻³ s⁻¹, count both spins, and are those of the unexcited solid: depletion
is the consumer's.

#### 4.2 The multiphoton rate

$$
w_N = s_N I^N, \qquad s_N = \frac{\beta_N}{N\hbar\omega},
$$

where $\beta_N$ is defined by $dI/dz = -\beta_N I^N$. The units are
m$^{2N-3}$ W$^{-N}$ s⁻¹ for $s_N$ and m$^{2N-3}$ W$^{1-N}$ for $\beta_N$. The conversion
assumes that every absorbed group of $N$ photons creates one carrier pair.

The law holds at the wavelength and polarisation of its measurement, and only while the
$N$-photon channel is open and dominant. The channel closes when the quiver energy has
raised the effective gap above $N\hbar\omega$. Used beyond that the law can exceed the
full rate many times over.

#### 4.3 The Keldysh rate

With $\gamma = \omega\sqrt{m_r\Delta}/(eA)$, $k_1^2 = \gamma^2/(1+\gamma^2)$,
$k_2^2 = 1/(1+\gamma^2)$, $K_i = K(k_i)$ and $E_i = E(k_i)$ the complete elliptic
integrals of modulus $k_i$, and

$$
x = \frac{2}{\pi}\frac{\Delta}{\hbar\omega}\frac{E_2}{k_1}, \qquad
N = \lfloor x + 1\rfloor, \qquad
\alpha = \pi\frac{K_1 - E_1}{E_2},
$$

the rate is

$$
w = p\,\frac{\omega}{9\pi}\Big(\frac{m_r\omega}{\hbar k_1}\Big)^{3/2}
\sqrt{\frac{\pi}{2K_2}} \sum_{l=N}^{\infty} e^{-\alpha l}\,
D\!\left(\sqrt{\frac{\pi^2 (l - x)}{2K_2E_2}}\right),
$$

with $D$ Dawson's integral. This is Keldysh's Eqs. (37) to (39) [1] with two changes.

**The argument of Dawson's integral.** Keldysh prints
$\pi^2(2\langle x+1\rangle - 2x + n)/(2K_2E_2)$, in which the channel index $n$ enters
with half the weight of the excess energy. The squared argument above, with
$l = \langle x+1\rangle + n$, is that of Gruzdev [2], who calls the printed one a
misprint, and of Balling and Schou [3] and Shcheblanov et al. [4].

**The prefactor.** Keldysh prints $p = 2$. This OEP takes $p = 1$, for these reasons:

- As $\gamma\to0$ and at weak field the rate must tend to the cycle average of a static
  tunnelling rate. Kane's static rate [5], Eq. (39), which counts both spins, is
  $w_\mathrm{dc} = \dfrac{e^2F^2 m_r^{1/2}}{18\pi\hbar^2\Delta^{1/2}}
  \exp\!\Big(-\dfrac{\pi m_r^{1/2}\Delta^{3/2}}{2\hbar eF}\Big)$. Its cycle average, to
  leading order in the field, has half the prefactor of Keldysh's Eq. (40). Hence $p=1$.
- Kane notes in the same paper that an earlier static rate of Keldysh was 72 times
  larger, and assigns a factor 9 of that to a numerical error in a contour integral, 4 to
  a different count of valence electrons, and leaves 2 unexplained. That remark is about
  the static rate, not about Eq. (37), and is not used as evidence here.
- Direct numerical integration of Keldysh's first-order amplitude for the same two-band
  model, with neither the saddle-point nor the small-momentum expansion, agrees with
  $p = 1$ when both spins are counted (table below).

Gruzdev [2] prints $p = 4$, adding a spin factor of 2 to Keldysh's; Balling and Schou [3]
use the same value, as do Déziel et al. [6], who keep Keldysh's printed argument.

**How good the closed form is.** Ratio of the closed form with $p=1$ to direct
integration, calculated for this proposal. Each entry is the range over eight internal
intensities from 2 to 50 TW/cm²:

| Solid ($\Delta$, $m_r/m_0$) | 800 nm | 1055 nm | 2000 nm |
|---|---|---|---|
| 9.0 eV, 0.3 (as silica) | 0.80–2.24 | 0.85–1.13 | 0.90–1.11 |
| 9.9 eV, 0.3 (as sapphire) | 0.77–1.24 | 0.82–1.18 | 0.87–1.06 |
| 7.7 eV, 0.6 (as YAG) | 0.76–1.07 | 0.83–1.24 | 0.88–1.06 |

The exception, 2.24, lies just above the threshold of a channel with an even photon
number ($x = 5.98$). There the true two-band rate is suppressed by interference between
two saddle points, which the closed form averages over.

Shcheblanov et al. [4] keep that interference and remove the excess close to threshold.
Over the same 72 points their form, rescaled from their printed prefactor so that its
average over the interference phase is the closed form above, ranges from 0.54 to 1.56 of
the direct integration. It is not better overall, and is offered as an
alternative in section 11, not adopted.

**Range.** The theory is first order, for two bands with the dispersion
$\varepsilon(k) = \Delta\sqrt{1 + \hbar^2k^2/(m_r\Delta)}$ and no Coulomb interaction. It
is stepped where $x$ passes an integer. The steps are a property of the formula and are
exposed (section 6), not smoothed.

#### 4.4 Sensitivity, and scaling to a measurement

The formula is not a prediction. At 800 nm and an internal intensity of 10 TW/cm², with
$p=1$:

| Solid | Changed | Rate, m⁻³ s⁻¹ |
|---|---|---|
| 9 eV, $n_0 = 1.453$ | $m_r = 0.3\,m_0$ | $2.4\times10^{37}$ |
| | $m_r = 0.5\,m_0$ | $2.3\times10^{36}$ |
| | $m_r = 0.64\,m_0$ | $6.7\times10^{35}$ |
| | $m_r = 1.0\,m_0$ | $6.9\times10^{34}$ |
| $0.6\,m_0$, $n_0 = 1.82$ | $\Delta = 6.5$ eV | $1.1\times10^{38}$ |
| | $\Delta = 7.7$ eV | $5.3\times10^{36}$ |

Temnov et al. [7] measured six-photon ionisation at 800 nm: coefficients of
$7.5\times10^{-47\pm0.5}$ (fused silica) and $20\times10^{-47\pm0.5}$ (sapphire)
s⁻¹ cm⁹/W⁶, that is $7.5\times10^{37}$ and $2.0\times10^{38}$ m⁻³ s⁻¹ at 10 TW/cm², each
within a factor of about 3. Whether their intensity is inside or outside the sample is
not stated.

The default rate therefore multiplies the Keldysh rate by a constant $C$, chosen so that
$C\,w$ matches a measured rate. $C$ is a visible attribute, never folded into a mass or
gap. Keldysh's form then supplies what one measured power law cannot: the change of slope
with intensity and the dependence on wavelength.

**$C$ depends on where it is fixed.** The ratio of the measured power law to the bare
rate, at 800 nm:

| Internal intensity, TW/cm² | 5 | 8 | 10 | 12 | 15 |
|---|---|---|---|---|---|
| Fused silica (9 eV, $0.3\,m_0$) [7] | 3.6 | 3.1 | 3.1 | 3.4 | 6.1 |
| Sapphire (9.9 eV, $0.3\,m_0$) [7] | 57 | 71 | 308 | 255 | 212 |
| YAG (7.7 eV, $0.6\,m_0$) [8] | 76 | 54 | 47 | 42 | 38 |

For silica one constant serves. For sapphire the model has a channel closing near
9 TW/cm² that the measured power law does not show, and no constant serves. For YAG the
drift is a factor of 2, and the measured coefficient [8] is itself an order of magnitude.

So $C$ is not taken at one point. It is the geometric mean of the ratio over the interval
of intensity in which the source reports its power law, evenly spaced in $\ln I$, and
the set reports the interval and the largest and smallest ratio within it. A set whose
ratio varies by more than a stated factor (Q2) gets no scaled default.

**Transfer in wavelength is untested.** Every calibration in hand is at 800 nm or
810 nm. A set used elsewhere says so.

#### 4.5 Circular polarisation

Otobe et al. [9] give the rate of a two-band solid with parabolic bands and a constant
coupling for circular (Eq. 15) and linear (Eq. 20) light. With $A$ as in section 4.1 the
quiver energy is the same for both. The proposal takes only their ratio,

$$
w_\mathrm{circ}(A) = R(A)\, C\, w(A), \qquad
R = W_\mathrm{circ}/W_\mathrm{lin} ,
$$

evaluated at equal intensity. The absolute rate, with its different bands, is not used.

At 800 nm and 10 TW/cm² this gives $R = 0.11$ for silica's parameters and $0.10$ for
sapphire's. Temnov et al. measured 0.27 and 0.15 [7]. The calculation is low by factors of
2.4 and 1.5. The reduction at high photon order is therefore established and its size is
uncertain by about a factor of 2 to 3.

$R$ has its own steps, at the channel closings of the parabolic model. These do not
coincide with those of section 4.3, so the product has both sets, and the interface
reports both.

#### 4.6 Heating and the impact threshold

A carrier absorbs from the field, averaged over a cycle,

$$
P = \frac{e^2 A^2 \tau_c}{2 m_D (1 + \omega^2\tau_c^2)} ,
$$

for any polarisation. $P = \sigma_D I$, with $\sigma_D$ the Drude cross-section, but the
form above needs no index. optmat gives $P$, not an imported $\sigma_D$, so that heating
and the consumer's plasma current cannot disagree.

The kinetic energy an electron needs to ionise by impact while conserving energy and
momentum is, for parabolic bands [6, 10],

$$
\varepsilon_c = \theta\,(\Delta + U_p), \qquad
\theta = 1 + \frac{m_r}{m_h} = \frac{m_h + 2m_e^*}{m_h + m_e^*}, \qquad
U_p = \frac{e^2A^2}{4 m_r\omega^2} .
$$

$\theta = 1.5$ for equal masses. For the electron and hole masses Christensen and Balling
quote for silica, $0.5\,m_0$ and $3$ to $10\,m_0$ [10], $\theta = 1.05$ to $1.14$.

#### 4.7 The avalanche laws

Let $\rho$ be the density of carriers, $\rho_0$ that of ionisable units,
$f = 1 - \rho/\rho_0$ and $w$ the photoionisation rate. For the consumer's equation

$$
\frac{d\rho}{dt} = f\,(w + \eta\rho) - \text{(removal)}
$$

optmat supplies $w$ and the impact rate per carrier of the unexcited solid, $\eta$.

**None.** $\eta = 0$. Carriers still absorb: $P\rho$ is lost from the field.

**Simple, corrected.** $\eta = \ln 2\; P/\varepsilon_c$. Rethfeld's multiple rate
equations [11] climb a ladder of $k$ one-photon steps to $\varepsilon_c$, each at the rate
$W = P/\hbar\omega$. For long pulses and fast impact they give
$\eta = (2^{1/k}-1)W$, which tends to $\ln 2\;W/k$. The form here replaces $k\hbar\omega$
by $\varepsilon_c$. It is an upper estimate for short pulses, which end before the ladder
is climbed. The common form $\eta = P/\Delta$ is larger than the corrected one by
$\theta(1 + U_p/\Delta)/\ln 2$: 2.2 for equal masses at weak field, and 1.5 to 1.6 for
silica's.
It is available by name for reproducing published work and is never a default.

**Simple, fitted.** $\eta = \alpha I$ with a published coefficient $\alpha$, as fits to
damage thresholds give it. It belongs to its wavelength. Energy conservation needs
$\alpha I\Delta \le P$, since each impact spends at least the gap; a coefficient
that breaks this with the set's collision time is refused.

**Dynamical.** Déziel et al. [6] follow the mean kinetic energy $\varepsilon$ of the
carriers and take a Maxwellian about it. The share above the threshold is

$$
\xi = \mathrm{erfc}(r) + \frac{2r}{\sqrt\pi}e^{-r^2}, \qquad
r = \sqrt{\frac{3\varepsilon_c}{2\varepsilon}},
$$

and the impact rate is $\eta(\varepsilon, A) = \xi\,\sigma_i\rho_0
\sqrt{2\varepsilon/m_e^*}$, with $\sigma_i$ an impact cross-section. Their collision rate
is proportional to the density of unionised units, which is the factor $f$ of the
equation above and must not be applied twice. The consumer integrates

$$
\frac{d\varepsilon}{dt} = P - f\eta\,\varepsilon_c
- \varepsilon\Big[\frac{f w}{\rho} + f\eta\Big] ,
$$

their Eq. (8), in which new carriers are born with no kinetic energy. The delay of the
avalanche follows from it. $\varepsilon$ is a second state
variable, which the consumer must carry; that is the cost of this law. The equation is
singular at $\rho = 0$; its product form, for the energy density $u = \rho\varepsilon$, is

$$
\frac{du}{dt} = P\rho - f\eta\rho\,\varepsilon_c .
$$

This is regular and is the form the manual gives. Carriers that are removed take their mean
energy with them, a further term $-\varepsilon$ times the removal rate.

**Energy.** The field loses, per volume and time,
$f w\,\varepsilon_\mathrm{pi} + P\rho$. Impact takes nothing further from the field: it
converts kinetic energy already paid for by $P$. What
$\varepsilon_\mathrm{pi}$ is, the gap or the photons absorbed, is not settled by the rate
alone:

- For the multiphoton law it is $N\hbar\omega$ exactly, by the definition of $\beta_N$.
- For the Keldysh rate, first-order theory gives the mean
  $\langle l\rangle\hbar\omega$ over the channels of section 4.3. For the silica
  parameters at 800 nm it is 11.1 eV at 10 TW/cm² and 16.2 eV at 50 TW/cm², against a
  gap of 9 eV. Déziel et al. charge the gap [6].

The interface returns both and the choice for propagation is Q3.

**Two-photon absorption.** Where $N = 2$ the multiphoton rate is the free-carrier side
of ordinary two-photon absorption. A set that has a rate there says so, so that the
consumer does not also apply an imaginary $n_2$.

#### 4.8 What the measurements say about avalanche

- **Quartz:** a second, heating pulse of 300 fs raises the carrier density by about half
  [12].
- **Sapphire:** the carriers of two pulses add with no gain [12].
- **MgO:** measurements from 85 fs to 1.3 ps are fitted without avalanche, and the
  density in silica follows $I^6$ to breakdown at 60 fs [13].
- **YAG:** no direct test was found. A fit to surface-damage thresholds needs avalanche
  above about 200 fs [14].

There is no one answer for all solids, which is why the law is an explicit choice and is
part of a parameter set.

### 5. Primary sources and data

**In hand.** The papers of section 14 have all been read at the passages used, except
where a reference says otherwise.

**Vocabulary.** One new quantity is needed: the rate coefficient per volume $s_N$ of
section 4.2, unit m$^{2N-3}$ W$^{-N}$ s⁻¹ with $N$ a parameter of the dataset, proposed as
`multiphoton_ionization_rate_coefficient`. Today such values are filed under
`multiphoton_ionization_cross_section`, which is defined per particle, with their printed
unit. That change also moves the existing records (`lenzner_1998`, `mero_2005`). It
stands on its own as a data change and comes first (section 12).

**Values each set needs,** and where they would come from. "Not yet curated" means that
no source record of that name is on the main branch.

| | Fused silica | Sapphire | YAG |
|---|---|---|---|
| Measured rate, 800 nm | Temnov 2006 [7], not yet curated; Hu 2022 [15], not yet curated, as validator | Temnov 2006 [7] | five-photon $\beta_5 = 3.1\times10^{-65}$ m⁷/W⁴, Okhrimchuk 2009 [8], not yet curated |
| Gap | 9 eV, curated records differ | 8.7 to 9.9 eV in use | no measured interband gap; exciton near 7.0 eV [16], not yet curated |
| Reduced mass | 0.3 to 0.86 $m_0$ in use | 0.3 and 1 $m_0$ in use | none published was found |
| Collision time | 0.4 fs [7]; 1.7 fs [17], not yet curated | 1.2 fs [7] | 1 fs, from a poor fit [8] |
| Avalanche | 4 cm²/J [15]; 6.0 cm²/J [14], not yet curated | none seen [12], not yet curated | 0.7 cm²/J [14] |
| Impact cross-section | $0.661\times10^{-19}$ m², estimated from covalent radii [6], not yet curated | to be found | none |
| Density of units | formula units, from the mass density | the same | the same |

**The measurements disagree.** For silica's six-photon coefficient, `mero_2005`'s value
(a film) is about 760 times and `lenzner_1998`'s about $10^5$ times below Temnov et al.'s;
the last two were fitted together with an avalanche coefficient. Hu et al.'s [15] is
within a factor of 2 of Temnov et al.'s. The set uses a direct measurement of carriers in
preference to a fit to damage thresholds.

**Validators,** held out of every set: Hu et al.'s silica coefficients in linear and
circular light [15]; the circular-to-linear ratios of Temnov et al. [7]; and the
damage-threshold series of `mero_2005` and `lenzner_1998` against pulse length.

**Uncertainty** is stated as a factor, as for the gas rates. It is at least 3 for silica
at 800 nm from the calibration alone.

### 6. Proposed interface

Everything is in `optmat.solid.ionisation`. Names are provisional until acceptance.

**Rates.** Both rate classes satisfy one protocol, which is all a consumer needs:

- `rate(amplitude)`: m⁻³ s⁻¹, vectorised; exactly 0 at zero field.
- `log_rate(amplitude)`: the natural logarithm, finite where the rate underflows.
- `energy_per_event(amplitude)`: J, the photons absorbed per event (section 4.7).
- `channel_closings(maximum)`: the amplitudes, V/m, at which the rate steps, so that a
  table can be cut there; empty for the multiphoton law.
- `maximum_amplitude`: the largest amplitude the model is qualified for; beyond it the
  existing `ModelRangeWarning`.
- `wavelength`, `polarization`, and the identity, status, reason, sources and uncertainty
  factor of OEP 1.

The classes are `KeldyshRate(wavelength, gap, reduced_mass, scale=1.0,
polarization="linear")` and `MultiphotonRate(wavelength, order, coefficient, index,
polarization="linear")`, the latter also by `from_absorption` with $\beta_N$. The
polarisation is `"linear"` or `"circular"`; anything else raises, naming what is covered.
A multiphoton rate has the polarisation of its measurement and is not converted.

**Avalanche.** `NoAvalanche()`; `SimpleAvalanche(form="corrected" | "gap")`, or with
`coefficient` and `index`; `DynamicalAvalanche(cross_section)`.

**One object for a consumer.** `SolidIonisationModel` holds a rate, an avalanche law and
the parameters they share: gap, reduced mass, Drude mass, collision time, density of
units, threshold ratio $\theta$, removal time. Each value carries its source. Its methods
are `heating_power(amplitude)` in W, `critical_energy(amplitude)` in J and
`impact_rate(amplitude, mean_energy=None)` in s⁻¹, the last requiring `mean_energy` for
the dynamical law and refusing it for the others. It refuses a rate made for another
wavelength.

**Parameter sets.** `solid_ionisation_model(material, wavelength, *, name="default",
rate=..., avalanche=..., polarization="linear")` returns a curated set.
`solid_ionisation_sets(material)` lists the names with their status. `from_parameters`
builds a model for any solid, with status `user`, and `with_parameters` overrides a curated
one and marks its identity modified.

```text
from optmat.solid.ionisation import solid_ionisation_model

silica = solid_ionisation_model("SiO2", 800e-9)
silica.status, silica.uncertainty_factor
silica.photoionisation.scale            # the factor C, with its interval
silica.photoionisation.rate(1e10)       # m^-3 s^-1
silica.heating_power(1e10)              # W per carrier

delayed = solid_ionisation_model("SiO2", 800e-9, avalanche="dynamical")
delayed.impact_rate(1e10, mean_energy=1e-18)   # s^-1
```

**The boundary with solprop:**

| optmat | solprop |
|---|---|
| $w(A)$, its closings and range | tabulation, and the field at which it is evaluated |
| $P$, $\varepsilon_c$, $\eta$ | $\rho(t)$, $\varepsilon(t)$, depletion, removal |
| masses, collision time, densities, with sources | plasma current, refraction and absorption |
| energy per event | energy taken from the pulse |

### 7. Implementation strategies

- **Place.** `optmat.solid.ionisation`, with a data file of parameter sets in the form of
  the gas models' `ionisation_rates.toml`: each value names its dataset or states its
  reason.
- **Channel sum.** The terms fall as $e^{-\alpha l}$ times Dawson's integral, which is at
  most 0.542. The remainder after a term is therefore bounded by a geometric series, and
  the sum stops when that bound is below $10^{-12}$ of the partial sum. As
  $\gamma\to0$, $\alpha\to0$ and the number of terms grows; the lower limit of $\gamma$ is
  part of the range.
- **Elliptic integrals.** SciPy's take $m = k^2$, a common source of error. The
  complementary forms avoid the loss of figures in $K_1 - E_1$ at small $\gamma$.
- **Circular ratio.** The linear part needs an integral over time whose phase grows with
  the photon number; a fixed grid aliases, and the ratio then collapses towards zero. The
  number of points is set from the largest phase rate. It is the slow part, and is meant
  to be tabulated by the consumer.
- **Cost.** The closed form is cheap enough to tabulate at every construction. No new
  dependency.
- **The direct integration** is a test reference, not part of the public interface.

### 8. Verification and validation

**Of the formula:**

- **Direct integration.** The closed form with $p=1$ against an independent
  direct integration on the grid of section 4.3, within the ratios tabulated there,
  recorded as reference values.
- **Tunnelling limit.** The ratio to the leading-order cycle average of Kane's rate tends
  to 1 as $\gamma\to0$ and the field falls, at the rate the next order predicts.
- **Multiphoton limit.** The logarithmic slope in $I$ tends to $N$ as $\gamma\to\infty$.
- **Printed forms.** The formulas as printed by Keldysh [1] and Gruzdev [2] are
  evaluated in the tests to show the ratio to this one, so that a reader who compares
  codes can find which form they have.

**Of the avalanche laws:**

- The corrected simple law against the largest root of the multiple rate equations [11]
  for $k$ from 2 to 20.
- The dynamical law's $\xi$ against its integral definition; and, integrated in a test at
  constant intensity, against the multiple rate equations for the conditions of Déziel et
  al.'s Fig. 1 [6].
- Energy: over a pulse, the kinetic energy held, plus that spent at $\varepsilon_c$ per
  impact, equals $\int P\rho\,dt$ for the dynamical law to the integrator's tolerance.

**Of the sets:** each reproduces its calibration within the reported interval; the
validators of section 5 are compared and the ratio reported, with no threshold for
passing beyond the stated uncertainty factor. A set that misses a validator by more than
its factor has the factor widened or stays a comparison.

**In solprop,** the consumer's tables are compared with optmat's rate between closings,
and a published bulk filament is the end-to-end test. That test belongs to SEP 5.

### 9. Documentation

- A new page on the ionisation of solids: the field argument, the two rates, the sets
  and how well founded each is, the avalanche laws, and the consumer's equations.
- The silica and crystals pages link to it; {doc}`../propagation` gets a row in its table
  of calls; {doc}`../conventions` gets the amplitude of section 4.1.
- One gallery example: the rates of silica against intensity, with the measured points
  and the channel closings.

### 10. Compatibility and impact

- No existing value, default or public name changes. The module is new.
- The new vocabulary quantity moves existing datasets of `lenzner_1998` and `mero_2005`
  to another name. No model uses them.
- solprop's SEP 5 needs a revision: the avalanche law moves to optmat, its simple law
  $\sigma_D I/\Delta$ becomes a comparison, and Q1 and Q2 of its section 12 are answered
  here in part.
- [#22](https://github.com/LupoLab/optmat/issues/22) can close with the last phase if its
  damage thresholds are then recorded as data that stay data.

### 11. Alternatives considered

- **The Keldysh rate unscaled.** Simple and reproducible, but 40 to 350 times below
  the measured rates of sapphire and YAG for the masses and gaps of section 4.4.
  Available with `scale=1`.
- **Fit the reduced mass to the measurement in place of a scale.** One number can absorb
  the discrepancy, but the mass also sets the closings, the slope and $\varepsilon_c$,
  and the fitted value would look like a measured mass.
- **Only the multiphoton law.** Right at its own wavelength and intensity, wrong where
  the channel closes, and absent at most wavelengths. Kept as a choice.
- **The interference-resolved formula of Shcheblanov et al. [4].** Better just above an
  even channel's threshold, not better on average (section 4.3). It could be added as a
  named comparison (Q4).
- **Other band shapes.** Gruzdev's cosine band [18] changes the rate strongly above about
  1 TW/cm² and has singularities beyond which it fails.
- **Direct integration as the model.** It is the better evaluation of the same theory and
  about as fast to tabulate. It inherits the same uncertain mass and gap, its steps are
  as sharp, and it has no closed form for others to check against. It stays the
  reference.
- **Multiple rate equations as an avalanche law.** A variable number of populations,
  which changes with wavelength and field, for results close to the dynamical law's [6].
- **Leave the avalanche with solprop.** Then the threshold and the photoionisation gap
  live in two packages and can disagree.

### 12. Phases

**Before Phase 1,** as a data change of its own that needs no decision of this OEP: the
quantity of section 5, and the existing records moved to it. The source records marked
"not yet curated" also come first.

1. **Rates in linear light.** `KeldyshRate`, `MultiphotonRate`, the protocol, closings,
   `log_rate`, `energy_per_event`; the direct integration as reference. Verifies: the
   formula checks of section 8.
2. **Heating and avalanche.** `heating_power`, `critical_energy`, the three laws, and
   `SolidIonisationModel` with `from_parameters`. Verifies: the avalanche checks.
3. **Circular light.** The ratio, its convergence and its closings. Verifies: against
   Temnov et al.'s and Hu et al.'s measured ratios.
4. **Parameter sets.** Silica, sapphire and YAG, with calibration, validators, status and
   reasons; the manual page and example; the handover to SEP 5. Defaults are decided here
   (Q1).

Phases 1 and 2 give solprop what it needs to build against, with explicit parameters.

### 13. Open questions

- **Q1 — The default set of each material** (Phase 4): masses, gap, collision time and
  avalanche law. Left open on purpose. Propagation runs that compare candidate sets with
  published measurements in YAG are in progress. Expected status: `provisional` at best
  for silica and sapphire, `untested` for YAG.
- **Q2 — The calibration rule** (before acceptance): is the geometric mean over the
  reported interval right, and what spread disqualifies a scaled default? Recommended: a
  factor of 3 between largest and smallest ratio, which passes silica and YAG and refuses
  sapphire's 0.3 $m_0$, 9.9 eV set. Sapphire would then need another mass or gap, or
  default to its multiphoton law.
- **Q3 — The energy charged per photoionisation** (before acceptance, with SEP 5): the
  gap, or the photons absorbed? Recommended: the photons absorbed, which is what the field
  loses in the theory that gives the rate. The excess over $\Delta$ is then kinetic and
  quiver energy, and the dynamical law would have to give new carriers their share.
- **Q4 — The interference-resolved rate** as a named comparison: Phase 1, or not at all?
- **Q5 — Elliptical light.** Refused here. A direct integration for any ellipse is
  possible within the same first-order theory, and would need validation that does not
  exist. Deferred to a later OEP.
- **Q6 — Circular light by a ratio or directly** (Phase 3): the ratio introduces a second
  set of steps. Direct integration of the first-order amplitude in circular light with
  the bands of section 4.3 would avoid it.
- **Q7 — The collision time away from 800 nm** (Phase 4). Values in silica filaments fall
  from 0.7 fs at 1.2 µm to 0.4 fs at 2.3 µm [19]. A constant is proposed, with a
  statement of the range it was measured over.
- **Q8 — The index in the multiphoton law** (Phase 1): the intensity of the measurement
  may be inside or outside the sample. Recommended: record it as "not stated" and widen
  the uncertainty factor by the Fresnel transmission to the power $N$.
- **Q9 — The boundary with SEP 5** (before acceptance): both maintainers to agree that
  the avalanche laws live here, and SEP 5 to be revised to match.
- **Q10 — Uncurated citations** (before each phase that uses them).

### 14. References

References marked † are not yet curated as source records.

1. L. V. Keldysh, "Ionization in the field of a strong electromagnetic wave," *Sov. Phys.
   JETP* **20**, 1307 (1965); read as reprinted in *Selected Papers of Leonid V Keldysh*,
   p. 56 (2023). doi:10.1142/9789811279461_0008 †
2. V. Gruzdev, "Fundamental mechanisms of laser damage of dielectric crystals by
   ultrashort pulse: ionization dynamics for the Keldysh model," *Opt. Eng.* **53**,
   122515 (2014). doi:10.1117/1.OE.53.12.122515 †
3. P. Balling and J. Schou, "Femtosecond-laser ablation dynamics of dielectrics: basics
   and applications for thin films," *Rep. Prog. Phys.* **76**, 036502 (2013).
   doi:10.1088/0034-4885/76/3/036502 †
4. N. S. Shcheblanov et al., *Phys. Rev. A* **96**, 063410 (2017).
   doi:10.1103/PhysRevA.96.063410 †
5. E. O. Kane, "Zener tunneling in semiconductors," *J. Phys. Chem. Solids* **12**, 181
   (1960). doi:10.1016/0022-3697(60)90035-4 †
6. J.-L. Déziel et al., *Phys. Rev. B* **104**, 045201 (2021).
   doi:10.1103/PhysRevB.104.045201 †
7. V. V. Temnov et al., *Phys. Rev. Lett.* **97**, 237403 (2006).
   doi:10.1103/PhysRevLett.97.237403 †
8. A. G. Okhrimchuk et al., *Laser Phys.* **19**, 1415 (2009).
   doi:10.1134/S1054660X09070081 †
9. T. Otobe et al., *J. Phys. Soc. Jpn.* **88**, 024706 (2019).
   doi:10.7566/JPSJ.88.024706 †
10. B. H. Christensen and P. Balling, *Phys. Rev. B* **79**, 155424 (2009).
    doi:10.1103/PhysRevB.79.155424 †
11. B. Rethfeld, *Phys. Rev. B* **73**, 035101 (2006). doi:10.1103/PhysRevB.73.035101 †
12. A. Mouskeftaras et al., *Appl. Phys. A* **110**, 709 (2012).
    doi:10.1007/s00339-012-7217-7 †
13. F. Quéré et al., *Europhys. Lett.* **56**, 138 (2001).
    doi:10.1209/epl/i2001-00499-9 †
14. S. Xu et al., *Opt. Commun.* **274**, 163 (2007). doi:10.1016/j.optcom.2007.01.079 †
15. Hu et al., *Opt. Express* **30**, 8949 (2022). doi:10.1364/OE.449608 †
16. T. Tomiki et al., *J. Phys. Soc. Jpn.* **58**, 1801 (1989).
    doi:10.1143/JPSJ.58.1801 †
17. Q. Sun et al., *Opt. Lett.* **30**, 320 (2005). doi:10.1364/OL.30.000320 †
18. V. E. Gruzdev, *Phys. Rev. B* **75**, 205106 (2007).
    doi:10.1103/PhysRevB.75.205106 †
19. Nagar et al., *Commun. Phys.* **4** (2021). doi:10.1038/s42005-021-00600-9 †

## Part II — Implementation record

*Empty until a phase is merged.*

## Part III — History

- 2026-12-28: Drafted.
