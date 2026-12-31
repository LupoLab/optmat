# OEP 13 — Ionisation of transparent solids: rates, avalanche laws and parameter sets

| | |
|---|---|
| **OEP** | 13 |
| **Title** | Ionisation of transparent solids: rates, avalanche laws and parameter sets |
| **Author** | Chris Brahms |
| **Drafting agent** | Opus 5.6 |
| **Status** | Draft |
| **Review status** | In review |
| **Reviewers** | Opus 5.6 (AI); Fable 5.2 (AI); GPT-6 (AI) |
| **Type** | Feature |
| **Created** | 2026-12-28 |
| **Resolution** | — |
| **Requires** | [OEP 1](archive/oep-0001-propagation-interface.md): identity, overrides and bundles |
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
latter bare or scaled to a measurement), three kinds of avalanche law (none; a simple
one, as a corrected law or a fitted coefficient; and dynamical rate equations), and
named parameter sets for fused silica, sapphire and YAG that say which curated record
each number comes from and how well founded it is. Linear and circular light are
covered, and any other polarisation is refused. optmat supplies the laws and parameters;
solprop integrates the carriers and computes their effect on the pulse. Success is
judged by agreement of the closed-form rate with direct integration of the same theory
and with Kane's tunnelling limit, by reproduction of the measured rates each set is
scaled to, and by the limits of the avalanche laws. The proposal does not claim a
predictive rate: with plausible masses and gaps the unscaled rate changes by orders of
magnitude, which is why the parameter sets matter as much as the formula.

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

It does not give SEP 5 all it wants. Its immediate experiments are YAG plates pumped at
2 to 3 µm (`silva_2012`, `cheng_2018`), with silica at 800 nm second. The measurements
that a rate can be scaled to here are at 800 nm, and YAG gets no default set (Q11). For
those plates this OEP therefore supplies only a model that the caller builds or
transfers, with status `user`, and no uncertainty factor.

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
- elliptical polarisation and polarisation that changes along a pulse. A rate for any
  ellipticity is published [25], but its isotropic model disagrees with experiment
  (section 4.5); the interface refuses it (Q5);
- rates resolved within the optical cycle;
- the dependence on crystal orientation;
- band gaps that move with excitation, defects, and memory between pulses;
- damage thresholds as a model. The curated thresholds only test the sets here;
- metals and semiconductors absorbing one photon.

### 3. Context

**What optmat has today.**

- {doc}`../silica` states that the data for multiphoton and field ionisation of silica
  are curated and that their models are next.
- The curated data are entries TC-364 to TC-381 and TC-600 to TC-603 of the review
  register, with the gaps in TC-354 to TC-358 and TC-386. They include the multiphoton
  coefficients and avalanche coefficients of `lenzner_1998` (TC-601) and `mero_2005`
  (TC-603), and the inputs of the simulations of `couairon_2005`, `jing_2012`,
  `rethfeld_2004` and `stuart_1996` for silica, and of `silva_2012` and `cheng_2018` for
  YAG.
- Phase 0 has added the measurements that the sets here rest on (2026-12-30):
  - carriers in silica and sapphire, TC-1213 to TC-1219: `temnov_2006`, `sun_2005`,
    `nagar_2021`, `shan_2003`, `mouskeftaras_2012` and `quere_2001`;
  - avalanche coefficients, thresholds and assumed inputs, TC-1220 to TC-1225: among
    them `xu_2007` and `hu_2022`, and the inputs of the simulations of `galinis_2015`
    (YAG) and `rolle_2014`;
  - YAG's absorption and gap, TC-1226 to TC-1229: `okhrimchuk_2009`, `tomiki_1989`,
    `tomiki_1993` and `xu_1999`.
- YAG has a recommended index model, `zelmon_1998` (TC-1211, TC-1212), from 0.403 to 5.5
  µm.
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
- [#24](https://github.com/LupoLab/optmat/issues/24), further solids. YAG's index, needed
  to turn an intensity into a field, is now there.
- [#21](https://github.com/LupoLab/optmat/issues/21), two-photon absorption of the
  solids. Where two photons cross the gap, that absorption and this ionisation are the
  same process, and a consumer must not count both (section 4.7).
- [solprop #282](https://github.com/LupoLab/solprop/issues/282), avalanche with delayed
  heating, which the third avalanche law serves.
- The tracking issue of this OEP is [#93](https://github.com/LupoLab/optmat/issues/93).

**Prior OEPs.** [OEP 1](archive/oep-0001-propagation-interface.md) fixed identity,
overrides and bundles for a propagation code; the same contract is used here.

**A change of boundary.** Decision D15 of SEP 3 gives optmat the rates and the avalanche
coefficients, and leaves the avalanche closure with solprop. This OEP departs from it
and places the avalanche law with optmat: it is a rate as much as photoionisation is,
with the same material parameters, and its threshold must be consistent with the gap and
masses of the photoionisation rate. SEP 5 needs a matching revision (Q9).

**A scale factor.** SEP 5 (its Q1) says that "an unqualified default or fitted
multiplier is not acceptable". Section 4.4 multiplies the Keldysh rate by a fitted
factor. The difference intended is that the formula is settled first, by derivation and
direct integration (section 4.3); the factor is then fixed over an interval, not at a
point, stays visible, and carries its interval, spread and source. SEP 5 has to accept
that distinction (Q9).

### 4. Theory

Equations are in SI. Intensities are quoted in TW/cm² (10¹⁶ W/m²), energies in eV,
avalanche coefficients in cm²/J and times in fs, as the sources print them. Symbols:
$\omega$ the angular frequency, $\lambda$ the vacuum wavelength, $n_0$ the refractive
index at $\lambda$, $\Delta$ the gap, $m_e^*$ and $m_h$ the electron and hole masses,
$m_r = (1/m_e^* + 1/m_h)^{-1}$ the reduced mass, $m_D$ the mass in the Drude response,
$\tau_c$ the collision time.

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
one amplitude for intensity, heating and rate. Mistaking one for the other changes the
intensity by 2 and an $N$-photon rate by $2^N$, 64 for $N=6$, so the docstrings and the
manual state it.

The field is the one **inside** the medium. Rates are averaged over an optical cycle,
per volume, in m⁻³ s⁻¹ (the gas rates are per atom, in s⁻¹), count both spins, and are
those of the unexcited solid: depletion is the consumer's.

#### 4.2 The multiphoton rate

$$
w_N = s_N I^N, \qquad s_N = \frac{\beta_N}{N\hbar\omega},
$$

where $\beta_N$ is defined by $dI/dz = -\beta_N I^N$. The units are
m$^{2N-3}$ W$^{-N}$ s⁻¹ for $s_N$ and m$^{2N-3}$ W$^{1-N}$ for $\beta_N$. The conversion
assumes that every absorbed group of $N$ photons creates one pair of mobile carriers. A
measured absorption gives only an upper bound on them where bound states can be excited
directly (section 4.8, YAG).

The law holds at the wavelength and polarisation of its measurement, and only while the
$N$-photon channel is open and dominant. The channel closes when the quiver energy has
raised the effective gap above $N\hbar\omega$. Used beyond that the law can exceed the
full rate many times over. Where $N\hbar\omega<\Delta$ already at zero field, $N$ photons
cannot create a mobile pair at all, and an absorption of that order can only be into
bound states.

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
Couairon et al. [24] print $p=2$ with a squared argument half of Keldysh's.

At the point where SEP 5 compares the printed forms (9 eV, $0.64\,m_0$, $n_0 = 1.45$,
800 nm, 35 TW/cm²) they give:

| Form | Rate, 10³⁸ m⁻³ s⁻¹ |
|---|---|
| Direct integration, both spins | 2.68 |
| This OEP | 3.11 |
| Keldysh [1] as printed | 4.37 |
| Couairon et al. [24] as printed | 6.54 |
| Déziel et al. [6] as printed | 8.74 |
| Gruzdev [2] ($p=4$, corrected argument) | 12.4 |
| The number quoted in the text of [24] | 1.6 |

**How good the closed form is.** Ratio of the closed form with $p=1$ to direct
integration, calculated for this proposal at 40 internal intensities from 2 to 50
TW/cm², evenly spaced in $\ln I$. The index is 1.453, 1.76 and 1.82 at every wavelength.
Each entry is the full range, then in brackets the range of the central 80 % of the
points:

| Solid ($\Delta$, $m_r/m_0$) | 800 nm | 1055 nm | 2000 nm | 3100 nm |
|---|---|---|---|---|
| 9.0 eV, 0.3 (as silica) | 0.79–3.65 (0.85–1.19) | 0.80–1.15 (0.87–1.13) | 0.87–1.12 (0.93–1.06) | 0.93–1.10 (0.97–1.08) |
| 9.9 eV, 0.3 (as sapphire) | 0.65–1.25 (0.76–1.13) | 0.64–1.22 (0.85–1.15) | 0.77–1.15 (0.90–1.11) | 0.91–1.09 (0.96–1.06) |
| 7.7 eV, 0.6 (as YAG) | 0.75–1.39 (0.76–1.10) | 0.74–1.24 (0.83–1.14) | 0.82–1.26 (0.89–1.11) | 0.90–1.07 (0.95–1.05) |

The reference is Keldysh's first-order rate, his Eqs. (27) to (30), for both spins and
without his expansions. For a field along $z$, with $p_\perp$ the momentum across the
field,

$$
w = 2\,\frac{2\pi}{\hbar}\sum_l\int\!\frac{d^3p}{(2\pi\hbar)^3}\,|M_l|^2\,
\delta(\bar\varepsilon - l\hbar\omega), \qquad
M_l = \int_{-\pi}^{\pi}\!\frac{d\vartheta}{2\pi}\,eA\cos\vartheta\,X\,
\exp\!\Big[\frac{i}{\hbar\omega}\int_0^\vartheta\!\varepsilon\,d\vartheta'\Big],
$$

$$
X = \hbar\sqrt{\frac{\Delta}{m_r}}\,\frac{\varepsilon_\perp}{2\varepsilon^2}, \qquad
\varepsilon_\perp^2 = \Delta^2 + \frac{\Delta p_\perp^2}{m_r}, \qquad
\varepsilon^2 = \varepsilon_\perp^2 + \frac{\Delta}{m_r}\Big(p_z + \frac{eA}{\omega}\sin\vartheta\Big)^2,
$$

with $\bar\varepsilon$ the mean of $\varepsilon$ over a cycle.

The ratio depends on two numbers only, $\gamma$ and $\Delta/\hbar\omega$. In place of
$\gamma$ one can use the reduced field $e\hbar A/\sqrt{m_r\Delta^3}$, which is
$\hbar\omega/(\gamma\Delta)$ and does not contain the wavelength. The table covers
reduced fields up to 0.30 (0.24 for the last two rows) and $\Delta/\hbar\omega$ from 5
to 25.

The gaps and masses are illustrative (section 5). The large ratios lie just below a
channel closing with an even photon number ($x = 5.995$ for 3.65). There the last open
channel of the true two-band rate is suppressed by interference between two saddle
points, which the closed form averages over.

Shcheblanov et al. [4] keep that interference and remove the excess. Over the same
points their form, rescaled from their printed prefactor so that its average over the
interference phase is the closed form above, ranges from 0.53 to 1.56 of the direct
integration, with a larger root-mean-square deviation of the logarithm of the ratio in
all twelve cases. It is offered as an alternative in section 11, not adopted.

**Range.** The theory is first order, for two bands with the dispersion
$\varepsilon(k) = \Delta\sqrt{1 + \hbar^2k^2/(m_r\Delta)}$ and no Coulomb interaction.

**Channel closings.** Where $x$ passes an integer a channel closes. The rate is
continuous there, since the last channel vanishes as $\sqrt{l-x}$, but its slope is
infinite on the low-field side. For the silica parameters near 2.2 TW/cm² it falls by a
factor of 3.6 over the last 1 % in field. This cusp is a property of the formula. It is
not smoothed; the closings are exposed (section 6) so that a table can be cut there and
refined below each.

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
s⁻¹ cm⁹/W⁶, that is $7.5\times10^{37}$ and $2.0\times10^{38}$ m⁻³ s⁻¹ at 10 TW/cm². The
exponent's uncertainty is a factor of about 3 and comes mainly from the intensity. Three
further doubts are not in it:

- Whether the intensity is inside or outside the sample is not stated.
- What is measured is $\rho/m_D$ (their Eq. 1), with the collision time found separately
  from phase and transmission. The mass assumed for the table is not stated. This
  proposal reads it as $m_0$, the **reference mass** $m_\mathrm{ref}$. A set with the
  Drude mass $m_D$ uses $s_N\,m_D/m_\mathrm{ref}$, so that the measured $\rho/m$ is kept:
  half the Drude mass halves both the coefficient and $C$. A coefficient from absorbed
  energy has no reference mass and is never converted (section 6).
- Silica was probed 150 fs after the pulse, against a trapping time near 200 fs. If that
  was not corrected for, the coefficient is low by up to about 2 (TC-1213).

Nor do the paper's own numbers agree closely: with the mass read as $m_0$, Table I gives
1.4 to 2.2 times the density that its Fig. 3 shows at 10 TW/cm², read by eye (TC-1213).

The default rate multiplies the Keldysh rate by a constant $C$, chosen so that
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

Sapphire's jump is a closing at 9.0 TW/cm².

So $C$ is the geometric mean of the ratio over an interval of intensity, evenly spaced in
$\ln I$. **The interval is optmat's choice**, because neither source states one:

- Temnov et al. find the slope $6\pm0.1$ "at intensities around 10 TW/cm²", and their
  excitation is inhomogeneous above 15 TW/cm² [7]. The interval proposed is
  7 to 14 TW/cm², a factor $\sqrt2$ either side of 10.
- Okhrimchuk et al. [8] fit transmission against pulse energy and say that plasma
  absorption takes over at 30 to 50 nJ. Their Eq. (2), which defines $\beta_5$, takes
  the peak on axis of a Gaussian pulse and beam. With their 115 fs and 0.6 µm radius, 61
  nJ is 88 TW/cm² in that convention. Their Table 2 prints 48 TW/cm² for the same pulse,
  which is close to the energy over $\pi w_0^2$ and the full width at half maximum, 47
  TW/cm²; the paper does not state its convention. The fitted range, about 15 to 40 nJ
  read from their figure, is then 22 to 58 TW/cm². The pulse length at the focus is not
  stated. Nor is it stated whether the energy is incident or inside the crystal; their
  printed curve follows from their Eq. (2) and $\beta_5$ if it is that inside (TC-1226).
  With the entrance reflection taken off, the interval is 20 to 53 TW/cm², a shift of 1.09,
  within the 1.2 tested below. With it no YAG pair of the table passes either.

Temnov et al. say that their uncertainty comes mainly from the intensity. A factor of
$10^{0.5}$ in a six-photon coefficient is a factor of 1.2 in intensity, so the
calibration is also made with the interval moved by 1.2 either way. The measured law is
evaluated there as a power law, although for silica and sapphire the upper interval ends
at 17 TW/cm², a little beyond the 15 TW/cm² above. With $\delta$ the
fitted slope of the measured rate less that of the model, in $\ln w$ against $\ln I$:

| Solid | $\Delta$, eV | $m_r/m_0$ | Interval, TW/cm² | $C$ | Largest/smallest ratio | $\delta$ | The same, interval ÷1.2 | The same, interval ×1.2 |
|---|---|---|---|---|---|---|---|---|
| Fused silica | 9.0 | 0.3 | 7–14 | 3.3 | 1.4 | 0.4 | 1.1; 0.0 | 4.9; 2.0 |
| | 9.0 | 0.4 | 7–14 | 12 | 1.1 | −0.2 | 1.2; −0.3 | 1.2; 0.1 |
| | 9.0 | 0.5 | 7–14 | 34 | 1.3 | −0.4 | 1.4; −0.5 | 1.2; −0.2 |
| Sapphire | 9.9 | 0.3 | 7–14 | 174 | 5.9 | 2.4 | 6.3; 3.4 | 4.2; −0.1 |
| | 8.8 | 0.3 | 7–14 | 24 | 1.1 | −0.1 | 1.2; −0.3 | 1.2; 0.1 |
| | 8.8 | 0.4 | 7–14 | 94 | 1.3 | −0.4 | 4.6; 0.2 | 1.2; −0.2 |
| | 8.8 | 0.75 | 7–14 | 445 | 12 | 4.4 | 13; 2.0 | 9.7; 4.1 |
| YAG | 7.7 | 0.6 | 22–58 | 83 | 4.3 | 1.8 | 4.3; 2.0 | 4.3; 1.2 |
| | 7.0 | 0.6 | 22–58 | 32 | 4.0 | 1.3 | 1.6; 0.3 | 4.1; 1.9 |
| | 8.0 | 0.6 | 22–58 | 141 | 4.1 | 0.7 | 4.6; 1.6 | 3.6; 0.3 |

What the table shows:

- What fails is a channel closing inside the interval, which no source reports. Silica at
  $0.3\,m_0$ passes over the nominal interval only because the next closing, at
  15.5 TW/cm², lies just above it.
- Silica at 0.4 to $0.5\,m_0$ passes in all three. So do the published electron and hole
  masses of section 4.6, which give 0.43 to $0.48\,m_0$.
- Sapphire at 8.8 eV and $0.3\,m_0$ passes in all three. At 9.9 eV it fails, and is also
  inconsistent with its measurement: six photons of 800 nm carry 9.3 eV.
- No YAG pair tried passes. Its interval spans a factor of 2.6 in intensity, and closings
  are about that far apart.

A scaled Keldysh rate is therefore only as good as the absence of closings in the
interval, and agreement of slope there says nothing about the slope outside it. The
quiver energy has already closed the sixth channel of the silica model at 2.2 TW/cm²
($0.3\,m_0$); its slope is near 6 because the rate bends down on the way to the next
closing.

A set gets a scaled default only if spread and $\delta$ are small enough in all three
intervals (Q2), and reports them. Otherwise, if it has a default at all (Q1, Q11), that
is the multiphoton law, within its interval.

**The check holds at one wavelength.** The closings move with the photon energy, so a
pair that passes at 800 nm can fail close by. With the six-photon law unchanged, the
rule recommended in Q2 is met in all three intervals only within these bands,
calculated in steps of 1 nm:

| Solid | $\Delta$, eV | $m_r/m_0$ | Rule met, nm |
|---|---|---|---|
| Fused silica | 9.0 | 0.40 | 779–814 |
| | 9.0 | 0.45 | 784–825 |
| | 9.0 | 0.50 | 787–834 |
| Sapphire | 8.8 | 0.30 | 790–816 |

Silica at $0.5\,m_0$, for example, has a spread of 1.3 over 7 to 14 TW/cm² at 800 nm and
of 3.5 at 780 nm, where a closing has entered the interval. This tests the model for
consistency and says nothing on the measured slope at 780 nm. A set is therefore
qualified at its calibration wavelength only, and any other wavelength is an explicit
transfer (section 6). The measurement averages a little over this too: a Gaussian pulse
of 50 fs, the length used in [7], is at least 19 nm wide.

**Transfer in wavelength is untested.** Every calibration here is at 800 nm; the
validator of Hu et al. [15] is at 810 nm. Bogatskaya et al. [27] fit the transmission of
fused silica at 515 nm (four photons) and 1030 nm (eight), with pulses of 0.3 to 1.2 ps.
Their absorption coefficients, taken as printed, exceed the unscaled rate at 9 eV by
these factors, at 5 and at 10 TW/cm²; the last column is Temnov et al.'s at 10 TW/cm²:

| $m_r/m_0$ | 515 nm | 1030 nm | 800 nm [7] |
|---|---|---|---|
| 0.3 | 71; 130 | $1.8\times10^3$; $1.2\times10^4$ | 3.1 |
| 0.5 | 230; 280 | $5.1\times10^4$; $5.2\times10^4$ | 33 |

This does not support a constant $C$, and does not refute one either. Laboratories and
methods differ, and at 800 nm alone they disagree by factors of 2 to 23 (section 5). At
10 TW/cm² the printed eight-photon coefficient would excite nearly nine tenths of all
units in 0.3 ps, which is not credible for photoionisation alone; its printed
cross-section is about 130 times what the paper's own Eq. (8) gives from the
coefficient; and the fit leaves out avalanche. So the paper is a caution, and the
uncertainty factor of a set holds at its own wavelength only. The curated thresholds of
`stuart_1996` at 526 and 1053 nm are a further, indirect check.

Danilov et al. [28] print coefficients of three to six photons for fused silica at 420,
490, 600 and 1300 nm. They are not used here. The six-photon coefficient is given at
1300 nm, where six photons carry 5.7 eV and a gap of 9 eV needs ten. The five-photon one
at 600 nm gives an absorption coefficient of 430 cm⁻¹ at 1 TW/cm², about $10^6$ times
the unscaled rate at 9 eV and $0.5\,m_0$. The paper shows no transmission curves and
gives neither pulse energies nor the intensities of the fits, so the values cannot be
derived again.

#### 4.5 Circular polarisation

Otobe et al. [9] give the rate of a two-band solid with parabolic bands and a constant
coupling for circular (Eq. 15) and linear (Eq. 20) light. The proposal takes only their
ratio at equal intensity, that is equal $A$:

$$
w_\mathrm{circ}(A) = R(A)\, C\, w(A), \qquad
R = W_\mathrm{circ}/W_\mathrm{lin} .
$$

The absolute rate, with its different bands, is not used. In the notation of section 4.1
the quiver energy is $U_p = e^2A^2/(4m_r\omega^2)$ for both polarisations. With
$\kappa_l = l\hbar\omega - \Delta - U_p$, $q_l = \sqrt{2m_r\kappa_l}$, $l_0$ the smallest
$l$ with $\kappa_l > 0$ and $\mu$ the cosine of the angle between $q$ and the propagation
direction (circular) or the field (linear), a common factor cancels and

$$
\begin{aligned}
W_\mathrm{circ} &\propto \sum_{l\ge l_0}\sqrt{\kappa_l}\int_{-1}^{1}\! d\mu\;
 \big[J_{l-1}^2(\eta) + J_{l+1}^2(\eta)\big], &
\eta &= \frac{eA\,q_l\sqrt{1-\mu^2}}{\sqrt2\,m_r\hbar\omega^2},\\
W_\mathrm{lin} &\propto \sum_{l\ge l_0}\sqrt{\kappa_l}\int_{-1}^{1}\! d\mu\;
 \big[J_{l-1}(a,b) + J_{l+1}(a,b)\big]^2, &
a &= \frac{eA\,q_l\,\mu}{m_r\hbar\omega^2},\quad
b = \frac{U_p}{2\hbar\omega}.
\end{aligned}
$$

$J_l$ of one argument is Bessel's function. That of two is
$J_l(a,b) = \frac{1}{2\pi}\int_{-\pi}^{\pi}
e^{i(l\varphi + a\sin\varphi + b\sin2\varphi)}\,d\varphi$. Otobe et al. do not print its
definition, and the sign of $b$ relative to $l$ matters: it follows here from the phase
$\int(\Delta + (q + eA_v)^2/2m_r)\,dt/\hbar$ of a carrier pair in the vector potential
$A_v$. The opposite sign, a common convention, makes $R$ about 300 times too small for
silica at 10 TW/cm².

At 800 nm this gives:

| Internal intensity, TW/cm² | 2 | 5 | 10 | 15 | 20 | 50 |
|---|---|---|---|---|---|---|
| Silica's parameters | 0.09 | 0.10 | 0.11 | 0.23 | 0.25 | 0.56 |
| Sapphire's parameters (9.9 eV) | 0.01 | 0.03 | 0.10 | 0.11 | 0.10 | 0.39 |
| Sapphire's parameters (8.8 eV) | 0.01 | 0.20 | 0.12 | 0.16 | 0.27 | 0.48 |

Measured, as ratios of fitted six-photon coefficients: 0.27 in silica and 0.15 in
sapphire (Temnov et al. [7]), and 0.5 in silica (Hu et al. [15]). The reduction at high
photon order is established. Near 10 TW/cm² the calculation is low, by a factor of 2 to
5 in silica and 1.3 to 1.5 in sapphire.

In a crystal, anisotropy of the bands is a possible cause. Venkat and Otobe [25] extend
[9] to any ellipticity. For diamond their isotropic model gives a rate about 50 times
lower in circular than in linear light, where they quote a factor of 5 from experiment
[26]; a small anisotropy of the reduced mass brings it to 2.5. They call their own
treatment of the bands naive, and the result is very sensitive to it. (They also cite
[7] as finding circular light the more effective. It finds the opposite, as above.) For
their parameters, 7.4 eV, $0.5\,m_0$ and 1 TW/cm², $R$ as defined here is 1/41 with an
index of 1, close to their isotropic result.

$R$ has its own cusps, at the closings of the parabolic model. These do not
coincide with those of section 4.3, so the product has both sets, and the interface
reports both.

#### 4.6 Heating and the impact threshold

A carrier absorbs from the field, averaged over a cycle,

$$
P = \frac{e^2 A^2 \tau_c}{2 m_D (1 + \omega^2\tau_c^2)} ,
$$

for any polarisation. $P = \sigma_D I$, with $\sigma_D$ the Drude cross-section, but the
form above needs no index. optmat gives $P$, not an imported $\sigma_D$, so that heating
and the consumer's plasma current use one mass and one collision time. They still differ
if the consumer damps the current with other rates as well.

The kinetic energy an electron needs to ionise by impact while conserving energy and
momentum is, for parabolic bands [6, 10],

$$
\varepsilon_c = \theta\,(\Delta + U_p), \qquad
\theta = 1 + \frac{m_r}{m_h} = \frac{m_h + 2m_e^*}{m_h + m_e^*}, \qquad
U_p = \frac{e^2A^2}{4 m_r\omega^2} .
$$

$\theta = 1.5$ for equal masses. For the electron and hole masses Christensen and
Balling quote for silica, $0.5\,m_0$ and $3$ to $10\,m_0$ [10], $\theta = 1.05$ to
$1.14$. Those masses give $m_r = 0.43$ to $0.48\,m_0$, not the $0.3\,m_0$ of section
4.4's first tables: a set takes both numbers from one pair of masses, or says that it does
not.

$U_p$ follows Christensen and Balling: parabolic bands, the reduced mass and no
collisions. Déziel et al. use the electron mass and include damping, which for equal
masses halves it at least. The choice moves $\varepsilon_c$ by 2 % in their Fig. 1.

#### 4.7 The avalanche laws

Let $\rho$ be the density of mobile carriers, $\rho_t$ that of trapped ones, $\rho_0$
that of ionisable units, $f = 1 - (\rho + \rho_t)/\rho_0$ and $w$ the photoionisation
rate. For the consumer's equation

$$
\frac{d\rho}{dt} = f\,(w + \eta\rho) - \text{(removal)}
$$

optmat supplies $w$ and the impact rate per carrier of the unexcited solid, $\eta$. The
factor $f$ is the consumer's, and whether trapped carriers count in it is part of the
set's statement.

In every equation of this section but one, $w$ is the rate of *mobile carriers*: $\phi$
times the rate if that counts absorption events, and the rate itself if it counts mobile
carriers (section 4.8). The exception is the energy taken from the field, where it is the
rate of absorption events.

**None.** $\eta = 0$. Carriers still absorb: $P\rho$ is lost from the field.

**Simple, corrected.** $\eta = \ln 2\; P/\varepsilon_c$. Rethfeld's multiple rate
equations [11] climb a ladder of $k$ one-photon steps to $\varepsilon_c$, each at the
rate $W = P/\hbar\omega$. For long pulses and fast impact they give
$\eta = (2^{1/k}-1)W$, which tends to $\ln 2\;W/k$. The form here replaces
$k\hbar\omega$ by $\varepsilon_c$ and takes the limit of large $k$, which is 16 % below
the root at $k = 2$ and 6 % below at $k = 6$. It has no heating delay, so within its own
model it overestimates impact in pulses that end before the ladder is climbed. The
common form $\eta = P/\Delta$ is larger than the corrected one by
$\theta(1 + U_p/\Delta)/\ln 2$: 2.2 for equal masses at weak field, and 1.5 to 1.7 for
the silica masses of section 4.6. It is available by name for reproducing published work
and is never a default.

**Simple, fitted.** $\eta = \alpha I$ with a published coefficient $\alpha$, as fits to
damage thresholds or absorption give it. It belongs to its wavelength, pulse length and
intensity (section 4.8). Energy conservation needs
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

This is regular and is the form the manual gives. Removal at a rate $\Gamma\rho$ adds
$-\varepsilon\Gamma\rho$ to $du/dt$, since a removed carrier takes the mean energy with
it, and nothing to $d\varepsilon/dt$. As $\rho\to0$, $\varepsilon$ is $u/\rho$ where
$\rho>0$ and 0 where $\rho = 0$; $\eta(0, A) = 0$.

**Energy.** The field loses, per volume and time,
$f w\,\varepsilon_\mathrm{pi} + P\rho$. Impact takes nothing further from the field: it
converts kinetic energy already paid for by $P$. Where $P\rho$ goes depends on the law,
because only the dynamical law has a store of kinetic energy:

- **Dynamical.** The heating enters $u$. Each impact takes $\varepsilon_c$ out of $u$ and
  stores $\Delta$. The rest, $(\theta-1)\Delta + \theta U_p$, or a third of
  $\varepsilon_c$ for equal masses at weak field, is the kinetic energy of the three
  particles after the collision, which the law does not follow. It is booked as
  unfollowed energy, with the energy $\varepsilon\Gamma\rho$ of removed carriers.
- **None and simple,** corrected, gap or fitted. There is no store, so impacts are not
  charged $\varepsilon_c$. Of $P\rho$, the part $f\eta\rho\Delta$ is stored in new pairs
  and the remainder

  $$
  Q = (P - f\eta\Delta)\,\rho
  $$

  is unfollowed energy: kinetic, or heat if the consumer says so. $Q\ge0$ for every law
  here, since $f\le1$ and $\eta\Delta\le P$. The gap form stores all of $P$ at $f=1$.
  Charging it $\varepsilon_c$ would spend $1.5P$ for equal masses at weak field, and more
  at higher field. The corrected law stores $\ln2\,\Delta/\varepsilon_c$ of $P$ at $f=1$,
  0.46 for equal masses at weak field.

What $\varepsilon_\mathrm{pi}$ is depends on the rate:

- For the multiphoton law it is $N\hbar\omega$, by the definition of $\beta_N$.
- For the Keldysh rate, first-order theory gives the mean absorbed energy
  $\langle l\rangle\hbar\omega$ over the channels of section 4.3. For the silica
  parameters at 800 nm it is 11.1 eV at 10 TW/cm² and 16.2 eV at 50 TW/cm², against a
  gap of 9 eV. Déziel et al. charge the gap [6].

Most of the excess over the gap is quiver energy. In Keldysh's band that is the rise of
the mean gap, $x\hbar\omega - \Delta$. For silica it is 1.2 of 2.1 eV at 10 TW/cm² and 4.9
of 7.2 eV at 50 TW/cm². The parabolic $U_p$ of section 4.6 is larger, 1.4 and 6.9 eV.

A consumer whose plasma current does work on new carriers pays for some of this through
that current. How much depends on the damping. Over a whole 70 fs pulse at 800 nm, the
work of a Drude current on carriers born at rest, less the heating $P\rho$, is, in units
of the quiver energy at birth with the mass $m_D$:

| $\tau_c$ | none | 10 fs | 1.7 fs | 0.4 fs |
|---|---|---|---|---|
| Work beyond heating | 1.00 | 1.00 | 0.84 | −0.02 |

The pulse is Gaussian and births follow $I^6$. For a slowly varying pulse it is
$(1-x^2)/(1+x^2)^2$ with $x = 1/\omega\tau_c$, and changes sign at $\omega\tau_c = 1$.
So with weak damping the current already pays it, if $m_D = m_r$, and charging
$\langle l\rangle\hbar\omega$ as well counts it twice. At the 0.4 fs measured in silica
[7] the current pays none of it. The interface therefore returns the gap, the absorbed
energy and the rise of the gap separately, and what a propagation charges is Q3.

**Two-photon absorption.** Where $N = 2$ the multiphoton rate is the free-carrier side
of ordinary two-photon absorption. A set that has a rate there says so, so that the
consumer does not also apply an imaginary $n_2$.

#### 4.8 What the measurements say about avalanche

- **Fused silica.** Rajeev et al. [20] fit the absorption of pulses from 43 fs to 1.26
  ps inside the glass and need avalanche at every length. Their coefficient is 4 cm²/J
  at 43 fs and 2.2 cm²/J at 1.26 ps; together the data fit
  $\alpha = \alpha_0(1 + \beta I)$ with $\alpha_0 = 1.7$ cm²/J and $\beta = 0.1$ cm²/TW.
  They attribute this to impact assisted by the field, which this proposal reads as
  energy drawn from the field directly and not through $P$. It is the opposite of a
  heating delay, which makes avalanche weaker in shorter pulses. The dynamical law
  contains the delay and not the assistance.
- **Fused silica, against that.** Hu et al. [15] fit transmission from 50 fs to 1.6 ps
  in the same glass with one coefficient, 4 cm²/J, and conclude that it does not depend on
  the pulse length. The fit is at the two ends of that range only, and takes a constant
  coefficient for simplicity. At the 1.6 ps end the intensity axis of their Fig. 3 is 1.8
  times below what their fluence gives for a Gaussian pulse, unexplained; at 50 fs the two
  agree (TC-1221). The two bulk studies disagree.
- **Quartz, 100 fs to 1.6 ps, at the surface.** Mouskeftaras et al. [21] fit phase shift
  and absorption with impact ionisation included. They include it on the strength of [12],
  and do not compare a fit without it.
- **Quartz, thresholds.** Xu et al. fit 1.4 cm²/J, against 6.0 cm²/J for thresholds of
  fused silica measured by others [14].
- **Quartz:** a second, heating pulse of 300 fs raises the carrier density by about half,
  in a sequence above the damage threshold [12].
- **Sapphire:** the carriers of two pulses add with no gain [12], and [21] fits it
  without impact ionisation.
- **MgO:** measurements from 85 fs to 1.3 ps are fitted without avalanche [13], as are
  those of [21].
- **Against avalanche in silica:** Quéré et al. [13] see no sign of it in SiO₂, Al₂O₃ or
  MgO. Their density in silica follows $I^6$ at low intensity and saturates before
  breakdown, which they attribute to depletion of the pump.
- **YAG:** a fit to surface-damage thresholds needs avalanche above about 200 fs [14].
  In the bulk, with 140 fs pulses at 800 nm, interferometry **detects no mobile
  carriers** [22, 23]: the index change is positive throughout, and the simulation of
  [22] matches only when every effect of free carriers is removed. The authors suggest
  that five photons excite trapped states directly. A weak or short-lived plasma could
  be masked. The two papers report one experiment and use the $\beta_5$ of Okhrimchuk et
  al. [8], who is also an author of [23]. They do not agree with [8], which attributes
  the absorption above 30 to 50 nJ to plasma.

The YAG result matters beyond avalanche. If it is right, $\beta_5/(5\hbar\omega)$ is the
rate of absorption events, and only an unknown fraction $\phi$ of them, possibly near
zero at 800 nm, yields carriers that defocus and heat. A set therefore carries a
**mobile yield** $\phi$, 1 unless stated: $\phi f w$ feeds $\rho$, $(1-\phi) f w$ feeds
$\rho_t$, and the field pays for both. That is for a rate $w$ of absorption events.
Where the measurement behind $w$ counted mobile carriers, $f w$ feeds $\rho$,
$(1-\phi) f w/\phi$ feeds $\rho_t$, and the field pays for $f w/\phi$ events. No
measured value was found (Q11).

There is no one answer for all solids, which is why the law is an explicit choice and is
part of a parameter set.

### 5. Primary sources and data

**In hand.** The papers of section 14 have all been read at the passages used, except
where a reference says otherwise.

**Vocabulary.** One new quantity is needed: the rate coefficient per volume $s_N$ of
section 4.2, unit m$^{2N-3}$ W$^{-N}$ s⁻¹ with $N$ the parameter `photons`, proposed as
`multiphoton_ionization_rate_coefficient`. Today such values are filed under
`multiphoton_ionization_cross_section`, whose description and unit are those of a
per-particle cross-section, with their printed unit. The new quantity also keeps the
printed unit of each record; the SI unit is that of the converted value. That change
also moves the existing records that are per volume: `lenzner_1998`, `mero_2005`,
`jing_2012`, `schaffer_2001`, `temnov_2006` and `hu_2022`. Those printed per atom or as a
cross-section stay (`couairon_2005`, `liu_2005`, `tzortzakis_2001`, `cheng_2018`,
`silva_2012`, `stuart_1996`, `rolle_2014`). It stands on its own as a data change and comes
first (section 12).

**Values each set needs,** and where they would come from. Curated records are in code
font. A source given by its number only is **not yet curated**, that is, it has no source
record on the main branch.

| | Fused silica | Sapphire | YAG |
|---|---|---|---|
| Measured rate, 800 nm | `temnov_2006` [7] | `temnov_2006` [7] | five-photon $\beta_5 = 3.1\times10^{-65}$ m⁷/W⁴, no uncertainty stated, `okhrimchuk_2009` [8] |
| Gap | 9 eV, curated records differ | 6.5 to 9.9 eV in use; 6.5 eV in [6], 8.8 eV in [21], 9.9 eV in `jukna_2018` | not measured (below); 6.5 eV assumed in `silva_2012`, `cheng_2018`, `galinis_2015` and `xu_2007`; 7 to 8 eV [23]; 7.7 eV is a tentative interband feature in `tomiki_1989` [16] |
| Reduced mass | 0.3 $m_0$ [9], for quartz; 0.43 to 0.48 $m_0$ from the masses in [10]; up to 0.9 $m_0$ [4] | 0.3 to 1 $m_0$ in use | none published was found; 0.6 $m_0$ in section 4 is an assumption |
| Collision time | 0.4 fs, `temnov_2006`; 1.7 fs, `sun_2005` [17], also in `jing_2012`, or 1.05 fs by the analysis of [7] and [19] (TC-1214); quartz 0.15 fs [21] | 1.2 fs, `temnov_2006`, though its Fig. 2(a) gives about 0.6 fs, read by eye (TC-1213); 0.03 fs [21]; 1 fs in `jukna_2018` | 1 fs, from a poor fit, `okhrimchuk_2009`; assumed: 3 fs in [22], `silva_2012`, `cheng_2018`, 0.1 fs in `galinis_2015` |
| Avalanche | 1.7 cm²/J and its intensity term [20] | none seen, `mouskeftaras_2012` [12], [21] | 0.7 cm²/J, `xu_2007` [14], for pulses above about 200 fs; the mass of the fit is not stated, and its gap, 6.5 eV, only implied |
| Impact cross-section | $0.661\times10^{-19}$ m² [6] | $1.33\times10^{-19}$ m² [6] | none |
| Mobile yield | 1, assumed | 1, assumed | unknown [22, 23] |
| Electron and hole masses | from [10] | 0.38 and 3.99 $m_0$ in [10], calculated together with a gap of 6.48 eV | to be found |
| Trapping, recombination | 170 fs, `sun_2005`; near 200 fs, `temnov_2006`, not said to be measured; quartz 150 fs, `mouskeftaras_2012`, origin open | 100 ps, `temnov_2006` | to be found; 1 ps assumed in `galinis_2015` |
| Density of units | formula units, from the mass density | the same | the same |

Both cross-sections of [6] are estimates from covalent radii. The 95 fs of `shan_2003` in
sapphire is the scattering time of electrons that have cooled to the lattice, and does not
stand in for the collision time in an intense pulse (TC-1216).

**YAG's gap** has no curated measurement (TC-1229). What is measured is an exciton at 7.00
eV (`tomiki_1993`) and, below it, an exponential absorption tail (`tomiki_1989`). The 6.5 eV
of the simulations lies on that tail, 0.5 eV below the exciton, while the interband gap lies
above the exciton.

**The measurements disagree.** For the six-photon coefficient of SiO₂, relative to
Temnov et al.'s $7.5\times10^{-65}$ s⁻¹ m⁹/W⁶ in fused silica:

| Source | Method | Below Temnov et al. by |
|---|---|---|
| Rajeev 2009 [20]; `hu_2022` [15] | absorption in the bulk, fitted with avalanche | 1.9 |
| `okhrimchuk_2009` [8] | transmission in the bulk; five photons fit as well | 4 |
| Mouskeftaras 2025 [21], quartz | interferometry at the surface, fitted with avalanche | 23, or 46 as printed |
| `mero_2005` | damage thresholds of a film, fitted with avalanche | about 760 |
| `lenzner_1998`, 780 nm | damage thresholds, fitted with avalanche | about $10^5$ |

Hu et al. find the same two numbers as Rajeev et al., in the same glass and geometry, so
the two count as one determination. Rajeev et al. quote the intensity the focus would
have in vacuum. The coefficients of [21] assume a mass of $0.5\,m_0$ in quartz and
$0.75\,m_0$ in sapphire; 23 is the ratio at the $m_0$ read into [7]. They also take the
metres of its Table 1 over the centimetres of its text. It is at 790 nm, was measured at
the breakdown threshold for each pulse length, and does not say whether its intensity is
inside the sample. For sapphire, [21] is 4 times below Temnov et al. at a common mass,
5.6 as printed.

A set uses a measurement of carriers or absorption in preference to a fit to damage
thresholds. Among those in fused silica the spread is a factor of 4, and with quartz 23.

**Which data do what** is fixed here, before any propagation is run:

| Role | Data |
|---|---|
| Calibration: sets $C$ | the rate coefficients of [7] |
| Selection: may choose between candidate sets (Q1) | the calibration check of section 4.4; Rajeev et al.'s absorption [20] |
| Held out: tests a chosen set | the damage thresholds of `mero_2005` against pulse length, 800 nm, in its film geometry; the 50 fs transmission curve of `hu_2022` [15], 810 nm, if it passes the check below; its 1.6 ps curve too, once its intensity scale is settled |
| Diagnostic: reported, no pass or fail | the thresholds of `lenzner_1998`, 780 nm; the transmission of [27], 515 and 1030 nm |

- Held-out data are not used to choose a gap, mass, collision time or avalanche law. If
  they ever are, they move to the selection row, and the set needs other tests.
- They are held out but not blind: the coefficients their authors fitted are in the table
  above. Hu et al.'s agree with those of [20].
- At 780 nm the bare rate of silica at 0.4 to $0.5\,m_0$ differs from that at 800 nm by up
  to a factor of 6.6 over 5.8 to 16.8 TW/cm², hence the last row.
- Hu et al. are 10 nm from the calibration. Over the same intensities the rate at 810 nm
  differs from that at 800 nm by at most 18 %, but their curves reach beyond them, and
  absorption is integrated over the focus. The closings move: the sixth channel, for
  example, closes at 1.8 to 2.2 TW/cm² at 810 nm and at 3.0 to 3.7 at 800 nm, and just
  above the first of these the two rates differ by a factor of 19. By the intensity axis
  of their Fig. 3, the transmission of the 1.6 ps pulses falls between about 1.1 and 2.2
  TW/cm². That of the 50 fs pulses falls from about 11 to 35 TW/cm², across the closing
  of the seventh channel (18.5 to 23.2 at 810 nm).
- The intensity scale of Hu et al.'s 1.6 ps curve is open by a factor of 1.8 (section 4.8).
  Until that is settled this curve is a diagnostic, whatever the check below gives; the
  factor is larger than the one in intensity that a rate factor of 10 allows. The 50 fs
  curve is not affected.

**The check on wavelength.** Whether this matters for a transmission can only be found by
propagation. So each curve of Hu et al. is simulated twice, with the set at 800 nm and
with its explicit transfer to 810 nm, for the actual pulse and focus, at the same values
of the rate factor and with everything else fixed. The curve is a held-out test only if
both give the same decision. If they differ, it is a diagnostic. It is also a diagnostic
for a set that cannot be transferred, that is, one with a multiphoton rate or a fitted
avalanche coefficient (section 6). `mero_2005` is then the only held-out test of such a
set, and its reason says so.

These tests need the carriers integrated through a pulse, and mostly a focused
propagation, so they are solprop's.

**What passing means.** The uncertainty factor below is a factor on the *rate*. It is not
a tolerance on a transmission or a threshold: a factor of 10 in a six-photon rate is only
$10^{1/6} = 1.47$ in intensity at a fixed rate, while a factor of 10 on a transmission
excludes almost nothing. So the factor is propagated:

1. The experiment is simulated with the rate at $C$ and at several values across the
   factor either way, with every other input fixed. The span of the results is the
   prediction.
2. A measured point is missed if it lies outside the span by more than its own
   uncertainty, that of the intensity included.
3. A point counts only if it is informative: the run without photoionisation lies outside
   the span, and the span is narrower than a limit fixed beforehand for that observable.
   If no point counts, the result is "no test", not a pass.

SEP 5 fixes, before the runs, the observable of each data set, the check on wavelength
above, the limit on the span, the
share of points that may be missed, and for a threshold the damage criterion, which is a
further assumption. What a miss does to a set is in section 8.

optmat itself can compare only coefficients and ratios whose values are already known
and tabulated here. These are **context and not tests**, and no set passes or fails on
them:

- The coefficients of [21]. Silica scaled to Temnov et al. is 20 to 25 times above that
  of quartz over 7 to 14 TW/cm² at a common mass, and about 5 times or less from 40
  TW/cm² up. The former exceeds the factor of 10 below. The solid differs, a crystal at
  its breakdown threshold, so it is not counted against fused silica, but the status
  reason of the set states it.
- The circular-to-linear ratios of [7] and [15] (section 4.5).

**Uncertainty** is stated as a factor, as for the gas rates, and is fixed before the
held-out data are compared. It holds at the wavelength of the calibration only. For silica
at 800 nm it is proposed as 10 either way: 3 from the calibration alone, widened for the
spread of 4 in fused silica. The doubt is one-sided: every other determination in the
table is below Temnov et al., so a rate that is too high is likelier than one that is
too low (Q2).

### 6. Proposed interface

Everything is in `optmat.solid.ionisation`. Names are provisional until acceptance.

All arguments and results are SI: gaps and energies in J, masses in kg, times in s,
amplitudes in V/m.

**Rates.** Both rate classes satisfy one protocol, which is all a consumer needs:

- `volume_rate(amplitude)`: m⁻³ s⁻¹, averaged over a cycle, vectorised; exactly 0 at zero
  field. The gas model's `cycle_averaged_rate` is per atom, in s⁻¹, so the name is
  deliberately another: a consumer multiplies that one by a density and not this one.
- `log_volume_rate(amplitude)`: the natural logarithm, finite where the rate
  underflows, $-\infty$ at zero field.
- `absorbed_energy(amplitude)`: J per event, $\langle l\rangle\hbar\omega$ or
  $N\hbar\omega$; at zero field the limit, the smallest open $l$ times $\hbar\omega$. In
  circular light the mean is over the circular sum of section 4.5, with its parabolic
  bands; the docstring says that the two are not from one band model.
- `channel_closings(maximum)`: the amplitudes up to `maximum` at which a channel closes,
  sorted, as one array; for circular light the union of the closings of $w$ and of $R$.
  Empty for the multiphoton law. At a closing the rate is its limit from either side.
- `counts`: `"absorption"` or `"carriers"`, by what the rate counts (section 4.8). An
  unscaled Keldysh rate counts absorption events; a calibrated one takes the value of
  its measurement.
- `maximum_amplitude`: the largest amplitude the model is qualified for; beyond it the
  existing `ModelRangeWarning`. For `MultiphotonRate` it follows from
  `maximum_intensity`. For `KeldyshRate` it is where the comparison with the direct
  integration ends, a reduced field $e\hbar A/\sqrt{m_r\Delta^3}$ of 0.3 (50 TW/cm² for
  the silica parameters), and $\Delta/\hbar\omega$ outside 4.9 to 25 warns at
  construction. That bounds the formula and not $C$, which is supported by measurement
  over its interval only.
- `wavelength`, `polarization`, and the identity, `status`, `reasons`, `sources` and
  `uncertainty_factor` of OEP 1.

The classes are:

- `KeldyshRate(wavelength, gap, reduced_mass, scale=1.0, polarization="linear")`.
  `gap_rise(amplitude)` returns $x\hbar\omega-\Delta$ in J, and refuses circular light.
- `KeldyshRate.calibrated(measured, interval)` takes a `MultiphotonRate` and a pair of
  amplitudes and returns a copy with $C$ in `scale` and a `calibration` record: the
  interval, $C$, spread and $\delta$ for it and for the interval moved by 1.2 either way
  with the coefficient unchanged, the nearest closing and the identity of the
  measurement, with its reference mass and the mass it was converted to. With
  $g = \ln(w_\text{measured}/w)$ and $L=\ln I$, $\ln C$ is the mean of $g$ over $L$, and
  $\delta$ the slope of its least-squares line, both as integrals over $L$. It is the
  public way to scale a rate for any solid. It calibrates linear light only, and $R$ is
  applied afterwards. A measurement in circular light or at another wavelength raises. A
  calibration that fails Q2's criteria, or whose measurement has $N\hbar\omega<\Delta$,
  warns and is recorded as failed.
- `MultiphotonRate(wavelength, photons, coefficient, index, maximum_intensity,
  counts="absorption", reference_mass=None, reference_mass_reason=None,
  polarization="linear")`, with `coefficient`
  $s_N$, `index` $n_0$ and `maximum_intensity` the top of the source's range, W/m²; also
  `from_absorption` with $\beta_N$. It has the polarisation of its measurement and is
  not converted. `reference_mass` is the optical mass with which the source, or this
  proposal's reading of it, turned $\rho/m$ into a density. It is required with
  `counts="carriers"`, where `None` needs a `reference_mass_reason`, and refused with
  `counts="absorption"`. `for_drude_mass(mass)` returns a copy whose `coefficient` is
  the printed one times `mass/reference_mass`. The printed coefficient and the reference
  mass stay in the object, and every conversion starts from them, so that conversions do
  not accumulate. Without a reference mass it returns the rate unchanged.

The polarisation is `"linear"` or `"circular"`; anything else raises, naming what is
covered. `KeldyshRate` refuses circular light until Phase 3.

**Avalanche.** Four classes for the three kinds:

- `NoAvalanche()`;
- `SimpleAvalanche(form="corrected")`, or `form="gap"` for the common one;
- `FittedAvalanche(coefficient, wavelength, index, durations=None, intensities=None)`,
  with $\alpha$ in m²/J and, for the record, the ranges it was fitted over;
- `DynamicalAvalanche(cross_section)`, with $\sigma_i$ in m².

**One object for a consumer.** `SolidIonisationModel` holds a rate in `photoionisation`, a
law in `avalanche`, and the parameters of the carriers, each with its source:

| Attribute | SEP 5's name (its §5.1) | Notes |
|---|---|---|
| `gap`, `reduced_mass` | `band_gap`, `photo_reduced_mass` | read from the rate, not stored twice |
| `electron_mass`, `hole_mass` | — | give $\theta$; if they do not give `reduced_mass` too, a reason is required |
| `drude_mass` | `transport_mass` | never filled from another mass |
| `collision_time` | `collision_rate` | its inverse |
| `recombination_rate`, `trapping_rate` | the same | s⁻¹, separate; 0 only with a reason |
| `unit_density` | `available_density` | $\rho_0$, with what a unit is and whether trapped carriers count in $f$ |
| `mobile_yield` | — | $\phi$ of section 4.8; 0 is refused for a rate that counts carriers |
| `identity`, `sources` | source IDs, content digests | OEP 1's contract |
| `material`, `grade`, `temperature`, `orientation` | the same | as stated by the sources; "not stated" is a value |
| `maximum_amplitude`, wavelength | validity ranges | from the rate |

SEP 5 uses some symbols otherwise: its $\eta$ is an efficiency and its $\alpha$ an
impact rate. Here $\eta$ is the impact rate, $\alpha$ with an argument $l$ is Keldysh's
exponent, and $\alpha$ with $I$ is the fitted coefficient. The manual page defines each
where it is used.

`production_rates(amplitude)` returns the rates of mobile carriers, trapped carriers and
absorption events of section 4.8, without $f$, so that a consumer never applies $\phi$
itself. The other methods are `heating_power(amplitude)` in W,
`ponderomotive_energy(amplitude)` ($U_p$ of section 4.6) and
`critical_energy(amplitude)` in J, and `impact_rate(amplitude, mean_energy=None)` in
s⁻¹, the last requiring `mean_energy` in J for the dynamical law and refusing it for the
others. With a `MultiphotonRate`, which has neither, `gap` and `reduced_mass` are
arguments.

Construction, and so every override, refuses:

- a rate or a fitted coefficient made for another wavelength;
- a rate converted to, or calibrated with, another mass than `drude_mass`;
- a fitted coefficient that breaks $\alpha I\Delta\le P$;
- a `MultiphotonRate` with $N\hbar\omega<\Delta$, unless it counts absorption and
  `mobile_yield` is 0, that is, unless it is declared to excite bound states only. Five
  photons of 820 nm carry 7.56 eV, for example, less than the illustrative YAG gap of 7.7
  eV; at 800 nm they carry 7.75 eV.

**Parameter sets.** `solid_ionisation_model(material, wavelength, *, model="default",
rate=None, avalanche=None, polarization="linear")` returns a curated set. `rate` is
`"keldysh"` or `"multiphoton"`; `avalanche` is `"none"`, `"simple"`, `"fitted"` or
`"dynamical"`; `None` takes the set's own. A choice the set has no parameters for
raises, naming what is missing. A set holds at one wavelength, that of its calibration
(section 4.4). At any other, 790 nm included, the function raises and names
`at_wavelength`, so a transfer is always the caller's act.
`solid_ionisation_sets(material)` lists the names with their status and wavelength.
`from_parameters` builds a model for any solid, with status `user`. `with_parameters`
overrides a curated one. As in OEP 1 the result has status `user` and records what was
modified.

Three masses can be overridden, and each acts in one place:

| Override | Effect on the rate |
|---|---|
| `reduced_mass` (or `gap`) | the Keldysh rate changes; $C$ is calibrated again |
| `drude_mass` | a measured coefficient with a reference mass is converted from the printed value; $C$, if any, is then calibrated again. Without a reference mass the rate stays |
| `electron_mass`, `hole_mass` | none; $\theta$ changes, and with it $\varepsilon_c$ |

`from_parameters` and `with_parameters` make the conversion of the second row, once.
Calibrating again means against the same measurement, over the same interval and at the
wavelength of that measurement. A transfer to another wavelength is applied after it, so
the order of the two calls does not matter. `at_wavelength(wavelength)`, named as in the
gas model, keeps $C$, records that the transfer is an untested assumption (section 4.4),
and has status `user` and no uncertainty factor. It also makes the check of section 4.4
at the new wavelength, with the measured law unchanged, records the result beside the
original calibration, and warns if a rule that was met no longer is. It raises for a
multiphoton rate or a fitted avalanche coefficient, which belong to their wavelength.

```text
from optmat.solid.ionisation import solid_ionisation_model

silica = solid_ionisation_model("SiO2", 800e-9)
silica.status, silica.uncertainty_factor
silica.photoionisation.scale                       # the factor C
silica.photoionisation.calibration                 # its interval, spread and source
silica.photoionisation.volume_rate(7e9)            # m^-3 s^-1
silica.heating_power(7e9)                          # W per carrier

delayed = solid_ionisation_model("SiO2", 800e-9, avalanche="dynamical")
delayed.impact_rate(7e9, mean_energy=1e-18)        # s^-1
```

**The boundary with solprop:**

| optmat | solprop |
|---|---|
| $w(A)$, its closings and range | tabulation, and the field at which it is evaluated |
| $P$, $\varepsilon_c$, $\eta$ | $\rho(t)$, $\rho_t(t)$, $\varepsilon(t)$, depletion, removal |
| masses, collision time, densities, with sources | plasma current, refraction and absorption |
| gap, absorbed energy and rise of the gap per event | energy taken from the pulse, and where the unfollowed kinetic energy goes |

### 7. Implementation strategies

- **Place.** `optmat.solid.ionisation`, with a data file of parameter sets in the form of
  the gas models' `ionisation_rates.toml`: each value names its dataset or states its
  reason.
- **Channel sum.** The terms fall as $e^{-\alpha l}$ times Dawson's integral, which is
  at most 0.5411. The remainder after a term is therefore bounded by a geometric series,
  and the sum stops when that bound is below $10^{-12}$ of the partial sum. As
  $\gamma\to0$, $\alpha\to0$ and the number of terms grows; the range of section 6 keeps
  $\gamma$ above about 0.13.
- **Elliptic integrals.** SciPy's take $m = k^2$, a common source of error. The
  complementary forms avoid the loss of figures in $K_1 - E_1$ at small $\gamma$.
- **Circular ratio.** The linear part needs an integral over time whose phase grows with
  the photon number; a fixed grid aliases. The
  number of points is set from the largest phase rate. It is the slow part, and is meant
  to be tabulated by the consumer.
- **Cost.** The closed form is cheap enough to tabulate at every construction. No new
  dependency.
- **The direct integration** is a test reference, not part of the public interface.

### 8. Verification and validation

**Of the formula:**

- **Direct integration.** The reference of section 4.3 is added to the tests. It is
  anchored on its own by the one-photon rate at weak field for $\hbar\omega>\Delta$,
  where it must equal the golden rule
  $2\,(2\pi/\hbar)\int d^3p\,(2\pi\hbar)^{-3}(eAX/2)^2 \delta(\varepsilon-\hbar\omega)$,
  and by the value $2.68\times10^{38}$ m⁻³ s⁻¹ at the point tabulated in section 4.3,
  converged against a refined grid. Its values at the 480 points of section 4.3 are
  recorded, and the closed form must give the recorded ratios to $10^{-6}$, or $10^{-3}$
  within 0.02 of a closing in $x$. A band such as "0.8 to 3.7" would pass a wrong
  prefactor and is not the test.
- **Tunnelling limit.** At a fixed field, $\omega\to0$: the ratio to the leading-order
  cycle average of Kane's rate tends to 1, within 1 % at $\gamma\le0.02$. The leading
  order is itself 5 to 20 % above the exact cycle average at 3 to 12 GV/m for the pairs of
  section 4.3, so the test names which it uses.
- **At a closing.** The rate from either side agrees in the limit, and the slope below
  grows as the inverse square root of the distance.
- **Multiphoton limit.** The logarithmic slope in $I$ tends to $N$ as $\gamma\to\infty$.
- **Printed forms.** The formulas as printed by Keldysh [1], Gruzdev [2], Couairon et
  al. [24] and Déziel et al. [6] are evaluated in the tests at the point tabulated in
  section 4.3, so that a reader who compares codes can find which form they have.
- **Energies and calibration.** $\langle l\rangle\hbar\omega$ against the same mean in
  the direct integration (11.1 and 11.0 eV for silica at 10 TW/cm²); the work beyond
  heating of section 4.7 against its closed expression; a synthetic power law with known
  $C$ and $\delta$; and the table of section 4.4.
- **Circular light.** $R = 1$ for one and two photons at weak field. For three photons,
  with $z = (3\hbar\omega-\Delta)/\hbar\omega$, the lowest channel alone gives
  $R = 32z^2/(48z^2-40z+15)$; the wrong sign of $b$ turns $-40z$ into $+40z$. At higher
  order, a second evaluation of $J_l(a,b)$, as a sum of products of Bessel functions,
  against the first.

**Of the avalanche laws:**

- The corrected simple law against the largest root of the multiple rate equations [11]:
  at weak field with $\varepsilon_c = k\hbar\omega$ the root over the law is
  $(2^{1/k}-1)k/\ln2$, that is 1.195, 1.073 and 1.018 at $k = 2$, 5 and 20.
- The dynamical law's $\xi$ against its integral definition.
- The dynamical law, integrated in a test, against a printed result: for the conditions of
  Déziel et al.'s Fig. 1 at 4.542 GV/m, they find that about half of the carriers come
  from impact after 100 fs. With their own $U_p$ the equations of section 4.7 give 0.507,
  and with this proposal's 0.498. The ratio does not test the photoionisation prefactor.
- The energy balance of section 4.7 tests the integrator, not the law, since it is the
  equation for $u$ integrated. It is kept as an example for consumers, not as evidence.

- Where the energy goes, for the corrected, gap, fitted and no-avalanche laws, the fitted
  one also at the allowed equality: at $f=1$ and at $f=0.5$, $f\eta\rho\Delta + Q = P\rho$
  with $Q\ge0$, and $Q=0$ for the gap form at $f=1$. For the dynamical law, $P\rho$ equals
  $du/dt$ plus $f\eta\rho\,\varepsilon_c$, at the same two values of $f$ and without
  removal; with removal at a rate $\Gamma\rho$, plus $\varepsilon\Gamma\rho$ as well.

**Of the sets:** the recorded $C$, spread and $\delta$ are reproduced.

- *Wavelength.* The factory raises at 780, 790 and 820 nm and `at_wavelength` accepts
  them. At 780 nm silica at 9 eV and $0.5\,m_0$ gives a spread of 3.52 over 7 to 14
  TW/cm² and 8.03 with the interval divided by 1.2, and warns. The exact closings are
  among the points at which the spread is taken. A five-photon rate at 820 nm with a gap
  of 7.7 eV is refused, and accepted with a mobile yield of 0.
- *Mass.* With the measurement of [7], a Drude mass of $0.5\,m_0$ halves the coefficient
  and $C$ and leaves $\rho/m_D$ unchanged, for the power law and for the scaled Keldysh
  rate. Going to $0.5\,m_0$ and back returns the original numbers. A rate from
  `from_absorption` does not change.

For both values of `counts`, mobile and trapped carriers add up to the events, and a
yield of 0 is refused for a rate that counts carriers. `at_wavelength` and
`with_parameters` give the same model in either order. The context of section 5 is
recorded in the status reasons. In circular light the calculation is known to be low
(section 4.5), so the circular rate of every set starts as `provisional`, with that as
its reason.

**In solprop,** the consumer's tables are compared with optmat's rate between closings,
the held-out tests of section 5 are run once, with the uncertainty factor and the
criteria already fixed, and a published bulk filament is the end-to-end test. These
belong to SEP 5. Their effect on a set is:

- **Not run, or "no test":** the set stays `provisional`.
- **Missed:** the set stops being a default. It stays available by name with the status
  `comparison` and a reason that names the data it missed. The factor is not widened to
  fit. A replacement chosen with the help of those data needs other held-out data.
- **Passed:** the reason records it. Raising the status to `validated` is the
  maintainers' decision and not automatic.

Neither proposal waits for the other's last phase.

### 9. Documentation

- A new page on the ionisation of solids: the field argument, the two rates, the sets
  and how well founded each is, the avalanche laws, and the consumer's equations.
- The silica and crystals pages link to it; {doc}`../propagation` gets a row in its table
  of calls; {doc}`../conventions` gets the amplitude of section 4.1.
- One gallery example: the rates of silica against intensity, with the measured points
  and the channel closings.

### 10. Compatibility and impact

- No model, default or value changes. The module is new.
- One change to existing data: the new vocabulary quantity moves the per-volume datasets
  of `lenzner_1998`, `mero_2005`, `jing_2012`, `schaffer_2001`, `temnov_2006` and `hu_2022`
  to another name. No model uses them.
- solprop's SEP 5 needs a revision: the avalanche law moves to optmat, the mobile yield
  $\phi$ is new to it, the criteria of the held-out tests are to be fixed there (section
  5), and Q1 and Q2 of its section 12 are answered here in part. Two of
  its statements conflict with this proposal and need a decision: that the avalanche
  closure stays with solprop, and that a fitted multiplier is not acceptable (section
  3). Its Q3 charges the gap for Keldysh, as recommended here (Q3). Its simple law,
  $\eta\,\sigma_D I/E_\mathrm{imp}$ with a declared efficiency, contains the corrected
  law here: the efficiency is $\ln 2$ and $E_\mathrm{imp}$ is $\varepsilon_c$, which
  then depends on the field through $U_p$. Only what SEP 5 calls the historical closure,
  efficiency 1 and the gap, is kept for reproducing published work. SEP 5 also
  recommends the form of Couairon et al. as its first comparator (Q4).
- [#22](https://github.com/LupoLab/optmat/issues/22) can close with the last phase if its
  damage thresholds are then recorded as data that stay data.

### 11. Alternatives considered

- **The Keldysh rate unscaled.** Simple and reproducible, but 20 to 450 times below
  the measured rates of sapphire and YAG for the masses and gaps of section 4.4.
  Available with `scale=1`.
- **Fit the reduced mass to the measurement in place of a scale.** One number can absorb
  the discrepancy, but the mass also sets the closings, the slope and $\varepsilon_c$,
  and the fitted value would look like a measured mass.
- **Only the multiphoton law.** Right at its own wavelength and intensity, wrong where
  the channel closes, and absent at most wavelengths. Kept as a choice.
- **The interference-resolved formula of Shcheblanov et al. [4].** Better just below the
  closing of an even channel, not better on average (section 4.3). It could be added as
  a named comparison (Q4).
- **Other band shapes.** Gruzdev's cosine band [18] gives a rate with singularities, the
  first near 10 TW/cm² for most wide-gap crystals, which is where these sets are used.
- **Direct integration as the model.** It is the better evaluation of the same theory.
  It takes a fraction of a second per point, which a table could bear. It inherits the
  same uncertain mass and gap, its cusps are as sharp, and it has no closed form for
  others to check against. It stays the reference.
- **Multiple rate equations as an avalanche law.** A variable number of populations,
  which changes with wavelength and field, for results close to the dynamical law's [6].
- **Field-assisted avalanche.** Rajeev et al.'s $\alpha_0(1+\beta I)$ [20] is a fit to
  one glass at 800 nm, which Hu et al. [15] do not confirm. If its second term takes
  energy from the field directly, $\alpha I\Delta\le P$ does not bound it and the energy
  account of section 4.7 needs a further term (Q12).
- **Leave the avalanche with solprop.** Then the threshold and the photoionisation gap
  live in two packages and can disagree.

### 12. Phases

**Phase 0, data,** which needs no decision of this OEP: the quantity of section 5, the
existing per-volume records moved to it, and the uncurated sources of section 5 curated,
with the YAG index ([#24](https://github.com/LupoLab/optmat/issues/24)). Verifies: the
register's own checks on each record. Register: one entry per source. Done on 2026-12-30:
the YAG index (TC-1211, TC-1212) and the sources of TC-1213 to TC-1229 (section 3). Left:
the quantity and the move, and the sources still marked † in section 14.

Each later phase adds its part of the manual page and a register entry for each formula
and each choice of parameter it makes.

1. **Rates in linear light.** `KeldyshRate`, `MultiphotonRate`, the protocol, closings,
   `calibrated`, the energies per event, `at_wavelength` for a rate; the direct
   integration as reference. Verifies: the formula checks of section 8, but for circular
   light.
2. **Heating and avalanche.** `heating_power`, `critical_energy`, the four classes, and
   `SolidIonisationModel` with `from_parameters` and `production_rates`. Verifies: the
   avalanche checks.
3. **Circular light.** The ratio, its convergence and its closings. Verifies: the checks
   on circular light of section 8.
4. **Parameter sets.** Silica, sapphire and YAG, with calibration, status and reasons;
   `solid_ionisation_sets`, `with_parameters`; the example; the handover to SEP 5.
   Defaults are decided here (Q1). Verifies: the checks on the sets of section 8.

Phases 1 and 2 give solprop what it needs to build against, with explicit parameters.

### 13. Open questions

- **Q1 — The default set of each material** (Phase 4): masses, gap, collision time and
  avalanche law. Left open on purpose, to be decided on a comparison of candidate sets
  with the selection data of section 5, in propagation where solprop can already run
  them. The held-out data have no part in it.
  Expected status: `provisional` at best for silica and sapphire. YAG has no default
  until Q11 is settled.
- **Q2 — The calibration rule** (before acceptance): are the intervals of section 4.4
  right, and what disqualifies a scaled default? Recommended: a spread of more than 3 or
  $|\delta| > 0.5$, on unrounded values, in the interval or in either shifted one, at the
  wavelength of the calibration. Of
  the pairs tried, silica at 9 eV with 0.4 or $0.5\,m_0$ and sapphire at 8.8 eV with
  $0.3\,m_0$ pass, and no YAG pair does. Passing is a condition for a default, not
  evidence for the gap and mass, since a pair can be chosen to pass. The alternative is
  to make the multiphoton law the default at 800 nm for every solid and offer the scaled
  rate by name. Also: is silica scaled to Temnov et al., the highest of the
  measurements, or to a central value of those in fused silica, about 2 lower?
- **Q3 — The energy charged per photoionisation** (before acceptance, with SEP 5).
  Recommended: $N\hbar\omega$ for the multiphoton law and the gap for the Keldysh rate,
  as SEP 5 proposes, with the kinetic and quiver energy at birth reported as omitted.
  For strong damping this undercharges, by 2.1 of 11.1 eV at 10 TW/cm² and 7.2 of 16.2
  eV at 50 TW/cm² in silica (section 4.7). For weak damping it is nearly right, since
  the current supplies the quiver energy and returns part of it as the pulse falls.
- **Q4 — Named comparison forms** (before Phase 1). The interference-resolved rate:
  recommended not at all, since the direct integration serves as the comparison. The form
  of Couairon et al. [24], which SEP 5 recommends as its first comparator: recommended,
  as a `form` of `KeldyshRate` with status `comparison`, since much published work uses it
  and no scale reproduces it.
- **Q5 — Elliptical light.** Refused here. The rate of [25] exists, and a direct
  integration for any ellipse is possible within the first-order theory of section 4.3.
  Both have isotropic bands, and in [25] these overstate the effect in diamond by ten.
  Deferred to a later OEP, with the measurement of [26] as a first test.
- **Q6 — Circular light by a ratio or directly** (Phase 3): the ratio introduces a second
  set of cusps. Direct integration of the first-order amplitude in circular light with
  the bands of section 4.3 would avoid it.
- **Q7 — The collision time away from 800 nm** (Phase 4). Values in silica filaments
  fall from 0.7 fs at 1.2 µm to 0.4 fs at 2.3 µm [19], by the pump; the probe was at 800
  nm. A constant is proposed, with a statement of the range it was measured over.
- **Q8 — The index in the multiphoton law** (Phase 1): the intensity of the measurement
  may be inside or outside the sample. Recommended: record it as "not stated" and widen
  the uncertainty factor by the Fresnel transmission to the power $N$. For `okhrimchuk_2009`
  the printed curve points to the energy inside (TC-1226); the other reading is a factor
  1.42 in $\beta_5$.
- **Q9 — The boundary with SEP 5** (before acceptance): both maintainers to agree that
  the avalanche laws live here, and SEP 5 to be revised to match.
- **Q10 — Uncurated citations** (Phase 0): is any source not in hand as the published
  version? Shcheblanov et al. [4] and Venkat and Otobe [25] were read as preprints,
  Keldysh [1] as a reprint, and Kozák et al. [26] not at all. The coefficients in Table I
  of Temnov et al. [7], on which $C$ rests, have been confirmed on the image of the
  published page (TC-1213).
- **Q11 — Mobile carriers in YAG** (before Phase 4, with SEP 5): is $\phi$ near zero at
  800 nm, as [22, 23] suggest, and does it approach 1 at longer wavelengths or higher
  intensity, where the photon order is higher? Until this is settled every YAG set is
  `untested` and there is no default, and any plasma it predicts at 800 nm is an upper
  bound.
- **Q12 — Avalanche assisted by the field** (Phase 2): add the second constant of [20]
  to `FittedAvalanche`? Recommended: no, for now. One of two bulk studies finds the
  dependence on intensity and the other does not, and its energy account is not written.

### 14. References

References marked † are not yet curated as source records. The others name their record.

1. L. V. Keldysh, "Ionization in the field of a strong electromagnetic wave," *Sov. Phys.
   JETP* **20**, 1307 (1965); read as reprinted in *Selected Papers of Leonid V Keldysh*,
   p. 56 (2023). doi:10.1142/9789811279461_0008 †
2. V. Gruzdev, "Fundamental mechanisms of laser damage of dielectric crystals by
   ultrashort pulse: ionization dynamics for the Keldysh model," *Opt. Eng.* **53**,
   122515 (2014). doi:10.1117/1.OE.53.12.122515 †
3. P. Balling and J. Schou, "Femtosecond-laser ablation dynamics of dielectrics: basics
   and applications for thin films," *Rep. Prog. Phys.* **76**, 036502 (2013).
   doi:10.1088/0034-4885/76/3/036502 †
4. N. S. Shcheblanov et al., "Nonlinear photoionization of transparent solids: a
   nonperturbative theory obeying selection rules," *Phys. Rev. A* **96**, 063410 (2017);
   read as a preprint. doi:10.1103/PhysRevA.96.063410 †
5. E. O. Kane, "Zener tunneling in semiconductors," *J. Phys. Chem. Solids* **12**, 181
   (1960). doi:10.1016/0022-3697(60)90035-4 †
6. J.-L. Déziel, L. J. Dubé and C. Varin, "Dynamical rate equation model for femtosecond
   laser-induced breakdown in dielectrics," *Phys. Rev. B* **104**, 045201 (2021).
   doi:10.1103/PhysRevB.104.045201 †
7. V. V. Temnov et al., "Multiphoton ionization in dielectrics: comparison of circular and
   linear polarization," *Phys. Rev. Lett.* **97**, 237403 (2006).
   doi:10.1103/PhysRevLett.97.237403; `temnov_2006`
8. A. G. Okhrimchuk et al., "Cascaded nonlinear absorption of femtosecond laser pulses in
   dielectrics," *Laser Phys.* **19**, 1415 (2009).
   doi:10.1134/S1054660X09070081; `okhrimchuk_2009`
9. T. Otobe et al., "Theory for electron excitation in dielectrics under an intense linear
   and circularly polarized laser fields," *J. Phys. Soc. Jpn.* **88**, 024706 (2019).
   doi:10.7566/JPSJ.88.024706 †
10. B. H. Christensen and P. Balling, "Modeling ultrashort-pulse laser ablation of
    dielectric materials," *Phys. Rev. B* **79**, 155424 (2009).
    doi:10.1103/PhysRevB.79.155424 †
11. B. Rethfeld, "Free-electron generation in laser-irradiated dielectrics," *Phys. Rev.
    B* **73**, 035101 (2006). doi:10.1103/PhysRevB.73.035101 †
12. A. Mouskeftaras et al., "Mechanisms of femtosecond laser ablation of dielectrics
    revealed by double pump–probe experiment," *Appl. Phys. A* **110**, 709 (2013).
    doi:10.1007/s00339-012-7217-7; `mouskeftaras_2012`
13. F. Quéré, S. Guizard and P. Martin, "Time-resolved study of laser-induced breakdown in
    dielectrics," *Europhys. Lett.* **56**, 138 (2001).
    doi:10.1209/epl/i2001-00499-9; `quere_2001`
14. S. Xu et al., "Femtosecond laser ablation of crystals SiO₂ and YAG," *Opt. Commun.*
    **274**, 163 (2007). doi:10.1016/j.optcom.2007.01.079; `xu_2007`
15. K. Hu et al., "Study on the polarization dependence of nonlinear absorption of
    ultrafast laser pulses in bulk fused silica," *Opt. Express* **30**, 8949 (2022).
    doi:10.1364/OE.449608; `hu_2022`
16. T. Tomiki et al., "Optical spectra of Y₃Al₅O₁₂ (YAG) single crystals in the vacuum
    ultraviolet region," *J. Phys. Soc. Jpn.* **58**, 1801 (1989).
    doi:10.1143/JPSJ.58.1801; `tomiki_1989`
17. Q. Sun et al., "Measurement of the collision time of dense electronic plasma induced
    by a femtosecond laser in fused silica," *Opt. Lett.* **30**, 320 (2005).
    doi:10.1364/OL.30.000320; `sun_2005`
18. V. E. Gruzdev, "Photoionization rate in wide band-gap crystals," *Phys. Rev. B*
    **75**, 205106 (2007). doi:10.1103/PhysRevB.75.205106 †
19. G. C. Nagar, D. Dempsey and B. Shim, "Wavelength scaling of electron collision time
    in plasma for strong field laser-matter interactions in solids," *Commun. Phys.*
    **4** (2021). doi:10.1038/s42005-021-00600-9; `nagar_2021`
20. P. P. Rajeev, M. Gertsvolf, P. B. Corkum and D. M. Rayner, "Field dependent avalanche
    ionization rates in dielectrics," *Phys. Rev. Lett.* **102**, 083001 (2009).
    doi:10.1103/PhysRevLett.102.083001 †
21. A. Mouskeftaras, A. Bildé, S. Klimentov and S. Guizard, "Pulse duration dependence of
    photoinduced carrier density in ultrashort laser-excited wide-bandgap solids," *Opt.
    Express* **33**, 12901 (2025). doi:10.1364/OE.539349 †
22. E. V. Zavedeev, V. V. Kononenko and V. I. Konov, "Trapped electronic states in YAG
    crystal excited by femtosecond radiation," *Appl. Phys. A* **123** (2017).
    doi:10.1007/s00339-017-1114-z †
23. V. V. Kononenko, E. V. Zavedeev, A. G. Okhrimchuk and V. I. Konov, "Excitation of an
    electronic subsystem of YAG crystal with femtosecond laser pulses," *Laser Phys.
    Lett.* **14**, 066002 (2017). doi:10.1088/1612-202X/aa6dd3 †
24. A. Couairon et al., "Filamentation and damage in fused silica induced by tightly
    focused femtosecond laser pulses," *Phys. Rev. B* **71**, 125435 (2005).
    doi:10.1103/PhysRevB.71.125435; `couairon_2005`
25. P. Venkat and T. Otobe, "Electron excitation rate in dielectrics under an intense
    elliptically polarized laser field," *J. Phys. Soc. Jpn.* **91**, 044401 (2022); read
    as a preprint. doi:10.7566/JPSJ.91.044401 †
26. M. Kozák et al., "Anisotropy and polarization dependence of multiphoton charge
    carrier generation rate in diamond," *Phys. Rev. B* **99**, 104305 (2019); not read,
    cited as reported in [25]. doi:10.1103/PhysRevB.99.104305 †
27. A. Bogatskaya et al., "An experimental study of multiphoton ionization in fused
    silica at IR and visible wavelengths," *Photonics* **10**, 515 (2023).
    doi:10.3390/photonics10050515 †
28. P. A. Danilov et al., "Truth in nonlinearity: measurement of n2 and multiphoton
    absorption coefficients in fused silica from 420 to 1600 nm," *Dokl. Phys.* **71**, 45
    (2026). doi:10.1134/S1028335825600890 †

## Part II — Implementation record

*Empty until a phase is merged.*

## Part III — History

- 2026-12-28: Drafted.
- 2026-12-28: First AI reviews (Opus 5.6, Fable 5.2). Both reproduced the rate formula,
  its prefactor and the tables. Changed after them: a wrong factor in section 4.1; the
  calibration interval, stated as optmat's choice, with a test on the slope; the
  equations of the circular ratio; where the energy of an impact goes; the evidence on
  avalanche in silica and on mobile carriers in YAG; the spread of the measured rates;
  the interface, mapped to SEP 5's fields; and validation that could have passed with
  wrong code.
- 2026-12-28: Second AI reviews (Opus 5.6, Fable 5.2, both without sight of the first).
  Both reproduced the formulas and tables again. Changed after them: the YAG interval,
  which was in another intensity convention than its coefficient, and with it the
  finding that no YAG pair passes; the calibration rule, which must now hold with the
  interval shifted; the quiver energy, and what a plasma current pays of it; quartz
  distinguished from fused silica; independent anchors for the reference integration and
  the circular ratio; and status after an override, as OEP 1 has it.
- 2026-12-28: Third AI reviews (Opus 5.6, Fable 5.2, again without sight of the earlier
  ones). No error found in the equations or tables. Changed after them: the published
  rate for elliptical light, wrongly said not to exist; the caution about transfer in
  wavelength; what SEP 5's mid-infrared cases get; how SEP 5's simple law relates to the
  one here; which validators each package can run; the mobile yield, applied in one
  place; the qualified range; and wording closer to the sources.
- 2026-12-28: Fourth AI reviews (Opus 5.6, Fable 5.2, without sight of the earlier ones).
  No error found in the equations or tables. One found the proposal ready to open, the
  other ready but for one point: comparisons whose outcome was already in the text were
  presented as tests of the silica set. They are now context. Also changed: the
  mid-infrared column of section 4.3 and the qualified range as a reduced field;
  transfer in wavelength, untested and not refuted; the band of a set; and which rate
  each equation of section 4.7 means.
- 2026-12-28: Tracking issue [#93](https://github.com/LupoLab/optmat/issues/93).
- 2026-12-29: Reviewed by GPT-6 (AI). Its calculations were reproduced and its four
  findings accepted. Changed after it: a set holds at its calibration wavelength only, in
  place of 780 to 820 nm, and a transfer repeats the check; a multiphoton rate whose
  photons do not reach the gap is refused; the reference mass of a measured coefficient
  is kept and converted once; the energy of an impact is charged at $\varepsilon_c$ only
  in the dynamical law; and the data that select a set are separated from those that test
  it, with a criterion for passing.
- 2026-12-29: Scoped re-review by GPT-6 (AI). It found the first three findings resolved.
  Changed after it: the transmission curves at 810 nm are a held-out test only if the
  decision is the same with the rate at 800 nm and with its transfer to 810 nm; a rounded
  ratio; the reason for a missing reference mass; and removal in the energy test.
- 2026-12-29: Section 4.4 says why the coefficients of Danilov et al. [28], which became
  available after the reviews, are not used.
- 2026-12-31: Brought up to date with the records merged on 2026-12-30 (TC-1211 to
  TC-1229). Nine references are now curated. Changed with them: two more records join the
  move to the new quantity; YAG's gap is stated as not measured; trapping times are filled
  in; the possible readings of the intensity in Temnov et al. and Okhrimchuk et al.; and
  Hu et al.'s 1.6 ps curve is a diagnostic until its intensity scale is settled. No equation
  and no value in the tables of section 4 changed.
