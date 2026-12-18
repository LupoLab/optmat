# OEP 10 — The complex index above the first resonance in the registry, and thin films

| | |
|---|---|
| **OEP** | 10 |
| **Title** | The complex index above the first resonance in the registry, and thin films |
| **Author** | John Travers |
| **Drafting agent** | Fable 5.2 |
| **Status** | Draft |
| **Review status** | Not reviewed |
| **Reviewers** | — |
| **Type** | Feature |
| **Created** | 2026-12-18 |
| **Resolution** | — |
| **Requires** | — |
| **Supersedes** | — |
| **Superseded-by** | — |
| **Implementation** | — |
| **Manual pages** | — |

## Part I — Proposal

### 1. Abstract

optmat already builds the complex refractive index of helium, neon, argon, krypton and
xenon above the first resonance line, up to 30 keV, out of measured oscillator-strength
distributions ({doc}`../euv`). The construction sits outside the model registry: it has no identity,
no qualified intervals and no stated uncertainty, and nothing tells a caller that
between the first resonance line and the ionisation threshold it is not an absorption
model. optmat has no thin-film optics at all: it cannot give the transmission of a
metal filter with its oxide or the reflectance of a mirror at grazing incidence, and of
the usual filter materials it holds optical constants in the extreme ultraviolet for
aluminium only. This OEP proposes two things for a code that propagates high harmonics
and for the design of harmonic sources.

1. **Part A, the gases.** The oscillator-strength models become entries of the gas
   registry, `euv/<gas>`, with:
   - the registry's interface, identity and digest;
   - qualified intervals, and a machine-readable record of the resonance lines, the
     thresholds and the intervals in which the entry is not a model of the absorption
     or holds only a mean over unresolved resonances;
   - an uncertainty of the real and imaginary parts of the polarizability, derived from
     the stated accuracy of each ingredient with the static polarizability as one more
     datum, and returned with its components.
2. **Part B, the films.** `optmat.solid` gains the optics of a plane stack of films
   with sharp interfaces (complex amplitude reflection and transmission at any angle,
   both polarisations, with surface layers as stated parameters), its first-order
   sensitivities and the uncertainty they give, a `reflectance` quantity, and curated
   optical constants for the filter materials, each with the range in which it holds.
   Interface roughness waits for its primary sources (section 4.6).

The two parts share no code, no data and no phase. They are in one document because
the request that prompted them names them together; they are reviewed, accepted and
phased independently (section 12).

Success is judged by:

- the numbers of the existing construction unchanged, except for two corrections of
  defects of the released model that this OEP must not carry into the registry
  (section 4.4);
- a stated uncertainty that is tested against every independent held-out comparison
  (ab initio helium, the higher Cauchy moments), an interval in which a comparison
  fails staying `provisional` with the failure as its reason;
- the stack optics reproducing analytic limits and Henke et al.'s grazing-incidence
  reflectivities [1] to a tolerance that is computed, not assumed;
- each filter material stating where its index comes from and where it fails.

### 2. Motivation and scope

**The use case.** solprop's proposal for high-harmonic generation (SEP 61, tracked in
[solprop#1032](https://github.com/LupoLab/solprop/issues/1032)) propagates the harmonic
band through the generating gas with optmat's complex index, then to a detector plane
through a metal filter and off a grazing-incidence mirror. It asks optmat for two
things.

- *For the gases:* the complex index of the rare gases as an entry of the registry, as
  a refractivity per atom on about $10^4$ frequencies, with its uncertainty, the
  positions of the first resonance and the threshold, and the intervals in which it is
  not a model, all in the interface and not in prose.
- *For the films:* the optical constants of the usual filter materials (aluminium with
  its oxide, zirconium, tin, indium, titanium, silicon, silicon nitride, beryllium,
  carbon and polymers), the transmission of a film with surface layers, and the
  reflectance of a mirror at grazing incidence.

It also makes optmat's uncertainty for each refractivity, cross-section and filter a
condition of a qualified result, and carries it as an entry of its own error budget.
Its first phase starts on the released index and is not Final until part A is
released; its second phase uses part B. The same data serve its design tools
(absorption length, phase matching, filter choice), which a laboratory uses without
running a propagation.

**What the request gets, and what it does not.**
- The uncertainty of a refractivity and of a cross-section: delivered, as a function of
  frequency with its components (section 4.3).
- The uncertainty of a filter: delivered as a combination wherever every input has a
  stated uncertainty, and otherwise as the quantified components with the list of the
  inputs that have none (section 4.7). Two inputs are the caller's and not optmat's:
  the thickness of the foil and the thickness of its surface layers. The index of
  amorphous alumina has no stated uncertainty in its one source, so an aluminium
  filter with an oxide has an unquantified component until a second source is held.
  This is a departure from the request as written, and it is the honest one.
- The oxide of an aluminium foil has no default (Q7): a consumer's call that leaves the
  oxide out is refused, so a wrapper in solprop makes it a required argument.
- The reflectance of a capillary wall is not in the request and is not designed for
  here; a wall is a mirror, and the same stack applies to it.
- Interface roughness is not delivered by phases 3 and 4 (section 4.6).

**Why it cannot be done with what is released.** Two examples, computed for this
proposal on optmat's main branch at commit `19aadc4` (release 0.10.0 and the merge
that followed it):

- With an 800 nm driver in argon the ninth harmonic (13.95 eV) lies between argon's
  first resonance line (11.62 eV) and its threshold (15.76 eV). `euv_model("Ar")`
  returns a finite real index and zero absorption there, and nothing in the result says
  that the zero means "lines without widths", not "transparent". solprop refuses a
  harmonic band that reaches below the threshold of the generating gas, so this case
  reaches it through a buffer gas and through the design tools.
- A free-standing 200 nm aluminium foil, from the released `table/Al`: the
  exponential law $T = e^{-4\pi k d/\lambda}$ overstates the transmission by a factor
  1.6 at 16 eV, 1.09 at 20 eV and 1.01 at 30 eV, because near its plasma edge
  aluminium reflects 23 % at one surface at 16 eV. Every published harmonic flux
  measured behind an aluminium filter depends on this number and on the oxide.

**Two defects of the released model**
([#62](https://github.com/LupoLab/optmat/issues/62)), which a registry entry with
qualified intervals must not inherit (section 4.4):

- neon's absorption is exactly zero from its ionisation energy, 21.5645 eV, to the
  first tabulated point of its continuum at 21.6 eV;
- helium's absorption has a dip 3.9 eV wide and about 60 % deep at 60 eV, where a measured
  point on a narrow window resonance is interpolated to its neighbours.

**In scope.**
- He, Ne, Ar, Kr, Xe above the first resonance: registry entries, the structure record,
  the uncertainty.
- Plane, isotropic, homogeneous layers with sharp interfaces: amplitudes and powers at
  oblique incidence, s and p, with their sensitivities.
- Optical constants in the harmonic band (about 10 eV to 1 keV) of aluminium, amorphous
  alumina, zirconium, tin, indium, titanium, silicon, silicon nitride, beryllium,
  carbon and the polymer supports.
- The mirror materials already held, in the ranges their models already cover: gold to
  350 eV, silver to 300 eV, copper to 400 eV, silica to 50 eV and silicon to 40 eV.
  No phase extends those models. Above them a mirror is computed from a
  scattering-factor index with the status section 4.7 gives it; for silica that needs
  the silicon file of Q10.
- A `reflectance` quantity and a film `transmittance` quantity in the vocabulary.

**Out of scope.**
- The molecules in the extreme ultraviolet
  ([#17](https://github.com/LupoLab/optmat/issues/17)) and ions. The structure record
  is keyed by species so that either can be added by a later proposal; the proposal
  for ions ([#57](https://github.com/LupoLab/optmat/issues/57)) would use the same
  record for the lines of an ion.
- Line shapes between the first line and the threshold: natural, Doppler and pressure
  widths, and the absorption of dimers. The interval is declared, not modelled
  (section 4.4).
- The density dependence of the index beyond Lorentz–Lorenz. The refractivity virial
  term that the registry applies to its other models is curated at optical wavelengths
  and is not applied to these entries (section 6).
- Interface roughness in phases 3 and 4; multilayer mirror design and optimisation,
  gratings, detector response, the diffuse scattering of a rough surface, anisotropic
  or magnetic films, incoherent thick substrates, heating and damage of a filter.
- Fitting a laboratory's own filter from its measured transmission.
- The propagation to the detector plane and the error budget: those are solprop's.

### 3. Context

**What optmat does today, for the gases.**
- {doc}`../euv` and `optmat.gas.euv`: `OscillatorDistribution` (lines and a continuum
  density, with the sum rules and the complex polarizability by a principal-value
  quadrature), `constrained` (scales a region of the continuum to a target moment,
  TC-736) and `euv_model(gas)`, which returns a `ComplexModel` named `euv/<gas>` built
  from the gas's configuration file under `data/gas/euv`. `ComplexModel` gives
  `polarizability_au` and `refractive_index(wavelength, state)`.
- It is not a `optmat.gas.models.base.Model`: no `identity`, `intervals`, `status`, no
  frequency derivative, no warning. It is not in `optmat.gas.models.registry` and not
  in the declared public surface ({doc}`../propagation`).
- The registry's models ({doc}`../gas_models`) carry disjoint qualified intervals, a
  status, a digest and, for the fitted models, a covariance-based uncertainty
  (`polarizability_sigma_au`). The default models stop just short of the first line.
  Energies in eV:

  | Gas | `fit/<gas>` qualified down to | First strong line | First ionisation energy, curated | Upper valence limit, $^2P_{1/2}$ | First energy of the model's continuum | First measured point |
  |---|---|---|---|---|---|---|
  | He | 60.0 nm | 21.218 (58.43 nm) | 24.5874 | — | 24.587 | 24.587 |
  | Ne | 76.0 nm | 16.671 (74.37 nm) | 21.5645 | 21.6613 | 21.6 | 21.6 |
  | Ar | 107.5 nm | 11.624 (106.66 nm) | 15.7596 | 15.9371 | 15.760 | 16.0 |
  | Kr | 125.0 nm | 10.033 (123.58 nm) | 13.9996 | 14.6654 | 14.000 | 14.7 |
  | Xe | 148.0 nm | 8.437 (146.95 nm) | 12.1298 | 13.4363 | 12.130 | 13.5 |

  Helium also lists the intercombination line at 20.964 eV (59.14 nm), with a
  strength of $2.8\times10^{-8}$. The ionisation energies and the fine-structure
  splittings of the ions are the curated NIST values [10]. The model takes its
  threshold from the first energy of its continuum data, not from them: for neon the
  two differ by 35 meV, for the other gases by 0.4 meV or less.
- In neon, argon, krypton and xenon the last discrete "line" is a pseudo-line that
  stands for every unlisted Rydberg member of both series: 16 %, 16 %, 15 % and 14 % of
  the discrete strength in one pole, placed 15 to 60 meV below the first threshold. Helium's
  series is continued by a scaling law from its last listed member ($n = 10$) to
  $n = 60$.
- The hyperpolarizability `support` record of OEP 5 (TC-870) is the precedent for a
  public record of resonance limits and ionisation energies with their datasets and a
  digest.

**For the solids.**
- {doc}`../solid` and {doc}`../metals`: the convention $n + ik$, $k \ge 0$; table models
  `table/<material>` built from curated segments; a scattering-factor segment
  (`henke = "<element>"` with a curated `atom_density`) that no table uses, because the
  measured tables already reach 0.8 to 4 nm and the sources of the noble metals print
  no density (TC-645). The same entry records that for aluminium the segment gives $k$
  27 to 48 % low between 25 and 72 eV and 4 to 25 % high at the L edge.
- Held in the harmonic band: `table/Al` (0.79 nm to 200 µm), `fit/SiO2` (down to
  24.8 nm), `fit/Si` (down to 31 nm), `table/Au` (down to 3.54 nm), `table/Ag` (down to
  4.13 nm), `table/Cu` (down to 3.1 nm), and the datasets of evaporated amorphous
  alumina from 6 eV to 1.6 keV [11] (curated, `form = "film"`, used by no model).
- Scattering-factor files are held for Ag, Al, Ar, Au, C, Cu, F, H, He, Kr, N, Ne, O, S
  and Xe. They are the tables as updated by the service that distributes them, which
  differ from the 1993 print near some absorption edges (TC-88).
- Nothing computes a reflectance or a film transmittance. The vocabulary has
  `internal_transmittance` (bulk, per path length) and no `reflectance`.

**Register entries that bear on it.**
- TC-99 (open): the approximations of the distributions (the flat fill of the
  autoionising region, the pseudo-line, the sums, no line widths).
- TC-126 (open): neon; the sensitivity to the pseudo-line and to the line grades is not
  quantified.
- TC-7 (open): the limits of the NIST accuracy grades are written from memory of the
  database's documentation.
- TC-88 (open): the scattering factors' sign convention and range of validity.
- TC-385 (open, a vocabulary decision): Henke et al.'s mirror reflectivities for
  alumina and silica are held as printed values because there is no `reflectance`
  quantity. The entry reproduced 50 of the 350 values of each table by hand, with the
  authors' small-angle equations and the scattering factors printed in their Table I,
  to 0.3 % (1.1 % at the carbon K line for 125 to 400 mrad).
- TC-16: Liu's ab initio helium polarizability; its real parts above threshold are
  negative and could not be curated as `polarizability`; it states no uncertainty.
- TC-68, TC-112, TC-710, TC-85: the photoabsorption records the distributions use.
- TC-645, TC-646: the scattering-factor segment and the spread of $k$ between sources
  in the vacuum ultraviolet (20 to 50 % for the noble metals).

**Issues.**
- solprop [#1032](https://github.com/LupoLab/solprop/issues/1032): the consumer.
- solprop [#1010](https://github.com/LupoLab/solprop/issues/1010) asks for a query of a
  model's qualified range and dropped absorption that has no side effects, because a
  warning is not a reliable route. The structure record of section 6 answers it for
  these entries.
- optmat [#62](https://github.com/LupoLab/optmat/issues/62): the two defects of the
  released index.
- optmat [#17](https://github.com/LupoLab/optmat/issues/17) (molecules in the EUV) and
  [#57](https://github.com/LupoLab/optmat/issues/57) (ions): adjacent, not included.
- optmat [#32](https://github.com/LupoLab/optmat/issues/32) and
  [#50](https://github.com/LupoLab/optmat/issues/50): the wording of warnings and
  status reasons that reach solprop's users. New warnings follow their outcome.
- optmat [#31](https://github.com/LupoLab/optmat/issues/31): the papers wanted.
  Section 5's requests are added to it and to {doc}`../wanted` when this OEP is
  accepted.

**Prior OEPs.** OEP 1 (identity, digests, the declared surface) and OEP 5 (the support
record) are the patterns followed. Neither is required to be changed.

### 4. Theory

SI throughout, with the manual's conventions ({doc}`../conventions`). Fields vary as
$e^{-i\omega t}$, so an absorbing medium has $\operatorname{Im} n > 0$ and
$\operatorname{Im}\alpha > 0$. Wavelengths are vacuum wavelengths. Atomic units are
used where the formulas are shortest and are marked.

#### 4.1 The quantities

The per-particle polarizability $\alpha(\omega)$ (C m²/V) gives the index at number
density $N$ through the Lorentz–Lorenz relation of {doc}`../conventions`. In the
harmonic band $N\lvert\alpha\rvert/\varepsilon_0$ is of order $10^{-3}$ per bar or less,
so to first order

$$
n - 1 = \frac{N\alpha}{2\varepsilon_0}, \qquad
\sigma(\omega) = \frac{\omega}{\varepsilon_0 c}\operatorname{Im}\alpha(\omega),
$$

with $\sigma$ the absorption cross-section. solprop's harmonic band uses
$\alpha/2\varepsilon_0$ per species.

Atomic scattering factors $f_1 - i f_2$ in this time convention (Henke et al. write
$f_1 + i f_2$ in the opposite one [1], TC-88) are the same quantity:

$$
\alpha(\omega) = -\frac{e^2}{m_e\omega^2}\,(f_1 - i f_2), \qquad
n = 1 - \frac{r_e\lambda^2}{2\pi}\sum_q N_q\,(f_{1q} - i f_{2q}),
$$

the second for a mixture or a solid of atoms $q$ at number densities $N_q$, with $r_e$
the classical electron radius. $f_1 \to Z$ far above every edge.

#### 4.2 The construction

{doc}`../euv` gives it in full. In atomic units, with lines of energy $\omega_k$ and
strength $f_k$ and a continuum density $df/dE$ above the threshold $E_t$,

$$
\alpha(\omega) = \sum_k \frac{f_k}{\omega_k^2 - \omega^2}
 + \mathrm{P}\!\!\int_{E_t}^{\infty}\frac{df/dE}{E^2 - \omega^2}\,dE
 + \frac{i\pi}{2\omega}\,\frac{df}{dE}(\omega),
$$

and the moments $S(k) = \sum_k f_k\omega_k^k + \int E^k (df/dE)\,dE$ satisfy $S(0) = Z$
and $S(-2) = \alpha(0)$. The continuum is measured from the threshold to between 120 and
500 eV (depending on the gas), taken from $f_2$ above that, and continued as $E^{-3.5}$
beyond 30 keV. The whole measured part is scaled by one factor $c$ so that $S(-2)$
equals a reference static polarizability $\alpha_0$ [7, 8, 9, 20]; the released factors
are 1.012 (He), 1.054 (Ne), 0.981 (Ar), 0.994 (Kr) and 1.0005 (Xe).

The model returns the refractive polarizability, $\alpha + \chi_0$, with the magnetic
susceptibility $\chi_0$ of {doc}`../conventions` for helium, neon and argon; krypton
and xenon carry none, as in their fitted models. $\chi_0$ is real and constant, about
$2\times10^{-5}$ of the static value, and is subtracted wherever $\alpha$ is compared
with a sum rule or a scattering factor.

Two properties matter below.

- $\operatorname{Im}\alpha$ is local: at $\omega$ it is the density at $\omega$ and
  nothing else.
- $\operatorname{Re}\alpha$ is not: it is a weighted integral of the whole
  distribution, and above the threshold it changes sign. For argon it is
  $+5.3$ a.u. at 18 eV, $+1.4$ at 20 eV, $-5.2$ at 25 eV and $-8.3$ at 30 eV, against
  a static value of 11.08 a.u. A relative uncertainty of $\operatorname{Re}\alpha$ is
  therefore meaningless near the crossing; the uncertainty is stated in absolute
  terms.

#### 4.3 The uncertainty of the complex polarizability

**Why the single factor cannot carry it.** Meeting $S(-2) = \alpha_0$ with one factor
on the whole measured continuum is an estimator,
$\alpha_c(\omega) = \alpha(\omega; p) + K_c(\omega)\,[\alpha_0 - S(-2)(p)]$ with
$K_c = (\partial\alpha/\partial c)/(\partial S(-2)/\partial c)$ and $p$ the ingredients
as measured. Its response to an error of an ingredient is not a description of what is
known, in two ways (argon, computed):

- a common scale error of the measured continuum is the factor itself and cancels
  identically: the continuum times 1.05, constrained again, gives the factor 1/1.05 and
  no change of $\alpha$ at any frequency;
- every other error is exported to the whole measured continuum. Line strengths
  raised by 10 % lower $\operatorname{Im}\alpha$ by 4.7 % at every energy from the
  threshold to 501 eV, and move $\operatorname{Re}\alpha$ by $-1.02$, $-0.53$, $+0.03$
  and $+0.26$ a.u. at 18, 20, 25 and 30 eV. The fill of the autoionising region taken
  between nothing and twice its present value moves the factor from 1.007 to 0.956
  (Ar), 1.097 to 0.910 (Kr) and 1.296 to 0.815 (Xe): for xenon a standard uncertainty
  of 14 % in the absorption at every energy up to 398 eV, from an assumption about
  1.4 eV next to the threshold.

An uncertainty built on the single factor would therefore be zero for the measured
accuracy of the continuum and far too large for everything else. The proposal keeps
the factor as the released central value and takes the uncertainty from the estimator
below.

**The error model.** The distribution depends on ingredients $p_j$ with prior standard
uncertainties $u_j$ from their sources. A stated accuracy becomes a standard
uncertainty by the rule the datasets already apply (`Dataset.standard_uncertainty`): a
stated level is converted; a level that is not stated is read as one standard
deviation; a bound is read as a uniform distribution. A choice with no source is
labelled as a choice.

| Ingredient | What varies | Where its uncertainty comes from |
|---|---|---|
| the measured continuum | its relative error $\varepsilon(E)$, a function of energy and not one number | the source's stated accuracy at $E$ (1 to 2 % for helium, by row; 5 % for argon, krypton and xenon); correlated between two energies as $\exp(-\lvert\ln(E/E')\rvert/\ell)$ |
| neon's continuum | the same | the source states none: the 5 % of the same method by the same authors, labelled (Q16) |
| the normalisation shared by lines and continuum (Ar, Kr, Xe) | the lines and the continuum are normalised to the same absolute data at one energy (21.218 eV for argon and krypton, 16.848 eV for xenon) [2] | no number of its own: every line strength carries $\varepsilon$ at that energy |
| line strengths | each $f_k$ | the printed uncertainty; for a compiled line the limit of its grade, read as a standard uncertainty (the grade table is to be confirmed, TC-7) |
| the discrete total | the pseudo-line is the total less the listed lines | the total's printed uncertainty |
| helium's continued series | one scale on the members $n = 11$ to 60 | a labelled choice, 10 % |
| the position of the pseudo-line | anywhere from the last listed line to the first threshold | uniform over that interval; not linearised (below) |
| line positions | each $\omega_k$ | the curated level's uncertainty, or the printed resolution (1 meV for the Chan et al. tables); they matter only in the `lines` class of section 4.4 |
| the fill of the autoionising region | the mean density from the first threshold to the first measured point | a measured mean if one is curated; otherwise uniform between nothing and twice the present fill, labelled (Q4) |
| the scattering-factor part and the tail | one scale above the last measured energy | its difference from the measured data at the join |
| the reference $\alpha_0$ | the datum | its source's uncertainty |

The correlation length $\ell$ of the continuum's error is the one free choice with a
visible effect, and no source states it. $\ell \to \infty$ is a pure scale error;
$\ell \to 0$ is independent points, whose effect on the real part averages away.
*Proposed:* $\ell = 1$ (a factor $e$ in photon energy), with the result for $\ell =
0.3$ and 3 printed beside it (Q3).

**The static polarizability as a datum.** Write $a_j(\omega) =
\partial\alpha/\partial p_j$, $g_j = \partial S(-2)/\partial p_j$, $\Sigma$ for the
prior covariance of the ingredients, and $V = g^{\mathsf T}\Sigma g + u^2(\alpha_0)$
for the prior variance of $\alpha_0 - S(-2)$. Among the estimators $\alpha(\omega;p) +
K\,[\alpha_0 - S(-2)(p)]$ the error is $\sum_j (a_j - K g_j)\,\delta p_j +
K\,\delta\alpha_0$, of variance $a^{\mathsf T}\Sigma a - 2K\,a^{\mathsf T}\Sigma g +
K^2 V$, which is least for

$$
K(\omega) = \frac{a(\omega)^{\mathsf T}\Sigma\,g}{V}, \qquad
D_j(\omega) = a_j(\omega) - K(\omega)\,g_j, \qquad D_{\alpha_0}(\omega) = K(\omega),
$$

(the real and imaginary parts each with their own $K$), giving

$$
u_D^2 = \sum_j u_j^2 D_j^2 + u^2(\alpha_0)\,K^2
 = a^{\mathsf T}\Sigma a - \frac{(a^{\mathsf T}\Sigma g)^2}{V}.
$$

The sum runs over independent ingredients; the continuum's correlated error is first
expanded in independent modes. This is the weighted adjustment of the ingredients to
one more measurement. It never exceeds the prior uncertainty, it tends to the source's
own accuracy where $S(-2)$ has no leverage, and an ingredient that is poorly known
(the fill) weakens the datum instead of being exported through it. The single factor
is the special case in which a common scale is the only uncertain ingredient.

Each unconstrained derivative is the polarizability of a perturbation of the
distribution and is evaluated by the same quadrature:

$$
\frac{\partial\alpha}{\partial f_k} = \frac{1}{\omega_k^2-\omega^2}, \qquad
\frac{\partial\alpha}{\partial\omega_k} = -\frac{2 f_k\omega_k}{(\omega_k^2-\omega^2)^2},
\qquad
\frac{\partial\alpha}{\partial\varepsilon_r} =
 \mathrm{P}\!\!\int\frac{h_r(E)\,df/dE}{E^2-\omega^2}\,dE
 + \frac{i\pi}{2\omega}\,h_r(\omega)\,\frac{df}{dE}(\omega)
$$

for a line strength, a line position and the value $\varepsilon_r$ of the continuum's
relative error at a node, $h_r$ being the interpolation function of that node.

**The central value.** The released value $\alpha_c$ differs from the least-variance
estimate by $b(\omega) = [K_c(\omega) - K(\omega)]\,[\alpha_0 - S(-2)(p)]$, a known
number. The entry keeps the released value, because the difference is inside the
uncertainty and the best estimate would make the central values depend on $\ell$
(Q14), and the difference is counted:

$$
u^2(\operatorname{Re}\alpha) = u_D^2(\operatorname{Re}) + u_\mathrm{pos}^2 +
(\operatorname{Re} b)^2,
$$

and the same for the imaginary part. $u_\mathrm{pos}$ is the pseudo-line's position:
its effect is one-sided and not linear (the pseudo-line sits near the top of its
interval), so it is the larger of the two excursions of $\alpha$ as the position runs
to the ends of the interval, divided by $\sqrt3$, evaluated directly. Its effect on
$S(-2)$, 0.25 % for argon, is small enough to stay linear and is kept in $V$. The
covariance between the two
parts, and between two frequencies, is the same sum with the two sets of
sensitivities. The components $u_j D_j(\omega)$, $b$ and $u_\mathrm{pos}$ are returned,
not only the sums: a consumer that integrates along a gas column or solves for a
phase-matching pressure needs the correlation between harmonics.

**Sizes.** Computed for this proposal with the ingredients of the table as they are
curated today, the grade limits of TC-7, $\ell = 1$, and helium's correction of
section 4.4 (neon's changes nothing at this precision). They are an illustration of
the method, to be replaced by phase 2's curated inputs. The lowest energy of each row
is chosen outside the `averaged` gaps of section 4.4 that are listed today.

| Gas | Energies, eV | $u(\operatorname{Im}\alpha)/\operatorname{Im}\alpha$ | $u(\operatorname{Re}\alpha)$, a.u. | $\operatorname{Re}\alpha$, a.u. |
|---|---|---|---|---|
| He | 30, 50, 100 | 0.4 %, 0.9 %, 1.8 % | 0.008, 0.003, 0.001 | $-0.77$, $-0.56$, $-0.17$ |
| Ne | 25, 50, 100 | 2.8 %, 3.0 %, 4.8 % | 0.12, 0.049, 0.013 | $+1.91$, $-0.51$, $-0.45$ |
| Ar | 20, 50, 100 | 2.0 %, 4.4 %, 5.0 % | 0.47, 0.030, 0.007 | $+1.35$, $-2.26$, $-0.47$ |
| Kr | 20, 50, 100 | 3.4 %, 4.6 %, 4.8 % | 0.56, 0.049, 0.014 | $-6.10$, $-2.73$, $-0.30$ |
| Xe | 17, 50, 100 | 4.4 %, 4.9 %, 4.9 % | 1.0, 0.052, 0.043 | $-14.7$, $-1.68$, $-0.46$ |

- The absorption is known best near the threshold, where $S(-2)$ has leverage, and no
  better than its source far from it.
- With $\ell$ between 0.3 and 3 the argon figures at 20 eV run from 2.6 to 1.7 % and
  from 0.62 to 0.38 a.u., and helium's at 50 eV from 1.3 to 0.7 %. As a pure scale
  error ($\ell \to \infty$) the absorption would be stated to 0.2 to 0.6 % (He), 1.2 %
  (Ne), 1.6 % (Ar), 3.1 % (Kr) and 4.4 % (Xe) at every energy.
- The fill contributes 0.3 % (Ar), 0.6 % (Kr) and 0.4 % (Xe) to the absorption at
  100 eV, and what it does contribute it contributes where it is: just above the
  valence limits the real part is uncertain by 1.3 a.u. at 17.0 eV in argon
  ($\operatorname{Re}\alpha = 7.6$), 2.7 at 15.7 eV in krypton (5.3), 4.0 at 14.5 eV in
  xenon ($-4.9$) and 0.30 at 22.7 eV in neon (2.5), from the fill, the pseudo-line and
  the continuum next to them.
- The difference $b$ of the central value is at most 2.2 % of the absorption (neon at
  100 eV), 1.4 % for argon, 0.5 % for krypton, 0.2 % for helium and 0.04 % for xenon,
  and at most 0.20 a.u. in the real part (krypton at 15.7 eV).
- The measured distributions agree with $\alpha_0$ before any adjustment: $[\alpha_0 -
  S(-2)]/\sqrt V$ is $+0.6$ (He), $+1.2$ (Ne), $-0.4$ (Ar), $-0.1$ (Kr) and $0.0$
  (Xe).

**Statement per interval.** The uncertainty is a function of frequency, and each
qualified interval also carries a summary: the ingredients that contribute there with
their $u_j$ and sources, the value of $\ell$, and the largest
$u(\operatorname{Re}\alpha)$ and $u(\operatorname{Im}\alpha)/\operatorname{Im}\alpha$ in
the interval.

**What it does not cover.** Structure narrower than the resolution of the continuum
data, and anything that depends on the density or the spectrum of the light. Those are
declared by intervals (next section), not by a number. The linearisation is tested
against an ensemble (section 8); that tests the arithmetic, not the error model, which
is tested by the held-out comparisons and shown by the dependence on $\ell$.

#### 4.4 The classes of interval

Between the first line and the threshold the distribution is a set of delta functions.
$\operatorname{Im}\alpha$ is zero between them and $\operatorname{Re}\alpha$ diverges at
each. A real gas absorbs in lines whose widths are set by the natural lifetime, the
Doppler effect and collisions. A propagation grid does not resolve them, and the loss
of a frequency bin averaged over such lines is not linear in the column density: it
saturates. A cross-section on the grid therefore cannot represent it, whatever widths
are assumed. What the atom does give is the list $(\omega_k, f_k)$ and, between the
lines, the real part.

Every frequency from the lowest line to the last measured energy is in exactly one of
four classes, and the interface states which. The boundaries are the curated
thresholds [10], not the first energy of the continuum data.

- **Qualified.** Where the continuum is measured and smooth on the scale of its
  tabulation: both parts, with the uncertainty of 4.3.
- **`lines`.** From the lowest listed line to the last listed line: the real part
  between the lines, with an uncertainty in which the line positions count (a 1 meV
  shift of argon's first line moves the real part by 0.3 % at a detuning of 0.1 eV),
  and no absorption. The complex polarizability is returned as NaN, never with a zero
  imaginary part; the real part is available from the real-valued method.
- **`series`.** From the last listed line to the first threshold (argon 15.19 to
  15.76 eV, krypton 13.44 to 14.00, xenon 11.75 to 12.13, neon 21.11 to 21.56, and
  helium above its last listed member). The atom has infinitely many lines there and
  the model has one pseudo-line, or an extrapolated series. Neither part is a model:
  NaN for both.
- **`averaged`.** Where resonances exist that the data do not resolve and the model
  holds a mean. Both parts are returned, are means over the interval and are flagged;
  the uncertainty stated there is that of the mean. Three kinds, each widened by the
  resolution of the tabulation (1 eV full width for the Chan et al. continua [2, 3]),
  the margin to be fixed in phase 1:
  - *between and just above the valence limits:* from the first threshold to the
    upper limit and one resolution width beyond it, where the autoionising series is
    replaced by a flat fill (TC-99) and the first tabulated points are themselves
    averages across it. That is 21.56 to 22.66 eV in neon, 15.76 to 16.94 eV in argon,
    14.00 to 15.67 eV in krypton and 12.13 to 14.44 eV in xenon;
  - *the resonances inside the continua that the sources themselves name:* helium's
    doubly excited $2snp$ series, whose measured points lie at 60.19 to 65.40 eV [5];
    neon's $2s \to np$ series at 45.0 to 48.0 eV [3]; and the resonances that precede
    the inner-valence edge, at 26 to 29.2 eV in argon, 24.5 to 27.5 eV in krypton and
    20.5 to 27.4 eV in xenon [2];
  - *inner-shell thresholds inside the measured range,* where the tabulation steps
    over the structure at the edge. They are listed in phase 1 from the sources; no
    energy is stated here.

Below the lowest line the entry evaluates and is outside its intervals: the fitted
models are better there ({doc}`../euv`), and the warning says so. Above the last
measured energy the values are those of the scattering factors and are outside the
intervals.

**Two corrections to the released numbers.** The registry entry and `euv_model` share
one distribution, so both change, in the same release, with a release note
([#62](https://github.com/LupoLab/optmat/issues/62)).

- *Neon.* The continuum starts at the curated first threshold, 21.5645 eV, with the
  first tabulated density carried down to it, as the configurations of argon, krypton
  and xenon already do. Today $\operatorname{Im}\alpha$ is exactly zero from 21.5645 to
  21.6 eV. The factor changes from 1.0543 to 1.0525, the absorption by $-0.17$ % where
  it is measured, and the real part by 0.006 a.u. at 30 eV and less above. For the
  other gases the same rule moves the threshold by 0.4 meV or less and the absorption
  by less than 0.01 %.
- *Helium.* The six rows at 60.19 to 65.40 eV of the continuum's dataset are measured
  points inside the $2snp$ resonances, the first of them (0.55 Mb) in the window of the
  first resonance; its neighbours are 1.56 Mb at 59 eV and 1.22 Mb at 62.87 eV.
  Interpolation makes a window some tens of meV wide into a dip from 59.0 to 62.9 eV.
  The model leaves the six rows out and interpolates from 59 to 66 eV, with an
  `averaged` gap there; the dataset is not changed. The factor changes from 1.0117 to
  1.0058 and $S(0)$ from 1.979 to 1.992; the absorption changes by $-0.6$ % outside the
  gap and by up to a factor 2.6 inside it; the real part by $+0.006$, $+0.010$,
  $+0.015$ and $+0.026$ a.u. at 30, 40, 50 and 55 eV, $+0.11$ at 59 eV and $-0.002$ at
  100 eV. Against Liu's ab initio values [6] the real part then differs by $+0.005$,
  $-0.007$, $-0.011$, $-0.010$, $-0.006$, $-0.005$, $0.000$ and $-0.011$ a.u. at 27,
  30, 35, 40, 45, 50, 55 and 58 eV, where the released model differs by up to $-0.026$
  and by $-0.064$ at 58 eV; the absorption agrees within 1.1 %.

#### 4.5 A stack of films

Layers $j = 1 \dots m$ of complex index $n_j$ and thickness $d_j$ lie between an
incidence medium 0 (real index $n_0$; vacuum) and an exit medium $m+1$. A plane wave
arrives at the angle $\theta_0$ from the normal. With $k_0 = \omega/c$ and the
conserved $q = n_0\sin\theta_0$, the normal component of the wavevector in medium $j$
is $k_0\kappa_j$,

$$
\kappa_j = \sqrt{n_j^2 - q^2}, \qquad \operatorname{Im}\kappa_j \ge 0
\ \ (\operatorname{Re}\kappa_j \ge 0 \text{ when } \operatorname{Im}\kappa_j = 0).
$$

The amplitude coefficients of the interface from $i$ to $j$ are

$$
r_{ij} = \frac{\xi_i - \xi_j}{\xi_i + \xi_j}, \qquad
t_{ij} = \frac{2\xi_i}{\xi_i + \xi_j}, \qquad
\xi_j = \begin{cases}\kappa_j & \text{s}\\ \kappa_j/n_j^2 & \text{p,}\end{cases}
$$

for the transverse electric field (s) and the transverse magnetic field (p). In this
convention $r_p = -r_s$ at normal incidence; other texts define $r_p$ with the opposite
sign or in terms of the angles of refraction (as in the tutorial of Luce et al. [16]),
and the manual page states the relation.

With $\phi_j = k_0\kappa_j d_j$, the reflection $\rho_j$ and transmission $\tau_j$ of
everything beyond the interface $(j-1, j)$ follow from the exit side inwards:

$$
\rho_{m+1} = r_{m,m+1}, \quad \tau_{m+1} = t_{m,m+1}; \qquad
\rho_j = \frac{r_{j-1,j} + \rho_{j+1}e^{2i\phi_j}}{1 + r_{j-1,j}\,\rho_{j+1}e^{2i\phi_j}},
\quad
\tau_j = \frac{t_{j-1,j}\,\tau_{j+1}e^{i\phi_j}}{1 + r_{j-1,j}\,\rho_{j+1}e^{2i\phi_j}},
$$

for $j = m \dots 1$, and $r = \rho_1$, $t = \tau_1$. For one film this is the Airy
formula. It is the product of characteristic matrices [16] rearranged so that only
decaying exponentials appear ($\lvert e^{i\phi_j}\rvert \le 1$), which keeps it finite
for any thickness. The matrix product carries growing exponentials: it is still exact
in double precision at an optical depth of 50, and it overflows when the amplitude
exponent of a layer passes about 700. Its reflection part
is the recursion usually named after Parratt (the primary paper is not in hand; the
equations above are derived here and transcribe nothing).

The powers are

$$
R = \lvert r\rvert^2, \qquad
T = \lvert t\rvert^2\,\frac{\operatorname{Re}\xi_{m+1}}{\operatorname{Re}\xi_0},
\qquad A = 1 - R - T,
$$

and $T = \lvert t\rvert^2$ for a free-standing filter in vacuum, where $t$ is also the
ratio of the electric-field amplitudes for both polarisations. A propagation code
multiplies a spectral amplitude by $t\,e^{-ik_0\kappa_0 D}$, $D = \sum_j d_j$: the
transmission relative to the same thickness of vacuum.

**The thin-absorber limit.** When $\lvert n_j - 1\rvert \ll 1$ and reflections are
negligible, $T = \exp(-\sum_j \mu_j d_j/\cos\theta_0)$ with $\mu_j = 2k_0
\operatorname{Im} n_j = 2 r_e\lambda\sum_q N_q f_{2q}$. The absorption coefficient is
Henke et al.'s Eq. (44), given there for one uniform foil at normal incidence [1]; the
sum over layers and the factor $1/\cos\theta_0$ are this proposal's. This is the usual
filter-transmission formula. Section 2 shows where it fails for aluminium: below about
30 eV.

**Grazing incidence.** A mirror is the same stack with the substrate as the exit
medium. At the grazing angle $\theta = \pi/2 - \theta_0$ from vacuum, $\kappa_0 =
\sin\theta$ and, for a bare surface of index $n = 1 - \delta + i\beta$,

$$
r_s = \frac{\sin\theta - \sqrt{n^2 - \cos^2\theta}}{\sin\theta + \sqrt{n^2 - \cos^2\theta}},
\qquad n^2 - \cos^2\theta \approx \sin^2\theta - 2\delta + 2i\beta,
$$

the approximation being Henke et al.'s Eq. (53) [1] in this sign convention, with the
critical angle $\theta_c = \sqrt{2\delta}$. optmat uses the exact form. Henke et al.'s
printed reflectivities come from the small-angle equations, which differ from the
exact form by up to 2 % at 400 mrad (section 8).

#### 4.6 Roughness

Phases 3 and 4 treat every interface as sharp. Roughness is left to a later phase
(section 12, phase 5), because the theory it needs is not complete in the sources in
hand:

- *The loss of specular reflectance.* Rife and Osantowski give $R \cong R_0
  \exp[-(4\pi\delta\cos\sigma)^2/\lambda^2]$ for $\lambda \gg \delta$, with $\delta$
  the r.m.s. roughness and $\sigma$ the angle of incidence, as the result of
  total-integrated-scatter theory and experiment where the s and p reflectivities are
  nearly equal, near normal or grazing incidence [15]. They are a secondary source for
  it. Takahashi et al. use the same form without a condition and cite a paper that is
  not in hand [17].
- *The form that uses the normal wavevector on both sides of the interface,* usually
  attributed to Névot and Croce. Its primary paper is not in hand, so it is not written
  here.
- *The transmitted amplitude.* Neither source says what a rough interface transmits.
  The recursion of 4.5 relies on $r_{ji} = -r_{ij}$ and $t_{ij}t_{ji} = 1 - r_{ij}^2$,
  which a factor applied to $r_{ij}$ alone breaks. Computed with the factor above on
  $r$ at both interfaces (with the normal wavevector of the medium the wave arrives
  from, itself a choice the source does not make) and nothing on $t$: a lossless film
  of index 1.5, 40 nm thick, at a wavelength of 30 nm and an angle of incidence of
  0.3 rad with $\delta = 3$ nm gives $R + T = 0.92$; a lossless film of index 0.351,
  20 nm thick, at 16 eV and normal incidence with $\delta = 2$ nm gives 0.98. The
  missing 2 to 8 % would be reported as absorption by a film that absorbs nothing.
- *Where the missing power goes* depends on the lateral scale of the roughness. Henke
  et al. distinguish roughness that is fine on the scale of the illuminated Fresnel
  zone, which acts as an interface whose density varies with depth and scatters
  nothing, from coarser roughness, which diffracts, and from waviness, which changes
  the local angle [1]. A single r.m.s. height does not say which applies.

A graded interface of the first kind can be represented in phases 3 and 4 without new
theory, as thin sharp layers of intermediate density, where a scattering-factor index
is valid. That is a statement about a stack the caller builds, not a roughness model of
optmat's.

#### 4.7 Surface layers, density, uncertainty, and the limits of scattering-factor indices

**The native oxide of aluminium.** An aluminium foil carries amorphous alumina on both
faces. The thickness is not a property of the material: it depends on the exposure.
Harth et al. quote 2 to 8 nm per face and assume 5 nm [18]; Higuet et al. compare their
measured foil with a calculation for 5 nm on each side [19]; Hunter's review gives 3
to 4 nm for the natural oxide and shows a measured foil against calculations with no
oxide and with 4 nm on both surfaces [21]. It is therefore a stated parameter of a
stack, with the range documented and no silent default (Q7). The oxide consumes metal:
an oxide of thickness $d_\mathrm{ox}$ replaces a metal thickness $d_\mathrm{ox}\cdot
2N_\mathrm{Al_2O_3}/N_\mathrm{Al}$, with $N$ the number densities of formula units and
atoms; the density of the amorphous oxide is a quantity to curate, and the one source
of its optical constants prints none [11].

The optical constants held for the oxide are those of an evaporated film [11]. Using
them for an oxide grown in air on a foil is an assumption, stated with every result
that uses them.

**Contamination.** A carbon-containing layer is commonly reported to grow on optics
under extreme-ultraviolet light. It enters the same way: a layer of a stated material,
thickness and density. No source for its composition or thickness is curated or in
hand, and no range is invented.

**Density.** An index built from scattering factors is linear in the number density.
Films differ from the bulk in density, stoichiometry and porosity ({doc}`../solid`). For transmission in the
thin-absorber limit only the areal density $N d$ matters, so a density error is a
thickness error. For reflection it is not: $\theta_c \propto \sqrt{N}$. The density is
therefore an explicit input of every scattering-factor layer, recorded in the result.

**Sensitivities and the uncertainty of a film.** For $X$ one of $\ln T$, $R$ and the
phase of the relative transmission, the stack gives $\partial X/\partial q_i$ for every
input $q_i$: each layer's thickness, each layer's density where it is an input, and
the $n$ and $k$ of each model. They follow from differentiating the recursion of 4.5.
With independent inputs

$$
u^2(X) = \sum_i \Bigl(\frac{\partial X}{\partial q_i}\Bigr)^{2} u^2(q_i),
$$

where an input shared by two layers (the index of the oxide on both faces) is one
input, so its two sensitivities add before they are squared, and the error of an index
is taken as fully correlated across the wavelengths of one table segment. The inputs'
uncertainties come from three places:

- the thicknesses, from the caller: they belong to the foil, not to the material;
- the surface layers, from the caller, or from the documented range of the film data
  if the caller asks for it by name;
- the indices, from optmat, per model and interval, as one of three kinds: `stated`
  (the source's own uncertainty), `spread` (half the difference between two or more
  curated sources where they overlap, labelled as a spread) or `none`.

The combined uncertainty is returned only when every input has one. Otherwise it is
NaN, and the quantified components are returned with the list of the inputs that have
none. Linear propagation is adequate for $\ln T$, which is linear in $k$ and in the
thicknesses in the thin-absorber limit; its error is checked against a direct
evaluation at the ends of each input's range (section 8).

**Limits of a scattering-factor index.** Henke et al. state that treating the atoms as
independent "is a good assumption for photon energies above about 50 eV and which are
sufficiently outside the absorption threshold regions" [1]. The service that
distributes the files gives about 30 eV. For aluminium neither figure holds. Computed
from the held file and the curated density against the measured `table/Al`:

| Energy, eV | 40 | 50 | 60 | 65 | 72 | 80 | 100 | 150 | 300 |
|---|---|---|---|---|---|---|---|---|---|
| $k$, scattering factors against measured | $-27$ % | $-34$ % | $-47$ % | $-48$ % | $-40$ % | $+12$ % | $-4$ % | $+21$ % | $-1$ % |
| $1 - n$, the same | $-11$ % | $-15$ % | $-36$ % | wrong sign | $+40$ % | $+52$ % | $-97$ % | $+3$ % | $+7$ % |

The relative figures for $1 - n$ are inflated where it crosses zero (between 65 and
70 eV and between 90 and 100 eV); the absolute differences are 0.002 to 0.009 from 50
to 100 eV. The L edge lies between 72 and 74 eV in the table, and the index is wrong
by tens of per cent from 50 eV to at least 100 eV, in the real part as much as in $k$.
Three consequences:

- the pass bands of the low-energy filters (aluminium below its L edge, and silicon,
  tin and indium below theirs) lie where scattering factors cannot be used, so these
  materials need measured optical constants;
- there is no fixed energy above which a scattering-factor index is qualified. A
  `henke/<element>` model has a qualified interval only where a comparison with
  measured constants of the same element is held, for both $n$ and $k$, and within a
  stated tolerance. With such a comparison its status is `comparison`; without one it
  is `untested` and has no qualified interval (Q11);
- the real part near an edge is not atomic either: Henke et al. note that there $f_1$
  cannot be defined as an atomic scattering factor, because damping is neglected in its
  derivation and the absorption near a threshold depends on the condensed state [1].

### 5. Primary sources and data

**In hand, curated** (the record's id in brackets in section 14):
- the oscillator-strength data of the five gases: Chan et al. for Ne [3] and for Ar, Kr
  and Xe [2] with the erratum [4], Samson et al. for He [5], the NIST lines, levels and
  ionisation energies [10], and the scattering factors [1];
- the static polarizabilities the distributions are constrained to: Puchalski et al.
  for He [7], Lesiuk et al. for Ne [20], Lesiuk and Jeziorski for Ar [8], and the
  values compiled by Kumar and Thakkar for Kr and Xe [9];
- Liu's ab initio complex polarizability of helium, 27 to 58 eV [6]: the imaginary
  parts are curated; the real parts above threshold are not (TC-16);
- aluminium: Rakić [12], Shiles et al. [13] through Weaver et al. [14];
- amorphous alumina: the DESY report of Hagemann et al. [11], $n$ and $k$ from 6 eV to
  1.6 keV. It states no uncertainty and prints no density, and its table is a
  composite: other authors' reflectance to 20 eV, the report's own transmission to
  150 eV, other authors' transmission to 500 eV and a superposition of aluminium and
  oxygen above;
- Rife and Osantowski [15], for two silica-based mirror materials;
- Henke et al.'s Table III [1]: the reflectivities of alumina and silica mirrors are
  extracted and held as printed (TC-385).

**In the library, read for this proposal, not yet curated:** Luce et al. [16],
Takahashi et al. [17], Harth et al. [18], Higuet et al. [19], and Hunter's review
[21]. Hunter's Fig. 10 is the measured transmittance of an unbacked aluminium film
80 nm thick, taken from a paper it cites that is not in hand, beside calculations with
no oxide and with 4 nm of oxide on both surfaces. A figure can be
curated as a `check` at most ({doc}`../data`).

**In the library, not yet read:** Schulz et al. [22], a high-resolution study of neon's
autoionising resonances, for the edges of neon's `averaged` gap.

**To be requested.** None of these is in the library; none is cited from memory, and
each is identified from a registry when it is requested.
- *Stated accuracies for the uncertainty (phase 2):* a high-resolution photoabsorption
  measurement of Ar, Kr and Xe between their two fine-structure limits, for the mean of
  the autoionising region; the absolute data of Samson and Yin to which Chan et al.
  normalise, for the accuracy of that normalisation; the documentation of the NIST
  accuracy grades (TC-7).
- *Thin-film method (citation only; nothing is transcribed):* Parratt's paper on the
  recursion, Abelès' on the characteristic matrix, and a standard text.
- *Roughness (phase 5):* the paper of Névot and Croce; the work on total integrated
  scatter that Rife and Osantowski cite; and a treatment of the transmitted amplitude
  and of the lateral scale.
- *Optical constants in the harmonic band,* measured on films, for zirconium, tin,
  indium, titanium, beryllium, silicon (from 40 eV through the L edge), silicon nitride,
  amorphous carbon and the polymer supports (parylene, polyimide). No paper is
  identified yet for any of them. The handbook series of which optmat holds one
  chapter (silica, TC-325) and the transmission measurements behind the public
  scattering-factor service are where the search starts, and phase 4 is conditional on
  its result, material by material (section 12).
- *Aluminium's oxide:* the source behind the 2 to 8 nm that Harth et al. quote; the
  papers behind Hunter's 3 to 4 nm and Fig. 10; a second set of optical constants of
  amorphous alumina, and a density.
- *Carbon contamination:* a measured growth or thickness range.
- *Scattering-factor files* for Be, Si, Cl, Ti, Ni, Zr, Mo, In, Sn and Pt from the same
  public service as the fifteen held, on the terms settled in Q10.
- *Validators for the films:* measured transmittances of free-standing filters of known
  thickness and stated oxide.

**To be extracted or transcribed.**
- From [1], Table III: the mirrors whose scattering-factor files are held (carbon,
  aluminium, copper, gold), as `reflectance`, each table checked against its image; the
  library's copy has unresolved cells in most of its tables. Beryllium, nickel,
  molybdenum and platinum wait for their files.
- From [6], Table II: the real parts above threshold, once the vocabulary allows them.
- Whether the DESY report's carbon data [11] are usable; its title covers carbon and
  only Al, Cu, Ag, Au and alumina were extracted.

**Vocabulary.**
- New: `reflectance` (dimensionless; parameters: the grazing angle or the angle of
  incidence, the polarisation, and the surface's stated roughness where given). This
  is the decision TC-385 asks for.
- New: `transmittance` of a film (dimensionless; parameters: thickness, angle,
  polarisation, and what the film is mounted on).
- New: a real-part quantity beside `polarizability_imaginary`, for values above the
  first resonance, where the real part is negative (Q12).
- Existing and sufficient: `oscillator_strength`, `differential_oscillator_strength`,
  `photoionization_cross_section`, `level_energy`, `ionization_energy`,
  `refractive_index`, `extinction_coefficient`, `refractive_index_decrement`,
  `atom_density` (with `form = "film"` for a film's density).
- A model `kind` for a model constructed from a measured distribution (Q1).

**Validators**, held out of every constraint. Only the first two are independent of
the model's ingredients and enter the coverage test of section 8; the others are
reported.

| Validator | What it tests | Independent of the ingredients | Uncertainty used |
|---|---|---|---|
| Liu's ab initio $\operatorname{Re}\alpha$ and $\operatorname{Im}\alpha$ of helium, 27 to 58 eV [6] | both parts in the continuum | yes | none is stated (TC-16): the model's alone |
| $S(-4)$ and $S(-6)$ against ab initio values, for He [7], Ne [20] and Ar [8], and for Kr and Xe if their compiled moments are admitted | the low-energy weighting of the distribution | yes: moments the construction does not use | the stated ones |
| $S(0)$ against $Z$ (1.992 for helium after its correction; 9.72, 18.51, 34.51 and 50.85 for Ne to Xe as released) | the total strength | not for neon, whose continuum is normalised to a sum rule | none; reported |
| Henke et al.'s $f_1$ for the gases above 70 eV | the real part | not above the join, where it is the transform of the same $f_2$ | none; reported |
| the fitted models below the first line | the static limit and the dispersion | not in the static limit, which is $\alpha_0$ by construction | reported |
| Henke et al.'s Table III | the stack optics | yes | computed (section 8) |
| measured foil transmittances | the filter materials | yes | the measurement's |

Where the independent validators stand today, with the illustrative inputs of 4.3 and
helium's correction of 4.4 (the criterion is in section 8):

- Liu, real part: inside twice the model's uncertainty at six of the eight energies; a
  ratio of 2.1 at 40 eV and of 4.7 at 58 eV, 1 eV below helium's `averaged` gap.
  Imaginary part: inside at all eight, the largest ratio 1.9. The comparison depends on
  the correlation length: with $\ell = 0.3$ only 58 eV is outside; with $\ell = 3$ four
  energies are.
- Helium's $S(-4)$ and $S(-6)$ are 0.0018 and 0.0021 above the ab initio values, for
  model uncertainties of 0.0017 and 0.0032.
- Neon's are 0.024 and 0.167 below, for combined uncertainties of 0.031 and 0.076: a
  ratio of 0.8 and of 2.2. The second is the known discrepancy of TC-126 and would
  keep neon's entry `provisional`.
- Argon's are 0.043 below and 0.29 above, for model uncertainties of 0.23 and 1.5.

**Uncertainty expected.** For the gases: the table of section 4.3. For the films the
spread between published optical constants (20 to 50 % in $k$ for the noble metals,
TC-646) and the oxide thickness dominate; they enter as the inputs of section 4.7.

### 6. Proposed interface

**The gases.**

```text
from optmat.gas.models import registry as gm

m = gm.model("euv/Ar")                  # a registry model: absorbing, Im alpha > 0
m.intervals                             # qualified intervals, vacuum wavelength, m
m.gaps                                  # tuple of Gap: the declared intervals around them
alpha = m.complex_polarizability(wl)    # C m^2/V; NaN in a "lines" or "series" gap
re = m.polarizability(wl)               # the real part; finite between the lines
n = m.refractive_index(wl, state)       # complex, Lorentz-Lorenz; NaN where alpha is
sigma = m.absorption_cross_section(wl)  # m^2; NaN in a "lines" or "series" gap

u = m.polarizability_uncertainty(wl)    # phase 2
u.real, u.imag                          # standard uncertainties, C m^2/V
u.correlation                           # between the two parts, per wavelength
u.components                            # name -> complex component, per wavelength
u.correlation_length                    # the value of ell used

s = gm.spectral_structure("Ar")         # evaluates nothing, warns of nothing
s.first_resonance                       # the lowest listed line
s.thresholds                            # each limit of the ion
s.lines                                 # every pole of the model, with its kind
s.gaps                                  # the same tuple as m.gaps
s.digest
```

- Every position in the record is a vacuum wavelength in metres, with the dataset it
  comes from and that dataset's uncertainty.
- A line has a position, a strength, its dataset and a `kind`: `measured`, `continued`
  (helium's members above $n = 10$, extrapolated) or `pseudo` (the pole that stands for
  the unlisted members, whose position is not a line position). `first_resonance` is
  the lowest listed line whatever its strength: for helium the intercombination line
  at 20.964 eV, and the `lines` gap starts there.
- A `Gap` has `lower` and `upper` (vacuum wavelength, m), `kind` (`lines`, `series`
  or `averaged`), `real_part` (whether the real part is given), `absorption` (`none` or
  `mean`), `reason` and the dataset or source record it rests on. It is frozen and has
  no register number in its text
  ([#50](https://github.com/LupoLab/optmat/issues/50)).
- On a grid nothing raises. Outside the intervals the model warns once
  (`ModelRangeWarning`, naming the gap and its kind) and returns what the gap's fields
  say. `warn=False` silences it, as for every registry model, and `spectral_structure`
  gives the same information without a call.
- A complex value is NaN in both parts wherever the absorption is not given: a value
  with a finite real and a NaN imaginary part does not survive arithmetic. The real
  part between the lines comes from the real-valued method.
- `gm.models("Ar")` lists `euv/Ar`. `gm.default_model("Ar")` is unchanged, and there is
  no second default: the entry is asked for by name.
- `optmat.gas.euv.euv_model` stays; its `ComplexModel` and the registry entry share one
  distribution, so the two corrections of section 4.4 reach both.
- The value is the refractive polarizability, with the magnetic term of section 4.2,
  as for the other registry models.
- A dense state is not refused, and nothing beyond Lorentz–Lorenz is applied to it:
  the entry sets the refractivity virial ratio of the base class to zero and records
  that in its identity, because the ratio is curated at optical wavelengths. For argon
  the term would change $n - 1$ by $2\times10^{-5}$ of itself at 1 atm and $9\times10^{-4}$
  at 50 bar.
- The frequency derivative is defined inside the qualified and `averaged` intervals. It
  is discontinuous at each tabulated energy of the continuum and logarithmically
  singular where the density steps, and NaN in a `lines` or `series` gap. Exactly at a
  line the real part and its uncertainty are infinite, as today.

**The films.**

```text
from optmat.solid import films

oxide = films.Layer("Al2O3_amorphous", 5e-9, thickness_uncertainty=u_ox)
metal = films.Layer("Al", 200e-9, thickness_uncertainty=u_al)
foil = films.Stack([oxide, metal, oxide])              # incidence side first
a = foil.amplitudes(wl, angle=0.0, polarization="s")
a.transmission, a.reflection                           # complex amplitudes
a.transmittance, a.reflectance, a.absorptance          # powers
a.relative_transmission                                # t against the same vacuum path
a.outside                                              # per layer: where its model does not hold
a.sensitivities                                        # of ln T, R and the phase, per input

u = a.uncertainty                                      # section 4.7
u.ln_transmittance, u.reflectance, u.phase             # NaN unless every input has one
u.components                                           # per input
u.unquantified                                         # the inputs with no uncertainty

mirror = films.Stack([films.Layer("Au", 30e-9)], substrate="SiO2")
R = mirror.unpolarized(wl, grazing_angle=0.087).reflectance

zr = films.Layer("Zr", 200e-9, model="henke/Zr", mass_density=rho)   # kg/m^3
```

- A `Layer` takes a material or a model of the solid registry, a thickness in metres
  (`inf` only for the substrate), an optional standard uncertainty of that thickness
  and, for a scattering-factor model, the mass density in kg/m³, which with the
  model's composition gives the number density of each element. The default model of
  a material is the registry's. The material names are fixed in phase 3.
- `amplitudes` takes wavelengths (any shape), one angle or an array broadcast against
  them, and `polarization` (`"s"` or `"p"`). `unpolarized` returns the powers only, the
  mean of the two.
- There is no roughness argument (section 4.6).
- An aluminium layer with no surface layer stated is refused; a surface layer of zero
  thickness is a statement and is accepted (Q7).
- The result carries the identity of every layer's model, the thicknesses and
  densities, with one digest, so that a stored transmission names what made it.
- Where a layer's model is outside its range the values are still returned and
  `outside` says so; a layer whose model has no value there gives NaN.
- Refused: a negative thickness; an absorbing incidence medium; an angle at or beyond
  grazing ($\theta_0 \ge \pi/2$); a scattering-factor layer without a density.

### 7. Implementation strategies

**The gases: where the model lives.**

| Option | Vocabulary and data | Public surface | Layout |
|---|---|---|---|
| A. A `Model` subclass in the registry wrapping the existing distribution (**recommended**) | the gas's EUV configuration gains its gaps, thresholds and uncertainty inputs | `euv/<gas>` through the existing registry calls; `gaps`, `absorption_cross_section`, `polarizability_uncertainty`, `spectral_structure` added | `optmat.gas.models` gains one module; `optmat.gas.euv` keeps the distribution |
| B. Keep `ComplexModel` outside the registry and add the attributes to it | the same | a second interface beside the registry's, to be declared and kept in step | no new module |
| C. One model per gas across the resonance, splicing the fit and the distribution | a join rule per gas | `default_model` changes for every user | the fitted model's covariance and the distribution's sensitivities must be merged |

A is recommended. A consumer already handles registry models, their identity and
their warnings, and B would have it learn a second surface for the same quantity. C
changes released defaults for no gain: the two descriptions are best in disjoint
ranges, and the interval between them is the one in which neither is a model.

**The uncertainty: how it is computed.**

- *Linear sensitivities with the weighted adjustment of 4.3* (recommended): one extra
  distribution per ingredient, evaluated with the existing quadrature and cached on
  the model's own grid. The continuum's relative error is represented on nodes about
  0.1 apart in $\ln E$ (17 to 36 nodes per gas), linear between them, with the
  covariance of 4.3 between the nodes.
- *The single factor of the released construction as the gain.* Rejected in 4.3.
- *An ensemble*: resample the ingredients and rebuild the model each time. It needs no
  linearisation and costs a full construction per sample. It is kept as the test of the
  linear result, not as the method.

**Cost.** The principal-value quadrature takes 0.5 s for $10^4$ frequencies today (a
Python loop over frequencies). Some fifty sensitivities would multiply that, so the
quadrature is vectorised and the gain $K$ and the components are tabulated once per
qualified interval and interpolated. The interpolation is accepted where it reproduces
a direct evaluation to 1 % of the stated uncertainty, a figure chosen to be negligible
against the uncertainty itself; it is never carried across a gap, a threshold or a
tabulated step. The target is $10^4$ frequencies with their uncertainty in under a
second.

**The frequency derivative** the base class requires is the analytic derivative of the
same quadrature, checked against a finite difference at interior points of the
qualified intervals, between the tabulated energies.

**The films: where the optics lives.**

| Option | Notes |
|---|---|
| A. `optmat.solid.films`, a small module on the solid registry (**recommended**) | about a hundred lines of arithmetic; no dependency; lets curated transmittances and reflectances be reproduced inside optmat |
| B. In solprop, with optmat supplying indices only | optmat could then not validate its own film data against measured transmittances, and TC-385 would stay printed-only |
| C. A third-party thin-film package | a new dependency for one recursion, with its own sign and polarisation conventions |

**The filter materials.** For each material, in order of preference: a table model
from measured film constants; where the measurements stop, a scattering-factor segment
in the intervals that section 4.7 qualifies, with a stated density. A material held
only from scattering factors is registered as `henke/<element>`, `untested` until a
comparison is held. Compounds and polymers are sums over their atoms at a stated
composition and mass density.

**Data format.** The EUV configuration files gain a table of gaps and a table of
uncertainty inputs, each entry naming its dataset, and may name rows of a continuum
dataset that the model leaves out (helium). A new `films.toml` under the solid data
holds, per material, the surface layers known to form, their thickness ranges, the
film densities and the kind of index uncertainty per interval, each with its dataset.
The source schema is unchanged apart from the quantities of section 5.

**Dependencies.** None new. The independent check of the recursion is a
characteristic-matrix product written in the test suite, not a package.

### 8. Verification and validation

**Part A.**

| Check | Quantity compared | What sets the tolerance |
|---|---|---|
| The registry entry against `euv_model` | $\alpha(\omega)$ on a grid across the qualified and `averaged` intervals; the index at 1 atm, 10 bar and 50 bar against Lorentz–Lorenz with no virial term | rounding: they share the distribution |
| The numbers of {doc}`../euv` | the factors, $S(0)$, the agreement with the fits | unchanged to the printed digits, except helium's and neon's, which change by the amounts of section 4.4 |
| The quadrature | $\operatorname{Re}\alpha$ recomputed from the returned $\operatorname{Im}\alpha$ and the lines by an independent quadrature | the quadrature's convergence, measured by halving the grid. A regression test, not a validation |
| The static limit | $\alpha(0) - \chi_0$ against the target of the constraint | the solver's tolerance (TC-736) |
| The structure record | the lowest line and the thresholds against the curated level and ionisation-energy datasets; the first energy of each continuum against the first threshold | exact: the same datasets |
| The classes | every frequency from the lowest line to the last measured energy in exactly one class; NaN across every `lines` and `series` gap; no finite zero of $\operatorname{Im}\alpha$ above the first threshold, on a 1 meV grid | exact |
| Helium's resonance region | $\operatorname{Im}\alpha$ decreasing across 59 to 66 eV | exact |
| The sensitivities | each $a_j$, $g_j$ and $K$ against rebuilt distributions; the sum of squared components against $a^{\mathsf T}\Sigma a - (a^{\mathsf T}\Sigma g)^2/V$ | second order in the step; rounding |
| The linearisation against an ensemble drawn from the same prior | $u(\operatorname{Re}\alpha)$, $u(\operatorname{Im}\alpha)$ | the ensemble's sampling error. It tests the arithmetic, not the error model |
| The interpolated components | against direct evaluation | 1 % of the stated uncertainty |
| The correlation length | the uncertainty for $\ell = 0.3$, 1 and 3 | none: printed in the manual |
| Coverage | each independent validator of section 5 against the stated uncertainty | the difference lies within twice the combined standard uncertainty, the validator's being zero where it states none |
| Comparisons | $S(0)$ against $Z$; $f_1$; the fitted models below the first line | none: reported |

The coverage criterion is one rule: an interval in which an independent validator
lies outside twice the combined uncertainty keeps the status `provisional`, with the
validator and the ratio as its reason, and the uncertainty is not widened to hide it.
The validators that state no uncertainty are counted with the model's alone, which is
the strict reading; if an uncertainty for one of them is later established from its
source, the ratio is recomputed.

**Part B.**

| Check | Quantity compared | What sets the tolerance |
|---|---|---|
| Stack optics, analytic | one interface against Fresnel; one film against the Airy formula; $R + T = 1$ for real indices; reciprocity of $T$; a quarter-wave layer; the zero of $r_p$ at Brewster's angle | rounding |
| Stack optics, independent | random absorbing stacks of one to four layers at 0 to 89°, both polarisations, against a characteristic-matrix product | rounding |
| Stack optics, stability | a layer whose amplitude exponent exceeds 700, where the matrix product overflows, against the single-interface reflectance | rounding |
| Thin-absorber limit | $T$ against the exponential law for $\lvert n - 1\rvert \to 0$; the phase of the relative transmission against $k_0\operatorname{Re}(n - 1)\,d$ | second order in $n - 1$, computed |
| Sensitivities | each derivative against a finite difference; the linear uncertainty of $\ln T$ against direct evaluation at the ends of each input's range | second order in the step; reported |
| Grazing reflectance, the form | the exact stack, unpolarised, against Henke et al.'s small-angle equations with the same $\delta$ and $\beta$ | the difference of the two forms, computed at each angle and energy: for alumina up to 2 % at 400 mrad between 72 and 183 eV, below 0.1 % above about 1.5 keV |
| Grazing reflectance, the print | Henke et al.'s printed Table III [1] against the small-angle equations with the held files | measured and stated per energy: the files are a later revision of the printed factors (TC-88), with which TC-385 reached 0.3 % at five line energies |
| The alumina table | against the sum of aluminium and oxygen scattering factors at a stated density, in the intervals section 4.7 qualifies | none: a consistency check, reported. The table has no independent validator |
| Filter materials | the stack against measured transmittances of foils, with the oxide thickness taken from the source's own statement, or else the comparison reported as a function of it and not adjusted | the stated accuracy of the measurement and of the foil's thickness |

**solprop's qualification.** Its comparison of optmat's data with published design
numbers rests on these checks; it repeats none of them. Its budget entry for optmat's
data takes the components of 4.3 and the film uncertainty of 4.7 as they are returned,
including the list of unquantified inputs.

### 9. Documentation

- {doc}`../euv`: the registry entry, the four classes of interval with the list of
  gaps per gas, the structure record, the uncertainty and its components with a table
  per gas and interval for three correlation lengths; the comparison with each
  validator; the two corrections.
- {doc}`../gas_models`: `euv/<gas>` in the lists, and how it relates to `fit/<gas>`.
- A new manual page, "Films, filters and mirrors": the stack optics and its
  conventions (including the sign of $r_p$), the sensitivities and the uncertainty,
  each filter material with the origin and range of its index and the kind of its
  uncertainty, the oxide and contamination layers with their documented ranges, what
  is not modelled (roughness), and worked examples (an aluminium filter with its
  oxide; a gold mirror at grazing incidence).
- {doc}`../metals` and {doc}`../solid`: the new materials and the scattering-factor
  models' limits.
- {doc}`../propagation`: the new names in the supported surface, and what to store
  (the stack's digest).
- {doc}`../wanted`: the requests of section 5.
- Docstrings for every public name; a gallery example of filter transmission against
  the exponential law.

### 10. Compatibility and impact

- No default changes. `default_model(gas)` returns `fit/<gas>` as before, and every
  solid default is unchanged.
- `euv_model` and `ComplexModel` keep their interface. Their numbers change for helium
  and neon by the amounts of section 4.4, with a release note; for the other gases by
  less than 0.01 % of the absorption. In a `lines` or `series` gap the registry entry
  returns NaN where `ComplexModel` returns a zero imaginary part: the two differ there
  by design, and the manual says so.
- No stored fit is re-run. The EUV configuration files change format (added tables).
- The public surface grows: the registry names `euv/<gas>`, `Gap`, `spectral_structure`,
  `absorption_cross_section`, `polarizability_uncertainty`, and `optmat.solid.films`.
  The snapshot of the declared surface is updated in the phase that adds each.
- solprop consumes all of it through
  [solprop#1032](https://github.com/LupoLab/solprop/issues/1032), and the structure
  record answers [solprop#1010](https://github.com/LupoLab/solprop/issues/1010) for
  these entries. Phases 1 and 2 together are what that proposal waits for before its
  first phase is Final; phases 3 and 4 are what its second phase uses.
- Register entries affected: TC-99 and TC-126 are narrowed or closed by phase 2;
  TC-7 is settled before phase 2; TC-385 is decided by phase 3; TC-88's convention
  note is closed by the manual page; TC-16's format gap is closed by Q12.

### 11. Alternatives considered

- **A single percentage per gas in the manual.** It cannot say that the uncertainty of
  the real part is absolute and changes character at the sign change, or that the
  errors of different harmonics are correlated. Rejected.
- **The uncertainty carried by the single factor of the released construction.** It
  cancels the continuum's own accuracy and exports every other error to the whole
  measured range (section 4.3). Rejected.
- **The constraint applied to a sub-region next to the threshold only.** It would stop
  a low-energy error reaching high energies, but it changes every central value, needs
  a boundary that no source gives, and still cancels the accuracy of the sub-region.
  The weighted adjustment does the same without a boundary. Rejected.
- **Central values moved to the weighted estimate.** The statistically cleaner choice;
  it would make the released numbers depend on the correlation length. Left to Q14.
- **Line positions from the curated NIST levels,** in place of the energies printed to
  1 meV in Chan et al.'s tables. It would improve the real part between the lines. It
  changes released numbers and needs each of those lines identified with a curated
  level. Not in this OEP; the 1 meV is carried as the position's uncertainty.
- **Line widths between the first line and the threshold.** It would make the entry an
  absorption model there, but a propagation grid does not resolve the lines and the
  loss of a bin is not linear in the column, whatever the widths; the collisional part
  also depends on the state of the gas. A consumer that wants it has the line list.
  Rejected for this OEP.
- **Zero, or an error, in the gap.** Zero is what misleads today. An error breaks an
  evaluation on a grid, which optmat avoids (the two-photon models return NaN where
  they have no value, {doc}`../propagation`). Rejected.
- **A finite real part with a NaN imaginary part.** Any product of such a value is NaN
  in both parts, so it protects nothing and promises a real part it cannot deliver
  through arithmetic. Rejected for NaN in both, with the real part from the real-valued
  method.
- **Relaxing the bound on `polarizability`** to admit negative real parts above the
  first resonance. The bound catches sign and unit errors below the resonance, and
  the data rules ask that an existing quantity is not bent. A new real-part quantity
  is recommended instead (Q12).
- **Everything from scattering factors**, as the public transmission calculators do.
  It fails for aluminium from 25 eV to at least 100 eV (section 4.7), where most
  harmonic filters are used. Kept only where a comparison qualifies it.
- **The exponential law only.** Wrong by a factor 1.6 for aluminium at 16 eV, and it
  gives no phase and no mirror. Rejected.
- **A default oxide thickness.** It would put an unstated assumption into every
  transmission. Rejected in favour of a required statement (Q7).
- **A roughness factor now, marked as not validated.** It would be an equation with no
  source in hand, and a default the oxide is refused for the same reason. Rejected
  (section 4.6).
- **A third-party thin-film package as a test oracle only.** It would cost no core
  dependency, but an independent matrix product is thirty lines in the test suite and
  has no conventions to reconcile. Not needed.
- **Two OEPs, one for the gases and one for the films.** The parts are independent and
  could be split. They are kept together because the consumer's proposal maps its two
  requests to this number; section 12 gives each part its own review, acceptance and
  phases, and a split remains possible without changing either part's text (Q15).
- **Options B and C of section 7**, for the reasons given there.

### 12. Phases

Each phase merges on its own with a green gate. The two parts are independent: part A
(phases 1 and 2) rests on data in hand; part B (phases 3 to 5) partly on sources not
yet identified. Each part is reviewed against the acceptance criteria and accepted on
its own, so that part A does not wait for the film sources.

**Part A — the gases.**

**Phase 1 — the registry entries and the structure record.**
- Deliverables: `euv/<gas>` for He, Ne, Ar, Kr, Xe; the two corrections of section 4.4
  (or their release beforehand under
  [#62](https://github.com/LupoLab/optmat/issues/62)); `gaps` with the four classes;
  `spectral_structure`; `absorption_cross_section`; the frequency derivative; the
  vectorised quadrature; identity and digest; the manual pages; the surface snapshot.
- Register: the gaps of each gas with their sources and margins; the status of the
  entries (Q1); the two corrections.
- Verifies: the first seven rows of part A in section 8.

**Phase 2 — the uncertainty.**
- Before it starts: the grade table confirmed (TC-7); Q3, Q4, Q14 and Q16 decided.
- Deliverables: the uncertainty inputs curated per gas; `polarizability_uncertainty`
  with its components; Liu's real parts as validators (Q12); the per-interval tables
  in the manual, for three correlation lengths.
- Register: each ingredient's $u_j$ and its source; each coverage result; TC-99 and
  TC-126 updated.
- Verifies: the remaining rows of part A.

**Part B — the films.**

**Phase 3 — the stack optics, on materials already held.**
- Deliverables: `optmat.solid.films` (`Layer`, `Stack`, `amplitudes`, `unpolarized`)
  with sharp interfaces; the sensitivities and the uncertainty of section 4.7; the
  `reflectance` and `transmittance` quantities; a table model of amorphous alumina from
  the curated DESY datasets, with its assumptions stated; the mirrors of Henke et
  al.'s Table III whose files are held, extracted; the manual page with aluminium,
  alumina, gold, silver and copper, and silica and silicon in the ranges their models
  cover.
- Register: TC-385 decided; the alumina table and what it lacks; the kind of index
  uncertainty of each material.
- Verifies: the rows of part B except the last.
- It does not depend on phases 1 and 2, nor on Q10.

**Phase 4 — the filter materials.**
- Before it starts: Q10 decided.
- Deliverables, one material at a time, each mergeable alone and each conditional on a
  named source of measured constants being in the library when its work starts: the
  constants curated and a table model built; the scattering-factor file and the
  `henke/<element>` model with the intervals its comparison qualifies; the film density
  and surface layers in `films.toml`; the material's section of the manual page. Also
  the silica, beryllium, nickel, molybdenum and platinum mirrors of Table III.
- Order: zirconium, silicon through its L edge, tin, indium, titanium, beryllium,
  carbon, silicon nitride, the polymers. A material whose measured constants cannot be
  obtained is registered from scattering factors only, as `untested`, and is listed on
  {doc}`../wanted`. For tin and indium that leaves nothing in their pass bands, and the
  manual says so.
- Register: each source, each join between segments, each density.
- Verifies: the filter-materials row.

**Phase 5 — roughness.**
- Conditional on the primary sources of section 5 being in the library.
- Deliverables: a treatment of a rough interface for both the reflected and the
  transmitted amplitude, with its energy balance, the meaning of `absorptance`, its
  range of validity in the lateral scale, and no default.
- Its design is a revision of section 4.6 that is reviewed before the phase starts.

### 13. Open questions

- **Q1 — the status and kind of `euv/<gas>`.** `validated` means a default with a
  stated uncertainty; `comparison` means a literature form kept for comparison. The
  entry is neither after phase 1. *Recommended:* `provisional` after phase 1, with the
  reason that its uncertainty is not yet stated; `validated` after phase 2 in the
  intervals where the coverage test passes; no second default; a new model kind for a
  model constructed from a measured distribution. To settle before acceptance.
- **Q2 — the value in a `lines` gap.** *Recommended:* NaN in both parts of the
  complex value, the real part between the lines from the real-valued
  method. Before acceptance.
- **Q3 — the correlation of a source's stated accuracy between energies.** No source
  states it. *Recommended:* the form of section 4.3 with $\ell = 1$, the results for
  0.3 and 3 printed beside it, and the comparison with Liu's helium, which favours the
  shorter lengths, recorded. Phase 2.
- **Q4 — the range of the autoionising fill** if no measured mean is curated.
  *Recommended:* uniform between no fill and twice the present fill, labelled as a
  choice, and the measurement requested. With the estimator of 4.3 its effect stays
  next to the fill. Phase 2.
- **Q5 — the `averaged` gaps.** Settled in part: section 4.4 lists the gaps the sources
  name. Open: their margins; the inner-shell thresholds; whether neon's gap is the
  $2s \to np$ series alone or the wider region of doubly excited states that its source
  also reports. Phase 1, with sources.
- **Q6 — whether optmat returns a combined uncertainty for a film.** *Recommended:*
  yes, wherever every input has one, with its components, and
  NaN with the list of unquantified inputs otherwise (section 4.7). Phase 3.
- **Q7 — the oxide of aluminium.** *Recommended:* no default; a layer must be stated
  (zero is allowed), and the manual gives the range. Whether a foil's nominal thickness
  is the metal before or after oxidation is stated by the caller, with a helper that
  converts. Phase 3.
- **Q8 — the roughness factor.** Withdrawn: no factor is applied in phases 3 and 4, and
  phase 5 has no default (section 4.6).
- **Q9 — the density of a scattering-factor layer.** *Recommended:* required, as a mass
  density with the bulk value available by name, so that a film at bulk density is a
  stated choice. Phase 4.
- **Q10 — redistribution of further scattering-factor files.** The fifteen held are
  redistributed unchanged under a third-party notice, the service stating no licence
  terms. The maintainer decides whether ten more follow on the same basis. Before
  phase 4; phase 3 does not need them.
- **Q11 — where a scattering-factor index is qualified.** No fixed energy: per
  material, the intervals in which a comparison with measured constants holds for both
  $n$ and $k$, and the tolerance of that comparison. *Recommended:* the tolerance is
  the stated or spread uncertainty of the measured constants. Aluminium (section 4.7)
  is the first case. Phase 4.
- **Q12 — negative real polarizabilities in the vocabulary.** *Recommended:* a real-part
  quantity beside `polarizability_imaginary`, leaving the bound
  on `polarizability`. Phase 2.
- **Q13 — compounds and polymers.** *Recommended:* sums of atomic factors at a stated
  composition and mass density, `untested`, until measured constants are held.
  Phase 4.
- **Q14 — the central value.** Keep the released single-factor value and count its
  difference from the weighted estimate in the uncertainty, or move to the weighted
  estimate. *Recommended:* keep it, while the difference stays inside the uncertainty
  (at most 2.2 % of the absorption today). Phase 2.
- **Q15 — how a partial acceptance is recorded.** OEP 0 has one status per OEP.
  *Recommended:* the Resolution names the phases accepted; if the maintainers prefer
  one status per document, part B is moved to a new OEP at that point, unchanged.
  Before acceptance.
- **Q16 — the accuracy of neon's continuum,** which its source does not state.
  *Recommended:* 5 %, the figure the same authors give for the same method on the
  heavier gases, labelled as a choice. Phase 2.

### 14. References

Curated as source records unless marked (the record's id in brackets). Every reference
marked "not yet curated" was read in the group's paper library for this proposal;
reference 22 is held there and was not read.

1. B. L. Henke, E. M. Gullikson and J. C. Davis, "X-ray interactions: photoabsorption,
   scattering, transmission, and reflection at E = 50-30,000 eV, Z = 1-92," *At. Data
   Nucl. Data Tables* **54**, 181 (1993). doi:10.1006/adnd.1993.1013 [henke_1993]
2. W. F. Chan, G. Cooper, X. Guo, G. R. Burton and C. E. Brion, "Absolute optical
   oscillator strengths for the electronic excitation of atoms at high resolution. III.
   The photoabsorption of argon, krypton, and xenon," *Phys. Rev. A* **46**, 149
   (1992). doi:10.1103/physreva.46.149 [chan_1992]
3. W. F. Chan, G. Cooper, X. Guo and C. E. Brion, "Absolute optical oscillator
   strengths for the electronic excitation of atoms at high resolution. II. The
   photoabsorption of neon," *Phys. Rev. A* **45**, 1420 (1992).
   doi:10.1103/physreva.45.1420 [chan_1992_neon]
4. W. F. Chan, G. Cooper, X. Guo, G. R. Burton and C. E. Brion, "Erratum: Absolute
   optical oscillator strengths for the electronic excitation of atoms at high
   resolution. III. The photoabsorption of argon, krypton, and xenon," *Phys. Rev. A*
   **48**, 858 (1993). doi:10.1103/physreva.48.858 [chan_1993_erratum]
5. J. A. R. Samson, Z. X. He, L. Yin and G. N. Haddad, "Precision measurements of the
   absolute photoionization cross sections of He," *J. Phys. B: At. Mol. Opt. Phys.*
   **27**, 887 (1994). doi:10.1088/0953-4075/27/5/008 [samson_1994]
6. W.-C. Liu, *Phys. Rev. A* **56**, 4938 (1997). doi:10.1103/physreva.56.4938
   [liu_1997]
7. M. Puchalski, K. Piszczatowski, J. Komasa, B. Jeziorski and K. Szalewicz,
   "Theoretical determination of the polarizability dispersion and the refractive index
   of helium," *Phys. Rev. A* **93**, 032515 (2016). doi:10.1103/PhysRevA.93.032515
   [puchalski_2016]
8. M. Lesiuk and B. Jeziorski, *Phys. Rev. A* **107**, 042805 (2023).
   doi:10.1103/physreva.107.042805 [lesiuk_2023]
9. A. Kumar and A. J. Thakkar, *J. Chem. Phys.* **132**, 074301 (2010).
   doi:10.1063/1.3315418 [kumar_2010]
10. A. Kramida, Yu. Ralchenko, J. Reader and NIST ASD Team, NIST Atomic Spectra
    Database (version 5.12). doi:10.18434/T4W30F [nist_asd_2026]
11. H.-J. Hagemann, W. Gudat and C. Kunz, "Optical constants from the far infrared to
    the x-ray region: Mg, Al, Cu, Ag, Au, Bi, C, and Al2O3," DESY report SR-74/7
    (Deutsches Elektronen-Synchrotron DESY, Hamburg, May 1974).
    doi:10.3204/pubdb-2018-00701 [hagemann_1974]
12. A. D. Rakić, "Algorithm for the determination of intrinsic optical constants of
    metal films: application to aluminum," *Appl. Opt.* **34**, 4755 (1995).
    doi:10.1364/AO.34.004755 [rakic_1995]
13. E. Shiles, T. Sasaki, M. Inokuti and D. Y. Smith, "Self-consistency and sum-rule
    tests in the Kramers-Kronig analysis of optical data: Applications to aluminum,"
    *Phys. Rev. B* **22**, 1612 (1980). doi:10.1103/PhysRevB.22.1612 [shiles_1980]
14. J. H. Weaver, C. Krafka, D. W. Lynch and E. E. Koch, *Optical Properties of Metals,
    Part II*, Physik Daten / Physics Data Nr. 18-2 (Fachinformationszentrum Energie,
    Physik, Mathematik, Karlsruhe, 1981). [weaver_1981]
15. J. Rife and J. Osantowski, "Extreme ultraviolet optical properties of two SiO2
    based low-expansion materials," *J. Opt. Soc. Am.* **70**, 1513 (1980).
    doi:10.1364/josa.70.001513 [rife_1980]
16. A. Luce, A. Mahdavi, F. Marquardt and H. Wankerl, "TMM-Fast, a transfer matrix
    computation package for multilayer thin-film optimization: tutorial," *J. Opt. Soc.
    Am. A* **39**, 1007 (2022). doi:10.1364/josaa.450928 (not yet curated)
17. E. J. Takahashi, H. Hasegawa, Y. Nabekawa and K. Midorikawa, "High-throughput,
    high-damage-threshold broadband beam splitter for high-order harmonics in the
    extreme-ultraviolet region," *Opt. Lett.* **29**, 507 (2004).
    doi:10.1364/ol.29.000507 (not yet curated)
18. A. Harth, C. Guo, Y.-C. Cheng, A. Losquin, M. Miranda, S. Mikaelsson, C. M. Heyl,
    O. Prochnow, J. Ahrens, U. Morgner, A. L'Huillier and C. L. Arnold, "Compact
    200 kHz HHG source driven by a few-cycle OPCPA," *J. Opt.* **20**, 014007 (2017).
    doi:10.1088/2040-8986/aa9b04 (not yet curated)
19. J. Higuet, H. Ruf, N. Thiré, R. Cireasa, E. Constant, E. Cormier, D. Descamps,
    E. Mével, S. Petit, B. Pons, Y. Mairesse and B. Fabre, "High-order harmonic
    spectroscopy of the Cooper minimum in argon: Experimental and theoretical study,"
    *Phys. Rev. A* **83**, 053401 (2011). doi:10.1103/physreva.83.053401 (not yet
    curated)
20. M. Lesiuk, M. Przybytek and B. Jeziorski, *Phys. Rev. A* **102**, 052816 (2020).
    doi:10.1103/physreva.102.052816 [lesiuk_2020]
21. W. R. Hunter, "Measurement of optical properties of materials in the vacuum
    ultraviolet spectral region," *Appl. Opt.* **21**, 2103 (1982).
    doi:10.1364/ao.21.002103 (not yet curated)
22. K. Schulz, M. Domke, R. Püttner, A. Gutiérrez, G. Kaindl, G. Miecznik and
    C. H. Greene, "High-resolution experimental and theoretical study of singly and
    doubly excited resonances in ground-state photoionization of neon," *Phys. Rev. A*
    **54**, 3095 (1996). doi:10.1103/physreva.54.3095 (in the library; not read for
    this proposal)

## Part II — Implementation record

None yet.

## Part III — History

- 2026-12-18: Drafted.
- 2026-12-18: Tracking issue opened, [#56](https://github.com/LupoLab/optmat/issues/56).
- 2026-12-18: Reviewed, at the draft of commit `a65875b`, by a fresh-context instance of
  Claude Fable 5.2, the drafting model, working read-only and with no knowledge of the
  drafting session. It read the whole of Part I against the acceptance criteria of
  OEP 0, the code and data, the register and the request, and recomputed the numbers:
  2 blocking, 9 major and 13 minor findings and 4 notes. Whether a review by the
  drafting model in a fresh context counts as the AI review that OEP 0 requires is
  left to the maintainers; the header's review fields are unchanged. Part I was
  revised the same day against the findings, each of which was checked against the
  code, the data or the library before it was acted on. The findings, by the
  reviewer's numbers, and the responses:
  - **R1 (blocking).** The uncertainty model was degenerate with the constraint: a
    scale error of the measured continuum cancelled identically, every other error was
    exported to the whole continuum (14 % for xenon to 398 eV from the fill), and the
    quoted sizes were unconstrained. *Accepted.* Reproduced. Section 4.3 is rewritten:
    the static polarizability is a datum in a weighted adjustment, the continuum has an
    energy-dependent correlated error, the lines share the continuum's normalisation,
    and the sizes are recomputed per gas at three energies. Q3 and Q4 changed; Q14 and
    Q16 added.
  - **R2 (blocking).** A roughness factor was written with no source in hand, the
    transmitted amplitude at a rough interface was unspecified ($R + T$ of 0.92 to 0.98
    for a lossless film), an unvalidated factor was the default, and no source was
    identified for nine filter materials. *Accepted.* Section 4.6 no longer gives the
    unsourced factor and defers roughness to a new phase 5; Q8 is withdrawn; phase 4 is
    conditional, per material, on a named source.
  - **R3 (major).** Between the last listed line and the threshold one pseudo-line
    carries 14 to 16 % of the discrete strength, so the real part there is not a model,
    and its position cannot be linearised. *Accepted.* A `series` class (section 4.4);
    the position's effect is evaluated directly (4.3); the 1 % figure is replaced by
    the computed 0.3 %.
  - **R4 (major).** Neon was in no class and returned zero absorption from its
    ionisation energy to 21.6 eV; the model's thresholds were not the curated ones;
    `edge` was undefined. *Accepted.* Reproduced and tracked in
    [#62](https://github.com/LupoLab/optmat/issues/62). Classes are defined from the
    curated thresholds, neon is added, the `averaged` gap extends a resolution width
    above the upper limit, `edge` is deleted, and a row of section 8 forbids a finite
    zero.
  - **R5 (major).** Helium's absorption has an artificial dip 3.9 eV wide at 60 eV, and
    the resonances inside the continua are documented in records already curated.
    *Accepted.* Reproduced (#62). Section 4.4 states the exception to "unchanged
    numbers", leaves the six rows out, and lists the gaps of each gas from the sources.
    Q5 is settled in part.
  - **R6 (major).** The coverage test was undefined: two criteria, validators with no
    uncertainty or not independent, no rule from an unstated level to a standard
    uncertainty, and tests that could not detect a wrong error model. *Accepted.* The
    validators are classified in section 5 with where they stand today; section 8 has
    one criterion; the rule is the datasets' existing one; the ensemble and
    Kramers–Kronig rows are named for what they test.
  - **R7 (major).** The 0.3 % for Henke et al.'s Table III cannot be met with the exact
    Fresnel form, the held files are a later revision, and the silica mirror needs a
    file not held. *Accepted.* Two rows with computed tolerances; silica and four
    further mirrors moved to phase 4; three files added to the request.
  - **R8 (major).** The uncertainty of a filter that the request asks for was not
    delivered and the departure not stated; no model stated an index uncertainty; the
    consumer's planned call defaults to no oxide. *Accepted.* Section 2 states what is
    delivered; section 4.7 defines the film uncertainty and the three kinds of index
    uncertainty; the sensitivities are in the interface, phase 3 and section 8; Q6
    changed. The consumer's signature is for its own proposal to change.
  - **R9 (major).** The evidence does not support a 50 eV floor for scattering-factor
    indices: aluminium's $k$ is 34 to 48 % low from 50 to 72 eV and its real part is
    wrong to about 100 eV. *Accepted.* Recomputed; the floor is dropped for a rule based
    on a held comparison in both $n$ and $k$, and `untested` without one (section 4.7,
    Q11, Q13).
  - **R10 (major).** The filter validation had a free oxide thickness, the alumina table
    had no validator, and the library holds Hunter's review. *Accepted.* The oxide is
    taken from the source or scanned, not adjusted; the alumina table's lack of a
    validator and its assumptions are stated; Hunter was read and is cited as [21], its
    figure a check at most.
  - **R11 (major).** Two unrelated changes in one OEP, and a scope for the mirror
    materials that no phase met. *Accepted in part.* One document is kept, because the
    consumer's proposal maps both requests to it, with the parts reviewed, accepted and
    phased independently (sections 1, 11, 12; Q15). The mirror scope is reduced to the
    ranges held.
  - **R12 (minor).** The registry base class applies a refractivity virial term that
    `ComplexModel` does not. *Accepted.* The entry sets it to zero (section 6) and a
    row of section 8 tests the index at three pressures.
  - **R13 (minor).** The magnetic term was not mentioned and the static-limit row
    failed as written. *Accepted.* Sections 4.2, 6 and 8.
  - **R14 (minor).** The capillary wall is not in the request. *Accepted.* Section 2
    says it is not designed for; it is removed from section 8.
  - **R15 (minor).** Interface details: a module path that does not exist, an unnamed
    second default, energies without units, undifferentiated lines, a finite real part
    with a NaN imaginary part, the derivative test. *Accepted.* Section 6: the path,
    no second default, wavelengths throughout, a `kind` per line, NaN in both parts
    (Q2), and where the derivative is defined.
  - **R16 (minor).** The reason given for no table using the scattering-factor segment
    was not the register's. *Accepted.* Section 3.
  - **R17 (minor).** The Debye–Waller form was attributed to two papers that are
    secondary, with its conditions omitted. *Accepted.* Section 4.6 gives Rife and
    Osantowski's form with their conditions, as a secondary source.
  - **R18 (minor).** The thin-absorber formula was attributed too widely, and one of the
    cited equations is unresolved in the library. *Accepted.* Section 4.5 cites Eq. (44)
    only and marks what is this proposal's.
  - **R19 (minor).** The stability test did not test stability. *Accepted.* The test
    uses a layer beyond the overflow of the matrix product; the claim in 4.5 is
    corrected.
  - **R20 (minor).** Ambiguous density, no unpolarised validator named, no test of the
    relative transmission. *Accepted.* A mass density with a composition; `unpolarized`;
    rows for the phase and for Brewster's angle.
  - **R21 (minor).** Neon's continuum states no uncertainty. *Accepted.* Section 4.3 and
    Q16.
  - **R22 (minor).** "No per-atom quantity gives it" was too strong. *Accepted.* Sections
    4.4 and 11 give the reason that holds.
  - **R23 (minor).** Interpolated sensitivities had no accuracy criterion. *Accepted.*
    Sections 7 and 8.
  - **R24 (minor).** Alternatives not considered. *Accepted.* Section 11 adds the
    weighted adjustment (adopted), a constrained sub-region, the curated line
    positions, the real-part quantity (now recommended, Q12) and a package as a test
    oracle.
  - **R25 (note).** The number 9 is unused, and the proposal for ions will need the
    same record. *Accepted in part.* No OEP 9 exists on any branch of the repository at
    this date. The number 10 is kept because the tracking issue, the pull request and
    the consumer's proposal name it; renumbering is the maintainers' to decide. The
    proposal for ions is named in sections 2 and 3.
  - **R26 (note).** The numbers were computed on a development version, not 0.10.0.
    *Accepted.* Section 2 names the commit. The reviewer's remark on the consumer's
    proposal is passed to it.
  - **R27 (note).** The first example reaches the consumer only through a buffer gas
    and the design tools. *Accepted.* Section 2.
  - **R28 (note).** Extracting eight more mirror tables is a large job on a copy with
    many unresolved cells. *Accepted.* Section 5 limits the extraction to the mirrors
    whose files are held, each table checked against its image.

  Not verified in this revision: the papers of Névot and Croce, Parratt and Abelès,
  which are not in hand; the DESY report itself, of which the library holds the 1975
  Letter and optmat the source record; the content of Schulz et al. [22]. The sizes of
  section 4.3 use the grade limits of TC-7, which are themselves unconfirmed.
