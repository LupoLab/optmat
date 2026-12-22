# OEP 10 — The complex index above the first resonance in the registry, and thin films

| | |
|---|---|
| **OEP** | 10 |
| **Title** | The complex index above the first resonance in the registry, and thin films |
| **Author** | John Travers |
| **Drafting agent** | Fable 5.2 |
| **Status** | In progress |
| **Review status** | Reviewed |
| **Reviewers** | John Travers (human); GPT-6 (AI) |
| **Type** | Feature |
| **Created** | 2026-12-18 |
| **Resolution** | Accepted 2026-12-19 by John Travers, both parts, in [#59](https://github.com/LupoLab/optmat/pull/59). Q1, Q2, Q17 and Q18 are settled as recommended. Q15 does not arise: the whole document is accepted. Q10: the ten further scattering-factor files are redistributed on the same basis as the fifteen held. The other questions are settled in the phases section 13 names. |
| **Requires** | — |
| **Supersedes** | — |
| **Superseded-by** | — |
| **Implementation** | Opus 5.5 (AI), reviewed and integrated by Fable 5.2 (AI), for John Travers. Phase 1 on `feature/oep-0010-euv-registry`; phase 2 on `feature/oep-0010-euv-uncertainty`; phase 3 on `feature/oep-0010-films`; phase 4, in part, on `feature/oep-0010-filter-materials` and `feature/oep-0010-mirrors` |
| **Manual pages** | {doc}`../euv`; {doc}`../gas_models`; {doc}`../films`; {doc}`../metals`; {doc}`../propagation` |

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
     thresholds, the points at which the model is singular, and the intervals in
     which the entry is not a model of the absorption, or holds only a mean over
     unresolved resonances or the background under them;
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

- the numbers of the existing construction unchanged, except where three defects of
  the released model are corrected, which this OEP must not carry into the registry
  (section 4.4);
- a stated uncertainty that is tested against every independent held-out comparison
  (ab initio helium, the higher Cauchy moments), an interval in which a comparison
  fails staying `provisional` with the failure as its reason;
- the stack optics reproducing analytic limits, among them the finite limit at a
  layer's critical angle, and Henke et al.'s grazing-incidence reflectivities [1] to
  a tolerance that is computed, not assumed;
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

A third defect was found while this proposal was revised and is not yet in that issue.
Helium's series of lines stops at $n = 60$, 3.8 meV below the threshold, and nothing
stands for the members above it. The strength left out is $2.5\times10^{-4}$, and
because it lies next to the threshold the real part just above the threshold is too
high: by 0.32 a.u. at 10 meV above it, by 0.037 a.u. at 0.1 eV and by 0.005 a.u. at
25.3 eV, the seventh harmonic of a 343 nm driver (computed, section 4.4).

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
| helium's continued series | one scale on the members above $n = 10$ | a labelled choice, 10 % |
| helium's resonance terms | one scale on the excess strengths of the doubly excited series below 66 eV (section 4.4) | 10 %, labelled as a spread: the two curated compilations [23, 24] differ by 8 % in the sum and by 3 to 10 % row by row |
| helium's second complex | the strength of the six listed resonances from 71.2 to 72.5 eV, present or absent | a bound: uniform between nothing and the whole (section 4.4) |
| the position of the pseudo-line | anywhere from the last listed line to the first threshold | uniform over that interval; integrated by quadrature, not linearised (below) |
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

and the same for the imaginary part, with $b$ replaced by $b + m_\mathrm{pos}$ as
defined next.

**The position of the pseudo-line.** Its effect is one-sided and not linear, because
the pseudo-line sits near the top of its interval, so it is not one of the linear
ingredients: it is in neither $\Sigma$ nor $V$. It is carried through the same
estimator by integration over its stated distribution. For a position $x$, uniform
between the last listed line and the first threshold, the estimate moves by

$$
\delta(\omega; x) = \alpha(\omega; x) - \alpha(\omega; x_0)
 - K(\omega)\,[S(-2)(x) - S(-2)(x_0)],
$$

with $x_0$ the position the model uses. The second term is the static readjustment:
moving the pseudo-line changes $S(-2)$ (by $+0.028$ to $-0.003$ a.u. across argon's
interval), and the datum takes that change back out of the continuum. It is counted
once, here, and nowhere else. A Gauss–Legendre rule in $x$ gives the mean
$m_\mathrm{pos}(\omega) = \langle\delta\rangle$ and the covariance
$C_\mathrm{pos}(\omega, \omega') = \langle\delta\,\delta'\rangle -
\langle\delta\rangle\langle\delta'\rangle$, with their signs, between the two parts
and between any two frequencies, on either side of the pole. Then $u_\mathrm{pos}^2 =
C_\mathrm{pos}(\omega, \omega)$, and the mean is a known offset of the central value,
like $b$, with which it is counted.

For the factor $1/(x^2 - \omega^2)$ alone, with argon's interval of 15.19 to
15.7596 eV, a position of 15.70 eV and $\omega = 20$ eV, the standard deviation over
the uniform distribution is $1.98\times10^{-4}$ eV$^{-2}$ and the mean lies
$2.8\times10^{-4}$ eV$^{-2}$ from the value at 15.70 eV. The larger excursion to the
ends divided by $\sqrt3$, $3.50\times10^{-4}$ eV$^{-2}$, is close to the root mean
square about the off-centre position ($3.41\times10^{-4}$) and is not the standard
deviation of the stated distribution, so it is not used. For the whole response of
argon's real part the quadrature gives a standard deviation of 0.21, 0.020 and 0.0019
a.u. and a mean of $+0.31$, $+0.028$ and $+0.0025$ a.u. at 17, 20 and 50 eV. Far from
the threshold nearly all of it is the static readjustment.

The covariance between the two parts, and between two frequencies, is the sum over the
linear ingredients with the two sets of sensitivities, plus $C_\mathrm{pos}$. The
components are returned, not only the sums: each $u_j D_j(\omega)$, the offset $b +
m_\mathrm{pos}$, and for the position one component for each node of the rule,
$\sqrt{w_k}\,[\delta(\omega; x_k) - m_\mathrm{pos}(\omega)]$, whose products summed
over the nodes are $C_\mathrm{pos}$. A consumer that integrates along a gas column or
solves for a phase-matching pressure needs the correlation between harmonics.

**Sizes.** Computed for this proposal with the ingredients of the table as they are
curated today, the grade limits of TC-7, $\ell = 1$, and helium's corrections of
section 4.4 (neon's changes nothing at this precision). They are an illustration of
the method, to be replaced by phase 2's curated inputs. The lowest energy of each row
is chosen outside the `averaged` gaps of section 4.4 that are listed today. The rows
of neon, argon, krypton and xenon were computed with the position of the pseudo-line
treated by its two excursions; with the quadrature above the position's part changes
(for argon it stays 0.035 a.u. at 20 eV and rises from 0.0002 to 0.0031 a.u. at
50 eV), and no figure of the table changes at the precision printed.

| Gas | Energies, eV | $u(\operatorname{Im}\alpha)/\operatorname{Im}\alpha$ | $u(\operatorname{Re}\alpha)$, a.u. | $\operatorname{Re}\alpha$, a.u. |
|---|---|---|---|---|
| He | 30, 50, 100 | 0.4 %, 0.9 %, 1.8 % | 0.008, 0.003, 0.001 | $-0.76$, $-0.56$, $-0.17$ |
| Ne | 25, 50, 100 | 2.8 %, 3.0 %, 4.8 % | 0.12, 0.049, 0.013 | $+1.91$, $-0.51$, $-0.45$ |
| Ar | 20, 50, 100 | 2.0 %, 4.4 %, 5.0 % | 0.47, 0.030, 0.007 | $+1.35$, $-2.26$, $-0.47$ |
| Kr | 20, 50, 100 | 3.4 %, 4.6 %, 4.8 % | 0.56, 0.049, 0.014 | $-6.10$, $-2.73$, $-0.30$ |
| Xe | 17, 50, 100 | 4.4 %, 4.9 %, 4.9 % | 1.0, 0.052, 0.043 | $-14.7$, $-1.68$, $-0.46$ |

- The absorption is known best near the threshold, where $S(-2)$ has leverage, and no
  better than its source far from it.
- With $\ell$ between 0.3 and 3 the argon figures at 20 eV run from 2.6 to 1.7 % and
  from 0.62 to 0.38 a.u., and helium's at 50 eV from 1.3 to 0.6 %. As a pure scale
  error ($\ell \to \infty$) the absorption would be stated to 0.2 to 0.5 % (He), 1.2 %
  (Ne), 1.6 % (Ar), 3.1 % (Kr) and 4.4 % (Xe) at every energy.
- The fill contributes 0.3 % (Ar), 0.6 % (Kr) and 0.4 % (Xe) to the absorption at
  100 eV, and what it does contribute it contributes where it is: just above the
  valence limits the real part is uncertain by 1.3 a.u. at 17.0 eV in argon
  ($\operatorname{Re}\alpha = 7.6$), 2.7 at 15.7 eV in krypton (5.3), 4.0 at 14.5 eV in
  xenon ($-4.9$) and 0.30 at 22.7 eV in neon (2.5), from the fill, the pseudo-line and
  the continuum next to them. In helium the real part is uncertain by 0.021 a.u. at
  25.3 eV ($\operatorname{Re}\alpha = -0.33$), nearly all of it from the scale of
  the continued series.
- The difference $b$ of the central value is at most 2.2 % of the absorption (neon at
  100 eV), 1.4 % for argon, 0.5 % for krypton, 0.1 % for helium and 0.04 % for xenon,
  and at most 0.20 a.u. in the real part (krypton at 15.7 eV).
- The measured distributions agree with $\alpha_0$ before any adjustment: $[\alpha_0 -
  S(-2)]/\sqrt V$ is $+0.4$ (He), $+1.2$ (Ne), $-0.4$ (Ar), $-0.1$ (Kr) and $0.0$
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
thresholds [10], not the first energy of the continuum data. A gap is a closed
interval: a frequency exactly on the boundary between a gap and a qualified interval
belongs to the gap, and one on the boundary between two gaps belongs to the one that
returns less (`series` and `lines` before `averaged`).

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
- **`averaged`.** Where resonances exist that the data do not resolve. Both parts are
  returned and flagged, and the gap states which of two things its absorption is.
  - *A band mean* (`mean`). The integral of the returned density over the gap is the
    atom's integrated strength there, within the stated uncertainty: the tabulated
    points are themselves averages over the structure at the resolution of the
    measurement, or a mean is assumed and labelled as such. The absorption is right
    for a band that is wide compared with the structure and optically thin, and the
    real part outside the gap contains the strength. Inside the gap neither part says
    anything about one resonance.
  - *A background* (`background`). The returned density is the smooth continuum under
    resonances that the tabulation does not sample. It is right between the
    resonances and wrong at each of them, and its integral over the gap is smaller
    than the atom's by the resonances' excess strength, which the gap records with
    its dataset. Where that strength enters the model as resonance terms (below) the
    real part outside the gap contains it; where it does not, the gap says so and the
    omission is a component of the uncertainty.

  The uncertainty stated in a gap is that of the mean or of the background, as the
  gap says. The gaps, each widened by the resolution of the tabulation (1 eV full
  width for the Chan et al. continua [2, 3]), the margin to be fixed in phase 1:

  | Gap | Interval, eV | Absorption supplied | Excess strength of the listed resonances |
  |---|---|---|---|
  | Between and just above the valence limits, where the autoionising series is replaced by a flat fill (TC-99) and the first tabulated points are averages across it: from the first threshold to the upper limit and one resolution width beyond | Ne 21.56 to 22.66; Ar 15.76 to 16.94; Kr 14.00 to 15.67; Xe 12.13 to 14.44 | band mean: assumed below the first measured point (the fill), measured at 1 eV resolution above it | none listed |
  | The resonances inside the continua of Chan et al., which their tables average at 1 eV resolution: neon's $2s \to np$ series [3], and the resonances that precede the inner-valence edge in argon, krypton and xenon [2] | Ne 45.0 to 48.0; Ar 26 to 29.2; Kr 24.5 to 27.5; Xe 20.5 to 27.4 | band mean, measured | none listed |
  | Helium's doubly excited series below the $N = 2$ threshold of He⁺ (65.40 eV): the six measured points at 60.19 to 65.40 eV lie in the resonances and are left out (below) | He 59.0 to 66.0 | background | $6.36\times10^{-3}$ in twelve rows, 60.151 to 65.263 eV [23], 7.4 % of the background's integral over the gap; carried as resonance terms |
  | Helium's series below the $N = 3$ threshold of He⁺ (72.96 eV): the measured points at 71, 72 and 73 eV are kept and show no structure | He 71.0 to 73.0 | background | $2.4\times10^{-4}$ in six rows, 71.225 to 72.549 eV [23], 1.5 % of the integral over the gap; not added (below) |
  | Inner-shell thresholds inside the measured range, where the tabulation steps over the structure at the edge | listed in phase 1 from the sources; no energy is stated here | to be stated per gap | to be stated per gap |

  The thresholds of He⁺ are computed here from the curated ionisation energies with
  the hydrogenic levels of the ion. The series below its higher thresholds (75.60 eV
  for $N = 4$, up to double ionisation at 79.01 eV) are in no curated record; phase 1
  either lists them or extends the second helium gap to 79.01 eV (Q5).

Below the lowest line the entry evaluates and is outside its intervals: the fitted
models are better there ({doc}`../euv`), and the warning says so. Above the last
measured energy the values are those of the scattering factors and are outside the
intervals.

**Singular points.** The model is a sum of poles and a principal-value integral over
a density tabulated at discrete energies, and it is singular at three kinds of point.
With $g$ the density, $a$ the point and $\omega \to a$:

| Point | $\operatorname{Im}\alpha$ | $\operatorname{Re}\alpha$ | $d\operatorname{Re}\alpha/d\omega$ |
|---|---|---|---|
| A pole: a line, a continued member, the pseudo-line, a resonance term | no contribution | a simple pole, $f/[2a(a-\omega)]$ | a double pole |
| A step of the density: the onset at the first energy of the continuum, and any discontinuity of the tabulation | jumps by $\pi\,\Delta g/2a$ | diverges logarithmically, as $(\Delta g/2a)\ln[2a/\lvert\omega - a\rvert]$, from both sides | a simple pole, $-\Delta g/[2a(\omega - a)]$ |
| A knot of the tabulation, where the density is continuous and its slope jumps by $\Delta g'$ | continuous, with a kink | finite and continuous | diverges logarithmically, as $(\Delta g'/2a)\ln[2a/\lvert\omega - a\rvert]$ |

The middle row is written for a density that is constant on each side; the last for
one that is linear on each side. Both were checked against the closed forms of a
constant density and of a linear ramp on an interval (section 8).

The poles belong to the model. The step at the onset is an artefact of how the model
ends its series. In the atom the strength of a Rydberg series per unit energy joins
the continuum's density at the threshold, so the real part averaged over the lines is
smooth through it. In the model the series stops short and the continuum starts with
a step, and the two do not cancel: the released helium model gives
$\operatorname{Re}\alpha = +0.17$, $+1.4$ and $+3.6$ a.u. at 10, 1 and 0.1 meV above
the threshold, where a series continued to the threshold gives $-0.15$ a.u. at 10 meV
(computed). What the entry does about each:

- *The onset.* Helium's series is continued to the threshold (the third correction
  below), which moves the step into the `series` gap. In neon, argon, krypton and
  xenon the pseudo-line holds the whole unlisted strength at one energy, so the
  logarithm at the onset stays; it lies on the boundary between the `series` gap and
  the `averaged` gap above it, and the uncertainty of the real part in that gap
  carries it through the position of the pseudo-line (section 4.3), growing without
  bound towards the threshold.
- *Exactly at a pole or a step,* the complex value, the real part and the frequency
  derivative are NaN, the uncertainty is infinite, and the point is not supported.
  The comparison is with the stored position, bit for bit, so a grid point that
  coincides with a threshold or a line is caught.
- *Next to a pole or a step,* the values are returned as computed, large and finite.
  They are never inside a qualified interval: every pole and every step lies in a
  gap or on its boundary, a boundary belongs to its gap, and a qualified interval
  begins a guard above the step it follows and ends a guard below one that follows
  it. The guard is the distance at which what
  remains of the artefact is below 1 % of the stated uncertainty of the real part.
  For helium, with the series continued to $n = 3000$, it is about 10 meV; its value
  is fixed in phase 1 (Q18). For the other gases the `averaged` gap above the first
  threshold is more than 1 eV wide and already contains it.
- *Exactly at a knot,* the value and its uncertainty are finite and are returned. The
  derivative is returned as the mean of the derivatives at relative distances
  $\pm\eta$ from the knot, and within that distance of a knot the same mean is used,
  so the logarithm is bounded by its value at $\eta$. With $\eta = 10^{-6}$ that is 14
  times $\Delta g'/2a$. On the released tables, at the knots from 2 eV above the
  threshold to 150 eV, the median of that bound is 0.2 of the derivative itself for
  helium and 0.6 to 2.9 for the other gases, whose tables are printed to two or
  three digits (computed). The pointwise derivative of the real part is therefore a
  property of the interpolation as much as of the atom, and it means something only
  on a frequency scale no finer than the tabulation. It is defined and tested as
  above; $\eta$, and whether the derivative should instead come from an interpolant
  with a continuous slope, are Q18. A knot stays inside its qualified interval.
- The list of singular points, with the kind of each, is part of the structure record
  (section 6), so a consumer can test its grid against it without evaluating.

**Three corrections to the released numbers.** The registry entry and `euv_model`
share one distribution, so both change, in the same release, with a release note.
The first two are tracked in [#62](https://github.com/LupoLab/optmat/issues/62); the
third is to be added to it.

- *Neon.* The continuum starts at the curated first threshold, 21.5645 eV, with the
  first tabulated density carried down to it, as the configurations of argon, krypton
  and xenon already do. Today $\operatorname{Im}\alpha$ is exactly zero from 21.5645 to
  21.6 eV. The factor changes from 1.0543 to 1.0525, the absorption by $-0.17$ % where
  it is measured, and the real part by 0.006 a.u. at 30 eV and less above. For the
  other gases the same rule moves the threshold by 0.4 meV or less and the absorption
  by less than 0.01 %.
- *Helium, the resonance region.* The six rows at 60.19 to 65.40 eV of the
  continuum's dataset are measured points inside the doubly excited resonances, the
  first of them (0.55 Mb) in the window of the first resonance; its neighbours are
  1.56 Mb at 59 eV and 1.22 Mb at 62.87 eV. Interpolation makes a window some tens of
  meV wide into a dip from 59.0 to 62.9 eV. The model leaves the six rows out and
  interpolates from 59 to 66 eV; the dataset is not changed. That interpolant is a
  background, and by itself it would leave the series' strength out of the model: it
  integrates to 0.0860 over the gap, and the listed resonances add
  $6.36\times10^{-3}$ [23]. The strength is therefore carried as *resonance terms*:
  poles at the twelve tabulated positions with the tabulated excess strengths, in
  the sum rules and in the real part, with no absorption. What supports this, and
  what does not:
  - Samson et al. print their own integrated strength from 24.6 to 120 eV,
    $1.4194 \pm 0.021$ (their Table 3, recorded in the source record and not
    extracted). Their tabulated points integrate to 1.392 with the six rows, to
    1.413 without them and to 1.419 with the excess strengths added (computed, with
    the model's interpolation).
  - $S(0)$ is 1.979 as released, 1.992 with the rows left out and 1.995 with the
    resonance terms and the third correction, against 2.
  - The excess strengths are a compilation's values, taken from two works that are
    not in the library (`use = "reproduced"`), which the data rules admit when the
    original is not held. The other curated compilation [24] gives
    $5.8\times10^{-3}$ for the nine members it lists, 8 % less than the same nine
    here; the terms carry 10 % for that (section 4.3).
  - Not checked: the samples kept at 59 and 66 eV are measured totals and contain
    whatever the wings of the resonance profiles contribute there, while an excess
    strength is defined against a smooth continuum by its compiler. The widths and
    profile indices are not curated, so the overlap is not computed. Phase 1 checks
    it against the primary papers before the terms are added (Q17).

  The terms alone move the real part outside the gap by $+0.002$, $+0.003$,
  $+0.005$, $+0.008$, $+0.016$ and $+0.029$ a.u. at 30, 40, 50, 55, 58 and 59 eV, and
  by $-0.009$, $-0.004$ and $-0.001$ a.u. at 66, 70 and 80 eV, against a stated
  uncertainty of 0.003 a.u. at 50 eV. An interpolant without them would be wrong by
  more than its uncertainty on both sides of the gap.
- *Helium, the second complex.* The six rows at 71.225 to 72.549 eV are not added,
  because the measured points at 71, 72 and 73 eV are kept and may already contain
  part of that strength: their second differences are within the rounding of the
  three printed digits, so nothing shows at the 0.3 % level, and one resonance is
  listed 3 meV from the point at 72 eV. The interval is a `background` gap, and the
  whole of the listed strength is a bound on what is missing: 1.5 % of the
  absorption averaged over the gap, and in the real part $+0.0007$ a.u. at 70 eV,
  $+0.0022$ at 71 eV, $-0.0014$ at 73 eV, $-0.0004$ at 75 eV and less than 0.0002
  a.u. below 66 eV. It enters the uncertainty as a bound, read as a uniform
  distribution between nothing and the whole.
- *Helium, the series.* The listed lines end at $n = 10$ and the continuation stops
  at $n = 60$, 3.78 meV below the threshold. The continuation's strength per unit
  energy matches the continuum's density at the threshold to 0.04 %, so the members
  above $n = 60$ hold $2.53\times10^{-4}$ that the model lacks. The series is
  continued until what is left out changes the real part at the lower edge of the
  first qualified interval by less than 1 % of its uncertainty ($n = 3000$ in the
  figures here). The real part falls by 0.32 a.u. at 10 meV above the threshold, by
  0.037 a.u. at 0.1 eV, by 0.005 a.u. at 25.3 eV and by 0.0006 a.u. at 30 eV, and
  $S(-2)$ gains $3.1\times10^{-4}$ a.u. before the constraint.

  With the three helium changes together the factor goes from 1.0117 to 1.0036
  (1.0058 with the rows left out, 1.0041 with the resonance terms as well) and
  $S(0)$ from 1.979 to 1.995. The absorption changes by $-0.8$ % outside the first
  gap and by up to a factor 2.6 inside it. The real part changes by $-0.30$,
  $-0.064$ and $-0.016$ a.u. at 24.60, 24.69 and 25.30 eV, by $-0.001$ a.u. at 27 eV,
  by $+0.007$, $+0.013$, $+0.020$, $+0.033$ and $+0.070$ a.u. at 30, 40, 50, 55 and
  58 eV, by $+0.14$ a.u. at 59 eV, and by $-0.034$, $-0.016$ and $-0.002$ a.u. at 66,
  70 and 100 eV. Against Liu's ab initio values [6] the real part then differs by
  $+0.004$, $-0.006$, $-0.008$, $-0.007$, $-0.002$, $0.000$, $+0.008$ and $+0.006$
  a.u. at 27, 30, 35, 40, 45, 50, 55 and 58 eV, where the released model differs by
  up to $-0.026$ and by $-0.064$ at 58 eV; the absorption agrees within 1.3 %.
  Without the resonance terms the differences from 30 eV up are $-0.008$, $-0.011$,
  $-0.010$, $-0.006$, $-0.005$, $0.000$ and $-0.011$ a.u.: the terms bring the model
  closer at six of the eight energies, leave 27 eV as it was and take 55 eV farther.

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

**At a layer's critical angle.** The recursion above defines the result but is not
how it is computed, because it fails where $\kappa_j = 0$ in a layer. A transparent
film of index $1/2$ and thickness $\lambda/4$ in vacuum at $\sin\theta_0 = 1/2$ has
$\kappa_1 = 0$, $r_{01} = 1$, $r_{12} = -1$ and $e^{2i\phi_1} = 1$ for both
polarisations, and both amplitudes are $0/0$; within $10^{-14}$ of that angle in
$\sin^2\theta_0$ the recursion loses seven digits (computed). The physical limit is
finite. The computation carries the admittance $Y_j$ seen at the top of layer $j$
and the ratio of the field at its bottom to the field at its top, written with
functions that are entire in $\kappa_j^2$:

$$
Y_{m+1} = \xi_{m+1}, \qquad
Y_j = \frac{\tfrac12(1+E_j)\,Y_{j+1} - i\,(\kappa_j^2/c_j)\,k_0 d_j\,\psi_j}
           {\tfrac12(1+E_j) - i\,c_j\,k_0 d_j\,\psi_j\,Y_{j+1}}, \qquad
r = \frac{\xi_0 - Y_1}{\xi_0 + Y_1},
$$

$$
t = \frac{2\xi_0}{\xi_0 + Y_1}\prod_{j=1}^{m}
    \frac{e^{i\phi_j}}{\tfrac12(1+E_j) - i\,c_j\,k_0 d_j\,\psi_j\,Y_{j+1}},
\qquad E_j = e^{2i\phi_j}, \quad \psi_j = \frac{e^{2i\phi_j} - 1}{2i\phi_j},
$$

with $c_j = 1$ for s and $n_j^2$ for p, so that $\xi_j = \kappa_j/c_j$. Here
$\tfrac12(1+E_j) = e^{i\phi_j}\cos\phi_j$ and $\psi_j = e^{i\phi_j}\sin\phi_j/\phi_j$;
$\psi_j$ is evaluated from its series for small $\lvert\phi_j\rvert$ and tends to 1.
Only decaying exponentials appear, as before, and nothing is divided by $\kappa_j$
or by $\xi_j$. Where no $\kappa_j$ vanishes it is the same result as the recursion
above: over 2000 random absorbing stacks of one to four layers the two differ by
$2\times10^{-15}$ at most (computed). For one transparent film in vacuum at its
critical angle it gives

$$
T = \frac{1}{1 + (k_0 d\,\xi_0\,c/2)^2}, \qquad R = 1 - T,
$$

which is 0.6836963 for s and 0.9718977 for p in the example above. The sensitivities
of section 4.7 are finite at a layer's critical angle for the same reason. At the
critical angle of the exit medium $\xi_{m+1}$ itself vanishes, $T = 0$, and the
sensitivities have the square-root singularity that total reflection has.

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

The phase has the same factor. In vacuum $\kappa_j = \sqrt{n_j^2 - \sin^2\theta_0} =
\cos\theta_0 + (n_j - 1)/\cos\theta_0 + O[(n_j - 1)^2/\cos^3\theta_0]$, so the
transmission relative to the same thickness of vacuum is $\exp[i k_0 \sum_j (n_j - 1)
d_j/\cos\theta_0]$ to first order, for both polarisations: a phase $k_0
\operatorname{Re}(n_j - 1)\,d_j/\cos\theta_0$ and the attenuation above. The expansion
is in $(n_j - 1)/\cos^2\theta_0$, not in $n_j - 1$, so it is not uniform towards
grazing incidence: for $n - 1 = -10^{-3}$ the phase is 0.15 % from the limit at 60°
and 1.6 % from it at 80° (computed).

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
- the excess oscillator strengths of helium's doubly excited series, in two
  compilations: eighteen rows from 60.151 to 72.549 eV reproduced from works that are
  not in the library [23], and nine rows of the first series derived from profile
  parameters [24], held as a check;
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
- *Helium's resonances (phase 1):* the primary measurements of the doubly excited
  series behind the two compilations, with the widths and profile indices of the
  resonances, for the check of section 4.4 and for the series below the higher
  thresholds of He⁺.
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
| $S(0)$ against $Z$ (1.995 for helium after its corrections; 9.72, 18.51, 34.51 and 50.85 for Ne to Xe as released) | the total strength | not for neon, whose continuum is normalised to a sum rule | none; reported |
| Samson et al.'s printed strength of helium from 24.6 to 120 eV, $1.4194 \pm 0.021$ [5] | the continuum with its resonance terms, before the constraint | no: the same measurement | its own; reported |
| Henke et al.'s $f_1$ for the gases above 70 eV | the real part | not above the join, where it is the transform of the same $f_2$ | none; reported |
| the fitted models below the first line | the static limit and the dispersion | not in the static limit, which is $\alpha_0$ by construction | reported |
| Henke et al.'s Table III | the stack optics | yes | computed (section 8) |
| measured foil transmittances | the filter materials | yes | the measurement's |

Where the independent validators stand today, with the illustrative inputs of 4.3 and
helium's corrections of 4.4 (the criterion is in section 8):

- Liu, real part: inside twice the model's uncertainty at seven of the eight
  energies; a ratio of 2.7 at 55 eV, and the next largest 1.97 at 58 eV, 1 eV below
  helium's first gap. Imaginary part: inside at seven, with a ratio of 2.2 at 45 eV.
  The comparison depends on the correlation length: with $\ell = 0.3$ the largest
  ratios are 2.01 (real part, 55 eV) and 1.6 (imaginary part, 45 eV); with $\ell = 3$
  the real part is outside at 40, 55 and 58 eV and the imaginary part at 45 eV. Without the resonance terms the real part's
  ratio at 58 eV is 4.6 and at 40 eV 2.1.
- Helium's $S(-4)$ and $S(-6)$ are 0.0013 and 0.0016 above the ab initio values, for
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

k = m.support(wl)                       # evaluates no polarizability, warns of nothing
k.qualified                             # bool: strictly inside a qualified interval
k.kind                                  # "qualified", "averaged", "series", "lines", "outside"
k.absorption                            # "model", "mean", "background" or "none"
k.singular                              # bool: exactly on a pole or a step of the density

u = m.polarizability_uncertainty(wl)    # phase 2
u.real, u.imag                          # standard uncertainties, C m^2/V
u.correlation                           # between the two parts, per wavelength
u.components                            # name -> complex component, per wavelength
u.offset                                # the known offset of the central value, complex
u.correlation_length                    # the value of ell used

s = gm.spectral_structure("Ar")         # evaluates nothing, warns of nothing
s.first_resonance                       # the lowest listed line
s.thresholds                            # each limit of the ion
s.lines                                 # every pole of the model, with its kind
s.singular_points                       # every pole, step and knot, with its kind
s.gaps                                  # the same tuple as m.gaps
s.digest
```

- Every position in the record is a vacuum wavelength in metres, with the dataset it
  comes from and that dataset's uncertainty.
- A line has a position, a strength, its dataset and a `kind`: `measured`, `continued`
  (helium's members above $n = 10$, extrapolated), `pseudo` (the pole that stands for
  the unlisted members, whose position is not a line position) or `resonance` (a
  resonance term above the threshold, which carries an excess strength and no
  width). `first_resonance` is the lowest listed line whatever its strength: for
  helium the intercombination line at 20.964 eV, and the `lines` gap starts there.
- A `Gap` has `lower` and `upper` (vacuum wavelength, m), `kind` (`lines`, `series`
  or `averaged`), `real_part` (whether the real part is given), `absorption` (`none`,
  `mean` or `background`, section 4.4), `excess_strength` (for a `background` gap:
  the summed excess oscillator strength of the listed resonances, its dataset, and
  whether it is in the model as resonance terms), `reason` and the dataset or source
  record it rests on. It is closed: both ends belong to it. It is frozen and has no
  register number in its text
  ([#50](https://github.com/LupoLab/optmat/issues/50)).
- `support` is the mask a propagation needs before it uses a coefficient. `qualified`
  is true only strictly inside a qualified interval, so it is false on every boundary,
  in every gap, at every pole and step and within the guard above a step (section
  4.4). `absorption` says what the imaginary part is at that frequency: the model's,
  a band mean, a background, or nothing. `singular` marks a frequency that equals a
  stored pole or step bit for bit; there the complex value, the real part and the
  derivative are NaN and the uncertainty is infinite. Only where `qualified` is true
  is optmat's stated uncertainty an uncertainty of the atom's response at that
  frequency. What a `mean` or a `background` is worth to a consumer that reports a
  flux is the consumer's decision.
- A singular point has a position, a `kind` (`pole`, `step` or `knot`) and the
  dataset it comes from.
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
  distribution, so the corrections of section 4.4 reach both.
- The value is the refractive polarizability, with the magnetic term of section 4.2,
  as for the other registry models.
- A dense state is not refused, and nothing beyond Lorentz–Lorenz is applied to it:
  the entry sets the refractivity virial ratio of the base class to zero and records
  that in its identity, because the ratio is curated at optical wavelengths. For argon
  the term would change $n - 1$ by $2\times10^{-5}$ of itself at 1 atm and $9\times10^{-4}$
  at 50 bar.
- The frequency derivative is defined inside the qualified and `averaged` intervals
  and is NaN in a `lines` or `series` gap. Section 4.4 gives its behaviour at each
  kind of singular point and what is returned there: NaN at a pole or a step, where
  the value itself is singular, and at a knot of the tabulation, where the value is
  finite and the derivative of the real part diverges logarithmically, the mean of
  the two sides at a stated relative distance.
- `u.components` holds one signed component for each linear ingredient and one for
  each node of the quadrature over the pseudo-line's position (section 4.3); the sum
  of the products of the components at two frequencies is their covariance. `u.offset`
  is $b + m_\mathrm{pos}$, which is counted in `u.real` and `u.imag` and is fully
  correlated between frequencies with its sign.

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
  covariance of 4.3 between the nodes. The position of the pseudo-line is not one of
  them: it is integrated by a Gauss–Legendre rule over its interval, one distribution
  per node (64 nodes in the figures of 4.3; phase 2 takes the smallest rule that
  reproduces them to 1 % of the stated uncertainty).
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
qualified intervals, between the tabulated energies. The released quadrature
interpolates the density on its own grid of 20 000 points, which rounds every knot
over about $10^{-3}$ in relative energy (the onset alone is taken analytically); the
vectorised quadrature of phase 1
integrates each tabulated segment in closed form or with the singular term taken out,
so that the behaviour of section 4.4 at the singular points is the model's and not
the grid's.

**The singular points.** Each pole, step and knot is stored once, as the vacuum
wavelength and the energy that the configuration gives, and a frequency is compared
with the stored value bit for bit. The guard above a step and the distance $\eta$ of
the derivative at a knot are data of the configuration, not constants of the code.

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

**Data format.** The EUV configuration files gain a table of gaps (with the kind of
absorption each supplies and, for a background, its excess strength and dataset) and
a table of uncertainty inputs, each entry naming its dataset. They may name rows of
a continuum dataset that the model leaves out and a dataset of resonance terms
(helium), and they state how far a continued series runs. A new `films.toml` under the solid data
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
| Helium's integrated strength | the continuum from 24.6 to 120 eV before the constraint, with the six rows left out and the resonance terms added, against Samson et al.'s printed $1.4194 \pm 0.021$; the integral of the interpolant over 59 to 66 eV against the same integral plus the listed excess strength | the printed uncertainty; the second is an identity of the record, exact |
| Helium's series | the real part at the lower edge of the first qualified interval and at 0.1 eV and 0.72 eV above the threshold, against a series continued ten times further | 1 % of the stated uncertainty of the real part at each |
| The quadrature | $\operatorname{Re}\alpha$ recomputed from the returned $\operatorname{Im}\alpha$ and the lines by an independent quadrature | the quadrature's convergence, measured by halving the grid. A regression test, not a validation |
| The static limit | $\alpha(0) - \chi_0$ against the target of the constraint | the solver's tolerance (TC-736) |
| The structure record | the lowest line and the thresholds against the curated level and ionisation-energy datasets; the first energy of each continuum against the first threshold | exact: the same datasets |
| The classes | every frequency from the lowest line to the last measured energy in exactly one class; NaN across every `lines` and `series` gap; no finite zero of $\operatorname{Im}\alpha$ above the first threshold, on a 1 meV grid; a frequency exactly on each boundary, and the floating-point numbers next to it on both sides, in the class section 4.4 gives them, with `support().qualified` false on the boundary | exact |
| Helium's resonance regions | $\operatorname{Im}\alpha$ decreasing across 59 to 66 eV and across 71 to 73 eV; both gaps `background` with their excess strengths; the real part at 58 and 66 eV less that of the same model without the resonance terms, against the sum of the pole terms and the change of the constrained continuum | exact; rounding |
| Singular points, analytic | the quadrature on a constant density on an interval and on a linear ramp, against their closed forms: the logarithm of the real part on both sides of the step and the pole of its derivative; the finite, continuous real part at the foot of the ramp and the logarithm of its derivative | rounding, at relative distances from $10^{-2}$ to $10^{-12}$ |
| Singular points, the entries | for every stored pole, step and knot of every gas: the value, the derivative, the uncertainty and `support` at the stored position and at the floating-point numbers next to it on both sides | exact: NaN, infinite uncertainty and `singular` at a pole or step; finite values and the stated derivative at a knot; `qualified` false throughout the guard |
| A grid that hits a boundary | a frequency grid of a discrete Fourier transform constructed so that one bin equals a threshold, one the edge of an `averaged` gap and one a knot | no bin on a threshold or on the edge of a gap is `qualified`; the bin on the knot is, with a finite value |
| The sensitivities | each $a_j$, $g_j$ and $K$ against rebuilt distributions; the sum of squared components against $a^{\mathsf T}\Sigma a - (a^{\mathsf T}\Sigma g)^2/V$ | second order in the step; rounding |
| The linearisation against an ensemble drawn from the same prior | $u(\operatorname{Re}\alpha)$, $u(\operatorname{Im}\alpha)$ | the ensemble's sampling error. It tests the arithmetic, not the error model |
| The pseudo-line's position | the mean, the variance and the covariance between two frequencies, one below the lowest line and one above the threshold, from the quadrature against an ensemble that draws the position uniformly and rebuilds and constrains the model each time; the factor $1/(x^2 - \omega^2)$ alone against its closed-form moments | the ensemble's sampling error, which also shows whether the change of $S(-2)$ is counted once; rounding for the closed form |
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
| Stack optics, a layer's critical angle | one transparent film in vacuum with $\kappa = 0$ exactly, both polarisations and from both sides, against $T = 1/[1 + (k_0 d\,\xi_0 c/2)^2]$ (0.6836963 and 0.9718977 for index $1/2$, thickness $\lambda/4$, $\sin\theta_0 = 1/2$); the same film with $\sin^2\theta_0$ displaced by $\pm10^{-6}$, $\pm10^{-10}$ and $\pm10^{-14}$, against a 50-digit evaluation; a layer with $\kappa = 0$ inside a stack of five absorbing layers, against the 50-digit product of matrices written with $\sin\phi/\phi$; $R + T = 1$ where every index is real | rounding. A random angle does not find this case, so it is constructed |
| Thin-absorber limit | $T$ against the exponential law for $\lvert n - 1\rvert \to 0$, and the phase of the relative transmission against $k_0\operatorname{Re}(n - 1)\,d/\cos\theta_0$, at normal incidence and at 60°, both polarisations | second order in $(n - 1)/\cos^2\theta_0$, computed at each angle |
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
  gaps per gas and what each supplies, the singular points and what is returned at
  and next to them, the support mask, the structure record, the uncertainty and its
  components with a table per gas and interval for three correlation lengths; the
  comparison with each validator; the three corrections.
- {doc}`../gas_models`: `euv/<gas>` in the lists, and how it relates to `fit/<gas>`.
- A new manual page, "Films, filters and mirrors": the stack optics and its
  conventions (including the sign of $r_p$), the form in which it is computed and its
  limit at a layer's critical angle, the sensitivities and the uncertainty,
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
  less than 0.01 % of the absorption. Helium's change is the largest: $-0.8$ % in the
  absorption and up to $+0.07$ a.u. in the real part below the first gap. In a `lines` or `series` gap the registry entry
  returns NaN where `ComplexModel` returns a zero imaginary part: the two differ there
  by design, and the manual says so.
- No stored fit is re-run. The EUV configuration files change format (added tables).
- The public surface grows: the registry names `euv/<gas>`, `Gap`, `spectral_structure`,
  `absorption_cross_section`, `support`, `polarizability_uncertainty`, and
  `optmat.solid.films`.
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
- **Helium's resonance strength spread over its gap as a band mean.** It would make
  the gap a `mean` and keep the model a density with no poles above the threshold.
  Three quarters of the strength lies in one resonance at 60.15 eV, 1.15 eV above
  the lower edge of a gap 7 eV wide, so a uniform spread puts it in the wrong place:
  at 58 eV it would give $+0.012$ a.u. where the terms give $+0.016$, a difference
  larger than the uncertainty stated there (0.003 a.u.). Rejected for poles at the
  tabulated positions.
- **NaN throughout a `background` gap.** Safer for a consumer that ignores the flag,
  but between the resonances the background is the atom's absorption, and a design
  tool has a use for it. Rejected: the gap is flagged, `support().qualified` is false
  there, and the record says what is missing.
- **The larger excursion of the pseudo-line's position, divided by $\sqrt3$.** It is
  not the standard deviation of the distribution the table states, it has no sign for
  a covariance across the pole, and evaluated without the static readjustment it
  understates the effect far from the threshold. Rejected for the quadrature of 4.3.
- **The Airy recursion as the computed form.** It is $0/0$ at a layer's critical angle
  and loses digits next to it. Kept as the definition; the admittance form of 4.5 is
  what is computed.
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
- Before it starts: the definition of helium's excess strengths checked against the
  primary papers, or Q17 decided without them; Q18 decided.
- Deliverables: `euv/<gas>` for He, Ne, Ar, Kr, Xe; the three corrections of section
  4.4 (or their release beforehand under
  [#62](https://github.com/LupoLab/optmat/issues/62)); `gaps` with the four classes
  and what each `averaged` gap supplies; the singular points, what is returned at and
  next to them, and `support`; `spectral_structure`; `absorption_cross_section`; the
  frequency derivative; the vectorised quadrature; identity and digest; the manual
  pages; the surface snapshot.
- Register: the gaps of each gas with their sources and margins; the status of the
  entries (Q1); the three corrections; the guard and the distance $\eta$.
- Verifies: the rows of part A in section 8 down to "A grid that hits a boundary".

**Phase 2 — the uncertainty.**
- Before it starts: the grade table confirmed (TC-7); Q3, Q4, Q14 and Q16 decided.
- Deliverables: the uncertainty inputs curated per gas; `polarizability_uncertainty`
  with its components, its offset and the quadrature over the pseudo-line's position;
  Liu's real parts as validators (Q12); the per-interval tables in the manual, for
  three correlation lengths.
- Register: each ingredient's $u_j$ and its source; each coverage result; TC-99 and
  TC-126 updated.
- Verifies: the remaining rows of part A.

**Part B — the films.**

**Phase 3 — the stack optics, on materials already held.**
- Deliverables: `optmat.solid.films` (`Layer`, `Stack`, `amplitudes`, `unpolarized`)
  with sharp interfaces, computed in the admittance form of section 4.5 so that a
  layer's critical angle is an ordinary point; the sensitivities and the uncertainty
  of section 4.7; the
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
  name and says of each whether it supplies a band mean or a background. Open: their
  margins; the inner-shell thresholds; whether neon's gap is the $2s \to np$ series
  alone or the wider region of doubly excited states that its source also reports;
  and whether helium's second gap ends at 73.0 eV or runs to double ionisation at
  79.01 eV, the series below the higher thresholds of He⁺ being in no curated
  record. Phase 1, with sources.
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
- **Q17 — helium's resonance terms.** The excess strengths of the series below 66 eV
  come from a compilation that reproduces works not in the library, and how they
  overlap the wings contained in the measured points at 59 and 66 eV is not checked
  (section 4.4). *Recommended:* add them, with the 10 % of section 4.3, because the
  model without them is wrong by more than its stated uncertainty on both sides of
  the gap and Samson et al.'s own integrated strength supports them; request the
  primary papers and repeat the check when they are held. The strength of the second
  complex is not added. Before phase 1.
- **Q18 — the guard above a step, and the derivative at a knot.** *Recommended:* the
  guard is the distance at which what remains of the step's artefact is below 1 % of
  the stated uncertainty of the real part (about 10 meV for helium); the derivative
  within a relative distance $\eta = 10^{-6}$ of a knot is the mean of the two sides
  at that distance. The alternative for the derivative is an interpolant of the
  density with a continuous slope, which removes the logarithm and changes the
  central values between the tabulated points, and so the released numbers. Before
  phase 1.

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
23. N. Sakamoto, H. Tsuchida, T. Kato, S. Kamakura, H. Ogawa, K. Ishii, I. Murakami,
    D. Kato, H. Sakaue, M. Kato, J. Berkowitz and M. Inokuti, "Oscillator strength
    spectra and related quantities of 9 atoms and 23 molecules over the entire energy
    region," NIFS-DATA-109 (National Institute for Fusion Science, Toki, 2010).
    [sakamoto_2010]
24. J. Berkowitz, "Sum rules and the oscillator strength distribution in helium,"
    *J. Phys. B: At. Mol. Opt. Phys.* **30**, 881 (1997). [berkowitz_1997]

## Part II — Implementation record

### Phase 1, part A — The registry entries and the structure record (2026-12-19)

**Scope.** Phase 1 of section 12, 2026-12-19, implemented by Opus 5.5 (AI) for John
Travers, on `feature/oep-0010-euv-registry`.

**Delivered.**
- `optmat.gas.models.euv` (new): `EUVModel` (a registry `Model`, kind `distribution`,
  `EVALUATION_VERSION` 1), `Gap`, `ExcessStrength`, `Support`, `SpectralStructure`,
  `SpectralLine`, `Threshold`, `SingularPoint`, `GAP_KINDS`, `SUPPORT_KINDS`,
  `LINE_KINDS`, `SINGULAR_KINDS`, `euv_entry`, `euv_entries`. `optmat.gas.models.registry`
  lists `euv/<gas>` for He, Ne, Ar, Kr and Xe and adds `spectral_structure(gas)`.
- `optmat.gas.euv`: the vectorised quadrature (`OscillatorDistribution.density`,
  closed-form `sum_rule`, `complex_polarizability_au`,
  `dcomplex_polarizability_domega_au`, `EVALUATION_VERSION` 1), the construction record
  (`construction`, `Construction`, `Line`, `ThresholdValue`, `ContinuumPart`) and the
  three corrections of section 4.4; `euv_model` and `ComplexModel` keep their interface.
- `data/gas/euv/<gas>.toml`: `status`, `[[thresholds]]`, `[structure]` (`guard_ev`,
  `knot_eta`), `[[gaps]]`; helium's `[[resonances]]` and `exclude_rows`. The
  configuration gains tables only, so phase 2 can add its uncertainty inputs beside
  them.
- Tests: `tests/test_euv_entries.py` (63 tests, the rows of section 8 part A down to
  "A grid that hits a boundary"); adjustments to `tests/test_spectral_boundaries.py`,
  `tests/test_polarizability_derivative.py` and `tests/test_model_identity.py`; the
  golden file gains the five entries; the surface snapshot gains the new module.
- The manual: {doc}`../euv` (the registry entries, the classes, the gaps per gas, the
  singular points, the support mask, the structure record, the three corrections, the
  changed numbers), {doc}`../gas_models`, {doc}`../propagation` and {doc}`../wanted`.
- Register: TC-1106 to TC-1114.

**Rows of section 8 and their tests** (all in `tests/test_euv_entries.py`): the entry
against `euv_model` (`test_the_entry_is_the_released_construction_in_its_intervals`,
`test_the_index_is_lorentz_lorenz_without_the_virial_term`,
`test_the_released_index_is_the_registry_index`); the numbers of {doc}`../euv`
(`test_the_manual_page_numbers`, `test_neon_and_argon_moments_as_printed`,
`test_argon_real_part_changes_sign_above_threshold`,
`test_helium_absorption_agrees_with_liu`); helium's integrated strength
(`test_helium_integrated_strength_against_samsons_printed_value`); helium's series
(`test_helium_series_reaches_the_threshold`); the quadrature
(`test_the_quadrature_against_an_independent_one`,
`test_ten_thousand_frequencies_take_well_under_a_second`); the static limit
(`test_the_static_limit_is_the_constraint_target`); the structure record
(`test_the_structure_record_against_the_curated_datasets`,
`test_the_lowest_lines_and_upper_limits_as_curated`); the classes
(`test_every_frequency_is_in_exactly_one_class`,
`test_a_boundary_and_its_neighbours_are_in_their_classes`,
`test_the_support_mask_absorption_and_warnings`); helium's resonance regions
(`test_helium_absorption_decreases_across_its_background_gaps`,
`test_helium_resonance_terms_are_poles_and_a_constrained_continuum`); the singular
points, analytic (`test_a_step_gives_a_logarithm_and_its_derivative_a_pole`,
`test_a_knot_is_finite_and_its_derivative_a_logarithm`) and in the entries
(`test_every_stored_point_and_its_neighbours`, `test_helium_guard_is_never_qualified`,
`test_the_derivative_is_the_difference_between_knots`); a grid that hits a boundary
(`test_a_fourier_grid_that_hits_a_threshold_a_gap_edge_and_a_knot`).

**Deviations, and why.**
1. Section 10 says the numbers of {doc}`../euv` stay to their printed digits except
   helium's and neon's. Three printed digits of other gases move, all from the exact
   quadrature at a rounding boundary: argon's $S(0)$ 18.51 to 18.50 (18.5059 to
   18.5049), its $S(-4)$ 27.933 to 27.934, and xenon's scale 1.0005 to 1.0004 (1.00047
   to 1.00044). The released fixed grid smoothed the density over about $10^{-3}$ of the
   energy at each tabulated point; the new quadrature integrates the interpolant
   exactly, which moves the absorption by up to 0.06 % next to those points (TC-1111).
2. The quadrature row compares with QUADPACK on the same density (the returned
   imaginary part times $2\omega/\pi$), converged to $10^{-12}$ per segment, rather
   than by halving a grid: the new rule has no grid to halve.
3. The record's line positions carry no uncertainty yet (`energy_sigma_ev` NaN): no
   curated dataset of a line position states one, and the printed resolution that
   section 4.3 uses for them belongs to phase 2. Thresholds carry their datasets'
   uncertainties.
4. The singular points' "uncertainty" column of section 8 is phase 2's.
5. Section 8's row on the classes lists the guard as never `qualified`; the guard is
   placed in the `series` gap, so it also returns NaN (the conservative reading of
   section 4.4).

**Decisions, with their register entries.** Status `provisional` and kind
`distribution` (Q1, TC-1106); NaN in both parts in `lines` and `series` gaps (Q2);
helium's resonance terms from the compilation (Q17, TC-1107); helium's series to
$n = 3000$ (TC-1108); the guard (10 meV for helium, zero elsewhere since every other
step lies in an `averaged` gap) and $\eta = 10^{-6}$ as configuration data (Q18,
TC-1109); every continuum from the curated first threshold (TC-1110); the quadrature
(TC-1111); the margins of the `averaged` gaps (Q5): helium's 59-66 eV and 71 eV to
double ionisation (TC-1112), the other gases' widened by the 1 eV resolution of Chan et
al.'s tables and rounded out to tabulated energies, wider where a source is missing
(TC-1113). A wide segment of a distribution is split before the rule is applied, and
the derivative leaves out the end terms shared by two near segments, so that nothing
large cancels next to a knot.

**Figures of Part I reproduced, and not** (TC-1114). Reproduced from the repository's
data: the corrections' sizes (helium's scale 1.0058 and 1.0041 for the first two steps,
$S(0)$ 1.995; neon's 1.0543 to 1.0525 and $-0.17$ % in the absorption), helium's
real-part changes at 24.60 and 27-100 eV, the released real part 10, 1 and 0.1 meV
above the threshold, the series' effects at 10 meV, 0.1 eV and 30 eV, the integrated
strength (1.419 against $1.4194 \pm 0.021$), the excess strengths and their ratios
(7.4 %, 1.47 %), argon's real part at 18-30 eV and the absorption against Liu (1.3 %).
Not reproduced beyond the last digit: helium's scale with all three corrections, 1.0037
against 1.0036 (the quadrature alone adds $7\times10^{-5}$); helium's real-part change at
24.69 and 25.30 eV, $-0.060$ and $-0.0154$ a.u. against $-0.064$ and $-0.016$; the series
effect at 0.72 eV, 0.0062 against 0.005 a.u.; and the continued series' density at the
threshold, 0.8 % above the measured continuum's first value against 0.04 %. The
comparisons with Liu's real parts need them curated (TC-16).

**Verification.** `uv run poe check` (2026-12-19): lint, format, types, docstrings,
spelling, licences, changelog and the manual pass; 21,656 tests pass with one skipped,
100 % statement and branch coverage. The extracted data did not change, so the library
lane was not run.

**Sources checked, and not.** Read in the library for the gap margins: Chan et al.'s
argon, krypton and xenon paper (the thresholds "about" 90, 220 and 290 eV of krypton,
the figure ranges), Chan et al.'s helium paper (the resonances "in the 59-72-eV energy
region"), Schulz et al. (neon, below 53 eV), Haensel et al.'s Table III (the gas
column, a table the library marks unresolved, read from its page), Vinbladh et al.
(xenon's 4d thresholds) and Berkowitz (helium's excess strengths). Not in hand: the
primary measurements behind the helium compilation, any source for argon's 2p and 2s,
krypton's 3p and 3s or xenon's 4p and 4s thresholds, spectra of neon above 53 eV,
Samson et al.'s resolution ({doc}`../wanted`).

**Limitations.** No uncertainty is stated (phase 2); the entries are `provisional`.
Line positions carry no uncertainty in the record. Helium's second gap and the inner
edges of argon and krypton are wide for want of sources.

**Open questions.**
1. Should helium's guard (10 meV) sit in the `series` gap (NaN both parts, as now) or be
   a separate band that returns values and is only not `qualified`?
2. Should neon's 2s gap extend to the Ne$^{2+}$ threshold until spectra above 53 eV are
   in hand?
3. Xenon's 4p and 4s edges: no gap is declared (no source, no step in the table). Should
   a wide gap be declared on the 4d paper's evidence alone?
4. The continued series' density at helium's threshold is 0.8 % above the measured
   continuum's first value, not 0.04 %: is the printed figure for another normalisation?

**Handoff.** Phase 2 adds the uncertainty inputs to the same configuration files
(their tables are free), states the uncertainty of the real part from which helium's
guard is recomputed, carries the line positions' uncertainties into the record, and
can lift the status when coverage passes.

### Phase 2 — The uncertainty above the first resonance (2026-12-19)

**Scope.** Phase 2 of section 12, 2026-12-19, implemented by Claude Opus 5.5 (AI) for
John Travers, on `feature/oep-0010-euv-uncertainty`. Helium and argon first, then
neon, krypton and xenon; all five are delivered.

**Delivered.**
- `optmat.gas.models.euv_uncertainty` (new, `EVALUATION_VERSION` 1): the uncertainty
  inputs (`UncertaintyInputs`, `Ingredient`, `INGREDIENT_KINDS`, `uncertainty_inputs`),
  the estimator of section 4.3 (`evaluate`, `dipole_sum`, `checked_length`) and its
  results (`PolarizabilityUncertainty`, `DipoleSum`).
- `EUVModel.polarizability_uncertainty(wavelength, correlation_length=None, warn=True)`
  and `EUVModel.dipole_sum(order, correlation_length=None)`; the entry carries its
  inputs (`uncertainty_inputs`, part of its identity).
- `optmat.gas.euv`: `OscillatorDistribution.continuum_response_au` (the linear
  response of the polarizability and of the dipole sums to relative changes of the
  table, with the pole term taken out next to the frequency), `nist_line_accuracy`,
  and `Line.energy_sigma_ev` and `Line.grade`, which reach the structure record's
  `SpectralLine.energy_sigma_ev`. The structure record gains the singular kind `bound`
  (helium's six resonances counted only in the uncertainty).
- `data/gas/euv/<gas>.toml`: the `[uncertainty]` tables and the status reasons;
  helium's guard stays at 10 meV.
- Liu's real parts as `liu_1997/alpha_real`, the new quantity `polarizability_real`
  (Q12), written by `tools/extract/liu_1997.py`.
- `tools/euv_uncertainty_tables.py`: the per-interval tables, for $\ell$ = 0.3, 1 and
  3, and the coverage tables of {doc}`../euv`, by the `--update-docs` pattern.
- Tests: `tests/test_euv_uncertainty.py` (45 tests); `tests/test_euv_entries.py`
  follows the status reason and the `bound` kind; the golden file's EUV digests (values
  unchanged) and the surface snapshot are re-recorded.
- The manual: {doc}`../euv` (*The uncertainty*), {doc}`../propagation`,
  {doc}`../wanted`, {doc}`../the-data/quantities`.
- Register: TC-1132 to TC-1139; dated notes on TC-7, TC-16, TC-99, TC-126, TC-1109 and
  TC-1114.

**Rows of section 8 and their tests** (in `tests/test_euv_uncertainty.py` unless
named). The sensitivities: `test_each_sensitivity_against_rebuilt_distributions`
(each $a_j$ and $g_j$, and $K$ and the sum of squared components against
$a^{\mathsf T}\Sigma a - (a^{\mathsf T}\Sigma g)^2/V$, for helium and argon; argon's fill
column is the module's, checked against its closed form),
`test_the_modes_reproduce_the_stated_covariance` (the parametrisation itself: the
nodes, their stated accuracy and the covariance written out independently),
`test_the_continuum_response_is_the_derivative_of_a_rebuilt_distribution`,
`test_the_fill_against_its_closed_form`. The linearisation:
`test_the_linearisation_against_an_ensemble` (1000 draws, helium and argon). The
pseudo-line's position: `test_the_position_against_an_ensemble_that_rebuilds_and_constrains`
(one frequency below the lowest line, two above the threshold; mean, variances and
covariances), `test_the_position_factor_against_its_closed_form_moments`,
`test_sixty_four_nodes_are_the_smallest_rule_within_one_percent`. The interpolated
components: no test, see deviation 1. The correlation length:
`test_the_correlation_length` and `test_the_page_holds_the_tool_output`. Coverage:
`test_the_coverage_as_the_page_states_it`. The singular points' uncertainty column:
`test_the_uncertainty_at_every_stored_point_and_next_to_it`; the grid that hits a knot:
`test_a_qualified_knot_on_a_fourier_grid_has_a_finite_uncertainty`. Helium's series at
1 % of the stated uncertainty: `tests/test_euv_entries.py::test_helium_series_reaches_the_threshold`,
against the stated uncertainty less the continued series' component (TC-1139).
Two tests are snapshots of the tool's own output, not independent checks:
`test_the_page_holds_the_tool_output` (the page holds what the tool writes) and, for the
z-values, `test_the_coverage_as_the_page_states_it` (it checks the page's statements
against the same computation); the independent checks of the numbers are the
sensitivity, ensemble and closed-form tests.

**Deviations, and why.**
1. The sensitivities are evaluated directly, not interpolated: $10^4$ frequencies take
   about 0.3 s with their uncertainty, under the 1 s target, so the row "the
   interpolated components" has nothing to test (TC-1136).
2. The linearisation is also checked draw by draw. The tolerance there is second
   order in the draw's largest relative change of the density, because a rebuilt
   distribution interpolates $g(1+\varepsilon)$ as a power law, which is linear in
   $\ln(1+\varepsilon)$, not in $\varepsilon$.
3. The pseudo-line's ensemble is a midpoint rule over 1000 positions, deterministic,
   rather than random draws; it rebuilds and constrains the model at each position,
   and the quadrature is compared through the single-factor gain the constraint
   applies (the estimator uses the least-variance gain).
4. Section 4.4 promises a finite uncertainty at a knot. At the first measured energy
   of argon (16.0 eV), krypton (14.7), xenon (13.5) and neon (21.6 eV), a knot of the
   structure record, the real part's uncertainty is infinite: the fill is a constant
   density on [threshold, first measured energy] that stops there, and its contribution
   diverges logarithmically. The point lies in each gas's `averaged` gap.
5. Helium's six resonances of the second complex (71.225-72.549 eV), counted as a bound,
   make the real part's uncertainty infinite at their energies although the values are
   smooth there. They are added to the structure record as singular points of the new
   kind `bound` (values finite, `support().singular` false), so that a grid can be
   checked against them as section 4.4 says it can; this follows section 4.4 more
   directly than smoothing the uncertainty inside the gap. The bound enters as a
   symmetric input (1/sqrt(3) of the whole) although it is one-sided.
6. Helium's guard is not changed: recomputed from the stated uncertainty it would be
   0.23 meV, but that rests on an artefact of the error model (TC-1139).

**Decisions, with their register entries.** The grades read as standard uncertainties,
the plus grades at the next wider grade's limit (TC-1132); the inputs per gas (TC-1133
helium; TC-1134 argon, krypton and xenon, the lines normalised separately to the same
absolute data at the same energies as the continuum; TC-1135 neon, 5 % a labelled choice, Q16); the estimator's decisions
(TC-1136); $\ell = 1$ with 0.3 and 3 printed (Q3); the fill uniform from nothing to
twice the present fill (Q4); a real-part quantity (Q12, TC-1137); the released central
value kept and the offset counted (Q14); helium's guard kept at 10 meV (TC-1139).
The discrete total's printed uncertainty goes whole to the pseudo-line, as section
4.3 prescribes; this is conservative next to the lines (argon's u(Re) at 17.5 eV 0.86
a.u. against 0.66 with the pseudo-line at 5 %, u(Im)/Im at 20 eV 2.20 % against
1.89 %; neon 0.34 against 0.14 a.u. at 22.66 eV; krypton about 1 %, xenon nothing;
TC-1136). Every entry
stays `provisional` (TC-1138).

**Coverage** (TC-1138). Helium against Liu's complex polarizability, with the model's
uncertainty alone: at $\ell = 1$ the real part at 55 eV lies at $z = +2.7$ and the
imaginary part at 45 eV at $-2.2$; the other fourteen are within twice the uncertainty
(the real part at 58 eV at $+1.95$). The agreement worsens as $\ell$ grows. The dipole
sums $S(-4)$ and $S(-6)$: helium $+0.73$ and $+0.50$, neon $-0.58$ and $-1.83$, argon
$-0.13$ and $+0.15$. The illustration of section 4.3 is reproduced: helium 0.44 %,
0.94 % and 1.8 % in the absorption at 30, 50 and 100 eV, 0.021 a.u. in the real part
at 25.3 eV; argon 2.2 %, 4.5 % and 5.0 %.

**Verification.** `uv run poe check` (2026-12-19), before the review's changes: lint,
format, types, docstrings, spelling, licences and the changelog pass; 22,038 tests
pass with one skipped, 100 % statement and branch coverage. Three failed and were
fixed: the front pages' counts of curated values (one new dataset) and a doctest
bound; those tests and the manual's build were then run alone and pass. The library
lane (`poe test-library`, the extracted data changed) passes, 512 tests. After the
review's changes (the guard, the `bound` points, the tests) only the cheap steps and
the two EUV test files were run, single-process. The full gate was then rerun on
the tree merged with the phases before it (2026-12-20, on Linux): 22,404 tests pass
with one skipped, 100 % coverage, and the manual builds.

**Sources checked, and not.** Read in the library: Wiese & Fuhr (2009), the grades'
definitions (verified quote); Chan et al.'s argon, krypton and xenon paper: the
continuum's ~5 % (journal p. 151), the lines' separate normalisation at the same
energies (p. 160, verified quote) and their estimated uncertainties (p. 161); Liu's Table II, checked against its
image; `savukov_2018`'s captions for C+ and D+ (a secondary source). Not in hand: NIST's
definitions of the plus grades; Samson and Yin's normalisation accuracy; a measured
mean of the autoionising region ({doc}`../wanted`).

**Limitations.** Neon's uncertainty rests on a choice (5 %) and on the plus grades.
Chan et al.'s printed line uncertainties may already contain the normalisation, which
is then counted twice, and the discrete total's uncertainty is given whole to the
pseudo-line. Only helium has a validator of the complex polarizability, and
it lies outside twice the uncertainty in two places.

**Phase 1's open questions.**
1. Helium's guard: it stays in the `series` gap (NaN both parts) and at 10 meV; its
   recomputation is open question 2 below.
2. Neon's 2s gap: carried forward; no spectra above 53 eV are in hand.
3. Xenon's 4p and 4s edges: carried forward; no source.
4. The continued series' density at helium's threshold: carried forward, not
   investigated in this phase.

**Open questions.**
1. NIST's plus grades: should B+, C+ and D+ keep the next wider grade's limit, or take
   the secondary source's 18 % and 40 % for C+ and D+ (TC-1132)?
2. Should the scale on helium's continued series be tied to the continuum's error at
   the threshold, so that it does not reintroduce the step, and the guard then be
   recomputed (TC-1139)? Recomputed today it would be 0.23 meV; without the scale's
   component, about 2 meV.
3. Should the pseudo-line take only an independent remainder of the discrete total's
   uncertainty, the total's 5 % being the normalisation shared with the listed lines,
   and should the normalisation then be removed from the printed line uncertainties if
   they contain it (TC-1134, TC-1136)? It would lower argon's u(Re) next to the lines
   by about a quarter and neon's by more than half.
4. Should the fill ramp to zero at the first measured energy, so that the uncertainty
   is finite at that knot as section 4.4 promises?
5. Helium's coverage fails at two of Liu's sixteen points. Should Liu's own accuracy be
   established from the paper (its basis convergence) before helium's reason is
   revisited?

**Decided since (2026-12-22, John Travers).** Open question 3, in the part that concerns
Chan et al.'s printed line uncertainties: they are kept as implemented, with the shared
normalisation counted in addition to them. The papers state the line uncertainties as
those of the absolute oscillator strengths (about 5 % for resolved lines, up to 10 % for
unresolved ones) and give no breakdown, so they do not settle whether the normalisation
is inside; if it is, the lines' share of the uncertainty of `euv/Ar`, `euv/Kr` and
`euv/Xe` is overstated, which is the conservative direction, and the entries are
`provisional` in any case. No value and no uncertainty changes. The pseudo-line's share
of the discrete total's uncertainty stays open.
6. The status is per entry, while the validators cover only some intervals. Should a
   status per interval be considered?

**Handoff.** The entries remain `provisional`, so no default changes. Lifting a status
needs an independent validator in each qualified interval, or a status per interval
(open question 6). solprop takes the components and the offset as they are returned.

### Phase 3 — The stack optics, on materials already held (2026-12-19)

**Scope.** Phase 3 of section 12, 2026-12-19, implemented by Opus 5.5 (AI) for John
Travers, on `feature/oep-0010-films`.

**Delivered.**

- `optmat.solid.films`: `Layer`, `Stack` (an identity of kind `film_stack`),
  `amplitudes` and `unpolarized`, s and p at any angle including grazing, computed in
  the admittance form of section 4.5; the exact first-order sensitivities of ln T, R and
  the phase of the relative transmission to every thickness and to the n and k of every
  model; the uncertainty of section 4.7 with Q6 (combined where every input that
  matters has one, NaN with the list of the others otherwise); `index_uncertainty`
  (TC-1119, TC-1120).
- The `reflectance` and film `transmittance` quantities, documented on the quantities
  page first; TC-1116 decides TC-385.
- `table/Al2O3_amorphous` from the DESY report's Table 9, status `untested`, its
  assumptions stated (TC-1117). A table may now declare its own status.
- Henke et al.'s Table III mirrors of carbon, aluminium, copper and gold as
  `reflectance` datasets, by `tools/extract/henke_1993.py`, every cell checked against
  the page images: three misread aluminium cells corrected from the image, two printed
  "0." cells left out (TC-1118). A material `C` (carbon, form not stated) holds the
  carbon mirror.
- Q7: aluminium's oxide has no default; a stack with an exposed aluminium face and no
  stated oxide is refused, zero allowed; `metal_after_oxidation` and
  `metal_before_oxidation`; the range from Hunter, Harth et al. and Higuet et al., read
  in the library (TC-1121).
- `data/solid/films.toml` (the surface layer of aluminium and the kinds of index
  uncertainty); the manual page *Films, filters and mirrors*; updates to the metals,
  solids, propagation and wanted pages; the gallery example of filter transmission.

**Verification (section 8, part B, all rows but "Filter materials").** All pass; the
numbers are in TC-1119. Two differ from what Part I states:

- *Grazing reflectance, the form*: with `table/Al2O3_amorphous`'s delta and beta the
  exact and small-angle forms differ by up to 4.3 % at 400 mrad (72 eV), not 2 %. The
  2 % is reproduced as 2.4 % with the index of the held Al and O factors at 3.96 g/cm3.
- *Sensitivities, the linear uncertainty*: against direct evaluation at the ends of
  each range, it holds for the indices (0.7 %) and the oxide thickness (5 %), but not
  for 200 +- 5 nm of aluminium at 30 and 50 eV, where ln T oscillates with the
  thickness at the fringe period and the linear term is twice the direct change. The
  manual says so.

The motivating number of section 2 is reproduced: 1.638, 1.088 and 1.012 at 16, 20 and
30 eV (printed 1.6, 1.09, 1.01).

**Not done, or deferred.** Roughness (phase 5: nothing applied, no parameter); new
filter materials and scattering-factor files (phase 4); the oxide uncertainty "from
the documented range by name" of section 4.7 (the caller states it); a stack in a
medium other than vacuum; the SiO2 and Al2O3 tables of TC-385; spreads for silica and
silicon (their kind is `none`). `mpmath` was added to the development group for the
50-digit checks.

**Open questions.**
1. Should the film uncertainty also offer a direct evaluation at the ends of each
   range? The linear result fails for a metal thickness uncertain by about a fringe.
2. `table/Al2O3_amorphous` is not the registry default of `Al2O3_amorphous`; a layer
   names it. Should it become the default?
3. The oxide uncertainty "from the documented range, by name" of section 4.7 is not
   implemented: the caller states the thickness uncertainty.
4. The incidence medium is vacuum only.
5. `reflectance` and `transmittance` sit in the `absorption` family of quantities.
   Should they have a family of their own?
6. The SiO2 and Al2O3 tables of TC-385 are not extracted; the quantity now exists.

### Phase 4 — The filter materials (2026-12-19)

**Scope.** Phase 4 of section 12, 2026-12-19, implemented by Opus 5.5 (AI) for John
Travers, on `feature/oep-0010-filter-materials`.

**Delivered.**

- Q10: the scattering-factor files of beryllium, silicon, chlorine, titanium, nickel,
  zirconium, molybdenum, indium, tin and platinum, fetched on 2026-12-19 after the
  maintainer's decision, checked and recorded in `PROVENANCE.md` (TC-1149). Platinum's
  file is a composite below 37 eV and has no model.
- The quantities `atom_mass`, `mass_density` and `permittivity_decrement`, documented on
  the quantities page first; henke_1993's atom masses of fourteen elements from Table I
  (TC-1150) and the densities its Table III assumes for beryllium, carbon and aluminium
  (TC-1151).
- `optmat.solid.models.scattering`: `henke/<material>` for Zr, Si, Sn, In, Ti, Be, C, Al
  and Si3N4 (`data/solid/scattering_factors.toml`), with the density required (Q9): a
  model with no curated density refuses evaluation until one is given, and a
  scattering-factor `Layer` takes `mass_density` (kg/m³, or `"bulk"` where one is
  curated). Silicon takes franta_2013's density; Zr, Sn, In, Ti and Si3N4 have none
  (TC-1151, TC-1154).
- Q11: `scattering_factor_qualification`, the rule; `henke/Al` is qualified in three
  intervals from 277 to 1542 eV against `table/Al`'s spread and is `comparison`; every
  other model is `untested` and qualified nowhere, so it warns at every evaluation
  (TC-1152). Tin and indium have nothing qualified in their pass bands, and the manual
  says so.
- Q13: silicon nitride as the sum of Si3N4's atoms at a stated density; polyimide from
  Wolf, Birken and Kunz (1992), Table 3, extracted by `tools/extract/wolf_1992.py` from
  the group library, as `table/polyimide` (40-1350 eV, status `untested`, two printed
  cells excluded as likely misprints), compared with the sum of Kapton's atoms at the
  paper's 1.40 g/cm³ (TC-1153).
- The manual: a section *Filter materials from scattering factors* on the films page,
  updates to the solids page, and the wanted page's filter-material requests.

**Verification (section 8, part B).**

- *Filter materials*: not done. No measured transmittance of a zirconium, tin, indium,
  titanium, beryllium or silicon nitride foil is curated to test a stack against.
- *The scattering-factor index*: Eq. 3 at the files' energies (rtol 1e-12), the
  compound sums, the derivative, and a thick beryllium film against Beer-Lambert pass
  (TC-1154).
- *Polyimide against its atoms (reported)*: within 2.3 % and 3.3 % from 560 to 1350 eV,
  inside the paper's errors; up to 11 % below the carbon edge, outside them (TC-1153).
- *Grazing reflectance, the print*, for the beryllium, nickel, molybdenum, platinum and
  silica mirrors: not done (below).

**Not done, or deferred.** The remaining Table III mirrors (silica, Be, Ni, Mo, Pt) are
not extracted: their files are now held, and the extraction with every cell compared
with the page image is left for a later change. No gallery example was added. A
density uncertainty, and its sensitivity, are not implemented. The cheap gate steps
and the new test files were run on the development machine; the coverage check, the
documentation build and the library lane were not (they run elsewhere).

**Open questions.**
1. The qualification rule asks for runs of agreement at least 10 % wide in energy
   (TC-1152). Is that width acceptable, or should every agreeing run count, or should
   it be set otherwise?
2. A layer's density has no uncertainty input. Should `Layer` take
   `mass_density_uncertainty`, with its sensitivity, as section 4.7 lists?
3. Henke et al.'s mirror densities (Be 1.85, C 2.00, Al 2.70 g/cm³) serve as the bulk
   densities of `henke/Be`, `henke/C` and `henke/Al`. Are they acceptable as "citable
   bulk densities" in the sense of Q9, given that the paper gives no source?
4. Wolf et al.'s errors are stated at a few energies only and are not curated per row,
   so `table/polyimide` has an index uncertainty of kind `none` and no scattering-factor
   comparison can qualify against it. Should the stated percentages be curated as a
   piecewise uncertainty?

### Phase 4, second part — The remaining mirrors, and a second alumina film (2026-12-20)

**Scope.** Phase 4, second part, of section 12, 2026-12-20, implemented by Opus 5.5 (AI)
for John Travers, on `feature/oep-0010-mirrors`.

**Delivered.**

- Henke, Gullikson and Davis (1993), Table III: the beryllium, silica, nickel,
  molybdenum and platinum mirrors (`henke_1993/reflectance_<material>`, 350 rows each,
  silica's three printed "0." cells excluded), extracted by `tools/extract/henke_1993.py`
  with phase 3's four; every one of the 1750 cells compared with the page images, with
  no correction (TC-1174). Henke et al.'s aluminium oxide table remains unextracted.
- `tests/solid/test_henke_mirrors.py` extended to the nine mirrors: each printed
  reflectance against the small-angle equations (54)-(57) with the held files at the
  printed density and atom masses, band by band per mirror.
- A gallery page, `docs/gallery/solids/plot_grazing_mirror.py`: a beryllium mirror at
  10, 30 and 80 mrad, the exact stack from `henke/Be` (labelled untested in the figure)
  against the printed table, titled as two calculations and no measurement.
- Sinha, Sharma, Singh and Modi (2016), Table I: a sputtered alumina film's measured
  delta and k, 62-207 eV, and its density 2.93 g/cm³, extracted by
  `tools/extract/sinha_2016.py` from the group library, as datasets of
  `Al2O3_amorphous` with no table model (TC-1175).
- The manual: the films page (mirrors, the second alumina film, the gallery link), the
  metals page, the wanted page, the front-page counts.

**Verification (section 8, part B).**

- *Grazing reflectance, the print*: median printed-against-computed differences 0.07 %
  (Be), 0.20 % (SiO2), 0.11 % (Ni), 0.36 % (Mo), 0.62 % (Pt). Away from each mirror's own
  edges, from 1 keV, half a unit of the last printed digit plus 0.42 % (Be), 0.22 %
  (SiO2, from 2 keV) and 0.43 % (Mo, from 3.6 keV), and at most 1.8 % (SiO2), 1.1 % (Ni),
  2.9 % (Mo), 2.2 % (Pt); below 1 keV up to 1.0 % (Be, from 200 eV), 6.6 % (SiO2), 2.5 %
  (Ni), 11.7 % (Mo), and 13 to 22 % below 200 eV (Be, SiO2, Pt). At line energies on an
  edge of the mirror's own element: up to 54 % (Be), 92 % (Mo, Cl Kalpha) and a factor
  of 5.95 (Ni, Ni Lalpha, 1.2 eV below the L3 edge). Every one of the worst rows,
  recomputed with the f1 and f2 that Table I prints, agrees with the print to 0.1-1.6 %,
  except platinum at 72-109 eV (6-7 %): the differences are the files' revision, not
  misprints (TC-1174). The test holds each band at its measured worst with a margin;
  the edge rows within a factor of 3, nickel's Ni Lalpha within a factor of 8.
- *The alumina table* (reported): the sputtered film against `table/Al2O3_amorphous`,
  delta below 1 - n at every row by 4 to 40 %, k from -13 to +42 %; against the sum of
  aluminium and oxygen at the film's density, -4 to +30 % in delta and -8 to +34 % in k
  away from the Al L edge (TC-1175, `tests/solid/test_alumina_sputtered.py`). The
  table's own Henke columns are reproduced from the held files to 0.3 % (1-2 % at one
  row inside the files' edge step), which confirms the reading of the density.
- *Filter materials*: not done; no measured foil transmittance is curated.

**Checked against a primary source.** Every cell of the five mirror tables, the five
printed densities and the atom masses of Be, Si, O, Ni, Mo and Pt on the page images;
the edge energies cited from Table I's images; Sinha et al.'s Table I against its
image, and the density in their text. **Not checked:** Table I's f1 and f2 used for the
diagnosis are the library's readings, not curated or compared cell by cell with the
images.

**Measured filter constants.** Of the papers the literature survey found for the filter
materials, the readable ones print no table of optical constants in the 10-100 eV band
(zirconium, titanium, silicon, tin, thin films in general), or tabulate 13.5 nm only
(silicon nitride; molybdenum, nickel and platinum). One beryllium paper is in the
library but not readable; an indium and a first alumina paper are not in it (TC-1175).
The one table found, Sinha et al.'s, is a second alumina set, curated above.

**Deviations.**

- The print row is tested with the small-angle equations computed in the test, as
  phase 3 did, not through `optmat.solid.films`: section 8 compares the print with the
  equations, and the exact stack differs from them by the form (the row above it).
- Nickel's Ni Lalpha row is held within a factor of 8, not phase 3's 3: it lies 1.2 eV
  below the L3 edge, where the files and the printed factors differ in sign of f1
  (TC-1174). A factor-of-ten misread still fails.
- Sinha et al.'s film has no table model (`table/Al2O3_amorphous` is the evaporated
  film's name, and the film is one off-stoichiometric sample of reduced density).

**Not done.** The aluminium oxide mirror table; a measurement of the oxide grown on
aluminium in air; any measured foil transmittance. The coverage check, the documentation
build and the full gate were not run on the development machine (they run elsewhere);
no source module changed.

**Open questions.**
1. Is a factor of 8 acceptable for nickel's Ni Lalpha row, or should edge rows be
   asserted with Table I's printed factors, which would mean curating Table I's f1 and
   f2?
2. Platinum's rows at 72-109 eV recomputed with Table I's own printed factors still
   differ by 6-7 % from the print, where every other mirror's agree to 1.6 %. Unexplained;
   should it be pursued?
3. Should Sinha et al.'s film become a model (a new material for an off-stoichiometric
   sputtered alumina), or stay as datasets?
4. Should Henke et al.'s aluminium oxide table be extracted, for the films page's
   comparison of the exact and small-angle forms?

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

- 2026-12-19: Independent AI review by GPT-6 (Codex), posted as five comments and a
  summary on the pull request
  ([#59](https://github.com/LupoLab/optmat/pull/59)), at the draft of commit
  `faa19d1`. The reviewer read this draft beside the consumer's proposal and the
  other two materials proposals. Its summary asks that helium's support and the
  policy for singular bins be settled before acceptance and that the stack's contract
  include the exact critical-angle case. The header now records the review. Part I
  was revised the same day; each numerical claim of the review was recomputed before
  it was acted on. The findings, by the reviewer's numbers, and the responses:
  - **1 (high).** Leaving out helium's six resonance rows gives a smooth background
    with no constraint on the missing integrated strength, and a second complex at
    71.2 to 72.5 eV (rows II-13 to II-18 of the curated excess strengths) is unmarked.
    Asked for: an inventory, a definition of which intervals supply a background, a
    band mean or neither, the integral of the interpolant against the excess
    strengths, and the difference propagated through the dispersion integral outside
    the gap, with the source's status checked before any strength is added.
    *Accepted.* Reproduced: the interpolant integrates to 0.0860 over 59 to 66 eV
    and the twelve listed resonances add $6.36\times10^{-3}$, 7.4 % of it; without
    them the real part is wrong by $+0.005$ a.u. at 50 eV, $+0.016$ at 58 eV and
    $-0.009$ at 66 eV, more than the stated uncertainty. Section 4.4 now
    distinguishes a band mean from a background, tabulates every gap with what it
    supplies and its excess strength, adds the second helium gap (71.0 to 73.0 eV),
    carries the first complex as resonance terms and declares the second as a bound
    without adding it, because its measured points are kept. Samson et al.'s printed
    integrated strength (1.4194) is reproduced to 1.419 with the terms and to 1.413
    without. The status of the excess strengths (a reproduction of works not in the
    library, 8 % from the other compilation) is stated, and the overlap with the
    wings in the kept points is named as not checked (Q17). Interface, section 8,
    Q5 and references [23] and [24] follow. Helium's numbers in sections 4.3, 4.4
    and 5 are recomputed.
  - **2 (high).** At an uncompensated onset it is the real part that diverges
    logarithmically and its derivative that has a pole; at a continuous knot with a
    slope jump the derivative diverges logarithmically; truncating a series below the
    threshold cancels neither. Asked for: what the exact knot, the threshold and the
    adjacent floating-point bins return for the value, the derivative, the uncertainty
    and the support mask, analytic step and ramp tests, and that an exact bin on an
    averaged edge is never a usable coefficient. *Accepted.* The draft's sentence in
    section 6 had the two singularities the wrong way round. Checked against the
    closed forms of a constant density and of a linear ramp, and on the released
    models. Section 4.4 has a new part on singular points: the three kinds, what is
    returned at and next to each, closed gaps, and a guard above a step; section 6
    adds `support` and the list of singular points; section 8 adds the analytic
    tests, a test of every stored point and its floating-point neighbours, and a
    Fourier grid constructed to hit a boundary. The check also found a third defect
    of the released model: helium's series stops at $n = 60$ and the real part is
    0.32 a.u. too high 10 meV above the threshold and 0.005 a.u. too high at 25.3 eV
    (sections 2 and 4.4). It also found that the logarithm at the knots is not small:
    bounded at a relative distance of $10^{-6}$, its median is 0.2 to 2.9 of the
    derivative itself, so the pointwise derivative is a property of the
    interpolation (Q18).
  - **3 (high).** For a transparent film of index $1/2$ and thickness $\lambda/4$ at
    $\sin\theta_0 = 1/2$ the recursion is $0/0$ for both polarisations and a near hit
    loses digits, while the physical limit is finite, $T = 1/[1 + (k_0 d\,\xi_0
    f/2)^2]$: 0.6836963 (s) and 0.9718977 (p). Asked for a stable layer limit and
    tests at and near the critical angle, including a layer inside a larger stack.
    *Accepted.* Reproduced: NaN at the exact angle, seven digits lost at $10^{-14}$
    from it, and both limits to the digits given. Section 4.5 keeps the recursion as
    the definition and gives the form that is computed, an admittance recursion in
    functions entire in $\kappa_j^2$; it agrees with the recursion to
    $2\times10^{-15}$ on 2000 random stacks and gives the two limits. Section 8 has
    the constructed tests; phase 3 names the form.
  - **4 (medium).** The table states a uniform position for the pseudo-line, and the
    larger excursion from an off-centre position divided by $\sqrt3$ is a different
    model: for argon's factor $1/(x^2 - 400)$ the standard deviation is
    $1.981\times10^{-4}$ eV$^{-2}$ against $3.500\times10^{-4}$ by the rule, and an
    unsigned maximum has no sign for a covariance across the pole. Asked for the
    shared position integrated at both frequencies with the same static
    readjustment, and a two-frequency test that counts the change of $S(-2)$ once.
    *Accepted.* Reproduced ($1.9807\times10^{-4}$ and $3.5005\times10^{-4}$). The
    draft's rule also left the static readjustment out of the direct term, so far
    from the threshold it understated the effect (0.0002 against 0.0031 a.u. at
    50 eV in argon). Section 4.3 now integrates the position by quadrature through
    the estimator, with a signed mean and covariance, the change of $S(-2)$ entering
    once; the components and the offset are in the interface; section 8 has the
    two-frequency test against an ensemble. The printed sizes of the other four
    gases do not change at their precision.
  - **5 (medium).** The printed phase of the small-contrast limit is the
    normal-incidence one; at oblique incidence the phase and the attenuation exponent
    both carry $\sec\theta_0$, and the expansion is not uniform towards grazing.
    *Accepted.* Checked at 0°, 60° and 80° for both polarisations. Section 4.5 states
    the phase with the factor and the expansion parameter $(n - 1)/\cos^2\theta_0$;
    the row of section 8 tests normal incidence and 60°.

  Not verified in this revision: the primary papers behind helium's excess strengths
  and the widths and profile indices of the resonances, which are not in the library;
  whether Liu's calculation contains the doubly excited states, which its curated
  record does not say; the series below the higher thresholds of He⁺. Every new
  figure was computed in scratch scripts on the worktree's code and data, with the
  illustrative uncertainty inputs of section 4.3; none is yet a test of the
  repository.
- 2026-12-19: Reviewed by John Travers (human), who is satisfied with the proposal as
  revised.
- 2026-12-19: Accepted by John Travers, both parts, in
  [#59](https://github.com/LupoLab/optmat/pull/59). Settled at acceptance: Q1, Q2, Q17
  and Q18 as recommended; Q10, the ten further scattering-factor files are redistributed
  on the same basis as the fifteen held; Q15 does not arise, the whole document being
  accepted. The header reads `Accepted`, review status `Reviewed`.
- 2026-12-19: Implementation started. Phase 1 (the registry entries `euv/<gas>`, the
  structure record and the three corrections of section 4.4) implemented by Opus 5.5
  (AI) on `feature/oep-0010-euv-registry`, reviewed and integrated by Fable 5.2 (AI);
  its report is in Part II. The header reads `In progress`.
- 2026-12-19: Phase 3 (the optics of a stack of films with sharp interfaces,
  `optmat.solid.films`; the `reflectance` and `transmittance` quantities; a table model
  of amorphous alumina; four of Henke et al.'s mirror tables) implemented by Opus 5.5
  (AI) on `feature/oep-0010-films`, reviewed and integrated by Fable 5.2 (AI); its
  report is in Part II.
- 2026-12-20: Phase 2 (the uncertainty of the complex polarizability above the first
  resonance, with its components and the helium real parts of Liu et al. as a
  comparison) implemented by Opus 5.5 (AI) on `feature/oep-0010-euv-uncertainty`, read
  by a fresh-context reviewer that recomputed its coverage figures, and reviewed and
  integrated by Fable 5.2 (AI); its report is in Part II. Every `euv/<gas>` entry
  stays `provisional` and no value moves.
- 2026-12-20: Phase 4, in part (the ten further scattering-factor files; the
  scattering-factor models `henke/<material>` of nine filter materials with the
  density a layer must state; the measured constants of a polyimide film) implemented
  by Opus 5.5 (AI) on `feature/oep-0010-filter-materials`, reviewed and integrated by
  Fable 5.2 (AI), which recomputed the index of three materials from the held files;
  its report is in Part II. Every scattering-factor model but aluminium's is
  `untested`: no measured constants of those materials are curated yet. The remaining
  mirror tables of Henke et al. are not yet extracted.
- 2026-12-20: Phase 4, second part (the mirror tables of beryllium, silica, nickel,
  molybdenum and platinum from Henke et al.'s Table III; the measured constants of a
  sputtered alumina film, as datasets; a gallery page for a grazing-incidence mirror)
  implemented by Opus 5.5 (AI) on `feature/oep-0010-mirrors`, reviewed and integrated
  by Fable 5.2 (AI), which recomputed printed cells of the five tables with exact
  Fresnel formulas; its report is in Part II. No other filter material has tabulated
  constants in the harmonic band in the group's library, so their models stay
  `untested`.
- 2026-12-22: Phase 2's open question 3 decided in part by John Travers: Chan et al.'s
  printed line uncertainties are kept as implemented, with the shared normalisation
  counted in addition; nothing changes. Recorded in the phase 2 report in Part II.
