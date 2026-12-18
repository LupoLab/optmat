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

1. The oscillator-strength models become entries of the gas registry, `euv/<gas>`, with:
   - the registry's interface, identity and digest;
   - qualified intervals, and a machine-readable record of the resonance lines, the
     thresholds and the intervals in which the entry is not a model of the absorption;
   - an uncertainty of the real and imaginary parts of the polarizability, derived from
     the stated accuracy of each ingredient and returned with its components.
2. `optmat.solid` gains the optics of a plane stack of films (complex amplitude
   reflection and transmission at any angle, both polarisations, with surface layers
   and interface roughness as stated parameters), a `reflectance` quantity, and curated
   optical constants for the filter materials, each with the range in which it holds.

Success is judged by: unchanged numbers for the existing construction; a stated
uncertainty that covers every held-out comparison (ab initio helium, the scattering
factors, the sum rules, the fitted models below the first line); the stack optics
reproducing analytic limits and the printed mirror reflectivities of Henke et al. [1];
and each filter material stating where its index comes from and where it fails.

### 2. Motivation and scope

**The use case.** solprop's proposal for high-harmonic generation (SEP 61, tracked in
[solprop#1032](https://github.com/LupoLab/solprop/issues/1032)) propagates the harmonic
band through the generating gas with optmat's complex index, then to a detector plane
through a metal filter and off a grazing-incidence mirror. It names what it takes from
optmat:

- the complex polarizability of each species on about $10^4$ frequencies;
- the line positions and thresholds, so that the frequency bins inside an interval for
  which optmat declares no model can be masked and their effect bounded;
- the uncertainty of each refractivity, cross-section and filter, which it carries as
  its own entry of an error budget;
- the complex transmission of a filter with its oxide layers, and the reflectance of a
  mirror and of a capillary wall at grazing incidence.

Its first phase starts on the released index and is not Final until the first three
items are released. The same data serve its design tools (absorption length, phase
matching, filter choice), which a laboratory uses without running a propagation.

**Why it cannot be done with what is released.** Two examples, computed with optmat
0.10.0 for this proposal:

- With an 800 nm driver in argon the ninth harmonic (13.95 eV) lies between argon's
  first resonance line (11.62 eV) and its threshold (15.76 eV). `euv_model("Ar")`
  returns a finite real index and zero absorption there, and nothing in the result says
  that the zero means "lines without widths", not "transparent".
- A free-standing 200 nm aluminium foil, from the released `table/Al`: the
  exponential law $T = e^{-4\pi k d/\lambda}$ overstates the transmission by a factor
  1.6 at 16 eV, 1.09 at 20 eV and 1.01 at 30 eV, because near its plasma edge
  aluminium reflects 23 % at one surface at 16 eV. Every published harmonic flux
  measured behind an aluminium filter depends on this number and on the oxide.

**In scope.**
- He, Ne, Ar, Kr, Xe above the first resonance: registry entries, the structure record,
  the uncertainty.
- Plane, isotropic, homogeneous layers with sharp or rough interfaces: amplitudes and
  powers at oblique incidence, s and p.
- Optical constants in the harmonic band (about 10 eV to 1 keV) of aluminium, amorphous
  alumina, zirconium, tin, indium, titanium, silicon, silicon nitride, beryllium,
  carbon and the polymer supports, and of the mirror materials already held (gold,
  silver, copper, silica).
- A `reflectance` quantity and a film `transmittance` quantity in the vocabulary.

**Out of scope.**
- The molecules in the extreme ultraviolet
  ([#17](https://github.com/LupoLab/optmat/issues/17)) and ions. The structure record
  is keyed by species so that either can be added by a later proposal.
- Line shapes between the first line and the threshold: natural, Doppler and pressure
  widths, and the absorption of dimers. They depend on the state of the gas and on the
  spectrum of the light, and are not a property of one atom. The interval is declared,
  not modelled (section 4.4).
- The density dependence of the index beyond Lorentz–Lorenz.
- Multilayer mirror design and optimisation, gratings, detector response, the diffuse
  scattering of a rough surface (only its loss from the specular beam), anisotropic or
  magnetic films, incoherent thick substrates, heating and damage of a filter.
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
  (`polarizability_sigma_au`). The default models stop just short of the first line:

  | Gas | `fit/<gas>` qualified down to | First line | Threshold in the model |
  |---|---|---|---|
  | He | 60.0 nm | 58.43 nm (21.218 eV) | 50.43 nm (24.587 eV) |
  | Ne | 76.0 nm | 74.37 nm (16.671 eV) | 57.40 nm (21.60 eV) |
  | Ar | 107.5 nm | 106.66 nm (11.624 eV) | 78.67 nm (15.760 eV) |
  | Kr | 125.0 nm | 123.58 nm (10.033 eV) | 88.56 nm (14.000 eV) |
  | Xe | 148.0 nm | 146.95 nm (8.437 eV) | 102.21 nm (12.130 eV) |

  Helium also lists the intercombination line at 20.964 eV (59.14 nm), with a
  strength of $2.8\times10^{-8}$. The threshold column is the first energy of the
  continuum data, not the curated ionisation energy.
- The hyperpolarizability `support` record of OEP 5 (TC-870) is the precedent for a
  public record of resonance limits and ionisation energies with their datasets and a
  digest.

**For the solids.**
- {doc}`../solid` and {doc}`../metals`: the convention $n + ik$, $k \ge 0$; table models
  `table/<material>` built from curated segments; a scattering-factor segment
  (`henke = "<element>"` with a curated `atom_density`) that no table uses, because for
  aluminium it gives $k$ 27 to 48 % low between 25 and 72 eV and 4 to 25 % high at the
  L edge (TC-645).
- Held in the harmonic band: `table/Al` (0.79 nm to 200 µm), `fit/SiO2` (down to
  24.8 nm), `fit/Si` (down to 31 nm), `table/Au`, `table/Ag`, `table/Cu`, and the
  datasets of evaporated amorphous alumina from 6 eV to 1.6 keV [11] (curated, `form =
  "film"`, used by no model).
- Scattering-factor files are held for Ag, Al, Ar, Au, C, Cu, F, H, He, Kr, N, Ne, O, S
  and Xe.
- Nothing computes a reflectance or a film transmittance. The vocabulary has
  `internal_transmittance` (bulk, per path length) and no `reflectance`.

**Register entries that bear on it.**
- TC-99 (open): the approximations of the distributions (the flat fill of the
  autoionising region, the pseudo-line, the sums, no line widths).
- TC-126 (open): neon; the sensitivity to the pseudo-line and to the line grades is not
  quantified.
- TC-88 (open): the scattering factors' sign convention and range of validity.
- TC-385 (open, a vocabulary decision): Henke et al.'s mirror reflectivities for
  alumina and silica, reproduced to 0.3 % from their scattering factors, are held as
  printed values because there is no `reflectance` quantity.
- TC-16: Liu's ab initio helium polarizability; its real parts above threshold are
  negative and could not be curated as `polarizability`.
- TC-68, TC-112, TC-710, TC-85: the photoabsorption records the distributions use.
- TC-645, TC-646: the scattering-factor segment and the spread of $k$ between sources
  in the vacuum ultraviolet (20 to 50 % for the noble metals).

**Issues.**
- solprop [#1032](https://github.com/LupoLab/solprop/issues/1032): the consumer.
- solprop [#1010](https://github.com/LupoLab/solprop/issues/1010) asks for a query of a
  model's qualified range and dropped absorption that has no side effects, because a
  warning is not a reliable route. The structure record of section 6 answers it for
  these entries.
- optmat [#17](https://github.com/LupoLab/optmat/issues/17) (molecules in the EUV):
  adjacent, not included.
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
beyond 30 keV. One region of it is scaled by a factor $c$ so that $S(-2)$ equals a reference
static polarizability $\alpha_0$ [7, 8, 9, 20]; the factors are 1.012 (He), 1.054 (Ne), 0.981 (Ar),
0.994 (Kr) and 1.0005 (Xe).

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

**Definition.** The distribution depends on a set of ingredients $p_j$, each with a
standard uncertainty $u_j$ taken from its source:

| Ingredient | What varies | Where $u_j$ comes from |
|---|---|---|
| continuum scale, per measured region | a common factor on $df/dE$ in that region | the source's stated systematic accuracy (the dataset's uncertainty field) |
| continuum points | each tabulated value | the per-point uncertainty where the source states one |
| line strengths | each $f_k$ | the source's stated accuracy, or the grade of a compiled line |
| line positions | each $\omega_k$ | the printed resolution (1 meV for the Chan et al. tables) |
| the series above the last listed line | its total strength | the difference between the tabulated total and the listed lines |
| the pseudo-line | its position within the interval it stands for | that interval (rectangular) |
| the fill of the autoionising region | the mean density between the two fine-structure limits | a measured mean if one is curated, otherwise a stated range (rectangular) |
| the join to the scattering factors and the tail | the density above the last measured energy | the difference from the measured data in the overlap; the departure of $S(0)$ from $Z$ |
| the reference $\alpha_0$ | the target of the constraint | its source's uncertainty |

A bounded ingredient with no distribution stated is given a rectangular one, $u_j$ =
half-range$/\sqrt{3}$, and is labelled as a choice.

**Sensitivities.** To first order $\delta\alpha(\omega) = \sum_j D_j(\omega)\,\delta p_j$.
Each unconstrained derivative is itself the polarizability of a perturbation of the
distribution and is evaluated by the same quadrature:

$$
\frac{\partial\alpha}{\partial f_k} = \frac{1}{\omega_k^2-\omega^2}, \qquad
\frac{\partial\alpha}{\partial\omega_k} = -\frac{2 f_k\omega_k}{(\omega_k^2-\omega^2)^2},
\qquad
\frac{\partial\alpha}{\partial c_r} =
 \mathrm{P}\!\!\int_r\frac{df/dE}{E^2-\omega^2}\,dE
 + \frac{i\pi}{2\omega}\frac{df}{dE}(\omega)\,\mathbf{1}_r(\omega)
$$

for a line strength, a line position and the scale $c_r$ of a region $r$.

The constraint couples them. After any perturbation the constrained region's factor
$c$ is re-solved so that $S(-2) = \alpha_0$, hence

$$
D_j(\omega) = \frac{\partial\alpha}{\partial p_j}
 - \frac{\partial S(-2)/\partial p_j}{\partial S(-2)/\partial c}\,
   \frac{\partial\alpha}{\partial c}, \qquad
D_{\alpha_0}(\omega) = \frac{1}{\partial S(-2)/\partial c}\,\frac{\partial\alpha}{\partial c}.
$$

Because $S(-2)$ weights low energies, the constraint removes a common scale error of
the valence region to first order and leaves errors of shape: strength moved between
the lines, the fill, and the continuum at fixed static polarizability. This is why the
fill matters most for xenon: without it xenon's factor would be 1.30, krypton's 1.10
and argon's 1.006 ({doc}`../euv`).

**The result.** With independent ingredients,

$$
u^2(\operatorname{Re}\alpha) = \sum_j u_j^2\,(\operatorname{Re} D_j)^2, \qquad
u^2(\operatorname{Im}\alpha) = \sum_j u_j^2\,(\operatorname{Im} D_j)^2, \qquad
\operatorname{cov} = \sum_j u_j^2\,\operatorname{Re} D_j\,\operatorname{Im} D_j,
$$

and the covariance between two frequencies is the same sum with the two frequencies'
sensitivities. The components $u_j D_j(\omega)$ are returned, not only the sums: an
error of the continuum scale moves every harmonic's absorption together, and a
consumer that integrates along a gas column or solves for a phase-matching pressure
needs that correlation.

**Sizes**, to show what dominates (argon, unconstrained, computed with optmat 0.10.0):
- scaling the continuum below 100 eV by 5 % moves $\operatorname{Im}\alpha$ by 5 %
  where it is measured and $\operatorname{Re}\alpha$ by $+0.52$ a.u. at 18 eV,
  $-0.19$ at 25 eV and $-0.37$ at 30 eV;
- raising every line strength by 10 % moves $\operatorname{Re}\alpha$ by $-0.52$ a.u.
  at 18 eV and $-0.09$ at 30 eV, and $\operatorname{Im}\alpha$ not at all above the
  threshold.

**Statement per interval.** The uncertainty is a function of frequency, and each
qualified interval also carries a summary: the ingredients that contribute there with
their $u_j$ and sources, and the largest $u(\operatorname{Re}\alpha)/\lvert\alpha\rvert$
and $u(\operatorname{Im}\alpha)/\operatorname{Im}\alpha$ in the interval.

**What it does not cover.** Structure narrower than the energy step of the continuum
data, and anything that depends on the density or the spectrum of the light. Those are
declared by intervals (next section), not by a number.

#### 4.4 Between the first line and the threshold

There the distribution is a set of delta functions. $\operatorname{Im}\alpha$ is zero
between them and $\operatorname{Re}\alpha$ diverges at each. A real gas absorbs in
lines whose widths are set by the natural lifetime, the Doppler effect and collisions,
and a harmonic of finite bandwidth loses an amount that depends on its overlap with the
lines and saturates with the column density. That loss is not a cross-section times a
column, and no per-atom quantity gives it. What the atom does give is the list
$(\omega_k, f_k)$ and, between the lines, the real part.

Three classes of interval follow, and the interface states which one a frequency is
in:

- **Qualified.** Above the highest valence threshold, where the continuum is measured
  and smooth on the scale of its tabulation: both parts, with the uncertainty of 4.3.
- **`lines`.** From the first listed line to the first threshold: the real part between
  the lines, with an uncertainty dominated by the line positions (a 1 meV rounding
  moves it by about 1 % at a detuning of 0.1 eV), and no absorption. The imaginary part
  is returned as NaN, never as zero.
- **`averaged`.** Where resonances exist that the data do not resolve and the model
  holds a mean: between the $^2P_{3/2}$ and $^2P_{1/2}$ limits of Ar, Kr and Xe, where
  the autoionising series is replaced by a flat fill (TC-99), and any narrow resonance
  inside a continuum whose tabulation steps over it (the doubly excited series of
  helium is the expected case, for which no source is curated yet; which must be listed
  is Q5). Both parts are
  returned and are means over the interval; they are flagged.

Below the first line the entry evaluates and is outside its intervals: the fitted
models are better there ({doc}`../euv`), and the warning says so.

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
decaying exponentials appear ($\lvert e^{i\phi_j}\rvert \le 1$), which keeps it stable
for an opaque layer, where the matrix product loses all precision. Its reflection part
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
\operatorname{Im} n_j = 2 r_e\lambda\sum_q N_q f_{2q}$ (Henke et al.'s Eqs. (43) and
(44) [1]). This is the usual filter-transmission formula. Section 2 shows where it
fails for aluminium: below about 30 eV.

**Grazing incidence.** A mirror is the same stack with the substrate as the exit
medium. At the grazing angle $\theta = \pi/2 - \theta_0$ from vacuum, $\kappa_0 =
\sin\theta$ and, for a bare surface of index $n = 1 - \delta + i\beta$,

$$
r_s = \frac{\sin\theta - \sqrt{n^2 - \cos^2\theta}}{\sin\theta + \sqrt{n^2 - \cos^2\theta}},
\qquad n^2 - \cos^2\theta \approx \sin^2\theta - 2\delta + 2i\beta,
$$

the approximation being Henke et al.'s Eq. (53) [1] in this sign convention, with the
critical angle $\theta_c = \sqrt{2\delta}$. optmat uses the exact form.

#### 4.6 Roughness

A rough interface loses specular amplitude. Two factors on $r_{ij}$ are in common use,
for a surface whose height has a Gaussian distribution of r.m.s. width $\sigma$:

$$
r_{ij} \to r_{ij}\,e^{-2k_0^2\kappa_i^2\sigma^2} \quad\text{(Debye–Waller)}, \qquad
r_{ij} \to r_{ij}\,e^{-2k_0^2\kappa_i\kappa_j\sigma^2} \quad\text{(Névot–Croce)}.
$$

The first is the form used for extreme-ultraviolet mirrors, $R = R_0
\exp[-(4\pi\sigma\cos\theta_0/\lambda)^2]$, given for $\lambda \gg \sigma$ [15, 17].
The second uses the normal wavevector on both sides. They agree when $\kappa_j \approx
\kappa_i$, far above the critical angle. Below it $\kappa_j$ is nearly imaginary and the
second factor is nearly a pure phase: the field does not reach into the surface and the
reflectance is hardly reduced, whereas the first factor still applies its full loss.
Henke et al. describe roughness that is fine on the scale of the illuminated zone as an
interface whose density varies with depth [1], which is the picture behind the second
factor.

Validity, as proposed here: $k_0\lvert\kappa\rvert\sigma \lesssim 1$; the specular beam
only (the scattered light is counted as lost); no figure error or waviness, which
changes the local angle and belongs to the geometry. The primary paper of Névot and
Croce is not in hand, and neither is a treatment of how the lateral correlation length
selects between the two factors. Until they are, both factors are offered, the choice
is recorded with the result, and neither is described as validated (Q8).

#### 4.7 Surface layers, density, and the limits of scattering-factor indices

**The native oxide of aluminium.** An aluminium foil carries amorphous alumina on both
faces. The thickness is not a property of the material: it depends on the exposure.
Harth et al. quote 2 to 8 nm per face and assume 5 nm [18]; Higuet et al. compare their
measured foil with a calculation for 5 nm on each side [19]. It is therefore a stated
parameter of a stack, with the range documented and no silent default (Q7). The oxide
consumes metal: an oxide of thickness $d_\mathrm{ox}$ replaces a metal thickness
$d_\mathrm{ox}\cdot 2N_\mathrm{Al_2O_3}/N_\mathrm{Al}$, with $N$ the number densities of
formula units and atoms; the density of the amorphous oxide is a quantity to curate.

**Contamination.** A carbon-containing layer is commonly reported to grow on optics
under extreme-ultraviolet light. It enters the same way: a layer of a stated material,
thickness and density. No source for its composition or thickness is curated or in
hand, and no range is invented.

**Density.** An index built from scattering factors is linear in the number density.
Films differ from the bulk in density, stoichiometry and porosity ({doc}`../solid`). For transmission in the
thin-absorber limit only the areal density $N d$ matters, so a density error is a
thickness error. For reflection it is not: $\theta_c \propto \sqrt{N}$. The density is
therefore an explicit input of every scattering-factor layer, recorded in the result.

**Limits.** Henke et al. state that treating the atoms as independent "is a good
assumption for photon energies above about 50 eV and which are sufficiently outside the
absorption threshold regions" [1]. The service that distributes the files gives about
30 eV. optmat's own test agrees with the stricter statement: for aluminium the
scattering factors miss $k$ by 27 to 48 % between 25 and 72 eV (TC-645). Three
consequences:

- the pass bands of the low-energy filters (aluminium below its L edge at 72.7 eV, and
  silicon, tin and indium below theirs) lie where scattering factors cannot be used, so
  these materials need measured optical constants;
- a scattering-factor index is qualified above 50 eV only, with a window around each
  edge excluded (its width is Q11), and never has a status above `comparison`;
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
  1.6 keV, with no stated uncertainty;
- Rife and Osantowski [15], for two silica-based mirror materials;
- Henke et al.'s Table III [1]: the reflectivities of alumina and silica mirrors are
  extracted and held as printed (TC-385).

**In the library, read for this proposal, not yet curated:** Luce et al. [16],
Takahashi et al. [17], Harth et al. [18], Higuet et al. [19].

**To be requested.** None of these is in the library; none is cited from memory, and
each is identified from a registry when it is requested.
- *Stated accuracies for the uncertainty (phase 2):* a high-resolution photoabsorption
  measurement of Ar, Kr and Xe between their two fine-structure limits, for the mean of
  the autoionising region; the accuracy grades of the compiled lines, which the NIST
  record carries but the configuration does not use.
- *Thin-film method (citation only; nothing is transcribed):* Parratt's paper on the
  recursion, Abelès' on the characteristic matrix, and a standard text.
- *Roughness:* the paper of Névot and Croce, and a treatment of the validity of the two
  factors against the lateral correlation length.
- *Optical constants in the harmonic band,* measured on films, for zirconium, tin,
  indium, titanium, beryllium, silicon (from 40 eV through the L edge), silicon nitride,
  amorphous carbon and the polymer supports (parylene, polyimide). The handbook series
  of which optmat holds one chapter (silica, TC-325) and the transmission measurements
  behind the public scattering-factor service are where the search starts.
- *Aluminium's oxide:* the source behind the 2 to 8 nm that Harth et al. quote, and a
  second set of optical constants of amorphous alumina to compare with the DESY report.
- *Carbon contamination:* a measured growth or thickness range.
- *Scattering-factor files* for Be, Si, Cl, Ti, Zr, In and Sn from the same public
  service as the fifteen held, on the terms settled in Q10.
- *Validators for the films:* measured transmittances of free-standing filters of known
  thickness, and the other eight mirrors of Henke et al.'s Table III (Be, C, Al, Ni, Cu,
  Mo, Pt, Au), which are in hand but not extracted.

**To be extracted or transcribed.**
- From [1], Table III: the remaining mirrors, as `reflectance`.
- From [6], Table II: the real parts above threshold, once the vocabulary allows them.
- Whether the DESY report's carbon data [11] are usable; its title covers carbon and
  only Al, Cu, Ag, Au and alumina were extracted.

**Vocabulary.**
- New: `reflectance` (dimensionless; parameters: the grazing angle or the angle of
  incidence, the polarisation, and the surface's stated roughness where given). This
  is the decision TC-385 asks for.
- New: `transmittance` of a film (dimensionless; parameters: thickness, angle,
  polarisation, and what the film is mounted on).
- Changed: `polarizability` admits negative values, or a real-part quantity is added
  beside `polarizability_imaginary` (Q12).
- Existing and sufficient: `oscillator_strength`, `differential_oscillator_strength`,
  `photoionization_cross_section`, `level_energy`, `ionization_energy`,
  `refractive_index`, `extinction_coefficient`, `refractive_index_decrement`,
  `atom_density` (with `form = "film"` for a film's density).
- A model `kind` for a model constructed from a measured distribution (Q1).

**Validators**, held out of every constraint:
- Liu's ab initio helium [6]: $\operatorname{Im}\alpha$ agrees to 1 % today;
  $\operatorname{Re}\alpha$ above threshold becomes a validator;
- Henke et al.'s $f_1$ for the gases above 70 eV (1 % for helium today);
- the moments $S(-4)$ and $S(-6)$ against ab initio values (neon: 0.8 % and 3.4 % low,
  TC-92, TC-126) and $S(0)$ against $Z$ (1.979, 9.72, 18.51, 34.51 and 50.85 for He to
  Xe);
- the fitted models below the first line;
- Henke et al.'s Table III for the stack optics; measured filter transmittances for the
  filter materials.

**Uncertainty expected.** For the gases, where the continuum is measured: a few per
cent in $\operatorname{Im}\alpha$ (the sources state 1 to 2 % for helium and 5 % for
the Chan et al. continua), and an absolute uncertainty of $\operatorname{Re}\alpha$ of
a few per cent of the static value, larger within a few eV of the threshold of Kr and
Xe, where the fill dominates. For the films the spread between published optical
constants (20 to 50 % in $k$ for the noble metals, TC-646) and the oxide thickness
dominate; they are stated as ranges, per material and layer.

### 6. Proposed interface

**The gases.**

```text
import optmat.gas.models as gm

m = gm.model("euv/Ar")                  # a registry model: absorbing, Im alpha > 0
m.intervals                             # qualified intervals, vacuum wavelength, m
m.gaps                                  # tuple of Gap: the declared intervals around them
alpha = m.complex_polarizability(wl)    # C m^2/V; in a "lines" gap Re finite, Im NaN
n = m.refractive_index(wl, state)       # complex, Lorentz-Lorenz; NaN where alpha is
sigma = m.absorption_cross_section(wl)  # m^2; NaN in a "lines" gap

u = m.polarizability_uncertainty(wl)    # phase 2
u.real, u.imag                          # standard uncertainties, C m^2/V
u.correlation                           # between the two parts, per wavelength
u.components                            # ingredient -> complex u_j D_j(omega)

s = gm.spectral_structure("Ar")         # evaluates nothing, warns of nothing
s.first_resonance                       # energy, dataset, uncertainty
s.thresholds                            # each limit of the ion, the same fields
s.lines                                 # energies and strengths, with their datasets
s.gaps                                  # the same tuple as m.gaps
s.digest
```

- A `Gap` has `lower` and `upper` (vacuum wavelength, m), `kind` (`lines`, `averaged`
  or `edge`), `real_part` (whether the real part is given), `absorption` (`none` or
  `mean`) and `reason`. It is frozen and has no register number in its text
  ([#50](https://github.com/LupoLab/optmat/issues/50)).
- On a grid nothing raises. Outside the intervals the model warns once
  (`ModelRangeWarning`, naming the gap and its kind) and returns what the gap's fields
  say. `warn=False` silences it, as for every registry model, and `spectral_structure`
  gives the same information without a call.
- `gm.models("Ar")` lists `euv/Ar`. `gm.default_model("Ar")` is unchanged.
- `optmat.gas.euv.euv_model` stays and returns the same numbers; its `ComplexModel` and
  the registry entry share one distribution.
- A dense state is not refused, and nothing beyond Lorentz–Lorenz is applied to it.
  Exactly at a line the real part and its uncertainty are infinite, as today.

**The films.**

```text
from optmat.solid import films

oxide = films.Layer("Al2O3_amorphous", 5e-9)          # material, thickness (m)
foil = films.Stack([oxide, films.Layer("Al", 200e-9), oxide])   # incidence side first
a = foil.amplitudes(wl, angle=0.0, polarization="s")
a.transmission, a.reflection                          # complex amplitudes
a.transmittance, a.reflectance, a.absorptance         # powers
a.relative_transmission                               # t against the same vacuum path
a.outside                                             # per layer: where its model does not hold

mirror = films.Stack([films.Layer("Au", 30e-9, roughness=0.3e-9)], substrate="SiO2")
R = mirror.amplitudes(wl, grazing_angle=0.087, polarization="p").reflectance

zr = films.Layer("Zr", 200e-9, model="henke/Zr", density=film_density)   # atoms per m^3
```

- A `Layer` takes a material or a model of the solid registry, a thickness in metres
  (`inf` only for the substrate), an optional r.m.s. roughness of its upper interface
  and, for a scattering-factor model, the density. The default model of a material is
  the registry's.
- `amplitudes` takes wavelengths (any shape), one angle or an array broadcast against
  them, `polarization` (`"s"` or `"p"`; the unpolarised power is the mean of the two)
  and `roughness_factor` (`"nevot-croce"` or `"debye-waller"`).
- The result carries the identity of every layer's model, the thicknesses, densities
  and the roughness factor, with one digest, so that a stored transmission names what
  made it.
- Where a layer's model is outside its range the values are still returned and
  `outside` says so; a layer whose model has no value there gives NaN.
- Refused: a negative thickness or roughness; an absorbing incidence medium; an angle
  at or beyond grazing ($\theta_0 \ge \pi/2$); a scattering-factor layer without a
  density.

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

- *Linear sensitivities* (recommended): one extra distribution per ingredient, evaluated
  with the existing quadrature and cached on the model's own grid; the constraint
  applied analytically as in 4.3.
- *An ensemble*: resample the ingredients and rebuild the model each time. It needs no
  linearisation and costs a full construction per sample. It is kept as the test of the
  linear result, not as the method.

**Cost.** The principal-value quadrature takes 0.5 s for $10^4$ frequencies today (a
Python loop over frequencies). A dozen sensitivities would multiply that, so the
quadrature is vectorised and the sensitivities are tabulated once and interpolated.
The target is $10^4$ frequencies with their uncertainty in under a second.

**The frequency derivative** the base class requires is the analytic derivative of the
same quadrature, checked against a finite difference; it is undefined at a line.

**The films: where the optics lives.**

| Option | Notes |
|---|---|
| A. `optmat.solid.films`, a small module on the solid registry (**recommended**) | about a hundred lines of arithmetic; no dependency; lets curated transmittances and reflectances be reproduced inside optmat |
| B. In solprop, with optmat supplying indices only | optmat could then not validate its own film data against measured transmittances, and TC-385 would stay printed-only |
| C. A third-party thin-film package | a new dependency for one recursion, with its own sign and polarisation conventions |

**The filter materials.** For each material, in order of preference: a table model
from measured film constants; where the measurements stop, a scattering-factor segment
above 50 eV with its edge windows excluded and a stated density. A material held only
from scattering factors is registered as `henke/<element>` with status `comparison`.
Compounds and polymers are sums over their atoms at a stated composition and density.

**Data format.** The EUV configuration files gain a table of gaps and a table of
uncertainty inputs, each entry naming its dataset. A new `films.toml` under the solid
data holds, per material, the surface layers known to form, their thickness ranges and
the film densities, each with its dataset. The source schema is unchanged apart from
the two quantities of section 5.

**Dependencies.** None new.

### 8. Verification and validation

| Check | Quantity compared | What sets the tolerance |
|---|---|---|
| The registry entry against `euv_model` | $\alpha(\omega)$ on a grid across every interval | rounding: they share the distribution |
| The numbers of {doc}`../euv` | the factors, $S(0)$, the agreement with the fits | unchanged to the printed digits |
| Kramers–Kronig consistency | $\operatorname{Re}\alpha$ recomputed from the returned $\operatorname{Im}\alpha$ and the lines | the quadrature's convergence, measured by halving the grid |
| The static limit and $S(-2)$ | $\alpha(0)$ against the constraint target | the solver's tolerance (TC-736) |
| The structure record | first line and thresholds against the curated level and ionisation-energy datasets | exact: the same datasets |
| Gaps | NaN in the imaginary part across every `lines` gap; no zero | exact |
| Linear sensitivities against an ensemble | $u(\operatorname{Re}\alpha)$, $u(\operatorname{Im}\alpha)$ | the ensemble's sampling error |
| Coverage | each validator of section 5 against the stated uncertainty | the difference lies within twice the combined standard uncertainty of the model and the validator; a failure is recorded as a finding, and the uncertainty is not widened to hide it |
| Stack optics, analytic | one interface against Fresnel; one film against the Airy formula; $R + T = 1$ for real indices; reciprocity of $T$; a quarter-wave layer | rounding |
| Stack optics, stability | an opaque layer (optical depth 50) against the single-interface reflectance | rounding |
| Thin-absorber limit | $T$ against the exponential law for $\lvert n - 1\rvert \to 0$ | second order in $n - 1$, computed |
| Grazing reflectance | Henke et al.'s Table III [1] from their own scattering factors | the 0.3 % already achieved by hand (TC-385), which the printed digits set |
| Roughness | both factors against the smooth result as $\sigma \to 0$; their agreement far above the critical angle | rounding; second order in $\kappa_i - \kappa_j$ |
| Filter materials | measured transmittances of foils of known thickness | the stated accuracy of the measurement and of the foil's thickness |

**solprop's qualification.** Its comparison of optmat's data with published design
numbers and its range for a reflecting capillary wall rest on these checks; it repeats
none of them. Its budget entry for optmat's data takes the components of 4.3 and the
ranges of the film data as they are returned.

### 9. Documentation

- {doc}`../euv`: the registry entry, the three classes of interval, the structure
  record, the uncertainty and its components with a table per gas and interval; the
  comparison with each validator.
- {doc}`../gas_models`: `euv/<gas>` in the lists, and how it relates to `fit/<gas>`.
- A new manual page, "Films, filters and mirrors": the stack optics and its
  conventions (including the sign of $r_p$), the roughness factors and their validity,
  each filter material with the origin and range of its index, the oxide and
  contamination layers with their documented ranges, and worked examples (an aluminium
  filter with its oxide; a gold mirror at grazing incidence).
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
- `euv_model` and `ComplexModel` keep their behaviour. In a `lines` gap the registry
  entry returns NaN for the imaginary part where `ComplexModel` returns zero: the two
  differ there by design, and the manual says so.
- No stored fit is re-run. The EUV configuration files change format (added tables);
  their numbers do not.
- The public surface grows: the registry names `euv/<gas>`, `Gap`, `spectral_structure`,
  `absorption_cross_section`, `polarizability_uncertainty`, and `optmat.solid.films`.
  The snapshot of the declared surface is updated in the phase that adds each.
- solprop consumes all of it through
  [solprop#1032](https://github.com/LupoLab/solprop/issues/1032), and the structure
  record answers [solprop#1010](https://github.com/LupoLab/solprop/issues/1010) for
  these entries. Phases 1 and 2 together are what that proposal waits for before it is
  Final.
- Register entries affected: TC-99 and TC-126 are narrowed or closed by phase 2;
  TC-385 is decided by phase 3; TC-88's convention note is closed by the manual page;
  TC-16's format gap is closed by Q12.

### 11. Alternatives considered

- **A single percentage per gas in the manual.** It cannot say that the uncertainty of
  the real part is absolute and changes character at the sign change, or that the
  errors of different harmonics are correlated. Rejected.
- **Line widths between the first line and the threshold.** It would make the entry an
  absorption model there, but the widths depend on pressure, temperature and
  isotopes, and the loss of a broadband harmonic is not a cross-section times a column.
  A consumer that wants it has the line list. Rejected for this OEP.
- **Zero, or an error, in the gap.** Zero is what misleads today. An error breaks an
  evaluation on a grid, which optmat avoids (the two-photon models return NaN where
  they have no value, {doc}`../propagation`). Rejected.
- **Everything from scattering factors**, as the public transmission calculators do.
  It fails below 50 eV, where most harmonic filters are used (TC-645). Kept only as the
  fallback above 50 eV.
- **The exponential law only.** Wrong by a factor 1.6 for aluminium at 16 eV, and it
  gives no phase and no mirror. Rejected.
- **A default oxide thickness.** It would put an unstated assumption into every
  transmission. Rejected in favour of a required statement (Q7).
- **Options B and C of section 7**, for the reasons given there.

### 12. Phases

Each phase merges on its own with a green gate.

**Phase 1 — the registry entries and the structure record.**
- Deliverables: `euv/<gas>` for He, Ne, Ar, Kr, Xe; `gaps`; `spectral_structure`;
  `absorption_cross_section`; the frequency derivative; the vectorised quadrature;
  identity and digest; the manual pages; the surface snapshot.
- Register: the gaps of each gas with their sources; the status of the entries (Q1).
- Verifies: the first six rows of section 8.

**Phase 2 — the uncertainty.**
- Deliverables: the uncertainty inputs curated per gas (the systematic and per-point
  accuracies, the line grades, the ranges of the bounded ingredients);
  `polarizability_uncertainty` with its components; Liu's real parts as validators; the
  per-interval tables in the manual.
- Register: each ingredient's $u_j$ and its source; each coverage result; TC-99 and
  TC-126 updated.
- Verifies: the ensemble and coverage rows.

**Phase 3 — the stack optics, on materials already held.**
- Deliverables: `optmat.solid.films` (`Layer`, `Stack`, `amplitudes`); the
  `reflectance` and `transmittance` quantities; a table model of amorphous alumina from
  the curated DESY datasets; the remaining mirrors of Henke et al.'s Table III
  extracted; the manual page with aluminium, alumina, silica, silicon, gold, silver and
  copper.
- Register: TC-385 decided; the alumina table; the roughness factors' status.
- Verifies: the stack rows and the grazing-reflectance row.
- It does not depend on phases 1 and 2.

**Phase 4 — the filter materials.**
- Deliverables, one material at a time, each mergeable alone: the measured constants
  curated and a table model built; the scattering-factor file and the `henke/<element>`
  model with its edge windows; the film density and surface layers in `films.toml`; the
  material's section of the manual page.
- Order: zirconium, silicon through its L edge, tin, indium, titanium, beryllium,
  carbon, silicon nitride, the polymers. A material whose measured constants cannot be
  obtained is registered from scattering factors above 50 eV only, as `comparison`, and
  is listed on {doc}`../wanted`.
- Register: each source, each join between segments, each density.
- Verifies: the filter-materials row.

### 13. Open questions

- **Q1 — the status and kind of `euv/<gas>`.** `validated` means a default with a
  stated uncertainty; `comparison` means a literature form kept for comparison. The
  entry is neither after phase 1. *Recommended:* `provisional` after phase 1, with the
  reason that its uncertainty is not yet stated; `validated` within its intervals after
  phase 2; a second named default per gas for the region above the first resonance,
  with `default_model(gas)` unchanged; a new model kind for a model constructed from a
  measured distribution. To settle before acceptance.
- **Q2 — the value in a `lines` gap.** *Recommended:* the real part finite, the
  imaginary part NaN, so the complex index is NaN there and the real polarizability
  remains available. The alternative is NaN for both. Before acceptance.
- **Q3 — a source's stated accuracy with no split into common and per-point parts.**
  *Recommended:* treat it as a common scale of its region, which is the larger effect
  on the real part, and say so per source. Phase 2.
- **Q4 — the range of the autoionising fill** if no measured mean is curated.
  *Recommended:* rectangular between no fill and twice the present fill, labelled as a
  choice, and the measurement requested. Phase 2.
- **Q5 — which narrow resonances inside the continua become `averaged` gaps.** The
  helium doubly excited series is the known case; the others are to be listed from the
  curated level data against each continuum's energy step. Phase 1, with sources.
- **Q6 — whether optmat returns a combined uncertainty for a film.** *Recommended:*
  no. It returns the first-order sensitivities of $\ln T$ and $R$ to each layer's
  thickness, density, $n$ and $k$, and the curated ranges; the consumer combines them
  with what it knows of its own foil. Phase 3.
- **Q7 — the oxide of aluminium.** *Recommended:* no default; a layer must be stated
  (zero is allowed), and the manual gives the range. Whether a foil's nominal thickness
  is the metal before or after oxidation is stated by the caller, with a helper that
  converts. Phase 3.
- **Q8 — the roughness factor.** *Recommended:* Névot–Croce as the factor applied by
  default when a roughness is given, Debye–Waller for comparison, both marked as not
  validated until the primary sources are read. Phase 3.
- **Q9 — the density of a scattering-factor layer.** *Recommended:* required, with the
  bulk value available by name, so that a film at bulk density is a stated choice.
  Phase 4.
- **Q10 — redistribution of further scattering-factor files.** The fifteen held are
  redistributed unchanged under a third-party notice, the service stating no licence
  terms. The maintainer decides whether seven more follow on the same basis. Before
  phase 4.
- **Q11 — the excluded window around an absorption edge** of a scattering-factor
  index. To be set per material from the comparison with measured constants; aluminium
  (TC-645) is the first case. Phase 4.
- **Q12 — negative real polarizabilities in the vocabulary.** *Recommended:* relax the
  bound on `polarizability` for datasets above the first resonance. Phase 2.
- **Q13 — compounds and polymers.** *Recommended:* sums of atomic factors above 50 eV
  at a stated composition and density, `comparison` only, until measured constants are
  held. Phase 4.

### 14. References

Curated as source records unless marked (the record's id in brackets). Every reference
marked "not yet curated" was read in the group's paper library for this proposal.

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

## Part II — Implementation record

None yet.

## Part III — History

- 2026-12-18: Drafted.
- 2026-12-18: Tracking issue opened, [#56](https://github.com/LupoLab/optmat/issues/56).
