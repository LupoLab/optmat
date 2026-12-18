# OEP 12 — Photorecombination amplitudes of the rare gases

| | |
|---|---|
| **OEP** | 12 |
| **Title** | Photorecombination amplitudes of the rare gases |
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

A model of high-harmonic generation that replaces the plane wave of the strong-field
approximation by the atom's own continuum needs one complex number per photon energy:
the dipole amplitude with which an electron returning along the polarisation axis
recombines into the valence shell. optmat holds the total photoabsorption cross-sections
of helium, neon, argon, krypton and xenon, but no amplitude, no partial cross-section
and no angular distribution. This OEP proposes a curated table, for the valence shell
of each of the five gases, of the real radial dipole and the short-range phase shift of
each partial wave against energy, in one stated normalisation and phase convention, and
the function that assembles the amplitude on the axis from them. The modulus is tied to
measurement: in LS coupling the measured partial cross-section and asymmetry parameter
fix the squared amplitude on the axis exactly (section 4.5). The phase cannot be
measured that way and comes from a one-electron calculation in a stated potential.
Success is judged by the analytic hydrogen atom, by the plane-wave limit, by the
identities that tie the assembled amplitude to the cross-section and the asymmetry
parameter it implies, by measured asymmetry parameters held out of the table, and by a
stated uncertainty of the modulus and of the phase at every tabulated energy.

### 2. Motivation and scope

**The use.** solprop's proposal for high-harmonic generation
([solprop issue #1032](https://github.com/LupoLab/solprop/issues/1032)) computes the
single-atom emission in the strong-field approximation and corrects its recombination
step by the ratio of the atom's photorecombination amplitude to the model's plane-wave
dipole. It asks optmat for that amplitude for the five rare gases: the radial dipole and
the phase shift of each partial wave against photon energy, in a stated normalisation
and phase convention, with the sum of squares tied to measured partial cross-sections
and the ratio and relative phase checked against measured asymmetry parameters. With no
table the correction is refused there, so the need is a blocking one for that mode.

**Why it is a material property.** The amplitude belongs to the field-free atom. It is
the same matrix element as one-photon ionisation of the valence shell, taken with the
other boundary condition (section 4.3). Its squared modulus is fixed by quantities
optmat already curates or should; only its phase is new.

**Why a number from one paper will not do.** The one-electron amplitude depends on the
potential and on the form of the dipole operator. For argon, whose measured Cooper
minimum Bhardwaj et al. put near 50 eV [9], one-electron calculations give the minimum
of the amplitude at 44 eV in the length form and 86 eV in the acceleration form in a
Hartree–Fock–Slater potential [9], near 42 eV in Tong and Lin's potential and near
50 eV in Muller's [8], and at 51.6 eV in a third potential [10]. A table that an
absolute harmonic yield rests on has to say which of these it is and how far it can be
trusted.

**In scope:**

- the valence shell of He ($1s$), Ne ($2p$), Ar ($3p$), Kr ($4p$) and Xe ($5p$), the
  ion left in its ground term;
- the pieces: the radial dipole of each allowed partial wave (the $p$ wave for helium,
  the $s$ and $d$ waves for the others), its short-range phase shift and the Coulomb
  phase, against energy from threshold upward;
- the amplitude on the polarisation axis assembled from them for the magnetic sublevel
  $m = 0$, with either boundary condition, and the plane-wave amplitude in the same
  convention;
- the measured partial cross-sections and asymmetry parameters that fix the modulus,
  as curated datasets with their uncertainties;
- atomic hydrogen as the analytic reference;
- the photon-energy intervals each table is qualified on, and the gaps.

**Out of scope:**

- molecules, whose amplitude depends on orientation and on the nuclear geometry;
- inner shells and the $ns$ subshell, unless a source used for the valence shell gives
  them at no cost, and then as curated data without an interface;
- ions, unless stated: hydrogen-like He$^+$ follows from section 4.8 at no cost, and
  every other ion belongs to the proposal on ions;
- the amplitude away from the axis, and the sublevels $m = \pm 1$;
- dressing of the amplitude by the strong field, and recombination in a field;
- the returning wave packet, the harmonic spectrum and its phase matching, which are
  the propagation code's;
- radiative-recombination rate coefficients of a plasma, which are a thermal average of
  the same cross-section and a different product.

### 3. Context

**What optmat has today.**

- {doc}`../euv` and `optmat.gas.euv` give each gas's complex polarizability above its
  ionisation threshold from a curated oscillator-strength distribution. The continua
  are **total** photoabsorption: Samson et al.'s helium from 24.587 to 120 eV at 1 to
  2 % (`samson_1994`, TC-85) [1], and Chan et al.'s dipole (e,e) spectra of neon
  (`chan_1992_neon`, TC-112) [2] and of argon, krypton and xenon (`chan_1992`, TC-68)
  [3]. The module's constant `MB_PER_INVERSE_EV`, 109.761 Mb per eV$^{-1}$ of
  $df/dE$, is the conversion this proposal uses.
- The same records mark where the continuum is not smooth: helium's two-electron
  resonances between 60.15 and 72.55 eV, neon's $2s \to np$ resonances between 44.98
  and 48.83 eV and argon's $3s \to np$ window resonances between 26.61 and 29.10 eV
  (`sakamoto_2010`) [6].
- {doc}`../ionisation` gives the ionisation energies (He 24.5874, Ne 21.5645,
  Ar 15.7596, Kr 13.9996 and Xe 12.1298 eV, `nist_asd_2026`) [7] and the asymptotic
  coefficients of the valence orbitals (`tong_2002`, TC-445) [5].
- `tong_2005` holds the parameters of Tong and Lin's one-electron potentials for He,
  Ne, Ar, Ne$^+$ and Ar$^+$ as curated datasets (TC-447) [4]; hydrogen's is the bare
  Coulomb potential. {doc}`../ionisation_rates` compares its rate models with
  one-electron calculations in those potentials. There is no potential for krypton or
  xenon.
- Atomic hydrogen is a material (TC-833).
- The vocabulary has `photoionization_cross_section`,
  `excited_state_photoionization_cross_section` and `transition_dipole_moment` (between
  bound states). It has no partial cross-section of a subshell, no asymmetry
  parameter, no bound–free radial dipole and no scattering phase shift.

**Issues.** No open optmat issue concerns these amplitudes. The request is
[solprop issue #1032](https://github.com/LupoLab/solprop/issues/1032). optmat's
[#12](https://github.com/LupoLab/optmat/issues/12), the reference data still wanted for
ionisation rates, is adjacent and not a prerequisite. This OEP's tracking issue is
[#58](https://github.com/LupoLab/optmat/issues/58).

**Prior OEPs.** None is required. The declared intervals and the model identity follow
the pattern of [OEP 1](archive/oep-0001-propagation-interface.md).

### 4. Theory

This section is written in Hartree atomic units ($\hbar = m_e = e = 4\pi\varepsilon_0
= 1$), a departure from the SI of {doc}`../conventions` made because every source
uses them. The SI forms of what crosses the interface are in section 4.9. Matrix
elements are of the coordinate $z$, not of the dipole operator $-ez$. The polarisation
is linear along $z$. $\alpha$ is the fine-structure constant, $\omega$ the photon
energy, $I_p$ the threshold of the channel, $\varepsilon = \omega - I_p = k^2/2$ the
electron's energy and $Z$ the charge of the residual ion (1 for a neutral atom).

Signs and normalisations are the whole content of this table, so each convention below
is numbered and is fixed by this OEP.

#### 4.1 The states

**C1, the bound orbital.**
$\phi_{nlm}(\mathbf r) = r^{-1} P_{nl}(r)\, Y_{lm}(\hat{\mathbf r})$, with
$P_{nl}$ real, $\int_0^\infty P_{nl}^2\, dr = 1$ and $P_{nl}(r) > 0$ as
$r \to \infty$, so that the asymptotic coefficient of {doc}`../ionisation` is
positive. The spherical harmonics carry the Condon–Shortley phase.

**C2, the continuum radial function.** $P_{\varepsilon l'}(r)$ is the real regular
solution of the radial equation, positive as $r \to 0$, normalised per unit energy:

$$
P_{\varepsilon l'}(r) \to \sqrt{\frac{2}{\pi k}}\,
\sin\!\Big(kr + \frac{Z}{k}\ln 2kr - \frac{l'\pi}{2} + \sigma_{l'} + \delta_{l'}\Big),
\qquad
\int_0^\infty P_{\varepsilon l'} P_{\varepsilon' l'}\, dr
= \delta(\varepsilon - \varepsilon').
$$

**C3, the phases.** $\sigma_{l'}(k) = \arg\Gamma(l' + 1 - iZ/k)$ is the Coulomb
phase and $\delta_{l'}(\varepsilon)$ the phase shift left by the short-range part of
the potential. The sign of $P_{\varepsilon l'}$ in C2 fixes $\delta_{l'}$ modulo
$2\pi$; it is tabulated continuous in energy, and a multiple of $2\pi$ is immaterial.
The total phase is $\eta_{l'} = \sigma_{l'} + \delta_{l'}$. The momentum-normalised
function is $P_{kl'} = \sqrt{k}\, P_{\varepsilon l'}$.

**C4, the scattering states.** With $\langle\psi_{\mathbf k}|\psi_{\mathbf k'}\rangle
= \delta^3(\mathbf k - \mathbf k')$,

$$
\psi^{(\pm)}_{\mathbf k}(\mathbf r) = \frac{1}{\sqrt k} \sum_{l'm'} i^{l'}
e^{\pm i\eta_{l'}}\, \frac{P_{\varepsilon l'}(r)}{r}\,
Y_{l'm'}(\hat{\mathbf r})\, Y^*_{l'm'}(\hat{\mathbf k}).
$$

$\psi^{(+)}$ is a plane wave plus outgoing spherical waves and $\psi^{(-)}$ a plane
wave plus incoming ones; $\psi^{(+)*}_{\mathbf k} = \psi^{(-)}_{-\mathbf k}$. With the
potential switched off both become $e^{i\mathbf k\cdot\mathbf r}/(2\pi)^{3/2}$. These
are Le et al.'s Eqs. (17) and (26) [8], with their $\gamma = -Z/k$.

#### 4.2 The radial dipole and the amplitude on the axis

**C5, the length form.** The radial dipole is real:

$$
R_{l'}(\varepsilon) = \int_0^\infty P_{nl}(r)\, r\, P_{\varepsilon l'}(r)\, dr,
\qquad l' = l \pm 1 .
$$

For the sublevel $m = 0$ and $\mathbf k = k\hat{\mathbf z}$ only $m' = 0$ survives,
and with $\langle Y_{l0}|\cos\theta|Y_{l'0}\rangle\, Y_{l'0}(\hat{\mathbf z})
= l_>/\sqrt{4\pi(2l+1)}$, where $l_>$ is the larger of $l$ and $l'$,

$$
D^{(\pm)}(k) \equiv \langle\phi_{nl0}|z|\psi^{(\pm)}_{k\hat{\mathbf z}}\rangle
= \frac{1}{\sqrt{4\pi(2l+1)\,k}}
\Big[\, l\, i^{\,l-1} e^{\pm i\eta_{l-1}} R_{l-1}
+ (l+1)\, i^{\,l+1} e^{\pm i\eta_{l+1}} R_{l+1} \Big].
$$

For helium ($l = 0$) and for a $p$ shell ($l = 1$):

$$
D^{(\pm)}_{1s} = \frac{i\, e^{\pm i\eta_1} R_1}{\sqrt{4\pi k}},
\qquad
D^{(\pm)}_{np} = \frac{e^{\pm i\eta_0} R_0 - 2\, e^{\pm i\eta_2} R_2}{\sqrt{12\pi k}} .
$$

The second is Le et al.'s Eq. (33) for argon with the upper sign [8]. For the
opposite direction, $D^{(\pm)}(-k\hat{\mathbf z}) = (-1)^{l+1} D^{(\pm)}(k\hat{\mathbf
z})$: odd for helium, even for a $p$ shell.

#### 4.3 Photoionisation, photorecombination and the boundary condition

**C6.** The amplitude of photoionisation into a detected momentum $\mathbf k$ is
$\langle\psi^{(-)}_{\mathbf k}|z|\phi\rangle$. An electron that arrives as a plane
wave of momentum $\mathbf k$ and recombines is in $\psi^{(+)}_{\mathbf k}$, so the
photorecombination amplitude is

$$
D_\mathrm{rec}(k) = D^{(+)}(k)
= \langle\psi^{(-)}_{-\mathbf k}|z|\phi\rangle
= (-1)^{l+1}\, \big[D^{(-)}(k)\big]^* .
$$

It is the photoionisation amplitude for emission in the opposite direction, which is
time reversal. Le et al. state it so: for photorecombination "the continuum state here
is taken as the outgoing scattering wave" [8], and Bhardwaj et al. use the same
partial waves $e^{i(\delta_l + \sigma_l)}$ [9]. $D^{(+)}$ and $D^{(-)}$ have the same
modulus and scattering phases of opposite sign, so the choice reverses the group delay
$d\arg D/d\omega$ that the atom adds to the emission. solprop's proposal takes the
outgoing-wave state as well; open question Q1 asks whether the other is wanted on
the interface at all.

**Detailed balance.** The two differential cross-sections are

$$
\frac{d\sigma^I}{d\Omega_{\mathbf k}} = 4\pi^2\alpha\,\omega k\,
\big|\langle\psi^{(-)}_{\mathbf k}|z|\phi\rangle\big|^2,
\qquad
\frac{d\sigma^R}{d\Omega_{\mathbf n}\, d\Omega_{\mathbf k}}
= \frac{4\pi^2\alpha^3\omega^3}{k}\,
\big|\langle\phi|z|\psi^{(+)}_{\mathbf k}\rangle\big|^2,
$$

per electron, so that $k^2\, d\sigma^R = \alpha^2\omega^2\, d\sigma^I$ for the same
directions: the ratio of the squared momenta of the photon and the electron. These are
Bhardwaj et al.'s Eqs. (12a) and (13) with $c = 1/\alpha$ [9]. Le et al.'s Eqs. (15),
(25) and (27) are the same relations, with the factor $1/c^2$ of the second absent in
the copy read [8]. The table therefore serves photoionisation and photorecombination
alike.

#### 4.4 The cross-section and the asymmetry parameter

Summed over the sublevels and the spin of a closed subshell of $N_{nl} = 2(2l+1)$
electrons and integrated over the electron's direction,

$$
\sigma_{nl}(\omega) = \frac{4\pi^2\alpha\,\omega}{3}\, \frac{N_{nl}}{2l+1}\,
\big[\, l\, R_{l-1}^2 + (l+1)\, R_{l+1}^2 \,\big],
$$

in units of $a_0^2$, with $4\pi^2\alpha\, a_0^2 = 8.067$ Mb. Equivalently
$\sigma = 2\pi^2\alpha\, df/dE$, which in laboratory units is optmat's
109.761 Mb eV. For helium $\sigma = (8\pi^2\alpha\omega/3)\, R_1^2$ and for a $p$
shell $\sigma = (8\pi^2\alpha\omega/3)(R_0^2 + 2R_2^2)$.

The angular distribution for linearly polarised light is
$d\sigma/d\Omega = (\sigma/4\pi)\,[1 + \beta P_2(\cos\theta)]$ with $\theta$ from the
polarisation, the form reviewed by Codling [12], and in the central-field model the
asymmetry parameter is the Cooper–Zare expression [16]

$$
\beta_{nl} = \frac{l(l-1) R_{l-1}^2 + (l+1)(l+2) R_{l+1}^2
- 6\,l(l+1)\, R_{l-1} R_{l+1} \cos\Delta}
{(2l+1)\,\big[\, l R_{l-1}^2 + (l+1) R_{l+1}^2 \,\big]},
\qquad \Delta = \eta_{l+1} - \eta_{l-1} .
$$

For helium $\beta = 2$. For a $p$ shell, with $x = R_2/R_0$,

$$
\beta_{np} = \frac{2x^2 - 4x\cos\Delta}{1 + 2x^2} .
$$

Both expressions were re-derived for this OEP from C1 to C5 and checked numerically
against a direct sum over sublevels and directions; phase 1 keeps that check as a test.
$\sigma$ and $\beta$ do not depend on the boundary condition, on the common sign of
the radial dipoles or on a phase common to the two waves.

#### 4.5 What measurement fixes, and what it does not

On the axis ($\theta = 0$) only $m' = 0$ contributes, so only the two electrons of the
sublevel $m = 0$ do, and $d\sigma/d\Omega(0) = 4\pi^2\alpha\,\omega k \cdot 2|D|^2$.
Equating this with $(\sigma/4\pi)(1 + \beta)$ gives

$$
|D^{(\pm)}(k)|^2 = \frac{\sigma_{nl}(\omega)\,[1 + \beta_{nl}(\omega)]}
{32\pi^3\alpha\,\omega k} .
$$

- **The modulus on the axis is measurable.** A measured partial cross-section and
  asymmetry parameter give it with no calculation. For helium $\beta = 2$ and the
  cross-section alone gives it. For one electron (hydrogen) the denominator is
  $16\pi^3\alpha\,\omega k$.
- **It holds beyond the central-field model.** In LS coupling with linear
  polarisation the total projection $M_L$ stays zero, so an electron on the axis
  leaves a hole with $m = 0$ whatever the coupling between channels. The identity then
  gives the modulus of the many-electron amplitude for the ion left in its ground
  term. It fails only as far as spin–orbit coupling mixes the sublevels (section 4.7).
- **The phase is not measurable this way.** $\sigma$ and $\beta$ are two numbers
  against four unknowns, $R_0$, $R_2$, $\delta_0$ and $\delta_2$. The phase common to
  both waves drops out of both.
- **Given the phases, the radial dipoles follow.** With $c = \cos\Delta$ from a
  calculation, the two measurements determine the two radial dipoles of a $p$ shell:

$$
x = \frac{c \pm \sqrt{c^2 + \beta(1-\beta)/2}}{1 - \beta},
\qquad
R_0^2 = \frac{3\sigma}{8\pi^2\alpha\,\omega\,(1 + 2x^2)},
\qquad R_2 = x R_0 .
$$

  The root is chosen by continuity in energy from the calculation's own ratio. A real
  root exists if $c^2 \ge \beta(\beta - 1)/2$, which is a test of the calculated
  $\Delta$ against the measured $\beta$ wherever $\beta > 1$ or $\beta < 0$.

#### 4.6 The Cooper minimum

Where the $d$-wave radial dipole changes sign the cross-section has a minimum and the
amplitude on the axis is carried by the $s$ wave alone:
$D \to e^{\pm i\eta_0} R_0/\sqrt{12\pi k}$, with $\beta = 0$ there. The phase of
$D$ swings across the zero, by less than $\pi$ because the $s$ wave remains: Le et al.
find jumps "of about 2 radians" in argon [8], and Pazourek et al. review the phase jump
and the delay it produces [13]. The minimum of $|D|^2$ on the axis is not at the
minimum of the angle-integrated cross-section: Higuet et al. calculate 51.6 eV against
50.1 eV in the same potential, against a measured cross-section minimum "between 48 an
49 eV" [10].

#### 4.7 Approximations and their range

- **One electron in a local potential.** Both states are eigenstates of one local
  potential, so the length, velocity and acceleration forms of the radial dipole agree
  identically, and their numerical agreement tests a solver and nothing else. A
  calculation in which they disagree is inconsistent: Bhardwaj et al.'s acceleration
  form uses the bare nuclear attraction with Hartree–Fock–Slater orbitals, and its
  minima move to 86 eV in argon and 235 eV in krypton against 44 and 68 eV in the
  length form [9]. This OEP fixes the length form (C5) and ties the modulus to
  measurement, which is independent of the form.
- **Sensitivity to the potential.** The position of the argon minimum moves from near
  42 eV to near 50 eV between two published potentials [8]. A table that takes its
  radial dipoles from a potential inherits that; a table that takes them from the
  measured $\sigma$ and $\beta$ (section 4.5) takes only the phase shifts from the
  potential, and those vary smoothly through the minimum.
- **Coupling between channels.** A one-electron model omits it. Higuet et al. find
  their one-electron cross-section of argon in fair agreement with measurement except
  below 30 eV [10]. Bhardwaj et al. find that theirs cannot reproduce xenon's giant
  resonance, for the same reason [9]: there the $5p$ amplitude is changed by the $4d$
  shell, which Schmidt et al. observe as an enhancement of xenon's harmonics at 95 eV
  [14]. The identity of section 4.5 survives this; the one-electron phase does not,
  and its error there is unknown until a many-electron calculation is compared.
- **Autoionising resonances.** In the intervals listed in section 3, and below each
  $ns$ threshold generally, the amplitude varies on the scale of a resonance width and
  is not described by smooth partial waves. Those intervals are gaps of the table.
- **Above the $ns$ threshold** the total photoabsorption is no longer the valence
  partial cross-section: the $ns$ subshell, satellites and double ionisation add to
  it. The modulus then needs a measured partial cross-section.
- **Spin–orbit coupling.** The ion's ground term is split into $^2P_{3/2}$ and
  $^2P_{1/2}$, with separate thresholds, cross-sections and asymmetry parameters, most
  for krypton and xenon. The LS table is the average over the two, tabulated against
  electron energy and referred to the lower threshold. Whether solprop needs the two
  levels separately is open question Q4.
- **Field-free.** Nothing here depends on the driving field.

#### 4.8 Threshold behaviour, hydrogen and the plane-wave limit

**Threshold.** In a Coulomb field $R_{l'}(\varepsilon)$ and $\delta_{l'}(\varepsilon)$
are finite and smooth at $\varepsilon = 0$, where $\delta_{l'}$ joins $\pi$ times the
quantum defect of the Rydberg series below, modulo $\pi$. The amplitude is not:
$D \propto k^{-1/2}$, and $\sigma_{l'}$ diverges as $-(Z/k)\,[\ln(Z/k) - 1]$, a phase common to all partial
waves, while the differences stay finite, $\sigma_{l'} - \sigma_{l'-1} =
-\arctan[Z/(l'k)]$. The table therefore stores $R_{l'}$ and $\delta_{l'}$ from
$\varepsilon = 0$, and the amplitude is assembled only for $k > 0$. The logarithmic
term $(Z/k)\ln 2kr$ of C2 belongs to the asymptote and is in no tabulated phase.

**Hydrogen-like $1s$.** For nuclear charge $Z$ the short-range shift vanishes,
$\eta_1 = \arg\Gamma(2 - iZ/k)$, and the radial dipole is positive with

$$
R_1^2 = \frac{3\sigma}{4\pi^2\alpha\,\omega}, \qquad
\sigma = \frac{2^9\pi^2\alpha}{3Z^2} \Big(\frac{Z^2}{2\omega}\Big)^4\,
\frac{\exp(-4\nu\,\mathrm{arccot}\,\nu)}{1 - \exp(-2\pi\nu)}, \qquad \nu = Z/k,
$$

which is 6.30 Mb at the threshold of hydrogen. This is the analytic test of every
piece: normalisation, sign, Coulomb phase and assembly.

**Plane waves.** With $P_{kl'} = \sqrt{2/\pi}\, kr\, j_{l'}(kr)$ and no phases, the
amplitude of a hydrogen-like $1s$ orbital of $I_p = \kappa^2/2$ is

$$
\langle 1s|z|\mathbf k\rangle = +\,i\,\hat d(k), \qquad
\langle\mathbf k|z|1s\rangle = -\,i\,\hat d(k), \qquad
\hat d(k) = \frac{2^{7/2}\kappa^{5/2}}{\pi}\, \frac{k}{(k^2 + \kappa^2)^3},
$$

for $\mathbf k$ along $+z$. **C7:** these signs are this OEP's convention, and they
follow from C4 with no further choice. Lewenstein et al. define $\mathbf d(\mathbf v)
= \langle\mathbf v|\mathbf x|0\rangle$ and print it with $+i$ (their Eq. (24)) [11].
The strong-field dipole contains only the product $d^*(\mathbf k_r)\, d(\mathbf k_b)$
and does not see the difference, but a ratio of a tabulated amplitude to a model dipole
does. optmat therefore supplies the plane-wave amplitude in convention C7 beside the
table, so that the ratio can be formed in one convention; open question Q2.

#### 4.9 SI forms

With states normalised per unit wavevector ($\mathbf k$ in rad m$^{-1}$) the amplitude
is a length times the square root of a volume, $D_\mathrm{SI} = a_0^{5/2} D$, and

$$
|D_\mathrm{SI}|^2 = \frac{\hbar\,\sigma\,(1 + \beta)}{32\pi^3\alpha\, m_e\,\omega k},
$$

with $\omega$ in rad s$^{-1}$ and $\sigma$ in m$^2$. The energy-normalised radial
dipole is $a_0 E_h^{-1/2} R_{l'}$ in m J$^{-1/2}$. Phases are in radians.

#### 4.10 Uncertainty

- **Modulus.** From the identity,

  $$
  \frac{\delta|D|}{|D|} = \frac12 \Big[ \Big(\frac{\delta\sigma}{\sigma}\Big)^2
  + \Big(\frac{\delta\beta}{1+\beta}\Big)^2 \Big]^{1/2} .
  $$

  The cross-sections in hand carry 1 to 2 % for helium [1] and about 5 % for argon,
  krypton and xenon [3]; neon's record states none for its continuum [2]. The
  asymmetry parameters' uncertainties are their sources' and are not yet in hand. The
  modulus is least certain where $\beta \to -1$, where the amplitude on the axis
  vanishes.
- **Ratio.** $x$ inherits $\delta\beta$ and the error of $\cos\Delta$ through the
  expression of section 4.5.
- **Phase.** $\arg D = \eta_0 + \arg(1 - 2x e^{i\Delta})$ for a $p$ shell. Its
  uncertainty is that of the calculated phase shifts, which no measurement in hand
  bounds. It is stated as the spread between at least two potentials, widened where a
  many-electron calculation is available and differs by more, and it is reported
  separately from the modulus. Open question Q8.

### 5. Primary sources and data

**In hand, curated as source records:**

- helium's photoionisation cross-section, 24.587 to 120 eV [1]. Below the
  two-electron resonances it is the $1s$ partial cross-section, and above them until
  satellites and double ionisation matter;
- the total photoabsorption of Ne [2] and of Ar, Kr and Xe [3], which is the valence
  partial cross-section between the resonances below the $ns$ threshold;
- the resonance intervals [6], the thresholds and the levels of the ions and of the
  neutral atoms [7];
- Tong and Lin's potentials for H, He, Ne and Ar [4], and the asymptotic coefficients
  of the valence orbitals [5].

**In hand in the group's paper library, not curated source records:** the theory and
the comparison values of Le et al. [8] (read in its preprint layout), Bhardwaj et al.
[9] (read in its manuscript layout), Higuet et al. [10], Lewenstein et al. [11],
Codling [12], Pazourek et al. [13], Schmidt et al. [14] and Hassouneh et al. [15].
None of them prints a table of radial dipoles or phase shifts; their amplitudes are in
figures.

**To be requested.** None of the following is in hand, and each is listed as its
citing paper prints it; every one is to be checked against the paper itself before
acceptance:

- measured asymmetry parameters and partial cross-sections of the valence subshells:
  the neon $2s$ and $2p$ and argon $3s$ and $3p$ measurements that [9] cites as its
  references 36 and 37 ([22], [23]), and their counterparts for krypton and xenon,
  which no paper in hand identifies;
- the compilations of total cross-sections that [9] cites, Marr and West [20] and
  Samson and Stolte [21], as a second measurement of the modulus;
- the relativistic random-phase calculations that [9] compares with, Huang, Johnson
  and Cheng's tables [24] and Johnson and Cheng [25], as many-electron validators;
- the Cooper–Zare paper [16] and Cooper's [17], Fano and Cooper's [18] and Manson and
  Cooper's [19] treatments of the central-field model, for the formulas of section 4.4;
- a second one-electron potential for each gas and a first for krypton and xenon, for
  example Muller's argon potential used in [8]; open question Q5.

**Transcribed or extracted:** from each measurement, the tabulated partial
cross-section and asymmetry parameter against photon energy with the stated
uncertainty and the ion level; from each calculation, what it tabulates. Figures are
digitised only where no table exists, and are labelled so.

**Generated, not transcribed:** the bound orbital, the radial dipoles and the phase
shifts in each potential, computed by a script of the repository from the curated
parameters and stored as datasets with the script, the potential's record and the
grid as provenance.

**Vocabulary.** Four new quantities, the first two in the `absorption` family and the
others in a new family `continuum`:

- `partial_photoionization_cross_section`: of a stated subshell and ion level
  (`parameters.subshell`, `.ion_level`, and whether satellites are included), against
  photon energy; cm2 or Mb;
- `photoelectron_asymmetry_parameter`: $\beta$ of the same, dimensionless, with the
  polarisation it was measured with;
- `radial_dipole_matrix_element`: $R_{l'}$ of section 4.2 against electron energy,
  with required parameters `subshell`, `partial_wave`, `normalisation` (`energy`),
  `form` (`length`) and `orbital_sign` (C1); atomic units;
- `scattering_phase_shift`: $\delta_{l'}$ against electron energy, with
  `partial_wave`, `residual_charge` and the reference (`coulomb`); radians.

**Validators, held out:**

- the hydrogen atom (section 4.8);
- a measured $\beta$ not used in the table: a second measurement where two exist, and
  otherwise every other energy point;
- the quantum defects of the Rydberg series from the curated levels [7], against
  $\delta_{l'}$ at threshold;
- the many-electron calculations [24], [25], against the phase difference $\Delta$ and
  the partial cross-sections;
- the positions of the argon minimum printed in [8], [9] and [10], as a statement of
  how far one-electron tables scatter.

**Uncertainty:** as in section 4.10, stated per energy for the modulus and separately
for the phase, with the qualified intervals and the reason for each gap.

### 6. Proposed interface

A new module, `optmat.gas.photorecombination`. Angular frequencies are in rad/s and
results in SI ({doc}`../conventions`), with an atomic-unit accessor as
`optmat.gas.euv` has.

```text
from optmat.gas import photorecombination as pr

table = pr.amplitudes("Ar")                # the recommended table of argon's 3p
table.subshell                             # "3p"
table.threshold                            # J; the threshold the grid is referred to
table.partial_waves                        # (0, 2)
table.intervals                            # qualified photon-energy intervals, rad/s
table.gaps                                 # the intervals refused, each with its reason
table.identity                             # sources, potential, conventions, digest

table.radial_dipole(l, omega)              # real; energy-normalised; m J^-1/2
table.phase_shift(l, omega)                # short-range delta_l, rad, continuous
table.coulomb_phase(l, omega)              # sigma_l = arg Gamma(l + 1 - iZ/k), rad

table.amplitude(omega, boundary="outgoing", direction=+1)   # complex, m^(5/2)
table.amplitude_au(omega, boundary="outgoing", direction=+1)
table.cross_section(omega)                 # m^2, what the table implies
table.asymmetry_parameter(omega)           # dimensionless, what the table implies
table.uncertainty(omega)                   # relative modulus, and phase in rad

pr.amplitudes("Ar", source="calculated")   # the one-electron table, a comparison
pr.plane_wave(omega, ionization_energy)    # +i d(k) of section 4.8, same convention
pr.hydrogenic(charge=1)                    # the analytic table of section 4.8
```

- **`boundary`** is `"outgoing"` for photorecombination, $D^{(+)}$, the default, or
  `"incoming"` for the conjugate photoionisation convention, $D^{(-)}$ (section 4.3).
- **`direction`** is the sign of the electron's momentum along the polarisation.
- **Composition.** `cross_section` is comparable with `optmat.gas.euv`'s continuum
  where the total is the valence partial cross-section; the manual shows the two
  together. The tables are datasets with records, so the comparison and fitting
  helpers read them as they read any other.
- **Refused, with a `DataError`:** a frequency at or below the threshold; a frequency
  in a gap, unless `gaps="background"` asks for the smooth interpolation across it,
  which is flagged; a frequency beyond the qualified interval; a gas with no table,
  which is krypton and xenon until phase 4; a molecule; an ion other than a
  hydrogen-like one.

### 7. Implementation strategies

**Where the amplitudes come from.** Four sources were compared.

| | Radial dipoles | Phase shifts | Strength | Weakness |
|---|---|---|---|---|
| A, calculated | one-electron, scaled by one factor per energy to the measured $\sigma$ | the same potential | simple; needs only $\sigma$ | the ratio and the minimum are the potential's: argon's minimum lies between 42 and 51.6 eV by potential [8], [10] |
| B, constrained | from the measured $\sigma$ and $\beta$ (section 4.5) | one-electron | the modulus on the axis is measured; the minimum is where measurement puts it | needs $\beta$ with uncertainties; uses $\beta$ as an input |
| C, published many-electron | as printed | as printed | includes coupling between channels and spin–orbit | no paper in hand prints dipoles and phases per channel; resolved by $j$ |
| D, fitted | fitted to $\sigma$ and $\beta$ | fitted | no calculation | underdetermined: two data, four unknowns |

**Recommended: B, with A and C as validators.** The table marked recommended takes
the phase shifts from a one-electron calculation and both radial dipoles from the
measured partial cross-section and asymmetry parameter. It is used wherever both
measurements exist with stated uncertainties. Table A is built from the same
calculation, is stored beside it with `kind` theory and `status` comparison, and is
the fallback where $\beta$ has not been measured, flagged as such in `intervals`.
Calculations of type C are curated as validators of the phase difference. For helium A
and B coincide: the cross-section fixes $R_1$ and the potential gives $\delta_1$.

This departs from the request, which holds $\beta$ out as a check of a calculated
ratio. The reason is section 2's spread of the argon minimum: with one common scale
the $d$-wave dipole would have the wrong sign over several electronvolts on one side
of the measured minimum. The check is kept in two forms (section 8), and the choice is
open question Q3.

**Other points:**

- **Where the work belongs.** `optmat.gas.photorecombination` and a data directory
  per gas, as `optmat.gas.euv` has. The radial solver is a script under the
  repository's tools, not a runtime module: the package ships tables and interpolates.
- **The solver.** Outward integration of the radial equation on a grid, the bound
  orbital by shooting to the potential's own eigenvalue, and the phase shift by
  matching to Coulomb functions at two radii beyond the short-range part. The electron
  energy, not the model eigenvalue, is the abscissa, so that the photon energy is
  formed with the measured threshold.
- **Vocabulary and format.** The four quantities of section 5 and the family
  `continuum`. No change to the source schema.
- **Fits.** None. The inversion of section 4.5 is algebraic; its root is chosen by
  continuity, and where the discriminant is negative within the uncertainty of
  $\beta$ the point is kept at zero discriminant and flagged.
- **Cost.** Seconds to generate a table; interpolation at run time.
- **Dependencies.** No new runtime dependency. The Coulomb functions of the solver and
  of the hydrogen test need a special-function library at development time only; which
  one is to be agreed before acceptance.

### 8. Verification and validation

| | Quantity compared | What sets the tolerance |
|---|---|---|
| V1 | The solver's hydrogen $R_1$, $\delta_1 = 0$ and $\sigma$ against section 4.8, from threshold to 1 keV | the solver's stated convergence |
| V2 | The assembled hydrogen amplitude against the closed form, both boundaries and both directions | rounding |
| V3 | The plane-wave limit: the solver with no potential, and `plane_wave`, against $+i\hat d$ | rounding |
| V4 | For every table and energy: $32\pi^3\alpha\omega k\,\lvert D\rvert^2 = \sigma(1+\beta)$; $D^{(+)} = (-1)^{l+1} D^{(-)*}$; the parity in `direction` | rounding |
| V5 | $\sigma$ and $\beta$ of section 4.4 against a direct sum over sublevels and a quadrature over directions | rounding |
| V6 | Length against velocity form in each potential | the solver's convergence |
| V7 | The bound eigenvalue against the potential's stated ionisation energy; $\delta_{l'}(0)/\pi$ against the quantum defects from [7] | reported, not gated: the potential's accuracy |
| V8 | Table A's own $\sigma$ and $\beta$ against the measurements; the argon minimum in Tong and Lin's potential against "near 42 eV" [8], if the potential of [8] is that of [4] | reported; the second within the reading of "near" |
| V9 | Table B: $\sigma$ and $\beta$ returned to the inputs; the discriminant of section 4.5 | rounding; the uncertainty of $\beta$ |
| V10 | Table B against a held-out $\beta$ | the two measurements' combined uncertainty |
| V11 | The phase difference $\Delta$ against many-electron calculations, where curated | reported; it enters the phase uncertainty |
| V12 | The uncertainty of the modulus against a Monte Carlo of the inversion | the sampling error |

**solprop's qualification.** Its proposal tests the Cooper minimum of argon against
optmat's cross-section and a factor of one when the model's own dipole is the table
(solprop issue #1032). V3 and the function `plane_wave` supply the second in one
convention. The first is served by table B, with the caveat of section 4.6 that the
minimum of the amplitude on the axis is not that of the cross-section, and that the
harmonic minimum lies higher still: Higuet et al. measure a shift of more than 5 eV
from the cross-section's and attribute part of it to the returning wave packet [10],
and Hassouneh et al. calculate the same ordering in Ar$^+$, the harmonic minimum
above the photoionisation one [15].

### 9. Documentation

- A manual page, `photorecombination`, with the conventions C1 to C7, the identity of
  section 4.5, the tables' sources, intervals, gaps and uncertainties, and a
  generated table of the validators.
- A section of {doc}`../conventions` on the continuum normalisation and the phase
  conventions, since they are the first of their kind in optmat.
- {doc}`../euv` gains a link where the total continuum is and is not the valence
  partial cross-section.
- {doc}`../wanted` lists the measurements and calculations to be requested.
- A gallery example: the modulus and the phase of argon's amplitude through the Cooper
  minimum, tables A and B together with the plane wave.
- Docstrings for the module, with the units of every return value.

### 10. Compatibility and impact

- **Additive.** No recommended value, default or stored fit changes. `optmat.gas.euv`
  is untouched.
- **Public interface.** One new module, four vocabulary quantities and one family.
- **solprop.** The consumer is the recombination correction of solprop issue #1032.
  It takes the outgoing-wave amplitude for return along $+z$ and divides it by the
  plane-wave amplitude of its model in convention C7, which is `plane_wave` here
  (Q1, Q2). The two proposals are to be read against each other before either is
  accepted: a table delivered in the other convention would reverse the sign of the
  group delay.
- **Register.** No entry is superseded. Each curated source and each generated table
  gets its entry in the phase that adds it.

### 11. Alternatives considered

- **A complex amplitude against photon energy, and nothing else.** It is what the
  consumer evaluates, but it freezes the boundary condition, the reference and the
  direction into the data, hides the threshold divergence in the table, and cannot be
  checked against $\sigma$ and $\beta$. Rejected in favour of the pieces.
- **Momentum normalisation in the stored data.** It makes the radial dipole vanish as
  $\sqrt k$ at threshold. The energy-normalised one is finite and smooth there.
- **The velocity or acceleration form.** Identical for a local potential, and
  different, with no measure of which is right, otherwise [9]. Rejected for the table;
  the velocity form is kept as a test.
- **Source A as the recommended table**, as the request has it. Not chosen, for the
  reason given in section 7; kept as the comparison and the fallback.
- **Source D**, a fit with no calculation. Underdetermined.
- **A many-electron calculation of optmat's own.** Out of proportion to the need
  until the phase uncertainty of B is shown to matter; deferred to phase 5.
- **Resolving the amplitude by the ion's fine-structure level from the start.** Five
  relativistic channels in place of two, with no measured input that separates them in
  hand. Deferred to Q4.

### 12. Phases

Each phase is independently mergeable with a green gate.

1. **Conventions and hydrogen.** The module, the assembly of the amplitude, the
   Coulomb phase, `plane_wave`, `hydrogenic`, the four vocabulary quantities and the
   conventions section. Verifies V2 to V5 for hydrogen and for synthetic tables. No
   curated data; one register entry for the conventions.
2. **One-electron tables for He, Ne and Ar.** The solver script, the generated
   datasets in Tong and Lin's potentials, table A with the total continua in hand
   below the $ns$ thresholds. Verifies V1 and V6 to V8. Register entries for each
   generated table. Status: comparison.
3. **Measured partial cross-sections and asymmetry parameters, and table B.** The
   sources of section 5 obtained and curated; table B for He, Ne and Ar with its
   uncertainty, intervals and gaps. Verifies V9, V10 and V12. Register entries for
   each source and table. This is the phase that makes a table recommended.
4. **Krypton and xenon.** Their potentials (Q5), the decision on spin–orbit (Q4) and
   xenon's upper limit below the $4d$ coupling (Q7). Refused until then.
5. **Many-electron validators.** The calculations of type C curated and compared
   (V11); the phase uncertainty revised; a decision on whether any interval needs a
   many-electron phase.

### 13. Open questions

1. **Q1, the boundary condition.** This OEP defaults to the outgoing-wave state for
   recombination, following [8] and [9] and section 4.3, and solprop's proposal
   takes the same. Is the incoming-wave amplitude wanted on the interface at all, or
   does a keyword that reverses the group delay invite an error? To settle before
   acceptance.
2. **Q2, the global phase and the reference dipole.** Is it agreed that optmat
   supplies the plane-wave amplitude in convention C7 and that the ratio is formed with
   it? For a $p$ shell the amplitude is even in the electron's direction and of a
   different constant phase from a hydrogen-like $1s$ model dipole, which is odd.
   Should `plane_wave` be the hydrogen-like form only, or also the plane-wave
   amplitude of the tabulated orbital, which only the calculation can supply? The
   constant phase matters wherever emission from different species or charge states
   is added coherently. solprop's proposal forms the ratio for return along $+z$
   only and applies it to the whole spectrum; the alternation of sign between
   half-cycles is then its model's.
3. **Q3, the asymmetry parameter as input or as check.** Section 7 recommends table
   B, which uses $\beta$. The request holds $\beta$ out. Is B accepted as the
   recommended table, and is a second measurement of $\beta$ required before a table
   is marked validated?
4. **Q4, spin–orbit.** An LS table averaged over the two levels of the ion and
   referred to the lower threshold, or tables resolved by level? What does the
   consumer do between the two thresholds of krypton and xenon?
5. **Q5, the potentials.** Which second potential bounds the phase for He, Ne and Ar,
   and which potentials serve krypton and xenon? None is in hand for the last two.
6. **Q6, the measurements.** Which measured partial cross-sections and asymmetry
   parameters exist as tables with uncertainties for each gas, above and below the
   $ns$ threshold, and how are satellites counted? To settle in phase 3.
7. **Q7, the upper energy.** How far must each table reach: the 120 eV of helium's
   curated cross-section, or the several hundred electronvolts of harmonics from
   long-wavelength drivers? Is xenon refused above the onset of the $4d$ coupling, or
   supplied there from a many-electron calculation?
8. **Q8, the phase uncertainty.** Is the spread between two one-electron potentials an
   acceptable statement until phase 5, and is any measured phase information, for
   example photoemission delays [13], usable as a validator of phase differences?
9. **Q9, ions.** Hydrogen-like ions are exact here. Does the interface accept other
   ions from the start, with tables supplied by the proposal on ions, or is that
   proposal to extend it?
10. **Q10, the gaps.** Is refusing inside autoionising intervals right for the
    consumer, or does it need the flagged smooth background by default?

### 14. References

Curated source records are named by their record. The others are marked.

1. J. A. R. Samson, Z. X. He, L. Yin and G. N. Haddad, "Precision measurements of the
   absolute photoionization cross sections of He," *J. Phys. B: At. Mol. Opt. Phys.*
   **27**, 887 (1994). doi:10.1088/0953-4075/27/5/008. Source record `samson_1994`.
2. W. F. Chan, G. Cooper, X. Guo and C. E. Brion, *Phys. Rev. A* **45**, 1420 (1992).
   doi:10.1103/physreva.45.1420. Source record `chan_1992_neon`.
3. W. F. Chan, G. Cooper, X. Guo, G. R. Burton and C. E. Brion, *Phys. Rev. A* **46**,
   149 (1992). doi:10.1103/physreva.46.149. Source record `chan_1992`.
4. X. M. Tong and C. D. Lin, "Empirical formula for static field ionization rates of
   atoms and molecules by lasers in the barrier-suppression regime," *J. Phys. B*
   **38**, 2593 (2005). doi:10.1088/0953-4075/38/15/001. Source record `tong_2005`.
5. X. M. Tong, Z. X. Zhao and C. D. Lin, "Theory of molecular tunneling ionization,"
   *Phys. Rev. A* **66**, 033402 (2002). doi:10.1103/PhysRevA.66.033402. Source record
   `tong_2002`.
6. N. Sakamoto et al., "Oscillator strength spectra and related quantities of 9 atoms
   and 23 molecules over the entire energy region," NIFS-DATA-109 (National Institute
   for Fusion Science, Toki, 2010). Source record `sakamoto_2010`.
7. A. Kramida, Yu. Ralchenko, J. Reader and NIST ASD Team, NIST Atomic Spectra
   Database (version 5.12). doi:10.18434/T4W30F. Source record `nist_asd_2026`.
8. A.-T. Le, R. R. Lucchese, S. Tonzani, T. Morishita and C. D. Lin, "Quantitative
   rescattering theory for high-order harmonic generation from molecules,"
   *Phys. Rev. A* **80**, 013401 (2009). doi:10.1103/physreva.80.013401. Not a curated
   source record; read in its preprint layout.
9. S. Bhardwaj, S.-K. Son, K.-H. Hong, C.-J. Lai, F. X. Kärtner and R. Santra,
   "Recombination-amplitude calculations of noble gases, in both length and
   acceleration forms, beyond the strong-field approximation," *Phys. Rev. A* **88**,
   053405 (2013). doi:10.1103/physreva.88.053405. Not a curated source record; read in
   its manuscript layout.
10. J. Higuet, H. Ruf, N. Thiré, R. Cireasa, E. Constant, E. Cormier, D. Descamps,
    E. Mével, S. Petit, B. Pons, Y. Mairesse and B. Fabre, "High-order harmonic
    spectroscopy of the Cooper minimum in argon: Experimental and theoretical study,"
    *Phys. Rev. A* **83**, 053401 (2011). doi:10.1103/physreva.83.053401. Not a curated
    source record.
11. M. Lewenstein, Ph. Balcou, M. Yu. Ivanov, A. L'Huillier and P. B. Corkum, "Theory
    of high-harmonic generation by low-frequency laser fields," *Phys. Rev. A* **49**,
    2117 (1994). doi:10.1103/physreva.49.2117. Not a curated source record.
12. K. Codling, "Applications of synchrotron radiation (ultraviolet spectral light
    source)," *Rep. Prog. Phys.* **36**, 541 (1973). doi:10.1088/0034-4885/36/5/002.
    Not a curated source record.
13. R. Pazourek, S. Nagele and J. Burgdörfer, "Attosecond chronoscopy of
    photoemission," *Rev. Mod. Phys.* **87**, 765 (2015).
    doi:10.1103/revmodphys.87.765. Not a curated source record.
14. B. E. Schmidt, A. D. Shiner, M. Giguère, P. Lassonde, C. A. Trallero-Herrero,
    J.-C. Kieffer, P. B. Corkum, D. M. Villeneuve and F. Légaré, "High harmonic
    generation with long-wavelength few-cycle laser pulses," *J. Phys. B: At. Mol. Opt.
    Phys.* **45**, 074008 (2012). doi:10.1088/0953-4075/45/7/074008. Not a curated
    source record.
15. O. Hassouneh, N. B. Tyndall, J. Wragg, H. W. van der Hart and A. C. Brown, "Cooper
    minimum in singly ionized and neutral argon," *Phys. Rev. A* **98**, 043419 (2018).
    doi:10.1103/physreva.98.043419. Not a curated source record.

The remaining references are **not in hand**. Each is given as the citing paper prints
it, is not a curated source record, and is to be checked against the paper itself
before acceptance.

16. J. Cooper and R. N. Zare (1968), named in [12] as the source of the angular
    distribution; its bibliographic details are to be taken from the paper.
17. J. W. Cooper, *Phys. Rev.* **128**, 681 (1962). Reference 15 of [9].
18. U. Fano and J. Cooper, *Rev. Mod. Phys.* **40**, 441 (1968). Reference 17 of [9].
19. S. Manson and J. Cooper, *Phys. Rev.* **165**, 126 (1968). Reference 30 of [9].
20. G. V. Marr and J. B. West, *At. Data Nucl. Data Tables* **18**, 497 (1976).
    Reference 34 of [9].
21. J. A. R. Samson and W. C. Stolte, *J. Electron Spectrosc. Relat. Phenom.* **123**,
    265 (2002). Reference 35 of [9].
22. K. Codling, R. G. Houlgate, J. B. West and P. R. Woodruff, *J. Phys. B: At. Mol.
    Phys.* **9**, L83. Reference 36 of [9], which prints the year as 2001; the year
    is to be confirmed.
23. R. G. Houlgate, K. Codling, G. V. Marr and J. B. West, *J. Phys. B: At. Mol.
    Phys.* **7**, L470. Reference 37 of [9], which prints the year as 2001; the year
    is to be confirmed.
24. K.-N. Huang, W. R. Johnson and K. T. Cheng, *At. Data Nucl. Data Tables* **26**,
    33 (1981). Reference 23 of [9].
25. W. Johnson and K. Cheng, *Phys. Rev. A* **20**, 978 (1979). Reference 38 of [9].

## Part II — Implementation record

None yet.

## Part III — History

- 2026-12-18: Drafted.
- 2026-12-18: Tracking issue opened, [#58](https://github.com/LupoLab/optmat/issues/58).
