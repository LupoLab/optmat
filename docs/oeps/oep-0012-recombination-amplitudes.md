# OEP 12 — Photorecombination amplitudes of the rare gases

| | |
|---|---|
| **OEP** | 12 |
| **Title** | Photorecombination amplitudes of the rare gases |
| **Author** | John Travers |
| **Drafting agent** | Fable 5.2 |
| **Status** | In progress |
| **Review status** | Reviewed |
| **Reviewers** | John Travers (human); GPT-6 (AI) |
| **Type** | Feature |
| **Created** | 2026-12-18 |
| **Resolution** | Accepted 2026-12-20 by John Travers in [#61](https://github.com/LupoLab/optmat/pull/61). Q2: `plane_wave` is the hydrogen-like form in convention C7, as recommended. Q6: the survey of section 5. Q7: argon is covered through its minimum by a measurement in a figure, which may be digitised and used on the conditions section 5 states. Q11: the phase of a recommended table may come from the calculation of section 7 under its conditions, as proposed. Q13 is decided in phase 3. Every other question is settled in the phase section 12 names for it. |
| **Requires** | — |
| **Supersedes** | — |
| **Superseded-by** | — |
| **Implementation** | Opus 5.5 (AI), reviewed and integrated by Fable 5.2 (AI), for John Travers. Phase 1 on `feature/oep-0012-conventions`; phase 2 on `feature/oep-0012-solver`; phase 3 on `feature/oep-0012-measured` (helium), `data/oep-0012-neon-wuilleumier` (neon's measured inputs) and `feature/oep-0012-argon-table` (argon) |
| **Manual pages** | {doc}`../photorecombination`; {doc}`../propagation` (*Photorecombination amplitudes*) |

## Part I — Proposal

### 1. Abstract

A model of high-harmonic generation that replaces the plane wave of the strong-field
approximation by the atom's own continuum needs one complex number per photon energy:
the dipole amplitude with which an electron returning along the polarisation axis
recombines into the valence shell. optmat holds the total photoabsorption cross-sections
of helium, neon, argon, krypton and xenon, but no amplitude, no partial cross-section
and no angular distribution. This OEP fixes one normalisation and phase convention for
that amplitude and proposes two tables for the valence shell of each of the five gases.
The calculated table holds the real radial dipole and the short-range phase shift of
each partial wave against electron energy, from a one-electron calculation in a stated
potential, and a function assembles the amplitude on the axis from them. The
recommended table holds the amplitude on the axis itself. Its modulus is the measured
one: in LS coupling the measured partial cross-section and asymmetry parameter fix the
squared amplitude on the axis exactly, with no inversion (section 4.5). Its phase
cannot be measured that way and is the phase of the calculated amplitude. Success is
judged by the analytic hydrogen atom, by the plane-wave limit, by the reproduction of
published one-electron values, by the identities that tie the assembled amplitude to
the cross-section and the asymmetry parameter it implies, by measured quantum defects
and asymmetry parameters held out of the table, and by a stated uncertainty of the
modulus and of the phase at every tabulated energy. With the data curated when this
proposal was drafted no recommended table could be built: the measured modulus existed
for helium alone, from 24.59 to 59 eV, and helium's phase in the one potential in hand
misses the quantum defect at threshold by 0.138 rad, against a gate of 0.05 rad, so
that it is shipped as a comparison and not as a recommended phase (section 7). The
survey made before acceptance (section 5) identifies the measurements for neon and
argon and a published two-electron phase for helium; what they allow is phase 3's to
establish.

### 2. Motivation and scope

**The use.** solprop's proposal for high-harmonic generation
([solprop issue #1032](https://github.com/LupoLab/solprop/issues/1032)) computes the
single-atom emission in the strong-field approximation and corrects its recombination
step by the ratio of the atom's photorecombination amplitude to the model's plane-wave
dipole. It asks optmat for that amplitude for the five rare gases: the radial dipole and
the phase shift of each partial wave against photon energy, in a stated normalisation
and phase convention, the whole tied to measured partial cross-sections and asymmetry
parameters. It leaves to this OEP whether the asymmetry parameter enters the table or
is held out of it as a check. With no table the correction is refused there, so the
need is a blocking one for that mode.

**Why it is a material property.** The amplitude belongs to the field-free atom. Up to
a sign fixed by parity it is the amplitude of one-photon ionisation of the valence
shell for emission along the polarisation (section 4.3). Its squared modulus is fixed
by quantities optmat already curates or should; only its phase is new.

**Why a number from one paper will not do.** The one-electron amplitude depends on the
potential and on the form of the dipole operator. For argon, whose measured Cooper
minimum Bhardwaj et al. put near 50 eV [9], one-electron calculations give the minimum
of the amplitude at 44 eV in the length form and 86 eV in the acceleration form in a
Hartree–Fock–Slater potential [9], near 42 eV in Tong and Lin's potential [8], and in
Muller's potential near 50 eV according to Le et al. [8] and at 51.6 eV according to
Higuet et al. [10]. Those are two local potentials and one Hartree–Fock–Slater
calculation, and their length-form minima lie up to 10 eV apart. A table that an
absolute harmonic yield rests on has to say which of these it is and how far it can be
trusted.

**In scope:**

- the valence shell of He ($1s$), Ne ($2p$), Ar ($3p$), Kr ($4p$) and Xe ($5p$), the
  ion left in its ground term;
- the pieces: the radial dipole of each allowed partial wave (the $p$ wave for helium,
  the $s$ and $d$ waves for the others), its short-range phase shift and the Coulomb
  phase, against energy from threshold upward;
- the amplitude on the polarisation axis assembled from them for the magnetic sublevel
  $m = 0$, for either direction of the electron, and the plane-wave amplitude in the
  same convention;
- the amplitude on the axis with the measured modulus and the calculated phase, which
  is the recommended table;
- the measured partial cross-sections and asymmetry parameters that fix the modulus,
  as curated datasets with their uncertainties;
- atomic hydrogen as the analytic reference;
- the photon-energy intervals each table is qualified on, and the gaps.

**Out of scope:**

- molecules, whose amplitude depends on orientation and on the nuclear geometry;
- inner shells and the $ns$ subshell, unless a source used for the valence shell gives
  them at no cost, and then as curated data without an interface;
- ions, unless stated: hydrogen-like He$^+$ follows from section 4.8 at no cost, and
  every other ion belongs to OEP 11, the draft proposal on the ions of helium, neon
  and argon;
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
- Atomic hydrogen is a material (TC-825).
- The curated levels are the $^2P_{1/2}$ level of each ion and a few of the lowest
  levels of each atom, among them helium's $1s2p$ and $1s3p\ ^1P_1$. The
  $ns\,np^6\ ^2S$ levels of the ions, which give the $ns$ thresholds, and the Rydberg
  series of the atoms are in the external NIST files and are not datasets.
- The vocabulary has `photoionization_cross_section`,
  `excited_state_photoionization_cross_section` and `transition_dipole_moment` (between
  bound states). It has no partial cross-section of a subshell, no asymmetry
  parameter, no bound–free radial dipole and no scattering phase shift, and no
  abscissa that is an electron energy.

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

**The phase, and the zeros.** The radial dipoles are real and signed, and C1 and C2
fix their signs. The phase of the amplitude is the argument of the complex sum above
as it stands, tabulated continuous in energy and compared modulo $2\pi$. Only the
comparison of a phase shift with a quantum defect is modulo $\pi$ (section 4.8). The
phase is not the phase of one wave plus the argument of a ratio of the dipoles: where
$R_{l-1} < 0$ that expression is wrong by $\pi$, and where $R_{l-1} = 0$ the ratio
does not exist although the amplitude is finite. The case is not hypothetical. In
Muller's potential for argon, with C1 and C2, a solution made for this proposal
(section 5) finds $R_0$ negative, $-0.33$, $-0.23$ and $-0.17$ atomic units at
electron energies of 20, 30 and 40 eV, while $R_2$ passes from positive to negative.
Higuet et al. find their $p \to s$ integral positive at every energy [10], the
opposite sign, from a different convention for the sign of the orbitals. Neither
$\sigma$ nor $\beta$ sees a common sign (section 4.4); a coherent sum of fields does.

The amplitude of a $p$ shell vanishes only where $\Delta$ is a multiple of $\pi$ and
$|R_2/R_0| = 1/2$ at the same energy, and the amplitude of helium only where $R_1$
changes sign. Where a calculated amplitude does vanish, to within the solver's
convergence, its phase is not defined and jumps by $\pi$ across the zero. The
assembled amplitude there is zero, and that energy carries no phase: it is a gap of
the phase with that reason, and is not bridged by unwrapping.

#### 4.3 Photoionisation, photorecombination and the boundary condition

**C6.** An electron that arrives as a plane wave of momentum $\mathbf k$ and
recombines is in $\psi^{(+)}_{\mathbf k}$, so the photorecombination amplitude is

$$
D_\mathrm{rec}(k) = D^{(+)}(k)
= \langle\phi|z|\psi^{(+)}_{k\hat{\mathbf z}}\rangle .
$$

Le et al. state it so: for photorecombination "the continuum state here is taken as
the outgoing scattering wave" [8], and Bhardwaj et al. use the same partial waves
$e^{i(\delta_l + \sigma_l)}$ [9]. solprop's proposal takes the same state.

**The relation to photoionisation.** The amplitude of photoionisation into a detected
momentum $\mathbf k$ is $\langle\psi^{(-)}_{\mathbf k}|z|\phi\rangle$, with the
continuum state on the left. Since $\psi^{(-)}_{\mathbf k} =
[\psi^{(+)}_{-\mathbf k}]^*$ (C4) and $\phi_{nl0}$ is real,

$$
\langle\psi^{(-)}_{k\hat{\mathbf z}}|z|\phi\rangle = D^{(+)}(-k)
= (-1)^{l+1}\, D_\mathrm{rec}(k) .
$$

The recombination amplitude is the photoionisation amplitude for emission in the
opposite direction, which is time reversal, and by parity it is the photoionisation
amplitude for emission in the same direction up to the sign $(-1)^{l+1}$: $-1$ for
helium and $+1$ for a $p$ shell. The two carry the same scattering phases
$e^{+i\eta_{l'}}$ and therefore the same energy derivative of the phase:
**photoemission and photorecombination share their delay.** Pazourek et al. define the
photoemission delay as $d\arg\langle\varepsilon\hat{\mathbf k}|z|\Phi_i\rangle
/d\varepsilon$, with the continuum state on the left, and obtain
$d\delta_\ell/d\varepsilon$ where a single partial wave is reached (their Eqs. (2.26)
and (2.27)) [13]. A published photoionisation phase or photoemission delay is
therefore compared with $\arg D_\mathrm{rec}$ and its derivative as they stand, with
no change of sign.

**The conjugate form.** Some papers write the photoionisation dipole with the bound
state on the left and the incoming wave on the right, as Le et al. do in their Eq. (14)
[8]. That object is

$$
D^{(-)}(k) = \langle\phi|z|\psi^{(-)}_{k\hat{\mathbf z}}\rangle
= (-1)^{l+1}\, \big[D_\mathrm{rec}(k)\big]^* ,
$$

the complex conjugate of the photoionisation amplitude. It has the same modulus and
the phases $e^{-i\eta_{l'}}$, so the energy derivative of its phase is minus the
delay. It belongs to no other process: it is the same amplitude written the other way
round, and a phase read from a paper has to be traced to one form or the other before
it is compared. The interface returns $D_\mathrm{rec}$ and does not offer the
conjugate (section 6).

**C8, the time dependence.** $D_\mathrm{rec}$ multiplies the component
$e^{-i\omega t}$ of the atom's dipole: in the dipole of a state that is the bound
orbital plus a continuum wave packet, the term $\langle\phi|z|\psi^{(+)}_{\mathbf
k}\rangle$ oscillates as $e^{-i(I_p + k^2/2)t}$. A spectrum defined by
$\tilde f(\omega) = \int f(t)\, e^{+i\omega t}\, dt$, which is solprop's, then carries
$D_\mathrm{rec}(\omega)$ at positive $\omega$, and the group delay the atom adds to
the emission is $+\,d\arg D_\mathrm{rec}/d\omega$. With the other sign in the
transform the factor at positive frequency is $D_\mathrm{rec}^*$.
{doc}`../conventions` states no time convention, so this one is stated here and on the
manual page.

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
directions: the ratio of the squared momenta of the photon and the electron. The
first is Le et al.'s Eq. (15) with $c = 1/\alpha$ [8], and the relation between the
two is Bhardwaj et al.'s Eq. (13) [9]. Le et al.'s Eqs. (25) and (27) are the second
and the relation without the factor $1/c^2$, in the copy read [8]. The table
therefore serves photoionisation and photorecombination alike.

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

$D$ is the amplitude of one electron of the sublevel $m = 0$ (section 4.2). A
cross-section is that of the whole subshell, with however many electrons it holds. On
the axis ($\theta = 0$) only $m' = 0$ contributes, so only the electrons of the
sublevel $m = 0$ do. Let $g = N_{nl}/(2l+1)$ be their number, with $N_{nl}$ the number
of electrons the cross-section counts, spread evenly over the sublevels: $g = 2$ for
the closed subshells of the five gases, and $g = 1$ for hydrogen and for a
hydrogen-like ion. Then $d\sigma/d\Omega(0) = 4\pi^2\alpha\,\omega k \cdot
g\,|D|^2$, and equating this with $(\sigma/4\pi)(1 + \beta)$ gives

$$
|D^{(\pm)}(k)|^2 = \frac{\sigma_{nl}(\omega)\,[1 + \beta_{nl}(\omega)]}
{16\pi^3 g\,\alpha\,\omega k},
\qquad g = \frac{N_{nl}}{2l+1} .
$$

The denominator is $32\pi^3\alpha\,\omega k$ for helium, neon, argon, krypton and
xenon, and $16\pi^3\alpha\,\omega k$ for hydrogen and for He$^+$. Every table of this
OEP exposes the same two things: the amplitude of one electron, and the cross-section
of the subshell with the number of electrons it counts (`electrons`, section 6). How
many electrons of an emitter radiate together is not in the amplitude. It is the
count of whoever multiplies the amplitude by a density.

- **The modulus on the axis is measurable.** A measured partial cross-section and
  asymmetry parameter give it with no calculation. For helium $\beta = 2$ and the
  cross-section alone gives it.
- **It holds beyond the central-field model.** In LS coupling with linear
  polarisation the total projection $M_L$ stays zero, so an electron on the axis
  leaves a hole with $m = 0$ whatever the coupling between channels. The identity then
  gives the modulus of the many-electron amplitude for the ion left in its ground
  term. It fails only as far as spin–orbit coupling mixes the sublevels (section 4.7).
- **The phase is not measurable this way.** $\sigma$ and $\beta$ are two numbers
  against four unknowns, $R_0$, $R_2$, $\delta_0$ and $\delta_2$. The phase common to
  both waves drops out of both.
- **The amplitude that follows.** The recommended table is the identity as it stands,
  with the phase of the calculated amplitude:

$$
D_\mathrm{rec}(\omega) = \left[\frac{\sigma_{nl}(\omega)\,[1 + \beta_{nl}(\omega)]}
{16\pi^3 g\,\alpha\,\omega k}\right]^{1/2} e^{\,i\varphi_\mathrm{calc}(\varepsilon)},
\qquad
\varphi_\mathrm{calc} = \arg D^{(+)}_\mathrm{calc},
\qquad \varepsilon = \omega - I_p = k^2/2 .
$$

  $\sigma$ and $\beta$ are the measured ones, $I_p$ is the measured threshold of
  {doc}`../ionisation`, and $\varphi_\mathrm{calc}$ is the phase of the amplitude
  assembled from the calculated radial dipoles and phases (section 4.2), taken at
  the same electron energy and unwrapped in energy. It is the argument of the whole
  complex sum, signs of the radial dipoles included (section 4.2). There is no
  inversion, no root to choose and no fit. The modulus is the measured one by
  construction. The phase is the calculation's, and it swings where the calculation
  has its minimum, which is not where the measured modulus has its own (sections 4.6
  and 4.10). This table is an amplitude on the axis. It is not a pair of radial
  dipoles, and it says nothing away from the axis.
- **An inversion is possible, and is not used.** With $c = \cos\Delta$ from a
  calculation, the two measurements determine two radial dipoles of a $p$ shell:

$$
x = \frac{c \pm \sqrt{c^2 + \beta(1-\beta)/2}}{1 - \beta},
\qquad
R_0^2 = \frac{3\sigma}{8\pi^2\alpha\,\omega\,(1 + 2x^2)},
\qquad R_2 = x R_0 .
$$

  At fixed $\Delta$, $\beta$ is stationary in $x$ where $2c\,x^2 + x - c = 0$, that
  is at $x^* = [-1 + \sqrt{1 + 8c^2}\,]/(4c)$, which is where the discriminant
  vanishes and the two roots meet. That branch point lies just beyond the minimum of
  the amplitude on the axis, which is at $x = c/2$: for $\Delta = 1$ rad, $c/2 =
  0.270$ and $x^* = 0.382$. The inversion is therefore ill-conditioned through the
  Cooper minimum, and section 11 gives its size. The reality condition
  $c^2 \ge \beta(\beta - 1)/2$ is kept as a test of the calculated $\Delta$ against
  the measured $\beta$ wherever $\beta > 1$ or $\beta < 0$.

#### 4.6 The Cooper minimum

Four energies lie close together in a $p$ shell and are not the same.

1. **The zero of the $d$-wave radial dipole.** There $x = 0$ and $\beta = 0$, and the
   amplitude on the axis is carried by the $s$ wave alone,
   $D_\mathrm{rec} \to e^{i\eta_0} R_0/\sqrt{12\pi k}$.
2. **The minimum of the angle-integrated cross-section**, $\sigma \propto
   \omega\,(R_0^2 + 2R_2^2)$. It lies near the zero and not at it, because $R_0$ and
   $\omega$ vary.
3. **The minimum of $|D|^2$ on the axis.** At fixed $R_0$ and $\Delta$ it is
   proportional to $1 - 4x\cos\Delta + 4x^2$ and lies at $x = (\cos\Delta)/2$, on the
   side of the zero where $x\cos\Delta > 0$.
4. **The minimum of a harmonic spectrum**, which contains the returning wave packet
   as well.

In Muller's potential for argon Higuet et al. calculate the first at an electron
energy of 30.6 eV, for which they give a photon energy of 46.3 eV, the second at a
photon energy of 50.1 eV and the third at 51.6 eV. They put the measured
minimum of the cross-section between 48 and 49 eV and measure the minimum of their
harmonic spectra at 53.8 eV [10]. The phase of $D$ swings across the third, by less
than $\pi$ because the $s$ wave remains: Le et al. find jumps "of about 2 radians" in
argon [8], and Pazourek et al. review the phase jump and the delay it produces [13].
The identity of section 4.5 gives the third from measurement. A comparison with a
cross-section tests the second, and a comparison with a harmonic spectrum the fourth
(section 8).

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
  radial dipoles from a potential inherits that in its modulus and in its phase. The
  recommended table takes its modulus from measurement and inherits it in the phase
  alone: the swing of the phase sits at the calculation's minimum, displaced from the
  measured one by the potential's error, and section 4.10 turns that displacement
  into a stated uncertainty.
- **Coupling between channels.** A one-electron model omits it. Higuet et al. find
  their one-electron cross-section of argon in fair agreement with measurement except
  below 30 eV [10]. Bhardwaj et al. find that theirs cannot reproduce xenon's giant
  resonance, for the same reason [9]: there the $5p$ amplitude is changed by the $4d$
  shell, which Schmidt et al. observe as an enhancement of xenon's harmonics at 95 eV
  [14]. The identity of section 4.5 survives this; the one-electron phase does not,
  and its error there is unknown until a many-electron calculation is compared.
- **Autoionising resonances.** In the intervals listed in section 3, below each $ns$
  threshold generally, and between the two fine-structure thresholds of the valence
  shell, the amplitude varies on the scale of a resonance width and is not described
  by smooth partial waves. Those intervals are gaps of the table.
- **Above the $ns$ threshold** the total photoabsorption is no longer the valence
  partial cross-section: the $ns$ subshell, satellites and double ionisation add to
  it. The modulus then needs a measured partial cross-section.
- **Spin–orbit coupling.** The ion's ground term is split into $^2P_{3/2}$ and
  $^2P_{1/2}$, with separate thresholds, cross-sections and asymmetry parameters. The
  splittings are 0.10 eV in neon, 0.18 eV in argon, 0.67 eV in krypton and 1.31 eV in
  xenon [7]. An LS table has one threshold. This OEP refers it to the $^2P_{3/2}$
  threshold, $\omega = I_p + \varepsilon$, takes for $\sigma$ the sum of the two
  levels' partial cross-sections at that photon energy and for $\beta$ their mean
  weighted by the cross-sections, so that the identity of section 4.5 holds for the
  sum over the two levels. The two channels then differ in electron energy by the
  splitting, which the table does not resolve. Whether krypton and xenon need the two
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
|D_\mathrm{SI}|^2 = \frac{\hbar\,\sigma\,(1 + \beta)}
{16\pi^3 g\,\alpha\, m_e\,\omega k},
$$

with $\omega$ in rad s$^{-1}$, $\sigma$ in m$^2$ and $g$ the occupancy of section 4.5:
2 for the five gases, 1 for hydrogen and He$^+$. The energy-normalised radial
dipole is $a_0 E_h^{-1/2} R_{l'}$ in m J$^{-1/2}$. Phases are in radians.

#### 4.10 Uncertainty

- **Modulus.** From the identity,

  $$
  \frac{\delta|D|}{|D|} = \frac12 \Big[ \Big(\frac{\delta\sigma}{\sigma}\Big)^2
  + \Big(\frac{\delta\beta}{1+\beta}\Big)^2 \Big]^{1/2} .
  $$

  The cross-sections in hand carry 1 to 2 % for helium [1] and about 5 % for argon,
  krypton and xenon [3]; neon's record states none for its continuum [2]. The
  asymmetry parameters' uncertainties are their sources' and are not yet in hand. No
  calculated quantity enters. The modulus is least certain where $\beta \to -1$,
  where the amplitude on the axis vanishes: an error of 0.05 in $\beta$ is 1.3 % of
  the modulus at $\beta = 1$, 2.5 % at $\beta = 0$ and 5 % at $\beta = -0.5$.
- **Phase.** $\arg D_\mathrm{rec}$ is the argument of the complex sum of section 4.2.
  For a $p$ shell with $R_0 \ne 0$ it is $\eta_0 + \arg R_0 + \arg(1 - 2x
  e^{i\Delta})$, and for helium $\pi/2 + \eta_1 + \arg R_1$, with the argument of a
  real radial dipole equal to 0 or $\pi$. All of it is the calculation's. It has two
  parts, which different things bound.
  - *The common phase*, $\eta_0 = \sigma_0 + \delta_0$ ($\eta_1$ for helium). The
    Coulomb phase is exact. The short-range shift is bounded at threshold, where
    $\delta_{l'}(0)$ is $\pi$ times the measured quantum defect $\mu_{l'}$ of the
    Rydberg series, modulo $\pi$ (section 4.8). The distance
    $|\delta_{l'}^\mathrm{calc}(0) - \pi\mu_{l'}|$, taken modulo $\pi$, is a floor
    of the phase uncertainty at every energy for a potential that passes the gate of
    V7. A potential that exceeds the gate supplies no recommended phase, so the floor
    never exceeds the gate (section 7). Above threshold $\sigma$ and $\beta$ do not
    contain the common phase. A measured photoemission delay bounds its energy
    derivative (section 4.3), and none is in hand as data.
  - *The relative part*, $\arg(1 - 2x e^{i\Delta})$, which holds the swing at the
    Cooper minimum. Measurement bounds it in four ways: at threshold, through
    $\delta_2(0) - \delta_0(0)$ against $\pi(\mu_d - \mu_s)$; through the
    calculation's own $\beta = (2x^2 - 4x\cos\Delta)/(1 + 2x^2)$ against the measured
    one, and the reality condition of section 4.5 where $\beta > 1$ or $\beta < 0$;
    through the displacement $\Delta\varepsilon_\mathrm{min}$ between the calculated
    and the measured position of the minimum on the axis, which is the minimum of
    $\sigma(1+\beta)/(\omega k)$; and through measured spin polarisation of the
    photoelectrons, which for xenon's $5p$ shell is proportional to $\sin(\delta_2 -
    \delta_0)$ at the magic angle [13] and is not in hand as data. The displacement
    gives an uncertainty directly,
    $|\varphi_\mathrm{calc}(\varepsilon) - \varphi_\mathrm{calc}(\varepsilon -
    \Delta\varepsilon_\mathrm{min})|$: between the two positions it is of the size of
    the swing itself, about 2 rad in argon [8], and it is small where the phase
    varies slowly.
  - *Sensitivity.* The spread between two local potentials is reported as a
    sensitivity. It is not an uncertainty: both potentials omit non-local exchange,
    polarisation and the coupling between channels, and two samples give no
    distribution.
  - *What is stated.* At each energy the phase uncertainty is the largest of the
    threshold floor, the displacement term and, where a second potential exists, the
    sensitivity. It is reported separately from the modulus. Where the coupling
    between channels is strong the one-electron phase has an error that none of these
    measures (section 4.7), so a table that carries it has the status `provisional`
    until a many-electron calculation or a measured phase difference has been
    compared with it (phase 5).

### 5. Primary sources and data

**In hand, curated as source records:**

- helium's photoionisation cross-section, 24.587 to 120 eV [1];
- the total photoabsorption of Ne [2] and of Ar, Kr and Xe [3];
- the resonance intervals of helium, neon and argon [6], the thresholds and the
  levels of the ions and of the neutral atoms [7];
- Tong and Lin's potentials for H, He, Ne and Ar [4], and the asymptotic coefficients
  of the valence orbitals [5].

**Where the data in hand fix the modulus.** A total cross-section is the valence
partial cross-section only above the upper fine-structure threshold, below the $ns$
threshold and outside the resonances. The modulus also needs $\beta$.

| Gas | Total cross-section in hand | It is the valence partial cross-section on | What ends that interval | $\beta$ in hand |
|---|---|---|---|---|
| He | `samson_1994`, 24.587 to 120 eV | 24.587 to 60.15 eV, of which the samples support 24.587 to 59 eV | the two-electron resonances, 60.15 to 72.55 eV; He$^+(n=2)$ opens inside them at 65.40 eV, and double ionisation at 79.01 eV | exact, $\beta = 2$ |
| Ne | `chan_1992_neon`, 21.6 to 250 eV | 21.66 to 44.98 eV | the $2s \to np$ resonances, 44.98 to 48.83 eV, and the $2s$ threshold at 48.48 eV | none |
| Ar | `chan_1992`, 16.0 to 500 eV | 16.0 to 26.61 eV | the $3s \to np$ window resonances, 26.61 to 29.10 eV, and the $3s$ threshold at 29.24 eV | none |
| Kr | `chan_1992`, 14.7 to 380 eV | 14.7 eV to below the $4s$ threshold at 27.51 eV | the $4s \to np$ resonances, whose interval is not curated | none |
| Xe | `chan_1992`, 13.5 to 398 eV | 13.5 eV to below the $5s$ threshold at 23.40 eV | the $5s \to np$ resonances, whose interval is not curated | none |

The lower end is the $^2P_{1/2}$ threshold (21.66 eV in neon, 15.94 eV in argon,
14.67 eV in krypton and 13.44 eV in xenon) or the first tabulated energy above it.
The $ns$ thresholds are the ionisation energy plus the $ns\,np^6\ ^2S$ level of the
ion in the external NIST files [7]. Helium's total above 72.55 eV always contains the
$n = 2$ channel, so no interval above its resonances qualifies.

**The upper end of helium's interval.** The last sample of [1] below the resonances
is at 59 eV (1.56 Mb). The next, at 60.19 eV (0.55 Mb), is the window of the first
resonance, a measured point inside the autoionising structure. An interpolation from
59 eV to that point would carry the dip into the smooth modulus below 60.15 eV, so
the window point is not a node, and nothing in hand says how the cross-section runs
between 59 and 60.15 eV. The measured modulus of helium therefore stops at 59 eV, and
59 to 60.15 eV is a gap with the reason "no sample between the last smooth point and
the first resonance". Between samples the cross-section is interpolated linearly in
the logarithms of cross-section and photon energy, the rule of `optmat.gas.euv`. It
is the cross-section as measured; the continuum of `optmat.gas.euv` is the same
measurement scaled to a static polarizability, and the two stay distinct (section 6).

With the data curated when this proposal was drafted the measured modulus therefore
exists for helium from 24.587 to 59 eV and for no other gas, because no measured
$\beta$ of neon, argon, krypton or xenon was in hand, and no source then in hand
gives the modulus of any gas above its $ns$ threshold. The survey at the end of this
section says what has been found since. Argon's interval ends 21 eV below the 48 to 49 eV of its measured
cross-section minimum [10], which is the feature the consumer tests.

**In hand in the group's paper library, not curated source records:** the theory and
the comparison values of Le et al. [8] (read in its preprint layout), Bhardwaj et al.
[9] (read in its manuscript layout), Higuet et al. [10], Lewenstein et al. [11],
Codling [12], Pazourek et al. [13], Schmidt et al. [14] and Hassouneh et al. [15].
None of them prints a table of radial dipoles or phase shifts; their amplitudes are in
figures. Higuet et al. print Muller's one-electron potential for argon,
$V(r) = -1/r - [A e^{-Br} + (17 - A) e^{-Cr}]/r$ with $A = 5.4$, $B = 1$ and
$C = 3.682$ in atomic units, and four energies calculated in it (section 4.6) [10].
Le et al. use Muller's potential as their second [8]. Muller's own paper [26] is in
the library, and it gives the same three parameters (the survey below).

**What a solution in the printed potential gives.** Two radial solutions were made
for this proposal and its review, independently, and agree to the digits quoted.
They are scratch calculations, not validated code. The $3p$ eigenvalue of the
potential with the printed parameters is 15.820 eV, 0.060 eV above the measured
threshold of 15.7596 eV. The difference is not a defect of the printed digits: Muller
built the potential to reproduce configuration averages [26], and the
$(2J+1)$-weighted mean of argon's two fine-structure thresholds is 15.8188 eV, 0.001 eV
from the eigenvalue (the survey below). The eigenvalue is sensitive to the printed
digits all the same: a change of $A$ by half its last printed digit, 0.05, moves it by
0.29 eV, and a change of $C$ by 0.0005 moves it by 0.004 eV. The zero
of the $d$-wave radial dipole is at an electron energy of 30.66 eV, the minimum of
the cross-section at 34.40 eV and the minimum of $|D|^2$ on the axis at 35.82 eV. The
first agrees with the 30.6 eV that [10] prints. The photon energies [10] prints are
those electron energies plus 15.7 eV to within their rounding: its own pair, 30.6 and
46.3 eV, differs by 15.7 eV, which is neither the eigenvalue found here nor the
measured threshold, although [10] writes $\omega = I_p + k^2/2$. With the eigenvalue
the three photon energies are 46.48, 50.22 and 51.64 eV, and the first two miss the
printed 46.3 and 50.1 eV by more than 0.1 eV. A reproduction of [10] therefore
compares electron energies (V14).

**To be requested.** When this proposal was drafted none of the following was in
hand, and each is listed as its citing paper prints it. The survey below says which
have since been obtained and read:

- measured asymmetry parameters and partial cross-sections of the valence subshells:
  the neon $2s$ and $2p$ and argon $3s$ and $3p$ measurements that [9] cites as its
  references 36 and 37 ([22], [23]), and their counterparts for krypton and xenon,
  which no paper in hand identified. A survey of what exists for each gas, over what
  energies, whether as tables and with what uncertainties, was owed before acceptance
  (Q6) and follows. A value read from a raster figure is never `primary` in optmat
  ({doc}`../data`), so a $\beta$ that exists only as a figure can check a modulus and
  cannot fix one without the maintainer's decision; the survey records one such
  decision, for argon;
- the measured spin polarisation of xenon's $5p$ photoelectrons that [13] reports
  ([27]), as a measurement of a phase difference;
- the compilations of total cross-sections that [9] cites, Marr and West [20] and
  Samson and Stolte [21], as a second measurement of the modulus;
- the relativistic random-phase calculations that [9] compares with, Huang, Johnson
  and Cheng's tables [24] and Johnson and Cheng [25], as many-electron validators;
- the Cooper–Zare paper [16] and Cooper's [17], Fano and Cooper's [18] and Manson and
  Cooper's [19] treatments of the central-field model, for the formulas of section 4.4;
- Muller's paper [26], to confirm the argon potential printed in [10]; a second
  one-electron potential for helium and for neon, and a first for krypton and xenon,
  none of which any paper in hand identifies; open question Q5.

**The survey of Q6, made before acceptance (2026-12-19 and 20).** The papers below
were obtained and added to the group's paper library. A statement marked *read* was
checked in the library's published copy; one marked *first reading* comes from the
text of a paper added on the day, whose published copy was not yet available, and is
to be confirmed when the source is curated. Nothing here is a curated value.

- *Helium, the modulus.* Bizau and Wuilleumier tabulate the partial cross-section that
  leaves He$^+$ in $n = 1$ from 24.6 eV in steps of 2 eV to 58 eV and again from 64 eV
  upwards, with uncertainties, in a paper that covers 20 to 300 eV ([28], Table 5;
  read). It is a second measurement beside `samson_1994`, and it has no point between
  58 and 64 eV, where the resonances are.
- *Helium, the phase.* McGreevy and Stewart tabulate the phase shift of the
  $^1P$ continuum of e$^-$ + He$^+$, a two-electron calculation, at $k = 0.2$ to 1.6 in
  steps of 0.2, which is electron energies of 0.5 to 35 eV and photon energies of 25 to
  59 eV ([29], Table 1, with the close-coupling and bound-state values of three other
  calculations beside it; read). At $k = 0.2$ it is $-0.041$ rad; the quantum defect of
  the $1snp\ ^1P$ series gives $-0.038$ rad at threshold. That is inside the gate of
  0.05 rad, where the one-electron phase of section 7 is 0.138 rad away. Whether it
  serves as helium's phase (eight points, its last on the wing of the first resonance)
  is phase 3's to establish, and it changes the premise of Q13.
- *Neon.* The $2p$ partial cross-section is tabulated from the threshold at 21.56 eV
  with uncertainties, and the $2s$ from 50 eV ([28], Table 6; read). The asymmetry
  parameter of the $2p$ electrons is in figures only in [22] (read: the paper has no
  table); Dehmer et al. tabulate it at three photon energies, 26.86, 40.81 and
  48.37 eV ([30], Table I; first reading).
- *Argon, the asymmetry parameter.* [23] has figures only (read). Dehmer et al.
  tabulate $\beta$ of the $3p$ electrons at five photon energies from 16.67 to
  40.81 eV with uncertainties ([30], Table I; first reading), which stops short of the
  minimum. Houlgate et al. measured it from threshold to 70 eV, through the minimum,
  and give it in one figure with error bars and no table ([31], Fig. 1; first reading).
- *Argon, the cross-section.* Samson and Stolte tabulate the total cross-section [21]
  (read; the library marks cells of every one of its tables as unresolved, so each is
  read against its image when curated). Below the $3s$ threshold at 29.24 eV the total
  is the $3p$ cross-section. Above it Möbus et al. tabulate the $3s$ partial
  cross-section and its asymmetry parameter ([32], Tables I to III; first reading).
- *The maintainer's decision for argon (2026-12-20).* The asymmetry parameter of
  argon's $3p$ electrons may be digitised from Fig. 1 of [31] and used in argon's
  recommended table, provided it is checked against the tabulated points that exist
  ([30]) and is reasonable. It is recorded in the review register when the figure is
  curated. With it the measurements cover argon through its minimum (Q7).
- *Krypton and xenon.* Partial cross-sections of krypton [33] and xenon [34] and the
  asymmetry parameters of both in [30] were obtained and not yet read. Phase 4.
- *Calculations.* Johnson and Cheng [25] was obtained; a first reading finds no table
  in it. Huang, Johnson and Cheng's tables [24] and Marr and West's compilation [20]
  could not be obtained; West and Marr's paper of the same year on the absolute
  cross-sections was [35].
- *Muller's potential.* Muller's paper [26] gives $A = 5.4$, $B = 1$ and $C = 3.682$
  and says that the eigenenergies reproduce the configuration averages of the binding
  energies (read). That accounts for the 0.060 eV above.
- *The references as printed.* [22] is of 1976 and [23] of 1974 (read); [9] prints
  2001 for both.

**Transcribed or extracted:** from each measurement, the tabulated partial
cross-section and asymmetry parameter against photon energy with the stated
uncertainty and the ion level; from each calculation, what it tabulates; the
$ns\,np^6\ ^2S$ levels of the ions and the Rydberg levels that give the quantum
defects, from the external NIST files, as datasets. Figures are digitised only where
no table exists, and are labelled so.

**Generated, not transcribed:** the radial dipoles and the phase shifts in each
potential, on a grid of electron energy, computed by a script of the repository from
the potential's curated parameters. They are model data under `data/gas/`, beside the
other model configurations and stored fits. They are not datasets under
`data/values/`, which holds published values, and they have no source record that
names a paper. The model identity carries the potential's source record, the solver
script and its version, the radial grid, the convergence reached and a digest. They
are optmat's own unpublished calculations, and section 7 says what that departs from.

**Vocabulary.** Two new quantities in the `absorption` family, added with the first
measurement curated (phase 3):

- `partial_photoionization_cross_section`: of a stated subshell and ion level
  (required `parameters.subshell` and `.ion_level`, and whether satellites are
  included), against photon energy; cm2 or Mb;
- `photoelectron_asymmetry_parameter`: $\beta$ of the same, with the same required
  parameters and the polarisation it was measured with; dimensionless.

Two more in a new family `continuum`, for published calculations that tabulate them,
added with the first one curated (phase 5):

- `radial_dipole_matrix_element`: $R_{l'}$ of section 4.2, with required parameters
  `subshell`, `partial_wave`, `normalisation` (`energy`), `form` (`length`) and
  `orbital_sign` (C1); atomic units;
- `scattering_phase_shift`: $\delta_{l'}$, with `partial_wave`, `residual_charge`
  and the reference (`coulomb`); radians.

The existing abscissa kinds have no electron energy: a photon energy is a unit of the
kind `wavelength`, in which an energy of 0 is the static limit. A published table
against electron energy needs a new kind, `electron_energy` (eV, hartree or rydberg),
in which 0 is the threshold. It is added with the first such table. A dataset
carries `use`, and a calculation curated here is `use = "check"`. The status of a
table of this module is one of the model statuses of {doc}`../identity`:
`provisional` for the recommended table, `comparison` for the calculated one.

**Validators, held out:**

- the hydrogen atom, $1s$ and $2p_0$ (section 4.8);
- the energies Higuet et al. print for argon in Muller's potential [10], compared as
  electron energies, and the position near 42 eV that Le et al. print for Tong and
  Lin's [8], which test the solver and not the atom;
- a measured $\beta$ not used in the table: a second measurement where two exist, and
  otherwise every other energy point;
- the quantum defects of the Rydberg series [7], against $\delta_{l'}$ at threshold.
  For helium they are those of the $1snp\ ^1P$ series, which the external NIST file
  of He I levels gives from $n = 2$ to 35: with the limit of that file and the
  reduced-mass Rydberg constant the defect is $-0.01207$ at $n = 10$ and $-0.01212$
  at $n = 20$, and $\pi$ times it varies by 0.001 rad from $n = 5$ to 20. For a $p$
  shell the levels of
  the configurations $np^5\,n's$ and $np^5\,n'd$ are resolved by $J$ and by the level
  of the ion core; each level is referred to its own core's threshold, and the
  defects are averaged over the levels of a configuration with the weights $2J + 1$.
  Their scatter over the levels is the uncertainty of the comparison;
- the many-electron calculations [24], [25], against the phase difference $\Delta$ and
  the partial cross-sections, and measured phase differences and delays ([13], [27]).
  A photoionisation phase or delay is compared with $\arg D_\mathrm{rec}$ as it
  stands, and one printed in the conjugate form after conjugation (section 4.3);
- the positions of the argon minimum printed in [8], [9] and [10], as a statement of
  how far one-electron tables scatter.

**Uncertainty:** as in section 4.10, stated per energy for the modulus and separately
for the phase, with the qualified intervals and the reason for each gap.

### 6. Proposed interface

A new module, `optmat.gas.photorecombination`. Angular frequencies are in rad/s,
energies in joules and results in SI ({doc}`../conventions`), with atomic-unit
accessors as `optmat.gas.euv` has. Every function of a frequency takes a scalar or
an array and returns the same shape.

```text
from optmat.gas import photorecombination as pr

table = pr.amplitudes("He")                # the recommended table of helium's 1s,
                                           # once one exists (section 7)
table.subshell                             # "1s"
table.electrons                            # 2; the electrons cross_section counts
table.threshold                            # J; the threshold the table is referred to
table.partial_waves                        # (1,)
table.status                               # "provisional"
table.intervals                            # qualified photon-energy intervals, rad/s
table.gaps                                 # the intervals refused, each with its reason
table.identity                             # sources, potential, solver, conventions, digest

table.amplitude(omega, direction=+1)       # complex D_rec, m^(5/2)
table.amplitude_au(omega_au, direction=+1) # the same in atomic units, omega in hartree
table.modulus_uncertainty(omega)           # relative, one sigma
table.phase_uncertainty(omega)             # rad
table.cross_section(omega)                 # m^2
table.asymmetry_parameter(omega)           # dimensionless
table.calculation                          # the calculated table its phase comes from

calc = pr.amplitudes("Ar", source="calculated", potential="tong_2005")
                                           # one-electron; status "comparison"
calc.potential                             # "tong_2005", the potential's source record
calc.threshold                             # J; the measured threshold, as above
calc.eigenvalue                            # J; the potential's own binding energy
calc.electrons                             # 6
calc.radial_dipole(l, omega)               # real; energy-normalised; m J^-1/2
calc.phase_shift(l, omega)                 # short-range delta_l, rad, continuous
calc.coulomb_phase(l, omega)               # sigma_l = arg Gamma(l + 1 - iZ/k), rad
calc.amplitude(omega, direction=+1)        # assembled from the three above

pr.plane_wave(omega, ionization_energy)    # +i d(k) of section 4.8; rad/s, J; m^(5/2)
pr.plane_wave_au(omega_au, ionization_energy_au)
pr.hydrogenic(charge=1)                    # the analytic table of section 4.8
```

- **What `amplitude` returns** is $D_\mathrm{rec}$ of C6, the outgoing-wave amplitude,
  which multiplies $e^{-i\omega t}$ (C8). There is no keyword for the boundary
  condition. The photoionisation amplitude for emission in the same direction is
  $(-1)^{l+1}$ times it, and the conjugate form that some papers print is
  $(-1)^{l+1}$ times its complex conjugate (section 4.3); the manual page gives
  both relations.
- **`direction`** is the sign of the electron's momentum along the polarisation.
- **`electrons`** is $N_{nl}$, the number of electrons that the table's
  `cross_section` counts: 2 for helium, 6 for a $p$ shell and 1 for a table of
  `hydrogenic`. `amplitude` is that of one electron in every table, and the identity
  of section 4.5 joins the two with $g = N_{nl}/(2l+1)$. The module multiplies no
  amplitude by a number of electrons.
- **The recommended table** holds an amplitude on the axis: the measured modulus and
  the calculated phase (section 4.5). Its `cross_section` and `asymmetry_parameter`
  are the measured ones the modulus rests on. It has no `radial_dipole`: it holds no
  pair of radial dipoles and gives nothing away from the axis. `pr.amplitudes(gas)`
  returns it, and raises an `UnavailableModelError` if the gas has none. It never
  falls back to the calculated table. The message of the error says why there is
  none and names the comparison that exists. For helium after phase 2 it says that
  helium has no recommended table because the phase calculated in the potential
  `tong_2005` fails the gate on the threshold phase, by 0.138 rad against 0.05 rad,
  and that the one-electron table is available for comparison as
  `pr.amplitudes("He", source="calculated", potential="tong_2005")`.
- **The calculated table** holds the radial dipoles and phase shifts of one potential
  and assembles the amplitude from them. Its `cross_section` and
  `asymmetry_parameter` are what those imply. It is asked for by name, with
  `source="calculated"`, and the potential is selected by the id of its source
  record: `potential="tong_2005"` for Tong and Lin's, and `potential="higuet_2011"`
  for Muller's argon potential, which phase 2 curates from the paper that prints it
  [10]. Where a gas has two potentials and none is named, the call raises an
  `ArgumentError` that lists them; no potential is a default. Where a gas has one,
  `potential` may be omitted, but a caller whose result must not change when a second
  arrives names it. The table records the choice: `potential`, the measured
  `threshold` with which $\varepsilon = \omega - I_p$ is formed, and the potential's
  own `eigenvalue`. Its identity also records the result of the gate of V7 for each
  partial wave, so that a consumer can read whether the phase passed.
- **Composition.** The modulus rests on the curated cross-section as measured. The
  continuum of `optmat.gas.euv` is that measurement scaled to a static
  polarizability, so the two differ by the model's scale factor; the manual shows
  them together. The measurements are datasets with records, so the comparison
  helpers read them as they read any other.
- **Refused:**
  - with an `ArgumentError`, a frequency at or below the threshold, where
    $k \le 0$. The table applies no margin above the threshold: the consumer's
    margin is its own;
  - with an `UnavailableModelError`, a frequency beyond the qualified intervals; a
    frequency in a gap; a gas with no table of the kind asked for, which includes a
    gas whose only calculated phase failed the gate; a potential the gas does not
    have; a molecule; an ion other than a hydrogen-like one;
  - with an `ArgumentError`, a calculated table asked for without a potential where
    the gas has two.
- **`gaps="background"`** on `amplitude` joins the modulus and the unwrapped phase of
  the recommended table linearly in photon energy between the two edges of a gap,
  with a `ModelRangeWarning`; the uncertainties are not a number there. In the
  calculated table it returns the one-electron values, which have no resonances.

### 7. Implementation strategies

**Where the amplitudes come from.** Five sources were compared.

| | Modulus on the axis | Phase | Strength | Weakness |
|---|---|---|---|---|
| A, calculated | one-electron radial dipoles | the same potential | complete from threshold; needs no measurement; gives the pieces | the modulus and the minimum are the potential's: argon's minimum lies between 42 and 51.6 eV by potential [8], [10] |
| B, constrained | two radial dipoles inverted from the measured $\sigma$ and $\beta$ with the calculated $\Delta$ (section 4.5) | calculated common phase; the relative part from the inverted ratio | the minimum and the swing of the phase are where measurement puts them | the inversion has a branch point inside the Cooper minimum, so the phase takes the error of $\beta$ amplified there; its two dipoles are those of no model |
| C, published many-electron | as printed | as printed | includes the coupling between channels and spin–orbit | no paper in hand prints dipoles and phases per channel; resolved by $j$ |
| D, fitted | fitted to $\sigma$ and $\beta$ | fitted | no calculation | underdetermined: two data, four unknowns |
| E, measured modulus | $\sigma(1+\beta)$ as measured, by the identity | that of the calculated amplitude A | exact modulus with no inversion; the errors of modulus and phase are separate | needs $\beta$ with uncertainties; the swing of the phase sits at the calculation's minimum |

**Recommended: E, with A as the comparison and C as validators.** The recommended
table takes its modulus from the measured partial cross-section and asymmetry
parameter and its phase from the calculated amplitude (section 4.5). It exists
wherever both measurements exist with stated uncertainties, and nowhere else. Table A
is the calculated table of section 6, with the status `comparison`. It is asked for
by name and is never returned in place of E. Calculations of type C are curated as
validators of the phase. For helium $\beta = 2$, so E needs the cross-section alone.
E also needs a calculated phase that passes the gate of V7, and for helium none in
hand does (below).

The request leaves to this OEP whether $\beta$ enters the table (section 2). It
enters the modulus, through the identity, and it does not enter the phase. A measured
$\beta$ is still a check of the calculation: table A's own $\beta$ is compared with
it (V8), and a second measurement checks the first (V10).

**What each call returns after each phase.**

| After phase | `pr.amplitudes(gas)` | `pr.amplitudes(gas, source="calculated")` |
|---|---|---|
| 1 | raises for every gas; `pr.hydrogenic` is exact | raises |
| 2 | raises for every gas. For He the error says that the phase failed the gate and names the comparison table; for Ne, Ar, Kr and Xe that no measured $\beta$ is curated | He, Ne and Ar from threshold to the solver's upper energy, `comparison`, each with the result of the gate in its identity; argon in Tong and Lin's (`tong_2005`) and in Muller's potential (`higuet_2011`), selected by name |
| 3 | Ne and Ar, on the intervals where a measured partial cross-section and $\beta$ both exist, less the gaps, for each whose potential passes the gate for both partial waves; He from 24.587 to 59 eV if a phase that passes the gate has been found | unchanged; a second potential for neon, if one is found |
| 4 | also Kr and Xe, likewise | also Kr and Xe |
| 5 | `validated` on the intervals where a many-electron phase agrees within the stated uncertainty | unchanged |

After phase 2 no gas has a recommended table. A consumer has the calculated tables
alone, and has to ask for each by name and potential.

**Helium's phase fails the gate.** In Tong and Lin's helium potential the
short-range phase shift of the $p$ wave at threshold is $+0.1003$ rad. Independent
calculations made for this proposal and its review agree on that number: a match of
the continuum to Coulomb functions at electron energies from 0.03 to 1.2 eV, the
quantum defects of the potential's own $np$ levels up to $n = 8$, a match of the
zero-energy solution to its Bessel-function form, and an integration of the
variable-phase equation at zero energy. The measured $1snp\ ^1P$
series gives $\pi\mu = -0.038$ rad (section 5). The two are 0.138 rad apart, against
a gate of 0.05 rad plus a scatter of 0.001 rad. The cause is the model and not the
arithmetic. A local potential has no exchange, so it has one $p$ series where helium
has two, and its defect lies between the measured singlet, $-0.038$ rad, and the
measured triplet, $+0.21$ rad. Photoionisation of the ground state reaches the
singlet. What follows:

- The gate is kept as written. Its 0.05 rad was set by a coherent sum of partial
  waves, which helium's single wave does not have. But the error here is known in
  size and in cause, and a constant phase matters wherever the emission of different
  species or charge states is added coherently (Q2).
- Helium's calculated table ships in phase 2 with the status `comparison`, and its
  identity records the failed gate. `pr.amplitudes("He")` raises (section 6).
- No other potential for helium is in hand, and none of the same kind is likely to
  pass, since the missing exchange is the cause. A phase that passes needs a
  calculation of the two-electron $^1P$ channel: the phase shifts of an electron
  scattered by He$^+$ below the $n = 2$ threshold, or a two-electron photoionisation
  calculation that tabulates its phase. No such table is in hand, and none has been
  looked for yet. It is sought in phase 3 (Q5), and a published one takes precedence
  over a calculation of optmat's own (below).
- Whether the gate passes for neon and argon has not been computed. Phase 2 runs the
  gate for every potential before it builds anything on a phase.
- Helium's measured modulus does not depend on any of this. Whether it should be
  served alone while the phase is missing is open question Q13.

**A calculation of optmat's own in a recommended table.** optmat's data rule is
provenance for every number: a source record that names a paper. Its precedent for
its own unpublished calculations, the tRecX runs, is that they are validators only,
`use = "check"`, with nothing fitted to them. The phase of table E is such a
calculation, and the phase of a recommended amplitude would rest on it. That is a
departure. The reasons are that no measurement gives the phase, and that no paper in
hand tabulates it: the published phases are in figures. The departure is confined as
follows, and needs the maintainers' agreement (Q11).

- The modulus never depends on the calculation.
- A published calculation that tabulates the phase takes precedence over optmat's own
  wherever one exists and passes the same checks.
- Before its phase is used in a recommended table the solver reproduces the analytic
  hydrogen atom (V1, V2, V13) and the energies printed for argon in Muller's
  potential (V14), and the potential passes the gate on the threshold phase (V7).
- The table's status is `provisional`, with the reason, and not `validated`, until
  phase 5.
- The identity names the potential's source record, the solver script and its
  version, the grid and the convergence reached, so that the phase can be regenerated
  and compared.

**Other points:**

- **Where the work belongs.** `optmat.gas.photorecombination`; the generated tables
  and the configuration of each gas under `data/gas/`, as `optmat.gas.euv` has; the
  measurements as datasets under `data/values/`. The radial solver is a script under
  the repository's tools, not a runtime module: the package ships tables and
  interpolates.
- **The solver.** Outward integration of the radial equation on a grid, the bound
  orbital by shooting to the potential's own eigenvalue, and the phase shift by
  matching to Coulomb functions at two radii beyond the short-range part.
- **The energy axis.** The stored abscissa is the electron energy, on which the
  radial dipoles and phases are smooth from $\varepsilon = 0$, and the functions take
  the photon frequency and form $\varepsilon = \omega - I_p$ with the measured
  threshold. The request asks for the pieces against photon energy; they are stored
  against electron energy and evaluated against photon energy, which is a departure
  in the storage and not in what the consumer calls. The potential's own eigenvalue
  differs from the measured threshold, by 0.060 eV for argon in Muller's potential as
  printed (section 5). It is used in one place only, the comparison of the length and
  velocity forms (V6), and it is recorded on the table. A reproduction of energies
  printed by a paper is made in electron energy, which needs no threshold (V14).
- **Vocabulary and format.** The quantities, the family `continuum` and the abscissa
  kind of section 5, each added with the first dataset that needs it. No change to
  the source schema.
- **Fits.** None, and no inversion.
- **Cost.** Seconds to generate a table; interpolation at run time.
- **Dependencies.** No new runtime dependency. The Coulomb functions of the solver and
  of the hydrogen test need a special-function library at development time only; which
  one is to be agreed before acceptance.

### 8. Verification and validation

| | Quantity compared | What sets the tolerance |
|---|---|---|
| V1 | The solver's hydrogen $R_1$, $\delta_1 = 0$ and $\sigma$ against section 4.8, from threshold to 1 keV | fixed here: $10^{-4}$ relative in $R_1$ and $\sigma$, $10^{-4}$ rad in $\delta_1$, two orders below the 1 % of the best cross-section in hand |
| V2 | The assembled hydrogen $1s$ amplitude against the closed form, both directions; the conjugate relations of section 4.3 | rounding |
| V3 | The plane-wave limit: the solver with no potential, and `plane_wave`, against $+i\hat d$ | rounding |
| V4 | For every table and energy: $16\pi^3 g\,\alpha\omega k\,\lvert D\rvert^2 = \sigma(1+\beta)$ with the table's own `cross_section`, `asymmetry_parameter` and `electrons`, $g = N_{nl}/(2l+1)$; hydrogen and hydrogen-like He$^+$ ($g = 1$) beside closed-shell helium ($g = 2$), in atomic units and in the SI form of section 4.9; the parity in `direction` | rounding |
| V5 | $\sigma$ and $\beta$ of section 4.4 against a direct sum over sublevels and a quadrature over directions | rounding |
| V6 | Length against velocity form in each potential, with the photon energy formed from the potential's own eigenvalue | fixed here: $10^{-4}$ relative |
| V7 | $\delta_{l'}(0)$ against $\pi$ times the measured quantum defects (section 5); the bound eigenvalue against the potential's stated ionisation energy | gated for the first: 0.05 rad plus the scatter of the defects over the levels. 0.05 rad is the phase error that changes a coherent sum by the 5 % of the cross-sections in hand. A potential that fails gives no recommended phase. The eigenvalue is reported |
| V8 | Table A's own $\sigma$ and $\beta$ against the measurements, and the displacement of its minimum on the axis from the measured one; the argon minimum in Tong and Lin's potential [4] against "near 42 eV" [8] | reported; the displacement enters the phase uncertainty (section 4.10); the second within 1 eV |
| V9 | Table E: the modulus returns $\sigma(1+\beta)$ of the inputs; the phase is that of table A at the same electron energy | rounding |
| V10 | Table E's modulus against the one a held-out $\beta$ gives | the two measurements' combined uncertainty |
| V11 | The phase, the phase difference $\Delta$ and the delay against many-electron calculations and measured delays, each traced to its form (section 4.3) | reported; it revises the phase uncertainty and the status |
| V12 | The stated uncertainty of the modulus against a Monte Carlo of $\sigma$ and $\beta$ | the sampling error |
| V13 | Hydrogen $2p_0$: the assembled amplitude, with radial dipoles and phases by quadrature against Coulomb functions, against a direct three-dimensional integral of $\langle\phi\lvert z\rvert\psi^{(\pm)}\rangle$ with the closed-form Coulomb scattering state | $10^{-6}$ relative. It tests the relative sign and phase of the $s$ and $d$ waves and the factor 2, which hydrogen $1s$ does not |
| V14 | Argon in Muller's potential with the parameters as printed in [10], compared in electron energy. The zero of the $d$-wave radial dipole against the printed 30.6 eV. The minimum of $\sigma$ and the minimum of $\lvert D\rvert^2$ on the axis against the printed photon energies 50.1 and 51.6 eV less 15.7 eV, the offset of the paper's own pair (30.6 and 46.3 eV). The $3p$ eigenvalue against the measured threshold | 0.1 eV for the zero, one unit of the printed digit. 0.15 eV for the two minima: 0.05 eV for the rounding of each printed energy and 0.1 eV for an offset formed from two rounded numbers. The eigenvalue is reported, with its sensitivity to the last printed digit of each parameter |
| V15 | The shipped grid: the interpolated $R_{l'}$, $\delta_{l'}$, modulus and phase at the midpoints of the grid against the solver run there, from threshold through the Cooper minimum; $\delta_{l'}$ and the phase continuous, with no step of $2\pi$ | fixed here: $10^{-3}$ relative and $10^{-3}$ rad |
| V16 | Each refusal of section 6 raises the exception named there, and `amplitudes` never returns the calculated table unasked. After phase 2, `amplitudes("He")` raises and its message names the failed gate and the comparison call; a calculated table of argon asked for with no potential raises and lists the two; each named potential returns its own table, with `potential`, `threshold` and `eigenvalue` recorded | exact |
| V17 | The sign of the delay: for hydrogen $d\arg D_\mathrm{rec}/d\omega = +d\eta_1/d\varepsilon$, which has the sign of the photoemission delay of [13], Eq. (2.26); a wave packet built from the table with the time dependence of C8 peaks at that time | rounding; the quadrature of the wave packet |
| V18 | The phase of the assembled amplitude against a direct complex assembly, modulo $2\pi$, on synthetic tables: $R_0 < 0$ with $R_2$ of either sign; $R_0 = 0$ at one energy with $R_2$ finite; $R_1 < 0$ for an $s$ shell; a table whose amplitude passes through zero. The same for the phase of the ratio to `plane_wave`. For argon in Muller's potential, the sign of $R_0$ against section 4.2 | rounding; the energy of a zero is refused for the phase and is not bridged |
| V19 | Helium's measured modulus: at 58.9 eV against the log-log interpolation of the samples at 58 and 59 eV; the same value whether or not the window point at 60.19 eV is in the dataset; a frequency between 59 and 60.15 eV refused with the reason of section 5 | rounding; exact for the refusal |

No tolerance above is set after the result is seen, with one exception that is
stated here. V14 first compared photon energies formed from the potential's own
eigenvalue, to 0.1 eV. Solutions of the printed potential then showed that the paper
does not form its photon energies that way (section 5), so that a correct solver
would have failed. V14 was restated in electron energy. Its tolerances are the
rounding of the printed numbers and were not fitted to the solutions, which meet them
with differences of 0.06, 0.00 and 0.08 eV. The analytic tests of the assembly are
V2, V13 and V18, the reproductions of printed values are V8 and V14, and the gated
check of a calculated phase against measurement is V7. V7 is unchanged, and helium in
Tong and Lin's potential fails it (section 7).

**solprop's qualification.** Its proposal tests the Cooper minimum of argon against
optmat's cross-section and a factor of one when the model's own dipole is the table
(solprop issue #1032). V3 and the function `plane_wave` supply the second in one
convention. The first needs care on three counts. The minimum of the amplitude on
the axis is not that of the cross-section, and the harmonic minimum lies higher
still (section 4.6): Higuet et al. measure a shift of more than 5 eV from the
cross-section's and attribute part of it to the returning wave packet [10], and
Hassouneh et al. calculate the same ordering in Ar$^+$, the harmonic minimum above
the photoionisation one [15]. The recommended table of argon does not exist near
50 eV until a measured partial cross-section and $\beta$ of the $3p$ shell are
curated there (section 5): until phase 3 that test can use a calculated table
alone, which it has to select by potential (`tong_2005` or `higuet_2011`) and whose
minimum is that potential's. And a test that recovers $\beta$ from a
table that took $\beta$ as its input tests nothing: the tests of $\beta$ are V8, of
the calculated table against measurement, and V10.

### 9. Documentation

- A manual page, `photorecombination`, with the conventions C1 to C8, the identity of
  section 4.5, the relations of the amplitude to the photoionisation amplitude and
  to its conjugate form, the tables' sources, intervals, gaps, statuses and
  uncertainties, and a generated table of the validators.
- A section of {doc}`../conventions` on the continuum normalisation, the phase
  conventions and the time dependence, since they are the first of their kind in
  optmat.
- {doc}`../euv` gains a link where the total continuum is and is not the valence
  partial cross-section.
- {doc}`../wanted` lists the measurements and calculations to be requested.
- A gallery example: the modulus and the phase of argon's amplitude through the Cooper
  minimum, the calculated table in its two potentials with the plane wave, and the
  recommended table once it exists there.
- Docstrings for the module, with the units of every return value.

### 10. Compatibility and impact

- **Additive.** No recommended value, default or stored fit changes. `optmat.gas.euv`
  is untouched.
- **Public interface.** One new module, four vocabulary quantities, one family and
  one abscissa kind.
- **solprop.** The consumer is the recombination correction of solprop issue #1032.
  It takes the outgoing-wave amplitude for return along $+z$ and divides it by the
  plane-wave amplitude of its model in convention C7, which is `plane_wave` here
  (Q2). Its transform is the one of C8, so the atom's group delay is
  $+\,d\arg D_\mathrm{rec}/d\omega$, the same as the photoemission delay. The two
  proposals are to be read against each other before either is accepted. The one
  error to guard against is the complex conjugate, which reverses that delay and
  which a paper that prints the conjugate form invites (section 4.3, V17).
- **What the consumer gets, and when.** After phase 2, no recommended table for any
  gas: helium's phase fails the gate, and the other gases have no measured modulus.
  The calculated tables of helium, neon and argon exist as comparisons and are
  selected by name and potential. After phase 3, neon's and argon's recommended
  tables on the intervals the measurements cover, if their potentials pass the gate,
  and helium's from 24.587 to 59 eV if a phase that passes has been found
  (section 7). A consumer therefore has to carry the selection of a comparison table
  through its own interface, must never take one by default, and has to read the
  table's intervals and gaps before it uses a frequency.
- **The count of electrons.** Every amplitude here is that of one electron of the
  sublevel $m = 0$, and `electrons` says how many the subshell's cross-section counts
  (sections 4.5 and 6). A consumer that multiplies an amplitude by a density of
  emitters chooses how many electrons of each emitter it counts, and applies that
  count itself, once.
- **Register.** No entry is superseded. Each curated source and each generated table
  gets its entry in the phase that adds it.

### 11. Alternatives considered

- **A stored complex amplitude against photon energy, and nothing else.** It is what
  the consumer evaluates, but it freezes the convention, the reference and the
  direction into the data, hides the threshold divergence in the table, and cannot be
  traced to a measurement or to a calculation. Rejected. The calculated table stores
  the pieces. The recommended table stores the measured $\sigma$ and $\beta$ as
  datasets and takes its phase from the pieces, and forms the amplitude when it is
  called.
- **Momentum normalisation in the stored data.** It makes the radial dipole vanish as
  $\sqrt k$ at threshold. The energy-normalised one is finite and smooth there.
- **The velocity or acceleration form.** Identical for a local potential, and
  different, with no measure of which is right, otherwise [9]. Rejected for the table;
  the velocity form is kept as a test.
- **Source A as the recommended table.** Not chosen: its modulus and its minimum are
  the potential's, and argon's minimum moves by up to 10 eV with the potential
  (section 2). Kept as the comparison, and as the source of the phase.
- **Source A scaled at each energy to the measured $\sigma$.** It is the identity
  with a calculated $\beta$ in place of the measured one, so the modulus on the axis
  is then not measured. Not offered.
- **Source B, the inversion to two radial dipoles.** It puts the minimum and the
  swing of the phase where measurement puts them, which E does not. It was not chosen
  because of its conditioning. The two roots meet at $x^*$ (section 4.5), where
  $\beta$ is at its extreme for the given $\Delta$. As the $d$-wave dipole passes
  through zero and grows, $x$ passes the minimum on the axis and then the branch
  point, where the root has to change, inside the Cooper minimum. There an error of
  $+0.05$ in $\beta$ moves the phase by 0.33 rad for $\Delta = 1$ rad and by
  0.46 rad for $\Delta = 0.6$ rad, with a sign that depends on the root chosen, and
  an error of $-0.05$ leaves no real root. Near the branch point the phase changes
  by 10 rad or more per unit of $\beta$, against 1 rad or less far from it. Holding
  a point at zero discriminant changes the $\beta$ the table implies, so the modulus
  is then no longer the measured one. The root formula is indeterminate where
  $\beta = 1$. And the two dipoles it returns are those of no model: only their
  combination on the axis is constrained, and storing them as radial dipoles would
  invite use away from the axis. The reality condition is kept as a test (section
  4.5).
- **Shifting the energy axis of the calculated phase** so that the calculated and the
  measured minimum on the axis coincide. It would put the swing where the modulus has
  its minimum with one number per gas and no inversion, but it is a model of its own.
  Not adopted for now: the displacement enters the stated uncertainty instead
  (section 4.10), and the shift is open question Q12.
- **A keyword for the boundary condition** on `amplitude`. Not offered: the incoming-wave
  matrix element is the complex conjugate up to a sign, a caller who wants it can
  conjugate, and a keyword that reverses the delay invites the error of section 4.3.
- **Source D**, a fit with no calculation. Underdetermined.
- **A wider gate on the threshold phase for a shell with one partial wave.** The
  0.05 rad of V7 comes from a coherent sum of two waves, and helium has one, so its
  phase error does not change its own spectrum. Not adopted: the gate is one of the
  conditions under which a calculation of optmat's own may enter a recommended table
  (section 7), the error found for helium is known in size and in cause, and the
  constant phase matters in a coherent sum over species (Q2).
- **Helium's measured modulus with a phase that failed the gate, labelled.** It would
  put a phase known to be wrong by 0.14 rad at threshold into a recommended table.
  Rejected. Serving the modulus with no phase at all is left open (Q13).
- **A many-electron calculation of optmat's own.** Out of proportion to the need
  until the phase uncertainty of E is shown to matter; deferred to phase 5.
- **Resolving the amplitude by the ion's fine-structure level from the start.** Five
  relativistic channels in place of two, with no measured input that separates them in
  hand. Deferred to Q4.

### 12. Phases

Each phase is independently mergeable with a green gate.

1. **Conventions and hydrogen.** The module, the assembly of the amplitude, the
   Coulomb phase, `plane_wave`, `hydrogenic`, the refusals and the conventions
   section. Verifies V2 to V5, V13, V16, V17 and V18 for hydrogen, He$^+$ and
   synthetic tables. No curated data; one register entry for the conventions. Every gas is
   refused.
2. **One-electron tables for He, Ne and Ar, and the gate.** The solver script;
   Muller's argon potential curated from [10], as reproduced there, under the record
   `higuet_2011`; the $ns$ thresholds and the Rydberg levels curated from the
   external NIST files; the gate of V7 run for every potential and partial wave
   before anything is built on a phase; the generated tables in Tong and Lin's
   potentials and, for argon, in Muller's (table A, status `comparison`), each with
   the result of the gate in its identity and selected by potential. No recommended
   table is shipped: helium's phase fails the gate (section 7), and
   `pr.amplitudes("He")` raises with the message of section 6. Verifies V1, V6 to
   V8, V14, V15 and V19, and the refusals of V16 that concern these tables. V9 and
   V12 are verified on a table built inside the tests from helium's measured
   cross-section and the comparison phase, which is not registered and which no call
   returns. Register entries for each source and each generated table. The phase
   sensitivity to the potential is available for argon alone.
3. **Measured partial cross-sections and asymmetry parameters, and table E for neon
   and argon.** The sources of section 5 obtained and curated, with the two measured
   quantities of the vocabulary; table E for Ne and Ar on the intervals the
   measurements cover, with its uncertainty, intervals and gaps, for each whose
   potential passed the gate. A search for a helium phase that passes the gate (a
   tabulated two-electron $^1P$ phase, Q5), and with it helium's table E from 24.587
   to 59 eV; if none is found helium stays a comparison and the phase says so.
   Verifies V9, V10 and V12. A second potential for neon, if one is found (Q5).
   Register entries for each source and table. Settles Q10, Q12 and Q13.
4. **Krypton and xenon.** Their potentials (Q5), the decision on spin–orbit (Q4) and
   xenon's upper limit below the $4d$ coupling (Q7). Refused until then. A
   one-electron table is a poor guide for krypton: Bhardwaj et al. put its measured
   minimum near 85 eV and their length-form minimum at 68 eV [9].
5. **Many-electron validators and measured phases.** The calculations of type C and
   the measured phase differences and delays curated and compared (V11), with the
   two calculated quantities of the vocabulary; the phase uncertainty and the status
   revised; a decision on whether any interval needs a many-electron phase.

### 13. Open questions

Each question is resolved, or carries the phase or the point at which it is settled.

1. **Q1, the boundary condition.** Resolved. The interface returns the outgoing-wave
   amplitude $D_\mathrm{rec}$ and has no keyword for the boundary condition. The
   photoionisation amplitude is $(-1)^{l+1}$ times it and has the same delay; the
   incoming-wave matrix element is the complex conjugate up to that sign (section
   4.3). solprop's proposal takes the same state.
2. **Q2, the global phase and the reference dipole.** Is it agreed that optmat
   supplies the plane-wave amplitude in convention C7 and that the ratio is formed with
   it? For a $p$ shell the amplitude is even in the electron's direction and of a
   different constant phase from a hydrogen-like $1s$ model dipole, which is odd.
   Should `plane_wave` be the hydrogen-like form only, or also the plane-wave
   amplitude of the tabulated orbital, which only the calculation can supply? The
   constant phase matters wherever emission from different species or charge states
   is added coherently. solprop's proposal forms the ratio for return along $+z$
   only and applies it to the whole spectrum; the alternation of sign between
   half-cycles is then its model's. To settle before acceptance.
3. **Q3, the asymmetry parameter as input or as check.** Resolved. The request leaves
   the choice to this OEP. $\beta$ enters the modulus through the identity, with no
   inversion, and does not enter the phase (section 7). A second measurement of
   $\beta$ is a check where one exists (V10) and is not a condition of the status,
   which is `provisional` until phase 5 for the phase's sake.
4. **Q4, spin–orbit.** Section 4.7 defines the LS table as the sum over the two
   levels of the ion, referred to the $^2P_{3/2}$ threshold, and makes the interval
   between the two thresholds a gap. Is that enough for krypton and xenon, whose
   splittings are 0.67 and 1.31 eV, or are their tables resolved by level? To settle
   in phase 4.
5. **Q5, the potentials.** For argon the second potential is Muller's, as printed in
   [10], and arrives in phase 2 under the record `higuet_2011`; whether that record
   becomes one of Muller's own paper [26] once it is in hand, and what then happens
   to the selector, is to be settled when it is. Helium's one potential fails the
   gate on the threshold phase (section 7), and no local potential without exchange
   is expected to pass: which tabulated two-electron $^1P$ phase can serve helium is
   to be settled in phase 3. No second potential for neon is identified, so its
   phase has a threshold floor and a displacement term and no sensitivity; one is
   sought in phase 3. Which potentials serve krypton and xenon? None is in hand. To
   settle in phase 4.
6. **Q6, the measurements.** Which measured partial cross-sections and asymmetry
   parameters exist as tables with uncertainties for each gas, above and below the
   $ns$ threshold, and how are satellites counted? The survey was owed before
   acceptance and is in section 5: cross-sections are tabulated for helium, neon and
   argon; the asymmetry parameter is tabulated at three energies for neon and five
   for argon, and beyond them exists in figures. How satellites are counted, and the
   curation, are phase 3's.
7. **Q7, the upper energy.** How far must each table reach? The least that serves
   the consumer's test is argon through its Cooper minimum, which the survey of Q6
   had to show is covered. It is, by a measurement that exists as a figure, which the
   maintainer has allowed to be digitised and used on stated conditions (section 5);
   that part is settled. Helium's
   measured modulus ends at 59 eV with the data in hand (section 5). The reach to the
   several hundred electronvolts of harmonics from long-wavelength drivers, and
   whether xenon is refused above the onset of the $4d$ coupling or supplied there
   from a many-electron calculation, are settled in phases 4 and 5.
8. **Q8, the phase uncertainty.** Resolved as far as its definition goes: section
   4.10 states it as the largest of a threshold floor, a displacement term and a
   sensitivity, and calls the spread between two potentials a sensitivity. A measured
   photoemission delay or phase difference is a validator, compared with
   $\arg D_\mathrm{rec}$ as it stands (section 4.3). Which of them are curated is
   settled in phase 5.
9. **Q9, ions.** Hydrogen-like ions are exact here. This OEP's interface accepts no
   other ion in any of its phases. Whether OEP 11, the draft proposal on ions,
   extends it is that proposal's question.
10. **Q10, the gaps.** Refusal inside autoionising intervals is the default proposed
    here. Does the consumer need the flagged background of section 6 by default
    instead? To settle in phase 3, when the first table with a gap inside its
    interval exists.
11. **Q11, a calculation of optmat's own in a recommended table.** Is the phase of
    the recommended table admissible from optmat's own unpublished calculation, under
    the conditions of section 7, against the precedent that such calculations are
    validators only? To settle before acceptance.
12. **Q12, the energy axis of the calculated phase.** The phase is taken at the same
    electron energy as the modulus, so its swing sits at the calculated minimum, and
    the displacement from the measured minimum enters the uncertainty. Should the
    axis of the relative part be shifted so that the two minima coincide? To settle
    in phase 3, when the first measured minimum on the axis is in hand.
13. **Q13, a measured modulus with no phase.** Helium's measured modulus exists from
    24.587 to 59 eV and depends on no potential, and a spectrum or a yield of one
    species needs nothing else of the table. Should the module serve it while no
    phase passes the gate, as a table whose `amplitude` is refused and whose modulus
    is given, or under another name? As proposed it does not: the recommended lookup
    raises, and the modulus can be formed by the caller from the curated
    cross-section and the identity of section 4.5. The maintainers' to decide; to
    settle in phase 3 at the latest.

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

The remaining references were **not in hand** when this proposal was drafted. Each
of [16] to [27] is given as the citing paper prints it and is not a curated source
record. The survey of section 5 says which were obtained before acceptance: [17] to
[19], [21] to [23], [25] and [26] are in the group's paper library, [20] and [24]
could not be obtained, and [16] and [27] were not identified. [28] to [35] were found
by the survey; the author lists of [31] to [34] are abbreviated until each paper is
curated from the library's published copy.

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
26. H. G. Muller, *Phys. Rev. A* **60**, 1341 (1999). Reference 34 of [10], the source
    of the argon potential printed there.
27. Heinzmann (2013), named in [13] as the source of the spin polarisation of
    xenon's $5p$ photoelectrons and of the delay drawn from it; its bibliographic
    details are to be taken from the paper.
28. J. M. Bizau and F. J. Wuilleumier, "Redetermination of absolute partial
    photoionization cross sections of He and Ne atoms between 20 and 300 eV photon
    energy," *J. Electron Spectrosc. Relat. Phenom.* **71**, 205 (1995).
    doi:10.1016/0368-2048(94)02268-2. Not a curated source record.
29. E. McGreevy and A. L. Stewart, "Phaseshifts for the $^1P$ continuum of helium,"
    *J. Phys. B: At. Mol. Phys.* **10**, L527 (1977). doi:10.1088/0022-3700/10/14/006.
    Not a curated source record.
30. J. L. Dehmer, W. A. Chupka, J. Berkowitz and W. T. Jivery, "Wavelength dependence
    of the photoelectron angular distributions of the rare gases," *Phys. Rev. A*
    **12**, 1966 (1975). doi:10.1103/physreva.12.1966. Not a curated source record;
    first reading only.
31. R. G. Houlgate et al., "The angular distribution
    of the 3p electrons and the partial cross section of the 3s electrons of argon
    from threshold to 70 eV," *J. Electron Spectrosc. Relat. Phenom.* **9**, 205
    (1976). doi:10.1016/0368-2048(76)81030-4. Not a curated source record; first
    reading only.
32. B. Möbus, B. Magel, K.-H. Schartner, B. Langer, U. Becker et al.,
    "Measurements of absolute Ar 3s photoionization cross sections,"
    *Phys. Rev. A* **47**, 3888 (1993). doi:10.1103/physreva.47.3888. Not a curated
    source record; first reading only.
33. Tulkki et al.,
    "Krypton 4p, 4s, and 3d partial photoionization cross sections below a photon
    energy of 260 eV," *Phys. Rev. A* **45**, 4640 (1992).
    doi:10.1103/physreva.45.4640. Not a curated source record; not yet read.
34. Becker et al., "Subshell photoionization of Xe between 40 and
    1000 eV," *Phys. Rev. A* **39**, 3902 (1989). doi:10.1103/physreva.39.3902. Not a
    curated source record; not yet read.
35. J. B. West and G. V. Marr, "The absolute photoionization cross sections of
    helium, neon, argon and krypton in the extreme vacuum ultraviolet region of the
    spectrum," *Proc. R. Soc. Lond. A* **349**, 397 (1976).
    doi:10.1098/rspa.1976.0081. Not a curated source record; not yet read.

## Part II — Implementation record

### Phase 1 — Conventions and hydrogen (2026-12-19)

- **Scope:** Phase 1 of section 12, 2026-12-19, implemented by Opus 5.5 (AI) for John
  Travers, on `feature/oep-0012-conventions`.
- **Delivered:**
  - `src/optmat/gas/photorecombination.py`: `RecombinationTable` (the interface of
    section 6), `HydrogenicTable` and `hydrogenic(charge)`, `PartialWaveTable` (a table
    from arrays of electron energy, radial dipoles and short-range phase shifts),
    `Gap`, `plane_wave`/`plane_wave_au`, `amplitudes(gas, source, potential)`,
    `CONVENTIONS`, `ALPHA`.
  - Tests: `tests/test_photorecombination_hydrogen.py` (the quadratures against Coulomb
    functions and the three-dimensional integrals, with `mpmath`, added to the dev group
    only) and `tests/test_photorecombination.py`; the public-API snapshot.
  - Documentation: the manual page {doc}`../photorecombination`, the section
    *Continuum states, phases and time dependence* of {doc}`../conventions`, and an
    entry with a snippet on {doc}`../propagation`.
- **Deviations from the proposal:**
  - **Added:** `phase(omega, direction)` (the argument, continuous in energy, refused
    in a gap of the phase); `wavevector`; `occupancy` ($g$ of section 4.5);
    `angular_momentum`; the atomic-unit accessors `cross_section_au` and
    `radial_dipole_au` beside `amplitude_au`; the pieces `radial_dipole`,
    `phase_shift` and `coulomb_phase`; `direction` on `plane_wave` as on `amplitude`.
  - **Gaps of the phase.** Section 4.2 refuses the phase where the amplitude passes
    through zero. `gaps` lists them beside the amplitude's gaps, as `Gap` records with
    `quantity="phase"`; `intervals` is split by the amplitude's gaps only, so
    `amplitude` stays available where only the phase is refused.
  - **`amplitudes("H")` and `amplitudes("He+")`** are refused with a pointer to
    `hydrogenic(charge)` rather than served: section 6 names no gas key for them.
  - **Charge 0** is accepted by `PartialWaveTable`, for the no-potential limit of V3.
- **Decisions** (TC-1115):
  - linear interpolation of $R_{l'}$ and $\delta_{l'}$ in electron energy;
  - a gap of the phase where the modulus at a grid energy is at most $10^{-12}$ of its
    largest on the grid, or the phase changes by more than $\pi/2$ between neighbouring
    grid energies; after a gap the phase restarts at its principal value;
  - a photon energy within $10^{-12}$ (relative) of a table's end or of a grid energy is
    taken as that energy, so that a value given back in rad/s is not refused for
    rounding;
  - the hydrogen-like threshold is $Z^2/2$ hartree (infinitely heavy nucleus), with no
    upper limit, and the status `validated` (Q14);
  - Q1 as resolved: no keyword for the boundary condition. Q2 as decided: `plane_wave`
    is the hydrogen-like form of C7 only. Q9: no ion other than hydrogen-like, and
    those only through `hydrogenic`.
- **Register entries:** TC-1115.
- **Verification:** `uv run poe check` (the full gate) on the branch's tree. The rows of
  section 8 owned by this phase:
  - **V2:** the hydrogen $1s$ amplitude assembled from the closed form against a
    three-dimensional integral with the closed-form Coulomb scattering state, both
    directions, to $6\times10^{-14}$ (asserted to $10^{-6}$); the photoionisation
    amplitude and the conjugate form, formed from $\psi^{(-)}$, are $-D_\mathrm{rec}$
    and $-D_\mathrm{rec}^*$.
  - **V3:** `plane_wave` against $+i\hat d$, and the assembly with $Z = 0$ and no
    shift against it.
  - **V4:** the identity for hydrogen and He⁺ ($g = 1$) and a synthetic closed shell
    ($g = 2$), in atomic units and SI, to $10^{-12}$; the parity in `direction`.
  - **V5:** $\sigma$ and $\beta$ against a sum over sublevels and a quadrature over
    directions.
  - **V13:** hydrogen $2p_0$, radial dipoles and phases from quadrature against Coulomb
    functions, against the three-dimensional integral: $3\times10^{-9}$ and
    $1\times10^{-8}$ at $k = 0.5$ and 1 (asserted to $10^{-6}$); the other sign of the
    $d$ wave, the factor 1 in place of 2, or either wave alone misses by more than
    $10^{-2}$.
  - **V16:** every refusal of section 6 that exists in this phase, each with its
    exception and reason.
  - **V17:** the delay of hydrogen is $+d\eta_1/d\varepsilon > 0$; a wave packet built
    with $e^{-i\omega t}$ peaks at it, and with the conjugate amplitude as far before.
  - **V18:** on synthetic tables: $R_0 < 0$ with $R_2$ of either sign; $R_0 = 0$ at a
    grid energy; $R_1 < 0$ for an $s$ shell; an amplitude through zero on and between
    grid energies, refused for the phase and not bridged; the same for the ratio to
    `plane_wave`.
  The closed forms of section 4.8 were checked independently (the radial dipole of
  hydrogen and He⁺ against `mpmath` quadrature with Coulomb functions, $10^{-10}$ in
  the test; 6.30 Mb at hydrogen's threshold): none failed.
- **Sources checked:** no paper was read in this phase; every number checked comes from
  a calculation in the tests.
- **Limitations:** no gas has a table; the solver, the one-electron tables and the
  measured moduli are phases 2 and 3.
- **Open questions:**
  14. **Q14, the status of the hydrogen-like table.** `validated` is given for an
      analytic result checked by independent quadratures, though it is not checked
      against a measurement and ignores the reduced mass, fine structure and
      retardation. Is `validated` right, or should it be `untested`?
  15. **Q15, the thresholds of the gaps of the phase.** $10^{-12}$ of the largest
      modulus for a zero on the grid, and $\pi/2$ for an unresolved step, are chosen
      conservatively for tables of a few hundred points. Do the generated tables of
      phase 2 need other values?
  16. **Q16, the surface snapshot.** `optmat.gas.photorecombination` is added to the
      modules of `tools/public_api.py`, which `optmat.gas.two_photon` is not. Is that
      the intent for new modules?

### Phase 2 — One-electron tables for He, Ne and Ar, and the gate (2026-12-19)

- **Scope:** Phase 2 of section 12, 2026-12-19, implemented by Claude Opus 5.5 (AI) for
  John Travers, on `feature/oep-0012-solver`.
- **Delivered:**
  - The solver, `tools/photorecombination/solver.py` (version 1): Numerov bound
    orbitals and energy-normalised continua matched to Coulomb functions (mpmath, at
    development time only), radial dipoles in the length and velocity forms. The
    builder, `tools/photorecombination/build.py`, with its configuration
    `src/optmat/data/gas/photorecombination.toml`, writes the stored records
    `src/optmat/data/gas/models/photorecombination/{He,Ne,Ar}_tong_2005.json` and
    `Ar_muller_1999.json`. The package does not import either script.
  - Source records `muller_1999` (Eq. (1), with its sign correction) and `higuet_2011`
    (the reproduced potential and the printed energies of V14). In `nist_asd_2026`:
    the ns thresholds of neon and argon, and the Rydberg levels of the gate, 35
    datasets written by `tools/photorecombination/nist_levels.py` from the NIST files
    already held.
  - `optmat.gas.photorecombination` (its own section, *OEP 12, phase 2*):
    `CalculatedTable` (a `PartialWaveTable` with `gate` and `solver` in its identity,
    and `gate_passed`), `ThresholdGate`. `amplitudes(gas, source="calculated",
    potential=...)` serves the four tables. `amplitudes(gas)` still refuses every gas,
    and its message names the calculated tables there are.
  - Tests: `tests/test_photorecombination_solver.py`,
    `tests/test_photorecombination_tables.py` (the full regeneration, every midpoint
    and Seaton's relation are in the fits lane), `tests/test_photorecombination_refusals.py`
    (V16, which needs only the package), `tests/test_photorecombination_levels.py`, and
    updates to `tests/test_photorecombination.py` and `tests/test_nist_asd.py`.
  - Documentation: the section *The calculated tables* of {doc}`../photorecombination`,
    the gallery example *Argon's photorecombination amplitude through the Cooper
    minimum*, {doc}`../wanted` and {doc}`../propagation`; the public-API snapshot.
- **Deviations from the proposal:**
  - **Muller's potential is curated from Muller's paper**, as the source record
    `muller_1999`, and the table is selected by `potential="muller_1999"`. Sections 5,
    6 and 12 name `higuet_2011`, which reproduces the potential; the paper is now in
    the group library, so its own record is the honest provenance. `higuet_2011` is
    curated as well, as the validator of V14, and `potential="higuet_2011"` is refused
    with a pointer to `muller_1999` (TC-1122, TC-1123).
  - **Muller's Eq. (1) is printed without the minus sign** of an attractive potential.
    The formula record carries the correction. Its evidence: Higuet et al.'s Eq. (1);
    Muller's own Eq. (2), a positive core term he calls "a soft repulsive core"; and
    Toma and Muller 2002, whose Eq. (20) prints the same expression unsigned beside a
    Hamiltonian with $+V$ (TC-1122).
  - **The "0.060 eV offset" is not a defect.** Sections 5 and 7 report that the 3p
    eigenvalue in Muller's potential, 15.820 eV, lies 0.060 eV above the measured
    threshold (section 5 was revised before acceptance to say what follows). Muller states that the parameters reproduce the configuration averages
    of the binding energies. The $(2J+1)$-weighted mean of argon's $^2P_{3/2}$ and
    $^2P_{1/2}$ thresholds is 15.8188 eV, within 0.001 eV of the eigenvalue. The
    potential binds the electron at the configuration average, as it was made to. The
    rounding of the printed A (0.05) alone would move the eigenvalue by 0.29 eV, so
    the agreement is not an accident of rounding (TC-1122).
  - **Section 7's matching at two radii.** The continuum is matched in value and
    derivative at one radius, 50 bohr. The convergence check repeats the solution
    matched at 40 bohr with twice the step, and agrees to $10^{-8}$ (TC-1125).
  - **V9, V12 and V19 are not verified in this phase.** Section 12 asks for them on a
    table built inside the tests. A first version of this phase did that, but the
    module has no table E and no modulus uncertainty yet, so those tests checked the
    test file's own class (V19), a phase copied by construction (V9) and the
    expansion of a square root (V12), and no package code. They were removed; the
    three rows belong to phase 3, which builds table E.
  - **Helium's quantum defect is not measured.** Section 7 (and V7's row) calls the
    defects measured. For neon and argon they are; NIST gives every singly excited
    level of helium, 1s35p ¹P₁ included, in square brackets, as a semi-empirical value
    (TC-1124), so for helium "measured" is loose. The gate is run on it unchanged.
  - **Helium's scatter.** Section 7 speaks of 0.05 rad plus a scatter of 0.001 rad
    over $n = 5$ to 20. The gate here uses the single level $n = 35$, with no scatter;
    over $n = 5$ to 20 the scatter is 0.00025 rad, and the distance is unchanged,
    0.1382 rad. The two texts disagree in the scatter only; no verdict depends on it.
  - **Added:** `CalculatedTable.gate_passed`, and the `ThresholdGate` record of each
    wave.
- **Decisions** (each conservative; TC-1125, TC-1126):
  - The grid of electron energy is uniform in $k$, from 0 to 4 by 0.01 atomic units
    (threshold to 217.7 eV): 401 points. Phase 1's thresholds for gaps of the phase
    (Q15) need no change. No table has a gap of the phase: the largest step of the
    phase between grid points is below 0.1 rad.
  - The tables are referred to the measured first ionisation energy, the $^2P_{3/2}$
    threshold for a $p$ shell (section 4.7). The potential's eigenvalue is recorded
    and used only for V6.
  - The gate's levels for neon and argon are those of the highest configuration for
    which NIST lists every level (Ne $10s$, $10d$; Ar $9s$, $7d$), and helium's
    $1s35p\ ^1P_1$. Each level's defect is taken against its own ion core's
    threshold, with the reduced-mass Rydberg constant. $\mu$ is the $(2J+1)$-weighted
    mean, and the scatter is $\pi$ times the weighted standard deviation.
  - The gate is run for every potential and wave, and recorded. No table is
    recommended, so no verdict moves a value.
- **Register entries:** TC-1122 to TC-1131.
- **Verification:** `uv run poe check` (the full gate) and the fits lane on the branch's
  tree. The rows of section 8 owned by this phase:
  - **V1:** hydrogen $R_1$ and $\sigma$ against section 4.8 to $10^{-4}$ (in fact
    $\sim10^{-9}$), and $\delta_1$ below $10^{-4}$ rad, from threshold to 1 keV. Also
    hydrogen $2p$: both radial dipoles against an mpmath quadrature, to $10^{-6}$.
  - **V6:** length against velocity form, with the photon energy from each potential's
    eigenvalue: at most $4.4\times10^{-10}$ of the largest radial dipole (gate
    $10^{-4}$).
  - **V7:** the gate. He $p$ fails, 0.138 rad against 0.050. Ne fails for both waves,
    $s$ 0.121 against 0.076 and $d$ 0.194 against 0.069. Ar in Tong and Lin's potential
    fails for $s$, 0.103 against 0.073, and passes marginally for $d$, 0.276 against
    0.291 (Q18, Q20). Ar in Muller's passes for both, $s$ 0.001 against 0.073 and $d$
    0.007 against 0.291 (the $d$ distance is partly the comparison at zero energy,
    Q21). The robust verdicts: Muller passes, neon fails, helium fails. A fresh-context
    review recomputed every stored gate number from the NIST files; the tests recompute
    them with the builder, which is a regression check, not an independent one.
    The eigenvalues against the binding energies the sources state (reported): He
    24.594 eV against Tong and Lin's 24.599, Ne 21.587 against 21.579, Ar 15.774
    against 15.755, and Ar in Muller's 15.820 against the configuration average
    15.819 eV.
  - **V8:** argon's minimum of $|D|^2$ on the axis in Tong and Lin's potential lies at
    a photon energy of 42.3 eV, against Le et al.'s "near 42 eV", within 1 eV. Reported:
    helium's $\sigma$ in Tong and Lin's potential is 12 % above Samson et al.'s at
    25 eV and 21 % below it at 59 eV. No measured $\beta$ of neon or argon is curated
    to compare with.
  - **V9, V12:** not verified in this phase (deviations above); phase 3.
  - **V14:** in electron energy, the zero of $R_2$ is at 30.66 eV against 30.6 eV, the
    minimum of $\sigma$ at 34.38 eV against 34.4, and the minimum of $|D|^2$ at
    35.83 eV against 35.9. The 3p eigenvalue is 15.819966 eV, and its sensitivity to
    the last printed digit is $\pm0.29$ eV for A, $-1.65$ eV for $+0.05$ in B and
    $\mp0.0036$ eV for C. $R_0 = -0.33$, $-0.23$ and $-0.17$ at 20, 30 and 40 eV, as in
    Part III, and is negative (V18).
  - **V15:** at the grid midpoints, from threshold to $k = 2.2$ (66 eV), the
    interpolated $R_{l'}$, $\delta_{l'}$, modulus and phase agree with the solver to
    $10^{-3}$ relative and $10^{-3}$ rad, in all four tables (fits lane; six midpoints
    in the default lane). The phase shifts and the phase are continuous, with no gap.
  - **V16:** each named potential returns its own table, with `potential`,
    `threshold` and `eigenvalue` recorded. `amplitudes("He")` names the failed gate
    and the comparison call. Argon's calculated table without a potential raises
    `ArgumentError` and lists both potentials. A potential the gas does not have, and
    Kr and Xe, raise `UnavailableModelError`.
  - **V19:** not verified in this phase (deviations above); phase 3.
  - **Seaton's relation** (not a row of section 8; it checks the sign and branch of
    every nonzero threshold phase, which hydrogen's tests cannot): $\delta_{l'}(0)/\pi$
    against the quantum defects of the potential's own bound states at $n = 5$ and 7,
    extrapolated linearly in energy to threshold, within a quarter of the linear
    correction plus $2\times10^{-4}$ (fits lane). For example, Muller's $d$ wave:
    0.2788 at $n = 5$ and 0.2975 at $n = 7$, approaching $\delta_2(0)/\pi = 0.3142$.
  - **Reproducibility:** the fits lane regenerates every table and compares it with
    the stored record to $10^{-9}$.
  - **Regression checks, not independent verification:** the stored gate recomputed
    with the builder's own functions, the stored length–velocity agreement and
    convergence (V6 in the default lane reads the numbers the build wrote), and the
    numbers the manual prints. The independent checks are the solver's hydrogen tests
    (V1), V8, V14, V15 and Seaton's relation.
- **Sources checked (group library):** Muller 1999 (Eq. (1) and its image, the
  parameters, the configuration-average statement); Higuet et al. 2011 (Eq. (1),
  ref. 34, and the energies of pp. 4–5, quotations verified); Zhang et al. 2014,
  Table III (Muller parameters, image checked); Le et al. 2009, p. 23 (the Tong–Lin
  minimum near 42 eV, quotation verified); Toma and Muller 2002, Eqs. (5) and (20)
  (the unsigned potential beside $+V$). McGreevy and Stewart 1977 was not used
  (phase 3).
- **Limitations:** the tables are one-electron calculations, kept for comparison. The
  phase sensitivity to the potential is available for argon alone. Neon's potential
  fails the gate for both waves, and argon's $s$ wave passes only in Muller's
  potential. The verification of this phase was reviewed independently (fresh
  context): the numbers stood; the corrections are those listed above (V9, V12, V19
  removed; helium's levels semi-empirical; Tong and Lin's argon $d$ marginal; Seaton's
  relation added).
- **Open questions:**
  17. **Q17, the selector of Muller's table.** It is `muller_1999`, the paper that
      gives the potential, where Part I names `higuet_2011`. Is that agreed, or should
      `higuet_2011` select it, with the record for Muller kept as its provenance?
  18. **Q18, the scatter in the gate.** "The scatter of the defects over the levels" is
      taken as $\pi$ times the $(2J+1)$-weighted standard deviation over the levels of
      the highest complete configuration. Tong and Lin's argon $d$ wave passes by
      0.015 rad with it; with the standard error in place of the standard deviation
      (tolerance 0.120 rad) it fails. Is the standard deviation the statistic intended?
  19. **Q19, a perturbed level in the $d$-wave gate.** Each level is referred to its
      own core's threshold, which is right: referring all to one threshold gives
      scatters of 1 to 14 rad at $n \geq 5$. Argon's $7d$ levels scatter by 0.24 rad,
      and the $^2P_{3/2}$-core levels alone by 0.275 rad, so one core would not narrow
      the gate. One level dominates the scatter: $7d\ ^2P_{3/2}\,[3/2]_1$, defect 0.125
      against 0.21 to 0.48 for the others, near-degenerate with $9s$ (a perturbation).
      The gate does test the potentials there: the distances are 0.276 and 0.007 rad.
      Should a perturbed level be left out, and by what rule?
  20. **Q20, the configuration the gate uses.** Tong and Lin's argon $d$ wave passes at
      $n = 7$ only: at $n = 3$ to 6 the distances are 0.653, 0.438, 0.341 and 0.355 rad
      against 0.239, 0.266, 0.291 and 0.354, and at $n = 7$ without the $J = 1$ levels
      0.245 against 0.223. Muller's passes in every variant from $n = 5$ (its $s$ wave
      fails at $n = 4$, 0.158 rad), and neon fails at every $n$. Should the gate
      require a pass over a range of $n$, so that Tong and Lin's argon $d$ wave is
      recorded as failing, or stay at the highest complete configuration, with the
      verdict described as marginal (as the manual and TC-1126 now do)?
  21. **Q21, the energy at which the gate compares.** The gate compares the phase
      shift at zero energy with a defect at finite $n$, about 0.3 eV below threshold,
      where the $d$-wave phase still has a slope of 3 to 4.5 rad/hartree, 0.04 to
      0.05 rad over that interval, the size of the base tolerance. Compared like with
      like, the potential's own defect at the gate's $n$ against the levels', the
      distances are: Muller $d$ 0.059 (stored 0.007), Muller $s$ 0.011 (0.001), Tong
      and Lin $d$ 0.239 (0.276), Tong and Lin $s$ 0.116 (0.103), neon $s$ 0.126
      (0.121), neon $d$ 0.192 (0.194). No verdict changes, but Muller's 0.007 rad is
      partly an artefact. Should the gate compare at the same $n$, or extrapolate the
      measured defects to the limit?

### Phase 3, part 1 — Measured cross-sections and helium's recommended table (2026-12-20)

- **Scope:** Phase 3 of section 12, 2026-12-20, implemented by Claude Opus 5.5 (AI) for
  John Travers, on `feature/oep-0012-measured`. Part 1 only. Part 2, argon's
  asymmetry parameter (Dehmer et al.'s Table I and the digitised Fig. 1 of Houlgate
  et al. 1976) and argon's recommended table, waits for the library: both papers are
  in the group library but not yet readable there.
- **Delivered:**
  - Vocabulary (section 5): `partial_photoionization_cross_section` and
    `photoelectron_asymmetry_parameter` in `absorption`; the family `continuum` with
    `scattering_phase_shift`; the abscissa kind `electron_wavenumber` (`bohr-1`),
    documented on the quantities page (TC-1166).
  - Source records and extraction scripts: `mcgreevy_1977` (helium's $1skp\ ^1P$ phase
    shift and three calculations it reproduces; TC-1167), `bizau_1995` (helium's
    $n = 1$ and neon's $2p$ partial cross-sections; TC-1169) and `samson_2002`
    (argon's total cross-section; TC-1170). `tools/extract/_library.py` gains
    `archive_html_table`, for a table the group library holds only as markup.
  - `optmat.gas.photorecombination` (its own section, *OEP 12, phase 3*):
    `MeasuredTable`, table E, with `modulus_uncertainty`, `phase_uncertainty`,
    `calculation` and `gate`; the configuration
    `src/optmat/data/gas/photorecombination_recommended.toml`. `amplitudes("He")`
    returns helium's table, status `provisional`, from 25.13 to 51.25 eV (TC-1168).
    The machinery of a $p$ shell (measured $\beta$ in the modulus, a calculated
    table's phase and its gaps) is built and tested on synthetic inputs.
  - Tests: `tests/test_photorecombination_measured.py`; updates to
    `tests/test_photorecombination.py`, `tests/test_photorecombination_refusals.py`
    and `tests/test_extraction.py`.
  - Documentation: the section *The recommended table of helium* of
    {doc}`../photorecombination`, {doc}`../wanted`, {doc}`../propagation`; the
    public-API snapshot; a changelog fragment.
- **How helium's table is made.** The modulus is `samson_1994`'s cross-section with
  $\beta = 2$, log-log between the samples below the first $2snp$ resonance (60.151 eV,
  `sakamoto_2010`), so the window point is never a node. The phase is
  $\sigma_1 + \pi/2 + \delta_1$, with McGreevy and Stewart's $\delta_1$ (a
  perturbation-variational calculation of $e^- + $He$^+$ in the $^1P$ channel, with
  exchange and correlation) linear in electron energy between its rows, and
  $\arg R_1 = 0$ from the sign of $R_1$ in Tong and Lin's table, positive throughout.
  A shift is defined modulo $\pi$ and $(\delta_1 + \pi, -R_1)$ gives the same
  amplitude, so the pairing needs both phases on one branch: Tong and Lin's shift lies
  0.141 to 0.158 rad above McGreevy and Stewart's at the published rows, far from
  $\pi$; the measured cross-section is positive throughout, so a real $R_1$ cannot
  change sign on the range; and the hydrogen-like $R_1$ is positive. The sign of the
  published shift is fixed by the paper itself: its Eq. (2),
  $\tan\eta_2 = -\pi\langle\Psi_1 Q|H|P\Psi_0\rangle$, is the first-order form in
  which an attractive interaction gives a positive shift, $\Psi_1$ is variational
  (Eq. (4)), $\tan\eta_2$ is printed positive in every row, and the resonance term of
  Eq. (8) rises through the resonance (TC-1167).
  The published table starts at $k = 0.2$ (0.54 eV above threshold). The gate takes
  its phase at threshold as the linear extrapolation in electron energy from the first
  two rows and counts the larger of that extrapolation's and the first row's distance
  from $\pi\mu$: 0.0026 rad against 0.05 rad, passed. That distance is the first
  row's; the stored `threshold_phase` is the extrapolation, whose own distance is
  0.0020 rad (documented on `ThresholdGate.distance`). Read with the opposite sign the
  rows would miss by 0.079 rad, so the gate confirms the paper's sign. The phase uncertainty is the larger of that distance and the largest
  difference from the other calculations McGreevy and Stewart tabulate, 0.016 to
  0.023 rad, a bound from the largest difference and not a standard deviation; the
  modulus uncertainty is half samson_1994's stated relative one, which has no stated
  confidence level and is used as a standard uncertainty. The table's identity lists
  every curated input: samson_1994, sakamoto_2010 (whose first row decides the
  nodes), mcgreevy_1977, tong_2005 and nist_asd_2026. Adding sakamoto_2010 after
  review changed the table's digest; no golden record holds it.
- **Deviations from the proposal:**
  - **Helium's table covers 25.13 to 51.25 eV, not 24.587 to 59 eV** (sections 7 and
    12). The conservative choice was made at both ends. Below the first published row
    the table refuses: carrying the phase to threshold through $\pi\mu$ would put the
    gate's own measurement into the table. Above $k = 1.4$ it refuses: the next row,
    $k = 1.6$ (59.42 eV), lies on the wing of the $2s2p\ ^1P$ resonance, which linear
    interpolation would not follow. Each refusal names its reason (Q22, Q23).
  - **V19 is run on helium's measured cross-section** (a private helper the table's
    modulus is built from), because the table itself ends at 51.25 eV. No modulus-only
    table is served (Q13 stays open).
  - **The `continuum` family and `scattering_phase_shift` arrive in phase 3**, with the
    first published phase, and its abscissa is `electron_wavenumber`, not
    `electron_energy`, because the paper prints $k$ (section 5; TC-1166).
  - **The published phase is curated as `use = "primary"`**, not the `check` that
    section 5 gives a curated calculation, because it is the phase of a recommended
    table (TC-1167).
  - **`calculation` of helium's table is the curated dataset** of the published phase,
    not a calculated table (section 6).
  - **A table held as markup only.** Samson and Stolte's argon table exists in the group
    library only as HTML, with no cell-level marks. A helper reads it and refuses
    unless the script states that every used cell was compared with the image, and
    refuses any table for which the library holds cells, which `archive_table` must
    read; the image comparison was done (TC-1170; Q25).
  - **The uncertainties are not "one sigma" as section 6 labels them.**
    `modulus_uncertainty` uses the measurements' stated uncertainties, and
    samson_1994 states no confidence level; `phase_uncertainty` is a bound from the
    largest of section 4.10's terms. The docstrings and the manual say so; Part I is
    not edited.
  - **`photoelectron_asymmetry_parameter` is added before its first dataset**, which
    waits for the library (TC-1166).
  - **`gaps="background"` is not implemented.** Helium's table has no interior gap; the
    first table with one is argon's, in part 2 (Q10 not yet settled).
- **Section 8:**
  - V7 on the published phase: passed, 0.0026 rad against 0.05 rad, recomputed in the
    test from the curated data; the opposite sign fails.
  - V7, how it is checked: the distance and the sign discrimination are regression
    checks that transcribe the module's rule.
  - V9: the modulus returns $\sigma(1+\beta)$, and the phase is the published one (the
    Coulomb phase recomputed with mpmath), to $10^{-12}$; for a $p$ shell, on
    synthetic inputs, the phase is the calculated table's at the same electron energy.
  - V4: the identity in SI for helium and in atomic units for the synthetic $p$ shell.
  - V10: Bizau and Wuilleumier's $n = 1$ cross-section against samson_1994 at 17
    energies, 24.6 to 58 eV: all within one combined standard uncertainty (largest
    0.64 of it), against the tolerance of two fixed beforehand. Not independent: their
    total rests partly on samson_1994, and 11 of the 17 agree to the printed digits
    (TC-1171). Their 26 eV row, 7.80 Mb, is excluded as a probable misprint; the
    paper's Fig. 11 plots it near 6.8 Mb (TC-1169). A second test compares the table's
    modulus with the one their cross-section gives through the identity of section
    4.5, written out in the test, at their 12 energies from 28 to 50 eV. (The first
    version of that test compared quantities in which the table's modulus cancelled,
    and the cross-section comparison used the module's interpolation; both were
    corrected after review.)
  - V12: the stated modulus uncertainty against a Monte Carlo of 40 000 draws, helium
    and the synthetic $p$ shell, within four standard errors plus the second-order
    term of the square root. Helium's draws take samson_1994's stated uncertainty from
    the dataset (the first version drew from the table's own uncertainty and could
    not fail; corrected after review).
  - V16: below 25.13 eV, above 51.25 eV, at or below threshold, `radial_dipole` and
    `phase_shift`, a phase gap of the calculated table, a gap of the modulus; the
    calculated table still only by name; neon and argon still refused.
  - V19: 58.9 eV against the 58 and 59 eV samples to $10^{-12}$; the same without the
    60.19 eV point; 59.01 to 60.14 eV refused with section 5's reason.
  - Not run: V8 against a measured $\beta$ and V10 on $\beta$, which need part 2; V11
    (phase 5).
  - Which tests are independent and which are regression checks
    (`tests/test_photorecombination_measured.py`). Independent, recomputed in the test
    from the curated datasets without the module's interpolation or arithmetic: the
    V9 phase (Coulomb phase with mpmath), the V9 modulus (log-log interpolation
    written out), V10 (both comparisons), helium's V12, V19 and the refusals.
    Regression checks, which transcribe the module's own rule: the V7 distance, the
    sign discrimination (it calls `_published_gate`), the sign of the radial dipole
    (with the branch check above) and `test_the_uncertainties_follow_section_4_10`.
- **Argon and neon.** Argon's total is its $3p$ partial cross-section from 15.937 to
  26 eV, below the first window (26.614 eV); inside the windows and above the $3s$
  threshold it contains the $3s$ channel, and no $3s$ partial cross-section is curated
  (Möbus et al. 1993 and Houlgate et al. 1976 are not yet readable), so nothing is
  subtracted and nothing above 26 eV qualifies (TC-1172; Q6). Neon's $2p$ partial
  cross-section is a comparison only: its potential fails the gate and no $\beta$ is
  curated (TC-1173).
- **Verified against a primary source:** McGreevy and Stewart's Table 1, Bizau and
  Wuilleumier's Tables 5 and 6 and Samson and Stolte's Table 3, each against its image;
  the internal consistency of every row of McGreevy and Stewart's table; the sign of
  their shift from their Eqs. (2), (4) and (8) and Table 1 (equation images checked);
  their Fig. 11 for Bizau and Wuilleumier's 26 eV point; the quoted accuracy
  statements. Not verified: their asymptotic form, which they leave to Stewart 1977
  (not in hand); the comparison columns as their original papers print them (they are
  McGreevy and Stewart's interpolations).
- **Open questions:**
  22. **Q22, helium below 25.13 eV.** Should the table be taken to threshold, with
      $\pi\mu$ as a node at $\varepsilon = 0$ (the two differ by 0.0026 rad), at the
      cost of putting the gate's measurement into the table, or should it keep
      refusing the first 0.54 eV?
  23. **Q23, helium from 51.25 to 59 eV.** The modulus exists there. With the shape of
      McGreevy and Stewart's resonance fit, Eq. (8), linear interpolation between the
      $k = 1.4$ and $k = 1.6$ rows errs by at most 0.0128 rad over 51.25 to 59 eV (at
      57.6 eV), below the 0.023 rad stated at $k = 1.4$; Eq. (8) is fitted near the
      resonance and misses the $k = 1.4$ row's $\tan\eta$ by 0.005, so the figure is
      an estimate. Should the phase be interpolated to the $k = 1.6$ row with that
      bound added to its uncertainty, continued with Eq. (8), or stay refused until a
      calculation tabulated there is found?
  24. **Q24, Bizau and Wuilleumier's 26 eV row.** Excluded as a probable misprint
      (7.80 Mb, against 6.79 Mb in samson_1994 and the paper's own statement of 1 %
      agreement; the paper's Fig. 11 plots the point near 6.8 Mb). Is exclusion
      without a corrected value the right treatment?
  25. **Q25, tables held as markup only.** Is a reading of the library's HTML, checked
      by eye against the image, acceptable for a curated table, or should such a table
      wait for the library's cell-level reading?
  26. **Q26, the sensitivity of helium's phase.** It is set by Norcross's close
      coupling, which McGreevy and Stewart say is less converged than their own; they
      write that "the exact values are perhaps represented by" Oppenheimer et al.'s,
      which differ from theirs by 0.001 to 0.004 rad and whose first row, -0.038 rad,
      is $\pi\mu$ to its last digit. Should the less converged calculations count in
      the sensitivity, as now (0.016 to 0.023 rad), or only Oppenheimer et al.'s and
      Jacobs's (about 0.003 to 0.008 rad)?

### Phase 3, part 2 — Argon's asymmetry parameter and recommended table (2026-12-20)

- **Scope:** Phase 3 of section 12, part 2, 2026-12-20, implemented by Claude Opus 5.5
  (AI) for John Travers, on `feature/oep-0012-argon-table`. Started when the group
  library showed Dehmer et al. 1975, Houlgate et al. 1976 and Möbus et al. 1993 as
  published.
- **Delivered:**
  - Source records and extraction scripts: `dehmer_1975` (Table I: the valence $\beta$
    of He, Ne, Ar, Kr and Xe, and the argon rows of Niehaus and Ruf and of Carlson and
    Jonas that it reproduces; TC-1180), `houlgate_1976` (argon's $3p$ $\beta$ digitised
    from the scan of Fig. 1; TC-1181) and `mobus_1993` (argon's $3s$ cross-section, PIFS
    and TOF, and its $3s$ $\beta$; TC-1182). `tools/extract/_figure.py` gains `strips`,
    which stacks a page scanned as image strips.
  - `optmat.gas.photorecombination`: `amplitudes("Ar")` returns argon's table E,
    status `provisional`, from 16.70 to 26.00 eV (TC-1183). The builder of a $p$ shell
    (`_calculated_phase_table`) with the measured $\beta$; data rule 8 on every dataset
    a builder reads, with a raster one admitted only by its recorded approval and after
    its cross-check, repeated at every build, and the approval in the table's identity
    (`MeasuredTable.approved_figures`); the displacement term of section 4.10 and the
    consistency term of the calculation's $\beta$. The configuration gains `[Ar]`, its
    `approved_figures` and its `figure_checks`. The refusals of neon,
    krypton and xenon now give the reason that holds (TC-1184).
  - Tests: `tests/test_photorecombination_argon.py`; updates to
    `tests/test_photorecombination.py`, `tests/test_photorecombination_refusals.py`,
    `tests/test_photorecombination_measured.py`.
  - Documentation: the section *The recommended table of argon* of
    {doc}`../photorecombination`, with V8's table; the gallery figure of argon's
    amplitude with the recommended table beside the calculated ones; {doc}`../wanted`,
    {doc}`../propagation`; the front-page counts; a changelog fragment; the catalogue
    index.
- **How argon's table is made.** Measured: the cross-section, samson_2002's total below
  the first window (the $3p$ partial cross-section of both levels; log-log between its
  samples, ending at 26 eV), and $\beta$, houlgate_1976's (linear in photon energy).
  So the modulus, through section 4.5 with $g = 2$, is measured. Calculated: the
  phase, all of it, Muller's at the same electron energy (Q11), which passes the gate
  (0.0012 and 0.0066 rad against 0.073 and 0.29 rad). The range starts at Houlgate et
  al.'s first point, 16.70 eV, the highest of the first sample of each measurement and
  the $^2P_{1/2}$ threshold (15.94 eV).
- **The raster figure.** Houlgate et al. print $\beta$ only in Fig. 1, a scan. The
  maintainer decided (2026-12-20) that it may be digitised and used for argon's table
  on condition that it is cross-checked against the few tabulated points there are and
  looks reasonable. Data rule 8 is kept: the dataset is `digitised = "raster"`, `use =
  "check"`; the table's configuration lists it in `approved_figures` with the decision,
  and the builder refuses a raster input not listed. The reading: axes from the ticks
  (worst 2.2 and 1.6 pixels), each circle at its hole's centroid, each bar to its
  outermost caps; the overlay inspected; Dehmer et al.'s four filled circles in the
  figure within 0.32 eV and 0.022 of their Table I values, carried as a plotting
  uncertainty. The digitising adds 0.023 to $\beta$ in quadrature and 0.35 eV to the
  abscissa (through the slope), beside half-bars of 0.11 to 0.27 (TC-1181).
- **The cross-check, made before use and repeated by the builder at every build**
  (criteria fixed beforehand: every $|z| \le 2$ and the weighted mean offset within two
  standard errors, for each check dataset and for all together). Against Dehmer et al.'s four
  points: $z$ = +0.34, +0.25, +0.27 and +0.26 (differences +0.062, +0.034, +0.046,
  +0.051), weighted mean offset $+0.046 \pm 0.082$. With Niehaus and Ruf's and Carlson
  and Jonas's argon rows, fourteen comparisons: $|z| \le 0.92$, weighted mean offset
  $-0.017 \pm 0.043$. Passed. The fourteen are not independent confirmations: three
  repeat Niehaus and Ruf's braced $0.26 \pm 0.03$, which differs from Dehmer et al.'s
  $0.08 \pm 0.05$ at the same lines by 3.1 standard uncertainties, and Dehmer et al.
  judge Niehaus and Ruf's and Carlson and Jonas's values there "somewhat too high"
  (p. 1971); the digitised $\beta$ is held at its first point's value for the
  comparisons at 16.67 eV, 0.03 eV below it; and Dehmer et al.'s points set the
  figure's plotting uncertainty. Houlgate et al.'s 1974 figure of the same experiment, read
  for this check only, lies 0.07 to 0.14 above from 10 to 25 eV and within 0.86 of the
  1976 uncertainty at each of its 13 points. The one-electron tables' $\beta$, a
  sanity check only, follows neither below 30 eV (V8 below).
- **Phase uncertainty.** At the calculated grid, the largest of four terms (TC-1183):
  the floor, 0.0066 rad (the larger wave's gate distance); the sensitivity to Tong and
  Lin's potential, 0.22 to 0.26 rad (their table fails the gate for the $s$ wave but
  is a second potential); the displacement term; and the consistency of the
  calculation's $\beta$ with the measured one (Q34). The measured minimum on the axis,
  $\sigma(1+\beta)/(\omega k)$ at Houlgate et al.'s points from 40 to 80 eV with
  samson_2002 less mobus_1993's $3s$, lies between the points at 31.99 and 39.91 eV
  above threshold (the two lowest, 34.28 and 36.55 eV, agree within 0.2 %; a parabola
  through the three lowest puts it at 35.46 eV); the calculated minimum is at
  35.83 eV. The displacement from the calculated to the measured minimum, the reading
  of section 4.10's $\Delta\varepsilon_\mathrm{min}$ that puts the moved minimum on the
  measured one, runs from $-3.84$ to $+4.08$ eV. It moves the short-range pieces
  ($R_{l'}$, $\delta_{l'}$); the Coulomb phases, exact, stay at the true energy (Q28).
  That "3p" cross-section still holds the satellites and, from 43.39 eV, double
  ionisation: positive on the axis, of unknown size and slope, so the direction of its
  bias on the minimum is not established. The consistency term: keeping $\Delta$ and
  solving for $x$, and keeping $x$ and solving for $\Delta$, each at the root nearer
  the calculation and maximised over $\beta \pm$ its uncertainty (201 values and the
  reality edges), the larger change of $\arg(1 - 2xe^{i\Delta})$; where one
  construction has no real solution in the interval ($\Delta$'s, below 17.2 eV) the
  other gives the term, and where neither has, the table is refused (never met for
  argon). The terms (rad):

  | Photon energy (eV) | Floor | Sensitivity | Displacement | Consistency | Stated |
  |---|---|---|---|---|---|
  | 16.70 | 0.0066 | 0.256 | 0.313 | 1.301 | 1.301 |
  | 18.0 | 0.0066 | 0.237 | 0.260 | 2.080 | 2.080 |
  | 19.7 | 0.0066 | 0.235 | 0.360 | 1.397 | 1.397 |
  | 21.22 | 0.0066 | 0.237 | 0.248 | 1.111 | 1.111 |
  | 23.0 | 0.0066 | 0.235 | 0.159 | 0.912 | 0.912 |
  | 26.0 | 0.0066 | 0.218 | 0.079 | 0.932 | 0.932 |

  The consistency term dominates everywhere; the stated uncertainty is 2.25 rad at its
  largest, near 18.6 eV, and never below 0.91 rad. **The phase is nearly uninformative
  on this range; the table's value is its measured modulus.** Not in the uncertainty,
  and below it at every node (at most 0.52 of it): the calculation's threshold is the
  configuration average, 0.060 eV above the $^2P_{3/2}$ threshold (the short-range
  pieces at the calculation's own electron energy move the phase by 0.008 rad at
  16.70 eV), and the $^2P_{1/2}$ channel's electron is 0.1775 eV slower (its phase,
  Coulomb phase included, differs by 0.67 rad at 16.70 eV, 0.14 at 18.0 and 0.01 at
  26.0). Section 4.10 asks for neither. An earlier version of this report stated a
  displacement term of 0.93 rad at 16.7 eV, 1.69 rad near 19.7 eV and 0.28 rad at
  26 eV "with the Coulomb phase (exact) not displaced": only $\sigma_0$ was held, and
  $\sigma_2 - \sigma_0$ moved with the short-range pieces. That is corrected.
- **Q10, settled as recommended:** refusal stays the default. Argon's table has no
  interior gap (the fine-structure interval and the windows lie outside it), so
  `gaps="background"` is not needed and is not implemented.
- **Q12, settled as recommended:** the phase is taken at the same electron energy, not
  shifted; the measured minimum is in hand only as an interval, and the displacement
  enters the uncertainty.
- **Q13, not decided.** What a modulus-only table of helium would add, for the
  maintainer: (1) the measured modulus from threshold, 24.59 eV, to 59 eV, against
  25.13 to 51.25 eV now, so the first 0.54 eV and 51.25 to 59 eV, where helium's
  published phase stops; (2) a yield or a spectrum of one species, which uses $|D|^2$
  alone, from optmat without the caller forming it from `samson_1994` and the identity;
  (3) the modulus uncertainty, 0.5 to 0.75 %, served with it; (4) a slot for neon, whose
  $2p$ cross-section and three $\beta$ points are curated but whose phase fails the
  gate, though neon's modulus would need $\beta$ between its three points; (5) a
  defined refusal of `amplitude` and `phase` with the reason, rather than of the whole
  table. Against it: a second class or a flag, and the risk that a caller multiplies
  the modulus by a phase of its own.
- **Deviations from the proposal:**
  - **Argon's table ends at 26 eV, below the windows and the $3s$ threshold** (sections
    5 and 12 ask for argon through its minimum). The $3s$ channel is now curated
    (`mobus_1993`), but the satellites, double ionisation and the doubly excited
    resonances (about 30.8 to 37 eV) are not, so the $3p$ partial cross-section cannot
    be formed above 29.24 eV. A tabulated $3p$ main-line cross-section through 30 to
    60 eV, or those channels, would extend it ({doc}`../wanted`).
  - **The table starts at 16.70 eV**, Houlgate et al.'s first point, not at the
    $^2P_{1/2}$ threshold (15.94 eV): Dehmer et al.'s point at the Ne I lines is held
    out for V10.
  - **A raster figure enters a recommended table** by the maintainer's approval, through
    `approved_figures` (data rule 8 kept for every other use).
  - **The error bars' level is not stated** by Houlgate et al.; the half-bar is used as
    a standard uncertainty.
  - **The displacement term uses a bracket, not a measured position**, and displaces
    the short-range pieces only (Q28).
  - **A fourth term of the phase uncertainty**, the consistency of the calculation's
    $\beta$ with the measured one, which section 4.10 names among the bounds on the
    relative phase but leaves out of the terms it states; added as the conservative
    reading (Q34).
  - **The refusal messages of Ne, Kr and Xe changed**; the status_reason strings of the
    calculated tables of Ne and Ar, which say that no measured $\beta$ is curated, are
    left, because they enter phase 2's identities (TC-1184).
- **Section 8:**
  - V7: argon's table carries Muller's gate, passed for both waves.
  - V8 (reported): the calculated tables' $\beta$ at 21.22, 26.86 and 40.81 eV is 1.56,
    1.85, 0.96 (Muller) and 1.67, 1.91, -0.27 (Tong and Lin), against Dehmer et al.'s
    0.89, 1.35, 1.77; at 16.76 eV, 0.90 and 0.99 against 0.08. Their cross-section is
    2.2 and 2.0 times samson_2002's at 17 eV and 0.33 and 0.20 times it at 26 eV. The
    displacement of Muller's minimum from the measured one enters the phase
    uncertainty (above). `test_v8_the_calculated_beta_against_the_measured` checks the
    manual's table.
  - V9: the modulus returns $\sigma(1+\beta)$ of the inputs (log-log and linear
    interpolation and the identity in SI written out in the test) and the phase is the
    stored calculation's, assembled in the test as $\arg(R_0 e^{i\eta_0} - 2R_2
    e^{i\eta_2})$ from the stored pieces with mpmath's Coulomb phases, both directions,
    to $10^{-12}$ modulo $2\pi$.
  - V10: Dehmer et al.'s $\beta$ held out; input houlgate_1976, test dehmer_1975. At
    16.76 and 21.22 eV the modulus it gives differs from the table's by 0.35 and 0.26
    of the two asymmetry parameters' combined uncertainty (criterion: at most one,
    fixed before). Its power is low: it fails only for a $\beta$ difference above
    about 0.17 at 16.76 eV and 0.13 at 21.22 eV; it overlaps the cross-check; and
    Dehmer et al.'s points set the figure's plotting uncertainty, so they are not
    wholly held out.
  - V12: the stated modulus uncertainty against a Monte Carlo of 40 000 draws at
    Houlgate et al.'s three points inside the range, from the datasets' stated
    uncertainties.
  - V16: below 16.70 eV and above 26 eV with their reasons; `radial_dipole`; a raster
    input without approval, in the asymmetry parameter or in any other input; an
    approved figure without its cross-check, or failing it (alone, or only with the
    check datasets together); a failing phase (Tong and Lin's); a minimum at the edge
    of the search; two lowest points apart; a consistency term with no real solution;
    neon, krypton and xenon still refused.
  - V19 for argon: samson_2002's rows inside the windows are never nodes.
  - Not run: V11 (phase 5).
  - Which tests are independent and which are regression checks
    (`tests/test_photorecombination_argon.py`). Independent, the expectation formed in
    the test from the curated datasets and the stored calculation: the range and
    limits; V9 (the modulus, and the phase assembled from the stored pieces); V10;
    V12; the figure's cross-check; the displacement term (the stored short-range
    pieces displaced in the test, a scan at 0.0005 eV) and the consistency term (both
    constructions solved in the test, 2001 values and the edges); the parabolic
    consistency of the measured minimum; the approval in the identity; the refusals.
    Regression checks, transcribing the module's rule or pinning what it carries: the
    floor and the sensitivity, the gate the table carries (`argon.gate ==
    _muller().gate`, which compares the same cached table's gate and cannot fail
    unless the wiring changes), the ends of the measured interval, and V8's printed
    numbers (`test_v8_the_calculated_beta_against_the_measured`, whose second
    assertion, the table's $\beta$ at 21.22 eV against houlgate_1976's, repeats V9).
- **Neon** stays without a table: its $\beta$ is curated at three energies, but its one
  potential fails the gate for both waves.
- **Verified against a primary source:** Dehmer et al.'s Table I (markup only) against
  its image, cell by cell; Möbus et al.'s Tables I to III against their images; Houlgate
  et al.'s Fig. 1 against the scan (overlay), and its calibration against Dehmer et
  al.'s printed points; every quotation in the records with the library's quote check.
  Not verified: Niehaus and Ruf's and Carlson and Jonas's values in their own papers
  (not in the library; Dehmer et al.'s reproduction is curated); the meaning of
  Houlgate et al.'s error bars and the threshold their abscissa counts from (not
  stated); Houlgate et al. 1974 is read for the check only and not curated.
- **Open questions:**
  27. **Q27, a raster figure in a recommended table.** Is `approved_figures` in the
      table's configuration, with the dataset kept `use = "check"`, the form the
      maintainer wants for the approval, or should the dataset record it?
  28. **Q28, the displacement term near threshold. Settled in this phase.** The term
      now moves the short-range pieces only and keeps every Coulomb phase at the true
      energy (section 4.10: the Coulomb phase is exact), with the displacement signed,
      from the calculated to the measured minimum. It is 0.31 rad at 16.70 eV and
      0.36 rad at its largest; the first version, which moved $\sigma_2 - \sigma_0$ too,
      gave 0.93 and 1.69 rad. It no longer dominates (Q34).
  29. **Q29, the interval of the measured minimum.** It is taken between the points on
      either side of the two lowest (from $-3.84$ to $+4.08$ eV). Between the two lowest
      themselves (from $-1.55$ to $+0.72$ eV) the displacement term would be 0.16,
      0.11, 0.07, 0.05, 0.03 and 0.02 rad at 16.70, 18.0, 19.7, 21.22, 23.0 and 26.0 eV,
      against 0.31, 0.26, 0.36, 0.25, 0.16 and 0.08 rad now. Either way the
      consistency term dominates, so the stated uncertainty does not change; the
      conservative interval is kept.
  30. **Q30, Houlgate et al.'s abscissa.** The paper does not say from which threshold
      the photoelectron energy counts; the $^2P_{3/2}$ threshold is assumed and half
      the splitting enters the uncertainty.
  31. **Q31, argon above 26 eV.** Which route should take the table to the minimum: a
      tabulated $3p$ main-line partial cross-section, or the satellites and double
      ionisation curated beside the $3s$ channel, with the windows and the doubly
      excited resonances as gaps (then Q10 returns)?
  32. **Q32, the stale status_reason of the calculated tables of Ne and Ar.** Change it,
      moving phase 2's identities, in a later phase?
  33. **Q33, argon from 15.94 to 16.70 eV.** Should Dehmer et al.'s or Niehaus and Ruf's
      points take the table to the $^2P_{1/2}$ threshold, at the cost of the held-out
      set?
  34. **Q34, the one-electron $\beta$ below 30 eV. Settled in this phase:** yes. The
      calculated $\beta$ lies 2.8 to 5.7 standard uncertainties above the measured one
      across the range; the consistency term is added to the three terms section 4.10
      states, as the conservative reading of its list of bounds on the relative phase,
      and dominates everywhere (0.91 to 2.25 rad). Part I is not changed: whether the
      section should name the term among those it states is for the maintainer.

### Phase 3, part 2, continued — Holland et al.'s printed table as argon's asymmetry parameter (2026-12-22)

- **Scope:** Phase 3 of section 12, part 2, continued, 2026-12-22, implemented by Claude
  Opus 5.5 (AI) for John Travers, on `feature/oep-0012-argon-table`. Started when the
  group library showed Holland et al. 1982 as published. Part I is not changed.
- **Delivered:**
  - Source record and extraction script `holland_1982`: Table 1 complete, $\beta$ of
    the $^2P_{3/2}$ and $^2P_{1/2}$ levels of Ar, Kr and Xe with their uncertainties, at
    the printed photon energies, with the printed wavelengths as a column (TC-1185).
  - `optmat.gas.photorecombination`: `_measured_asymmetry` combines the levels' $\beta$
    (section 4.7) and continues it, where configured, with another dataset above the
    combination's last point; the table ends at the lower of the cross-section's last
    sample and $\beta$'s last point; the measured minimum is located with its own
    dataset (`minimum_asymmetry`). The configuration of `[Ar]` gains
    `asymmetry_levels`, `asymmetry_continued` and `minimum_asymmetry` in place of
    `asymmetry`, and the figure's approval and cross-check are updated (TC-1186).
  - Tests: `tests/test_photorecombination_argon.py` (the combination, one unresolved
    level, the table without the continuation, V10 against two held-out sets, the
    printed table against the other tabulations, the figure's extended cross-check).
  - Documentation: the section *The recommended table of argon* of
    {doc}`../photorecombination`, the gallery figure's text and range,
    {doc}`../wanted`, {doc}`../propagation`, the front-page counts, the pending
    changelog fragment of argon's table (amended, not added: argon's table has not been
    released), the catalogue index.
- **The two levels (section 4.7, TC-1186).** Holland et al. resolve the levels; section
  4.7 asks for their mean weighted by the levels' partial cross-sections at the same
  photon energy. No measured branching ratio is curated, so the weights are the
  statistical weights $2J+1$: $\beta = (2\beta_{3/2} + \beta_{1/2})/3$, at the 15 rows
  where both levels are printed. Its uncertainty is, in quadrature, the levels'
  uncertainties added linearly with those weights (fully correlated: they share the
  normalisation, the polarisation and nearly the same angular correction; the larger
  case) and the largest distance of a level's $\beta$ from the mean, a bound on the
  weights' effect that needs no branching ratio, since every weighted mean lies between
  the levels. The levels differ by at most 0.09, so that term is at most 0.06; the
  combined uncertainty is 0.079 to 0.13.
- **Above 24.80 eV (TC-1186).** Nothing is printed between Holland et al.'s last row and
  the first window. Implemented: Houlgate et al.'s digitised $\beta$ continues the
  table there, through its point at 26.12 eV, because data rule 8 admits a figure where
  nothing is printed and the maintainer's approval covers its use in argon's table. The
  alternative, ending the table at 24.80 eV, gives the same table from 16.53 to 24.80 eV
  and refuses 24.80 to 26 eV; the continuation adds that interval with $\beta$ from
  $1.170 \pm 0.132$ to $1.376 \pm 0.156$, a modulus uncertainty of 3.4 to 3.6 % and a
  phase uncertainty of 1.10 to 0.94 rad. Inside Holland et al.'s rows the figure is a
  check. It is still an input in two places, and `approved_figures` names it for them
  only: $\beta$ from 24.80 to 26 eV, and the measured minimum on the axis (40 to 80 eV),
  which places the displacement term.
- **Range.** 16.53 to 26.00 eV (16.70 to 26.00 eV before): the builder's rule, the
  highest of the measurements' first points and the $^2P_{1/2}$ threshold, now meets
  Holland et al.'s first row with both levels. Their 16.31 eV row has the $^2P_{3/2}$
  level only and is not used.
- **Before and after** (photon energy in eV; before is the digitised $\beta$; the phase
  terms in rad, the floor 0.0066 rad throughout; the terms are evaluated at these
  energies):

  | eV | $\beta$ before | $\beta$ after | Modulus before | after | Sensitivity | Displacement | Consistency before | after | Phase before | after |
  |---|---|---|---|---|---|---|---|---|---|---|
  | 16.53 | refused | 0.017 ± 0.119 | refused | 6.06 % | 0.261 | 0.331 | refused | 1.237 | refused | 1.237 |
  | 16.71 | 0.134 ± 0.174 | 0.071 ± 0.103 | 7.81 % | 5.03 % | 0.255 | 0.312 | 1.304 | 1.304 | 1.304 | 1.304 |
  | 18.0 | 0.337 ± 0.158 | 0.383 ± 0.088 | 6.09 % | 3.51 % | 0.237 | 0.260 | 2.081 | 2.081 | 2.081 | 2.081 |
  | 19.7 | 0.664 ± 0.132 | 0.658 ± 0.085 | 4.23 % | 2.97 % | 0.235 | 0.360 | 1.397 | 1.315 | 1.397 | 1.315 |
  | 21.22 | 0.924 ± 0.123 | 0.842 ± 0.090 | 3.54 % | 2.87 % | 0.237 | 0.248 | 1.111 | 1.180 | 1.111 | 1.180 |
  | 23.0 | 1.211 ± 0.120 | 1.096 ± 0.120 | 3.09 % | 3.23 % | 0.235 | 0.159 | 0.911 | 1.045 | 0.911 | 1.045 |
  | 24.8 | 1.318 ± 0.142 | 1.170 ± 0.132 | 3.42 % | 3.38 % | 0.227 | 0.105 | 0.957 | 1.099 | 0.957 | 1.099 |
  | 26.0 | 1.390 ± 0.157 | 1.376 ± 0.156 | 3.62 % | 3.62 % | 0.218 | 0.079 | 0.932 | 0.944 | 0.932 | 0.944 |

  The floor, the sensitivity and the displacement do not change. **The consistency
  term does change**, by $-0.08$ to $+0.14$ rad, although the printed $\beta$ confirms
  the figure's (below): the term depends on $\beta$'s value and on its uncertainty,
  which is smaller now, and the calculation's $\beta$ now lies 2.9 to 9.8 standard
  uncertainties above the measured one (2.8 to 5.7 before). At 16.71 and 18.0 eV it is
  unchanged: there it is the change at a reality edge of one construction ($\beta =
  -0.03$ and $0.34$) that lies inside $\beta \pm u$ both before and after. No $\Delta$
  reaches the measured $\beta$ below 17.6 eV (17.2 eV before), where the term steps from
  0.92 to 1.97 rad. It still dominates everywhere; the stated phase uncertainty runs from
  1.24 rad at 16.53 eV to 0.94 rad at 26 eV, 2.13 rad at its largest near 18.2 eV, and
  never falls below 0.91 rad. The phase stays nearly uninformative; the modulus is
  better known, 2.9 to 3.6 % from 20 to 26 eV and 5 to 6 % below 17 eV.
- **The cross-checks (TC-1187)**, $z$ the printed $\beta$ less the other over both
  uncertainties: against Dehmer et al.'s, +0.04 (16.76 eV) and $-0.43$ (21.22 eV); by
  level against Niehaus and Ruf's, $-1.64$, $-1.49$, $-1.27$ ($^2P_{1/2}$ at 16.67,
  16.85, 21.22 eV) and $-1.74$, **$-2.36$**, $-1.11$ ($^2P_{3/2}$); against Carlson and
  Jonas's, $-0.75$, $-0.35$ ($^2P_{1/2}$ at 16.67, 21.22 eV) and $-1.35$, +0.09
  ($^2P_{3/2}$ at 16.85, 21.22 eV); against the digitised figure, $-0.31$, +0.20,
  $-0.21$, $-0.68$ (16.70, 17.80, 20.07, 22.95 eV). The one $|z|$ above 2 is Niehaus and
  Ruf's $^2P_{3/2}$ value at 16.85 eV, $0.31 \pm 0.03$ against $0.109 \pm 0.080$; Dehmer
  et al. judge those values too high. The figure's own cross-check, which the builder
  repeats, now includes Holland et al.'s levels: 45 comparisons, the largest $|z|$ 1.47
  (at 16.31 eV, below the figure's first point), weighted mean offset $+0.031 \pm
  0.026$; passed.
- **V10** with Holland et al.'s $\beta$ in the table: Dehmer et al.'s held-out $\beta$
  moves the modulus by 0.04 and 0.49 of the combined uncertainty (16.76, 21.22 eV), the
  figure's by 0.33, 0.21, 0.22 and 0.70 (16.70, 17.80, 20.07, 22.95 eV); criterion at
  most one. Neither set is wholly independent of the table's $\beta$: Holland et al.
  normalised their relative $\beta$ to line-source values of argon's $\beta$ averaged
  over the levels (they do not name them; Dehmer et al., whose first author is theirs,
  are among the line-source data they plot), and Dehmer et al.'s points set the
  figure's plotting uncertainty.
- **Identities.** Argon's recommended table's digest moves ($\beta$, range, sources,
  the approval's text); no golden record holds it. The calculated tables, helium's
  recommended table and the public surface do not change; `public_api.json` and the
  golden records were not regenerated. The catalogue index gains `holland_1982`.
- **Deviations from the proposal:**
  - **The levels' weights are statistical, not the measured partial cross-sections**
    that section 4.7 names: no branching ratio is curated; the bound on the weights is
    in the uncertainty.
  - **A raster figure still enters $\beta$ from 24.80 to 26 eV** by the maintainer's
    approval, where nothing is printed (Q36).
  - **Holland et al.'s uncertainties are used as standard uncertainties**; their level
    is not stated.
- **Verified against the primary source:** Holland et al.'s Table 1, every cell, against
  its image; the printed energies against the printed wavelengths; Eq. (1) on its image;
  the thresholds and every quotation in the record with the library's quote check. Not
  verified: the line-source values to which Holland et al. normalised (not named);
  Niehaus and Ruf's and Carlson and Jonas's values in their own papers (as before);
  Watson and Stewart's near-threshold points (not in the library).
- **Open questions:**
  35. **Q35, the $^2P_{1/2}$ channel near threshold.** The table's phase is the
      $^2P_{3/2}$ channel's; the $^2P_{1/2}$ channel carries a third of the modulus
      squared and its electron is 0.1775 eV slower, so its phase differs by 0.99 rad at
      16.53 eV (0.80 of the stated phase uncertainty), 0.67 rad at 16.70 eV, 0.14 rad at
      18 eV and 0.01 rad at 26 eV, not in the uncertainty (section 4.10 does not ask for
      it). Should the table start where that difference falls below some fraction of the
      stated uncertainty, or should the difference enter the uncertainty below about
      18 eV? Q33 (15.94 to 16.53 eV) is now the narrower interval below Holland et al.'s
      first row with both levels.
  36. **Q36, the figure from 24.80 to 26 eV.** Continue with the approved figure (as
      implemented), or end the table where the printed $\beta$ ends (numbers above)?
  37. **Q37, a normalised table as primary.** Holland et al.'s argon $\beta$ is
      normalised to line-source values, so V10 against Dehmer et al. tests that
      normalisation; is the digitised figure, an independent experiment, the better
      held-out set, with Dehmer et al.'s kept as a cross-check?
- **Handoff:** krypton's and xenon's $\beta$ are curated by level from near threshold to
  24.80 eV (`holland_1982`), beside Dehmer et al.'s four points per level; phase 4 can
  combine them with `asymmetry_levels`, but needs a calculated phase for each gas and,
  for krypton, attention to the $4s4p^6\,5p$ resonances near 24.9 eV and to the
  discrepancy Holland et al. report with Dehmer et al. at the Ne I lines.

### Phase 3, neon's measured inputs (2026-12-22)

- **Scope:** Phase 3 of section 12, 2026-12-22, implemented by Claude Opus 5.5 (AI) for
  John Travers, on `data/oep-0012-neon-wuilleumier`. Data only: a printed table of
  neon's $2p$ channel curated, with no model, no recommended table and no change to
  the module.
- **Delivered:**
  - The source record `wuilleumier_1979` (F. Wuilleumier and M. O. Krause, J. Electron
    Spectrosc. Relat. Phenom. 15, 15 (1979), doi:10.1016/0368-2048(79)87004-8), its
    extraction script `tools/extract/wuilleumier_1979.py` and four datasets from its
    Table 1, 30 to 300 eV, 66 rows each: the averaged total photoabsorption, the $2p$
    partial cross-section with its printed partition errors, $d\sigma/d\Omega$ at
    90° for unpolarised radiation, and $\beta$ (TC-1176). All are `use = "check"`.
  - The quantity `differential_photoionization_cross_section` (TC-1177).
  - `tests/test_wuilleumier_1979.py`: the table's own check on every row, the
    300 eV reading, the partition, and the comparisons of TC-1178.
  - {doc}`../wanted` (what neon still lacks), a changelog fragment, the catalogue
    index and the front-page counts.
- **What the table is.** Every column is an evaluated smooth curve on a regular grid.
  The total is the average of four tabulations, and the $2p$ cross-section its
  partition with fitted ratios. $\beta$ is taken "from refs 2,5,8,15" and used to
  calculate $d\sigma/d\Omega$ (p. 17), so $d\sigma/d\Omega$ is not independent of
  the other two. The stated uncertainty of the cross-sections is 4 to 8 % in total,
  the parenthesised errors being those of the partition alone. None is stated for
  $\beta$ (TC-1176).
- **Verification:**
  - Every cell (330, and 13 partition errors) compared with the page image at its
    native 300 dpi. One misreading by the library: $\sigma_{2p}$ at 300 eV is printed
    "0 21" and read "0 27". The script corrects it; it is not an erratum.
  - The table's check, $d\sigma/d\Omega(90°) = (\sigma_{2p}/4\pi)(1 + \beta/4)$: the
    form of section 4.4 averaged over the polarisations perpendicular to the beam (a
    test confirms the factor). The paper implies it and does not print it. Every row
    passes within the largest error its printed digits allow, using at most 0.68 of
    it (48 eV). The library's 300 eV reading would miss by 5.6 times.
  - Against `bizau_1995` (64 energies, 30 to 280 eV): above it at 62, by 5.3 % on
    average and 12.7 % at most, within 1.10 combined standard uncertainties; the
    tolerance of two was fixed beforehand. The two are not independent.
  - Against `chan_1992_neon` (53 energies, 30 to 250 eV): the total lies above by
    7.9 % on average and 16.0 % at most (110 eV). Reported only, as Chan et al. state no
    uncertainty (TC-1178).
  - Not compared: `samson_2002`'s neon total (its Table 2 is not curated), and any
    measured neon $\beta$, of which none is curated on `main`.
  - Run: the focused tests of this change, `-n 0`, and the library lane for this
    source and `bizau_1995`. Not run: the full gate.
- **The modulus it gives** (computed for this report with `MeasuredTable` on the
  curated datasets; no API added). By the identity of section 4.5 with this table's
  $\sigma_{2p}$ and $\beta$, $|D|$ = 0.267, 0.212, 0.136 and 0.0657 $a_0^{5/2}$ at
  30, 40, 60 and 100 eV. The relative uncertainty is 4.0 % from $\sigma$ alone (8 %),
  or 4.1 to 4.4 % if $\beta$ is taken to 0.05. With `bizau_1995`'s $\sigma_{2p}$ in
  place: 0.267, 0.208, 0.134 and 0.0647 $a_0^{5/2}$, 2.0 to 3.3 % with the same
  assumption. Tong and Lin's calculated table gives 0.83 to 1.05 times these
  (TC-1179).
- **Limitations:** the table starts at 30 eV, 8.4 eV above neon's $^2P_{3/2}$
  threshold. Its smooth rows pass over the $2s \to np$ resonances at 44.98 to
  48.83 eV. Its $\beta$ is a compiled curve of unstated provenance and uncertainty.
  No recommended table of neon is built: its calculated phase fails the gate for both
  waves (TC-1126), and Q13 is undecided.
- **Open questions** (Q27 to Q37 are those of argon's recommended table,
  [#83](https://github.com/LupoLab/optmat/pull/83)):
  38. **Q38, the provenance of neon's $\beta$.** The table's $\beta$ comes from refs.
      2, 5 and 8 (measurements) and ref. 15 (Amusia et al. 1972, not in hand, its
      nature not stated), combined in a way the paper does not describe. May it be
      the measured $\beta$ of neon's modulus from 30 eV, and with what uncertainty? Or
      should the measurements behind it (Codling et al. 1976 and Wuilleumier and
      Krause 1974, in the group's library, and Dehmer et al. 1975) be curated in its
      place?
  39. **Q39, Q13 for neon.** Neon's modulus now exists from measurement from 30 eV,
      with 4 % from the cross-section and no stated uncertainty for $\beta$; its phase
      fails the gate. Does that change the answer to Q13?
- **Handoff:** neon's $\beta$ is in the catalogue as `wuilleumier_1979/ne_2p_beta`,
  beside `bizau_1995/ne_2p`. A recommended table of neon also needs a phase that passes
  the gate, a decision on Q38, and either a measured $\beta$ below 30 eV or a lower
  limit of 30 eV.

### Phase 3, part 3 — Q13 decided: the modulus-only table (2026-12-22)

- **Scope:** Q13, decided by the maintainer on 2026-12-22, implemented by Claude Opus
  5.5 (AI) for John Travers, on `feature/oep-0012-argon-table`. Code, configuration,
  tests and documentation; no new data. Part I is not changed; its deviations are
  listed below. Q36 was decided the same day and is recorded here too.
- **Delivered:**
  - `optmat.gas.photorecombination.modulus(gas)` and the class `ModulusTable`: the
    measured modulus on the axis alone, for helium (threshold to 59.00 eV) and argon
    (16.53 to 26.00 eV), status `provisional` (TC-1189, TC-1190). It serves `modulus`,
    `modulus_au`, `modulus_uncertainty`, `cross_section`, `cross_section_au`,
    `asymmetry_parameter`, `wavevector`, `subshell`, `electrons`, `threshold`,
    `intervals`, `gaps`, `limits`, `approved_figures` and `identity`. It has no
    `amplitude`, `amplitude_au`, `phase` or `phase_uncertainty` and is not a
    `RecombinationTable`. Its refusals are those of section 6.
  - One implementation of the measured quantities, in private module functions (the
    cross-section, $\beta$, the modulus and its uncertainty, and the checks on their
    nodes), called by the methods of `MeasuredTable` and `ModulusTable`. Neither class
    gains a base or a field, so no digest moves.
  - `amplitudes("Ar")` refuses (`UnavailableModelError`) with the decision and points
    to `modulus("Ar")` and to `amplitudes("Ar", source="calculated_phase")`, which
    returns argon's table E unchanged, status `comparison` (TC-1188, TC-1191).
  - The decision is held in the configuration
    (`data/gas/photorecombination_recommended.toml`): per gas `amplitude =
    "recommended"` or `"comparison"`, argon's `decision` in words, each gas's
    `modulus_status_reason`, and `[no_modulus]`, the reasons for Ne, Kr and Xe.
  - Tests: `tests/test_photorecombination_modulus.py` (new), and
    `tests/test_photorecombination_argon.py` moved onto the named table and the modulus
    table, each test of the modulus now run on both.
  - Documentation: {doc}`../photorecombination` (a section *The measured modulus
    alone*, with the real factor a consumer applies and a warning against presenting a
    phase of its own as optmat's; argon's section rewritten), {doc}`../propagation`,
    {doc}`../wanted`, the gallery figure and its text, argon's changelog fragment
    amended and a fragment for the lookup. Register TC-1188 to TC-1191; TC-1181,
    TC-1183, TC-1185 and TC-1186 corrected in place where they said that
    `amplitudes("Ar")` returns the table.
- **The decision (TC-1188).** A modulus-only lookup is added for any gas with the
  measurements. `amplitudes("Ar")` refuses, so argon has no recommended complex
  amplitude. Argon's existing table is kept, returned only by name, status
  `comparison`; it is never a default and nothing falls back to it. The reasons
  accepted, recomputed on this branch over 16.53 to 26.00 eV:
  - Muller's calculation fails both tests that measurement can apply there. Its
    $\beta$ lies 0.45 to 0.85 above the measured one, 2.9 to 9.8 standard
    uncertainties. The measured modulus on the axis is 0.47, 0.94 and 1.60 times
    Muller's at 16.54, 21.22 and 25.99 eV, and 0.48, 1.03 and 2.01 times Tong and
    Lin's.
  - Table E's stated phase uncertainty is 0.92 to 2.12 rad, against helium's 0.016
    to 0.023 rad.
  - Section 11 already declines helium's measured modulus with a phase wrong by
    0.14 rad.
  - In fairness: the phase changes by 4.29 rad over the range. The $s$ wave's Coulomb
    phase, which is exact, gives 2.87 rad of that (two thirds). The short-range shift
    $\delta_0$ gives $-0.24$ rad and the relative phase $\arg(1 - 2xe^{i\Delta})$
    $+1.66$ rad, and those two carry the calculation's error.
- **Q36, decided (2026-12-22).** The approved digitised figure (`houlgate_1976`,
  Fig. 1) stays argon's $\beta$ from 24.80 to 26 eV, as implemented. It agrees with
  the printed table where they overlap (TC-1187), and it now enters only a modulus.
  Removing `asymmetry_continued` from the configuration, one line, ends both of
  argon's tables at 24.80 eV.
- **Numbers before and after.**
  - Unchanged, bit for bit:
    - helium's recommended table (digest `eee7bbb2…`, and its amplitude and
      uncertainties at 50 energies);
    - argon's table E, now named (digest `ab97fb5a…`, since status, status reason and
      name are not in the digest);
    - the calculated and hydrogen-like tables.
  - New: helium's modulus at 24.6, 30, 45, 50 and 58.9 eV is 4.061e-26, 6.892e-27,
    2.742e-27, 2.222e-27 and 1.670e-27 m$^{5/2}$. Its relative uncertainty is 0.50 %
    to 48 eV and 0.75 % from 49 eV.
  - New: argon's modulus at 16.54, 18.0, 21.22, 23.0 and 25.99 eV is 2.143e-26,
    1.904e-26, 1.653e-26, 1.565e-26 and 1.385e-26 m$^{5/2}$, with relative
    uncertainties of 6.0, 3.5, 2.9, 3.2 and 3.6 %.
  - Both modulus tables equal the complex tables' moduli to within 4.4e-16 relative,
    on 2001 points each: helium's on 25.13 to 51.25 eV, argon's on its whole range.
- **Deviations from Part I:**
  - Section 6 names neither `modulus` nor `ModulusTable`.
  - Section 7's conditions for a recommended table (a measured modulus, and a phase
    that passes the gate) are met by argon's table E, and it is still not recommended,
    by the maintainer's decision.
  - `amplitudes` gains `source="calculated_phase"`. As for `source="calculated"`, its
    `potential` may be omitted; it must be the table's own, `muller_1999`.
  - The modulus table of an $s$ shell may start at the threshold, which is excluded;
    table E starts where its phase does.
- **No general rule.** No threshold on the phase uncertainty and no gate on $\beta$
  decides which gas gets a complex table: the decision is argon's alone (Q40).
- **Now moot for the default** (they concern only the table kept for comparison):
  - Q35, the $^2P_{1/2}$ channel's phase near threshold;
  - the estimator behind the consistency term (Q34's conservative reading);
  - the displacement term and the location of the measured minimum (Q28, Q29).
- **Remain open:**
  - Q33, argon below 16.53 eV. It now concerns the modulus too.
  - Q37, Holland et al.'s normalisation and the held-out set.
  - Q38, neon's compiled $\beta$.
  - Q22 and Q23 keep only their phase part: helium's modulus is now served from the
    threshold to 59 eV.
  - Q36 is settled, above.
- **Verified:**
  - The section 4.5 identity for helium, written out in SI against `samson_1994`
    interpolated in the test.
  - The modulus tables against the complex tables' moduli and uncertainties.
  - That `modulus("Ar")` builds, with the same numbers, when the calculated table, the
    displacement, the consistency term and both minima are replaced by functions that
    fail.
  - Every refusal and its message: each gas, the named keyword per gas and per
    potential, molecules and ions.
  - That the decision follows the configuration: set argon's `amplitude` to
    `"recommended"` and its table is returned by default.
  - The numbers of the reasons and of the manual, recomputed in tests.
  - The digests of every table before and after.
  - Run: `poe lint`, `fmt`, `types`, `docstrings`, `spell`, `reuse` and
    `changelog-check`; the touched test files one at a time with `-n 0`; the register,
    proposal, count, public-API, tolerance and snippet tests.
  - Not run: the full gate, coverage and the documentation build. Coverage of the new
    branches is believed complete and was not measured.
- **Open questions:**
  40. **Q40, a general criterion.** Should a rule decide when a measured modulus is
      served with a calculated phase as a recommended table? For example, a ceiling on
      the stated phase uncertainty, or a gate on the calculation's $\beta$ against the
      measured one, beside section 7's gate on the threshold phase. Argon's case was
      decided alone. Without a rule, krypton's, xenon's and neon's will be decided one
      by one.
  41. **Q41, the status of the modulus tables.** They contain no calculated quantity,
      and the identity of section 4.5 is exact for the axis. Their uncertainty is that
      of the measurements, with the levels not stated, the level weights statistical
      for argon, and a digitised figure above 24.80 eV. May they rise above
      `provisional`, and on what test (a second measurement, V10, for each)?
  42. **Q42, the name of the comparison keyword.** `source="calculated_phase"` names
      what the table carries. Is it the name the maintainer wants, and should it be
      reserved for other gases' tables kept for comparison?
- **Handoff (Q39).** What each refused gas would need for `modulus(gas)`; none is built
  here:
  - **Neon:** a decision on Q38. If the compiled $\beta$ of `wuilleumier_1979` may be
    used, an entry `[Ne]` with `cross_section = "bizau_1995/ne_2p"` (from threshold) or
    the `wuilleumier_1979` cross-section, `asymmetry_levels` with that $\beta$ (weight
    1, unresolved), `resonance = "sakamoto_2010/resonance_2s_Ne"` (the $2s \to np$
    series), `upper_threshold = "nist_asd_2026/level_Ne+_2P12"` and `amplitude = "comparison"` or a new
    value for a gas without table E. The table would start at 30 eV, unless a measured
    $\beta$ below 30 eV is curated.
  - **Krypton and xenon:** a measured partial cross-section of the $4p$ and $5p$
    subshells from threshold, tabulated, below their first autoionising resonances,
    which must themselves be assessed (krypton's $4s4p^6\,5p$ near 24.9 eV).
    `holland_1982`'s $\beta$ by level would serve with `asymmetry_levels` as argon's
    does.
  - The configuration has no value of `amplitude` for a gas with a modulus table and
    no table E at all. Adding neon, krypton or xenon needs one, or the key made
    optional, with a test.

### Phase 3, neon's asymmetry parameter from Codling et al.'s figure (2026-12-22)

- **Scope:** Phase 3 of section 12, 2026-12-22, implemented by Claude Opus 5.5 (AI) for
  John Travers, on `data/oep-0012-neon-codling`. Data only: neon's measured $\beta$
  curated from a figure, with no model, no table, no configuration and no change to the
  module. Part I is not changed.
- **Q38, settled by the maintainer (2026-12-22):** Fig. 1 of Codling et al. [22] may be
  digitised and used as neon's measured $\beta$ for a modulus table, on the same
  condition as argon's figure: it is cross-checked against the tabulated points there
  are and looks reasonable. Wuilleumier and Krause's compiled curve stays a check and is
  not the measured $\beta$. The approval covers this figure for neon's table only
  (TC-1192).
- **Delivered:**
  - The source record `codling_1976`, its extraction script
    `tools/extract/codling_1976.py`, and the dataset `codling_1976/fig1_2p`: the 15
    open circles with their error bars, $\beta$ of the $2p$ electrons (both levels
    together) at photon energies from 22.41 to 102.90 eV, `digitised = "raster"`,
    `use = "check"` (TC-1192). Fig. 2 (the $2s$ cross-section) is not digitised.
  - `tools/extract/dehmer_1975.py` gains `neon_points`, the kinetic energies and
    $\beta$ that Dehmer et al.'s Table I prints for neon, for the figure's calibration
    check; its data files do not change.
  - `tests/test_codling_1976.py`: the cross-check with its criteria, the abscissa, the
    reality bounds and smoothness, the comparison with Tong and Lin's $\beta$
    (reported), and, in the library lane, the plotting check; the extraction is
    reproduced by `tests/test_extraction.py`.
  - {doc}`../wanted`, the front-page counts, the catalogue index, a changelog fragment,
    register entries TC-1192 and TC-1193 (provisional numbers).
- **How the figure was read** (argon's method, TC-1181): the page's one image at
  300 pixels per inch; the energy axis from its ten ticks below the bottom line, 0 to
  90 eV (the worst 3.7 pixels, 0.28 eV, off the fitted scale: the drawing is
  irregular), $\beta$ from its four ticks (the worst 2.1 pixels, 0.010); each circle at
  its hole's centroid; each bar to its outermost caps, 26 of 30 ends read (the upper
  ends below 3 eV lie in the curves, and one lower end on a filled circle, so the other
  half stands for both). The overlay was inspected: every centre in its hole, every
  cap mark on its cap.
- **The points** (photon energy in eV, $\beta$, uncertainty): 22.405, $-0.560$, 0.179;
  23.386, $-0.435$, 0.151; 24.384, $-0.270$, 0.154; 26.363, 0.036, 0.134; 28.346,
  0.225, 0.111; 32.370, 0.636, 0.206; 36.392, 0.867, 0.223; 40.379, 1.007, 0.160;
  44.697, 0.968, 0.167; 54.832, 1.094, 0.151; 61.771, 1.273, 0.167; 64.696, 1.281,
  0.202; 74.931, 1.052, 0.203; 84.721, 1.215, 0.248; 102.895, 1.324, 0.151.
- **The plotting check.** Dehmer et al.'s three filled circles lie +0.27, $-0.50$ and
  +0.71 eV from the kinetic energies their Table I prints and +0.007, +0.005 and +0.017
  from its $\beta$; Wuilleumier and Krause's 1974 triangle lies +0.13 eV from the
  87.3 eV the text prints. The differences have both signs (the drawing, not an offset).
  The largest, 0.71 eV and 0.017, are the plotting uncertainty. With half the
  fine-structure splitting (0.048 eV) and the digitising (0.29 eV), the abscissa
  carries 0.76 eV, through the local slope; the digitising and plotting of $\beta$ add
  0.020. Each uncertainty is the half-bar (0.079 to 0.247, read as one standard
  uncertainty: the level is not stated) with these in quadrature, 0.111 to 0.248.
- **The abscissa.** The paper does not state the threshold its photoelectron energy
  counts from. The $^2P_{3/2}$ threshold (`ie_Ne_I`) is assumed, as for argon (Q30);
  the text's 87.3 eV for a 108.9 eV photon implies 21.6 eV, either threshold to its
  digits, and the 0.097 eV between them costs 0.048 eV in the abscissa, small beside
  the drawing's 0.7 eV.
- **The cross-check** (argon's criteria, fixed beforehand: every $|z| \le 2$ and the
  weighted mean offset within two standard errors, for each check dataset and for all
  together; TC-1192):
  - against `dehmer_1975/ne_2p` (independent, a line source): $z$ = $-0.26$, +1.11 and
    +0.08 at 26.86, 40.81 and 48.37 eV (differences $-0.037$, +0.193, +0.014), weighted
    mean offset $+0.044 \pm 0.094$. Passed;
  - against `wuilleumier_1979/ne_2p_beta` at its 36 rows from 30 to 100 eV, in units of
    the figure's own uncertainty (the curve states none): $|z| \le 1.07$, weighted mean
    offset $-0.004 \pm 0.034$. Passed. Not independent: Codling et al. is one of its
    sources;
  - all 39 together: $|z| \le 1.11$, $+0.002 \pm 0.032$. Passed;
  - reasonable: every $\beta$ inside $-1$ to 2; each interior point within 0.75 of its
    combined uncertainty from the line through its neighbours;
  - reported only: Tong and Lin's one-electron $\beta$ lies 0.24 to 0.39 above the
    figure below 29 eV (1.8 to 2.4 of its uncertainty) and within 0.32 of it above.
- **What the modulus would be** (section 4.5, $g = 2$, `bizau_1995/ne_2p` log-log
  between its samples and this $\beta$ linear in photon energy with the larger of its
  neighbours' uncertainties; relative uncertainty by section 4.10; for this report only,
  TC-1193):

  | Photon energy (eV) | $\sigma_{2p}$ (Mb) | $\beta$ | $\lvert D\rvert$ ($a_0^{5/2}$) | $\delta\lvert D\rvert/\lvert D\rvert$ |
  |---|---|---|---|---|
  | 22.41 | 6.82 | $-0.560 \pm 0.179$ | 0.269 | 20.4 % |
  | 24.0 | 7.70 | $-0.333 \pm 0.154$ | 0.260 | 11.7 % |
  | 26.86 | 8.37 | $0.083 \pm 0.134$ | 0.270 | 6.4 % |
  | 30.0 | 8.80 | $0.394 \pm 0.206$ | 0.264 | 7.6 % |
  | 40.0 | 8.40 | $0.994 \pm 0.223$ | 0.220 | 5.9 % |
  | 44.70 | 8.03 | $0.968 \pm 0.167$ | 0.191 | 4.6 % |
  | 60.0 | 6.20 | $1.227 \pm 0.167$ | 0.136 | 4.4 % |
  | 80.0 | 4.40 | $1.136 \pm 0.248$ | 0.087 | 6.2 % |
  | 100.0 | 3.20 | $1.307 \pm 0.248$ | 0.064 | 6.2 % |
  | 102.90 | 3.02 | $1.324 \pm 0.248$ | 0.061 | 6.3 % |

  $\beta$'s share dominates everywhere (the cross-section's is 1.7 to 3.5 %); near
  threshold $1 + \beta$ is 0.44. Against the moduli of the neon report (0.267, 0.212,
  0.136 and 0.0657 at 30, 40, 60 and 100 eV): $-1.1$, +3.6, $-0.3$ and $-2.3$ %,
  inside the uncertainties.
- **The range a table could cover:** 22.41 eV (the figure's first point, 0.75 eV above
  the $^2P_{1/2}$ threshold) to 102.90 eV (its last; `bizau_1995` runs to 280 eV). The
  $2s \to np$ resonances, 44.98 to 48.83 eV, are a gap, with the $2s$ threshold
  (48.48 eV) inside it; `bizau_1995`'s rows at 46 and 48 eV lie in it. `bizau_1995`'s
  $2p$ cross-section is partial, so it stays the $2p$ channel above the $2s$ threshold.
  With argon's builder (refusal at a gap, no interior gap; Q10) the table would end at
  44 eV, `bizau_1995`'s last sample below the resonances.
- **Sparseness:** the points are 1 to 18 eV apart; the largest intervals are 84.72 to
  102.90 eV (18.2 eV), 64.70 to 74.93 eV (10.2 eV) and 44.70 to 54.83 eV (10.1 eV,
  across the resonances). Linear interpolation departs from the compiled curve's shape
  by at most 0.017 in $\beta$ (near 50 eV), and by 0.005 in the largest interval, against
  uncertainties of 0.15 to 0.25 there. Below 30 eV, where $\beta$ rises fastest, the
  points are 1 to 4 eV apart and no curve measures the cost.
- **Deviations:** none from Part I. The error bars' level is not stated and is read as
  one standard uncertainty, as for argon; the threshold is assumed (above).
- **Verification run:** the extraction script; the library lane for `codling`,
  `dehmer`, `wuilleumier` and `bizau` (the extractions reproduce the committed files,
  and the plotting check); `tests/test_codling_1976.py`, `tests/test_register.py`,
  `tests/test_proposals.py`, `tests/test_counts.py`, `tests/test_catalogue_index.py`,
  `tests/test_tolerances.py`, each serially; lint, format, types, docstrings, spelling,
  REUSE and the changelog check. Not run: the full gate, coverage and the docs build.
- **Verified against the primary source:** the figure against the page image (the
  overlay); the plotting against Dehmer et al.'s printed points and the 87.3 eV of the
  text; every quotation in the record with the library's quote check. Not verified: the
  meaning of the error bars and the threshold of the abscissa (not stated); the
  triangle's $\beta$, 1.344 as read, against Wuilleumier and Krause's 1974 paper (in
  the library, not curated, not compared).
- **Open questions:**
  50. **Q50, the abscissa's plotting uncertainty.** The drawing places Dehmer et al.'s
      points up to 0.71 eV off their printed energies, which sets the abscissa's
      uncertainty (0.76 eV) and, through the slope, adds up to 0.12 to $\beta$ below
      8 eV. Should a table below 30 eV carry it as is, or should the figure's energies
      be corrected against the printed points (an erratum-like correction from three
      points, both signs)?
  51. **Q51, the first point.** The circle at 0.84 eV above threshold ($\beta =
      -0.56 \pm 0.18$) gives a modulus uncertainty of 20 %, where the authors report
      problems with slow electrons. Should a table start there, or at the second point
      (23.39 eV, 12 %), or where the uncertainty falls below a stated limit?
  52. **Q52, `figure_checks` and a check without uncertainty.** The builder's
      cross-check needs a standard uncertainty on every check dataset;
      `wuilleumier_1979/ne_2p_beta` has none. Should neon's `figure_checks` name
      `dehmer_1975/ne_2p` alone (three points), or should the builder learn to check
      against a curve in the figure's own uncertainty, as this report does?
- **Handoff, for the builder of neon's modulus table:**
  - $\beta$: `codling_1976/fig1_2p`, one unresolved level, so in argon's form
    `asymmetry_levels = {"codling_1976/fig1_2p" = 1}`; the cross-section
    `bizau_1995/ne_2p`; the resonance `sakamoto_2010/resonance_2s_Ne`; the threshold
    `nist_asd_2026/ie_Ne_I`.
  - The range: 22.41 to 102.90 eV with the gap 44.98 to 48.83 eV; with refusal at a
    gap, 22.41 to 44 eV.
  - In argon's configuration form:

    ```toml
    [Ne.approved_figures]
    "codling_1976/fig1_2p" = "the maintainer's decision of 2026-12-22: the figure may be digitised and used as neon's measured beta for a modulus table, on the same condition as argon's figure, that it is cross-checked against the tabulated points there are and looks reasonable; cross-checked against dehmer_1975/ne_2p and wuilleumier_1979/ne_2p_beta before use (TC-1192); wuilleumier_1979's compiled curve stays a check"

    [Ne.figure_checks]
    "codling_1976/fig1_2p" = ["dehmer_1975/ne_2p"]
    ```

    `wuilleumier_1979/ne_2p_beta` is left out of `figure_checks` because it states no
    uncertainty (Q52).
  - Neon has no Cooper minimum in this range, so `minimum_asymmetry` and the
    displacement term have nothing to locate; the phase still fails the gate
    (TC-1126), which a modulus-only table (Q13, Q39) would not need.

### Phase 3, neon's measured modulus (2026-12-22)

- **Scope:** Phase 3 of section 12, 2026-12-22, implemented by Claude Opus 5.5 (AI) for
  John Travers, on `data/oep-0012-neon-codling`. Neon's modulus table, `modulus("Ne")`,
  and the refusal of every complex amplitude of neon. Code, configuration, tests and
  documentation; no new source. Part I is not changed; its deviations are listed below.
- **Decisions by the maintainer (2026-12-22):** Q13 (a gas gets a modulus-only table
  from measured quantities, with no calculated quantity in it); Q38 (Codling et al.'s
  Fig. 1 as neon's measured $\beta$, on argon's condition); neon gets no complex
  amplitude of any kind, its calculated phase failing the gate (TC-1126); and **Q53**,
  raised while this phase was under way: printed points take precedence over the
  digitised figure, as for argon (data rule 8), and V10's shortfall at 40.38 eV (below)
  is accepted with the table `provisional`. **Q39 is answered:** neon has a modulus
  table and no complex amplitude.
- **Delivered:**
  - `optmat.gas.photorecombination`: the builder of a $p$ shell's measured inputs gains
    interior gaps (`[[<gas>.gaps]]`: `lower_ev`, `upper_ev`, `reason`; no sample of the
    cross-section and no point of $\beta$ inside a gap is a node, and every row of the
    `resonance` dataset must lie inside one), a configured lower limit (`start_ev`,
    `start_reason`), printed points that take precedence over a figure
    (`asymmetry_printed`, `printed_within_ev`, `printed_within_reason`), and the
    decision value `amplitude = "none"` (a modulus table and no table E). Table E passes
    its gaps on too (argon has none). `amplitudes("Ne")` and
    `amplitudes("Ne", source="calculated_phase")` refuse with neon's decision and name
    `modulus("Ne")` (TC-1196).
  - The configuration's `[Ne]`; `[no_modulus]` keeps Kr and Xe.
  - Tests: `tests/test_photorecombination_neon.py` (new); updates to
    `tests/test_photorecombination_modulus.py`, `tests/test_photorecombination.py` and
    `tests/test_photorecombination_refusals.py`, whose neon expectations were stale.
  - Documentation: the section *Neon: the measured modulus alone* of
    {doc}`../photorecombination`, its introduction and refusal table;
    {doc}`../propagation`; {doc}`../wanted`; a changelog fragment, and the pending
    fragments of the modulus lookup and of the figure amended. Register TC-1194 to
    TC-1196; TC-1188 and TC-1193 corrected in place where they said neon has no modulus
    table. The gallery is not changed: adding neon to argon's figure could not be
    checked here without the documentation build.
- **How neon's table is made (TC-1194, TC-1195).** The identity of section 4.5 with
  $g = 2$: `bizau_1995/ne_2p` (the $2p$ main line; the record's `satellites =
  "excluded"`, with the $2s$ channel, the $2p^4 nl$ satellites and double ionisation as
  columns of their own, from a partition with photoelectron ratios, so it stays the $2p$
  channel above the $2s$ threshold), log-log between its rows; $\beta$ of both levels
  together (weight 1): Dehmer et al.'s printed points where they exist, Codling et al.'s
  digitised points elsewhere, linear in photon energy, value and uncertainty. A figure
  point within 0.76 eV (the figure's abscissa uncertainty, TC-1192) of a printed point
  gives way to it: 26.86 eV replaces 26.363 eV, 40.81 eV replaces 40.379 eV; Dehmer et
  al.'s 48.37 eV lies in the gap and is not a node. The figure is admitted by its
  recorded approval and its cross-check against `dehmer_1975/ne_2p`
  (`figure_checks`), repeated at every build; the compiled curve states no
  uncertainty and stays a comparison in the tests (Q52). No calculated quantity enters
  it, and building it reads no calculated table.
- **Range and gap (defaults of the orchestrator, for the maintainer):**
  - From 22.405 eV, the figure's first point, as `start_ev` (Q51): the authors report
    experimental problems with low-energy electrons, the upper ends of the first three
    error bars could not be read, and the modulus uncertainty is 20.4 % at the first
    point and 13.5 % at the second (23.39 eV; Q51's 12 % for that point was wrong:
    half the point's 0.151 over $1 + \beta = 0.565$ is 13.4 % before the
    cross-section's share). Starting at the fourth point (26.363 eV) is one line
    and changes nothing above it; there the modulus is 5.537e-27 m$^{5/2}$, 3.9 %.
  - To 102.895 eV, the figure's last point.
  - **The gap, 42.0 to 54.0 eV** (Q54), wider than the $2s \to np$ series that section
    3 names (44.98 to 48.83 eV). It holds that series and the $2s$ threshold; the lowest
    structure that `chan_1992_neon` lists (43.735 eV) and its $2p^{-2}3s3p$ state at
    44.999 eV; and the doubly excited resonances below 53 eV that {doc}`../euv` refuses
    over 42.5 to 54.0 eV (TC-1113). The margins, 1.7 eV below and 1.0 eV above, exceed
    the figure's 0.76 eV and are rounded out to Bizau and Wuilleumier's rows, who warn
    about their values between 44 and 49 eV; their monochromator resolution was 0.5 to
    1.2 % (about 0.2 to 0.5 eV at 45 eV). No node inside the gap (Q55): the figure's
    44.70 eV point lies within its abscissa uncertainty of the 44.999 eV state. Not
    assessed: structure from 53 eV to the Ne$^{2+}$ threshold (62.53 eV).
  - **The interpolation's cost** against the compiled curve's shape is at most 0.084 of
    the stated $\beta$ uncertainty on the table (at 42 eV), below the tenth at which it
    would be added, so it is not. Inside the gap it reaches 0.32; with a gap over the
    $2s \to np$ series alone the served range would have exceeded a tenth (0.110 at
    50 eV, with the figure's points alone). Below 32.37 eV no curve measures it.
- **The modulus** (photon energy in eV; |D| in m$^{5/2}$; relative uncertainty;
  $\beta$):

  | eV | $\lvert D\rvert$ | $\delta\lvert D\rvert/\lvert D\rvert$ | $\beta$ |
  |---|---|---|---|
  | 22.41 | 5.473e-27 | 20.4 % | $-0.56$ |
  | 24.00 | 5.305e-27 | 11.6 % | $-0.33$ |
  | 26.86 | 5.583e-27 | 2.9 % | 0.12 |
  | 30.00 | 5.378e-27 | 5.6 % | 0.39 |
  | 35.00 | 5.004e-27 | 6.3 % | 0.79 |
  | 40.81 | 4.166e-27 | 2.3 % | 0.81 |
  | 54.00 | 3.072e-27 | 4.1 % | 1.08 |
  | 60.00 | 2.762e-27 | 4.0 % | 1.23 |
  | 80.00 | 1.777e-27 | 5.8 % | 1.14 |
  | 102.89 | 1.247e-27 | 4.6 % | 1.32 |

- **Deviations from Part I:**
  - **Neon's gap is 42 to 54 eV**, not the end at the $2s \to np$ resonances (44.98 to 48.83 eV) of section 5's table: the
    structure curated since, and the cost of interpolation, call for it (above).
  - **V10 is not met by its letter at 40.38 eV** (below), accepted by the maintainer.
  - **Neon's $\beta$ combines a printed and a digitised dataset**, the printed taking
    precedence near its points; section 5 names neither for neon.
  - Neon has a modulus table and no recommended table; section 12's phase 3 names neon
    among the recommended tables, which the maintainer's decisions replace.
- **Section 8:**
  - V4 and V9: the identity of section 4.5 written out in SI, with the cross-section's
    log-log and $\beta$'s linear interpolation written out from the datasets, at 11
    energies on both sides of the gap, to $10^{-12}$; the uncertainty of section 4.10
    the same way.
  - **V10:** held out, the two figure points that the printed ones replaced. They move
    the modulus by 0.04 (26.36 eV) and **1.17** (40.38 eV) of the two asymmetry
    parameters' combined uncertainty, against a criterion of one fixed before. **Not
    met at 40.38 eV.** There the figure and Dehmer et al.'s printed point differ by 1.1
    standard uncertainties in $\beta$, which the figure's cross-check (at most two)
    passes. Taken the other way, with the figure as the table and Dehmer et al.'s
    points held out, the ratios were 0.27 (26.86 eV) and 1.21 (40.81 eV). No
    uncertainty is widened; the table is `provisional`. The test asserts each ratio,
    that the one at 40.38 eV exceeds one and that both lie below two.
  - V16: below 22.405 eV and above 102.895 eV with their reasons, the gap with its
    reason for every method, the edges served; `amplitudes("Ne")` and
    `source="calculated_phase"`; a table E for a gas with `amplitude = "none"`; a
    resonance outside the gaps; an unknown decision value; a lower limit below the data.
  - As V19 does for helium, for neon's gap: no sample of the cross-section and no point
    of $\beta$ inside the gap is a node; the gap's edges are rows of `bizau_1995`.
  - Comparisons, reported: the compiled curve in place of the table's $\beta$ moves the
    modulus by $-4.8$ to $+5.4$ %, at most 0.99 of the stated uncertainty; Tong and
    Lin's one-electron modulus is 1.12 to 1.63 times the measured one from 22.41 to
    42 eV and 0.98 to 1.09 times it from 54 to 102.90 eV.
  - Not run: V12 for neon (a Monte Carlo of the uncertainty: the formula is argon's and
    is tested there).
  - Which tests are independent and which are regression checks
    (`tests/test_photorecombination_neon.py`). Independent, formed in the test from the
    datasets: the identity and the uncertainty, the nodes, the range, the gap and its
    margins, V10, the interpolation's cost, the comparisons. Regression checks: that
    the configured gap and replacement distance are the values recorded (the latter
    against the figure's record), and the refusals' wording.
- **Identities.** Helium's recommended table, helium's and argon's modulus tables,
  argon's table E, the calculated tables and the hydrogen-like tables keep their digests
  and their values at 4001 points per interval, bit for bit, compared before and after,
  also after merging the argon branch's restructuring of the shared code. The public
  surface does not change.
- **Verified against the primary source:** Bizau and Wuilleumier's warning about 44 to
  49 eV and their monochromator resolution, with the library's quote check; the rest
  rests on the curated records (TC-1192, TC-1169, TC-1113). Not verified: whether
  Codling et al. avoided the resonances near 44.70 eV (not stated; the point is not
  used).
- **Run:** `poe lint-fix`, `fmt`, `lint`, `types`, `docstrings`, `spell`, `reuse` and
  `changelog-check`; the touched test files one at a time with `-n 0`; the register,
  proposal, count, public-API, tolerance, catalogue and snippet tests; the module's
  doctests; `tools/public_api.py`. Not run: the full gate, coverage and the
  documentation build.
- **Open questions:**
  - **Q39** is answered (above).
  - **Q50, Q51, Q52** are settled by the orchestrator's defaults, pending the
    maintainer: the figure's abscissa is used as curated, its plotting irregularity
    carried as uncertainty (Q50); the table starts at the figure's first point, one
    line of configuration (Q51); `figure_checks` names `dehmer_1975/ne_2p` alone, the
    compiled curve staying a comparison in the tests (Q52).
  53. **Q53, the figure against the printed points.** Raised while this phase was under
      way: with the figure as neon's $\beta$, Dehmer et al.'s printed points held out
      against it miss V10 at 40.81 eV (1.21). Should the printed points take
      precedence where they exist? *Decided by the maintainer (2026-12-22): yes, as
      for argon; the figure's points within its abscissa uncertainty give way, and V10's
      shortfall at the replaced point (1.17) is accepted with the table
      `provisional`.*
  54. **Q54, neon's gap.** 42 to 54 eV (a default), or narrower, or reaching the
      Ne$^{2+}$ threshold (62.53 eV) until spectra above 53 eV are in hand?
  55. **Q55, nodes inside a gap.** No point of $\beta$ inside a gap is a node (a
      default), so the figure's 44.70 eV and Dehmer et al.'s 48.37 eV are unused. Should
      a point inside a gap still serve as a node for the interpolation up to its edge?
  56. **Q56, V10's limit.** Should V10's criterion be two combined uncertainties (as the
      figures' cross-checks are) at OEP 12's next revision? At one, a single held-out
      point is a test at one standard uncertainty.
- **Handoff, for krypton and xenon:** the builder now takes interior gaps, a configured
  lower limit and printed points that take precedence, so a gas whose $\beta$ is
  printed by level (`holland_1982`, to 24.80 eV) and whose resonances lie inside the
  range can be configured without code. Each still needs a measured partial
  cross-section of its valence subshell from threshold, tabulated, and its $ns \to np$
  resonances, whose interval is not curated (section 5), assessed as a gap or an end;
  with `amplitude = "none"` neither needs a phase.

## Part III — History

- 2026-12-18: Drafted.
- 2026-12-18: Tracking issue opened, [#58](https://github.com/LupoLab/optmat/issues/58).
- 2026-12-18: Reviewed by a fresh-context instance of Claude Fable 5.2, the model
  that drafted it, working read-only and with no knowledge of the drafting session.
  It re-derived the conventions and formulas of section 4 and reproduced them
  numerically, and found 2 blocking, 6 major and 9 minor points and 3 notes. Part I
  was revised against them on the same day; the findings and the responses follow
  under the reviewer's numbers. The header fields **Review status** and
  **Reviewers** are unchanged: whether a review by the drafting model counts as the
  AI review that OEP 0 requires is left to the maintainers.
- 2026-12-19: Independent AI review by GPT-6 (Codex), posted as a summary and six
  comments on pull request [#61](https://github.com/LupoLab/optmat/pull/61). It read
  this draft beside the two companion materials proposals and solprop's proposal, and
  made numerical checks of its own: four findings of high severity and two of medium.
  The header now records it: **Review status** `In review`, **Reviewers**
  `GPT-6 (AI)`. On the same day John Travers decided the consequence of the first
  finding: the gate on the threshold phase stays as written, and if the mismatch is
  reproduced helium ships as comparison data only until another phase passes. It was
  reproduced, and Part I was revised against all six findings; the findings and the
  responses are at the end of this part.
- 2026-12-20: Revised in Draft with the survey that Q6 and Q7 required before
  acceptance. Section 5 gains the survey: tabulated partial cross-sections of helium,
  neon and argon; a tabulated two-electron phase of helium's $^1P$ continuum that lies
  inside the gate at threshold; the asymmetry parameter of argon's $3p$ electrons
  tabulated at five energies below the minimum and measured through it in a figure.
  The maintainer decided on the same day that the figure may be digitised and used,
  provided it is checked against the tabulated points. Muller's paper was read: its
  parameters are those printed in [10], and the 0.060 eV between its eigenvalue and
  the measured threshold is the configuration average the potential was built to
  give, not a defect of the printed digits. The abstract, section 5, Q6, Q7 and the
  references are revised accordingly; references [28] to [35] are new.
- 2026-12-20: Reviewed by John Travers (human), who is satisfied with the proposal as
  revised.
- 2026-12-20: Accepted by John Travers in
  [#61](https://github.com/LupoLab/optmat/pull/61). Settled at acceptance: Q2, the
  hydrogen-like `plane_wave` in convention C7; Q6, by the survey; Q7 for argon; Q11,
  as proposed. Q13 is decided in phase 3. Every other question is settled in the
  phase section 12 names for it. The header reads `Accepted`, review status
  `Reviewed`.
- 2026-12-20: Implementation started. Phase 1 (the conventions, the assembly, the
  Coulomb phase, `plane_wave` and the hydrogen-like table, with every gas refused)
  implemented by Opus 5.5 (AI) on `feature/oep-0012-conventions`, reviewed and
  integrated by Fable 5.2 (AI); its report is in Part II. The header reads
  `In progress`.
- 2026-12-20: Phase 2 (the one-electron solver, Muller's potential for argon, the
  $ns$ thresholds and Rydberg levels, the gate on the threshold phase, and the
  calculated tables of helium, neon and argon as comparisons) implemented by Opus 5.5
  (AI) on `feature/oep-0012-solver`, read by a fresh-context reviewer that recomputed
  the gate from the NIST files, and reviewed and integrated by Fable 5.2 (AI), which
  checked argon in Muller's potential with an independent solver; its report is in
  Part II. No gas has a recommended table yet.
- 2026-12-20: Phase 3, part 1 (helium's recommended table, `provisional`, from 25.13 to
  51.25 eV: the measured cross-section for the modulus and McGreevy and Stewart's
  published two-electron phase, which passes the gate on the threshold phase; the
  measured cross-sections of neon's $2p$ shell and of argon curated) implemented by Opus
  5.5 (AI) on `feature/oep-0012-measured`, read by a fresh-context reviewer that
  recomputed the modulus, the phase, the gate and the uncertainties from the datasets
  and found the paper's own equations fix the sign of its phase, and integrated by Fable
  5.2 (AI); its report is in Part II. Argon's table waits for the measured asymmetry
  parameter.
- 2026-12-20: Phase 3, part 2 (argon's recommended table, `provisional`, from 16.70 to
  26.00 eV: the modulus from the measured cross-section and the measured asymmetry
  parameter, the latter digitised from a figure by the maintainer's decision of this
  date and cross-checked against the tabulated points; the phase from the calculation
  in Muller's potential, with an uncertainty of 0.91 to 2.25 rad because that
  calculation's own asymmetry parameter disagrees with the measured one) implemented by
  Opus 5.5 (AI) on `feature/oep-0012-argon-table`. A fresh-context reviewer recomputed
  the modulus, the phase and the cross-check, and found that the phase uncertainty
  displaced an exact Coulomb phase and left out the comparison with the measured
  asymmetry parameter; both were corrected, with a fourth term added to the three of
  section 4.10. Integrated by Fable 5.2 (AI); its report is in Part II. Q13 is not
  decided: it now asks also whether a phase this uncertain should be served.
- 2026-12-22: Neon's measured inputs (Wuilleumier and Krause's 1979 table of the $2p$
  partial cross-section and $\beta$ from 30 to 300 eV, a compilation, curated as a
  check; no model and no recommended table) curated by Opus 5.5 (AI) on
  `data/oep-0012-neon-wuilleumier`. Fable 5.2 (AI) read the 300 eV cell on the page
  image, recomputed the table's own check on every row and the comparison with
  `bizau_1995`, and integrated it; its report is in Part II.
- 2026-12-22: Phase 3, part 2, continued (the printed table of Holland et al. (1982)
  curated for Ar, Kr and Xe and made the measured asymmetry parameter of argon's
  table from 16.53 to 24.80 eV, its two levels combined by their statistical weights;
  the digitised figure kept as a check there and as an input only above 24.80 eV and
  for the measured minimum; the modulus uncertainty falls to 2.9 to 6.0 %, the phase
  uncertainty stays at 0.94 to 2.13 rad) implemented by Opus 5.5 (AI) on
  `feature/oep-0012-argon-table`. Fable 5.2 (AI) compared the curated argon cells with
  the table, recomputed the combined asymmetry parameter and its uncertainty at every
  row, and integrated it; its report is in Part II. Q13 is not decided.
- 2026-12-22: Q13 and Q36 decided by the maintainer. Phase 3, part 3 adds the measured
  modulus alone, `modulus(gas)`, for helium and argon. `amplitudes("Ar")` refuses: argon
  has no recommended complex amplitude, and its table E is kept for comparison as
  `amplitudes("Ar", source="calculated_phase")`. The digitised figure stays argon's
  $\beta$ from 24.80 to 26 eV. Implemented by Opus 5.5 (AI) on
  `feature/oep-0012-argon-table`; its report is in Part II.
- 2026-12-22: Q38 settled by the maintainer: Codling et al.'s Fig. 1 may be digitised
  and used as neon's measured asymmetry parameter for a modulus table, on argon's
  condition. The figure curated (`codling_1976`, 15 points from 22.41 to 102.90 eV,
  digitised from the scan, `use = "check"`) and cross-checked against Dehmer et al.'s
  points and Wuilleumier and Krause's compiled curve, which it passes, by Opus 5.5 (AI)
  on `data/oep-0012-neon-codling`; no table built. Its report is in Part II.
- 2026-12-22: Q53 decided by the maintainer: printed points take precedence over the
  digitised figure. Neon's measured modulus, `modulus("Ne")`, `provisional`, from 22.41
  to 102.90 eV with a gap from 42 to 54 eV, and no complex amplitude of neon (Q39
  answered); V10 not met by its letter at 40.38 eV, accepted. By Opus 5.5 (AI) on
  `data/oep-0012-neon-codling`; its report is in Part II.

### Review of 2026-12-18: findings and responses

**R1 (blocking).** The recommended table obtained its phase through an inversion of
the measured $\beta$ whose branch point lies just beyond the minimum on the axis,
and the uncertainty section said the phase did not depend on $\beta$.
*Accepted.* The branch point and the sizes quoted were recomputed and confirmed. The
recommended table is now the measured modulus with the phase of the calculated
amplitude, with no inversion (sections 4.5 and 7, table E). The inversion is kept as
an alternative considered, with its conditioning (section 11).

**R2 (blocking).** With the data in hand the modulus is fixed only in windows that
end far below argon's Cooper minimum, and the measurements needed above them are not
identified.
*Accepted in part.* The windows were recomputed from the repository's files and are
stated in section 5; their lower ends are the upper fine-structure threshold, not the
ionisation energy the review used. No measured $\beta$ is in hand for any $p$ shell,
so only helium has a recommended table now. Sections 6, 7 and 10 say what each call
returns after each phase. The survey of measurements was not made: it is owed before
acceptance (Q6, Q7).

**R3 (major).** The spread of two local potentials is a sensitivity and not an
uncertainty, measurements that bound the phase were overlooked, and no check of the
phase was gated.
*Accepted.* Section 4.10 splits the phase into the common and the relative part,
states what bounds each, and defines the uncertainty as the largest of a threshold
floor, a displacement term and the sensitivity. V7 is gated. The status is
`provisional` until phase 5. Argon's second potential arrives in phase 2; none is
identified for helium or neon (Q5).

**R4 (major).** The text read as if photoionisation and recombination had opposite
delays; they share the delay, since $\langle\psi^{(-)}_{\mathbf k}|z|\phi\rangle =
(-1)^{l+1} D^{(+)}(k)$.
*Accepted.* The relation was re-derived and is in section 4.3 with the conjugate
form set apart. The keyword for the boundary condition is dropped and Q1 is resolved.
V11 and the validators say which object a published phase is compared with, and V17
tests the sign of the delay.

**R5 (major).** The "third potential" of [10] is Muller's, the second of [8].
*Accepted.* Confirmed in the library copies of [8] and [10]. Sections 2, 4.6, 5 and
7 are corrected, the potential printed in [10] is used for argon from phase 2, and
the reproduction of 46.3, 50.1 and 51.6 eV is V14. Muller's own paper [26] is not in
hand.

**R6 (major).** The phase of the recommended table would be optmat's own unpublished
calculation, which the precedent admits only as a validator.
*Accepted.* Section 7 states the departure, its reasons and its limits; section 5
places the generated tables under `data/gas/` as model data. Whether it is
admissible is the maintainers' to decide (Q11).

**R7 (major).** Tolerances set after the fact, no analytic test of the $p$-shell
assembly, no reproduction of printed values, no test of interpolation, refusals or
the sign of the delay.
*Accepted.* V1 and V6 carry fixed numbers, V6 names its photon energy, and V13 to
V17 are added. Section 8 says that recovering $\beta$ from a table that took it as
input tests nothing.

**R8 (major).** Open questions without a phase; references [16] to [25] unchecked.
*Accepted in part.* Every question is now resolved or carries the point at which it
is settled. The references are still not in hand and were not obtained; [16] still
has no bibliographic details. They remain a condition of acceptance (section 14).

**R9 (minor).** Section 4.6 ran three energies together.
*Accepted.* It now separates four, with the values printed in [10].

**R10 (minor).** Helium has no interval above its resonances free of the $n = 2$
channel.
*Accepted.* Recomputed (65.40 and 79.01 eV); helium's interval is 24.587 to
60.15 eV.

**R11 (minor).** No abscissa for an electron energy; `status` and `use` confused;
every refusal a `DataError`; required parameters missing.
*Accepted.* Sections 5 and 6 use the package's names, add the abscissa kind and name
the exception of each refusal.

**R12 (minor).** The interface was under-specified where the consumer touches it.
*Accepted.* Section 6 gives the units, the atomic-unit forms, the shape of the
arguments, two separate uncertainties, the relation to the scaled continuum of
`optmat.gas.euv`, and the absence of a threshold margin. `amplitudes` never falls
back to the calculated table.

**R13 (minor).** The account of the request was out of date, and the storage against
electron energy was an unstated departure.
*Accepted.* Sections 2 and 7 are corrected. What solprop's text still assumes is for
that proposal to correct.

**R14 (minor).** TC-833 cited for hydrogen as a material; it is TC-825.
*Accepted.*

**R15 (minor).** The quantum defects are not in the curated levels as they stand,
and which levels are averaged was not said.
*Accepted.* Section 5 says which levels and weights; phase 2 curates them.

**R16 (minor).** The time convention that turns the derivative of the phase into a
delay was not stated.
*Accepted.* It is C8.

**R17 (minor).** Six loose passages.
*Accepted.* The spin–orbit average is defined and the interval between the two
thresholds is a gap (section 4.7); the attribution of the detailed-balance formulas
is corrected against the library; the calculated table is no longer a fallback;
`gaps="background"` is defined; OEP 11 is named; the misprinted quotation is
paraphrased.

**R18 (note).** A one-electron table is a poor guide for krypton by [9]'s own
numbers.
*Accepted.* Said in phase 4.

**R19 (note).** The library's copies and their page flags.
*Noted.* No passage relied on is marked unresolved. The flagged pages of [8] and
[13] were read around the passages used at this revision.

**R20 (note).** The search for open issues was not re-run.
*Not done.* The statement of section 3 stands as drafted and was not checked again
at this revision.

### Review of 2026-12-19 by GPT-6 (Codex): findings and responses

The findings keep the reviewer's numbers, with G for this review. Scratch
calculations made for the responses are not part of the repository.

**G1 (high).** In the curated Tong and Lin potential of helium the $p$-wave phase
shift at threshold is $+0.1003$ rad by two independent integrations, and the measured
$1snp\ ^1P$ defects give a distance of 0.138 rad, far beyond the gate of V7. Under
the conditions of section 7 a failing phase precludes even a provisional recommended
table; the proposal should say what `amplitudes("He")` and the consumer do then.
*Accepted; reproduced.* A third calculation gives $+0.1003$ rad from a match to
Coulomb functions between 0.03 and 1.2 eV and $+0.1004$ rad from the potential's own
$np$ levels. The defects were recomputed from the external NIST file of He I levels,
with its limit and the reduced-mass Rydberg constant: $-0.01207$ at $n = 10$ and
$-0.01212$ at $n = 20$, distances of 0.1382 and 0.1384 rad. The potential's defect
lies between the measured singlet and triplet, which is what a local potential
without exchange gives. By the maintainer's decision the gate stands. Helium ships as
a comparison only, `pr.amplitudes("He")` raises and names the comparison, no gas has a
recommended table after phase 2, and a phase that passes is sought in phase 3
(abstract, sections 6, 7, 10, 12 and 13; Q5). Whether the measured modulus is served
alone is the new Q13. The gate has not been computed for neon or argon.

**G2 (high).** V14 compared the printed photon energies with ones formed from the
model eigenvalue. A solution with the printed parameters gives an eigenvalue of
15.819966 eV and photon energies of 46.4790, 50.2195 and 51.6432 eV, of which the
first two miss by more than 0.1 eV, while the paper pairs a 30.6 eV electron with a
46.3 eV photon.
*Accepted; reproduced.* An independent solution gives the same eigenvalue and the
same three energies, unchanged between radial steps of 0.002 and 0.001 bohr and
matching radii of 40 to 45 and 60 to 66 bohr: electron energies of 30.659, 34.400
and 35.823 eV. The pairing of 30.6 and 46.3 eV was confirmed in the library copy of
[10]. The eigenvalue moves by 0.29 eV for half the last printed digit of $A$, so the
printed parameters do not fix it to the 0.06 eV by which it differs from the measured
threshold. V14 now compares electron energies, with tolerances from the rounding of
the printed numbers, and the eigenvalue is reported (sections 4.6, 5, 7 and 8).
Section 8 states that this tolerance was changed after a result was seen, and why.

**G3 (high).** Factoring the signed $R_0$ out of the amplitude loses $\pi$ where
$R_0 < 0$ and leaves the ratio undefined where $R_0 = 0$; the same holds for $R_1$
in helium. Neither $\sigma$ nor $\beta$ detects a common sign.
*Accepted.* The case is real: in Muller's potential with conventions C1 and C2 the
solution made for G2 has $R_0 < 0$ at every energy computed. The phase is now defined
as the argument of the whole complex sum, compared modulo $2\pi$, with the defect
comparison alone modulo $\pi$; a true zero of a calculated amplitude is a gap of the
phase; V18 tests negative and vanishing radial dipoles and the ratio to the plane
wave (sections 4.2, 4.5, 4.10 and 8).

**G4 (high).** V4 specified $32\pi^3\alpha\omega k$ for every table, and phase 1
runs it for hydrogen, where the factor is $16\pi^3\alpha\omega k$; the SI identity
needs the same qualification.
*Accepted.* The identity is written with the occupancy $g = N_{nl}/(2l+1)$ of the
sublevel $m = 0$ that the cross-section counts, in atomic units and in SI. Every
table exposes the amplitude of one electron and a new attribute `electrons`; V4 runs
hydrogen, He$^+$ and helium side by side. The count of electrons of an emitter is
the consumer's (sections 4.5, 4.9, 6, 8 and 10).

**G5 (medium).** Helium's stated support ends at 60.15 eV, but the last smooth sample
is at 59 eV and the next, at 60.19 eV, is the depressed window point.
*Accepted.* Confirmed in the curated dataset (1.56 Mb at 59 eV, 0.55 Mb at
60.19 eV). The measured modulus stops at 59 eV, 59 to 60.15 eV is a gap with its
reason, the window point is not a node, the interpolation rule is stated, and V19
tests a point just below the edge and the refusal above it (sections 5 and 8).

**G6 (medium).** The example of a calculated table selects no potential although
argon has two.
*Accepted.* The selector is the id of the potential's source record, `tong_2005` or
`higuet_2011`; with two potentials and none named the call raises an `ArgumentError`
that lists them; the table records the potential, the measured threshold and the
potential's own eigenvalue, and its identity the result of the gate (sections 6, 7
and 8, V16).
