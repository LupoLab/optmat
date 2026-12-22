# Photorecombination amplitudes

A model of high-harmonic generation that replaces the plane wave of the strong-field
approximation by the atom's own continuum needs one complex number per photon energy:
the dipole amplitude with which an electron returning along the polarisation axis
recombines into the valence orbital ([solprop issue
#1032](https://github.com/LupoLab/solprop/issues/1032)). {mod}`optmat.gas.photorecombination`
fixes the normalisation and the phase conventions of that amplitude, assembles it from
radial dipoles and phase shifts, and supplies the analytic table of a hydrogen-like
ion as the reference.

**Helium has a recommended table**, status `provisional`: from 25.13 to 51.25 eV, the
measured modulus with a published two-electron phase
([below](#the-recommended-table-of-helium)). **The measured modulus alone**, with no
phase, is `modulus(gas)` for helium, from its threshold to 59.00 eV, for neon, from
22.41 to 102.90 eV with a gap from 42 to 54 eV, and for argon, from 16.53 to 26.00 eV
([below](#the-measured-modulus-alone)). For neon and argon that is the answer: neither
has a recommended complex amplitude, by the maintainer's decisions
([below](#argon-the-measured-modulus-and-a-table-kept-for-comparison)), and
`amplitudes("Ne")` and `amplitudes("Ar")` refuse with the reason. `amplitudes(gas)`
refuses krypton and xenon too, with the reason, and refuses molecules and ions. What else exists
is the hydrogen-like atom, exact for hydrogen and for He⁺, the plane-wave amplitude in
the same convention, the machinery that builds a table from radial dipoles and phase
shifts, and the one-electron tables of He, Ne and Ar in curated potentials, which are
kept for comparison and returned only when asked for by potential
([below](#the-calculated-tables)).

```python
import numpy as np

from optmat.constants import HBAR
from optmat.exceptions import UnavailableModelError
from optmat.gas import photorecombination as pr

hydrogen = pr.hydrogenic()  # charge=2 for He+
omega = np.array([1.2, 2.0, 4.0]) * hydrogen.threshold / HBAR  # rad/s
d = hydrogen.amplitude(omega)  # complex, m^(5/2): one electron, return along +z
phase = hydrogen.phase(omega)  # rad, continuous in energy
sigma = hydrogen.cross_section(omega)  # m^2, counting hydrogen.electrons (1)
beta = hydrogen.asymmetry_parameter(omega)  # 2 for an s shell
ratio = d / pr.plane_wave(omega, hydrogen.threshold)  # to the plane wave, convention C7
assert hydrogen.identity.status == "validated" and np.all(beta == 2.0)
assert np.allclose(np.angle(ratio), np.angle(np.exp(1j * (phase - np.pi / 2))))
try:
    pr.amplitudes("Kr")
except UnavailableModelError as refusal:
    reason = str(refusal)  # no calculated table, so no phase that passes the gate
assert "no calculated table" in reason
```

## The conventions

Signs and normalisations are the whole content of such a table, so each is fixed and
numbered as in OEP 12, section 4. The theory is in Hartree atomic units, with the
coordinate $z$ along a linear polarisation, $\varepsilon = \omega - I_p = k^2/2$ the
electron's energy and $Z$ the charge of the residual ion. {doc}`conventions` collects
the rules that concern the whole package.

- **C1, the bound orbital.** $\phi_{nlm} = r^{-1} P_{nl}(r)\, Y_{lm}(\hat{\mathbf r})$
  with $P_{nl}$ real, normalised and positive as $r \to \infty$; Condon–Shortley
  spherical harmonics.
- **C2, the continuum.** $P_{\varepsilon l'}(r)$ is real, positive as $r \to 0$ and
  normalised per unit energy:
  $P_{\varepsilon l'} \to \sqrt{2/\pi k}\,\sin(kr + (Z/k)\ln 2kr - l'\pi/2 +
  \sigma_{l'} + \delta_{l'})$.
- **C3, the phases.** $\sigma_{l'} = \arg\Gamma(l' + 1 - iZ/k)$ is the Coulomb phase
  and $\delta_{l'}$ the short-range phase shift, continuous in energy; the total phase
  is $\eta_{l'} = \sigma_{l'} + \delta_{l'}$. The module takes $\sigma_{l'}$ on the
  branch of $\ln\Gamma$ that is continuous in $k$ and vanishes as $Z/k \to 0$: at
  threshold it diverges as $-(Z/k)[\ln(Z/k) - 1]$, while its differences between waves
  stay finite.
- **C4, the scattering states** are normalised to $\delta^3(\mathbf k - \mathbf k')$:
  $\psi^{(\pm)}_{\mathbf k} = k^{-1/2} \sum_{l'm'} i^{l'} e^{\pm i\eta_{l'}}
  r^{-1} P_{\varepsilon l'}\, Y_{l'm'}(\hat{\mathbf r})\, Y^*_{l'm'}(\hat{\mathbf k})$,
  the plane wave plus outgoing ($+$) or incoming ($-$) spherical waves.
- **C5, the length form.** The radial dipole $R_{l'} = \int P_{nl}\, r\,
  P_{\varepsilon l'}\, dr$ is real and signed.
- **C6, the boundary condition.** The photorecombination amplitude is the outgoing-wave
  one, $D_\mathrm{rec} = \langle\phi_{nl0}|z|\psi^{(+)}_{k\hat{\mathbf z}}\rangle$.
- **C7, the plane wave.** The plane-wave amplitude of a hydrogen-like $1s$ orbital is
  $+i\hat d(k)$ for return along $+z$ (below).
- **C8, the time dependence.** $D_\mathrm{rec}$ multiplies the component
  $e^{-i\omega t}$ of the atom's dipole. A spectrum defined by
  $\tilde f(\omega) = \int f(t)\, e^{+i\omega t}\, dt$ then carries $D_\mathrm{rec}$ at
  positive $\omega$, and the group delay the atom adds to the emission is
  $+\,d\arg D_\mathrm{rec}/d\omega$. With the other sign in the transform the factor
  at positive frequency is $D_\mathrm{rec}^*$.

## The amplitude on the axis

For the sublevel $m = 0$ and the electron along $+z$,

$$
D_\mathrm{rec}(k) = \frac{1}{\sqrt{4\pi(2l+1)\,k}}
\Big[\, l\, i^{\,l-1} e^{i\eta_{l-1}} R_{l-1}
+ (l+1)\, i^{\,l+1} e^{i\eta_{l+1}} R_{l+1} \Big],
$$

which is $i\,e^{i\eta_1} R_1/\sqrt{4\pi k}$ for an $s$ shell and
$(e^{i\eta_0} R_0 - 2 e^{i\eta_2} R_2)/\sqrt{12\pi k}$ for a $p$ shell. For return
along $-z$ (`direction=-1`) it is multiplied by $(-1)^{l+1}$: odd for an $s$ shell,
even for a $p$ shell.

**The phase** (`phase`) is the argument of the whole complex sum, signs of the radial
dipoles included, continuous in energy; a multiple of $2\pi$ is immaterial. It is not
the phase of one wave plus the argument of a ratio of the dipoles, which is wrong by
$\pi$ where $R_{l-1} < 0$ and undefined where $R_{l-1} = 0$. Where the amplitude
vanishes its phase is not defined and jumps by $\pi$ across the zero: that energy is a
gap of the phase, refused by `phase`, and is not bridged by unwrapping. `amplitude`
still returns the amplitude there.

## Photoionisation and the conjugate form

The photoionisation amplitude into the momentum $\mathbf k$ is
$\langle\psi^{(-)}_{\mathbf k}|z|\phi\rangle$, with the continuum state on the left.
Since $\psi^{(-)}_{\mathbf k} = [\psi^{(+)}_{-\mathbf k}]^*$,

$$
\langle\psi^{(-)}_{k\hat{\mathbf z}}|z|\phi\rangle = (-1)^{l+1}\, D_\mathrm{rec}(k):
$$

$-D_\mathrm{rec}$ for an $s$ shell and $+D_\mathrm{rec}$ for a $p$ shell. The two
carry the same scattering phases, so **photoemission and photorecombination share
their delay**, and a published photoionisation phase or photoemission delay is
compared with $\arg D_\mathrm{rec}$ and its derivative as it stands.

Some papers write the dipole with the bound state on the left and the incoming wave on
the right. That is the conjugate form,

$$
\langle\phi|z|\psi^{(-)}_{k\hat{\mathbf z}}\rangle = (-1)^{l+1}\, D_\mathrm{rec}^*,
$$

with the same modulus and the opposite delay. A phase read from a paper is traced to
one form or the other before it is compared. The module returns $D_\mathrm{rec}$ and
offers neither the conjugate nor a keyword for the boundary condition: the conjugate
reverses the delay, which is the one error a consumer has to guard against.

## Cross-section, asymmetry parameter and the count of electrons

Summed over the sublevels and spin of a subshell of $N_{nl}$ electrons and integrated
over the electron's direction,

$$
\sigma_{nl} = \frac{4\pi^2\alpha\,\omega}{3}\, \frac{N_{nl}}{2l+1}
\big[\, l\, R_{l-1}^2 + (l+1)\, R_{l+1}^2 \big],
$$

and the asymmetry parameter of $d\sigma/d\Omega = (\sigma/4\pi)[1 + \beta
P_2(\cos\theta)]$ is Cooper and Zare's expression, 2 for an $s$ shell and
$(2x^2 - 4x\cos\Delta)/(1 + 2x^2)$ for a $p$ shell, with $x = R_2/R_0$ and
$\Delta = \eta_2 - \eta_0$ (OEP 12, section 4.4). `cross_section` and
`asymmetry_parameter` return them; by detailed balance the same $\sigma$ fixes the
recombination cross-section.

`amplitude` is that of **one electron** of the sublevel $m = 0$ in every table.
`electrons` is $N_{nl}$, the number of electrons `cross_section` counts: 1 for a
hydrogen-like ion, 2 for helium, 6 for a $p$ shell. On the axis only the sublevel
$m = 0$ contributes, and with its occupancy $g = N_{nl}/(2l+1)$ (`occupancy`: 1 for a
hydrogen-like ion, 2 for a closed subshell),

$$
|D_\mathrm{rec}|^2 = \frac{\sigma_{nl}\,(1 + \beta_{nl})}{16\pi^3 g\,\alpha\,\omega k} .
$$

In LS coupling this identity holds beyond the central-field model, so a measured
partial cross-section and asymmetry parameter fix the modulus on the axis with no
calculation; they do not fix the phase. The module multiplies no amplitude by a number
of electrons: how many electrons of an emitter radiate together is the count of
whoever multiplies the amplitude by a density.

## Hydrogen, the reference

For a hydrogen-like ion of nuclear charge $Z$ (`hydrogenic(charge=Z)`) the short-range
shift vanishes, $\eta_1 = \arg\Gamma(2 - iZ/k)$, and the radial dipole is positive,
$R_1 = [3\sigma/(4\pi^2\alpha\omega)]^{1/2}$, with

$$
\sigma = \frac{2^9\pi^2\alpha}{3Z^2} \Big(\frac{Z^2}{2\omega}\Big)^4\,
\frac{\exp(-4\nu\,\mathrm{arccot}\,\nu)}{1 - \exp(-2\pi\nu)}, \qquad \nu = Z/k,
$$

6.30 Mb at the threshold of hydrogen. The table is exact for the nonrelativistic atom
with an infinitely heavy nucleus in the dipole approximation, from its threshold
$Z^2/2$ hartree upward with no upper limit; its status is `validated`, and its
threshold is not the measured ionisation energy, which the reduced mass lowers. The
tests check it against independent calculations: the radial dipole integrated against
Coulomb functions, and the amplitude integrated in three dimensions against the
closed-form Coulomb scattering state, both directions and the conjugate relations, to
better than 10⁻¹³; the same for hydrogen's $2p_0$, which tests the relative sign and
phase of the $s$ and $d$ waves and the factor 2, to 10⁻⁸. The delay
$d\arg D_\mathrm{rec}/d\omega = d\eta_1/d\varepsilon$ is positive, and a wave packet
built with the time dependence of C8 peaks at it.

## The plane wave

`plane_wave(omega, ionization_energy)` is the plane-wave amplitude of a hydrogen-like
$1s$ orbital of $I_p = \kappa^2/2$, in the same convention:

$$
\langle 1s|z|\mathbf k\rangle = +\,i\,\hat d(k), \qquad
\hat d(k) = \frac{2^{7/2}\kappa^{5/2}}{\pi}\, \frac{k}{(k^2 + \kappa^2)^3},
$$

for $\mathbf k$ along $+z$, and $-i\hat d$ along $-z$. These signs follow from C4 with
no further choice. Lewenstein et al.'s strong-field dipole
$\langle\mathbf v|\mathbf x|0\rangle$ is printed with $+i$ in the other order: the
strong-field dipole contains only the product $d^*(\mathbf k_r)\, d(\mathbf k_b)$ and
does not see the difference, but a ratio of a tabulated amplitude to a model dipole
does. A ratio formed with `plane_wave` is in one convention; its phase is that of the
amplitude less $\pi/2$ for return along $+z$. For a $p$ shell the amplitude is even in
the direction and the hydrogen-like dipole odd.

## SI and atomic units

The interface is SI ({doc}`conventions`): angular frequency in rad/s, energies in J,
amplitudes in m$^{5/2}$ (states normalised per unit wavevector in rad/m,
$D_\mathrm{SI} = a_0^{5/2} D$), cross-sections in m², energy-normalised radial dipoles
in m J$^{-1/2}$ ($a_0 E_h^{-1/2} R_{l'}$), phases in radians. In SI the identity reads
$|D_\mathrm{SI}|^2 = \hbar\,\sigma(1 + \beta)/(16\pi^3 g\,\alpha\, m_e\,\omega k)$, with
$k$ from `wavevector`. `amplitude_au`, `cross_section_au`, `radial_dipole_au` and
`plane_wave_au` take the photon energy in hartree and return atomic units. Every
function of a frequency takes a scalar or an array and returns the same shape.

## A table from radial dipoles and phase shifts

{class}`~optmat.gas.photorecombination.PartialWaveTable` holds the radial dipole and the
short-range phase shift of each partial wave on a grid of electron energy from
threshold upward, with the threshold it is referred to, and assembles everything above
from them. Each piece is interpolated linearly in electron energy; the photon
frequency forms $\varepsilon = \hbar\omega - I_p$ with the table's threshold. It also
gives the pieces themselves: `radial_dipole`, `phase_shift` and `coulomb_phase`. A
table built by a caller has the status `user` ({doc}`identity`).

```python
from optmat.constants import AU_ANGULAR_FREQUENCY

energies = np.linspace(0.0, 2.0, 81) ** 2 / 2  # hartree, uniform in k
table = pr.PartialWaveTable(
    material="synthetic",
    subshell="3p",
    electrons=6,
    charge=1,
    threshold_au=0.58,
    energies=energies,
    radial_dipoles={0: -0.3 - 0.1 * energies, 2: 0.4 - 0.5 * energies},
    phase_shifts={0: 0.3 + 0.1 * energies, 2: 0.05 + 0.2 * energies},
)
omega = (table.threshold_au + 0.8) * AU_ANGULAR_FREQUENCY  # 0.8 hartree above, rad/s
assert table.identity.status == "user" and table.gaps == ()
assert float(table.asymmetry_parameter(omega)) < 2
```

On the grid the phase is unwrapped from the lowest energy upward. Where the amplitude
vanishes at a grid energy (its modulus at most 10⁻¹² of its largest), or its phase
changes by more than $\pi/2$ between neighbouring grid energies, the amplitude passes
through or near zero and the grid does not resolve its phase. Those intervals are gaps
of the phase, listed in `gaps` with `quantity="phase"` and their reason, and refused
by `phase`; the stretch beyond starts again from its principal value. A grid uniform
in $k$ rather than in energy resolves the threshold, where the Coulomb phases vary as
$\sqrt\varepsilon$.

## The calculated tables

A one-electron table holds the radial dipoles and short-range phase shifts of the
valence subshell, solved in a local model potential and referred to the measured
threshold (table A of OEP 12). It is kept for comparison, with the status
`comparison`, and returned only when asked for with `source="calculated"` and the
potential's source record; `amplitudes(gas)` never falls back to it.

| Gas | `potential` | Potential | Eigenvalue (eV) | Measured threshold (eV) | Gate on the threshold phase |
|---|---|---|---|---|---|
| He | `tong_2005` | Tong and Lin's, Eq. (4) and Table 1 | 24.594 | 24.587 | fails: $p$ by 0.138 rad against 0.050 |
| Ne | `tong_2005` | Tong and Lin's | 21.587 | 21.565 | fails: $s$ by 0.121 against 0.076, $d$ by 0.194 against 0.069 |
| Ar | `tong_2005` | Tong and Lin's | 15.774 | 15.760 | $s$ fails by 0.103 against 0.073; $d$ passes marginally, 0.276 against 0.291 |
| Ar | `muller_1999` | Muller's, Eq. (1), sign corrected | 15.820 | 15.760 | passes: $s$ 0.001 against 0.073, $d$ 0.007 against 0.291 |

```python
from optmat.constants import E_CHARGE
from optmat.exceptions import ArgumentError

argon = pr.amplitudes("Ar", source="calculated", potential="muller_1999")
assert argon.identity.status == "comparison" and argon.gate_passed
s_wave, d_wave = argon.gate  # ThresholdGate: threshold_phase, measured_phase, distance
omega = (argon.threshold + 30 * E_CHARGE) / HBAR  # 30 eV above threshold, rad/s
r0 = argon.radial_dipole(0, omega)  # m J^(-1/2), negative (C1, C2)
assert float(r0) < 0 and argon.eigenvalue > argon.threshold  # J
try:
    pr.amplitudes("Ar", source="calculated")  # two potentials, no default
except ArgumentError as refusal:
    assert "muller_1999" in str(refusal)
```

**How the tables are made.** `tools/photorecombination/build.py` reads the potentials
from their source records (`tong_2005`'s parameters; `muller_1999`'s Eq. (1)), and
`tools/photorecombination/solver.py` integrates the radial Schrödinger equation by
Numerov's method on a uniform grid (step $5\times10^{-4}$ bohr to 60 bohr): the bound
orbital by node counting and bisection to the potential's own eigenvalue, the
continuum outward from the origin and matched at 50 bohr to the energy-normalised
Coulomb functions of the residual charge (mpmath's, at development time only), the
radial dipoles by quadrature. The grid of electron energy is uniform in the
wavenumber, $k = 0$ to 4 by 0.01 atomic units (threshold to 217.7 eV), which resolves
the threshold, where the Coulomb phases vary as $\sqrt\varepsilon$. The build checks
itself and records the result on the table (`solver`): the velocity form gives the
length form's radial dipoles to $5\times10^{-10}$ of their largest, with the photon
energy formed from the potential's eigenvalue (V6), and a second solution with twice
the step, matched at 40 bohr, agrees to $10^{-8}$. The tests run the solver on the
hydrogen atom first (1s to 1 keV and 2p, to $10^{-9}$), regenerate every table and
compare it with the stored one, and compare the interpolated table with the solver
at the midpoints of its grid (V15, $10^{-3}$).

**The gate on the threshold phase** (V7) compares each wave's phase shift at
threshold, $\delta_{l'}(0)$, with $\pi\mu$, modulo $\pi$, where $\mu$ is the quantum
defect of NIST's levels of the Rydberg series the wave continues: neon's $2p^5 10s$
and $10d$ and argon's $3p^5 9s$ and $7d$, the highest configurations for which NIST
lists every level, all measured; and helium's $1s35p\ ^1P_1$, which NIST gives, as
every singly excited level of helium, in square brackets: a semi-empirical value,
not a measured one. Each level's defect is taken against its own ion
core's threshold, $^2P_{3/2}$ or $^2P_{1/2}$, with the Rydberg constant of the
reduced mass; $\mu$ is their $(2J+1)$-weighted mean, and the gate is 0.05 rad plus
$\pi$ times their weighted standard deviation, the scatter of a configuration that a
one-electron potential cannot split. Each table's `gate` holds the numbers. A phase
that fails is still a comparison; it never enters a recommended table.

The robust verdicts are that Muller's argon passes for both waves, and that neon and
helium fail. Tong and Lin's argon $d$ wave is marginal: it passes with the $7d$
levels by 0.015 rad, but fails with the $3d$ to $6d$ configurations, without the
$J = 1$ levels of $7d$, or with the standard error in place of the standard
deviation. The gate also compares the phase at zero energy with a defect about 0.3 eV
below threshold, where the $d$-wave phase still changes by 0.04 to 0.05 rad, the size
of the base tolerance; Muller's small $d$-wave distance, 0.007 rad, is partly that
(OEP 12, Part II, phase 2 report). The tests check the sign and branch of every
threshold phase against the potential's own bound states (Seaton's relation).

**What the tables show.** Muller's potential reproduces what Higuet et al. print for
argon in it (V14), compared in electron energy: the zero of $R_2$ at 30.66 eV against
30.6 eV, the minimum of $\sigma$ at 34.38 eV and of $|D|^2$ on the axis at 35.83 eV
against their 50.1 and 51.6 eV less 15.7 eV. Its eigenvalue, 15.820 eV, is not the
$^2P_{3/2}$ threshold but the $(2J+1)$-weighted mean of argon's two thresholds,
15.819 eV, as Muller says the potential was made to give. In Tong and Lin's potential
argon's minimum on the axis is at a photon energy of 42.3 eV, where Le et al. place it
"near 42 eV" (V8), 9 eV below Muller's: the minimum is the potential's, which is why
neither is recommended. Helium's cross-section in Tong and Lin's potential is 12 %
above Samson et al.'s measurement at 25 eV and 21 % below it at 59 eV. The phase
sensitivity to the potential is available for argon alone.

## The measured modulus alone

`modulus(gas)` returns the modulus on the axis that measurement fixes, with nothing
calculated in it: the identity of OEP 12, section 4.5,
$|D_\mathrm{rec}| = [\sigma(1+\beta)/(16\pi^3 g\,\alpha\,\omega k)]^{1/2}$, with a
measured partial cross-section $\sigma$ and, for a $p$ shell, a measured asymmetry
parameter $\beta$ ($\beta = 2$ for an $s$ shell). Its class is `ModulusTable`, its
status `provisional`. It has the conventions of every table here (one electron of the
sublevel $m = 0$, return along the axis, SI at the interface), and it serves the
modulus (`modulus`, `modulus_au`), its relative uncertainty (`modulus_uncertainty`,
section 4.10), and the measurements it rests on (`cross_section`,
`asymmetry_parameter`), with `threshold`, `intervals`, `gaps`, `identity` and
`approved_figures`. It has no `amplitude`, `amplitude_au`, `phase` or
`phase_uncertainty`: measurement fixes the modulus on the axis and not the phase
(section 4.5). Its refusals are those of every table: at or below the threshold,
`ArgumentError`; beyond its range or in a gap, `UnavailableModelError`, with the
reason the range ends there.

- **Helium**: Samson et al.'s cross-section (`samson_1994`), from the threshold
  (24.587 eV; the measurement's first sample lies just below it) to its last sample below the
  first $2snp$ resonance, 59.00 eV. Inside 25.13 to 51.25 eV it is the modulus of the
  recommended table, to rounding; below and above, where the published phase is not
  used, the modulus is still measured. Its uncertainty is half Samson et al.'s stated
  relative uncertainty: 0.50 % to 48 eV and 0.75 % from 49 eV.
- **Argon**: the same measured inputs as argon's table below, Samson and Stolte's
  cross-section (`samson_2002`) and Holland et al.'s $\beta$ (`holland_1982`, both
  levels by their statistical weights), continued from 24.80 eV by Houlgate et al.'s
  digitised $\beta$ (`houlgate_1976`, under the maintainer's approval), from 16.53 to
  26.00 eV. It is the modulus of the table kept for comparison, to rounding. Building
  it reads no calculated table and does not locate the measured minimum.
- **Neon**: [below](#neon-the-measured-modulus-alone), from 22.41 to 102.90 eV with
  a gap from 42 to 54 eV.
- **Krypton and xenon** are refused, each with what it lacks: $\beta$ by level is
  curated to 24.80 eV, but no measured partial cross-section of the valence subshell
  is.

| Photon energy (eV) | Argon's modulus (m$^{5/2}$) | Relative uncertainty | Measured $\beta$ |
|---|---|---|---|
| 16.54 | 2.143e-26 | 6.0 % | 0.02 |
| 18.00 | 1.904e-26 | 3.5 % | 0.38 |
| 21.22 | 1.653e-26 | 2.9 % | 0.84 |
| 23.00 | 1.565e-26 | 3.2 % | 1.10 |
| 25.99 | 1.385e-26 | 3.6 % | 1.37 |

**Using it with a phase of one's own.** A consumer that needs a complex amplitude,
such as a model of high-harmonic generation, keeps its own amplitude $D_\mathrm{own}$
(the plane wave, or its own calculation) and multiplies it by the real factor
$|D_\mathrm{rec}|/|D_\mathrm{own}|$ at each photon energy: the product has the measured
modulus and the consumer's phase. The factor changes no delay, since it is real; the
attosecond delay of the product is the consumer's own model's.

```{warning}
A phase attached to the measured modulus is the consumer's, not optmat's. It is not
qualified by any test here, it does not come with an uncertainty, and the product is
not a table of this module: report it as the measured modulus with the phase of the
model it came from. Do not take the phase of a calculated table
(`amplitudes(gas, source="calculated")`) and present the product as a recommended
amplitude; for argon the calculation's phase fails the tests that measurement can
apply (below).
```

```python
argon = pr.modulus("Ar")
assert isinstance(argon, pr.ModulusTable) and argon.identity.status == "provisional"
omega = np.array([17.0, 21.22, 25.0]) * E_CHARGE / HBAR  # photon energies, rad/s
modulus = argon.modulus(omega)  # m^(5/2): measured, one electron, m = 0, on the axis
relative = argon.modulus_uncertainty(omega)  # relative, from the stated uncertainties
assert not hasattr(argon, "phase") and not hasattr(argon, "amplitude")
own = pr.plane_wave(omega, argon.threshold)  # the consumer's own amplitude
scaled = own * (modulus / np.abs(own))  # the measured modulus, the consumer's phase
assert np.allclose(np.angle(scaled), np.angle(own))
try:
    pr.modulus("Kr")
except UnavailableModelError as refusal:
    assert "no measured partial cross-section" in str(refusal)
```

## The recommended table of helium

Table E of OEP 12: the modulus on the axis is the measured one, through the identity
with $\beta = 2$, and the phase is a published two-electron calculation. Its class is
`MeasuredTable`, its status `provisional`.

- **Modulus.** Samson et al.'s cross-section (`samson_1994`), interpolated linearly in
  the logarithms of cross-section and photon energy between its samples, as
  {doc}`euv` does. The samples at or above the first $2snp$ resonance (60.15 eV, the
  first row of `sakamoto_2010`'s excess strengths) are never nodes, so the window
  point at 60.19 eV changes nothing; the measured cross-section ends at its 59 eV
  sample. `cross_section` returns it, `asymmetry_parameter` returns 2, and
  `modulus_uncertainty` half its stated relative uncertainty, interpolated linearly
  in photon energy between the samples: 0.5 % to 48 eV, 0.75 % from 49 eV, and between
  the two from 48 to 49 eV. Samson et al. state no confidence level; the uncertainty
  is used as stated, as a standard uncertainty.
- **Phase.** $\arg D_\mathrm{rec} = \sigma_1 + \pi/2 + \delta_1$, with McGreevy and
  Stewart's phase shift of the $1skp\ ^1P$ channel (`mcgreevy_1977`, Table 1), a
  perturbation-variational calculation of the electron scattered by He⁺ that includes
  exchange and correlation, interpolated linearly in electron energy between its rows.
  A tabulated shift is defined modulo $\pi$, and $(\delta_1 + \pi, -R_1)$ gives the
  same amplitude, so the sign of $R_1$ must come with the branch of $\delta_1$. The
  radial dipole is positive throughout the range in Tong and Lin's calculated table,
  whose shift is within 0.16 rad of McGreevy and Stewart's (the same branch), and a
  real dipole cannot change sign where the measured cross-section is positive:
  $\arg R_1 = 0$.
- **Gate.** The published phase starts at $k = 0.2$ atomic units, 0.54 eV above
  threshold. Its linear extrapolation in electron energy to threshold, and its first
  row itself, are both within 0.003 rad of $\pi\mu$ of the $1snp\ ^1P$ series
  (V7, gate 0.05 rad). The paper's own equations fix the sign of its shift (positive
  for an attractive interaction, as in convention C3); read with the opposite sign it
  would miss by 0.08 rad, so the gate confirms it.
- **Range.** From the first row, $k = 0.2$ (25.13 eV), to $k = 1.4$ (51.25 eV). Below
  25.13 eV the table refuses: the phase is not extended to threshold. The last row,
  $k = 1.6$ (59.42 eV), lies on the wing of the $2s2p\ ^1P$ resonance, which linear
  interpolation from $k = 1.4$ would not follow: by the paper's resonance fit the
  interpolation would err by up to 0.013 rad, near 57.6 eV. 51.25 to 59 eV is refused
  until that is decided (OEP 12, Part II, phase 3 report, Q23).
- **Phase uncertainty** (`phase_uncertainty`): at each row the larger of the gate's
  distance and the largest difference from the other calculations McGreevy and
  Stewart tabulate (two close-coupling calculations and a bound-state method), from
  0.016 rad at 25 eV to 0.023 rad at 51 eV. It is a bound from the largest
  difference, not a standard deviation.
- **A second measurement** of the modulus, Bizau and Wuilleumier's $n = 1$ partial
  cross-section (`bizau_1995`), agrees with it within one combined standard
  uncertainty at each of its 17 points below 59 eV (V10). It is not independent: its
  recommended total rests partly on Samson et al.'s. Its 26 eV row, 7.80 Mb in its
  Tables 1 and 5, is excluded as a probable misprint: the paper's Fig. 11 plots the
  point near 6.8 Mb.

```python
from optmat.gas.photorecombination import MeasuredTable

helium = pr.amplitudes("He")
assert isinstance(helium, MeasuredTable) and helium.identity.status == "provisional"
omega = np.array([30.0, 40.0, 50.0]) * E_CHARGE / HBAR  # photon energies, rad/s
d = helium.amplitude(omega)  # m^(5/2): measured modulus, published phase
relative = helium.modulus_uncertainty(omega)  # relative, from the stated uncertainty
radians = helium.phase_uncertainty(omega)  # rad, a bound from the largest difference
assert helium.calculation.key == "mcgreevy_1977/delta"  # where the phase comes from
try:
    helium.amplitude(55.0 * E_CHARGE / HBAR)
except UnavailableModelError as refusal:
    assert "2s2p 1P resonance" in str(refusal)
```

## Argon: the measured modulus, and a table kept for comparison

Argon has no recommended complex amplitude: `amplitudes("Ar")` refuses, and what is
recommended is the measured modulus, `modulus("Ar")` ([above](#the-measured-modulus-alone)).
The table below, table E for a $p$ shell, is the same measured modulus with the phase
of the one-electron table in Muller's potential at the same electron energy (OEP 12,
Q11 and Q12). It meets the conditions of OEP 12, section 7 (its phase passes the gate
on the threshold phase), but the maintainer decided on 2026-12-22 (OEP 12, Q13) that
it is kept for comparison and not recommended: its class is `MeasuredTable`, its
status `comparison`, and it is returned only by name,
`amplitudes("Ar", source="calculated_phase")`; nothing falls back to it. The reasons:

- the calculation whose phase it carries fails both tests that measurement can apply
  on 16.53 to 26 eV. Its $\beta$ lies 0.45 to 0.85 above the measured one, 2.9 to 9.8
  standard uncertainties (V8, below). And the ratio of the measured modulus on the
  axis to Muller's is 0.47 at 16.54 eV, 0.94 at 21.22 eV and 1.60 at 25.99 eV (Tong
  and Lin's: 0.48, 1.03 and 2.01), where a calculation whose amplitude is the atom's
  would give 1 within the modulus uncertainty of 3 to 6 %;
- so the phase's stated uncertainty is 0.92 to 2.12 rad across the range, against
  helium's 0.016 to 0.023 rad;
- OEP 12, section 11, already declines to recommend helium's measured modulus with a
  phase known to be wrong by 0.14 rad at threshold.

In fairness, not all of the phase is uncertain. Of its change of 4.29 rad from 16.53
to 26 eV, the $s$ wave's Coulomb phase $\sigma_0$, which is exact, gives 2.87 rad, two
thirds; the rest passes through the short-range shift $\delta_0$ and the relative
phase $\arg(1 - 2xe^{i\Delta})$, which carry the calculation's error.

What is measured in the table: the cross-section and $\beta$, so the modulus. What is
calculated: the phase, all of it.

- **Cross-section.** Samson and Stolte's total photoabsorption (`samson_2002`), which
  below the $3s \to np$ windows and the $3s$ threshold is the $3p$ partial
  cross-section summed over both levels of the ion, interpolated in log-log between its
  samples. The samples at or above the first window (26.614 eV, the first row of
  `sakamoto_2010`'s windows) are never nodes; the cross-section ends at its 26 eV
  sample. Its stated 3 % is a standard uncertainty.
- **Asymmetry parameter.** Holland et al.'s Table 1 (`holland_1982`), which prints
  $\beta$ for each level of the ion, $^2P_{3/2}$ and $^2P_{1/2}$, from 16.31 to
  24.80 eV, with uncertainties from statistics, the polarisation, the angular
  corrections and the reproducibility (level not stated; used as standard
  uncertainties). The table is referred to the $^2P_{3/2}$ threshold, and its $\beta$
  is the mean of the two levels' weighted by their partial cross-sections at the same
  photon energy (OEP 12, section 4.7). No measured branching ratio is curated, so the
  weights are the levels' statistical weights, $2J + 1$, 4 and 2: $\beta = (2\beta_{3/2}
  + \beta_{1/2})/3$ at the 15 rows where both levels are printed. Its uncertainty
  combines in quadrature the levels' uncertainties added with the same weights (the
  levels share the normalisation, the polarisation and nearly the same angular
  correction, so they are taken as fully correlated, the larger case) and the larger
  distance of a level's $\beta$ from the mean, which bounds how far any other weights
  would move it: 0.079 to 0.13 at the rows, of which the weights contribute at most
  0.06 (at 20.66 eV). The levels differ by at most 0.09. Holland et al. normalised their
  relative $\beta$ to line-source values of argon's $\beta$ averaged over the levels, so
  their table is not independent of those (among them Dehmer et al.'s). Above its last
  row, 24.80 eV, nothing is printed below the first window: Houlgate et al.'s $\beta$
  of both levels together (`houlgate_1976`), digitised from the scan of their Fig. 1,
  continues it, through their point at 26.12 eV. A figure's image is a check under the
  data rules, never fitted; the maintainer decided that this one may be used for argon's
  table on condition that it is cross-checked against the tabulated points there are and
  looks reasonable, and the table's configuration records that decision
  (`approved_figures`), now for the two places where nothing is printed: $\beta$ above
  24.80 eV and the measured minimum on the axis (below). The builder refuses a raster
  dataset without it. The cross-check, which the builder repeats before every build
  (`figure_checks`), compares the digitised points with Dehmer et al.'s Table I
  (`dehmer_1975`, which also reproduces Niehaus and Ruf's and Carlson and Jonas's argon
  rows) and with both levels of Holland et al.'s table: 45 comparisons, every one within
  1.47 of the combined uncertainty, and the weighted mean offset $+0.031 \pm 0.026$
  (from Holland et al.'s levels, $+0.046 \pm 0.045$ and $+0.074 \pm 0.049$). Near
  16.7 eV Dehmer et al.'s $0.08 \pm 0.05$ and Niehaus and Ruf's $0.26 \pm 0.03$ differ
  by 3.1 standard uncertainties, and Holland et al.'s levels agree with Dehmer et al.'s:
  against Holland et al.'s level of the same name, Niehaus and Ruf's $^2P_{3/2}$ value
  at 16.85 eV lies 2.36 combined standard uncertainties above, and every other tabulated
  point within 1.74. $\beta$ is interpolated linearly in photon energy.
- **Range.** From Holland et al.'s first row with both levels, 16.53 eV (0.77 eV above
  threshold, above the $^2P_{1/2}$ threshold at 15.94 eV; the row at 16.31 eV has the
  $^2P_{3/2}$ level only), to the last sample of the cross-section below the first
  window, 26.00 eV: argon's from 16.53 to 26.00 eV.
  Above it lie the windows and, above the $3s$ threshold at 29.24 eV, the $3s$,
  satellite and double-ionisation channels. Möbus et al.'s $3s$ cross-section and
  $\beta$ are curated (`mobus_1993`); the satellites, double ionisation and the
  doubly excited resonances are not, so the $3p$ partial cross-section cannot yet be
  formed there and the table does not reach the Cooper minimum. A tabulated $3p$
  main-line cross-section through 30 to 60 eV, or those channels curated, would
  extend it.
- **Phase.** Muller's calculated phase at the same electron energy; it passes the
  gate on the threshold phase for both waves (0.0012 and 0.0066 rad against 0.073 and
  0.29 rad, V7). Its axis is not shifted to put its minimum at the measured one (Q12);
  the displacement enters the uncertainty instead.
- **Phase uncertainty** (`phase_uncertainty`): at the calculated table's grid energies,
  the largest of four terms. The threshold floor: 0.0066 rad, the larger wave's gate
  distance. The sensitivity to the potential: the difference from Tong and Lin's phase,
  0.22 to 0.26 rad. The displacement term of OEP 12, section 4.10: the measured minimum
  of $\sigma(1+\beta)/(\omega k)$, formed at Houlgate et al.'s points from the total
  less Möbus et al.'s $3s$ cross-section, lies between the points at 31.99 and 39.91 eV
  above threshold, and the calculated one is at 35.83 eV, so the displacement from the
  calculated to the measured minimum is between $-3.84$ and $+4.08$ eV. It moves the
  short-range pieces ($R_{l'}$, $\delta_{l'}$); the Coulomb phases, which are exact,
  stay at the true energy. The term is 0.33 rad at 16.53 eV, 0.36 rad at its largest,
  near 19.9 eV, and 0.08 rad at 26 eV. That "3p" cross-section still holds the
  satellites and, from 43.39 eV, double ionisation, which are not curated: the excess is
  positive, so the measured axis is biased high; where the excess's share of the axis
  rises with energy it moves the measured minimum to lower energy, and where it falls,
  to higher. Neither its size nor its slope is known from the curated data, so the
  direction of the bias on the minimum is not established. And the consistency of the
  calculation's own $\beta = (2x^2 - 4x\cos\Delta)/(1 + 2x^2)$, with $x = R_2/R_0$ and
  $\Delta = \eta_2 - \eta_0$, with the measured one, which section 4.10 names among the
  bounds on the relative phase $\arg(1 - 2xe^{i\Delta})$ and which the table adds to the
  three terms it states, as the conservative reading: the calculation's $\beta$ lies 2.9
  to 9.8 standard uncertainties above the measured one across the range. Keeping
  $\Delta$ and solving for $x$, or keeping $x$ and solving for $\Delta$ (each at the
  root nearer the calculation, over the measured $\beta$ plus or minus its uncertainty),
  moves the relative phase by up to 1.24 rad at 16.53 eV (only $x$ can be moved there: no
  $\Delta$ reaches the measured $\beta$ below 17.6 eV), 2.08 rad at 18 eV, 2.13 rad at
  its largest near 18.2 eV, 1.18 rad at 21.2 eV and 0.94 rad at 26 eV. This term
  dominates everywhere: the phase uncertainty runs from 1.24 rad at 16.53 eV to 0.94 rad
  at 26 eV, and never falls below 0.91 rad. It is a bound, not a standard deviation.
  **The phase is therefore nearly uninformative on this range; the table's value is its
  measured modulus**, which `modulus("Ar")` serves alone, with a phase that has the
  calculation's form and an uncertainty of about a radian or more. Not in the uncertainty, and smaller than it everywhere: the
  calculation's own threshold is the configuration average of the two levels, 0.06 eV
  above the $^2P_{3/2}$ threshold the table counts from (taking the short-range pieces
  at the calculation's own electron energy changes the phase by 0.008 rad at 16.7 eV),
  and the electron of the $^2P_{1/2}$ channel, a third of the modulus squared, is
  0.1775 eV slower (its phase, Coulomb phase included, differs by 0.99 rad at 16.53 eV,
  0.67 rad at 16.7 eV, 0.14 rad at 18 eV and 0.01 rad at 26 eV).
- **Modulus uncertainty** (`modulus_uncertainty`): 6.1 % at 16.53 eV, where
  $\beta = 0.02 \pm 0.12$, 3.5 % at 18 eV, and 2.9 to 3.6 % from 20 to 26 eV (the least
  at 21.23 eV, the most at 26 eV).
- **A held-out $\beta$** (V10): in place of Holland et al.'s, Dehmer et al.'s $\beta$ at
  the unresolved Ne I lines (16.76 eV) and at 21.22 eV changes the modulus by 0.04 and
  0.49 of the two measurements' combined uncertainty, and the digitised $\beta$ at
  16.70, 17.80, 20.07 and 22.95 eV by 0.33, 0.21, 0.22 and 0.70 of it. Neither is wholly
  independent of the table's $\beta$ (Holland et al.'s normalisation, above).
- **The calculated tables' own $\beta$** (V8), against the measured, at Dehmer et al.'s
  photon energies (eV):

| eV | Table | Calculated $\beta$ | Measured (`dehmer_1975`) |
|---|---|---|---|
| 21.22 | muller_1999 | 1.56 | 0.89 ± 0.04 |
| 21.22 | tong_2005 | 1.67 | 0.89 ± 0.04 |
| 26.86 | muller_1999 | 1.85 | 1.35 ± 0.06 |
| 26.86 | tong_2005 | 1.91 | 1.35 ± 0.06 |
| 40.81 | muller_1999 | 0.96 | 1.77 ± 0.04 |
| 40.81 | tong_2005 | -0.27 | 1.77 ± 0.04 |

  Neither one-electron table reproduces the measured $\beta$ below 30 eV, where the
  coupling between channels matters (OEP 12, section 4.7): the relative phase of their
  $s$ and $d$ waves is not the atom's there. The table carries the measured modulus
  and the calculation's phase, and the phase uncertainty counts that disagreement
  through the consistency term above; it is the first reason the table is not
  recommended.

```python
try:
    pr.amplitudes("Ar")  # no recommended complex amplitude: the decision on Q13
except UnavailableModelError as refusal:
    assert 'modulus("Ar")' in str(refusal)
argon = pr.amplitudes("Ar", source="calculated_phase")  # by name only
assert isinstance(argon, MeasuredTable) and argon.identity.status == "comparison"
omega = np.array([17.0, 21.22, 25.0]) * E_CHARGE / HBAR  # photon energies, rad/s
d = argon.amplitude(omega)  # m^(5/2): measured modulus, Muller's phase
assert np.allclose(np.abs(d), pr.modulus("Ar").modulus(omega), rtol=1e-14, atol=0)
beta = argon.asymmetry_parameter(omega)  # Holland et al.'s, both levels
radians = argon.phase_uncertainty(omega)  # rad, about 1 or more: beta's consistency
assert argon.calculation.potential == "muller_1999"  # where the phase comes from
try:
    argon.amplitude(30.0 * E_CHARGE / HBAR)
except UnavailableModelError as refusal:
    assert "3s threshold" in str(refusal)
```

Krypton's and xenon's $\beta$ are curated per level of the ion, at four photon
energies (`dehmer_1975`) and from near threshold to 24.80 eV (`holland_1982`), with no
calculated table.

## Neon: the measured modulus alone

Neon has a modulus table, `modulus("Ne")`, and **no complex amplitude of any kind**,
by the maintainer's decision (OEP 12, Q13 and Q39): its one calculated phase, the
one-electron table in Tong and Lin's potential, fails the gate on the threshold phase
for both partial waves, and no published phase is curated. `amplitudes("Ne")` refuses
with that reason and names `modulus("Ne")` and the one-electron table kept for
comparison; `amplitudes("Ne", source="calculated_phase")` refuses too, since there is
no table of a measured modulus with a calculated phase to keep.

- **The cross-section** is Bizau and Wuilleumier's $2p$ partial cross-section
  (`bizau_1995`): the $2p$ main line, leaving Ne⁺ $2s^2 2p^5$ in either fine-structure
  level, from a partition of a recommended total with photoelectron ratios; the $2s$
  channel, the $2p^4 nl$ satellites and double ionisation are columns of their own, so
  above the $2s$ threshold (48.48 eV) it is still the $2p$ channel. It is interpolated
  in log-log between its rows, with its printed uncertainty (level not stated).
- **The asymmetry parameter** of the $2p$ electrons (both levels, not resolved) is
  Dehmer et al.'s printed value (`dehmer_1975`) where one exists, and elsewhere the
  value digitised from Codling et al.'s Fig. 1 (`codling_1976`), which the maintainer
  approved on argon's condition and which the builder cross-checks against Dehmer et
  al.'s points at every build. Printed points take precedence over the figure (data
  rule 8): a digitised point within the figure's abscissa uncertainty, 0.76 eV, of a
  printed one gives way to it, so Dehmer et al.'s 26.86 and 40.81 eV replace the
  figure's 26.36 and 40.38 eV. Their third point, 48.37 eV, lies in the gap. Between
  the points $\beta$ and its uncertainty are linear in photon energy.
- **The range** runs from the figure's first point, 22.41 eV, a configured lower limit,
  to its last, 102.90 eV. Near threshold $\beta$ is least certain: the authors report
  experimental problems with low-energy electrons, the upper ends of the error bars of
  the first three points could not be read and the lower halves stand for them, and
  the modulus uncertainty is 20 % at its first point and 13 % at the second (the
  measured $1 + \beta$ is 0.44 there). Starting at the fourth point, 26.36 eV, is one
  line of the configuration and changes nothing above it.
- **The gap, 42 to 54 eV**, is refused with its reason. It holds the $2s \to np$
  resonances (44.98 to 48.83 eV, `sakamoto_2010`) and the $2s$ threshold, the lowest
  structure Chan et al. report (43.735 eV), and the doubly excited resonances below
  53 eV that {doc}`euv` refuses with them, each widened by more than the figure's
  0.76 eV and rounded out to Bizau and Wuilleumier's rows, who warn that their values
  between 44 and 49 eV must be taken with great caution. The measured inputs are
  smooth and do not follow the resonances, so neither a sample of the cross-section
  nor a point of $\beta$ inside the gap is used. Whether structure continues from
  53 eV to the Ne²⁺ threshold (62.53 eV) is not assessed.

| Photon energy (eV) | Neon's modulus (m$^{5/2}$) | Relative uncertainty | Measured $\beta$ |
|---|---|---|---|
| 22.41 | 5.473e-27 | 20.4 % | -0.56 |
| 24.00 | 5.305e-27 | 11.6 % | -0.33 |
| 26.86 | 5.583e-27 | 2.9 % | 0.12 |
| 30.00 | 5.378e-27 | 5.6 % | 0.39 |
| 35.00 | 5.004e-27 | 6.3 % | 0.79 |
| 40.81 | 4.166e-27 | 2.3 % | 0.81 |
| 54.00 | 3.072e-27 | 4.1 % | 1.08 |
| 60.00 | 2.762e-27 | 4.0 % | 1.23 |
| 80.00 | 1.777e-27 | 5.8 % | 1.14 |
| 102.89 | 1.247e-27 | 4.6 % | 1.32 |

$\beta$'s share dominates the uncertainty except at Dehmer et al.'s points, whose
uncertainty is 0.05 against the figure's 0.11 to 0.25.

**What is checked.** Held out, the two digitised points that the printed ones replaced
move the modulus by 0.04 (26.36 eV) and **1.17** (40.38 eV) of the two asymmetry
parameters' combined uncertainty. OEP 12's V10 asks for at most one, so **V10 is not
met by its letter at 40.38 eV**: there the figure and Dehmer et al.'s printed point
differ by 1.1 standard uncertainties in $\beta$, which the figure's own cross-check
(at most two) accepts. No uncertainty is widened to absorb it, and the table is
`provisional`. Linear interpolation between the points departs from the shape of
Wuilleumier and Krause's compiled curve (`wuilleumier_1979`, from 30 eV) by at most
0.084 of the stated $\beta$ uncertainty on the table (at 42 eV), so it is not added to
the uncertainty; inside the gap it would reach 0.32, one reason the gap is as wide as
it is; below 32.37 eV no curve measures it. That compiled curve in place of the
table's $\beta$ changes the modulus by -4.8 to +5.4 %, at most 0.99 of the stated
uncertainty; it is not independent of Codling et al. The one-electron modulus in Tong
and Lin's potential, a comparison only, is 1.12 to 1.63 times the measured one from
22.41 to 42 eV and 0.98 to 1.09 times it from 54 to 102.90 eV.

```python
neon = pr.modulus("Ne")
omega = np.array([26.86, 40.81, 60.0]) * E_CHARGE / HBAR  # rad/s
modulus = neon.modulus(omega)  # m^(5/2), measured, no phase
(gap,) = neon.gaps  # 42 to 54 eV, refused with its reason
try:
    neon.modulus(45.0 * E_CHARGE / HBAR)
except UnavailableModelError as refusal:
    assert "in a gap of the table" in str(refusal)
try:
    pr.amplitudes("Ne")
except UnavailableModelError as refusal:
    assert 'modulus("Ne")' in str(refusal)
```

## What is refused, and why

| Request | Exception | Why |
|---|---|---|
| A frequency at or below the threshold | `ArgumentError` | $k \le 0$; the table applies no margin above it |
| A frequency beyond the table, or in a gap of its amplitude | `UnavailableModelError` | not qualified there; the gap states its reason |
| The phase where the amplitude passes through or near zero | `UnavailableModelError` | not defined, or not resolved by the grid |
| `amplitudes("Ar")` | `UnavailableModelError` | no recommended complex amplitude, by the maintainer's decision on OEP 12, Q13; the message gives the reasons and names `modulus("Ar")` and `amplitudes("Ar", source="calculated_phase")` |
| `amplitudes("Ne")` | `UnavailableModelError` | no complex amplitude of any kind, by the maintainer's decision: its one calculated phase fails the gate; the message names `modulus("Ne")` and the one-electron table kept for comparison |
| `amplitudes(gas)` for Kr, Xe | `UnavailableModelError` | no recommended table: krypton and xenon have no calculated table |
| `modulus(gas)` for Kr, Xe | `UnavailableModelError` | no measured partial cross-section of the valence subshell is curated; the message says so |
| Neon's modulus below 22.41 eV, above 102.90 eV, or from 42 to 54 eV | `UnavailableModelError` | the configured lower limit at the figure's first point, the figure's last point, and the gap over the $2s \to np$ and doubly excited resonances; the message says which |
| `amplitudes(gas, source="calculated_phase")` for He, Ne, Kr, Xe, or in a potential other than `muller_1999` | `UnavailableModelError` | only argon's measured modulus is kept for comparison with a calculated phase; helium's is in its recommended table, and neon has no complex amplitude |
| Helium's recommended table below 25.13 eV or above 51.25 eV | `UnavailableModelError` | the published phase starts at $k = 0.2$ and is used to $k = 1.4$; the message says which |
| Argon's modulus, or its table kept for comparison, below 16.53 eV or above 26.00 eV | `UnavailableModelError` | the measured $\beta$ of both levels starts at 16.53 eV; the measured cross-section is the $3p$ partial one only below the first window; the message says which |
| Helium's modulus above 59.00 eV | `UnavailableModelError` | no sample of the measured cross-section between 59 eV and the first $2snp$ resonance |
| `radial_dipole` or `phase_shift` of a `MeasuredTable` | `UnavailableModelError` | it holds the modulus on the axis and a phase, not a pair of radial dipoles |
| `amplitudes(gas, source="calculated")` for Kr, Xe, or in a potential the gas does not have | `UnavailableModelError` | the one-electron tables are built for He, Ne and Ar; the message lists the gas's potentials |
| `amplitudes("Ar", source="calculated")` with no potential | `ArgumentError` | argon has two potentials and none is a default |
| A molecule | `UnavailableModelError` | its amplitude depends on orientation and nuclear geometry |
| An ion | `UnavailableModelError` | only hydrogen-like ions, through `hydrogenic`; others belong to OEP 11 |
| An unknown `source`, or a potential named for the recommended table | `ArgumentError` | |
| `direction` other than ±1, a partial wave the table lacks | `ArgumentError` | |

The amplitude away from the axis, the sublevels $m = \pm 1$, inner shells, dressing by
the field and the returning wave packet are outside the module (OEP 12, section 2).

This page documents what [OEP 12](oeps/oep-0012-recombination-amplitudes.md)
proposes; its theory, decisions and phase reports are the record.
