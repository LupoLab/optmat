# Photorecombination amplitudes

A model of high-harmonic generation that replaces the plane wave of the strong-field
approximation by the atom's own continuum needs one complex number per photon energy:
the dipole amplitude with which an electron returning along the polarisation axis
recombines into the valence orbital ([solprop issue
#1032](https://github.com/LupoLab/solprop/issues/1032)). {mod}`optmat.gas.photorecombination`
fixes the normalisation and the phase conventions of that amplitude, assembles it from
radial dipoles and phase shifts, and supplies the analytic table of a hydrogen-like
ion as the reference.

**No gas has a table yet.** `amplitudes(gas)` refuses helium, neon, argon, krypton and
xenon, with the reason, and refuses molecules and ions. The one-electron tables of He,
Ne and Ar and the measured moduli are the later phases of OEP 12. What exists now is
the hydrogen-like atom, exact for hydrogen and for He⁺, the plane-wave amplitude in the
same convention, and the machinery that builds a table from radial dipoles and phase
shifts.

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
    pr.amplitudes("Ar")
except UnavailableModelError as refusal:
    reason = str(refusal)  # no measured asymmetry parameter, no calculated table
assert "asymmetry parameter" in reason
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

## What is refused, and why

| Request | Exception | Why |
|---|---|---|
| A frequency at or below the threshold | `ArgumentError` | $k \le 0$; the table applies no margin above it |
| A frequency beyond the table, or in a gap of its amplitude | `UnavailableModelError` | not qualified there; the gap states its reason |
| The phase where the amplitude passes through or near zero | `UnavailableModelError` | not defined, or not resolved by the grid |
| `amplitudes(gas)` for He, Ne, Ar, Kr, Xe | `UnavailableModelError` | no table yet: helium's measured modulus has no phase that passes the gate on the threshold phase, and the other gases have no measured asymmetry parameter; no calculated table is built |
| `amplitudes(gas, source="calculated", ...)` | `UnavailableModelError` | no one-electron table is built yet; it is never returned in place of a recommended one |
| A molecule | `UnavailableModelError` | its amplitude depends on orientation and nuclear geometry |
| An ion | `UnavailableModelError` | only hydrogen-like ions, through `hydrogenic`; others belong to OEP 11 |
| An unknown `source`, or a potential named for the recommended table | `ArgumentError` | |
| `direction` other than ±1, a partial wave the table lacks | `ArgumentError` | |

The amplitude away from the axis, the sublevels $m = \pm 1$, inner shells, dressing by
the field and the returning wave packet are outside the module (OEP 12, section 2).

This page documents what [OEP 12](oeps/oep-0012-recombination-amplitudes.md)
proposes; its theory, decisions and phase reports are the record.
