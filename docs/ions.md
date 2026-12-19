# Ions of the rare gases

Once a pulse saturates the first ionisation, the ions it has made ionise in turn and
add their own response to the medium. This page describes what optmat gives for the
ions of the rare gases ({doc}`OEP 11 <oeps/oep-0011-rare-gas-ions>`), stage by stage,
and what it refuses. The neutral's models are those of {doc}`ionisation_rates`; the
ion's rate is the same class with a charge above one.

## He⁺: one electron, scaled from hydrogen

He⁺ has a single electron in the field of a nucleus of charge $Z = 2$. Every one of its
properties is hydrogen's at scaled arguments. In atomic units, with an infinite nuclear
mass, the Hamiltonian $-\tfrac12\nabla^2 - Z/r$ becomes hydrogen's when lengths are
measured in units of $1/Z$ and energies in units of $Z^2$, so

$$
w_Z(F, \omega) = Z^2\, w_\text{H}(F / Z^3, \omega / Z^2), \qquad
\alpha_Z(\omega) = \alpha_\text{H}(\omega / Z^2) / Z^4, \qquad
\gamma_Z = \gamma_\text{H} / Z^{10},
$$

and the photoionisation cross-section $\sigma_Z(\omega) = \sigma_\text{H}(\omega/Z^2)/Z^2$.
The ionisation energy is $Z^2/2$ hartree, the field that ionises it four times as fast
is $Z^3 = 8$ times hydrogen's, and the photon that matches hydrogen's $\omega/I_p$ has
four times the energy: He⁺ at 800 nm is hydrogen at 3.2 µm.

The nucleus has a finite mass $M$. With the reduced mass the energies are smaller by
$1 + m_e/M$ and the lengths larger by the same factor: the ionisation energy of ⁴He⁺ is
54.4153 eV against NIST's 54.4178 eV, which also holds the relativistic and QED terms
(a difference of 4.5e-5, under the $(Z\alpha_\text{fs})^2 = 2.1\times10^{-4}$ of
relativity; {func}`optmat.gas.ions.hydrogen_like_ionization_energy`).

## He⁺'s ionisation rate

`ionisation_rate_model("He+", wavelength)` is hydrogen's model with the default's form
(PPT with the frequency Coulomb factor, Tong and Lin's static correction with
hydrogen's $\alpha = 6$, one electron, $l = 0$) carried to $Z = 2$: the structure
coefficient of the hydrogen-like 1s orbital, $C_l = 2Z^{3/2}$, the charge in the
effective quantum number $n^* = Z/\kappa$, in the Coulomb factor and in the static
correction, and the barrier-suppression field $I_p^2/4Z$. The ionisation energy is
NIST's.

```python
import math

import numpy as np

from optmat.constants import AU_ENERGY, AU_FIELD
from optmat.gas.ionisation_rates import ionisation_rate_model

helium_ion = ionisation_rate_model("He+", 800e-9)
assert helium_ion.charge == 2 and helium_ion.status == "validated"
field = 0.3 * AU_FIELD  # 1.5e11 V/m, 3.2e15 W/cm^2
w = helium_ion.cycle_averaged_rate(field)  # 1/s
assert 1e10 < w < 1e12  # 5e10 per second
```

The model is covariant under the scaling: with the energy in the exact ratio four to
hydrogen's, it is four times hydrogen's model at an eighth of the field and a quarter
of the frequency, to rounding (OEP 11, V1). With NIST's energy it differs from that by
about 0.25 % at 0.3 a.u., more at weaker fields: that is the reduced mass and
relativity, and it is stated rather than tested.

```python
exact = helium_ion.with_parameters(ionization_energy=2 * AU_ENERGY)
assert exact.energy_kind == "not stated"
ratio = helium_ion.cycle_averaged_rate(field) / exact.cycle_averaged_rate(field)
assert abs(ratio - 1) < 0.004
```

Its validation is hydrogen's (TC-833): the one-electron calculations of hydrogen at
400 to 1600 nm, read as He⁺ at 100 to 400 nm and 64 times the intensity, give He⁺'s
yields. The geometric means of the model over the calculations are 0.92 to 1.03 where
the Keldysh parameter at the peak is below 1, 0.76 to 0.95 from 1 to 2 (1.4 at
hydrogen's 400 nm) and 0.37 to 0.83 above 2. The model is `validated` with an
uncertainty factor of 1.4 for $\gamma_K \le 2$; above 2 it is low by up to 2.7, which
its `reasons` state (OEP 11, Q5). No calculation of hydrogen at 1.1 to 4.1 µm, He⁺'s
280 nm to 1 µm, is in hand ({doc}`wanted`).

**The range.** A neutral's rate holds from 350 nm (argon's $\omega/I_p = 0.225$ at
15.76 eV); an ion's holds up to the same $\omega/I_p$, from 101 nm for He⁺, and warns
beyond (OEP 11, Q15). Hydrogen's 400 nm calculations sit at 0.228, just past it.

```python
shortest, longest = helium_ion.wavelength_range
assert 101e-9 < shortest < 101.5e-9 and math.isinf(longest)
assert ionisation_rate_model("Ar", 800e-9).wavelength_range[0] == 350e-9
```

**The default of an ion.** `model="default"` of an ion is its validated or provisional
model; an untested model is reached by name only, never as the default (OEP 11, Q13).
An ion with no rate yet raises `UnavailableModelError`.

## He⁺'s polarizability, exact below its first line

Hydrogen's oscillator distribution is known in closed form (OEP 11, eq. (4)). The line
$1s \to np$ has the strength $f_n = \tfrac23 (E_n - E_1)\lvert\langle R_{10}|r|R_{n1}\rangle\rvert^2$,

$$
f_n = \frac{2^8\, n^5 (n-1)^{2n-4}}{3\,(n+1)^{2n+4}},
$$

and the continuum, at $E = \tfrac12(1 + k^2)$ hartree, has the density

$$
\frac{df}{dE} = \frac{2^8}{3}\,
\frac{\exp[-(4/k)\arctan k]}{(1 + k^2)^4\,(1 - e^{-2\pi/k})}.
$$

The lines hold 0.5650 of the one electron and the continuum 0.4350; $n^3 f_n$ meets the
continuum's density at threshold. No source in hand states the two formulas, so optmat
derives them from the radial functions, checks the line strengths against the radial
integrals computed by quadrature, and checks the sums
$S(0) = 1$, $S(-2) = \alpha_\text{H} = 9/2$ and $S(-4) = 319/12$ to 1e-8 (OEP 11, V4);
the citation is {doc}`wanted`.

The registry model `exact/He+` is the sum over 2000 lines, a band for the rest below
threshold and a quadrature of the continuum, scaled to $Z = 2$ and to ⁴He's reduced mass
($\alpha$ larger by $(1 + m_e/M)^3$, 4.1e-4). It holds from zero frequency to the first
line, 40.81 eV (30.38 nm).

```python
from optmat.constants import AU_POLARIZABILITY
from optmat.gas.models.registry import default_model, model, models

exact_ion = model("exact/He+")
assert default_model("He+") is exact_ion and list(models("He+")) == ["exact/He+"]
static = float(exact_ion.polarizability(math.inf)) / AU_POLARIZABILITY
assert abs(static / (9 / 32) - 1 - 4.1e-4) < 1e-5
uv = float(exact_ion.polarizability(270e-9)) / AU_POLARIZABILITY  # 0.2844 au
```

Its uncertainty, `polarizability_uncertainty`, is relativity's $(Z\alpha_\text{fs})^2$
with the $2m_e/M$ by which the pair's dipole about its centre of mass exceeds the
electron's, 4.9e-4 of the value, widened towards the line by
$E_1^2/(E_1^2 - \hbar^2\omega^2)$.

An ion is a constituent of a plasma, not a gas with an equation of state: the model's
`refractivity` and `refractive_index` raise `UnavailableModelError`. Multiply
`polarizability` by the ion's number density yourself.

**Above the first line** the distribution is available as plain functions of
{mod}`optmat.gas.ions`: `hydrogen_like_lines` gives the lines' energies and strengths and
`hydrogen_like_cross_section` the photoionisation cross-section, 1.576 Mb at He⁺'s
threshold (6.304 Mb for hydrogen at 13.6 eV). The registry form of the harmonic band,
with its coverages, waits for OEP 10's and is OEP 11's phase 7.

**The band of two sum rules.** For an ion known only by its static polarizability
$\alpha_0$, its first line $E_1$ and its electrons $N$, the polarizability below the
line lies between $\alpha_0/(1 - \omega^2\alpha_0/N)$ and $\alpha_0/(1 - \omega^2/E_1^2)$
(OEP 11, eq. (8); `polarizability_band`). He⁺'s exact curve lies inside it from
2000 nm to 101 nm, 0.54 of the way from the lower edge to the upper (V5; the gallery's
{ref}`He⁺ exact inside its band <sphx_glr_auto_gallery_dispersion_plot_he_plus_band.py>`).

```python
from optmat.gas.ions import polarizability_band

low, high = polarizability_band(
    800e-9, exact_ion.static, exact_ion.first_line, exact_ion.electrons
)
assert low < exact_ion.polarizability(800e-9) < high
```

## He⁺'s cubic response

The static second hyperpolarizability of hydrogen is $\gamma_\text{H} = 10665/8$ a.u.
(Boyle et al., from the fourth-order Stark energy), so He⁺'s is $10665/8192 = 1.30188$
a.u. exactly (OEP 11, V12; {func}`optmat.gas.ions.ion_hyperpolarizability`). The
reduced mass and the pair's dipole would raise it by 1.5e-3 and relativity moves it
by $2.1\times10^{-4}$: together the stated uncertainty, 2.2e-3 a.u. Tarazkar et al.'s
coupled-cluster $n_2$ of He⁺ converts to 1.292 a.u., 0.74 % below the exact value: that
is their method's error for one electron (TC-1100), not a correction to optmat's.

```python
from optmat.gas.ions import ion_hyperpolarizability

cubic = ion_hyperpolarizability("He+")
assert cubic.gamma3 == 10665 / 8192 and cubic.status == "validated"
```

The value is static: the dispersion of hydrogen's $\gamma$ has been calculated but is
not curated. For the other ions, `ion_hyperpolarizability` raises
`UnavailableModelError`.
