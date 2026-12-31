# Using optmat from a propagation code

A pulse-propagation code can obtain gases' and solids' linear
and nonlinear response, densities and transport from optmat. It can also record
which models it used. This page gathers what such a code calls, in the units it gets them,
and what it should store
({doc}`OEP 1 <oeps/archive/oep-0001-propagation-interface>`). Each snippet runs in the test suite.

## The surface

The supported names are each module's `__all__`, and a test keeps a snapshot of their
signatures (`tests/data/public_api.json`). What a propagation code needs:

| Need | Call |
|---|---|
| A gas's linear response | `optmat.gas.models.registry.default_model(gas)`: `polarizability`, `complex_polarizability`, `dpolarizability_domega`, `refractivity(wavelength, state)`, `refractive_index(wavelength, state)` |
| A noble gas above its first resonance | `optmat.gas.models.registry.model("euv/<gas>")`: `complex_polarizability`, `absorption_cross_section`, `dpolarizability_domega`, `support(wavelength)`, `gaps`; its structure without evaluating anything: `spectral_structure(gas)` ({doc}`euv`) |
| He⁺ above its first line | `model("euv/He+")`, the same interface as a noble gas's entry, with `absorption_intervals` and `completion`; `spectral_structure("He+")`; one ion's polarizability, so no `refractive_index` ({doc}`ions`) |
| Air | `optmat.gas.air.air_model()` |
| A gas's density | `optmat.gas.eos.equation_of_state(gas)`: `number_density(state)`, `pressure(N, T)`, `phase_domain(T)`, `speed_of_sound(state)`, `molar_mass`; air's: `optmat.gas.eos.air_equation_of_state()` |
| A mixture | `optmat.gas.mixture.mixture_optics(species)` and `optmat.gas.mixture_eos.mixture_equation_of_state(composition)` ({doc}`mixtures`) |
| The Kerr effect of a gas | `optmat.gas.nonlinear.hyperpolarizability_models()[gas]`: `gamma3`, `n2`, `gamma_si`; where its fit is supported and the gas's resonance limits: `support` |
| The Raman response of a gas | `optmat.gas.raman_response.raman_response(gas, temperature)`: `response`, `spectrum`, `groups()`; its status alone, or None for none: `raman_response_status(gas)` |
| Ionisation | `optmat.gas.ionisation_rates.ionisation_rate_model(gas, wavelength)`, and the molecules' `molecular_rate_model`; for He, Ne and Ar the stages, `ionisation_ladder(gas, wavelength, alignment=..., stages=..., allow_untested=...)` (beyond the second, untested), with each orientation of the hole of Ne+ and Ar+ in `alignment_components` and the hole's motion in `optmat.gas.ions.hole_motion` ({doc}`ions`) |
| The ionisation stages of He, Ne and Ar | `optmat.gas.ions.charge_states(gas)`, `optmat.gas.ions.ionisation_stage(gas, stage)`: `ionization_energy`, `terms`, `orbital`, `structure_coefficient`, `status` ({doc}`ions`) |
| Two-photon ionisation of a noble gas | `optmat.gas.two_photon.two_photon_ionisation_model(gas, polarization)`: `cross_section`, `available`, `region`, `rate`, `loss_coefficient`, `pair_cross_section`; NaN where unavailable, never an error on a grid ({doc}`two_photon`) |
| Photorecombination amplitudes | `optmat.gas.photorecombination`: `hydrogenic(charge)` (H, He⁺), `plane_wave`, and `amplitudes(gas)`, which returns helium's recommended table (25.13 to 51.25 eV, `provisional`: measured modulus, published phase, with `modulus_uncertainty` and `phase_uncertainty`) and refuses every other gas, argon included; `modulus(gas)`, the measured modulus alone with no phase, for helium (threshold to 59.00 eV), neon (22.41 to 102.90 eV, refused from 42 to 54 eV) and argon (16.53 to 26.00 eV), `provisional`: `modulus`, `modulus_uncertainty`, `cross_section`, `asymmetry_parameter`. For comparison only: the one-electron tables of He, Ne and Ar, `amplitudes(gas, source="calculated", potential=...)`, and argon's measured modulus with Muller's phase, `amplitudes("Ar", source="calculated_phase")`. A table's `amplitude(omega, direction)`, `phase`, `cross_section`, `asymmetry_parameter`, `electrons`, `threshold`, `partial_waves`, `intervals`, `gaps` ({doc}`photorecombination`) |
| Transport | `optmat.gas.transport.transport_model(gas)`: `viscosity`, `heat_capacity`, `molar_mass` |
| Fused silica | `optmat.solid.bundle.silica_bundle()`, and the solids' `optmat.solid.models.registry` |
| A filter, window or mirror | `optmat.solid.films.Stack(layers, substrate)`: `amplitudes(wavelength, angle)` gives `relative_transmission` (multiplies a spectral amplitude), `transmittance`, `reflectance`, `sensitivities` and `uncertainty`; `unpolarized` ({doc}`films`) |

## Units

Everything is SI, with these conventions:
- **Wavelengths** are vacuum wavelengths in metres; `inf` is the static limit.
- **Linear response** is per particle: a polarizability in C m²/V. Its frequency
  derivative is `dpolarizability_domega`, in C m² s/V.
- **Densities** are number densities in m⁻³, and pressures are in Pa.
- **States** are a `State(pressure, temperature)`. A refractivity at a state takes the
  real-gas density by default (`ideal=True` for the ideal gas).

```python
import numpy as np
from optmat.conditions import State
from optmat.gas.eos import equation_of_state
from optmat.gas.models.registry import default_model

argon = default_model("Ar")
wavelengths = np.array([400e-9, 800e-9, 1.6e-6])
alpha = argon.polarizability(wavelengths)  # C m^2/V, per atom
dalpha = argon.dpolarizability_domega(wavelengths)  # C m^2 s/V
state = State(pressure=1e6, temperature=294.0)
density = equation_of_state("Ar").number_density(state)  # m^-3
dn = argon.refractivity(wavelengths, state)  # n - 1, Lorentz-Lorenz with B_R
assert alpha.shape == dalpha.shape == dn.shape == (3,)
assert 2.4e26 < density < 2.6e26
```

**The third order.**
- `gamma3` is the per-molecule coefficient $\gamma_3 = \gamma_T/(6\varepsilon_0)$
  in m⁵/V², with $P = \varepsilon_0\gamma_3 N E^3$ for the real field.
- `n2` is the dilute-limit self Kerr index of linearly polarised light at a state, in
  m²/W.
- `gamma_si` is the molecular hyperpolarizability itself.

The factorial in this definition is essential when converting between `gamma3`,
the Taylor-series hyperpolarizability and the susceptibility. See
{doc}`user-guide/nonlinear-conventions`.

```python
from optmat.gas.nonlinear import hyperpolarizability_models

kerr = hyperpolarizability_models()["Ar"]
gamma3 = kerr.gamma3("kerr", 800e-9)  # m^5/V^2
n2 = kerr.n2(800e-9, State(pressure=1e5, temperature=294.0))  # m^2/W
assert 1e-24 < float(n2) < 1e-22
```

## What to store

Store the `identity` of every model a run used ({doc}`identity`). It is the model's
name, the quantity, the material, its sources, its status and a SHA-256 **digest** of
everything its numbers depend on: its parameters, its intervals, the models it is bound
to, and the evaluation code's versions. A later run reproduces the same numbers when the
digests match. A model built from a caller's parameters has the status `user`, and
records what changed and the curated model it started from.

```python
identity = argon.identity
record = {
    "name": identity.name,
    "digest": identity.digest,
    "status": identity.status,
    "optmat": identity.optmat_version,
}
assert identity.kind == "gas_refractive" and len(record["digest"]) == 64
```

A stack of films ({doc}`films`) has an identity of its own (kind `film_stack`): its
digest covers every layer's model, thickness and thickness uncertainty, and the
substrate. Store it with any spectrum a filter or a mirror shaped.

**The status.** `validated` is a default with a stated uncertainty. `provisional` and
`untested` say why in `status_reason`. `comparison` is a curated alternative. A code
should report the status of every model it used, and treat `provisional` and `untested`
results as such.

## Where a model holds

- **Intervals.** A dispersion model holds on its qualified `intervals` of vacuum
  wavelength. Outside every one it warns (`ModelRangeWarning`), and between two of
  them the warning names the gap's reason.
- **Unphysical wavelengths.** Every evaluation refuses a wavelength at or below zero
  (`ArgumentError`), and a solid also refuses `inf`; a gas and air take `inf` as the
  static limit. A code whose frequency grid reaches $\omega \le 0$ masks those points
  before it asks for an index. NaN passes through as a missing value (TC-1091).
- **Absorption.** An absorbing gas warns (`ModelAbsorptionWarning`) where its real part
  leaves the absorption out; the complex methods keep it.
- **Phase.** The equations of state refuse a condensed state (`StateError`).
- **The third order.** A hyperpolarizability model warns beyond 1.1 times its largest
  fitted $W_2$. A code that evaluates every four-wave quartet leg by leg reads
  `support`, a record of facts with its own digest: the largest fitted $W_2$, single
  leg and pair sum, with the points that set them, and the gas's resonance limits $E_1$,
  $E_2$ and the ionisation energy, each with its datasets, kind and uncertainty. Two
  derived quantities come with them, `leg_max_in_w2` and `band_edge()`. What to do
  beyond the data is the code's own decision; store the record's digest beside the
  model's ({doc}`user-guide/nonlinear-support`;
  {doc}`OEP 5 <oeps/archive/oep-0005-hyperpolarizability-support>`).
- **Above the first resonance.** An `euv/<gas>` entry says where it is a model of the
  atom without evaluating anything: `support(wavelength)` gives, per frequency,
  whether it is strictly inside a qualified interval, its class (`qualified`,
  `averaged`, `series`, `lines`, `outside`), what the absorption is, and whether it is
  exactly on a pole or step, where the values are NaN. In a `lines` or `series` gap the
  complex value is NaN in both parts. A grid point on a threshold, a gap's edge or
  within the guard above a step is never `qualified`; a point on a knot is, with a
  finite value. Store `spectral_structure(gas).digest` beside the model's digest; the
  record lists every line, threshold, singular point and gap as vacuum wavelengths
  ({doc}`euv`; {doc}`OEP 10 <oeps/oep-0010-harmonic-band-index-and-thin-films>`).
  `polarizability_uncertainty(wavelength)` gives the standard uncertainty of each part
  with one signed component per ingredient, so that a code can carry the covariance
  between its grid points; it is NaN where a part is not given and infinite at a pole
  or step.
- **Warnings are part of the answer.** A propagation code should surface them, not
  silence them.

```python
import warnings
from optmat.exceptions import ArgumentError, ModelRangeWarning, StateError

with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    argon.polarizability(50e-9)  # below argon's qualified range
assert any(issubclass(w.category, ModelRangeWarning) for w in caught)
try:
    equation_of_state("SF6").number_density(State(pressure=3e6, temperature=294.0))
except StateError:
    pass  # SF6 is a liquid at 30 bar and 294 K
else:
    raise AssertionError("a condensed state must be refused")
try:
    argon.polarizability(-800e-9)
except ArgumentError:
    pass  # a negative wavelength is not a frequency a model holds at
else:
    raise AssertionError("an unphysical wavelength must be refused")

support = kerr.support  # facts in m^-1 (W2 in m^-2), with their sources
assert support.model_digest == kerr.identity.digest != support.digest
assert support.leg_max.wavenumber <= support.leg_max_in_w2  # the largest fitted leg
# For any polarisation the bound is lower in wavenumber: 192.1 nm against 189.4 nm.
assert support.band_edge("any") < support.band_edge() < support.e1.wavenumber
```

## The Raman response

`raman_response(gas, temperature)` gives a gas's (or a mixture's) Raman response.
- `groups()` collects its lines into groups that share one decay rate.
- `decay_rate(N)` is defined down to zero density, the collisionless limit.
- Each line has a `line_id` (`"N2/rotation/S/0"`).
- `check_densities(N)` refuses densities outside the width law's range.

A code that integrates the response as damped oscillators can carry one decay per group
({doc}`raman_response`).

`raman_response_status(gas)` reads the status the response would have, without
computing it. It returns None for a gas with no Raman-active constituent.

```python
from optmat.gas.raman_response import raman_response, raman_response_status

assert raman_response_status("Ar") is None
assert raman_response_status("dry air") == ("validated", "")
nitrogen = raman_response("N2", 295.0)
groups = nitrogen.groups()
assert nitrogen.line_id[0] == "N2/rotation/S/0"
assert all(np.all(np.isfinite(g.decay_rate(0.0))) for g in groups)
h = nitrogen.response(np.array([0.0, 1e-13, 1e-12]), 2.5e25)
assert h.shape == (3,)
```

## Ionisation

`ionisation_rate_model(gas, wavelength)` gives the default rate:
- `instantaneous_rate(E)` in 1/s, for the field's instantaneous magnitude in V/m;
- `cycle_averaged_rate`;
- `channel_rates(E)`, the rate of each ionic channel;
- `energy_per_event(E)`, in J: the energy the field gives up per ionisation event, of
  the kind `energy_kind` names;
- `energy_loss_rate(E)` in W per particle; with `cycle_averaged=True`, against the
  amplitude: the cycle-averaged rate times the mean energy of a cycle's events.

These rates are for linear polarisation ({doc}`ionisation_rates`).

```python
from optmat.gas.ionisation_rates import ionisation_rate_model

rate = ionisation_rate_model("Ar", 800e-9)
field = 2e10  # V/m
w = rate.instantaneous_rate(field)  # 1/s
energy = rate.energy_per_event(field)  # J
assert rate.energy_kind == "adiabatic"
assert np.isclose(rate.energy_loss_rate(field), w * energy, rtol=1e-12)
```

A gas ionised more than once is a ladder of ions. For helium, neon and argon
`charge_states` names the populations, and each stage gives the energy an event takes
from the field at the ion's lowest levels, with the levels of the next ion
({doc}`ions`). A rate is given for every stage through `ionisation_ladder`: the
first two by default, and the later ones of neon and argon, untested, with `stages` up
to six and `allow_untested=True`.

```python
from optmat.gas.ions import charge_states, ionisation_stage

populations = charge_states("Ar")  # ('Ar', 'Ar+', ..., 'Ar+6'): materials
energies = [ionisation_stage("Ar", q).ionization_energy for q in range(1, 7)]  # J
assert populations[2] == ionisation_stage("Ar", 2).final == "Ar+2"
assert energies == sorted(energies)
```

The same function gives the rate of an ion's next electron where optmat has one, He⁺'s,
Ne⁺'s and Ar⁺'s, with its `charge`; the ion's polarizability is a registry model, per
ion, to be multiplied by the ions' number density ({doc}`ions`), He⁺'s so far:

```python
from optmat.gas.models.registry import default_model

helium_ion = ionisation_rate_model("He+", 800e-9)
assert helium_ion.charge == 2
alpha_ion = default_model("He+").polarizability(800e-9)  # C m^2/V, per ion
```

The rate of Ar⁺ or Ne⁺ depends on the probability $P_0$ that the ion's hole lies along
the field (the `alignment`, by default averaged over the motion of the hole). A code
that follows that motion asks once for each orientation's rate and drain and mixes them
with its own $P_0(t)$, or integrates the hole's density matrix with them while ions are
ionised again ({doc}`ions`):

```python
from optmat.gas.ionisation_rates import ionisation_ladder
from optmat.gas.ions import hole_alignment

neutral, argon_ion = ionisation_ladder("Ar", 800e-9)
parts = argon_ion.alignment_components(1e11, cycle_averaged=True)
p0 = hole_alignment("Ar+", 5e-15)  # ions made 5 fs ago, as made at a = 0.95
w, drain = parts.mix(p0)  # 1/s and W per ion
assert parts.rate[0] < w < parts.rate[1]
```

The ions of neon and argon with a published static value, Ne⁺, Ne²⁺, Ne³⁺, Ne⁶⁺ and
Ar⁺ to Ar³⁺, have the band of two sum rules as their model, with its uncertainty; their
cubic response, and that of Ne⁴⁺, Ne⁵⁺ and Ar⁴⁺ to Ar⁶⁺, is Tarazkar et al.'s static
value with a band ({doc}`ions`):

```python
from optmat.gas.ions import ion_hyperpolarizability

argon_ion = default_model("Ar+")  # sum-rule-band/Ar+
alpha_ar_ion = argon_ion.polarizability(800e-9)  # C m^2/V, per ion
u_ar_ion = argon_ion.polarizability_uncertainty(800e-9).real  # C m^2/V
gamma_ar_ion = ion_hyperpolarizability("Ar+").gamma3  # a.u., static, untested
```

Ar⁴⁺, Ar⁵⁺ and Ar⁶⁺ have no static value. Their models are `untested` and are never a
default, so a code that propagates through all six stages asks for them by name:
`single-value/Ar+5` and `single-value/Ar+6`, Popmintchev et al.'s value at 270 nm with
20 %, and `series-bracket/Ar+4`, the middle of the bracket between its neighbours,
3.0 ± 0.55 a.u. Each holds from 270 nm to zero frequency ({doc}`ions`):

```python
from optmat.gas.models.registry import model

higher = {
    "Ar+4": model("series-bracket/Ar+4"),
    "Ar+5": model("single-value/Ar+5"),
    "Ar+6": model("single-value/Ar+6"),
}
alpha_higher = {ion: m.polarizability(800e-9) for ion, m in higher.items()}  # C m^2/V
```

## Photorecombination amplitudes

A harmonic-generation model that takes the atom's continuum into account multiplies its
dipole by the photorecombination amplitude $D_\mathrm{rec}(\omega)$
({doc}`photorecombination`). `amplitude(omega)` is complex, in m$^{5/2}$, that of one
electron returning along the polarisation axis; it multiplies the component
$e^{-i\omega t}$ of the dipole, so the delay the atom adds is $+d\arg D/d\omega$, and a
code whose spectrum uses $e^{-i\omega t}$ in its forward transform takes its complex
conjugate. Helium has a recommended table (25.13 to 51.25 eV), status `provisional`;
`amplitudes(gas)` refuses every other gas with the reason. Neither neon nor argon has
a recommended complex amplitude (OEP 12, Q13): `modulus("Ar")` gives argon's measured
modulus on the axis (16.53 to 26.00 eV), `modulus("Ne")` neon's (22.41 to 102.90 eV,
with a gap from 42 to 54 eV over its resonances), and `modulus("He")` helium's
(threshold to 59.00 eV), with no phase. A code that keeps its own amplitude, the plane wave or its own calculation, can
multiply it by the real factor $|D_\mathrm{rec}|/|D_\mathrm{own}|$: the modulus becomes
the measured one and the phase, and so the delay, stay the code's own, which optmat
does not qualify. The one-electron tables of He, Ne and Ar in curated potentials, and
argon's measured modulus with the phase of one of them, are kept for comparison and are
returned only when asked for by name. The hydrogen-like table is exact and is the
reference for a code's own conventions.

```python
from optmat.constants import HBAR
from optmat.gas.photorecombination import hydrogenic, plane_wave

hydrogen = hydrogenic()
omega = 3 * hydrogen.threshold / HBAR  # rad/s
ratio = hydrogen.amplitude(omega) / plane_wave(omega, hydrogen.threshold)
assert np.isclose(
    np.angle(ratio), hydrogen.phase(omega) - np.pi / 2, rtol=0, atol=1e-12
)

from optmat.constants import E_CHARGE
from optmat.gas.photorecombination import modulus

argon = modulus("Ar")  # the measured modulus alone, 16.53 to 26.00 eV
w = 20.0 * E_CHARGE / HBAR  # rad/s
own = plane_wave(w, argon.threshold)  # the code's own amplitude
scaled = own * (argon.modulus(w) / abs(own))  # measured modulus, the code's phase
assert np.isclose(np.angle(scaled), np.angle(own), rtol=0, atol=1e-12)
```

## Fused silica

`silica_bundle()` pairs the Kerr model and the Raman response that belong together. It
gives the total, electronic and Raman $n_2$, the Raman fraction, and the response $h_R$.
Its `gain_check` compares its Raman gain with a measured one ({doc}`silica`).

```python
from optmat.solid.bundle import silica_bundle

silica = silica_bundle()
n2_total = silica.n2(1030e-9)  # m^2/W
assert np.isclose(
    n2_total, silica.n2_electronic(1030e-9) + silica.n2_raman(1030e-9), rtol=1e-12
)
assert 0.1 < silica.raman_fraction < 0.3
```

## Overrides

`with_parameters(...)` and the classes' `from_parameters` build a model from a caller's
own numbers, checked as a curated one is. The result has the status `user`
({doc}`identity`).

```python
narrow = nitrogen.with_parameters(width_scale=0.8)
assert narrow.identity.status == "user"
assert narrow.identity.base == nitrogen.identity.digest
```

## Transport and mixtures

`transport_model(gas)` gives the dilute viscosity, the ideal-gas $c_p$ and the molar
mass ({doc}`transport`). A mixture's optics and density take its species' number
densities, which `partial_densities` returns ({doc}`mixtures`).

```python
from optmat.gas.mixture import mixture_optics
from optmat.gas.mixture_eos import mixture_equation_of_state
from optmat.gas.transport import transport_model

eta = transport_model("He").viscosity(294.0)  # Pa s
he_ne = mixture_equation_of_state({"He": 0.5, "Ne": 0.5})
densities = he_ne.partial_densities(State(pressure=1e6, temperature=294.0))
chi = mixture_optics(["He", "Ne"]).susceptibility(800e-9, densities)
assert he_ne.status == "validated" and float(chi.real) > 0
```

## Second-order crystals

`crystal_bundle(material)` gives a crystal's axes, its three linear models and its
quadratic tensor with one digest ({doc}`second_order`). BBO's tensor holds at 1.064 µm and is
`provisional`: two of its signs are chosen, not measured. LBO's is too, and so are its linear
models, which take a temperature: `crystal_bundle("LBO").at_temperature(T)`. LBO's polar axis
is the dielectric $y$.

```python
from optmat.solid.crystal import crystal_bundle

bbo = crystal_bundle("BBO")
x, y, z = bbo.axis_models  # in the dielectric frame; z is the optic axis
assert x is y  # one object for the two ordinary axes
d = bbo.dielectric_d("conservative")  # the Kleinman-symmetric d matrix, m/V
```

(second-order-handoff)=
solprop's `CrystalMedium` takes the three models and the Kleinman-symmetric tensor. This
handoff is not run here, since optmat does not depend on solprop:

```text
from solprop.crystal import CrystalMedium
from solprop.physdata.glasses import OptmatGlass

adapted = {}
for m in bundle.axis_models:
    if id(m) not in adapted:            # one wrapper per model object
        adapted[id(m)] = OptmatGlass.from_model(m)
medium = CrystalMedium(
    permittivity=tuple(adapted[id(m)] for m in bundle.axis_models),
    chi2=bundle.dielectric_d("conservative"), form="d",
    source=bundle.source("conservative"), symmetry_tolerance=1e-12)
```

- **Wrap each model object once.** solprop tells a uniaxial from a biaxial crystal by
  object identity. Two wrappers of the ordinary model would make BBO biaxial, without an
  error.
- **Pass `source` on.** It ends with the bundle's digest, so the run records which crystal
  it used.

## solprop

The pulse-propagation code [solprop](https://github.com/LupoLab/solprop) is the worked
example of this interface: it takes its gases, gas mixtures, glasses and metals from
optmat. Its manual shows the other side, in [Materials](https://solprop.readthedocs.io/en/latest/guide/media/materials.html),
[Material selection](https://solprop.readthedocs.io/en/latest/guide/media/material-selection.html) and
[Raman data](https://solprop.readthedocs.io/en/latest/guide/media/raman-data.html).

The boundary between the two is recorded in its enhancement proposals:

- [SEP 3](https://solprop.readthedocs.io/en/latest/dev/seps/archive/sep-0003-optmat-materials.html) moved its materials, Raman
  responses and ionisation rates to optmat, on the preparation of OEP 1;
- [SEP 6](https://solprop.readthedocs.io/en/latest/dev/seps/archive/sep-0006-dispersive-nonlinearity.html), its frequency-dependent
  third-order response, reads where the fits are supported from
  `HyperpolarizabilityModel.support` ({doc}`OEP 5 <oeps/archive/oep-0005-hyperpolarizability-support>`);
- [SEP 11](https://solprop.readthedocs.io/en/latest/dev/seps/sep-0011-finite-density-gas-index.html), a draft, is the propagation side
  of the finite-density mixture law ({doc}`OEP 4 <oeps/archive/oep-0004-mixture-index>`);
- [SEP 17](https://solprop.readthedocs.io/en/latest/dev/seps/sep-0017-gas-two-photon-ionisation.html), its two-photon continuum
  response, uses the coefficients of {doc}`OEP 6 <oeps/archive/oep-0006-two-photon-ionisation>`.

optmat supplies material properties and basic data; solprop owns the resulting
polarisation, electron accounting, plasma coupling and propagation energy balance
(TC-1057). What each is waiting for from the other is in the issues carrying the
[`solprop` label](https://github.com/LupoLab/optmat/issues?q=is%3Aissue+label%3Asolprop). optmat never depends on solprop.

This page documents what [OEP 1](oeps/archive/oep-0001-propagation-interface.md)
proposed and implemented: its theory, decisions and phase reports are the record.
