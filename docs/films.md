# Films, filters and mirrors

A metal filter, a mirror at grazing incidence and a thin window are stacks of plane
films. {mod}`optmat.solid.films` gives their amplitudes, powers and sensitivities from
the index models of the solid registry (OEP 10, phase 3; TC-1119). It is the module for
the transmission of an extreme-ultraviolet filter, where the exponential law fails
below about 30 eV for aluminium, and for the reflectance of a mirror at any angle.

```python
from optmat.solid.films import Layer, Stack

oxide = Layer("table/Al2O3_amorphous", 5e-9, thickness_uncertainty=3e-9)
metal = Layer("Al", 200e-9, thickness_uncertainty=5e-9)
foil = Stack([oxide, metal, oxide])  # free-standing: vacuum on both sides
result = foil.amplitudes(62e-9)  # 20 eV, normal incidence, s
result.transmittance, result.reflectance, result.absorptance
result.relative_transmission  # t exp(-i k0 cos(theta0) D): multiplies a spectral amplitude
result.uncertainty.ln_transmittance  # NaN here: the oxide's index has no uncertainty
result.uncertainty.unquantified  # ('n/table/Al2O3_amorphous', 'k/table/Al2O3_amorphous')

mirror = Stack([], substrate="Au")
mirror.unpolarized(4e-9, grazing_angle=0.02).reflectance
```

A layer is a model and a thickness (m), with an optional standard uncertainty of the
thickness. The material's recommended model is used unless a model is named
(`Layer("Au", 20e-9, model="table/Au")`) or given. A stack is its layers, from the
incidence side, and a substrate (a material, a model name or a model) or none, for a
free-standing film. Its `identity` ({doc}`identity`) names every model,
thickness and uncertainty, with one digest; store it with any result
({doc}`propagation`).

## Conventions

- Light arrives from vacuum at the angle of incidence $\theta_0$ (`angle`, from the
  normal, in $[0, \pi/2)$) or at the grazing angle $\theta = \pi/2 - \theta_0$
  (`grazing_angle`, from the surface, in $(0, \pi/2]$). The grazing form keeps full
  precision at small angles. A stack in a gas, or lit from its substrate, is not
  offered.
- Fields vary as $e^{-i\omega t}$; an index is $n + ik$ with $k > 0$ absorbing
  ({doc}`solid`).
- The normal wavevector in medium $j$ is $k_0\kappa_j$, $\kappa_j = (n_j^2 -
  \sin^2\theta_0)^{1/2}$ with $\operatorname{Im}\kappa_j \ge 0$, and its admittance
  $\xi_j = \kappa_j/c_j$, with $c_j = 1$ for s (the transverse electric field) and
  $n_j^2$ for p (the transverse magnetic field).
- One interface reflects $r_{ij} = (\xi_i - \xi_j)/(\xi_i + \xi_j)$ and transmits
  $t_{ij} = 2\xi_i/(\xi_i + \xi_j)$. **In this convention $r_p = -r_s$ at normal
  incidence**: $r_p$ is the ratio of the reflected to the incident magnetic field.
  Texts that define $r_p$ with the electric field, or with the angles of refraction,
  have the opposite sign at normal incidence; the powers are the same.
- $R = \lvert r\rvert^2$, $T = \lvert t\rvert^2\operatorname{Re}\xi_{m+1}/
  \operatorname{Re}\xi_0$ and $A = 1 - R - T$. For a free-standing film $T = \lvert
  t\rvert^2$, and $t$ is also the ratio of the electric fields for both polarisations.
  `unpolarized` returns the mean of the s and p powers.
- `relative_transmission` is $t\,e^{-ik_0\cos\theta_0 D}$, $D$ the total thickness: the
  transmission against the same thickness of vacuum, which is what a propagation code
  multiplies a spectral amplitude by. `ln_transmittance` stays finite where $T$
  underflows.

## How it is computed

The stack's amplitudes are defined by the Airy recursion, from the exit side inwards
(OEP 10, section 4.5). They are computed in an equivalent admittance form, written
with functions that are entire in $\kappa_j^2$:

$$
Y_j = \frac{\tfrac12(1+E_j)\,Y_{j+1} - i(\kappa_j^2/c_j)k_0d_j\psi_j}
           {\tfrac12(1+E_j) - i c_j k_0 d_j\psi_j Y_{j+1}}, \qquad
r = \frac{\xi_0 - Y_1}{\xi_0 + Y_1},
$$

with $Y_{m+1} = \xi_{m+1}$, $E_j = e^{2i\phi_j}$, $\phi_j = k_0\kappa_jd_j$ and
$\psi_j = (E_j - 1)/(2i\phi_j)$; $t$ is the product of the layers' denominators. Two
properties follow:

- **Only decaying exponentials appear**, so a layer of any thickness is finite. The
  product of characteristic matrices overflows once a layer's amplitude exponent passes
  about 700; this form gives the single interface's reflectance there.
- **Nothing is divided by $\kappa_j$**, so a layer's critical angle ($\kappa_j = 0$,
  where the recursion is 0/0) is an ordinary point. A transparent film of index 1/2 and
  thickness $\lambda/4$ at $\sin\theta_0 = 1/2$ transmits $1/[1 + (k_0 d\,\xi_0
  c/2)^2]$: 0.6836963 (s) and 0.9718977 (p). The sensitivities are finite there too. At
  the critical angle of the substrate, $\xi_{m+1} = 0$, $T = 0$ and the sensitivities
  have the square-root singularity of total reflection.

Verification (TC-1119): Fresnel's equations, the Airy formula, $R + T = 1$ for real
indices, reciprocity, a quarter-wave layer and Brewster's angle; 1000 random absorbing
stacks against a characteristic-matrix product (at most $2\times10^{-15}$ apart); the
critical angle and its neighbourhood against 50-digit matrices; the thin-absorber limit.

## Sensitivities and uncertainty

`result.sensitivities.inputs` gives, for every input, the derivatives of $\ln T$, $R$
and the phase of the relative transmission (rad). The inputs are each layer's thickness
(`thickness/<i>`, per m, the first layer 0) and the real and imaginary parts of each
model's index (`n/<model>`, `k/<model>`). A model used by several layers (the oxide on
both faces) is one input: its sensitivities add. They are exact derivatives of the same
form, checked against finite differences.

`result.uncertainty` combines them with the inputs' standard uncertainties, taken as
independent (OEP 10, section 4.7):

$$
u^2(X) = \sum_i \Bigl(\frac{\partial X}{\partial q_i}\Bigr)^{2} u^2(q_i).
$$

- A thickness's uncertainty is the caller's: it belongs to the foil.
- An index's uncertainty is optmat's, per model and interval, of one of three kinds
  ({func}`~optmat.solid.films.index_uncertainty`): `stated` (the source's own),
  `spread` (half the range between the model and the other curated sources, labelled
  as a spread) or `none`.
- **The combined uncertainty is returned only where every input that matters has
  one.** Otherwise it is NaN; the components (sensitivity times uncertainty, signed)
  are still returned, and `unquantified` lists the inputs without one. An input with
  no first-order effect (the index of a layer of zero thickness) contributes zero.

The figure is first order. For the 200 nm aluminium foil with 5 ± 3 nm of oxide, the
linear term agrees with a direct evaluation at the ends of each range to 0.7 % for the
aluminium index and 5 % for the oxide thickness. It does not for ± 5 nm of the metal:
$\ln T$ oscillates with the thickness at the fringe period $\lambda/2n$ (13 to 90 nm
between 16 and 50 eV), and at 30 and 50 eV the linear term is twice the direct change.
Where a thickness's uncertainty is a sizeable fraction of $\lambda/4n$ and fringes are
visible, evaluate the stack at the ends of the range instead.

## The materials

| Material | Model | Range | Index uncertainty (TC-1120) |
|---|---|---|---|
| Aluminium | `table/Al` | 0.79 nm-200 µm | spread to 95 nm (against the DESY report): n to 0.7 %, k 0.6-4 % from 16 to 50 eV, 9-15 % from 72 to 150 eV; none above |
| Amorphous alumina | `table/Al2O3_amorphous` | 0.77-207 nm | none |
| Gold | `table/Au` | 3.5 nm-12.4 µm | spread 3.5-25 nm; stated 25-70 nm (Werner et al., about 3 % in n); spread 70-124 nm; none above |
| Silver | `table/Ag` | 4.1 nm-12.4 µm | none 4.1-25 nm; stated 25-70 nm; spread 70-124 nm; none above |
| Copper | `table/Cu` | 3.1 nm-55.6 µm | none 3.1-17.5 nm; spread 17.6-124 nm; none above |
| Fused silica | `fit/SiO2` | 24.8 nm-125 µm | none (the fit's covariance is its parameters', not the model's) |
| Silicon | `fit/Si` | 31 nm-143 µm | none (as for silica) |

The metals' tables and their sources are on {doc}`metals`; silica and silicon on
{doc}`silica` and {doc}`silicon`. A stack evaluated outside a model's range warns
(`ModelRangeWarning`) and says where in `result.outside`.

**Amorphous alumina** (TC-1117) is one source, the DESY report's table of an evaporated
film, 6 to 1600 eV. Its status is `untested`: it states no uncertainty and no density,
it is a composite of the report's measurements and others it collected, and its use for
an oxide grown in air on a foil is an assumption. It prints n to three decimals, so
above about 300 eV $1 - n$ is resolved to 0.001 only. Between the Al L and O K edges it
is 0.7 to 1.2 times the index of the aluminium and oxygen scattering factors at 3.96
g/cm³ (the density Henke et al. use for Al2O3).

A second film is held as datasets, not as a model (TC-1211): Sinha et al. (2016),
Table I, a reactively sputtered film 24 nm thick of density 2.93 g/cm³, not
stoichiometric, measured by reflectance at 21 energies from 62 to 207 eV, with no
uncertainty stated (`sinha_2016/delta_Al2O3`, `sinha_2016/k_Al2O3`). Its $\delta$ is
4 to 40 % below the DESY report's $1 - n$ at every energy, and its k differs from the
report's by -13 to +42 %. Against the scattering factors at its own density it is
-4 to +30 % in $\delta$ and -8 to +34 % in k away from the Al L edge. The two films
differ in preparation, density and composition. So the second measurement tests no
interval of `table/Al2O3_amorphous`. Between 62 and 207 eV an amorphous alumina layer's
index depends on the film by tens of per cent.

## Aluminium's oxide

Aluminium carries amorphous alumina on every face exposed to air, and its thickness
depends on the exposure, not on the metal. **There is no default** (OEP 10, Q7;
TC-1121): a stack whose aluminium has a face exposed to vacuum is refused unless an
oxide layer is stated there. Zero thickness is a statement and is accepted.

```python
from optmat.solid.films import Layer, Stack, metal_after_oxidation

none = Layer("table/Al2O3_amorphous", 0.0)
Stack([none, Layer("Al", 200e-9), none])  # the bare foil, stated
Stack([Layer("table/Al2O3_amorphous", 4e-9), Layer("Al", 100e-9)], substrate="SiO2")
```

The thicknesses reported in the sources in hand:

| Source | Oxide per face |
|---|---|
| Hunter (1982), review | "30-40 Å" for the natural oxide; a measured 80 nm film against 4 nm on both surfaces |
| Harth et al. (2017) | 2 to 8 nm, citing a work not in hand; 5 ± 3 nm assumed |
| Higuet et al. (2011) | a measured 200 nm filter against 5 nm on each side |

{func}`~optmat.solid.films.surface_layer` returns them with their pages. An oxide
consumes metal: a layer of thickness $d$ replaces $d \cdot 2N_\mathrm{Al_2O_3}/
N_\mathrm{Al}$ of metal, with $N$ the number densities of formula units and atoms.
{func}`~optmat.solid.films.metal_after_oxidation` and
{func}`~optmat.solid.films.metal_before_oxidation` convert a foil's nominal thickness,
with densities the caller gives: the density of a grown oxide is not curated.

## The filter and the exponential law

The usual filter formula is $T = \exp(-\sum_j 4\pi k_j d_j/\lambda\cos\theta_0)$. It
is the stack's limit when $\lvert n_j - 1\rvert \ll 1$ and reflections are negligible.
For a free-standing 200 nm aluminium foil, from `table/Al`, the law over the stack is
1.64 at 16 eV, 1.09 at 20 eV and 1.01 at 30 eV: below about 30 eV the foil reflects and
its faces interfere ({ref}`gallery <sphx_glr_auto_gallery_solids_plot_filter_transmission.py>`).
The expansion behind the law is in $(n - 1)/\cos^2\theta_0$, so it degrades towards
grazing incidence.

## Mirrors at grazing incidence

A mirror is a stack whose substrate is the mirror's material. optmat uses the exact
form. Henke et al.'s mirror tables (Table III) come from small-angle equations; for
alumina these differ from the exact form by up to 4 % at 400 mrad from 72 to 183 eV
and by less than 0.01 % above 1.5 keV. The printed tables of nine mirrors are held as
`reflectance` datasets, `henke_1993/reflectance_<material>`: carbon, aluminium, copper
and gold (TC-1118), and beryllium, silica, nickel, molybdenum and platinum (TC-1210).
They are checks of the scattering factors and the equations, never fitted. Henke et
al.'s aluminium oxide table is not extracted.

Recomputed from the held scattering-factor files at each mirror's printed density, the
tables agree to a median of 0.05 to 0.7 %. They differ most at the line energies next
to an absorption edge of the mirror's own element. For nickel, at 851.5 eV, 1.2 eV
below its L3 edge, they differ by up to a factor of 6; for molybdenum at 2622.4 eV,
between its L3 and L2 edges, by 92 %. Below a few keV the files differ by up to tens of
per cent for gold and platinum, across their N and M edges. With the factors the paper
prints, those rows agree to about 1 %, so the files are a revision of the factors and
the print is consistent with the paper (TC-1210). Near an edge, a scattering-factor
reflectance carries the files' uncertainty, which is not stated. The
{ref}`gallery <sphx_glr_auto_gallery_solids_plot_grazing_mirror.py>` compares a
beryllium mirror from the untested `henke/Be` with the printed table.

## What is not modelled

- **Roughness.** Every interface is sharp; no roughness parameter exists, and none is
  applied (OEP 10, section 4.6). A graded interface can be built as thin layers.
- **Contamination**, such as the carbon that grows on optics under extreme-ultraviolet
  light: it would be a stated layer, but no source for it is curated.
- **The density of a film.** The tabulated indices are those of their samples; a film
  of another density is not rescaled. Only scattering-factor layers take a density
  (below).
- **The oxide of other metals**, and of silicon: only aluminium's is in the film data.
- **Anisotropic layers** are refused.

## Filter materials from scattering factors

Zirconium, silicon, tin, indium, titanium, beryllium, carbon and silicon nitride have
no measured optical constants in optmat in the extreme ultraviolet (OEP 10, phase 4).
For them the registry holds **scattering-factor models**, `henke/<material>`
({mod}`optmat.solid.models.scattering`): the index of independent atoms,
$n + ik = 1 - r_e\lambda^2\sum_q N_q(f_{1q} - if_{2q})/2\pi$, from the CXRO files of
Henke et al.'s factors, the atom masses of their Table I (TC-1150) and a mass density.
A compound is the sum of its atoms at a stated composition (silicon nitride as
stoichiometric Si3N4; a deposited film's hydrogen and stoichiometry are the caller's).

**The density is required** (OEP 10, Q9). The index is linear in it, a film's is not
the bulk value, and for reflection it is not interchangeable with the thickness
($\theta_c \propto \sqrt{N}$). A scattering-factor layer therefore takes
`mass_density` (kg/m³), and any other layer refuses one. `"bulk"` takes the curated
bulk density where one is held, and is refused where none is:

| Model | Bulk density | Source |
|---|---|---|
| `henke/Si` | 2329 kg/m³ | franta_2013 (crystalline silicon's atom density, Table 1) |
| `henke/Be` | 1850 kg/m³ | the density Henke et al.'s beryllium mirror assumes (Table III) |
| `henke/C` | 2000 kg/m³ | the same, carbon |
| `henke/Al` | 2700 kg/m³ | the same, aluminium |
| `henke/Zr`, `henke/Sn`, `henke/In`, `henke/Ti`, `henke/Si3N4` | none | no citable source is held (TC-1151) |

```python
from optmat.solid.films import Layer, Stack

zr = Layer("henke/Zr", 200e-9, mass_density=6500.0)  # the film's density, stated
be = Layer("henke/Be", 1e-6, mass_density="bulk")
Stack([zr]).amplitudes(13.5e-9, warn=False).transmittance
```

A model without a curated density cannot be evaluated alone either; give it one with
`with_parameters(mass_density=...)`. The density enters the layer's model, its label
and the stack's identity.

**Where a scattering-factor index holds.** Nowhere by default (OEP 10, section 4.7 and
Q11). Independent atoms fail near absorption edges and in the valence region; for
aluminium the index is wrong by tens of per cent from 40 to at least 100 eV. A
`henke/<material>` model is qualified only in the intervals where it agrees with
measured constants of the same material, in both $n$ and $k$, within their stated or
spread uncertainty
({func}`~optmat.solid.films.scattering_factor_qualification`: at the file's energies,
runs of agreement at least 10 % wide in energy). Elsewhere every evaluation warns
(`ModelRangeWarning`) and `result.outside` is true. Of the models held:

- `henke/Al`, the worked case, agrees with `table/Al` within its spread from 277 to 325
  eV, 618 to 984 eV and 1032 to 1542 eV, and is `comparison` there (TC-1152); `table/Al`
  remains aluminium's model.
- Every other model is `untested`, qualified nowhere: no measured constants of
  zirconium, tin, indium, titanium, beryllium, amorphous carbon or silicon nitride are
  curated, and none of silicon at or above its L edge (`fit/Si` reaches 40 eV, with no
  index uncertainty).
- **Tin and indium are qualified nowhere in their pass bands**, which lie below about
  30 eV, where scattering factors cannot be used. Nor is aluminium below its L edge, or
  silicon below its own. These filters need measured optical constants
  ({doc}`wanted`).

**Polyimide** (`table/polyimide`, TC-1153) is measured: Wolf, Birken and Kunz's
transmittance of one film of Hitachi's PIQ 13, about 290 nm thick, 40 to 1350 eV (their
Table 3). Its status is `untested`: one source, whose errors (4 to 13 %, more at the
edges) are stated in the text only, at a few energies. Below 50 to 70 eV their
Kramers-Kronig input was joined to Arakawa et al.'s Kapton data scaled by 0.923. Two
printed cells of Im $\epsilon$ (51.58 and 1096.0 eV) are left out as likely misprints.
Against the sum of Kapton's atoms (C22H10N2O5, the composition the paper assumes) at the
paper's 1.40 g/cm³, the measurement agrees to 2.3 % in $1 - \operatorname{Re}\epsilon$
and 3.3 % in $\operatorname{Im}\epsilon$ from 560 to 1350 eV, inside the paper's errors.
Below the carbon edge it differs by up to 11 %, more than the 2 to 8 % stated, and at
the edge by 38 %.
