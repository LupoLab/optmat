# OEP 14 — Measured birefringence, and crystal axes modelled as a pair

| | |
|---|---|
| **OEP** | 14 |
| **Title** | Measured birefringence, and crystal axes modelled as a pair |
| **Author** | Chris Brahms |
| **Drafting agent** | Opus 5.6 |
| **Status** | Draft |
| **Review status** | Not reviewed |
| **Reviewers** | — |
| **Type** | Feature |
| **Created** | 2026-12-29 |
| **Resolution** | — |
| **Requires** | [OEP 1](archive/oep-0001-propagation-interface.md): model identity, digests and overrides |
| **Supersedes** | — |
| **Superseded-by** | — |
| **Implementation** | — |
| **Manual pages** | — |

## Part I — Proposal

### 1. Abstract

The retardation of a waveplate or a birefringent delay plate depends on the difference of
two refractive indices. In quartz that difference has been measured directly to about
1e-6, some ten times better than subtracting the two indices of the prism papers gives it.
optmat can store neither the measurement nor a model that uses it. This OEP proposes:
- a curated quantity, `birefringence`, with its sign and reference medium defined;
- a **paired model**, which gives one axis as another axis's model plus a fitted
  birefringence;
- two helper functions for the phase and group birefringence of any curated crystal;
- crystalline quartz as the first material.

Success is judged by whether quartz's two models return the measured birefringence within
its stated accuracy, and predict birefringence data held out of the fit.

### 2. Motivation and scope

**The use.** Waveplates, polarisers, birefringent delay plates and pulse-stacking crystals
are designed from the birefringence. The retardation of a plate of thickness $L$ is
$\Delta n L/\lambda$ waves. In 1 mm of quartz at 589 nm, an error of 1e-5 in $\Delta n$ is
0.017 waves. The same error in the index common to both rays does not change the
retardation at all. The accuracy that matters is that of the difference.

**In scope:**
- the quantity `birefringence` and its conventions;
- the paired model, its fit, its stored record and its identity;
- the helper functions;
- quartz: its ordinary index, its measured birefringence, and a recommended model of each
  ray in the transparent range.

**Not in scope:**
- **Optical rotation.** Quartz rotates the polarisation of light travelling along its
  optic axis. That is a new family of properties and needs its own proposal. The models
  here give the two principal indices only (section 4.5).
- **Group birefringence as a curated quantity.** It is computed from the models. Papers
  that measure only the group value are not curated as `birefringence`.
- **Temperature-dependent models.** The quartz pair is given at one temperature.
- **Index at an angle, walk-off and phase matching,** which solprop derives.
- **Calcite, YVO₄, MgF₂ below 203 nm and α-BBO.** They can use the new quantity. Their
  sources and any published formulas follow the existing recipes.

### 3. Context

**What optmat has:**
- `refractive_index`, with `parameters.axis`, and `thermo_optic_coefficient`
  ({doc}`../data`; TC-319). Nothing holds a difference of two axes. The record
  `dodge_1984` notes MgF₂'s tabulated birefringence as having no quantity.
- Published Sellmeier formulas, one model per axis ({doc}`../solid`), made absolute from
  room air (TC-398, TC-546) or nitrogen (TC-545).
- Recommended pairs for MgF₂, sapphire and BBO ({doc}`../crystals`). Sapphire's two
  formulas were chosen as a pair so that the birefringence comes from one determination
  (TC-651). For BBO, two sources differ by 6–9e-4 in each index but by at most 2.6e-4 in
  the birefringence (TC-1095). Both cases show the need this OEP addresses.
- `SiO2_quartz`, registered with axes `o` and `e`, with no recommended dispersion model.

**Related proposals.** [OEP 9](oep-0009-quadratic-crystals.md) proposes a crystal record
that names the linear model of each axis and gives the whole crystal one digest. A paired
model is an ordinary per-axis model, so it can be named there unchanged. Neither proposal
depends on the other.

**Issues.** None asks for this directly.
- [#28](https://github.com/LupoLab/optmat/issues/28) lists the principal indices of
  uniaxial crystals. This OEP adds quartz's.
- [#24](https://github.com/LupoLab/optmat/issues/24) covers further solids by the existing
  recipe. Quartz is not on its list.
- [#31](https://github.com/LupoLab/optmat/issues/31) collects papers wanted. Carvallo's
  1898 infrared indices of quartz [10] belong there (Q2).

### 4. Theory

#### 4.1 Definition and sign

For two principal axes $a$ and $b$ of a crystal,

$$\Delta n_{ab}(\lambda) = n_a(\lambda) - n_b(\lambda),$$

with both indices absolute, at the same vacuum wavelength and temperature. For a uniaxial
crystal optmat uses $\Delta n = n_e - n_o$. It is positive for quartz and MgF₂, and
negative for calcite, sapphire and both phases of BaB₂O₄.

The order is stored with the data because printed signs cannot be relied on. Dodge
corrects the sign of Chandrasekharan and Damany's MgF₂ values (`dodge_1984`, p. 1982).

#### 4.2 The reference medium

A birefringence is obtained in one of two ways, and both can carry the same factor.

- **From retardation.** A plate of thickness $L$ gives $m$ waves of retardation at vacuum
  wavelength $\lambda_v$: $m\lambda_v = \Delta n L$, with $\Delta n$ absolute. If the
  author inserts the wavelength in air, $\lambda_v/n_\text{air}$, the printed value is
  $\Delta n/n_\text{air}$.
- **From two prism indices relative to air.** Each is $n/n_\text{air}$, so their
  difference is again $\Delta n/n_\text{air}$.

In both cases

$$\Delta n = n_\text{air}\,\Delta n_\text{printed}.$$

With $n_\text{air} - 1 \approx 2.7\times10^{-4}$, this raises quartz's $\Delta n$ of
9.1e-3 by 2.5e-6. That is more than twice the accuracy Smartt and Steel state (1e-6), so
the medium is recorded and cannot be left out. The wavelength itself also moves by
2.8e-4 of its value, which changes $\Delta n$ by about 4e-7 at 434 nm.

For comparison, the same factor changes $n_o$ by 4.2e-4. Adding a relative $\Delta n$ to
an absolute $n_o$ therefore gives a small error. Adding a $\Delta n$ to a relative $n_o$
and calling the result absolute gives a large one. The paired model works only with
absolute quantities.

#### 4.3 The paired model

Let $\epsilon_b = \tilde n_b^2$ be the model of the base axis (for quartz, $o$). The
paired axis is

$$\tilde n_a = \tilde n_b + \Delta n, \qquad \epsilon_a = (\tilde n_b + \Delta n)^2,$$

$$\frac{d\epsilon_a}{d\omega} = 2\tilde n_a\left(\frac{d\tilde n_b}{d\omega} +
\frac{d\Delta n}{d\omega}\right).$$

$\Delta n$ is real, so the paired axis has the base's $k$. The model is therefore limited
to ranges where the base is transparent and dichroism is negligible.

The group birefringence follows from the same functions:

$$\Delta n_g = \Delta n - \lambda\frac{d\Delta n}{d\lambda}.$$

An error in $n_b$ common to both axes cancels in $\Delta n$ and $\Delta n_g$.

#### 4.4 The form of the birefringence

The proposed form is a constant, one ultraviolet and one infrared resonance, with
$\lambda$ the vacuum wavelength:

$$\Delta n(\lambda) = A + \frac{B\lambda^2}{\lambda^2 - C} +
\frac{D\lambda^2}{\lambda^2 - E}.$$

Each index is dominated by one effective resonance on each side of the window, so to first
order their difference has the same shape. $E$ is fixed at the infrared pole of the base
formula and the other four are fitted. This is an interpolation formula. Its terms are not
to be read as oscillators.

**A trial fit** was made to size the design. It used preliminary transcriptions of the
tables, not yet extracted from the group library, and no correction for the medium. Its
numbers must be repeated in Phase 2 and are not data. Shields and Ellis's values were
taken from 22 °C to 20 °C with Macé de Lépinay's formula [3].

| | Fitted to 2.0 µm | Fitted to 2.6 µm |
|---|---|---|
| Smartt & Steel, 13 values: rms / largest | 0.4e-6 / 0.6e-6 | 0.4e-6 / 0.7e-6 |
| Shields & Ellis, fitted range: rms / largest | 2.5e-6 / 5.5e-6 | 3.4e-6 / 14e-6 (2.150 µm) |
| Held out: Macé de Lépinay's formula, 310–430 nm, largest | 7.6e-6 | 1.0e-6 |
| Held out: Chandrasekharan & Damany, 185–302 nm, rms / largest | 7.4e-5 / 1.4e-4 | 3.9e-5 / 6.1e-5 |
| Held out: Shields & Ellis at 2.6 µm | 3.1e-6 | (fitted) |

Four parameters are enough for the two precise sources. Freeing $E$ does not improve the
fit, and the free value (105.0 µm²) agrees with the pole of the published $n_o$ formula
[4] (105.05 µm²). Below 185 nm the form fails by up to 9e-4.

#### 4.5 What the model leaves out

- **Light along the optic axis.** Quartz is optically active. The principal indices
  describe light travelling perpendicular to the axis, as in a waveplate. Near the axis
  the eigenmodes are elliptical and these models do not describe them.
- **Temperature.** Macé de Lépinay's formula gives $d\Delta n/dT$ = −1.1e-6 per K at
  589 nm and −1.9e-6 per K at 2 µm. The 2 K between the two fitted sources moves
  $\Delta n$ by 2–4e-6, more than Smartt and Steel's accuracy, so the fit reduces its data
  to one temperature.
- **Thermal expansion.** Papers often print the change of *retardation* with temperature,
  which includes the plate's expansion. It is not $d\Delta n/dT$ and is not curated as
  such.
- **The specimen.** Natural crystals differ by more than the measurements' accuracy: up to
  9e-4 of $\Delta n$ in Ennos and Opperman [6], and about 3e-3 between two samples in
  Beckers [7]. A model's uncertainty for an arbitrary piece of quartz is therefore of
  order 1e-5, not 1e-6.

### 5. Primary sources and data

None of the quartz sources is a curated record yet. All are in the group library, some
still being processed. "Read" means read from page images during drafting.

| Ref. | What | Use | State |
|---|---|---|---|
| [1] Smartt & Steel 1959, Table II | $\Delta n$, 13 lines, 434–668 nm, 20 °C, ±1e-6 | Fitted | Read |
| [2] Shields & Ellis 1956, Table I | $\Delta n$, 41 values, 0.60–2.60 µm, 22 °C | Fitted | Read |
| [3] Macé de Lépinay 1892 | $\Delta n(\lambda, t)$ formula, 310–688 nm | Temperature reduction; validator | Read. One page prints a sign that its derivation and [6] contradict: a formula correction |
| [4] Bürer & Katzin 1967 | $n_o$ formula, 0.224–3.09 µm, fitted by them to [8] and [9] | Base model | Partly read. Temperature and medium not stated |
| [5] Chandrasekharan & Damany 1968, Table III | $\Delta n$, 150–302 nm | Validator, or fitted above 185 nm (Q3) | Read. Column heading has the sign reversed; one row unusable |
| [6] Ennos & Opperman 1966 | Variation among natural crystals | Uncertainty | Read |
| [7] Beckers 1967, Table I | $\Delta n$ of two samples, 41–43 °C | Uncertainty; validator | Read |
| [8] Martens 1901 | $n_o$ and $n_e$, 185 nm to visible, 18 °C | Checks the base; validator | Read. Wavelengths printed to 1 nm only |
| [9] Paschen 1911 | $n_o$, 0.546–3.09 µm, 18 °C | Checks the base | Read |
| [10] Carvallo 1898 | $n_o$ and $n_e$ in the infrared, to 2.17 µm | Would settle Q2 | **Not in hand** |

**A disagreement to resolve.** Shields and Ellis report that beyond 2.0 µm their directly
measured values fall below the difference of the separately tabulated indices, by up to
2–3 % towards 3 µm (p. 265). Those tabulated values rest on Paschen and Carvallo to
2.17 µm. Shields and Ellis found no source for the extraordinary index at 2.5 and 3.0 µm.

The trial fit bears on this. Fitted only up to 2.0 µm, it predicts their values to 2.6 µm
within about 3e-6. This shows that their data are smooth, not that they are right.

**Uncertainty.**
- Smartt and Steel state ±1e-6.
- Shields and Ellis state none for $\Delta n$. Their plate thicknesses vary by up to 4e-4
  (0.002 of 5.195 mm) and 7e-4 (0.003 of 4.478 mm) of their values, which is 3–6e-6 in
  $\Delta n$ and common to every value from one plate. The fit gives this source an offset
  or scale with that prior, as the silica fit does for its prisms.
- The pair states two uncertainties: that of the fit, and that of the specimen.

**Vocabulary.** One new quantity in the existing `refractive` family, dimensionless:

`birefringence`: the phase birefringence $n_a - n_b$ of two principal axes of a solid.
- `axes`, required: the ordered pair, `["e", "o"]` for $n_e - n_o$.
- `index_medium`, required: `vacuum` or `air`, as for formulas, with the air's state.
- `temperature_k`, where stated.

A printed value whose sign contradicts its axes is corrected by an erratum.

### 6. Proposed interface

```text
from optmat.solid.models.registry import default_model
from optmat.solid.birefringence import birefringence, group_birefringence

n_o = default_model("quartz", "o")   # the published formula, made absolute
n_e = default_model("quartz", "e")   # the paired model, fit/SiO2_quartz_e

birefringence("quartz", 800e-9)          # n_e - n_o, absolute, signed
group_birefringence("quartz", 800e-9)
birefringence("MgF2", 800e-9)            # works for every crystal with both axes
```

- `birefringence(material, wavelength, axes=("e", "o"))` and `group_birefringence` take
  the real parts of the two recommended models. Wavelengths are in m, in vacuum.
  - For a biaxial crystal `axes` is required.
  - An isotropic material is refused with an `ArgumentError`.
  - Each model warns outside its own range, as now.
- The paired model is an ordinary `Model`: permittivity, derivative, group index, GVD,
  range, citation and status, with nothing new for solprop to learn.
- Its qualified range is the overlap of the base's range and the birefringence's.
- Its identity includes the base model's digest and the birefringence coefficients.
  Changing either changes the digest.
- `with_parameters` accepts the birefringence coefficients and the base model. Overriding
  the base of one axis does not change the other axis's own model. The documentation says
  so, and OEP 9's crystal record is where both would be held together.

### 7. Implementation strategies

**Where the pair comes from:**

| Option | For | Against |
|---|---|---|
| **A. Base model plus fitted $\Delta n$ (recommended)** | Uses each measurement for what it measures best. Keeps a published $n_o$. Small, linear in three of four parameters | A new model class |
| B. Joint fit of both rays to indices and birefringence | One consistent fit, with correlated uncertainties | Refits $n_o$ from 1901–1911 data whose medium must be inferred. $\Delta n$ is still a small difference of two large terms |
| C. Tabulate $n_o + \Delta n$ and fit a Sellmeier formula | No new class | Derived values stored as data. The link to the measurement is lost |
| D. Two published formulas | Nothing new | No published quartz pair found reaches the accuracy of [1] |

**Layout.** Everything is in `optmat.solid`:
- the class in `optmat.solid.models.paired`, the helpers in `optmat.solid.birefringence`;
- the configuration in `data/solid/fits/SiO2_quartz_e.toml`: base model, fitted and
  held-out datasets, temperature and priors;
- the result in `data/solid/models/fitted/`, written by `tools/fit/run_solid.py`.

**Names.** The model is `fit/SiO2_quartz_e`, since optmat fits it. The registry of fitted
models learns to load a second kind of record.

**Data format.** A new quantity needs no change to the source schema: `axes` is a
parameter like any other. Bürer and Katzin's formula has the existing form `n2_sellmeier`,
with its printed constant 1.350041 entered as the terms `1.350041` and `-1`.

**Fit.** Weighted least squares on $\Delta n$, made absolute and reduced to 20 °C, with
the covariance stored and propagated. The cost is negligible. No new dependency.

### 8. Verification and validation

| Check | Compared | Tolerance set by |
|---|---|---|
| Identity of the pair | $n_e - n_o$ of the models against the formula of 4.4 | Rounding |
| Derivatives | $d\epsilon/d\omega$ against a numerical derivative | The difference scheme's error |
| Medium | A synthetic retardation reduced with air and vacuum wavelengths gives one $\Delta n$ | Rounding |
| Sign | Quartz and MgF₂ positive; sapphire and BBO negative | Exact |
| Fitted data | [1] and [2] | Their stated or derived accuracy |
| Held out | Macé de Lépinay's formula, 310–430 nm | Accuracy stated in [3], checked in Phase 2 |
| Held out | Martens' $n_e - n_o$ above 300 nm (trial: rms 9e-6) | His last printed digit |
| Held out | Chandrasekharan & Damany, 185–302 nm, if not fitted | Their wavelength and thickness accuracy |
| Base | Bürer & Katzin's formula against Martens' and Paschen's tables | The rms they state |
| Existing crystals | MgF₂'s helper result against Dodge's printed birefringence column, with the medium factor of 4.2 | The column's last digit |

[1] and Macé de Lépinay are independent measurements, but the temperature reduction of [2]
uses his formula. His validator range (310–430 nm) does not overlap [2].

### 9. Documentation

- {doc}`../data`: the quantity, its sign, and the medium factor.
- {doc}`../solid`: the paired model.
- {doc}`../crystals`: quartz's rows and a section on quartz: sources, temperature,
  specimen variation, the disagreement beyond 2 µm, and the missing optical rotation.
- A gallery example: the retardation and group delay of a quartz plate.

### 10. Compatibility and impact

- No recommended model changes. Quartz gains one, where it has none.
- No stored fit is re-run. The public interface gains one module.
- The three existing uniaxial pairs work with the helpers and are otherwise untouched.
- solprop reads a paired model as any other axis model. Whether it admits quartz as a
  built-in is solprop's decision
  ([solprop #293](https://github.com/LupoLab/solprop/issues/293)).
- Adding optical rotation later does not change these models: they remain the principal
  indices.

### 11. Alternatives considered

- **Keep birefringence in the notes,** as `dodge_1984` does. That loses the best quartz
  data.
- **Store it as `refractive_index_deviation`.** That quantity is a departure from a
  formula at one axis. Using it here would bend its meaning.
- **Store the sign as printed, without the axes.** Section 4.1 shows why this fails.
- **Curate the group birefringence too.** No recommended model needs it yet.

### 12. Phases

1. **The quantity and the helpers.** `birefringence` in the vocabulary, the loader's
   medium handling, the two functions, their tests on MgF₂, sapphire and BBO, and the
   manual. No quartz data.
2. **Quartz.** Records and extraction of [1]–[9], errata, the paired model class, the fit,
   the recommended models and the manual page. Register entries for each source, the
   temperature reduction, the medium of each source, the range and the held-out checks.

Phase 2 needs the sources to be published in the group library, because extraction reads
its verified tables. Phase 1 does not.

### 13. Open questions

- **Q1. The medium of the quartz sources.** Smartt and Steel, and Shields and Ellis, do not
  say whether their wavelengths are in air or vacuum. Recommended: read both as air, the
  usual practice for spectral lines in the visible, and register the inference. The choice
  moves $\Delta n$ by 2.5e-6. To settle in Phase 2.
- **Q2. The long-wavelength limit.** 2.0 µm, where Shields and Ellis agree with the
  tabulated indices, or 2.6 µm, where their data end. Recommended: 2.6 µm if Carvallo [10]
  can be read and the disagreement explained; otherwise 2.0 µm. To settle before
  acceptance or in Phase 2.
- **Q3. The short-wavelength limit.** 310 nm on [1]–[3] alone, or 224 nm (where the base
  formula begins) by also fitting [5] above 185 nm. In the trial, adding [5] left the fit
  to [1] unchanged (0.7e-6 at most) with a residual of 2.4e-5 rms in the ultraviolet.
  Recommended: 224 nm, with the larger ultraviolet uncertainty stated.
- **Q4. The temperature.** The base formula rests on data at 18 °C and the birefringence on
  20 °C. The 2 K changes $n_o$ by about 1e-5 and does not affect $\Delta n$. Recommended:
  label the pair 20 °C, correct $n_o$ only if a dn/dT is curated, and state the
  difference.
- **Q5. The specimen's uncertainty.** One figure for natural and synthetic quartz, or two?
  The sources in hand on variation concern natural crystals.

### 14. References

None of these is yet a curated source record.

1. R. N. Smartt and W. H. Steel, "Birefringence of Quartz and Calcite," *J. Opt. Soc. Am.*
   **49**, 710 (1959). doi:10.1364/josa.49.000710
2. J. H. Shields and J. W. Ellis, "Dispersion of Birefringence of Quartz in the Near
   Infrared," *J. Opt. Soc. Am.* **46**, 263 (1956). doi:10.1364/josa.46.000263
3. J. Macé de Lépinay, "Sur la double réfraction du quartz," *J. Phys. Theor. Appl.*
   (1892). doi:10.1051/jphystap:01892001002300
4. Bürer and Katzin, "Dipole strengths and rotational strengths from dispersion for
   quartz," *J. Inorg. Nucl. Chem.* (1967). doi:10.1016/0022-1902(67)80009-5
5. V. Chandrasekharan and H. Damany, "Birefringence of Sapphire, Magnesium Fluoride, and
   Quartz in the Vacuum Ultraviolet, and Retardation Plates," *Appl. Opt.* **7**, 939
   (1968). doi:10.1364/ao.7.000939
6. Ennos and Opperman, "Birefringence of Natural Quartz," *Appl. Opt.* **5**, 170 (1966).
   doi:10.1364/ao.5.000170
7. Beckers, "Variations in the Birefringence of Quartz," *Appl. Opt.* **6**, 1279 (1967).
   doi:10.1364/ao.6.001279
8. Martens, "Ueber die Dispersion ultravioletter Strahlen," *Ann. Phys.* (1901).
   doi:10.1002/andp.19013111114
9. F. Paschen, "Über die Dispersion des Quarzes im Ultrarot," *Ann. Phys.* **35**, 1005
   (1911). doi:10.1002/andp.19113401009
10. E. Carvallo, *C. R. Acad. Sci. Paris* **126**, 728 (1898). Not in hand; cited from [2].

## Part II — Implementation record

*No phase has been implemented.*

## Part III — History

- 2026-12-29: Drafted. The tracking issue is not yet opened.
