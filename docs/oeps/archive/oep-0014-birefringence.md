# OEP 14 — Measured birefringence, and crystal axes modelled as a pair

| | |
|---|---|
| **OEP** | 14 |
| **Title** | Measured birefringence, and crystal axes modelled as a pair |
| **Author** | Chris Brahms |
| **Drafting agent** | Opus 5.6 |
| **Status** | Final |
| **Review status** | Reviewed |
| **Reviewers** | Chris Brahms (human); Opus 5.6 (AI) |
| **Type** | Feature |
| **Created** | 2026-12-29 |
| **Resolution** | Accepted 2026-12-31 by Chris Brahms in [#108](https://github.com/LupoLab/optmat/pull/108). Q1–Q4 and Q6 are settled as section 13 records. The figure of Q5 was decided in Phase 3: 3e-3 of Δn for another natural crystal (TC-1284). Final 2027-01-02 by Chris Brahms: all three phases implemented. |
| **Requires** | [OEP 1](oep-0001-propagation-interface.md): model identity, digests and overrides |
| **Supersedes** | — |
| **Superseded-by** | — |
| **Implementation** | Opus 5.6 (AI), for Chris Brahms. Phase 1 in [#110](https://github.com/LupoLab/optmat/pull/110); phase 2 in [#111](https://github.com/LupoLab/optmat/pull/111); phase 3 in [#112](https://github.com/LupoLab/optmat/pull/112) |
| **Manual pages** | {doc}`../../solid` (*Birefringence*, *Paired models*); {doc}`../../the-data/quantities`; {doc}`../../crystals`; {doc}`../../developers/fitting` (*Paired models of crystals*) |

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
- **New models of other crystals.** The helpers serve every crystal with a recommended
  model of each axis, but only quartz gets a paired model here. Section 5 says which of the
  measured birefringences of other crystals are curated, and which stay out.
- **Quartz's second-order response.** A crystal record for quartz ([OEP 9](../oep-0009-quadratic-crystals.md))
  also needs its point group and its quadratic tensor.

### 3. Context

**What optmat has:**
- `refractive_index`, with `parameters.axis`, and `thermo_optic_coefficient`
  ({doc}`../../data`; TC-319). Nothing holds a difference of two axes. Measured or tabulated
  birefringences of MgF₂, calcite, YVO₄ and α-BBO are waiting for a quantity (section 5).
- Published Sellmeier formulas, one model per axis ({doc}`../../solid`), made absolute from
  room air (TC-398, TC-546) or nitrogen (TC-545).
- Recommended pairs for five uniaxial crystals: MgF₂, sapphire, BBO, YVO₄ (TC-1234) and
  calcite (TC-1241) ({doc}`../../crystals`). Sapphire's two
  formulas were chosen as a pair so that the birefringence comes from one determination
  (TC-651). For BBO, two sources differ by 6–9e-4 in each index but by at most 2.6e-4 in
  the birefringence (TC-1095). Both cases show the need this OEP addresses.
  α-BBO has indices but no recommended model (TC-1246).
- `SiO2_quartz`, registered with axes `o` and `e`, with no recommended dispersion model.

**Related proposals.** [OEP 9](../oep-0009-quadratic-crystals.md) is in progress. Its crystal
record, `CrystalBundle`, names the linear model of each axis, holds them at one temperature
and gives the whole crystal one digest. It refuses a model that states another temperature.
A paired model is an ordinary per-axis model and can be named there, provided that both rays
state the same temperature (Q4). This proposal does not need OEP 9's remaining phases.
[OEP 13](../oep-0013-solid-ionisation.md) uses quartz only for ionisation and damage.

**Issues.** None asks for this directly.
- [#28](https://github.com/LupoLab/optmat/issues/28) lists the principal indices of
  uniaxial crystals. This OEP adds quartz's.
- [#24](https://github.com/LupoLab/optmat/issues/24) covers further solids by the existing
  recipe. Quartz is not on its list.
- [#31](https://github.com/LupoLab/optmat/issues/31) collects papers wanted. Carvallo's
  1898 infrared indices of quartz [10] belong there (Q2). They are not the paper on calcite
  from the same year that {doc}`../../wanted` lists.

### 4. Theory

#### 4.1 Definition and sign

For two principal axes $a$ and $b$ of a crystal,

$$\Delta n_{ab}(\lambda) = n_a(\lambda) - n_b(\lambda),$$

with both indices absolute, at the same vacuum wavelength and temperature. For a uniaxial
crystal optmat uses $\Delta n = n_e - n_o$. In the visible it is positive for quartz, MgF₂
and YVO₄, and negative for calcite, sapphire and both phases of BaB₂O₄. The sign can change
with wavelength: BBO's recommended pair crosses zero at 4.63 µm (TC-1095).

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

Ghosh used this form for the birefringence of quartz and calcite ([15], Eq. 3).
Each index is dominated by one effective resonance on each side of the window, so to first
order their difference has the same shape. $E$ is fixed at the infrared pole of the base
formula and the other four are fitted. This is an interpolation formula. Its terms are not
to be read as oscillators.

**A trial fit** was made to size the design. It used preliminary transcriptions of the
tables, not yet extracted from the group library, and no correction for the medium. Its
numbers must be repeated in Phase 3 and are not data. The second review repeated it
independently, with the same conclusions.

- Fitted: Smartt & Steel (weight 1e-6) and Shields & Ellis (3e-6, about their scatter).
- Shields & Ellis's values were taken from 22 °C to 20 °C with Macé de Lépinay's formula
  [3], and given a common scale factor with a prior of 5e-4 for the plate's thickness.
- Their value at 2.150 µm was excluded. The page prints 8.050, where its neighbours want
  about 8.037 (all in units of 1e-3): a suspected misprint, to be registered.
- [5] was fitted above 185 nm in the last column only (weight 2.5e-5).

Each cell gives the rms and the largest residual, in units of 1e-6.

| | [1] + [2] to 2.0 µm | [1] + [2] to 2.6 µm | [1] + [2] to 2.0 µm + [5] |
|---|---|---|---|
| Smartt & Steel, 13 values | 0.4 / 0.8 | 0.5 / 1.0 | 0.4 / 0.9 |
| Shields & Ellis, fitted part | 2.4 / 5.4 | 2.5 / 5.8 | 2.4 / 5.4 |
| Held out: Shields & Ellis, 11 values, 2.05–2.60 µm | 4.9 / 7.3 | (fitted) | 5.1 / 7.5 |
| Held out: Macé de Lépinay's formula, 310–430 nm | 0.8 / 1.4 | 3.8 / 8.9 | 1.8 / 3.1 |
| Held out: Martens, 10 values, 224–300 nm | 22 / 52 | 52 / 115 | 14 / 24 |
| Chandrasekharan & Damany, 10 values, 192–302 nm | 50 / 84 (held out) | 140 / 250 (held out) | 23 / 57 (fitted) |

Martens' values are taken at the wavelengths of his Table 1 (section 5).

What it shows:
- Four parameters hold the two precise sources in the visible and to 2.0 µm.
- Against Macé de Lépinay's 16 *measured* lines, taken from 0 °C to 20 °C, the first fit
  gives 1.2 rms and 2.8 largest. For the 11 lines below 434 nm, outside the fitted range,
  it gives 1.1 and 2.7.
- The ultraviolet is weakly constrained without [5]: the first two fits differ by 6e-5 at
  224 nm. The result there also depends on the treatment of [2]. Without the scale factor
  the largest deviation from Macé de Lépinay's formula is 6.6, not 1.4.
- Below 185 nm the form fails, by up to several 1e-4.

**The adopted configuration.** The trial was then repeated as the fit is now specified
(section 7): everything absolute and at 18 °C, [1] and [2] to 2.0 µm and [5] fitted, and a
scale factor for [5] too, with a prior of 1e-3 for its thickness, printed as 0.498 mm. The
fitted data keep residuals of 0.4 / 0.9 ([1]), 2.4 / 5.4 ([2]) and 17 / 45 ([5]). The scale
factor of [5] comes out at 1.1e-3.

Each held-out source is compared twice: as it stands, and after one scale factor for its
crystal, with a prior of 3e-3 for the specimen (section 4.5). Units are 1e-6.

| Held out | As it stands, rms / largest | Scale factor | After it, rms / largest | Stated error |
|---|---|---|---|---|
| Macé de Lépinay, 11 lines below 434 nm | 1.1 / 1.8 | −0.1e-3 | 0.4 / 0.7 | 1 |
| Bréhat et al., without 578 nm | 3.8 / 5.9 | +0.4e-3 | 2.0 / 2.7 | 2 |
| Nagib et al., 33 rows | 6.6 / 13 | +0.4e-3 | 5.6 / 16 | 6 |
| Martens, 224–300 nm | 15 / 30 | 0.0e-3 | 15 / 30 | 14 (two last digits) |
| Martens, above 300 nm | 8.7 / 19 | −0.3e-3 | 8.1 / 17 | 14 (two last digits) |
| Gifford, 226–300 nm, without 244.6 nm | 18 / 27 | +0.9e-3 | 15 / 16 | 10 |
| Gifford, above 300 nm | 8.2 / 15 | +0.1e-3 | 8.2 / 15 | 10 |

The error given for Macé de Lépinay is Bréhat et al.'s account of his precision ([11],
p. 228); his own statement is to be read in Phase 3.

#### 4.5 What the model leaves out

- **Light along the optic axis.** Quartz is optically active. The principal indices
  describe light travelling perpendicular to the axis, as in a waveplate. Near the axis
  the eigenmodes are elliptical and these models do not describe them.
- **Temperature.** Macé de Lépinay's formula gives $d\Delta n/dT$ = −1.1e-6 per K at
  589 nm and −1.9e-6 per K at 2 µm, the second an extrapolation: his data end at 688 nm.
  The 2 K between the two fitted sources moves
  $\Delta n$ by 2–4e-6, more than Smartt and Steel's accuracy, so the fit reduces its data
  to one temperature, and the correction carries its own uncertainty.
  - De Nicola et al. [16] give −1.01e-6 per K at 632.8 nm and 25 °C, 12 % smaller than the
    formula there. Micheli's prism values [17] give −1.04e-6 at 589 nm (mean 61 °C), 15 %
    smaller, but only −0.6e-6 at 231 nm, half of the formula.
  - Over the 2 to 4 K of the reduction these differences are 0.7e-6 or less in the visible and
    2e-6 or less at 231 nm. Towards 2 µm nothing checks the formula.
- **Thermal expansion.** Papers often print the change of *retardation* with temperature,
  which includes the plate's expansion. It is not $d\Delta n/dT$ and is not curated as
  such.
- **The specimen.** Natural crystals differ by more than the measurements' accuracy: up to
  9e-4 of $\Delta n$ in Ennos and Opperman [6], and about 3e-3 between two samples in
  Beckers [7]. A model's uncertainty for an arbitrary piece of quartz is therefore
  1–3e-5, not 1e-6. Smartt and Steel used each plate's minimum thickness, which gives the
  largest birefringence (p. 710), so their values lean towards a perfect crystal. The one
  synthetic plate in hand is that of [5].

### 5. Primary sources and data

All sources but [10] are published in the group library. [8], [14] and [17] already have
records, `martens_1901`, `gifford_1902` and `micheli_1902`, which hold calcite only. Phase 3
extends those records and their extraction scripts with the quartz tables. The others are
new. "Read" means read from page images during drafting.

| Ref. | What | Use | State |
|---|---|---|---|
| [1] Smartt & Steel 1959, Table II | $\Delta n$, 13 lines, 434–668 nm, 20 °C, ±1e-6 | Fitted | Read |
| [2] Shields & Ellis 1956, Table I | $\Delta n$, 41 values, 0.60–2.60 µm, 22 °C | Fitted | Read |
| [3] Macé de Lépinay 1892 | Table of 16 measured lines, 310–688 nm, at 0 °C, with each line's temperature coefficient; formula $\Delta n(\lambda, t)$ | Validator; temperature reduction | Read. The formula on p. 30 prints a sign in its temperature term that the one on p. 31 and [6] contradict: a formula correction. Wavelengths and indices are relative to air at 0 °C and normal pressure (p. 24), so the factor of 4.2 is 1.000292 |
| [4] Bürer & Katzin 1967 | $n_o$ formula, 0.224–3.09 µm, fitted by them to [8] and [9] | Base model | Partly read. Temperature and medium not stated (Q6). Rms of the fit 0.93e-5 |
| [5] Chandrasekharan & Damany 1968, Table III | $\Delta n$, 150–302 nm | Fitted from 192 nm, its first usable row above 185 nm (Q3) | Read. A synthetic plate, 0.498 mm thick, at "room temperature". Column heading has the sign reversed; one row unusable |
| [6] Ennos & Opperman 1966 | Variation among natural crystals | Uncertainty | Read |
| [7] Beckers 1967, Table I | $\Delta n$ of two samples, 41–43 °C | Uncertainty; validator | Read |
| [8] Martens 1901 | $n_o$ and $n_e$, 185 nm to visible, 18 °C | Checks the base; $n_e - n_o$ is the ultraviolet validator | Read. The index table names its lines by whole nanometres; the wavelengths are those of his Table 1 (p. 610), as for calcite (TC-1237). Relative to air (p. 611) |
| [9] Paschen 1911 | $n_o$, 0.546–3.09 µm, 18 °C | Checks the base | Read |
| [11] Bréhat et al. 1999, Table 4 | $\Delta n$ "in air", 435.8, 546.1, 578 and 632.8 nm, ±2e-6 | Validator | Text layer read. Natural quartz. Within 6e-6 of the trial fit at three lines; 1.2e-5 high at 578 nm |
| [12] Nagib et al. 2003 | $\Delta n$, 371–794 nm, 23 °C, ±6e-6 | Validator: the measured rows only, not the interpolated ones | Text layer read |
| [13] Maillard 1971 | $\Delta n$ = 0.00659 at 3.391 µm and 0.00642 at 3.508 µm, both ± 2e-5 | Bears on Q2; the trial formula extrapolates to 0.00666 and 0.00648 | Text layer read. Finds his values consistent with [2] up to 2.6 µm |
| [14] Gifford 1902 | $n_o$ and $n_e$, 226.5–795 nm, 15 °C | Checks the base; $n_e - n_o$ is a validator | Text layer read. The line at 244.586 nm is set aside: its $n_o$ is 6e-4 from the formula, as it is for calcite (TC-1239) |
| [16] De Nicola et al. 1994 | $d(n_e - n_o)/dT$ at 632.8 nm, 25–300 °C; the expansion they use, 13.6e-6 per K at 20 °C | Checks the temperature reduction | Text layer read. The expansion is quoted from a handbook |
| [17] Micheli 1902, Table 7 | $dn_o/dT$ and $dn_e/dT$, 202–643 nm, mean 61 °C | Checks the temperature reduction | Text layer read |
| [10] Carvallo 1898 | $n_o$ and $n_e$ in the infrared, to 2.17 µm | Bears on Q2 | **Not in hand** |

**A disagreement to resolve.** Shields and Ellis report that beyond 2.0 µm their directly
measured values fall below the difference of the separately tabulated indices, by up to
2–3 % towards 3 µm (p. 265). Those tabulated values rest on Paschen and Carvallo to
2.17 µm. Shields and Ellis found no source for the extraordinary index at 2.5 and 3.0 µm.

They offer an explanation. Near the absorption band at 3 µm their measured value may not
be the birefringence alone, but a combination of it with a second value, as they had seen
in ice (p. 265). They leave the cause open.

The trial fit bears on this only in part. Fitted up to 2.0 µm, it predicts their later
values to 7e-6, with residuals of one sign. Their data are therefore smooth, and far
closer to the formula than the 2–3 % in dispute, but that does not show they are right.

**Uncertainty.**
- Smartt and Steel state ±1e-6.
- Shields and Ellis state none for $\Delta n$. Two sources can be derived (p. 263):
  - thickness: up to 4e-4 (0.002 of 5.195 mm) and 7e-4 (0.003 of 4.478 mm) of $\Delta n$,
    or 3–6e-6. This is a scale factor. Table I does not say which plate gave which value,
    so the fit uses one factor for the table;
  - wavelength: minima located to 0.001 µm, or 1.5e-5 at 0.6 µm and 3e-6 at 2.6 µm for a
    single minimum. The table scatters less than that, so its values are presumably
    smoothed and their errors correlated.
- The temperature reduction of [2] is given an uncertainty of its own.
- The pair states two uncertainties, kept apart in the model's record (section 6):
  - **the fit's:** its covariance combined with a systematic floor. The covariance alone is
    too small: 0.3e-6 at 589 nm and 8e-6 at 224 nm in the trial, where the held-out data
    scatter by 15e-6 and single values of [5] miss by up to 45e-6. The floor is set in Phase 3
    from the residuals. The trial suggests about 3e-5 below 0.31 µm, 2e-6 to 0.43 µm,
    1e-6 to 0.7 µm and 3e-6 to 2.0 µm;
  - **the specimen's:** a relative term, a fraction of $\Delta n$ (Q5).

**Birefringence of other crystals.** Several records on `main` wait for this quantity.

| Data | Now | Here |
|---|---|---|
| MgF₂, Dodge's column | In the notes of `dodge_1984` | Phase 1, `use = "check"`: it is computed from his formulas, not measured |
| Calcite, Smartt & Steel [1], Table IV | Typed into a test (TC-1241) | Phase 3, with the quartz table; the test then reads the record |
| MgF₂ and sapphire, [5], Tables I and II | Not curated (TC-1244) | Phase 3, with the quartz table. MgF₂'s heading has the sign reversed too |
| YVO₄, Luo et al. | Not curated (TC-1235) | Out: the fringe order is open |
| α-BBO, values listed by Zhou et al. | Not curated (TC-1245) | Out |
| A joint fit of MgF₂ below 203 nm | Open (TC-1244) | Out; the data of [5] make it possible |

The $n_e$ of `laporte_1983` was deduced from a measured birefringence, so it is no
independent check of one.

**Vocabulary.** One new quantity in the existing `refractive` family, dimensionless:

`birefringence`: the phase birefringence $n_a - n_b$ of two principal axes of a solid.
- `axes`, required: the ordered pair, `["e", "o"]` for $n_e - n_o$. The loader checks
  that they are two different axes registered for the material, by their registered names.
- `index_medium`, required: `vacuum`, `air` or `not stated`, as for a solid's index. A
  medium inferred by the curator is recorded as `air`, with the inference in the notes and
  the register. For `air` the loader requires `air_temperature_k` or `temperature_k`. This
  check is new: for an index, only the fitter asks for it.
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

- `birefringence(material, wavelength, axes=None)` and `group_birefringence` take the real
  parts of the two recommended models. Wavelengths are in m, in vacuum.
  - For a uniaxial crystal `axes` defaults to `("e", "o")`.
  - For a biaxial crystal it must be given, and an `ArgumentError` says so.
  - An isotropic material is refused with an `ArgumentError`. The function checks this
    itself, because `default_model` ignores the axis of an isotropic material.
  - Each model warns outside its own range, as now.
- The paired model is an ordinary `Model`: permittivity, derivative, group index, GVD,
  range, citation and status, with nothing new for solprop to learn.
- It states a `temperature`, that of its base. Building it on a base at another temperature
  is an error. The recommended models of the two rays therefore state the same temperature,
  as a `CrystalBundle` requires.
- Its sources are those of its base and of the fitted birefringence data. They are listed
  explicitly, because the default takes the source from the model's name, which here is `fit`.
- Its qualified range is the overlap of the base's range and the birefringence's.
- Its identity includes the base model's own record and the birefringence coefficients.
  Changing either changes the digest. The field is called `base_model`, because
  `Identified.base` already exists and is left out of the digest.
- Its stated uncertainty gives the fit's, floor included, and the specimen's separately, for
  the birefringence. The base's is the base's own.
- `with_parameters` accepts the birefringence coefficients and the base model. An override
  recomputes the range and drops the covariance, as for the fitted silica. Overriding
  the base of one axis does not change the other axis's own model. The documentation says
  so, and OEP 9's crystal record is where both would be held together.

### 7. Implementation strategies

**Where the pair comes from:**

| Option | For | Against |
|---|---|---|
| **A. Base model plus fitted $\Delta n$ (recommended)** | Uses each measurement for what it measures best. Keeps a published $n_o$. Small, linear in three of four parameters | A new model class |
| B. Joint fit of both rays to indices and birefringence | One consistent fit, with correlated uncertainties | Refits $n_o$ from 1901–1911 data whose medium must be inferred. $\Delta n$ is still a small difference of two large terms |
| C. Tabulate $n_o + \Delta n$ and fit a Sellmeier formula | No new class | Derived values stored as data. The link to the measurement is lost |
| D. Published formulas, two for the indices or Ghosh's [15] for $\Delta n$ | Nothing new, or no fit | No published quartz pair found reaches the accuracy of [1]. Ghosh's formula is within 4e-6 of [1] but 2e-5 from the trial fit at 2 µm, and states no medium |

**Layout.** Everything is in `optmat.solid`:
- the class in `optmat.solid.models.paired`, the helpers in `optmat.solid.birefringence`;
- the configuration in `data/solid/pairs/SiO2_quartz_e.toml`: base model, fitted and
  held-out datasets, temperature, scale factors and priors;
- the result in `data/solid/models/paired/`, written by a new `tools/fit/run_pair.py`.

The fitter is separate. The existing one (`optmat.solid.fitting`) fits only the universal
dispersion model: its configuration requires that model's parameters, it accepts only
indices and absorption, and it has no scale factor for a dataset.

**Names.** The model is `fit/SiO2_quartz_e`, since optmat fits it. The `fit` registry returns
the paired models beside the existing ones.

**Data format.** The source schema is unchanged.
- `axes` is a dataset parameter, with the check of section 5.
- Bürer and Katzin's formula has the existing form `n2_sellmeier`, with its printed
  constant 1.350041 entered as the terms `1.350041` and `-1`.
- Macé de Lépinay's 16 measured values are a dataset at 0 °C, and his temperature
  coefficients a second one. His formula is recorded in the source as printed, with its
  correction, but is not a model. The fit's temperature reduction uses his coefficients
  through a small function of its own, tested against his table.

**Fit.** Weighted least squares on $\Delta n$, made absolute and reduced to 18 °C (Q4), with
the covariance stored and propagated. [2] and [5] have a scale factor each, with the priors
of section 4.4. The coefficients are strongly correlated (up to 0.99997 in the trial), so
they are stored at full precision. The cost is negligible. No new dependency.

### 8. Verification and validation

| Check | Compared | Tolerance set by |
|---|---|---|
| Identity of the pair | $n_e - n_o$ of the models against the formula of 4.4 | Rounding |
| Derivatives | $d\epsilon/d\omega$ against a numerical derivative | The difference scheme's error |
| Medium | A synthetic retardation reduced with air and vacuum wavelengths gives one $\Delta n$ | Rounding |
| Sign | Quartz, MgF₂ and YVO₄ positive, sapphire and calcite negative, over their ranges; BBO negative below 4.6 µm | Exact |
| Temperature | A paired model on a base at another temperature is refused; quartz's two models state one temperature | Exact |
| Fitted data | [1] and [2] | Their stated or derived accuracy |
| Held out | $\Delta n$ of Macé de Lépinay below 434 nm, Bréhat et al., Nagib et al.'s measured rows, Martens and Gifford | The rule below |
| Group birefringence | $\partial\Delta n/\partial\lambda$ printed by Smartt & Steel at 13 lines, from the band spacing. They print its size; it is negative | Their ±1.5 cm⁻¹ (trial: rms 1.8, largest 3.8 cm⁻¹) |
| Temperature reduction | $d\Delta n/dT$ in the visible from Macé de Lépinay's formula against De Nicola et al., Micheli, and Smartt & Steel's change of retardation from 20 to 40 °C less the plate's expansion [16] | 20 % of the coefficient, the uncertainty then given to the reduction in the visible (trial: 12 %, 15 % and about 5 %) |
| Base | Bürer & Katzin's formula against Martens' and Paschen's tables: a reproduction, since it was fitted to them | The rms over both tables, against the 0.93e-5 they state (trial: 1.4e-5 over 29 lines of Martens) |
| Base, independent | The formula against Gifford's 1902 ordinary indices [14], taken from 15 to 18 °C | 1.5e-4: his error, the specimen (his left- and right-handed prisms differ by about 2e-5) and the reduction (trial: 0.6e-4 at most above 250 nm, 1.0e-4 at 226.5 nm). A formula relative to vacuum would miss by 4.2e-4 |
| Existing crystals | MgF₂'s helper result against Dodge's printed birefringence column, with the medium factor of 4.2 | The column's last digit |

**The rule for held-out birefringence.** It is fixed here, before the fit.
- Each source gets one scale factor for its crystal, with a prior of 3e-3. The scale factor
  must lie within the prior's width.
- After it, the rms residual must be below twice the source's stated error (last column of the
  second table in section 4.4). In the trial the largest ratio is 1.5.
- The residuals before the scale factor are reported too.
- Two lines are set aside beforehand and registered. Bréhat et al.'s at 578 nm is 1.1e-5 above
  what Smartt and Steel measured at the two mercury lines there, 577.0 and 579.1 nm.
  Gifford's at 244.6 nm is wrong in $n_o$ itself (section 5).

A source that fails is not dropped: Phase 3 reports it and the model stays provisional until
the maintainers decide.

**How independent the validators are.** Macé de Lépinay's lines below 434 nm are not fitted
and lie outside the range of [2]. They are not fully independent, because his temperature
coefficients take [1] and [2] to 18 °C, which moves the fit slightly. Bréhat et al., Nagib
et al., Martens and Gifford are independent of the fit's data. The same coefficients take
those not measured at 18 °C to it.

### 9. Documentation

- {doc}`../../data`: the quantity, its sign, and the medium factor.
- {doc}`../../solid`: the paired model.
- {doc}`../../crystals`: quartz's rows and a section on quartz: sources, temperature,
  specimen variation, the disagreement beyond 2 µm, and the missing optical rotation.
- A gallery example: the retardation and group delay of a quartz plate.

### 10. Compatibility and impact

- No recommended model changes. Quartz gains one, where it has none.
- No stored fit is re-run. The public interface gains two modules, `optmat.solid.birefringence`
  and `optmat.solid.models.paired`.
- The five existing uniaxial pairs work with the helpers and are otherwise untouched.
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

1. **The quantity and the helpers.** `birefringence` in the vocabulary, the loader's checks,
   the two functions, their tests on MgF₂, sapphire, BBO, YVO₄ and calcite, Dodge's
   birefringence column, and the manual. No quartz data.
2. **The paired model and its fitter,** tested on synthetic data with known coefficients,
   scale and temperature. No recommended model changes.
3. **Quartz.** Records and extraction of the sources of section 5, new or extended, errata,
   the fit, the recommended models and the manual page. Also the birefringences of calcite,
   MgF₂ and sapphire in [1] and [5]. Register entries for each source and its medium,
   the temperature reduction, the range and the held-out checks.

Extraction reads the group library's verified tables. All of Phase 3's sources are published
there, except [10], which it does not need.

### 13. Open questions

Q1–Q3 and Q6 were settled by the author on 2026-12-29, and Q4 on 2026-12-31. The figure of Q5 is
deferred to Phase 3.

- **Q1 (settled). The medium of the birefringence sources.** Smartt and Steel print 5876,
  5461 and 4358 Å, the lines' wavelengths in air (in vacuum they would round to 5877, 5462
  and 4360), so their wavelengths are in air. That the same wavelengths went into the
  retardation is an inference. Shields and Ellis give no such evidence. Decided: read
  both as air and register the inference. The choice moves $\Delta n$ by 2.5e-6. [5] states no
  medium either and is read the same way; there the choice is far below its scatter.
- **Q2 (settled). The long-wavelength limit.** 2.0 µm, up to which Shields and Ellis agree with the
  tabulated indices, or 2.6 µm, where their data end. Decided: 2.0 µm, extended later
  if Carvallo [10] or another source resolves the disagreement.
- **Q3 (settled). The short-wavelength limit.** 310 nm on [1]–[3], or 224 nm, where the base formula
  begins, by also fitting [5]. Decided: 224 nm, with Martens held out as the validator
  below 310 nm and an uncertainty of about 3e-5 stated there.
- **Q4 (settled). The temperature.** The base formula rests on data at 18 °C, the
  birefringence on 20 and 22 °C, and a `CrystalBundle` needs both rays at one temperature.
  Decided: 18 °C for both. The published $n_o$ stays as printed, and $\Delta n$ moves by 2.2e-6
  in the visible and 3.8e-6 at 2 µm. The alternative, 20 °C, needs $n_o$ corrected by 1.3e-5
  (Micheli [17]), so the base would no longer be a published formula. The cost is that [2] is
  reduced over 4 K, not 2, by coefficients that are extrapolated beyond 688 nm.
- **Q5 (the figure in Phase 3). The specimen's uncertainty.** It is a separate relative term
  (section 5). Recommended: 3e-3 of $\Delta n$, the largest variation found, stated as applying
  to natural quartz. One synthetic plate is in hand, that of [5]. Its thickness is known to
  about 1e-3 only, so it cannot give a figure for synthetic quartz, and the manual says so.
- **Q6 (settled). The medium and temperature of the base formula.** Bürer and Katzin state neither.
  This matters far more than Q1: reading a relative index as absolute puts $n_o$ and $n_e$
  both 4.2e-4 low, though $\Delta n$ is unaffected. Decided: relative to air at 18 °C,
  inferred from the prism method and temperature of the two sources it fits, as for the
  prism papers of TC-546. The evidence is now stronger. Martens says that his values are
  usually those in air (p. 611), and the formula reproduces them to 1.4e-5 rms, where one
  relative to vacuum would lie 4.2e-4 higher. The temperature remains inferred.

### 14. References

[8], [14] and [17] have a curated record, for calcite; the others have none yet.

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
11. Bréhat, Wyncke and Benoit, "Method for birefringence measurements as a function of
    wavelength in the visible range, applied to the reinvestigation of crystal quartz,"
    *J. Phys. D: Appl. Phys.* **32**(3) (1999). doi:10.1088/0022-3727/32/3/008
12. Nagib, Khodier and Sidki, "Retardation characteristics and birefringence of a
    multiple-order crystalline quartz plate," *Opt. Laser Technol.* (2003).
    doi:10.1016/s0030-3992(02)00147-0
13. Maillard, "Direct measurement of the birefringence of quartz at 3.39 and 3.50 μ,"
    *Opt. Commun.* (1971). doi:10.1016/0030-4018(71)90239-2
14. Gifford, "The refractive indices of fluorite, quartz, and calcite," *Proc. R. Soc.
    London* (1902). doi:10.1098/rspl.1902.0033
15. G. Ghosh, "Dispersion-equation coefficients for the refractive index and birefringence of
    calcite and quartz crystals," *Opt. Commun.* **163**, 95 (1999).
    doi:10.1016/s0030-4018(99)00091-7
16. S. De Nicola et al., "Measurement of the temperature dependence of quartz refractive
    indices," *Appl. Phys. B* **58**, 133 (1994). doi:10.1007/bf01082347
17. F. J. Micheli, "Ueber den Einfluss der Temperatur auf die Dispersion ultravioletter
    Strahlen in Flussspat, Steinsalz, Quarz und Kalkspat," *Ann. Phys.* **312**, 772 (1902).
    doi:10.1002/andp.19023120404

## Part II — Implementation record

### Phase 1 — The quantity and the helpers

- **Scope:** Phase 1 of section 12, 2026-12-31, implemented by Opus 5.6 (AI) for Chris
  Brahms, on `feature/oep-0014-birefringence-quantity`.
- **Delivered:**
  - The quantity `birefringence` (`src/optmat/vocabulary.py`) and the loader's checks of its
    axes, medium and temperatures (`src/optmat/datasets.py`).
  - `src/optmat/solid/birefringence.py` (new): `birefringence` and `group_birefringence`,
    added to the declared public surface.
  - Dodge's birefringence column of MgF₂, `dodge_1984/birefringence_19C`, `use = "check"`.
  - Tests: `tests/solid/test_birefringence.py` (new) and the loader's cases in
    `tests/test_dataset_contracts.py`.
  - The manual: {doc}`../../the-data/quantities`, {doc}`../../solid` (*Birefringence*) and
    {doc}`../../crystals`.
- **Deviations from the proposal:**
  - `tools/extract/dodge_1984.py` now reads the group's library, where section 12 says only
    that the column is added. The two index files it writes are unchanged, byte for byte. The
    record's table ids and `identity` are now that library's.
  - The quantity is described on {doc}`../../the-data/quantities`, the vocabulary's page, not on
    {doc}`../../data` (section 9), which links to it.
  - The loader checks more than section 5 asks: the air's temperature lies between 0 and
    50 °C, whatever the medium if it is stated, so that a value in Celsius is refused;
    `temperature_k` is positive or `not stated`; and a single `axis` beside `axes` is
    refused.
  - Section 8's check of the medium, on a synthetic retardation, moves to Phase 2: the code
    that makes a dataset absolute is the fitter's, and Phase 1 has none to test.
- **Decisions:** Dodge's column is relative to air, by the same inference as his indices, and
  states no uncertainty (TC-1277).
- **Register entries:** TC-1277.
- **Verification:** the sign over the whole joint range of the five uniaxial pairs, with BBO's
  change at 4.63 µm; the group birefringence against a numerical derivative of the phase
  birefringence; MgF₂ against Dodge's column, within one unit of its last digit; LBO's three
  differences consistent with each other; the refusals. The extraction reproduces the files.
- **Checked against the primary:** Dodge's Tables I and II, cell by cell against their images.
- **Limitations:** the agreement with Dodge's column is a check of pairing and sign, not of
  accuracy, because the models are the formulas the column was computed from. The helpers give
  no uncertainty.
- **Review:** a fresh-context AI review (Opus 5.6) recomputed the signs, the values and the
  comparison with Dodge, and found no error in them. Its findings on the loader's
  temperatures, the register's cross-references and the wording were checked and applied.
  A second AI review (Codex) reproduced the values and found no error in them. Following it,
  the comparison with Dodge's column also checks the record's media, use and temperatures; a
  list as `index_medium`, or an unusable air temperature beside another medium, is refused
  with a `DataError`; and the documentation says that a NaN wavelength gives NaN.
- **Open questions:** none new.
- **Handoff:** Phase 2 needs a function that makes a birefringence dataset absolute from its
  `index_medium` and temperature, tested by the check moved above.

### Phase 2 — The paired model and its fitter

- **Scope:** Phase 2 of section 12, 2026-12-31, implemented by Opus 5.6 (AI) for Chris
  Brahms, on `feature/oep-0014-paired-model`, which builds on Phase 1.
- **Delivered:**
  - `src/optmat/solid/models/paired.py` (new): `PairedModel`, and the loader of
    `data/solid/models/paired/`, whose models the `fit` registry returns. Added to the
    declared public surface.
  - `src/optmat/solid/pair_fitting.py` (new): the configuration, the fit, the comparison with
    held-out data by the rule of section 8, and `absolute`, which makes a birefringence
    dataset absolute. `tools/fit/run_pair.py` runs it.
  - Tests: `tests/solid/test_paired.py` and `tests/solid/test_pair_fitting.py` (new).
  - The manual: {doc}`../../solid` (*Paired models*) and {doc}`../../developers/fitting`.
  - No configuration, stored fit or recommended model.
- **Deviations from the proposal:**
  - The fitter is a module of the package with a tool that runs it, as for the other solid
    fits. Section 7 names only the tool.
  - `with_parameters` also accepts the birefringence's own range.
  - The rule of section 8 is applied by the code: a model with a held-out set that fails is
    stored as provisional, unless the configuration declares a status with a reason that names
    the source.
- **Decisions:**
  - Each held-out source gets one scale factor, as section 8 says, from all its entries together;
    the second table of section 4.4 gave Martens and Gifford one for each window. A factor for
    each window can absorb a disagreement that depends on the wavelength. The bound on the
    rms is applied to each entry by itself, which is stricter than one rms for the source
    (Chris Brahms, 2027-01-01).
  - The temperature reduction's own uncertainty (section 5) is one factor on the published
    relation, with the relation's relative uncertainty as its prior, common to all the fitted
    data. The held-out data are reduced with the relation as published.
  - The coefficients of the relation are in the configuration, with their source.
  - A dataset whose medium is `not stated` is refused, and one without a temperature needs
    an assumed one in the configuration.
  - A held-out birefringence may be the difference of two index datasets of one series, as
    Martens' and Gifford's are. Its points then have the two errors in quadrature. The error
    that the rule compares with can be set (`stated_error`), so that Gifford's is the 10e-6 of
    section 4.4 and not 14e-6.
  - A window that ends within 0.05 % of a row it leaves out is refused, so that "to 2000 nm"
    cannot drop a row printed at 2.000 µm in air.
  - A `check` dataset is not fitted, nor a copy beside its original. A held-out set from a
    source that is also fitted needs a reason in the configuration (`independent`): Dodge's
    birefringence column, for one, is the difference of his two index columns.
  - Data that do not determine every coefficient are refused.
- **Register entries:** none: no data, fit or recommended value changed. The choices above are
  registered with the fit that uses them, in Phase 3.
- **Verification:**
  - The identity of the pair, its derivative against a numerical one, and the group
    birefringence, within rounding or the difference scheme's error.
  - The medium (section 8): one synthetic retardation, reduced with the wavelength in air and
    in vacuum, gives one birefringence, whichever medium the printed wavelength is in.
  - A base at another temperature, or at none, is refused.
  - The fit's Jacobian against a numerical one.
  - The fit returns the coefficients, scale factors and temperature factor of synthetic data.
    Over 300 noisy data sets, with the factors drawn from their priors, the scatter of the
    birefringence agrees with the propagated uncertainty within 15 %.
  - The trial of section 4.4 in the adopted configuration, on its preliminary numbers: the
    fitter agrees with the separate program of the second review within 6e-10 in Δn from 224 to
    2000 nm, and gives the same uncertainties. This comparison is not in the test suite,
    because those numbers are not curated.
- **Checked against the primary:** nothing new was transcribed.
- **Limitations:**
  - The uncertainties of a real fit depend on the floor and the specimen term, which Phase 3
    sets.
  - The temperature relation has one relative uncertainty at all wavelengths. The 20 % of
    section 8 is for the visible: Micheli's coefficient at 231 nm is half the relation's, and
    nothing checks it towards 2 µm. The floor must cover the difference there.
  - A thickness factor multiplies the birefringence at the fit's temperature, and not its change
    with temperature: for a factor of 1e-3 and 4 K at 2 µm this omits less than 1e-8.
  - Wavelengths in air at another temperature than 15 °C are converted as if they were in
    standard air. For Macé de Lépinay's lines below 434 nm, in air at 0 °C, the vacuum wavelength is then
    0.005–0.007 nm too short and Δn changes by 5e-8 at most.
- **Review:** a fresh-context AI review (Opus 5.6) recomputed the signs, the Jacobian, the
  covariance and the trial fit, and found no error in them. Its findings on the held-out rule,
  the windows, the refit of stored pairs, the inputs accepted and the tests were checked and
  applied. A second AI review (Codex), with an addendum (Opus 5.6), reproduced the fit and its
  covariance with separate code. Following it, the fitter refuses the uses of data and the
  uncertainties described above and in the manual, a source's uncertainties are made absolute
  with its values, and the refit of stored pairs compares the held-out conclusions, the status
  and the uncertainties too.
- **Open questions:** none. One scale factor for each source or for each window was open in
  review, and is decided above.
- **Handoff:** Phase 3 writes `data/solid/pairs/SiO2_quartz_e.toml` and runs the tool. The base
  formula's record must state its temperature (`parameters.temperature_k`).

### Phase 3 — Quartz

- **Scope:** Phase 3 of section 12, 2026-12-31, implemented by Opus 5.6 (AI) for Chris
  Brahms, on `feature/oep-0014-quartz`, which builds on Phase 2.
- **Delivered:**
  - Twelve new source records and the quartz tables of `martens_1901`, `gifford_1902` and
    `micheli_1902`, written by `tools/extract/` from the group library's tables. Two records
    hold values from running text only (`maillard_1971`, `de_nicola_1994`).
  - The birefringences of calcite (Smartt & Steel), and of MgF₂ and sapphire (Chandrasekharan &
    Damany).
  - `data/solid/pairs/SiO2_quartz_e.toml`, the stored `fit/SiO2_quartz_e`, and quartz's
    recommended models.
  - Tests: `tests/solid/test_quartz.py` (new). The calcite test of TC-1241 reads the record.
  - The manual: {doc}`../../crystals`, {doc}`../../solid`, {doc}`../../the-data/quantities`, and the
    gallery example `plot_quartz_plate.py`.
- **Deviations from the proposal:**
  - **A second new quantity,** `birefringence_temperature_coefficient`. Section 5 wants the
    temperature coefficients as data, and `thermo_optic_coefficient` is dn/dT of one axis.
  - **[5] is read as absolute, at vacuum wavelengths,** not as air (Q1). The authors' companion
    paper of 1968 (doi:10.1364/ao.7.000687), which was not known when Q1 was settled, states
    vacuum. [5] itself does not say. Δn of the fit moves by 3.3e-6 at 224 nm, 0.5e-6 at 310 nm and
    below 0.05e-6 from 434 nm (TC-1281).
  - **Smartt & Steel's dispersion is not met within their accuracy.** Section 8 asks for the
    ±1.5 cm⁻¹ that they state. The rms is 1.8 and the largest difference 3.8 cm⁻¹, as in the trial,
    and five of the 13 lines are beyond it. The test's limits of 2 and 4 keep the agreement found.
  - **The floor is higher than the residuals** (section 5) above 310 nm, because effects that
    they do not show are larger (TC-1285).
  - **Room temperature** is read as 20 °C for [5] and as 21 °C for Bréhat et al. (TC-1281, TC-1282).
- **Decisions** (Chris Brahms, 2027-01-01), with the first two deviations:
  - Q5: 3e-3 of Δn for another natural crystal, as a conservative allowance (TC-1284).
  - The floor: 3e-5 to 0.31 µm, 3e-6 to 1.5 µm and 5e-6 to 2.0 µm (TC-1285).
  - The two recommended models (TC-1286).
- **Register entries:** TC-1278 to TC-1286.
- **Verification** (section 8):
  - The fit: chi2 26 for 48 degrees of freedom; residuals within the sources' accuracy.
  - The held-out sets all pass the rule; the largest ratio is 1.79 (Gifford below 300 nm),
    with one scale factor for each source and the bound on each window. The model is
    `validated`. TC-1285 has the table.
  - Smartt & Steel's dispersion: rms 1.8, largest 3.8 cm⁻¹, not within their accuracy (see the
    deviations).
  - The temperature reduction: within 12 % of De Nicola et al., 17 % of Micheli above 0.43 µm, and
    10 % of Smartt & Steel's change of retardation.
  - The base: rms 1.1e-5 over Martens (29 lines) and Paschen (30 values), 1.4e-5 over Martens; within
    1.0e-4 of Gifford.
- **Runs:**
  - The gate on `36b81b77`, after the decisions: 25,118 passed, 2 skipped, full coverage. After it
    only this report changed.
  - The stored fit of quartz is reproduced on `a2f3fdcf`, whose fit is the same. All the stored fits
    (38 passed) were last run before the last changes to the paired model and its fitter, which
    only quartz uses.
  - The extraction tests with the group's library only: 51 passed, 43 failed, 449 skipped. The twelve
    scripts written or changed here pass. The same 43 fail on Phase 2's last commit, `cf937d17`;
    they are of other sources.
  - The release tests: 4 passed, 1 failed. The source distribution built in a worktree holds the built
    documentation ([#37](https://github.com/LupoLab/optmat/issues/37)), which this phase does not
    touch.
- **Checked against the primary:** every transcribed table against its image. Errata: the signs of
  four headings, one wavelength of Macé de Lépinay and the sign in one of his formulas, one
  wavelength and one value of [5]. One row of [5] is excluded.
- **Review:** a fresh-context AI review (Opus 5.6) recomputed the fit, the held-out comparison, the
  sensitivities and the temperature relation, compared the transcriptions with the library, and
  found no error in the fit or the physics. Its findings, a missing erratum (Micheli's 226 nm line)
  and errors of the text and of one test, are fixed. A second AI review (Codex), with an addendum
  (Opus 5.6), recovered the fit with separate code and found no error in the transcribed tables. Following
  it, the manual gives the uncertainties as computed, TC-1285 states each sensitivity and what
  the floor leaves out, and TC-1278's comparison for calcite is corrected. A third AI review (Fable),
  of the three phases together, refitted the data with separate code and found no error in the
  physics, the fit, the data or the code. Following it, the floor is raised, the argument for
  the medium of [5] is corrected, and the dispersion is listed as a deviation. The fitted
  birefringence is unchanged.
- **Limitations:**
  - No figure for synthetic quartz, which most waveplates are made of.
  - No temperature dependence, absorption or optical rotation in the models.
  - Nothing checks the temperature relation beyond 0.69 µm.
  - The visible rests on Smartt & Steel's plates, with their values read as relative to air. The
    stated 3e-6 allows for the other reading or for an error of their scale, not for both (TC-1285).
  - The group birefringence has no stated uncertainty.
- **Open questions:**
  1. The birefringence beyond 2.0 µm (Q2), for which Carvallo [10] is still wanted. Kept in TC-1279.
- **Handoff:** none; this is the last phase.

## Part III — History

- 2026-12-29: Drafted. Tracked in [#97](https://github.com/LupoLab/optmat/issues/97).
- 2026-12-29: Reviewed by Opus 5.6, a separate instance from the drafting agent. Revised:
  the trial repeated with a scale factor and reported in full, measured lines and further
  direct measurements added as validators, the base formula's medium raised as Q6, a
  separate fitter and a phase for it, and the interface and identity details corrected.
- 2026-12-29: Q1–Q3 and Q6 settled by the author, Chris Brahms.
- 2026-12-31: Reviewed again by Opus 5.6, a fresh instance, against `main` after #89–#104.
  Revised: the crystals and source records that now exist, one temperature for both rays as
  `CrystalBundle` requires (Q4), the measured birefringences of other crystals assigned to
  phases, the trial repeated in the adopted configuration, a rule for held-out data fixed in
  advance, a systematic floor for the uncertainty, and three references added.
- 2026-12-31: Reviewed by Chris Brahms (human) and accepted in
  [#108](https://github.com/LupoLab/optmat/pull/108). Q4 settled; the figure of Q5 deferred to Phase 3.
- 2026-12-31: Phase 1 implemented.
- 2026-12-31: Phase 2 implemented.
- 2026-12-31: Phase 3 implemented.
- 2027-01-01: Phase 3's decisions taken by Chris Brahms.
- 2027-01-02: Final, by Chris Brahms. The birefringence of quartz beyond 2.0 µm stays open in TC-1279.
  All the stored fits are reproduced on `0a54768b`, after
  Phase 3's merge (38 passed). Archived.
