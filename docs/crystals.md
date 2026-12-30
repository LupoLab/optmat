# The window crystals

CaF2, MgF2, BaF2 and sapphire (`Al2O3`) are the window and substrate crystals of
ultrafast optics, N-BK7 its commonest glass, BBO its commonest nonlinear crystal, and
YVO4 a strongly birefringent crystal for polarisers and beam displacers.
Each recommended model is the Sellmeier formula of its source, made absolute (TC-545,
TC-546, TC-651, TC-1095, TC-1234). This page explains the
reference-medium corrections, source agreement and temperature limits. Read
{doc}`solid` for the common interface and {doc}`/quickstart` for a first calculation.

```python
from optmat.solid.models.registry import default_model, default_reason, models

caf2 = default_model("CaF2")  # daimon_2002/sellmeier_20C, absolute
mgf2_o = default_model("MgF2", "o")  # a uniaxial crystal needs its axis
n = caf2.refractive_index(1030e-9)
beta2 = mgf2_o.gvd(800e-9)  # s^2/m
default_reason("CaF2")  # why this model
models("CaF2")  # every model of CaF2, by name
```

## The recommended models

<!-- crystals:start -->
| Material | Axis | Model | Range (nm) | Sample | Index relative to | n at 500 nm | n at 1 µm |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CaF2 |  | `daimon_2002/sellmeier_20C` | 138-2326 | 20 °C | nitrogen, 1013.25 hPa | 1.43690 | 1.42931 |
| MgF2 | o | `dodge_1984/sellmeier_o` | 203-7042 | 19 °C | room air (inferred) | 1.38016 | 1.37396 |
| MgF2 | e | `dodge_1984/sellmeier_e` | 203-7042 | 19 °C | room air (inferred) | 1.39207 | 1.38557 |
| BaF2 |  | `malitson_1964/sellmeier` | 265-10349 | 25 °C | room air (inferred) | 1.47824 | 1.46895 |
| Al2O3 | o | `weber_2003/sellmeier_o` | 220-5001 | 20 °C | room air (inferred) | 1.77475 | 1.75616 |
| Al2O3 | e | `weber_2003/sellmeier_e` | 220-5001 | 20 °C | room air (inferred) | 1.76655 | 1.74828 |
| N-BK7 |  | `schott_2023/sellmeier` | 313-2326 | 20 °C, catalogue | air, 1013.3 hPa | 1.52184 | 1.50791 |
| BBO | o | `tamosauskas_2018/sellmeier_o` | 188-5201 | not stated (20 °C assumed) | room air (inferred) | 1.67774 | 1.65604 |
| BBO | e | `tamosauskas_2018/sellmeier_e` | 188-5201 | not stated (20 °C assumed) | room air (inferred) | 1.55735 | 1.54312 |
| YVO4 | o | `zelmon_2010/sellmeier_o` | 400-5001 | room temperature (23 °C assumed) | room air (inferred) | 2.03108 | 1.96093 |
| YVO4 | e | `zelmon_2010/sellmeier_e` | 400-5001 | room temperature (23 °C assumed) | room air (inferred) | 2.27102 | 2.17023 |
<!-- crystals:end -->

**Relative to a gas, made absolute.** A prism refractometer measures the index relative
to the gas around the prism.
- Daimon & Masumura measured CaF2 in nitrogen at 1013.25 hPa and state it.
- SCHOTT's catalogue indices are relative to air at 20 °C and 1013.3 hPa, as its
  Technical Information TIE-29 states.
- The NBS papers (Malitson's CaF2, BaF2 and sapphire; Dodge's MgF2; Malitson &
  Dodge's sapphire of 1972) measured in room air and do not say so. The reading is supported by CaF2: made absolute, Malitson's
  formula agrees with Daimon's within 3.3e-5 at one temperature, and read as absolute
  it would be 3.9e-4 low.

Each model multiplies by the index of its gas:
- nitrogen: optmat's `fit/N2` at the ideal-gas density;
- air: Edlén's dry air.

Treating coefficients measured relative to a gas as absolute indices omits this
reference-medium correction (TC-545, TC-546).

**Sapphire and N-BK7 come from reprints.**
- **Sapphire.** Malitson & Dodge's 1972 formulas of both rays appeared only as a talk
  abstract and in handbooks. optmat reads them in Weber's *Handbook of Optical
  Materials* (2003).
  - They are recommended as a pair, so that the birefringence (0.0091 at 0.3 µm to
    0.0056 at 5 µm) comes from one determination, and they reach 220 nm.
  - Malitson's 1962 formula, fitted to 46 measured ordinary indices at 24 °C, is the
    check (`malitson_1962/sellmeier_o`). It lies 5-8e-5 above the ordinary ray at
    0.4-2 µm, about what the 4 K difference in temperature gives.
- **N-BK7.** SCHOTT's data sheet gives the catalogue formula of a melt of nominal nd
  and vd. A given melt departs from it by up to its tolerance grade (±5e-4 in the
  widest). The data sheet's internal transmittance and dn/dT are curated
  (`schott_2023`), but the model is lossless: its index has no imaginary part, and a
  propagation code that needs the glass's absorption takes it from the curated
  transmittance. `BK7` (the older catalogue glass) and `N-BK7` are distinct materials.

**How well each formula holds its paper.** With its reference gas removed, each formula
reproduces its paper's table (`tests/solid/test_crystals.py`; the papers of BBO and
YVO4 print none):
- Daimon's reproduces the 69 measured indices within 1.9e-6 (rms 6e-7).
- Dodge's and Malitson's reproduce their computed columns to the printed digit, apart
  from a few printed values their authors do not explain (TC-546).

The papers state their accuracy as follows:
- Daimon: 6e-7 (rms of the fit), with a stated uncertainty per wavelength;
- Dodge: "better than 2e-5";
- Malitson: 2e-5 to 3e-5.

**Temperature.** Each model is at its paper's temperature, between 19 and 25 °C (BBO's, not stated,
is taken as 20 °C; YVO4's, 'room temperature', as 23 °C). For
CaF2 near room temperature, dn/dT is about −1.1e-5 per K: 4 K moves n by 4e-5, more
than the formulas' uncertainty. `daimon_2002/sellmeier_25C` gives CaF2 at 25 °C, and
Daimon's measured dn/dT is `daimon_2002/dndt`.

**BBO, a nonlinear crystal.** β-barium borate's two rays are Tamošauskas et al.'s
2018 Sellmeier formulas (TC-1095), fitted over its whole transparency range,
188 nm-5.2 µm, to directly measured prism indices and to indices derived from type I
and type II phase-matching angles. They give the type I SHG angle of 800 nm as 29.23°,
consistent with the paper's nominal 29.2° cut. The paper states neither the medium nor
the temperature; like the prism indices it is anchored to, the formulas are read as
relative to room air at standard-air wavelengths (at an assumed 20 °C) and made
absolute. Eimerl et al.'s 1987 minimum-deviation indices (404-1014 nm) lie 6-9e-4
above both rays, compared like for like, while the birefringence agrees within 2.6e-4:
use these formulas for phase matching and dispersion, and treat the absolute index as
uncertain at the 1e-3 level. Only the
principal indices are curated; the extraordinary index at an angle θ to the optic
axis follows from 1/n(θ)² = cos²θ/n_o² + sin²θ/n_e².

**YVO4, for polarisers and beam displacers.** Yttrium orthovanadate is positive uniaxial,
with a birefringence n_e − n_o of 0.208 at 1064 nm. The model is Zelmon et al.'s 2010
pair of formulas (TC-1230, TC-1234), fitted to minimum-deviation indices of one prism.
- **The prism was doped,** with 0.5 % Nd. Sato & Taira find undoped and 1 % Nd-doped YVO4
  equal within 2e-4, so the formulas are used for the undoped crystal.
- **How well the sources agree.** Three laboratories measured both rays. Against the
  model, as printed:
  - Shi et al.'s undoped crystal (`shi_2001`, 20 °C) agrees within 2e-4 at 633, 1080 and
    1341 nm. At 488 nm it is 4e-4 lower for the o ray and 9e-4 lower for the e ray, and
    Sato & Taira's e ray agrees with Shi's there.
  - Sato & Taira's undoped crystal (`sato_2014`, 0.42-1.6 µm) is 1.0e-3 (o) and 1.4e-3
    (e) higher near 1.06 µm.
  - Liang et al. (2011, doi:10.1364/ol.36.003741) measured the group indices at 1064 nm,
    1.9987 (o) and 2.2222 (e): 3e-4 and 1e-4 above the model's.
- **What to rely on.** Treat the absolute index as uncertain at the 1e-3 level, and the
  birefringence at 6e-4 from 0.49 to 1.6 µm.
- **Beyond 1.6 µm the index stands on one paper.** The one other measurement there is of the
  birefringence: Luo et al. (2006, doi:10.1364/ol.31.000616), 2.2-5.3 µm.
  - As printed it is 0.017-0.040 above the model.
  - Its fringe order was fixed from the fringes' spacing, which gives the group
    birefringence. Read 6 orders lower, it is 0.6-1.1e-3 below the model to 4.9 µm and
    1.4e-3 at 5.0 µm. This reading is optmat's, not the paper's (TC-1235).
- **Another published formula.** DeShazer's (2002, doi:10.1117/12.452881) is 3.5e-3 (o) and
  5.5e-3 (e) above the model at 1.55 µm, where Sato & Taira's is within 1.4e-3 of it. It has
  no infrared pole, and by 3.4 µm it is 0.03-0.04 above (TC-1235).
- **Temperature.** Four papers give dn/dT, all positive. At 1.06-1.1 µm they give 14-17
  (o) and 8-10.5 (e) × 1e-6 per K: `zelmon_2010/dndt_o`, `shi_2001/dndt_o`,
  `loiko_2015/dndt_o_1060nm`, `sato_2014/dndt_o`, and the same for e. The model does not
  use them.
- **Not covered:** the index below 0.4 µm, and the absorption. The model is lossless, but
  DeShazer reports a weak intrinsic absorption, 1.4 cm⁻¹ at 4.1 µm (p. 11).

**Not yet recommended:** CaF2 beyond 2.33 µm. Use `malitson_1963/sellmeier` (to
9.7 µm); Daimon's infrared term is weakly determined.
