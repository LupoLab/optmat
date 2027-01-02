# The window crystals

CaF2, MgF2, BaF2 and sapphire (`Al2O3`) are the window and substrate crystals of
ultrafast optics, N-BK7 its commonest glass, BBO and LBO its commonest nonlinear crystals,
and YAG a laser host and a bulk medium for supercontinuum generation. YVO4 is a strongly
birefringent crystal for polarisers and beam displacers, and calcite (`CaCO3`) the classic
crystal of polarising prisms. Crystalline quartz (`SiO2_quartz`, or `quartz`) is the crystal
of most waveplates. Each recommended model is the Sellmeier formula of its
source, made absolute (TC-545, TC-546, TC-651, TC-1095, TC-1212, TC-1234, TC-1241); LBO's
is used as printed (TC-1258), and quartz's extraordinary ray is its ordinary one plus a
measured birefringence (TC-1286). This page explains the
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

The difference of a crystal's two rays, and its group value, come from
{mod}`optmat.solid.birefringence` ({doc}`solid`, *Birefringence*).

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
| LBO | x | `kato_1994/index_x` | 266-1908 | 20 °C; to 320 °C | not stated (used as absolute) | 1.58047 | 1.56579 |
| LBO | y | `kato_1994/index_y` | 266-1908 | 20 °C; to 320 °C | not stated (used as absolute) | 1.60873 | 1.59168 |
| LBO | z | `kato_1994/index_z` | 266-1908 | 20 °C; to 320 °C | not stated (used as absolute) | 1.62387 | 1.60660 |
| YAG |  | `zelmon_1998/sellmeier` | 403-5502 | 21 °C | room air (inferred) | 1.84244 | 1.81646 |
| YVO4 | o | `zelmon_2010/sellmeier_o` | 400-5001 | room temperature (23 °C assumed) | room air (inferred) | 2.03108 | 1.96093 |
| YVO4 | e | `zelmon_2010/sellmeier_e` | 400-5001 | room temperature (23 °C assumed) | room air (inferred) | 2.27102 | 2.17023 |
| CaCO3 | o | `ramachandran_1947/sellmeier_o` | 200-2100 | 18 °C | air (inferred) | 1.66668 | 1.64407 |
| CaCO3 | e | `ramachandran_1947/sellmeier_e` | 200-2100 | 18 °C | air (inferred) | 1.49041 | 1.48048 |
| SiO2_quartz | o | `burer_1967/sellmeier_o` | 224-3095 | 18 °C (inferred) | air (inferred) | 1.54918 | 1.53548 |
| SiO2_quartz | e | `fit/SiO2_quartz_e` | 224-2001 | 18 °C (inferred) | air (inferred) | 1.55845 | 1.54426 |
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
reproduces its paper's table (`tests/solid/test_crystals.py`; the papers of BBO and YVO4
print none, and YAG's is below):
- Daimon's reproduces the 69 measured indices within 1.9e-6 (rms 6e-7).
- Dodge's and Malitson's reproduce their computed columns to the printed digit, apart
  from a few printed values their authors do not explain (TC-546).
- Dodge's printed birefringence of MgF2 is the difference of his two computed columns. The
  models give it within one unit of its last digit, 1e-5, which checks their pairing and
  sign and is not an independent measurement (TC-1277).
- Ramachandran's reproduce his computed columns within 1.4e-5, apart from three printed
  values (TC-1236).

The papers state their accuracy as follows:
- Daimon: 6e-7 (rms of the fit), with a stated uncertainty per wavelength;
- Dodge: "better than 2e-5";
- Malitson: 2e-5 to 3e-5.

**Temperature.** Each model is at its paper's temperature, between 18 and 25 °C (BBO's, not stated,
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
axis follows from 1/n(θ)² = cos²θ/n_o² + sin²θ/n_e². BBO's point group is 3m;
{doc}`second_order` gives its axes, its two rays and its quadratic tensor as one crystal.

**LBO, a biaxial nonlinear crystal.** Lithium triborate's three principal indices are Kato's
1994 Sellmeier equations at 20 °C with his relation for other temperatures
([doi:10.1109/3.362711](https://doi.org/10.1109/3.362711)). Their
coefficients are adjusted to phase-matching data, which fix the differences between the axes
far better than each index. The paper states no medium for the wavelength or the index, and they
are used as printed (TC-1258). They are `provisional`: see {doc}`second_order` for the
temperature relation, its alternative and its comparison with measurements. LBO's point
group is mm2, and its polar axis is the dielectric $y$.

**YAG, a laser host.** Undoped yttrium aluminium garnet (Y3Al5O12) is cubic, with one
index. The model is Zelmon, Small & Page's 1998 formula (TC-1211, TC-1212), fitted to 46
minimum-deviation indices of one Czochralski-grown prism at 21 °C.
- **How well it holds.** The formula follows the table within 2.2e-4 (rms 9e-5). The
  paper gives the scatter of its five runs as below 2e-4.
- **The gap.** No index was measured between 1.2 and 2.3 µm: there the formula
  interpolates. The zero of the group-velocity dispersion that it gives, 1.605 µm, lies
  in this gap. The two later formulas below put it at 1.63 µm (Sato & Taira) and 1.53 µm
  (Hrabovský et al.).
- **Relative to air.** The paper does not state the medium. It calibrated its
  spectrometer on CaF2, to within 2e-5 of Malitson's values, which are read as relative
  to room air (above); so its indices are too.
- **The absolute index is uncertain by a few 1e-4.** The paper finds its indices about
  0.003 below Bond's of 1965 and could not account for the difference. Two later
  measurements, whose YAG data are not curated, agree with it and leave Bond as the outlier:
  - Sato & Taira's prism ([2014](https://doi.org/10.1364/ome.4.000876)), within 1.4e-4 at
    0.42-1.6 µm;
  - Hrabovský et al.'s ellipsometry ([2021](https://doi.org/10.1364/ome.417670)), within
    6.5e-4 at 0.403-1.69 µm.

  Sato & Taira do not say whether their index is relative to air or to vacuum. The two
  differ by about 5e-4, so their agreement does not settle the medium of Zelmon's.
- **Not covered:** the ultraviolet below 403 nm, dn/dT, and the absorption. The model is
  lossless.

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

**Calcite, for polarising prisms.** Calcite is negative uniaxial, with a large birefringence:
n_e − n_o is −0.163 at 1064 nm and −0.236 at 250 nm. The model is Ramachandran's 1947 pair
of Sellmeier formulas (TC-1236, TC-1241), fitted to prism indices of 1898-1901.
- **A misprint.** The paper prints the first pole as 0.500 µm in both formulas. It is
  0.0500 µm, as its text and its computed table show, and optmat uses that.
- **How well the sources agree.** Against the model, as printed:
  - Martens's prism (`martens_1901`, 18 °C), to which it was fitted: within 1.4e-4 at all
    37 lines, 199-768 nm, and within 2e-5 for the o ray above 300 nm.
  - Gifford's (`gifford_1902`, 15 °C) and Carvallo's (`carvallo_1900`, 20 °C): within 1e-4
    above 300 nm. Below it both lie above the model, the more the shorter the wavelength:
    by 0.5-1.1e-4 at 275 nm and 2.0-3.2e-4 at 214 nm, brought to 18 °C with Micheli's
    dn/dT. Gifford's last o line, 209.9 nm, is 1.8e-4 below it.
  - Smartt & Steel's directly measured birefringence (`smartt_1959/birefringence_CaCO3`,
    436-656 nm, 20 °C): within 3e-5. Their specimens differ by up to 6e-5.
- **What to rely on.** 1e-4 in each index above 300 nm. Below, the sources spread by up to
  3e-4, and the model is at their low edge because it follows Martens.
- **Temperature.** `micheli_1902` gives the absolute dn/dT of both rays from 211 to
  644 nm, mean of about 23-100 °C. At 589 nm it is +1.2e-6 (o) and +11.1e-6 per K (e), so
  the birefringence falls in size by about 1e-5 per K. The model does not use it.
- **Not covered:** beyond 2.1 µm, where no prism data are in hand, and the absorption. The
  model is lossless; Gifford reports that calcite "rapidly loses transparency" below
  214 nm (p. 337).

**Quartz, for waveplates.** Crystalline (α) quartz is positive uniaxial, with a small
birefringence: 0.0111 at 250 nm, 0.0091 at 589 nm and 0.0082 at 2 µm. A plate needs that
difference to 1e-6, which two prism indices of 1e-5 cannot give. So the two rays are built
differently ({doc}`solid`, *Paired models*):
- **The ordinary ray** is Bürer & Katzin's 1967 Sellmeier formula, fitted to the prism indices
  of Martens (1901) and Paschen (1911), rms 1e-5. The paper states neither medium nor
  temperature; it is read as relative to air at 18 °C, as those two sources are. Gifford's
  independent prism of 1902 is within 1e-4 (TC-1283).
- **The extraordinary ray** is that plus a birefringence fitted to retardations of plates:
  Smartt & Steel (434-668 nm), Shields & Ellis (0.6-2.0 µm) and Chandrasekharan & Damany
  (192-302 nm). It passes the test set beforehand against five sources that it was not
  fitted to (TC-1285).

How well the birefringence is known: one sigma, the smallest and the largest in each band, in
units of 1e-6. The last column combines the fit's uncertainty with the variation between
crystals:

| Vacuum wavelength | The fit | Another natural crystal |
| --- | --- | --- |
| 224-310 nm | 30.1-31.1 | 43-47 |
| 310-1500 nm | 3.0-3.6 | 26-31 |
| 1500-2000 nm | 5.2-5.4 | 25-26 |

- **The visible rests on one paper's plates,** Smartt & Steel's, stated to 1e-6, with their values read
  as relative to air, which is inferred. If they are absolute, the birefringence is 2.5e-6 lower.
  If their scale may be wrong by 1e-3, the other data raise it by 3.2e-6. The table's 3e-6
  allows for either of these, not for both (TC-1285).
- **The group birefringence** has no stated uncertainty. It is less well known than the phase
  birefringence towards the infrared: without Shields & Ellis's values beyond 1.5 µm it
  moves by 0.8e-6 at 800 nm and 3.6e-6 at 1550 nm.
- **The specimen matters most.** Natural crystals differ by up to 3e-3 of the birefringence
  (`beckers_1967`, `ennos_1966`; TC-1284): 0.03 waves in 1 mm at 800 nm. The table takes this
  largest difference as one sigma, a conservative allowance and not a measured standard
  deviation. Measure a thick or
  high-order plate. No figure is known for synthetic quartz: the one synthetic plate in hand
  has its thickness to 1e-3 only.
- **Temperature.** Both rays are at 18 °C. The birefringence falls by 1.1e-6 per K at
  589 nm (`mace_de_lepinay_1892`, `de_nicola_1994`, `micheli_1902`, which agree within 20 %).
  The change of a plate's *retardation* also includes its expansion. The models do not
  use these coefficients.
- **Beyond 2.0 µm** the model warns. Shields & Ellis's direct values to 2.6 µm stay within
  9e-6 of the extrapolated formula, except the one at 2.150 µm, 1.9e-5 above it and probably
  misprinted (TC-1279). But they fall 2-3 % below older tabulated indices towards
  3 µm, which they could not explain. At 3.39 and 3.51 µm `maillard_1971` measured 0.00659 and
  0.00642, 5e-5 below the extrapolation.
- **Light along the optic axis is not described.** Quartz is optically active: near the axis
  the plane of polarization rotates and the eigenmodes are elliptical. The models are the
  principal indices, for light travelling perpendicular to the axis, as in a waveplate.
- **Below 224 nm** there are data and no model: `martens_1901` to 185 nm (both rays) and
  `chandrasekharan_1968` to 150 nm (the birefringence).

The gallery shows {ref}`the retardation and the delay of a quartz plate
<sphx_glr_auto_gallery_solids_plot_quartz_plate.py>`.
Quartz's models are what
[OEP 14](oeps/archive/oep-0014-birefringence.md) proposed and implemented: its
theory, decisions and phase reports are the record.

**The birefringence of sapphire and MgF2 in the ultraviolet** is measured directly in
`chandrasekharan_1968` (161-321 and 150-335 nm). Within the models' ranges both recommended
pairs agree with it to 6e-5. Extrapolated, MgF2's stays within 9e-5 down to 150 nm;
sapphire's fails below 185 nm, by 7e-4 at 161 nm (TC-1281).

**MgF2 below 203 nm: data, no model.** The recommended formulas stop at 202.6 nm. Below it
two sources measured the ordinary index, both absolute:
- `laporte_1983`: 113.7-200 nm at 25 °C, and to 111.4 nm at five temperatures down to
  −193 °C. Stated accuracy 1.5e-3, falling to 2-3e-3 near the cutoff (0.003 is entered
  below 120 nm).
- `williams_1979`: 115-500 nm at 22 °C, stated accuracy 2e-3, with the extinction
  coefficient at 115-190 nm. That is one crystal's, and at 160-190 nm it absorbs 4-8 times
  more than another measured in 1967: treat it as an upper bound (TC-1243).
- **They disagree near the cutoff:** within 4.5e-3 of each other from 125 to 200 nm, but
  Williams is 0.02 lower at 115-120 nm. Laporte et al.
  attribute this to surface effects in the critical-angle method. At 115 nm Williams may
  also have seen the other ray, because the birefringence changes sign at 119.4 nm.
- **They agree with Dodge's formula, but are too coarse to extend it.** Its stated
  uncertainty is 2e-5, theirs 1.5-3e-3. `default_model("MgF2", "o")` extrapolates below
  202.6 nm with a `ModelRangeWarning`. Laporte's indices minus that extrapolation:
  - 140-200 nm: −2.4e-3 to +1.0e-3, −0.6e-3 on average;
  - 135 nm: +2e-3; 130 nm: +8e-3; 121.5 nm (Lyman-α): +0.023; 113.7 nm: +0.085. Use the
    data there, not the extrapolation.
- **The extraordinary index was not measured.** `laporte_1983/n_e_deduced_25C` was deduced
  from a separately measured birefringence, which changes sign at 119.4 nm. At longer
  wavelengths n_e is the larger; at shorter ones, n_o (TC-1242 to TC-1244).

**α-BBO is not β-BBO.** `BBO` is β-barium borate, the nonlinear crystal. α-BBO
(`alpha-BBO`), the high-temperature phase, is a different crystal: it has a centre of
symmetry, so no second-order response, and is used for ultraviolet polarisers. Its
indices are lower by about 0.016 (o) and 0.020-0.023 (e).

There is **no recommended model of α-BBO**, and `default_model` refuses it. The one
tabulated set of indices of an undoped crystal in hand is `zhou_2000`: n_e at 254-633 nm and
n_o at 313-633 nm. Treat both indices and the birefringence as uncertain by about 5e-3, and
possibly more:
- the paper states neither the temperature, the medium nor the accuracy;
- the same 13 numbers were later printed for a strontium-doped crystal;
- Martynyuk-Lototska et al. (2009, doi:10.3116/16091833/10/4/218/2009), who state 1e-3, are
  0.015 (o) and 0.007 (e) higher at 633 nm. They print only a fit, so it is not entered.

Do not use a supplier's formula without a check against a measurement. Three share one n_o
formula, 0.019-0.021 above Zhou's n_o; CASIX's n_e is within 5e-3 of his, but AG Optics' and
Alfa Chemistry's are 0.018-0.023 above. A polariser built with CASIX's formulas (Appel et al.
2002, doi:10.1364/ao.41.002470) rejected the o ray 0.6° away from the prediction, and its
authors blame the formula (TC-1245, TC-1246).

**Not yet recommended:** CaF2 beyond 2.33 µm. Use `malitson_1963/sellmeier` (to
9.7 µm); Daimon's infrared term is weakly determined.

**Ionisation and carriers in sapphire: data, no model.** `temnov_2006` gives the
six-photon coefficients for linear and circular light at 800 nm, the surface-breakdown
thresholds, and the collision time (1.2 fs) and lifetime (100 ps) of the carriers a pulse
excites. `shan_2003` gives the scattering time of electrons that have cooled to the
lattice, 95 fs at room temperature and 5 ps at 40 K: a different regime, which must not
stand in for the collision time in an intense pulse (TC-1216). `quere_2001` records the
rate equation that describes the excitation of MgO without an avalanche (TC-1218).

## YAG's absorption edge and multiphoton absorption

These are curated data, not models, and optmat recommends none of them (TC-1226 to
TC-1229).

- **The edge.** The lowest excitation of YAG is an exciton at 7.0 eV
  (`tomiki_1989`, `tomiki_1993`), seen as a weak shoulder of ε₂ at room temperature.
  Below it the absorption falls exponentially. `tomiki_1989/urbach_rule` gives this tail
  against photon energy, fitted at 34, 78 and 292 K.
- **The band gap.** No measured interband gap of YAG is curated. Tomiki et al. suppose 7 to
  8 eV; `hrabovsky_2021` quotes an estimate of around 8 eV, from Tomiki et al. (1989) and
  Kucera et al. (1990). The 6.5 eV that models take (`silva_2012`, `cheng_2018`,
  `galinis_2015`, `xu_2007`) lies on the tail, where the absorption constant is 13 cm⁻¹
  at 292 K, below the exciton.
- **Multiphoton absorption at 800 nm.** `okhrimchuk_2009` fits a five-photon coefficient,
  β₅ = 3.1 × 10⁻⁵¹ cm⁷/W⁴ (dI/dz = −β₅I⁵), to the transmittance of focused 115-fs pulses.
  It rests on an estimated focus and neglects self-focusing: take it as an order of
  magnitude.
- **Whether that absorption frees carriers is disputed.** β₅ measures absorbed energy.
  Kononenko et al. ([2017](https://doi.org/10.1088/1612-202x/aa6dd3)) see no sign of free
  carriers in YAG after 140-fs, 800-nm pulses; their estimates suggest that bound states
  are excited directly, though they say that the missing sign cannot by itself prove it.
  A carrier density computed from β₅ is therefore uncertain (OEP 13 treats the question as
  open).
- **The collision time**, 1 fs, comes from a simulation fitted to the same measurement,
  which the authors call poor at low energies, and presumes the free-carrier plasma that is
  in dispute.
- The same paper gives the pulse energies at which the index of YAG, YAG:Nd³⁺, YAG:Cr⁴⁺,
  fused silica and BK7 changes permanently, each for a spherical and for an astigmatic beam
  (`parameters.focusing`; the size of the astigmatic focus is not given), and coefficients
  for silica and BK7 whose order it could not settle.
