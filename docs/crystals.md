# The window crystals

CaF2, MgF2, BaF2 and sapphire (`Al2O3`) are the window and substrate crystals of
ultrafast optics, N-BK7 its commonest glass, BBO its commonest nonlinear crystal, and
calcite (`CaCO3`) the classic crystal of polarising prisms.
Each recommended model is the Sellmeier formula of its source, made absolute (TC-545,
TC-546, TC-651, TC-1095, TC-1205). This page explains the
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
| CaCO3 | o | `ramachandran_1947/sellmeier_o` | 200-2100 | 18 °C | air (inferred) | 1.66668 | 1.64407 |
| CaCO3 | e | `ramachandran_1947/sellmeier_e` | 200-2100 | 18 °C | air (inferred) | 1.49041 | 1.48048 |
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
reproduces its paper's table (`tests/solid/test_crystals.py`; BBO's paper prints none):
- Daimon's reproduces the 69 measured indices within 1.9e-6 (rms 6e-7).
- Dodge's and Malitson's reproduce their computed columns to the printed digit, apart
  from a few printed values their authors do not explain (TC-546).
- Ramachandran's reproduce his computed columns within 1.4e-5, apart from three printed
  values (TC-1200).

The papers state their accuracy as follows:
- Daimon: 6e-7 (rms of the fit), with a stated uncertainty per wavelength;
- Dodge: "better than 2e-5";
- Malitson: 2e-5 to 3e-5.

**Temperature.** Each model is at its paper's temperature, between 18 and 25 °C (BBO's, not stated,
is taken as 20 °C). For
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

**Calcite, for polarising prisms.** Calcite is negative uniaxial, with a large birefringence:
n_e − n_o is −0.163 at 1064 nm and −0.236 at 250 nm. The model is Ramachandran's 1947 pair
of Sellmeier formulas (TC-1200, TC-1205), fitted to prism indices of 1898-1901.
- **A misprint.** The paper prints the first pole as 0.500 µm in both formulas. It is
  0.0500 µm, as its text and its computed table show, and optmat uses that.
- **How well the sources agree.** Against the model, as printed:
  - Martens's prism (`martens_1901`, 18 °C), to which it was fitted: within 1.4e-4 at all
    37 lines, 199-768 nm, and within 2e-5 for the o ray above 300 nm.
  - Gifford's (`gifford_1902`, 15 °C) and Carvallo's (`carvallo_1900`, 20 °C): within 1e-4
    above 300 nm. Below it both lie above the model, the more the shorter the wavelength:
    by 0.5-1.1e-4 at 275 nm and 2.0-3.2e-4 at 214 nm, brought to 18 °C with Micheli's
    dn/dT. Gifford's last o line, 209.9 nm, is 1.8e-4 below it.
  - Smartt & Steel's directly measured birefringence (1959, 436-656 nm, 20 °C): within
    3e-5. Their specimens differ by up to 6e-5.
- **What to rely on.** 1e-4 in each index above 300 nm. Below, the sources spread by up to
  3e-4, and the model is at their low edge because it follows Martens.
- **Temperature.** `micheli_1902` gives the absolute dn/dT of both rays from 211 to
  644 nm, mean of about 23-100 °C. At 589 nm it is +1.2e-6 (o) and +11.1e-6 per K (e), so
  the birefringence falls in size by about 1e-5 per K. The model does not use it.
- **Not covered:** beyond 2.1 µm, where no prism data are in hand, and the absorption. The
  model is lossless; Gifford reports that calcite "rapidly loses transparency" below
  214 nm (p. 337).

**Not yet recommended:** CaF2 beyond 2.33 µm. Use `malitson_1963/sellmeier` (to
9.7 µm); Daimon's infrared term is weakly determined.
