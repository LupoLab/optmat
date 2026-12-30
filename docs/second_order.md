# Second-order crystals

A crystal without inversion symmetry can have a quadratic response, described by a
tensor. (The cubic group 432 has no inversion centre and still allows none.)
Its numbers mean nothing without the axes they refer to, so optmat gives a crystal's
axes, its linear models and its tensor together, as one **crystal bundle** with one
identity ({doc}`OEP 9 <oeps/oep-0009-quadratic-crystals>`).

| Crystal | Point group | Axes and linear models | Quadratic tensor |
| --- | --- | --- | --- |
| BBO | 3m | curated (TC-1200, TC-1201) | curated at 1.064 µm, `provisional` (TC-1208 to TC-1213) |
| LBO | mm2 | curated, 20–320 °C, `provisional` (TC-1214, TC-1215, TC-1220) | curated at 1.064 µm, `provisional` (TC-1216 to TC-1226) |

```python
from optmat.solid.crystal import crystal_bundle

bbo = crystal_bundle("BBO")
bbo.axis_models  # the linear models along x, y and z: o, o, e
epsilon = bbo.principal_permittivity(800e-9)  # along x, y and z
d = bbo.dielectric_d("conservative")  # the 3x6 matrix for a propagation code, m/V
bbo.validity  # the wavelengths (m) and temperatures (K) they all support
assert bbo.frame.axis_names == ("o", "o", "e")
assert epsilon.shape == (3,) and bbo.status == "provisional"
```

## The convention

For a real field and a response without dispersion,

$$P_i = \varepsilon_0 \sum_{jk} \chi^{(2)}_{ijk} E_j E_k, \qquad
\chi^{(2)}_{ijk} = 2 d_{ijk}.$$

- `d` is the contracted 3×6 matrix $d_{il}$ in m/V, its columns in the order
  $(xx, yy, zz, yz, xz, xy)$. `chi2` is the full 3×3×3 array, $2d$.
- A field $E$ along $Y$ in a crystal of point group 3m gives
  $P_Y = 2\varepsilon_0 d_{22} E^2$.
- Papers print either, and they differ by a factor of 2. A curated value states which
  of the two its paper prints ({doc}`data`), and is converted once, when it is read.

## The three frames

- **The setting** $(X, Y, Z)$: the axes to which the names $d_{22}$, $d_{31}$, … refer.
  {mod}`optmat.solid.point_groups` fixes one for each point group.
- **The dielectric frame** $(x, y, z)$: the principal axes of the permittivity, which a
  propagation code uses. `frame.setting_to_dielectric` is the rotation between the two:
  its columns are $X, Y, Z$ in the dielectric frame. For a uniaxial crystal the two
  frames are the same, with $z$ the optic axis.
- **The crystallographic axes** $(a, b, c)$, to which a crystal is cut. The frame gives
  them as a signed map or, where they are not orthogonal, in words
  (`frame.crystallographic_note`).

```{figure} /auto_gallery/solids/images/sphx_glr_plot_bbo_axes_001.*
:alt: BBO seen along its optic axis, with three mirror planes 60 degrees apart, one of them containing Y; and the plane of Y and Z with the wave vector at the angle theta from Z.

BBO's setting. Left: seen from +Z, with the mirror planes of 3m; X is normal to one of
them. The shaded azimuths have the largest $d_{22}$ term in type I interactions. Right:
the mirror plane of $Y$ and $Z$.
```

**The mirror is normal to X** (TC-1200). Some papers and suppliers put it normal to $Y$.
The largest coefficient is then called $d_{11}$, and the azimuths of a cut differ by 90°.

**Which way the axes point.** Point group 3m does not tell $+Y$ from $-Y$, nor $+Z$ from
$-Z$: a rotation of 180° about $Z$ reverses $d_{22}$, and one about $Y$ reverses
$d_{31}$. optmat takes the senses for which $d_{22}$ and $d_{31}$ are positive (TC-1201).
Those two signs are conventions, not measurements, and the choice does not say which way
a given sample points. `frame.senses` holds how each is settled:

```python
for sense in bbo.frame.senses:
    print(sense.freedom, "is settled by", sense.fixed_by)
```

## What is known of each coefficient

`data.states` marks every entry of the 3×6 matrix as one of:

- `forbidden`: zero by symmetry;
- `value`: curated, with its uncertainty, sign status and source;
- `neglected`: allowed, and set to zero for a stated reason;
- `unavailable`: allowed, and not known here.

The numbers (`d`, `chi2`) raise {class}`~optmat.exceptions.DataError` while a
coefficient is unavailable or its sign is unknown. A missing coefficient is never
returned as zero.

```python
print(bbo.data.states[1])  # the row of d_2l
for c in bbo.data.coefficients:
    print(c.component, c.value, c.uncertainty, c.sign, c.source)
print(bbo.status_reason)
```

A value's `sign` is `measured`, `convention` (it defines the sense of an axis),
`chosen` (adopted without a measurement, for a stated reason) or `unknown` (the value is
then a magnitude). In measured data only a coefficient that settles one of the frame's senses
can be a `convention`; for BBO these are $d_{22}$ and $d_{31}$. In the Kleinman tensor below,
a coefficient joined to one of them can take its status. A curated
tensor is `validated` only when each value has a measured or conventional sign and a
stated uncertainty; otherwise it is `provisional`, and `status_reason` says why.

## BBO's coefficients

| Coefficient | At 1.064 µm (pm/V) | Uncertainty | Sign |
| --- | --- | --- | --- |
| $d_{22}$ | 2.2 | ±5 %, level not stated | convention: the sense of $+Y$ |
| $d_{31}$ | 0.0396 | not stated | convention: the sense of $+Z$ |
| $d_{33}$ | 0.0418 | not stated | chosen, as $d_{31}$ (TC-1211) |
| $d_{15}$ | 0.0264 | not stated | chosen, as $d_{31}$ (TC-1212) |

All four are from Shoji et al. (1999, pp. 622–623,
[doi:10.1364/josab.16.000620](https://doi.org/10.1364/josab.16.000620)): $d_{22}$ measured
absolutely, the others as ratios to it, 0.018, 0.019 and 0.012.

```{figure} /auto_gallery/solids/images/sphx_glr_plot_bbo_tensor_001.*
:alt: BBO's 3 by 6 d matrix, with 2.2 pm/V for d22 and its tied entries and 0.03 to 0.04 pm/V for the others; and d31 and d15 before and after the Kleinman rule, which joins them at 0.031 pm/V.

BBO's tensor. Left: the measured values; empty entries are forbidden. Right: the small
coefficients as measured, and in the Kleinman-symmetric tensor.
```

**What is not settled:**

- **$d_{31}$.** Published magnitudes run from 0.04 (Shoji et al.) to 0.26 pm/V (Klein et
  al. 2003, p. 166, [doi:10.1016/s0925-3467(02)00360-9](<https://doi.org/10.1016/s0925-3467(02)00360-9>)).
  An earlier paper of the same group (Klein et al. 2000, p. 268,
  [doi:10.1080/00150190008008792](https://doi.org/10.1080/00150190008008792)) derives
  −0.47 pm/V from the difference of two larger numbers, and allows anything from −0.92 to
  −0.03. Shoji et al.'s is used (TC-1208).
- **The signs of $d_{33}$ and $d_{15}$** relative to $d_{31}$ are not measured in any source
  found. $d_{33}$ enters only the `eee` interaction, where all three waves are
  extraordinary: at $\phi = 0$ and $\theta = 60°$, $d_\mathrm{eff}$ is 0.047 pm/V with the chosen
  sign and −0.007 pm/V with the other.
- **Klein et al.'s effective coefficients** (p. 165) are not used by the tensor. One of the
  three agrees with it, and two lie outside their uncertainties (TC-1213). The table gives
  $d_\mathrm{eff}$ at the phase-matching angle $\theta$, as Klein et al. write it, and at
  $\theta + \rho$ with the walk-off angle $\rho$, as Shoji et al. do. A range in optmat's
  columns is not an uncertainty: it spans the two $YZ$ cuts, $\phi$ = 90° and 270°, and the
  measured and the Kleinman-symmetric tensor:

  | Second harmonic of 1.064 µm | Klein et al. (pm/V) | optmat, $\theta$ | optmat, $\theta + \rho$ |
  | --- | --- | --- | --- |
  | type II, $XZ$ plane, 32.56° | 1.50 ± 0.07 | 1.56 | 1.42 |
  | type I, $YZ$ plane, 22.88° | 1.76 ± 0.08 | 2.01–2.04 | 1.96–1.99 |
  | type I, $XZ$ plane, 22.88° | 0.10 ± 0.02 | 0.012–0.015 | 0.014–0.017 |

  With the ±5 % of $d_{22}$ added in quadrature, the difference in the $YZ$ plane is about 2 combined
  uncertainties. The one in the $XZ$ plane is the conflict in $d_{31}$.
- **Another measurement of type I** agrees with the tensor and not with Klein et al.: Velsko
  et al. (1991, Table VI, p. 2187, [doi:10.1109/3.135177](https://doi.org/10.1109/3.135177))
  found 2.04 pm/V for the second harmonic of 1.064 µm, on a polished plate against KDP with
  $d_{36}$ = 0.39 pm/V. They state no uncertainty for it and no plane.

## LBO's axes

LBO is biaxial, and **its polar axis is the dielectric $y$, not $z$** (TC-1220). The
setting is the crystallographic one, $X, Y, Z = a, b, c$, with $c$ the two-fold axis. The
dielectric axes are named by the size of the index, $n_x < n_y < n_z$, which gives

$$x = a, \qquad y = c, \qquad z = -b.$$

The minus sign keeps the axes right-handed. It changes no number: the mirror normal to $b$
makes the tensor the same for both senses. So $d_{32}$, a name in the setting, drives a
field along $y$ from two along $z$: it is the entry $d_{yzz}$ of `dielectric_d`.

```python
lbo = crystal_bundle("LBO")
d = lbo.dielectric_d("data")  # rows x, y, z; columns xx, yy, zz, yz, xz, xy
assert lbo.frame.crystallographic == ("+a", "+c", "-b")
assert d[1, 2] == lbo.data.d[2, 1]  # d_yzz is d32
```

Papers name these coefficients in either set of axes, and some later reviews exchange
$d_{31}$ and $d_{32}$ (OEP 9, section 4.5). optmat takes $+c$ as the sense for which $d_{32}$ is
positive (TC-1221).

## LBO's coefficients

| Coefficient | At 1.064 µm (pm/V) | Uncertainty | Sign |
| --- | --- | --- | --- |
| $d_{31}$ | −0.962 | ±0.052 | measured, against $d_{32}$ |
| $d_{32}$ | 1.042 | ±0.084 | convention: the sense of $+c$ |
| $d_{33}$ | 0.0608 | ±0.0031 | chosen, opposite to $d_{31}$ (TC-1224) |
| $d_{15}$ | −0.90 | ±0.20 | measured, against $d_{32}$ |
| $d_{24}$ | 0.98 | ±0.20 | chosen, as $d_{32}$ (TC-1225) |

- **Magnitudes.** $d_{31}$, $d_{32}$ and $d_{33}$ are Zhang et al.'s ratios to $d_{36}$ of KDP (2007,
  [doi:10.1364/josab.24.002877](https://doi.org/10.1364/josab.24.002877)), and $d_{15}$ and
  $d_{24}$ are Lin et al.'s (1990, [doi:10.1063/1.345765](https://doi.org/10.1063/1.345765)), measured
  at 1.079 µm.
- **The reference** is KDP's $d_{36}$ = 0.39 pm/V ± 5 % (Shoji et al. 1997, pp. 2272 and 2279,
  [doi:10.1364/josab.14.002268](https://doi.org/10.1364/josab.14.002268); TC-1217). The 5 % is in
  every uncertainty above. The one of $d_{33}$ is too small to be the whole: the paper's own
  table gives 0.06 ± 0.01 pm/V (TC-1218).
- **The Kleinman tensor** keeps $d_{31}$ and $d_{32}$, which are known much better, and sets
  $d_{15} = d_{31}$ and $d_{24} = d_{32}$ (the rule `preferred:d31,d32`, TC-1226).

**Against other measurements** (TC-1232). Alford and Smith's absolute $d_{32}$ is 1.04 ± 0.08
pm/V (2001, p. 532, [doi:10.1364/josab.18.000524](https://doi.org/10.1364/josab.18.000524)) and
agrees. Velsko et al.'s four plates (1991, Table VIIIa,
[doi:10.1109/3.135177](https://doi.org/10.1109/3.135177)) are all lower: optmat's `data` tensor is 19
to 25 % above each of them, on the same KDP reference. For the two type I plates that is about 2
combined uncertainties. The two type II plates agree with the `data` tensor, but only within the
22 % uncertainty of its $d_{15}$. They disagree with the `conservative` one, which sets
$d_{15} = d_{31}$ and is 33 and 27 % above them, 2.4 and 2.2 combined uncertainties. For the doubling of 1.064 µm in the $xy$ plane they
give 0.82 ± 0.06 pm/V, and optmat 1.02.

## LBO's temperature

LBO is phase matched by heating it, so its linear models depend on temperature.
`at_temperature` gives the crystal at another one; the tensor stays the same, because no
measurement of $d(T)$ is curated. Type I doubling of 1.0642 µm along $x$ needs
$n_z(\omega) = n_y(2\omega)$, which holds near 149 °C:

```python
hot = lbo.at_temperature(149 + 273.15)  # K
n_y = hot.axis_models[1].refractive_index(532.1e-9).real
n_z = hot.axis_models[2].refractive_index(1064.2e-9).real
assert abs(n_z - n_y) < 2e-6
```

The Sellmeier equations are Kato's of 1994 at 20 °C
([doi:10.1109/3.362711](https://doi.org/10.1109/3.362711)). Two relations give the change with
temperature. The first is the default (TC-1215):

| | `kato_1994/index_*` (default) | `kato_2018/index_*` |
| --- | --- | --- |
| Source | Kato 1994, Eq. 4 | Kato et al. 2018, Eq. 1, [doi:10.1088/1555-6611/aac9df](https://doi.org/10.1088/1555-6611/aac9df) |
| Temperatures | 20–320 °C | 20–200 °C |
| Type I doubling along $x$ at 1.030 µm | 194.2 °C | 202.3 °C, outside its range |
| at 1.0470 µm | 171.0 °C | 174.4 °C |
| at 1.0642 µm | 148.9 °C | 148.9 °C |
| at 1.5960 µm (160 °C observed) | 160.4 °C | 139.4 °C |
| Use it for | doubling near 1.03 µm, and in general | mixing $\omega + 3\omega \to 4\omega$ in a heated crystal |

The authors of the second report that the first does not reproduce phase matching at 0.266 µm
except near room temperature (2018, p. 4). At 20 °C the two are the same. To use the second,
give its models to the bundle:

```python
from optmat.solid.models.registry import model

relation = tuple(model(f"kato_2018/index_{axis}") for axis in "xyz")
alternative = lbo.with_parameters(axis_models=relation)
assert alternative.identity.digest != lbo.identity.digest
```

```{figure} /auto_gallery/solids/images/sphx_glr_plot_lbo_phase_matching_001.*
:alt: Phase-matching temperature of type I doubling along x against the fundamental wavelength, falling from about 300 degrees C at 0.96 um to 0 near 1.3 um and rising again; two model curves and Kato's fit to his own measurements, with measured points of others, and a close view near 1.030 um where Kato's fit lies on the default curve and the other reported values are below both models.

LBO's noncritical phase-matching temperature: the two relations, dashed outside the
temperatures of their sources, and the curated observations.
```

**Near 1.030 µm the measurements disagree: take the model's temperature as a starting point and
scan the oven.** The default gives 194.2 °C. So do Kato's own measurements, on which it was
built: his fit to them gives 194.4 °C, within 2 °C of his points (1994, Eq. 1a, p. 2950). Others
report lower temperatures. Xuan et al. set their oven to 187.9 °C (2015, PDF p. 5,
[doi:10.1364/oe.23.010564](https://doi.org/10.1364/oe.23.010564)), and Liu et al. give about 190
°C (2020, PDF p. 3, [doi:10.1364/oe.395948](https://doi.org/10.1364/oe.395948)), with a laser centred at 1030.8 nm,
where the default gives 193.0 °C. Hong et al. measured about 189.1 °C at 1.029 µm (2009, p. 16914,
[doi:10.1364/oe.17.016911](https://doi.org/10.1364/oe.17.016911)), where the default gives
195.6 °C; the 195.5 °C also quoted from them is calculated from Kato's relation. They put the
difference down to the calibration between the mount and the inside of the crystal, which
favours the default, but did not test it. None of the
three states an accuracy, and the temperature of an oven or a mount is not the crystal's.
Crystals may also differ: Lin et al. (1990, p. 162,
[doi:10.1016/0030-4018(90)90379-8](<https://doi.org/10.1016/0030-4018(90)90379-8>)) ascribe 149 °C
in theirs and 133 °C in another laboratory's, both at 1.064 µm, to the fluxes they were grown from. At 1.025 µm Ukachi et al.
measured 11 °C less than Kato.

**In a simulation, do not enter the oven's reading.** The model phase-matches at its own
temperature, 194.16 °C at 1.030 µm, and a few degrees away it does not. The temperature
acceptance there is 4.3 °C·cm (full width at half maximum), so the conversion at the reported
settings, relative to the model's best and without depletion or focusing, would be:

| Crystal | at 190 °C | at 187.9 °C |
| --- | --- | --- |
| 3 mm | 0.80 | 0.60 |
| 5 mm | 0.53 | 0.20 |
| 10 mm | 0.03 | 0.04 |

Find the model's phase-matching temperature first, as below, and set the bundle to that plus the
offset of your oven from its own maximum. In the laboratory, scan from about 185 to 200 °C.

```python
from scipy.optimize import brentq


def mismatch(kelvin, wavelength=1030e-9):
    """n_z of the fundamental minus n_y of the harmonic: type I along x."""
    crystal = lbo.at_temperature(kelvin)
    n_z = crystal.axis_models[2].refractive_index(wavelength).real
    n_y = crystal.axis_models[1].refractive_index(wavelength / 2).real
    return float(n_z - n_y)


optimum = brentq(mismatch, 440.0, 500.0)  # K
assert abs(optimum - 273.15 - 194.16) < 0.01
matched = lbo.at_temperature(optimum)
detuned = lbo.at_temperature(optimum - 1.0)  # an oven 1 K below its own maximum
```

**How the relations compare with measurements,** model minus observed, for type I along $x$
(TC-1227, TC-1229):

| Observation | Role | Kato 1994 | Kato et al. 2018 |
| --- | --- | --- | --- |
| 1.025 µm, 190.3 °C (Ukachi et al.) | shown beside the 1994 fit | +10.9 | +20.8 |
| 1.100 µm, 108.2 °C | the same | −0.6 | −4.4 |
| 1.150 µm, 61.1 °C | the same | −0.4 | −4.2 |
| 1.200 µm, 24.3 °C | the same | +2.4 | +1.5 |
| 1.064 µm, 148.0 °C (Ukachi et al.) | repeats a point of both fits | +1.2 | +1.2 |
| 1.064 µm, 148.5 °C (Gontijo) | repeats a point of both fits | +0.7 | +0.7 |
| 1.030 µm, 187.9 and ~190 °C | reported settings | +6.3, +4.2 | +14.5, +12.4 |
| 1.029 µm, ~189.1 °C (Hong et al.) | measured at the crystal's mount | +6.5 | +15.0 |

Ukachi et al. (1992, Table 1,
[doi:10.1364/josab.9.001128](https://doi.org/10.1364/josab.9.001128)) and Gontijo (1994,
[doi:10.1016/0030-4018(94)90670-x](<https://doi.org/10.1016/0030-4018(94)90670-x>)) state ±0.5 °C. By the
criterion written before the comparison, about ±1.7 °C here, neither relation passes at all
four of Ukachi et al.'s other wavelengths: the default fails at 1.025 and 1.200 µm, the 2018
relation at 1.025, 1.100 and 1.150 µm.

**Type II along $z$** was measured by Wu et al. from 1.145 to 1.346 µm (1993, Table I,
[doi:10.1063/1.352379](https://doi.org/10.1063/1.352379)). From 1.162 to 1.308 µm both relations
agree with them within 4.6 °C; outside that range they differ by up to 16 °C (1994) and 19 °C
(2018). Their type I temperatures are not used as evidence, because they give 133 °C at 1.064 µm,
where five other measurements give 148.0 to 149.5 °C (TC-1231). Koch et al. mixed 1.342 and
0.671 µm along $z$ in an oven at 174.4 °C (2014, p. 13653,
[doi:10.1364/oe.22.013648](https://doi.org/10.1364/oe.22.013648)). The default gives 8 °C more and the
2018 relation 32 °C more; their crystal was heated by the light, so the oven was cooler than it.

No independent measurement confirms either, so LBO's
temperature dependence is `provisional`.

(second-order-from-parts)=
## A tensor of your own

`CrystalBundle.from_parts` builds a bundle from your own coefficients, and makes the same
checks: the symmetry, the handedness of the frame, the senses, the materials and the
temperature that a model or its published formula states. A model that states none (your
own Sellmeier formula) holds at the `temperature` you give. Axes of different names need
separate model objects, even if the models are equal. Here BBO's curated axes take a tensor given by hand. The magnitudes are Shoji et al.'s at
1.064 µm ([doi:10.1364/josab.16.000620](https://doi.org/10.1364/josab.16.000620),
p. 622), rounded to 0.01 pm/V as they print them; the curated tensor uses their ratios. The
signs of $d_{33}$ and $d_{15}$ are assumed.

```python
from optmat.solid.crystal import CrystalBundle
from optmat.solid.quadratic import Coefficient, QuadraticTensor

paper = "Shoji et al. 1999"
assumed = {"sign": "chosen", "reason": "assumed: the sign of d31", "source": paper}
tensor = QuadraticTensor(
    material="BBO",
    name="shoji by hand",
    point_group="3m",
    coefficients=(
        Coefficient("d22", "value", 2.2e-12, sign="convention", source=paper),
        Coefficient("d31", "value", 0.04e-12, sign="convention", source=paper),
        Coefficient("d33", "value", 0.04e-12, **assumed),
        Coefficient("d15", "value", 0.03e-12, **assumed),
    ),
)
mine = CrystalBundle.from_parts(
    frame=bbo.frame,
    axis_models=bbo.axis_models,
    data=tensor,
    rule="permutation_mean",
    temperature=bbo.temperature,
)
assert mine.status == "user"
```

The effective coefficient of a direction follows from the tensor and the polarisations.
For type I interactions (two ordinary waves, one extraordinary) in point group 3m it is
$d_\mathrm{eff} = d_{31}\sin\theta - d_{22}\cos\theta\sin 3\phi$, without walk-off
(Klein et al. 2003, Eq. 1, p. 164,
[doi:10.1016/s0925-3467(02)00360-9](<https://doi.org/10.1016/s0925-3467(02)00360-9>)):

```python
import numpy as np

theta, phi = np.radians(22.9), np.radians(90.0)
o = np.array([np.sin(phi), -np.cos(phi), 0.0])
e = np.array(
    [-np.cos(theta) * np.cos(phi), -np.cos(theta) * np.sin(phi), np.sin(theta)]
)
d_eff = np.einsum("i,ijk,j,k", e, mine.dielectric_chi2("data"), o, o) / 2
formula = 0.04e-12 * np.sin(theta) - 2.2e-12 * np.cos(theta) * np.sin(3 * phi)
assert np.isclose(d_eff, formula, rtol=1e-12, atol=0)
```

At $\phi = 270°$ the two terms subtract instead: the cuts along $+Y$ and $-Y$ differ.

## The Kleinman tensor

A propagation code that conserves energy needs a constant tensor that is symmetric in all
three indices (Kleinman's condition). Measured coefficients need not be: here $d_{31}$ and
$d_{15}$ differ. `conservative` is a separate model, derived by a named rule, and
`departure` is what the derivation changed.

- The rule `permutation_mean` averages $d_{ijk}$ over the permutations of its indices. In
  3m it gives $d_{31} = d_{15} = (d_{31} + 2d_{15})/3$ and leaves $d_{22}$ and $d_{33}$.
- The rule `preferred` gives every joined entry the value of one coefficient, and names
  those: `"preferred:d31,d32"` in mm2 sets $d_{15} = d_{31}$ and $d_{24} = d_{32}$. It
  suits a crystal where one of a pair is known much better than the other. The names are
  in the order of the tensor's coefficients, one from each joined set.
- A joined coefficient takes the least trusted sign status of those it was derived from,
  and an uncertainty that includes the largest departure.

```python
joined = (0.04e-12 + 2 * 0.03e-12) / 3
assert np.isclose(mine.conservative.d[2, 0], joined, rtol=1e-12, atol=0)
assert np.isclose(mine.departure[2, 0], 0.04e-12 - joined, rtol=1e-9, atol=0)
```

## Identity and overrides

One digest covers the frame, the linear models, the tensor and the rule ({doc}`identity`).
`with_parameters(axis_models=..., data=...)` gives a `user` bundle that records the digest
it came from. `source(which)` is one line for a run's record, and ends with the bundle's
digest:

```python
assert mine.source("conservative").endswith(mine.identity.digest)
```

{ref}`Using optmat from a propagation code <second-order-handoff>` shows how solprop takes
a bundle.

## What is not covered

- The tensor is constant: it holds near its reference wavelength, and there is no
  Miller-type scaling. Shoji et al.'s $d_{22}$ falls by 27 % from 0.532 to 1.313 µm (2.6 to
  1.9 pm/V), and they find that Miller's rule does not describe it (p. 622). BBO's tensor
  is the one at 1.064 µm (TC-1210); the other three values are in the dataset
  `shoji_1999/d22`.
- LBO's tensor is the one at 1.064 µm, at every temperature. Its $d_{15}$ and $d_{24}$ were
  measured at 1.079 µm. Its linear models hold from 0.266 to 1.908 µm.
- BBO's linear models are for one temperature, so `at_temperature` refuses any other.
- Monoclinic and triclinic crystals are refused, because their dielectric axes turn with
  the wavelength.
