# The extreme ultraviolet

Read {doc}`conventions` and {doc}`models` for the polarizability and density
conventions. This chapter describes the absorbing response above the first
resonance; the {doc}`quickstart` introduces the below-resonance models. See
{ref}`helium <sphx_glr_auto_gallery_dispersion_plot_euv_he.py>` and
{ref}`heavier gases <sphx_glr_auto_gallery_dispersion_plot_euv_heavy.py>` in the gallery,
{mod}`optmat.gas.euv` for the interface, and {doc}`/the-data/sources` for the records.

Above its first resonance a gas absorbs, and its refractive index is complex. The package
builds it from the gas's dipole oscillator-strength distribution (`optmat.gas.euv`): the discrete
lines from the NIST database and the photoabsorption continuum from the curated
cross sections, joined to Henke's scattering factors at high energy. Both parts of the
polarizability follow:

$$
\mathrm{Re}\,\alpha(\omega) = \sum_i \frac{f_i}{E_i^2-\omega^2}
+ \mathcal{P}\!\int_I^\infty \frac{g(E)\,\mathrm{d}E}{E^2-\omega^2},\qquad
\mathrm{Im}\,\alpha(\omega) = \frac{\pi\,g(\omega)}{2\omega},
$$

with $g = \mathrm{d}f/\mathrm{d}E$ the continuum density (the photoionisation cross
section is $109.76$ Mb eV $\times\,g$). The same distribution gives the dipole sums
$S(k)$, which test it: the Thomas-Reiche-Kuhn sum $S(0)$ is the number of electrons, and
$S(-2)$ the static polarizability. The measured continuum is scaled, within its stated
uncertainty, so that $S(-2)$ equals the ab initio value (a constrained distribution in the
sense of Kumar and Meath); the higher-energy data are left alone and $S(0)$ is a check.
The index is $n = \sqrt{1+\chi}$ with the Lorentz-Lorenz $\chi$ of the complex
polarizability, so $\mathrm{Re}\,n - 1$ turns negative above threshold and
$\mathrm{Im}\,n$ is the absorption index.

A distribution is configured in `data/gas/euv/<gas>.toml`: the limits of the ion, the
lines and their Rydberg continuation, helium's resonance terms, the continuum sources,
the constraint, and the structure of the registry entry (its gaps, the guard above a
step and the distance at a knot). Every continuum starts at the gas's curated first
threshold, with its first tabulated density carried down to it (TC-1110).

The principal-value integral is taken segment by segment between the tabulated
energies, on which the density is a power law: by an 8-point Gauss-Legendre rule, and
next to the frequency with the pole term $g(\omega)\ln|(b-\omega)/(a-\omega)|$ taken
out in closed form. The $E^{-3.5}$ tail beyond the last energy is integrated the same
way to $10^4$ times it and in closed form beyond; the dipole sums are in closed form.
$10^4$ frequencies take about 0.1 s, and the frequency derivative, analytic, about
0.2 s (TC-1111).

The continuum constraint uses a bounded local secant iteration for small adjustments
within the measured uncertainty. If the sum does not respond to scaling, or a step
would make the continuum scale non-positive or non-finite, `constrained` raises
`DataError` (TC-736). A large change can require a different root solver; an invalid
trial step does not establish that the requested target is physically impossible.

## Helium

NIST's $1snp$ lines ($n = 2$-$10$, continued by the $n^{*-3}$ law to $n = 3000$), the
doubly excited resonances below the $N = 2$ threshold of He$^+$ as resonance terms
(their excess strengths, 0.0064 in all, as poles with no width), Samson et al.'s
absolute photoionisation cross section from the threshold (24.587 eV) to 120 eV (1-2 %)
without its six points inside those resonances, and Henke's $f_2$ from 120 eV to
30 keV. The measured continuum is scaled by 1.0037 to Puchalski et al.'s static
polarizability. Checks:

- $S(0) = 1.995$ against 2;
- the measured continuum before the constraint, from the threshold to 120 eV, with the
  six points left out and the resonance terms added, integrates to 1.419 against Samson
  et al.'s printed $1.4194 \pm 0.021$ (1.392 with the six points);
- below threshold the transform of the photoabsorption reproduces the ab initio
  refractive polarizability (`fit/He`) to 0.01 % in the infrared and 0.04 % at 70 nm;
- the absorption agrees with Liu's ab initio complex polarizability (27-58 eV) to 1.3 %;
- $f_1$ agrees with Henke's to 1 % above 70 eV; below about 50 eV Henke's is not reliable
  (as Henke et al. state).

The resonance terms come from a curated compilation that reproduces works not in the
library: the primary measurements were not read (TC-1107; {doc}`wanted`).

Between the first line (58.4 nm) and the threshold (50.4 nm) the Rydberg lines make the
index singular; the model gives the real part between the lines but carries no line
widths, so it is not an absorption model there (the `lines` and `series` gaps below).

## Neon

NIST's lines with oscillator strengths (the 3s-6s and 3d-5d members of both series,
0.246 in all), the unlisted higher members as one pseudo-line at 21.55 eV (0.046: Chan et
al.'s 1992 discrete total to 21.616 eV, the midpoint of the two thresholds, less the NIST
lines), Chan et al.'s continuum from the ionisation energy (21.5645 eV; their first
tabulated density carried down from 21.6 eV) to 250 eV and Henke's $f_2$ above. Chan's
neon continuum is normalised to the Thomas-Reiche-Kuhn sum rather than absolute; the
constraint to Lesiuk et al.'s static polarizability scales it by 1.052. Checks:

- $S(0) = 9.71$ against 10;
- below the first line the transform agrees with `fit/Ne` to 0.02 % in the visible and
  infrared, 0.32 % at 120 nm (the fit's own uncertainty there is 1.5 %);
- $S(-4) = 2.829$ and $S(-6) = 4.772$, 0.7 % and 3.2 % below Lesiuk et al.'s ab initio
  2.850(7) and 4.932(14). The photoabsorption gives *less* dispersion than theory, where
  the refractometry gives more (TC-92, TC-126).

## Argon, krypton and xenon

Chan et al.'s (1992) absolute dipole (e,e) oscillator strengths: their discrete lines
below the $^2P_{3/2}$ limit (with the unlisted higher members, the difference between their
"total to ionization" and the listed lines, as one pseudo-line just below the limit), their
continuum (5 %) from above the $^2P_{1/2}$ limit to 380-500 eV, and Henke's $f_2$ above.
The autoionising region between the two limits is not tabulated in the paper (only
plotted); its density is taken as the first tabulated value down to the lower limit (the
curated ionisation energy), an approximation the sum rules test. The measured continuum is then scaled to the static
polarizability (Lesiuk & Jeziorski for argon, Huot & Bose for krypton and xenon):

| Gas | Scale | $S(0)$ (TRK) | Against the fit, 0.5-2 µm | Note |
|---|---|---|---|---|
| Ar | 0.981 | 18.50 (18) | 0.003 % | $S(-4) = 27.934$ against Lesiuk's ab initio 27.976(15), 2.9 sigma: with the authors' 1993 erratum, the 7s/5d pair's 0.0426 is counted once and the pseudo-line takes the rest (TC-710) |
| Kr | 0.994 | 34.51 (36) | 0.09-0.13 % | |
| Xe | 1.0004 | 50.85 (54) | 0.004-0.05 % | |

Without the autoionising-region fill the scales would be 1.006, 1.10 and 1.30: xenon's
autoionising region carries a large share of its near-threshold strength.

Below the first resonance the fitted models are to be preferred: Chan's line energies are
printed to 1 meV, which near a resonance moves the polarizability by about 1 %.

## The registry entries

Each distribution is also a registry model, `euv/<gas>` for He, Ne, Ar, Kr and Xe
({mod}`optmat.gas.models.euv`), asked for by name: `default_model(gas)` is still
`fit/<gas>`. The entry and `euv_model` share one distribution. Its value is the
refractive polarizability, with the magnetic term where the configuration gives one
(He, Ne, Ar); its index is Lorentz-Lorenz with the refractivity virial ratio set to zero,
which is curated at optical wavelengths, and recorded so in its identity. Its status is
`provisional` (TC-1106): its uncertainty is stated (see *The uncertainty* below), but
no entry has an independent validator in every qualified interval, and helium's is
exceeded in places (TC-1138). Its kind is `distribution`, a model constructed from a
measured distribution.

```python
from optmat.gas.models.registry import model, spectral_structure

argon = model("euv/Ar")
alpha = argon.complex_polarizability(50e-9, warn=False)  # C m^2/V, Im > 0
sigma = argon.absorption_cross_section(50e-9, warn=False)  # m^2
mask = argon.support([100e-9, 50e-9])
assert mask.kind.tolist() == ["lines", "qualified"]
assert spectral_structure("Ar").digest == argon.structure.digest
```

He⁺ has an entry of the same form, `euv/He+` ({mod}`optmat.gas.models.euv_ions`;
OEP 11, phase 7): hydrogen's distribution in closed form, scaled with the reduced mass,
with the `lines` and `series` gaps and the structure record of the gases' entries, both
coverages of OEP 11 (`absorption_intervals` equal to `intervals`) and a `completion`
record. It is `validated`: exact as a model of the non-relativistic ion, with an
uncertainty stated by component. An ion has no density, so it gives the polarizability of
one ion and refuses the index. Its classes, guard and uncertainty are in {doc}`ions`.

**The four classes.** Every frequency from the lowest listed line to the last measured
energy is in one class:

| Class | Where | The real part | The absorption |
|---|---|---|---|
| qualified | the measured continuum, smooth on the scale of its tabulation | given | the model's |
| `lines` | from the lowest listed line to the last | given between the lines | not given: the complex value is NaN |
| `series` | from the last listed line to the first threshold, and the guard above it | NaN | NaN |
| `averaged` | resonances the data do not resolve | given | a band `mean` or a `background` |

A complex value with a finite real and a NaN imaginary part does not survive arithmetic,
so in a `lines` or `series` gap both parts are NaN; the real part between the lines is
`polarizability`. There `ComplexModel` returns a zero imaginary part instead: the two
differ by design. A gap is closed (its ends belong to it); a frequency on the boundary of
two gaps belongs to the one that returns less (`series`, then `lines`). Above the last
measured energy and below the lowest line a frequency is `outside`: the values there are
the scattering factors' and the lines', returned with a warning.

**The averaged gaps.** Each is widened by the 1 eV resolution of Chan et al.'s tables
and, where its bound is a printed energy rather than a threshold, rounded out to the
next tabulated energy; where a source is missing the gap is the wider one (TC-1112,
TC-1113):

| Gas | Gap (eV) | What it holds | Absorption |
|---|---|---|---|
| He | 59-66 | the doubly excited series below He$^+$ $N = 2$; its excess strength (0.0064) is in the model as resonance terms | background |
| He | 71-79.005 | the series below $N = 3$ and the higher thresholds to double ionisation; the listed excess strength below $N = 3$ (0.00024) is not added | background |
| Ne, Ar, Kr, Xe | $^2P_{3/2}$ limit to 1 eV above the $^2P_{1/2}$ limit | the autoionising region, at the first tabulated density | mean |
| Ne | 42.5-54.0 | the $2s \to np$ series and the doubly excited resonances | mean |
| Ar | 25.0-30.5, 243.0-254.0, 321.0-327.0 | the 3s window resonances; the 2p and 2s edges | mean |
| Kr | 23.5-28.5, 90.0-96.0, 206.0-224.0, 284.0-296.0 | the 4s resonances; the 3d, 3p and 3s edges | mean |
| Xe | 19.5-28.5, 64.0-72.0 | the 5s resonances; the 4d edge | mean |

Xenon's 4p and 4s edges show no step in Chan et al.'s table and have no curated energy:
no gap is declared there. `m.gaps` lists every gap with its kind, what it supplies, its
reason and its sources; outside the qualified intervals the model warns once
(`ModelRangeWarning`), naming the gap and its kind.

**The singular points.** The density steps at the first threshold, and its slope jumps
at every tabulated energy (a knot); every line is a pole. At a stored pole or step
(a wavelength equal to it bit for bit) the complex value, the real part and the
derivative are NaN, and `support().singular` is true. Next to one they are returned as
computed, large and finite, and never inside a qualified interval: the step of each
heavier gas lies in its `averaged` gap, and helium's is followed by a guard of 10 meV
that belongs to the `series` gap (TC-1109). The guard is meant to be the distance from
the step at which continuing the series ten times further moves the real part by less
than 1 % of its stated uncertainty. Recomputed from the uncertainty below it would be
0.23 meV, but that uncertainty is dominated next to the threshold by the 10 % scale on
the continued series, which reintroduces the step at the threshold; without that
component the criterion is met only from about 2 meV. The guard is kept at 10 meV
until the scale is tied to the continuum's error at the threshold (TC-1139). A
`bound` point is a resonance that is not in the model but is counted in its
uncertainty as a bound (helium's second complex, at 71.2-72.5 eV, inside its
`averaged` gap): the values there are finite, `support().singular` is false, and the
uncertainty of the real part has a pole. At a knot the value is finite and the
derivative of the real part diverges logarithmically: within a relative distance
$\eta = 10^{-6}$ of a knot the derivative is the mean of the two sides at that distance.
The guard and $\eta$ are data of the configuration.

**The support mask.** `support(wavelength)` evaluates nothing and warns of nothing.
`qualified` is true only strictly inside a qualified interval: false on every boundary,
in every gap, at every pole and step and within the guard. `kind` is the class,
`absorption` what the imaginary part is (`model`, `mean`, `background` or `none`), and
`singular` marks a stored pole or step.

**The structure record.** `spectral_structure(gas)` returns the lowest listed line
(helium's intercombination line at 20.964 eV, whatever its strength), every limit of
the ion with its datasets and uncertainty, every pole with its kind (`measured`,
`continued`, `pseudo`, `resonance`), every singular point, the gaps, the qualified
intervals, the guard, $\eta$ and a digest. Every position is a vacuum wavelength in
metres, computed as $2\pi c/\omega$ with $\omega = eE/\hbar$, so that a frequency
grid holding the same $\omega$ meets it bit for bit.

## The uncertainty

`m.polarizability_uncertainty(wavelength)` returns the standard uncertainty of each part
of the complex polarizability, their correlation, one signed component per independent
ingredient and the known offset of the central value; `m.dipole_sum(k)` returns
$S(k)$ with its uncertainty by the same estimator ({mod}`optmat.gas.models.euv_uncertainty`,
OEP 10, section 4.3).

```python
from optmat.constants import AU_POLARIZABILITY
from optmat.gas.models.registry import model

helium = model("euv/He")
u = helium.polarizability_uncertainty(41.3e-9)  # 30 eV
print(u.real / AU_POLARIZABILITY, u.imag / AU_POLARIZABILITY)  # about 0.008, 0.008
variance = sum(c.real[()] ** 2 for c in u.components.values()) + u.offset.real**2
```

**The estimator.** The distribution rests on ingredients $p_j$ with standard
uncertainties $u_j$: the measured continuum, whose relative error is correlated between
two energies as $\exp(-|\ln E/E'|/\ell)$ and expanded in independent modes on nodes
0.1 apart in $\ln E$; the line strengths and positions; the discrete total; helium's
scales and bound; the fill of the autoionising region; the scattering factors above the
last measured energy; and the static polarizability $\alpha_0$ the continuum is
constrained to. With $a_j = \partial\alpha/\partial p_j$ and
$g_j = \partial S(-2)/\partial p_j$, the estimator that takes $\alpha_0$ as one more
datum has the gain $K = a^{\mathsf T}\Sigma g/V$, $V = g^{\mathsf T}\Sigma g + u^2(\alpha_0)$,
and the components $u_j(a_j - K g_j)$ and $K u(\alpha_0)$. The real and imaginary parts
each have their own gain. The released value scales the measured continuum by one
factor instead; the difference, and the mean shift from the pseudo-line's position
(uniform from the last listed line to the first threshold, integrated by a 64-node
Gauss-Legendre rule), are a known offset, kept in the central value and counted in the
uncertainty (OEP 10, Q14). The sensitivities are computed directly, not interpolated:
$10^4$ frequencies take about 0.3 s.

**The choices.** Three inputs are labelled choices, not measurements: the fill of the
autoionising region, uniform from nothing to twice the present fill (Q4); neon's
continuum, 5 % (Q16; Chan et al.'s neon paper states no accuracy); and the 10 % scale
on helium's continued series. A NIST grade's limit is read as a standard uncertainty;
the limits of the plus grades (B+, C+, D+) that some neon lines carry are not defined
by any NIST source in hand and take the next wider grade's (TC-1132). Chan et al.'s
lines share their continuum's normalisation (to Samson and Yin at 21.218 eV for argon
and krypton, 16.848 eV for xenon), so each line carries the continuum's relative error
there as well as its printed uncertainty, which may count the normalisation twice
(TC-1136). The pseudo-line, which stands for the unlisted members, takes the whole
printed uncertainty of the discrete total as an independent input (about a third of
its strength), although the total shares the lines' normalisation and the pseudo-line
is the total less the listed lines. The stated uncertainty next to the lines is
therefore conservative: for argon at 17.5 eV it is 0.86 a.u. in the real part, against
0.66 with the pseudo-line at 5 %, and for neon at 22.66 eV 0.34 against 0.14; krypton
changes by about 1 % and xenon not at all.

**Where it is given.** In a qualified interval both parts. In a `lines` gap the real
part, with the line positions counted; the imaginary part is NaN. In a `series` gap
both are NaN. At a stored pole or step both are infinite; next to one they are finite
and large. At a stored `bound` point the real part's uncertainty is infinite and the
imaginary part's finite. The fill makes the real part's uncertainty diverge
logarithmically at the first measured energy, a knot that lies in each heavier gas's
`averaged` gap; there it is infinite, although the structure record lists the point
as a knot. In an `averaged` gap the uncertainty is that of the band mean or the
background the gap supplies, not of the atom's response.

**Per interval.** The correlation length $\ell$ is 1 by default (Q3), the scale on which
the stated accuracies of the sources change. The tables give each entry's ingredients
and, for every qualified interval and $\ell$ = 0.3, 1 and 3, the largest uncertainty of
each part and the three groups that contribute most to the real part's variance where it
is largest ("offset" is the known offset). They are written by
`tools/euv_uncertainty_tables.py`. The largest values sit at the ends of the intervals,
next to helium's guard and the edges of the averaged gaps.

**Helium.**

<!-- euv-uncertainty-inputs-He:start -->
| Ingredient | Count | $u_j$ | Read as | Source |
|---|---|---|---|---|
| continuum | 17 | 1-2 % (relative) | stated | `samson_1994/measured` |
| line strengths | 10 | 2.78e-10-0.000829 | grade limit | nist_asd_2026 (He I lines) |
| line positions | 10 | 1.29e-07-1.45e-07 eV | stated | nist_asd_2026 (He I lines) |
| continued scale | 1 | 0.1 (relative) | choice | the members above n = 10 follow an extrapolated n*^-3 law; 10 % is a labelled choice |
| resonance scale | 1 | 0.1 (relative) | spread | the spread between the two curated compilations of the excess strengths (sakamoto_2010, berkowitz_1997) |
| bound sakamoto_2010/excess_He | 1 | 0.577 of the whole | bound | the six resonances listed at 71.2-72.5 eV, which the measured points kept at 71, 72 and 73 eV may already contain |
| tail | 1 | 0.0744 (relative) | computed | `henke_1993/he` |
| static polarizability | 1 | 1.4e-07 a.u. | stated | `puchalski_2016/cauchy_total` |
<!-- euv-uncertainty-inputs-He:end -->

<!-- euv-uncertainty-intervals-He:start -->
| Interval (eV) | $\ell$ | Largest $u(\operatorname{Re}\alpha)$ (a.u.) at (eV) | Largest $u(\operatorname{Im}\alpha)/\operatorname{Im}\alpha$ at (eV) | Leading shares of $u^2(\operatorname{Re}\alpha)$ there |
|---|---|---|---|---|
| 24.6-59 | 0.3 | 0.273 at 24.6 | 1.73 % at 59 | continued scale 94 %, continuum 5 %, offset 1 % |
| 24.6-59 | 1 | 0.273 at 24.6 | 1.37 % at 59 | continued scale 96 %, continuum 3 %, offset 0 % |
| 24.6-59 | 3 | 0.272 at 24.6 | 0.969 % at 59 | continued scale 97 %, continuum 2 %, offset 0 % |
| 66-71 | 0.3 | 0.00264 at 66 | 1.89 % at 66 | continuum 81 %, resonance scale 13 %, tail 3 % |
| 66-71 | 1 | 0.00206 at 71 | 1.56 % at 71 | continuum 49 %, bound sakamoto_2010/excess_He 37 %, tail 5 % |
| 66-71 | 3 | 0.0017 at 71 | 1.13 % at 71 | bound sakamoto_2010/excess_He 54 %, continuum 26 %, tail 7 % |
| 79.01-120 | 0.3 | 0.00203 at 120 | 2.02 % at 120 | tail 85 %, continuum 14 %, offset 1 % |
| 79.01-120 | 1 | 0.00206 at 120 | 1.86 % at 120 | tail 83 %, continuum 16 %, line strengths 1 % |
| 79.01-120 | 3 | 0.00201 at 120 | 1.44 % at 120 | tail 89 %, continuum 10 %, line strengths 1 % |
<!-- euv-uncertainty-intervals-He:end -->

**Neon.** Its coverage is provisional: it rests on the 5 % choice and the plus grades.

<!-- euv-uncertainty-inputs-Ne:start -->
| Ingredient | Count | $u_j$ | Read as | Source |
|---|---|---|---|---|
| continuum | 26 | 5 % (relative) | choice | `chan_1992_neon/continuum_Ne` |
| line strengths | 17 | 0.000134-0.0043 | grade limit | nist_asd_2026 (Ne I lines) |
| line positions | 17 | 4.82e-06-5.12e-06 eV | stated | nist_asd_2026 (Ne I lines) |
| discrete total | 1 | 0.015 | stated | `chan_1992_neon/present_total_Ne` |
| fill | 1 | 0.577 of the present fill | choice | no measured mean of the autoionising region between the two limits of the ion is curated |
| tail | 1 | 0.0737 (relative) | computed | `henke_1993/ne` |
| static polarizability | 1 | 0.00036 a.u. | stated | `lesiuk_2020/cauchy_Ne` |
<!-- euv-uncertainty-inputs-Ne:end -->

<!-- euv-uncertainty-intervals-Ne:start -->
| Interval (eV) | $\ell$ | Largest $u(\operatorname{Re}\alpha)$ (a.u.) at (eV) | Largest $u(\operatorname{Im}\alpha)/\operatorname{Im}\alpha$ at (eV) | Leading shares of $u^2(\operatorname{Re}\alpha)$ there |
|---|---|---|---|---|
| 22.66-42.5 | 0.3 | 0.374 at 22.66 | 4.1 % at 23.8 | offset 43 %, discrete total 42 %, continuum 11 % |
| 22.66-42.5 | 1 | 0.339 at 22.66 | 3.2 % at 22.66 | discrete total 57 %, offset 31 %, continuum 8 % |
| 22.66-42.5 | 3 | 0.33 at 22.66 | 2.35 % at 22.66 | discrete total 62 %, offset 28 %, continuum 6 % |
| 54-250 | 0.3 | 0.0588 at 54 | 6.97 % at 250 | continuum 83 %, offset 15 %, discrete total 1 % |
| 54-250 | 1 | 0.0418 at 54 | 6.19 % at 250 | continuum 89 %, offset 9 %, discrete total 1 % |
| 54-250 | 3 | 0.0267 at 54 | 4.61 % at 250 | continuum 95 %, offset 4 %, discrete total 1 % |
<!-- euv-uncertainty-intervals-Ne:end -->

**Argon.**

<!-- euv-uncertainty-inputs-Ar:start -->
| Ingredient | Count | $u_j$ | Read as | Source |
|---|---|---|---|---|
| continuum | 36 | 5 % (relative) | stated | `chan_1992/continuum_Ar` |
| line strengths | 14 | 0.0001-0.013 | stated | `chan_1992/present_Ar` |
| line positions | 14 | 0.001 eV | resolution | `chan_1992/present_Ar` |
| discrete total | 1 | 0.043 | stated | `chan_1992/present_total_Ar` |
| fill | 1 | 0.577 of the present fill | choice | no measured mean of the autoionising region between the two limits of the ion is curated |
| tail | 1 | 0.201 (relative) | computed | `henke_1993/ar` |
| static polarizability | 1 | 0.0019 a.u. | stated | `lesiuk_2023/cauchy_Ar` |
<!-- euv-uncertainty-inputs-Ar:end -->

<!-- euv-uncertainty-intervals-Ar:start -->
| Interval (eV) | $\ell$ | Largest $u(\operatorname{Re}\alpha)$ (a.u.) at (eV) | Largest $u(\operatorname{Im}\alpha)/\operatorname{Im}\alpha$ at (eV) | Leading shares of $u^2(\operatorname{Re}\alpha)$ there |
|---|---|---|---|---|
| 16.94-25 | 0.3 | 1.25 at 16.94 | 4.05 % at 17.39 | fill 37 %, discrete total 35 %, continuum 23 % |
| 16.94-25 | 1 | 1.24 at 16.94 | 3 % at 17.39 | fill 41 %, discrete total 39 %, continuum 14 % |
| 16.94-25 | 3 | 1.23 at 16.94 | 2.36 % at 16.94 | fill 43 %, discrete total 41 %, continuum 11 % |
| 30.5-243 | 0.3 | 0.227 at 30.5 | 5.31 % at 186.4 | continuum 85 %, line strengths 4 %, discrete total 4 % |
| 30.5-243 | 1 | 0.154 at 30.5 | 5.26 % at 225.9 | continuum 67 %, line strengths 9 %, discrete total 9 % |
| 30.5-243 | 3 | 0.116 at 30.5 | 4.66 % at 227.1 | continuum 45 %, offset 16 %, line strengths 15 % |
| 254-321 | 0.3 | 0.00536 at 254 | 5.34 % at 276.6 | continuum 90 %, offset 5 %, tail 5 % |
| 254-321 | 1 | 0.0053 at 254 | 5.3 % at 305 | continuum 89 %, offset 5 %, tail 5 % |
| 254-321 | 3 | 0.00462 at 254 | 4.78 % at 305 | continuum 89 %, tail 6 %, offset 4 % |
| 327-500 | 0.3 | 0.00957 at 500 | 5.35 % at 500 | tail 86 %, continuum 11 %, offset 3 % |
| 327-500 | 1 | 0.00976 at 500 | 5.32 % at 500 | tail 83 %, continuum 14 %, offset 3 % |
| 327-500 | 3 | 0.00972 at 500 | 4.92 % at 500 | tail 84 %, continuum 14 %, offset 2 % |
<!-- euv-uncertainty-intervals-Ar:end -->

**Krypton.**

<!-- euv-uncertainty-inputs-Kr:start -->
| Ingredient | Count | $u_j$ | Read as | Source |
|---|---|---|---|---|
| continuum | 35 | 5 % (relative) | stated | `chan_1992/continuum_Kr` |
| line strengths | 13 | 0.0002-0.015 | stated | `chan_1992/present_Kr` |
| line positions | 13 | 0.001 eV | resolution | `chan_1992/present_Kr` |
| discrete total | 1 | 0.056 | stated | `chan_1992/present_total_Kr` |
| fill | 1 | 0.577 of the present fill | choice | no measured mean of the autoionising region between the two limits of the ion is curated |
| tail | 1 | 0.0567 (relative) | computed | `henke_1993/kr` |
| static polarizability | 1 | 0.005 a.u. | stated | `kumar_2010/huot_bose_1991_Kr` |
<!-- euv-uncertainty-inputs-Kr:end -->

<!-- euv-uncertainty-intervals-Kr:start -->
| Interval (eV) | $\ell$ | Largest $u(\operatorname{Re}\alpha)$ (a.u.) at (eV) | Largest $u(\operatorname{Im}\alpha)/\operatorname{Im}\alpha$ at (eV) | Leading shares of $u^2(\operatorname{Re}\alpha)$ there |
|---|---|---|---|---|
| 15.67-23.5 | 0.3 | 2.56 at 15.67 | 4.32 % at 16.99 | continuum 51 %, fill 46 %, discrete total 2 % |
| 15.67-23.5 | 1 | 2.69 at 15.67 | 3.72 % at 15.67 | fill 56 %, continuum 41 %, discrete total 2 % |
| 15.67-23.5 | 3 | 2.73 at 15.67 | 3.34 % at 15.67 | fill 60 %, continuum 37 %, discrete total 3 % |
| 28.5-90 | 0.3 | 0.266 at 28.58 | 5 % at 59.95 | continuum 83 %, fill 11 %, line strengths 3 % |
| 28.5-90 | 1 | 0.199 at 28.66 | 4.89 % at 87.95 | continuum 67 %, fill 22 %, line strengths 5 % |
| 28.5-90 | 3 | 0.158 at 28.75 | 4.34 % at 88.2 | continuum 53 %, fill 30 %, line strengths 7 % |
| 96-206 | 0.3 | 0.0131 at 125 | 5.02 % at 144 | continuum 97 %, fill 1 %, tail 1 % |
| 96-206 | 1 | 0.0139 at 96 | 4.99 % at 191.9 | continuum 89 %, fill 7 %, line strengths 2 % |
| 96-206 | 3 | 0.0115 at 110 | 4.62 % at 192.3 | continuum 97 %, tail 1 %, line strengths 1 % |
| 224-284 | 0.3 | 0.00892 at 224 | 5.03 % at 284 | continuum 97 %, tail 2 %, offset 0 % |
| 224-284 | 1 | 0.00668 at 224 | 5.02 % at 284 | continuum 92 %, tail 4 %, fill 2 % |
| 224-284 | 3 | 0.00492 at 281 | 4.72 % at 284 | continuum 75 %, tail 11 %, fill 10 % |
| 296-380 | 0.3 | 0.0113 at 380 | 5.03 % at 380 | tail 50 %, continuum 48 %, offset 1 % |
| 296-380 | 1 | 0.0124 at 380 | 5.03 % at 380 | continuum 57 %, tail 41 %, offset 1 % |
| 296-380 | 3 | 0.0126 at 380 | 4.78 % at 380 | continuum 55 %, tail 40 %, fill 3 % |
<!-- euv-uncertainty-intervals-Kr:end -->

**Xenon.**

<!-- euv-uncertainty-inputs-Xe:start -->
| Ingredient | Count | $u_j$ | Read as | Source |
|---|---|---|---|---|
| continuum | 36 | 5 % (relative) | stated | `chan_1992/continuum_Xe` |
| line strengths | 12 | 0.0005-0.019 | stated | `chan_1992/present_Xe` |
| line positions | 12 | 0.001 eV | resolution | `chan_1992/present_Xe` |
| discrete total | 1 | 0.08 | stated | `chan_1992/present_total_Xe` |
| fill | 1 | 0.577 of the present fill | choice | no measured mean of the autoionising region between the two limits of the ion is curated |
| tail | 1 | 0.0577 (relative) | computed | `henke_1993/xe` |
| static polarizability | 1 | 0.005 a.u. | stated | `kumar_2010/huot_bose_1991_Xe` |
<!-- euv-uncertainty-inputs-Xe:end -->

<!-- euv-uncertainty-intervals-Xe:start -->
| Interval (eV) | $\ell$ | Largest $u(\operatorname{Re}\alpha)$ (a.u.) at (eV) | Largest $u(\operatorname{Im}\alpha)/\operatorname{Im}\alpha$ at (eV) | Leading shares of $u^2(\operatorname{Re}\alpha)$ there |
|---|---|---|---|---|
| 14.44-19.5 | 0.3 | 3.82 at 14.44 | 4.67 % at 14.8 | continuum 77 %, fill 20 %, line strengths 2 % |
| 14.44-19.5 | 1 | 4.09 at 14.44 | 4.43 % at 14.8 | continuum 72 %, fill 26 %, line strengths 1 % |
| 14.44-19.5 | 3 | 4.22 at 14.44 | 4.31 % at 14.8 | continuum 69 %, fill 29 %, line strengths 1 % |
| 28.5-64 | 0.3 | 0.218 at 28.5 | 4.99 % at 48.97 | continuum 93 %, fill 3 %, line strengths 2 % |
| 28.5-64 | 1 | 0.2 at 28.5 | 4.92 % at 59.98 | continuum 84 %, fill 11 %, line strengths 3 % |
| 28.5-64 | 3 | 0.171 at 28.5 | 4.67 % at 59.98 | continuum 76 %, fill 16 %, line strengths 5 % |
| 72-398 | 0.3 | 0.09 at 85.1 | 5 % at 398 | continuum 100 %, line strengths 0 %, offset 0 % |
| 72-398 | 1 | 0.0892 at 77.77 | 5 % at 398 | continuum 100 %, fill 0 %, line strengths 0 % |
| 72-398 | 3 | 0.0836 at 77.77 | 4.91 % at 398 | continuum 94 %, fill 5 %, discrete total 0 % |
<!-- euv-uncertainty-intervals-Xe:end -->

**The held-out comparisons.** Liu's ab initio complex polarizability of helium
(Table II of `liu_1997`, no uncertainty stated) and the ab initio dipole sums $S(-4)$ and
$S(-6)$ were not used in the construction, which uses only $S(-2)$. $z$ is the
difference over the combined standard uncertainty. Liu's energies are taken as printed;
a reduced-mass difference of the frequency axis ($1.4 \times 10^{-4}$ relative, TC-16)
would move the real part by about $10^{-4}$ a.u., well inside the uncertainty.

<!-- euv-uncertainty-liu:start -->
| Energy (eV) | $\operatorname{Re}\alpha$ model | Liu | $z$, $\ell$ = 0.3 / 1 / 3 | $\operatorname{Im}\alpha$ model | Liu | $z$, $\ell$ = 0.3 / 1 / 3 |
|---|---|---|---|---|---|---|
| 27 | -0.5660 | -0.570 | +0.3 / +0.4 / +0.5 | 2.5211 | 2.520 | +0.1 / +0.1 / +0.1 |
| 30 | -0.7642 | -0.758 | -0.5 / -0.7 / -1.1 | 1.9074 | 1.911 | -0.3 / -0.4 / -0.6 |
| 35 | -0.8174 | -0.809 | -0.9 / -1.3 / -2.0 | 1.2429 | 1.242 | +0.1 / +0.2 / +0.2 |
| 40 | -0.7464 | -0.739 | -1.2 / -1.5 / -2.3 | 0.8403 | 0.843 | -0.4 / -0.6 / -0.9 |
| 45 | -0.6472 | -0.645 | -0.4 / -0.5 / -0.8 | 0.5862 | 0.594 | -1.6 / -2.2 / -3.2 |
| 50 | -0.5550 | -0.555 | -0.0 / -0.0 / -0.0 | 0.4297 | 0.433 | -0.6 / -0.8 / -1.2 |
| 55 | -0.4655 | -0.473 | +2.0 / +2.7 / +3.8 | 0.3230 | 0.326 | -0.7 / -0.9 / -1.3 |
| 58 | -0.4205 | -0.426 | +1.5 / +2.0 / +2.5 | 0.2897 | 0.288 | +0.4 / +0.5 / +0.7 |
<!-- euv-uncertainty-liu:end -->

<!-- euv-uncertainty-sums:start -->
| Gas | Sum | Model ($\ell$ = 1, a.u.) | Ab initio | Source | $z$, $\ell$ = 0.3 / 1 / 3 |
|---|---|---|---|---|---|
| He | S(-4) | 1.5445 ± 0.0017 | 1.5432 ± 6.2e-06 | `puchalski_2016/cauchy_total` | +0.71 / +0.73 / +0.78 |
| He | S(-6) | 2.0444 ± 0.0032 | 2.0428 ± 1.2e-05 | `puchalski_2016/cauchy_total` | +0.50 / +0.50 / +0.52 |
| Ne | S(-4) | 2.8292 ± 0.0351 | 2.8500 ± 0.007 | `lesiuk_2020/cauchy_Ne` | -0.52 / -0.58 / -0.62 |
| Ne | S(-6) | 4.7718 ± 0.0864 | 4.9320 ± 0.014 | `lesiuk_2020/cauchy_Ne` | -1.72 / -1.83 / -1.87 |
| Ar | S(-4) | 27.9338 ± 0.3126 | 27.9760 ± 0.015 | `lesiuk_2023/cauchy_Ar` | -0.12 / -0.13 / -0.14 |
| Ar | S(-6) | 95.3097 ± 1.9044 | 95.0200 ± 0.11 | `lesiuk_2023/cauchy_Ar` | +0.14 / +0.15 / +0.16 |
<!-- euv-uncertainty-sums:end -->

Of Liu's sixteen values two lie outside twice the uncertainty at $\ell = 1$ (the real
part at 55 eV, $z = +2.7$, and the imaginary part at 45 eV, $-2.2$), and the real part
at 58 eV is at the edge ($+1.95$); the agreement worsens as $\ell$ grows, because a longer correlation shrinks the
uncertainty that remains after the constraint. The dipole sums agree within their
uncertainty, neon's $S(-6)$ at $-1.8$. Every entry stays `provisional`: helium's
validator is exceeded in places, the other gases have none for the complex
polarizability, and the status is per entry while the validators cover only some
intervals (TC-1138).

## The three corrections

The registry entries brought three corrections to the released distributions; they
change `euv_model`'s numbers for helium and neon, and no default (OEP 10, section 4.4):

- **Neon's onset.** The continuum started at Chan et al.'s first tabulated energy,
  21.6 eV, so the model absorbed nothing from the ionisation energy (21.5645 eV) to
  there. It now starts at the curated threshold; the scale moves from 1.054 to 1.052
  and the absorption by about $-0.2$ % (TC-1110).
- **Helium's resonance region.** Six measured points inside the doubly excited
  resonances made a window some tens of meV wide into a dip 3.9 eV wide. They are left
  out, and the resonances' excess strengths added as resonance terms; the scale moves
  from 1.012 to 1.004, the absorption by $-0.8$ % outside the gap, and the real part by
  up to $+0.07$ a.u. below it (TC-1107).
- **Helium's series.** It stopped at $n = 60$, 3.8 meV below the threshold, and the
  strength left out made the real part rise artificially towards the threshold
  ([#62](https://github.com/LupoLab/optmat/issues/62)): $+0.17$ a.u. 10 meV above it. It
  is now continued to $n = 3000$, which changes the real part by 0.33 a.u. at 10 meV
  above the threshold and 0.04 a.u. at 0.1 eV (TC-1108).

The new quadrature moves the other gases' scales by less than $10^{-4}$ and their
absorption by up to 0.06 % next to the tabulated energies, which the released fixed grid
smoothed over; two printed digits above move with it (TC-1111).
