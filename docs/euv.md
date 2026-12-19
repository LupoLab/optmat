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
`provisional`, "its uncertainty is not yet stated" (TC-1106); its kind is
`distribution`, a model constructed from a measured distribution.

```python
from optmat.gas.models.registry import model, spectral_structure

argon = model("euv/Ar")
alpha = argon.complex_polarizability(50e-9, warn=False)  # C m^2/V, Im > 0
sigma = argon.absorption_cross_section(50e-9, warn=False)  # m^2
mask = argon.support([100e-9, 50e-9])
assert mask.kind.tolist() == ["lines", "qualified"]
assert spectral_structure("Ar").digest == argon.structure.digest
```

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
that belongs to the `series` gap (TC-1109). At a knot the value is finite and the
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
