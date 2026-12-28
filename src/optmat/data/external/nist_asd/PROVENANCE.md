# NIST Atomic Spectra Database: noble-gas resonance lines

A. Kramida, Yu. Ralchenko, J. Reader and NIST ASD Team, NIST Atomic Spectra Database
(version 5.12), https://physics.nist.gov/asd, National Institute of Standards and
Technology. Queried 2026-09-24 with the lines form, tab-separated output (`format=3`),
vacuum wavelengths in nm, energies in cm^-1, oscillator strengths `fik` with their
accuracy grades (`Acc`), configurations, terms, J and statistical weights, and the
bibliographic keys of the transition probabilities (`tp_ref`) and lines (`line_ref`):

| File | Spectrum | Wavelength window (nm) |
|---|---|---|
| `He_I_lines.tsv` | He I | 40-60 |
| `Ne_I_lines.tsv` | Ne I | 40-76 |
| `Ar_I_lines.tsv` | Ar I | 70-110 |
| `Kr_I_lines.tsv` | Kr I | 80-125 |
| `Xe_I_lines.tsv` | Xe I | 90-150 |

The query string was, with the spectrum and window substituted:
`https://physics.nist.gov/cgi-bin/ASD/lines1.pl?spectra=Ar+I&limits_type=0&low_w=70&upp_w=110&unit=1&submit=Retrieve+Data&de=0&format=3&line_out=0&en_unit=0&output=0&bibrefs=1&page_size=15&show_obs_wl=1&show_calc_wl=1&unc_out=1&order_out=0&max_low_enrg=&show_av=2&max_upp_enrg=&tsb_value=0&min_str=&A_out=0&f_out=on&intens_out=on&max_str=&allowed_out=1&forbid_out=1&min_accur=&min_intens=&conf_out=on&term_out=on&enrg_out=on&J_out=on&g_out=on`.

The files are kept as returned. They give the positions of the resonance lines (known to
1e-7 relative) that anchor the oscillator models' poles, and the oscillator strengths
that serve as priors, each with NIST's accuracy grade (AAA <= 0.3 %, AA <= 1 %, A+ <= 2 %,
A <= 3 %, B+ <= 7 %, B <= 10 %, C+ <= 18 %, C <= 25 %, D+ <= 40 %, D <= 50 %, E > 50 %).

## Ionisation energies

`ionization_energies.csv`: the ionisation energies of He I, He II, Ne I, Ne II, Ar I,
Ar II, Kr I, Kr II, Xe I and Xe II in eV, with their uncertainties, ground shells and
levels, the level of the ion left behind and NIST's bibliographic keys, queried
2026-09-26 with the ionization-energies form, CSV output (`format=2`, cells written as
`="..."`), kept as returned (sha256
`77ef199112bb9efa0563aac90e765c18b021edbc10652c5a932fab3e3e27b9d2`). The query was
`https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=He+I%3B+He+II%3B+Ne+I%3B+Ne+II%3B+Ar+I%3B+Ar+II%3B+Kr+I%3B+Kr+II%3B+Xe+I%3B+Xe+II&units=1&format=2&order=0&at_num_out=on&sp_name_out=on&ion_charge_out=on&el_name_out=on&seq_out=on&shells_out=on&level_out=on&ion_conf_out=on&e_out=0&unc_out=on&biblio=on`.
The source record is `nist_asd_2026`.

## Levels of the noble-gas ions

The energy levels of Ne II, Ar II, Kr II and Xe II in cm^-1 above the ion's ground
level, with their uncertainties, configurations, terms, J, Landé factors or leading
percentages and NIST's bibliographic keys, queried 2026-09-28 with the levels form,
tab-delimited output (`format=3`, cells in double quotes), kept as returned:

| File | Spectrum | Lines | sha256 |
|---|---|---|---|
| `Ne_II_levels.tsv` | Ne II | 386 | `8568223b0558d1ff31820db06ef7730985ee1f6ee51e0aa36b565ede70be8bfb` |
| `Ar_II_levels.tsv` | Ar II | 420 | `bcc7d15ea55def60e20414fa40cd764507ed43f99b7a13374b2252d515b1a0e0` |
| `Kr_II_levels.tsv` | Kr II | 164 | `b05bd725fb46a1e7b0f801de308a8bce321547ed49e64d95bdd13c2df691c11c` |
| `Xe_II_levels.tsv` | Xe II | 165 | `97801228090952bc85d0518fdacb4fd757ca2bb995b67c8c7d3d602cc2b00830` |

The query was, with the spectrum substituted (`Ne+II`, `Ar+II`, `Kr+II`, `Xe+II`):
`https://physics.nist.gov/cgi-bin/ASD/energy1.pl?de=0&spectrum=Ar+II&units=0&format=3&output=0&page_size=15&multiplet_ordered=0&conf_out=on&term_out=on&level_out=on&unc_out=1&j_out=on&lande_out=on&perc_out=on&biblio=on&temp=&submit=Retrieve+Data`.

The columns are Configuration, Term, J, Prefix, Level (cm-1), Suffix, Uncertainty
(cm-1), then Leading percentages (Ne II, Kr II) or Lande (Ar II, Xe II), and Reference.
The second row of each file is the np5 2P*<1/2> level, the upper level of the ion's
ground term; the source record `nist_asd_2026` holds it (datasets `level_<ion>_2P12`).
NIST gives no uncertainty for that level of Kr II and Xe II, and no bibliographic key
for that of Kr II.

## Levels of the neutral noble gases

The energy levels of He I, Ne I, Ar I, Kr I and Xe I in cm^-1 above the atom's ground
level, queried 2026-10-07 with the same levels form and options as the ions' levels
above (tab-delimited output, `format=3`, cells in double quotes), kept as returned:

| File | Spectrum | Lines | sha256 |
|---|---|---|---|
| `He_I_levels.tsv` | He I | 844 | `bf3d600fbfa4f49792f4a885ab5bba438aa1092a334a9e54e885cb4a40e69b29` |
| `Ne_I_levels.tsv` | Ne I | 376 | `586e71f2f50b4b6d908f2fafa31bb1e6baa210a918e7f5cf2090e79f132adede` |
| `Ar_I_levels.tsv` | Ar I | 505 | `db515019bc50c5c99a214ea0e8de0c81067f13b1d48a073534783cd2ba2ca934` |
| `Kr_I_levels.tsv` | Kr I | 529 | `b9578d615a66beb870ad2159ad260167447258b55522c418abc5b66ec9fbaba2` |
| `Xe_I_levels.tsv` | Xe I | 446 | `0d6e09af74c0cb61f53dcd027151759a6d8937afaaf3cf167cf9a0a52bb223eb` |

The query was the ions' with the spectrum `He+I`, `Ne+I`, `Ar+I`, `Kr+I` or `Xe+I`. The
columns are Configuration, Term, J, Prefix, Level (cm-1), Suffix, Uncertainty (cm-1),
then Leading percentages (Ne I, Kr I) or Lande (where given), and Reference. NIST
brackets every helium level: "Square brackets indicate the energies determined by
interpolation, extrapolation, or other semi-empirical procedure relying on some known
experimental values" (levels help page, read 2026-10-07). NIST gives no uncertainty and
no bibliographic key for the argon and krypton levels used here, and no uncertainty for
the xenon levels. The source record `nist_asd_2026` holds, per atom, the lowest levels
that bound the frequencies at which the third-order response is off resonance (datasets
`level_<atom>_*`; the manual page *Third-order nonlinearity*).

## Lines of the neutral atoms beyond the resonance lines

The lines of Ne I, Ar I, Kr I and Xe I from the end of the resonance-line windows
above to 5000 nm: the transitions among excited levels (ns-np, np-nd, ...) with their
transition probabilities `Aki`, oscillator strengths `fik`, accuracy grades, energies,
configurations, terms and J, for the sums over intermediate states of two-photon
amplitudes (OEP 6, Q9; OEP 8). Queried 2026-10-09 with the lines form as above, but
with **vacuum wavelengths at every wavelength** (`show_av=3`), kept as returned. The
default `show_av=2` gives air wavelengths from 200 to 2000 nm. The first query of these
windows used `show_av=1`, which is vacuum below 1000 nm and *wavenumber* above: NIST
then writes minus the wavenumber in cm⁻¹, times 1e-9, into the nm columns. Those files
were replaced on the same day (TC-985); every other column was identical.

| File | Spectrum | Wavelength window (nm) | Lines (rows) | sha256 |
|---|---|---|---|---|
| `Ne_I_lines_nir.tsv` | Ne I | 76-5000 | 1483 | `de139b0e9bd6edd77caf6be0e0dd86e04ac374e6db84e9210b65f2317f798398` |
| `Ar_I_lines_nir.tsv` | Ar I | 110-5000 | 440 | `679c4ceb3b2d104738fb93265fec0b0e85bdae53f2f826e1c3f9965ea8361c65` |
| `Kr_I_lines_nir.tsv` | Kr I | 125-5000 | 746 | `3b67d4004eafad8f841b423cd2331220111b20d08f16da580daa1b25002513cb` |
| `Xe_I_lines_nir.tsv` | Xe I | 150-5000 | 980 | `e359a15ef9f62054e8a4a459abd22d7fcd4146d16aef39cab88036361c68aa3f` |

The query string was the resonance lines' with `show_av=3` and the spectrum and window
substituted:
`https://physics.nist.gov/cgi-bin/ASD/lines1.pl?spectra=Ar+I&limits_type=0&low_w=110&upp_w=5000&unit=1&submit=Retrieve+Data&de=0&format=3&line_out=0&en_unit=0&output=0&bibrefs=1&page_size=15&show_obs_wl=1&show_calc_wl=1&unc_out=1&order_out=0&max_low_enrg=&show_av=3&max_upp_enrg=&tsb_value=0&min_str=&A_out=0&f_out=on&intens_out=on&max_str=&allowed_out=1&forbid_out=1&min_accur=&min_intens=&conf_out=on&term_out=on&enrg_out=on&J_out=on&g_out=on`.
Each window starts where the resonance-line file's ends, so the two files of a gas do
not overlap. Not every line has a transition probability. Of the ns-np lines (3s-3p
of Ne, 4s-4p of Ar, 5s-5p of Kr, 6s-6p of Xe), NIST gives Aki for 30 of 30 (Ne), 29 of
29 (Ar), 29 of 30 (Kr) and 22 of 26 (Xe). The source record is `nist_asd_2026`
(TC-983, corrected by TC-985).

## The ionisation stages of helium, neon and argon

Queried 2026-12-19 (OEP 11, TC-1098), database version 5.12 (7 November 2024), as
NIST's version-history page named the current version that day. The files are kept as
returned.

**Ionisation energies of stages three to six.** `ionization_energies_stages.csv`: Ne III,
Ne IV, Ne V, Ne VI, Ar III, Ar IV, Ar V and Ar VI, with the ionization-energies form and
the options of `ionization_energies.csv` above (CSV, `format=2`, cells written as
`="..."`). This query's header names the ground-shells column `Ground Shells (a)` and
the output ends with a note on the `[Ne]` abbreviation. sha256
`a924b5dc771e52440a883be9d60de3a1a764cb590d84a359aa80c589a495d1e7`. The query was
`https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=Ne+III%3B+Ne+IV%3B+Ne+V%3B+Ne+VI%3B+Ar+III%3B+Ar+IV%3B+Ar+V%3B+Ar+VI&units=1&format=2&order=0&at_num_out=on&sp_name_out=on&ion_charge_out=on&el_name_out=on&seq_out=on&shells_out=on&level_out=on&ion_conf_out=on&e_out=0&unc_out=on&biblio=on`.

**Levels of the ions the stages leave.** With the levels form and the options of the
ions' levels above (tab-delimited, `format=3`), the spectrum substituted:

| File | Spectrum | Lines | sha256 |
|---|---|---|---|
| `He_II_levels.tsv` | He II | 150 | `c5d3b8a52a64cf6c25300eb099ada2ca94593ee2911809c820cd23d0e2ed5216` |
| `Ne_III_levels.tsv` | Ne III | 284 | `4e36fb4321904cded464a347bd50cbff9f4994db67fc026687abfc129b522f89` |
| `Ne_IV_levels.tsv` | Ne IV | 216 | `20e41d1e382b0b25a2b7226e934c486bd14180afe9b9cabae29fc6492e0795ba` |
| `Ne_V_levels.tsv` | Ne V | 162 | `30f3c47b59121021c523ea7a01979b733179192856b8be89394ed83bb66a0ca2` |
| `Ne_VI_levels.tsv` | Ne VI | 136 | `5f116e7562ff26064435ebd5f478b19289eaacd85f208f47faa0b6008fb58a5e` |
| `Ne_VII_levels.tsv` | Ne VII | 209 | `02692f44e183fbbf794ba57787869776c2e5789ec41e87470ecedc57144b0187` |
| `Ar_III_levels.tsv` | Ar III | 126 | `f171316586e33782a6b5144eac04e8e18cf079250d5136907af592d54812e815` |
| `Ar_IV_levels.tsv` | Ar IV | 59 | `06f7446cbb8e9a2cfdf9264cf78bb7cb34b6c093dfc870307902639802b6cd51` |
| `Ar_V_levels.tsv` | Ar V | 50 | `d01f55909a54e72d4dd87fed806893fdd563632375c38466cd139c2c7ac4ec2c` |
| `Ar_VI_levels.tsv` | Ar VI | 45 | `df50c32b7746a893266d473be7883aed68635363029cfe928169570afb318445` |
| `Ar_VII_levels.tsv` | Ar VII | 96 | `07ac11f46f6decda82b58cf0737da0f81b4121ef3e81b75dfca101c9ca193fc9` |

The query was
`https://physics.nist.gov/cgi-bin/ASD/energy1.pl?de=0&spectrum=Ar+III&units=0&format=3&output=0&page_size=15&multiplet_ordered=0&conf_out=on&term_out=on&level_out=on&unc_out=1&j_out=on&lande_out=on&perc_out=on&biblio=on&temp=&submit=Retrieve+Data`,
the spectrum substituted. The columns are those of the ions' files above; Ar V has no
Landé or leading-percentage column, and Ar III has both. The first row is the ground
level; the rows that share its configuration are the levels of the ground
configuration. NIST writes the configurations of Ne VII and Ar VII with an inner shell
(`1s2.2s2`, `2p6.3s2`).

**Lines from the ground level.** With the lines form and the options of the
near-infrared lines above (vacuum wavelengths throughout, `show_av=3`), a window of 1 to
10000 nm, and the lower level limited to the ground level (`max_low_enrg=0`, cm⁻¹):

| File | Spectrum | Lines | sha256 |
|---|---|---|---|
| `He_II_lines_ground.tsv` | He II | 11 | `28d58e9031e37a2016a835d53bada047f6d6dd538be4de3fd27cc93f9963a7ce` |
| `Ne_II_lines_ground.tsv` | Ne II | 97 | `4197fcf004c4b1c4a2a56a9a4171b14c6599f6c4ee6575634fb60c0983e05ebe` |
| `Ne_III_lines_ground.tsv` | Ne III | 40 | `d7cf49f57231793347404cd17a0f41d0ab13b102fc370337b3e71f20ce081434` |
| `Ne_IV_lines_ground.tsv` | Ne IV | 35 | `cf62a533c9b03ff17f044f95d39c61318bd4199dc9f455ff175fba5bf82e592a` |
| `Ne_V_lines_ground.tsv` | Ne V | 15 | `e5a97d1dbde7b708f19303822ebdc2180f766d8587d0984d601ecedd2c39062d` |
| `Ne_VI_lines_ground.tsv` | Ne VI | 21 | `2d7bbd79f4c4bd4bdc9ab402efc6955c9b197e71d3501751d11fa192c681bc8b` |
| `Ne_VII_lines_ground.tsv` | Ne VII | 16 | `a92fff2ba6526b0a202c7441aff300c3a4b83f8103456fa0ccfdecaef87e621a` |
| `Ar_II_lines_ground.tsv` | Ar II | 58 | `bdebebe3f88329a02c387ad1f7ec11a4c705972bdacba9a7c728c3faaaa0e30d` |
| `Ar_III_lines_ground.tsv` | Ar III | 37 | `54f55f2a7bbb0b61ae020416701d83df16ab2ab1db1f17401617974623cca11a` |
| `Ar_IV_lines_ground.tsv` | Ar IV | 25 | `f9497e04d1935f3740386ba572a2a011d0041394a26b93194a665e6405595f65` |
| `Ar_V_lines_ground.tsv` | Ar V | 12 | `9cd56814bb5abd340f7520d0635420169916e9ed48bb4e76be3eca328a9b75df` |
| `Ar_VI_lines_ground.tsv` | Ar VI | 11 | `0f9c3f8f37691a9db7aac5829b5c05383dcddde0b2aeb4f089221afa9fa86eae` |
| `Ar_VII_lines_ground.tsv` | Ar VII | 7 | `9cdae7129333e22b3d358b4e80784b169d61aab366eb19ddc1b313f3464efc88` |

The query was, the spectrum substituted:
`https://physics.nist.gov/cgi-bin/ASD/lines1.pl?spectra=Ar+III&limits_type=0&low_w=1&upp_w=10000&unit=1&submit=Retrieve+Data&de=0&format=3&line_out=0&en_unit=0&output=0&bibrefs=1&page_size=15&show_obs_wl=1&show_calc_wl=1&unc_out=1&order_out=0&max_low_enrg=0&show_av=3&max_upp_enrg=&tsb_value=0&min_str=&A_out=0&f_out=on&intens_out=on&max_str=&allowed_out=1&forbid_out=1&min_accur=&min_intens=&conf_out=on&term_out=on&enrg_out=on&J_out=on&g_out=on`.
Every line of these files starts at the ion's ground level. The `Type` column is empty
for an electric-dipole line and names the others (M1, E2, M2). Some upper levels carry
NIST's marks, `+x` or `+z` (known only relative to an unconnected system of levels)
and `?` (questionable). The source record `nist_asd_2026` holds the upper level of each
ion's lowest electric-dipole line, as the source record's notes define it.

## Terms

NIST Standard Reference Data. In the United States, works of the federal government
are not subject to copyright; under the Standard Reference Data Act, the Secretary of
Commerce secures copyright in the compilations elsewhere ("all rights reserved"), and
NIST asks for its recommended citation (above). The query output is redistributed
unchanged, with that citation, so that the values optmat derives from it can be traced
(`REUSE.toml`: `LicenseRef-optmat-third-party`).
