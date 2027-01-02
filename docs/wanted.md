# Papers and data we are looking for

The papers below would improve the weakest parts of the models. Each is cited by a paper
already curated. If you have access to one, or know of better data, please use the
[source form](https://github.com/LupoLab/optmat/issues/new?template=offer_a_source.yml).
Cite the paper there rather than attaching it. Many of the papers requested earlier are
now curated (TC-543 to TC-625); what they left open is below. An item leaves this page when
it is curated, with its register entry
([#31](https://github.com/LupoLab/optmat/issues/31)).

**Gases:**

- **Vacuum-ultraviolet refractometry of the noble gases** between their first
  resonance and 140 nm:
  - G. I. Chashchina, V. I. Gladushchak and E. Ya. Shreider, Opt. Spectrosc. 24, 542
    (1968), argon;
  - G. I. Chashchina and E. Ya. Shreider, Opt. Spectrosc. 27, 79 (1969), krypton and
    xenon;
  - R. Abjean, A. Mehu and A. Johannin-Gilles, C. R. Acad. Sci. B 271 (1970).
- **Helium's doubly excited resonances** (OEP 10, section 5; TC-1107, TC-1112): the
  primary measurements behind the curated compilation of their excess oscillator
  strengths, with the widths and profile indices of the resonances, for the series
  below the $N = 2$ threshold of He$^+$ (added to the model from the compilation) and
  for the series below $N = 3$ and the higher thresholds, which no curated record lists
  and whose gap therefore runs to double ionisation.
- **The inner-shell thresholds of argon, krypton and xenon** (TC-1113): argon's 2p and
  2s, krypton's 3p and 3s and xenon's 4p and 4s ionisation energies, with an
  uncertainty. Without them the gaps around argon's and krypton's edges are wide and
  xenon's 4p and 4s edges have none.
- **Neon's autoionising resonances up to the Ne$^{2+}$ threshold** (TC-1113):
  photoabsorption spectra above 53 eV, for where neon's
  averaged gap around 2s ends.
- **The resolution of Samson et al.'s helium cross section** (TC-1112): not stated in
  the paper; it would set a margin on helium's gaps.
- **NIST's definitions of the plus accuracy grades** (TC-1132): the limits of A+, B+,
  C+ and D+ as NIST defines them. Several of neon's lines carry B+, C+ or D+, now read
  at the next wider grade's limit; neon's EUV uncertainty is provisional until then.
- **The absolute accuracy of the normalisation of Chan et al.'s spectra** (TC-1134):
  Samson and Yin's cross sections at 21.218 and 16.848 eV, to which the argon, krypton
  and xenon lines and continua are normalised, with their stated uncertainty, and
  whether Chan et al.'s printed line uncertainties already contain it.
- **A measured mean of the autoionising region** of argon, krypton and xenon between
  the two limits of the ion (TC-1134): Chan et al. plot it without a table, and its
  fill is now a labelled choice from nothing to twice the first tabulated density.
- **Neon's continuum accuracy** (TC-1135): `chan_1992_neon` states none; 5 % is a
  labelled choice.
- **The electronic absorption onsets and two-photon states of the polyatomic gases**
  (TC-865): CO2's weak absorption below its first band near 147.5 nm, SF6's onset (only
  absorption evidence is curated: none detected at Ityaksov et al.'s sampled wavelengths
  down to 197.7 nm, TC-869), and the lowest two-photon states of CO2, CH4, SF6, N2O and
  O3. Without them these gases' support records give no E2 and no derived band edge
  (TC-870).
- **An accuracy margin below each resonance** (OEP 5, Q8): how far below $E_1$ or
  $E_2$ the fitted polynomial stays within its stated accuracy. It would be published as
  information on the support record, never as a rule, if optmat had evidence for one;
  it has none today.
- **Two-photon ionisation and absorption of the noble gases** (the curation of
  TC-872 to TC-942; {doc}`two_photon`). The papers requested in the first round are
  curated; what they left open is:
  - **krypton's two-photon ionisation cross section in a vector-drawn or tabulated
    form** ([OEP 6](oeps/archive/oep-0006-two-photon-ionisation.md), Q2): every curve so far is a scan (L'Huillier, Tang and
    Lambropoulos 1989; Fink and Johnson 1990; McGuire 1981). Leads they cite include:
    - A. L'Huillier, L. Jönsson and G. Wendin, Phys. Rev. A 33, 3938 (1986);
    - B. Ritchie, Phys. Rev. A 16, 2080 (1977);
    - K. C. Kulander, Phys. Rev. A 36, 2726 (1987);
  - **xenon between its two thresholds** (Q3): only a scanned MQDT curve
    (Gangopadhyay et al. 1986);
  - **any measured two-photon ionisation cross section of argon or neon;**
  - **measured bound two-photon strengths of He, Ne and Ar, and the higher members of
    every series** (OEP 8);
  - **material inputs for the continuum's time-resolved two-photon loss** (TC-903;
    OEP 8, Q6; TC-1057): identify them with a solprop SEP for the propagation response;
    use a coupled optmat OEP for new material quantities, models or interfaces.
    Tier-3 TDSE runs support the pair-frequency rule for the helium and argon continua
    (TC-1049), but no published small-split amplitude is curated. Explicit approximate
    responses are possible candidates; their transient behaviour is not thereby
    qualified;
  - **Dakka et al.'s photoionisation rate factor** (OEP 6, Q7; TC-892).
- **Converged ab initio dispersion, and the magnetic susceptibilities, of krypton and
  xenon.** These would give Kr and Xe the theory backbone that He, Ne and Ar have.
- **Ultraviolet refractometry of SF6** below 458 nm, where its fit has no refractive
  data but Shelton's harmonics: Wilmouth & Sayres's scattering at 264-363 nm lies about
  2 % above the model, and Ityaksov et al.'s at 198-270 nm about 5 % (TC-712, TC-150).
- **Neon's refractivity virial** (TC-744): Achtermann et al.'s 1993 optical B_R of neon
  and Huot and Bose's B_ε, both as cited by Garberoglio and Harvey (2020). The package
  uses Orcutt and Cole's static value, about three times theirs and the ab initio one.
  Both papers are curated (TC-771) and confirm the comparison. The choice of B_R is the
  author's (OEP 4, Q18).
- **The mixtures' cross second virials and densities near ambient**, for OEP 4's Phase
  2. The citations are as printed by Tkaczuk et al. (2020) and Gernert (2013):
  - J. Brewer and G. W. Vaughn, J. Chem. Phys. 50, 2960 (1969);
  - M. L. Martin et al., Aust. J. Chem. 35, 1525 (1982);
  - W. F. Vogl and K. R. Hall, Physica 59, 529 (1972);
  - N. K. Kalfoglou and J. G. Miller, J. Phys. Chem. 71, 1256 (1967);
  - Vatter et al., Ber. Bunsenges. Phys. Chem. 100, 73 (1996);
  - Blancett et al.'s (1970) He–Ar and Kestin et al.'s (1981) He–Ne and Ne–Ar mixture
    densities.

  All are curated (TC-780 to TC-784). Still wanted: a complete copy of Blancett et al.
  (the library's scan clips pp. 82-88), and density data of the Ne–Ar mixtures and of
  air's pairs (N2–O2, Ar–N2, Ar–O2) near ambient, whose absence leaves those defaults
  provisional (TC-779).
- **Infrared refractivity of the molecular gases**, OEP 3's validators (TC-756). The
  five candidates of OEP 3's literature search are curated (TC-802 to TC-806):
  Rollefson and Havens's CH4 (1.7-15 um), Matsumoto's CO2 at 10.6 um and Tsankova et
  al.'s static CO are validators of the fits; Legay (1955) measured HCl alone;
  Mitrofanov et al.'s group delay of air at 3.7-4.15 um is recorded without a dataset,
  for want of a quantity for a group delay whose zero is not stated and of air as a
  registered material. Still wanted: Statescu, Phil. Mag. 30, 737 (1915), CO2's
  infrared index by the prism method. No measurement of CO or N2O between 2 and 12 um
  was found.
- **Hohm's measured polarizabilities against temperature:** U. Hohm, Dissertation, TU
  Braunschweig (1989), the α(ω, T) of Ar, H2, O2 and CH4 that Hohm & Kerl fit but do
  not tabulate; and which of Hohm's two 1994 xenon measurements, 0.31 % apart, is
  right (TC-606).
- **The molecules' polarizability away from their reference temperature:** an opt-in
  correction, linear in T - T_ref where a coefficient is measured (N2, O2, CO2; TC-730),
  with its wavelength dependence checked, and a model for H2's rotational average far
  from room temperature. OEP 1 exposes the reference temperature and the coefficients
  only (its §7.13).
- **Molecular photoabsorption:** the JILA Data Center Report No. 32 tabulations.
  Olney et al.'s S(−2) of N2O is 4.7 % above the one recomputed from Chan et al.'s
  published spectrum (TC-606).
- **Third-order response:**
  - the calibration of the Maryland group's absolute n2: the supplemental material of
    J. K. Wahlstrand, Y.-H. Cheng and H. M. Milchberg, Phys. Rev. Lett. 109, 113904
    (2012);
  - any measured hyperpolarizability of N2O.
- **Ionisation:**
  - static polarizabilities of Kr+, Xe+ and the molecular cations;
  - tunnelling structure coefficients (MO-ADK or weak-field asymptotic) for CH4, SF6
    and N2O: L. B. Madsen et al., Phys. Rev. A 85, 053404 (2012) and 87, 013406 (2013);
  - D. W. Turner, A. D. Baker, C. Baker and C. R. Brundle, Molecular Photoelectron
    Spectroscopy (Wiley, 1970): the original of the N2O and CO2 vertical energies;
  - a modern threshold of SF6 (Frost et al.'s 1967 value is of unstated kind);
  - the source of solprop's PPT Stark shift and dipole correction, which are not in
    Ilkov et al. 1992 (perhaps L. Bergé et al., Rep. Prog. Phys. 70, 1633 (2007));
  - the PPT originals: A. M. Perelomov, V. S. Popov and M. V. Terent'ev, Sov. Phys.
    JETP 23, 924 (1966); A. M. Perelomov and V. S. Popov, Sov. Phys. JETP 25, 336
    (1967), which would settle the factor of 2 in Ilkov et al.'s Eq. (8);
  - R. H. Garvey, C. H. Jackman and A. E. S. Green, Phys. Rev. A 12, 1144 (1975): the
    model potentials behind Batishchev et al.'s and Trinh et al.'s rates.
- **The ions of helium, neon and argon** ({doc}`ions`; the requests of
  [OEP 11](oeps/oep-0011-rare-gas-ions.md), §5.3, by the works that cite them). Their
  stages, levels and first lines are curated from NIST (TC-1098); still wanted:
  - **many-electron ionisation yields or rates of Ar⁺ and Ne⁺ by sublevel** in the
    tunnelling regime, including the deposited data of Hassouneh et al., Phys. Rev. A
    98, 043419 (2018) (their reference 50), and the earlier calculation for Ne⁺ they
    cite (their reference 13): the ratio of the rates of the two orientations of the
    hole would calibrate optmat's (OEP 11, V10; TC-1141), and a density-matrix
    calculation of argon's hole, as Rohringer and Santra made for neon, would give the
    coherence $g$ and whether the field stops the hole's motion (Q14; TC-1142);
  - **one-electron calculations:** static rates of Ne⁺ and Ar⁺ in their curated
    potentials (an independent test of Ar⁺'s static correction, and the only test of
    Ne⁺'s, OEP 11, V18; TC-1141), time-dependent rates of Ar⁺ at 270 to 1030 nm (V14)
    and of hydrogen at 1.1 to 4.1 µm, which are He⁺ at 280 nm to 1 µm by scaling, where
    its rate has no test (OEP 11, V3; TC-1103); and Tong and Lin's own static rates of
    Ne⁺ and Ar⁺ (J. Phys. B 38, 2593 (2005), Fig. 2) in a tabulated or vector-drawn form,
    to see whether they agree with Zhang et al.'s (Q16; TC-1140);
  - **the measured photoionisation of Ne⁺** of Covington et al. (Kjeldsen's review,
    J. Phys. B 39, R325 (2006), its reference 27), and of Ne³⁺ and Ne⁴⁺; **the
    photoionisation experiment on Ar⁺** that Brown and van der Hart cite (Phys. Rev. A
    86, 063416 (2012), their reference 17);
  - **for the harmonic band** (OEP 11, phase 7, whose first part, He⁺, is done as
    `euv/He+`; TC-1163): the deposited photoionisation cross-sections of Ar⁺ in the
    four R-matrix models of Hassouneh et al., Phys. Rev. A 98, 043419 (2018) (their
    reference 50), and the measured ones of Ne⁺ by Covington et al. above, which give
    the absorption of Ar⁺ and Ne⁺; the completion of Ar⁺ waits for them (Q18);
  - **photoionisation cross-sections of Ne²⁺ to Ne⁶⁺ and Ar²⁺ to Ar⁶⁺** in their
    ground states from a named calculation, and the oscillator strengths of the lines
    of Ne⁺ and Ar⁺ between the first line and the threshold;
  - **static polarizabilities of Ar⁴⁺, Ar⁵⁺, Ar⁶⁺, Ne⁴⁺ and Ne⁵⁺** (the models of
    Ar⁵⁺ and Ar⁶⁺ rest on one value at 270 nm, and that of Ar⁴⁺ on a bracket between
    its neighbours, all untested; TC-1155, TC-1156), dynamic
    polarizabilities of Ar⁺ and Ar²⁺ below about 215 nm, and the tensor
    polarizabilities of Ne⁺ and Ar⁺;
  - **a second correlated calculation of the static polarizabilities of Ne³⁺ and
    Ne⁶⁺**: Wang et al. (2021) quote none for Ne³⁺ and only Hartree-Fock values for
    Ne⁶⁺, which set its 17 % uncertainty (TC-1146); and a correlated dynamic
    polarizability of Ar³⁺ at 270 nm, where Popmintchev et al.'s value lies below the
    band of two sum rules (TC-1148);
  - M. P. F. Bristow and I. I. Glass, Phys. Fluids 15, 2066 (1972), the measured
    polarizability of Ar⁺ that Wang et al. (2021) reproduce, for its method and its
    uncertainty, and Thakkar and Das's calculation (2001), whose identity
    the group library has not confirmed; the supplement of Tarazkar et al., Phys.
    Rev. A 94, 012514 (2016), for the shortest wavelength $\lambda_\text{min}$ of
    each ion's band in their Table II, which is not printed and leaves the bands of
    the ions' cubic response without a support (OEP 11, Q10; TC-1147);
  - a textbook or original source for hydrogen's oscillator strengths, $f_n$ of its
    lines and the continuum's density $df/dE$ (OEP 11, §4.2, eq. (4)): optmat derives
    them and checks them by quadrature and by the sum rules (TC-1104), but cites no
    source for them;
  - **any calculation or measurement of the rate of Ne²⁺ to Ne⁵⁺ or Ar²⁺ to Ar⁵⁺**,
    whose models are untested (OEP 11, §4.5, Q13; TC-1158): a many-electron or
    one-electron rate of one of them would test the parentage, the structure coefficient
    (Mironov et al.'s Hartree-Fock value for argon, TC-1197; Hartree's formula for neon)
    and Tong and Lin's $\alpha = 9$ together; **a Hartree-Fock or other calculated
    structure coefficient of the 2p orbital of Ne²⁺ to Ne⁵⁺**, for which Hartree's
    formula is probably low as it is for argon's ions; and **measured yields of neon's higher
    charge states**, resolved across a focus or at a known intensity, for neon's part of
    V9 (only argon's, `schultze_2011`, is curated; TC-1162). Augst et al.'s
    appearance intensities at 1053 nm (`augst_1989`, `augst_1991`) are printed only as
    figures; a tabulated form would add a second wavelength.
- **Photorecombination amplitudes** (OEP 12, after its phase 3):
  - helium's two-electron $^1P$ phase from threshold to $k = 0.2$ and from $k = 1.4$ to
    the $2s2p$ resonance, tabulated: McGreevy and Stewart's (1977), which gives helium
    its recommended table, has rows at $k = 0.2$ to 1.6 only, the last on the
    resonance's wing, so the table covers 25.13 to 51.25 eV;
  - a one-electron potential for neon whose $s$- and $d$-wave threshold phases pass the
    gate (Tong and Lin's fails both), and one for argon's $s$ wave other than Muller's;
  - a measured phase or delay of argon's $3p$ photoemission or photorecombination
    from threshold to 26 eV (an attosecond interferometric or streaking measurement
    resolved in photon energy, with its reference stated), or a calculation that
    couples the channels and reproduces the measured $\beta$ there: argon has no
    recommended complex amplitude (OEP 12, Q13) because the one-electron calculation's
    $\beta$ and modulus on the axis disagree with the measured ones, so only its
    measured modulus is served (`modulus("Ar")`);
  - argon's $3p$ asymmetry parameter as a table above 24.80 eV, through 26 to 85 eV:
    Holland et al.'s Table 1 (1982) gives argon's measured modulus its $\beta$ by level
    from 16.53 to 24.80 eV, and from there to 26 eV, and to locate the measured minimum
    on the axis (40 to 80 eV), it is taken from the scan of Houlgate et al.'s Fig. 1
    (1976), by the maintainer's approval (kept, OEP 12, Q36); a tabulated set there
    would replace the raster reading. A measured branching ratio of the $^2P_{3/2}$ and $^2P_{1/2}$
    levels from threshold to 26 eV, tabulated, would replace the statistical weights
    with which Holland et al.'s two levels are combined, and the bound on the weights
    in $\beta$'s uncertainty (at most 0.06). Watson and Stewart's absolute points to
    20 eV above threshold (W. S. Watson and D. T. Stewart, J. Phys. B 7, L466 (1974),
    which Houlgate et al. and Holland et al. cite), not in the group library, would be
    a measurement of argon's $\beta$ near threshold independent of Holland et al.'s
    normalisation, if they are printed as a table;
  - argon's $3p$ main-line partial cross-section above its $3s$ threshold, through the
    Cooper minimum (30 to 60 eV), tabulated; or its satellites (Krause et al., J.
    Electron Spectrosc. Relat. Phenom. 58, 79 (1992), which Möbus et al. cite) and
    double ionisation from 43.39 eV (the sum of `nist_asd_2026`'s first two ionisation
    energies), beside the curated $3s$ cross-section
    (`mobus_1993`): either would take argon's measured modulus beyond 26 eV to the
    minimum;
  - for neon's $2p$ shell (TC-1179, TC-1192 to TC-1196): $\beta$ as a table. Neon's
    measured modulus (`modulus("Ne")`) takes its $\beta$ from the scan of Codling et
    al.'s Fig. 1 (1976, `codling_1976`), by the maintainer's approval, at 13 points from
    22.41 to 102.90 eV, the first 0.84 eV above threshold and with gaps of up to 18 eV
    between points, and from Dehmer et al.'s two printed points outside its gap (1975,
    `dehmer_1975`, the only printed measured values below 100 eV in hand), which take
    precedence; a tabulated measurement would replace the raster reading, above all
    below 26 eV, where the modulus uncertainty reaches 20 %, and near 40 eV, where the
    figure and Dehmer et al. differ by 1.1 standard uncertainties. Spectra of neon's
    $2p$ channel from 53 eV to the Ne$^{2+}$ threshold would say whether the table's gap
    (42 to 54 eV) should reach further. Also wanted: the provenance of Wuilleumier and Krause's (1979)
    compiled $\beta$, which they take "from refs 2,5,8,15" without saying how the four
    were combined or what their reference 15 (Amusia et al., Phys. Lett. 40A, 15
    (1972), not in hand) is; and Wuilleumier and Krause's own measurement (Phys. Rev.
    A 10, 242 (1974), in the group's library) as data, whose point at 108.9 eV
    Codling et al. plot. A potential whose phase passes the gate is wanted all the
    same (above): neon has a modulus table and no phase;
  - for krypton's $4p$ and xenon's $5p$ shells: a measured partial cross-section of the
    valence subshell from threshold, tabulated, below their first autoionising
    resonances, beside the curated $\beta$ of each level of the ion (`holland_1982`,
    to 24.80 eV): with it each would get a modulus table;
  - the intended value of Bizau and Wuilleumier's (1995) helium cross-section at 26 eV,
    printed 7.80 Mb in their Tables 1 and 5 against 6.79 Mb in Samson et al.; their
    Fig. 11 plots it near 6.8 Mb, but no table prints it (TC-1169).
- **Raman:**
  - **for Q-branch line mixing:** relaxation-matrix (exponential-gap or
    energy-corrected sudden) parameters of N2, O2 and CO2 fitted to Q-branch spectra up
    to tens of atmospheres, and tabulated Q-branch widths or time-domain dephasing
    measured above 10 atm, where the branch has collapsed;
  - the vibrational O and S branches (their anisotropic elements beyond H2's and D2's),
    and the line shapes below the Dicke cutoff (TC-686, TC-688);
  - the rotational constants of N2O (a primary source; the Weber volume has none);
  - the Q-branch widths of CO2 and N2O, and N2O's depolarisation ratios;
  - Komasa et al.'s 2011 Supporting Information (the per-level uncertainties), and a
    vocabulary quantity for rovibrational level energies to hold their tables;
  - whether Murray & Javan's (1972) D2 widths are half or full widths (TC-586).
- **Ozone:** an independent zero-point vibrational correction to its polarizability, and
  the supplementary material of Christodouleas et al. (2010). The higher dispersion
  orders of its measured-absorption term (the GVD and beyond), which are repeated
  gradients of the grid rather than derivatives of the evaluated spline (TC-732).

**Solids** (the fused-silica models and the data curated for the next ones; TC-399,
TC-393, TC-325 onwards):

- **solprop's solids** (TC-546, TC-619, TC-648):
  - **silver and gold beyond 12.4 µm:** measured far-infrared data, such as M. A.
    Ordal et al., Appl. Opt. 26, 744 (1987) (gold); only Drude curves are curated;
  - **the vacuum ultraviolet of silver and gold** (40-200 nm), where the curated sources
    spread by 20-50 % in k (TC-646): a modern measurement of both n and k;
  - **MgF2's temperature dependence:** A. Feldman et al., NBS Tech. Note 993 (1979);
  - **MgF2's extraordinary index below 203 nm** (TC-1244): a direct measurement, and one of
    n_o to better than 1e-3, which could extend Dodge's formula;
- **YAG's linear index** (TC-1211, TC-1212):
  - W. L. Bond's 1965 measurement of several crystals' indices, 0.003 above the curated
    one and above two later ones;
  - a refractometric measurement that spans 1.6-2.3 µm, where neither the curated one nor
    Sato & Taira's has points;
  - in hand, not yet curated for YAG: Y. Sato and T. Taira, Optical Materials Express 4, 876 (2014),
    doi:10.1364/ome.4.000876 (the index at 0.42-1.6 µm, and dn/dT at 0.9, 1.1 and 1.3 µm,
    measured on 1 at.% Nd:YAG); J. Hrabovský et al., Optical Materials Express 11, 1218 (2021),
    doi:10.1364/ome.417670 (0.193-1.7 µm, by ellipsometry).
- **YVO4's linear index** (TC-1230, TC-1234): a tabulated minimum-deviation measurement of
  both rays of an undoped crystal over 0.4-5 µm. The one curated source beyond 1.6 µm is of
  a doped crystal, prints only its fit, and differs from others by up to 1.4e-3. A direct
  birefringence measurement at 2-5 µm with a sure fringe order would test it (TC-1235).
- **Calcite's linear index** (TC-1236, TC-1238, TC-1241):
  - E. Carvallo, C. R. Acad. Sci. Paris 126, 950 (1898): both rays at 0.6-2.3 µm, the
    infrared data behind the recommended formulas; only a reprint is in hand;
  - any prism measurement beyond 2.3 µm.
- **Quartz's infrared indices** ([OEP 14](oeps/archive/oep-0014-birefringence.md), Q2): E. Carvallo,
  C. R. Acad. Sci. Paris 126, 728 (1898), both rays to 2.17 µm. It would help to settle the
  birefringence beyond 2 µm.
- **α-BBO's linear index** (TC-1246): any prism measurement of an undoped crystal that states
  its temperature, medium and accuracy. A candidate: Zhou et al., J. Synth. Cryst. 29,
  supplement (2000), on the crystal's growth and ultraviolet birefringence (in Chinese; known
  from a citation and database entries only, not read).
- **Silica's linear index:**
  - Popova et al. (1972), the IR data behind Kitamura's model;
  - the numbers behind Tan, Lemon & French's 2003 VUV constants (figures only);
  - J. H. Wray and J. T. Neu, J. Opt. Soc. Am. 59, 774 (1969): silica to 1100 K.
- **Franta's model:** the supplement of the 2025 Ta2O5 paper.
- **Films and filters** (OEP 10, TC-1117, TC-1120, TC-1121, TC-1175):
  - a measurement of amorphous alumina's n and k in the extreme ultraviolet with a
    stated uncertainty and the film's density, best of the oxide grown on aluminium in
    air: the second film held (Sinha et al. 2016, sputtered, 2.93 g/cm³, 62-207 eV)
    states no uncertainty and differs from the first by tens of per cent (TC-1175);
  - the density of the oxide grown on aluminium in air, and measurements of its
    thickness on free-standing filters (the primary work behind Harth et al.'s 2 to 8
    nm is not in hand);
  - measured transmittances of aluminium foils of stated thickness, with their oxide,
    to test the stack against.
- **Filter materials** (OEP 10, phase 4; TC-1151 to TC-1153): their scattering-factor
  models are qualified nowhere until measured optical constants test them ({doc}`films`):
  - n and k of zirconium, titanium and beryllium films in the extreme ultraviolet and
    soft x-rays, with a stated uncertainty and the film's density (the measurements of
    zirconium, Johnson et al. 2004, 11-16 nm, of titanium, Uspenskii et al. 2004, and
    of silicon, Soufli & Gullikson 1997, in hand print no table of their constants;
    TC-1175);
  - n and k of tin and indium below about 30 eV, their pass bands, where no
    scattering-factor index can be used (tabulated values, not only figures);
  - n and k of silicon through and above its L edge, tabulated;
  - n and k of silicon nitride films of stated composition and density over the
    extreme ultraviolet (not at one wavelength), of amorphous carbon, and of parylene,
    with its composition and density;
  - the bulk or film densities of zirconium, tin, indium, titanium and silicon nitride
    from a citable source (none is curated, so their layers take the caller's);
  - per-energy uncertainties of a polyimide measurement, or a second one, to test
    Wolf et al.'s table.
- **Raman gain:** a second absolute measurement of fused silica's Raman gain, bulk or
  in a pure-silica-core fibre (TC-696 rests on Stolen & Ippen's one), and its polarised
  and depolarised spectra, to test Lin & Agrawal's isotropic and anisotropic parts.
- **n2:** D. Milam, M. J. Weber and A. J. Glass, Appl. Phys. Lett. 31, 822 (1977), the
  fluoride crystals' n2; the other originals behind Weber, Milam & Smith's 1978 tables.
- **Damage and ionisation:** B. C. Stuart et al., J. Opt. Soc. Am. B 13, 459 (1996);
  L. Sudrie et al., Phys. Rev. Lett. 89, 186601 (2002); Keldysh, Sov. Phys. JETP 20,
  1307 (1965). As numbers rather than figures: the collision time of silica against pump
  wavelength (`nagar_2021`, Fig. 2e; TC-1215), the scattering rate of sapphire against
  temperature (`shan_2003`, Fig. 3; TC-1216) and the excited densities against intensity
  in SiO2, Al2O3 and MgO (`quere_2001`, Fig. 2; TC-1218). In hand and not yet curated:
  P. Martin et al., Phys. Rev. B 55, 5799 (1997), the 150 fs trapping time of quartz
  (TC-1217).
  - G. Duchateau et al., Phys. Rev. B 83, 075114 (2011): the constants of KDP's
    ionisation through defect states (TC-1225).
- **YAG's band gap and absorption** (TC-1226 to TC-1229):
  - a primary measurement of the interband gap; the exciton and the absorption tail are
    curated (`tomiki_1989`, `tomiki_1993`);
  - M. Kucera et al., Phys. Status Solidi B 157, 745 (1990), behind the estimate of 8 eV
    that `hrabovsky_2021` quotes (TC-1222);
  - as numbers rather than figures, the n and k that Tomiki et al. derived from their
    reflectivity (6.7-116 eV);
  - a multiphoton absorption coefficient at 800 nm with a measured focus and a stated
    uncertainty, and an independent collision time.
