# Roadmap

```{note}
Planned work is tracked in [GitHub issues](https://github.com/LupoLab/optmat/issues), which can be filtered by type, priority and
area. It is not listed here. This page holds only the status lists of accepted and draft
OEPs below.

The entries this page used to hold moved to issues on 2026-11-04, and the papers and data
we are looking for moved to {doc}`their own page <wanted>`. Where an older page, a source
record or an archived OEP says that something is "on the roadmap", look in those. The
[page as it stood before the move](https://github.com/LupoLab/optmat/blob/24672b1fcc5e7209406b4a37cd50437befa50445/docs/roadmap.md)
shows what it said.
```

optmat began with the gases used in gas-filled fibres and cells, and with the properties
a simulation of nonlinear propagation in them needs first: the refractive index across
the spectrum and the Kerr response. The aim is the same for every property and every
material that follows. Take the data from the primary literature with their provenance,
check them on record, fit physical models with honest uncertainties, and keep the
published alternatives available for comparison.

A major item starts as an {doc}`enhancement proposal <oeps/index>` (OEP). That means a new
medium, a new family of properties or models, a changed default or convention, or a
redesigned interface. Accepted proposals are listed first, then drafts.

## Accepted enhancement proposals

OEPs that have been accepted and are not yet final, each waiting to be picked up or
being implemented.

- [OEP 9 — Second-order crystals: frames, the d tensor and one identity per
  crystal](oeps/oep-0009-quadratic-crystals.md) (In progress). A crystal record
  that bundles the per-axis linear models with a signed frame (dielectric axes,
  point-group setting and crystallographic axes kept apart), a new `second_order`
  family that stores coefficients as their sources print them, a constant quadratic
  tensor in which a forbidden zero, a neglected and an unavailable coefficient are
  distinct, and the Kleinman tensor as a derived model with its departure reported.
  BBO first (done: Shoji et al.'s coefficients at 1.064 µm, `provisional` because the signs
  of two of them are not measured), LBO
  second (done: Zhang et al.'s and Lin et al.'s coefficients, and Kato's 1994 temperature
  relation, `provisional` because no independent measurement confirms its phase-matching
  temperatures). For solprop's SEP 8. Relates to [#28](https://github.com/LupoLab/optmat/issues/28).
  Tracked in [#51](https://github.com/LupoLab/optmat/issues/51).
- [OEP 10 — The complex index above the first resonance in the registry, and thin
  films](oeps/oep-0010-harmonic-band-index-and-thin-films.md) (In progress). Two things for
  a code that propagates high harmonics and for the design of harmonic sources,
  reviewed, accepted and phased independently:
  - the oscillator-strength models of He, Ne, Ar, Kr and Xe become registry entries
    `euv/<gas>`, with a record of the resonance lines, the thresholds and the
    intervals in which the entry is not a model of the absorption or holds only a
    mean, and an uncertainty of the complex polarizability returned with its
    components;
  - `optmat.solid` gains the optics of a stack of films with sharp interfaces (the
    transmission of a filter with its oxide, the reflectance of a mirror at grazing
    incidence) with its sensitivities and uncertainty, a `reflectance` quantity, and
    optical constants for the usual filter materials.

  The default models do not change. Three defects of the released index for helium and
  neon (two of them in [#62](https://github.com/LupoLab/optmat/issues/62)) are
  corrected with its first phase. The measured optical constants of most filter materials are still to be
  identified and requested, and interface roughness waits for its primary sources (its
  sections 4.6 and 5). Tracked in
  [#56](https://github.com/LupoLab/optmat/issues/56).
- [OEP 11 — Ions of helium, neon and argon: ionisation stages, rates and optical
  response](oeps/oep-0011-rare-gas-ions.md) (In progress). For helium, neon and argon it
  proposes:
  - the ionisation energies of the first six stages, with the terms of the ion each
    stage leaves;
  - a rate model for each stage: He⁺ from hydrogen's by scaling, Ne⁺ and Ar⁺ with Tong
    and Lin's constants, the higher stages from the tunnelling formula alone;
  - the ions' polarizability, cubic response and photoabsorption: He⁺ exactly; every
    ion with a published static polarizability through a band that two sum rules
    bound; the cubic response from one published calculation.

  Each quantity is graded exact, calibrated or uncalibrated, and carries a status and
  an uncertainty. The rate of the second stage depends on where the first stage left
  the hole of the ion, which moves under spin-orbit coupling, so the alignment of the
  ion is a declared input, a constant or a function of the time since the ion was
  made. It serves solprop's proposal for high-harmonic generation
  ([solprop #1032](https://github.com/LupoLab/solprop/issues/1032)), and its response in
  the harmonic band waits for OEP 10. Tracked in
  [#57](https://github.com/LupoLab/optmat/issues/57).
- [OEP 12 — Photorecombination amplitudes of the rare
  gases](oeps/oep-0012-recombination-amplitudes.md) (In progress). For the valence shell of
  He, Ne, Ar, Kr and Xe it proposes the radial dipole and the short-range phase shift
  of each partial wave against energy from a one-electron calculation, in one stated
  normalisation and phase convention, and the amplitude for an electron returning
  along the polarisation axis. The modulus of the recommended amplitude is the
  measured one, from partial cross-sections and asymmetry parameters with no
  inversion; its phase is that of the calculation in a stated potential, with its
  uncertainty stated separately. It serves the recombination correction of solprop's
  high-harmonic proposal
  ([solprop #1032](https://github.com/LupoLab/solprop/issues/1032)). Molecules, inner
  shells, ions other than hydrogen-like ones and the harmonic spectrum itself are out
  of scope. The measurements for helium, neon and argon are identified (its section 5)
  and are curated in its third phase; the potentials for Kr and Xe are not yet in hand.
  Tracked in [#58](https://github.com/LupoLab/optmat/issues/58).
- [OEP 14 — Measured birefringence, and crystal axes modelled as a
  pair](oeps/oep-0014-birefringence.md) (In progress). A curated quantity for the directly
  measured difference of two principal indices, with its sign and reference medium
  defined; a model that gives one axis as another's plus a fitted birefringence; and the
  phase and group birefringence of any curated crystal. The quantity and the last are
  done; the paired model comes next, then crystalline quartz.
  Optical rotation is left to a later proposal.
  Tracked in [#97](https://github.com/LupoLab/optmat/issues/97).

## Draft enhancement proposals

OEPs under discussion. Their scope may change, and implementation has not been accepted.
The {doc}`OEP index <oeps/index>` lists every proposal and its current status.

- [OEP 7 — Strong-field dissociation of small molecules: the products a pulse
  leaves](oeps/oep-0007-strong-field-dissociation.md) (Draft). It covers the products one molecule is left with at the end
  of an 800 nm pulse, from a few cycles to 30 fs:
  - ionisation into each state of the ion, then each state's fragmentation (the sudden
    limit first);
  - post-ionisation coupling;
  - dications;
  - neutral channels.

  The molecules are O2, N2, N2O, NO2, O3 and N2O5. It also gives a labelled
  recombination-limited bound on the atoms. The plasma kinetics after the pulse stays
  outside optmat. The data are curated (TC-954 to TC-981); what is missing is listed in
  its section 5. Tracked in [#35](https://github.com/LupoLab/optmat/issues/35).
- [OEP 8 — The bound two-photon resonances of the noble gases for
  propagation](oeps/oep-0008-bound-two-photon-response.md) (Draft; Reviewed).
  Q8–Q10 are resolved by the maintainer (TC-1055). Phase 1 supplies He, Xe and Ar
  coefficients and weak-field applications, plus the local He 1s2s nonlinear
  reference model with its light shifts. It includes the approved decay quantities,
  Drake's on-shell perturbative kernel and Bondy's helium decay rate, after extraction.
  Xe and Ar strong-field multilevel dynamics and general frequency-dependent or
  two-colour dynamics remain deferred. The empirical bandwidth estimate is not a
  universal error bound. The xenon dispersive validation failure and missing shifts,
  photoionisation and pressure data remain explicit; Ne and Kr remain refused until
  their strengths are resolved.

  The initial application is the disappearance of an Ar VUV RDW near the two-photon
  ionisation threshold under a self-compressing 6 fs, 800 nm pump, with He as a second
  target (TC-1056). Start the solprop investigation ([#10](https://github.com/LupoLab/optmat/issues/10)) with OEP 6's continuum coefficients:
  compare pump-ionisation baselines and evaluate perturbative VUV pair-spectral loss
  on the generated fields. OEP 8's lowest bound lines are at different wavelengths.
  This diagnostic need not wait for OEP 8, and it does not provide the continuum's
  missing time-dependent loss current or decide which mechanism dominates.
  optmat supplies material properties and basic data; solprop owns the resulting
  polarisation, electron accounting, plasma coupling and propagation energy balance
  (TC-1057). The internal atomic fixtures test material coefficients and conventions.
  Tracked in [#36](https://github.com/LupoLab/optmat/issues/36).
- [OEP 13 — Ionisation of transparent solids: rates, avalanche laws and parameter
  sets](oeps/oep-0013-solid-ionisation.md) (Draft). For solprop's SEP 5
  (LupoLab/solprop#116). It covers:
  - the multiphoton and Keldysh rates behind one interface, the latter bare or scaled to
    a measured rate, for linear and circular light;
  - three kinds of avalanche law: none; a simple one, as a corrected law or a fitted
    coefficient; and dynamical rate equations;
  - parameter sets for fused silica, sapphire and YAG, each number with its source.

  Carrier dynamics and the effect on the pulse stay with solprop. The default sets are
  open. Tracked in [#93](https://github.com/LupoLab/optmat/issues/93).
