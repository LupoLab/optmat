Helium's recommended photorecombination table (OEP 12, phase 3; TC-1230 to TC-1237):
`optmat.gas.photorecombination.amplitudes("He")` now returns a `MeasuredTable`, status
`provisional`, from 25.13 to 51.25 eV: the modulus on the axis from Samson et al.'s
measured cross-section, the phase from McGreevy and Stewart's two-electron phase shift
of the 1skp 1P channel, which passes the gate on the threshold phase, with
`modulus_uncertainty`, `phase_uncertainty` and `calculation`. It refuses below 25.13 eV
and above 51.25 eV with the reason, and holds no radial dipoles. Neon, argon, krypton
and xenon are still refused. New quantities `partial_photoionization_cross_section`,
`photoelectron_asymmetry_parameter` and, in a new family `continuum`,
`scattering_phase_shift`, with the abscissa `electron_wavenumber` (`bohr-1`); new source
records `mcgreevy_1977`, `bizau_1995` (helium's n = 1 and neon's 2p partial
cross-sections) and `samson_2002` (argon's total cross-section). See the [manual
page](docs/photorecombination.md). No existing recommended value moved; helium had none.
