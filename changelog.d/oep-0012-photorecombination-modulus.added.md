The measured photorecombination modulus alone (OEP 12, Q13; TC-1188 to TC-1190):
`optmat.gas.photorecombination.modulus(gas)` returns a `ModulusTable`, status
`provisional`, the modulus on the polarisation axis that measurement fixes, from a
measured partial cross-section and, for a p shell, a measured asymmetry parameter,
through the identity of OEP 12, section 4.5, with no calculated quantity in it and no
phase: `modulus`, `modulus_au`, `modulus_uncertainty`, `cross_section`,
`asymmetry_parameter`, `intervals`, `gaps`. Helium's runs from the threshold to 59.00 eV
and equals the modulus of its recommended table where both exist; argon's runs from
16.53 to 26.00 eV; neon's is a fragment of its own. Krypton and xenon are refused with
what each lacks. A code
that keeps its own complex amplitude can scale it by a real factor to the measured
modulus; the phase is then its own (see the [manual page](docs/photorecombination.md)).
No existing recommended value moved; helium's recommended table is unchanged.
