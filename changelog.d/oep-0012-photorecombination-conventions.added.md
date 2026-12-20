Photorecombination amplitudes, conventions and hydrogen (OEP 12, phase 1; TC-1115):
`optmat.gas.photorecombination` fixes the normalisation, phase and time-dependence
conventions of the amplitude with which a returning electron recombines, and supplies
the analytic hydrogen-like table (`hydrogenic(charge)`, exact for H and He⁺), the
plane-wave amplitude in the same convention (`plane_wave`) and tables built from radial
dipoles and phase shifts (`PartialWaveTable`). `amplitudes(gas)` refuses every gas: none
has a table yet. See the [manual page](docs/photorecombination.md). No recommended value
moved.
