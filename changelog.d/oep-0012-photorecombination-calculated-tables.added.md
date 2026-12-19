Calculated photorecombination tables of He, Ne and Ar (OEP 12, phase 2; TC-1190 to
TC-1199): `optmat.gas.photorecombination.amplitudes(gas, source="calculated",
potential=...)` returns the one-electron table of helium, neon or argon in Tong and Lin's
potential (`"tong_2005"`) or of argon in Muller's (`"muller_1999"`), status
`comparison`, as a `CalculatedTable` that records the gate on each partial wave's
threshold phase (`ThresholdGate`). Argon needs the potential named. New source records
`muller_1999` and `higuet_2011`, and the ns thresholds and Rydberg levels of the gate in
`nist_asd_2026`. `amplitudes(gas)` still refuses every gas: helium's calculated phase
fails the gate, and the others have no measured asymmetry parameter. See the [manual
page](docs/photorecombination.md). No recommended value moved.
