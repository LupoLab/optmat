Argon's recommended photorecombination table (OEP 12, phase 3, part 2; TC-1174 to
TC-1178): `optmat.gas.photorecombination.amplitudes("Ar")` now returns a
`MeasuredTable`, status `provisional`, from 16.70 to 26.00 eV: the modulus on the axis
from Samson and Stolte's total cross-section and the 3p asymmetry parameter digitised
from Houlgate et al.'s Fig. 1 (used by the maintainer's recorded approval, after a
cross-check against Dehmer et al.'s tabulated points), the phase from the one-electron
table in Muller's potential at the same electron energy. The calculation's own
asymmetry parameter disagrees with the measured one, so the phase uncertainty is about
a radian or more across the range: the phase is nearly uninformative there, and the
table's value is its measured modulus. A figure read from an image enters only with
its recorded approval and after the builder's cross-check against tabulated values,
and the approval is part of the table's identity. New
source records `dehmer_1975` (valence beta of He, Ne, Ar, Kr, Xe), `houlgate_1976`
(argon's 3p beta) and `mobus_1993` (argon's 3s cross-section and beta). Neon's refusal
now names its failed gate. No existing recommended value moved; argon had none.
