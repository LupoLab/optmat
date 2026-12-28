Neon's measured photorecombination modulus (OEP 12, Q13, Q39 and Q53; TC-1194 to
TC-1196): `optmat.gas.photorecombination.modulus("Ne")`, status `provisional`, from
22.41 to 102.90 eV with a gap from 42 to 54 eV over the 2s -> np and doubly excited
resonances, from Bizau and Wuilleumier's 2p partial cross-section and the measured
asymmetry parameter: Dehmer et al.'s printed points where they exist, Codling et al.'s
digitised figure elsewhere. Its uncertainty is 20 % at the first point, where the
authors report problems with slow electrons, and 2.3 to 6.5 % from 26.86 eV. The held-out
check of OEP 12's V10 is not met by its letter at 40.38 eV (1.17 combined uncertainties
against one), which the maintainer accepts; see the
[manual page](docs/photorecombination.md). Neon has no complex amplitude: `amplitudes("Ne")`
refuses with the decision and names `modulus("Ne")`. The configuration of the measured
tables gains interior gaps, a configured lower limit, printed points that take precedence
over a figure, and the decision value `"none"`. No recommended value moved; helium's and
argon's tables are unchanged.
