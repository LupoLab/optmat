# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""
Argon's photorecombination amplitude through the Cooper minimum
================================================================

The modulus and the phase of the amplitude with which an electron returning along the
polarisation axis recombines into argon's 3p orbital (``optmat.gas.photorecombination``,
OEP 12), in the two one-electron tables kept for comparison: Tong and Lin's potential
(``tong_2005``) and Muller's (``muller_1999``). The minimum on the axis is the
potential's: 42.3 eV in Tong and Lin's, 51.6 eV in Muller's, where the
:math:`d`-wave radial dipole has passed through zero and the :math:`s` wave dominates.
The phase swings by about 2 rad across it. The plane-wave amplitude of a hydrogen-like
1s orbital with argon's threshold (dotted) has neither the minimum nor the swing: its
phase is :math:`\\pi/2` at every energy (convention C7).

Argon's measured modulus (solid, with its stated uncertainty shaded) runs from 16.53
to 26.00 eV (``modulus("Ar")``): from Samson and Stolte's cross-section and Holland et
al.'s asymmetry parameter of the two levels of the ion (continued from 24.80 eV by that
digitised from Houlgate et al.), with no calculated quantity in it. It is what is
recommended for argon: argon has no recommended complex amplitude (OEP 12, Q13). The
measured modulus lies below both calculations near threshold (half of them at 16.8 eV)
and above them from 21 to 21.6 eV (1.6 and 2.0 times them at 26 eV): the one-electron
tables omit the coupling between channels there. In the lower panel, the phase of the
table kept for comparison (``amplitudes("Ar", source="calculated_phase")``), Muller's at
the same electron energy, is drawn with its stated uncertainty, about a radian or more,
dominated by the disagreement of the calculation's own asymmetry parameter with the
measured one (OEP 12, section 4.10): the phase is nearly uninformative there, and it is
not recommended.
"""

# %%
import matplotlib.pyplot as plt
import numpy as np

from optmat.constants import BOHR_RADIUS, E_CHARGE, HBAR
from optmat.gas import photorecombination as pr

photon = np.linspace(16.0, 100.0, 1200)  # eV
omega = photon * E_CHARGE / HBAR  # rad/s
fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(6.4, 6.0))
for potential, style in (("tong_2005", "-"), ("muller_1999", "--")):
    table = pr.amplitudes("Ar", source="calculated", potential=potential)
    d = table.amplitude(omega) / BOHR_RADIUS**2.5  # atomic units
    top.semilogy(photon, np.abs(d), style, label=f"{potential} (calculated)")
    bottom.plot(photon, table.phase(omega), style, label=potential)
argon = pr.amplitudes("Ar", source="calculated", potential="muller_1999")
plane = pr.plane_wave(omega, argon.threshold) / BOHR_RADIUS**2.5
measured = pr.modulus("Ar")
inside = np.linspace(16.53, 26.0, 200)  # eV, the measured modulus's range
w = inside * E_CHARGE / HBAR
modulus = measured.modulus(w) / BOHR_RADIUS**2.5
spread = measured.modulus_uncertainty(w)
top.semilogy(inside, modulus, "-", color="k", label="measured modulus")
top.fill_between(
    inside, modulus * (1 - spread), modulus * (1 + spread), color="k", alpha=0.2
)
comparison = pr.amplitudes("Ar", source="calculated_phase")  # not recommended
phase = comparison.phase(w)
radians = comparison.phase_uncertainty(w)
bottom.plot(inside, phase, "-", color="k", label="muller_1999 with its uncertainty")
bottom.fill_between(inside, phase - radians, phase + radians, color="k", alpha=0.2)
top.semilogy(photon, np.abs(plane), ":", color="0.4", label="plane wave, 1s")
bottom.plot(photon, np.angle(plane), ":", color="0.4", label="plane wave, 1s")
top.set_ylabel(r"$|D_\mathrm{rec}|$ (atomic units)")
bottom.set_ylabel(r"$\arg D_\mathrm{rec}$ (rad)")
bottom.set_xlabel("Photon energy (eV)")
top.legend(fontsize="small")
fig.tight_layout()
plt.show()
