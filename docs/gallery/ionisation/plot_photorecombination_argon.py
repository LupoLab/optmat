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
phase is :math:`\\pi/2` at every energy (convention C7). Argon has no recommended table
yet: no measured asymmetry parameter of its 3p shell is curated.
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
top.semilogy(photon, np.abs(plane), ":", color="0.4", label="plane wave, 1s")
bottom.plot(photon, np.angle(plane), ":", color="0.4", label="plane wave, 1s")
top.set_ylabel(r"$|D_\mathrm{rec}|$ (atomic units)")
bottom.set_ylabel(r"$\arg D_\mathrm{rec}$ (rad)")
bottom.set_xlabel("Photon energy (eV)")
top.legend(fontsize="small")
fig.tight_layout()
plt.show()
