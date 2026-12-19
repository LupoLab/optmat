# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""
An aluminium filter: the stack against the exponential law
==========================================================

Top: the transmittance of a free-standing 200 nm aluminium foil (``table/Al``) from
10 to 100 eV, computed as a stack of films (``optmat.solid.films``, reflections and
interference included) and by the exponential law exp(-4 pi k d / lambda), with no
oxide (stated as zero) and with 2, 5 and 8 nm of amorphous alumina on each face
(``table/Al2O3_amorphous``; the range Harth et al. quote, TC-1121). The metal is 200 nm
in every case.

Bottom: the exponential law over the stack for the bare foil: 1.6 at 16 eV, 1.09 at
20 eV and 1.01 at 30 eV (OEP 10, section 2; TC-1119). Below about 30 eV the law
overestimates the transmission, because the foil reflects and its faces interfere.
"""

# %%
import matplotlib.pyplot as plt
import numpy as np

from optmat.constants import E_CHARGE, HBAR, C
from optmat.solid.films import Layer, Stack
from optmat.solid.models.registry import model

energy = np.linspace(10.0, 100.0, 1500)
wavelength = 2 * np.pi * HBAR * C / (energy * E_CHARGE)
aluminium = Layer("Al", 200e-9)
k = model("table/Al").refractive_index(wavelength).imag
law = np.exp(-4 * np.pi * k * 200e-9 / wavelength)

fig, (top, bottom) = plt.subplots(2, 1, figsize=(7, 8), sharex=True)
for oxide in (0.0, 2e-9, 5e-9, 8e-9):
    face = Layer("table/Al2O3_amorphous", oxide)
    stack = Stack([face, aluminium, face])
    transmittance = stack.amplitudes(wavelength).transmittance
    top.semilogy(energy, transmittance, label=f"stack, oxide {oxide * 1e9:.0f} nm")
    if oxide == 0.0:
        bare = transmittance
top.semilogy(energy, law, "k--", label="exponential law, no oxide")
top.set_ylim(1e-4, 1)
top.set_ylabel("transmittance")
top.set_title("200 nm free-standing aluminium, normal incidence")
top.legend()

bottom.plot(energy, law / bare)
bottom.axhline(1, color="0.6", lw=0.8)
bottom.set_xlabel("photon energy (eV)")
bottom.set_ylabel("exponential law / stack")
bottom.set_ylim(0.9, 2.0)
fig.tight_layout()
