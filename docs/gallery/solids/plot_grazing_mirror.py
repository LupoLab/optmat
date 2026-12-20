# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""
A beryllium mirror at grazing incidence: the stack against Henke et al.'s table
================================================================================

The reflectance of an ideally smooth beryllium mirror for unpolarized light at the
grazing angles 10, 30 and 80 mrad, from 72 eV to 10 keV. Lines: a stack with a
beryllium substrate (``optmat.solid.films``, the exact form), its index from the
scattering-factor model ``henke/Be`` at the density Henke et al.'s mirror table
assumes, 1.85 g/cm3 (TC-1151). That model is **untested**: no measured optical
constants of beryllium are curated to qualify it anywhere (OEP 10, Q11), so the
figure is a comparison of two calculations, not of a calculation with a measurement.

Markers: Henke, Gullikson and Davis's printed Table III for the same mirror
(``henke_1993/reflectance_Be``, TC-1210), calculated in 1993 from their scattering
factors with small-angle equations. The two agree to 0.5 % from 200 eV up, at every
printed angle. Below, around beryllium's K edge (111.5 eV), they differ by up to 5 % at
these angles and 28 % at 400 mrad: the factors were revised after 1993, and with the
factors the paper prints the table is reproduced (TC-1210). Neither is a measured reflectance; a real mirror is also rough
and oxidised, which neither includes.
"""

# %%
import matplotlib.pyplot as plt
import numpy as np

from optmat.constants import E_CHARGE, HBAR, C
from optmat.datasets import datasets
from optmat.solid.films import Stack

(table,) = datasets("Be", quantity="reflectance")  # henke_1993/reflectance_Be
mirror = Stack([], substrate="henke/Be")  # the model's curated density, 1850 kg/m^3

energy = np.geomspace(72.0, 10000.0, 800)
wavelength = 2 * np.pi * HBAR * C / (energy * E_CHARGE)
printed_energy = table.abscissa_values()
angles = table.columns["angle"]
printed = table.scaled_values()

fig, ax = plt.subplots(figsize=(7, 5))
for colour, mrad in zip(
    ("#2a78d6", "#eb6834", "#1baf7a"), ("10", "30", "80"), strict=True
):
    # warn=False: henke/Be is untested, so every evaluation would warn (OEP 10, Q11);
    # the figure says so instead.
    reflectance = mirror.unpolarized(
        wavelength, grazing_angle=float(mrad) * 1e-3, warn=False
    ).reflectance
    ax.loglog(
        energy,
        reflectance,
        color=colour,
        label=f"stack, henke/Be (untested), {mrad} mrad",
    )
    at = np.array([angle == mrad for angle in angles])
    ax.loglog(
        printed_energy[at],
        printed[at],
        "o",
        color=colour,
        markerfacecolor="none",
        label=f"Henke et al. 1993, Table III, {mrad} mrad",
    )
ax.set_xlabel("photon energy (eV)")
ax.set_ylabel("reflectance, unpolarized")
ax.set_ylim(1e-6, 1.2)
ax.set_title("Beryllium mirror, 1.85 g/cm³: two calculations, no measurement")
ax.legend(fontsize="small")
fig.tight_layout()
