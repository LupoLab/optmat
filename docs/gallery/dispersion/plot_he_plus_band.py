# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""
He⁺ exact inside its band
=========================

The polarizability of He⁺ from hydrogen's oscillator distribution scaled to a charge
of two (``exact/He+``), from 2000 nm to 101 nm, the shortest wavelength of its
ionisation rate, against the band that two sum rules give for an ion known only by its
static polarizability, its first line (40.8 eV) and its one electron (OEP 11,
eq. (8)). The lower edge is a single resonance holding the whole electron; the upper,
a single resonance at the first line. The exact curve lies inside, a little above the
middle of the band (lower panel), which is what the band claims for the ions that have
no distribution of their own.
"""

# %%
import matplotlib.pyplot as plt
import numpy as np

from optmat.constants import AU_POLARIZABILITY
from optmat.gas.ions import polarizability_band
from optmat.gas.models.registry import model

helium_ion = model("exact/He+")
wavelength = np.geomspace(2000e-9, 101e-9, 300)
exact = helium_ion.polarizability(wavelength)
low, high = polarizability_band(
    wavelength, helium_ion.static, helium_ion.first_line, helium_ion.electrons
)
static = helium_ion.static
assert np.all((low <= exact) & (exact <= high))

fig, (top, bottom) = plt.subplots(
    2, 1, sharex=True, figsize=(8, 6), layout="constrained", height_ratios=(3, 1)
)
top.fill_between(
    wavelength * 1e9,
    low / AU_POLARIZABILITY,
    high / AU_POLARIZABILITY,
    color="#2a78d6",
    alpha=0.2,
    linewidth=0,
    label="band of two sum rules",
)
top.plot(
    wavelength * 1e9, exact / AU_POLARIZABILITY, color="#2a78d6", label="exact/He+"
)
top.axhline(
    static / AU_POLARIZABILITY, color="#9a9994", linewidth=0.8, label="static, 9/32"
)
top.set_ylabel("polarizability (a.u.)")
top.legend(frameon=False)
bottom.plot(wavelength * 1e9, (exact - low) / (high - low), color="#eb6834")
bottom.set_ylim(0, 1)
bottom.set_ylabel("place in the band")
bottom.set_xlabel("wavelength (nm)")
bottom.set_xscale("log")
for axis in (top, bottom):
    axis.grid(alpha=0.3)
print(f"static {static / AU_POLARIZABILITY:.6f} a.u. (9/32 = {9 / 32:.6f})")
plt.show()
