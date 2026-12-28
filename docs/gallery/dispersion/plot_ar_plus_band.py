# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""
Ar⁺ in its band, beside the free electron
=========================================

The polarizability of Ar⁺ (``sum-rule-band/Ar+``) from 2000 nm to 150 nm; its range
runs on to the first line (3s3p⁶ ²S, 13.48 eV, 92.0 nm), where the band opens
without limit. Shown are the band that two sum rules give from
Wang et al.'s static value (6.834 a.u.), the first line and the ion's 17 electrons
(OEP 11, eq. (8)), its centre, and the model's uncertainty, which adds the static
value's 5.4 % to the band's half-width. The lower panel sets the ion's polarizability
beside that of the electron it freed, :math:`-e^2/m_e\\omega^2`: about 1 % of it in the
infrared, 2 % at 800 nm and a fifth at 270 nm (OEP 11, section 1). Popmintchev et
al.'s multiconfiguration value at 270 nm, one Cartesian component, lies inside the
band (V11).
"""

# %%
import math

import matplotlib.pyplot as plt
import numpy as np

from optmat.constants import AU_ANGULAR_FREQUENCY, AU_POLARIZABILITY, C
from optmat.datasets import sources
from optmat.gas.ion_optics import band_models

argon_ion = band_models()["sum-rule-band/Ar+"]
wavelength = np.geomspace(2000e-9, 150e-9, 300)
centre = argon_ion.polarizability(wavelength)
low, high = argon_ion.bounds(wavelength)
u = np.real(argon_ion.polarizability_uncertainty(wavelength))
omega = 2 * math.pi * C / wavelength / AU_ANGULAR_FREQUENCY
free = -1 / omega**2  # the free electron's polarizability, a.u.
popmintchev = sources()["popmintchev_2015"].dataset("alpha_zz_270nm_Ar+")
assert np.all((low <= centre) & (centre <= high))

fig, (top, bottom) = plt.subplots(
    2, 1, sharex=True, figsize=(8, 6), layout="constrained", height_ratios=(3, 2)
)
nm = wavelength * 1e9
top.fill_between(
    nm,
    (centre - u) / AU_POLARIZABILITY,
    (centre + u) / AU_POLARIZABILITY,
    color="#2a78d6",
    alpha=0.12,
    linewidth=0,
    label="uncertainty",
)
top.fill_between(
    nm,
    low / AU_POLARIZABILITY,
    high / AU_POLARIZABILITY,
    color="#2a78d6",
    alpha=0.3,
    linewidth=0,
    label="band of two sum rules",
)
top.plot(nm, centre / AU_POLARIZABILITY, color="#2a78d6", label="sum-rule-band/Ar+")
top.plot(
    270,
    float(popmintchev.scaled_values()[0]),
    "o",
    color="#eb6834",
    label="Popmintchev et al., 270 nm",
)
top.set_ylabel("polarizability (a.u.)")
top.legend(frameon=False, loc="upper right")
bottom.plot(nm, 100 * centre / AU_POLARIZABILITY / np.abs(free), color="#2a78d6")
bottom.set_ylabel("Ar⁺ / |free electron| (%)")
bottom.set_xlabel("wavelength (nm)")
bottom.set_xscale("log")
bottom.set_yscale("log")
for axis in (top, bottom):
    axis.grid(alpha=0.3)
for nm_driver in (1030, 800, 270):
    index = int(np.argmin(np.abs(nm - nm_driver)))
    print(
        f"{nm_driver} nm: Ar+ {centre[index] / AU_POLARIZABILITY:.3f} a.u., "
        f"{100 * centre[index] / AU_POLARIZABILITY / abs(free[index]):.1f} % of the "
        "free electron's"
    )
plt.show()
