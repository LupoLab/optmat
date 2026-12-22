# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

r"""
Ionisation: the six stages of argon
===================================

The ladder of argon's stages at 800 nm
(:func:`optmat.gas.ionisation_rates.ionisation_ladder` with ``stages=6`` and
``allow_untested=True``): the cycle-averaged rate of each stage against the intensity,
up to twice its barrier-suppression field, the range of its static correction. The
band is the model's uncertainty factor: 1.5 for the neutral, 2.5 for Ar⁺ (validated
and provisional), and 5 for Ar²⁺ to Ar⁵⁺, whose rates are untested (OEP 11, section
4.5, Q5). Ar⁺ is averaged over the orientations of its hole; the later ions are taken
in their ground terms with statistical sublevels.

Each stage needs a few times the intensity of the one before. The later stages are
the formula alone, with Mironov et al.'s Hartree-Fock structure coefficients.
Schultze et al.'s yields across a focus, with the peak intensity and the width fitted,
do not tell their rates apart at the factor 5. The one sensitive number, Ar⁵⁺/Ar⁶⁺ at
the centre, has the model's last stage low by a factor 2.4 (V9; see *Ions of the rare
gases* in the manual).
"""

# %%
import matplotlib.pyplot as plt
import numpy as np
from _helpers import COLOURS

from optmat.constants import EPS0, C
from optmat.gas.ionisation_rates import ionisation_ladder


def intensity_of(field):
    """Return the intensity in W/cm^2 of a field's amplitude in V/m."""
    return 0.5 * EPS0 * C * field**2 / 1e4


ladder = ionisation_ladder("Ar", 800e-9, stages=6, allow_untested=True)
names = ["Ar", "Ar⁺", "Ar²⁺", "Ar³⁺", "Ar⁴⁺", "Ar⁵⁺"]
fig, ax = plt.subplots(figsize=(7.5, 4.8), layout="constrained")
for colour, name, model in zip(COLOURS * 2, names, ladder, strict=False):
    field = np.geomspace(
        0.25 * model.barrier_suppression_field, model.maximum_field, 200
    )
    rate = model.cycle_averaged_rate(field)
    factor = model.uncertainty_factor
    intensity = intensity_of(field)
    ax.fill_between(intensity, rate / factor, rate * factor, color=colour, alpha=0.18)
    style = "-" if model.status != "untested" else "--"
    ax.loglog(
        intensity,
        rate,
        style,
        color=colour,
        label=f"{name} → {model.charge}+ ({model.status}, factor {factor:g})",
    )
ax.set_ylim(1e8, 1e16)
ax.set_xlabel("Peak intensity (W/cm²)")
ax.set_ylabel("Cycle-averaged rate (1/s)")
ax.set_title("Argon's six stages at 800 nm")
ax.legend(fontsize=8, loc="lower right")
plt.show()
