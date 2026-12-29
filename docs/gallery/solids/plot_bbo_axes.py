# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""
BBO's axes: the setting of point group 3m
=========================================

Left: the crystal seen from +Z, the three-fold (optic) axis. The mirror planes are those
of ``optmat.solid.point_groups`` for ``3m``: one of them contains Y, so X is normal to a
mirror (TC-1200). phi is the azimuth of the wave vector k, from X. The shaded directions
have the largest abs(sin 3 phi), so the largest d22 term of the type I (ooe) effective
coefficient; +Y (phi = 90 degrees) and -Y (270 degrees) are not equivalent.

Right: the mirror plane that contains Y and Z, with the wave vector k at the angle theta
from +Z. A wave polarised along X is ordinary; one polarised in this plane is
extraordinary. The senses of +Y and +Z are those for which d22 and d31 are positive
(TC-1201).
"""

# %%
import matplotlib.pyplot as plt
import numpy as np

from optmat.solid.point_groups import elements

fig, (top, side) = plt.subplots(1, 2, figsize=(9, 4.6))
arrow = {"arrowstyle": "-|>", "color": "k", "lw": 1.4}


def axes_arrows(panel, across, up):
    """Draw two labelled axes from the origin."""
    for tip, label in (((1.25, 0), across), ((0, 1.25), up)):
        panel.annotate("", tip, (0, 0), arrowprops=arrow)
        panel.annotate(label, tip, (6, 6), textcoords="offset points", fontsize=12)


# %%
# A mirror is an element with determinant -1 and trace 1; its normal is the eigenvector
# of the eigenvalue -1.
mirrors = 0
for element in elements("3m"):
    if np.linalg.det(element) < 0 and np.isclose(np.trace(element), 1):
        values, vectors = np.linalg.eigh(element)
        normal = vectors[:, np.argmin(values)]
        trace = np.array([-normal[1], normal[0]])
        top.plot(*np.outer(trace, [-1, 1]), color="C0", lw=5, alpha=0.6, zorder=3)
        mirrors += 1
assert mirrors == 3

for centre in range(30, 390, 60):
    phi = np.radians(np.linspace(centre - 8, centre + 8, 20))
    top.fill(
        np.append(np.cos(phi), 0), np.append(np.sin(phi), 0), color="C1", alpha=0.3
    )
phi = np.radians(np.linspace(0, 18, 50))
top.plot([0, 1.1 * np.cos(phi[-1])], [0, 1.1 * np.sin(phi[-1])], "C3", lw=2)
top.plot(0.75 * np.cos(phi), 0.75 * np.sin(phi), "k", lw=0.8)
top.annotate(r"$\phi$", (0.8, 0.08), fontsize=12)
top.annotate("k, projected", (1.08, 0.36), fontsize=10)
axes_arrows(top, "X", "Y")
top.set_title("from +Z: mirror planes in blue")

theta = np.radians(22.9)  # type I second-harmonic generation of 1064 nm
side.plot([0, np.sin(theta)], [0, np.cos(theta)], color="C3", lw=2)
side.annotate("k", (np.sin(theta), np.cos(theta)), (4, 4), textcoords="offset points")
arc = np.linspace(0, theta, 30)
side.plot(0.6 * np.sin(arc), 0.6 * np.cos(arc), "k", lw=0.8)
side.annotate(r"$\theta$", (0.65 * np.sin(theta / 2) - 0.03, 0.68), fontsize=12)
axes_arrows(side, "Y", "Z (optic axis)")
side.set_title(r"the YZ mirror plane, $\phi$ = 90°")

for panel in (top, side):
    panel.set_aspect("equal")
    panel.set_xlim(-1.35, 1.75)
    panel.set_ylim(-1.15, 1.5)
    panel.axis("off")
fig.tight_layout()
