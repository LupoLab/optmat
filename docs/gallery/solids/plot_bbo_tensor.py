# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""
BBO's quadratic tensor and its Kleinman-symmetric form
======================================================

Left: the d tensor of BBO in the dielectric frame (pm/V), from Shoji et al. (1999) at
1.064 um. Point group 3m forbids the empty entries. The signs of d22 and d31 define the
senses of +Y and +Z (TC-1201); those of d33 and d15 are not measured, and are chosen
(TC-1255, TC-1256).

Right: the small coefficients as measured, and in the Kleinman-symmetric tensor that a
propagation code takes. The rule replaces d31 and d15 by one number, the mean over the
permutations of the indices, and leaves d22 and d33 (TC-1253). The paper states no
uncertainty for the measured ratios.
"""

# %%
import matplotlib.pyplot as plt

from optmat.solid.crystal import crystal_bundle

bbo = crystal_bundle("BBO")
measured = bbo.dielectric_d("data") / 1e-12
symmetric = bbo.dielectric_d("conservative") / 1e-12
signs = {c.component: c.sign for c in bbo.data.coefficients}

# The entries that each coefficient sets in 3m, as (row, column).
entries = {
    "d22": [(1, 1), (1, 0), (0, 5)],
    "d31": [(2, 0), (2, 1)],
    "d33": [(2, 2)],
    "d15": [(0, 4), (1, 3)],
}
colors = {"convention": "C0", "chosen": "C1"}

# %%
# The tensor, as a table: one coefficient is about 50 times the others. Beside it, what
# the Kleinman rule changes.
fig, (matrix, small) = plt.subplots(
    1, 2, figsize=(10, 3.6), gridspec_kw={"width_ratios": [1.7, 1]}
)
for name, places in entries.items():
    for row, column in places:
        matrix.add_patch(
            plt.Rectangle(
                (column - 0.47, row - 0.45),
                0.94,
                0.9,
                alpha=0.3,
                fc=colors[signs[name]],
            )
        )
        matrix.text(
            column, row, f"{measured[row, column]:.3g}", ha="center", va="center"
        )
for sign, color in colors.items():
    matrix.plot([], [], "s", ms=9, alpha=0.3, color=color, label=f"sign: {sign}")
matrix.set_xlim(-0.5, 5.5)
matrix.set_ylim(2.5, -0.5)
matrix.set_xticks(range(6), ["xx", "yy", "zz", "yz", "xz", "xy"])
matrix.set_yticks(range(3), ["$P_x$", "$P_y$", "$P_z$"])
matrix.xaxis.tick_top()
matrix.tick_params(length=0)
matrix.spines[:].set_visible(False)
matrix.legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), ncols=2, frameon=False)
matrix.set_title("d (pm/V), as measured")

names = ["d31", "d15", "d33"]
for y, name in enumerate(names):
    row, column = entries[name][0]
    before, after = measured[row, column], symmetric[row, column]
    small.plot([before, after], [y, y], color="0.7", lw=2, zorder=1)
    small.plot(before, y, "o", ms=9, color="C0", label="measured" if y == 0 else None)
    small.plot(
        after, y, "D", ms=7, mfc="w", mec="k", label="symmetric" if y == 0 else None
    )
small.set_yticks(range(3), names)
small.set_ylim(2.5, -0.5)
small.set_xlim(0, 0.05)
small.set_xlabel("d (pm/V)")
small.spines[["top", "right"]].set_visible(False)
small.legend(loc="lower left", frameon=False)
small.set_title("the effect of the Kleinman rule")
fig.tight_layout()
