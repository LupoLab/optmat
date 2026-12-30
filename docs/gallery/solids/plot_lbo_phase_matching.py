# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""
LBO's noncritical phase-matching temperature
============================================

Type I second-harmonic generation along x: the fundamental is polarised along z and the
harmonic along y, and the crystal's temperature matches their indices. The two curves
are the two temperature relations optmat holds, Kato's of 1994 (the default) and Kato et
al.'s of 2018, on one Sellmeier formula. Each is dashed outside the temperatures of its
source.

The dotted line is Kato's fit to his own measurements (1994, Eq. 1a), which he states to
2 C. The default was built on those points and follows them. The markers are the curated
observations. Those of Ukachi et al. and Gontijo have a stated accuracy of 0.5 C. Those
in Kato's Table II were used beside his fit. Those at 1.030 um are an oven's setting and
a rounded statement, and the one at 1.029 um was measured at the crystal's mount; none
has a stated accuracy. Neither relation passes the comparison
with Ukachi et al. at every wavelength (TC-1229). Near 1.030 um the measurements
disagree: Kato's are 4 to 11 C above the others.
"""

# %%
import matplotlib.pyplot as plt
import numpy as np

from optmat.datasets import sources
from optmat.solid.models.registry import model

ZERO_C = 273.15
# Name, colour, and the temperatures (C) its source covers.
relations = {
    "kato_1994": ("Kato 1994 (default)", "#257de0", (20.0, 320.0)),
    "kato_2018": ("Kato et al. 2018", "#f47230", (20.0, 200.0)),
}


def index_difference(relation, wavelength, celsius):
    """Return n_z at the fundamental minus n_y at its harmonic."""
    n_z, n_y = (
        model(f"{relation}/index_{axis}")
        .at_temperature(celsius + ZERO_C)
        .refractive_index(w)
        .real
        for axis, w in (("z", wavelength), ("y", wavelength / 2))
    )
    return n_z - n_y


# %%
# The difference is a polynomial of degree 2 at most in the temperature, so three
# temperatures inside a relation's range fix it, and its zero is the answer.
wavelength = np.linspace(0.96e-6, 1.66e-6, 351)
curves = {}
for relation, (_, _, (low, high)) in relations.items():
    t = np.array([low, (low + high) / 2, high])
    differences = np.array([index_difference(relation, wavelength, v) for v in t])
    matched = []
    for column in differences.T:
        roots = np.roots(np.polyfit(t, column, 2))
        roots = roots[np.isreal(roots)].real
        matched.append(roots[np.argmin(abs(roots - t[1]))])
    curves[relation] = np.array(matched)

# Kato's fit to his own measured temperatures (1994, Eq. 1a), 0.95-1.3 um.
own_range = wavelength[wavelength <= 1.3e-6] * 1e6
own_fit = 1e3 * np.polyval([-1.8933, 8.8866, -13.0198, 5.4015, 0.8639], own_range)

# %%
# The observations, by what they can show.
groups = {
    "measured, ±0.5 °C": (
        ("o", "k", "k"),
        [f"ukachi_1992/tpm_{w}" for w in (1025, 1064, 1100, 1150, 1200, 1253)]
        + ["gontijo_1994/tpm_1064"],
    ),
    "in Kato's Table II": (
        ("s", "w", "k"),
        [f"kato_1994/tpm_1064_ref{n}" for n in (2, 3, 5, 6, 8)]
        + [
            "kato_1994/tpm_1079_ref1",
            "kato_1994/tpm_1135_ref3",
            "kato_1994/tpm_1319_ref4",
            "kato_1994/tpm_1596",
        ],
    ),
    "reported, no uncertainty": (
        ("D", "0.65", "k"),
        ["xuan_2015/tpm_1030", "liu_2020/tpm_1030", "hong_2009/tpm_1029"],
    ),
}

fig, (whole, near) = plt.subplots(
    1, 2, figsize=(10, 4.4), gridspec_kw={"width_ratios": [1.5, 1]}
)
for panel in (whole, near):
    panel.axvline(1.030, color="0.8", lw=1, zorder=0)
    for relation, (label, color, (low, high)) in relations.items():
        t = curves[relation]
        inside = (t >= low) & (t <= high)
        panel.plot(wavelength * 1e6, t, "--", color=color, lw=1.2)
        panel.plot(
            wavelength * 1e6,
            np.where(inside, t, np.nan),
            color=color,
            lw=2,
            label=label,
        )
    panel.plot(own_range, own_fit, "k:", lw=1.6, label="Kato's measurements (his fit)")
    for label, ((marker, face, edge), keys) in groups.items():
        data = [
            sources()[source].dataset(name)
            for source, name in (key.split("/") for key in keys)
        ]
        panel.plot(
            [d.parameters["wavelengths_nm"][0] * 1e-3 for d in data],
            [d.scaled_values()[0] for d in data],
            marker,
            mfc=face,
            mec=edge,
            ms=6.5,
            label=label,
            zorder=3,
        )
    panel.set_xlabel("fundamental wavelength (µm)")
    panel.spines[["top", "right"]].set_visible(False)
whole.set_ylabel("phase-matching temperature (°C)")
whole.set_xlim(0.95, 1.67)
whole.set_ylim(-20, 330)
whole.legend(frameon=False, loc="upper center")
near.set_xlim(1.02, 1.07)
near.set_ylim(128, 218)
near.annotate("1.030 µm", (1.030, 130), (4, 0), textcoords="offset points", color="0.4")
near.set_title("near 1.030 µm")
fig.tight_layout()
