# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""
Quartz: its birefringence and what a plate does
===============================================

Top: the birefringence of crystalline quartz at 18 degrees C, phase and group, from the
recommended models (``burer_1967/sellmeier_o`` and ``fit/SiO2_quartz_e``, OEP 14).

Middle: the measurements that the model was fitted to (filled) and some that it was not
(open), less the model. Each is made absolute and taken to 18 degrees C; the plates'
fitted scale factors are not applied. The bands are one sigma: of the fit, and of
another natural crystal, which includes the fit's (TC-1284, TC-1285).

Bottom: a plate 1 mm thick, cut with the optic axis in its face. It retards the
extraordinary ray by Delta n L / lambda waves, and delays its pulse by Delta n_g L / c.
"""

# %%
import matplotlib.pyplot as plt
import numpy as np

from optmat.datasets import datasets
from optmat.solid.birefringence import birefringence, group_birefringence
from optmat.solid.models.registry import default_model
from optmat.solid.pair_fitting import absolute, load_config

extraordinary = default_model("quartz", "e")
low, high = extraordinary.wavelength_range
wavelength = np.linspace(low, high, 600)
phase = birefringence("quartz", wavelength)
group = group_birefringence("quartz", wavelength)

fig, (top, middle, bottom) = plt.subplots(3, 1, figsize=(7, 10), sharex=True)
top.plot(wavelength * 1e6, 1e3 * phase, label=r"phase, $n_e - n_o$")
top.plot(wavelength * 1e6, 1e3 * group, label="group")
top.set_ylabel(r"birefringence ($10^{-3}$)")
top.legend()

# %%
fit, specimen = extraordinary.birefringence_sigma(wavelength)
for sigma, colour, label in (
    (np.hypot(fit, specimen), "0.9", "another crystal"),
    (fit, "0.75", "the fit"),
):
    middle.fill_between(
        wavelength * 1e6, -1e6 * sigma, 1e6 * sigma, color=colour, label=label
    )
relation, reference = (
    getattr(load_config("SiO2_quartz_e"), name)
    for name in ("relation", "temperature_k")
)
curated = {data.key: data for data in datasets("SiO2_quartz")}
for number, (key, fitted, label) in enumerate(
    (
        ("smartt_1959/birefringence_SiO2_quartz", True, "Smartt & Steel"),
        ("shields_1956/birefringence", True, "Shields & Ellis"),
        ("chandrasekharan_1968/birefringence_SiO2_quartz", True, "Chandrasekharan"),
        ("mace_de_lepinay_1892/birefringence_0C", False, "Macé de Lépinay"),
        ("nagib_2003/birefringence", False, "Nagib et al."),
    )
):
    data = curated[key]
    at = data.vacuum_wavelength()
    inside = (at > low) & (at < high)
    stated = data.parameters["temperature_k"]
    kelvin = 293.15 if stated == "not stated" else stated  # room temperature
    value = absolute(data) - relation.change(at, kelvin, reference)
    middle.plot(
        at[inside] * 1e6,
        1e6 * (value[inside] - birefringence("quartz", at[inside])),
        "o" if fitted else "s",
        color=f"C{number + 2}",
        mfc=None if fitted else "none",
        ms=4,
        label=label,
    )
middle.set_ylabel(r"measured less model ($10^{-6}$)")
middle.legend(fontsize=8, ncols=2)

# %%
thickness = 1e-3  # m
bottom.plot(wavelength * 1e6, phase * thickness / wavelength, "C0")
bottom.set_ylabel("retardation (waves)", color="C0")
bottom.set_xlabel("vacuum wavelength (µm)")
delay = bottom.twinx()
delay.plot(wavelength * 1e6, group * thickness / 299792458 * 1e15, "C1")
delay.set_ylabel("group delay (fs)", color="C1")
top.set_title("quartz, 18 °C; bottom: a plate 1 mm thick")
fig.tight_layout()
