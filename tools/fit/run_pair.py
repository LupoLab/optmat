# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Fit the birefringence of a paired model and store the result.

    uv run python tools/fit/run_pair.py <name>

reads ``data/solid/pairs/<name>.toml``, fits the birefringence to the configured
datasets, prints a summary with the held-out data, and writes
``data/solid/models/paired/<name>.json``, which the package loads as the model
``fit/<name>`` (``optmat.solid.models.paired``).
"""

import json
import sys

import numpy as np

from optmat.solid.models.paired import from_record
from optmat.solid.pair_fitting import STORED_DIRECTORY, dumps, fit, load_config


def main(name: str) -> None:
    """Fit, report and write one configuration."""
    config = load_config(name)
    result = fit(config)
    print(
        f"{config.name}: chi2 = {result.chi2:.2f} for {result.dof} dof "
        f"(reduced {result.chi2 / result.dof:.3f})"
    )
    values = [
        *(result.coefficients[k] for k in result.parameters[:4]),
        *result.scales.values(),
        result.temperature_factor,
    ]
    sigma = np.sqrt(np.diag(result.covariance))
    for parameter, value, s in zip(result.parameters, values, sigma, strict=False):
        print(f"  {parameter:45s} = {value:+.6e} +- {s:.1e}")
    print("  fitted (rms and largest residual, 1e-6):")
    for key, (n, chi2, rms, largest) in result.residuals.items():
        print(
            f"    {key:43s} n = {n:3d}  chi2 = {chi2:7.2f}  "
            f"{rms * 1e6:6.2f} {largest * 1e6:6.2f}"
        )
    print("  held out (rms and largest, before and after the scale factor, 1e-6):")
    for h in result.held_out:
        before, after = (
            " ".join(f"{v * 1e6:6.2f}" for v in pair) for pair in (h.before, h.after)
        )
        print(
            f"    {h.key} {h.range_nm} nm: n = {h.points}, {before}, "
            f"scale {h.scale:+.2e}, {after}, stated {h.stated * 1e6:.2f}: "
            f"{'passes' if h.passes else 'FAILS'}"
        )
    text = dumps(result)
    from_record(json.loads(text))  # refuses a record the package could not load
    STORED_DIRECTORY.mkdir(exist_ok=True)
    out = STORED_DIRECTORY / f"{config.name}.json"
    out.write_text(text, encoding="utf-8")
    print(f"wrote {out.name}")


if __name__ == "__main__":
    main(sys.argv[1])
