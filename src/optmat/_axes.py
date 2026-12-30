# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""Frames of a crystal given as signed axis names (OEP 9, section 4.2).

A map between two frames is written as three names such as ``("+a", "-c", "+b")``: the
axis of the second frame that each axis of the first lies along, with its sense.
"""

from collections.abc import Sequence

import numpy as np
from jaxtyping import Float

from optmat.exceptions import DataError

__all__ = ["signed_axes"]


def signed_axes(
    directions: Sequence[str], labels: str, where: str
) -> Float[np.ndarray, "3 3"]:
    """Return the rotation that three signed axis names describe.

    Parameters
    ----------
    directions : sequence of str
        For each axis of the first frame, the axis of the second it lies along, with
        its sense (``"+x"``, ``"-c"``).
    labels : str
        The second frame's axes, in order (``"xyz"``, ``"abc"``, ``"XYZ"``).
    where : str
        What the names belong to, for error messages.

    Returns
    -------
    numpy.ndarray
        The components of the first frame's axes in the second, one axis per **row**:
        the matrix takes a vector's components in the second frame to the first.

    Raises
    ------
    DataError
        If there are not three names, one is malformed, two name the same axis, or the
        set is left-handed.
    """
    if len(directions) != 3:
        msg = f"{where}: {len(directions)} axis directions, not 3"
        raise DataError(msg)
    rows = np.zeros((3, 3))
    for row, name in zip(rows, directions, strict=True):
        if len(name) != 2 or name[0] not in "+-" or name[1] not in labels:
            msg = f"{where}: {name!r} is not a signed axis of {labels!r}, such as "
            msg += f"'+{labels[0]}'"
            raise DataError(msg)
        row[labels.index(name[1])] = 1.0 if name[0] == "+" else -1.0
    if np.any(np.abs(rows).sum(axis=0) != 1):
        msg = f"{where}: the axes {list(directions)} repeat a direction"
        raise DataError(msg)
    if np.linalg.det(rows) < 0:
        msg = f"{where}: the axes {list(directions)} are left-handed"
        raise DataError(msg)
    return rows
