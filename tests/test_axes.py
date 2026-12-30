# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

import numpy as np
import pytest

from optmat._axes import signed_axes
from optmat.exceptions import DataError


def test_the_plain_axes_are_the_identity():
    np.testing.assert_array_equal(
        signed_axes(("+x", "+y", "+z"), "xyz", "demo"), np.eye(3)
    )


def test_each_row_is_the_direction_of_one_axis():
    rotation = signed_axes(("+a", "-c", "+b"), "abc", "demo")
    np.testing.assert_array_equal(rotation, [[1, 0, 0], [0, 0, -1], [0, 1, 0]])


@pytest.mark.parametrize(
    ("directions", "message"),
    [
        (("+x", "+y"), "not 3"),
        (("x", "+y", "+z"), "signed axis"),
        (("+x", "+y", "+c"), "signed axis"),
        (("+x", "-x", "+z"), "repeat"),
        (("+x", "+y", "-z"), "left-handed"),
    ],
)
def test_a_malformed_set_is_refused(directions, message):
    with pytest.raises(DataError, match=f"demo: .*{message}"):
        signed_axes(directions, "xyz", "demo")
