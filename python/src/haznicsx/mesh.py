# This file is part of HAZmath (https://github.com/HAZmathTeam/hazmath)
#
# SPDX-License-Identifier:    MIT
"""Meshes made by HAZmath."""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

from haznicsx import _haznicsx as _hz


def mesh_around_points(
    points: npt.ArrayLike,
    max_points: int = 1,
    max_levels: int = 100,
    print_level: int = _hz.PRINT_NONE,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.integer]]:
    """Simplicial mesh of a box around points, refined near them.

    The mesh is of the smallest box with the points, enlarged by 1/10 on every
    side. The simplices with more than ``max_points`` points are refined, and
    the neighbors as needed for a conforming mesh, until there are no such
    simplices.

    Args:
        points: The coordinates, one point in a row, in 2D or 3D.
        max_points: Largest number of points in a simplex.
        max_levels: Largest number of refinements.
        print_level: ``PRINT_MIN`` or more prints the size of every level.

    Returns:
        The vertices, one in a row, and the numbers of the vertices of every
        triangle or tetrahedron.

    Raises:
        ValueError: If ``points`` is not an array with 2 or 3 columns, is empty,
            has a value which is not finite or a constant column, or
            ``max_points`` or ``max_levels`` is too small.
    """
    x = np.ascontiguousarray(points, dtype=np.float64)
    if x.ndim != 2:
        raise ValueError("points must be a two-dimensional array")
    return _hz.mesh_around_points(x, max_points, max_levels, print_level)
