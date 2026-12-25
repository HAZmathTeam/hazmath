# This file is part of HAZmath (https://github.com/HAZmathTeam/hazmath)
#
# SPDX-License-Identifier:    MIT
"""Python interface to HAZmath."""

from __future__ import annotations

import typing

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp

from hazmath_py import _hazmath_py as _hz
from hazmath_py._hazmath_py import KXZ

__all__ = ["KXZ", "cube_mesh", "eafe", "kxz", "kxz_aggregates", "kxz_components"]

#: A constant, or a function of the points, an array of shape (dim, n)
Coefficient = npt.ArrayLike | typing.Callable[[npt.NDArray[np.float64]], npt.ArrayLike]

# NumPy dtype of HAZmath's index type INT
_INDEX = np.dtype(np.int64) if _hz.INT_SIZE == 8 else np.dtype(np.int32)

# edges for which the coefficients are evaluated at once
_CHUNK = 1 << 19


def _as_index(a: npt.NDArray[np.integer]) -> npt.NDArray[np.integer]:
    """The array with HAZmath's index type."""
    if a.dtype != _INDEX and a.size > 0 and int(a.max()) > np.iinfo(_INDEX).max:
        raise OverflowError(f"The indices do not fit in {_INDEX}, which HAZmath uses")
    return np.ascontiguousarray(a, dtype=_INDEX)


def _evaluate(c: Coefficient, x: npt.NDArray[np.float64], name: str, vector: bool) -> typing.Any:
    """Values of a coefficient in the points x: shape (n,), or (dim, n) for a vector."""
    v = np.asarray(c(x) if callable(c) else c, dtype=np.float64)
    if vector and v.ndim == 1:
        v = v[:, np.newaxis]  # the same vector in all points
    shape = x.shape if vector else x.shape[1:]
    try:
        # not for shapes such as (1, n), which would be used for all components
        if vector and v.shape[:1] != shape[:1]:
            raise ValueError
        v = np.broadcast_to(v, shape)
    except ValueError:
        raise ValueError(f"{name} has shape {v.shape}; expected {shape}") from None
    if not np.isfinite(v).all():
        raise ValueError(f"{name} has values that are not finite")
    return v


def cube_mesh(
    dim: int, levels: int
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.integer], npt.NDArray[np.integer]]:
    """Uniform simplicial mesh of the unit square or cube, by HAZmath.

    Args:
        dim: The spatial dimension, 2 to 5.
        levels: There are ``2**levels`` intervals on every side.

    Returns:
        The vertices, one in a row; the numbers of the vertices of every simplex;
        and the boundary codes of the vertices, 0 inside and positive on the
        boundary. Use the codes to find the boundary: the coordinates there can
        be 0 or 1 only up to roundoff.

    Raises:
        ValueError: If ``dim`` or ``levels`` is out of range, or the mesh is too
            large for HAZmath's index type.
    """
    if not 0 <= levels <= 30:
        raise ValueError("levels must be between 0 and 30")
    return _hz.cube_mesh(dim, 2**levels)


def eafe(
    x: npt.ArrayLike, cells: npt.ArrayLike, alpha: Coefficient, beta: Coefficient
) -> sp.csr_matrix:
    """Matrix of the edge-averaged finite element (EAFE) discretization.

    The method of J. Xu and L. Zikatanov, Math. Comp. 68 (1999) 1429-1446, for
    ``-div(alpha grad u + beta u)`` with continuous linear elements. If the
    stiffness matrix of the Laplacian is an M-matrix, so is this one, for any
    ``alpha > 0`` and ``beta``. No boundary conditions are imposed: the entries
    in every column add up to zero.

    Args:
        x: Coordinates of the vertices, one vertex in a row.
        cells: Numbers of the vertices of the simplices, one simplex in a row.
        alpha: A positive number, or a function. Functions are called with an
            array of points of shape ``(dim, n)``, so ``x[0]`` are the first
            coordinates, and return ``n`` values, or one value for all points.
        beta: A vector of length ``dim``, or a function that returns an array of
            shape ``(dim, n)``, or one vector for all points.

    Returns:
        The matrix.

    Raises:
        ValueError: If the mesh or the values of ``alpha`` and ``beta`` are not
            as described.
    """
    points = np.ascontiguousarray(x, dtype=np.float64)
    simplices = np.asarray(cells)
    if points.ndim != 2 or simplices.ndim != 2:
        raise ValueError("x and cells must be two-dimensional arrays")
    if not np.isfinite(points).all():
        raise ValueError("x has values that are not finite")
    if simplices.dtype.kind not in "iu":
        raise ValueError("cells must be integers")
    if simplices.size > 0 and (simplices.min() < 0 or simplices.max() >= len(points)):
        raise ValueError("A vertex number in cells is out of range")
    indptr, indices, data = _hz.laplacian(points, _as_index(simplices))

    nnz, dim = len(data), points.shape[1]
    alpha_e = np.empty(nnz)  # harmonic means of alpha on the edges
    bdx = np.empty(nnz)  # beta(midpoint).(x_i - x_j)
    for k0 in range(0, nnz, _CHUNK):
        k1 = min(k0 + _CHUNK, nnz)
        xe, dx = _hz.eafe_edges(indptr, indices, points, k0, k1)
        a = _evaluate(alpha, xe.reshape(-1, dim).T, "alpha", False).reshape(-1, 3)
        if not (a > 0).all():
            raise ValueError("alpha must be positive")
        alpha_e[k0:k1] = 18 / (5 / a[:, 0] + 8 / a[:, 1] + 5 / a[:, 2])
        bdx[k0:k1] = (_evaluate(beta, xe[:, 1].T, "beta", True) * dx.T).sum(axis=0)
    _hz.eafe_schur(indptr, indices, data, alpha_e, bdx)
    n = len(points)
    return sp.csr_matrix((data, indices, indptr), shape=(n, n))


def kxz(A: typing.Any, print_level: int = 0) -> KXZ:
    """Multigrid preconditioner based on graph matching.

    The method of H. Kim, J. Xu and L. Zikatanov, Numer. Linear Algebra Appl. 10
    (2003) 181-195, for convection-diffusion equations. The matrix can be
    nonsymmetric. The setup is for its M-matrix part: the positive off-diagonal
    entries are added to the diagonal of their row. For an M-matrix this is the
    matrix itself. The preconditioner is in general not symmetric: use it with
    GMRES.

    Args:
        A: The matrix, square: a SciPy sparse matrix or array. It is not needed
            after the setup.
        print_level: 1 or more prints the sizes of the levels.

    Returns:
        The preconditioner ``B``; ``B.apply(r, z)`` computes ``z = B r``.

    Raises:
        TypeError: If ``A`` is not a real SciPy sparse matrix or array.
        ValueError: If ``A`` is not square or has no entries.
        RuntimeError: If the setup fails, because of a zero diagonal entry or a
            singular matrix on the coarsest level. Without SuiteSparse,
            HAZmath's direct solver ends the program at a zero pivot.
    """
    return _hz.kxz(*_csr_arrays(A), print_level)


def kxz_aggregates(A: typing.Any) -> npt.NDArray[np.integer]:
    """The matching of :func:`kxz` on one level, for pictures.

    Args:
        A: The matrix of the level, as in :func:`kxz`, used as it is given.

    Returns:
        For every vertex the number of its aggregate, or -1 if the vertex has no
        neighbors. The matrix of the next level is ``P.T @ A @ P``, where ``P`` has
        a one in row ``i`` and column ``aggregates[i]``.

    Raises:
        TypeError: If ``A`` is not a real SciPy sparse matrix or array.
        ValueError: If ``A`` is not square, has no entries, or a zero diagonal entry.
    """
    return _hz.kxz_aggregates(*_csr_arrays(A))


def kxz_components(A: typing.Any) -> npt.NDArray[np.integer]:
    """The strongly connected components in the ordering of the smoother of :func:`kxz`.

    Args:
        A: The matrix of a level, as in :func:`kxz`, used as it is given.

    Returns:
        For every vertex the number of its component. The smoother goes through
        the components in the order of these numbers.

    Raises:
        TypeError: If ``A`` is not a real SciPy sparse matrix or array.
        ValueError: If ``A`` is not square or has no entries.
    """
    return _hz.kxz_components(*_csr_arrays(A))


def _csr_arrays(A: typing.Any) -> tuple[npt.NDArray[typing.Any], ...]:
    """The arrays of a real square matrix, for the functions in hazmath_py.cpp."""
    if not sp.issparse(A):
        raise TypeError(f"Expected a SciPy sparse matrix or array, got {type(A).__name__}")
    if np.iscomplexobj(A):
        raise TypeError("HAZmath supports real matrices only")
    B = A.tocsr()
    if not B.has_canonical_format:
        B = B.copy()  # tocsr can return A itself, which must not change
        B.sum_duplicates()
    if B.shape[0] != B.shape[1]:
        raise ValueError(f"A must be square, not {B.shape[0]} x {B.shape[1]}")
    return (
        _as_index(B.indptr),
        _as_index(B.indices),
        np.ascontiguousarray(B.data, dtype=np.float64),
    )
