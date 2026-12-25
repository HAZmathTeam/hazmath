# This file is part of HAZmath (https://github.com/HAZmathTeam/hazmath)
#
# SPDX-License-Identifier:    MIT
"""Tests of hazmath_py, which need only NumPy and SciPy."""

import itertools
import math

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import hazmath_py


def upwind(m: int, c: float, s: float = 0.0) -> sp.csr_matrix:
    """Upwind convection-diffusion on an m x m grid; s > 0 adds positive entries."""
    T = sp.diags([-(1 + c), 2 + c, -1], [-1, 0, 1], shape=(m, m))
    E = sp.diags([1, -1], [-1, 1], shape=(m, m))
    I = sp.identity(m)
    return sp.csr_matrix(sp.kron(I, T) + sp.kron(T, I) + s * sp.kron(E, E))


@pytest.mark.parametrize(("c", "s"), [(0.0, 0.0), (3.0, 0.0), (3.0, 0.45)])
def test_kxz_gmres(c, s):
    A = upwind(60, c, s)
    n = A.shape[0]
    B = hazmath_py.kxz(A)
    assert B.size == n
    assert B.levels > 1

    def matvec(r):
        z = np.empty(n)
        B.apply(np.ravel(r), z)
        return z

    b = np.ones(n)
    its = []
    x, info = spla.gmres(
        A,
        b,
        M=spla.LinearOperator((n, n), matvec=matvec),
        atol=0.0,
        maxiter=3,
        restart=30,
        callback=its.append,
        callback_type="pr_norm",
    )
    # to the relative residual 1e-5, the default of SciPy
    assert info == 0
    assert np.linalg.norm(b - A @ x) < 1.01e-5 * np.linalg.norm(b)
    assert len(its) < 15


def test_kxz_uses_m_matrix_part():
    A = upwind(30, 3.0, 0.45)
    P = A.copy()
    P.setdiag(0)
    P.data = np.maximum(P.data, 0)
    A_M = A - P + sp.diags(np.asarray(P.sum(axis=1)).ravel())
    r = np.random.default_rng(1).random(900)
    z, w = np.empty(900), np.empty(900)
    hazmath_py.kxz(A).apply(r, z)
    hazmath_py.kxz(A_M).apply(r, w)
    np.testing.assert_allclose(z, w, rtol=1e-12)


def test_kxz_small_matrix_is_direct_solve():
    A = upwind(9, 3.0)
    x = np.random.default_rng(2).random(81)
    z = np.empty(81)
    B = hazmath_py.kxz(A)
    B.apply(A @ x, z)
    assert B.levels == 1
    np.testing.assert_allclose(z, x, rtol=1e-10)


def test_kxz_does_not_change_or_need_the_matrix():
    A = upwind(30, 3.0, 0.45)
    copy = A.copy()
    B = hazmath_py.kxz(A)
    assert (A != copy).nnz == 0
    r = np.ones(900)
    z, w = np.empty(900), np.empty(900)
    B.apply(r, z)
    A.data[:] = 0
    B.apply(r, w)
    np.testing.assert_array_equal(z, w)
    np.testing.assert_array_equal(r, 1)


def test_kxz_matrix_formats():
    A = upwind(30, 3.0)
    C = A.tocoo()
    # every entry twice, in reverse order
    row, col = np.tile(C.row, 2)[::-1], np.tile(C.col, 2)[::-1]
    D = sp.coo_matrix((np.tile(C.data / 2, 2)[::-1], (row, col)), shape=A.shape)
    E = A.copy()
    E.indptr, E.indices = E.indptr.astype(np.int64), E.indices.astype(np.int64)
    r, z, w = np.ones(900), np.empty(900), np.empty(900)
    hazmath_py.kxz(A).apply(r, z)
    for F in (A.tocsc(), D, E):
        hazmath_py.kxz(F).apply(r, w)
        np.testing.assert_allclose(w, z, rtol=1e-12)


def test_kxz_aggregates_and_components():
    A = upwind(12, 3.0)
    n = A.shape[0]
    levels = [n]
    while levels[-1] > 100:
        agg = hazmath_py.kxz_aggregates(A)
        assert agg.min() == 0
        assert np.bincount(agg).min() >= 2
        P = sp.csr_matrix((np.ones(len(agg)), (np.arange(len(agg)), agg)))
        A = (P.T @ A @ P).tocsr()
        levels.append(A.shape[0])
    assert hazmath_py.kxz(upwind(12, 3.0)).levels == len(levels)
    # no edges; lower triangular: every vertex is a component, in this order
    np.testing.assert_array_equal(hazmath_py.kxz_aggregates(sp.identity(3, format="csr")), -1)
    L = sp.diags([np.ones(5), -np.ones(4)], [0, -1], format="csr")
    np.testing.assert_array_equal(hazmath_py.kxz_components(L), np.arange(5))
    C = L.tolil()
    C[0, 4] = -1.0
    np.testing.assert_array_equal(hazmath_py.kxz_components(C), 0)
    with pytest.raises(ValueError, match="zero diagonal"):
        hazmath_py.kxz_aggregates(sp.csr_matrix([[0.0, 1.0], [1.0, 0.0]]))
    for function in (hazmath_py.kxz, hazmath_py.kxz_aggregates, hazmath_py.kxz_components):
        with pytest.raises(ValueError, match="no entries"):
            function(sp.csr_matrix((3, 3)))


def test_kxz_errors():
    with pytest.raises(ValueError, match="square"):
        hazmath_py.kxz(sp.random(5, 4, density=0.5, format="csr"))
    with pytest.raises(RuntimeError, match="setup failed"):
        hazmath_py.kxz(sp.csr_matrix(np.ones((300, 300)) - np.eye(300)))
    with pytest.raises(TypeError, match="sparse"):
        hazmath_py.kxz(np.eye(3))
    with pytest.raises(TypeError, match="real"):
        hazmath_py.kxz(sp.identity(3, format="csr") * 1j)
    B = hazmath_py.kxz(upwind(10, 1.0))
    r = np.ones(100)
    with pytest.raises(ValueError, match="length 100"):
        B.apply(r, np.empty(99))
    with pytest.raises(ValueError, match="overlap"):
        B.apply(r, r)


def cube(dim: int, m: int):
    """The unit cube with m^dim cubes, each divided in dim! simplices."""
    n = (m + 1,) * dim
    x = np.stack([i.ravel() for i in np.indices(n)], axis=1)
    corners = x[(x < m).all(axis=1)]
    cells = []
    for p in itertools.permutations(range(dim)):
        v = [corners]
        for k in p:
            v.append(v[-1] + np.eye(dim, dtype=int)[k])
        cells.append(np.stack([np.ravel_multi_index(w.T, n) for w in v], axis=1))
    return x / m, np.concatenate(cells)


def rotating(x):
    return np.stack([1e3 * (x[1] - 0.5), -1e3 * (x[0] - 0.5)] + [0 * x[0]] * (len(x) - 2))


@pytest.mark.parametrize(("dim", "m"), [(1, 50), (2, 16), (3, 8)])
def test_eafe_column_sums_and_signs(dim, m):
    x, cells = cube(dim, m)
    beta = np.full(dim, -100.0) if dim == 1 else rotating
    A = hazmath_py.eafe(x, cells, lambda x: 1 + x[0], beta)
    size = abs(A).max()
    assert abs(A.sum(axis=0)).max() < 1e-12 * size
    assert (A - sp.diags(A.diagonal())).max() < 1e-12 * size
    assert A.diagonal().min() > 0


def test_eafe_without_convection_is_the_laplacian():
    x, cells = cube(2, 8)
    A = hazmath_py.eafe(x, cells, 3.0, [0.0, 0.0])
    u, v = x[:, 0], 2 * x[:, 0] - x[:, 1]
    # (3 grad u, grad v) on the unit square
    np.testing.assert_allclose(u @ (A @ v), 6.0)
    assert abs(A - A.T).max() < 1e-12


@pytest.mark.parametrize("dim", [2, 3])
def test_eafe_is_exact_for_constant_flux(dim):
    # alpha grad u + beta u = 0 for u = exp(-beta.x/alpha)
    x, cells = cube(dim, 6)
    beta = np.array([30.0, -20.0, 10.0])[:dim]
    A = hazmath_py.eafe(x, cells, 2.0, beta)
    u = np.exp(-x @ beta / 2.0)
    assert abs(A @ u).max() < 1e-12 * (abs(A) @ u).max()


def test_eafe_order_of_convergence():
    def alpha(x):
        return 1 + x[0]

    def beta(x):
        return np.stack([x[1], 1 + x[0] * x[1]])

    # u = sin(pi x) sin(pi y), f = -div(alpha grad u + beta u)
    def f(x):
        p = np.pi
        sx, cx, sy, cy = np.sin(p * x[0]), np.cos(p * x[0]), np.sin(p * x[1]), np.cos(p * x[1])
        return (
            2 * p**2 * alpha(x) * sx * sy
            - p * cx * sy
            - x[1] * p * cx * sy
            - x[0] * sx * sy
            - (1 + x[0] * x[1]) * p * sx * cy
        )

    errors = []
    for m in (16, 32):
        x, cells = cube(2, m)
        inside = np.flatnonzero(((x > 0) & (x < 1)).all(axis=1))
        A = hazmath_py.eafe(x, cells, alpha, beta)[inside][:, inside]
        # lumped mass matrix: h^2 in the interior vertices
        uh = spla.spsolve(A.tocsc(), f(x[inside].T) / m**2)
        errors.append(abs(uh - np.prod(np.sin(np.pi * x[inside]), axis=1)).max())
    assert errors[0] / errors[1] > 3.5


def test_eafe_and_kxz():
    x, cells = cube(2, 64)
    inside = np.flatnonzero(((x > 0) & (x < 1)).all(axis=1))
    A = hazmath_py.eafe(x, cells, 1.0, rotating)[inside][:, inside]
    B = hazmath_py.kxz(A)
    b = np.ones(len(inside))
    u, z = np.zeros_like(b), np.empty_like(b)
    for _ in range(100):
        B.apply(b - A @ u, z)
        u += z
    assert np.linalg.norm(b - A @ u) < 1e-6 * np.linalg.norm(b)
    assert u.min() > 0


@pytest.mark.parametrize(("dim", "levels"), [(2, 0), (2, 5), (3, 3), (4, 1)])
def test_cube_mesh(dim, levels):
    x, cells, codes = hazmath_py.cube_mesh(dim, levels)
    m = 2**levels
    assert x.shape == ((m + 1) ** dim, dim)
    assert cells.shape == (math.factorial(dim) * m**dim, dim + 1)
    np.testing.assert_allclose(x * m, np.round(x * m), atol=1e-12)
    assert len(np.unique(np.round(x * m), axis=0)) == len(x)
    on_boundary = ((x < 1e-12) | (x > 1 - 1e-12)).any(axis=1)
    np.testing.assert_array_equal(codes > 0, on_boundary)
    edges = x[cells[:, 1:]] - x[cells[:, :1]]
    volumes = abs(np.linalg.det(edges)) / math.factorial(dim)
    np.testing.assert_allclose(volumes, 1 / len(cells))
    A = hazmath_py.eafe(x, cells, 1.0, np.zeros(dim))
    np.testing.assert_allclose(x[:, 0] @ (A @ x[:, 0]), 1.0)


def test_cube_mesh_errors():
    with pytest.raises(ValueError, match="dim must be"):
        hazmath_py.cube_mesh(1, 3)
    with pytest.raises(ValueError, match="levels must be"):
        hazmath_py.cube_mesh(2, -1)
    with pytest.raises(ValueError, match="too large"):
        hazmath_py.cube_mesh(5, 20)


def test_eafe_errors():
    x, cells = cube(2, 2)
    with pytest.raises(ValueError, match="positive"):
        hazmath_py.eafe(x, cells, -1.0, [0, 0])
    with pytest.raises(ValueError, match="beta has shape"):
        hazmath_py.eafe(x, cells, 1.0, [0, 0, 0])
    with pytest.raises(ValueError, match="alpha has shape"):
        hazmath_py.eafe(x, cells, [1.0, 2.0], [0, 0])
    with pytest.raises(ValueError, match="not finite"):
        hazmath_py.eafe(x, cells, 1.0, [0, np.nan])
    with pytest.raises(ValueError, match="out of range"):
        hazmath_py.eafe(x, cells + 1, 1.0, [0, 0])
    with pytest.raises(ValueError, match="one column more"):
        hazmath_py.eafe(x, cells[:, :2], 1.0, [0, 0])
    with pytest.raises(ValueError, match="in no cell"):
        hazmath_py.eafe(np.vstack([x, [2, 2]]), cells, 1.0, [0, 0])
    with pytest.raises(ValueError, match="zero volume"):
        hazmath_py.eafe(x * [1, 0], cells, 1.0, [0, 0])
