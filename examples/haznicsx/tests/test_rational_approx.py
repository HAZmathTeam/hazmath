"""
\file examples/haznicsx/tests/test_rational_approx.py
haznicsx (nanobind) version.

Checks the HAZmath rational approximation (RA) preconditioner
haznicsx.ra, which approximates

    B = (alpha X^s + beta X^t)^(-1) M^(-1),   X = M^(-1) A,

with a rational approximation (AAA algorithm) of 1/(alpha x^s + beta x^t)
on [0, 1] and one AMG-preconditioned solve per pole. (The SWIG function
ra_aaa, which returned the poles and residues, has no haznicsx counterpart.)

A and M are the P1 stiffness and mass matrices on a uniform mesh of (0, 1)
with homogeneous Dirichlet conditions. Their generalized eigenvectors are
x_j(i) = sin(i j pi h), with

    lambda_j = (6/h^2) (1 - cos(j pi h)) / (2 + cos(j pi h)),

so B r is computed exactly with the discrete sine transform (DST-I), and
compared with the RA preconditioner applied to r.

n = 127 (h = 1/128). For finer meshes the error grows once the smallest
scaled eigenvalue, about pi^2 / (1.1 * 12/h^2), is below about 1e-4: for
s = 0.5 it is 5e-4 at n = 255 and 0.1 at n = 511, and for (s, t) = (-0.2, 0.6)
it is 1e-3 at n = 255 and O(1) at n = 511 (s = -0.5 stays at 1e-5).

Run from this directory:
    python3 test_rational_approx.py
"""
import numpy as np
import scipy.fft
import scipy.sparse as sp

import haznicsx


def exact_apply(r, h, s, t, alpha, beta):
    """(alpha X^s + beta X^t)^(-1) M^(-1) r in the sine eigenbasis."""
    n = r.size
    theta = np.arange(1, n + 1) * np.pi * h
    lam = 6.0 / h**2 * (1.0 - np.cos(theta)) / (2.0 + np.cos(theta))
    # x_j^T M x_j = (h/6)(4 + 2 cos theta_j) |x_j|^2, |x_j|^2 = (n + 1)/2
    xMx = h / 6.0 * (4.0 + 2.0 * np.cos(theta)) * (n + 1) / 2.0
    coef = scipy.fft.dst(r, type=1) / 2.0          # x_j^T r
    coef *= 1.0 / (alpha * lam**s + beta * lam**t) / xMx
    return scipy.fft.dst(coef, type=1) / 2.0, lam[-1]


if __name__ == "__main__":
    # ra does not need LAPACK now (svd_smallest) ---ltz
    # if not haznicsx.HAS_LAPACK:
    #     raise SystemExit("haznicsx.ra needs libhazmath built with LAPACK")

    n = 127
    h = 1.0 / (n + 1)
    ones = np.ones(n)
    A = sp.diags([-ones[1:], 2.0 * ones, -ones[1:]], [-1, 0, 1], format="csr") / h
    M = sp.diags([ones[1:], 4.0 * ones, ones[1:]], [-1, 0, 1], format="csr") * (h / 6.0)
    Ahaz = haznicsx.csr_from_scipy(A)
    Mhaz = haznicsx.csr_from_scipy(M)

    rng = np.random.default_rng(0)
    r = rng.standard_normal(n)

    # (s, t, alpha, beta); the first case is the one of the SWIG test
    cases = [(-0.2, 0.6, 1.0, 1.0), (0.5, 0.0, 1.0, 0.0), (-0.5, 0.0, 1.0, 0.0)]
    for s, t, alpha, beta in cases:
        z_exact, lam_max = exact_apply(r, h, s, t, alpha, beta)
        # scale A so that the spectrum of the scaled M^-1 A is in [0, 1]
        prec = haznicsx.ra(Ahaz, Mhaz, s, t, alpha, beta,
                           scaling_a=1.0 / (1.1 * lam_max), ra_tol=1e-12)
        z = np.zeros(n)
        prec.apply(r, z)
        err = np.linalg.norm(z - z_exact) / np.linalg.norm(z_exact)
        print(f"s = {s:4.1f}, t = {t:4.1f}, alpha = {alpha:.1f}, beta = {beta:.1f}: "
              f"relative error of the RA preconditioner = {err:.3e}")
        assert err < 1e-4
        del prec
    del Ahaz, Mhaz
