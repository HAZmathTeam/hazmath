r"""
\file examples/eafe_conv_diff/run_conv_diff.py

Solves the convection-diffusion problems of
https://hazmathteam.github.io/hazmath/convection_diffusion/,

    -div(alpha grad u + beta u) = f  in the unit square or cube,  u = 0 on the boundary,

with the EAFE discretization of J. Xu and L. Zikatanov, Math. Comp. 68 (1999)
1429-1446, on uniform meshes with 2^level intervals on every side. The solver is GMRES
preconditioned with one W-cycle of the multigrid method based on graph matching of
H. Kim, J. Xu and L. Zikatanov, Numer. Linear Algebra Appl. 10 (2003) 181-195.

    python3 run_conv_diff.py [--problem A D 4.1 cube] [--levels 6 7 8] [--plot FILE]

For every problem and level it prints the number of iterations until the relative
residual is 1e-6 and 1e-8, and the number of cycles until it is 1e-6 with the multigrid
method alone, x <- x + B(b - Ax). With --plot the convergence histories of GMRES are
drawn in FILE; this needs matplotlib.

The mesh, the matrix and the multigrid method are from HAZmath, by the Python package
hazmath_py, see ../../python/hazmath_py/README.md; GMRES is from SciPy. The same problems
in C are in eafe_conv_diff.c. The pictures on the web page are made by make_figures.py.

Created 20261224 (ltz with the help of Claude (Anthropic))
"""

import argparse
import inspect

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

import hazmath_py

pi = np.pi
MAX_CYCLES = 300  # of the multigrid method alone
# the name of the tolerance depends on the version of SciPy
RTOL = "rtol" if "rtol" in inspect.signature(gmres).parameters else "tol"

# The coefficients: x has the shape (dimension, number of points). They are the same as in
# functions_eafe_conv_diff.h


def in_disk(x):
    """Omega_0, with 0.1111 for 1/9 as in the Fortran code for the papers."""
    return (x[0] - 0.5) ** 2 + (x[1] - 0.5) ** 2 <= 0.1111


def beta_2003(x):
    return np.stack([2 - 2 * x[0] * x[1], 5 * np.exp(x[1]) * np.cos(3 * pi * x[0])])


def f_2003(x):
    return 10 * (x[0] - np.cos(2 * pi * x[1]))


def beta_41(x):
    return np.stack([4 * x[0] ** 2 - x[1] ** 2 - 4 * x[1],
                     10 * (2 * x[0] - x[1]) * np.sin(8 * (x[0] - x[1]))])


def beta_43(x):
    return np.where(in_disk(x),
                    np.stack([-10 * (x[0] ** 2 - x[1]), 50 * np.cos(5 * pi * x[0] * x[1])]),
                    np.stack([-400 * x[1], -7 * x[0]]))


def beta_44(x):
    return np.where(in_disk(x),
                    np.stack([(x[0] ** 2 - 2 * x[1]) * x[1] ** 2,
                              1000 * (np.exp(x[0]) + 2 * x[1])]),
                    np.stack([2000 * np.cos(2 * pi * x[0] * x[1]),
                              2 * x[0] * np.sin(8 * (x[0] - x[1]))]))


def rotating(x):
    b = np.zeros_like(x)
    b[0], b[1] = 1e3 * (x[1] - 0.5), -1e3 * (x[0] - 0.5)
    return b


def one(x):
    return np.ones(x.shape[1])


# name: title, dimension, alpha, beta, f
PROBLEMS = {
    "A": ("[KXZ2003] case A", 2, 1e-3, beta_2003, f_2003),
    "B": ("[KXZ2003] case B", 2, 1e-6, beta_2003, f_2003),
    "C": ("[KXZ2003] case C", 2, lambda x: np.where(in_disk(x), 1e-3, 1e-6), beta_2003, f_2003),
    "D": ("[KXZ2003] case D", 2, lambda x: np.where(in_disk(x), 1.0, 1e-6), beta_2003, f_2003),
    "4.1": ("[KXZ2004] Example 4.1", 2, 1e-2, beta_41, one),
    "4.2": ("[KXZ2004] Example 4.2", 2, 1e-3, beta_41, one),
    "4.3": ("[KXZ2004] Example 4.3", 2, lambda x: np.where(x[0] <= 0.5, 1.0, 0.1), beta_43, one),
    "4.4": ("[KXZ2004] Example 4.4", 2, 1.0, beta_44, one),
    "square": ("rotating flow, square", 2, 1.0, rotating, one),
    "cube": ("rotating flow, cube", 3, 1.0, rotating, one),
}
LEVELS = {2: [6, 7, 8], 3: [4, 5]}  # default, for every dimension


def system(dim, level, alpha, beta, f):
    """The matrix and the right-hand side at the vertices inside the domain."""
    x, cells, codes = hazmath_py.cube_mesh(dim, level)
    A = hazmath_py.eafe(x, cells, alpha, beta)
    inside = np.flatnonzero(codes == 0)
    b = f(x[inside].T) / 2 ** (level * dim)  # lumped mass matrix
    return A[inside][:, inside], b


def multigrid(A):
    """The function r -> B r, one W-cycle."""
    B = hazmath_py.kxz(A)

    def cycle(r):
        z = np.empty(len(r))
        B.apply(np.ravel(r), z)  # z = B r
        return z

    return cycle


def gmres_history(A, b, cycle):
    """Relative residuals of GMRES, until 1e-8."""
    # preconditioned from the right, A B y = b, u = B y: these are the residuals of u
    history = [1.0]
    AB = LinearOperator(A.shape, matvec=lambda y: A @ cycle(y), dtype=float)
    y, info = gmres(AB, b, atol=0.0, restart=50, maxiter=10, callback_type="pr_norm",
                    callback=lambda r: history.append(float(r)), **{RTOL: 1e-8})
    if info != 0 or np.linalg.norm(b - A @ cycle(y)) > 1.1e-8 * np.linalg.norm(b):
        print("GMRES did not converge")
    return history


def multigrid_cycles(A, b, cycle):
    """The number of cycles of the multigrid method alone, until 1e-6."""
    norm = np.linalg.norm(b)
    u = np.zeros(len(b))
    r = b
    for k in range(1, MAX_CYCLES + 1):
        u += cycle(r)
        r = b - A @ u
        if np.linalg.norm(r) <= 1e-6 * norm:
            return k
    return None


def plot(results, file):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    columns = min(len(results), 2)
    rows = -(-len(results) // columns)
    fig, axes = plt.subplots(rows, columns, figsize=(5 * columns, 3.6 * rows), squeeze=False)
    for ax in axes.flat[len(results):]:
        ax.axis("off")
    for ax, (name, histories) in zip(axes.flat, results.items()):
        for level, history in histories.items():
            ax.semilogy(history, marker="o", markersize=3, label=f"level {level}")
        ax.set_title(PROBLEMS[name][0])
        ax.set_xlabel("GMRES iteration")
        ax.set_ylabel("relative residual")
        ax.grid(color="#eeeeee")
        ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(file, dpi=120)
    print("convergence histories in", file)


def main():
    parser = argparse.ArgumentParser(
        description="Graph matching multigrid for convection-diffusion")
    parser.add_argument("--problem", nargs="+", choices=PROBLEMS, default=list(PROBLEMS),
                        metavar="NAME", help="from " + ", ".join(PROBLEMS) + "; default: all")
    parser.add_argument("--levels", nargs="+", type=int, metavar="J",
                        help="2^J intervals on every side; default 6 7 8 in 2D and 4 5 in 3D")
    parser.add_argument("--plot", metavar="FILE", help="draw the convergence histories")
    args = parser.parse_args()
    if args.levels and min(args.levels) < 1:
        parser.error("the levels must be at least 1")

    print(f"{'':37}{'GMRES iterations':>18}{'multigrid':>11}")
    print(f"{'problem':22}{'level':>5}{'unknowns':>10}{'1e-6':>9}{'1e-8':>9}{'1e-6':>11}")
    results = {}
    for name in dict.fromkeys(args.problem):
        title, dim, alpha, beta, f = PROBLEMS[name]
        results[name] = {}
        for level in args.levels or LEVELS[dim]:
            A, b = system(dim, level, alpha, beta, f)
            cycle = multigrid(A)
            history = gmres_history(A, b, cycle)
            cycles = multigrid_cycles(A, b, cycle)
            results[name][level] = history
            first = next((k for k, r in enumerate(history) if r <= 1e-6), "-")
            print(f"{title:22}{level:5}{len(b):10}{first:>9}{len(history) - 1:9}"
                  f"{cycles or '-':>11}", flush=True)
    if args.plot:
        plot(results, args.plot)


if __name__ == "__main__":
    main()
