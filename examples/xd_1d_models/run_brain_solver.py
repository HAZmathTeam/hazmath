r"""
\file examples/xd_1d_models/run_brain_solver.py

Solves the 3D-1D problem of assemble_3d1d.py by CG. The preconditioner is one V-cycle
of the metric AMG of

    A. Budisa, X. Hu, M. Kuchta, K.-A. Mardal, L. T. Zikatanov, Algebraic
    multigrid methods for metric-perturbed coupled problems, SIAM J. Sci.
    Comput. 46 (2024), A1461-A1486, doi:10.1137/23M1572076

with classical coarsening of the tissue and of the network separately, and the
Schwarz smoother on every level. To reduce the number of blocks, from the third level
on the block of a network unknown is used only if the unknown is in no earlier block,
see haznicsx.metric_amg. There is no flow of the tissue pressure u through the
boundary of the box; with --dirichlet u is given there, see assemble_3d1d.py.

    python3 run_brain_solver.py --zip All_files.zip [--gamma 0.014 1 1e2]

does everything: it takes the network from the published dataset (see
get_brain_network.py), makes the mesh of the tissue with HAZmath, assembles and
solves. The network and the mesh are only in memory. A tetrahedron has at most
one vertex of the network, so the tissue has more vertices than the network. With
--spacing 20 there are fewer points on the vessels and the problem is smaller, for a
quick test.

The parameter gamma of the coupling is LP l/KAPPA = 0.014 for the measured conductivities,
see assemble_3d1d.py. The default is this value times 1, 1e2, 1e4, 1e6. CG stops
when (Br, r)^(1/2), with the preconditioner B, is reduced by the factor rtol.

Needs haznicsx, see ../haznicsx/README.md; the mesh is made by its mesh_around_points.

Created 20261222 (ltz with the help of Claude (Anthropic))
"""
import argparse
import pathlib
import time

import numpy as np
from scipy.linalg import eigh_tridiagonal

import haznicsx
from assemble_3d1d import Problem, scaled
from get_brain_network import WANTED, network, read_sections

PARAM = {"AMG_type": haznicsx.C_AMG, "cycle_type": haznicsx.V_CYCLE,
         "presmooth_iter": 1, "postsmooth_iter": 1, "max_levels": 20, "coarse_dof": 200,
         "smoother": haznicsx.SMOOTHER_GS, "coarse_solver": haznicsx.SOLVER_UMFPACK,
         "Schwarz_levels": 20, "Schwarz_type": haznicsx.SCHWARZ_SYMMETRIC,
         "Schwarz_blksolver": haznicsx.SOLVER_UMFPACK, "print_level": haznicsx.PRINT_MIN}


MAX_LEVELS = 45  # of the refinement of the mesh
HERE = pathlib.Path(__file__).resolve().parent


def network_mesh(net):
    """The vertices of the network, its segments and their radii."""
    count, seg = net["points"], net["vessels"]
    # network: the vertices, and then the inner points of the vessels
    first = np.cumsum(count) - count
    inner = np.ones(count.sum(), dtype=bool)
    inner[first] = inner[first + count - 1] = False
    nv = len(net["vertices"])
    y = np.concatenate((net["vertices"], net["coordinates"][inner]))
    number = np.empty(len(inner), dtype=np.int64)
    number[inner] = nv + np.arange(inner.sum())
    number[first], number[first + count - 1] = seg[:, 0], seg[:, 1]
    start = np.ones(len(inner), dtype=bool)
    start[first + count - 1] = False
    start = np.flatnonzero(start)
    segs = np.stack((number[start], number[start + 1]), axis=1)
    return y, segs, np.repeat(net["radius"], count - 1)


def make_mesh(net, max_points=1):
    """The meshes of the tissue and of the network, as from assemble_3d1d.read_meshes."""
    y, segs, radius = network_mesh(net)
    # tissue: at most max_points vertices of the network in a tetrahedron, or MAX_LEVELS refinements
    x, tets = haznicsx.mesh_around_points(y, max_points, max_levels=MAX_LEVELS, print_level=haznicsx.PRINT_MIN)
    return scaled(x, tets, y, segs, radius)


def solve(M, b, pc, rtol, maxit):
    """CG; returns the solution, the iterations, the reduction of (Br, r)^(1/2), and an
    estimate of the condition number of BM: from the extreme eigenvalues of the Lanczos
    matrix, which is made of the coefficients of CG."""
    x, r, z = np.zeros_like(b), b.copy(), np.zeros_like(b)
    pc.apply(r, z)
    d, rz, its = z.copy(), r @ z, 0
    first, res = np.sqrt(rz), 1.
    alphas, betas = [], []
    print("  it   residual     factor", flush=True)
    while its < maxit and res > rtol:
        q = M @ d
        alpha = rz/(d @ q)
        x += alpha*d
        r -= alpha*q
        z[:] = 0
        pc.apply(r, z)
        rz, old = r @ z, rz
        if not rz >= 0:
            raise ArithmeticError("the preconditioner is not positive definite")
        d = z + (rz/old)*d
        alphas.append(alpha)
        betas.append(rz/old)
        its += 1
        old, res = res, np.sqrt(rz)/first
        print(f"{its:4d}  {res:.4e}  {res/old:.4f}", flush=True)
    a, b = np.array(alphas), np.array(betas)
    diagonal = 1/a
    diagonal[1:] += b[:-1]/a[:-1]
    ev = eigh_tridiagonal(diagonal, np.sqrt(b[:-1])/a[:-1], eigvals_only=True)
    return x, its, res, ev[-1]/ev[0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--zip", default=HERE/"input/brain_data/All_files.zip",
                        help="All_files.zip of the dataset, see get_brain_network.py (default: %(default)s)")
    parser.add_argument("--spacing", type=float, default=0., help="minimal distance of points on a vessel (micrometers)")
    parser.add_argument("--max-points", type=int, default=1,
                        help="largest number of vertices of the network in a tetrahedron (default: %(default)s)")
    parser.add_argument("--gamma", type=float, nargs="+", help="default: the measured value 0.014 times 1, 1e2, 1e4, 1e6")
    parser.add_argument("--dirichlet", action="store_true",
                        help="u given on the boundary of the box, instead of no flow through it")
    parser.add_argument("--save", metavar="DIR", help="save the last solution for every gamma in DIR/flow_<gamma>.npz")
    parser.add_argument("--rtol", type=float, default=1e-6)
    parser.add_argument("--maxit", type=int, default=500)
    op = parser.parse_args()

    net = network(read_sections(op.zip, "figure", WANTED), op.spacing)
    pb = Problem(make_mesh(net, op.max_points), net, dirichlet=op.dirichlet)
    print(f"{pb.n0} unknowns of u, {pb.n1} unknowns of p", flush=True)
    for gamma in op.gamma or [pb.gamma*c for c in (1., 1e2, 1e4, 1e6)]:
        print(f"{time.strftime('%H:%M:%S')} gamma {gamma:.1e}: setup", flush=True)
        M, b = pb.matrix(gamma)
        t = time.time()
        pc = haznicsx.metric_amg(haznicsx.csr_from_scipy(M), param=haznicsx.AMGParam.from_dict(PARAM), n0=pb.n0)
        setup = time.time() - t
        print(f"{time.strftime('%H:%M:%S')} setup done, CG:", flush=True)
        t = time.time()
        z, its, res, cond = solve(M, b, pc, op.rtol, op.maxit)
        print(f"RESULT gamma {gamma:.1e}: {its} iterations, condition number {cond:.2f}, residual {res:.1e}, "
              f"setup {setup:.1f} s, solve {time.time() - t:.1f} s", flush=True)
        print("FLOW " + ", ".join(f"{k} {v:.4g}" for k, v in pb.check(z, gamma).items()), flush=True)
        del pc
        if op.save:
            u, p = pb.split(z)
            np.savez(f"{op.save}/flow_{gamma:.1e}.npz", u=u, p=p, gamma=gamma, pmin=pb.pmin, pmax=pb.pmax)
