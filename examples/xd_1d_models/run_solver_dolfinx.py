r"""
\file examples/xd_1d_models/run_solver_dolfinx.py
dolfinx version of run_solver.py for the 2d problem: the system in
input/1d_matrices_2d is assembled here, and solved with PETSc CG and the
hazmath metric AMG (haznicsx.HazmathMetricAMG).

We solve two coupled equations on the unit square,

    -2*div(grad(u)) + u - p = f1
    -3*div(grad(p)) + p - u = f2

with u and p given on x=0 and x=1, and the fluxes given on y=0 and y=1. The
exact solution is u = cos(pi*(x+y)), p = sin(pi*(x-y)).

The preconditioner is AMG for the whole matrix with an overlapping Schwarz
smoother on the finest level. Its blocks are around a maximal independent set
of all unknowns, as in run_solver.py, or around the unknowns of p. The AMG
parameters are the ones in input/solver.input.

Serial only: hazmath gets the whole matrix in CSR format.
Run with the python that has dolfinx, petsc4py and haznicsx:
    python3 run_solver_dolfinx.py [-n 32]
"""
import argparse

import numpy as np
from mpi4py import MPI
from petsc4py import PETSc
import ufl
from dolfinx import mesh, fem
from dolfinx.fem.petsc import LinearProblem

import haznicsx


def problem(n):
    """The forms, the boundary conditions and the exact solution on an n x n mesh."""
    msh = mesh.create_unit_square(MPI.COMM_WORLD, n, n)
    V, Q = (fem.functionspace(msh, ("Lagrange", 1)) for _ in range(2))
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    p, q = ufl.TrialFunction(Q), ufl.TestFunction(Q)

    x = ufl.SpatialCoordinate(msh)
    u_ex = ufl.cos(ufl.pi*(x[0] + x[1]))
    p_ex = ufl.sin(ufl.pi*(x[0] - x[1]))
    f1 = -2*ufl.div(ufl.grad(u_ex)) + u_ex - p_ex
    f2 = -3*ufl.div(ufl.grad(p_ex)) + p_ex - u_ex
    nrm = ufl.FacetNormal(msh)
    dx, ds = ufl.dx(degree=8), ufl.ds(degree=8)

    a = [[2*ufl.inner(ufl.grad(u), ufl.grad(v))*ufl.dx + u*v*ufl.dx, -p*v*ufl.dx],
         [-u*q*ufl.dx, 3*ufl.inner(ufl.grad(p), ufl.grad(q))*ufl.dx + p*q*ufl.dx]]
    # the boundary integrals only matter on y=0 and y=1
    L = [f1*v*dx + 2*ufl.dot(ufl.grad(u_ex), nrm)*v*ds,
         f2*q*dx + 3*ufl.dot(ufl.grad(p_ex), nrm)*q*ds]

    bcs = []
    for W, w_ex in ((V, u_ex), (Q, p_ex)):
        g = fem.Function(W)
        g.interpolate(fem.Expression(w_ex, W.element.interpolation_points))
        dofs = fem.locate_dofs_geometrical(
            W, lambda x: np.isclose(x[0], 0) | np.isclose(x[0], 1))
        bcs.append(fem.dirichletbc(g, dofs))
    return (V, Q), a, L, bcs, (u_ex, p_ex)


# the parameters in input/solver.input
amgparam = haznicsx.AMGParam.from_dict({
    "AMG_type": haznicsx.SA_AMG, "cycle_type": haznicsx.V_CYCLE,
    "max_levels": 30, "coarse_dof": 300,
    "smoother": haznicsx.SMOOTHER_GS, "presmooth_iter": 1, "postsmooth_iter": 1,
    "coarse_solver": haznicsx.SOLVER_UMFPACK,
    "aggregation_type": haznicsx.VMB, "strong_coupled": 0.0, "max_aggregation": 20,
    "Schwarz_levels": 1, "Schwarz_maxlvl": 2, "Schwarz_mmsize": 200,
    "Schwarz_type": haznicsx.SCHWARZ_SYMMETRIC,
    "Schwarz_blksolver": haznicsx.SOLVER_UMFPACK})


def solve(n, interface_is_p, rtol=1e-6):
    """Assemble and solve; returns the solver, the solution and the errors."""
    (V, Q), a, L, bcs, exact = problem(n)
    lp = LinearProblem(a, L, bcs=bcs, kind="mpi", petsc_options_prefix="xd_1d_",
                       petsc_options={"ksp_type": "cg", "ksp_rtol": rtol, "ksp_max_it": 500,
                                      "ksp_norm_type": "unpreconditioned",
                                      "ksp_error_if_not_converged": True})
    # numbering of the whole system: first u, then p
    nu, np_ = (W.dofmap.index_map.size_global for W in (V, Q))
    interface_dofs = np.arange(nu, nu + np_) if interface_is_p else None
    pc = lp.solver.getPC()
    pc.setType("python")
    pc.setPythonContext(haznicsx.HazmathMetricAMG(interface_dofs, amgparam))
    wh = lp.solve()
    errors = [np.sqrt(fem.assemble_scalar(fem.form((w - w_ex)**2*ufl.dx(degree=8))))
              for w, w_ex in zip(wh, exact)]
    return lp, wh, errors


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-n", type=int, default=32, help="the mesh is n x n squares")
    n = parser.parse_args().n
    for name, interface_is_p in (("all unknowns", False), ("the unknowns of p", True)):
        lp, wh, errors = solve(n, interface_is_p)
        print(f"Schwarz blocks around {name}: size {lp.A.getSize()[0]}, "
              f"CG + metric AMG iterations = {lp.solver.getIterationNumber()}, "
              f"L2 errors: u {errors[0]:.2e}, p {errors[1]:.2e}")
        # free the PETSc solver (and the HAZmath preconditioner) before exit
        lp.solver.destroy()
        del lp
