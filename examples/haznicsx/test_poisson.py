"""
\file examples/haznicsx/test_poisson.py
dolfinx + haznicsx (nanobind) version.

Compares CG preconditioned by HAZmath AMG (haznicsx.HazmathAMG) with CG
preconditioned by hypre BoomerAMG (PETSc), for

    u - div(grad(u)) = sin(pi*x)

with P1 elements on a sequence of uniformly refined unit squares or cubes.
Prints the number of dofs, iterations and setup/solve times, and writes them
to results.txt.

Run with the python that has dolfinx, petsc4py (with hypre) and haznicsx:
    python3 test_poisson.py -dim 3 -N 8 -refine 5
"""
import argparse
import time

import numpy as np
from mpi4py import MPI
from petsc4py import PETSc
import ufl
from dolfinx import mesh, fem, io
from dolfinx.fem.petsc import assemble_matrix, assemble_vector

import haznicsx

parser = argparse.ArgumentParser()
parser.add_argument('-dim', default=3, choices=(2, 3), type=int)  # dimension of the problem
parser.add_argument('-N', default=8, type=int)  # n for unit square/cube mesh
parser.add_argument('-refine', default=5, type=int)  # number of refinements (starts from N and goes 2*N, 4*N, 8*N, etc)
args = parser.parse_args()

results_haz = {'ndof': {}, 'iter': {}, 'Tsetup': {}, 'Tsolve': {}, 'Ttotal': {}}
results_petsc = {'ndof': {}, 'iter': {}, 'Tsetup': {}, 'Tsolve': {}, 'Ttotal': {}}

if args.dim < 3:
    # choose some other parameters
    params_haz = {}
    params_petsc = {}
else:
    # choices for hazmath AMG parameters
    params_haz = {
        "print_level": 2,              # (0, 1, 2, 4, 8, 10), 0 - print nothing, 10 - print everything
        "AMG_type": haznicsx.UA_AMG,    # (UA, SA) + _AMG
        "cycle_type": haznicsx.NL_AMLI_CYCLE,  # (V, W, AMLI, NL_AMLI, ADD) + _CYCLE
        # "max_levels": 10,
        # "maxit": 1,
        # "tol": 1E-6,
        # "amli_degree": 2,             # Degree of amli polynomials
        # "nl_amli_krylov_type": 4,     # krylov method of nonlinear amli cycle (4 - FGMRES)
        "smoother": haznicsx.SMOOTHER_GS,  # SMOOTHER_ + (JACOBI, GS, SGS, CG, SOR, SSOR, GSOR, SGSOR, L1DIAG, FJACOBI, FGS, FSGS)
        # "relaxation": 1.0,            # Relaxation in the smoother
        # "presmooth_iter": 1,
        # "postsmooth_iter": 1,
        # "polynomial_degree": 2,
        # "coarse_dof": 10000,
        "coarse_solver": haznicsx.SOLVER_UMFPACK,  # (32 = SOLVER_UMFPACK, 0 = ITERATIVE)
        # "coarse_scaling": 1,          # (OFF = 0, ON = 1)
        # "fpwr": 1.0,                  # fractional power (only in fractional AMG)
        "aggregation_type": haznicsx.VMB,  # (VMB, HEC, HEM)
        "strong_coupled": 0.0,       # threshold
        "max_aggregation": 100,
        # "tentative_smooth": 0.67,     # Set the relaxation weight for a particular level
        # "smooth_filter": 1,        # (OFF = 0, ON = 1)
        # "Schwarz_levels": 0,          # number for levels for Schwarz smoother
        # "Schwarz_mmsize": 200,
        # "Schwarz_maxlvl": 3,
        # "Schwarz_type": 1,            # (SCHWARZ_FORWARD = 1, SCHWARZ_BACKWARD = 2, SCHWARZ_SYMMETRIC = 3)
        # "Schwarz_blksolver": 0,       # type of Schwarz block solver, 0 - iterative
        # "damping_param": 0.0,
    }

    # choices for hypre parameters
    params_petsc = {
        "pc_hypre_boomeramg_cycle_type": "W",  # (V,W)
        # "pc_hypre_boomeramg_max_levels": 25,
        "pc_hypre_boomeramg_truncfactor": 0.3,       # Truncation factor for interpolation (between 0 and 1)
        "pc_hypre_boomeramg_agg_nl": 2,              # Number of levels of aggressive coarsening (0-1 for 2d, 2-5 for 3d)
        "pc_hypre_boomeramg_strong_threshold": 0.5,  # .25 for 2d and .5 for 3d, threshold for being strongly connected
        "pc_hypre_boomeramg_coarsen_type": "HMIS",   # (Ruge-Stueben, modifiedRuge-Stueben, Falgout, PMIS, HMIS)
        "pc_hypre_boomeramg_interp_type": "ext+i-cc",  # (classical, direct, multipass, multipass-wts, ext+i, ext+i-cc, standard, standard-wts, FF, FF1)
        "pc_hypre_boomeramg_print_statistics": 0,
        "pc_hypre_boomeramg_print_debug": 0,
    }


def make_ksp(A, comm, prefix, options):
    """CG with relative tolerance 1e-6; the PC is set by the caller."""
    opts = PETSc.Options()
    for key, value in options.items():
        opts[prefix + key] = value
    ksp = PETSc.KSP().create(comm)
    ksp.setOptionsPrefix(prefix)
    ksp.setOperators(A)
    ksp.setType("cg")
    ksp.setTolerances(rtol=1e-6, max_it=1000)
    ksp.setMonitor(lambda ksp, it, rnorm: print(f"  CG iter {it:3d}  |r| = {rnorm:.3e}")
                   if it % 10 == 0 else None)
    return ksp


def solve(ksp, b, x, results, i):
    """Set up the preconditioner and solve, with timings."""
    t0 = time.perf_counter()
    ksp.setUp()
    t1 = time.perf_counter()
    ksp.solve(b, x)
    t2 = time.perf_counter()
    results['iter'][i] = ksp.getIterationNumber()
    results['Tsetup'][i] = t1 - t0
    results['Tsolve'][i] = t2 - t1
    results['Ttotal'][i] = t2 - t0


for i in range(args.refine):
    n = args.N * 2**i
    msh = {2: mesh.create_unit_square,
           3: mesh.create_unit_cube}[args.dim](MPI.COMM_WORLD, *(n, )*args.dim)

    V = fem.functionspace(msh, ("Lagrange", 1))

    results_haz['ndof'][i] = V.dofmap.index_map.size_global
    results_petsc['ndof'][i] = V.dofmap.index_map.size_global

    x = ufl.SpatialCoordinate(msh)
    f = ufl.sin(ufl.pi*x[0])
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)

    a = fem.form(u*v*ufl.dx + ufl.dot(ufl.grad(u), ufl.grad(v))*ufl.dx)
    L = fem.form(f*v*ufl.dx)

    A = assemble_matrix(a)
    A.assemble()
    b = assemble_vector(L)
    b.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)

    # setup solvers
    # from hazmath preconds
    ksp_haz = make_ksp(A, msh.comm, "haz_", {})
    ksp_haz.getPC().setType("python")
    ksp_haz.getPC().setPythonContext(
        haznicsx.HazmathAMG(haznicsx.AMGParam.from_dict(params_haz)))
    # from petsc/hypre
    ksp_petsc = make_ksp(A, msh.comm, "hypre_", params_petsc)
    ksp_petsc.getPC().setType("hypre")
    ksp_petsc.getPC().setHYPREType("boomeramg")
    ksp_petsc.setFromOptions()

    # solve
    u1 = fem.Function(V)
    u2 = fem.Function(V)
    print("hazmath" + "*" * 70)
    solve(ksp_haz, b, u1.x.petsc_vec, results_haz, i)
    print("hypre" + "*" * 70)
    solve(ksp_petsc, b, u2.x.petsc_vec, results_petsc, i)

    # plot results
    with io.VTKFile(msh.comm, "solution.pvd", "w") as file:
        file.write_function(u1)

    ksp_haz.getPC().destroy()
    ksp_haz.destroy()
    ksp_petsc.destroy()
    A.destroy()
    b.destroy()

print(results_haz)
print(results_petsc)
# save results to file

with open('results.txt', 'w') as file:
    file.write('--------------- hazmath ---------------\n')
    row = r'%s \\' + '\n'
    keyz = results_haz.keys()
    for i in range(args.refine):
        res = [results_haz[key][i] for key in keyz]
        file.write(row % (' & '.join(map(str, res))))
    file.write("---------------------------------------\n")

    file.write('\n--------------- hypre ---------------\n')
    keyz = results_petsc.keys()
    for i in range(args.refine):
        res = [results_petsc[key][i] for key in keyz]
        file.write(row % (' & '.join(map(str, res))))
    file.write("---------------------------------------\n")
