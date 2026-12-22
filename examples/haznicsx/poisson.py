"""
\file examples/haznicsx/poisson.py
Created by Ana Budisa on 2021-08-30.
Example copyright by bitbucket.org/fenics-apps/cbc.block.
dolfinx + haznicsx (nanobind) version.

We solve

    u - div(grad(u)) = f

on the unit cube with natural boundary conditions. The preconditioner for
this system is HAZmath AMG (haznicsx.HazmathAMG, chosen through the PETSc
options). Outer solver is Conjugate Gradients.

Run with the python that has dolfinx, petsc4py and haznicsx:
    python3 poisson.py
"""
import numpy as np
from mpi4py import MPI
import ufl
from dolfinx import mesh, fem
from dolfinx.fem.petsc import LinearProblem

import haznicsx  # noqa: F401  (pc_python_type haznicsx.HazmathAMG)

# Function spaces, elements
msh = mesh.create_unit_cube(MPI.COMM_WORLD, 16, 16, 16)
V = fem.functionspace(msh, ("Lagrange", 1))

x = ufl.SpatialCoordinate(msh)
f = ufl.sin(ufl.pi * x[0])
u, v = ufl.TrialFunction(V), ufl.TestFunction(V)

a = u * v * ufl.dx + ufl.dot(ufl.grad(u), ufl.grad(v)) * ufl.dx
L = f * v * ufl.dx

# here we use hazmath AMG; every AMGParam field is -pc_hazmath_<field>
problem = LinearProblem(
    a,
    L,
    petsc_options_prefix="poisson_",
    petsc_options={
        "ksp_type": "cg",
        "ksp_rtol": 1e-10,
        "ksp_monitor": None,
        "pc_type": "python",
        "pc_python_type": "haznicsx.HazmathAMG",
        "pc_hazmath_max_levels": 10,
        "pc_hazmath_print_level": 10,
        "pc_hazmath_coarse_solver": "umfpack",
    },
)
uh = problem.solve()
print("CG + hazmath AMG: iterations =", problem.solver.getIterationNumber(),
      " reason =", problem.solver.getConvergedReason())

# default sparse direct solver in PETSc, for comparison
direct = LinearProblem(
    a,
    L,
    petsc_options_prefix="poisson_lu_",
    petsc_options={"ksp_type": "preonly", "pc_type": "lu"},
)
u2 = direct.solve()

print("Max differences between the two solutions: ",
      np.max(np.abs(uh.x.array - u2.x.array)))

# free the PETSc solver (and the HAZmath preconditioner it holds) before exit
problem.solver.destroy()
