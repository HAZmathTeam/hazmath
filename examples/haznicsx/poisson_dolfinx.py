"""
\file examples/haznicsx/poisson_dolfinx.py
dolfinx version of examples/haznicsx/poisson.py with an explicit PETSc KSP
(no LinearProblem, no options database).

We solve

    u - div(grad(u)) = f

on the unit cube with natural boundary conditions. The preconditioner
is hazmath AMG, attached to the PETSc PC as a haznicsx.HazmathAMG context.
Outer solver is PETSc Conjugate Gradients.

Serial only: hazmath gets the whole matrix in CSR format.
Run with the python that has dolfinx, petsc4py and haznicsx:
    python3 poisson_dolfinx.py
"""
import numpy as np
from mpi4py import MPI
from petsc4py import PETSc
import ufl
from dolfinx import mesh, fem
from dolfinx.fem.petsc import assemble_matrix, assemble_vector

import haznicsx

# Function spaces, elements
msh = mesh.create_unit_cube(MPI.COMM_WORLD, 16, 16, 16)
V = fem.functionspace(msh, ("Lagrange", 1))

x = ufl.SpatialCoordinate(msh)
f = ufl.sin(ufl.pi*x[0])
u, v = ufl.TrialFunction(V), ufl.TestFunction(V)

a = fem.form(u*v*ufl.dx + ufl.dot(ufl.grad(u), ufl.grad(v))*ufl.dx)
L = fem.form(f*v*ufl.dx)

A = assemble_matrix(a)
A.assemble()
b = assemble_vector(L)
b.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)

# here we use hazmath AMG:
amgparam = haznicsx.AMGParam.from_dict({"max_levels": 10, "print_level": 10,
                                        "coarse_solver": haznicsx.SOLVER_UMFPACK})

ksp = PETSc.KSP().create(msh.comm)
ksp.setOperators(A)
ksp.setType("cg")
ksp.setTolerances(rtol=1e-10)
pc = ksp.getPC()
pc.setType("python")
pc.setPythonContext(haznicsx.HazmathAMG(amgparam))
ksp.setMonitor(lambda ksp, it, rnorm: print(f"  CG iter {it:3d}  |r| = {rnorm:.3e}"))

# solve
uh = fem.Function(V)
ksp.solve(b, uh.x.petsc_vec)
print("CG + hazmath AMG: iterations =", ksp.getIterationNumber(),
      " reason =", ksp.getConvergedReason())

# default sparse direct solver in PETSc, for comparison
lu = PETSc.KSP().create(msh.comm)
lu.setOperators(A)
lu.setType("preonly")
lu.getPC().setType("lu")
u2 = fem.Function(V)
lu.solve(b, u2.x.petsc_vec)

print("Max differences between the two solutions: ",
      np.max(np.abs(uh.x.array - u2.x.array)))

# free the PETSc solvers (and the HAZmath preconditioner) before exit
pc.destroy()
ksp.destroy()
lu.destroy()
del amgparam
