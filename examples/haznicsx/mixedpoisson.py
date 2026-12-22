"""
\file examples/haznicsx/mixedpoisson.py
Created by Ana Budisa on 2021-08-30.
Example copyright by bitbucket.org/fenics-apps/cbc.block.
dolfinx + haznicsx (nanobind) version.

We solve

    div(sigma) = f
         sigma = - K*grad(u)

on a unit square domain. The algebraic system to be solved can be written as

  BB^ AA [sigma u]^T = BB^ [0 b]^T,

where AA is a 2x2 block system with zero in the (2,2) block

       | A   B |
  AA = |       |,
       | C   0 |

and BB^ approximates the inverse of the block operator

       | A   0 |
  BB = |       |,
       | 0   L |

where L is the Laplace operator. Since the DG(0) approximation of L is zero, we
calculate it instead as L = C*B. For A, the HAZmath UA-AMG is used:

  A^ = AMG(A)

For L, we use an inner iterative solver:

  L^ = Richardson(L, scale=omega, iter=40),

with omega = 1/|L|_inf. In cbc.block the scale was 0.5; with the dolfinx BDM
basis (integral moment degrees of freedom) the largest eigenvalue of L is
about 6, and Richardson converges only for omega < 2/lambda_max. Since L is
symmetric, lambda_max <= |L|_inf (Gershgorin).

The block preconditioner is PETSc PCFIELDSPLIT (additive) on the nest
matrices; the outer solver is PETSc MINRES.

Run with the python that has dolfinx, petsc4py and haznicsx:
    python3 mixedpoisson.py
"""
import numpy as np
from mpi4py import MPI
from petsc4py import PETSc
import ufl
from dolfinx import mesh, fem
from dolfinx.fem.petsc import (apply_lifting, assemble_matrix, assemble_vector,
                               set_bc)

import haznicsx

# Create mesh
msh = mesh.create_unit_square(MPI.COMM_WORLD, 32, 32)

# Define function spaces
BDM = fem.functionspace(msh, ("BDM", 1))
DG = fem.functionspace(msh, ("DG", 0))

# Define trial and test functions
tau, sigma = ufl.TestFunction(BDM), ufl.TrialFunction(BDM)
v, u = ufl.TestFunction(DG), ufl.TrialFunction(DG)

# Essential boundary y = 0 and y = 1, where sigma.n = g = sin(5x).
# The outward normal is (0, -1) on y = 0 and (0, 1) on y = 1, so
# G = (0, (2y - 1) sin(5x)) has G.n = g on both.
fdim = msh.topology.dim - 1
facets = mesh.locate_entities_boundary(
    msh, fdim, lambda x: np.isclose(x[1], 0.0) | np.isclose(x[1], 1.0))
G = fem.Function(BDM)
G.interpolate(lambda x: np.vstack((np.zeros_like(x[0]),
                                   (2.0*x[1] - 1.0)*np.sin(5.0*x[0]))))
bcs = [fem.dirichletbc(G, fem.locate_dofs_topological(BDM, fdim, facets))]

# Define source function
x = ufl.SpatialCoordinate(msh)
f = 10.0*ufl.exp(-((x[0] - 0.5)**2 + (x[1] - 0.5)**2) / 0.02)

# Define variational forms
a11 = ufl.dot(sigma, tau) * ufl.dx
a12 = ufl.div(tau) * u * ufl.dx
a21 = ufl.div(sigma) * v * ufl.dx
L1 = ufl.dot(fem.Constant(msh, np.zeros(2)), tau) * ufl.dx
L2 = - f * v * ufl.dx

a = fem.form([[a11, a12],
              [a21, None]])
L = fem.form([L1, L2])

# Assemble the nest matrix and vector; the boundary conditions are applied
# symmetrically (rows and columns of the constrained dofs)
AA = assemble_matrix(a, bcs=bcs, kind="nest")
AA.assemble()
bb = assemble_vector(L, kind="nest")
apply_lifting(bb, a, bcs=fem.bcs_by_block(fem.extract_function_spaces(a, 1), bcs))
for b_sub in bb.getNestSubVecs():
    b_sub.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
set_bc(bb, fem.bcs_by_block(fem.extract_function_spaces(L), bcs))

# Extract the individual submatrices
A = AA.getNestSubMatrix(0, 0)
B = AA.getNestSubMatrix(0, 1)
C = AA.getNestSubMatrix(1, 0)

# L = C*B (sparse product) and the block diagonal preconditioning matrix
Lmat = C.matMult(B)
PP = PETSc.Mat().createNest([[A, None], [None, Lmat]], comm=msh.comm)
PP.assemble()

# Use MinRes as outer solver
ksp = PETSc.KSP().create(msh.comm)
ksp.setOperators(AA, PP)
ksp.setType("minres")
ksp.setTolerances(rtol=1e-8, max_it=500)
ksp.setMonitor(lambda ksp, it, rnorm: print(f"  MinRes iter {it:3d}  |r| = {rnorm:.3e}"))

# Define the block preconditioner
pc = ksp.getPC()
pc.setType("fieldsplit")
pc.setFieldSplitType(PETSc.PC.CompositeType.ADDITIVE)
is_sigma, is_u = PP.getNestISs()[0]
pc.setFieldSplitIS(("sigma", is_sigma), ("u", is_u))
pc.setUp()
ksp_sigma, ksp_u = pc.getFieldSplitSubKSP()

# hazmath UA-AMG for A
ksp_sigma.setType("preonly")
pc_sigma = ksp_sigma.getPC()
pc_sigma.setType("python")
amg_param = haznicsx.AMGParam.from_dict({"max_levels": 10, "print_level": 0,
                                         "coarse_solver": haznicsx.SOLVER_UMFPACK})
pc_sigma.setPythonContext(haznicsx.HazmathAMG(amg_param))

# an approximate inverse of L = C*B: 40 Richardson iterations with
# scale 1.5/|L|_inf (they converge for any scale below 2/|L|_inf)
omega = 1.5 / Lmat.norm(PETSc.NormType.INFINITY)
ksp_u.setType("richardson")
PETSc.Options()[ksp_u.getOptionsPrefix() + "ksp_richardson_scale"] = omega
ksp_u.setFromOptions()
ksp_u.setTolerances(rtol=0.0, atol=0.0, max_it=40)
ksp_u.setNormType(PETSc.KSP.NormType.NONE)
ksp_u.getPC().setType("none")

# =====================
# Solve the system
xx = bb.duplicate()
ksp.solve(bb, xx)
# =====================
print("MinRes: iterations =", ksp.getIterationNumber(),
      " reason =", ksp.getConvergedReason())

Sigma, U = xx.getNestSubVecs()

print(('norm Sigma:', Sigma.norm()))
print(('norm U    :', U.norm()))

# Check against a sparse direct solve of the same system. (The norms from
# legacy dolfin, 1.213 and 6.716, are not comparable for Sigma: dolfinx's BDM
# degrees of freedom are integral moments, not point values.)
AA_aij = AA.convert("aij")
lu = PETSc.KSP().create(msh.comm)
lu.setOperators(AA_aij)
lu.setType("preonly")
lu.getPC().setType("lu")
lu.getPC().setFactorSolverType("mumps")
x_lu = AA_aij.createVecRight()
b_flat = AA_aij.createVecLeft()
b_flat.setArray(np.concatenate([b_sub.getArray() for b_sub in bb.getNestSubVecs()]))
lu.solve(b_flat, x_lu)
x_flat = np.concatenate([x_sub.getArray() for x_sub in xx.getNestSubVecs()])
err = np.linalg.norm(x_flat - x_lu.getArray()) / np.linalg.norm(x_lu.getArray())
print("relative difference from the direct solution:", err)
if err > 1e-5:
    raise RuntimeError("Wrong solution -- please check!")

# free the PETSc objects (and the HAZmath preconditioner) before exit
for obj in (pc_sigma, ksp_sigma, ksp_u, pc, ksp, PP, Lmat, AA, bb, xx,
            lu, AA_aij, x_lu, b_flat):
    obj.destroy()
del amg_param
