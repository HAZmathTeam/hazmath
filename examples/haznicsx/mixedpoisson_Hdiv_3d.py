"""
\file examples/haznicsx/mixedpoisson_Hdiv_3d.py
Created by Ana Budisa on 2021-09-03.
Example copyright by bitbucket.org/fenics-apps/cbc.block.
dolfinx + haznicsx (nanobind) version.

We solve

    div(sigma) = f
         sigma = - K*grad(u)

on a unit cube domain. The algebraic system to be solved can be written as

  BB^ AA [sigma u]^T = BB^ [0 b]^T,

where AA is a 2x2 block system with zero in the (2,2) block

       | A   B |
  AA = |       |,
       | C   0 |

and BB^ approximates the inverse of the block operator

       | M   0 |
  BB = |       |,
       | 0   N |

M is the Riesz map with respect to H(div) inner product and N is the
Riesz map with respect to the L^2 inner product. For M, HX div auxiliary space
preconditioner is used:

  M^ = HXDiv(M),

and for N we use AMG, i.e.

  N^ = AMG(N).

The block preconditioner is PETSc PCFIELDSPLIT (additive) on the nest
matrices; the outer solver is PETSc MINRES.

Run with the python that has dolfinx, petsc4py and haznicsx:
    python3 mixedpoisson_Hdiv_3d.py
"""
import numpy as np
from mpi4py import MPI
from petsc4py import PETSc
import ufl
from dolfinx import mesh, fem
from dolfinx.fem.petsc import (apply_lifting, assemble_matrix, assemble_vector,
                               set_bc)

import haznicsx

n = 8
# Create mesh
msh = mesh.create_unit_cube(MPI.COMM_WORLD, n, n, n)

# Define function spaces
RT = fem.functionspace(msh, ("RT", 1))
DG = fem.functionspace(msh, ("DG", 0))

# Define trial and test functions
tau, sigma = ufl.TestFunction(RT), ufl.TrialFunction(RT)
v, u = ufl.TestFunction(DG), ufl.TrialFunction(DG)

# Essential boundary y = 0, where sigma.n = g = sin(5x). The outward normal
# is (0, -1, 0), so G = (0, -sin(5x), 0) has G.n = g.
fdim = msh.topology.dim - 1
facets = mesh.locate_entities_boundary(msh, fdim, lambda x: np.isclose(x[1], 0.0))
G = fem.Function(RT)
G.interpolate(lambda x: np.vstack((np.zeros_like(x[0]), -np.sin(5.0*x[0]),
                                   np.zeros_like(x[0]))))
bcs = [fem.dirichletbc(G, fem.locate_dofs_topological(RT, fdim, facets))]

# Define source function
x = ufl.SpatialCoordinate(msh)
f = 10.0*ufl.exp(-((x[0] - 0.5)**2 + (x[1] - 0.5)**2) / 0.02)

# Define variational forms (one per block)
a11 = ufl.inner(sigma, tau) * ufl.dx
a12 = ufl.inner(ufl.div(tau), u) * ufl.dx
a21 = ufl.inner(ufl.div(sigma), v) * ufl.dx
# Add sources
L1 = ufl.inner(fem.Constant(msh, np.zeros(3)), tau) * ufl.dx
L2 = -ufl.inner(f, v) * ufl.dx

a = fem.form([[a11, a12],
              [a21, None]])
L = fem.form([L1, L2])

# Unlike in mixedpoisson.py the blocks of the preconditioner are constructed
# rather than extracted from the system
prec11 = ufl.inner(sigma, tau) * ufl.dx + ufl.inner(ufl.div(sigma), ufl.div(tau)) * ufl.dx
prec22 = ufl.inner(u, v) * ufl.dx
p = fem.form([[prec11, None],
              [None, prec22]])

# system matrix, right hand side and preconditioning matrix, with the
# boundary conditions applied symmetrically
AA = assemble_matrix(a, bcs=bcs, kind="nest")
AA.assemble()
BB = assemble_matrix(p, bcs=bcs, kind="nest")
BB.assemble()
bb = assemble_vector(L, kind="nest")
apply_lifting(bb, a, bcs=fem.bcs_by_block(fem.extract_function_spaces(a, 1), bcs))
for b_sub in bb.getNestSubVecs():
    b_sub.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
set_bc(bb, fem.bcs_by_block(fem.extract_function_spaces(L), bcs))

# Solver
ksp = PETSc.KSP().create(msh.comm)
ksp.setOperators(AA, BB)
ksp.setType("minres")
ksp.setTolerances(rtol=1e-10, max_it=500)
ksp.setMonitor(lambda ksp, it, rnorm: print(f"  MinRes iter {it:3d}  |r| = {rnorm:.3e}"))

# Define the block preconditioner
pc = ksp.getPC()
pc.setType("fieldsplit")
pc.setFieldSplitType(PETSc.PC.CompositeType.ADDITIVE)
is_sigma, is_u = BB.getNestISs()[0]
pc.setFieldSplitIS(("sigma", is_sigma), ("u", is_u))
pc.setUp()
ksp_sigma, ksp_u = pc.getFieldSplitSubKSP()

# We invert the blocks by tailored multigrid method
params = haznicsx.AMGParam.from_dict({"max_levels": 10,
                                      # "print_level": 10,
                                      })
ksp_sigma.setType("preonly")
pc_sigma = ksp_sigma.getPC()
pc_sigma.setType("python")
pc_sigma.setPythonContext(
    haznicsx.HazmathHXDiv(*haznicsx.hx_div_operators(RT), param=params))
ksp_u.setType("preonly")
pc_u = ksp_u.getPC()
pc_u.setType("python")
pc_u.setPythonContext(haznicsx.HazmathAMG(params))

# =====================
# Solve the system
xx = bb.duplicate()
ksp.solve(bb, xx)
# =====================
print("MinRes: iterations =", ksp.getIterationNumber(),
      " reason =", ksp.getConvergedReason())

Sigma, U = xx.getNestSubVecs()

# Print norms that can be compared with those reported by demo-parallelmixedpoisson
print(('norm Sigma:', Sigma.norm()))
print(('norm U    :', U.norm()))

# free the PETSc objects (and the HAZmath preconditioners) before exit
for obj in (pc_sigma, pc_u, ksp_sigma, ksp_u, pc, ksp, AA, BB, bb, xx):
    obj.destroy()
del params
