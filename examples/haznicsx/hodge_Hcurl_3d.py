"""
\file examples/haznicsx/hodge_Hcurl_3d.py
Created by Ana Budisa on 2021-09-03.
Example copyright by bitbucket.org/fenics-apps/cbc.block.
dolfinx + haznicsx (nanobind) version.

This demo shows the use of a non-trivial block preconditioner for the Hodge
equations namely the curl-curl auxiliary space preconditioner is employed
for the Schur complement . It is adapted from the code described in the block
preconditioning chapter of the FENiCS book, by Kent-Andre Mardal <kent-and@simula.no>.

The block structure is as follows,

       | A   B |
  AA = |       |,
       | C  -D |

where C=B' and D is positive definite; hence, the system as a whole is
symmetric indefinite.

The block preconditioner is based on an approximation of the Riesz mapping
with respect to H(curl) inner product (L) and L2 inner product (S):

        | L  0 |
  BB^ = |      |,
        | 0  S |

For L we use HXCurl auxiliary space preconditioner, i.e.

  L^ = HXCurl(L),

and for S we use AMG, i.e.

  S^ = AMG(S).

The block preconditioner is PETSc PCFIELDSPLIT (additive) on the nest
matrices; the outer solver is PETSc MINRES.

Run with the python that has dolfinx, petsc4py and haznicsx:
    python3 hodge_Hcurl_3d.py [N=6]
"""
import sys

import numpy as np
from mpi4py import MPI
from petsc4py import PETSc
import ufl
from dolfinx import mesh, fem
from dolfinx.fem.petsc import assemble_matrix, assemble_vector

import haznicsx

N = 8  # problem size ( n x n x n mesh of a cube)

# Parse command-line arguments like "N=6"
for s in sys.argv[1:]:
    exec(s)

msh = mesh.create_unit_cube(MPI.COMM_WORLD, N, N, N)

V = fem.functionspace(msh, ("N1curl", 1))
Q = fem.functionspace(msh, ("Lagrange", 1))

v, u = ufl.TestFunction(V), ufl.TrialFunction(V)
q, p = ufl.TestFunction(Q), ufl.TrialFunction(Q)
dx = ufl.dx

# Variational form
a = ufl.inner(ufl.curl(v), ufl.curl(u)) * dx
m = ufl.inner(u, v) * dx

# system matrix
AA = assemble_matrix(fem.form([[a, ufl.inner(ufl.grad(p), v) * dx],
                               [ufl.inner(ufl.grad(q), u) * dx, -ufl.inner(p, q) * dx]]),
                     kind="nest")
AA.assemble()

# For the preconditioner: F = H(curl) and E = H1 inner products
BB = assemble_matrix(fem.form([[a + m, None],
                               [None, ufl.inner(p, q) * dx
                                + ufl.inner(ufl.grad(p), ufl.grad(q)) * dx]]),
                     kind="nest")
BB.assemble()

# right hand side
gdim = msh.geometry.dim
bb = assemble_vector(fem.form([ufl.inner(v, fem.Constant(msh, np.ones(gdim))) * dx,
                               ufl.inner(q, fem.Constant(msh, 2.0)) * dx]),
                     kind="nest")
for b_sub in bb.getNestSubVecs():
    b_sub.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)

# parameters for the AMG in the preconditioner
params = haznicsx.AMGParam.from_dict({
    "maxit": 1,
    "cycle_type": haznicsx.W_CYCLE,
    "smoother": haznicsx.SMOOTHER_GS,
    "coarse_dof": 50,
    "aggregation_type": haznicsx.HEC,  # (VMB, HEC, HEM)
    "strong_coupled": 0.05,
    # "max_levels": 10,
    # "print_level": 10,
})

# solver
ksp = PETSc.KSP().create(msh.comm)
ksp.setOperators(AA, BB)
ksp.setType("minres")
ksp.setTolerances(rtol=1e-9, max_it=200)
ksp.setMonitor(lambda ksp, it, rnorm: print(f"  MinRes iter {it:3d}  |r| = {rnorm:.3e}"))

pc = ksp.getPC()
pc.setType("fieldsplit")
pc.setFieldSplitType(PETSc.PC.CompositeType.ADDITIVE)
is_u, is_p = BB.getNestISs()[0]
pc.setFieldSplitIS(("u", is_u), ("p", is_p))
pc.setUp()
ksp_u, ksp_p = pc.getFieldSplitSubKSP()

ksp_u.setType("preonly")
pc_u = ksp_u.getPC()
pc_u.setType("python")
pc_u.setPythonContext(haznicsx.HazmathHXCurl(*haznicsx.hx_curl_operators(V), param=params))
ksp_p.setType("preonly")
pc_p = ksp_p.getPC()
pc_p.setType("python")
pc_p.setPythonContext(haznicsx.HazmathAMG(params))

# solve
xx = bb.duplicate()
ksp.solve(bb, xx)
print("MinRes: iterations =", ksp.getIterationNumber(),
      " reason =", ksp.getConvergedReason())

Uh, Ph = xx.getNestSubVecs()
print(('norm Uh:', Uh.norm()))
print(('norm Ph:', Ph.norm()))

# free the PETSc objects (and the HAZmath preconditioners) before exit
for obj in (pc_u, pc_p, ksp_u, ksp_p, pc, ksp, AA, BB, bb, xx):
    obj.destroy()
del params
