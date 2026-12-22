"""
\file examples/haznicsx/stokes_mixed.py
Created by Ana Budisa on 2021-08-30.
Example copyright by bitbucket.org/fenics-apps/cbc.block.
dolfinx + haznicsx (nanobind) version.

This demo solves the steady Stokes equations for a lid driven
cavity.  We solve

    - div(symmgrad(u) - pI) = f
                   - div(u) = 0

with Taylor-Hood elements on a unit square domain, in one mixed space.
The algebraic system can be written as

  BB^ AA [u p]^T = BB^ [0 b]^T,

where AA is a 2x2 block system with zero in the (2,2) block

       | A   B |
  AA = |       |,
       | C   0 |

and BB^ approximates the inverse of the block operator

       | A   0 |
  BB = |       |,
       | 0   M |

where A is the Laplace operator and M the inner product in L2.
For A, an AMG preconditioner is used, i.e. A^ = AMG(A).
For M, we use Jacobi preconditioner.

The blocks are the velocity and pressure degrees of freedom of the mixed
space, given to PETSc PCFIELDSPLIT (additive); the outer solver is PETSc
MINRES.

Run with the python that has dolfinx, petsc4py and haznicsx:
    python3 stokes_mixed.py
"""
import os

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import norm as sp_norm
from mpi4py import MPI
from petsc4py import PETSc
import basix.ufl
import ufl
from dolfinx import mesh, fem, io
from dolfinx.fem.petsc import LinearProblem

import haznicsx

msh = mesh.create_unit_square(MPI.COMM_WORLD, 32, 32)

P2 = basix.ufl.element("Lagrange", msh.basix_cell(), 2, shape=(msh.geometry.dim,))
P1 = basix.ufl.element("Lagrange", msh.basix_cell(), 1)
TH = basix.ufl.mixed_element([P2, P1])

W = fem.functionspace(msh, TH)

f = fem.Constant(msh, np.zeros(2))

u, p = ufl.TrialFunctions(W)
v, q = ufl.TestFunctions(W)
dx = ufl.dx

a = ufl.inner(ufl.grad(u), ufl.grad(v)) * dx \
  - p * ufl.div(v) * dx \
  - q * ufl.div(u) * dx

b = ufl.inner(ufl.grad(u), ufl.grad(v)) * dx + ufl.inner(u, v) * dx \
  + p * q * dx

L = ufl.inner(f, v) * dx

# u = 0 on the walls, u = (1, 0) on the lid y = 1 (set last, so it wins at
# the top corners)
W0 = W.sub(0)
V, V_to_W = W0.collapse()
fdim = msh.topology.dim - 1
walls = mesh.locate_entities_boundary(msh, fdim, lambda x: x[1] < 1 - 1e-12)
lid = mesh.locate_entities_boundary(msh, fdim, lambda x: np.isclose(x[1], 1.0))
u_zero = fem.Function(V)
u_lid = fem.Function(V)
u_lid.interpolate(lambda x: np.vstack((np.ones_like(x[0]), np.zeros_like(x[0]))))
bcs = [fem.dirichletbc(u_zero, fem.locate_dofs_topological((W0, V), fdim, walls), W0),
       fem.dirichletbc(u_lid, fem.locate_dofs_topological((W0, V), fdim, lid), W0)]

# build the preconditioner: hazmath SA-AMG for the velocity block, Jacobi for
# the pressure block. The AMG parameters are -pc_hazmath_<field> options.
problem = LinearProblem(
    a, L, bcs=bcs, P=b,
    petsc_options_prefix="stokes_mixed_",
    petsc_options={
        "ksp_type": "minres",
        "ksp_rtol": 1e-5,
        "ksp_monitor": None,
        "pc_type": "fieldsplit",
        "pc_fieldsplit_type": "additive",
        "fieldsplit_u_ksp_type": "preonly",
        "fieldsplit_u_pc_type": "python",
        "fieldsplit_u_pc_python_type": "haznicsx.HazmathAMG",
        "fieldsplit_u_pc_hazmath_amg_type": "sa",
        "fieldsplit_u_pc_hazmath_aggregation_type": "vmb",
        "fieldsplit_u_pc_hazmath_max_levels": 10,
        "fieldsplit_u_pc_hazmath_print_level": 10,
        "fieldsplit_u_pc_hazmath_coarse_solver": "umfpack",
        "fieldsplit_p_ksp_type": "preonly",
        "fieldsplit_p_pc_type": "jacobi",
    },
)
# the velocity and pressure dofs, sorted as PCFIELDSPLIT requires
# (serial: local = global indices)
dofs_u = np.sort(np.asarray(V_to_W, dtype=PETSc.IntType))
dofs_p = np.sort(np.asarray(W.sub(1).collapse()[1], dtype=PETSc.IntType))
is_u = PETSc.IS().createGeneral(dofs_u, comm=msh.comm)
is_p = PETSc.IS().createGeneral(dofs_p, comm=msh.comm)
problem.solver.getPC().setFieldSplitIS(("u", is_u), ("p", is_p))

w_h = problem.solve()
print("MinRes: iterations =", problem.solver.getIterationNumber(),
      " reason =", problem.solver.getConvergedReason())

# symmetry of the AMG block, in the HAZmath matrix
B00_petsc = problem.P_mat.createSubMatrix(is_u, is_u)
B00 = haznicsx.csr_from_petsc(B00_petsc)
S = sp.csr_matrix((B00.data, B00.indices, B00.indptr), shape=B00.shape)
print("\nHaz B[0, 0] symmetry: |B - B^T|_F =", sp_norm(S - S.T))

u_h = w_h.sub(0).collapse()
p_h = w_h.sub(1).collapse()

print('|u|_0', np.sqrt(abs(msh.comm.allreduce(
    fem.assemble_scalar(fem.form(ufl.inner(u_h, u_h) * dx)), op=MPI.SUM))))
print('|p|_0', np.sqrt(abs(msh.comm.allreduce(
    fem.assemble_scalar(fem.form(ufl.inner(p_h, p_h) * dx)), op=MPI.SUM))))

os.makedirs("results", exist_ok=True)
with io.VTKFile(msh.comm, "results/stokes_mixed_u.pvd", "w") as file:
    file.write_function(u_h)
with io.VTKFile(msh.comm, "results/stokes_mixed_p.pvd", "w") as file:
    file.write_function(p_h)

# free the PETSc solver (and the HAZmath preconditioner) before exit
problem.solver.destroy()
B00_petsc.destroy()
del B00
