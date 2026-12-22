"""
\file examples/haznicsx/tests/test_blockmat.py
dolfinx + haznicsx (nanobind) version.

haznicsx has no block_dCSRmat; a 2x2 block matrix [[A, A], [A, A]] is built
as a PETSc nest matrix, converted to one HAZmath CSR matrix, and its
matrix-vector product is checked against the blockwise product.

Run from this directory:
    python3 test_blockmat.py
"""
import numpy as np
import scipy.sparse as sp
from mpi4py import MPI
from petsc4py import PETSc
import ufl
from dolfinx import mesh, fem
from dolfinx.fem.petsc import assemble_matrix, assemble_vector

import haznicsx

msh = mesh.create_unit_interval(MPI.COMM_WORLD, 10)
V = fem.functionspace(msh, ("Lagrange", 1))
u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
A = assemble_matrix(fem.form(u*v*ufl.dx + ufl.inner(ufl.grad(u), ufl.grad(v))*ufl.dx))
A.assemble()

b = assemble_vector(fem.form(fem.Constant(msh, 1.0)*v*ufl.dx))
b.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)

csr0, csr1, csr2 = A.getValuesCSR()
print(csr0)
print(csr1)
print(csr2)
AA = haznicsx.csr_from_arrays(csr0, csr1, csr2, A.getSize())

# 2x2 block matrix with A in every block
AAA_nest = PETSc.Mat().createNest([[A, A], [A, A]], comm=msh.comm)
AAA_nest.assemble()
AAA_aij = AAA_nest.convert("aij")
AAA = haznicsx.csr_from_petsc(AAA_aij)
print("block matrix: shape", AAA.shape, " nnz", AAA.nnz)
assert AAA.shape == (2*AA.shape[0], 2*AA.shape[1]) and AAA.nnz == 4*AA.nnz

# do block mat vec: y = AAA [b; b] = [2 A b; 2 A b]
bbb = np.concatenate([b.getArray(), b.getArray()])
S = sp.csr_matrix((AAA.data, AAA.indices, AAA.indptr), shape=AAA.shape)
y = S @ bbb
Ab = A.createVecLeft()
A.mult(b, Ab)
y_blocks = np.concatenate([2*Ab.getArray(), 2*Ab.getArray()])
print("|y - y_blocks| =", np.linalg.norm(y - y_blocks))
assert np.allclose(y, y_blocks)

for obj in (AAA_nest, AAA_aij, A, b, Ab):
    obj.destroy()
del AA, AAA
