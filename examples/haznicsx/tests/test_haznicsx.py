"""
\file examples/haznicsx/tests/test_haznicsx.py
dolfinx + haznicsx (nanobind) version.

Creates a HAZmath matrix from a dolfinx/PETSc matrix and checks the AMG
preconditioner: applied to a vector, and in PETSc CG. haznicsx works on
NumPy arrays; there are no HAZmath vectors (create_dvector) in Python.

Run from this directory:
    python3 test_haznicsx.py
"""
import numpy as np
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
x = b.duplicate()
x.setArray(np.random.default_rng(0).random(x.getLocalSize()))

csr0, csr1, csr2 = A.getValuesCSR()
print("nnz ", len(csr1))
print("row pointers ", len(csr0))
print(csr0)
print(csr1)
print(csr2)

print(" ------------- CREATE HAZMATH MATRIX --------------")
AA = haznicsx.csr_from_petsc(A)
print("shape", AA.shape, " nnz", AA.nnz)
assert AA.shape == A.getSize() and AA.nnz == len(csr1)
assert np.array_equal(AA.indptr, csr0) and np.array_equal(AA.indices, csr1)
assert np.array_equal(AA.data, csr2)
# the same matrix from the CSR arrays
AA2 = haznicsx.csr_from_arrays(csr0, csr1, csr2, A.getSize())
assert np.array_equal(AA2.data, AA.data)
print(" ---------------------- END -----------------------")

print(" ----------- CREATE HAZMATH AMG PARAM -------------")
amgparam = haznicsx.AMGParam.from_dict({"coarse_dof": 4, "print_level": 2})
for field in haznicsx.AMGParam.fields:
    print(f"  {field:20s} = {getattr(amgparam, field)}")
print(" ---------------------- END -----------------------")

print(" --------------- APPLY HAZMATH AMG ----------------")
prec = haznicsx.amg(AA, amgparam)
print("size", prec.size, " setup time", prec.setup_time)
r = b.getArray().copy()
z = np.zeros_like(r)
prec.apply(r, z)
print("z = B b:", z)
assert np.all(np.isfinite(z)) and r @ z > 0
print(" ---------------------- END -----------------------")

print(" ------------ SOLVE CG + HAZMATH AMG --------------")
ksp = PETSc.KSP().create(msh.comm)
ksp.setOperators(A)
ksp.setType("cg")
ksp.setTolerances(rtol=1e-10)
pc = ksp.getPC()
pc.setType("python")
pc.setPythonContext(haznicsx.HazmathAMG(amgparam))
ksp.solve(b, x)
print("iterations =", ksp.getIterationNumber(), " reason =", ksp.getConvergedReason())
res = b.duplicate()
A.mult(x, res)
res.axpy(-1.0, b)
print("|b - A x| / |b| =", res.norm() / b.norm())
assert res.norm() <= 1e-9 * b.norm()
print(" ---------------------- END -----------------------")

# free the PETSc objects (and the HAZmath preconditioner) before exit
pc.destroy()
ksp.destroy()
del prec, amgparam, AA, AA2
