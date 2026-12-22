"""
\file examples/haznicsx/tests/test_hxcurl.py
dolfinx + haznicsx (nanobind) version.

Solves the 3D curl-curl problem (curl u, curl v) + (u, v) = (1, v) with
lowest order Nedelec elements, by a PETSc Krylov method preconditioned with
the HAZmath HX (auxiliary space) preconditioner for H(curl). The Krylov
method and the AMG parameters come from input.dat.

Run from this directory:
    python3 test_hxcurl.py
"""
import numpy as np
from mpi4py import MPI
from petsc4py import PETSc
import ufl
from dolfinx import mesh, fem
from dolfinx.fem.petsc import assemble_matrix, assemble_vector

import haznicsx
from haznicsx_input import amg_param_from_input, read_input

N = 5

# set up 3d curl-curl problem
msh = mesh.create_unit_cube(MPI.COMM_WORLD, N, N, N)
V = fem.functionspace(msh, ("N1curl", 1))

v, u = ufl.TestFunction(V), ufl.TrialFunction(V)

a = ufl.inner(ufl.curl(v), ufl.curl(u)) * ufl.dx
m = ufl.inner(u, v) * ufl.dx
AM = assemble_matrix(fem.form(a + m))
AM.assemble()

gdim = msh.geometry.dim
b = assemble_vector(fem.form(ufl.inner(v, fem.Constant(msh, np.ones(gdim))) * ufl.dx))
b.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
x = AM.createVecRight()

# parameters for hazmath, from input.dat
inparam = read_input("input.dat")
amgparam = amg_param_from_input(inparam)
for field in haznicsx.AMGParam.fields:
    print(f"  {field:20s} = {getattr(amgparam, field)}")

# Krylov method of input.dat: 0 direct | 1 CG | 2 MINRES | 3 GMRES | 4 FGMRES
ksp_types = {1: "cg", 2: "minres", 3: "gmres", 4: "fgmres"}
ksp_type = ksp_types[int(inparam["linear_itsolver_type"])]
print("Krylov method:", ksp_type, " maxit:", inparam["linear_itsolver_maxit"],
      " tol:", inparam["linear_itsolver_tol"])

# get auxiliary operators for HX precond
Pcurl, Grad = haznicsx.hx_curl_operators(V)
Acurl = haznicsx.csr_from_petsc(AM)

print("A: ", *Acurl.shape, Acurl.nnz)
print("Pcurl: ", *Pcurl.shape, Pcurl.nnz)
print("Grad: ", *Grad.shape, Grad.nnz)

ksp = PETSc.KSP().create(msh.comm)
ksp.setOperators(AM)
ksp.setType(ksp_type)
if ksp_type in ("gmres", "fgmres"):
    ksp.setGMRESRestart(int(inparam["linear_restart"]))
ksp.setTolerances(rtol=float(inparam["linear_itsolver_tol"]),
                  max_it=int(inparam["linear_itsolver_maxit"]))
ksp.setMonitor(lambda ksp, it, rnorm: print(f"  {ksp_type} iter {it:3d}  |r| = {rnorm:.3e}"))
pc = ksp.getPC()
pc.setType("python")
pc.setPythonContext(haznicsx.HazmathHXCurl(Pcurl, Grad, param=amgparam))

ksp.solve(b, x)
print("iterations =", ksp.getIterationNumber(), " reason =", ksp.getConvergedReason())
assert ksp.getConvergedReason() > 0

# free the PETSc objects (and the HAZmath preconditioner) before exit
pc.destroy()
ksp.destroy()
del amgparam, Pcurl, Grad, Acurl
