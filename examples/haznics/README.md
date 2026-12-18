### Requirements
- dolfinx (0.11) with petsc4py, built with real double precision scalars
- haznicsx, the nanobind Python module of HAZmath (no SWIG)
- scipy; slepc4py is optional (default scaling of the RA preconditioner)
- `test_poisson.py` compares with hypre, so PETSc needs hypre

Use the Python that has dolfinx and petsc4py (for the Debian/Ubuntu packages,
`/usr/bin/python3`).

### Installing haznicsx
From the root of the HAZmath repository (where `pyproject.toml` is), with
SuiteSparse (UMFPACK coarse solver, `coarse_solver = 32`) and LAPACK (needed by
the RA preconditioner):
```
python3 -m pip install --user . -C cmake.define.USE_SUITESPARSE=ON -C cmake.define.USE_LAPACK=ON
```
On a system Python that is marked externally managed, add
`--break-system-packages`; use `--no-deps` to keep the installed numpy. This
builds libhazmath and links it statically into the extension; nothing else is
installed. See `python/README.md` for other ways to build it.

Check with
```
python3 -c "import haznicsx; print(haznicsx.__file__, haznicsx.HAS_LAPACK)"
```

### Running demos, e.g. Poisson equation
```
python3 poisson.py
```

| demo | problem | preconditioner |
|------|---------|----------------|
| `poisson.py` | P1 Poisson, CG | `haznicsx.HazmathAMG` from the PETSc options |
| `poisson_dolfinx.py` | the same, explicit KSP | `HazmathAMG` as a PC python context |
| `mixedpoisson.py` | BDM1 x DG0 mixed Poisson (2D), MINRES | fieldsplit: AMG, Richardson on C*B |
| `mixedpoisson_Hdiv_3d.py` | RT1 x DG0 mixed Poisson (3D), MINRES | fieldsplit: `HazmathHXDiv`, AMG |
| `hodge_Hcurl_3d.py` | N1curl x P1 Hodge Laplacian (3D), MINRES | fieldsplit: `HazmathHXCurl`, AMG |
| `stokes_flat.py` | Taylor-Hood Stokes, block spaces, MINRES | fieldsplit: SA-AMG, Jacobi |
| `stokes_mixed.py` | Taylor-Hood Stokes, mixed space, MINRES | fieldsplit: SA-AMG, Jacobi |
| `test_poisson.py` | P1 Poisson on refined meshes | HAZmath AMG against hypre BoomerAMG |

The demos are serial: HAZmath gets the whole matrix in CSR format.

### Running tests
```
cd tests/
python3 test_haznics.py
python3 test_blockmat.py
python3 test_params.py
python3 test_hxcurl.py
python3 test_rational_approx.py
```
`tests/haznics_input.py` reads the AMG entries of `input.dat` into a
`haznicsx.AMGParam`.

The library tests of haznicsx are in `python/tests` (`python3 -m pytest python/tests`).
