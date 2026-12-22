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
python3 test_haznicsx.py
python3 test_blockmat.py
python3 test_params.py
python3 test_hxcurl.py
python3 test_rational_approx.py
```
`tests/haznicsx_input.py` reads the AMG entries of `input.dat` into a
`haznicsx.AMGParam`.

The library tests of haznicsx are in `python/tests` (`python3 -m pytest python/tests`).

### The older version with SWIG and FEniCS
Up to December 2026 HAZmath had a SWIG module, `haznics`, and these demos used
it with legacy FEniCS and cbc.block. The last version with those demos is commit
`fd00b11f` (2026-12-01). To get it in a separate directory:
```
git clone https://github.com/HAZmathTeam/hazmath.git hazmath-swig
cd hazmath-swig
git checkout fd00b11f
```
(or, in a clone you already have, `git worktree add ../hazmath-swig fd00b11f`.)

It needs SWIG >= 4.0, CMake, a C and a Fortran compiler, the Python headers and
numpy, SuiteSparse and LAPACK. Build and check the module, from `hazmath-swig`:
```
make config shared=yes suitesparse=yes lapack=yes haznics=yes
make install
PYTHONPATH=swig_files python3 -c "import haznics; print(haznics.__file__)"
```
The demos are in `examples/haznics` of that version. They also need
[FEniCS 2019.1](https://fenicsproject.org/download/archive/),
[cbc.block](https://bitbucket.org/fenics-apps/cbc.block/) and
[FEniCS_ii](https://github.com/MiroK/fenics_ii). The script
`examples/haznics/install_haznics.sh` installs them (read it first), and
`examples/haznics/README.md` there has the details. Then, in bash:
```
source examples/haznics/setup.rc
cd examples/haznics
python3 poisson.py
```

`haznicsx` does not have all that `haznics` had: the block (`block_dCSRmat`)
version of metric AMG, the BSR AMG, and direct calls to the functions in
`hazmath.h` are only in the older version.
