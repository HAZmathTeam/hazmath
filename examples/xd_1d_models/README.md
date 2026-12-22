
# INPUT FILES for the simple grid generator in HAZMATH

---

HAZMATH: A Simple Finite Element, Graph, and Solver Library

Copyright (c) 2009- HAZMath: Xiaozhe Hu, James H Adler, Ludmil T Zikatanov  

---

Here we construct 2d and 3d meshes around 1d graphs. A python script calls the hazmath refinement routine

The usage is: python3 run_meshes_xd_1d.py [-h] -d dimension -i input_dir -o output_dir 

The defaults are: dim=3; input dir is ./input/1d_nets_Xd for dimension X (2 or 3) and output dir is output.

Try "python3 run_meshes_xd_1d.py -h" for more on usage;

The filenames in input/* are fixed and cannot be changed unless you modify the C-source. But there is an option to take any file from anywhere else in place of these. Indeed,

Try "python3 run_meshes_xd_1d.py -h" for more on usage;


---

## Solving the coupled problem

There are two scripts for the 2D problem with the matrices in
`input/1d_matrices_2d`:

- `run_solver.py` reads the matrices and calls the C solver through `ctypes`.
  Run `make` first; it makes `main_solver_xd_1d.so`.
- `run_solver_dolfinx.py` assembles the same system with DOLFINx and solves it
  with PETSc CG and the metric AMG of HAZmath (`haznicsx.HazmathMetricAMG`).
  See `../haznicsx/README.md` for installing `haznicsx`.

```
python3 run_solver_dolfinx.py -n 32
```

## The older version with SWIG and FEniCS

Neither script above needs SWIG or legacy FEniCS. Up to December 2026 HAZmath
also had a SWIG module, `haznics`, for legacy FEniCS, with the metric AMG
solvers `fenics_metric_amg_solver*` and `fenics_metric_solver_xd_1d`. To get the
last version with its FEniCS demos, commit `fd00b11f` (2026-12-01):

```
git clone https://github.com/HAZmathTeam/hazmath.git hazmath-swig
cd hazmath-swig
git checkout fd00b11f
```

Build and check the module, from `hazmath-swig`:

```
make config shared=yes suitesparse=yes lapack=yes haznics=yes
make install
PYTHONPATH=swig_files python3 -c "import haznics; print(haznics.__file__)"
```

It needs SWIG >= 4.0; see `../haznicsx/README.md` for the other requirements
(FEniCS 2019.1, cbc.block, FEniCS_ii) and for running the demos.

In that version, the interface dofs given to `create_precond_metric_amg_dcsr`
have no effect: the AMG setup replaces the Schwarz blocks around them. This is
fixed in `haznicsx.metric_amg`, but not in the C solver
`linear_solver_dcsr_krylov_metric_amg`, which `run_solver.py` uses.

---

EOF README.md

---
