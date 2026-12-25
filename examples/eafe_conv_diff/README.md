# EAFE discretization of convection-diffusion problems and the KXZ graph matching multigrid

This example assembles the edge-averaged finite element (EAFE) discretization
[XZ1999] of

    -div(alpha grad u + beta u) = f  in the unit square or cube,   u = g on the boundary,

on uniform simplicial meshes in any dimension (lumped mass right-hand side),
and solves it by GMRES preconditioned with

- the multigrid method based on graph matching [KXZ2003]
  (`src/solver/haz_kxz.c`, `PREC_KXZ`, default): heaviest-edge matching, an
  unmatched vertex joins the pair of its strongest neighbor, coarse matrices
  P^T A P, one forward pointwise Gauss-Seidel sweep in the Tarjan order
  before and after the coarse corrections, W-cycle, sparse direct solver on
  the coarsest level (at most 100 unknowns);
- or the algebraic multilevel multigraph method of Bank and Smith
  (`src/solver/haz_multigraph.c`, `PREC_MULTIGRAPH`, written from the
  preprint https://ccom.ucsd.edu/~reb/reports/a88.pdf.gz; HAZmath contains
  no translation or modification of Bank's MULTIGRAPH code), with
  theta = 0 (no ordered smoother), drop tolerance 1e-3, and the
  `param_linear_solver_init()` defaults for maxfil and maxlvl
  (`eafe_multigraph_params()` in `supporting_eafe_conv_diff.h`).

## References

- [XZ1999] J. Xu and L. Zikatanov, A monotone finite element scheme for
  convection-diffusion equations, Math. Comp. 68 (1999) 1429-1446,
  doi:10.1090/S0025-5718-99-01148-5.
- [KXZ2003] H. Kim, J. Xu and L. Zikatanov, A multigrid method based on graph
  matching for convection-diffusion equations, Numer. Linear Algebra Appl.
  10 (2003) 181-195, doi:10.1002/nla.317.
- [KXZ2004] H. Kim, J. Xu and L. Zikatanov, Uniformly convergent multigrid
  methods for convection-diffusion problems without any constraint on coarse
  grids, Adv. Comput. Math. 20 (2004) 385-399, doi:10.1023/A:1027378015262.

## Run from Python

Install the Python package `hazmath_py` (from `examples/eafe_conv_diff`; in a
virtual environment leave out `--user --break-system-packages`), and
matplotlib for the plots:

    python3 -m pip install --user --break-system-packages ../../python/hazmath_py -C cmake.define.USE_SUITESPARSE=ON -C cmake.define.USE_LAPACK=ON
    python3 -m pip install --user --break-system-packages matplotlib

then run the example:

    export OMP_NUM_THREADS=1
    python3 run_conv_diff.py
    python3 run_conv_diff.py --problem A D 4.1 4.4 --levels 6 7 8 9 10 --plot histories.png
    python3 run_conv_diff.py --problem cube --levels 4 5 6

The problems are `A B C D` (11-14 below), `4.1 4.2 4.3 4.4` (21-24), and the
rotating flow, `square` (3) and `cube` (31). The iterations are those in the
tables below; only for the cube they can differ by one or two, because
`hazmath_py` moves the positive off-diagonal entries of the matrix, there of the
size of the roundoff, to the diagonal before the setup of the multigrid method.

## Pictures of the web page

`make_figures.py` makes the three pictures of
https://hazmathteam.github.io/hazmath/convection_diffusion/ and compares them,
byte by byte, with the files in `docs/convection_diffusion`. The bytes depend on the
versions of matplotlib and Pillow, so use a virtual environment with
`requirements.txt` (from `examples/eafe_conv_diff`):

    python3 -m venv .venv
    source .venv/bin/activate
    python3 -m pip install -r requirements.txt
    python3 -m pip install ../../python/hazmath_py -C cmake.define.USE_SUITESPARSE=ON -C cmake.define.USE_LAPACK=ON
    export OMP_NUM_THREADS=1
    python3 make_figures.py

The pictures are in the folder `figures`, with the histories in text files. The
cube on level 8 needs about 16 GB of memory; `--max-cube-level 7` leaves it out, and then
`kxz_histories.gif` is different.

## Build and run in C

Build the HAZmath library (from `examples/eafe_conv_diff`):

    make -C ../.. distclean ; make -C ../.. config suitesparse=yes lapack=yes shared=yes ; make -C ../.. install

then build and run the example:

    make
    ./eafe_conv_diff.ex input/kxz2003_A.input
    ./eafe_conv_diff.ex [dim] [levels] [problem] [b] [prec]

The input files in `input/` (one per test problem, format as in
`examples/amr_grids/input`) set `dimension`, `eafe_levels`, `eafe_problem`,
`eafe_b` and `eafe_prec`; the same values can be given on the command line,
defaults `2 9 1 1e3 4`. The mesh has `2^levels` divisions per side;
`prec`: `4` = KXZ, `3` = Bank-Smith multigraph.

Problems (coefficients in `functions_eafe_conv_diff.h`; g = 0):

| problem | dim | alpha, beta, f |
|---|---|---|
| 1, 2 | any | alpha = 1, beta = -b (cos t, sin t, 0, ...), t = 30 or 45 degrees, f = 1 |
| 3 | any | alpha = 1, rotating flow beta = -b (-(y - 1/2), x - 1/2, 0, ...), f = 1 |
| 11-14 | 2 | [KXZ2003], cases A-D of Table 1 |
| 21-24 | 2 | [KXZ2004], Examples 4.1-4.4 |
| 31 | 3 | problem 3 on the unit cube |

Problems 1-3 print the GMRES history (relative residual 1e-8). Problems 11
and higher print one line

    KXZTAB prec=... n=... levels=... MG=... GMRES=...

with the number of iterations, relative residual 1e-6 from u = 0, at most
300 iterations, of the multigrid method alone (x <- x + M(b - Ax), M one
cycle) and of GMRES preconditioned with M; a negative number means not
converged (MG = -1; GMRES returns the HAZmath error code, e.g. -48).

All runs, with KXZ (`P=4`, output in `output/kxz.output`) or with the
Bank-Smith multigraph (`P=3`, output in `output/multigraph.output`):

    P=4; OUT=output/kxz.output
    ( for p in 11 12 13 14; do for J in 6 7 8 9 10; do echo "### problem=$p J=$J"; ./eafe_conv_diff.ex 2 $J $p 1e3 $P | grep KXZTAB; done; done
      for p in 21 22 23 24; do for J in 8 9 10; do echo "### problem=$p J=$J"; ./eafe_conv_diff.ex 2 $J $p 1e3 $P | grep KXZTAB; done; done
      for L in 4 5 6; do echo "### problem=31 level=$L"; ./eafe_conv_diff.ex 3 $L 31 1e3 $P | grep KXZTAB; done ) > $OUT

## Results with KXZ

Iterations, **GMRES / multigrid alone**, relative residual 1e-6, uniform
meshes, h = 2^-J (problem 31: 2^-level); from `output/kxz.output`.

| problem | J = 6 | J = 7 | J = 8 | J = 9 | J = 10 |
|---|---|---|---|---|---|
| [KXZ2003] A | 2 / 2 | 3 / 3 | 4 / 4 | 7 / 8 | 10 / 13 |
| [KXZ2003] B | 1 / 1 | 1 / 1 | 1 / 1 | 1 / 1 | 1 / 1 |
| [KXZ2003] C | 2 / 2 | 3 / 3 | 3 / 3 | 5 / 5 | 8 / 10 |
| [KXZ2003] D | 13 / 22 | 15 / 29 | 16 / 32 | 18 / 36 | 19 / 43 |
| [KXZ2004] 4.1 | | | 20 / 35 | 22 / 40 | 31 / 57 |
| [KXZ2004] 4.2 | | | 9 / 12 | 14 / 16 | 20 / 27 |
| [KXZ2004] 4.3 | | | 26 / 36 | 31 / 40 | 34 / 48 |
| [KXZ2004] 4.4 | | | 18 / 27 | 21 / 26 | 22 / 29 |

| problem | level 4 | level 5 | level 6 | level 7 | level 8 |
|---|---|---|---|---|---|
| 31 (cube) | 21 / 23 | 30 / 33 | 25 / 33 | 17 / 23 | 14 / 18 |

Levels 7 and 8 (2,146,689 and 16,974,593 unknowns; peak memory 2.6 GB and
20.5 GB) are not in the loop above:

    for L in 7 8; do echo "### problem=31 level=$L"; ./eafe_conv_diff.ex 3 $L 31 1e3 4 | grep KXZTAB; done >> output/kxz.output

The coefficients of problems 11-24 agree with the Fortran code of H. Kim and
L. Zikatanov used for [KXZ2003] and [KXZ2004]; the disk Omega_0 is
(x - 1/2)^2 + (y - 1/2)^2 <= 0.1111, as in that code (1/9 in the papers).
