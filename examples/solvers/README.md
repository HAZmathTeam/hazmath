# solvers: linear solvers on matrices read from files

| program | description | input |
|---|---|---|
| `solvers` | solves `A x = b` (CSR) with a Krylov method preconditioned by AMG (UA, SA, classical), KXZ or multigraph (R. E. Bank) | `input.dat`, `A.dat`, `b.dat` |
| `solvers_bdcsr` | solves a 2D Stokes system (block CSR, matrices from `../stokes_biot`) with GMRES and a block lower triangular AMG preconditioner | `input.dat` (`AMG_type`, `AMG_cycle_type`), `A11.dat`, `A12.dat`, `A21.dat`, `A22.dat`, `Arhs.dat`, `Mp.dat` |
| `test_Schwarz` | multiplicative Schwarz iterations; the blocks are the neighborhoods in the graph of `A^k`, `k = Schwarz_maxlvl` | `input_Schwarz.dat`, `A.dat` |
| `haz_multigraph_test` | tests the multigraph preconditioner (R. E. Bank) on model problems of increasing size | none |
| `amd_test` | tests the AMD ordering and the HAZmath direct solver with it | none |

## Build

Build HAZmath first (in the HAZmath root: `make config lapack=yes shared=yes; make install`).
SuiteSparse is not needed. Then, in this directory:

    make                              # solvers.ex and amd_test.ex
    make SRCFILE=solvers_bdcsr        # solvers_bdcsr.ex
    make SRCFILE=test_Schwarz         # test_Schwarz.ex
    make SRCFILE=haz_multigraph_test  # haz_multigraph_test.ex

## Run

    ./solvers.ex                      # A.dat and b.dat
    ./solvers.ex matrix.dat rhs.dat   # another matrix and right hand side
    ./solvers_bdcsr.ex
    ./test_Schwarz.ex
    ./haz_multigraph_test.ex [dtol]   # drop tolerance, default 1e-2
    ./amd_test.ex

The default in `input.dat` is CG with classical AMG, for symmetric positive
definite matrices. For nonsymmetric matrices from convection-diffusion use
GMRES (`linear_itsolver_type = 3`) with KXZ (`linear_precond_type = 4`) or
multigraph (`linear_precond_type = 3`).

The author of multigraph is R. E. Bank; the algorithm is from R. E. Bank and
R. K. Smith, "An algebraic multilevel multigraph algorithm". The code used here,
`src/solver/haz_multigraph.c`, is a HAZmath implementation written from that
paper, not Bank's MULTIGRAPH package.
