# hazmath_py

Python interface to [HAZmath](https://github.com/HAZmathTeam/hazmath). It is
separate from haznicsx, which has the preconditioners for DOLFINx and PETSc.
For now it has the convection-diffusion problem
`-div(alpha grad u + beta u) = f`:

- `cube_mesh(dim, levels)`: uniform mesh of the unit square or cube;
- `eafe(x, cells, alpha, beta)`: the matrix of the edge-averaged finite element
  (EAFE) discretization on any simplicial mesh, without boundary conditions
  (J. Xu and L. Zikatanov, Math. Comp. 68 (1999) 1429-1446);
- `kxz(A)`: the multigrid preconditioner based on graph matching, for GMRES
  (H. Kim, J. Xu and L. Zikatanov, Numer. Linear Algebra Appl. 10 (2003)
  181-195).

## Installation

From the root of the HAZmath repository, with a C and a C++20 compiler:

```bash
python3 -m pip install ./python/hazmath_py
```

With SuiteSparse and LAPACK:

```bash
python3 -m pip install ./python/hazmath_py \
  -C cmake.define.USE_SUITESPARSE=ON -C cmake.define.USE_LAPACK=ON
```

## Example

The rotating flow on the unit square, with `u = 0` on the boundary:

```python
import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

import hazmath_py

levels = 6  # 2**levels intervals on every side
x, cells, codes = hazmath_py.cube_mesh(2, levels)


def beta(x):  # x has shape (2, number of points)
    return 1e3 * np.stack([x[1] - 0.5, 0.5 - x[0]])


A = hazmath_py.eafe(x, cells, 1.0, beta)
inside = np.flatnonzero(codes == 0)
A = A[inside][:, inside]
b = np.full(len(inside), 1 / 4**levels)  # f = 1, lumped mass matrix

B = hazmath_py.kxz(A)


def cycle(r):
    z = np.empty(len(r))
    B.apply(r, z)  # z = B r
    return z


u, info = gmres(A, b, M=LinearOperator(A.shape, matvec=cycle))
```

## Adding HAZmath objects

`src/hazmath_py.cpp` calls the C library, and `src/hazmath_py/__init__.py` has
the functions for the user. For an object made by a `create_...()` function of
HAZmath, follow the class `KXZ` in `src/hazmath_py.cpp`: it owns the object, and
its destructor calls the `free_...()` function.

## Tests

```bash
python3 -m pytest python/hazmath_py/tests
```

## Limitations

HAZmath uses real double precision values. Without SuiteSparse, HAZmath's
direct solver ends the program at a zero pivot, for example if the matrix in
`kxz` is singular.
