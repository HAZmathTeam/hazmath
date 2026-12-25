# HAZMATH: A Simple Finite Element, Graph, and Solver Library

**Authors:** [Xiaozhe \***H**\*u (Tufts)](https://xiaozhehu.math.tufts.edu/), [James \***A**\*dler (Tufts)](https://jadler.math.tufts.edu/), [Ludmil \***Z**\*ikatanov (Penn State)](http://personal.psu.edu/ltz1/)

**Contributors:**

- ***HAZNICS (HAZMATH+FEniCS) and Python interface:*** [Ana Budisa](https://scholar.google.com/citations?user=GKcq1lIAAAAJ&hl=en) (Expert Analytics, Norway), [Miroslav Kuchta](https://scholar.google.com/citations?user=NN7zHvYAAAAJ&hl=en) (Simula, Norway), [Kent-Andre Mardal](https://scholar.google.com/citations?user=HvwhCysAAAAJ&hl=en) (Simula, Univ Oslo, Norway).
- ***Python package haznicsx (DOLFINx and PETSc):*** [Jørgen S. Dokken](https://scholar.google.com/citations?user=hfeXoYMAAAAJ&hl=en) (Simula, Norway).
- ***Rational Approximation of Functions***: [Clemens Hofreither](https://scholar.google.com/citations?user=7AbCHowAAAAJ&hl=en) (Dynatrace, Austria)
- ***Grid refinement and adaptive FE***: [Yuwen Li](https://scholar.google.com/citations?user=7kpkBewAAAAJ&hl=en) (Zhejiang University, China)
- ***Geometric MultiGrid:*** [Johannes Kraus](https://scholar.google.com/citations?user=ZaiMI8gAAAAJ&hl=en) (Universitat Duisburg-Essen, Germany), [Peter Ohm](https://scholar.google.com/citations?user=QiixYqMAAAAJ&hl=en) (RIKEN, Japan), [Yunrong Zhu](https://scholar.google.com/citations?user=dAtrxjQAAAAJ&hl=en) (Idaho State).

---

**Overview:** The HAZMATH Finite Element (FE) and Solver library is built from C (C99 compatible) source files and provides software components that can be used to simulate physical/social phenomena described by Partial Differential Equations (PDEs), systems of PDEs, or graphs. We have included several standard discretizations for PDEs, often used in various applications. Our examples range from simple scalar elliptic PDEs to systems of PDEs, include time-dependent and nonlinear problems, and contain methods for the solution of linear systems. 
 
Our aim is to provide a basic tool, which can be used to tackle specific problems on demand. We do not intend to create a universal package that contains all discretizations available. HAZMATH contains the software to solve numerical models based on finite-element/volume/difference discretizations, and our team can assist in tweaking and adjusting these basic tools to meet the demands of the specific application. Thus, we aim to complement the user's expertise and help build application-specific packages.

---

**Components:** The main components of the HAZMATH FE/Graph library are:

1. **Basic FE:**  Low order (up to order 2) continuous FE and mixed FE discretizations for Darcy's flow and scalar elliptic equations; Stable discretizations for Stokes and linear elasticity; Discretization for full Maxwell's equations using Nedelec and Raviart-Thomas elements.

2. **Solvers:** Unsmoothed Aggregation Algebraic Multigrid Methods (UA-AMG); Preconditioned Krylov subspace methods.

3. **HAZNICS:** Collaboration with Simula; Interface with Python and use of HAZMATH solvers in applications modeled by [FEniCS](https://fenicsproject.org/) finite element libraries. The SWIG module `haznics` for legacy FEniCS is in the branch `haznics-swigs`: `git clone -b haznics-swigs https://github.com/HAZmathTeam/hazmath.git hazmath-swig`, see [how to install it](examples/haznicsx/README.md#the-older-version-with-swig-and-fenics).

4. **haznicsx:** Python package with HAZMATH preconditioners for [DOLFINx](https://github.com/FEniCS/dolfinx) and [PETSc](https://petsc.org), the successor of the SWIG-based HAZNICS module for legacy FEniCS: AMG and fractional AMG, and HX (auxiliary space) preconditioners for H(curl) and H(div) in 2D and 3D, usable as petsc4py preconditioners or on their own. See [python/README.md](python/README.md).

5. **Interfaces with External Libraries:** Some routines require a direct linear solver and these depend on the [SuiteSparse](http://faculty.cse.tamu.edu/davis/suitesparse.html) library (by Tim Davis, Texas A & M), which the user needs to install. We also provide an interface for using [Multigraph 2.1](http://ccom.ucsd.edu/~reb/software.html) (by Randolph E Bank, UCSD) as a solver.  

---

**System Requirements:** The library should build on any standard Linux OS or MAC OS X, using cmake (>=3.12).  After downloading type ```make help``` for a quick guide to building:

```
$$ make help
=============================================================
                         HAZMATH
-------------------------------------------------------------
Quick start: 1. Edit "haz_config/hazmath.mk" as needed.
             2. Type "make config" ;
                and then  "make install"
=============================================================
 make config           # set environment to build
 make config CC=gcc    # set a specific C compiler
 make config debug=yes # compiler's debug options ON
 make config int64=yes # 64-bit INT (long long); default: 32-bit int
 make headers          # function defs in include/hazmath.h
 make docs	       # install documentations for HAZMATH
      		       # (!need to set doxygen=yes!)
 make                  # compile/link libhazmath
 make install          # install libhazmath and examples
 make clean            # remove *.o and *~ files
 make distclean        # delete the build directory
=============================================================
*More user defined options can go in "haz_config/hazmath.mk"*
```

**Integer width (`INT`).** By default `INT` is a 32-bit `int`. For problems with
more than about 2.1·10⁹ indices (array sizes, nonzeros, mesh entities) configure
with 64-bit `INT` (`long long`), together with the other options, for example

```
make config suitesparse=yes lapack=yes shared=yes int64=yes
make install
```

`make config` writes the choice to `include/haz_int.h` (`#define HAZ_INT64 1` or `0`),
which `include/macro.h` reads; do not edit either file by hand. UMFPACK follows
the setting (`umfpack_dl_*` for 64-bit, `umfpack_di_*` for 32-bit).

`sizeof(INT)` is part of the binary interface: after changing the width, rebuild
everything compiled against HAZmath, e.g. `make -B` in each example (`make -B`
rebuilds every target; note that `make clean` in an example also deletes its
`output/`). `make` alone does not notice the change, and code compiled with one
width and linked with a library of the other width gives wrong results.

---

**Licensing:** This software is a free software distributed under the MIT License. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE. See further details about the [MIT License](https://opensource.org/licenses/MIT) at the [Open Source Initiative Licenses](https://opensource.org/licenses/) page.


(c) 2009- by X. Hu, J. Adler, L. Zikatanov 

---
