---
title: HAZmath
---

## HAZmath: A Simple Finite Element, Graph, and Solver Library
---

**Authors:** [Xiaozhe \***H**\*u (Tufts)](https://xiaozhehu.math.tufts.edu/), [James \***A**\*dler (Tufts)](https://jadler.math.tufts.edu/), [Ludmil \***Z**\*ikatanov (Penn State)](https://ludmil02.github.io/)

**Contributors:**

- ***HAZNICS (HAZMATH+FEniCS) and Python interface:*** [Ana Budisa](https://scholar.google.com/citations?user=GKcq1lIAAAAJ&hl=en) (Expert Analytics, Norway), [Miroslav Kuchta](https://scholar.google.com/citations?user=NN7zHvYAAAAJ&hl=en) (Simula, Norway), [Kent-Andre Mardal](https://scholar.google.com/citations?user=HvwhCysAAAAJ&hl=en) (Simula, Univ Oslo, Norway).
- ***Python package haznicsx (DOLFINx and PETSc):*** [Jørgen S. Dokken](https://scholar.google.com/citations?user=hfeXoYMAAAAJ&hl=en) (Simula, Norway).
- ***Rational Approximation of Functions***: [Clemens Hofreither](https://scholar.google.com/citations?user=7AbCHowAAAAJ&hl=en) (Dynatrace, Austria)
- ***Grid refinement and adaptive FE***: [Yuwen Li](https://scholar.google.com/citations?user=7kpkBewAAAAJ&hl=en) (Zhejiang University, China)
- ***Geometric MultiGrid:*** [Johannes Kraus](https://scholar.google.com/citations?user=ZaiMI8gAAAAJ&hl=en) (Universitat Duisburg-Essen, Germany), [Peter Ohm](https://scholar.google.com/citations?user=QiixYqMAAAAJ&hl=en) (RIKEN, Japan), [Yunrong Zhu](https://scholar.google.com/citations?user=dAtrxjQAAAAJ&hl=en) (Idaho State).

---

### Examples on the web

- [**Convection-diffusion problems**](convection_diffusion/): monotone EAFE discretization and the multigrid method based on graph matching, with convergence histories, coarsening, and ordering.
- [**Adaptive finite elements**](adaptive/): a posteriori error estimates and adaptive refinement.
- [**3D-1D test problem**](3d1d_test/): a one-dimensional problem on a network of vessels coupled with a three-dimensional problem in the tissue around it, solved with metric AMG.

---

**Overview:** The HAZMATH Finite Element (FE) and Solver library is built from C (C99 compatible) source files and provides software components that can be used to simulate physical/social phenomena described by Partial Differential Equations (PDEs), systems of PDEs, or graphs. We have included several standard discretizations for PDEs, often used in various applications. Our examples range from simple scalar elliptic PDEs to systems of PDEs, include time-dependent and nonlinear problems, and contain methods for the solution of linear systems. 
 
Our aim is to provide a basic tool, which can be used to tackle specific problems on demand. We do not intend to create a universal package that contains all discretizations available. HAZMATH contains the software to solve numerical models based on finite-element/volume/difference discretizations, and our team can assist in tweaking and adjusting these basic tools to meet the demands of the specific application. Thus, we aim to complement the user's expertise and help build application-specific packages.

---

**Components:** The main components of the HAZMATH FE/Graph library are:

1. **Basic FE:**  Low order (up to order 2) continuous FE and mixed FE discretizations for Darcy's flow and scalar elliptic equations; Stable discretizations for Stokes and linear elasticity; Discretization for full Maxwell's equations using Nedelec and Raviart-Thomas elements.

2. **Solvers:** Unsmoothed Aggregation Algebraic Multigrid Methods (UA-AMG); Preconditioned Krylov subspace methods; the multigrid method based on graph matching for convection-diffusion equations of H. Kim, J. Xu and L. Zikatanov ([doi:10.1002/nla.317](https://doi.org/10.1002/nla.317), [doi:10.1023/A:1027378015262](https://doi.org/10.1023/A:1027378015262)), used with the monotone edge-averaged finite element (EAFE) discretization of J. Xu and L. Zikatanov ([doi:10.1090/S0025-5718-99-01148-5](https://doi.org/10.1090/S0025-5718-99-01148-5)) in `examples/eafe_conv_diff`; an algebraic multilevel multigraph preconditioner written from the [preprint](https://ccom.ucsd.edu/~reb/reports/a88.pdf.gz) of R. E. Bank and R. K. Smith.

3. **HAZNICS:** Collaboration with Simula; Interface with Python and use of HAZMATH solvers in applications modeled by [FEniCS](https://fenicsproject.org/) finite element libraries.

4. **haznicsx:** Python package with HAZMATH preconditioners for [DOLFINx](https://github.com/FEniCS/dolfinx) and [PETSc](https://petsc.org), the successor of the SWIG-based HAZNICS module for legacy FEniCS: AMG and fractional AMG, and HX (auxiliary space) preconditioners for H(curl) and H(div) in 2D and 3D, usable as petsc4py preconditioners or on their own. See [python/README.md](https://github.com/HAZmathTeam/hazmath/blob/main/python/README.md).

5. **Interfaces with External Libraries:** Some routines require a direct linear solver and these depend on the [SuiteSparse](http://faculty.cse.tamu.edu/davis/suitesparse.html) library (by Tim Davis, Texas A & M), which the user needs to install. We also provide an interface for using [Multigraph 2.1](http://ccom.ucsd.edu/~reb/software.html) (by Randolph E Bank, UCSD) as a solver.  

---

**System Requirements:** The library should build on any standard Linux OS or MAC OS X, using cmake (>=3.12).

---

**Licensing:** This software is a free software distributed under the MIT License. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE. See further details about the [MIT License](https://opensource.org/licenses/MIT) at the [Open Source Initiative Licenses](https://opensource.org/licenses/) page.


(c) 2009- by X. Hu, J. Adler, L. Zikatanov 
