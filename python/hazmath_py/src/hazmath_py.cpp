// This file is part of HAZmath (https://github.com/HAZmathTeam/hazmath)
//
// SPDX-License-Identifier:    MIT
//
// nanobind bindings for HAZmath, separate from haznicsx. Matrices
// are CSR arrays (INT indices, float64 values), checked by the Python package
// (hazmath_py/__init__.py) before they come here.
//
// To add an object made by a create_...() function of libhazmath: a class that
// owns it, with a destructor that calls its free_...() function, and an m.def
// that calls create_...(). See KXZ below.

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

extern "C"
{
#include "hazmath.h"
}

namespace nb = nanobind;
using namespace nb::literals;

namespace
{
template <typename T>
using array1d = nb::ndarray<T, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
template <typename T>
using array2d = nb::ndarray<T, nb::ndim<2>, nb::c_contig, nb::device::cpu>;

/// HAZmath is not known to be thread safe, so all HAZmath calls are
/// serialised. The GIL is released during them.
std::mutex hazmath_mutex;

/// @brief A dCSRmat over the CSR arrays of a square matrix (no copy).
template <typename T>
dCSRmat square_csr(const array1d<const INT>& indptr,
                   const array1d<const INT>& indices, const array1d<T>& data)
{
  if (indptr.size() < 2)
    throw std::invalid_argument("The matrix has no rows");
  dCSRmat A{};
  A.row = A.col = static_cast<INT>(indptr.size() - 1);
  // dCSRmat has non-const pointers, but HAZmath only reads the matrix
  A.IA = const_cast<INT*>(indptr.data());
  A.JA = const_cast<INT*>(indices.data());
  A.val = const_cast<REAL*>(data.data());
  A.nnz = A.IA[A.row];
  if (indices.size() != static_cast<std::size_t>(A.nnz)
      or data.size() != static_cast<std::size_t>(A.nnz))
  {
    throw std::invalid_argument("indices and data must have length indptr[-1]");
  }
  if (A.nnz == 0)
    throw std::invalid_argument("The matrix has no entries");
  return A;
}

/// @brief A NumPy array that owns the values of a vector.
template <typename T, std::size_t N>
nb::ndarray<nb::numpy, T, nb::ndim<N>> to_numpy(std::vector<T>&& values,
                                                const std::size_t (&shape)[N])
{
  std::vector<T>* v = new std::vector<T>(std::move(values));
  nb::capsule owner(v, [](void* p) noexcept
                    { delete static_cast<std::vector<T>*>(p); });
  return nb::ndarray<nb::numpy, T, nb::ndim<N>>(v->data(), N, shape, owner);
}

/// @brief Uniform mesh of the unit cube (mesh_cube_init).
/// @param[in] dim Spatial dimension.
/// @param[in] ndiv Number of intervals on every side.
/// @return Vertices, simplices and boundary codes of the vertices.
nb::tuple cube_mesh(INT dim, INT ndiv)
{
  if (dim < 2 or dim > 5)
    throw std::invalid_argument("dim must be 2, 3, 4 or 5");
  if (ndiv < 1)
    throw std::invalid_argument("There must be at least one interval");
  // the number of entries in the array of the simplices, ndiv^dim dim! (dim+1),
  // is larger than that of the coordinates
  double entries = dim + 1;
  for (INT k = 1; k <= dim; ++k)
    entries *= static_cast<double>(ndiv) * k;
  if (entries > static_cast<double>(std::numeric_limits<INT>::max()))
    throw std::invalid_argument("The mesh is too large for HAZmath's INT");
  const std::size_t d = dim;
  std::vector<double> x;
  std::vector<INT> cells, codes;
  {
    nb::gil_scoped_release release;
    std::lock_guard lock(hazmath_mutex);
    // 11: uniform refinement, as in examples/eafe_conv_diff
    scomplex** sc = mesh_cube_init(dim, ndiv, 11);
    x.assign(sc[0]->x, sc[0]->x + sc[0]->nv * d);
    cells.assign(sc[0]->nodes, sc[0]->nodes + sc[0]->ns * (d + 1));
    codes.assign(sc[0]->bndry, sc[0]->bndry + sc[0]->nv);
    haz_scomplex_free(sc[0]);
    std::free(sc);
  }
  const std::size_t nv = codes.size(), ns = cells.size() / (d + 1);
  return nb::make_tuple(to_numpy<double, 2>(std::move(x), {nv, d}),
                        to_numpy<INT, 2>(std::move(cells), {ns, d + 1}),
                        to_numpy<INT, 1>(std::move(codes), {nv}));
}

/// @brief The CSR arrays, sorted in each row, of the stiffness matrix of the
/// Laplacian with linear elements and no boundary conditions
/// (assemble_p1_stiffness).
/// @param[in] x Coordinates of the vertices, one vertex in a row.
/// @param[in] cells Vertices of the simplices, one simplex in a row.
nb::tuple laplacian(array2d<const double> x, array2d<const INT> cells)
{
  const std::size_t nv = x.shape(0), dim = x.shape(1), ns = cells.shape(0);
  if (dim < 1 or cells.shape(1) != dim + 1)
    throw std::invalid_argument("cells must have one column more than x");
  if (ns == 0)
    throw std::invalid_argument("There are no cells");
  // bound for the number of nonzeros
  const std::size_t largest = std::numeric_limits<INT>::max();
  if (nv > largest / dim or ns > (largest - nv) / (dim * (dim + 1)))
    throw std::invalid_argument("The mesh is too large for HAZmath's INT");
  std::vector<char> used(nv, 0);
  for (std::size_t k = 0; k < ns * (dim + 1); ++k)
  {
    const INT v = cells.data()[k];
    if (v < 0 or static_cast<std::size_t>(v) >= nv)
      throw std::invalid_argument("A vertex number in cells is out of range");
    used[v] = 1;
  }
  if (std::ranges::find(used, 0) != used.end())
    throw std::invalid_argument("There are vertices that are in no cell");

  // only what sc_vols and assemble_p1_stiffness use
  std::vector<REAL> vols(ns);
  scomplex sc{};
  sc.dim = sc.nbig = static_cast<INT>(dim);
  sc.nv = static_cast<INT>(nv);
  sc.ns = static_cast<INT>(ns);
  sc.factorial = 1.0;
  for (std::size_t k = 2; k <= dim; ++k)
    sc.factorial *= static_cast<REAL>(k);
  sc.nodes = const_cast<INT*>(cells.data());
  sc.x = const_cast<REAL*>(x.data());
  sc.vols = vols.data();

  std::vector<INT> ia, ja;
  std::vector<double> val;
  bool degenerate;
  {
    nb::gil_scoped_release release;
    std::lock_guard lock(hazmath_mutex);
    sc_vols(&sc);
    degenerate = not std::ranges::all_of(vols, [](REAL v) { return v > 0.0; });
    if (not degenerate)
    {
      dCSRmat S = assemble_p1_stiffness(&sc);
      ia.assign(S.IA, S.IA + S.row + 1);
      ja.assign(S.JA, S.JA + S.nnz);
      val.assign(S.val, S.val + S.nnz);
      dcsr_free(&S);
    }
  }
  if (degenerate)
    throw std::invalid_argument("There are cells with zero volume");
  const std::size_t nnz = ja.size();
  return nb::make_tuple(to_numpy<INT, 1>(std::move(ia), {nv + 1}),
                        to_numpy<INT, 1>(std::move(ja), {nnz}),
                        to_numpy<double, 1>(std::move(val), {nnz}));
}

/// @brief The graph matching multigrid preconditioner, from
/// `create_precond_kxz`. Owns the preconditioner.
class KXZ
{
public:
  /// @brief Take ownership of a preconditioner.
  /// @param[in] pc Preconditioner from `create_precond_kxz`.
  /// @param[in] size Number of rows of the matrix.
  KXZ(precond* pc, INT size) : _pc(pc), _size(size) {}

  KXZ(const KXZ&) = delete;
  KXZ& operator=(const KXZ&) = delete;

  /// Destructor
  ~KXZ()
  {
    std::lock_guard lock(hazmath_mutex);
    free_precond_kxz(_pc);
  }

  /// @brief One W-cycle, `z = B r`.
  /// @param[in] r Input vector, not modified.
  /// @param[out] z Output vector; must not overlap r.
  void apply(array1d<const double> r, array1d<double> z)
  {
    const std::size_t n = static_cast<std::size_t>(_size);
    if (r.size() != n or z.size() != n)
    {
      throw std::invalid_argument("r and z must have length "
                                  + std::to_string(_size));
    }
    // the cycle needs r after it starts to compute z
    if (r.data() < z.data() + n and z.data() < r.data() + n)
      throw std::invalid_argument("r and z must not overlap");
    nb::gil_scoped_release release;
    std::lock_guard lock(hazmath_mutex);
    _pc->fct(const_cast<REAL*>(r.data()), z.data(), _pc->data);
  }

  /// Number of rows of the matrix
  INT size() const { return _size; }

  /// Number of levels
  INT levels() const { return haz_kxz_levels(_pc->data); }

  /// Setup time in seconds, measured by HAZmath
  double setup_time() const { return _pc->setup_time; }

private:
  precond* _pc;
  INT _size;
};

} // namespace

NB_MODULE(_hazmath_py, m)
{
  m.doc() = "HAZmath objects (nanobind bindings)";
  // Size in bytes of HAZmath's index type INT (4 or 8)
  m.attr("INT_SIZE") = sizeof(INT);

  nb::class_<KXZ>(m, "KXZ", "Graph matching multigrid preconditioner")
      // z must not be converted: a converted copy would receive the result
      .def("apply", &KXZ::apply, "r"_a, "z"_a.noconvert(),
           "Compute z = B r in place (one W-cycle). r is not modified.")
      .def_prop_ro("size", &KXZ::size)
      .def_prop_ro("levels", &KXZ::levels)
      .def_prop_ro("setup_time", &KXZ::setup_time);

  m.def(
      "kxz",
      [](array1d<const INT> indptr, array1d<const INT> indices,
         array1d<const double> data, int print_level)
      {
        dCSRmat A = square_csr(indptr, indices, data);
        precond* pc;
        {
          nb::gil_scoped_release release;
          std::lock_guard lock(hazmath_mutex);
          pc = create_precond_kxz(&A, static_cast<SHORT>(print_level));
        }
        if (!pc)
        {
          throw std::runtime_error("HAZmath KXZ setup failed: zero diagonal "
                                   "entry or singular matrix");
        }
        return new KXZ(pc, A.row);
      },
      "indptr"_a, "indices"_a, "data"_a, "print_level"_a,
      nb::rv_policy::take_ownership,
      "Graph matching multigrid preconditioner (create_precond_kxz)");

  m.def(
      "kxz_aggregates",
      [](array1d<const INT> indptr, array1d<const INT> indices,
         array1d<const double> data)
      {
        dCSRmat A = square_csr(indptr, indices, data);
        std::vector<INT> agg(A.row);
        INT nc;
        {
          nb::gil_scoped_release release;
          std::lock_guard lock(hazmath_mutex);
          nc = haz_kxz_aggregates(&A, agg.data());
        }
        if (nc < 0)
          throw std::invalid_argument("The matrix has a zero diagonal entry");
        const std::size_t n = agg.size();
        return to_numpy<INT, 1>(std::move(agg), {n});
      },
      "indptr"_a, "indices"_a, "data"_a,
      "Aggregates of the graph matching, on one level (haz_kxz_aggregates)");

  m.def(
      "kxz_components",
      [](array1d<const INT> indptr, array1d<const INT> indices,
         array1d<const double> data)
      {
        dCSRmat A = square_csr(indptr, indices, data);
        std::vector<INT> comp(A.row);
        {
          nb::gil_scoped_release release;
          std::lock_guard lock(hazmath_mutex);
          haz_kxz_ordering(&A, comp.data());
        }
        const std::size_t n = comp.size();
        return to_numpy<INT, 1>(std::move(comp), {n});
      },
      "indptr"_a, "indices"_a, "data"_a,
      "Strongly connected components for the smoother (haz_kxz_ordering)");

  m.def("cube_mesh", &cube_mesh, "dim"_a, "ndiv"_a,
        "Uniform mesh of the unit cube (mesh_cube_init)");

  // the arguments of the next three are made by hazmath_py.eafe
  m.def("laplacian", &laplacian, "x"_a, "cells"_a,
        "CSR arrays of the stiffness matrix of the Laplacian");

  m.def(
      "eafe_edges",
      [](array1d<const INT> indptr, array1d<const INT> indices,
         array2d<const double> x, INT k0, INT k1)
      {
        dCSRmat A{};
        A.row = A.col = static_cast<INT>(indptr.size() - 1);
        A.IA = const_cast<INT*>(indptr.data());
        A.JA = const_cast<INT*>(indices.data());
        A.nnz = A.IA[A.row];
        if (k0 < 0 or k1 < k0 or k1 > A.nnz)
          throw std::invalid_argument("Nonzeros out of range");
        const std::size_t n = k1 - k0, dim = x.shape(1);
        std::vector<double> xe(3 * n * dim), dx(n * dim);
        if (n > 0)
        {
          eafe_edges(&A, static_cast<INT>(dim), x.data(), k0, k1, xe.data(),
                     dx.data());
        }
        return nb::make_tuple(to_numpy<double, 3>(std::move(xe), {n, 3, dim}),
                              to_numpy<double, 2>(std::move(dx), {n, dim}));
      },
      "indptr"_a, "indices"_a, "x"_a, "k0"_a, "k1"_a,
      "Points on the edges and x_i - x_j, for nonzeros k0,...,k1-1");

  m.def(
      "eafe_schur",
      [](array1d<const INT> indptr, array1d<const INT> indices,
         array1d<double> data, array1d<const double> alpha,
         array1d<const double> bdx)
      {
        dCSRmat A = square_csr(indptr, indices, data);
        if (alpha.size() != data.size() or bdx.size() != data.size())
          throw std::invalid_argument("alpha, bdx, data: different lengths");
        eafe_schur(&A, alpha.data(), bdx.data());
      },
      "indptr"_a, "indices"_a, "data"_a.noconvert(), "alpha"_a, "bdx"_a,
      "Stiffness matrix of the Laplacian to EAFE matrix, in place");
}
