/*! \file src/assemble/eafe.c
 *
 * \brief Edge-averaged finite element (EAFE) discretization of
 *
 *            -div(alpha grad u + beta u),    alpha > 0,
 *
 *        with continuous linear elements in any spatial dimension, see
 *        J. Xu and L. Zikatanov, "A monotone finite element scheme for
 *        convection-diffusion equations", Math. Comp. 68 (1999) 1429--1446.
 *
 *        With S the stiffness matrix of the Laplacian, B(t) = t/(e^t-1)
 *        the Bernoulli function, m_E the midpoint of the edge
 *        E = (x_i,x_j) and alpha_E the harmonic mean of alpha on E,
 *
 *            a_ij = s_ij b_ij,   i != j,
 *            b_ij = alpha_E B(beta(m_E).(x_i-x_j)/alpha_E),
 *
 *        and the sum of the entries in every column of A is zero. Off the
 *        diagonal A is the Schur (elementwise) product of S and (b_ij). The
 *        same is true for the matrices of the elements; since b_ij depends
 *        only on the edge and not on the element, the product can be done
 *        after the assembly of S. b_ij > 0: if S is an M-matrix, so is A.
 */
#include "hazmath.h"

/* Bernoulli function t/(e^t-1), B(0)=1 */
static REAL eafe_bernoulli(const REAL t)
{
  return (t == 0e0) ? 1e0 : t / expm1(t);
}

/*!
 * \fn void eafe_schur(dCSRmat *A, const REAL *alpha, const REAL *bdx)
 *
 * \brief The EAFE matrix from the stiffness matrix of the Laplacian, by a
 *        Schur product off the diagonal; zero column sums
 *
 * \param A      I/O: on input the stiffness matrix S of the Laplacian with no
 *               boundary conditions; on output the EAFE matrix. Every row
 *               has a diagonal entry.
 * \param alpha  I: alpha[k] = alpha_E for the edge E = (x_i,x_j) of the k-th
 *               nonzero (i,j) of A; not used on the diagonal
 * \param bdx    I: bdx[k] = beta(m_E).(x_i-x_j)
 */
void eafe_schur(dCSRmat* A, const REAL* alpha, const REAL* bdx)
{
  INT i, j, k;
  REAL* colsum = (REAL*)calloc(A->col, sizeof(REAL));
  for (i = 0; i < A->row; i++)
  {
    for (k = A->IA[i]; k < A->IA[i + 1]; k++)
    {
      j = A->JA[k];
      if (j == i)
        continue;
      A->val[k] *= alpha[k] * eafe_bernoulli(bdx[k] / alpha[k]);
      colsum[j] += A->val[k];
    }
  }
  for (i = 0; i < A->row; i++)
    for (k = A->IA[i]; k < A->IA[i + 1]; k++)
      if (A->JA[k] == i)
        A->val[k] = -colsum[i];
  free(colsum);
}

/*!
 * \fn void eafe_edges(const dCSRmat *A, const INT dim, const REAL *x,
 *                     const INT k0, const INT k1, REAL *xe, REAL *dx)
 *
 * \brief Points on the edges of the nonzeros k0,...,k1-1 of A, where alpha
 *        and beta are needed (alpha_E with the 3 point Gauss quadrature)
 *
 * \param A    I: matrix whose nonzero (i,j) is the edge (x_i,x_j)
 * \param dim  I: spatial dimension
 * \param x    I: coordinates of the vertices, vertex i at x[i*dim]
 * \param k0   I: first nonzero
 * \param k1   I: last nonzero + 1
 * \param xe   O: 3 points for each nonzero, 3*(k1-k0)*dim REALs; the second
 *             one is the midpoint
 * \param dx   O: x_i-x_j, (k1-k0)*dim REALs
 */
void eafe_edges(const dCSRmat* A, const INT dim, const REAL* x, const INT k0,
                const INT k1, REAL* xe, REAL* dx)
{
  const REAL s = 0.5e0 * sqrt(0.6e0);
  const REAL gs[3] = {0.5e0 - s, 0.5e0, 0.5e0 + s};
  INT i = 0, k, q, l, i1 = A->row;
  /* the row of k0 */
  while (i1 - i > 1)
  {
    l = i + (i1 - i) / 2;
    if (A->IA[l] <= k0)
      i = l;
    else
      i1 = l;
  }
  for (k = k0; k < k1; k++)
  {
    while (A->IA[i + 1] <= k)
      i++;
    const REAL *xi = x + i * dim, *xj = x + A->JA[k] * dim;
    const size_t e = (size_t)(k - k0) * dim;
    for (l = 0; l < dim; l++)
    {
      dx[e + l] = xi[l] - xj[l];
      for (q = 0; q < 3; q++)
        xe[3 * e + q * dim + l] = xj[l] + gs[q] * dx[e + l];
    }
  }
}

/*!
 * \fn REAL eafe_harmonic(const REAL *a)
 *
 * \brief Harmonic mean of alpha on an edge from its values in the 3 points of
 *        eafe_edges
 */
REAL eafe_harmonic(const REAL* a)
{
  return 18e0 / (5e0 / a[0] + 8e0 / a[1] + 5e0 / a[2]);
}

/*!
 * \fn void eafe_dcsr(dCSRmat *A, const INT dim, const REAL *x,
 *                    void (*alpha)(REAL *,REAL *,REAL,INT,void *),
 *                    void (*beta)(REAL *,REAL *,REAL,INT,void *), void *param)
 *
 * \brief The EAFE matrix from the stiffness matrix of the Laplacian, with
 *        alpha and beta given as functions
 *
 * \param A      I/O: on input the stiffness matrix of the Laplacian with no
 *               boundary conditions (assemble_p1); on output the EAFE matrix
 * \param dim    I: spatial dimension
 * \param x      I: coordinates of the vertices, vertex i at x[i*dim]
 * \param alpha  I: alpha(val,x,0,dim,param), one value
 * \param beta   I: beta(val,x,0,dim,param), dim values
 * \param param  I: passed to alpha and beta
 */
void eafe_dcsr(dCSRmat* A, const INT dim, const REAL* x,
               void (*alpha)(REAL*, REAL*, REAL, INT, void*),
               void (*beta)(REAL*, REAL*, REAL, INT, void*), void* param)
{
  INT k, q, l;
  REAL a[3];
  REAL* aE = (REAL*)calloc(A->nnz, sizeof(REAL));
  REAL* bdx = (REAL*)calloc(A->nnz, sizeof(REAL));
  REAL *xe = (REAL*)calloc(5 * dim, sizeof(REAL)), *dx = xe + 3 * dim,
       *b = xe + 4 * dim;
  for (k = 0; k < A->nnz; k++)
  {
    eafe_edges(A, dim, x, k, k + 1, xe, dx);
    for (q = 0; q < 3; q++)
      alpha(&a[q], xe + q * dim, 0e0, dim, param);
    aE[k] = eafe_harmonic(a);
    beta(b, xe + dim, 0e0, dim, param);
    for (l = 0; l < dim; l++)
      bdx[k] += b[l] * dx[l];
  }
  eafe_schur(A, aE, bdx);
  free(aE);
  free(bdx);
  free(xe);
}
