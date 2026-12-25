/*! \file src/solver/haz_kxz.c
 *
 * \brief Multigrid method based on graph matching of
 *
 *        H. Kim, J. Xu and L. Zikatanov, "A multigrid method based on
 *        graph matching for convection-diffusion equations", Numer. Linear
 *        Algebra Appl. 10 (2003) 181--195,
 *
 *        following the Fortran code of H. Kim and L. Zikatanov (solv_multi_gmres.f,
 *        the_mg_gmres.f, permu.f): heaviest-edge matching, zero rows of P
 *        for isolated vertices, A_c = P^T A P without dropping, Tarjan
 *        ordering with theta = 1, pointwise forward Gauss-Seidel. Changes:
 *        unmatched vertices join the strongest neighboring pair, W-cycle,
 *        coarsening until there are at most KXZ_NDIRECT unknowns, where
 *        the system is solved with the sparse direct solver (UMFPACK in a
 *        SuiteSparse build, otherwise the one in hazmath_direct.c).
 *
 *        The method is for M-matrices, in general nonsymmetric. It can
 *        also be used for a matrix A which is not an M-matrix, but can be
 *        preconditioned by its M-matrix part A_M (the positive
 *        off-diagonal entries of A are added to the diagonal of their row):
 *        call haz_kxz_setup() with A_M and use the result as a preconditioner
 *        in GMRES for A. A_M is computed by haz_kxz_mmatrix();
 *        create_precond_kxz() in precond_setup.c does all this, while
 *        haz_kxz_setup() uses the matrix as it is given.
 *
 *        "(KXZ x)" refers to section or theorem x of the paper above.
 *        Tarjan: R. Tarjan, SIAM J. Comput. 1 (1972) 146--160.
 *
 *        HAZmath routines used: dcsr_sympat and dcsr_trans (structurally
 *        symmetric pattern, sorted columns; with such a pattern A^T has
 *        the pattern of A, so a_ji is At.val[k] when a_ij is A.val[k]),
 *        run_dfs (Tarjan's strongly connected components), dcsr_rap_agg
 *        (P^T A P), smoother_dcsr_gs_ord (Gauss-Seidel in the Tarjan
 *        order), dcsr_mxv and dcsr_aAxpy (transfers and residuals),
 *        factorize_HAZ and hazmath_solve (direct solve on the coarsest
 *        level).
 *        haz_kxz_components (the ordering) is also meant for use outside
 *        this file.
 *
 *  Created by Ludmil Zikatanov on 20261130 (with AI assistance, Claude
 *  Opus 5.5, Anthropic).
 */
#include "hazmath.h"

#define KXZ_TAU 1e-12  /* relative tolerance of the arc rule, as in permu.f (Fortran code) */
#define KXZ_NDIRECT 100 /* direct solve on a level with at most so many unknowns */

/* one level of the hierarchy */
typedef struct {
  dCSRmat A;     /* structurally symmetric, sorted columns */
  INT *ord;      /* smoother ordering pi: components of D_theta(A) in Tarjan order */
  REAL *dinv;    /* 1/a_ii */
  INT nblk, maxnb; /* number of components and size of the largest */
  dCSRmat P, R;  /* prolongation (n x nc, zero rows for isolated vertices), R = P^T */
  REAL *b, *x, *r;  /* work vectors of size n */
} haz_kxz_level;

typedef struct {
  INT nlev;
  haz_kxz_level *lev;
  void *Numeric; /* factorization of A on the coarsest level; NULL if A is diagonal there */
} haz_kxz_data;

/* B = A with the pattern of A + A^T (dcsr_sympat: explicit zeros for the
   missing transposed entries), columns sorted by transposing twice */
static void haz_kxz_symsort(dCSRmat *A, dCSRmat *B)
{
  dCSRmat S = dcsr_sympat(A), T;
  dcsr_trans(&S, &T);
  dcsr_trans(&T, B);
  dcsr_free(&S); dcsr_free(&T);
}

/*!
 * \fn iCSRmat *haz_kxz_components(const dCSRmat *A, const dCSRmat *At, const REAL theta)
 *
 * \brief Strongly connected components of D_theta(A) (KXZ section 4): with
 *        nu_ij = max(-a_ij, 0), arc i->j iff (nu_ij, nu_ji) != (0,0) and
 *        nu_ij >= (1-tau) nu_ji / theta. Computed by run_dfs: component s
 *        is JA[IA[s]..IA[s+1]-1], components in the order in which
 *        Tarjan's search completes them (Tarjan 1972: the components
 *        a row depends on come first)
 *
 * \param A      structurally symmetric matrix with sorted columns
 * \param At     its transpose (dcsr_trans); same pattern, so At->val[k]
 *               is a_ji when A->val[k] is a_ij
 * \param theta  threshold, theta >= 1
 */
iCSRmat *haz_kxz_components(const dCSRmat *A, const dCSRmat *At, const REAL theta)
{
  INT n = A->row, i, k, p;
  INT *di = (INT *)calloc(n + 1, sizeof(INT));
  INT *dj = (INT *)malloc((A->nnz > 0 ? A->nnz : 1) * sizeof(INT));
  const REAL c = (1.0 - KXZ_TAU) / theta;
  for (i = 0; i < n; i++) {
    p = di[i];
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) {
      INT j = A->JA[k];
      if (j == i) continue;
      REAL a = fmax(-A->val[k], 0.0), b = fmax(-At->val[k], 0.0);
      if (a == 0.0 && b == 0.0) continue;
      if (a >= c * b) dj[p++] = j;
    }
    di[i + 1] = p;
  }
  iCSRmat *scc = run_dfs(n, di, dj);
  free(di); free(dj);
  return scc;
}

/* matching (KXZ section 4; match00/heavedg in the Fortran the_mg_gmres.f) and
   join step: agg[i] = aggregate of i, -1 for isolated vertices;
   returns the number of aggregates */
static INT haz_kxz_match(const dCSRmat *A, const dCSRmat *At, const REAL *dinv, INT *agg)
{
  INT n = A->row, i, k, nc = 0;
  INT *iso = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
#define KXZ_EDGE(k_, i_) (A->JA[k_] != (i_) && !(A->val[k_] == 0.0 && At->val[k_] == 0.0))
  for (i = 0; i < n; i++) {
    iso[i] = 1; agg[i] = -1;
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) if (KXZ_EDGE(k, i)) { iso[i] = 0; break; }
  }
  /* step 1: heaviest edge, w_kj = a_kj^2 / |a_kk a_jj| (heavedg),
     vertices in decreasing order; agg[i] = -2 marks unmatched vertices */
  for (i = n - 1; i >= 0; i--) {
    if (iso[i] || agg[i] >= 0) continue;
    INT best = -1; REAL wbest = -1.0;
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) {
      INT j = A->JA[k];
      if (!KXZ_EDGE(k, i) || agg[j] >= 0) continue;
      REAL w = A->val[k] * A->val[k] * fabs(dinv[i] * dinv[j]);
      if (w > wbest) { wbest = w; best = j; }
    }
    if (best < 0) { agg[i] = -2; continue; }
    agg[i] = agg[best] = nc++;
  }
  /* step 2: unmatched vertices join the neighbor with the largest
     |a_kj| + |a_jk|; all its neighbors are already in pairs, since none
     was free when it was visited */
  for (i = 0; i < n; i++) {
    if (agg[i] != -2) continue;
    INT best = -1; REAL sbest = -1.0;
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) {
      if (!KXZ_EDGE(k, i)) continue;
      REAL s = fabs(A->val[k]) + fabs(At->val[k]);
      if (s > sbest) { sbest = s; best = A->JA[k]; }
    }
    agg[i] = agg[best];
  }
#undef KXZ_EDGE
  free(iso);
  return nc;
}

/*!
 * \fn INT haz_kxz_aggregates(dCSRmat *A, INT *agg)
 *
 * \brief The aggregates (matching and join step) of one level, as in
 *        haz_kxz_setup(). For pictures and tests
 *
 * \param A    square matrix (CSR)
 * \param agg  output, size A->row: the aggregate of every vertex, -1 for
 *             isolated vertices
 *
 * \return the number of aggregates; -1 if there is a zero diagonal entry
 */
INT haz_kxz_aggregates(dCSRmat *A, INT *agg)
{
  dCSRmat B, Bt;
  INT i, k, nc = 0;
  haz_kxz_symsort(A, &B);
  dcsr_trans(&B, &Bt);
  REAL *dinv = (REAL *)calloc(B.row > 0 ? B.row : 1, sizeof(REAL));
  for (i = 0; i < B.row; i++) {
    for (k = B.IA[i]; k < B.IA[i + 1]; k++)
      if (B.JA[k] == i && B.val[k] != 0.0) dinv[i] = 1.0 / B.val[k];
    if (dinv[i] == 0.0) nc = -1;
  }
  if (nc == 0) nc = haz_kxz_match(&B, &Bt, dinv, agg);
  free(dinv);
  dcsr_free(&B); dcsr_free(&Bt);
  return nc;
}

/*!
 * \fn INT haz_kxz_ordering(dCSRmat *A, INT *comp)
 *
 * \brief The strongly connected component of every vertex, numbered in the
 *        order of the smoother, see haz_kxz_components(); theta = 1 as in
 *        haz_kxz_setup(). For pictures and tests
 *
 * \param A     square matrix (CSR)
 * \param comp  output, size A->row: the component of every vertex
 *
 * \return the number of components
 */
INT haz_kxz_ordering(dCSRmat *A, INT *comp)
{
  dCSRmat B, Bt;
  haz_kxz_symsort(A, &B);
  dcsr_trans(&B, &Bt);
  iCSRmat *scc = haz_kxz_components(&B, &Bt, 1.0);
  INT s, k, nc = scc->row;
  for (s = 0; s < nc; s++)
    for (k = scc->IA[s]; k < scc->IA[s + 1]; k++) comp[scc->JA[k]] = s;
  icsr_free(scc); free(scc);
  dcsr_free(&B); dcsr_free(&Bt);
  return nc;
}

/* x = A_K^{-1} b with the factorization from factorize_HAZ(). Only
   the size of the matrix is given: without values there is no iterative
   refinement in UMFPACK, and its transpose is not needed */
static void haz_kxz_direct(void *Numeric, INT n, const REAL *b, REAL *x)
{
  dCSRmat A0;
  dvector bv, xv;
  memset(&A0, 0, sizeof(dCSRmat));
  A0.row = A0.col = n;
  bv.row = xv.row = n; bv.val = (REAL *)b; xv.val = x;
  hazmath_solve(&A0, &bv, &xv, Numeric, 0);
}

static void haz_kxz_level_free(haz_kxz_level *L)
{
  dcsr_free(&L->A); dcsr_free(&L->P); dcsr_free(&L->R);
  free(L->ord); free(L->dinv);
  free(L->b); free(L->x); free(L->r);
}

/*!
 * \fn dCSRmat haz_kxz_mmatrix(const dCSRmat *A)
 *
 * \brief The M-matrix part A_M of A: the positive off-diagonal entries of
 *        A are added to the diagonal of their row. The row sums are those
 *        of A; if A has no positive off-diagonal entries, A_M = A.
 *
 * \param A  square matrix (CSR) with a diagonal entry in every row
 *
 * \return A_M (allocated here), with zeros in place of the entries that
 *         were added to the diagonal
 */
dCSRmat haz_kxz_mmatrix(const dCSRmat *A)
{
  dCSRmat M = dcsr_create(A->row, A->col, A->nnz);
  dcsr_cp((dCSRmat *)A, &M);
  for (INT i = 0; i < M.row; i++) {
    REAL add = 0.0;
    INT k, kd = -1;
    for (k = M.IA[i]; k < M.IA[i + 1]; k++) {
      if (M.JA[k] == i) kd = k;
      else if (M.val[k] > 0.0) { add += M.val[k]; M.val[k] = 0.0; }
    }
    if (kd >= 0) M.val[kd] += add;
  }
  return M;
}

/*!
 * \fn void *haz_kxz_setup(dCSRmat *A, const SHORT prtlvl)
 *
 * \brief Setup of the KXZ matching multigrid preconditioner
 *        (Kim-Xu-Zikatanov 2003)
 *
 * \param A       square matrix with nonzero diagonal (CSR), in general
 *                nonsymmetric: an M-matrix, or the M-matrix part of the
 *                matrix to be preconditioned (see the top of this file)
 * \param prtlvl  print level
 *
 * \return pointer to the preconditioner data, for haz_kxz_precond(); NULL
 *         if a level matrix has a zero diagonal entry or the matrix on
 *         the coarsest level is singular
 */
void *haz_kxz_setup(dCSRmat *A, const SHORT prtlvl)
{
  const REAL theta = 1.0;  /* arc rule (KXZ section 4); was a parameter:
                              const REAL theta = itparam->kxz_theta; */
  haz_kxz_data *mg = (haz_kxz_data *)calloc(1, sizeof(haz_kxz_data));
  INT cap = 16, k, i;
  mg->lev = (haz_kxz_level *)calloc(cap, sizeof(haz_kxz_level));
  haz_kxz_symsort(A, &mg->lev[0].A);
  for (k = 0;; k++) {
    haz_kxz_level *L = &mg->lev[k];
    INT n = L->A.row;
    mg->nlev = k + 1;
    dCSRmat At;                       /* same pattern as A: At.val[k] = a_ji */
    dcsr_trans(&L->A, &At);
    /* smoother: inverse diagonal and ordering */
    L->dinv = (REAL *)malloc((n > 0 ? n : 1) * sizeof(REAL));
    for (i = 0; i < n; i++) {
      REAL d = 0.0;
      for (INT q = L->A.IA[i]; q < L->A.IA[i + 1]; q++) if (L->A.JA[q] == i) d = L->A.val[q];
      if (d == 0.0) {
        fprintf(stderr, "\n%%%%%% haz_kxz_setup: zero diagonal entry in row %lld on level %lld\n",
                (long long)i, (long long)k);
        dcsr_free(&At);
        haz_kxz_free(mg);
        return NULL;
      }
      L->dinv[i] = 1.0 / d;
    }
    iCSRmat *scc = haz_kxz_components(&L->A, &At, theta);
    L->nblk = scc->row; L->maxnb = 0;
    for (INT s = 0; s < scc->row; s++)
      if (scc->IA[s + 1] - scc->IA[s] > L->maxnb) L->maxnb = scc->IA[s + 1] - scc->IA[s];
    L->ord = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
    memcpy(L->ord, scc->JA, n * sizeof(INT));
    icsr_free(scc); free(scc);
    L->b = (REAL *)calloc(n > 0 ? n : 1, sizeof(REAL));
    L->x = (REAL *)calloc(n > 0 ? n : 1, sizeof(REAL));
    L->r = (REAL *)calloc(n > 0 ? n : 1, sizeof(REAL));
    /* coarsest level: direct solve */
    if (n > 0 && n <= KXZ_NDIRECT) {
      dcsr_free(&At);
      mg->Numeric = factorize_HAZ(&L->A, 0, 0);
      INT ok = (mg->Numeric != NULL);
      if (ok) {                        /* one solve, to find a singular matrix */
        array_set(n, L->b, 1.0);
        haz_kxz_direct(mg->Numeric, n, L->b, L->x);
        for (i = 0; i < n; i++) if (!isfinite(L->x[i])) ok = 0;
      }
      if (!ok) {
        fprintf(stderr, "\n%%%%%% haz_kxz_setup: singular matrix on the coarsest level %lld\n",
                (long long)k);
        haz_kxz_free(mg);
        return NULL;
      }
      break;
    }
    /* aggregates; no edges (nc = 0): coarsest level, A_K diagonal */
    INT *agg = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
    INT nc = haz_kxz_match(&L->A, &At, L->dinv, agg);
    dcsr_free(&At);
    if (nc == 0) { free(agg); break; }
    INT np = 0;
    for (i = 0; i < n; i++) if (agg[i] >= 0) np++;
    L->P = dcsr_create(n, nc, np);
    np = 0;
    for (i = 0; i < n; i++) {
      L->P.IA[i] = np;
      if (agg[i] >= 0) { L->P.JA[np] = agg[i]; L->P.val[np] = 1.0; np++; }
    }
    L->P.IA[n] = np;
    free(agg);
    dcsr_trans(&L->P, &L->R);
    if (k + 1 >= cap) {
      cap *= 2;
      mg->lev = (haz_kxz_level *)realloc(mg->lev, cap * sizeof(haz_kxz_level));
      memset(mg->lev + k + 1, 0, (cap - k - 1) * sizeof(haz_kxz_level));
      L = &mg->lev[k];
    }
    dCSRmat Ac;
    dcsr_rap_agg(&L->R, &L->A, &L->P, &Ac);       /* P^T A P (KXZ Theorem 3.6: M-matrix if A is) */
    haz_kxz_symsort(&Ac, &mg->lev[k + 1].A);
    dcsr_free(&Ac);
  }
  if (prtlvl > PRINT_NONE) {
    INT nnza = 0;
    printf("\n KXZ matching multigrid (Kim-Xu-Zikatanov 2003), W-cycle: %lld levels\n",
           (long long)mg->nlev);
    printf("-----------------------------------------------------------------\n");
    printf("  Level   Num of rows      nnz(A)   components (max size)\n");
    printf("-----------------------------------------------------------------\n");
    for (k = 0; k < mg->nlev; k++) {
      haz_kxz_level *L = &mg->lev[k];
      nnza += L->A.nnz;
      printf(" %5lld %13lld %11lld %12lld (%lld)\n", (long long)k, (long long)L->A.row,
             (long long)L->A.nnz, (long long)L->nblk, (long long)L->maxnb);
    }
    printf("-----------------------------------------------------------------\n");
    printf("  Operator complexity (sum nnz(A_k) / nnz(A)) = %.3f\n",
           (REAL)nnza / (REAL)(mg->lev[0].A.nnz > 0 ? mg->lev[0].A.nnz : 1));
  }
  return mg;
}

/* x = M_k^{-1} b: W-cycle, one forward ordered
   Gauss-Seidel sweep before and after the two coarse corrections */
static void haz_kxz_wcycle(haz_kxz_data *mg, INT k, const REAL *b, REAL *x)
{
  haz_kxz_level *L = &mg->lev[k];
  INT n = L->A.row;
  dvector xv, bv;
  if (k == mg->nlev - 1 && mg->Numeric) {                     /* R_K = A_K^{-1} */
    haz_kxz_direct(mg->Numeric, n, b, x);
    return;
  }
  xv.row = bv.row = n; xv.val = x; bv.val = (REAL *)b;
  array_set(n, x, 0.0);
  smoother_dcsr_gs_ord(&xv, &L->A, &bv, L->ord, 1);           /* x1 = R b */
  if (k == mg->nlev - 1) return;                              /* A_K diagonal: R_K = A_K^{-1} */
  haz_kxz_level *C = &mg->lev[k + 1];
  for (INT g = 0; g < 2; g++) {
    array_cp(n, (REAL *)b, L->r); dcsr_aAxpy(-1.0, &L->A, x, L->r);
    dcsr_mxv(&L->R, L->r, C->b);                              /* P^T r */
    haz_kxz_wcycle(mg, k + 1, C->b, C->x);
    dcsr_aAxpy(1.0, &L->P, C->x, x);                          /* x += P x_c */
  }
  smoother_dcsr_gs_ord(&xv, &L->A, &bv, L->ord, 1);           /* x3 = x2 + R(b - A x2) */
}

/*!
 * \fn void haz_kxz_precond(REAL *r, REAL *z, void *data)
 *
 * \brief z = M^{-1} r for the KXZ preconditioner (precond.fct)
 */
void haz_kxz_precond(REAL *r, REAL *z, void *data)
{
  haz_kxz_wcycle((haz_kxz_data *)data, 0, r, z);
}

/*!
 * \fn INT haz_kxz_levels(void *data)
 *
 * \brief Number of levels of the KXZ hierarchy
 */
INT haz_kxz_levels(void *data)
{
  return ((haz_kxz_data *)data)->nlev;
}

/*!
 * \fn void haz_kxz_free(void *data)
 *
 * \brief Free the data from haz_kxz_setup()
 */
void haz_kxz_free(void *data)
{
  haz_kxz_data *mg = (haz_kxz_data *)data;
  if (!mg) return;
  for (INT k = 0; k < mg->nlev; k++) haz_kxz_level_free(&mg->lev[k]);
  free(mg->lev);
  if (mg->Numeric) hazmath_free_numeric(&mg->Numeric);
  free(mg);
}
