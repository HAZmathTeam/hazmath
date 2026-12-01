/*! \file src/solver/haz_multigraph.c
 *
 * \brief Algebraic multilevel multigraph preconditioner of
 *
 *        R. E. Bank and R. K. Smith, "An algebraic multilevel multigraph
 *        algorithm", author's preprint,
 *        https://ccom.ucsd.edu/~reb/reports/a88.pdf.gz
 *
 *        Written from the preprint only. HAZmath contains and uses no
 *        translation or modification of R. E. Bank's MULTIGRAPH code, in
 *        whole or in part. This implementation may behave differently from
 *        MULTIGRAPH 2.1, and on some problems where MULTIGRAPH 2.1 works it
 *        may converge slowly or not at all. Bank's original, unmodified
 *        code can be called through src/interfaces/i_multigraph.c
 *        (examples/multigraph, make WITH_MGRAPH=yes MGRAPH_SRCDIR=...) when
 *        the user supplies its sources, which are not part of HAZmath.
 *
 *        The minimum degree ordering of the preprint is replaced by the
 *        approximate minimum degree ordering haz_amd() (src/graphs/amd.c),
 *        and the reverse Cuthill-McKee ordering used for coarsening by a
 *        breadth-first order from a far vertex of each connected component
 *        (run_dfs/run_bfs, src/graphs/bfs_dfs.c). Optional ordered smoother:
 *        ordering of Kim, Xu and Zikatanov, Numer. Linear Algebra Appl. 10
 *        (2003) 181--195, Section 4; Tarjan, SIAM J. Comput. 1 (1972)
 *        146--160; block solves as in Wang and Xu (1999). "(BS x.y)"
 *        refers to equation x.y of the preprint.
 *
 *  Created by Ludmil Zikatanov on 20261130 (with AI assistance, Claude
 *  Opus 5.5, Anthropic).
 */
#include "hazmath.h"
#include <float.h>
#include <stdint.h>

#define MG_NBINS 400          /* histogram bins for fill control (BS 4.5) */
#define MG_MAX_REFACTOR 10    /* maximal number of incomplete factorizations */

/* one level of the hierarchy */
typedef struct {
  dCSRmat A;     /* level matrix: structurally symmetric, diagonal stored,
                    sorted columns */
  INT *tpos;     /* tpos[k]: position of the transposed entry of A.val[k] */
  INT *blk;      /* block number of each vertex (NULL: one block) */
  REAL alpha;    /* pivot threshold alpha = mu*||A|| (BS 4.6) */
  /* incomplete factorization of P^T A P, P from the AMD ordering */
  INT *perm;     /* perm[q]: vertex at position q */
  INT *iu, *ju;  /* U by rows and L by columns, same pattern */
  REAL *u, *l;   /* values of U (row j) and of L (column j) */
  REAL *dinv;    /* modified inverse pivots D^dagger (BS 4.6) */
  INT exact;     /* nothing dropped and no pivot modified */
  INT nmod;      /* number of pivots modified by (BS 4.6) */
  REAL dmin;     /* smallest |pivot| */
  REAL dinvmax;  /* largest |D^dagger| */
  /* ordered smoother (Kim-Xu-Zikatanov 2003, Wang-Xu 1999) */
  INT ordered;   /* 1: block Gauss-Seidel over the strongly connected components */
  INT nblk, maxnb;
  INT *bia, *bja;   /* components in Tarjan order: vertices bja[bia[s]..bia[s+1]-1] */
  INT *bid, *bloc;  /* component of each vertex and its local index */
  REAL *sdinv;      /* modified inverse pivots of one-vertex components */
  REAL **bdense;    /* dense LU factors of components with 2..64 vertices */
  INT **bperm;
  dCSRmat *bmat;    /* components with more than 64 vertices */
  void **bnum;
  REAL *bscr;       /* scratch of size maxnb */
  REAL dtol_used;/* drop tolerance after fill control */
  /* transfer to the next level */
  dCSRmat W, V;  /* prolongation (n x nc) and restriction (nc x n) */
  /* work vectors of size n */
  REAL *b, *x, *r, *e, *t;
} haz_mg_level;

typedef struct {
  INT nlev;
  haz_mg_level *lev;
} haz_mg_data;

/*--------------------------------------------------------------------*/
/* small helpers                                                      */
/*--------------------------------------------------------------------*/
static int haz_mg_cmp_int(const void *a, const void *b)
{ INT x = *(const INT *)a, y = *(const INT *)b; return (x > y) - (x < y); }

static int haz_mg_cmp_real_desc(const void *a, const void *b)
{ REAL x = *(const REAL *)a, y = *(const REAL *)b; return (x < y) - (x > y); }

typedef struct { INT c; REAL u, l; } haz_mg_entry;
static int haz_mg_cmp_entry(const void *a, const void *b)
{ INT x = ((const haz_mg_entry *)a)->c, y = ((const haz_mg_entry *)b)->c; return (x > y) - (x < y); }

/* modified inverse of a pivot (BS 4.6) */
static inline REAL haz_mg_dinv(REAL d, REAL alpha)
{ return (fabs(d) > alpha) ? 1.0 / d : d / (alpha * alpha); }

/* B = A with the pattern of A + A^T and all diagonal entries stored
   (explicit zeros where A has no entry), sorted columns; duplicates of A
   are added */
static void haz_mg_sympat(const dCSRmat *A, dCSRmat *B)
{
  INT n = A->row, i, j, k, p, nnz = A->IA[n];
  INT *ti = (INT *)calloc(n + 1, sizeof(INT)), *tj = (INT *)calloc(nnz > 0 ? nnz : 1, sizeof(INT));
  INT *pos = (INT *)calloc(n > 0 ? n : 1, sizeof(INT)), *mark = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  REAL *x = (REAL *)calloc(n > 0 ? n : 1, sizeof(REAL));
  for (k = 0; k < nnz; k++) ti[A->JA[k] + 1]++;
  for (i = 0; i < n; i++) ti[i + 1] += ti[i];
  for (i = 0; i < n; i++) pos[i] = ti[i];
  for (i = 0; i < n; i++)
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) tj[pos[A->JA[k]]++] = i;
  for (i = 0; i < n; i++) mark[i] = -1;
  B->row = B->col = n;
  B->IA = (INT *)calloc(n + 1, sizeof(INT));
  for (i = 0; i < n; i++) {
    INT cnt = 1;
    mark[i] = i;
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) if (mark[j = A->JA[k]] != i) { mark[j] = i; cnt++; }
    for (k = ti[i]; k < ti[i + 1]; k++) if (mark[j = tj[k]] != i) { mark[j] = i; cnt++; }
    B->IA[i + 1] = B->IA[i] + cnt;
  }
  B->nnz = B->IA[n];
  B->JA = (INT *)malloc((B->nnz > 0 ? B->nnz : 1) * sizeof(INT));
  B->val = (REAL *)malloc((B->nnz > 0 ? B->nnz : 1) * sizeof(REAL));
  for (i = 0; i < n; i++) mark[i] = -1;
  for (i = 0; i < n; i++) {
    p = B->IA[i];
    mark[i] = i; B->JA[p++] = i;
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) if (mark[j = A->JA[k]] != i) { mark[j] = i; B->JA[p++] = j; }
    for (k = ti[i]; k < ti[i + 1]; k++) if (mark[j = tj[k]] != i) { mark[j] = i; B->JA[p++] = j; }
    qsort(B->JA + B->IA[i], B->IA[i + 1] - B->IA[i], sizeof(INT), haz_mg_cmp_int);
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) x[A->JA[k]] += A->val[k];
    for (k = B->IA[i]; k < B->IA[i + 1]; k++) { B->val[k] = x[B->JA[k]]; }
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) x[A->JA[k]] = 0.0;
  }
  free(ti); free(tj); free(pos); free(mark); free(x);
}

/* tpos[k] = position of the transposed entry; needs a structurally
   symmetric pattern with sorted columns */
static INT *haz_mg_tpos(const dCSRmat *A)
{
  INT n = A->row, i, k, j;
  INT *tp = (INT *)malloc((A->nnz > 0 ? A->nnz : 1) * sizeof(INT));
  INT *ptr = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  for (i = 0; i < n; i++) ptr[i] = A->IA[i];
  for (i = 0; i < n; i++)
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) {
      j = A->JA[k];
      while (ptr[j] < A->IA[j + 1] && A->JA[ptr[j]] < i) ptr[j]++;
      tp[k] = ptr[j]; /* A->JA[ptr[j]] == i by structural symmetry */
    }
  free(ptr);
  return tp;
}

static REAL haz_mg_norm_inf(const dCSRmat *A)
{
  REAL nrm = 0.0;
  for (INT i = 0; i < A->row; i++) {
    REAL s = 0.0;
    for (INT k = A->IA[i]; k < A->IA[i + 1]; k++) s += fabs(A->val[k]);
    if (s > nrm) nrm = s;
  }
  return nrm;
}

static REAL haz_mg_diag(const dCSRmat *A, INT i)
{
  for (INT k = A->IA[i]; k < A->IA[i + 1]; k++) if (A->JA[k] == i) return A->val[k];
  return 0.0;
}

/*--------------------------------------------------------------------*/
/* ordering (BS section 5)                                            */
/*--------------------------------------------------------------------*/
static void haz_mg_order(haz_mg_level *L, REAL eps)
{
  const dCSRmat *A = &L->A;
  INT n = A->row, i, j, k, p, q;
  REAL *d = (REAL *)malloc((n > 0 ? n : 1) * sizeof(REAL));
  INT *pair = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  INT *iperm = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  INT *gi, *gj;
  for (i = 0; i < n; i++) d[i] = haz_mg_diag(A, i);
  /* small diagonal entries: partner j maximizing |a_ij a_ji / a_jj| */
  for (i = 0; i < n; i++) {
    REAL best = 0.0;
    pair[i] = -1;
    if (fabs(d[i]) > L->alpha) continue;
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) {
      j = A->JA[k];
      if (j == i || fabs(d[j]) <= L->alpha) continue;
      REAL aij = A->val[k], aji = A->val[L->tpos[k]];
      if (aij == 0.0 || aji == 0.0) continue;
      REAL v = fabs(aij * aji / d[j]);
      if (v > best) { best = v; pair[i] = j; }
    }
  }
  /* filtered graph (BS 5.1), rows of paired i extended by adj(j) and j */
  gi = (INT *)calloc(n + 1, sizeof(INT));
  for (i = 0; i < n; i++) {
    INT cnt = 0;
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) {
      j = A->JA[k]; if (j == i) continue;
      REAL r = fmax(fabs(A->val[k]), fabs(A->val[L->tpos[k]]));
      if (r > eps * sqrt(fabs(d[i] * d[j]))) cnt++;
    }
    gi[i + 1] = cnt;
  }
  for (i = 0; i < n; i++) if (pair[i] >= 0) gi[i + 1] += gi[pair[i] + 1] + 1;
  for (i = 0; i < n; i++) gi[i + 1] += gi[i];
  gj = (INT *)malloc((gi[n] > 0 ? gi[n] : 1) * sizeof(INT));
  for (i = 0; i < n; i++) {
    p = gi[i];
    for (INT s = 0; s < 2; s++) {
      INT v = (s == 0) ? i : pair[i];
      if (v < 0) break;
      for (k = A->IA[v]; k < A->IA[v + 1]; k++) {
        j = A->JA[k]; if (j == v) continue;
        REAL r = fmax(fabs(A->val[k]), fabs(A->val[L->tpos[k]]));
        if (r > eps * sqrt(fabs(d[v] * d[j]))) gj[p++] = j;
      }
      if (s == 1) gj[p++] = v;
    }
    gi[i + 1] = p; /* the counts above are exact; keeps gi consistent */
  }
  /* entries j == i in an extended row are ignored by haz_amd */
  L->perm = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  if (haz_amd(n, gi, gj, L->perm, iperm) < 0) {
    for (q = 0; q < n; q++) { L->perm[q] = q; iperm[q] = q; }
  }
  /* order the partner j before the vertex i with small diagonal */
  for (i = 0; i < n; i++) {
    j = pair[i];
    if (j >= 0 && iperm[i] < iperm[j]) {
      INT qi = iperm[i], qj = iperm[j];
      L->perm[qi] = j; L->perm[qj] = i;
      iperm[j] = qi; iperm[i] = qj;
    }
  }
  free(d); free(pair); free(iperm); free(gi); free(gj);
}

/* Ap = P^T A P: Ap(q,s) = A(perm[q], perm[s]), sorted columns */
static void haz_mg_permute(const dCSRmat *A, const INT *perm, dCSRmat *Ap)
{
  INT n = A->row, q, k, p;
  INT *iperm = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  haz_mg_entry *row = NULL;
  INT maxrow = 0;
  for (q = 0; q < n; q++) iperm[perm[q]] = q;
  for (q = 0; q < n; q++) {
    INT len = A->IA[perm[q] + 1] - A->IA[perm[q]];
    if (len > maxrow) maxrow = len;
  }
  row = (haz_mg_entry *)malloc((maxrow > 0 ? maxrow : 1) * sizeof(haz_mg_entry));
  Ap->row = Ap->col = n; Ap->nnz = A->nnz;
  Ap->IA = (INT *)calloc(n + 1, sizeof(INT));
  Ap->JA = (INT *)malloc((A->nnz > 0 ? A->nnz : 1) * sizeof(INT));
  Ap->val = (REAL *)malloc((A->nnz > 0 ? A->nnz : 1) * sizeof(REAL));
  p = 0;
  for (q = 0; q < n; q++) {
    INT v = perm[q], len = 0;
    for (k = A->IA[v]; k < A->IA[v + 1]; k++) { row[len].c = iperm[A->JA[k]]; row[len].u = A->val[k]; len++; }
    qsort(row, len, sizeof(haz_mg_entry), haz_mg_cmp_entry);
    for (k = 0; k < len; k++) { Ap->JA[p] = row[k].c; Ap->val[p] = row[k].u; p++; }
    Ap->IA[q + 1] = p;
  }
  free(iperm); free(row);
}

/*--------------------------------------------------------------------*/
/* incomplete factorization (BS section 4)                            */
/*--------------------------------------------------------------------*/
/* one factorization with drop tolerance eps and storage bound cap for
   U; returns 1 if the bound was reached; hist[] profiles the accepted
   ratios (BS 4.5); *dropped is set if a nonzero pair was dropped or a
   pivot was modified */
static INT haz_mg_ilu_pass(const dCSRmat *Ap, const INT *tp, REAL eps, INT cap,
                       REAL alpha, haz_mg_level *L, INT *hist, INT *dropped)
{
  INT n = Ap->row, j, k, kk, p, pp, c, overflow = 0, nu = 0;
  INT capu = Ap->nnz + n + 1;
  REAL *adiag = (REAL *)malloc((n > 0 ? n : 1) * sizeof(REAL));
  REAL *zu = (REAL *)calloc(n > 0 ? n : 1, sizeof(REAL));
  REAL *zl = (REAL *)calloc(n > 0 ? n : 1, sizeof(REAL));
  INT *mark = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  INT *orig = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  INT *idx = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  INT *head = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  INT *lnext = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  INT *first = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  haz_mg_entry *seg = (haz_mg_entry *)malloc((n > 0 ? n : 1) * sizeof(haz_mg_entry));
  const REAL rho = pow(10.0, 4.0 / MG_NBINS);
  *dropped = 0;
  for (j = 0; j < MG_NBINS; j++) hist[j] = 0;
  for (j = 0; j < n; j++) { adiag[j] = haz_mg_diag(Ap, j); mark[j] = -1; orig[j] = -1; head[j] = -1; }
  L->nmod = 0; L->dmin = 0.0; L->dinvmax = 0.0;
  L->iu = (INT *)calloc(n + 1, sizeof(INT));
  L->ju = (INT *)malloc(capu * sizeof(INT));
  L->u = (REAL *)malloc(capu * sizeof(REAL));
  L->l = (REAL *)malloc(capu * sizeof(REAL));
  L->dinv = (REAL *)malloc((n > 0 ? n : 1) * sizeof(REAL));
  for (j = 0; j < n; j++) {
    INT cnt = 0, nseg = 0;
    REAL dj = adiag[j];
    /* row j of A22 and column j of A22 */
    for (k = Ap->IA[j]; k < Ap->IA[j + 1]; k++) {
      c = Ap->JA[k];
      if (c <= j) continue;
      zu[c] = Ap->val[k]; zl[c] = Ap->val[tp[k]];
      mark[c] = j; orig[c] = j; idx[cnt++] = c;
    }
    /* updates by the previous rows k with U(k,j) != 0: S = A22 - L21 D^+ U12 */
    for (k = head[j]; k >= 0; k = kk) {
      kk = lnext[k];
      p = first[k];                 /* L->ju[p] == j */
      REAL ukj = L->u[p], ljk = L->l[p], dk = L->dinv[k];
      dj -= ljk * dk * ukj;
      for (pp = p + 1; pp < L->iu[k + 1]; pp++) {
        c = L->ju[pp];
        if (mark[c] != j) { mark[c] = j; zu[c] = 0.0; zl[c] = 0.0; idx[cnt++] = c; }
        zu[c] -= ljk * dk * L->u[pp];
        zl[c] -= ukj * dk * L->l[pp];
      }
      first[k] = p + 1;
      if (p + 1 < L->iu[k + 1]) { c = L->ju[p + 1]; lnext[k] = head[c]; head[c] = k; }
    }
    L->dinv[j] = haz_mg_dinv(dj, alpha);
    if (fabs(dj) <= alpha) { *dropped = 1; L->nmod++; }
    if (j == 0 || fabs(dj) < L->dmin) L->dmin = fabs(dj);
    if (j == 0 || fabs(L->dinv[j]) > L->dinvmax) L->dinvmax = fabs(L->dinv[j]);
    /* drop pairs by (BS 4.4); fill bound: no new fill once nu >= cap */
    for (k = 0; k < cnt; k++) {
      c = idx[k];
      REAL r = fmax(fabs(zu[c]), fabs(zl[c]));
      REAL s = sqrt(fabs(dj * adiag[c]));
      if (r == 0.0) continue;
      if (r <= eps * s) { *dropped = 1; continue; }
      if (s > 0.0 && eps > 0.0) {
        INT b = (INT)floor(log(r / (eps * s)) / log(rho));
        if (b < 0) b = 0;
        if (b > MG_NBINS - 1) b = MG_NBINS - 1;
        hist[b]++;
      } else {
        hist[MG_NBINS - 1]++;
      }
      if (nu >= cap && orig[c] != j) { overflow = 1; *dropped = 1; continue; }
      seg[nseg].c = c; seg[nseg].u = zu[c]; seg[nseg].l = zl[c]; nseg++;
      nu++;
    }
    qsort(seg, nseg, sizeof(haz_mg_entry), haz_mg_cmp_entry);
    if (L->iu[j] + nseg > capu) {
      capu = 2 * capu + nseg;
      L->ju = (INT *)realloc(L->ju, capu * sizeof(INT));
      L->u = (REAL *)realloc(L->u, capu * sizeof(REAL));
      L->l = (REAL *)realloc(L->l, capu * sizeof(REAL));
    }
    p = L->iu[j];
    for (k = 0; k < nseg; k++) { L->ju[p] = seg[k].c; L->u[p] = seg[k].u; L->l[p] = seg[k].l; p++; }
    L->iu[j + 1] = p;
    if (p > L->iu[j]) {
      first[j] = L->iu[j];
      c = L->ju[L->iu[j]];
      lnext[j] = head[c]; head[c] = j;
    }
  }
  free(adiag); free(zu); free(zl); free(mark); free(orig); free(idx);
  free(head); free(lnext); free(first); free(seg);
  return overflow;
}

static void haz_mg_ilu_free(haz_mg_level *L)
{
  free(L->iu); free(L->ju); free(L->u); free(L->l); free(L->dinv);
  L->iu = L->ju = NULL; L->u = L->l = L->dinv = NULL;
}

/* factorization with the fill control of BS section 4 */
static void haz_mg_ilu(const dCSRmat *Ap, const INT *tp, REAL eps, INT maxfil, haz_mg_level *L)
{
  INT n = Ap->row, hist[MG_NBINS], dropped = 0, attempt, b;
  INT cap = (maxfil > 0) ? maxfil * n : INT_MAX;
  const REAL rho = pow(10.0, 4.0 / MG_NBINS);
  REAL epsc = eps;
  for (attempt = 0; attempt < MG_MAX_REFACTOR; attempt++) {
    INT overflow = haz_mg_ilu_pass(Ap, tp, epsc, cap, L->alpha, L, hist, &dropped);
    if (!overflow || attempt == MG_MAX_REFACTOR - 1) break;
    /* predict a drop tolerance with at most cap/theta accepted entries */
    INT total = 0, sum = 0;
    for (b = 0; b < MG_NBINS; b++) total += hist[b];
    REAL sev = (REAL)total / (REAL)cap;
    REAL theta = 1.01 + 0.39 * fmin(1.0, fmax(0.0, sev - 1.0));
    REAL target = (REAL)cap / theta;
    for (b = MG_NBINS - 1; b >= 0; b--) {
      if (sum + hist[b] > target) break;
      sum += hist[b];
    }
    /* entries in bins > b are kept: new tolerance at the upper edge of bin b */
    epsc = ((epsc > 0.0) ? epsc : L->alpha) * pow(rho, (REAL)(b + 1));
    haz_mg_ilu_free(L);
  }
  L->exact = !dropped;
  L->dtol_used = epsc;
}

/* y = R x with R = P (I + D^+ U)^{-1} D^+ (I + L D^+)^{-1} P^T (BS 2.2, 4.6) */
static void haz_mg_smooth_apply(const haz_mg_level *L, const REAL *x, REAL *y, REAL *w)
{
  INT n = L->A.row, j, p;
  for (j = 0; j < n; j++) w[j] = x[L->perm[j]];
  for (j = 0; j < n; j++) {               /* (I + L D^+) w = P^T x */
    REAL t = w[j] * L->dinv[j];
    for (p = L->iu[j]; p < L->iu[j + 1]; p++) w[L->ju[p]] -= L->l[p] * t;
  }
  for (j = 0; j < n; j++) w[j] *= L->dinv[j];
  for (j = n - 1; j >= 0; j--) {          /* (I + D^+ U) w = D^+ w */
    REAL s = 0.0;
    for (p = L->iu[j]; p < L->iu[j + 1]; p++) s += L->u[p] * w[L->ju[p]];
    w[j] -= L->dinv[j] * s;
  }
  for (j = 0; j < n; j++) y[L->perm[j]] = w[j];
}

/*--------------------------------------------------------------------*/
/* ordered smoother: ordering of Kim, Xu and Zikatanov,
   Numer. Linear Algebra Appl. 10 (2003) 181--195, section 4; blocks
   solved exactly as in Wang and Xu, SIAM J. Sci. Comput. 21 (1999)    */
/*--------------------------------------------------------------------*/
#define HAZ_MG_DENSE_MAX 64

/* free a factorization of run_hazmath_factorize (internal LDU), in a
   build with or without SuiteSparse */
static void haz_mg_free_ldu(void **Num)
{
  dCSRmat *U, *Lf; dvector *dinv; SHORT *extra; ivector *perm;
  if (!Num[0]) return;
  hazmath_get_numeric(Num[0], &U, &dinv, &extra, &Lf, &perm);
  dcsr_free(U); dvec_free(dinv);
  if (extra[1] && perm && perm->val && perm->row) ivec_free(perm);
  if (Lf) dcsr_free(Lf);
  free(Num[0]); Num[0] = NULL;
}

/* returns 1 and sets up the smoother if the largest strongly connected
   component of D_theta(A) has at most frac*n vertices, 0 otherwise */
static INT haz_mg_ordered_setup(haz_mg_level *L, const REAL theta, const REAL frac)
{
  const dCSRmat *A = &L->A;
  INT n = A->row, i, k, s, p;
  INT *di = (INT *)calloc(n + 1, sizeof(INT));
  INT *dj = (INT *)malloc((A->nnz > 0 ? A->nnz : 1) * sizeof(INT));
  /* arc i->j iff (a_ij, a_ji) != (0,0) and |a_ij| >= |a_ji|/theta (KXZ 2003, section 4, delta = 1/theta) */
  for (i = 0; i < n; i++) {
    p = di[i];
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) {
      INT j = A->JA[k];
      REAL a = fabs(A->val[k]), b = fabs(A->val[L->tpos[k]]);
      if (j == i || (a == 0.0 && b == 0.0)) continue;
      if (a >= b / theta) dj[p++] = j;
    }
    di[i + 1] = p;
  }
  iCSRmat *scc = run_dfs(n, di, dj);   /* Tarjan: components, dependencies first */
  free(di); free(dj);
  INT nb = scc->row, maxnb = 0;
  for (s = 0; s < nb; s++) if (scc->IA[s + 1] - scc->IA[s] > maxnb) maxnb = scc->IA[s + 1] - scc->IA[s];
  if ((REAL)maxnb > frac * (REAL)n) { icsr_free(scc); free(scc); return 0; }
  L->ordered = 1; L->nblk = nb; L->maxnb = maxnb;
  L->bia = (INT *)malloc((nb + 1) * sizeof(INT));
  L->bja = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  memcpy(L->bia, scc->IA, (nb + 1) * sizeof(INT));
  memcpy(L->bja, scc->JA, n * sizeof(INT));
  icsr_free(scc); free(scc);
  L->bid = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  L->bloc = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  L->sdinv = (REAL *)calloc(n > 0 ? n : 1, sizeof(REAL));
  L->bdense = (REAL **)calloc(nb, sizeof(REAL *));
  L->bperm = (INT **)calloc(nb, sizeof(INT *));
  L->bmat = (dCSRmat *)calloc(nb, sizeof(dCSRmat));
  L->bnum = (void **)calloc(nb, sizeof(void *));
  L->bscr = (REAL *)calloc(maxnb > 0 ? maxnb : 1, sizeof(REAL));
  for (s = 0; s < nb; s++)
    for (p = L->bia[s]; p < L->bia[s + 1]; p++) { L->bid[L->bja[p]] = s; L->bloc[L->bja[p]] = p - L->bia[s]; }
  haz_mg_entry *row = (haz_mg_entry *)malloc((maxnb > 0 ? maxnb : 1) * sizeof(haz_mg_entry));
  for (s = 0; s < nb; s++) {
    INT b0 = L->bia[s], m = L->bia[s + 1] - b0;
    if (m == 1) {
      i = L->bja[b0];
      L->sdinv[i] = haz_mg_dinv(haz_mg_diag(A, i), L->alpha);
    } else if (m <= HAZ_MG_DENSE_MAX) {
      /* bounded block: dense LU with scaled partial pivoting */
      REAL *M = (REAL *)calloc((size_t)m * m, sizeof(REAL)), *rhs = (REAL *)calloc(m, sizeof(REAL));
      for (INT r = 0; r < m; r++) {
        i = L->bja[b0 + r];
        for (k = A->IA[i]; k < A->IA[i + 1]; k++)
          if (L->bid[A->JA[k]] == s) M[r * m + L->bloc[A->JA[k]]] += A->val[k];
      }
      L->bperm[s] = (INT *)malloc(m * sizeof(INT));
      ddense_solve_pivot(1, m, M, rhs, L->bperm[s], L->bscr);
      L->bdense[s] = M; free(rhs);
    } else {
      /* large block: sparse LDU (general, is_sym=0) with AMD ordering */
      INT nz = 0;
      for (INT r = 0; r < m; r++) {
        i = L->bja[b0 + r];
        for (k = A->IA[i]; k < A->IA[i + 1]; k++) if (L->bid[A->JA[k]] == s) nz++;
      }
      dCSRmat *B = &L->bmat[s];
      *B = dcsr_create(m, m, nz);
      nz = 0; B->IA[0] = 0;
      for (INT r = 0; r < m; r++) {
        INT len = 0;
        i = L->bja[b0 + r];
        for (k = A->IA[i]; k < A->IA[i + 1]; k++)
          if (L->bid[A->JA[k]] == s) { row[len].c = L->bloc[A->JA[k]]; row[len].u = A->val[k]; len++; }
        qsort(row, len, sizeof(haz_mg_entry), haz_mg_cmp_entry);
        for (INT t = 0; t < len; t++) { B->JA[nz] = row[t].c; B->val[nz] = row[t].u; nz++; }
        B->IA[r + 1] = nz;
      }
      SHORT mp[3] = {0, 1, 1};
      L->bnum[s] = run_hazmath_factorize(B, 0, (void *)mp);
    }
  }
  free(row);
  return 1;
}

/* y = R x for the ordered smoother: one forward block Gauss-Seidel sweep
   from zero over the components in Tarjan order (Tarjan 1972; Wang-Xu 1999) */
static void haz_mg_ordered_apply(const haz_mg_level *L, const REAL *x, REAL *y, REAL *w)
{
  const dCSRmat *A = &L->A;
  INT n = A->row, s, p, q;
  array_set(n, y, 0.0);
  for (s = 0; s < L->nblk; s++) {
    INT b0 = L->bia[s], m = L->bia[s + 1] - b0;
    for (p = 0; p < m; p++) {            /* y of this block is still zero */
      INT i = L->bja[b0 + p];
      REAL r = x[i];
      for (q = A->IA[i]; q < A->IA[i + 1]; q++) if (A->JA[q] != i) r -= A->val[q] * y[A->JA[q]];
      w[p] = r;
    }
    if (m == 1) {
      y[L->bja[b0]] = w[0] * L->sdinv[L->bja[b0]];
    } else if (L->bdense[s]) {
      ddense_solve_pivot(0, m, L->bdense[s], w, L->bperm[s], L->bscr);
      for (p = 0; p < m; p++) y[L->bja[b0 + p]] = w[p];
    } else {
      dvector bb, xx;
      bb.row = m; bb.val = w; xx.row = m; xx.val = L->bscr;
      array_set(m, L->bscr, 0.0);
      run_hazmath_solve(&L->bmat[s], &bb, &xx, L->bnum[s], 0);
      for (p = 0; p < m; p++) y[L->bja[b0 + p]] = L->bscr[p];
    }
  }
}

static void haz_mg_ordered_free(haz_mg_level *L)
{
  if (!L->ordered) return;
  for (INT s = 0; s < L->nblk; s++) {
    free(L->bdense[s]); free(L->bperm[s]);
    if (L->bnum[s]) { haz_mg_free_ldu(&L->bnum[s]); dcsr_free(&L->bmat[s]); }
  }
  free(L->bia); free(L->bja); free(L->bid); free(L->bloc); free(L->sdinv);
  free(L->bdense); free(L->bperm); free(L->bmat); free(L->bnum); free(L->bscr);
  L->ordered = 0;
}

/* the smoother of level L: ordered block Gauss-Seidel or incomplete LU */
static void haz_mg_smoother(const haz_mg_level *L, const REAL *x, REAL *y, REAL *w)
{
  if (L->ordered) haz_mg_ordered_apply(L, x, y, w);
  else haz_mg_smooth_apply(L, x, y, w);
}

/*--------------------------------------------------------------------*/
/* coarsening and transfer matrices (BS sections 6, 7)                */
/*--------------------------------------------------------------------*/
/* xorshift64: reproducible random numbers in [0,1) */
static REAL haz_mg_rand(uint64_t *s)
{
  *s ^= *s << 13; *s ^= *s >> 7; *s ^= *s << 17;
  return (REAL)(*s >> 11) * (1.0 / 9007199254740992.0);
}

/* greedy maximal independent set in the given visiting order */
static void haz_mg_greedy_mis(INT n, const INT *gi, const INT *gj, const INT *order, INT *type)
{
  for (INT i = 0; i < n; i++) type[i] = 0;
  for (INT k = 0; k < n; k++) {
    INT v = order[k];
    if (type[v] != 0) continue;
    type[v] = 1;
    for (INT q = gi[v]; q < gi[v + 1]; q++) if (type[gj[q]] == 0) type[gj[q]] = -1;
  }
}

/* returns nc and the C/F marks (cidx[v] >= 0: coarse index; -1: fine);
   gp[q] is the position in A of the graph edge gj[q].
   *tmode: transfer matrices to use: 0 (BS 6.1); 1 (BS 6.1 with coarse
           points up to distance 3, a HAZmath addition, not in BS).
   coarse_type: 0 breadth-first order and greedy MIS (BS section 6); if
            that gives more than 3n/8 coarse vertices, greedy MIS of G_2(A)
            in the same order (HAZmath addition, not in BS), and
            *tmode = 1;
          3 lexicographic BFS from a minimal-degree vertex of each component,
            even levels, greedy MIS inside each level (graph inside a level:
            edges in the level and pairs sharing a neighbor in the previous
            level); kept for classical AMG with multipass interpolation */
static INT haz_mg_coarsen(const haz_mg_level *L, INT *cidx, INT *gi, INT *gj, INT *gp,
                          const INT coarse_type, INT *tmode)
{
  const dCSRmat *A = &L->A;
  INT n = A->row, i, j, k, c, nc = 0;
  INT *type = (INT *)calloc(n > 0 ? n : 1, sizeof(INT));
  *tmode = 0;
  /* graph: pattern without diagonal, without pure-padding pairs and
     without edges between blocks */
  gi[0] = 0;
  for (i = 0; i < n; i++) {
    INT p = gi[i];
    for (k = A->IA[i]; k < A->IA[i + 1]; k++) {
      j = A->JA[k];
      if (j == i) continue;
      if (A->val[k] == 0.0 && A->val[L->tpos[k]] == 0.0) continue;
      if (L->blk && L->blk[i] != L->blk[j]) continue;
      gp[p] = k;
      gj[p++] = j;
    }
    gi[i + 1] = p;
  }
  if (coarse_type == 3) {
    /* lexicographic BFS; lex_bfs starts each component at the max of |guide| */
    REAL *guide = (REAL *)malloc((n > 0 ? n : 1) * sizeof(REAL));
    INT *lev = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
    ivector inv, an;
    for (i = 0; i < n; i++) guide[i] = 1.0 / (1.0 + (gi[i + 1] - gi[i]));
    inv.row = an.row = n;
    inv.val = (INT *)calloc(n > 0 ? n : 1, sizeof(INT));
    an.val = (INT *)calloc(n > 0 ? n : 1, sizeof(INT));
    iCSRmat **lb = lex_bfs(n, gi, gj, &inv, &an, guide);
    INT *iord = lb[1]->JA, *lvl = lb[1]->val;
    for (k = 0; k < n; k++) lev[iord[k]] = lvl[k];
    for (i = 0; i < n; i++) type[i] = (lev[i] % 2) ? -1 : 0;
    for (k = n - 1; k >= 0; k--) {          /* lex_bfs visiting order */
      INT v = iord[k];
      if (type[v] != 0) continue;
      type[v] = 1;
      for (INT q = gi[v]; q < gi[v + 1]; q++) {
        INT u = gj[q];
        if (lev[u] == lev[v] && type[u] == 0) type[u] = -1;
        if (lev[u] == lev[v] - 1)
          for (INT r = gi[u]; r < gi[u + 1]; r++) {
            INT w = gj[r];
            if (lev[w] == lev[v] && type[w] == 0) type[w] = -1;
          }
      }
    }
    for (i = 0; i < n; i++) cidx[i] = (type[i] == 1) ? nc++ : -1;
    icsr_free(lb[0]); free(lb[0]); icsr_free(lb[1]); free(lb[1]); free(lb);
    free(inv.val); free(an.val); free(guide); free(lev); free(type);
    return nc;
  }
  /* coarse_type 0: breadth-first order from a far vertex of each connected component */
  iCSRmat *dfs = run_dfs(n, gi, gj);
  INT ncomp = dfs->row;
  INT *comp = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  for (c = 0; c < ncomp; c++)
    for (k = dfs->IA[c]; k < dfs->IA[c + 1]; k++) comp[dfs->JA[k]] = c;
  ivector roots, anc;
  roots.row = ncomp; roots.val = (INT *)malloc((ncomp > 0 ? ncomp : 1) * sizeof(INT));
  for (c = 0; c < ncomp; c++) roots.val[c] = dfs->JA[dfs->IA[c]];
  anc.row = 0; anc.val = NULL;
  iCSRmat *bfs = run_bfs(n, gi, gj, &roots, &anc, 0);
  free(anc.val); anc.val = NULL;
  INT *far = (INT *)malloc((ncomp > 0 ? ncomp : 1) * sizeof(INT));
  INT *fdist = (INT *)calloc(ncomp > 0 ? ncomp : 1, sizeof(INT));
  for (c = 0; c < ncomp; c++) far[c] = roots.val[c];
  for (i = 0; i < n; i++)
    if (bfs->val[i] > fdist[comp[i]]) { fdist[comp[i]] = bfs->val[i]; far[comp[i]] = i; }
  icsr_free(bfs); free(bfs);
  for (c = 0; c < ncomp; c++) roots.val[c] = far[c];
  bfs = run_bfs(n, gi, gj, &roots, &anc, 0);
  free(anc.val);
  /* greedy maximal independent set in this order (BS section 6) */
  haz_mg_greedy_mis(n, gi, gj, bfs->JA, type);
  for (i = 0; i < n; i++) if (type[i] == 1) nc++;
  /* distance-two coarsening (HAZmath addition, not in BS): if nc > 3n/8, the pass is
     repeated in the same order on G_2(A), the graph of the vertices joined
     by a path of length one or two in G(A) */
  if (8 * nc > 3 * n) {
    INT *mark = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
    INT *g2i = (INT *)calloc(n > 0 ? n + 1 : 1, sizeof(INT)), *g2j = NULL, cnt = 0;
    for (i = 0; i < n; i++) mark[i] = -1;
    for (INT pass = 0; pass < 2; pass++) {
      cnt = 0;
      for (i = 0; i < n; i++) {
        mark[i] = i;
        for (INT q = gi[i]; q < gi[i + 1]; q++) {
          INT g = gj[q];
          if (mark[g] != i) { mark[g] = i; if (pass) g2j[cnt] = g; cnt++; }
          for (INT r = gi[g]; r < gi[g + 1]; r++) {
            INT h = gj[r];
            if (mark[h] != i) { mark[h] = i; if (pass) g2j[cnt] = h; cnt++; }
          }
        }
        if (!pass) g2i[i + 1] = cnt;
      }
      if (!pass) {
        g2j = (INT *)malloc((cnt > 0 ? cnt : 1) * sizeof(INT));
        for (i = 0; i < n; i++) mark[i] = -1;
      }
    }
    haz_mg_greedy_mis(n, g2i, g2j, bfs->JA, type);
    nc = 0;
    for (i = 0; i < n; i++) if (type[i] == 1) nc++;
    *tmode = 1;
    free(mark); free(g2i); free(g2j);
  }
  nc = 0;
  for (i = 0; i < n; i++) cidx[i] = (type[i] == 1) ? nc++ : -1;
  icsr_free(bfs); free(bfs);
  icsr_free(dfs); free(dfs);
  free(comp); free(roots.val); free(far); free(fdist); free(type);
  return nc;
}

/* W (n x nc) and V (nc x n) of (BS 6.1); Wt holds V^T while it is built */
static void haz_mg_transfer(haz_mg_level *L, INT nc, const INT *cidx, const INT *gi, const INT *gj)
{
  const dCSRmat *A = &L->A;
  INT n = A->row, i, k, p;
  dCSRmat Vt;
  INT nnz = nc + (gi[n] > 0 ? gi[n] : 0);
  L->W.row = Vt.row = n; L->W.col = Vt.col = nc;
  L->W.IA = (INT *)calloc(n + 1, sizeof(INT)); Vt.IA = (INT *)calloc(n + 1, sizeof(INT));
  L->W.JA = (INT *)malloc((nnz > 0 ? nnz : 1) * sizeof(INT)); Vt.JA = (INT *)malloc((nnz > 0 ? nnz : 1) * sizeof(INT));
  L->W.val = (REAL *)malloc((nnz > 0 ? nnz : 1) * sizeof(REAL)); Vt.val = (REAL *)malloc((nnz > 0 ? nnz : 1) * sizeof(REAL));
  p = 0;
  for (i = 0; i < n; i++) {
    if (cidx[i] >= 0) {
      L->W.JA[p] = Vt.JA[p] = cidx[i]; L->W.val[p] = Vt.val[p] = 1.0; p++;
    } else {
      REAL dinv = haz_mg_dinv(haz_mg_diag(A, i), L->alpha), sw = 0.0, sv = 0.0;
      INT p0 = p;
      for (k = A->IA[i]; k < A->IA[i + 1]; k++) {
        INT j = A->JA[k];
        if (j == i || cidx[j] < 0) continue;
        if (L->blk && L->blk[i] != L->blk[j]) continue;
        L->W.JA[p] = Vt.JA[p] = cidx[j];
        L->W.val[p] = -A->val[k] * dinv;          /* W_fc = -D_ff^+ A_fc */
        Vt.val[p] = -A->val[L->tpos[k]] * dinv;   /* V_cf^T = -(A_cf D_ff^+)^T */
        sw += fabs(L->W.val[p]); sv += fabs(Vt.val[p]);
        p++;
      }
      /* unit l1 norms of the rows of W_fc and the columns of V_cf */
      for (k = p0; k < p; k++) {
        if (sw > 0.0) L->W.val[k] /= sw;
        if (sv > 0.0) Vt.val[k] /= sv;
      }
    }
    L->W.IA[i + 1] = Vt.IA[i + 1] = p;
  }
  L->W.nnz = Vt.nnz = p;
  dcsr_trans(&Vt, &L->V);
  dcsr_free(&Vt);
}

/* W (n x nc) and V (nc x n) with at least mincp coarse points for every
   fine point f (when that many are within distance 3). The coarse
   neighbors of f are used with the weights -a_fc/a_ff of (BS 6.1). If
   there are fewer than mincp, coarse points at distance 2, and then 3, are
   added in order of decreasing |weight|, where the weight is the sum over
   paths f-g(-h)-c through fine points of the products of the factors
   -a_xy/a_xx (for V the transposed entries -a_yx/a_xx). Every row of W_fc
   and column of V_cf is normalized to unit l1 norm as in (BS 6.1). */
static void haz_mg_transfer2(haz_mg_level *L, INT nc, const INT *cidx, const INT *gi,
                             const INT *gj, const INT *gp, const INT mincp)
{
  const dCSRmat *A = &L->A;
  INT n = A->row, i, q, r, p = 0, cap = gi[n] + 4 * n + 16;
  INT stamp = 0;
  dCSRmat Vt;
  REAL *dv = (REAL *)malloc((n > 0 ? n : 1) * sizeof(REAL));
  REAL *aw = (REAL *)calloc(n > 0 ? n : 1, sizeof(REAL)), *av = (REAL *)calloc(n > 0 ? n : 1, sizeof(REAL));
  INT *st = (INT *)calloc(n > 0 ? n : 1, sizeof(INT)), *layer = (INT *)calloc(n > 0 ? n : 1, sizeof(INT));
  INT *fl = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT)), *cl = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  INT *chosen = (INT *)malloc((n > 0 ? n : 1) * sizeof(INT));
  for (i = 0; i < n; i++) dv[i] = haz_mg_dinv(haz_mg_diag(A, i), L->alpha);
  L->W.row = Vt.row = n; L->W.col = Vt.col = nc;
  L->W.IA = (INT *)calloc(n + 1, sizeof(INT)); Vt.IA = (INT *)calloc(n + 1, sizeof(INT));
  L->W.JA = (INT *)malloc(cap * sizeof(INT)); L->W.val = (REAL *)malloc(cap * sizeof(REAL));
  Vt.val = (REAL *)malloc(cap * sizeof(REAL));
  for (i = 0; i < n; i++) {
    if (p + n > cap && p + gi[n] + 64 > cap) {
      cap = 2 * cap + 64;
      L->W.JA = (INT *)realloc(L->W.JA, cap * sizeof(INT));
      L->W.val = (REAL *)realloc(L->W.val, cap * sizeof(REAL));
      Vt.val = (REAL *)realloc(Vt.val, cap * sizeof(REAL));
    }
    if (cidx[i] >= 0) {
      L->W.JA[p] = cidx[i]; L->W.val[p] = Vt.val[p] = 1.0; p++;
      L->W.IA[i + 1] = p;
      continue;
    }
    stamp++;
    st[i] = stamp; layer[i] = 0;
    INT nfl = 0, ncl = 0, nch = 0, d, fbeg = 0;
    /* distance 1 */
    for (q = gi[i]; q < gi[i + 1]; q++) {
      INT g = gj[q], k = gp[q];
      st[g] = stamp; layer[g] = 1;
      aw[g] = -A->val[k] * dv[i];
      av[g] = -A->val[L->tpos[k]] * dv[i];
      if (cidx[g] >= 0) chosen[nch++] = g; else fl[nfl++] = g;
    }
    /* distances 2 and 3 through fine points, if fewer than mincp;
       mincp < 0: only if there is no coarse neighbor, and then all coarse
       points of the nearest distance (HAZmath addition, not in BS) */
    for (d = 2; d <= 3 && (mincp < 0 ? nch == 0 : nch < mincp) && fbeg < nfl; d++) {
      INT fend = nfl;
      ncl = 0;
      for (INT t = fbeg; t < fend; t++) {
        INT g = fl[t];
        for (r = gi[g]; r < gi[g + 1]; r++) {
          INT h = gj[r], k = gp[r];
          if (st[h] == stamp && layer[h] < d) continue;
          if (st[h] != stamp) {
            st[h] = stamp; layer[h] = d; aw[h] = 0.0; av[h] = 0.0;
            if (cidx[h] >= 0) cl[ncl++] = h; else fl[nfl++] = h;
          }
          aw[h] += aw[g] * (-A->val[k] * dv[g]);
          av[h] += av[g] * (-A->val[L->tpos[k]] * dv[g]);
        }
      }
      fbeg = fend;
      /* add the strongest coarse points of this distance (mincp < 0: all) */
      if (mincp < 0) while (ncl > 0) chosen[nch++] = cl[--ncl];
      while (nch < mincp && ncl > 0) {
        INT best = 0;
        for (INT t = 1; t < ncl; t++) if (fabs(aw[cl[t]]) > fabs(aw[cl[best]])) best = t;
        chosen[nch++] = cl[best];
        cl[best] = cl[--ncl];
      }
    }
    REAL sw = 0.0, sv = 0.0;
    INT p0 = p;
    if (p + nch > cap) {
      cap = 2 * cap + nch;
      L->W.JA = (INT *)realloc(L->W.JA, cap * sizeof(INT));
      L->W.val = (REAL *)realloc(L->W.val, cap * sizeof(REAL));
      Vt.val = (REAL *)realloc(Vt.val, cap * sizeof(REAL));
    }
    for (INT t = 0; t < nch; t++) {
      INT c = chosen[t];
      L->W.JA[p] = cidx[c]; L->W.val[p] = aw[c]; Vt.val[p] = av[c];
      sw += fabs(aw[c]); sv += fabs(av[c]);
      p++;
    }
    for (q = p0; q < p; q++) {
      if (sw > 0.0) L->W.val[q] /= sw;
      if (sv > 0.0) Vt.val[q] /= sv;
    }
    L->W.IA[i + 1] = p;
  }
  L->W.nnz = p;
  Vt.IA = (INT *)memcpy(Vt.IA, L->W.IA, (n + 1) * sizeof(INT));
  Vt.JA = (INT *)malloc((p > 0 ? p : 1) * sizeof(INT));
  memcpy(Vt.JA, L->W.JA, (p > 0 ? p : 1) * sizeof(INT));
  Vt.nnz = p;
  dcsr_trans(&Vt, &L->V);
  dcsr_free(&Vt);
  free(dv); free(aw); free(av); free(st); free(layer); free(fl); free(cl); free(chosen);
}

/* coarse matrix V A W, structurally symmetric, sparsified by (BS 5.1)
   and the bound maxfil * nc on the off-diagonal pairs (BS section 6) */
static void haz_mg_coarse_matrix(haz_mg_level *L, REAL eps, INT maxfil, dCSRmat *Ac)
{
  dCSRmat T, S;
  INT nc = L->V.row, i, k, j, p, npair = 0;
  dcsr_rap(&L->V, &L->A, &L->W, &T);
  haz_mg_sympat(&T, &S);
  dcsr_free(&T);
  INT *tp = haz_mg_tpos(&S);
  REAL *d = (REAL *)malloc((nc > 0 ? nc : 1) * sizeof(REAL));
  REAL *ratio = (REAL *)malloc(((S.nnz > 0 ? S.nnz : 1)) * sizeof(REAL));
  for (i = 0; i < nc; i++) d[i] = haz_mg_diag(&S, i);
  REAL thr = -1.0; /* keep a pair when its ratio exceeds eps and thr */
  for (i = 0; i < nc; i++)
    for (k = S.IA[i]; k < S.IA[i + 1]; k++) {
      j = S.JA[k]; if (j <= i) continue;
      REAL r = fmax(fabs(S.val[k]), fabs(S.val[tp[k]])), s = sqrt(fabs(d[i] * d[j]));
      if (r <= eps * s) continue;
      ratio[npair++] = (s > 0.0) ? r / s : DBL_MAX;
    }
  if (maxfil > 0 && npair > maxfil * nc) {
    qsort(ratio, npair, sizeof(REAL), haz_mg_cmp_real_desc);
    thr = ratio[maxfil * nc - 1];
  }
  Ac->row = Ac->col = nc;
  Ac->IA = (INT *)calloc(nc + 1, sizeof(INT));
  Ac->JA = (INT *)malloc((S.nnz > 0 ? S.nnz : 1) * sizeof(INT));
  Ac->val = (REAL *)malloc((S.nnz > 0 ? S.nnz : 1) * sizeof(REAL));
  p = 0;
  for (i = 0; i < nc; i++) {
    for (k = S.IA[i]; k < S.IA[i + 1]; k++) {
      j = S.JA[k];
      if (j != i) {
        REAL r = fmax(fabs(S.val[k]), fabs(S.val[tp[k]])), s = sqrt(fabs(d[i] * d[j]));
        if (r <= eps * s) continue;
        if (thr >= 0.0 && ((s > 0.0) ? r / s : DBL_MAX) < thr) continue;
      }
      Ac->JA[p] = j; Ac->val[p] = S.val[k]; p++;
    }
    Ac->IA[i + 1] = p;
  }
  Ac->nnz = p;
  free(tp); free(d); free(ratio);
  dcsr_free(&S);
}

/*--------------------------------------------------------------------*/
/* setup, cycle, free                                                 */
/*--------------------------------------------------------------------*/
static void haz_mg_level_work(haz_mg_level *L)
{
  INT n = L->A.row > 0 ? L->A.row : 1;
  L->b = (REAL *)calloc(n, sizeof(REAL)); L->x = (REAL *)calloc(n, sizeof(REAL));
  L->r = (REAL *)calloc(n, sizeof(REAL)); L->e = (REAL *)calloc(n, sizeof(REAL));
  L->t = (REAL *)calloc(n, sizeof(REAL));
}

/*!
 * \fn void *haz_multigraph_setup(dCSRmat *A, const INT *blocks, const REAL dtol,
 *                            const INT maxfil, const INT maxlvl, const SHORT prtlvl)
 *
 * \brief Setup of the multigraph preconditioner of Bank and Smith
 *        (preprint: https://ccom.ucsd.edu/~reb/reports/a88.pdf.gz), with
 *        AMD ordering.
 *
 * \param A       square matrix (any pattern; completed to a symmetric one)
 * \param blocks  block number of each unknown, or NULL (BS section 7)
 * \param dtol    drop tolerance epsilon (BS 4.4, 5.1)
 * \param maxfil  fill bound: nnz(U) <= maxfil*n on each level (0: none)
 * \param maxlvl  maximal number of levels
 * \param prtlvl  print level
 *
 * \return pointer to the preconditioner data, for haz_multigraph_precond()
 */
void *haz_multigraph_setup(dCSRmat *A, const INT *blocks, const REAL dtol,
                       const INT maxfil, const INT maxlvl, const SHORT prtlvl)
{
  /* Bank-Smith coarsening (coarse_type 0) and transfers (BS 6.1), ordered
     smoother with theta = 2 where it applies, V-cycle */
  return haz_multigraph_setup_opts(A, blocks, dtol, maxfil, maxlvl, 2.0, 0, 0, prtlvl);
}

/*!
 * \fn void *haz_multigraph_setup_opts(dCSRmat *A, const INT *blocks, const REAL dtol,
 *                                     const INT maxfil, const INT maxlvl,
 *                                     const REAL theta,
 *                                     const INT coarse_type, const INT mincp,
 *                                     const SHORT prtlvl)
 *
 * \brief As haz_multigraph_setup(), with the threshold of the ordered
 *        smoother and a choice of coarsening and interpolation
 *        (coarse_type=0, mincp=0 is the method of Bank and Smith 2002).
 *
 * \param theta   ordered smoother: arcs i->j with
 *                |a_ij| >= |a_ji|/theta, components by Tarjan's algorithm,
 *                block Gauss-Seidel; used on a level if its largest
 *                component has at most 0.9 n vertices; theta=0: never
 *                (Kim, Xu, Zikatanov, Numer. Linear Algebra Appl. 10 (2003)
 *                181--195, section 4, with delta = 1/theta)
 * \param coarse_type  coarsening: 0 breadth-first greedy MIS (BS section 6,
 *                     default); 3 lexicographic BFS levels from a
 *                     minimal-degree vertex, even levels, MIS inside each
 *                     level (kept for classical AMG with multipass
 *                     interpolation)
 * \param mincp   0: interpolation of (BS 6.1); >0: at least mincp coarse
 *                points for every fine point, up to distance 3
 *
 * \note  The matching aggregation of Kim, Xu and Zikatanov is in
 *        src/solver/haz_kxz.c.
 */
void *haz_multigraph_setup_opts(dCSRmat *A, const INT *blocks, const REAL dtol,
                                const INT maxfil, const INT maxlvl,
                                const REAL theta,
                                const INT coarse_type, const INT mincp,
                                const SHORT prtlvl)
{
  haz_mg_data *mg = (haz_mg_data *)calloc(1, sizeof(haz_mg_data));
  INT cap = 8, k;
  REAL eps = fabs(dtol);
  mg->lev = (haz_mg_level *)calloc(cap, sizeof(haz_mg_level));
  haz_mg_sympat(A, &mg->lev[0].A);
  if (blocks) {
    mg->lev[0].blk = (INT *)malloc((A->row > 0 ? A->row : 1) * sizeof(INT));
    memcpy(mg->lev[0].blk, blocks, A->row * sizeof(INT));
  }
  for (k = 0;; k++) {
    haz_mg_level *L = &mg->lev[k];
    INT n = L->A.row;
    dCSRmat Ap;
    L->tpos = haz_mg_tpos(&L->A);
    L->alpha = DBL_EPSILON * haz_mg_norm_inf(&L->A);
    if (L->alpha == 0.0) L->alpha = DBL_MIN;
    haz_mg_level_work(L);
    /* ordered smoother if D_theta(A_k) decomposes (KXZ 2003, section 4);
       otherwise ordering and incomplete factorization */
    if (!(theta > 0.0 && n > 1 && haz_mg_ordered_setup(L, theta, 0.9))) {
      haz_mg_order(L, eps);
      haz_mg_permute(&L->A, L->perm, &Ap);
      INT *tpp = haz_mg_tpos(&Ap);
      haz_mg_ilu(&Ap, tpp, (eps > 0.0) ? eps : L->alpha, maxfil, L);
      free(tpp); dcsr_free(&Ap);
    } else {
      L->exact = 0;   /* the coarsening continues below an ordered level */
    }
    mg->nlev = k + 1;
    if (L->exact || k >= maxlvl - 1 || n <= 1) break;
    /* coarsening */
    INT *cidx = (INT *)malloc(n * sizeof(INT));
    INT *gi = (INT *)calloc(n + 1, sizeof(INT));
    INT *gj = (INT *)malloc((L->A.nnz > 0 ? L->A.nnz : 1) * sizeof(INT));
    INT *gp = (INT *)malloc((L->A.nnz > 0 ? L->A.nnz : 1) * sizeof(INT));
    INT tmode = 0;
    INT nc = haz_mg_coarsen(L, cidx, gi, gj, gp, coarse_type, &tmode);
    if (nc <= 0 || nc >= n) { free(cidx); free(gi); free(gj); free(gp); break; }
    if (mincp > 0) haz_mg_transfer2(L, nc, cidx, gi, gj, gp, mincp);
    else if (tmode == 1) haz_mg_transfer2(L, nc, cidx, gi, gj, gp, -1);   /* after distance-two coarsening */
    else haz_mg_transfer(L, nc, cidx, gi, gj);
    free(gp);
    if (k + 1 >= cap) {
      cap *= 2;
      mg->lev = (haz_mg_level *)realloc(mg->lev, cap * sizeof(haz_mg_level));
      memset(mg->lev + k + 1, 0, (cap - k - 1) * sizeof(haz_mg_level));
      L = &mg->lev[k];
    }
    haz_mg_coarse_matrix(L, eps, maxfil, &mg->lev[k + 1].A);
    if (L->blk) {
      mg->lev[k + 1].blk = (INT *)malloc(nc * sizeof(INT));
      for (INT i = 0; i < n; i++) if (cidx[i] >= 0) mg->lev[k + 1].blk[cidx[i]] = L->blk[i];
    }
    free(cidx); free(gi); free(gj);
  }
  if (prtlvl > PRINT_NONE) {
    INT nnza = 0, nnzu = 0;
    printf("\n Multigraph (Bank-Smith 2002, AMD ordering): %lld levels, dtol=%.2e, maxfil=%lld\n",
           (long long)mg->nlev, dtol, (long long)maxfil);
    printf("----------------------------------------------------------------------------------------------\n");
    printf("  Level   Num of rows   nnz(A)   smoother        nnz(U) / components (max size)   dtol used\n");
    printf("----------------------------------------------------------------------------------------------\n");
    for (k = 0; k < mg->nlev; k++) {
      haz_mg_level *L = &mg->lev[k];
      nnza += L->A.nnz;
      if (L->ordered) {
        printf(" %5lld %13lld %10lld   ordered GS  %10lld components (%lld)\n", (long long)k,
               (long long)L->A.row, (long long)L->A.nnz, (long long)L->nblk, (long long)L->maxnb);
      } else {
        INT nu = L->iu ? L->iu[L->A.row] : 0;
        nnzu += nu;
        printf(" %5lld %13lld %10lld   ILU         %10lld nnz(U)              %.2e\n", (long long)k,
               (long long)L->A.row, (long long)L->A.nnz, (long long)nu, L->dtol_used);
      }
    }
    printf("-----------------------------------------------------------------\n");
    printf("  Operator complexity (sum nnz(A_k) / nnz(A)) = %.3f, sum nnz(U_k) / nnz(A) = %.3f\n",
           (REAL)nnza / (REAL)mg->lev[0].A.nnz, (REAL)nnzu / (REAL)mg->lev[0].A.nnz);
  }
  return mg;
}

/* x = M_k^{-1} b, symmetric V-cycle with one pre- and post-smoothing
   step; one smoothing step on the coarsest level (BS section 2) */
static void haz_mg_vcycle(haz_mg_data *mg, INT k, const REAL *b, REAL *x)
{
  haz_mg_level *L = &mg->lev[k];
  INT n = L->A.row;
  haz_mg_smoother(L, b, x, L->t);                               /* x1 = R b */
  if (k == mg->nlev - 1) return;
  haz_mg_level *C = &mg->lev[k + 1];
  array_cp(n, (REAL *)b, L->r); dcsr_aAxpy(-1.0, &L->A, x, L->r);
  dcsr_mxv(&L->V, L->r, C->b);
  haz_mg_vcycle(mg, k + 1, C->b, C->x);
  dcsr_aAxpy(1.0, &L->W, C->x, x);                          /* x2 */
  array_cp(n, (REAL *)b, L->r); dcsr_aAxpy(-1.0, &L->A, x, L->r);
  haz_mg_smoother(L, L->r, L->e, L->t);
  array_axpy(n, 1.0, L->e, x);                              /* x3 */
}

/*!
 * \fn void haz_multigraph_precond(REAL *r, REAL *z, void *data)
 *
 * \brief z = M^{-1} r for the multigraph preconditioner (precond.fct)
 */
void haz_multigraph_precond(REAL *r, REAL *z, void *data)
{
  haz_mg_vcycle((haz_mg_data *)data, 0, r, z);
}

/*!
 * \fn INT haz_multigraph_levels(void *data)
 *
 * \brief Number of levels of the multigraph hierarchy
 */
INT haz_multigraph_levels(void *data)
{
  return data ? ((haz_mg_data *)data)->nlev : 0;
}

/*!
 * \fn void haz_multigraph_level_info(void *data, const INT k, INT *n, INT *nnza, INT *nnzu)
 *
 * \brief Size of level k: number of rows, nnz(A_k) and nnz(U_k)
 */
void haz_multigraph_level_info(void *data, const INT k, INT *n, INT *nnza, INT *nnzu)
{
  haz_mg_data *mg = (haz_mg_data *)data;
  *n = *nnza = *nnzu = 0;
  if (!mg || k < 0 || k >= mg->nlev) return;
  *n = mg->lev[k].A.row;
  *nnza = mg->lev[k].A.nnz;
  *nnzu = mg->lev[k].iu ? mg->lev[k].iu[mg->lev[k].A.row] : 0;
}

/*!
 * \fn dCSRmat *haz_multigraph_level_matrix(void *data, const INT k)
 *
 * \brief Pointer to the matrix A_k of level k (owned by the hierarchy)
 */
dCSRmat *haz_multigraph_level_matrix(void *data, const INT k)
{
  haz_mg_data *mg = (haz_mg_data *)data;
  if (!mg || k < 0 || k >= mg->nlev) return NULL;
  return &mg->lev[k].A;
}

/*!
 * \fn void haz_multigraph_level_diag(void *data, const INT k, const INT its,
 *                                    REAL *rho, INT *npos, REAL *mindd,
 *                                    REAL *condest)
 *
 * \brief Diagnostics of level k: rho = growth factor of the smoother
 *        iteration x <- (I - R_k A_k) x after its power steps from a random
 *        vector; npos = number of positive off-diagonal entries of A_k;
 *        mindd = min over rows of (a_ii - sum_{j!=i}|a_ij|)/|a_ii|;
 *        condest = ||R_k e||_inf with e the vector of ones (the stability
 *        estimate of incomplete factorizations of Chow and Saad).
 */
void haz_multigraph_level_diag(void *data, const INT k, const INT its,
                               REAL *rho, INT *npos, REAL *mindd, REAL *condest)
{
  haz_mg_data *mg = (haz_mg_data *)data;
  *rho = 0.0; *npos = 0; *mindd = 0.0; *condest = 0.0;
  if (!mg || k < 0 || k >= mg->nlev) return;
  haz_mg_level *L = &mg->lev[k];
  INT n = L->A.row, i, q;
  uint64_t s = 12345;
  REAL *x = (REAL *)malloc((n > 0 ? n : 1) * sizeof(REAL)), *y = (REAL *)malloc((n > 0 ? n : 1) * sizeof(REAL));
  REAL *z = (REAL *)malloc((n > 0 ? n : 1) * sizeof(REAL)), *w = (REAL *)malloc((n > 0 ? n : 1) * sizeof(REAL));
  *mindd = DBL_MAX;
  for (i = 0; i < n; i++) {
    REAL d = 0.0, off = 0.0;
    for (q = L->A.IA[i]; q < L->A.IA[i + 1]; q++) {
      if (L->A.JA[q] == i) d = L->A.val[q];
      else { off += fabs(L->A.val[q]); if (L->A.val[q] > 0.0) (*npos)++; }
    }
    REAL dd = (d != 0.0) ? (d - off) / fabs(d) : -DBL_MAX;
    if (dd < *mindd) *mindd = dd;
  }
  for (i = 0; i < n; i++) x[i] = 2.0 * haz_mg_rand(&s) - 1.0;
  REAL nx = array_norm2(n, x); if (nx > 0.0) array_ax(n, 1.0 / nx, x);
  for (INT t = 0; t < its; t++) {
    dcsr_mxv(&L->A, x, y);
    haz_mg_smoother(L, y, z, w);
    array_axpy(n, -1.0, z, x);
    *rho = array_norm2(n, x);
    if (*rho > 0.0) array_ax(n, 1.0 / *rho, x); else break;
  }
  array_set(n, y, 1.0);
  haz_mg_smoother(L, y, z, w);
  *condest = array_norminf(n, z);
  free(x); free(y); free(z); free(w);
}

/*!
 * \fn void haz_multigraph_free(void *data)
 *
 * \brief Free the data from haz_multigraph_setup()
 */
void haz_multigraph_free(void *data)
{
  haz_mg_data *mg = (haz_mg_data *)data;
  if (!mg) return;
  for (INT k = 0; k < mg->nlev; k++) {
    haz_mg_level *L = &mg->lev[k];
    dcsr_free(&L->A);
    free(L->tpos); free(L->blk); free(L->perm);
    haz_mg_ilu_free(L);
    haz_mg_ordered_free(L);
    if (k < mg->nlev - 1) { dcsr_free(&L->W); dcsr_free(&L->V); }
    free(L->b); free(L->x); free(L->r); free(L->e); free(L->t);
  }
  free(mg->lev);
  free(mg);
}
