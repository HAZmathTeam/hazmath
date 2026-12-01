/*! \file examples/solvers/amd_test.c
 *
 *  Created by Ludmil Zikatanov on 20261130 (with AI assistance, Claude
 *  Opus 5.5, Anthropic).
 *
 * \brief Test of the approximate minimum degree ordering haz_amd()
 *        (src/graphs/amd.c).
 *
 *        Part 1: nonzeros of L below the diagonal, computed from the
 *        elimination tree, for the identity ordering, haz_amd() and the
 *        AMD of SuiteSparse (amd_order()).
 *
 *        Part 2: the HAZmath direct solver run_hazmath_factorize() on
 *        Dirichlet Laplacians with permute_algorithm=0 (identity) and
 *        permute_algorithm=1 (AMD): nnz(U), times, relative residual.
 *
 *        Part 3: edge cases (one vertex, no edges, duplicate entries and
 *        two components, a pattern stored in one row, a complete graph).
 *
 * \note The comparison with amd_order() of SuiteSparse is compiled only
 *       when WITH_SUITESPARSE=1; otherwise its columns show "-".
 */

/************* HAZMATH FUNCTIONS and INCLUDES ***************************/
#include "hazmath.h"
#if WITH_SUITESPARSE
#include <amd.h>
#endif
#include <time.h>
/***********************************************************************/

typedef struct { INT n, *ia, *ja; } pattern;

static double wtime(void)
{
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}

static void pattern_free(pattern *P) { free(P->ia); free(P->ja); }

/* stencil on an N^d grid, d=2,3: 5/7-point, or 9/27-point if full=1 */
static pattern grid(INT N, INT d, INT full)
{
  pattern P;
  INT n = (d == 2) ? N * N : N * N * N, i, k = 0;
  INT maxnb = full ? (d == 2 ? 9 : 27) : 2 * d + 1;
  P.n = n;
  P.ia = calloc(n + 1, sizeof(INT));
  P.ja = calloc((size_t)n * maxnb, sizeof(INT));
  for (i = 0; i < n; i++) {
    INT c[3] = {i % N, (i / N) % N, d == 3 ? i / (N * N) : 0};
    for (INT dz = (d == 3 ? -1 : 0); dz <= (d == 3 ? 1 : 0); dz++)
      for (INT dy = -1; dy <= 1; dy++)
        for (INT dx = -1; dx <= 1; dx++) {
          INT s = abs(dx) + abs(dy) + abs(dz);
          INT x = c[0] + dx, y = c[1] + dy, z = c[2] + dz;
          if (!full && s > 1) continue;
          if (x < 0 || y < 0 || z < 0 || x >= N || y >= N || (d == 3 && z >= N)) continue;
          P.ja[k++] = x + N * y + N * N * z;
        }
    P.ia[i + 1] = k;
  }
  return P;
}

/* G plus one vertex adjacent to all others (a dense row); frees G */
static pattern arrow(pattern G)
{
  pattern P;
  INT n = G.n + 1, k = 0, i, q;
  P.n = n;
  P.ia = calloc(n + 1, sizeof(INT));
  P.ja = calloc(G.ia[G.n] + 2 * (size_t)n, sizeof(INT));
  for (i = 0; i < G.n; i++) {
    for (q = G.ia[i]; q < G.ia[i + 1]; q++) P.ja[k++] = G.ja[q];
    P.ja[k++] = G.n;
    P.ia[i + 1] = k;
  }
  for (i = 0; i <= G.n; i++) P.ja[k++] = i;
  P.ia[n] = k;
  pattern_free(&G);
  return P;
}

/* m random edges, each stored once (A is not symmetric) */
static pattern random_graph(INT n, INT m, unsigned seed)
{
  pattern P;
  INT t, i, *ei = malloc(m * sizeof(INT)), *ej = malloc(m * sizeof(INT));
  INT *pos = malloc(n * sizeof(INT));
  srand(seed);
  P.n = n;
  P.ia = calloc(n + 1, sizeof(INT));
  P.ja = malloc(m * sizeof(INT));
  for (t = 0; t < m; t++) { ei[t] = rand() % n; ej[t] = rand() % n; P.ia[ei[t] + 1]++; }
  for (i = 0; i < n; i++) P.ia[i + 1] += P.ia[i];
  for (i = 0; i < n; i++) pos[i] = P.ia[i];
  for (t = 0; t < m; t++) P.ja[pos[ei[t]]++] = ej[t];
  free(pos); free(ei); free(ej);
  return P;
}

/* number of nonzeros of L below the diagonal for the ordering perm,
   from the row subtrees of the elimination tree (Liu 1990) */
static long long fill_count(pattern P, const INT *perm)
{
  INT n = P.n, i, q, k, j;
  INT *xa = calloc(n + 1, sizeof(INT)), *ad, *pos;
  INT *ip = malloc(n * sizeof(INT)), *par = malloc(n * sizeof(INT));
  INT *anc = malloc(n * sizeof(INT)), *mk = malloc(n * sizeof(INT));
  long long cnt = 0;
  /* adjacency of A+A^T without the diagonal */
  for (i = 0; i < n; i++)
    for (q = P.ia[i]; q < P.ia[i + 1]; q++)
      if (P.ja[q] != i) { xa[i + 1]++; xa[P.ja[q] + 1]++; }
  for (i = 0; i < n; i++) xa[i + 1] += xa[i];
  ad = malloc((xa[n] + 1) * sizeof(INT));
  pos = malloc(n * sizeof(INT));
  for (i = 0; i < n; i++) pos[i] = xa[i];
  for (i = 0; i < n; i++)
    for (q = P.ia[i]; q < P.ia[i + 1]; q++)
      if ((j = P.ja[q]) != i) { ad[pos[i]++] = j; ad[pos[j]++] = i; }
  /* elimination tree */
  for (k = 0; k < n; k++) ip[perm[k]] = k;
  for (k = 0; k < n; k++) {
    INT v = perm[k];
    par[k] = -1; anc[k] = -1;
    for (q = xa[v]; q < xa[v + 1]; q++) {
      INT r = ip[ad[q]];
      if (r >= k) continue;
      while (anc[r] != -1 && anc[r] != k) { INT nx = anc[r]; anc[r] = k; r = nx; }
      if (anc[r] == -1) { anc[r] = k; par[r] = k; }
    }
  }
  /* row subtrees */
  for (k = 0; k < n; k++) mk[k] = -1;
  for (k = 0; k < n; k++) {
    INT v = perm[k];
    mk[k] = k;
    for (q = xa[v]; q < xa[v + 1]; q++)
      for (j = ip[ad[q]]; j < k && mk[j] != k; j = par[j]) { mk[j] = k; cnt++; }
  }
  free(xa); free(ad); free(pos); free(ip); free(par); free(anc); free(mk);
  return cnt;
}

static INT is_permutation(INT n, const INT *p)
{
  char *seen = calloc(n, 1);
  INT ok = 1;
  for (INT k = 0; k < n; k++) {
    if (p[k] < 0 || p[k] >= n || seen[p[k]]) { ok = 0; break; }
    seen[p[k]] = 1;
  }
  free(seen);
  return ok;
}

static void fill_test(const char *name, pattern P)
{
  INT n = P.n, i, st;
  INT *p0 = malloc(n * sizeof(INT)), *p1 = malloc(n * sizeof(INT));
  double t1;
  for (i = 0; i < n; i++) p0[i] = i;
  t1 = wtime(); st = haz_amd(n, P.ia, P.ja, p1, NULL); t1 = wtime() - t1;
  if (st != 0 || !is_permutation(n, p1))
    printf("### ERROR: haz_amd failed on %s (status %lld)\n", name, (long long)st);
  printf("%-16s %8lld %12lld %12lld %8.3f", name, (long long)n,
         fill_count(P, p0), fill_count(P, p1), t1);
#if WITH_SUITESPARSE
  {
    INT *p2 = malloc(n * sizeof(INT));
    double t2 = wtime();
    int st2 = amd_order((int)n, P.ia, P.ja, p2, NULL, NULL);
    t2 = wtime() - t2;
    if (st2 != AMD_OK && st2 != AMD_OK_BUT_JUMBLED)
      printf("  ### WARNING: amd_order status %d", st2);
    printf(" %12lld %8.3f\n", fill_count(P, p2), t2);
    free(p2);
  }
#else
  printf(" %12s %8s\n", "-", "-");
#endif
  free(p0); free(p1);
  pattern_free(&P);
}

/* Dirichlet Laplacian, 5-point (d=2) or 7-point (d=3) on N^d interior points */
static dCSRmat laplacian(INT N, INT d)
{
  INT n = (d == 2) ? N * N : N * N * N, k = 0, i, a;
  dCSRmat A = dcsr_create(n, n, (2 * d + 1) * n);
  for (i = 0; i < n; i++) {
    INT c[3] = {i % N, (i / N) % N, d == 3 ? i / (N * N) : 0}, st[3] = {1, N, N * N};
    A.IA[i] = k;
    for (a = d - 1; a >= 0; a--) if (c[a] > 0) { A.JA[k] = i - st[a]; A.val[k++] = -1.; }
    A.JA[k] = i; A.val[k++] = 2. * d;
    for (a = 0; a < d; a++) if (c[a] < N - 1) { A.JA[k] = i + st[a]; A.val[k++] = -1.; }
  }
  A.IA[n] = k;
  A.nnz = k;
  return A;
}

static void factor_test(const char *name, INT N, INT d)
{
  dCSRmat A = laplacian(N, d);
  INT n = A.row, i;
  dvector b = dvec_create(n), x = dvec_create(n), r = dvec_create(n);
  for (i = 0; i < n; i++) b.val[i] = sin(0.37 * i) + 1.;
  for (SHORT alg = 0; alg <= 1; alg++) {
    SHORT more_params[3] = {1, 1, alg}; /* is_sym, use_perm, permute_algorithm */
    dCSRmat *U, *L;
    dvector *dinv;
    SHORT *extra;
    ivector *perm;
    double tf, ts;
    tf = wtime();
    void *Numeric = run_hazmath_factorize(&A, 0, (void *)more_params);
    tf = wtime() - tf;
    hazmath_get_numeric(Numeric, &U, &dinv, &extra, &L, &perm);
    dvec_set(n, &x, 0.);
    ts = wtime();
    run_hazmath_solve(&A, &b, &x, Numeric, 0);
    ts = wtime() - ts;
    dvec_cp(&b, &r);
    dcsr_aAxpy(-1., &A, x.val, r.val);
    printf("%-12s %8lld %-9s %12lld %8.3f %8.3f %12.2e\n", name, (long long)n,
           alg ? "AMD" : "identity", (long long)U->nnz, tf, ts,
           dvec_norm2(&r) / dvec_norm2(&b));
    /* Numeric is not freed: in a SuiteSparse build hazmath_free_numeric()
       frees an UMFPACK factorization */
  }
  dvec_free(&b); dvec_free(&x); dvec_free(&r);
  dcsr_free(&A);
}

/* edge cases: haz_amd must return 0, a permutation, and iperm = perm^{-1} */
static void edge_test(const char *name, INT n, INT *ia, INT *ja)
{
  INT *p = malloc((n > 0 ? n : 1) * sizeof(INT)), *ip = malloc((n > 0 ? n : 1) * sizeof(INT));
  INT st = haz_amd(n, ia, ja, p, ip), ok = (st == 0) && is_permutation(n, p);
  for (INT k = 0; ok && k < n; k++) if (ip[p[k]] != k) ok = 0;
  printf("%-28s n=%2lld  %s\n", name, (long long)n, ok ? "ok" : "### FAILED");
  free(p); free(ip);
}

/****** MAIN DRIVER **************************************************/
int main(int argc, char *argv[])
{
  printf("\n===========================================================================\n");
  printf("Test of the approximate minimum degree ordering haz_amd().\n");
  printf("===========================================================================\n");
  printf("\nPart 1: nonzeros of L below the diagonal; times in seconds\n\n");
  printf("%-16s %8s %12s %12s %8s %12s %8s\n", "pattern", "n", "identity",
         "haz_amd", "time", "SS amd", "time");
  fill_test("5-point N=30", grid(30, 2, 0));
  fill_test("5-point N=100", grid(100, 2, 0));
  fill_test("5-point N=300", grid(300, 2, 0));
  fill_test("9-point N=200", grid(200, 2, 1));
  fill_test("7-point N=10", grid(10, 3, 0));
  fill_test("7-point N=20", grid(20, 3, 0));
  fill_test("7-point N=40", grid(40, 3, 0));
  fill_test("27-point N=20", grid(20, 3, 1));
  fill_test("dense vertex", arrow(grid(100, 2, 0)));
  fill_test("random graph", random_graph(10000, 30000, 7));

  printf("\nPart 2: HAZmath direct solver; times in seconds;"
         " residual |b-Ax|_2/|b|_2\n\n");
  printf("%-12s %8s %-9s %12s %8s %8s %12s\n", "pattern", "n", "ordering",
         "nnz(U)", "factor", "solve", "residual");
  factor_test("5-point 100", 100, 2);
  factor_test("5-point 200", 200, 2);
  factor_test("7-point 20", 20, 3);
  factor_test("7-point 30", 30, 3);

  printf("\nPart 3: edge cases\n\n");
  {
    INT ia1[] = {0, 1}, ja1[] = {0};
    edge_test("one vertex", 1, ia1, ja1);
    INT ia2[] = {0, 0, 0, 0}, ja2[] = {0};
    edge_test("no edges", 3, ia2, ja2);
    INT ia3[] = {0, 2, 3, 4, 6}, ja3[] = {1, 1, 0, 3, 2, 2};
    edge_test("duplicates, two components", 4, ia3, ja3);
    INT ia4[] = {0, 3, 3, 3, 3}, ja4[] = {1, 2, 3};
    edge_test("star stored in one row", 4, ia4, ja4);
    INT ia5[7], ja5[36], k = 0;
    for (INT i = 0; i < 6; i++) { ia5[i] = k; for (INT j = 0; j < 6; j++) ja5[k++] = j; }
    ia5[6] = k;
    edge_test("complete graph K6", 6, ia5, ja5);
  }
  return 0;
}
