/*! \file examples/solvers/haz_multigraph_test.c
 *
 *  Created by Ludmil Zikatanov on 20261130 (with AI assistance, Claude
 *  Opus 5.5, Anthropic).
 *
 * \brief Test of the multigraph preconditioner (src/solver/haz_multigraph.c)
 *        of R. E. Bank and R. K. Smith, "An algebraic multilevel multigraph
 *        algorithm", author's preprint,
 *        https://ccom.ucsd.edu/~reb/reports/a88.pdf.gz
 *
 *        Matrices of Section 8 of the preprint: the 5-point Laplacian A on an
 *        n x n grid and 8I - A; and a nonsymmetric upwind
 *        convection-diffusion matrix. GMRES preconditioned by the
 *        multigraph V-cycle, drop tolerance 1e-2, no fill bound, no level
 *        bound, six digits of residual reduction (as in Table 8.1 of the
 *        preprint, which uses composite step CG instead of GMRES).
 *
 *        Usage: ./haz_multigraph_test.ex [dtol]
 */

/************* HAZMATH FUNCTIONS and INCLUDES ***************************/
#include "hazmath.h"
#include <time.h>
/***********************************************************************/

static double wtime(void)
{
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}

/* 5-point matrix on n x n interior points:
   type 0: A (Laplacian), type 1: 8I - A,
   type 2: -Delta u + beta.grad u, beta = (b,b), first order upwind, scaled by h^2 */
static dCSRmat five_point(INT n, INT type, REAL b)
{
  INT N = n * n, k = 0;
  REAL h = 1.0 / (n + 1), bh = b * h;
  dCSRmat A = dcsr_create(N, N, 5 * N);
  for (INT i = 0; i < N; i++) {
    INT x = i % n, y = i / n;
    REAL dg = 4.0, w = -1.0, s = -1.0, e = -1.0, nn = -1.0;
    if (type == 2) { dg += 2.0 * bh; w -= bh; s -= bh; }
    if (type == 1) { dg = 8.0 - dg; w = -w; s = -s; e = -e; nn = -nn; }
    A.IA[i] = k;
    if (y > 0)     { A.JA[k] = i - n; A.val[k++] = s; }
    if (x > 0)     { A.JA[k] = i - 1; A.val[k++] = w; }
    A.JA[k] = i; A.val[k++] = dg;
    if (x < n - 1) { A.JA[k] = i + 1; A.val[k++] = e; }
    if (y < n - 1) { A.JA[k] = i + n; A.val[k++] = nn; }
  }
  A.IA[N] = k; A.nnz = k;
  return A;
}

static void run(const char *name, dCSRmat *A, REAL dtol)
{
  INT N = A->row;
  dvector b = dvec_create(N), x = dvec_create(N), r = dvec_create(N);
  linear_itsolver_param itparam;
  param_linear_solver_init(&itparam);
  itparam.linear_itsolver_type = SOLVER_VGMRES;
  itparam.linear_precond_type  = PREC_MULTIGRAPH;
  itparam.linear_stop_type     = STOP_REL_RES;
  itparam.linear_tol           = 1e-6;
  itparam.linear_maxit         = 500;
  itparam.linear_restart       = 50;
  itparam.linear_print_level   = 0;
  for (INT i = 0; i < N; i++) b.val[i] = 1.0;
  dvec_set(N, &x, 0.0);

  double t0 = wtime();
  void *mg = haz_multigraph_setup(A, NULL, dtol, 0, 1000, 0);
  double tsetup = wtime() - t0;
  precond pc; pc.data = mg; pc.fct = haz_multigraph_precond;
  t0 = wtime();
  INT iter = solver_dcsr_linear_itsolver(A, &b, &x, &pc, &itparam);
  double tsolve = wtime() - t0;

  dvec_cp(&b, &r);
  dcsr_aAxpy(-1.0, A, x.val, r.val);
  REAL digits = -log10(dvec_norm2(&r) / dvec_norm2(&b));
  printf("%-10s %8lld %7lld %8.1f %7lld %10.2e %10.2e\n", name, (long long)N,
         (long long)haz_multigraph_levels(mg), digits, (long long)iter, tsetup, tsolve);
  haz_multigraph_free(mg);
  dvec_free(&b); dvec_free(&x); dvec_free(&r);
}

/****** MAIN DRIVER **************************************************/
int main(int argc, char *argv[])
{
  REAL dtol = (argc > 1) ? atof(argv[1]) : 1e-2;
  INT ns[6] = {10, 20, 40, 80, 160, 320};
  const char *names[3] = {"A", "8I-A", "conv-diff"};
  printf("\nMultigraph (Bank-Smith 2002, AMD ordering), GMRES(50), dtol = %.1e\n", dtol);
  printf("digits = -log10(|b-Ax|_2/|b|_2); times in seconds\n\n");
  printf("%-10s %8s %7s %8s %7s %10s %10s\n", "matrix", "N", "levels", "digits",
         "iter", "setup", "solve");
  for (INT t = 0; t < 3; t++) {
    for (INT q = 0; q < 6; q++) {
      dCSRmat A = five_point(ns[q], t, 1000.0);
      run(names[t], &A, dtol);
      dcsr_free(&A);
    }
    printf("\n");
  }
  return 0;
}
