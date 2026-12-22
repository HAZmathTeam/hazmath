/*! \file examples/solver/test_Schwarz.c
 *
 *  Created by Ludmil Zikatanov on 20230116.
 *  Copyright 2022_HAZMATH__. All rights reserved.
 *
 * \brief This program reads in a matrix and solves it by the Schwarz method.
 *
 * \note
 *
 */

/************* HAZMATH FUNCTIONS and INCLUDES ***************************/
#include "hazmath.h"
/***********************************************************************/
/*!
 * \fn static ivector *mis_power(dCSRmat *A, const INT k)
 *
 * \brief Maximal independent set in the graph of A^k (greedy, natural
 *        ordering). A^k is not formed: the neighbors of i in A^k are the
 *        vertices at distance <=k from i in the graph of A, found by BFS.
 *
 * \note  The pattern of A is assumed symmetric. Every vertex is at distance
 *        <=k from a seed, so Schwarz_setup() with these seeds and
 *        Schwarz_maxlvl=k gives blocks (distance 1 in A^k) covering all dofs.
 */
static ivector *mis_power(dCSRmat *A, const INT k) {
  INT n = A->row, i, j, ij, lvl, lbegin, lend, m, nseeds = 0;
  INT *queue = (INT *)calloc(n, sizeof(INT));
  INT *last = (INT *)calloc(n, sizeof(INT));    // last seed whose BFS visited i
  INT *covered = (INT *)calloc(n, sizeof(INT)); // 1 if within distance k of a seed
  ivector *seeds = (ivector *)calloc(1, sizeof(ivector));
  seeds[0] = ivec_create(n);
  for (i = 0; i < n; ++i) last[i] = -1;
  for (i = 0; i < n; ++i) {
    if (covered[i]) continue;
    seeds->val[nseeds++] = i;
    queue[0] = i;
    last[i] = i;
    covered[i] = 1;
    lbegin = 0;
    lend = 1;
    for (lvl = 0; lvl < k && lbegin < lend; ++lvl) {
      m = lend;
      for (; lbegin < lend; ++lbegin) {
        for (ij = A->IA[queue[lbegin]]; ij < A->IA[queue[lbegin] + 1]; ++ij) {
          j = A->JA[ij];
          if (last[j] == i) continue;
          last[j] = i;
          covered[j] = 1;
          queue[m++] = j;
        }
      }
      lend = m;
    }
  }
  seeds->row = nseeds;
  free(queue);
  free(last);
  free(covered);
  return seeds;
}
// performs maxiter schwarz iterations.
// none of the arguments should be changed here except the approximation x!
/****** MAIN DRIVER **************************************************/
int main(int argc, char* argv[]) {
  /* matrix and right hand side */
  fprintf(stdout, "\n===========================================================================\n");
  fprintf(stdout, "Program to test multiplicative Schwarz method for a linear system in CSR format.\n");
  fprintf(stdout, "===========================================================================\n");
  fprintf(stdout, "\n===========================================================================\n");
  fprintf(stdout, "Reading the matrix, right hand side, and parameters\n");
  fprintf(stdout, "===========================================================================\n");
  /* set Parameters from Reading in Input File */
  input_param inparam;
  param_input_init(&inparam);
  param_input("./input_Schwarz.dat", &inparam);
  /* Set Solver Parameters */
  INT solver_flag;
  /* Set parameters for linear iterative methods */
  linear_itsolver_param linear_itparam;
  param_linear_solver_set(&linear_itparam, &inparam);
  REAL tol = linear_itparam.linear_tol;
  /* Set parameters for algebriac multigrid methods */
  AMG_param amgparam;
  param_amg_init(&amgparam);
  param_amg_set(&amgparam, &inparam);
  param_amg_print(&amgparam);
  Schwarz_param swzparam;
  Schwarz_data  Schwarz;
  //
  fprintf(stdout, "\n===========================================================================\n");
  fprintf(stdout, "Solving the linear system \n");
  fprintf(stdout, "===========================================================================\n");

  // --------------------------------------------------------------------------------------------
  // initialize the schwarz parameters:
  param_Schwarz_init(&swzparam);
  // Use Iterative Solver
  param_linear_solver_print(&linear_itparam);
  //
  param_amg_print(&amgparam);
  //    if (amgparam.Schwarz_levels > 0 ) {
  swzparam.Schwarz_mmsize = amgparam.Schwarz_mmsize;
  swzparam.Schwarz_maxlvl = amgparam.Schwarz_maxlvl;
  swzparam.Schwarz_type   = amgparam.Schwarz_type;
  swzparam.Schwarz_blksolver = amgparam.Schwarz_blksolver;
  //    }
  Schwarz.Schwarz_type = swzparam.Schwarz_type;
  Schwarz.swzparam = &swzparam;
  //
  param_Schwarz_print(&swzparam);
  /************************************************************/
  dCSRmat* A = calloc(1, sizeof(dCSRmat));
  dcoo_read_dcsr("A.dat", A); //'A' is for ascii.
  fprintf(stdout, "\n%%%% Matrix stat: rows(A)=%d,cols(A)=%d,nnz(A)=%d\n", A->row, A->col, A->nnz);
  //
  dvector b, x;
  b = dvec_create(A->row);
  x = dvec_create(A->row);
  // Set the same matrix for Schwarz:
  Schwarz.A = A[0];
  // random RHS
  dvec_rand(b.row, &b);
  // x0=0
  memset(x.val, 0, x.row * sizeof(REAL));
  INT iter = 0, niter = 1000;
  REAL relres = 1e10, rnrm0 = 1e20, rnrm = 1e20;
  rnrm0 = residual_norm(A, &x, &b);
  // seeds: MIS in the graph of A^k, k=Schwarz_maxlvl; the blocks are then the
  // neighborhoods of the seeds in A^k. For k<=0 use the seeds of Schwarz_setup().
  ivector* seeds = NULL;
  if (swzparam.Schwarz_maxlvl > 0)
    seeds = mis_power(A, swzparam.Schwarz_maxlvl);
  Schwarz_setup(&Schwarz, &swzparam, seeds);
  while (relres > tol && iter < niter) {
    rnrm = residual_norm(A, &x, &b);
    relres = rnrm / rnrm0;
    fprintf(stdout, "\nres(%d)=%.5e; relres(%d)=%.5e;", iter + 1, rnrm, iter + 1, relres);
    ++iter;
    smoother_dcsr_Schwarz(&Schwarz, &x, &b, 1);
  }
  relres = rnrm / rnrm0;
  fprintf(stdout, "\nres(%d)=%.5e; relres(%d)=%.5e;", iter + 1, rnrm, iter + 1, rnrm / rnrm0);
  // end iterations
  fprintf(stdout, "\n%%%% end iters\n");
  /* Clean up memory */
  dvec_free(&b);
  dvec_free(&x);
  if (seeds) ivec_free(seeds);
  Schwarz.A = dcsr_create(0, 0, 0);
  schwarz_data_free(&Schwarz);
  dcsr_free(A);// A is a void pointer so we can free it.
  free(A);
  free(seeds);
}
/*******************************************************************/
/* End of Program */
