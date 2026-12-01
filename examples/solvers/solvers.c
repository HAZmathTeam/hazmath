/*! \file examples/Solver/Solver.c
 *
 *  Created by Xiaozhe Hu on 01/01/19.
 *  Copyright 2019_HAZMATH__. All rights reserved.
 *
 * \brief This program read in a matrix and a right hand side and solve it by certain linear solvers
 *
 * \note
 *
 */

/************* HAZMATH FUNCTIONS and INCLUDES ***************************/
#include "hazmath.h"
#include <sys/resource.h>
/***********************************************************************/
// local include (temp)
// if READ_TO_EOF is 0 the first record in the input files is m,n, nnz and n for dvector
//otherwise the number of elements in (i,j,v) or dvector is found by reading until EOF.
#ifndef READ_TO_EOF
#define READ_TO_EOF 0
#endif
#ifdef MGRAPH
/* Bank's original MULTIGRAPH 2.1 (not part of HAZmath), through
   examples/multigraph/multigraph_solve.c; build with
   make WITH_MGRAPH=yes MGRAPH_SRCDIR=/path/to/multigraph/src */
void mgraph_wrap(INT doilu, INT nrow, INT *ia, INT *ja, REAL *a, REAL *rhs,
                 REAL *sol, INT *jareb, REAL *areb, INT *ka);
#endif
/****** MAIN DRIVER **************************************************/
int main(int argc, char* argv[]) {
  printf("\n===========================================================================\n");
  printf("Beginning Program to solve a linear system.\n");
  printf("===========================================================================\n");

  /* matrix and right hand side */
  dCSRmat* A = NULL;
  dvector* b = NULL;
  dvector* x = NULL;

  printf("\n===========================================================================\n");
  printf("Reading the matrix, right hand side, and parameters\n");
  printf("===========================================================================\n");

  /* set Parameters from Reading in Input File */
  input_param inparam;
  param_input_init(&inparam);
  param_input("./input.dat", &inparam);
  /* read the matrix and right hand side */
  SHORT read_to_eof = READ_TO_EOF;
  FILE* fp = NULL;
  char* fnamea = NULL, *fnameb = NULL;
  if (argc < 3) {
    fprintf(stderr, "\n\n=========================================================\n\n");
    fprintf(stderr, "***ERROR: %s called with wrong number of arguments!!!\n", argv[0]);
    fprintf(stderr, "Usage: %s filename_with_MATRIX(I,J,V) filename_with_RHS\n", argv[0]);
    fprintf(stderr, "\n***USING THE DEFAULTS:\n\t\t\t%s A.dat b.dat", argv[0]);
    fprintf(stderr, "\n=========================================================\n\n");
    fnamea = strdup("A.dat");
    fnameb = strdup("b.dat");
    read_to_eof = 0;
//    exit(129);
  } else {
    fnamea = strdup(argv[1]);
    fnameb = strdup(argv[2]);
  }
  printf("Matrix A read from file %s\n", fnamea);
  printf("RHS b read from file %s\n", fnameb);
  printf("read_to_eof=%d\n", read_to_eof);
  if (read_to_eof) {
    A = dcoo_read_eof_dcsr_p(fnamea, NULL, 'A'); //'A' is for ascii.
    if (fnamea) free(fnamea);
    b = dvector_read_eof_p(fnameb, 'A'); //'A' is for ascii
    if (fnameb) free(fnameb);
  } else {
    INT  m, n, nnz;
    fp = fopen(fnamea, "r");
    if (!fp) check_error(ERROR_OPEN_FILE, __FUNCTION__);
    A = dcoo_read_dcsr_p(fp);
    printf("Matrix A read from file %s\n", fnamea);
    if (fnamea) free(fnamea);
    fclose(fp);
    fp = fopen(fnameb, "r");
    if (!fp) check_error(ERROR_OPEN_FILE, __FUNCTION__);
    b = dvector_read_p(fp);
    printf("RHS b read from file %s\n", fnameb);
    if (fnameb) free(fnameb);
    fclose(fp);
  }

  printf("\nMatrix A: %d x %d with %d nonzeros\n", A->row, A->col, A->nnz);
  printf("RHS b: %d entries\n", b->row);

  /************************************************************/
  /*************** ACTION *************************************/
  /* set initial guess */
  dvec_alloc_p(A->row, &x); //  same as x=dvec_create_p(A->row);
  dvec_set(x->row, x, 0.0);

  /* Set Solver Parameters */
  INT solver_flag = -20;
  /* Set parameters for linear iterative methods */
  linear_itsolver_param linear_itparam;
  param_linear_solver_set(&linear_itparam, &inparam);
  /* Set parameters for algebriac multigrid methods */
  AMG_param amgparam;
  param_amg_init(&amgparam);
  param_amg_set(&amgparam, &inparam);
  param_amg_print(&amgparam);

  printf("\n===========================================================================\n");
  printf("Solving the linear system \n");
  printf("===========================================================================\n");

  // Use AMG as iterative solver
  if (linear_itparam.linear_itsolver_type == SOLVER_AMG) {
    solver_flag = linear_solver_amg(A, b, x, &amgparam);
  } else { // Use Krylov Iterative Solver
    // Diagonal preconditioner
    if (linear_itparam.linear_precond_type == PREC_DIAG) {
      solver_flag = linear_solver_dcsr_krylov_diag(A, b, x, &linear_itparam);
    }
    // AMG preconditioner
    else if (linear_itparam.linear_precond_type == PREC_AMG) {
      solver_flag = linear_solver_dcsr_krylov_amg(A, b, x, &linear_itparam, &amgparam);
    }
    // Multigraph preconditioner (Bank-Smith 2002)
    else if (linear_itparam.linear_precond_type == PREC_MULTIGRAPH) {
      solver_flag = linear_solver_dcsr_krylov_multigraph(A, b, x, &linear_itparam);
    }
    // Graph matching multigrid preconditioner (Kim-Xu-Zikatanov 2003)
    else if (linear_itparam.linear_precond_type == PREC_KXZ) {
      solver_flag = linear_solver_dcsr_krylov_kxz(A, b, x, &linear_itparam);
    }
    // No preconditoner
    else {
      solver_flag = linear_solver_dcsr_krylov(A, b, x, &linear_itparam);
    }
  }

#ifdef MGRAPH
  /* the same system, from zero, with Bank's original MULTIGRAPH 2.1
     (mginit + mg, parameters in examples/multigraph/multigraph_solve.h) */
  {
    printf("\n===========================================================================\n");
    printf("Original MULTIGRAPH 2.1 (R. E. Bank)\n");
    printf("===========================================================================\n");
    dvector rhs = dvec_create(b->row), sol = dvec_create(A->row);
    dvec_cp(b, &rhs);            /* mg_ overwrites the right hand side */
    dvec_set(sol.row, &sol, 0.0);
    mgraph_wrap(1, A->row, A->IA, A->JA, A->val, rhs.val, sol.val, NULL, NULL, NULL);
    dvector r = dvec_create(A->row);
    dvec_cp(b, &r);
    dcsr_aAxpy(-1.0, A, sol.val, r.val);
    printf("MULTIGRAPH: |b-Ax|_2/|b|_2 = %.4e\n", dvec_norm2(&r) / dvec_norm2(b));
    dvec_free(&rhs); dvec_free(&sol); dvec_free(&r);
  }
#endif

  // Clean up memory
  free(A);
  free(b);
  free(x);
  /* Peak RAM usage */
  {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
#ifdef __APPLE__
    double peak_mb = (double)ru.ru_maxrss / (1024.0 * 1024.0); /* bytes on macOS */
#else
    double peak_mb = (double)ru.ru_maxrss / 1024.0; /* KB on Linux */
#endif
    printf("\nPeak RSS = %.2f MB\n", peak_mb);
  }
} /* End of Program */
/*******************************************************************/
