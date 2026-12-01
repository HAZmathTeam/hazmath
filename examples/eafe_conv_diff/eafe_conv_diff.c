/*! \file examples/eafe_conv_diff/eafe_conv_diff.c
 *
 *  Created by Ludmil Zikatanov on 20261130 (with AI assistance, Claude
 *  Opus 5.5, Anthropic), from examples/elliptic_p1/elliptic_p1.c (James
 *  Adler, Xiaozhe Hu, and Ludmil Zikatanov, 20190420).
 *
 *  \note EAFE discretization (J. Xu and L. Zikatanov, Math. Comp. 68
 *        (1999) 1429--1446) of -div(alpha grad u + beta u) = f on the
 *        unit cube in any dimension, solved by GMRES with the graph
 *        matching multigrid preconditioner (H. Kim, J. Xu and
 *        L. Zikatanov, Numer. Linear Algebra Appl. 10 (2003) 181--195).
 *        Coefficients and test problems: functions_eafe_conv_diff.h.
 *
 *  Usage: ./eafe_conv_diff.ex input/FILE.input
 *         (keys dimension, eafe_levels, eafe_problem, eafe_b, eafe_prec)
 *     or  ./eafe_conv_diff.ex [dim] [levels] [problem] [b] [prec]
 *         (defaults 2, 9, 1, 1e3, 4; n = 2^levels divisions per side;
 *         prec 4 = PREC_KXZ, 3 = PREC_MULTIGRAPH (Bank-Smith)).
 *         problem >= 11: test problems of Kim-Xu-Zikatanov 2003 (11-14)
 *         and 2004 (21-24), dim = 2, and the 3D rotating flow (31,
 *         dim = 3), compared by solve_compare().
 */
/*********************************************************************/
#include "hazmath.h"
#include "functions_eafe_conv_diff.h"
#include "supporting_eafe_conv_diff.h"
/****************************************************************************/
/*
 * refinement type: .gt. 10 is uniform refinement and .le. 10
 *                  (typically 0) is the newest vertex bisection
*/
#ifndef SPATIAL_DIMENSION
#define SPATIAL_DIMENSION 2
#endif
/**/
#ifndef REFINEMENT_LEVELS
#define REFINEMENT_LEVELS 9
#endif
/**/
#ifndef REFINEMENT_TYPE
#define REFINEMENT_TYPE 11
#endif
/****************************************************************************/
/* value of name{...} in an input file read by get_input(), or dflt */
static REAL eafe_cfg_real(config_z* c, const char* name, REAL dflt) {
  for (INT i = 0; i < c->num_fields; i++) {
    field_z* f = &c->fields[i];
    if (strcmp(f->name, name)) continue;
    if (f->type == TYPE_INTEGER) return (REAL)f->value.int_val;
    if (f->type == TYPE_DOUBLE) return f->value.dbl_val;
  }
  return dflt;
}
/****************************************************************************/
int main(int argc, char* argv[]) {
  setvbuf(stdout, NULL, _IONBF, 0);
  // Overall CPU Timing
  clock_t clk_all_start = clock();
  //
  INT dim = SPATIAL_DIMENSION, ref_levels = REFINEMENT_LEVELS, prec = PREC_KXZ;
  eafe_problem = 1;
  eafe_b = 1e3;
  if (argc > 1 && !isdigit((unsigned char)argv[1][0])) {
    /* input file, e.g. input/kxz2003_A.input (format as in examples/amr_grids) */
    FILE* fp = fopen(argv[1], "r");
    if (fp == NULL) {
      fprintf(stderr, "\n***ERROR: cannot open the input file %s\n", argv[1]);
      return 1;
    }
    fclose(fp);
    config_z config = get_input(argv[1]);
    for (INT i = 0; i < config.num_fields; i++)
      if (!strcmp(config.fields[i].name, "title") && config.fields[i].type == TYPE_STRING)
        fprintf(stdout, "\n%s: %s\n", argv[1], config.fields[i].value.str_val);
    dim = (INT)eafe_cfg_real(&config, "dimension", (REAL)dim);
    ref_levels = (INT)eafe_cfg_real(&config, "eafe_levels", (REAL)ref_levels);
    eafe_problem = (INT)eafe_cfg_real(&config, "eafe_problem", (REAL)eafe_problem);
    eafe_b = eafe_cfg_real(&config, "eafe_b", eafe_b);
    prec = (INT)eafe_cfg_real(&config, "eafe_prec", (REAL)prec);
    free_config(&config);
  } else {
    if (argc > 1) dim = atoi(argv[1]);
    if (argc > 2) ref_levels = atoi(argv[2]);
    if (argc > 3) eafe_problem = atoi(argv[3]);
    if (argc > 4) eafe_b = atof(argv[4]);
    if (argc > 5) prec = atoi(argv[5]);
  }
  eafe_prec = (prec == PREC_MULTIGRAPH) ? PREC_MULTIGRAPH : PREC_KXZ;
  INT ref_type = REFINEMENT_TYPE; // >10 uniform refinement;
  //
  scomplex** sc_all = NULL, *sc = NULL;
  INT ndiv = (1 << ref_levels);
  fprintf(stdout, "\nEAFE: dim=%lld, levels=%lld, problem=%lld, b=%.3e\n",
          (long long)dim, (long long)ref_levels, (long long)eafe_problem, eafe_b);
  fprintf(stdout, "\nMeshing in dimension=%lld ...", (long long)dim);
  clock_t clk_mesh_start = clock();
  sc_all = mesh_cube_init(dim, ndiv, ref_type);
  fprintf(stdout, "\nElements = Simplexes = %12lld;\nDoF      = Vertices  = %12lld\n", (long long)sc_all[0]->ns, (long long)sc_all[0]->nv); fflush(stdout);
  sc = sc_all[0];
  scfinalize(sc, NULL, (INT)1);
  sc_vols(sc);
  clock_t clk_mesh_end = clock();
  /* Assemble */
  clock_t clk_assembly_start = clock();
  dCSRmat A = dcsr_create(0, 0, 0);
  dvector rhs, sol;
  rhs.row = 0; rhs.val = NULL;
  sol.row = 0; sol.val = NULL;
  call_assembly(sc, &A, &rhs);
  clock_t clk_assembly_end = clock();
  /* M-matrix check (Xu-Zikatanov 1999, Lemma 3.2): positive off-diagonals */
  INT i, ij, npos = 0;
  REAL pmax = 0e0, dmax = 0e0;
  for (i = 0; i < A.row; ++i)
    for (ij = A.IA[i]; ij < A.IA[i + 1]; ++ij) {
      if (A.JA[ij] == i) { if (fabs(A.val[ij]) > dmax) dmax = fabs(A.val[ij]); }
      else if (A.val[ij] > 0e0) { npos++; if (A.val[ij] > pmax) pmax = A.val[ij]; }
    }
  fprintf(stdout, "\nnnz(A)=%lld; positive off-diagonal entries: %lld (max %.3e = %.3e * max|a_ii|)\n",
          (long long)A.nnz, (long long)npos, pmax, (dmax > 0e0) ? pmax / dmax : 0e0);
  /*Solve*/
  clock_t clk_solver_start = clock();
  INT iter;
  if (eafe_problem >= 11) {
    /* KXZ 2003, 2004 problems: MG and GMRES+MG, rel. residual 1e-6 */
    solve_compare(&A, &rhs, &sol, 1e-6);
    iter = 0;
  } else {
    iter = solveit(&A, &rhs, &sol);
  }
  clock_t clk_solver_end = clock();
  /* monotonicity (Xu-Zikatanov 1999, (3.6)): f >= 0, g = 0 give u_h >= 0 */
  REAL umin = sol.val[0], umax = sol.val[0];
  for (i = 1; i < sol.row; ++i) {
    if (sol.val[i] < umin) umin = sol.val[i];
    if (sol.val[i] > umax) umax = sol.val[i];
  }
  fprintf(stdout, "\nGMRES+%s iterations=%lld; min(u_h)=%.6e, max(u_h)=%.6e\n",
          (eafe_prec == PREC_MULTIGRAPH) ? "multigraph" : "KXZ", (long long)iter, umin, umax);
  short todraw = (INT)(A.row < 128 * 128);
  fprintf(stdout, "\n%%%%%%Drawing the grid: %s\n", todraw ? "ON" : "OFF");
  draw_grids(todraw, sc, &sol);
  haz_scomplex_free(sc_all[0]);
  free(sc_all);
  dvec_free(&sol);
  dvec_free(&rhs);
  dcsr_free(&A);
  clock_t clk_all_end = clock();
  fprintf(stdout, "\n%%%%%%CPUtime(mesh)     = %10.3f sec\n%%%%%%CPUtime(assembly) = %10.3f sec\n%%%%%%CPUtime(solver)   = %10.3f sec\n%%%%%%CPUtime(all)      = %10.3f sec\n",
    (REAL)(clk_mesh_end - clk_mesh_start) / CLOCKS_PER_SEC,
    (REAL)(clk_assembly_end - clk_assembly_start) / CLOCKS_PER_SEC,
    (REAL)(clk_solver_end - clk_solver_start) / CLOCKS_PER_SEC,
    (REAL)(clk_all_end - clk_all_start) / CLOCKS_PER_SEC);
  return 0;
}
