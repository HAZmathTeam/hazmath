/*! \file examples/solvers/solvers_bdcsr.c
 *
 *  Created by Xiaozhe Hu on 04/16/22.
 *  Copyright 2022_HAZMATH__. All rights reserved.
 *
 * \brief Reads a Stokes system in block_dCSRmat format and solves it with the
 *        solver of examples/stokes_biot (stokes_br_precond.h): right
 *        preconditioned GMRES with a block lower triangular AMG preconditioner.
 *
 *        The system is the full Bernardi-Raugel/P0 discretization of Stokes on
 *        the unit square, uniform 8 x 8 mesh, mu = 1, Dirichlet conditions on
 *        the whole boundary, written by examples/stokes_biot (test 0, level 3):
 *          A11.dat   velocity block [ bubbles, u_1, u_2 ],
 *          A12.dat, A21.dat   B^T and B,
 *          A22.dat   pressure block (zero),
 *          Arhs.dat  right hand side,
 *          Mp.dat    diagonal of the P0 mass matrix (element areas).
 *        A11, A12 and A21 are split below into the blocks [ bubbles, u_1, u_2, p ].
 *
 * \note  Only AMG_type (C or UA) and, for UA, AMG_cycle_type (V, W or A) are
 *        used from input.dat; the other parameters are as in stokes_biot. No
 *        direct solve of an indefinite matrix is needed, so HAZmath can be
 *        built without SuiteSparse.
 *
 */

/************* HAZMATH FUNCTIONS and INCLUDES ***************************/
#include "hazmath.h"
/***********************************************************************/

#define BR_AMG_RS 0
#define BR_AMG_UA 1

#define NBLK 4  // blocks: bubbles, u_1, u_2, p
// block sizes, 8 x 8 mesh: faces, vertices, vertices, triangles
static const INT blk_size[NBLK] = {208, 81, 81, 128};
#define STOKES_MU 1.0   // viscosity
#define GMRES_TOL 1e-10 // relative residual

typedef struct {
  INT nb;            // number of blocks
  block_dCSRmat* A;  // the system
  INT* off;          // block offsets in the global vector
  AMG_data** mgl;    // AMG hierarchies for the diagonal blocks (pressure: S)
  AMG_param amgparam;
  INT amg;           // BR_AMG_RS or BR_AMG_UA
  INT nvcyc;         // cycles per application
  REAL* t;           // work vector
} precond_br_data;

/*!
 * \fn static void br_amg_setup(AMG_data** mgl, dCSRmat* A, AMG_param* param, INT amg)
 *
 * \brief AMG hierarchy for one block.
 */
static void br_amg_setup(AMG_data** mgl, dCSRmat* A, AMG_param* param, INT amg)
{
  *mgl = amg_data_create(param->max_levels);
  if (amg == BR_AMG_RS) {
    rs_amg_build_hierarchy(*mgl, param, A);
  } else {
    (*mgl)[0].A = dcsr_create(A->row, A->col, A->nnz);
    dcsr_cp(A, &(*mgl)[0].A);
    (*mgl)[0].b = dvec_create(A->row);
    (*mgl)[0].x = dvec_create(A->row);
    // amg_setup_ua allocates the AMLI coefficients; keep one copy
    if (param->amli_coef) { free(param->amli_coef); param->amli_coef = NULL; }
    amg_setup_ua(*mgl, param);
  }
}

/*!
 * \fn static void br_amg_cycle(AMG_data* mgl, AMG_param* param, INT amg, REAL* r, REAL* z)
 *
 * \brief z = one AMG cycle applied to A z = r starting from z = 0.
 */
static void br_amg_cycle(AMG_data* mgl, AMG_param* param, INT amg, REAL* r, REAL* z)
{
  INT m = mgl[0].A.row;
  if (amg == BR_AMG_RS) {
    rs_amg_vcycle_precond(mgl, param, r, z);
    return;
  }
  array_cp(m, r, mgl[0].b.val);
  dvec_set(m, &mgl[0].x, 0.0);
  if (param->cycle_type == AMLI_CYCLE) amli(mgl, param, 0);
  else mgcycle(mgl, param);
  array_cp(m, mgl[0].x.val, z);
}

/*!
 * \fn static void br_amg_apply(AMG_data* mgl, AMG_param* param, INT amg, INT nvcyc, REAL* r, REAL* z)
 *
 * \brief z = nvcyc AMG cycles applied to A z = r starting from z = 0.
 */
static void br_amg_apply(AMG_data* mgl, AMG_param* param, INT amg, INT nvcyc, REAL* r, REAL* z)
{
  INT c, k, m = mgl[0].A.row;
  br_amg_cycle(mgl, param, amg, r, z);
  if (nvcyc > 1) {
    REAL* res = (REAL*)calloc(m, sizeof(REAL));
    REAL* dz = (REAL*)calloc(m, sizeof(REAL));
    for (c = 1; c < nvcyc; c++) {
      array_cp(m, r, res);
      dcsr_aAxpy(-1.0, &mgl[0].A, z, res);
      br_amg_cycle(mgl, param, amg, res, dz);
      for (k = 0; k < m; k++) z[k] += dz[k];
    }
    free(res);
    free(dz);
  }
}

/*!
 * \fn void precond_br_setup(precond_br_data* pd, block_dCSRmat* A, dvector* Mp, INT amg, INT cycle, INT nvcyc)
 *
 * \brief Builds the AMG hierarchies for the velocity blocks and for S.
 *        amg = BR_AMG_RS (V-cycle) or BR_AMG_UA with
 *        cycle = AMLI_CYCLE, W_CYCLE or V_CYCLE.
 */
void precond_br_setup(precond_br_data* pd, block_dCSRmat* A, dvector* Mp,
                      INT amg, INT cycle, INT nvcyc)
{
  INT i, nb = A->brow, np = Mp->row;
  pd->nb = nb;
  pd->A = A;
  pd->amg = amg;
  pd->nvcyc = nvcyc;

  param_amg_init(&pd->amgparam);
  if (amg == BR_AMG_RS) {
    pd->amgparam.cycle_type = V_CYCLE;
    pd->amgparam.strong_coupled = 0.25;
  } else {
    pd->amgparam.AMG_type = UA_AMG;
    pd->amgparam.cycle_type = cycle;
  }
  pd->amgparam.smoother = SMOOTHER_GS;
  pd->amgparam.presmooth_iter = 2;
  pd->amgparam.postsmooth_iter = 2;
  pd->amgparam.max_levels = 20;
  pd->amgparam.coarse_dof = 100;
  pd->amgparam.print_level = 0;

  // block sizes from the last block column (B_j^T and A_pp)
  pd->off = (INT*)calloc(nb + 1, sizeof(INT));
  for (i = 0; i < nb - 1; i++) pd->off[i + 1] = pd->off[i] + A->blocks[i * nb + i]->row;
  pd->off[nb] = pd->off[nb - 1] + np;
  pd->t = (REAL*)calloc(pd->off[nb], sizeof(REAL));

  pd->mgl = (AMG_data**)calloc(nb, sizeof(AMG_data*));
  for (i = 0; i < nb - 1; i++) br_amg_setup(&pd->mgl[i], A->blocks[i * nb + i], &pd->amgparam, amg);

  // S = M_p/mu - A_pp; Mp is the diagonal of the P0 mass matrix (element areas)
  dvector md = dvec_create(np);
  for (i = 0; i < np; i++) md.val[i] = Mp->val[i] / STOKES_MU;
  dCSRmat M = dcsr_create_diagonal_matrix(&md);
  dCSRmat S = dcsr_create(0, 0, 0);
  dCSRmat* App = A->blocks[nb * nb - 1];
  if (App != NULL && App->nnz > 0) dcsr_add(&M, 1.0, App, -1.0, &S);
  else { dcsr_alloc(M.row, M.col, M.nnz, &S); dcsr_cp(&M, &S); }
  br_amg_setup(&pd->mgl[nb - 1], &S, &pd->amgparam, amg);
  dcsr_free(&S);
  dcsr_free(&M);
  dvec_free(&md);
}

/*!
 * \fn void precond_br_lower(REAL* r, REAL* z, void* data)
 *
 * \brief z = P^{-1} r by forward block substitution.
 */
void precond_br_lower(REAL* r, REAL* z, void* data)
{
  precond_br_data* pd = (precond_br_data*)data;
  INT i, j, k, nb = pd->nb;
  INT* off = pd->off;
  REAL* t = pd->t;

  // velocity blocks: z_i = A_ii^{-1} (r_i - sum_{j<i} A_ij z_j)
  for (i = 0; i < nb - 1; i++) {
    array_cp(off[i + 1] - off[i], r + off[i], t);
    for (j = 0; j < i; j++)
      if (pd->A->blocks[i * nb + j] != NULL)
        dcsr_aAxpy(-1.0, pd->A->blocks[i * nb + j], z + off[j], t);
    br_amg_apply(pd->mgl[i], &pd->amgparam, pd->amg, pd->nvcyc, t, z + off[i]);
  }
  // pressure: z_p = S^{-1} (sum_j B_j z_j - r_p)
  INT np = off[nb] - off[nb - 1];
  for (k = 0; k < np; k++) t[k] = -r[off[nb - 1] + k];
  for (j = 0; j < nb - 1; j++)
    if (pd->A->blocks[(nb - 1) * nb + j] != NULL)
      dcsr_aAxpy(1.0, pd->A->blocks[(nb - 1) * nb + j], z + off[j], t);
  br_amg_apply(pd->mgl[nb - 1], &pd->amgparam, pd->amg, pd->nvcyc, t, z + off[nb - 1]);
}

/*!
 * \fn void precond_br_free(precond_br_data* pd)
 */
void precond_br_free(precond_br_data* pd)
{
  INT i;
  // the AMLI coefficients are shared by all blocks: freed once below
  AMG_param ptmp = pd->amgparam;
  ptmp.cycle_type = V_CYCLE;
  for (i = 0; i < pd->nb; i++) {
    if (pd->amg == BR_AMG_RS) {
      rs_amg_free(pd->mgl[i]);
    } else {
      amg_data_free(pd->mgl[i], &ptmp);
      free(pd->mgl[i]);
    }
  }
  if (pd->amgparam.amli_coef) free(pd->amgparam.amli_coef);
  free(pd->mgl);
  free(pd->off);
  free(pd->t);
}

/*!
 * \fn static void split_block(dCSRmat* A, INT i0, INT m, INT j0, INT n, dCSRmat* B)
 *
 * \brief B = A(i0:i0+m-1, j0:j0+n-1).
 */
static void split_block(dCSRmat* A, INT i0, INT m, INT j0, INT n, dCSRmat* B)
{
  INT k;
  INT* Is = (INT*)calloc(m, sizeof(INT));
  INT* Js = (INT*)calloc(n, sizeof(INT));
  for (k = 0; k < m; k++) Is[k] = i0 + k;
  for (k = 0; k < n; k++) Js[k] = j0 + k;
  dcsr_getblk(A, Is, Js, m, n, B);
  free(Is);
  free(Js);
}

/****** MAIN DRIVER **************************************************/
int main(int argc, char* argv[]) {
  INT i, j, k;

  printf("\n===========================================================================\n");
  printf("Beginning Program to solve a Stokes system in block CSR format.\n");
  printf("===========================================================================\n");

  /* set Parameters from Reading in Input File */
  input_param inparam;
  param_input_init(&inparam);
  param_input("./input.dat", &inparam);
  INT amg = (inparam.AMG_type == UA_AMG) ? BR_AMG_UA : BR_AMG_RS;
  INT cycle = (inparam.AMG_cycle_type == V_CYCLE || inparam.AMG_cycle_type == W_CYCLE)
                  ? inparam.AMG_cycle_type : AMLI_CYCLE;

  /* read the 2 by 2 block matrix, the right hand side and the pressure mass matrix */
  dCSRmat A2[4];
  dvector b, Mp;
  dcoo_read_dcsr("A11.dat", &A2[0]);
  dcoo_read_dcsr("A12.dat", &A2[1]);
  dcoo_read_dcsr("A21.dat", &A2[2]);
  dcoo_read_dcsr("A22.dat", &A2[3]);
  dvector_read("Arhs.dat", &b);
  dvector_read("Mp.dat", &Mp);
  INT nv = A2[0].row, np = A2[3].row;
  if (nv != blk_size[0] + blk_size[1] + blk_size[2] || np != blk_size[3] ||
      b.row != nv + np || Mp.row != np) {
    printf("### ERROR: the sizes of the matrices do not match blk_size\n");
    exit(1);
  }

  /* blocks [ bubbles, u_1, u_2, p ] */
  block_dCSRmat A;
  bdcsr_alloc(NBLK, NBLK, &A);
  INT ri, cj, r0 = 0, c0;
  for (i = 0; i < NBLK; i++) {
    c0 = 0;
    for (j = 0; j < NBLK; j++) {
      ri = (i == NBLK - 1);
      cj = (j == NBLK - 1);
      split_block(&A2[2 * ri + cj], ri ? 0 : r0, blk_size[i], cj ? 0 : c0, blk_size[j],
                  A.blocks[i * NBLK + j]);
      c0 += blk_size[j];
    }
    r0 += blk_size[i];
  }
  for (k = 0; k < 4; k++) dcsr_free(&A2[k]);

  printf("\n===========================================================================\n");
  printf("Solving the linear system: GMRES, block lower triangular preconditioner, %s-AMG\n",
         amg == BR_AMG_RS ? "RS" : "UA");
  printf("===========================================================================\n");

  /* Dirichlet conditions on the whole boundary: the constant pressures are in
     the kernel; remove the mean of the pressure rhs so that the system is consistent */
  REAL s = 0.0;
  for (k = 0; k < np; k++) s += b.val[nv + k];
  for (k = 0; k < np; k++) b.val[nv + k] -= s / np;

  precond_br_data pd;
  precond_br_setup(&pd, &A, &Mp, amg, cycle, 1);
  precond pc;
  pc.data = &pd;
  pc.fct = precond_br_lower;

  dvector x = dvec_create(b.row);
  dvec_set(x.row, &x, 0.0);
  INT its = bdcsr_pvgmres(&A, &b, &x, &pc, GMRES_TOL, 500, 150, STOP_REL_RES, 1);

  /* shift the pressure to int p = 0 */
  REAL pint = 0.0, vol = 0.0;
  for (k = 0; k < np; k++) {
    pint += Mp.val[k] * x.val[nv + k];
    vol += Mp.val[k];
  }
  for (k = 0; k < np; k++) x.val[nv + k] -= pint / vol;

  /* true residual */
  dvector r = dvec_create(b.row);
  dvec_cp(&b, &r);
  bdcsr_aAxpy(-1.0, &A, x.val, r.val);
  REAL relres = dvec_norm2(&r) / dvec_norm2(&b);
  INT ok = (its >= 0 && relres < 10.0 * GMRES_TOL);
  printf("\n%s: %lld iterations, |b-Ax|/|b| = %.4e\n", ok ? "Converged" : "### ERROR: not converged",
         (long long)its, relres);

  // Clean up memory
  precond_br_free(&pd);
  bdcsr_free(&A);
  dvec_free(&b);
  dvec_free(&x);
  dvec_free(&r);
  dvec_free(&Mp);

  return ok ? 0 : 1;
} /* End of Program */
/*******************************************************************/
