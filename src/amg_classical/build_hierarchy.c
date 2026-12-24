/*
 * build_hierarchy.c - Build multilevel AMG hierarchy
 *
 * Authors: HAZmath (https://hazmath.net)
 * Created with the help of Claude (Anthropic)
 *
 * Classical Ruge-Stuben coarsening using rs_strength, rs_coarsening,
 * rs_standard_interpolation from rs_classical.c.
 *
 * Uses AMG_data from HAZmath; RS-specific data stored in wdata.
 */
#include "hazmath.h"

/* Compute l1 row norms: d_i = sum_j |a_ij| */
static void compute_l1_diag(const dCSRmat* A, REAL** out) {
  INT n = A->row;
  REAL* d = (REAL*)malloc(n * sizeof(REAL));
  for (INT i = 0; i < n; i++) {
    REAL s = 0.0;
    for (INT k = A->IA[i]; k < A->IA[i + 1]; k++)
      s += fabs(A->val[k]);
    d[i] = s;
  }
  *out = d;
}

/* Allocate and zero-init RS auxiliary data for a level */
static rs_level_aux* rs_aux_create(void) {
  rs_level_aux* aux = (rs_level_aux*)calloc(1, sizeof(rs_level_aux));
  return aux;
}

/* ======================================================================
 *  VMB+RS hierarchy: VMB coarsening on finest level, RS on all others.
 *  Both use RS standard interpolation.
 * ====================================================================== */
void vmb_amg_build_hierarchy(AMG_data* mgl, AMG_param* param, const dCSRmat* A) {
  REAL threshold = param->strong_coupled;
  INT min_size   = param->coarse_dof;
  INT max_levels = param->max_levels;

  dcsr_alloc(A->row, A->col, A->nnz, &mgl[0].A);
  dcsr_cp((dCSRmat*)A, &mgl[0].A);

  rs_level_aux* aux0 = rs_aux_create();
  compute_l1_diag(&mgl[0].A, &aux0->l1_diag);
  mgl[0].wdata = aux0;

  INT nlev = 1;
  const dCSRmat* Ac = &mgl[0].A;

  while (Ac->row >= min_size && nlev < max_levels) {
    INT n_fine = Ac->row;
    rs_level_aux* cur_aux = RS_AUX(mgl, nlev - 1);

    rs_strength(Ac, threshold, &cur_aux->A_filtered);

    INT* cf = (INT*)calloc(n_fine, sizeof(INT));
    INT n_coarse = 0;

    /* VMB on finest level, RS on all coarser levels */
    if (nlev == 1) {
      vmb_coarsening(&cur_aux->A_filtered, cf, &n_coarse);
    } else {
      rs_coarsening(&cur_aux->A_filtered, cf, &n_coarse);
    }

    if (n_coarse == 0 || n_coarse >= n_fine) {
      free(cf);
      break;
    }

    cur_aux->mis = (INT*)calloc(n_fine, sizeof(INT));
    cur_aux->isolated = (INT*)calloc(n_fine, sizeof(INT));
    for (INT i = 0; i < n_fine; i++)
      cur_aux->mis[i] = (cf[i] == 1) ? 1 : 0;

    cur_aux->cf_order = (INT*)malloc(n_fine * sizeof(INT));
    INT idx = 0;
    for (INT i = 0; i < n_fine; i++)
      if (cf[i] == 1) cur_aux->cf_order[idx++] = i;
    for (INT i = 0; i < n_fine; i++)
      if (cf[i] != 1) cur_aux->cf_order[idx++] = i;

    rs_standard_interpolation(&mgl[nlev - 1].A, &cur_aux->A_filtered, cf, &mgl[nlev - 1].P);

    free(cf);

    dCSRmat Pt;
    dcsr_alloc(mgl[nlev - 1].P.col, mgl[nlev - 1].P.row, mgl[nlev - 1].P.nnz, &Pt);
    dcsr_transz(&mgl[nlev - 1].P, NULL, &Pt);
    dCSRmat Ac_new;
    dcsr_rap(&Pt, &mgl[nlev - 1].A, &mgl[nlev - 1].P, &Ac_new);
    dcsr_free(&Pt);

    {
      dCSRmat Ac_t;
      dcsr_alloc(Ac_new.col, Ac_new.row, Ac_new.nnz, &Ac_t);
      dcsr_transz(&Ac_new, NULL, &Ac_t);
      dCSRmat Ac_sum;
      dcsr_add(&Ac_new, 0.5, &Ac_t, 0.5, &Ac_sum);
      dcsr_free(&Ac_new);
      dcsr_free(&Ac_t);
      Ac_new = Ac_sum;
    }

    mgl[nlev].A = Ac_new;
    rs_level_aux* next_aux = rs_aux_create();
    compute_l1_diag(&mgl[nlev].A, &next_aux->l1_diag);
    mgl[nlev].wdata = next_aux;

    nlev++;
    Ac = &mgl[nlev - 1].A;
  }

  mgl[0].num_levels = nlev;

  rs_level_aux* coarsest_aux = RS_AUX(mgl, nlev - 1);
  memset(&coarsest_aux->L_ichol, 0, sizeof(dCSRmat));
  ichol_compute(&mgl[nlev - 1].A, &coarsest_aux->L_ichol);
}

/* ======================================================================
 *  Blocks for a problem with two coupled groups of unknowns, [0,n0) and
 *  [n0,n), as the tissue and the network in a 3D-1D problem.
 * ====================================================================== */

/* On levels 0,...,COUPLED_FULL_LEVELS-1 there is a block for every unknown in
 * [n0,n); on the others only for the ones which are in no earlier block. */
#define COUPLED_FULL_LEVELS 2

/* The block of i >= n0: i, all j < n0 with a_ij != 0, and all m >= n0 with
 * a_jm != 0 for one of these j. mark has length n, with no entry equal to i.
 * Returns the size; list has room for n unknowns. */
static INT coupled_block(const dCSRmat* A, INT n0, INT i, INT* mark, INT* list) {
  INT size = 0;
  list[size++] = i;
  mark[i] = i;
  for (INT k = A->IA[i]; k < A->IA[i + 1]; k++) {
    INT j = A->JA[k];
    if (j >= n0 || A->val[k] == 0.0) continue;
    if (mark[j] != i) {
      mark[j] = i;
      list[size++] = j;
    }
    for (INT l = A->IA[j]; l < A->IA[j + 1]; l++) {
      INT m = A->JA[l];
      if (m >= n0 && A->val[l] != 0.0 && mark[m] != i) {
        mark[m] = i;
        list[size++] = m;
      }
    }
  }
  return size;
}

/* The size of the largest of the blocks of all i in [n0,n) */
static INT coupled_largest_block(const dCSRmat* A, INT n0) {
  INT n = A->row, largest = 0;
  INT* mark = (INT*)malloc(n * sizeof(INT));
  INT* list = (INT*)malloc(n * sizeof(INT));
  for (INT i = 0; i < n; i++) mark[i] = -1;
  for (INT i = n0; i < n; i++) {
    INT size = coupled_block(A, n0, i, mark, list);
    largest = MAX(largest, size); /* MAX evaluates its arguments twice */
  }
  free(mark);
  free(list);
  return largest;
}

/* The blocks in CSR form, block b is jblk[iblk[b]],...,jblk[iblk[b+1]-1]. If
 * all is 0, the block of i is used only if i is in no earlier block. */
static INT coupled_blocks(const dCSRmat* A, INT n0, INT all, INT** iblk, INT** jblk) {
  INT n = A->row, nblk = 0, nnz = 0;
  size_t room = (size_t)A->nnz + n;
  INT* ib = (INT*)malloc((n - n0 + 1) * sizeof(INT));
  INT* jb = (INT*)malloc(room * sizeof(INT));
  INT* mark = (INT*)malloc(n * sizeof(INT));
  INT* list = (INT*)malloc(n * sizeof(INT));
  char* covered = (char*)calloc(n, sizeof(char));
  for (INT i = 0; i < n; i++) mark[i] = -1;
  ib[0] = 0;
  for (INT i = n0; i < n; i++) {
    if (!all && covered[i]) continue;
    INT size = coupled_block(A, n0, i, mark, list);
    if ((size_t)nnz + size > room) {
      room = 2 * room + size;
      jb = (INT*)realloc(jb, room * sizeof(INT));
    }
    for (INT k = 0; k < size; k++) {
      jb[nnz++] = list[k];
      covered[list[k]] = 1;
    }
    ib[++nblk] = nnz;
  }
  free(mark);
  free(list);
  free(covered);
  *iblk = ib;
  *jblk = jb;
  return nblk;
}

/* The entries of A inside the two diagonal blocks, [0,n0)^2 and [n0,n)^2 */
static void coupled_diagonal(const dCSRmat* A, INT n0, dCSRmat* D) {
  INT nnz = 0;
  dcsr_alloc(A->row, A->col, A->nnz, D);
  D->IA[0] = 0;
  for (INT i = 0; i < A->row; i++) {
    for (INT k = A->IA[i]; k < A->IA[i + 1]; k++)
      if ((i < n0) == (A->JA[k] < n0)) {
        D->JA[nnz] = A->JA[k];
        D->val[nnz++] = A->val[k];
      }
    D->IA[i + 1] = nnz;
  }
  D->nnz = nnz;
}

/* ======================================================================
 *  Schwarz smoother on level lev (used when lev < param->Schwarz_levels).
 *  Blocks: rows of Pt = P^T, i.e. the nonzeros in each column of P, if
 *  param->Schwarz_blocks == 1; otherwise level sets around seeds as in
 *  Schwarz_setup(). If n0 > 0, the blocks are the ones in coupled_blocks().
 * ====================================================================== */
static void rs_schwarz_setup(AMG_data* mgl, AMG_param* param, INT lev,
                             const dCSRmat* Pt, INT n0) {
  Schwarz_param swzparam;
  memset(&swzparam, 0, sizeof(Schwarz_param));
  swzparam.print_level       = param->print_level;
  swzparam.Schwarz_type      = param->Schwarz_type;
  swzparam.Schwarz_maxlvl    = param->Schwarz_maxlvl;
  swzparam.Schwarz_mmsize    = param->Schwarz_mmsize;
  swzparam.Schwarz_blksolver = param->Schwarz_blksolver;
  mgl[lev].Schwarz.A = dcsr_sympat(&mgl[lev].A);
  if (n0 > 0) {
    INT *iblk = NULL, *jblk = NULL;
    INT nblk = coupled_blocks(&mgl[lev].A, n0, lev < COUPLED_FULL_LEVELS, &iblk, &jblk);
    /* the block matrices need more memory than their factors */
    swzparam.Schwarz_free_blocks = 1;
    if (param->print_level > PRINT_NONE)
      printf("Schwarz, level %lld: %lld + %lld unknowns, %lld blocks around the second group\n",
             (long long)lev, (long long)n0, (long long)(mgl[lev].A.row - n0), (long long)nblk);
    Schwarz_setup_with_blocks(&mgl[lev].Schwarz, &swzparam, nblk, iblk, jblk);
    free(iblk);
    free(jblk);
  } else if (param->Schwarz_blocks == 1)
    Schwarz_setup_with_blocks(&mgl[lev].Schwarz, &swzparam, Pt->row, Pt->IA, Pt->JA);
  else
    Schwarz_setup(&mgl[lev].Schwarz, &swzparam, NULL);
  mgl[lev].Schwarz.swzparam = NULL; /* swzparam is local to this function */
}

/* ======================================================================
 *  Classical Ruge-Stuben hierarchy. If n0 > 0, the unknowns [0,n0) and
 *  [n0,n) are coarsened separately, see rs_metric_amg_build_hierarchy().
 * ====================================================================== */
static void rs_hierarchy(AMG_data* mgl, AMG_param* param, const dCSRmat* A, INT n0) {
  REAL threshold = param->strong_coupled;
  INT min_size   = param->coarse_dof;
  INT max_levels = param->max_levels;

  /* Copy A to level 0 */
  dcsr_alloc(A->row, A->col, A->nnz, &mgl[0].A);
  dcsr_cp((dCSRmat*)A, &mgl[0].A);

  rs_level_aux* aux0 = rs_aux_create();
  compute_l1_diag(&mgl[0].A, &aux0->l1_diag);
  mgl[0].wdata = aux0;

  INT nlev = 1;
  const dCSRmat* Ac = &mgl[0].A;

  while (Ac->row >= min_size && nlev < max_levels) {
    INT n_fine = Ac->row;
    rs_level_aux* cur_aux = RS_AUX(mgl, nlev - 1);

    /* Two groups: this is the coarsest level if a block is of the order of
     * the whole matrix */
    if (n0 > 0 && nlev > 1 && 2 * (REAL)coupled_largest_block(Ac, n0) > (REAL)n_fine)
      break;

    /* Step 1: Strength of connection */
    if (n0 > 0) {
      dCSRmat D;
      coupled_diagonal(Ac, n0, &D);
      rs_strength(&D, threshold, &cur_aux->A_filtered);
      dcsr_free(&D);
    } else
      rs_strength(Ac, threshold, &cur_aux->A_filtered);

    /* Step 2: Classical RS coarsening */
    INT* cf = (INT*)calloc(n_fine, sizeof(INT));
    INT n_coarse = 0;
    rs_coarsening(&cur_aux->A_filtered, cf, &n_coarse);

    if (n_coarse == 0 || n_coarse >= n_fine) {
      free(cf);
      break;
    }

    /* Populate mis[] and isolated[] */
    cur_aux->mis = (INT*)calloc(n_fine, sizeof(INT));
    cur_aux->isolated = (INT*)calloc(n_fine, sizeof(INT));
    for (INT i = 0; i < n_fine; i++)
      cur_aux->mis[i] = (cf[i] == 1) ? 1 : 0;

    /* Build CF ordering: C-points first, then F-points */
    cur_aux->cf_order = (INT*)malloc(n_fine * sizeof(INT));
    INT idx = 0;
    for (INT i = 0; i < n_fine; i++)
      if (cf[i] == 1) cur_aux->cf_order[idx++] = i;
    for (INT i = 0; i < n_fine; i++)
      if (cf[i] != 1) cur_aux->cf_order[idx++] = i;

    /* Step 3: Standard interpolation */
    rs_standard_interpolation(&mgl[nlev - 1].A, &cur_aux->A_filtered, cf, &mgl[nlev - 1].P);

    /* the coarse unknowns are in the order of the fine ones */
    INT n0_coarse = 0;
    for (INT i = 0; i < n0; i++)
      if (cf[i] == 1) n0_coarse++;
    free(cf);

    /* Step 4: Galerkin coarse-grid operator Ac = P^T A P */
    dCSRmat Pt;
    dcsr_alloc(mgl[nlev - 1].P.col, mgl[nlev - 1].P.row, mgl[nlev - 1].P.nnz, &Pt);
    dcsr_transz(&mgl[nlev - 1].P, NULL, &Pt);

    dCSRmat Ac_new;
    dcsr_rap(&Pt, &mgl[nlev - 1].A, &mgl[nlev - 1].P, &Ac_new);

    /* Schwarz smoother on this level, if requested */
    if (nlev - 1 < param->Schwarz_levels)
      rs_schwarz_setup(mgl, param, nlev - 1, &Pt, n0);
    dcsr_free(&Pt);
    n0 = n0_coarse;

    /* Symmetrize: Ac = (Ac + Ac') / 2 */
    {
      dCSRmat Ac_t;
      dcsr_alloc(Ac_new.col, Ac_new.row, Ac_new.nnz, &Ac_t);
      dcsr_transz(&Ac_new, NULL, &Ac_t);

      dCSRmat Ac_sum;
      dcsr_add(&Ac_new, 0.5, &Ac_t, 0.5, &Ac_sum);

      dcsr_free(&Ac_new);
      dcsr_free(&Ac_t);
      Ac_new = Ac_sum;
    }

    /* Store coarse level */
    mgl[nlev].A = Ac_new;
    rs_level_aux* next_aux = rs_aux_create();
    compute_l1_diag(&mgl[nlev].A, &next_aux->l1_diag);
    mgl[nlev].wdata = next_aux;

    nlev++;
    Ac = &mgl[nlev - 1].A;
  }

  mgl[0].num_levels = nlev;
  /* levels with a Schwarz smoother (all levels that have a P) */
  mgl[0].Schwarz_levels = (param->Schwarz_levels > 0) ? MIN(param->Schwarz_levels, nlev - 1) : 0;

  rs_level_aux* coarsest_aux = RS_AUX(mgl, nlev - 1);
  memset(&coarsest_aux->L_ichol, 0, sizeof(dCSRmat));
  if (param->coarse_solver != SOLVER_CG) {
    /* direct: factorize once, solve many */
    coarsest_aux->Numeric = factorize_HAZ(&mgl[nlev - 1].A, param->is_sym, 0);
    /* Store transpose for solve_HAZ */
    dcsr_trans(&mgl[nlev - 1].A, &coarsest_aux->At_coarse);
  }
}

void rs_amg_build_hierarchy(AMG_data* mgl, AMG_param* param, const dCSRmat* A) {
  rs_hierarchy(mgl, param, A, 0);
}

/* ======================================================================
 *  Classical AMG for the metric AMG preconditioner: the unknowns [0,n0) and
 *  [n0,n) of A are coupled, as the tissue and the network in a 3D-1D problem.
 *  The coarsening is separate for the two groups, and the coarse matrices are
 *  P^T A P for the whole A. The Schwarz smoother has the blocks of
 *  coupled_block() around the unknowns in [n0,n), see
 *
 *    A. Budisa, X. Hu, M. Kuchta, K.-A. Mardal, L. T. Zikatanov, Algebraic
 *    multigrid methods for metric-perturbed coupled problems, SIAM J. Sci.
 *    Comput. 46 (2024), A1461-A1486, doi:10.1137/23M1572076
 *
 *  From level COUPLED_FULL_LEVELS on, the block of i is used only if i is in
 *  no earlier block. The coarsening stops when the largest block has more than
 *  half of the unknowns. Free it with rs_amg_free(); the values cannot be
 *  changed with rs_amg_rebuild_values().
 * ====================================================================== */
void rs_metric_amg_build_hierarchy(AMG_data* mgl, AMG_param* param, const dCSRmat* A, INT n0) {
  rs_hierarchy(mgl, param, A, n0);
}

/* ======================================================================
 *  Rebuild hierarchy values for a spectrally equivalent matrix
 * ====================================================================== */
void rs_amg_rebuild_values(AMG_data* mgl, AMG_param* param, const dCSRmat* A_new) {
  INT nlev = mgl[0].num_levels;

  /* Replace level 0 matrix */
  dcsr_free(&mgl[0].A);
  dcsr_alloc(A_new->row, A_new->col, A_new->nnz, &mgl[0].A);
  dcsr_cp((dCSRmat*)A_new, &mgl[0].A);
  rs_level_aux* aux0 = RS_AUX(mgl, 0);
  if (aux0->l1_diag) { free(aux0->l1_diag); aux0->l1_diag = NULL; }
  compute_l1_diag(&mgl[0].A, &aux0->l1_diag);

  for (INT k = 0; k < nlev - 1; k++) {
    rs_level_aux* cur_aux = RS_AUX(mgl, k);
    INT n = mgl[k].A.row;

    /* Reconstruct cf array from mis */
    INT* cf = (INT*)malloc(n * sizeof(INT));
    for (INT i = 0; i < n; i++)
      cf[i] = cur_aux->mis[i] ? 1 : -1;

    /* Recompute P values (sparsity pattern is preserved) */
    rs_standard_interpolation_values(&mgl[k].A, &cur_aux->A_filtered, cf, &mgl[k].P);

    free(cf);

    /* Recompute coarse-grid operator: Ac = P^T A P */
    dCSRmat Pt;
    dcsr_alloc(mgl[k].P.col, mgl[k].P.row, mgl[k].P.nnz, &Pt);
    dcsr_transz(&mgl[k].P, NULL, &Pt);

    dCSRmat Ac_new;
    dcsr_rap(&Pt, &mgl[k].A, &mgl[k].P, &Ac_new);

    /* Schwarz smoother: the block matrices depend on the values of A */
    if (k < mgl[0].Schwarz_levels) {
      schwarz_data_free(&mgl[k].Schwarz);
      memset(&mgl[k].Schwarz, 0, sizeof(Schwarz_data));
      rs_schwarz_setup(mgl, param, k, &Pt, 0);
    }
    dcsr_free(&Pt);

    /* Symmetrize: Ac = (Ac + Ac') / 2 */
    {
      dCSRmat Ac_t;
      dcsr_alloc(Ac_new.col, Ac_new.row, Ac_new.nnz, &Ac_t);
      dcsr_transz(&Ac_new, NULL, &Ac_t);

      dCSRmat Ac_sum;
      dcsr_add(&Ac_new, 0.5, &Ac_t, 0.5, &Ac_sum);

      dcsr_free(&Ac_new);
      dcsr_free(&Ac_t);
      Ac_new = Ac_sum;
    }

    /* Replace coarse level matrix */
    dcsr_free(&mgl[k + 1].A);
    mgl[k + 1].A = Ac_new;
    rs_level_aux* next_aux = RS_AUX(mgl, k + 1);
    if (next_aux->l1_diag) { free(next_aux->l1_diag); next_aux->l1_diag = NULL; }
    compute_l1_diag(&mgl[k + 1].A, &next_aux->l1_diag);
  }

  /* Recompute coarsest-level solver */
  mgl[0].diag_max = 0.0; /* recomputed by amg_coarse_itsolver */
  rs_level_aux* coarsest_aux = RS_AUX(mgl, nlev - 1);
  if (coarsest_aux->Numeric) {
    hazmath_free_numeric(&coarsest_aux->Numeric);
    dcsr_free(&coarsest_aux->At_coarse);
  }
  if (param->coarse_solver != SOLVER_CG) {
    coarsest_aux->Numeric = factorize_HAZ(&mgl[nlev - 1].A, param->is_sym, 0);
    dcsr_trans(&mgl[nlev - 1].A, &coarsest_aux->At_coarse);
  }
}

/* ====================================================================== */
void rs_amg_free(AMG_data* mgl) {
  INT nlev = mgl[0].num_levels;
  INT nswz = mgl[0].Schwarz_levels;
  for (INT k = 0; k < nlev; k++) {
    if (k < nswz) schwarz_data_free(&mgl[k].Schwarz);
    dcsr_free(&mgl[k].A);
    if (k < nlev - 1)
      dcsr_free(&mgl[k].P);

    rs_level_aux* aux = RS_AUX(mgl, k);
    if (aux) {
      if (k < nlev - 1)
        dcsr_free(&aux->A_filtered);
      if (aux->mis) free(aux->mis);
      if (aux->isolated) free(aux->isolated);
      if (aux->cf_order) free(aux->cf_order);
      if (aux->l1_diag) free(aux->l1_diag);
      if (k == nlev - 1) {
        dcsr_free(&aux->L_ichol);
        if (aux->Numeric) hazmath_free_numeric(&aux->Numeric);
        dcsr_free(&aux->At_coarse);
      }
      free(aux);
      mgl[k].wdata = NULL;
    }
  }
  mgl[0].num_levels = 0;
  free(mgl);
}
