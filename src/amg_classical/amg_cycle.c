/*
 * amg_cycle.c - AMG backslash/fwdslash cycles and V-cycle preconditioner
 *
 * Authors: HAZmath (https://hazmath.net)
 * Created with the help of Claude (Anthropic)
 *
 * Smoothers: L1-Jacobi (default), Gauss-Seidel, CF-ordered GS, damped Jacobi.
 * Uses HAZmath smoother functions where possible.
 * Coarsest level: CG with symmetric Gauss-Seidel (amg_coarse_itsolver) if
 * param->coarse_solver is SOLVER_CG, otherwise direct.
 */
#include "hazmath.h"

/* Coarsest-level solve: iterative, or direct (pre-factorized if possible) */
static void coarse_solve(AMG_data* mgl, dCSRmat* A, const REAL* b, REAL* x,
                         rs_level_aux* aux, AMG_param* param, INT n) {
  dvector bv = {n, (REAL*)b};
  dvector uv = {n, x};
  if (param->coarse_solver == SOLVER_CG) {
    amg_coarse_itsolver(mgl, A, &bv, &uv, param->tol * 1e-2, param->print_level);
  } else if (aux->Numeric) {
    hazmath_solve(&aux->At_coarse, &bv, &uv, aux->Numeric, 0);
  } else {
    // directsolve_HAZ returns its error code; this void cycle cannot pass
    // it on, so it stops, as directsolve_HAZ itself used to
    INT status = directsolve_HAZ(A, &bv, &uv, 0);
    if (status < 0) exit(status);
  }
}

/* ======================================================================
 *  L1-Jacobi smoother (Baker, Falgout, Kolev, Yang 2011)
 *
 *    x = x + D_l1^{-1} (b - Ax)
 *    (D_l1)_ii = sum_j |a_ij|  (l1 row norm)
 * ====================================================================== */
static void l1_smooth(dCSRmat* A, const REAL* l1_diag, INT n,
                      const REAL* b, REAL* x, INT nu) {
  REAL* r = (REAL*)malloc(n * sizeof(REAL));
  for (INT sweep = 0; sweep < nu; sweep++) {
    /* r = b - A*x */
    array_cp(n, (REAL*)b, r); dcsr_aAxpy(-1.0, A, x, r);
    /* x = x + D_l1^{-1} * r */
    for (INT i = 0; i < n; i++)
      x[i] += r[i] / l1_diag[i];
  }
  free(r);
}

/* ======================================================================
 *  CF-ordered Gauss-Seidel
 * ====================================================================== */
static void cf_fwd_gs(dCSRmat* A, const INT* cf_order, INT n,
                      const REAL* b, REAL* x, INT nu) {
  for (INT sweep = 0; sweep < nu; sweep++) {
    for (INT ii = 0; ii < n; ii++) {
      INT i = cf_order[ii];
      REAL rhs = b[i], diag = 1.0;
      for (INT k = A->IA[i]; k < A->IA[i + 1]; k++) {
        if (A->JA[k] == i) diag = A->val[k];
        else               rhs -= A->val[k] * x[A->JA[k]];
      }
      x[i] = rhs / diag;
    }
  }
}

static void cf_bwd_gs(dCSRmat* A, const INT* cf_order, INT n,
                      const REAL* b, REAL* x, INT nu) {
  for (INT sweep = 0; sweep < nu; sweep++) {
    for (INT ii = n - 1; ii >= 0; ii--) {
      INT i = cf_order[ii];
      REAL rhs = b[i], diag = 1.0;
      for (INT k = A->IA[i]; k < A->IA[i + 1]; k++) {
        if (A->JA[k] == i) diag = A->val[k];
        else               rhs -= A->val[k] * x[A->JA[k]];
      }
      x[i] = rhs / diag;
    }
  }
}

/* ======================================================================
 *  Smoother dispatch: forward (pre-smooth) and backward (post-smooth)
 *
 *  Uses hazmath smoothers for GS and Jacobi, custom for L1 and CF-GS.
 * ====================================================================== */
/* ======================================================================
 *  Schwarz smoother on levels lev < mgl[0].Schwarz_levels.  The backward
 *  (post-smoothing) sweep runs the blocks in the reverse order of the
 *  forward sweep, as in mgcycle(), so the V-cycle stays symmetric.
 * ====================================================================== */
static void schwarz_smooth(AMG_data* mgl, INT lev, const REAL* b, REAL* x,
                           INT nu, INT backward) {
  INT n = mgl[lev].A.row;
  dvector u_vec = {n, x};
  dvector b_vec = {n, (REAL*)b};
  SHORT stype = mgl[lev].Schwarz.Schwarz_type;
  if (backward) {
    switch (stype) {
      case SCHWARZ_FORWARD:        mgl[lev].Schwarz.Schwarz_type = SCHWARZ_BACKWARD; break;
      case SCHWARZ_FORWARD_LOCAL:  mgl[lev].Schwarz.Schwarz_type = SCHWARZ_BACKWARD_LOCAL; break;
      case SCHWARZ_BACKWARD:       mgl[lev].Schwarz.Schwarz_type = SCHWARZ_FORWARD; break;
      case SCHWARZ_BACKWARD_LOCAL: mgl[lev].Schwarz.Schwarz_type = SCHWARZ_FORWARD_LOCAL; break;
      default: break; /* symmetric stays the same */
    }
  }
  smoother_dcsr_Schwarz(&mgl[lev].Schwarz, &u_vec, &b_vec, nu);
  mgl[lev].Schwarz.Schwarz_type = stype;
}

static void smooth_fwd(AMG_data* mgl, AMG_param* param, INT lev,
                       const REAL* b, REAL* x, INT nu) {
  rs_level_aux* aux = RS_AUX(mgl, lev);
  INT n = mgl[lev].A.row;
  if (lev < mgl[0].Schwarz_levels) {
    schwarz_smooth(mgl, lev, b, x, nu, 0);
    return;
  }

  switch (param->smoother) {
    case SMOOTHER_GS: {
      dvector u_vec = {n, x};
      dvector b_vec = {n, (REAL*)b};
      smoother_dcsr_gs(&u_vec, 0, n-1, 1, &mgl[lev].A, &b_vec, nu);
      break;
    }
    case SMOOTHER_GS_CF:
      cf_fwd_gs(&mgl[lev].A, aux->cf_order, n, b, x, nu);
      break;
    case SMOOTHER_JACOBI: {
      dvector u_vec = {n, x};
      dvector b_vec = {n, (REAL*)b};
      smoother_dcsr_jacobi(&u_vec, 0, n-1, 1, &mgl[lev].A, &b_vec, nu);
      break;
    }
    case SMOOTHER_L1DIAG:
    default:
      l1_smooth(&mgl[lev].A, aux->l1_diag, n, b, x, nu);
      break;
  }
}

static void smooth_bwd(AMG_data* mgl, AMG_param* param, INT lev,
                       const REAL* b, REAL* x, INT nu) {
  rs_level_aux* aux = RS_AUX(mgl, lev);
  INT n = mgl[lev].A.row;
  if (lev < mgl[0].Schwarz_levels) {
    schwarz_smooth(mgl, lev, b, x, nu, 1);
    return;
  }

  switch (param->smoother) {
    case SMOOTHER_GS: {
      dvector u_vec = {n, x};
      dvector b_vec = {n, (REAL*)b};
      smoother_dcsr_gs(&u_vec, n-1, 0, -1, &mgl[lev].A, &b_vec, nu);
      break;
    }
    case SMOOTHER_GS_CF:
      cf_bwd_gs(&mgl[lev].A, aux->cf_order, n, b, x, nu);
      break;
    case SMOOTHER_JACOBI: {
      dvector u_vec = {n, x};
      dvector b_vec = {n, (REAL*)b};
      smoother_dcsr_jacobi(&u_vec, n-1, 0, -1, &mgl[lev].A, &b_vec, nu);
      break;
    }
    case SMOOTHER_L1DIAG:
    default:
      l1_smooth(&mgl[lev].A, aux->l1_diag, n, b, x, nu);
      break;
  }
}

/* ======================================================================
 *  Backslash recursive: pre-smooth + coarse correct
 * ====================================================================== */
static void backslash_rec(AMG_data* mgl, AMG_param* param, INT lev,
                          const REAL* b, REAL* x, INT nu) {
  INT nlev = mgl[0].num_levels;
  INT n = mgl[lev].A.row;

  if (lev == nlev - 1) {
    coarse_solve(mgl, &mgl[lev].A, b, x, RS_AUX(mgl, lev), param, n);
    return;
  }

  /* Pre-smoothing */
  smooth_fwd(mgl, param, lev, b, x, nu);

  /* Residual: r = b - A*x */
  REAL* r = (REAL*)calloc(n, sizeof(REAL));
  array_cp(n, (REAL*)b, r); dcsr_aAxpy(-1.0, &mgl[lev].A, x, r);

  /* Restrict: rc = P^T * r */
  INT nc = mgl[lev].P.col;
  REAL* rc = (REAL*)calloc(nc, sizeof(REAL));
  dcsr_mxv_trans(&mgl[lev].P, r, rc);

  /* Solve on coarse grid (repeat for W-cycle) */
  INT ncycles = (param->cycle_type >= 2) ? param->cycle_type : 1;
  REAL* ec = (REAL*)calloc(nc, sizeof(REAL));
  for (INT ic = 0; ic < ncycles; ic++) {
    if (ic > 0) {
      /* re-compute residual and restrict for subsequent cycles */
      array_cp(n, (REAL*)b, r); dcsr_aAxpy(-1.0, &mgl[lev].A, x, r);
      array_set(nc, rc, 0.0);
      dcsr_mxv_trans(&mgl[lev].P, r, rc);
      array_set(nc, ec, 0.0);
    }
    backslash_rec(mgl, param, lev + 1, rc, ec, nu);
    dcsr_aAxpy(1.0, &mgl[lev].P, ec, x);
  }

  free(r); free(rc); free(ec);
}

void rs_amg_backslash(AMG_data* mgl, AMG_param* param, INT lev,
                      const REAL* b, REAL* x, INT nu) {
  backslash_rec(mgl, param, lev, b, x, nu);
}

/* ======================================================================
 *  Fwdslash recursive: coarse correct + post-smooth
 * ====================================================================== */
static void fwdslash_rec(AMG_data* mgl, AMG_param* param, INT lev,
                         const REAL* b, REAL* x, INT nu) {
  INT nlev = mgl[0].num_levels;
  INT n = mgl[lev].A.row;

  if (lev == nlev - 1) {
    coarse_solve(mgl, &mgl[lev].A, b, x, RS_AUX(mgl, lev), param, n);
    return;
  }

  /* Residual: r = b - A*x */
  REAL* r = (REAL*)calloc(n, sizeof(REAL));
  array_cp(n, (REAL*)b, r); dcsr_aAxpy(-1.0, &mgl[lev].A, x, r);

  /* Restrict: rc = P^T * r */
  INT nc = mgl[lev].P.col;
  REAL* rc = (REAL*)calloc(nc, sizeof(REAL));
  dcsr_mxv_trans(&mgl[lev].P, r, rc);

  /* Solve on coarse grid (repeat for W-cycle) */
  INT ncycles = (param->cycle_type >= 2) ? param->cycle_type : 1;
  REAL* ec = (REAL*)calloc(nc, sizeof(REAL));
  for (INT ic = 0; ic < ncycles; ic++) {
    if (ic > 0) {
      array_cp(n, (REAL*)b, r); dcsr_aAxpy(-1.0, &mgl[lev].A, x, r);
      array_set(nc, rc, 0.0);
      dcsr_mxv_trans(&mgl[lev].P, r, rc);
      array_set(nc, ec, 0.0);
    }
    fwdslash_rec(mgl, param, lev + 1, rc, ec, nu);
    dcsr_aAxpy(1.0, &mgl[lev].P, ec, x);
  }

  /* Post-smoothing */
  smooth_bwd(mgl, param, lev, b, x, nu);

  free(r); free(rc); free(ec);
}

void rs_amg_fwdslash(AMG_data* mgl, AMG_param* param, INT lev,
                     const REAL* b, REAL* x, INT nu) {
  fwdslash_rec(mgl, param, lev, b, x, nu);
}

/* ======================================================================
 *  Symmetric V-cycle: backslash + fwdslash
 * ====================================================================== */
void rs_amg_vcycle_precond(AMG_data* mgl, AMG_param* param,
                           const REAL* g, REAL* x) {
  INT n = mgl[0].A.row;
  INT nu = param->presmooth_iter;

  array_set(n, x, 0.0);
  rs_amg_backslash(mgl, param, 0, g, x, nu);

  /* r = g - A*x */
  REAL* r = (REAL*)calloc(n, sizeof(REAL));
  array_cp(n, (REAL*)g, r); dcsr_aAxpy(-1.0, &mgl[0].A, x, r);

  /* fwdslash on residual */
  REAL* corr = (REAL*)calloc(n, sizeof(REAL));
  rs_amg_fwdslash(mgl, param, 0, r, corr, nu);

  /* x = x + corr */
  array_axpy(n, 1.0, corr, x);

  free(r); free(corr);
}
