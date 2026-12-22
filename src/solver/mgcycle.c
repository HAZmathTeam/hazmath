/*! \file src/solver/mgcycle.c
 *
 *  Abstract multigrid cycle
 *  Routines for algebraic multigrid cycles
 *
 *  Created by James Adler, Xiaozhe Hu, and Ludmil Zikatanov on 12/25/15.
 *  Copyright 2015__HAZMATH__. All rights reserved.
 *
 * \note   Done cleanup for releasing -- Xiaozhe Hu 03/12/2017 & 08/28/2021
 *
 * \todo Combine pre- and post-smoothing and use a flag to make sure the symmetry whenever is necessary -- Xiaozhe Hu
 *
 */

#include "hazmath.h"

/*---------------------------------*/
/*--      Private Functions      --*/
/*---------------------------------*/
/***********************************************************************************************/
/**
 * \fn static INT coarse_pcg_sgs(dCSRmat *A, dvector *b, dvector *x,
 *                               const REAL ctol, const INT maxit, const REAL dmin)
 *
 * \brief CG preconditioned with symmetric Gauss-Seidel, for the coarsest level
 *
 * \param  A         pointer to matrix data (symmetric positive semidefinite)
 * \param  b         pointer to rhs data
 * \param  x         pointer to sol data (OUTPUT); the initial guess is 0
 * \param  ctol      tolerance for ||r||/||b||
 * \param  maxit     maximal number of iterations
 * \param  dmin      rows with diagonal <= dmin are zero up to rounding; they are
 *                   left out
 *
 * \return           SUCCESS, or ERROR_SOLVER_MAXIT when CG fails (e.g. A is not
 *                   symmetric positive semidefinite)
 *
 * \note A may be singular and b may have a component in the kernel of A. The
 *       iteration stops when |p^T A p| <= 1e-8 p^T D p, D = diag(A), i.e. when the
 *       search direction p is in the kernel up to rounding (p^T A p may even be
 *       negative: -2e-12 p^T D p was seen for the Laplacian). The residual cannot
 *       become smaller than the component of b in the kernel, so x is the iterate
 *       with the smallest residual.
 */
static INT coarse_pcg_sgs(dCSRmat *A,
                          dvector *b,
                          dvector *x,
                          const REAL ctol,
                          const INT maxit,
                          const REAL dmin)
{
    const INT n = A->row, *IA = A->IA, *JA = A->JA;
    const REAL *a = A->val;
    INT i, k, iter, status = ERROR_SOLVER_MAXIT;
    REAL s, normb = 0.0, normr, best, rz, rz0 = 1.0, pq, pdp;

    REAL *work = (REAL *)calloc(6*n+1, sizeof(REAL));
    REAL *d = work, *r = work+n, *z = work+2*n, *p = work+3*n, *q = work+4*n;
    REAL *y = work+5*n; // current iterate; x is the best one

    for (i=0; i<n; ++i) {
        for (k=IA[i]; k<IA[i+1]; ++k) if (JA[k] == i) d[i] += a[k];
        if (d[i] < -dmin) goto FINISHED; // not positive semidefinite
        if (d[i] <= dmin) d[i] = 0.0;
        r[i] = (d[i] > 0.0) ? b->val[i] : 0.0;
        x->val[i] = 0.0;
    }
    normb = array_norm2(n, r);
    best = normb;
    if (normb == 0.0) { status = SUCCESS; goto FINISHED; }

    for (iter=0; iter<maxit; ++iter) {

        // z = B r: forward, then backward Gauss-Seidel
        for (i=0; i<n; ++i) {
            z[i] = 0.0;
            if (d[i] == 0.0) continue;
            s = r[i];
            for (k=IA[i]; k<IA[i+1]; ++k) if (JA[k] < i) s -= a[k]*z[JA[k]];
            z[i] = s/d[i];
        }
        for (i=n-1; i>=0; --i) {
            if (d[i] == 0.0) continue;
            s = 0.0;
            for (k=IA[i]; k<IA[i+1]; ++k) if (JA[k] > i) s += a[k]*z[JA[k]];
            z[i] -= s/d[i];
        }

        rz = array_dotprod(n, r, z);
        if ( !(rz > 0.0) ) break;
        for (i=0; i<n; ++i) p[i] = z[i] + ((iter > 0) ? rz/rz0 : 0.0)*p[i];

        dcsr_mxv(A, p, q);
        pdp = 0.0;
        for (i=0; i<n; ++i) {
            if (d[i] == 0.0) q[i] = 0.0;
            pdp += d[i]*p[i]*p[i];
        }
        pq = array_dotprod(n, p, q);
        if (fabs(pq) <= 1e-8*pdp) { status = SUCCESS; break; } // p is in the kernel
        if ( !(pq > 0.0) ) break;

        s = rz/pq;
        array_axpy(n, s, p, y);
        array_axpy(n, -s, q, r);
        rz0 = rz;
        normr = array_norm2(n, r);
        if (normr < best) { best = normr; array_cp(n, y, x->val); }
        if (best <= ctol*normb) { status = SUCCESS; break; }
    }

FINISHED:
    free(work);
    return status;
}

/*---------------------------------*/
/*--      Public Functions       --*/
/*---------------------------------*/

/**
 * \fn void amg_coarse_itsolver(AMG_data *mgl, dCSRmat *A, dvector *b, dvector *x,
 *                               const REAL ctol, const SHORT prt_lvl)
 *
 * \brief Iterative solver on the coarsest level: CG with symmetric Gauss-Seidel,
 *        and GMRES if CG fails (A is not symmetric positive semidefinite)
 *
 * \param  mgl       pointer to the AMG data; the largest diagonal entry of the finest
 *                   matrix decides which rows of A are zero up to rounding. NULL:
 *                   the largest diagonal entry of A is used
 * \param  A         pointer to matrix data
 * \param  b         pointer to rhs data
 * \param  x         pointer to sol data
 * \param  ctol      tolerance of GMRES; CG always solves to 1e-12, so that the
 *                   cycle is a linear operator up to rounding
 * \param  prt_lvl   level of output
 *
 * \note AMG_coarse_solver: 1 (CG), and also 0 (default) for UA and SA AMG
 */
void amg_coarse_itsolver(AMG_data *mgl,
                         dCSRmat *A,
                         dvector *b,
                         dvector *x,
                         const REAL ctol,
                         const SHORT prt_lvl)
{
    const INT n = A->row;
    const dCSRmat *Af = mgl ? &mgl->A : A;
    REAL dmax = mgl ? mgl->diag_max : 0.0;
    INT i, k;

    if (dmax == 0.0) { // not computed yet
        for (i=0; i<Af->row; ++i)
            for (k=Af->IA[i]; k<Af->IA[i+1]; ++k)
                if (Af->JA[k] == i) dmax = MAX(dmax, fabs(Af->val[k]));
        if (mgl) mgl->diag_max = dmax;
    }

    INT status = coarse_pcg_sgs(A, b, x, 1e-12, 2*n+20, 1e-13*dmax);

    // If CG fails to converge, use GMRES as another safe net
    if ( status < 0 ) {
        dvec_set(n, x, 0.0);
        status = dcsr_pvgmres(A, b, x, NULL, ctol, 20*n, 30, 1, 0);
    }

    if ( status < 0 && prt_lvl >= PRINT_MORE ) {
        printf("### HAZMATH WARNING: Coarse level solver failed to converge!\n");
    }
}

/*---------------------------------*/
/*--      Private Functions      --*/
/*---------------------------------*/

/***********************************************************************************************/
/**
 * \fn static void dcsr_presmoothing (const SHORT smoother, dCSRmat *A,
 *                                         dvector *b, dvector *x,
 *                                         const INT nsweeps, const INT istart,
 *                                         const INT iend, const INT istep,
 *                                         const REAL relax)
 *
 * \brief  Pre-smoothing
 *
 * \param  smoother  type of smoother
 * \param  A         pointer to matrix data
 * \param  b         pointer to rhs data
 * \param  x         pointer to sol data
 * \param  nsweeps   number of smoothing sweeps
 * \param  istart    starting index
 * \param  iend      ending index
 * \param  istep     step size
 * \param  relax     relaxation parameter for SOR-type smoothers
 *
 */
 static void dcsr_presmoothing(SHORT smoother,
                              dCSRmat *A,
                              dvector *b,
                              dvector *x,
                              const INT nsweeps,
                              const INT istart,
                              const INT iend,
                              const INT istep,
                              const REAL relax)
{

    switch (smoother) {

        case SMOOTHER_GS:
            smoother_dcsr_gs(x, istart, iend, istep, A, b, nsweeps);
            break;

        case SMOOTHER_SGS:
            smoother_dcsr_sgs(x, A, b, nsweeps);
            break;

        case SMOOTHER_JACOBI:
            smoother_dcsr_jacobi(x, istart, iend, istep, A, b, nsweeps);
            break;

        case SMOOTHER_L1DIAG:
            smoother_dcsr_L1diag(x, istart, iend, istep, A, b, nsweeps);
            break;

        case SMOOTHER_SOR:
            smoother_dcsr_sor(x, istart, iend, istep, A, b, nsweeps, relax);
            break;

        case SMOOTHER_SSOR:
            smoother_dcsr_sor(x, istart, iend, istep, A, b, nsweeps, relax);
            smoother_dcsr_sor(x, iend, istart,-istep, A, b, nsweeps, relax);
            break;

        case SMOOTHER_GSOR:
            smoother_dcsr_gs (x, istart, iend, istep, A, b, nsweeps);
            smoother_dcsr_sor(x, iend, istart,-istep, A, b, nsweeps, relax);
            break;

        case SMOOTHER_SGSOR:
            smoother_dcsr_gs (x, istart, iend, istep, A, b, nsweeps);
            smoother_dcsr_gs (x, iend, istart,-istep, A, b, nsweeps);
            smoother_dcsr_sor(x, istart, iend, istep, A, b, nsweeps, relax);
            smoother_dcsr_sor(x, iend, istart,-istep, A, b, nsweeps, relax);
            break;

        case SMOOTHER_CG:
            dcsr_pcg(A, b, x, NULL, 1e-3, nsweeps, 1, PRINT_NONE);
            break;

        case SMOOTHER_USERDEF:
            printf("Smoother type not implemented! Running GS just in case. \n");
            smoother_dcsr_gs(x, iend, istart, istep, A, b, nsweeps);
            break;

        default:
            printf("### ERROR: Wrong smoother type %lld!\n",   (long long )smoother);
            check_error(ERROR_INPUT_PAR, __FUNCTION__);
    }
}

/***********************************************************************************************/
/**
 * \fn static void dcsr_postsmoothing (const SHORT smoother, dCSRmat *A,
 *                                          dvector *b, dvector *x,
 *                                          const INT nsweeps, const INT istart,
 *                                          const INT iend, const INT istep,
 *                                          const REAL relax)
 *
 * \brief  Post-smoothing
 *
 * \param  smoother  type of smoother
 * \param  A         pointer to matrix data
 * \param  b         pointer to rhs data
 * \param  x         pointer to sol data
 * \param  nsweeps   number of smoothing sweeps
 * \param  istart    starting index
 * \param  iend      ending index
 * \param  istep     step size
 * \param  relax     relaxation parameter for SOR-type smoothers
 *
 */
static void dcsr_postsmoothing(SHORT smoother,
                               dCSRmat *A,
                               dvector *b,
                               dvector *x,
                               const INT nsweeps,
                               const INT istart,
                               const INT iend,
                               const INT istep,
                               const REAL relax)
{

    switch (smoother) {

        case SMOOTHER_GS:
            smoother_dcsr_gs(x, iend, istart, istep, A, b, nsweeps);
            break;

        case SMOOTHER_SGS:
            smoother_dcsr_sgs(x, A, b, nsweeps);
            break;

        case SMOOTHER_JACOBI:
            smoother_dcsr_jacobi(x, iend, istart, istep, A, b, nsweeps);
            break;

        case SMOOTHER_L1DIAG:
            smoother_dcsr_L1diag(x, iend, istart, istep, A, b, nsweeps);
            break;

        case SMOOTHER_SOR:
            smoother_dcsr_sor(x, iend, istart, istep, A, b, nsweeps, relax);
            break;

        case SMOOTHER_SSOR:
            smoother_dcsr_sor(x, istart, iend, -istep, A, b, nsweeps, relax);
            smoother_dcsr_sor(x, iend, istart,  istep, A, b, nsweeps, relax);
            break;

        case SMOOTHER_GSOR:
            smoother_dcsr_sor(x, istart, iend, -istep, A, b, nsweeps, relax);
            smoother_dcsr_gs (x, iend, istart,  istep, A, b, nsweeps);
            break;

        case SMOOTHER_SGSOR:
            smoother_dcsr_sor(x, istart, iend, -istep, A, b, nsweeps, relax);
            smoother_dcsr_sor(x, iend, istart,  istep, A, b, nsweeps, relax);
            smoother_dcsr_gs (x, istart, iend, -istep, A, b, nsweeps);
            smoother_dcsr_gs (x, iend, istart,  istep, A, b, nsweeps);
            break;

        case SMOOTHER_CG:
            dcsr_pcg(A, b, x, NULL, 1e-3, nsweeps, 1, PRINT_NONE);
            break;

        case SMOOTHER_USERDEF:
            printf("Smoother type not implemented! Running GS just in case. \n");
            smoother_dcsr_gs(x, iend, istart, istep, A, b, nsweeps);
            break;

        default:
            printf("### ERROR: Wrong smoother type %lld!\n",   (long long )smoother);
            check_error(ERROR_INPUT_PAR, __FUNCTION__);
    }
}




/*---------------------------------*/
/*--      Public Functions       --*/
/*---------------------------------*/
/**
 * \fn void mgcycle (AMG_data *mgl, AMG_param *param)
 *
 * \brief Solve Ax=b with non-recursive multigrid cycle (V- and W-cycle)
 *
 * \param mgl    Pointer to AMG data: AMG_data
 * \param param  Pointer to AMG parameters: AMG_param
 *
 * \author Xiaozhe Hu
 * \date   12/25/2015
 *
 */
void mgcycle(AMG_data *mgl,
             AMG_param *param)
{
    const SHORT  prtlvl = param->print_level;
    const SHORT  amg_type = param->AMG_type;
    const SHORT  smoother = param->smoother;
    const SHORT  cycle_type = param->cycle_type;
    const SHORT  coarse_solver = param->coarse_solver;
    const SHORT  nl = mgl[0].num_levels;
    const REAL   relax = param->relaxation;
    const REAL   tol = param->tol * 1e-2;

    // Schwarz parameters
    Schwarz_param swzparam;
    (void)swzparam;

    // local variables
    REAL alpha = 1.0;
    INT  num_lvl[MAX_AMG_LVL] = {0}, l = 0,sch_type=SCHWARZ_SYMMETRIC_LOCAL;

ForwardSweep:
    while ( l < nl-1 ) {

        num_lvl[l]++;

        // pre-smoothing with Schwarz method
        if ( l < mgl->Schwarz_levels ) {
            swzparam.Schwarz_blksolver = mgl[l].Schwarz.blk_solver;
	    smoother_dcsr_Schwarz(&mgl[l].Schwarz,&mgl[l].x, &mgl[l].b,param->presmooth_iter);
            /* switch (mgl[l].Schwarz.Schwarz_type) { */
            /*     case SCHWARZ_SYMMETRIC: */
            /*         smoother_dcsr_Schwarz_forward(&mgl[l].Schwarz, &swzparam, */
            /*                                       &mgl[l].x, &mgl[l].b); */
            /*         smoother_dcsr_Schwarz_backward(&mgl[l].Schwarz, &swzparam, */
            /*                                        &mgl[l].x, &mgl[l].b); */
            /*         break; */
            /*     default: */
            /*         smoother_dcsr_Schwarz_forward(&mgl[l].Schwarz, &swzparam, */
            /*                                       &mgl[l].x, &mgl[l].b); */
            /*         break; */
            /* } */
        }
        else
        { // pre-smoothing with standard smoothers
          dcsr_presmoothing(smoother, &mgl[l].A, &mgl[l].b, &mgl[l].x,
                            param->presmooth_iter, 0, mgl[l].A.row-1, 1,
                            relax);
        }

        // form residual r = b - A x
        array_cp(mgl[l].A.row, mgl[l].b.val, mgl[l].w.val);
        dcsr_aAxpy(-1.0,&mgl[l].A, mgl[l].x.val, mgl[l].w.val);

        // restriction r1 = R*r0
        switch ( amg_type ) {
            case UA_AMG:
                dcsr_mxv_agg(&mgl[l].R, mgl[l].w.val, mgl[l+1].b.val);
                break;
            default:
                dcsr_mxv(&mgl[l].R, mgl[l].w.val, mgl[l+1].b.val);
                break;
        }

        // prepare for the next level
        ++l; dvec_set(mgl[l].A.row, &mgl[l].x, 0.0);

    }

    // If AMG only has one level or we have arrived at the coarsest level,
    // call the coarse space solver:
    switch ( coarse_solver ) {

      //#if WITH_SUITESPARSE
        case SOLVER_UMFPACK: {
	  // use UMFPACK direct solver on the coarsest level
	  hazmath_solve(&mgl[nl-1].A, &mgl[nl-1].b, &mgl[nl-1].x, mgl[nl-1].Numeric, 0);
	  break;
        }
	  //#endif
        default:
            // use iterative solver on the coarsest level
            amg_coarse_itsolver(mgl, &mgl[nl-1].A, &mgl[nl-1].b, &mgl[nl-1].x, tol, prtlvl);
            break;

    }

    // BackwardSweep:
    while ( l > 0 ) {

        --l;

        // find the optimal scaling factor alpha
        if ( param->coarse_scaling == ON ) {
            alpha = array_dotprod(mgl[l+1].A.row, mgl[l+1].x.val, mgl[l+1].b.val)
                  / dcsr_vmv(&mgl[l+1].A, mgl[l+1].x.val, mgl[l+1].x.val);
            alpha = MIN(alpha, 2.0);
        }

        // prolongation u = u + alpha*P*e1
        switch ( amg_type ) {
            case UA_AMG:
                dcsr_aAxpy_agg(alpha, &mgl[l].P, mgl[l+1].x.val, mgl[l].x.val);
                break;
            default:
                dcsr_aAxpy(alpha, &mgl[l].P, mgl[l+1].x.val, mgl[l].x.val);
                break;
        }

        // post-smoothing with Schwarz method
        if ( l < mgl->Schwarz_levels ) {
          swzparam.Schwarz_blksolver = mgl[l].Schwarz.blk_solver;
	  sch_type=mgl[l].Schwarz.Schwarz_type;
	  switch(sch_type){
	  case SCHWARZ_FORWARD:
	    mgl[l].Schwarz.Schwarz_type=SCHWARZ_BACKWARD;
	    smoother_dcsr_Schwarz(&mgl[l].Schwarz,&mgl[l].x, &mgl[l].b,param->postsmooth_iter);
	    mgl[l].Schwarz.Schwarz_type=sch_type;
	    break;
	  case SCHWARZ_FORWARD_LOCAL:
	    mgl[l].Schwarz.Schwarz_type=SCHWARZ_BACKWARD_LOCAL;
	    smoother_dcsr_Schwarz(&mgl[l].Schwarz,&mgl[l].x, &mgl[l].b,param->postsmooth_iter);
	    mgl[l].Schwarz.Schwarz_type=sch_type;
	    break;
	  case SCHWARZ_BACKWARD:
	    mgl[l].Schwarz.Schwarz_type=SCHWARZ_FORWARD;
	    smoother_dcsr_Schwarz(&mgl[l].Schwarz,&mgl[l].x, &mgl[l].b,param->postsmooth_iter);
	    mgl[l].Schwarz.Schwarz_type=sch_type;
	    break;
	  case SCHWARZ_BACKWARD_LOCAL:
	    mgl[l].Schwarz.Schwarz_type=SCHWARZ_FORWARD_LOCAL;
	    smoother_dcsr_Schwarz(&mgl[l].Schwarz,&mgl[l].x, &mgl[l].b,param->postsmooth_iter);
	    mgl[l].Schwarz.Schwarz_type=sch_type;
	    break;
	  default: //symmetric or symmetric local stays the same
	    smoother_dcsr_Schwarz(&mgl[l].Schwarz,&mgl[l].x, &mgl[l].b,param->postsmooth_iter);
	    break;
	  }
            /* switch (sch_type) { */
            /*     case SCHWARZ_SYMMETRIC: */
            /*         smoother_dcsr_Schwarz_backward(&mgl[l].Schwarz, &swzparam, */
            /*                                        &mgl[l].x, &mgl[l].b); */
            /*         smoother_dcsr_Schwarz_forward(&mgl[l].Schwarz, &swzparam, */
            /*                                       &mgl[l].x, &mgl[l].b); */
            /*         break; */
            /*     default: */
            /*         smoother_dcsr_Schwarz_backward(&mgl[l].Schwarz, &swzparam, */
            /*                                        &mgl[l].x, &mgl[l].b); */
            /*         break; */
            /* } */
        }
        else
        { // post-smoothing with standard methods
          dcsr_postsmoothing(smoother, &mgl[l].A, &mgl[l].b, &mgl[l].x,
                             param->postsmooth_iter, 0, mgl[l].A.row-1, -1,
                             relax);
        }

        if ( num_lvl[l] < cycle_type ) break;
        else num_lvl[l] = 0;
    }

    if ( l > 0 ) goto ForwardSweep;


}


/**
 * \fn void amli (AMG_data *mgl, AMG_param *param, INT level)
 *
 * \brief Solve Ax=b with recursive AMLI-cycle
 *
 * \param mgl    Pointer to AMG data: AMG_data
 * \param param  Pointer to AMG parameters: AMG_param
 * \param level  Current level
 *
 * \author Xiaozhe Hu
 * \date   01/23/2011
 *
 * \note AMLI polynomial computed by the best approximation of 1/x.
 *       Refer to Johannes K. Kraus, Panayot S. Vassilevski, Ludmil T. Zikatanov,
 *       "Polynomial of best uniform approximation to $x^{-1}$ and smoothing in
 *        two-level methods", 2013.
 *
 */
void amli(AMG_data *mgl,
          AMG_param *param,
          INT level)
{
    const SHORT  amg_type=param->AMG_type;
    const SHORT  prtlvl = param->print_level;
    const SHORT  smoother = param->smoother;
    const SHORT  coarse_solver = param->coarse_solver;
    const SHORT  degree= param->amli_degree;
    const REAL   relax = param->relaxation;
    const REAL   tol = param->tol*1e-4;

    // local variables
    REAL   alpha  = 1.0;
    REAL * coef   = param->amli_coef;

    dvector *b0 = &mgl[level].b,   *e0 = &mgl[level].x;   // fine level b and x
    dvector *b1 = &mgl[level+1].b, *e1 = &mgl[level+1].x; // coarse level b and x

    dCSRmat *A0 = &mgl[level].A;   // fine level matrix
    dCSRmat *A1 = &mgl[level+1].A; // coarse level matrix

    const INT m0 = A0->row, m1 = A1->row;

    REAL     *r        = mgl[level].w.val;      // work array for residual
    REAL     *r1       = mgl[level+1].w.val+m1; // work array for residual

    // if ( prtlvl >= PRINT_MOST )
    //    printf("AMLI level %lld, smoother %lld.\n",   (long long )level,   (long long )smoother);

    if ( level < mgl[level].num_levels-1 ) {

        // presmoothing
        dcsr_presmoothing(smoother,A0,b0,e0,param->presmooth_iter,
                          0,m0-1,1,relax);

        // form residual r = b - A x
        array_cp(m0,b0->val,r);
        dcsr_aAxpy(-1.0,A0,e0->val,r);

        // restriction r1 = R*r0
        switch (amg_type) {
            case UA_AMG:
                dcsr_mxv_agg(&mgl[level].R, r, b1->val); break;
            default:
                dcsr_mxv(&mgl[level].R, r, b1->val); break;
        }

        // coarse grid correction
        {
            INT i;

            array_cp(m1,b1->val,r1);

            for ( i=1; i<=degree; i++ ) {
                dvec_set(m1,e1,0.0);
                amli(mgl, param, level+1);

                // b1 = (coef[degree-i]/coef[degree])*r1 + A1*e1;
                // First, compute b1 = A1*e1
                dcsr_mxv(A1, e1->val, b1->val);
                // Then, compute b1 = b1 + (coef[degree-i]/coef[degree])*r1
                array_axpy(m1, coef[degree-i]/coef[degree], r1, b1->val);
            }

            dvec_set(m1,e1,0.0);
            amli(mgl, param, level+1);
        }

        // find the optimal scaling factor alpha
        array_ax(m1, coef[degree], e1->val);
        if ( param->coarse_scaling == ON ) {
            alpha = array_dotprod(m1, e1->val, r1)
            / dcsr_vmv(A1, e1->val, e1->val);
            alpha = MIN(alpha, 2.0);
        }

        // prolongation e0 = e0 + alpha * P * e1
        switch (amg_type) {
            case UA_AMG:
                dcsr_aAxpy_agg(alpha, &mgl[level].P, e1->val, e0->val);
                break;
            default:
                dcsr_aAxpy(alpha, &mgl[level].P, e1->val, e0->val);
                break;
        }

        // postsmoothing
        dcsr_postsmoothing(smoother,A0,b0,e0,param->postsmooth_iter,
                           0,m0-1,-1,relax);

    }

    else { // coarsest level solver

        switch (coarse_solver) {

	  //#if WITH_SUITESPARSE
            case SOLVER_UMFPACK:
                // use UMFPACK direct solver on the coarsest level //
                hazmath_solve(A0, b0, e0, mgl[level].Numeric, 0);
                break;
		//#endif

            default:
                /* use iterative solver on the coarsest level */
                amg_coarse_itsolver(mgl, A0, b0, e0, tol, prtlvl);

        }

    }

}

/**
 * \fn void nl_amli(AMG_data *mgl, AMG_param *param, INT level, INT num_levels)
 *
 * \brief Solve Ax=b with recursive nonlinear AMLI-cycle
 *
 * \param mgl         Pointer to AMG_data data
 * \param param       Pointer to AMG parameters
 * \param level       Current level
 * \param num_levels  Total number of levels
 *
 * \author Xiaozhe Hu
 * \date   04/06/2010
 *
 * \note Refer to Xiazhe Hu, Panayot S. Vassilevski, Jinchao Xu
 *       "Comparative Convergence Analysis of Nonlinear AMLI-cycle Multigrid", 2013.
 *
 */
void nl_amli (AMG_data *mgl,
              AMG_param *param,
              INT level,
              INT num_levels)
{
    const SHORT  amg_type=param->AMG_type;
    const SHORT  prtlvl = param->print_level;
    const SHORT  smoother = param->smoother;
    const SHORT  coarse_solver = param->coarse_solver;
    const REAL   relax = param->relaxation;
    const INT    maxit = param->amli_degree+1;
    const REAL   tol = param->tol*1e-4;

    dvector *b0 = &mgl[level].b,   *e0 = &mgl[level].x;   // fine level b and x
    dvector *b1 = &mgl[level+1].b, *e1 = &mgl[level+1].x; // coarse level b and x

    dCSRmat *A0 = &mgl[level].A;   // fine level matrix
    dCSRmat *A1 = &mgl[level+1].A; // coarse level matrix

    const INT m0 = A0->row, m1 = A1->row;

    REAL    *r = mgl[level].w.val;      // work array for residual

    dvector uH, bH;  // for coarse level correction
    uH.row = m1; uH.val = mgl[level+1].w.val + m1;
    bH.row = m1; bH.val = mgl[level+1].w.val + 2*m1;

    //if ( prtlvl >= PRINT_MOST )
    //    printf("Nonlinear AMLI level %lld, smoother %lld.\n",   (long long )num_levels,   (long long )smoother);

    if ( level < num_levels-1 ) {

        // presmoothing
        dcsr_presmoothing(smoother,A0,b0,e0,param->presmooth_iter,
                          0,m0-1,1,relax);

        // form residual r = b - A x
        array_cp(m0,b0->val,r);
        dcsr_aAxpy(-1.0,A0,e0->val,r);

        // restriction r1 = R*r0
        switch (amg_type) {
            case UA_AMG:
                dcsr_mxv_agg(&mgl[level].R, r, b1->val);
                break;
            default:
                dcsr_mxv(&mgl[level].R, r, b1->val);
                break;
        }

        // call nonlinear AMLI-cycle recursively
        {
            dvec_set(m1,e1,0.0);

            // The coarsest problem is solved exactly.
            // No need to call krylov method on second coarest level
            if ( level == num_levels-2 ) {
                nl_amli(&mgl[level+1], param, 0, num_levels-1);
            }
            else { // recursively call preconditioned Krylov method on coarse grid

                precond_data pcdata = {0};

                param_amg_to_prec_shared(&pcdata, param);
                pcdata.maxit = 1;
                pcdata.max_levels = num_levels-1;
                pcdata.mgl_data = &mgl[level+1];

                precond pc;
                pc.data = &pcdata;
                pc.fct = precond_nl_amli;

                array_cp(m1, b1->val, bH.val);
                array_cp(m1, e1->val, uH.val);

                switch (param->nl_amli_krylov_type) {
                    case SOLVER_GCG: // Use GCG
                        dcsr_pgcg(A1,&bH,&uH,&pc,tol,maxit,1,PRINT_NONE);
                        break;
                    default: // Use FGMRES
                        dcsr_pvfgmres(A1,&bH,&uH,&pc,tol,maxit,30,1,PRINT_NONE);
                        break;
                }

                array_cp(m1, bH.val, b1->val);
                array_cp(m1, uH.val, e1->val);
            }

        }

        // prolongation e0 = e0 + P*e1
        switch (amg_type) {
            case UA_AMG:
                dcsr_aAxpy_agg(1.0, &mgl[level].P, e1->val, e0->val);
                break;
            default:
                dcsr_aAxpy(1.0, &mgl[level].P, e1->val, e0->val);
                break;
        }

        // postsmoothing
        dcsr_postsmoothing(smoother,A0,b0,e0,param->postsmooth_iter,
                           0,m0-1,-1,relax);

    }

    else { // coarsest level solver

        switch (coarse_solver) {

	  //#if WITH_SUITESPARSE
            case SOLVER_UMFPACK:
                // use UMFPACK direct solver on the coarsest level //
                hazmath_solve(A0, b0, e0, mgl[level].Numeric, 0);
                break;
		//#endif

            default:
                /* use iterative solver on the coarsest level */
                amg_coarse_itsolver(mgl, A0, b0, e0, tol, prtlvl);

        }

    }

}

/**
 * \fn void mgcycle_add(AMG_data *mgl, AMG_param *param)
 *
 * \brief Solve Ax=b with additive multigrid cycle
 *
 * \param mgl    Pointer to AMG data: AMG_data
 * \param param  Pointer to AMG parameters: AMG_param
 *
 * \author Xiaozhe Hu
 * \date   05/28/2020
 *
 */
void mgcycle_add(AMG_data *mgl,
                 AMG_param *param)
{
    const SHORT  prtlvl = param->print_level;
    const SHORT  amg_type = param->AMG_type;
    const SHORT  smoother = param->smoother;
    const SHORT  coarse_solver = param->coarse_solver;
    const SHORT  nl = mgl[0].num_levels;
    const REAL   relax = param->relaxation;
    const REAL   tol = param->tol * 1e-2;

    // Schwarz parameters
    Schwarz_param swzparam;
    (void)swzparam;

    // local variables
    REAL alpha = 1.0;
    INT l = 0;

    // compute the residual on the finest level
    array_cp(mgl[0].A.row, mgl[0].b.val, mgl[0].w.val);
    dcsr_aAxpy(-1.0,&mgl[0].A, mgl[0].x.val, mgl[0].w.val);

    // main loop
    while ( l < nl-1 ) {

        // pre-smoothing with Schwarz method
        if ( l < mgl->Schwarz_levels ) {
	  swzparam.Schwarz_blksolver = mgl[l].Schwarz.blk_solver;
	  smoother_dcsr_Schwarz(&mgl[l].Schwarz,&mgl[l].x, &mgl[l].b,param->presmooth_iter);
	  /* switch (mgl[l].Schwarz.Schwarz_type) { */
            /*     case SCHWARZ_SYMMETRIC: */
            /*         smoother_dcsr_Schwarz_forward(&mgl[l].Schwarz, &swzparam, */
            /*                                       &mgl[l].x, &mgl[l].b); */
            /*         smoother_dcsr_Schwarz_backward(&mgl[l].Schwarz, &swzparam, */
            /*                                        &mgl[l].x, &mgl[l].b); */
            /*         break; */
            /*     default: */
            /*         smoother_dcsr_Schwarz_forward(&mgl[l].Schwarz, &swzparam, */
            /*                                       &mgl[l].x, &mgl[l].b); */
            /*         break; */
            /* } */
        } else { // pre-smoothing with standard smoothers
          dcsr_presmoothing(smoother, &mgl[l].A, &mgl[l].b, &mgl[l].x,
                            param->presmooth_iter, 0, mgl[l].A.row-1, 1,
                            relax);
        }

        // restriction rH = R*rh (restrict residual, not the right-hand-side)
        if (l==0) { // on the finest level, residual is stored in w, not b.
          switch ( amg_type ) {
              case UA_AMG:
                  dcsr_mxv_agg(&mgl[l].R, mgl[l].w.val, mgl[l+1].b.val);
                  break;
              default:
                  dcsr_mxv(&mgl[l].R, mgl[l].w.val, mgl[l+1].b.val);
                  break;
          }
        }
        else { // on coarse levels, residual is stored in b.
          switch ( amg_type ) {
              case UA_AMG:
                  dcsr_mxv_agg(&mgl[l].R, mgl[l].b.val, mgl[l+1].b.val);
                  break;
              default:
                  dcsr_mxv(&mgl[l].R, mgl[l].b.val, mgl[l+1].b.val);
                  break;
          }
        }

        // prepare for the next level
        ++l; dvec_set(mgl[l].A.row, &mgl[l].x, 0.0);

    }

    // If AMG only has one level or we have arrived at the coarsest level,
    // call the coarse space solver:
    switch ( coarse_solver ) {

      //#if WITH_SUITESPARSE
        case SOLVER_UMFPACK: {
            // use UMFPACK direct solver on the coarsest level
            hazmath_solve(&mgl[nl-1].A, &mgl[nl-1].b, &mgl[nl-1].x, mgl[nl-1].Numeric, 0);
            break;
        }
	  //#endif
        default:
            // use iterative solver on the coarsest level
            amg_coarse_itsolver(mgl, &mgl[nl-1].A, &mgl[nl-1].b, &mgl[nl-1].x, tol, prtlvl);
            break;

    }

    // BackwardSweep (update solution only, no postsmoothing)
    while ( l > 0 ) {

        --l;

        // find the optimal scaling factor alpha
        if ( param->coarse_scaling == ON ) {
            alpha = array_dotprod(mgl[l+1].A.row, mgl[l+1].x.val, mgl[l+1].b.val)
                  / dcsr_vmv(&mgl[l+1].A, mgl[l+1].x.val, mgl[l+1].x.val);
            alpha = MIN(alpha, 2.0);
        }

        // prolongation u = u + alpha*P*e1
        switch ( amg_type ) {
            case UA_AMG:
                dcsr_aAxpy_agg(alpha, &mgl[l].P, mgl[l+1].x.val, mgl[l].x.val);
                break;
            default:
                dcsr_aAxpy(alpha, &mgl[l].P, mgl[l+1].x.val, mgl[l].x.val);
                break;
        }

    }

}


/**
 * \fn void mgcycle_add_update(AMG_data *mgl, AMG_param *param)
 *
 * \brief Solve Ae=r with additive multigrid cycle
 * \note This subroutine assumes that the input right hand side is residual
 *       and the output solutio is the update.  Therefore, the initial guess has to zero
 *
 * \param mgl    Pointer to AMG data: AMG_data
 * \param param  Pointer to AMG parameters: AMG_param
 *
 * \author Xiaozhe Hu
 * \date   05/28/2020
 *
 */
void mgcycle_add_update(AMG_data *mgl,
                 AMG_param *param)
{
    const SHORT  prtlvl = param->print_level;
    const SHORT  amg_type = param->AMG_type;
    const SHORT  smoother = param->smoother;
    const SHORT  coarse_solver = param->coarse_solver;
    const SHORT  nl = mgl[0].num_levels;
    const REAL   relax = param->relaxation;
    const REAL   tol = param->tol * 1e-2;

    // Schwarz parameters
    Schwarz_param swzparam;
    (void)swzparam;

    // local variables
    REAL alpha = 1.0;
    INT l = 0;

    // make sure the initial guess is zero
    dvec_set(mgl[0].A.row, &mgl[0].x, 0.0);

    // main loop
    while ( l < nl-1 ) {

        // pre-smoothing with Schwarz method
        if ( l < mgl->Schwarz_levels ) {
            swzparam.Schwarz_blksolver = mgl[l].Schwarz.blk_solver;
	    smoother_dcsr_Schwarz(&mgl[l].Schwarz,&mgl[l].x, &mgl[l].b,param->presmooth_iter); 
            /* switch (mgl[l].Schwarz.Schwarz_type) { */
            /*     case SCHWARZ_SYMMETRIC: */
            /*         smoother_dcsr_Schwarz_forward(&mgl[l].Schwarz, &swzparam, */
            /*                                       &mgl[l].x, &mgl[l].b); */
            /*         smoother_dcsr_Schwarz_backward(&mgl[l].Schwarz, &swzparam, */
            /*                                        &mgl[l].x, &mgl[l].b); */
            /*         break; */
            /*     default: */
            /*         smoother_dcsr_Schwarz_forward(&mgl[l].Schwarz, &swzparam, */
            /*                                       &mgl[l].x, &mgl[l].b); */
            /*         break; */
            /* } */
        } else { // pre-smoothing with standard smoothers
          dcsr_presmoothing(smoother, &mgl[l].A, &mgl[l].b, &mgl[l].x,
                            param->presmooth_iter, 0, mgl[l].A.row-1, 1,
                            relax);
        }

        // restriction rH = R*rh (restrict residual)
        switch ( amg_type ) {
            case UA_AMG:
                dcsr_mxv_agg(&mgl[l].R, mgl[l].b.val, mgl[l+1].b.val);
                break;
            default:
                dcsr_mxv(&mgl[l].R, mgl[l].b.val, mgl[l+1].b.val);
                break;
        }

        // prepare for the next level
        ++l; dvec_set(mgl[l].A.row, &mgl[l].x, 0.0);

    }

    // If AMG only has one level or we have arrived at the coarsest level,
    // call the coarse space solver:
    switch ( coarse_solver ) {

      //#if WITH_SUITESPARSE
        case SOLVER_UMFPACK: {
            // use UMFPACK direct solver on the coarsest level
            hazmath_solve(&mgl[nl-1].A, &mgl[nl-1].b, &mgl[nl-1].x, mgl[nl-1].Numeric, 0);
            break;
        }
	  //#endif
        default:
            // use iterative solver on the coarsest level
            amg_coarse_itsolver(mgl, &mgl[nl-1].A, &mgl[nl-1].b, &mgl[nl-1].x, tol, prtlvl);
            break;

    }

    // BackwardSweep (update solution only, no postsmoothing)
    while ( l > 0 ) {

        --l;

        // find the optimal scaling factor alpha
        if ( param->coarse_scaling == ON ) {
            alpha = array_dotprod(mgl[l+1].A.row, mgl[l+1].x.val, mgl[l+1].b.val)
                  / dcsr_vmv(&mgl[l+1].A, mgl[l+1].x.val, mgl[l+1].x.val);
            alpha = MIN(alpha, 2.0);
        }

        // prolongation u = u + alpha*P*e1
        switch ( amg_type ) {
            case UA_AMG:
                dcsr_aAxpy_agg(alpha, &mgl[l].P, mgl[l+1].x.val, mgl[l].x.val);
                break;
            default:
                dcsr_aAxpy(alpha, &mgl[l].P, mgl[l+1].x.val, mgl[l].x.val);
                break;
        }

    }

}

/***********************************************************************************************/
/**
 * \fn void mgcycle_bsr (AMG_data_bsr *mgl, AMG_param *param)
 *
 * \brief Solve Ax=b with non-recursive multigrid cycle
 *
 * \param mgl    Pointer to AMG data: AMG_data_bsr
 * \param param  Pointer to AMG parameters: AMG_param
 *
 * \author Xiaozhe Hu
 * \date   08/07/2011
 */
void mgcycle_bsr (AMG_data_bsr  *mgl,
                              AMG_param     *param)
{
    const SHORT prtlvl        = param->print_level;
    const SHORT nl            = mgl[0].num_levels;
    const SHORT smoother      = param->smoother;
    const SHORT cycle_type    = param->cycle_type;
    const SHORT coarse_solver = param->coarse_solver;
  //  const REAL  relax         = param->relaxation;
    INT   steps               = param->presmooth_iter;

    // local variables
    INT nu_l[MAX_AMG_LVL] = {0}, l = 0;
    REAL alpha = 1.0;
    INT i;
    INT status_nk;

    dvector r_nk, z_nk;

    if ( mgl[0].A_nk != NULL ) {
        dvec_alloc(mgl[0].A_nk->row, &r_nk);
        dvec_alloc(mgl[0].A_nk->row, &z_nk);
    }

#if DEBUG_MODE > 0
    printf("### DEBUG: [-Begin-] %s ...\n", __FUNCTION__);
#endif

#if DEBUG_MODE > 1
    printf("### DEBUG: AMG_level = %lld, ILU_level = %lld\n",   (long long )nl,   (long long )mgl->ILU_levels);
#endif

ForwardSweep:
    while ( l < nl-1 ) {
        nu_l[l]++;
        // pre smoothing
        if ( steps > 0 ) {
            switch ( smoother ) {

                case SMOOTHER_JACOBI:
                    for (i=0; i<steps; i++) smoother_dbsr_jacobi(&mgl[l].A, &mgl[l].b, &mgl[l].x, mgl[l].diaginv.val);
                    break;

                case SMOOTHER_GS:
                    for (i=0; i<steps; i++) smoother_dbsr_gs_ascend(&mgl[l].A, &mgl[l].b, &mgl[l].x, mgl[l].diaginv.val);
                    break;

                case SMOOTHER_SGS:
                    for (i=0; i<steps; i++){
                        smoother_dbsr_gs_ascend(&mgl[l].A, &mgl[l].b, &mgl[l].x, mgl[l].diaginv.val);
                        smoother_dbsr_gs_descend(&mgl[l].A, &mgl[l].b, &mgl[l].x, mgl[l].diaginv.val);
                    }
                    break;

                default:
                    printf("### HAZMATH ERROR: Unknown smoother type %lld!\n",   (long long )smoother);
                    check_error(ERROR_SOLVER_TYPE, __FUNCTION__);
            }
        }


        // extra kernel solve
        if (mgl[l].A_nk != NULL) {

            //--------------------------------------------
            // extra kernel solve
            //--------------------------------------------
            // form residual r = b - A x
            array_cp(mgl[l].A.ROW*mgl[l].A.nb, mgl[l].b.val, mgl[l].w.val);
            dbsr_aAxpy(-1.0,&mgl[l].A, mgl[l].x.val, mgl[l].w.val);

            // r_nk = R_nk*r
            dcsr_mxv(mgl[l].R_nk, mgl[l].w.val, r_nk.val);

            // z_nk = A_nk^{-1}*r_nk
	    //#if WITH_UMFPACK // use UMFPACK directly
            // directsolve_HAZ returns its error code; this void cycle
            // cannot pass it on, so it stops, as directsolve_HAZ used to
            if ((status_nk = directsolve_HAZ(mgl[l].A_nk, &r_nk, &z_nk, 0)) < 0) exit(status_nk);
	    //#else
            amg_coarse_itsolver(NULL, mgl[l].A_nk, &r_nk, &z_nk, 1e-12, 0);
	    //#endif

            // z = z + P_nk*z_nk;
            dcsr_aAxpy(1.0, mgl[l].P_nk, z_nk.val, mgl[l].x.val);
        }

        // form residual r = b - A x
        array_cp(mgl[l].A.ROW*mgl[l].A.nb, mgl[l].b.val, mgl[l].w.val);
        dbsr_aAxpy(-1.0,&mgl[l].A, mgl[l].x.val, mgl[l].w.val);

        // restriction r1 = R*r0
        dbsr_mxv(&mgl[l].R, mgl[l].w.val, mgl[l+1].b.val);

        // prepare for the next level
        ++l; dvec_set(mgl[l].A.ROW*mgl[l].A.nb, &mgl[l].x, 0.0);

    }

    // If AMG only has one level or we have arrived at the coarsest level,
    // call the coarse space solver:
    switch ( coarse_solver ) {

      //#if WITH_UMFPACK
        case SOLVER_UMFPACK:
            /* use UMFPACK direct solver on the coarsest level */
            hazmath_solve(&mgl[nl-1].Ac, &mgl[nl-1].b, &mgl[nl-1].x, mgl[nl-1].Numeric, 0);
            break;
	    //#endif

        default: {
            /* use iterative solver on the coarsest level */
            const INT  csize = mgl[nl-1].A.ROW*mgl[nl-1].A.nb;
            const INT  cmaxit = MIN(csize*csize, 200); // coarse level iteration number
            const REAL ctol = param->tol; // coarse level tolerance
            if ( dbsr_pvgmres(&mgl[nl-1].A,&mgl[nl-1].b,&mgl[nl-1].x, NULL,ctol,cmaxit,25,1,0) < 0 ) {
                if ( prtlvl > PRINT_MIN ) {
                    printf("### HAZMATH WARNING: Coarse level solver did not converge!\n");
                    printf("### HAZMATH WARNING: Consider to increase maxit to %lld!\n", 2*  (long long )cmaxit);
                }
            }
        }
    }

    // BackwardSweep:
    while ( l > 0 ) {
        --l;

        // prolongation u = u + alpha*P*e1
        if ( param->coarse_scaling == ON ) {
            dvector PeH, Aeh;
            PeH.row = Aeh.row = mgl[l].b.row;
            PeH.val = mgl[l].w.val + mgl[l].b.row;
            Aeh.val = PeH.val + mgl[l].b.row;

            dbsr_mxv (&mgl[l].P, mgl[l+1].x.val,  PeH.val);
            dbsr_mxv (&mgl[l].A, PeH.val, Aeh.val);

            alpha = (array_dotprod (mgl[l].b.row, Aeh.val, mgl[l].w.val))
                  / (array_dotprod (mgl[l].b.row, Aeh.val, Aeh.val));
            alpha = MIN(alpha, 1.0);
            array_axpy (mgl[l].b.row, alpha, PeH.val, mgl[l].x.val);
        }
        else {
            dbsr_aAxpy(alpha, &mgl[l].P, mgl[l+1].x.val, mgl[l].x.val);
        }

        // extra kernel solve
        if ( mgl[l].A_nk != NULL ) {
            //--------------------------------------------
            // extra kernel solve
            //--------------------------------------------
            // form residual r = b - A x
            array_cp(mgl[l].A.ROW*mgl[l].A.nb, mgl[l].b.val, mgl[l].w.val);
            dbsr_aAxpy(-1.0, &mgl[l].A, mgl[l].x.val, mgl[l].w.val);

            // r_nk = R_nk*r
            dcsr_mxv(mgl[l].R_nk, mgl[l].w.val, r_nk.val);

            // z_nk = A_nk^{-1}*r_nk
	    //#if WITH_UMFPACK // use UMFPACK directly
            // directsolve_HAZ returns its error code; this void cycle
            // cannot pass it on, so it stops, as directsolve_HAZ used to
            if ((status_nk = directsolve_HAZ(mgl[l].A_nk, &r_nk, &z_nk, 0)) < 0) exit(status_nk);
	    //#else
	    //            amg_coarse_itsolver(NULL, mgl[l].A_nk, &r_nk, &z_nk, 1e-12, 0);
	    //#endif

            // z = z + P_nk*z_nk;
            dcsr_aAxpy(1.0, mgl[l].P_nk, z_nk.val, mgl[l].x.val);
        }

        // post-smoothing
        if ( steps > 0 ) {
            switch ( smoother ) {
                case SMOOTHER_JACOBI:
                    for (i=0; i<steps; i++) smoother_dbsr_jacobi(&mgl[l].A, &mgl[l].b, &mgl[l].x, mgl[l].diaginv.val);
                    break;

                case SMOOTHER_GS:
                    for (i=0; i<steps; i++) smoother_dbsr_gs_descend(&mgl[l].A, &mgl[l].b, &mgl[l].x, mgl[l].diaginv.val);
                    break;

                case SMOOTHER_SGS:
                    for (i=0; i<steps; i++){
                        smoother_dbsr_gs_ascend(&mgl[l].A, &mgl[l].b, &mgl[l].x, mgl[l].diaginv.val);
                        smoother_dbsr_gs_descend(&mgl[l].A, &mgl[l].b, &mgl[l].x, mgl[l].diaginv.val);
                    }
                    break;

                default:
                    printf("### HAZMATH ERROR: Unknown smoother type %lld!\n",   (long long )smoother);
                    check_error(ERROR_SOLVER_TYPE, __FUNCTION__);
            }
        }

        if ( nu_l[l] < cycle_type ) break;
        else nu_l[l] = 0;
    }

    if ( l > 0 ) goto ForwardSweep;

#if DEBUG_MODE > 0
    printf("### DEBUG: [--End--] %s ...\n", __FUNCTION__);
#endif

}


/***********************************************************************************************/
/**
 * \fn void mgcycle_bdcsr (AMG_data_bdcsr *mgl, AMG_param *param)
 *
 * \brief Solve Ax=b with non-recursive multigrid cycle
 *
 * \param mgl    Pointer to AMG data: AMG_data_bdcsr
 * \param param  Pointer to AMG parameters: AMG_param
 *
 * \author Xiaozhe Hu
 * \date   03/20/2022
 */
void mgcycle_bdcsr (AMG_data_bdcsr  *mgl,
                    AMG_param     *param)
{
    const SHORT prtlvl        = param->print_level;
    const SHORT nl            = mgl[0].num_levels;
    const SHORT smoother      = param->smoother;
    const SHORT cycle_type    = param->cycle_type;
    const SHORT coarse_solver = param->coarse_solver;
  //  const REAL  relax         = param->relaxation;
    INT   steps               = param->presmooth_iter;

    // local variables
    INT nu_l[MAX_AMG_LVL] = {0}, l = 0;
    REAL alpha = 1.0;
    INT i;

#if DEBUG_MODE > 0
    printf("### DEBUG: [-Begin-] %s ...\n", __FUNCTION__);
#endif

#if DEBUG_MODE > 1
    printf("### DEBUG: AMG_level = %lld, ILU_level = %lld\n",   (long long )nl,   (long long )mgl->ILU_levels);
#endif

ForwardSweep:
    while ( l < nl-1 ) {
        nu_l[l]++;
        // pre smoothing
        if ( steps > 0 ) {

            // copy right hand side
            array_cp(mgl[l].b.row, mgl[l].b.val, mgl[l].w.val);
            // copy current solution
            array_cp(mgl[l].x.row, mgl[l].x.val, mgl[l].w.val+mgl[l].b.row);

            // compute residual
            bdcsr_aAxpy(-1.0, &mgl[l].A, mgl[l].x.val, mgl[l].b.val);
            // set zero initial guess
            dvec_set(mgl[l].x.row, &mgl[l].x, 0.0);

            switch ( smoother ) {

                case SMOOTHER_JACOBI:
                    for (i=0; i<steps; i++) smoother_bdcsr_jacobi_jacobi(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                    //for (i=0; i<steps; i++) smoother_bdcsr_jacobi_jacobi(&mgl[l].x, &mgl[l].A, &mgl[l].b, NULL);
                    break;

                case SMOOTHER_GS:
                    for (i=0; i<steps; i++) smoother_bdcsr_fgs_fgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val+2*mgl[l].b.row);
                    break;

                case SMOOTHER_SGS:
                    for (i=0; i<steps; i++){
                        smoother_bdcsr_fgs_sgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val+2*mgl[l].b.row);
                        //smoother_bdcsr_bgs_bgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val+2*mgl[l].b.row);
                    }
                    break;

                case SMOOTHER_JACOBI_GS:
                    for (i=0; i<steps; i++) smoother_bdcsr_jacobi_fgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                    break;

                case SMOOTHER_JACOBI_SGS:
                    for (i=0; i<steps; i++) smoother_bdcsr_jacobi_sgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                    break;

                default:
                    printf("### HAZMATH ERROR: Unknown smoother type %lld!\n",   (long long )smoother);
                    check_error(ERROR_SOLVER_TYPE, __FUNCTION__);
            }

            // update solution
            array_axpy(mgl[l].x.row, 1.0, mgl[l].w.val+mgl[l].b.row, mgl[l].x.val);
            // restore right hand side
            array_cp(mgl[l].b.row, mgl[l].w.val, mgl[l].b.val);

        }

        // form residual r = b - A x
        array_cp(mgl[l].b.row, mgl[l].b.val, mgl[l].w.val);
        bdcsr_aAxpy(-1.0, &mgl[l].A, mgl[l].x.val, mgl[l].w.val);

        // restriction r1 = R*r0
        bdcsr_mxv(&mgl[l].R, mgl[l].w.val, mgl[l+1].b.val);

        // prepare for the next level
        ++l; dvec_set(mgl[l].x.row, &mgl[l].x, 0.0);

    }

    // If AMG only has one level or we have arrived at the coarsest level,
    // call the coarse space solver:
    switch ( coarse_solver ) {

      //#if WITH_SUITESPARSE
        case SOLVER_UMFPACK:
            /* use UMFPACK direct solver on the coarsest level */
            hazmath_solve(&mgl[nl-1].Ac, &mgl[nl-1].b, &mgl[nl-1].x, mgl[nl-1].Numeric, 0);
            break;
	    //#endif

        default: {
            /* use iterative solver on the coarsest level */
            const INT  csize = mgl[nl-1].b.row;
            const INT  cmaxit = MIN(csize*csize, 200); // coarse level iteration number
            const REAL ctol = param->tol; // coarse level tolerance
            if ( bdcsr_pvgmres(&mgl[nl-1].A,&mgl[nl-1].b,&mgl[nl-1].x, NULL,ctol,cmaxit,25,1,0) < 0 ) {
                if ( prtlvl > PRINT_MIN ) {
                    printf("### HAZMATH WARNING: Coarse level solver did not converge!\n");
                    printf("### HAZMATH WARNING: Consider to increase maxit to %lld!\n", 2*  (long long )cmaxit);
                }
            }
        }
    }

    // BackwardSweep:
    while ( l > 0 ) {
        --l;

        // prolongation u = u + alpha*P*e1
        if ( param->coarse_scaling == ON ) {
            dvector PeH, Aeh;
            PeH.row = Aeh.row = mgl[l].b.row;
            PeH.val = mgl[l].w.val + mgl[l].b.row;
            Aeh.val = PeH.val + mgl[l].b.row;

            bdcsr_mxv (&mgl[l].P, mgl[l+1].x.val,  PeH.val);
            bdcsr_mxv (&mgl[l].A, PeH.val, Aeh.val);

            alpha = (array_dotprod (mgl[l].b.row, Aeh.val, mgl[l].w.val))
                  / (array_dotprod (mgl[l].b.row, Aeh.val, Aeh.val));
            alpha = MIN(alpha, 1.0);
            array_axpy (mgl[l].b.row, alpha, PeH.val, mgl[l].x.val);
        }
        else {
            bdcsr_aAxpy(alpha, &mgl[l].P, mgl[l+1].x.val, mgl[l].x.val);
        }

        // post-smoothing
        if ( steps > 0 ) {

            // copy right hand side
            array_cp(mgl[l].b.row, mgl[l].b.val, mgl[l].w.val);
            // copy current solution
            array_cp(mgl[l].x.row, mgl[l].x.val, mgl[l].w.val+mgl[l].b.row);

            // compute residual
            bdcsr_aAxpy(-1.0, &mgl[l].A, mgl[l].x.val, mgl[l].b.val);
            // set zero initial guess
            dvec_set(mgl[l].x.row, &mgl[l].x, 0.0);

            switch ( smoother ) {
                case SMOOTHER_JACOBI:
                    for (i=0; i<steps; i++) smoother_bdcsr_jacobi_jacobi(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                    //for (i=0; i<steps; i++) smoother_bdcsr_jacobi_jacobi(&mgl[l].x, &mgl[l].A, &mgl[l].b, NULL);
                    break;

                case SMOOTHER_GS:
                    for (i=0; i<steps; i++) smoother_bdcsr_bgs_bgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val+2*mgl[l].b.row);
                    break;

                case SMOOTHER_SGS:
                    for (i=0; i<steps; i++){
                        //smoother_bdcsr_fgs_fgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val+2*mgl[l].b.row);
                        smoother_bdcsr_bgs_sgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val+2*mgl[l].b.row);
                    }
                    break;

                case SMOOTHER_JACOBI_GS:
                    for (i=0; i<steps; i++) smoother_bdcsr_jacobi_bgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                    break;

                case SMOOTHER_JACOBI_SGS:
                    for (i=0; i<steps; i++) smoother_bdcsr_jacobi_sgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                    break;

                default:
                    printf("### HAZMATH ERROR: Unknown smoother type %lld!\n",   (long long )smoother);
                    check_error(ERROR_SOLVER_TYPE, __FUNCTION__);
            }

            // update solution
            array_axpy(mgl[l].x.row, 1.0, mgl[l].w.val+mgl[l].b.row, mgl[l].x.val);

            // restore right hand side
            array_cp(mgl[l].b.row, mgl[l].w.val, mgl[l].b.val);

        }

        if ( nu_l[l] < cycle_type ) break;
        else nu_l[l] = 0;
    }

    if ( l > 0 ) goto ForwardSweep;

#if DEBUG_MODE > 0
    printf("### DEBUG: [--End--] %s ...\n", __FUNCTION__);
#endif

}



/***********************************************************************************************/
/**
 * \fn void mgcycle_bdcsr_metric (AMG_data_bdcsr *mgl, AMG_param *param)
 *
 * \brief Solve Ax=b with non-recursive multigrid cycle (for metric AMG only)
 *
 * \param mgl    Pointer to AMG data: AMG_data_bdcsr
 * \param param  Pointer to AMG parameters: AMG_param
 *
 * \author Xiaozhe Hu
 * \date   03/20/2022
 */
void mgcycle_bdcsr_metric(AMG_data_bdcsr  *mgl,
                          AMG_param     *param)
{
    const SHORT prtlvl        = param->print_level;
    const SHORT nl            = mgl[0].num_levels;
    const SHORT smoother      = param->smoother;
    const SHORT cycle_type    = param->cycle_type;
    const SHORT coarse_solver = param->coarse_solver;
  //  const REAL  relax         = param->relaxation;
    INT   steps               = param->presmooth_iter;

    // local variables
    INT nu_l[MAX_AMG_LVL] = {0}, l = 0;
    REAL alpha = 1.0;
    INT i;

    //dvector r_nk, z_nk;

    //if ( mgl[0].A_nk != NULL ) {
    //    dvec_alloc(mgl[0].A_nk->row, &r_nk);
    //    dvec_alloc(mgl[0].A_nk->row, &z_nk);
    //}

#if DEBUG_MODE > 0
    printf("### DEBUG: [-Begin-] %s ...\n", __FUNCTION__);
#endif

#if DEBUG_MODE > 1
    printf("### DEBUG: AMG_level = %lld, ILU_level = %lld\n",   (long long )nl,   (long long )mgl->ILU_levels);
#endif

ForwardSweep:
    while ( l < nl-1 ) {
        nu_l[l]++;
        // pre smoothing
        if ( steps > 0 ) {
            switch ( smoother ) {

                case SMOOTHER_JACOBI:
                    for (i=0; i<steps; i++) smoother_bdcsr_jacobi_jacobi(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                    break;

                case SMOOTHER_GS:
                    for (i=0; i<steps; i++) smoother_bdcsr_fgs_fgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val);
                    break;

                case SMOOTHER_SGS:
                    for (i=0; i<steps; i++){
                        smoother_bdcsr_fgs_fgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val);
                        smoother_bdcsr_bgs_bgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val);
                    }
                    break;

                case SMOOTHER_JACOBI_GS:
                    for (i=0; i<steps; i++) smoother_bdcsr_jacobi_fgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                    break;

                case SMOOTHER_JACOBI_SGS:
                    for (i=0; i<steps; i++) smoother_bdcsr_jacobi_sgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                    break;

                case SMOOTHER_METRIC_ADD:
                    for (i=0; i<steps; i++){
                        if (l == 0){
                            smoother_bdcsr_metric_additive(&mgl[l].x, &mgl[l].A, &mgl[l].b,  mgl[l].A_diag, mgl[l].w.val, mgl[l].interface_dof, mgl[l].A_gamma);
                            //smoother_bdcsr_metric_additive_bsr(&mgl[l].x, &mgl[l].A, &mgl[l].b,  mgl[l].A_diag, mgl[l].w.val, mgl[l].interface_dof, &mgl[l].A_gamma_bsr, mgl[l].A_gamma_diaginv.val);
                        }
                        else {
                            smoother_bdcsr_jacobi_jacobi(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                        }
                    }
                    break;

                case SMOOTHER_METRIC_MUL:
                    for (i=0; i<steps; i++){
                        if (l == 0){
                            //smoother_bdcsr_metric_multiplicative_omega_gamma(&mgl[l].x, &mgl[l].A, &mgl[l].b,  mgl[l].A_diag, mgl[l].w.val, mgl[l].interface_dof, mgl[l].A_gamma);
                            smoother_bdcsr_metric_multiplicative_omega_gamma_bsr(&mgl[l].x, &mgl[l].A, &mgl[l].b,  mgl[l].A_diag, mgl[l].w.val, mgl[l].interface_dof, &mgl[l].A_gamma_bsr, mgl[l].A_gamma_diaginv.val);
                        }
                        else {
                            smoother_bdcsr_fgs_fgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val);
                            //smoother_bdcsr_bgs_bgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val);
                        }
                    }
                    break;

                default:
                    printf("### HAZMATH ERROR: Unknown smoother type %lld!\n",   (long long )smoother);
                    check_error(ERROR_SOLVER_TYPE, __FUNCTION__);
            }
        }


        // extra kernel solve
//         if (mgl[l].A_nk != NULL) {
//
//             //--------------------------------------------
//             // extra kernel solve
//             //--------------------------------------------
//             // form residual r = b - A x
//             array_cp(mgl[l].A.ROW*mgl[l].A.nb, mgl[l].b.val, mgl[l].w.val);
//             dbsr_aAxpy(-1.0,&mgl[l].A, mgl[l].x.val, mgl[l].w.val);
//
//             // r_nk = R_nk*r
//             dcsr_mxv(mgl[l].R_nk, mgl[l].w.val, r_nk.val);
//
//             // z_nk = A_nk^{-1}*r_nk
// #if WITH_UMFPACK // use UMFPACK directly
//             directsolve_HAZ(mgl[l].A_nk, &r_nk, &z_nk, 0);
// #else
//             amg_coarse_itsolver(NULL, mgl[l].A_nk, &r_nk, &z_nk, 1e-12, 0);
// #endif
//
//             // z = z + P_nk*z_nk;
//             dcsr_aAxpy(1.0, mgl[l].P_nk, z_nk.val, mgl[l].x.val);
//         }

        // form residual r = b - A x
        array_cp(mgl[l].b.row, mgl[l].b.val, mgl[l].w.val);
        bdcsr_aAxpy(-1.0, &mgl[l].A, mgl[l].x.val, mgl[l].w.val);

        // restriction r1 = R*r0
        bdcsr_mxv(&mgl[l].R, mgl[l].w.val, mgl[l+1].b.val);

        // prepare for the next level
        ++l; dvec_set(mgl[l].x.row, &mgl[l].x, 0.0);

    }

    // If AMG only has one level or we have arrived at the coarsest level,
    // call the coarse space solver:
    switch ( coarse_solver ) {

      //#if WITH_UMFPACK
        case SOLVER_UMFPACK:
            /* use UMFPACK direct solver on the coarsest level */
            hazmath_solve(&mgl[nl-1].Ac, &mgl[nl-1].b, &mgl[nl-1].x, mgl[nl-1].Numeric, 0);
            break;
	    //#endif

        default: {
            /* use iterative solver on the coarsest level */
            const INT  csize = mgl[nl-1].b.row;
            const INT  cmaxit = MIN(csize*csize, 200); // coarse level iteration number
            const REAL ctol = param->tol; // coarse level tolerance
            if ( bdcsr_pvgmres(&mgl[nl-1].A,&mgl[nl-1].b,&mgl[nl-1].x, NULL,ctol,cmaxit,25,1,0) < 0 ) {
                if ( prtlvl > PRINT_MIN ) {
                    printf("### HAZMATH WARNING: Coarse level solver did not converge!\n");
                    printf("### HAZMATH WARNING: Consider to increase maxit to %lld!\n", 2*  (long long )cmaxit);
                }
            }
        }
    }

    // BackwardSweep:
    while ( l > 0 ) {
        --l;

        // prolongation u = u + alpha*P*e1
        if ( param->coarse_scaling == ON ) {
            dvector PeH, Aeh;
            PeH.row = Aeh.row = mgl[l].b.row;
            PeH.val = mgl[l].w.val + mgl[l].b.row;
            Aeh.val = PeH.val + mgl[l].b.row;

            bdcsr_mxv (&mgl[l].P, mgl[l+1].x.val,  PeH.val);
            bdcsr_mxv (&mgl[l].A, PeH.val, Aeh.val);

            alpha = (array_dotprod (mgl[l].b.row, Aeh.val, mgl[l].w.val))
                  / (array_dotprod (mgl[l].b.row, Aeh.val, Aeh.val));
            alpha = MIN(alpha, 1.0);
            array_axpy (mgl[l].b.row, alpha, PeH.val, mgl[l].x.val);
        }
        else {
            bdcsr_aAxpy(alpha, &mgl[l].P, mgl[l+1].x.val, mgl[l].x.val);
        }

        // extra kernel solve

        // post-smoothing
        if ( steps > 0 ) {
            switch ( smoother ) {
                case SMOOTHER_JACOBI:
                    for (i=0; i<steps; i++) smoother_bdcsr_jacobi_jacobi(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                    break;

                case SMOOTHER_GS:
                    for (i=0; i<steps; i++) smoother_bdcsr_bgs_bgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val);
                    break;

                case SMOOTHER_SGS:
                    for (i=0; i<steps; i++){
                        smoother_bdcsr_fgs_fgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val);
                        smoother_bdcsr_bgs_bgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val);
                    }
                    break;

                case SMOOTHER_JACOBI_GS:
                    for (i=0; i<steps; i++) smoother_bdcsr_jacobi_bgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                    break;

                case SMOOTHER_JACOBI_SGS:
                    for (i=0; i<steps; i++) smoother_bdcsr_jacobi_sgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                    break;

                case SMOOTHER_METRIC_ADD:
                    for (i=0; i<steps; i++){
                        if (l == 0){
                            smoother_bdcsr_metric_additive(&mgl[l].x, &mgl[l].A, &mgl[l].b,  mgl[l].A_diag, mgl[l].w.val, mgl[l].interface_dof, mgl[l].A_gamma);
                            //smoother_bdcsr_metric_additive_bsr(&mgl[l].x, &mgl[l].A, &mgl[l].b,  mgl[l].A_diag, mgl[l].w.val, mgl[l].interface_dof, &mgl[l].A_gamma_bsr, mgl[l].A_gamma_diaginv.val);
                        }
                        else {
                            smoother_bdcsr_jacobi_jacobi(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag);
                        }
                    }
                    break;

                case SMOOTHER_METRIC_MUL:
                    for (i=0; i<steps; i++){
                        if (l == 0){
                            //smoother_bdcsr_metric_multiplicative_gamma_omega(&mgl[l].x, &mgl[l].A, &mgl[l].b,  mgl[l].A_diag, mgl[l].w.val, mgl[l].interface_dof, mgl[l].A_gamma);
                            smoother_bdcsr_metric_multiplicative_gamma_omega_bsr(&mgl[l].x, &mgl[l].A, &mgl[l].b,  mgl[l].A_diag, mgl[l].w.val, mgl[l].interface_dof, &mgl[l].A_gamma_bsr, mgl[l].A_gamma_diaginv.val);
                        }
                        else {
                            //smoother_bdcsr_fgs_fgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val);
                            smoother_bdcsr_bgs_bgs(&mgl[l].x, &mgl[l].A, &mgl[l].b, mgl[l].A_diag, mgl[l].w.val);
                        }
                    }
                    break;

                default:
                    printf("### HAZMATH ERROR: Unknown smoother type %lld!\n",   (long long )smoother);
                    check_error(ERROR_SOLVER_TYPE, __FUNCTION__);
            }
        }

        if ( nu_l[l] < cycle_type ) break;
        else nu_l[l] = 0;
    }

    if ( l > 0 ) goto ForwardSweep;

#if DEBUG_MODE > 0
    printf("### DEBUG: [--End--] %s ...\n", __FUNCTION__);
#endif

}



/***********************************************************************************************/
/**
 * \fn void cascadic_eigen(AMG_data *mgl, AMG_param *param, INT level, INT num_levels)
 *
 * \brief Solve Ax=\lambda x using cascadic multigrid
 *
 * \param mgl         Pointer to AMG_data data
 * \param param       Pointer to AMG parameters
 * \param level       Current level
 * \param num_levels  Total number of levels
 *
 * \author Xiaozhe Hu
 * \date   06/25/2019
 *
 * \note Refer to John Urschel, Xiaozhe Hu, Jinchao Xu, and Ludmil Zikatanov
 *       "A Cascadic Multigrid Algorithm for Computing the Fiedler Vector of Graph Laplacians", 2015.
 *
 */
void cascadic_eigen(AMG_data *mgl,
                    AMG_param *param,
                    INT level,
                    const INT num_eigen)
{

  // local variables
  INT i;

  dvector *b0 = &mgl[level].b,   *e0 = &mgl[level].x;   // fine level b and x
  //dvector *b1 = &mgl[level+1].b, // coarse level b
  dvector *e1 = &mgl[level+1].x; // coarse level x

  dCSRmat *A0 = &mgl[level].A;   // fine level matrix
  dCSRmat *A1 = &mgl[level+1].A; // coarse level matrix

  const INT n0 = A0->row, n1 = A1->row;

  INT nsmooth = pow(2, level-1)*param->postsmooth_iter;

  if ( level < mgl[level].num_levels-1 )
  {

    // coarse grid correction
    cascadic_eigen(mgl, param, level+1, num_eigen);

    // prolongation
    dvec_set(e0->row, e0, 0.0);
    for (i=0; i<num_eigen; i++)
    {
      dcsr_aAxpy(1.0, &mgl[level].P, &(e1->val[i*n1]), &(e0->val[i*n0]));
    }

    // set zero right hand side
    dvec_set(A0->row, b0, 0.0);

    // postsmoothing
    smoother_dcsr_sgs_graph_eigen(e0, A0, b0, nsmooth, num_eigen);

  }
  else // coarsest grid
  {

    // random initial guess
    dvec_rand(num_eigen*A0->row, e0);

    // set zero right hand side
    dvec_set(A0->row, b0, 0.0);

    // solve eigenvalue problem on coarsest grid
    smoother_dcsr_sgs_graph_eigen(e0, A0, b0, 10*A0->row, num_eigen);

  }

}

/*---------------------------------*/
/*--        End of File          --*/
/*---------------------------------*/
