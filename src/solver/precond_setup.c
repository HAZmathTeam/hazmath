/*! \file src/solver/precond_setup.c
 *
 * \brief Set up preconditioners (AMG, fractional AMG, metric AMG, HX, rational
 *        approximation) without solving, and free them. Used by the solvers in
 *        itsolver.c and by haznicsx.
 *
 * \note This was src/haznicsx/helper.c
 */
#include "hazmath.h"

/*---------------------------------*/
/*--      Private Functions      --*/
/*---------------------------------*/

/**
 * \fn inline static REAL16 frac_inv(REAL16 x, void *param)
 * \brief inverse of the
 *
 * \param iter    Number of iterations
 * \param MaxIt   Maximal number of iterations
 * \param relres  Relative residual
 *
 * \author Ana Budisa
 */
inline static REAL16 frac_inv(REAL16 x, REAL16 s1, REAL16 s2, REAL16 alpha, REAL16 beta)
{
  // fprintf(stdout,"\nf-param: s=%Le,t=%Le,alpha=%Le,beta=%Le\n",s1,s2,alpha,beta);
  // fflush(stdout);
  return 1./(alpha*powl(x,s1)+beta*powl(x,s2));
}

/**/

/**
 * \fn static INT amg_setup_by_type(AMG_data *mgl, AMG_param *amgparam)
 * \brief AMG setup chosen by amgparam->AMG_type: SA_AMG, otherwise UA AMG
 *
 * \return  SUCCESS, or a negative error code
 */
static INT amg_setup_by_type(AMG_data *mgl, AMG_param *amgparam)
{
    if (amgparam->AMG_type == SA_AMG) { // Smoothed Aggregation AMG
        if ( amgparam->print_level > PRINT_NONE ) printf("\n Calling SA AMG ...\n");
        return amg_setup_sa(mgl, amgparam);
    }
    // Unsmoothed Aggregation AMG
    if ( amgparam->print_level > PRINT_NONE ) printf("\n Calling UA AMG ...\n");
    return amg_setup_ua(mgl, amgparam);
}

/**
 * \fn static AMG_data *amg_hierarchy(dCSRmat *A, AMG_param *amgparam, INT *status)
 * \brief Copy A to the finest level of a new AMG hierarchy and set it up
 *
 * \note the hierarchy is returned also when the setup fails (*status < 0)
 * \note AMG_type C_AMG: classical AMG, freed with rs_amg_free
 */
static AMG_data *amg_hierarchy(dCSRmat *A, AMG_param *amgparam, INT *status)
{
    AMG_data *mgl = amg_data_create(amgparam->max_levels);
    if (amgparam->AMG_type == C_AMG) {
        mgl[0].b = dvec_create(A->row);
        mgl[0].x = dvec_create(A->col);
        rs_amg_build_hierarchy(mgl, amgparam, A); // copies A
        *status = SUCCESS;
        return mgl;
    }
    mgl[0].A = dcsr_create(A->row, A->col, A->nnz); dcsr_cp(A, &mgl[0].A);
    mgl[0].b = dvec_create(A->row);
    mgl[0].x = dvec_create(A->col);
    *status = amg_setup_by_type(mgl, amgparam);
    return mgl;
}

/**
 * \fn static HX_comp_data *hx_comp_hierarchies(dCSRmat *A, const INT dim,
 *                                              AMG_param *amgparam, INT *status)
 * \brief AMG hierarchies for the diagonal blocks A_kk, k = 0,...,dim-1, of a
 *        vector P1 matrix A: A_kk couples component k with itself
 *
 * \note component k at node j has number j*dim + k
 * \note what was built is returned also when a setup fails (*status < 0)
 *
 * See Kolev and Vassilevski, Parallel auxiliary space AMG for H(curl) problems,
 * J. Comput. Math. 27 (2009), and the H(div) paper, SIAM J. Sci. Comput. 34 (2012).
 */
static HX_comp_data *hx_comp_hierarchies(dCSRmat *A, const INT dim, AMG_param *amgparam, INT *status)
{
    const INT n = A->row/dim;
    INT i, k, l, nnz;

    HX_comp_data *comp = (HX_comp_data*)calloc(1, sizeof(HX_comp_data));
    comp->dim = dim;
    comp->mgl = (AMG_data**)calloc(dim, sizeof(AMG_data*));

    for (k=0; k<dim; ++k) {
        nnz = 0;
        for (i=0; i<n; ++i)
            for (l=A->IA[i*dim+k]; l<A->IA[i*dim+k+1]; ++l)
                if (A->JA[l]%dim == k) nnz++;
        dCSRmat Ak = dcsr_create(n, n, nnz);
        nnz = 0;
        for (i=0; i<n; ++i) {
            for (l=A->IA[i*dim+k]; l<A->IA[i*dim+k+1]; ++l) {
                if (A->JA[l]%dim == k) {
                    Ak.JA[nnz] = A->JA[l]/dim;
                    Ak.val[nnz++] = A->val[l];
                }
            }
            Ak.IA[i+1] = nnz;
        }
        comp->mgl[k] = amg_hierarchy(&Ak, amgparam, status);
        dcsr_free(&Ak);
        if (*status < 0) break;
    }
    return comp;
}

/**
 * \fn static void hx_vector_setup(dCSRmat *A, const INT dim, AMG_param *amgparam,
 *                                 AMG_data **mgl, HX_comp_data **comp, INT *status)
 * \brief AMG for a vector P1 matrix in the HX preconditioners: one hierarchy for
 *        each component, or one for the whole matrix when dim is 1
 */
static void hx_vector_setup(dCSRmat *A, const INT dim, AMG_param *amgparam,
                            AMG_data **mgl, HX_comp_data **comp, INT *status)
{
    if (dim > 1) *comp = hx_comp_hierarchies(A, dim, amgparam, status);
    else *mgl = amg_hierarchy(A, amgparam, status);
}

/**
 * \fn static AMG_param *hx_amg_param(AMG_param *amgparam)
 * \brief Copy of the AMG parameters for the HX preconditioners
 *
 * \note The inner matrices are singular, so the coarsest level always uses CG
 *       with symmetric Gauss-Seidel, never the direct solver.
 */
static AMG_param *hx_amg_param(AMG_param *amgparam)
{
    AMG_param *p = (AMG_param*)malloc(sizeof(AMG_param));
    param_amg_init(p);
    param_amg_cp(amgparam, p);
    p->coarse_solver = SOLVER_CG;
    return p;
}

/**
 * \fn static void precond_set_amg_cycle(precond *pc, const SHORT cycle_type)
 * \brief Choose the function that applies the AMG cycle
 */
static void precond_set_amg_cycle(precond *pc, const SHORT cycle_type)
{
    switch (cycle_type) {

        case AMLI_CYCLE: // AMLI cycle
            pc->fct = precond_amli; break;
        case NL_AMLI_CYCLE: // Nonlinear AMLI
            pc->fct = precond_nl_amli; break;
        case ADD_CYCLE: // additive cycle
            pc->fct = precond_amg_add; break;
        default: // V,W-Cycle
            pc->fct = precond_amg; break;

    }
}

/*---------------------------------*/
/*--      Public Functions      --*/
/*---------------------------------*/


/**
 * \brief Set up the AMG preconditioner for A (copied); free it with free_precond_amg
 *
 * \author Ana Budisa
 */
precond* create_precond_amg(dCSRmat *A, AMG_param *amgparam)
{

    precond *pc = (precond*)calloc(1, sizeof(precond));

    precond_data *pcdata = (precond_data*)calloc(1, sizeof(precond_data));

    const INT nnz = A->nnz, m = A->row, n = A->col;
    INT      status = SUCCESS;
    REAL     setup_start, setup_end;
    pc->setup_time = 0.;
    get_time(&setup_start);

    AMG_data *mgl = amg_data_create(amgparam->max_levels);
    mgl[0].A = dcsr_create(m,n,nnz); dcsr_cp(A, &mgl[0].A);
    mgl[0].b = dvec_create(n); mgl[0].x = dvec_create(n);

    // setup AMG
    status = amg_setup_by_type(mgl, amgparam);

    if (status < 0) {
        printf("\n In function create_precond: AMG data failed to set up \n");
        amg_data_free(mgl, amgparam);
        free(mgl);
        free(pcdata);
        free(pc);
        return NULL;
    }

    /*// custom smoother
    smoother_matvec *smmv = smoother_matvec_alloc(1);
    smmv->type = amgparam->smoother; // there is no smoother_type, its smoother only;
    if(amgparam->smoother_function) {
        smmv->fct = amgparam->smoother_function;
    }
    mgl->wdata = smmv; */

    // setup preconditioner
    param_amg_to_prec(pcdata, amgparam);
    pcdata->max_levels = mgl[0].num_levels;
    pcdata->mgl_data = mgl;

    pc->data = pcdata;
    precond_set_amg_cycle(pc, amgparam->cycle_type);
    get_time(&setup_end);
    pc->setup_time = setup_end - setup_start;

    return pc;
}

/**
 * \brief Set up the fractional AMG preconditioner for A with mass matrix M (copied);
 *        free it with free_precond_amg
 *
 * \author Ana Budisa
 */
precond* create_precond_famg(dCSRmat *A, dCSRmat *M, AMG_param *amgparam)
{

    precond *pc = (precond*)calloc(1, sizeof(precond));

    precond_data *pcdata = (precond_data*)calloc(1, sizeof(precond_data));

    const INT nnz = A->nnz, m = A->row, n = A->col, nnz_M = M->nnz;
    short prtlvl = amgparam->print_level;
    INT status = SUCCESS;
    REAL setup_start, setup_end;
    pc->setup_time = 0.;
    get_time(&setup_start);

    AMG_data *mgl = amg_data_create(amgparam->max_levels);
    mgl[0].A = dcsr_create(m, n, nnz); dcsr_cp(A, &mgl[0].A);
    mgl[0].M = dcsr_create(m, n, nnz_M); dcsr_cp(M, &mgl[0].M);
    mgl[0].b = dvec_create(n); mgl[0].x = dvec_create(n);

    // setup AMG
    switch (amgparam->AMG_type) {

        case UA_AMG: // Unsmoothed Aggregation AMG
            if ( prtlvl > PRINT_NONE ) printf("\n Calling UA FAMG ...\n");
            status = famg_setup_ua(mgl, amgparam);
        break;

        case SA_AMG: // Smoothed Aggregation AMG setup
            if ( prtlvl > PRINT_NONE ) printf("\n Calling SA FAMG ...\n");
            status = famg_setup_sa(mgl, amgparam);
        break;

        default: // Unsmoothed Aggregation AMG
            if ( prtlvl > PRINT_NONE ) printf("\n Calling UA FAMG ...\n");
            status = famg_setup_ua(mgl, amgparam);
        break;

    }

    if (status < 0) {
        printf("\n In function create_precond: FAMG data failed to set up \n");
        amg_data_free(mgl, amgparam);
        free(mgl);
        free(pcdata);
        free(pc);
        return NULL;
    }

    // setup preconditioner
    param_amg_to_prec(pcdata, amgparam);
    pcdata->max_levels = mgl[0].num_levels;
    pcdata->mgl_data = mgl;

    pc->data = pcdata;
    switch (amgparam->cycle_type) {

        case V_CYCLE:
            pc->fct = precond_famg; break;
        case W_CYCLE:
            pc->fct = precond_famg; break;
        case AMLI_CYCLE:
            pc->fct = precond_famli; break;
        case ADD_CYCLE:
            pc->fct = precond_famg_add; break;
        default:
            pc->fct = precond_famg; break;

    }
    get_time(&setup_end);
    pc->setup_time = setup_end - setup_start;

    return pc;
}


/**
 * \brief Set up the rational approximation preconditioner; free it with free_precond_ra
 *
 * \author Ana Budisa
 */
precond* create_precond_ra(dCSRmat *A,
                           dCSRmat *M,
                           REAL s_frac_power,
                           REAL t_frac_power,
                           REAL alpha,
                           REAL beta,
                           REAL scaling_a,
                           REAL scaling_m,
			   REAL ra_tol,
                           AMG_param *amgparam)
{
    precond *pc = (precond*)calloc(1, sizeof(precond));

    precond_ra_data *pcdata = (precond_ra_data*)calloc(1, sizeof(precond_ra_data));

    const SHORT prtlvl = amgparam->print_level;
    const SHORT max_levels = amgparam->max_levels;
    const INT m = A->row, n = A->col, nnz = A->nnz, nnz_M = M->nnz;
    INT status = SUCCESS;
    INT i, j;
    REAL setup_start, setup_end;
    pc->setup_time = 0.;
    get_time(&setup_start);
    //------------------------------------------------
    // compute the rational approximation
    //------------------------------------------------
    // scaling parameters for rational approximation
    REAL scaled_alpha = alpha, scaled_beta = beta;
    // scale alpha = alpha*sa^(-s)*sm^(s-1)
    scaled_alpha = alpha*pow(scaling_a, -s_frac_power)*pow(scaling_m, s_frac_power-1.);
    // scale beta = beta*sa^(-t)*sm^(t-1)
    scaled_beta  = beta*pow(scaling_a, -t_frac_power)*pow(scaling_m, t_frac_power-1.);

    /* Get interpolation points and function values */
    // parameters used in the function - dividing with the larger coefficient
    REAL16 func_param[4];
    func_param[0] = (REAL16)s_frac_power;
    func_param[1] = (REAL16)t_frac_power;
    if (scaled_alpha > scaled_beta)
    {
      func_param[2] = 1.;
      func_param[3] = (REAL16)scaled_beta/scaled_alpha;
    }
    else
    {
      func_param[2] = (REAL16)scaled_alpha/scaled_beta;
      func_param[3] = 1.;
    }

    // get points and function values first
    INT numval = (1<<14)+1;  // initial number of points on the interval [x_min, x_max]
    REAL xmin_in = 0.e0, xmax_in = 1.e0;  // interval for x
    REAL16 **zf = set_f_values(frac_inv, func_param[0], func_param[1], func_param[2], func_param[3], &numval, \
                               xmin_in, xmax_in, 0);

    /* AAA algorithm for the rational approximation */
    // parameters used in the AAA algorithm
    INT mmax_in = 50;  // maximal final number of pole + 1
    REAL16 AAA_tol = fmax(ra_tol, powl(2e0,-40e0));  // tolerance of the AAA algorithm
    INT k = -22; // k is the number of nodes in the final interpolation after tolerance is achieved or mmax is reached.
    INT print_level = 0; // print level for AAA
    // output of the AAA algorithm.  It contains residues (Re + Im), poles (Re + Im), nodes, weights, function values
    REAL **rpnwf = malloc(7 * sizeof(REAL *));

    // compute the rational approximation using AAA algorithms
    REAL err_max=get_rpzwf(numval, zf[0], zf[1], rpnwf, &mmax_in, &k, AAA_tol, print_level);
    if(rpnwf[0] == NULL) { // e.g. libhazmath built without LAPACK
      fprintf(stderr,"\nUnsuccessful AAA computation of rational approximation\n");
      fflush(stderr);
      free(rpnwf);
      free(zf[0]); free(zf[1]); free(zf);
      free(pcdata); free(pc);
      return 0;
    }
    if (prtlvl > PRINT_NONE)
      printf(" HAZ ---- Rational approx error in interp points: %.16e\n", err_max);

    // assign poles and residues
    REAL drop_tol = powl(2e0,-40e0);
    INT ii; // skip first residue

    REAL *polesr = malloc((k-1) * sizeof(REAL));
    REAL *polesi = malloc((k-1) * sizeof(REAL));
    REAL *resr = malloc(k * sizeof(REAL));
    REAL *resi = malloc(k * sizeof(REAL));

    /* filter poles and residues smaller than some tolerance */
    // Note: free residual is always only real! also, it's always saved to preserve the numbering (N poles, N+1 residues)
    ii=1;
    resi[0] = 0.;
    if(fabs(rpnwf[0][0]) < drop_tol) resr[0] = 0.; else resr[0] = rpnwf[0][0];

    for(i = 1; i < k; ++i) {
        if((fabs(rpnwf[0][i]) < drop_tol) && (fabs(rpnwf[1][i]) < drop_tol)) {
            // Case 1: remove poles and residues where abs(res) < tol
            /* fprintf(stderr,"\n%%%%%% *** HAZMATH WARNING*** Pole number reduced in function=%s \n", \ */
            /*         __FUNCTION__);fflush(stdout); */
            /* fprintf(stdout,"%%%%%%  Removing pole[%d] = %.8e + %.8e i \t residue[%d] = %.8e + %.8e i\n", \ */
	    /*             i-1, rpnwf[2][i-1], rpnwf[3][i-1], i, rpnwf[0][i], rpnwf[1][i]); */
	    /*     fflush(stdout); */
        }
        else if((fabs(rpnwf[0][i]) > drop_tol) && (fabs(rpnwf[3][i-1]) < drop_tol)) {
            // Case 2: only real residues and poles (Note: if Im(pole) = 0, then Im(res) = 0.)
            resr[ii] = rpnwf[0][i]; resi[ii] = 0.; polesi[ii-1] = 0.;
            if(fabs(rpnwf[2][i-1]) < drop_tol) polesr[ii-1] = 0.; else polesr[ii-1] = rpnwf[2][i-1];
            ii++;
        }
        else {
            // Case 3: there is at least one pair of complex conjugate poles
            // Note: only save one pole per pair -- check if it is already saved: (not the best search ever but ehh)
            for(j = 0; j < ii-1; ++j) {
                if((fabs(polesr[j] - rpnwf[2][i-1]) < drop_tol) && (fabs(polesi[j] - rpnwf[3][i-1]) < drop_tol)) break;
            }
            // if we found it, skip it
            if(j < ii-1) {
                /* fprintf(stderr,"\n%%%%%% *** HAZMATH WARNING*** Pole number reduced in function=%s \n", \ */
                /*     __FUNCTION__);fflush(stdout); */
                /* fprintf(stdout,"%%%%%%  Removing pole[%d] = %.8e + %.8e i \t residue[%d] = %.8e + %.8e i\n", \ */
                /*         i-1, rpnwf[2][i-1], rpnwf[3][i-1], i, rpnwf[0][i], rpnwf[1][i]); */
                /* fflush(stdout); */
            }
            else {
                polesi[ii-1] = rpnwf[3][i-1]; // this should be always > drop_tol in Case 3
                if(fabs(rpnwf[0][i]) > drop_tol) resr[ii] = rpnwf[0][i]; else resr[ii] = 0.;
                if(fabs(rpnwf[1][i]) > drop_tol) resi[ii] = rpnwf[1][i]; else resi[ii] = 0.;
                if(fabs(rpnwf[2][i-1]) > drop_tol) polesr[ii-1] = rpnwf[2][i-1]; else polesr[ii-1] = 0.;
                ii++;
            }
        }
    }
    // new number of poles+1
    if(k>ii){
      fprintf(stderr,"\n%%%%%% *** HAZMATH WARNING*** Pole/residues number reduced in function=%s (%lld out of %lld residues dropped)",__FUNCTION__,(long long )(k-ii),(long long )k);fflush(stdout);    
      k = ii;
    }
    // the easiest way seems to first save real part and then imag part
    pcdata->residues = dvec_create_p(2*k);
    pcdata->poles = dvec_create_p(2*(k-1));

    // copy and append in pcdata
    array_cp(k, resr, pcdata->residues->val);
    array_cp(k, resi, &(pcdata->residues->val[k]));
    array_cp(k-1, polesr, pcdata->poles->val);
    array_cp(k-1, polesi, &(pcdata->poles->val[k-1]));

     // print poles, residues
    if(prtlvl > 1){
        printf("Poles:\n");
        for(i = 0; i < k-1; ++i) {
            printf("pole[%lld] = %.10e + %.10e i\n", (long long )i, pcdata->poles->val[i], pcdata->poles->val[k-1+i]);
        }
        printf("\n");
        printf("Residues:\n");
        for(i = 0; i < k; ++i) {
            printf("res[%lld] = %.10e + %.10e i\n", (long long )i, pcdata->residues->val[i], pcdata->residues->val[k+i]);
        }
        printf("\n");
    }

    /* --------------------------------------------- */
    // scaling stiffness matrix
    pcdata->scaled_A = dcsr_create_p(m, n, nnz);
    dcsr_cp(A, pcdata->scaled_A);
    dcsr_axm(pcdata->scaled_A, scaling_a);

    // scaling mass matrix
    pcdata->scaled_M = dcsr_create_p(m, n, nnz_M);
    dcsr_cp(M, pcdata->scaled_M);
    dcsr_axm(pcdata->scaled_M, scaling_m);

    // get diagonal entries of the scaled mass matrix
    pcdata->diag_scaled_M = dvec_create_p(n);
    dcsr_getdiag(0, pcdata->scaled_M, pcdata->diag_scaled_M);

    //------------------------------------------------
    // Set up all AMG for shifted laplacians
    //------------------------------------------------
    INT npoles = k - 1;
    pcdata->mgl = (AMG_data **)calloc(npoles, sizeof(AMG_data *));
    
    // assemble amg data for all shifted laplacians:
    // (scaling_a*A - poles[i] * scaling_m*M)
    // NOTE: ONLY REAL PART USED HERE.
    // Also, I didn't distinguish between zero and nonzero poles because
    // some pole can have only imag part nonzero (so it's still needed in the solve).
    // moved this here as it is needed as backup --ana & ltz1
    pcdata->amgparam = (AMG_param*)malloc(sizeof(AMG_param));
    param_amg_init(pcdata->amgparam);
    param_amg_cp(amgparam, pcdata->amgparam);
    // now pcdata->amg_param is all set and is used as a parameters reset everytime a pole is changed;
    for(i = 0; i < npoles; ++i) {
      //fprintf(stdout,"\nAMG for pole %d\n", i);
      pcdata->mgl[i] = amg_data_create(max_levels);
      // dcsr_add allocates the sum
      dcsr_add(A, scaling_a, M, -pcdata->poles->val[i]*scaling_m, &(pcdata->mgl[i][0].A));
      pcdata->mgl[i][0].b = dvec_create(n);
      pcdata->mgl[i][0].x = dvec_create(n);
      
      switch (amgparam->AMG_type) {
	
      case UA_AMG: // Unsmoothed Aggregation AMG
        if ( prtlvl > PRINT_NONE ) fprintf(stdout,"\n Calling UA AMG ...\n");
        status = amg_setup_ua(pcdata->mgl[i], amgparam);
        break;
	
      case SA_AMG: // Smoothed Aggregation AMG
        if ( prtlvl > PRINT_NONE ) fprintf(stdout,"\n Calling SA AMG ...\n");
        status = amg_setup_sa(pcdata->mgl[i], amgparam);
        break;
	
      default: // UA AMG
        if ( prtlvl > PRINT_NONE ) fprintf(stdout,"\n Calling UA AMG ...\n");
        status = amg_setup_ua(pcdata->mgl[i], amgparam);
        break;
	
      }

      if(status < 0)
	  {
	    fprintf(stdout,"Unsuccessful AMG setup at pole %lld with status = %lld\n", (long long )i, (long long )status);
	    // free what has been built so far (mgl[j] for j > i are still NULL)
	    precond_ra_data_free(pcdata);
	    free(pcdata); free(pc);
	    free(resr); free(resi); free(polesr); free(polesi);
	    free(rpnwf[0]); free(rpnwf);
	    free(zf[0]); free(zf[1]); free(zf);
	    return 0;
	  }
      // for a new pole, we copy the amg_param back
      // We keep all poles to have the same amgparams
      // actually here we can just copy the amgparam->strong_coupled; but this is safer.
      param_amg_cp(pcdata->amgparam, amgparam);
    }
    // when we exit here, the amgparam should be the same as before starting the pole loop;
    //------------------------------------------------
    // amgparams for precond_data was setup earlier.
    //------------------------------------------------

    // save scaled alpha and beta
    pcdata->scaled_alpha = scaled_alpha;
    pcdata->scaled_beta = scaled_beta;
    pcdata->s_power = s_frac_power;
    pcdata->t_power = t_frac_power;

    pc->data = pcdata;
    pc->fct = precond_ra_fenics;
    get_time(&setup_end);
    pc->setup_time = setup_end - setup_start;

    // clean
    free(resr); free(resi); free(polesr); free(polesi);
    // get_rpzwf allocates one block, rpnwf[0]; rpnwf[1..6] point into it
    if (rpnwf) { free(rpnwf[0]); free(rpnwf); }
    // sample points and values from set_f_values
    free(zf[0]); free(zf[1]); free(zf);

    return pc;
}

/**
 * \fn precond* precond_hxcurl_setup(dCSRmat *Acurl, dCSRmat *Pcurl, dCSRmat *Grad,
 *                                   SHORT prectype, SHORT smooth_iter, AMG_param *amgparam)
 *
 * \brief Set up the HX preconditioner for H(curl)
 *
 * \param Acurl        Pointer to the matrix (copied)
 * \param Pcurl        Pointer to the interpolation from vector P1 (copied);
 *                     component k at node j is column j*dim + k
 * \param Grad         Pointer to the discrete gradient (copied)
 * \param prectype     PREC_HX_CURL_M: multiplicative; otherwise additive
 * \param smooth_iter  Number of smoothing steps
 * \param amgparam     Pointer to the AMG parameters (not changed); coarse_solver is
 *                     not used, see hx_amg_param
 *
 * \return  Preconditioner, freed with free_precond_hxcurl; NULL if the AMG setup fails
 *
 * \author Ana Budisa
 */
precond* precond_hxcurl_setup(dCSRmat *Acurl,
                              dCSRmat *Pcurl,
                              dCSRmat *Grad,
                              SHORT prectype,
                              SHORT smooth_iter,
                              AMG_param *amgparam)
{
    INT status = SUCCESS;
    REAL setup_start, setup_end;
    get_time(&setup_start);

    // what is built is recorded in pcdata at once, so that a failed setup
    // can free it
    precond *pc = (precond*)calloc(1, sizeof(precond));
    HX_curl_data *pcdata = (HX_curl_data*)calloc(1, sizeof(HX_curl_data));
    pc->data = pcdata;

    // its own copy of the parameters
    AMG_param *amgparam2 = hx_amg_param(amgparam);
    pcdata->amgparam_vgrad = amgparam2;
    pcdata->amgparam_grad = amgparam2;

    /*------------------------*/
    /* setup vector Laplacian */
    /*------------------------*/
    pcdata->Pt_curl = (dCSRmat*)calloc(1, sizeof(dCSRmat));
    dcsr_trans(Pcurl, pcdata->Pt_curl);
    pcdata->A_vgrad = (dCSRmat*)calloc(1, sizeof(dCSRmat));
    dcsr_rap(pcdata->Pt_curl, Acurl, Pcurl, pcdata->A_vgrad);

    // number of components
    const INT dim = (Grad->col > 0 && Pcurl->col%Grad->col == 0) ? Pcurl->col/Grad->col : 1;
    hx_vector_setup(pcdata->A_vgrad, dim, amgparam2,
                    &pcdata->mgl_vgrad, &pcdata->comp_vgrad, &status);
    if (status < 0) {
        fprintf(stdout,"Unsuccessful AMG setup for vector Laplacian with status = %lld\n", (long long )status);
        free_precond_hxcurl(pc);
        return NULL;
    }

    /*------------------------*/
    /* setup scalar Laplacian */
    /*------------------------*/
    pcdata->Gradt = (dCSRmat*)calloc(1, sizeof(dCSRmat));
    dcsr_trans(Grad, pcdata->Gradt);
    pcdata->A_grad = (dCSRmat*)calloc(1, sizeof(dCSRmat));
    dcsr_rap(pcdata->Gradt, Acurl, Grad, pcdata->A_grad);

    pcdata->mgl_grad = amg_hierarchy(pcdata->A_grad, amgparam2, &status);
    if (status < 0) {
        fprintf(stdout,"Unsuccessful AMG setup for scalar Laplacian with status = %lld\n", (long long )status);
        free_precond_hxcurl(pc);
        return NULL;
    }

    /*------------------------*/
    // setup preconditioner
    pcdata->smooth_type = 1;
    pcdata->smooth_iter = smooth_iter;

    pcdata->A = dcsr_create_p(Acurl->row, Acurl->col, Acurl->nnz); dcsr_cp(Acurl, pcdata->A);
    pcdata->P_curl = dcsr_create_p(Pcurl->row, Pcurl->col, Pcurl->nnz); dcsr_cp(Pcurl, pcdata->P_curl);
    pcdata->Grad = dcsr_create_p(Grad->row, Grad->col, Grad->nnz); dcsr_cp(Grad, pcdata->Grad);

    pcdata->backup_r = (REAL*)calloc(Acurl->row, sizeof(REAL));
    pcdata->w = (REAL*)calloc(Acurl->row, sizeof(REAL));

    pc->fct = (prectype == PREC_HX_CURL_M) ? precond_hx_curl_multiplicative
                                           : precond_hx_curl_additive;

    get_time(&setup_end);
    pc->setup_time = setup_end - setup_start;

    return pc;
}

/**
 * \brief precond_hxcurl_setup with one smoothing step.
 *
 * \author Ana Budisa
 */
precond* create_precond_hxcurl(dCSRmat *Acurl,
                               dCSRmat *Pcurl,
                               dCSRmat *Grad,
                               SHORT prectype,
                               AMG_param *amgparam)
{
    // the HX apply functions use V/W-cycles (mgcycle) only
    if (amgparam->cycle_type == AMLI_CYCLE) {
        fprintf(stderr, "%s: the AMLI cycle is not supported by the HX preconditioners\n", __FUNCTION__);
        return NULL;
    }
    return precond_hxcurl_setup(Acurl, Pcurl, Grad, prectype, 1, amgparam);
}

/**
 * \fn precond* precond_hxdiv_setup(dCSRmat *Adiv, dCSRmat *P_div, dCSRmat *Curl, dCSRmat *P_curl,
 *                                  SHORT prectype, SHORT smooth_iter, AMG_param *amgparam)
 *
 * \brief Set up the HX preconditioner for H(div), in 3D and in 2D
 *
 * \param Adiv         Pointer to the matrix (copied)
 * \param P_div        Pointer to the interpolation from vector P1 to H(div) (copied);
 *                     component k at node j is column j*dim + k, also in P_curl
 * \param Curl         Pointer to the discrete curl (copied)
 * \param P_curl       Pointer to the interpolation from vector P1 to H(curl) (copied); NULL in 2D
 * \param prectype     PREC_HX_DIV_M: multiplicative; otherwise additive
 * \param smooth_iter  Number of smoothing steps
 * \param amgparam     Pointer to the AMG parameters (not changed); coarse_solver is
 *                     not used, see hx_amg_param
 *
 * \return  Preconditioner, freed with free_precond_hxdiv; NULL if the AMG setup fails
 *
 * \author Ana Budisa
 */
precond* precond_hxdiv_setup(dCSRmat *Adiv,
                             dCSRmat *P_div,
                             dCSRmat *Curl,
                             dCSRmat *P_curl,
                             SHORT prectype,
                             SHORT smooth_iter,
                             AMG_param *amgparam)
{
    INT status = SUCCESS;
    INT nw = Adiv->row; // size of the work space
    REAL setup_start, setup_end;
    get_time(&setup_start);

    // what is built is recorded in pcdata at once, so that a failed setup
    // can free it
    precond *pc = (precond*)calloc(1, sizeof(precond));
    HX_div_data *pcdata = (HX_div_data*)calloc(1, sizeof(HX_div_data));
    pc->data = pcdata;

    // its own copy of the parameters
    AMG_param *amgparam2 = hx_amg_param(amgparam);
    pcdata->amgparam_curlgrad = amgparam2;
    pcdata->amgparam_divgrad = amgparam2;
    pcdata->amgparam_grad = amgparam2;

    // number of components
    INT dim = 1;
    if (P_curl) { if (P_div->col%3 == 0) dim = 3; }
    else if (Curl->col > 0 && P_div->col%Curl->col == 0) dim = P_div->col/Curl->col;

    pcdata->Pt_div = (dCSRmat*)calloc(1, sizeof(dCSRmat));
    dcsr_trans(P_div, pcdata->Pt_div);
    pcdata->Curlt = (dCSRmat*)calloc(1, sizeof(dCSRmat));
    dcsr_trans(Curl, pcdata->Curlt);
    pcdata->A_divgrad = (dCSRmat*)calloc(1, sizeof(dCSRmat));
    dcsr_rap(pcdata->Pt_div, Adiv, P_div, pcdata->A_divgrad);

    if (P_curl == NULL) // 2D: scalar Laplacian
    {
        pcdata->A_grad = (dCSRmat*)calloc(1, sizeof(dCSRmat));
        dcsr_rap(pcdata->Curlt, Adiv, Curl, pcdata->A_grad);
        pcdata->mgl_grad = amg_hierarchy(pcdata->A_grad, amgparam2, &status);
    }
    else // 3D: vector Laplacian of the curl part
    {
        pcdata->Pt_curl = (dCSRmat*)calloc(1, sizeof(dCSRmat));
        dcsr_trans(P_curl, pcdata->Pt_curl);
        pcdata->A_curl = (dCSRmat*)calloc(1, sizeof(dCSRmat));
        dcsr_rap(pcdata->Curlt, Adiv, Curl, pcdata->A_curl);
        pcdata->A_curlgrad = (dCSRmat*)calloc(1, sizeof(dCSRmat));
        dcsr_rap(pcdata->Pt_curl, pcdata->A_curl, P_curl, pcdata->A_curlgrad);
        hx_vector_setup(pcdata->A_curlgrad, dim, amgparam2,
                        &pcdata->mgl_curlgrad, &pcdata->comp_curlgrad, &status);
        nw += 2*pcdata->A_curl->row;
    }
    if (status < 0) {
        fprintf(stdout,"Unsuccessful AMG setup for %s Laplacian with status = %lld\n",
                P_curl ? "curlgrad" : "grad", (long long )status);
        free_precond_hxdiv(pc);
        return NULL;
    }

    // vector Laplacian of the div part
    hx_vector_setup(pcdata->A_divgrad, dim, amgparam2,
                    &pcdata->mgl_divgrad, &pcdata->comp_divgrad, &status);
    if (status < 0) {
        fprintf(stdout,"Unsuccessful AMG setup for divgrad Laplacian with status = %lld\n", (long long )status);
        free_precond_hxdiv(pc);
        return NULL;
    }

    /*------------------------*/
    // setup preconditioner
    pcdata->smooth_type = 1;
    pcdata->smooth_iter = smooth_iter;

    pcdata->A = dcsr_create_p(Adiv->row, Adiv->col, Adiv->nnz); dcsr_cp(Adiv, pcdata->A);
    pcdata->P_div = dcsr_create_p(P_div->row, P_div->col, P_div->nnz); dcsr_cp(P_div, pcdata->P_div);
    pcdata->Curl = dcsr_create_p(Curl->row, Curl->col, Curl->nnz); dcsr_cp(Curl, pcdata->Curl);
    if (P_curl) {
        pcdata->P_curl = dcsr_create_p(P_curl->row, P_curl->col, P_curl->nnz);
        dcsr_cp(P_curl, pcdata->P_curl);
    }

    pcdata->backup_r = (REAL*)calloc(Adiv->row, sizeof(REAL));
    pcdata->w = (REAL*)calloc(nw, sizeof(REAL));

    if (P_curl == NULL) // 2D
        pc->fct = (prectype == PREC_HX_DIV_M) ? precond_hx_div_multiplicative_2D
                                              : precond_hx_div_additive_2D;
    else // 3D
        pc->fct = (prectype == PREC_HX_DIV_M) ? precond_hx_div_multiplicative
                                              : precond_hx_div_additive;

    get_time(&setup_end);
    pc->setup_time = setup_end - setup_start;

    return pc;
}

/**
 * \brief precond_hxdiv_setup with one smoothing step.
 *
 * \author Ana Budisa
 */
precond* create_precond_hxdiv_3D(dCSRmat *Adiv,
                                 dCSRmat *P_div,
                                 dCSRmat *Curl,
                                 dCSRmat *P_curl,
                                 SHORT prectype,
                                 AMG_param *amgparam)
{
    // the HX apply functions use V/W-cycles (mgcycle) only
    if (amgparam->cycle_type == AMLI_CYCLE) {
        fprintf(stderr, "%s: the AMLI cycle is not supported by the HX preconditioners\n", __FUNCTION__);
        return NULL;
    }
    return precond_hxdiv_setup(Adiv, P_div, Curl, P_curl, prectype, 1, amgparam);
}

/**
 * \brief As create_precond_hxdiv_3D, for 2D problems (no P_curl)
 *
 * \author Ana Budisa
 */
precond* create_precond_hxdiv_2D(dCSRmat *Adiv,
                                 dCSRmat *P_div,
                                 dCSRmat *Curl,
                                 SHORT prectype,
                                 AMG_param *amgparam)
{
    // the HX apply functions use V/W-cycles (mgcycle) only
    if (amgparam->cycle_type == AMLI_CYCLE) {
        fprintf(stderr, "%s: the AMLI cycle is not supported by the HX preconditioners\n", __FUNCTION__);
        return NULL;
    }
    return precond_hxdiv_setup(Adiv, P_div, Curl, NULL, prectype, 1, amgparam);
}

/* Free a whole preconditioner made by create_precond_amg, create_precond_famg
 * or create_precond_metric_amg_dcsr with the parameters amgparam, the
 * preconditioner itself included. For the AMLI cycle, this also frees
 * amgparam->amli_coef, which the setup computes. */
void free_precond_amg(precond *pc, AMG_param *amgparam)
{
    if (pc == NULL) return;
    precond_data *pcdata = (precond_data*)pc->data;
    if (pcdata) {
        amg_data_free(pcdata->mgl_data, amgparam);
        free(pcdata->mgl_data);
        free(pcdata->amli_coef); // copy made by param_amg_to_prec
        free(pcdata->A); // metric AMG: from dcsr_create_p and dvec_create_p,
        free(pcdata->r); // one allocation each
        free(pcdata);
    }
    free(pc);
}

/**
 * \brief Free a whole preconditioner made by create_precond_hxcurl, the
 * preconditioner itself included.
 *
 * \author Ana Budisa
 */
void free_precond_hxcurl(precond *pc)
{
    if (pc == NULL) return;
    if (pc->data) {
        HX_curl_data_free((HX_curl_data*)pc->data, TRUE);
        free(pc->data);
    }
    free(pc);
}

/**
 * \brief Free a whole preconditioner made by create_precond_hxdiv_3D or
 * create_precond_hxdiv_2D, the preconditioner itself included.
 *
 * \author Ana Budisa
 */
void free_precond_hxdiv(precond *pc)
{
    if (pc == NULL) return;
    if (pc->data) {
        HX_div_data_free((HX_div_data*)pc->data, TRUE);
        free(pc->data);
    }
    free(pc);
}

/**
 * \brief Free a whole preconditioner made by create_precond_ra, the
 * preconditioner itself included.
 *
 * \author Ana Budisa
 */
void free_precond_ra(precond *pc)
{
    if (pc == NULL) return;
    if (pc->data) {
        precond_ra_data_free((precond_ra_data*)pc->data);
        free(pc->data);
    }
    free(pc);
}

/**
 * \brief Set up the metric AMG preconditioner for A (copied), with Schwarz blocks
 *        around the interface dofs; free it with free_precond_amg
 *
 * \author Ana Budisa
 */
precond* create_precond_metric_amg_dcsr(dCSRmat *A,
                                        ivector *interface_dofs,
                                        AMG_param *amgparam)
{
    precond *pc = (precond*)calloc(1, sizeof(precond));
    precond_data *precdata = (precond_data*)calloc(1, sizeof(precond_data));

    //! parameters
    const SHORT max_levels = amgparam->max_levels;
    const SHORT prtlvl = amgparam->print_level;
    const INT nnz = A->nnz, nrow = A->row, ncol = A->col;
    INT status = SUCCESS;

    REAL setup_start, setup_end;
    pc->setup_time = 0.;
    get_time(&setup_start);

    //--------------------------------------------------------------
    // Part 2: set up the AMG
    //--------------------------------------------------------------
    // data of AMG
    AMG_data *mgl = amg_data_create(max_levels);

    // initialize A, b, x for mgl[0]
    dcsr_alloc(nrow, ncol, nnz, &(mgl[0].A));
    dcsr_cp(A, &(mgl[0].A));
    mgl[0].b = dvec_create(nrow);
    mgl[0].x = dvec_create(ncol);

    //--------------------------------------------------------------
    // Part 2.5: make interface solver (direct or schwarz)
    //--------------------------------------------------------------

    // the block matrices of the Schwarz smoother are not kept: with
    // overlapping blocks they need more memory than their factors
    const SHORT free_blocks = amgparam->Schwarz_free_blocks;
    amgparam->Schwarz_free_blocks = 1;

    // set up the AMG part
    status = amg_setup_by_type(mgl, amgparam);
    if(status < 0) {
        amgparam->Schwarz_free_blocks = free_blocks;
        fprintf(stdout,"Unsuccessful AMG setup n function create_precond_metric_amg_dcsr with status = %lld\n", (long long )status);
        amg_data_free(mgl, amgparam);
        free(mgl);
        free(precdata);
        free(pc);
        return NULL;
    }

    // The AMG setup above makes the Schwarz smoother of the finest level with
    // blocks around a MIS of all dofs. Replace it by blocks around the
    // interface dofs (global indexing), if there are any; the dofs that are in
    // none of these blocks become blocks of size 1. This has to be after the
    // AMG setup, which would overwrite it.
    if(interface_dofs && interface_dofs->row > 0 && mgl[0].num_levels > 1 && mgl[0].Schwarz_levels > 0) {
        Schwarz_param schwarz_param;
        param_Schwarz_init(&schwarz_param);
        param_amg_to_schwarz(&schwarz_param, amgparam);
        schwarz_data_free(&(mgl[0].Schwarz));
        schwarz_data_init(&(mgl[0].Schwarz));
        mgl[0].Schwarz.A = dcsr_sympat(A);
        Schwarz_setup(&(mgl[0].Schwarz), &schwarz_param, interface_dofs);
        mgl[0].Schwarz.swzparam = NULL; // schwarz_param is local
    }
    amgparam->Schwarz_free_blocks = free_blocks;

    //--------------------------------------------------------------
    // Part 3: set up the preconditioner
    //--------------------------------------------------------------
    // after the AMG setup, which computes the AMLI coefficients
    param_amg_to_prec(precdata, amgparam);
    precdata->max_levels = mgl[0].num_levels;
    precdata->mgl_data = mgl;
    precdata->A = dcsr_create_p(nrow, ncol, nnz); dcsr_cp(A, precdata->A);
    precdata->r = dvec_create_p(nrow);

    pc->data = precdata;

    precond_set_amg_cycle(pc, amgparam->cycle_type);

    get_time(&setup_end);
    pc->setup_time = setup_end - setup_start;
    if ( prtlvl > PRINT_NONE)
        print_cputime("dCSR AMG setup", pc->setup_time);

    return pc;
}

/**
 * \fn static void precond_metric_rs_amg(REAL *r, REAL *z, void *data)
 * \brief One V-cycle for the hierarchy of create_precond_metric_rs_amg_dcsr
 */
static void precond_metric_rs_amg(REAL *r, REAL *z, void *data)
{
    precond_data *pcdata = (precond_data*)data;
    AMG_param amgparam;
    param_amg_init(&amgparam);
    param_prec_to_amg(&amgparam, pcdata);
    rs_amg_vcycle_precond(pcdata->mgl_data, &amgparam, r, z);
}

/**
 * \brief Set up the metric AMG preconditioner with classical coarsening for a
 *        matrix A (copied) with two coupled groups of unknowns, [0,n0) and [n0,n)
 *
 * One V-cycle: the two groups are coarsened separately, and the Schwarz smoother
 * on the first amgparam->Schwarz_levels levels has blocks around the unknowns in
 * [n0,n), see rs_metric_amg_build_hierarchy. Free it with
 * free_precond_metric_rs_amg.
 *
 * \return the preconditioner, or NULL if n0 is not between 1 and n-1
 */
precond* create_precond_metric_rs_amg_dcsr(dCSRmat *A, const INT n0, AMG_param *amgparam)
{
    if (n0 < 1 || n0 >= A->row) return NULL;

    precond *pc = (precond*)calloc(1, sizeof(precond));
    precond_data *pcdata = (precond_data*)calloc(1, sizeof(precond_data));
    REAL setup_start, setup_end;
    get_time(&setup_start);

    AMG_data *mgl = amg_data_create(amgparam->max_levels);
    rs_metric_amg_build_hierarchy(mgl, amgparam, A, n0); // copies A

    param_amg_to_prec(pcdata, amgparam);
    pcdata->max_levels = mgl[0].num_levels;
    pcdata->mgl_data = mgl;

    pc->data = pcdata;
    pc->fct = precond_metric_rs_amg;
    get_time(&setup_end);
    pc->setup_time = setup_end - setup_start;
    if (amgparam->print_level > PRINT_NONE)
        print_cputime("Metric AMG (classical coarsening) setup", pc->setup_time);
    return pc;
}

/**
 * \brief Free a whole preconditioner made by create_precond_metric_rs_amg_dcsr,
 * the preconditioner itself included.
 */
void free_precond_metric_rs_amg(precond *pc)
{
    if (pc == NULL) return;
    precond_data *pcdata = (precond_data*)pc->data;
    if (pcdata) {
        rs_amg_free(pcdata->mgl_data); // and mgl_data
        free(pcdata->amli_coef);
        free(pcdata);
    }
    free(pc);
}

/**
 * \brief Set up the multigrid preconditioner based on graph matching (Kim, Xu
 *        and Zikatanov 2003, src/solver/haz_kxz.c) for A; free it with
 *        free_precond_kxz
 *
 * The setup is for the M-matrix part of A (haz_kxz_mmatrix), which is A itself
 * if A is an M-matrix. A is not changed and is not needed after the setup. The
 * preconditioner is in general not symmetric: use it with GMRES.
 *
 * \return the preconditioner, or NULL if the setup fails (see haz_kxz_setup)
 */
precond* create_precond_kxz(dCSRmat *A, const SHORT prtlvl)
{
    REAL setup_start, setup_end;
    get_time(&setup_start);

    dCSRmat AM = haz_kxz_mmatrix(A);
    void *mg = haz_kxz_setup(&AM, prtlvl); // copies AM
    dcsr_free(&AM);
    if (mg == NULL) return NULL;

    precond *pc = (precond*)calloc(1, sizeof(precond));
    pc->data = mg;
    pc->fct = haz_kxz_precond;
    get_time(&setup_end);
    pc->setup_time = setup_end - setup_start;
    if (prtlvl > PRINT_NONE) print_cputime("KXZ setup", pc->setup_time);
    return pc;
}

/**
 * \brief Free a whole preconditioner made by create_precond_kxz, the
 * preconditioner itself included.
 */
void free_precond_kxz(precond *pc)
{
    if (pc == NULL) return;
    haz_kxz_free(pc->data);
    free(pc);
}
