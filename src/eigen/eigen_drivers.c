/*! \file src/eigen/eigen_drivers.c
 *
 *  Created by James Adler, Xiaozhe Hu, and Ludmil Zikatanov on 8/19/15.
 *  Copyright 2015__HAZMATH__. All rights reserved.
 *
 * \brief Eigenvalue computations using LAPACK, and the smallest singular
 *        value and its vector without LAPACK
 *
 */

#include <float.h>
#include "hazmath.h"
INT eigsymm(dCSRmat *A,dCSRmat *B,REAL *evalues, REAL *evectors)
{
  INT info=-22;
#if WITH_LAPACK
  /*
	evalues must have enough space for n reals; if evectors is a
	NULL: compute only eigenvalues; otherwise evectors must be n*n
	reals upon entering here.
  */
  char uplo='U',jobz='N';
  INT n=A->row;
  INT itype=1,lwork=3*n+6; // itype=1 is to solve A*x =lambda*B*x
  REAL *af=NULL, *bf=NULL, *work=NULL;
  REAL *w=evalues;
  if(evectors){
    jobz='V';
    af=evectors;
  } else {
    af=calloc(n*n,sizeof(REAL));
  }
  bf=calloc(n*n+lwork,sizeof(REAL));
  dcsr2full(A,af);
  /*
     if the matrix is not symmetric we need to do here col_2_row before we
     call the fortran to make the matrix stored "fortran friendly". We
     use col_2_row here just to be consistent
  */
  // TODO: Shouldn't this be row_2_col?  But it's symmetric anyway??
  col_2_row(n,n,sizeof(REAL),(void *)af);
  /*B must be always symmetric as it should define an inner product  so no need of col_2_row; */
  dcsr2full(B,bf);
  work = bf + n*n;
  dsygv_( &itype, &jobz, &uplo, &n, af, &n, bf, &n, w, work,
  	  &lwork, &info );
  free(bf);
  if(!evectors)
    free(af);
  else{
    // fortran orders memory by columns, so we need to order by rows.
    col_2_row(n,n,sizeof(REAL),(void *)evectors);
  }
  if(info){
    fprintf(stderr,"\nXXX: lapack error info during eigenvalue computations=%lld (n=%lld)\n",(long long )info,(long long )n);fflush(stderr);
    exit(16);
  }
  return info;
#else
  error_extlib(252, __FUNCTION__, "LAPACK");
  return info;
#endif
}
/***********************************************************************/
INT eiggeneral(INT n,REAL *a,REAL *wr, REAL *wi)
{
  INT info=-22;
#if WITH_LAPACK
  INT i,j;
  /*
    evalues must have enough space for 2*n reals;
    compute only eigenvalues; 
    IMPORTANT: enter here with a transposed instead of a. 
    a is destroyed on output. 
  */
  /* balanc can be 'N', 'P','S' or 'B'; use 'N' or 'B'*/
  char balanc='B',jobvl='N',jobvr='N',sense='N';
  INT lwork=n*(n+6)+16; //16 more....
  REAL *at=calloc(n*n+lwork + 3*n+2,sizeof(REAL));
  INT *iwork=calloc(2*n,sizeof(INT));
  REAL *work=at+n*n;
  REAL *scale = work + lwork;
  REAL *rconde=scale+n;
  REAL *rcondv=rconde+n;  
  REAL *vl=rcondv+n;
  REAL *vr=vl+1; // end is +1;
  INT lda=n,ldvl=1,ldvr=1,ilo,ihi;
  REAL abnrm;
  for(j=0;j<n;j++){
    for(i=0;i<n;i++){
      at[i*n+j]=a[j*n+i];
    }
  }
  /*  
      subroutine dgeevx( balanc, jobvl, jobvr, sense, n, a, lda, wr, wi,
      $                   vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm,
      $                   rconde, rcondv, work, lwork, iwork, info )
  */
  dgeevx_( &balanc, &jobvl, &jobvr, &sense,			\
	   &n, at, &lda, wr, wi,					\
	   vl, &ldvl, vr, &ldvr, &ilo, &ihi, scale, &abnrm,	\
	   rconde, rcondv, work, &lwork, iwork, &info);
  //  fprintf(stdout,"\n%%%s: INFO=%i;\n",__FUNCTION__,info);
  free(at);
  free(iwork);
  return info;
#else
  error_extlib(252, __FUNCTION__, "LAPACK");
  return info;
#endif
}
/**********************************************************************/
INT svdgeneral(INT nrow, INT ncol, REAL *a,REAL *smin, REAL *w)
{
  /* subroutine dgesvd	(	character 	jobu,
     character 	jobvt,
     integer 	m,
     integer 	n,
     double precision, dimension( lda, * ) 	a,
     integer 	lda,
     double precision, dimension( * ) 	s,
     double precision, dimension( ldu, * ) 	u,
     integer 	ldu,
     double precision, dimension( ldvt, * ) 	vt,
     integer 	ldvt,
     double precision, dimension( * ) 	work,
     integer 	lwork,
     integer 	info)		
  */
  INT info=-22;
#if WITH_LAPACK  
  char 	jobu='N',jobvt='N';
  INT m=nrow,n=ncol;
  INT i,j,memu,memvt,mnmin,mnmax;
  INT lda=m,ldu=m,ldvt=n,lwork=-10;
  REAL *allwork=NULL, *at=NULL, *s=NULL,*vt = NULL,*work = NULL, *u=NULL;
  //  LWORK=MAX(1,3*MIN(M,N) + MAX(M,N),5*MIN(M,N))
  /******************************************************************/
  // OUTPUT: w[] On output, w[] contains the RIGHT singular vector
  // corresponding to the minimal singular value, i.e. the last row in
  // vt, where a=u*s*vt) SIZE of w must be n at least.
  //
  // For different output you need to lookup the documentation of lapack. 
  //
  if(m<n){
    mnmin=m;
    mnmax=n;
  } else {
    mnmin=n;
    mnmax=m;
  }
  jobvt='S';
  ldvt=mnmin;
  memvt=ldvt*n; // either n*n if n is smaller or m*n if n is larger
  memu =1;
  ldu = 1;
  jobu='N'; //just in case
  lwork = 8*mnmin + mnmax;
  allwork=calloc(m*n + mnmin + memu + memvt + lwork,sizeof(REAL)); 
  at=allwork;
  s=at + m*n;  
  vt    = s  +  mnmin;
  u   = vt  +  memvt;
  work = u +  memu;
  REAL *memend=work+lwork;
  if((memend-at)>(m*n + mnmin + memu + memvt + lwork)) {
    fprintf(stdout,"\n%% HAZMATH WARNING ***  IN %s: REALLOC bc of insufficient memory (%lld REALs);\n",__FUNCTION__,(long long int)((memend-at)-(m*n + mnmin + memu + memvt + lwork)));
    allwork=realloc(allwork,(memend-at)*sizeof(REAL));
  }
  for(j=0;j<n;j++){
    for(i=0;i<m;i++){
      at[j*m+i]=a[i*n+j];// transpose to go to fortran; anyway a is
			 // destroyed after entering dgesvd so it is
			 // better to have a copy.
    }
  }
  dgesvd_(&jobu,&jobvt,&m,&n,			\
	  at,&lda,s,				\
	  u,&ldu,vt,&ldvt,			\
	  work,&lwork,&info);		
  *smin=s[mnmin-1];
  if(jobvt=='S'){
    // we need to get the last row of vt:
    i=mnmin-1;// last column of vt, as fortran stores this way
    for(j=0;j<n;j++) {
      w[j]=vt[i+j*mnmin];//
      //      fprintf(stdout,"\nvt000(%d)=%.18e;",j+1,vt[j*ldvt+ldvt-1]);// reading by rows
    }
  } else {
    fprintf(stderr,"\n\n*** ERROR: we should have either jobu=\'N\' or jobvt=\'S\'. Exiting.\n\n");
    exit(32);
  }
  free(allwork);
  if(info!=0){
    fprintf(stdout,"\n%% WARNING: IN %s: INFO IS NOT ZERO; INFO=%lld;\n",__FUNCTION__,(long long )info);
  }
  return info;
#else
  error_extlib(252, __FUNCTION__, "LAPACK");
  return info;
#endif
}		
/*---------------------------------*/
/*--        End of File          --*/
/*---------------------------------*/
/**********************************************************************/
/*!
 * \fn INT svd_smallest(INT nrow, INT ncol, REAL *a, REAL *smin, REAL *w)
 *
 * \brief Smallest singular value of a and its right singular vector, without
 *        LAPACK: Householder QR, then one-sided Jacobi on R.
 *
 * \param nrow   number of rows of a
 * \param ncol   number of columns of a
 * \param a      full matrix (nrow x ncol), stored by rows; not changed
 *
 * \return smin  the smallest of the min(nrow,ncol) singular values
 * \return w     the corresponding right singular vector (ncol)
 * \return       0 if successful, 1 if Jacobi did not converge
 *
 * \note The arguments are as in svdgeneral(), which uses LAPACK. The
 *       computations are in REAL16: in double precision w is not accurate
 *       enough for the AAA algorithm. If long double is the same as double,
 *       svdgeneral() is called when LAPACK is available.
 */
INT svd_smallest(INT nrow, INT ncol, REAL *a, REAL *smin, REAL *w)
{
#if WITH_LAPACK && (LDBL_MANT_DIG <= DBL_MANT_DIG)
  return svdgeneral(nrow,ncol,a,smin,w);
#else
  const INT maxsweeps=60;
  const INT n=ncol;
  const INT m=(nrow>ncol)?nrow:ncol; // zero rows are added if nrow<ncol
  const INT mnmin=(nrow<ncol)?nrow:ncol;
  INT i,j,k,p,q,sweep,rotated=1;
  REAL16 alpha,beta,gamma,zeta,c,s,t,d,v0,tau,xi,tiny;
  REAL16 *x,*y,*vp,*vq;
  // r[] and v[] are stored by columns
  REAL16 *r=(REAL16 *)calloc(m*n,sizeof(REAL16));
  REAL16 *v=(REAL16 *)calloc(n*n,sizeof(REAL16));
  REAL16 *sigma=(REAL16 *)calloc(n,sizeof(REAL16));
  tiny=0e0;
  for(i=0;i<nrow;i++){
    for(j=0;j<n;j++){
      r[j*m+i]=(REAL16 )a[i*n+j];
      tiny+=r[j*m+i]*r[j*m+i];
    }
  }
  // columns with norm <= tiny are zero up to rounding
  tiny=n*LDBL_EPSILON*sqrtl(tiny);
  // Householder QR; only R is needed
  for(k=0;k<n && k<m-1;k++){
    x=r+k*m;
    s=0e0;
    for(i=k;i<m;i++) s+=x[i]*x[i];
    if(s==0e0) continue;
    d=(x[k]>0e0)?-sqrtl(s):sqrtl(s);
    v0=x[k]-d;
    tau=-v0/d;
    for(i=k+1;i<m;i++) x[i]/=v0;
    for(j=k+1;j<n;j++){
      y=r+j*m;
      s=y[k];
      for(i=k+1;i<m;i++) s+=x[i]*y[i];
      s*=tau;
      y[k]-=s;
      for(i=k+1;i<m;i++) y[i]-=s*x[i];
    }
    x[k]=d;
    for(i=k+1;i<m;i++) x[i]=0e0;
  }
  // one-sided Jacobi: rotate the columns of R until they are orthogonal
  for(j=0;j<n;j++) v[j*n+j]=1e0;
  for(sweep=0;sweep<maxsweeps && rotated;sweep++){
    rotated=0;
    for(p=0;p<n-1;p++){
      for(q=p+1;q<n;q++){
	x=r+p*m;
	y=r+q*m;
	alpha=0e0; beta=0e0; gamma=0e0;
	for(i=0;i<n;i++){
	  alpha+=x[i]*x[i];
	  beta+=y[i]*y[i];
	  gamma+=x[i]*y[i];
	}
	alpha=sqrtl(alpha);
	beta=sqrtl(beta);
	if(alpha<=tiny || beta<=tiny || fabsl(gamma)<=n*LDBL_EPSILON*alpha*beta) continue;
	rotated=1;
	zeta=(beta-alpha)*(beta+alpha)/(2e0*gamma);
	t=((zeta>=0e0)?1e0:-1e0)/(fabsl(zeta)+sqrtl(1e0+zeta*zeta));
	c=1e0/sqrtl(1e0+t*t);
	s=c*t;
	vp=v+p*n;
	vq=v+q*n;
	for(i=0;i<n;i++){
	  xi=x[i];  x[i]=c*xi-s*y[i];    y[i]=s*xi+c*y[i];
	  xi=vp[i]; vp[i]=c*xi-s*vq[i];  vq[i]=s*xi+c*vq[i];
	}
      }
    }
  }
  // the singular values are the norms of the columns; take the mnmin-th largest
  for(j=0;j<n;j++){
    s=0e0;
    for(i=0;i<n;i++) s+=r[j*m+i]*r[j*m+i];
    sigma[j]=sqrtl(s);
  }
  k=0;
  for(p=0;p<mnmin;p++){
    if(p>0) sigma[k]=-1e0; // already counted
    k=0;
    for(j=1;j<n;j++) if(sigma[j]>sigma[k]) k=j;
  }
  *smin=(REAL )sigma[k];
  for(i=0;i<n;i++) w[i]=(REAL )v[k*n+i];
  free(r);
  free(v);
  free(sigma);
  return rotated;
#endif
}
