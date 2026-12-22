/*! \file src/svd/haz_svd.c
 *
 *  Created by James Adler, Xiaozhe Hu, and Ludmil Zikatanov.
 *  Copyright 2015__HAZMATH__. All rights reserved.
 *
 * \brief Singular value decomposition, with and without LAPACK
 *
 */
#include <float.h>
#include "hazmath.h"
/**********************************************************************/
/*!
 * \fn static INT qr_jacobi(const INT m, const INT n, REAL16 *r, REAL16 *u,
 *                          REAL16 *v, const REAL16 tiny)
 *
 * \brief Householder QR of r, then one-sided Jacobi: r=Q*R, and R*v has
 *        orthogonal columns. See notes/svd_smallest.
 *
 * \param m      number of rows of r, m>=n
 * \param n      number of columns of r
 * \param r      full matrix (m x n) stored by columns; on output, R*v
 * \param u      NULL, or zero (m x m) on input and Q stored by columns on output
 * \param v      zero (n x n) on input; the rotations, by columns, on output
 * \param tiny   columns with norm <= tiny are taken as zero
 *
 * \return       0 if successful, 1 if Jacobi did not converge
 */
static INT qr_jacobi(const INT m, const INT n, REAL16 *r, REAL16 *u,
		     REAL16 *v, const REAL16 tiny)
{
  const INT maxsweeps=60;
  INT i,j,k,p,q,sweep,rotated=1;
  REAL16 alpha,beta,gamma,zeta,c,s,t,d,v0,tau,xi;
  REAL16 *x,*y,*vp,*vq;
  if(u) for(j=0;j<m;j++) u[j*m+j]=1e0;
  // Householder QR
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
    if(u){ // u = u*(I-tau*h*h^T), h=(0,..,0,1,x[k+1],..,x[m-1])
      for(j=0;j<m;j++){
	s=u[k*m+j];
	for(i=k+1;i<m;i++) s+=u[i*m+j]*x[i];
	s*=tau;
	u[k*m+j]-=s;
	for(i=k+1;i<m;i++) u[i*m+j]-=s*x[i];
      }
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
  return rotated;
}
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
 * \note The arguments are as in svdgeneral(), which calls this function
 *       if there is no LAPACK. The computations are in REAL16: in double
 *       precision w is not accurate enough for the AAA algorithm.
 */
INT svd_smallest(INT nrow, INT ncol, REAL *a, REAL *smin, REAL *w)
{
  const INT n=ncol;
  const INT m=(nrow>ncol)?nrow:ncol; // zero rows are added if nrow<ncol
  const INT mnmin=(nrow<ncol)?nrow:ncol;
  INT i,j,k,p,notconv;
  REAL16 s,tiny;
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
  notconv=qr_jacobi(m,n,r,NULL,v,tiny);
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
  return notconv;
}
/**********************************************************************/
/*!
 * \fn INT svd_jacobi(INT m, INT n, REAL *a, REAL *u, REAL *vt, REAL *sv,
 *                    INT computeuv)
 *
 * \brief SVD without LAPACK: a=u*diag(sv)*vt
 *
 * \param m          number of rows of a
 * \param n          number of columns of a
 * \param a          full matrix (m x n), stored by rows; not changed
 * \param computeuv  1: compute u and vt; 0: only the singular values
 *
 * \return u         orthogonal matrix (m x m), stored by columns
 * \return vt        orthogonal matrix (n x n), stored by columns
 * \return sv        the min(m,n) singular values, in decreasing order
 * \return           0 if successful, 1 if Jacobi did not converge
 *
 * \note The arguments are as in ddense_svd(), which calls this function if
 *       there is no LAPACK. For m<n this is the SVD of the transpose of a.
 */
INT svd_jacobi(INT m, INT n, REAL *a, REAL *u, REAL *vt, REAL *sv, INT computeuv)
{
  const INT mx=(m>n)?m:n, mn=(m>n)?n:m;
  INT i,j,k,l,p,it,notconv;
  REAL16 s,tiny,best;
  // the matrix b=a or b=a^T is mx x mn: b=q*(r*v)*v^T
  REAL16 *r=(REAL16 *)calloc(mx*mn,sizeof(REAL16));
  REAL16 *v=(REAL16 *)calloc(mn*mn,sizeof(REAL16));
  REAL16 *q=NULL,*w=NULL,*sigma=(REAL16 *)calloc(mn,sizeof(REAL16));
  INT *perm=(INT *)calloc(mn,sizeof(INT));
  if(computeuv) q=(REAL16 *)calloc(mx*mx,sizeof(REAL16));
  tiny=0e0;
  for(i=0;i<m;i++){
    for(j=0;j<n;j++){
      s=(REAL16 )a[i*n+j];
      if(m>=n) r[j*mx+i]=s; else r[i*mx+j]=s;
      tiny+=s*s;
    }
  }
  tiny=mn*LDBL_EPSILON*sqrtl(tiny);
  notconv=qr_jacobi(mx,mn,r,q,v,tiny);
  // singular values, in decreasing order
  for(j=0;j<mn;j++){
    s=0e0;
    for(i=0;i<mn;i++) s+=r[j*mx+i]*r[j*mx+i];
    sigma[j]=sqrtl(s);
    for(k=j;k>0 && sigma[perm[k-1]]<sigma[j];k--) perm[k]=perm[k-1];
    perm[k]=j;
  }
  for(k=0;k<mn;k++) sv[k]=(REAL )sigma[perm[k]];
  if(computeuv){
    // w: the left singular vectors of R, by columns. For zero singular
    // values, unit vectors orthogonalized twice to the previous columns
    w=(REAL16 *)calloc(mn*mn,sizeof(REAL16));
    for(k=0;k<mn;k++){
      p=perm[k];
      if(sigma[p]>tiny){
	for(i=0;i<mn;i++) w[k*mn+i]=r[p*mx+i]/sigma[p];
	continue;
      }
      // the unit vector which is farthest from the span of the previous ones
      l=0; best=-1e0;
      for(i=0;i<mn;i++){
	s=1e0;
	for(j=0;j<k;j++) s-=w[j*mn+i]*w[j*mn+i];
	if(s>best) {best=s; l=i;}
      }
      w[k*mn+l]=1e0;
      for(it=0;it<2;it++){
	for(j=0;j<k;j++){
	  s=0e0;
	  for(i=0;i<mn;i++) s+=w[j*mn+i]*w[k*mn+i];
	  for(i=0;i<mn;i++) w[k*mn+i]-=s*w[j*mn+i];
	}
	s=0e0;
	for(i=0;i<mn;i++) s+=w[k*mn+i]*w[k*mn+i];
	s=sqrtl(s);
	for(i=0;i<mn;i++) w[k*mn+i]/=s;
      }
    }
    // left vectors of b: q*w and the last mx-mn columns of q; right: v.
    // u is stored by columns; vt by columns has the right vectors as rows
    for(k=0;k<mx;k++){
      for(i=0;i<mx;i++){
	if(k<mn){
	  s=0e0;
	  for(j=0;j<mn;j++) s+=q[j*mx+i]*w[k*mn+j];
	} else {
	  s=q[k*mx+i];
	}
	if(m>=n) u[k*m+i]=(REAL )s; else vt[i*n+k]=(REAL )s;
      }
    }
    for(k=0;k<mn;k++){
      for(i=0;i<mn;i++){
	s=v[perm[k]*mn+i];
	if(m>=n) vt[i*n+k]=(REAL )s; else u[k*m+i]=(REAL )s;
      }
    }
    free(q);
    free(w);
  }
  free(r);
  free(v);
  free(sigma);
  free(perm);
  return notconv;
}
/**********************************************************************/
/*!
 * \fn INT svdgeneral(INT nrow, INT ncol, REAL *a, REAL *smin, REAL *w)
 *
 * \brief Smallest singular value of a and its right singular vector: with
 *        LAPACK (dgesvd), or with svd_smallest() if there is no LAPACK.
 *
 * \param nrow   number of rows of a
 * \param ncol   number of columns of a
 * \param a      full matrix (nrow x ncol), stored by rows; not changed
 *
 * \return smin  the smallest of the min(nrow,ncol) singular values
 * \return w     the corresponding right singular vector (ncol)
 * \return       0 if successful
 */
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
#if WITH_LAPACK
  INT info=-22;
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
  return svd_smallest(nrow,ncol,a,smin,w);
#endif
}		
/*---------------------------------*/
/*--        End of File          --*/
/*---------------------------------*/
