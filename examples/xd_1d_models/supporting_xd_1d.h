/*! \file examples/amr_grids/amr_grids_supporting.h
 *
 *  Created by James Adler, Xiaozhe Hu, and Ludmil Zikatanov 2019/01/09.
 *  Copyright 2015_HAZMATH__. All rights reserved.
 *
 * \brief This program
 *
 * \note
 */
/************************************************************/
static char* str_add_dim(const INT dim, const char* prefix, const char* suffix) {
  INT k = dim;
  if (k < 1) k = 1;
  //else if(k>3) k=3;
  char* dir0 = calloc(1023, sizeof(char));
  snprintf(dir0, 1023, "%s%d%s", prefix, k, suffix);
  trim_str(&dir0, 1);
  return dir0;
}
static char* fname_set(const char* dir, const char* fname_in) {
  // combine names: fname_in[0]=dir/fname_in[0]
  size_t ldir0 = strlen(dir) + 1;
  size_t lfname = strlen(fname_in);
  char* fname = strndup(dir, ldir0);
  fname = realloc(fname, (lfname + ldir0 + 1) * sizeof(char));
  strncat(fname, fname_in, lfname);
  trim_str(&fname, 1);
  return fname;
}
/************************************************************/
static void data_1d_init(const INT dimbig, const char* idir, const char* odir, data_1d* g) {
  const char* fnames[] = {
    "001_coordinates_of_vertices",
    "002_segments_definition",
    "003_number_of_points_by_segment",
    "004_coordinates_of_all_inner_points_:including_vertices:",
    "005_point_thickness",
    "009_thickness",
    "\0"};
  //  char
  //////////////////////////////////////////////////////////////////////////////
  g->odir = strdup(odir);
  g->idir = strdup(idir);
  //////////////////////////////////////////////////////////////////////////////
  g->dim = 1;
  g->dimbig = dimbig;
  if (g->dimbig < 2) g->dimbig = 2;
  else if (g->dimbig > 3) g->dimbig = 3;
  g->nv = 0;
  g->nseg = 0;
  g->xv = NULL;
  g->seg_radius = NULL,
  g->pt_thickness = NULL;
  g->seg = NULL, g->divisions = NULL;
  // filenames:
  g->fv_coords = fname_set(idir, fnames[0]);
  g->fseg = fname_set(idir, fnames[1]);
  g->fdivisions = fname_set(g->idir, fnames[2]);
  g->fvtmp_coords = fname_set(g->idir, fnames[3]);
  g->fpt_thickness = fname_set(g->idir, fnames[4]);
  g->fseg_radius = fname_set(g->idir, fnames[5]);
  //
  g->fvtu_3d = str_add_dim(g->dimbig, g->odir, "d_grid");
  g->fvtu_1d = str_add_dim(g->dim, g->odir, "d_grid");
  ////////////////////////////////////////////////////////////////////
  /* fprintf(stdout,"\n%%%%INPUT FILENAMES=\n%s\n%s\n%s\n%s\n%s\n%s\n",\ */
  /* 	  g->fv_coords,g->fseg,g->fdivisions,g->fvtmp_coords,g->fpt_thickness,g->fseg_radius); */
  /* fprintf(stdout,"\n%%%%OUTPUT FILENAMES:\n%s\n%s\n",g->fvtu_3d,g->fvtu_1d); */
  //
}
/************************************************************/
/* void getdata_1d(data_1d *g)
 * read 1d data
 *
 *
 *
 */
/*************************************************************/
static void getdata_1d(data_1d* g) {
  FILE* fp;
  //
  REAL* xvtmp = NULL;  // working
  INT nvsize, nvaddsize, nsegsize;
  read_eof(g->fv_coords, (void**)&g->xv, &nvsize, 'R', 0);
  free(g->fv_coords); g->fv_coords = NULL;
  read_eof(g->fvtmp_coords, (void**)&xvtmp, &nvaddsize, 'R', 0);
  free(g->fvtmp_coords); g->fvtmp_coords = NULL;
  //
  g->nv = (INT)nvsize / g->dimbig;
  g->nvadd = (INT)nvaddsize / g->dimbig;
  //
  fprintf(stdout, "\n%%%%1d grid: num(vertices)=%lld,num(all_points)=%lld\n", (long long)nvsize,
          (long long)nvaddsize);
  g->xv = realloc(g->xv, (nvsize + nvaddsize) * sizeof(REAL));
  memcpy((g->xv + nvsize), xvtmp, nvaddsize * sizeof(REAL));
  free(xvtmp);
  xvtmp = (g->xv + nvsize);
  /// integers
  read_eof(g->fseg, (void**)&g->seg, &nsegsize, 'I', 0);
  free(g->fseg); g->fseg = NULL;
  //
  g->nseg = nsegsize / (g->dim + 1);
  // for the rest we know the sizes so we alocate and then read:
  g->divisions = calloc(g->nseg, sizeof(INT));
  fp = fopen(g->fdivisions, "r");
  rveci_(fp, g->divisions, &g->nseg);
  fclose(fp);
  free(g->fdivisions); g->fdivisions = NULL;
  //
  g->seg_radius = calloc(g->nseg, sizeof(REAL));
  fp = fopen(g->fseg_radius, "r");
  rvecd_(fp, g->seg_radius, &g->nseg);
  fclose(fp);
  free(g->fseg_radius); g->fseg_radius = NULL;
  //
  g->pt_thickness = calloc(g->nvadd, sizeof(REAL));
  fp = fopen(g->fpt_thickness, "r");
  rvecd_(fp, g->pt_thickness, &g->nvadd);
  fclose(fp);
  free(g->fpt_thickness); g->fpt_thickness = NULL;
  //  fprintf(stdout, "\nnseg=%d\n", g->nseg);
  return;
}
/********************************************************************************/
static void data_1d_free(data_1d* g) {
  free(g->divisions);
  free(g->seg);
  free(g->pt_thickness);
  free(g->seg_radius);
  /// filenames if not freed:
  free(g->fv_coords);
  free(g->fvtmp_coords);
  free(g->fseg);
  free(g->fdivisions);
  free(g->fseg_radius);
  free(g->fpt_thickness);
  //
  free(g->fvtu_1d);
  free(g->fvtu_3d);
  return;
}
/*********************************************************************************************/
/****************************************************************************************/
static void special_1d(scomplex* sc, data_1d* g, dvector* seg_r) {
  // construct 1-homogenous simplicial complex embedded in 2d or 3d
  INT i, j, k, l, m, dimbig;
  dimbig = g->dimbig;
  REAL* xvtmp = g->xv + g->nv * dimbig;
  REAL r = -1e20;
  INT i1, i2, ko, bego, endo, ptrn, ptre;
  bego = 0, ptrn = 0;
  ptre = 0;
  for (i = 0; i < g->nseg; ++i) {
    l = g->divisions[i] - 2;
    i1 = g->seg[2 * i];
    i2 = g->seg[2 * i + 1];
    r = g->seg_radius[i];
    if (!l) {
      endo = bego + 1;
      bego = endo + 1;
      sc->nodes[2 * ptre] = i1;
      sc->nodes[2 * ptre + 1] = i2;
      seg_r->val[ptre] = r;
      ptre++;
      continue;
    }
    endo = bego + l + 1;
    sc->nodes[2 * ptre] = i1;
    sc->nodes[2 * (ptre + l) + 1] = i2;
    seg_r->val[ptre + l] = r;
    k = ptrn;
    ko = bego + 1;
    for (j = ptre; j < (ptre + l); ++j) {
      sc->nodes[2 * j + 1] = k + g->nv;
      sc->nodes[2 * (j + 1)] = k + g->nv;
      // fprintf(stdout,"\nt123(%d,1:2)=[%d
      // %d];",j+1,sc->nodes[2*j]+1,sc->nodes[2*j+1]+1);
      seg_r->val[j] = r;
      for (m = 0; m < dimbig; ++m) {
        xvtmp[dimbig * k + m] = xvtmp[dimbig * ko + m];
      }
      k++;
      ko++;
    }
    // fprintf(stdout,"\nt123(%d,1:2)=[%d
    // %d];",ptre+l+1,sc->nodes[2*(ptre+l)]+1,sc->nodes[2*(ptre+l)+1]+1);
    bego = endo + 1;
    ptrn += l;
    ptre += (l + 1);
  }
  sc->nv = ptrn + g->nv;
  sc->ns = ptre;
  seg_r->val = realloc(seg_r->val, (sc->ns) * sizeof(REAL));
  sc->nodes = realloc(sc->nodes, (sc->dim + 1) * (sc->ns) * sizeof(INT));
  free(sc->x);
  g->xv = realloc(g->xv, sc->nv * dimbig * sizeof(REAL));  //
  sc->x = g->xv;
  return;
}
/********************************************************************************************/
static void read_and_setup_blk(const char* finput_solver, const char* dir_matrices,
                                input_param* inparam, dCSRmat* A, dvector* b, dvector* x,
                                ivector** idofs_in) {
  /* matrix and right hand side: reads block, returns monolitic */
  block_dCSRmat Ablk;
  fprintf(stdout, "\n===========================================================================\n");
  fprintf(stdout, "Reading the matrix, right hand side, and parameters...\n");
  fprintf(stdout, "===========================================================================\n");
  /* set Parameters from an Input File */
  param_input_init(inparam);
  param_input(finput_solver, inparam);
  /* read the matrix and right hand side (2 by 2) */
  INT brow = 2, bcol = 2, i, j;;
  bdcsr_alloc_minimal(brow, bcol, &Ablk);
  bdcsr_alloc(brow, bcol, &Ablk);
  unsigned char fmt = 'B'; // 'b' or 'B' is for binary format
  // Read the 00 block of the stiffness matrix
  /************************************************************/
  const char* fnames_mat[] = {"A.npy", "B.npy", "Bt.npy", "C.npy", "b0.npy", "b1.npy", "\0"}; // this uses 3d nodes
  //  const char *fnames_mat[] = {"A.npy","B.npy","Bt.npy","C.npy","b0.npy","b1.npy","idofs3d.npy","\0"}; // this uses 3d nodes
  //const char *fnames_mat[] = {"A.npy","B.npy","Bt.npy","C.npy","b0.npy","b1.npy","idofs.npy","\0"}; // this uses 1d nodes
  //
  char* fmata = fname_set(dir_matrices, fnames_mat[0]);
  char* fmatb = fname_set(dir_matrices, fnames_mat[1]);
  char* fmatbt = fname_set(dir_matrices, fnames_mat[2]);
  char* fmatc = fname_set(dir_matrices, fnames_mat[3]);
  char* fb0 = fname_set(dir_matrices, fnames_mat[4]);
  char* fb1 = fname_set(dir_matrices, fnames_mat[5]);
  fprintf(stdout, "\n%s\n%s\n%s\n%s\n%s\n%s\n",
          fmata,
          fmatb,
          fmatbt,
          fmatc,
          fb0,
          fb1); fflush(stdout);
// reading
  Ablk.blocks[0] = dcoo_read_eof_dcsr_p(fmata, NULL, fmt);
  Ablk.blocks[3] = dcoo_read_eof_dcsr_p(fmatc, NULL, fmt);
  INT size[2];
  size[0] = Ablk.blocks[0]->row;  size[1] = Ablk.blocks[3]->row;
  Ablk.blocks[1] = dcoo_read_eof_dcsr_p(fmatbt, size, fmt);
  size[1] = Ablk.blocks[0]->row;  size[0] = Ablk.blocks[3]->row;
  Ablk.blocks[2] = dcoo_read_eof_dcsr_p(fmatb, size, fmt);
  //
  dvector** b_blk = malloc(bcol * sizeof(dvector));
  b_blk[0] = dvector_read_eof_p(fb0, fmt);
  b_blk[1] = dvector_read_eof_p(fb1, fmt);
  idofs_in[0] = (ivector*)malloc(sizeof(ivector));
  // interface dofs: all unknowns of the second block, in global numbering
  ivec_alloc(b_blk[1]->row, idofs_in[0]);
  for (i = 0; i < b_blk[1]->row; ++i)
    idofs_in[0]->val[i] = b_blk[0]->row + i;
  //
  // clean filenames
  free(fmata);  free(fb0); free(fb1); free(fmatb);  free(fmatbt); free(fmatc);
  fmata = NULL; fmatb = NULL; fmatbt = NULL; fmatc = NULL; fb0 = NULL; fb1 = NULL;
  b->row = b_blk[0]->row + b_blk[1]->row;
  b->val = calloc(b->row, sizeof(REAL));
  memcpy(b->val, b_blk[0]->val, b_blk[0]->row * sizeof(REAL));
  memcpy(&b->val[b_blk[0]->row], b_blk[1]->val, b_blk[1]->row * sizeof(REAL));
  for (i = 0; i < brow; ++i)
    free(b_blk[i]);// not needed any longer
  free(b_blk); b_blk = NULL;
  /* set initial guess */
  dvec_alloc(b->row, x);
  dvec_set(b->row, x, 0e0);
  /*************** *************************************/
  A[0] = bdcsr_2_dcsr(&Ablk);
  /* Ablk is not needed */
  for (i = 0; i < brow; ++i) {
    for (j = 0; j < bcol; ++j) {
      //
      dcsr_free(Ablk.blocks[i * bcol + j]);
    }
  }
  bdcsr_free(&Ablk);
  /* write to check: do not do it for large matrices*/
  /* dcsr_write_dcoo("Ablk.ztxt",Ablk.blocks[0]); */
  /* dcsr_write_dcoo("C.ztxt",Ablk.blocks[3]); */
  /* dcsr_write_dcoo("Bt.ztxt",Ablk.blocks[1]); */
  /* dcsr_write_dcoo("B.ztxt",Ablk.blocks[2]); */
  /* dcsr_write_dcoo("A.ztxt",&A); */
  /* exit(33);   */
  fprintf(stdout, "\nEnd of setup\n"); fflush(stdout);
  return;
}
/*************************************************************************/
static void read_and_setup(const char* finput_solver, const char* dir_matrices,
                            input_param* inparam, dCSRmat* A, dvector* b, dvector* x,
                            ivector** idofs_in) {
  dCSRmat* Ablk = (dCSRmat*)malloc(sizeof(dCSRmat));

  /* fprintf(stdout,"\n===========================================================================\n"); */
  fprintf(stdout, "Reading the matrix, right hand side, and parameters...\n");
  /* fprintf(stdout,"===========================================================================\n"); */
  /* set Parameters from an Input File */
  param_input_init(inparam);
  param_input(finput_solver, inparam);
  /* read the matrix and right hand side (2 by 2) */
  unsigned char fmt = 'B'; // 'b' or 'B' is for binary format
  // Read the 00 block of the stiffness matrix
  /************************************************************/
  //const char *fnames_mat[] = {"A.npy","B.npy","Bt.npy","C.npy","b0.npy","b1.npy","idofs3d.npy","\0"}; // this uses 3d nodes
  //const char *fnames_mat[] = {"A.npy","B.npy","Bt.npy","C.npy","b0.npy","b1.npy","idofs.npy","\0"}; // this uses 1d nodes
  const char* fnames_mat[] = {"A.npy", "b.npy", "idofs.npy", "\0"};
  //
  char* fmata = fname_set(dir_matrices, fnames_mat[0]);
  //char *fmatb  = fname_set(dir_matrices, fnames_mat[1]);
  //char *fmatbt = fname_set(dir_matrices, fnames_mat[2]);
  //char *fmatc  = fname_set(dir_matrices, fnames_mat[3]);
  //char *fb0    = fname_set(dir_matrices, fnames_mat[4]);
  char* fb = fname_set(dir_matrices, fnames_mat[1]);
  //  char *fidofs = fname_set(dir_matrices, fnames_mat[2]);
  fprintf(stdout, "\n%s\n%s\n",
          fmata,
          fb); fflush(stdout);
  /* fprintf(stdout,"\n%s\n%s\n%s\n%s\n%s\n%s\n%s\n", */
  /* 	  fmata,				\ */
  /* 	  fmatb,				\ */
  /* 	  fmatbt,				\ */
  /* 	  fmatc,				\ */
  /* 	  fb0,					\ */
  /* 	  fb1,					\ */
  /* 	  fidofs);fflush(stdout); */
  //  fprintf(stdout, "\n%s\n", fidofs); fflush(stdout);
// reading
  Ablk = dcoo_read_eof_dcsr_p(fmata, NULL, fmt);
  dvector* b_blk = (dvector*)malloc(sizeof(dvector));
  fprintf(stdout, "\nFILE=%s\n", fb); fflush(stdout);
  b_blk = dvector_read_eof_p(fb, fmt);

  idofs_in[0] = (ivector*)malloc(sizeof(ivector));
  idofs_in[0]->row = 0;
  idofs_in[0]->val = NULL;
  //  idofs_in[0] = ivector_read_eof_p(fidofs,fmt);
  //
  // clean filenames
  free(fmata);  free(fb); //free(fidofs); //free(fmatb);  free(fmatbt); free(fmatc);  free(fb0);    free(fb1); free(fidofs);
  fmata = NULL; fb = NULL; //fidofs=NULL; //fmatb=NULL; fmatbt=NULL; fmatc=NULL; fb0=NULL; fb1=NULL;  fidofs=NULL;
  //b->row=b_blk[0]->row+b_blk[1]->row;
  //b->val=calloc(b->row,sizeof(REAL));
  //memcpy(b->val,b_blk[0]->val,b_blk[0]->row*sizeof(REAL));
  //memcpy(&b->val[b_blk[0]->row],b_blk[1]->val,b_blk[1]->row*sizeof(REAL));
  b->row = b_blk->row;
  b->val = calloc(b->row, sizeof(REAL));
  memcpy(b->val, b_blk->val, b_blk->row * sizeof(REAL));

  //for(i=0;i<brow;++i)
  //  free(b_blk[i]);// not needed any longer
  free(b_blk); b_blk = NULL;
  /* set initial guess */
  dvec_alloc(b->row, x);
  dvec_set(b->row, x, 0e0);
  /*************** *************************************/
  //A[0]=bdcsr_2_dcsr(&Ablk);
  dcsr_alloc(Ablk->row, Ablk->col, Ablk->nnz, A);
  dcsr_cp(Ablk, A);
  dcsr_free(Ablk); Ablk = NULL;
  /* Ablk is not needed */
  //for(i=0;i<brow;++i){
  //  for(j=0;j<bcol;++j){
  //    /*these were allocated with _p, so they are just freed as linear vectors*/
  //    dcsr_free(Ablk.blocks[i*bcol+j]);
  //  }
  //}
  //bdcsr_free(&Ablk);
  /* write to check: do not do it for large matrices*/
  /* dcsr_write_dcoo("Ablk.ztxt",Ablk.blocks[0]); */
  /* dcsr_write_dcoo("C.ztxt",Ablk.blocks[3]); */
  /* dcsr_write_dcoo("Bt.ztxt",Ablk.blocks[1]); */
  /* dcsr_write_dcoo("B.ztxt",Ablk.blocks[2]); */
  /* dcsr_write_dcoo("A.ztxt",&A); */
  /* exit(33);   */
  fprintf(stdout, "\nEnd of setup\n"); fflush(stdout);
  return;
}
/*************************************************************************/
