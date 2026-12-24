/*! \file src/amr/mesh_around_points.c
 *
 *  Copyright 2026_HAZMATH__. All rights reserved.
 *
 * \brief Mesh of a box around given points, refined near the points
 *
 * \note moved from examples/xd_1d_models, where it was used for networks
 *       embedded in 2d and 3d ---ltz
 */
#include "hazmath.h"

/******************************************************************************/
/*!
 * \fn ivector mark_around_pts(scomplex *sc, scomplex *scglobal, INT nstar,
 *                             REAL *xstar, iCSRmat *node_ins, const INT max_nodes)
 *
 * \brief Marks the simplices with more than max_nodes of the given points
 *
 * \param sc         The finest level, from scfinest(scglobal)
 * \param scglobal   Simplicial complex with all levels
 * \param nstar      Number of points
 * \param xstar      The coordinates, point by point
 * \param node_ins   Which points are in which simplices: icsr_create(0,0,0) before
 *                   the first level, and then updated here
 * \param max_nodes  Largest number of points in a simplex which is not marked
 *
 * \return  Nonzero for the marked simplices of sc. On level 0 all simplices with a
 *          point are marked.
 */
ivector mark_around_pts(scomplex* sc, scomplex* scglobal, INT nstar,
                               REAL* xstar, iCSRmat* node_ins,
                               const INT max_nodes) {
  /* scglobal is the global sc that contains all refinements */
  iCSRmat ins_node;
  dCSRmat xins_node, xnode_ins;
  INT* ii, *jj;
  INT dim = scglobal->dim, dim1 = dim + 1, n = sc->dim, n1 = n + 1, ns = sc->ns;
  INT nzw = -10, jstar, jk, p, pj, j = -1, iwa, iwb;
  /* un-mark everything */
  ivector marked =
      ivec_create(sc->ns);  // this is only created on the top level....
  for (j = 0; j < ns; j++) marked.val[j] = FALSE;
  //  for(j=0;j<ns;j++) marked.val[j]=TRUE;
  //  bail out if no points
  if (!nstar || (xstar == NULL)) return marked;
  INT* scnjn = NULL;
  REAL* xstar0 = NULL;
  //  fprintf(stdout,"\nlevel=%d",scglobal->level);
  if (!(scglobal->level)) {
    // on the coarsest level we need to set the matrix as for a first time:
    node_ins->row = nstar;
    node_ins->col = scglobal->ns;
    node_ins->IA = calloc((nstar + 1), sizeof(INT));
    nzw = 0;
    node_ins->IA[0] = nzw;
    for (jstar = 0; jstar < nstar; ++jstar) {
      xstar0 = xstar + jstar * dim;
      for (j = 0; j < scglobal->ns; j++) {
        scnjn = scglobal->nodes + j * dim1;
        // check if the point is inside the simplex.
        if (!xins(dim, scnjn, scglobal->x, xstar0)) {
          nzw++;
        }
      }
      node_ins->IA[jstar + 1] = nzw;
    }
    node_ins->nnz = node_ins->IA[nstar];
    // now run again, this time filling in the points:
    node_ins->JA = calloc(node_ins->nnz, sizeof(INT));
    nzw = 0;
    for (jstar = 0; jstar < nstar; ++jstar) {
      xstar0 = xstar + jstar * dim;
      for (j = 0; j < scglobal->ns; j++) {
        scnjn = scglobal->nodes + j * dim1;
        // check if the point is inside the simplex.
        if (!xins(dim, scnjn, scglobal->x, xstar0)) {
          node_ins->JA[nzw] = j;
          marked.val[j] = TRUE;
          nzw++;
        }
      }
    }
    //
  } else {
    //    haz_scomplex_print(scglobal,0,__FUNCTION__);
    ins_node = icsr_create(node_ins->col, node_ins->row, node_ins->nnz);
    xins_node = dcsr_create(0, 0, 0);
    xins_node.row = ins_node.row;
    xins_node.col = ins_node.col;
    xins_node.nnz = ins_node.nnz;
    xins_node.IA = ins_node.IA;
    xins_node.JA = ins_node.JA;
    xins_node.val = NULL;
    // input:
    xnode_ins = dcsr_create(0, 0, 0);
    xnode_ins.row = node_ins->row;
    xnode_ins.col = node_ins->col;
    xnode_ins.nnz = node_ins->nnz;
    xnode_ins.IA = node_ins->IA;
    xnode_ins.JA = node_ins->JA;
    xnode_ins.val = NULL;
    // transpose
    dcsr_transz(&xnode_ins, NULL, &xins_node);
    //    fprintf(stdout,"\nNS=%d",scglobal->ns);fflush(stdout);
    //    icsr_write_icoo("ins_node.txt",&ins_node);
    /* INT nzw=0; */
    INT pjiter;
    nzw = 0;
    // first run compute nonzeroes:
    for (j = 0; j < scglobal->ns; j++) {
      // we do the finest level only!
      if (scglobal->child0[j] < 0 || scglobal->childn[j] < 0) {
        pj = scglobal->parent[j];
        p = pj;
        if (pj < 0) pj = j;
        //	fprintf(stdout,"\nj=%d,p=%d;pj=%d,ins_node.row=%d",j,p,pj,ins_node.row);fflush(stdout);
        pjiter = 0;
        while (pj >= ins_node.row) {
          pj = scglobal->parent[pj];
          pjiter++;
          if (pjiter > scglobal->level) {
            // stop w err if this is not working.
            fprintf(stderr,
                    "%%%%****ERROR (%s): ancestor not found in refinement tree "
                    "for element %lld on level=%lld\n%%%%****Exiting....",
                    __FUNCTION__, (long long int)j,
                    (long long int)scglobal->level);
            exit(16);
          }
        }
        /* if(pjiter>0){ */
        /*   fprintf(stdout,"\nNew:pj[%d]==%d,pjiter=%d",j,pj,pjiter);fflush(stdout);
         */
        /* } */
        iwa = ins_node.IA[pj];
        iwb = ins_node.IA[pj + 1];
        if ((iwb - iwa) <= 0) {
          // empty simplex do nothing
          continue;
        }
        scnjn = scglobal->nodes + j * n1;
        for (jk = iwa; jk < iwb; jk++) {
          jstar = ins_node.JA[jk];
          xstar0 = xstar + jstar * n;
          // check if the point is inside the simplex.
          if (!xins(n, scnjn, scglobal->x, xstar0)) {
            // this is in, so we count it.
            nzw++;
          } else {
            // fprintf(stdout, "\nchk_node=%d", jstar);
            // print_full_mat(1, n, xstar0, "xstar0");
          }
        }
      }
    }
    // reallocate as some nodes may belong to more than 1 simplex... otherwise
    // this can be simplified.
    if (nzw > ins_node.nnz) {
      ins_node.val = realloc(ins_node.val, nzw * sizeof(INT));
      ins_node.JA = realloc(ins_node.JA, nzw * sizeof(INT));
    }
    ins_node.nnz = nzw;
    if (nzw > node_ins->nnz) {
      node_ins->JA = realloc(node_ins->JA, nzw * sizeof(INT));
    }
    node_ins->nnz = nzw;
    for (j = 0; j < ins_node.nnz; ++j) {
      ins_node.val[j] = -1;
      node_ins->JA[j] = -1;
    }
    // now run again to get the JA in val.
    jj = node_ins->JA;
    ii = ins_node.val;
    nzw = 0;
    for (j = 0; j < scglobal->ns; j++) {
      /* // check if we have marked and do nothing if we are marked: */
      /* if(marked.val[j]) {continue;} */
      // we do the finest level only!
      if (scglobal->child0[j] < 0 || scglobal->childn[j] < 0) {
        pj = scglobal->parent[j];
        if (pj < 0) pj = j;
        pjiter = 0;
        while (pj >= ins_node.row) {
          pj = scglobal->parent[pj];
          pjiter++;
          if (pjiter > scglobal->level) {
            // stop w err if this is not working.
            fprintf(stderr,
                    "%%%%****ERROR (%s): ancestor not found in refinement tree "
                    "for element %lld on level=%lld\n%%%%****Exiting....",
                    __FUNCTION__, (long long int)j,
                    (long long int)scglobal->level);
            exit(16);
          }
        }
        iwa = ins_node.IA[pj];
        iwb = ins_node.IA[pj + 1];
        if ((iwb - iwa) <= 0) {
          // empty simplex do nothing
          continue;
        }
        scnjn = scglobal->nodes + j * n1;
        for (jk = iwa; jk < iwb; jk++) {
          jstar = ins_node.JA[jk];
          xstar0 = xstar + jstar * n;
          // check if the point is inside the simplex.
          if (!xins(n, scnjn, scglobal->x, xstar0)) {
            // this is in, so we add it.
            ii[nzw] = j;      // note: ii is alias for ins_node.val
            jj[nzw] = jstar;  // note: jj is alias for node_ins->JA
                               // (node_ins->val does not exist).
            nzw++;
          } else {
            // fprintf(stdout, "\nchk_node2=%d", jstar);
            // print_full_mat(1, n, xstar0, "xstar0_2");
          }
        }  // end-for points in j-th simplex
      }    // if on finest level
    }      // endfor over all simplices
    // now we need to convert and clean up (use dcoo_2_dcsr for our particular
    // case with tmp->val used as jj.
    int i, iind, jind;
    ins_node.row = scglobal->ns;
    ins_node.col = nstar;
    ins_node.nnz = nzw;
    INT* ind = calloc((ins_node.row + 1), sizeof(INT));
    ins_node.IA = realloc(ins_node.IA, (ins_node.row + 1) * sizeof(INT));
    // initins_node.IAlize
    memset(ind, 0, sizeof(INT) * (ins_node.row + 1));
    // count number of nonzeros in each row
    for (i = 0; i < nzw; ++i) ind[ii[i] + 1]++;
    // set row pointer
    ins_node.IA[0] = 0;
    for (i = 1; i <= ins_node.row; ++i) {
      ins_node.IA[i] = ins_node.IA[i - 1] + ind[i];
      ind[i] = ins_node.IA[i];
    }

    // set column index and values
    for (i = 0; i < nzw; ++i) {
      iind = ii[i];
      jind = ind[iind];
      ins_node.JA[jind] = jj[i];
      ind[iind] = ++jind;
    }
    free(ind);
    // now all should be ready we transpose and we are done:
    ins_node.nnz = nzw;
    xins_node.row = ins_node.row;
    xins_node.col = xins_node.col;
    xins_node.nnz = ins_node.nnz;
    node_ins->col = ins_node.row;  // transpose should also have this,
    node_ins->row = ins_node.col;
    node_ins->nnz = ins_node.nnz;
    // here we need to assign the right pointers:
    xins_node.IA = ins_node.IA;
    xins_node.JA = ins_node.JA;
    xnode_ins.IA = node_ins->IA;
    xnode_ins.JA = node_ins->JA;
    dcsr_transz(&xins_node, NULL, &xnode_ins);
    //    icsr_write_icoo("ins_node.txt",&ins_node);
    //    icsr_write_icoo("node_ins.txt",node_ins);
    for (j = 0; j < sc->ns; j++) {
      marked.val[j] = FALSE;
    }
    nzw = 0;  // working
    for (j = 0; j < scglobal->ns; j++) {
      if (scglobal->child0[j] < 0 || scglobal->childn[j] < 0) {
        nzw++;
        if ((ins_node.IA[j + 1] - ins_node.IA[j]) > max_nodes) {
          /* if (scglobal->level > 100) { */
          /*   fprintf(stdout, "\ntet=%d; num_nodes=%d;nodes=[", j,ins_node.IA[j + 1] - ins_node.IA[j]); */
          /*   for (i = ins_node.IA[j]; i < ins_node.IA[j + 1]; ++i) { */
          /*     fprintf(stdout, "%d", ins_node.JA[i]); */
          /*   } */
          /*   fprintf(stdout, "];\n"); */
          /* } */
          p = abs((scglobal->child0[j] + 1));
          //	  fprintf(stdout,"\np=%d",p);fflush(stdout);
          marked.val[p] = TRUE;
        }
      }
    }
    icsr_free(&ins_node);
  }
  /* if(scglobal->level > 256){ */
  /*   fprintf(stdout,"\nnode_ins(row)=%d,node_ins(col)=%d,node_ins(nnz)=%d\n",node_ins->row,node_ins->col,node_ins->nnz);fflush(stdout);
   */
  /*   icsr_write_icoo("z123.txt",node_ins); */
  /* } */
  return marked;
}

/******************************************************************************/
/*!
 * \fn INT init_pts(const INT dim, const INT npts, REAL *pts, scomplex *sc, const REAL scale)
 *
 * \brief Maps the unit cube sc to the smallest box with the given points, enlarged
 *        by (scale-1) times its size on every side
 *
 * \param dim    The dimension
 * \param npts   Number of points
 * \param pts    The coordinates, point by point
 * \param sc     Mesh of the unit cube; its coordinates are changed
 * \param scale  The scaling, 1 for the smallest box
 *
 * \return  0
 */
INT init_pts(const INT dim, const INT npts, REAL* pts, scomplex* sc, const REAL scale) {
  INT k = 0, i, j;
  cube2simp* c2s = cube2simplex(dim);  // now we have the vertices of the unit cube in bits
  REAL* vc = calloc(4 * dim * c2s->nvcube, sizeof(REAL));
  REAL* xmintmp = vc;                                 // maps to [0...0]
  REAL* xmaxtmp = xmintmp + dim * (c2s->nvcube - 1);  // last vertex
  REAL* xmin = xmaxtmp + dim * (c2s->nvcube - 1);     // last vertex
  REAL* xmax = xmin + dim * (c2s->nvcube - 1);        // last vertex
  INT kdimi;
  for (i = 0; i < dim; i++) {
    xmax[i] = pts[i];
    xmin[i] = xmax[i];
    kdimi = dim + i;
    for (k = 1; k < npts; k++) {
      if (pts[kdimi] > xmax[i]) {
        xmax[i] = pts[kdimi];
      }
      if (pts[kdimi] < xmin[i]) {
        xmin[i] = pts[kdimi];
      }
      kdimi += dim;
    }
  }
  for (i = 0; i < dim; i++) {
    xmaxtmp[i] = xmax[i] + (scale - 1e0) * (xmax[i] - xmin[i]);
    xmintmp[i] = xmin[i] - (scale - 1e0) * (xmax[i] - xmin[i]);
  }
  for (j = 1; j < c2s->nvcube - 1; j++) {
    for (i = 0; i < dim; i++) {
      vc[j * dim + i] =
          xmintmp[i] + (xmaxtmp[i] - xmintmp[i]) * (c2s->bits[dim * j + i]);
    }
  }
  mapit(sc, vc);
  free(vc);
  cube2simp_free(c2s);
  return 0;
}

/******************************************************************************/
/*!
 * \fn scomplex **mesh_around_points(const INT dim, const INT nstar, REAL *xstar,
 *                                   const INT max_nodes_in, const INT ref_levels,
 *                                   const SHORT print_level)
 *
 * \brief Simplicial mesh of the smallest box with the given points, enlarged by
 *        1/10 on every side, refined until no simplex has more than
 *        max_nodes_in points
 *
 * \param dim           The dimension
 * \param nstar         Number of points
 * \param xstar         The coordinates, point by point (nstar*dim)
 * \param max_nodes_in  Largest number of points in a simplex (1 if not positive)
 * \param ref_levels    Largest number of refinements
 * \param print_level   Prints the size of every level if > PRINT_NONE
 *
 * \return  Array with one simplicial complex, the finest mesh. Free it with
 *          haz_scomplex_free(sc[0]) and then free(sc).
 */
scomplex** mesh_around_points(const INT dim, const INT nstar, REAL* xstar,
                              const INT max_nodes_in, const INT ref_levels,
                              const SHORT print_level) {
  INT j, k;
  scomplex** sc_all = mesh_cube_init(dim, (INT)1, (INT)0); //number of divisions =1
  scomplex* sc_dimbig = sc_all[0];
  scomplex* sctop = NULL;
  ivector marked;
  INT kmarked;
  iCSRmat node_ins;
  init_pts(dim, nstar, xstar, sc_dimbig, (REAL)1.1);// scale by 1.1 to
                                                      // contain the
                                                      // network's
                                                      // interpolationm
                                                      // radius.
  node_ins = icsr_create(0, 0, 0);// sparse matrix giving the correspondence: (1d-node)->(3d-simplex)
  //
  INT max_nodes = max_nodes_in;
  if (max_nodes_in <= 0) max_nodes = 1;
  for (j = 0; j < ref_levels; j++) {
    sctop = scfinest(sc_dimbig);
    /* MARK: marked is an ivector with num.rows=the number of
     *       simplices; its componenets are nonzero if the simplex
     *       is marked for refinement and 0 if it is not marked for
     *       refinement.
     */
    marked = mark_around_pts(sctop, sc_dimbig, nstar, xstar, &node_ins, (const INT)max_nodes);
    kmarked = 0;
    for (k = 0; k < marked.row; ++k)
      if (marked.val[k]) kmarked++;
    if (print_level > PRINT_NONE) fprintf(stdout,
            "\n|lvl=%2lld|simplices[%2lld:%2lld]=%12lld|simplices[%2lld]=%"
            "12lld|vertices[%2lld]=%12lld|marked=%lld",
            (long long int)j, 0LL, (long long int)j,
            (long long int)sc_dimbig->ns, (long long int)j,
            (long long int)sctop->ns, (long long int)j,
            (long long int)sc_dimbig->nv, (long long int)kmarked);
    fflush(stdout);
    refine(1, sc_dimbig, &marked);
    if (!kmarked) {
      if (print_level > PRINT_NONE) fprintf(stdout,
              "\nDone:There were no simplices containing > %lld points from the 1d network.\n",
              (long long)(max_nodes));
    }
    ivec_free(&marked);
    haz_scomplex_free(sctop);
    if (!kmarked) break;
  }
  icsr_free(&node_ins);
  /*  MAKE sc to be the finest grid only */
  //  icsr_write_icoo("parent_v.zcoo",sc_dimbig->parent_v);
  scfinalize(sc_dimbig, NULL, (INT)1);
  return sc_all;
}
