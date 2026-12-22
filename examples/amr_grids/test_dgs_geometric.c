/*! \file examples/amr_grids/test_dgs_geometric.c
 *
 *  Created by Ludmil Zikatanov on 20261104.
 *  Copyright 2026__HAZMATH__. All rights reserved.
 *
 *  \note Tests bisection on a grid from an input file: DGS with the greedy
 *  vertex coloring (coloring = 0), DGS with the coloring using the edge
 *  lengths, dgs_init_geometric (coloring = 1, the default in refine()), or
 *  bisection at the longest edge (coloring = 2).
 *  No adaptive loop: test "L" refines nlev times the leaves containing
 *  vertex 0 of the initial mesh or the barycenter of the middle initial
 *  simplex; test "U" bisects all leaves nlev times.
 *  Prints: conformity (bad facets), number of similarity classes (sorted
 *  edge lengths / longest, 3 digits), and the minimal ratio shortest /
 *  longest edge. Writes the leaf mesh as VTU for dim <= 3.
 *
 *  Usage: ./test_dgs_geometric.ex <grid input> <coloring 0|1|2> <L|U> <nlev> <out.vtu>
 *
 *  \modified 20261104 (ltz with the help of Claude (Anthropic))
 */
#include "hazmath.h"

static INT g_ne;
static int cmp_sig(const void* a, const void* b) {
  const INT* x = (const INT*)a;
  const INT* y = (const INT*)b;
  for (INT k = 0; k < g_ne; k++)
    if (x[k] != y[k]) return (x[k] < y[k]) ? -1 : 1;
  return 0;
}
static int cmp_real(const void* a, const void* b) {
  REAL x = *(const REAL*)a, y = *(const REAL*)b;
  return (x < y) ? -1 : (x > y);
}

int main(int argc, char* argv[]) {
  if (argc < 6) {
    fprintf(stderr, "usage: %s <grid input> <coloring 0|1|2> <L|U> <nlev> <out.vtu>\n", argv[0]);
    return 1;
  }
  const char* grid_file = argv[1];
  INT coloring = atoi(argv[2]);
  char test = argv[3][0];
  INT nlev = atoi(argv[4]);
  const char* fvtu = argv[5];

  config_z config = get_input(grid_file);
  input_grid* g = input_grid_alloc();
  config2vars_amr(&config, g);
  free_config(&config);
  input_grid_set_output(g, grid_file);
  scomplex** sc_all = generate_initial_grid(g);
  scomplex* sc = sc_all[0];
  INT dim = sc->dim, n1 = dim + 1, nbig = sc->nbig, i, j, k, lev;
  INT ns0 = sc->ns;

  INT nlong = -1, nlong0 = -1, method = 0;
  sc->bisection_type = coloring;
  if (coloring == BISECT_DGS_LENGTH) method = dgs_init_geometric(sc, &nlong, &nlong0);

  /* the two points for test L: vertex 0 and the barycenter of simplex ns/2 */
  REAL* pts = (REAL*)calloc(2 * nbig, sizeof(REAL));
  for (k = 0; k < nbig; k++) pts[k] = sc->x[k];
  {
    INT* el = sc->nodes + (ns0 / 2) * n1;
    for (k = 0; k < nbig; k++) {
      for (j = 0; j < n1; j++) pts[nbig + k] += sc->x[el[j] * nbig + k];
      pts[nbig + k] /= (REAL)n1;
    }
  }

  for (lev = 0; lev < nlev; lev++) {
    if (test == 'U') {
      refine(1, sc, NULL);
    } else {
      scomplex* sctop = scfinest(sc);
      ivector mark = ivec_create(sctop->ns);
      INT nm = 0;
      for (i = 0; i < sctop->ns; i++) {
        mark.val[i] = 0;
        for (k = 0; k < 2; k++)
          if (!xins(dim, sctop->nodes + i * n1, sctop->x, pts + k * nbig)) { mark.val[i] = 1; nm++; break; }
      }
      if (nm) refine(1, sc, &mark);
      ivec_free(&mark);
      haz_scomplex_free(sctop);
      if (!nm) break;
    }
  }

  scfinalize(sc, NULL, (INT)1);
  INT nbad = sc_conformity_check(sc);

  /* similarity classes and minimal shortest/longest edge ratio */
  INT ne = n1 * dim / 2;
  INT* sig = (INT*)malloc(sc->ns * ne * sizeof(INT));
  REAL* len = (REAL*)malloc(ne * sizeof(REAL));
  REAL rmin = 1.0;
  for (i = 0; i < sc->ns; i++) {
    INT* el = sc->nodes + i * n1;
    INT m = 0;
    for (j = 0; j < n1; j++)
      for (k = j + 1; k < n1; k++) {
        REAL d2 = 0.0;
        for (INT c = 0; c < nbig; c++) {
          REAL t = sc->x[el[j] * nbig + c] - sc->x[el[k] * nbig + c];
          d2 += t * t;
        }
        len[m++] = sqrt(d2);
      }
    qsort(len, ne, sizeof(REAL), cmp_real);
    if (len[0] / len[ne - 1] < rmin) rmin = len[0] / len[ne - 1];
    for (m = 0; m < ne; m++) sig[i * ne + m] = (INT)floor(1000.0 * len[m] / len[ne - 1] + 0.5);
  }
  g_ne = ne;
  qsort(sig, sc->ns, ne * sizeof(INT), cmp_sig);
  INT ncls = (sc->ns > 0) ? 1 : 0;
  for (i = 1; i < sc->ns; i++)
    if (cmp_sig(sig + (i - 1) * ne, sig + i * ne)) ncls++;
  free(sig); free(len);

  fprintf(stdout, "RESULT dim=%lld coloring=%lld method=%lld longest_first=%lld/%lld (default %lld) test=%c nlev=%lld"
          " ns0=%lld ns=%lld nv=%lld bad_facets=%lld classes=%lld min_edge_ratio=%.4f\n",
          (long long)dim, (long long)coloring, (long long)method, (long long)nlong, (long long)ns0,
          (long long)nlong0, test, (long long)nlev, (long long)ns0, (long long)sc->ns, (long long)sc->nv,
          (long long)nbad, (long long)ncls, rmin);

  if (dim <= 3) {
    vtu_data vdata;
    vtu_data_init(sc, &vdata);
    sc_write_vtk((char*)fvtu, &vdata);
    vtu_data_free(&vdata);
  }
  free(pts);
  haz_scomplex_free(sc);
  free(sc_all);
  input_grid_free(g);
  return 0;
}
