/*********** HAZMATH FUNCTIONS and INCLUDES ***************************/
#include "hazmath.h"
#include "definitions_xd_1d.h"
#include "supporting_xd_1d.h"
/******************************************************/
#ifndef SPATIAL_DIMENSION
#define SPATIAL_DIMENSION 2
#endif
#ifndef MAX_NODES_PER_SIMPLEX
#define MAX_NODES_PER_SIMPLEX 1
#endif
#ifndef REF_LEVELS
#define REF_LEVELS 100
#endif
///////////////////////////////////////////////////////////////////////////////
/* Mesh the cube [0,1]^dimbig around the 1d network read from idir, refining
 * until no simplex contains more than max_nodes_in network nodes (at most
 * ref_levels_in levels); writes the 1d and dimbig-d grids (vtu) to odir.
 * Called from run_meshing.py through ctypes: the integer arguments are long
 * long (ctypes.c_longlong) whatever the width of INT. */
INT xd_1d_lib(const long long dimbig_in, const long long max_nodes_ll,
              const long long ref_levels_ll, const char* idir, const char* odir) {
  INT dimbig = (INT)dimbig_in, max_nodes_in = (INT)max_nodes_ll,
      ref_levels_in = (INT)ref_levels_ll;
  data_1d g;
  //init 1d struct
  /* fprintf(stdout,"\n%%%%%%In %s:\n%%%%%%DIMBIG=%lld\nMAX_NODES=%lld\nREF_LEVELS=%lld\nINPUT=%s\nOUTPUT=%s", \ */
  /* 	  __FUNCTION__, */
  /* 	  (long long)dimbig,					\ */
  /* 	  (long long)max_nodes_in,				\ */
  /* 	  (long long)ref_levels_in,				\ */
  /* 	  idir,							\ */
  /* 	  odir); */
  data_1d_init(dimbig, idir, odir, &g);
  INT dim = g.dimbig;//
  getdata_1d(&g);
  ////////////// read all 1d data.
  /* fprintf(stdout, "\nnv=%d,nvadd=%d,nseg=%d\n", g.nv, g.nvadd, g.nseg);  fflush(stdout); */
  //  form the complex:
  scomplex* sc_dim = haz_scomplex_init(g.dim, g.nvadd, g.nvadd, g.dimbig);
  dvector seg_r = dvec_create(sc_dim->ns);  // segment_radius;
  clock_t clk_1dmesh_start = clock();
  special_1d(sc_dim, &g, &seg_r);
  clock_t clk_1dmesh_end = clock();
  //
  /* fp=fopen("coords.txt","w"); */
  /* for(k=0;k<sc_dim->nv;k++){ */
  /*   for(j=0;j<sc_dim->nbig;j++){ */
  /*     fprintf(fp," %23.16e",sc_dim->x[k*sc_dim->nbig+j]); */
  /*   } */
  /*   fprintf(fp,"\n"); */
  /* } */
  /* fclose(fp); */
  // sc_write_gmsh("1d_graph.msh",sc_dim,0); //
  /* WRITE THE OUTPUT vtu file for paraview:    */
  vtu_data vdata;
  vtu_data_init(sc_dim, &vdata);
  vdata.dcell = realloc(vdata.dcell, (vdata.ndcell + 1) * sizeof(REAL*));
  vdata.names_dcell = realloc(vdata.names_dcell, (vdata.ndcell + 1) * sizeof(char*));
  vdata.dcell[vdata.ndcell] = seg_r.val;
  vdata.names_dcell[vdata.ndcell] = strdup("thickness");
  vdata.ndcell++;                         // increase with one;
  // write the 1d vtu:
  char* fvtu = strdup(g.fvtu_1d);
  g.fvtu_1d = str_add_dim(max_nodes_in, fvtu, ".vtu"); free(fvtu);
  sc_write_vtk(g.fvtu_1d, &vdata);
  //free the vdata with variable names etc
  vtu_data_free(&vdata);
  // free 1d data;
  dvec_free(&seg_r);
  //
  //  fprintf(stdout,"\n%%%%Meshing in dimension=%lld ...",(long long )dim);
  clock_t clk_3dmesh_start = clock();
  INT nstar = sc_dim->nv;
  REAL* xstar = calloc(nstar * dim, sizeof(REAL));
  memcpy(xstar, sc_dim->x, nstar * dim * sizeof(REAL));
  if (sc_dim) haz_scomplex_free(sc_dim);
  scomplex** sc_all = mesh_around_points(dim, nstar, xstar, max_nodes_in, ref_levels_in, 1);
  scomplex* sc_dimbig = sc_all[0];
  free(xstar);
  //
  clock_t clk_3dmesh_end = clock();
  //
  vtu_data_init(sc_dimbig, &vdata);
  fvtu = strdup(g.fvtu_3d);
  g.fvtu_3d = str_add_dim(max_nodes_in, fvtu, ".vtu"); free(fvtu);
  //fvtu = strdup(g.fvtu_1d);
  //g.fvtu_1d = str_add_dim(max_nodes,fvtu,".vtu"); free(fvtu);
  sc_write_vtk(g.fvtu_3d, &vdata);
  vtu_data_free(&vdata);
  /*FREE: the input grid is freed here, because it has the filenames in it*/
  //  input_grid_free(g3d);
  //  haz_scomplex_print(sc_dimbig,0,__FUNCTION__);
  fprintf(stdout, "\n%%%%%%CPUtime(1d-mesh)     = %10.3f sec\n%%%%%%CPUtime(%dd-mesh) = %10.3f sec\n",
          (REAL)(clk_1dmesh_end - clk_1dmesh_start) / CLOCKS_PER_SEC, g.dimbig,
          (REAL)(clk_3dmesh_end - clk_3dmesh_start) / CLOCKS_PER_SEC);
  ////////////////////////////////////////////////////////////////////////////////
  data_1d_free(&g);
  haz_scomplex_free(sc_dimbig);
  free(sc_all);
  return 0;
}
///////////////////////////////////////////////////////////////////////////////
int main(int argc, char* argv[]) {
  return (int)xd_1d_lib(SPATIAL_DIMENSION, MAX_NODES_PER_SIMPLEX, REF_LEVELS,
                   "./input/1d_nets_2d/", "./output/");
}
