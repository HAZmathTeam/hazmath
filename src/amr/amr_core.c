/*! \file src/amr/amr_core.c
 *
 *  Authors: James Adler, Xiaozhe Hu, and Ludmil Zikatanov
 *           HAZmath (https://hazmath.net)
 *           Created with the help of Claude (Anthropic)
 *
 *  Copyright 2017__HAZMATH__. All rights reserved.
 *
 *  \note Core refinement routines: DGS bisection (Diening-Gehring-Storn
 *        2025), vertex coloring, simplex addition, and make_uniform_mesh.
 *        Extracted from scomplex.c 20260322.
 */
#include "hazmath.h"
/**********************************************************************/
/* Array capacities during one refinement pass.
 *
 * Outside refine() the hierarchy arrays of an scomplex have exactly
 * ns (resp. nv, nnz of parent_v) entries, and other code relies on
 * this (it reallocates them to exact sizes). During a refinement pass
 * refine() calls amr_cap_begin(); haz_add_simplex then grows the arrays
 * geometrically (amortized O(1) per new simplex instead of a copy of
 * every array per bisection), and amr_cap_end() trims them back to the
 * exact sizes. For any other sc (amr_cap.sc != sc) the growth is exact,
 * as before. Refinement is not reentrant, so one static record suffices.
 */
static struct {
  scomplex* sc;
  INT ns_cap, nv_cap, pv_cap;
} amr_cap = {NULL, 0, 0, 0};
/* realloc the arrays sized by ns to hold cap simplices */
static void amr_resize_ns(scomplex* sc, INT cap) {
  INT n1 = sc->dim + 1;
  sc->nbr = realloc(sc->nbr, (cap * n1) * sizeof(INT));
  sc->nodes = realloc(sc->nodes, (cap * n1) * sizeof(INT));
  sc->gen = realloc(sc->gen, cap * sizeof(INT));
  sc->marked = realloc(sc->marked, cap * sizeof(INT));
  sc->flags = realloc(sc->flags, cap * sizeof(INT));
  sc->parent = realloc(sc->parent, cap * sizeof(INT));
  sc->child0 = realloc(sc->child0, cap * sizeof(INT));
  sc->childn = realloc(sc->childn, cap * sizeof(INT));
  sc->vols = realloc(sc->vols, cap * sizeof(REAL));
}
/* realloc the arrays sized by nv to hold cap vertices */
static void amr_resize_nv(scomplex* sc, INT cap) {
  sc->x = realloc(sc->x, (cap * sc->nbig) * sizeof(REAL));
  sc->bndry = realloc(sc->bndry, cap * sizeof(INT));
  sc->csys = realloc(sc->csys, cap * sizeof(INT));
  sc->parent_v->IA = realloc(sc->parent_v->IA, (cap + 1) * sizeof(INT));
  if (sc->gen_N) sc->gen_N = realloc(sc->gen_N, cap * sizeof(INT));
}
/* realloc parent_v->JA, parent_v->val to hold cap entries */
static void amr_resize_pv(scomplex* sc, INT cap) {
  sc->parent_v->JA = realloc(sc->parent_v->JA, cap * sizeof(INT));
  sc->parent_v->val = realloc(sc->parent_v->val, cap * sizeof(INT));
}
static void amr_cap_begin(scomplex* sc) {
  amr_cap.sc = sc;
  amr_cap.ns_cap = sc->ns;
  amr_cap.nv_cap = sc->nv;
  amr_cap.pv_cap = sc->parent_v->nnz;
}
static void amr_cap_end(scomplex* sc) {
  if (amr_cap.sc != sc) return;
  if (amr_cap.ns_cap != sc->ns) amr_resize_ns(sc, sc->ns);
  if (amr_cap.nv_cap != sc->nv) amr_resize_nv(sc, sc->nv);
  if (amr_cap.pv_cap != sc->parent_v->nnz) amr_resize_pv(sc, sc->parent_v->nnz);
  amr_cap.sc = NULL;
  amr_cap.ns_cap = amr_cap.nv_cap = amr_cap.pv_cap = 0;
}
/* new capacity: doubling inside a pass on amr_cap.sc, exact otherwise */
static INT amr_new_cap(scomplex* sc, INT cap, INT need) {
  if (amr_cap.sc != sc) return need;
  INT c = 2 * cap;
  return (c < need) ? need : c;
}
/**********************************************************************/
/*!
 * \fn INT haz_add_simplex(INT is, scomplex *sc,REAL *xnew, INT *pv,
 *                         INT ibnew,INT csysnew,INT nsnew, INT nvnew)
 *
 * \brief Appends the two children of simplex is (and the new vertex,
 *        if nvnew > sc->nv) to the hierarchy arrays.
 *
 * \note During a refinement pass (amr_cap_begin) the arrays grow
 *       geometrically; otherwise they are reallocated to the exact size.
 *
 */
INT haz_add_simplex(INT is, scomplex* sc, REAL* xnew, INT* pv, INT ibnew,
                    INT csysnew, INT nsnew, INT nvnew) {
  /* adds nodes and coords as well */
  INT dim = sc->dim, nbig = sc->nbig, n1 = dim + 1, nv = sc->nv;  // ns=sc->ns;
  INT ks0 = sc->child0[is], ksn = sc->childn[is];
  INT isc0 = ks0 * n1, iscn = ksn * n1;
  //  INT *dsti,*srci;
  INT j, j0, jn, nnz_pv;
  REAL* dstr;
  INT tracked = (amr_cap.sc == sc);
  /* grow the arrays sized by ns (all of them, before any is written) */
  {
    INT cap = tracked ? amr_cap.ns_cap : sc->ns;
    if (nsnew > cap || !tracked) {
      INT c = amr_new_cap(sc, cap, nsnew);
      amr_resize_ns(sc, c);
      if (tracked) amr_cap.ns_cap = c;
    }
  }
  /* nodes  AND neighbors */
  for (j = 0; j < n1; j++) {
    j0 = isc0 + j;
    jn = iscn + j;
    //
    sc->nodes[j0] = -1;
    sc->nbr[j0] = -1;
    sc->nodes[jn] = -1;
    sc->nbr[jn] = -1;
  }
  // new vertex (if any!!!)
  if (nvnew != nv) {
    INT cap = tracked ? amr_cap.nv_cap : nv;
    if (nvnew > cap || !tracked) {
      INT c = amr_new_cap(sc, cap, nvnew);
      amr_resize_nv(sc, c);
      if (tracked) amr_cap.nv_cap = c;
    }
    dstr = (sc->x + nv * nbig);
    memcpy(dstr, xnew, dim * sizeof(REAL));
    if (xnew) free(xnew);
    sc->bndry[nv] = ibnew;
    sc->csys[nv] = csysnew;
    nnz_pv = sc->parent_v->nnz;
    sc->parent_v->row = nvnew;
    sc->parent_v->col = nv;
    cap = tracked ? amr_cap.pv_cap : nnz_pv;
    if (nnz_pv + 2 > cap || !tracked) {
      INT c = amr_new_cap(sc, cap, nnz_pv + 2);
      amr_resize_pv(sc, c);
      if (tracked) amr_cap.pv_cap = c;
    }
    sc->parent_v->JA[nnz_pv] = pv[0];
    sc->parent_v->JA[nnz_pv + 1] = pv[1];
    sc->parent_v->val[nnz_pv] = sc->level + 1;
    sc->parent_v->val[nnz_pv + 1] = sc->level + 1;
    sc->parent_v->nnz += 2;
    sc->parent_v->IA[nvnew] = sc->parent_v->nnz;
    /* fprintf(stdout,"\nnv=%d;
     * nvnew=%d;nnz_pv=%d(pv[0]=%d,pv[1]=%d)",nv,nvnew,sc->parent_v->nnz,pv[0],pv[1]);
     */
  }
  // generation
  sc->gen[ks0] = sc->gen[is] + 1;
  sc->gen[ksn] = sc->gen[is] + 1;
  // marked
  sc->marked[ks0] = sc->marked[is];
  sc->marked[ksn] = sc->marked[is];
  // flags
  sc->flags[ks0] = sc->flags[is];
  sc->flags[ksn] = sc->flags[is];
  // parents
  sc->parent[ks0] = is;
  sc->parent[ksn] = is;
  // child0
  sc->child0[ks0] = -1;
  sc->child0[ksn] = -1;
  // childn
  sc->childn[ks0] = -1;
  sc->childn[ksn] = -1;
  // volumes: allocated above, computed at the end of refine()
  // scalars
  sc->ns = nsnew;
  sc->nv = nvnew;
  return 0;
}
/**********************************************************************/
/*!
 * \fn static INT set_color(scomplex *sc, INT *color)
 *
 * \brief Generalized coloring with N+1 colors (Algorithm 2 from
 *        Diening, Gehring, Storn, "Adaptive Mesh Refinement for
 *        Arbitrary Initial Triangulations", Found. Comput. Math.,
 *        2025, DOI: 10.1007/s10208-025-09698-7).
 *
 *        Assigns to each vertex the smallest color not already
 *        attained by a neighboring vertex. The number of colors N+1
 *        is bounded by the maximal vertex degree + 1.
 *
 * \param sc     I: simplicial complex (uses nodes, ns, nv, n)
 * \param color  O: array of size nv; color[v] in {0,...,N}
 *
 * \return N (the largest color assigned)
 */
static INT set_color(scomplex* sc, INT* color) {
  INT nv = sc->nv, ns = sc->ns, dim = sc->dim;
  INT n1 = dim + 1, i, j, k, v, w, c;
  /* Build vertex-to-vertex adjacency from the element connectivity.
     We use a simple approach: for each simplex, all pairs of its
     vertices are neighbors. We store adjacency in CSR format. */
  /* Step 1: count edges per vertex (upper bound via element connectivity) */
  INT* deg = (INT*)calloc(nv, sizeof(INT));
  for (i = 0; i < ns; i++) {
    INT* el = sc->nodes + i * n1;
    for (j = 0; j < n1; j++) {
      deg[el[j]] += dim; /* at most dim neighbors per element */
    }
  }
  /* Allocate adjacency lists (with room for duplicates; we handle them) */
  INT* adjptr = (INT*)calloc(nv + 1, sizeof(INT));
  adjptr[0] = 0;
  for (i = 0; i < nv; i++) adjptr[i + 1] = adjptr[i] + deg[i];
  INT nnz_adj = adjptr[nv];
  INT* adjind = (INT*)malloc(nnz_adj * sizeof(INT));
  INT* pos = (INT*)calloc(nv, sizeof(INT)); /* current insert position */
  for (i = 0; i < ns; i++) {
    INT* el = sc->nodes + i * n1;
    for (j = 0; j < n1; j++) {
      v = el[j];
      for (k = 0; k < n1; k++) {
        if (k == j) continue;
        w = el[k];
        adjind[adjptr[v] + pos[v]] = w;
        pos[v]++;
      }
    }
  }
  free(pos);
  free(deg);
  /* Step 2: greedy coloring */
  INT max_color = 0;
  /* max possible colors is bounded by max vertex degree + 1;
     for safety allocate nv+1 entries */
  INT* used =
      (INT*)calloc(nv + 1, sizeof(INT)); /* flag array: used[c]=v+1 means color
                                            c is used by a neighbor of v */
  for (v = 0; v < nv; v++)
    color[v] = -1; /* uncolored = infinity in the paper */
  for (v = 0; v < nv; v++) {
    /* Mark colors used by neighbors of v */
    for (j = adjptr[v]; j < adjptr[v + 1]; j++) {
      w = adjind[j];
      if (color[w] >= 0) used[color[w]] = v + 1; /* mark as used for vertex v */
    }
    /* Find smallest color not used by any neighbor */
    for (c = 0;; c++) {
      if (used[c] != v + 1) {
        color[v] = c;
        break;
      }
    }
    if (c > max_color) max_color = c;
  }
  free(used);
  free(adjind);
  free(adjptr);
  return max_color; /* N */
}
/**********************************************************************/
/*!
 * \fn static void dgs_initialize(scomplex *sc, INT *color, INT N)
 *
 * \brief Maubach initialization using a generalized coloring
 *        (Definition 2 from Diening, Gehring, Storn, "Adaptive Mesh
 *        Refinement for Arbitrary Initial Triangulations",
 *        Found. Comput. Math., 2025,
 *        DOI: 10.1007/s10208-025-09698-7).
 *
 *        For each initial simplex T with vertices v0,...,vn, we sort
 *        the vertices so that c(v_j) < c(v_{j+1}) for all j.  Then
 *        the tagged simplex is:
 *          T = [vn, v0, v1,...,v_{n-1}]_n  if c(vn) == N
 *          T = [v0, v1,...,vn]_n            otherwise
 *        The tag gamma = n for all initial simplices.
 *
 * \param sc     I/O: simplicial complex (nodes are reordered in place)
 * \param color  I: vertex coloring array of size nv
 * \param N      I: the largest color
 */
static void dgs_initialize(scomplex* sc, INT* color, INT N) {
  INT ns = sc->ns, nv = sc->nv, dim = sc->dim, n1 = dim + 1;
  INT i, j;
  /* Allocate gen_N and set initial values: gen_N(v) = -color(v) */
  sc->gen_N = (INT*)calloc(nv, sizeof(INT));
  sc->dgs_N = N;
  for (i = 0; i < nv; i++) sc->gen_N[i] = -color[i];
  /* Sort each simplex by DECREASING gen_N */
  for (i = 0; i < ns; i++) {
    INT* el = sc->nodes + i * n1;
    for (j = 0; j < n1; j++)
      for (INT k = j + 1; k < n1; k++)
        if (sc->gen_N[el[j]] < sc->gen_N[el[k]]) {
          INT t = el[j]; el[j] = el[k]; el[k] = t;
        }
    sc->gen[i] = 0;
  }
  /* nbr is not reordered — it will be set to -1 for children
     and rebuilt by find_nbr in scfinalize */
}
/**********************************************************************/
/* Geometry-aware DGS coloring                                      */
/* All steps are linear in ns and nv: local work per simplex, CSR     */
/* adjacency, breadth first search, flag arrays.                      */
/**********************************************************************/
/* Longest edge {a,b} of simplex el: strict order by length, ties
   (relative 1e-10) broken by the smaller sorted pair of vertex indices. */
static void dgs_longest_edge(const scomplex* sc, const INT* el, INT* a_out, INT* b_out) {
  INT n1 = sc->dim + 1, nbig = sc->nbig, i, j, k;
  REAL best = -1.0;
  INT ba = -1, bb = -1;
  for (i = 0; i < n1; i++)
    for (j = i + 1; j < n1; j++) {
      INT lo = el[i] < el[j] ? el[i] : el[j];
      INT hi = el[i] < el[j] ? el[j] : el[i];
      REAL d2 = 0.0;
      for (k = 0; k < nbig; k++) {
        REAL t = sc->x[lo * nbig + k] - sc->x[hi * nbig + k];
        d2 += t * t;
      }
      INT take = 0;
      if (ba < 0 || d2 > best * (1.0 + 1e-10)) take = 1;
      else if (d2 >= best * (1.0 - 1e-10) && (lo < ba || (lo == ba && hi < bb))) take = 1;
      if (take) { best = d2; ba = lo; bb = hi; }
    }
  *a_out = ba; *b_out = bb;
}
/* First bisection edge of an initial simplex for coloring (color, N):
   the two largest colors if color N is present, else the smallest and
   the largest color (Lemma 1 of the note). Returned as a sorted pair. */
static void dgs_first_edge(const INT* el, INT n1, const INT* color, INT N, INT* a_out, INT* b_out) {
  INT imin = 0, imax = 0, i2 = -1, i;
  for (i = 1; i < n1; i++) {
    if (color[el[i]] < color[el[imin]]) imin = i;
    if (color[el[i]] > color[el[imax]]) imax = i;
  }
  for (i = 0; i < n1; i++)
    if (i != imax && (i2 < 0 || color[el[i]] > color[el[i2]])) i2 = i;
  INT a = (color[el[imax]] == N) ? el[i2] : el[imin], b = el[imax];
  *a_out = a < b ? a : b;
  *b_out = a < b ? b : a;
}
/* number of simplices whose first bisection edge is their longest edge */
static INT dgs_score(const scomplex* sc, const INT* color, INT N, const INT* la, const INT* lb) {
  INT n1 = sc->dim + 1, i, a, b, cnt = 0;
  for (i = 0; i < sc->ns; i++) {
    dgs_first_edge(sc->nodes + i * n1, n1, color, N, &a, &b);
    if (a == la[i] && b == lb[i]) cnt++;
  }
  return cnt;
}
/* Coloring with exactly dim+1 colors by breadth first search over facet
   neighbors (Lemma 2 of the note). Returns 1 on success, 0 if no such
   coloring exists. Requires sc->nbr. */
static INT dgs_color_minimal(const scomplex* sc, INT* color) {
  INT ns = sc->ns, nv = sc->nv, n1 = sc->dim + 1, i, j, k, s;
  INT* queue = (INT*)malloc(ns * sizeof(INT));
  INT* seen = (INT*)calloc(ns, sizeof(INT));
  INT have[64];
  INT ok = (n1 <= 64);
  for (i = 0; i < nv; i++) color[i] = -1;
  for (s = 0; s < ns && ok; s++) {
    if (seen[s]) continue;
    INT qh = 0, qt = 0;
    queue[qt++] = s; seen[s] = 1;
    while (qh < qt && ok) {
      INT t = queue[qh++];
      const INT* el = sc->nodes + t * n1;
      for (k = 0; k < n1; k++) have[k] = 0;
      for (j = 0; j < n1; j++) {
        INT c = color[el[j]];
        if (c >= 0) {
          if (have[c]) { ok = 0; break; }
          have[c] = 1;
        }
      }
      if (!ok) break;
      k = 0;
      for (j = 0; j < n1; j++)
        if (color[el[j]] < 0) {
          while (have[k]) k++;
          color[el[j]] = k; have[k] = 1;
        }
      for (j = 0; j < n1; j++) {
        INT t2 = sc->nbr[t * n1 + j];
        if (t2 >= 0 && !seen[t2]) { seen[t2] = 1; queue[qt++] = t2; }
      }
    }
  }
  /* a vertex colored after a simplex was processed may still conflict */
  for (i = 0; i < ns && ok; i++) {
    const INT* el = sc->nodes + i * n1;
    for (k = 0; k < n1; k++) have[k] = 0;
    for (j = 0; j < n1; j++) {
      INT c = color[el[j]];
      if (c < 0 || have[c]) { ok = 0; break; }
      have[c] = 1;
    }
  }
  free(queue);
  free(seen);
  return ok;
}
/* Vertex-vertex adjacency in CSR (duplicates allowed) from the elements */
static void dgs_vv_adjacency(const scomplex* sc, INT** ia_out, INT** ja_out) {
  INT nv = sc->nv, ns = sc->ns, dim = sc->dim, n1 = dim + 1, i, j, k;
  INT* ia = (INT*)calloc(nv + 1, sizeof(INT));
  for (i = 0; i < ns; i++)
    for (j = 0; j < n1; j++) ia[sc->nodes[i * n1 + j] + 1] += dim;
  for (i = 0; i < nv; i++) ia[i + 1] += ia[i];
  INT* ja = (INT*)malloc((ia[nv] > 0 ? ia[nv] : 1) * sizeof(INT));
  INT* pos = (INT*)calloc(nv, sizeof(INT));
  for (i = 0; i < ns; i++) {
    const INT* el = sc->nodes + i * n1;
    for (j = 0; j < n1; j++)
      for (k = 0; k < n1; k++)
        if (k != j) ja[ia[el[j]] + pos[el[j]]++] = el[k];
  }
  free(pos);
  *ia_out = ia; *ja_out = ja;
}
/* Band coloring heuristic (Section 4 of the note). Returns N. */
static INT dgs_color_bands(const scomplex* sc, const INT* la, const INT* lb, INT* color) {
  INT nv = sc->nv, ns = sc->ns, i, j, b;
  /* graph G_L of the longest edges, CSR with both directions */
  INT* ia = (INT*)calloc(nv + 1, sizeof(INT));
  for (i = 0; i < ns; i++) { ia[la[i] + 1]++; ia[lb[i] + 1]++; }
  for (i = 0; i < nv; i++) ia[i + 1] += ia[i];
  INT* ja = (INT*)malloc((ia[nv] > 0 ? ia[nv] : 1) * sizeof(INT));
  INT* pos = (INT*)calloc(nv, sizeof(INT));
  for (i = 0; i < ns; i++) {
    ja[ia[la[i]] + pos[la[i]]++] = lb[i];
    ja[ia[lb[i]] + pos[lb[i]]++] = la[i];
  }
  free(pos);
  /* bands: 0 low, 1 middle, 2 high; alternate low/high by BFS on G_L */
  INT* band = (INT*)malloc(nv * sizeof(INT));
  INT* queue = (INT*)malloc(nv * sizeof(INT));
  for (i = 0; i < nv; i++) band[i] = (ia[i + 1] > ia[i]) ? -1 : 1;
  for (i = 0; i < nv; i++) {
    if (band[i] != -1) continue;
    INT qh = 0, qt = 0;
    band[i] = 0; queue[qt++] = i;
    while (qh < qt) {
      INT u = queue[qh++];
      for (j = ia[u]; j < ia[u + 1]; j++)
        if (band[ja[j]] == -1) { band[ja[j]] = 2 - band[u]; queue[qt++] = ja[j]; }
    }
  }
  free(queue); free(ia); free(ja);
  /* greedy coloring band by band; colors of a band are consecutive,
     starting after the largest color of the previous bands */
  INT *adjptr, *adjind;
  dgs_vv_adjacency(sc, &adjptr, &adjind);
  INT* used = (INT*)calloc(nv + 1, sizeof(INT));
  for (i = 0; i < nv; i++) color[i] = -1;
  INT offset = 0, maxc = -1;
  for (b = 0; b < 3; b++) {
    for (i = 0; i < nv; i++) {
      if (band[i] != b) continue;
      for (j = adjptr[i]; j < adjptr[i + 1]; j++) {
        INT c = color[adjind[j]];
        if (c >= offset) used[c] = i + 1;
      }
      INT c = offset;
      while (used[c] == i + 1) c++;
      color[i] = c;
      if (c > maxc) maxc = c;
    }
    offset = maxc + 1;
  }
  free(used); free(band); free(adjptr); free(adjind);
  return maxc;
}
/* lexicographic next permutation of a[0..m-1]; returns 0 after the last */
static INT dgs_next_perm(INT* a, INT m) {
  INT i = m - 2, j, t;
  while (i >= 0 && a[i] >= a[i + 1]) i--;
  if (i < 0) return 0;
  j = m - 1;
  while (a[j] <= a[i]) j--;
  t = a[i]; a[i] = a[j]; a[j] = t;
  for (i = i + 1, j = m - 1; i < j; i++, j--) { t = a[i]; a[i] = a[j]; a[j] = t; }
  return 1;
}
/* squared distance between vertices u and w */
static REAL dgs_d2(const scomplex* sc, INT u, INT w) {
  REAL d2 = 0.0;
  for (INT k = 0; k < sc->nbig; k++) {
    REAL t = sc->x[u * sc->nbig + k] - sc->x[w * sc->nbig + k];
    d2 += t * t;
  }
  return d2;
}
/* For a coloring with dim+1 colors, choose the permutation perm of the
   color classes (new color = perm[old color]) maximizing the number of
   simplices whose DGS vertex order w = [u_n, u_0, ..., u_{n-1}] (u sorted
   by increasing new color) is a shortest path through the vertices of the
   simplex among the paths with end points w_0, w_n, and whose first
   bisection edge {u_{n-1}, u_n} is the longest edge; ties are broken by
   the number of simplices with the longest edge alone. All (n+1)!
   permutations are tried; the cost is linear in ns. */
static void dgs_best_permutation(const scomplex* sc, const INT* color, const INT* la, const INT* lb, INT* best) {
  INT ns = sc->ns, n1 = sc->dim + 1, n = sc->dim, i, j, k;
  INT perm[8], u[8], w[8], mid[8];
  INT bestA = -1, bestAB = -1;
  for (k = 0; k < n1; k++) { perm[k] = k; best[k] = k; }
  do {
    INT cA = 0, cAB = 0;
    for (i = 0; i < ns; i++) {
      const INT* el = sc->nodes + i * n1;
      for (j = 0; j < n1; j++) u[perm[color[el[j]]]] = el[j];
      INT a = u[n - 1] < u[n] ? u[n - 1] : u[n], b = u[n - 1] < u[n] ? u[n] : u[n - 1];
      if (a != la[i] || b != lb[i]) continue;
      cA++;
      w[0] = u[n];
      for (j = 0; j < n; j++) w[j + 1] = u[j];
      REAL len = 0.0;
      for (j = 0; j < n; j++) len += dgs_d2(sc, w[j], w[j + 1]);
      /* shortest path from w[0] to w[n] through the interior vertices */
      INT m = n - 1;
      for (j = 0; j < m; j++) mid[j] = w[j + 1];
      for (j = 0; j < m; j++)
        for (k = j + 1; k < m; k++)
          if (mid[k] < mid[j]) { INT t = mid[j]; mid[j] = mid[k]; mid[k] = t; }
      REAL lmin = -1.0;
      do {
        REAL l = dgs_d2(sc, w[0], m > 0 ? mid[0] : w[n]);
        for (j = 0; j + 1 < m; j++) l += dgs_d2(sc, mid[j], mid[j + 1]);
        if (m > 0) l += dgs_d2(sc, mid[m - 1], w[n]);
        if (lmin < 0.0 || l < lmin) lmin = l;
      } while (m > 1 && dgs_next_perm(mid, m));
      if (len <= lmin * (1.0 + 1e-10)) cAB++;
    }
    if (cAB > bestAB || (cAB == bestAB && cA > bestA)) {
      bestAB = cAB; bestA = cA;
      for (k = 0; k < n1; k++) best[k] = perm[k];
    }
  } while (dgs_next_perm(perm, n1));
}
/**********************************************************************/
/*!
 * \fn INT dgs_init_geometric(scomplex *sc, INT *nlong, INT *nlong_default)
 *
 * \brief DGS initialization with a geometry-aware vertex coloring.
 *        If the mesh has a
 *        coloring with dim+1 colors, it is used, with the two top colors
 *        given to the pair of color classes joined by the most longest
 *        edges. Otherwise the band heuristic is compared with the default
 *        greedy coloring and the one with more simplices bisected first at
 *        their longest edge is kept. refine() calls it on the initial mesh
 *        when sc->bisection_type is BISECT_DGS_LENGTH (the default); it may
 *        also be called before the first refine(), which then skips its own
 *        coloring.
 *
 * \param sc            I/O: initial simplicial complex (level 0)
 * \param nlong         O: number of simplices whose first bisection edge
 *                         is their longest edge (may be NULL)
 * \param nlong_default O: the same number for the default coloring (may be NULL)
 *
 * \return 1: dim+1 colors; 2: band heuristic; 3: default greedy kept;
 *         -1: not applied (sc already refined or initialized)
 */
INT dgs_init_geometric(scomplex* sc, INT* nlong, INT* nlong_default) {
  if (sc->level || sc->gen_N) return -1;
  INT ns = sc->ns, nv = sc->nv, dim = sc->dim, n1 = dim + 1, i;
  find_nbr(sc->ns, sc->nv, sc->dim, sc->nodes, sc->nbr);
  INT* la = (INT*)malloc(ns * sizeof(INT));
  INT* lb = (INT*)malloc(ns * sizeof(INT));
  for (i = 0; i < ns; i++) dgs_longest_edge(sc, sc->nodes + i * n1, la + i, lb + i);
  INT* color = (INT*)calloc(nv, sizeof(INT));
  INT* color0 = (INT*)calloc(nv, sizeof(INT));
  INT N0 = set_color(sc, color0);
  INT s0 = dgs_score(sc, color0, N0, la, lb);
  INT N, s, method;
  if (n1 <= 8 && dgs_color_minimal(sc, color)) {
    /* choose the permutation of the color classes (Section 3 of the note) */
    INT perm[8];
    dgs_best_permutation(sc, color, la, lb, perm);
    for (i = 0; i < nv; i++) color[i] = perm[color[i]];
    N = dim;
    s = dgs_score(sc, color, N, la, lb);
    method = 1;
  } else {
    N = dgs_color_bands(sc, la, lb, color);
    s = dgs_score(sc, color, N, la, lb);
    method = 2;
    if (s < s0) {
      for (i = 0; i < nv; i++) color[i] = color0[i];
      N = N0; s = s0; method = 3;
    }
  }
  dgs_initialize(sc, color, N);
  if (nlong) *nlong = s;
  if (nlong_default) *nlong_default = s0;
  free(color); free(color0); free(la); free(lb);
  return method;
}
/**********************************************************************/
/*!
 * \brief Build v2s index for current LEAF simplices. Children created
 *        during the refinement pass are added by v2s_add_children, so
 *        the chains always contain every simplex with a given vertex.
 */
static void v2s_build(scomplex* sc) {
  INT ns = sc->ns, nv = sc->nv, n1 = sc->dim + 1;
  INT i, j, v;
  /* Count leaf simplex-vertex pairs */
  INT total = 0;
  for (i = 0; i < ns; i++)
    if (sc->child0[i] < 0) total += n1;
  sc->v2s_alloc = total > 0 ? total : 1;
  sc->v2s_head = (INT*)malloc(nv * sizeof(INT));
  sc->v2s_next = (INT*)malloc(sc->v2s_alloc * sizeof(INT));
  sc->v2s_simp = (INT*)malloc(sc->v2s_alloc * sizeof(INT));
  for (i = 0; i < nv; i++) sc->v2s_head[i] = -1;
  sc->v2s_count = 0;
  sc->v2s_nv = nv;
  for (i = 0; i < ns; i++) {
    if (sc->child0[i] >= 0) continue; /* skip non-leaf */
    INT* el = sc->nodes + i * n1;
    for (j = 0; j < n1; j++) {
      v = el[j];
      INT k = sc->v2s_count++;
      sc->v2s_simp[k] = i;
      sc->v2s_next[k] = sc->v2s_head[v];
      sc->v2s_head[v] = k;
    }
  }
}
/**********************************************************************/
static void v2s_free_data(scomplex* sc) {
  if (sc->v2s_head) { free(sc->v2s_head); sc->v2s_head = NULL; }
  if (sc->v2s_next) { free(sc->v2s_next); sc->v2s_next = NULL; }
  if (sc->v2s_simp) { free(sc->v2s_simp); sc->v2s_simp = NULL; }
  sc->v2s_count = 0; sc->v2s_alloc = 0; sc->v2s_nv = 0;
}
/**********************************************************************/
/* Append simplex s to the chain of vertex v; v2s_nv is the allocated
   length of v2s_head and grows by doubling when new vertices appear. */
static void v2s_add(scomplex* sc, INT v, INT s) {
  if (v >= sc->v2s_nv) {
    INT nvcap = 2 * sc->v2s_nv;
    if (nvcap <= v) nvcap = v + 1;
    sc->v2s_head = realloc(sc->v2s_head, nvcap * sizeof(INT));
    for (INT i = sc->v2s_nv; i < nvcap; i++) sc->v2s_head[i] = -1;
    sc->v2s_nv = nvcap;
  }
  if (sc->v2s_count >= sc->v2s_alloc) {
    sc->v2s_alloc = sc->v2s_alloc > 0 ? sc->v2s_alloc * 2 : 256;
    sc->v2s_next = realloc(sc->v2s_next, sc->v2s_alloc * sizeof(INT));
    sc->v2s_simp = realloc(sc->v2s_simp, sc->v2s_alloc * sizeof(INT));
  }
  INT k = sc->v2s_count++;
  sc->v2s_simp[k] = s;
  sc->v2s_next[k] = sc->v2s_head[v];
  sc->v2s_head[v] = k;
}
/* Register the two children ks0, ksn (just created) in the v2s index */
static void v2s_add_children(scomplex* sc, INT ks0, INT ksn) {
  if (!sc->v2s_head) return;
  INT n1 = sc->dim + 1;
  for (INT j = 0; j < n1; j++) {
    v2s_add(sc, sc->nodes[ks0 * n1 + j], ks0);
    v2s_add(sc, sc->nodes[ksn * n1 + j], ksn);
  }
}
/**********************************************************************/
/* Algorithm 4 helpers: lvl_N and type_N from gen_N (eq 8 in paper)  */
/* gen_N = N*(lvl_N - 1) + type_N,  type_N in {1,...,N}              */
/**********************************************************************/
static inline INT dgs_type_N(INT gen, INT N) {
  return ((gen - 1) % N + N) % N + 1;
}
static inline INT dgs_lvl_N(INT gen, INT N) {
  INT t = dgs_type_N(gen, N);
  return (gen - t) / N + 1;
}
/**********************************************************************/
/*!
 * \brief Get the bisection edge of simplex is using Algorithm 4.
 *        Simplex vertices must be sorted by DECREASING gen_N.
 *        Returns the two vertex indices (v_a, v_b) of the bse.
 *        For BISECT_LONGEST_EDGE this is the longest edge, and gen_N is
 *        not used.
 */
static void dgs_get_bse(scomplex* sc, INT is, INT *va_out, INT *vb_out) {
  INT dim = sc->dim, n1 = dim + 1, N = sc->dgs_N;
  INT *el = sc->nodes + is * n1;
  if (sc->bisection_type == BISECT_LONGEST_EDGE) {
    dgs_longest_edge(sc, el, va_out, vb_out);
    return;
  }
  INT vm = el[dim], vm1 = el[dim - 1];
  INT lvl_m = dgs_lvl_N(sc->gen_N[vm], N);
  INT lvl_m1 = dgs_lvl_N(sc->gen_N[vm1], N);
  if (lvl_m != lvl_m1) {
    *va_out = vm1; *vb_out = vm;
  } else {
    INT j = dim;
    for (INT k = 0; k < n1; k++)
      if (dgs_lvl_N(sc->gen_N[el[k]], N) == lvl_m) { j = k; break; }
    *va_out = el[j]; *vb_out = vm;
  }
}
/**********************************************************************/
/* Sort the vertices of a simplex by decreasing gen_N. Nothing to do for
   BISECT_LONGEST_EDGE, which does not use the order of the vertices. */
static void dgs_sort_vertices(const scomplex* sc, INT* c) {
  INT n1 = sc->dim + 1;
  if (sc->bisection_type == BISECT_LONGEST_EDGE) return;
  for (INT i = 0; i < n1; i++)
    for (INT j = i + 1; j < n1; j++)
      if (sc->gen_N[c[i]] < sc->gen_N[c[j]]) { INT t = c[i]; c[i] = c[j]; c[j] = t; }
}
/**********************************************************************/
/*!
 * \brief Bisect simplex is using Algorithm 4, creating a NEW midpoint.
 *        Children are sorted by decreasing gen_N. For BISECT_LONGEST_EDGE
 *        the simplex is bisected at its longest edge and gen_N is not used.
 * \return index of the new midpoint vertex
 */
static INT haz_bisect_new(scomplex* sc, INT is) {
  INT dim = sc->dim, nbig = sc->nbig, n1 = dim + 1, N = sc->dgs_N;
  INT *el = sc->nodes + is * n1;
  INT va_idx = dim, vb_idx = dim, gen_new = 0; /* indices into el[] */
  if (sc->bisection_type == BISECT_LONGEST_EDGE) {
    INT a, b;
    dgs_longest_edge(sc, el, &a, &b);
    for (INT k = 0; k < n1; k++) {
      if (el[k] == a) va_idx = k;
      if (el[k] == b) vb_idx = k;
    }
  } else {
    /* Algorithm 4: determine bse and gen_N of midpoint */
    INT vm = el[dim], vm1 = el[dim - 1];
    INT lvl_m = dgs_lvl_N(sc->gen_N[vm], N);
    INT lvl_m1 = dgs_lvl_N(sc->gen_N[vm1], N);
    if (lvl_m != lvl_m1) {
      va_idx = dim - 1;
      gen_new = sc->gen_N[vm1] + N;
    } else {
      for (INT k = 0; k < n1; k++)
        if (dgs_lvl_N(sc->gen_N[el[k]], N) == lvl_m) { va_idx = k; break; }
      gen_new = sc->gen_N[vm] + 2*N + 1 - dgs_type_N(sc->gen_N[el[va_idx]], N);
    }
  }
  INT v_a = el[va_idx], v_b = el[vb_idx];
  /* Create midpoint vertex via haz_add_simplex */
  INT nsnew = sc->ns + 2, nvnew = sc->nv + 1, nodnew = sc->nv;
  REAL* xnew = (REAL*)calloc(nbig, sizeof(REAL));
  for (INT j = 0; j < nbig; j++)
    xnew[j] = 0.5 * (sc->x[v_a * nbig + j] + sc->x[v_b * nbig + j]);
  /* Project onto curve if both endpoints share a polar coordinate system */
  INT csysnew = (sc->csys[v_a] < sc->csys[v_b]) ? sc->csys[v_a] : sc->csys[v_b];
  if (sc->csys[v_a] == sc->csys[v_b] && sc->systypes &&
      sc->csys[v_a] < sc->ncsys && sc->systypes[sc->csys[v_a]] == 1) {
    /* Both endpoints in the same polar coordinate system.
       Compute midpoint on the arc: use Cartesian midpoint's direction
       but at the average radius from the origin. */
    INT sys = sc->csys[v_a];
    REAL *ox = sc->csys_ox + sys * dim;
    REAL ra = 0, rb = 0, rm_dir = 0;
    for (INT j = 0; j < dim; j++) {
      REAL da = sc->x[v_a * nbig + j] - ox[j];
      REAL db = sc->x[v_b * nbig + j] - ox[j];
      ra += da * da;
      rb += db * db;
    }
    ra = sqrt(ra); rb = sqrt(rb);
    REAL rho_avg = 0.5 * (ra + rb);
    /* Direction from origin to Cartesian midpoint */
    for (INT j = 0; j < dim; j++) {
      REAL d = xnew[j] - ox[j];
      rm_dir += d * d;
    }
    rm_dir = sqrt(rm_dir);
    if (rm_dir > 1e-14) {
      REAL scale = rho_avg / rm_dir;
      for (INT j = 0; j < dim; j++)
        xnew[j] = ox[j] + scale * (xnew[j] - ox[j]);
    }
  }
  INT pv[2] = {v_a, v_b};
  INT ks0 = sc->ns, ksn = sc->ns + 1;
  sc->child0[is] = ks0;
  sc->childn[is] = ksn;
  haz_add_simplex(is, sc, xnew, pv, 0, csysnew, nsnew, nvnew);
  /* Set gen_N for the new vertex (gen_N is grown by haz_add_simplex) */
  if (sc->gen_N) sc->gen_N[nodnew] = gen_new;
  /* Build children: replace va with v', replace vb with v' */
  el = sc->nodes + is * n1;
  INT *c0 = sc->nodes + ks0 * n1;
  INT *cn = sc->nodes + ksn * n1;
  for (INT j = 0; j < n1; j++) c0[j] = el[j];
  c0[va_idx] = nodnew;
  for (INT j = 0; j < n1; j++) cn[j] = el[j];
  cn[vb_idx] = nodnew;
  dgs_sort_vertices(sc, c0);
  dgs_sort_vertices(sc, cn);
  for (INT j = 0; j < n1; j++) {
    sc->nbr[ks0 * n1 + j] = -1;
    sc->nbr[ksn * n1 + j] = -1;
  }
  v2s_add_children(sc, ks0, ksn);
  return nodnew;
}
/**********************************************************************/
/*!
 * \brief Bisect simplex is using Algorithm 4, REUSING existing midpoint.
 */
static void haz_bisect_reuse(scomplex* sc, INT is, INT nodnew,
                             INT edge_va, INT edge_vb) {
  INT dim = sc->dim, n1 = dim + 1;
  INT *el = sc->nodes + is * n1;
  /* Find the local indices of the shared edge endpoints in this simplex.
     We bisect along the shared edge {edge_va, edge_vb}, NOT along the
     simplex's own bse — the bse may differ for children created during
     the conforming closure of a different edge. */
  INT ia = -1, ib = -1;
  for (INT k = 0; k < n1; k++) {
    if (el[k] == edge_va) ia = k;
    if (el[k] == edge_vb) ib = k;
  }
  INT v_a = edge_va, v_b = edge_vb;
  INT nsnew = sc->ns + 2, nvnew = sc->nv;
  INT pv[2] = {v_a, v_b};
  INT ks0 = sc->ns, ksn = sc->ns + 1;
  sc->child0[is] = ks0;
  sc->childn[is] = ksn;
  haz_add_simplex(is, sc, NULL, pv, 0, 0, nsnew, nvnew);
  el = sc->nodes + is * n1;
  INT *c0 = sc->nodes + ks0 * n1;
  INT *cn = sc->nodes + ksn * n1;
  for (INT j = 0; j < n1; j++) c0[j] = el[j];
  c0[ia] = nodnew;
  for (INT j = 0; j < n1; j++) cn[j] = el[j];
  cn[ib] = nodnew;
  dgs_sort_vertices(sc, c0);
  dgs_sort_vertices(sc, cn);
  for (INT j = 0; j < n1; j++) {
    sc->nbr[ks0 * n1 + j] = -1;
    sc->nbr[ksn * n1 + j] = -1;
  }
  v2s_add_children(sc, ks0, ksn);
}
/**********************************************************************/
/*!
 * \fn INT haz_refine_simplex(scomplex *sc, const INT is, const INT it)
 *
 * \brief Bisects simplex is with DGS conforming closure (Algorithm 3)
 *        using Algorithm 4 bisection (handles N+1 > n+1 colors).
 *        The closure walks the vertex->simplex chain of one endpoint of
 *        the bisection edge (v2s index, kept up to date for children).
 *
 * \param sc  I/O: simplicial complex with gen_N set
 * \param is  I: index of the simplex to bisect
 * \param it  I: unused (kept for API compatibility), pass -1
 *
 * \return 0 on success
 */
/**********************************************************************/
/* The v2s index (vertex -> simplices) is built from the leaves at the */
/* start of a refinement pass, and every child created by             */
/* haz_bisect_new/haz_bisect_reuse is added to it (v2s_add_children). */
/* Hence the chain of a vertex v contains every simplex with vertex v */
/* (refined ones are skipped by testing child0), and the conforming   */
/* closure only visits simplices around v0 instead of all sc->ns.     */
/**********************************************************************/
static INT simplex_has_vertex(const INT* el, INT n1, INT v) {
  for (INT a = 0; a < n1; a++)
    if (el[a] == v) return 1;
  return 0;
}
/**********************************************************************/
INT haz_refine_simplex(scomplex* sc, const INT is, const INT it) {
  if (is < 0 || sc->child0[is] >= 0) return 0;
  INT dim = sc->dim, n1 = dim + 1;
  INT v0, vg, k, s;
  /* callers other than refine() may not have built the index */
  INT own_v2s = (sc->v2s_head == NULL);
  if (own_v2s) v2s_build(sc);
  dgs_get_bse(sc, is, &v0, &vg);
  /* Conforming closure (Algorithm 3): every leaf sharing edge {v0,vg}
     whose bse differs must be refined before we bisect {v0,vg}. All such
     leaves contain v0, so it suffices to walk the chain of v0. After a
     recursive refinement the chain has changed, so we restart it. */
  {
    INT restart = 1;
    while (restart) {
      restart = 0;
      for (k = sc->v2s_head[v0]; k >= 0; k = sc->v2s_next[k]) {
        s = sc->v2s_simp[k];
        if (s == is || sc->child0[s] >= 0) continue;
        if (!simplex_has_vertex(sc->nodes + s * n1, n1, vg)) continue;
        INT bv0, bvg;
        dgs_get_bse(sc, s, &bv0, &bvg);
        if ((bv0 == v0 && bvg == vg) || (bv0 == vg && bvg == v0)) continue;
        haz_refine_simplex(sc, s, -1);
        restart = 1;
        break;
      }
    }
  }
  if (sc->child0[is] >= 0) {
    if (own_v2s) v2s_free_data(sc);
    return 0;
  }
  /* collect the remaining leaves sharing edge {v0,vg} before any
     bisection modifies the chains */
  INT nshare = 0, cap = 16;
  INT* share = (INT*)malloc(cap * sizeof(INT));
  for (k = sc->v2s_head[v0]; k >= 0; k = sc->v2s_next[k]) {
    s = sc->v2s_simp[k];
    if (s == is || sc->child0[s] >= 0) continue;
    if (!simplex_has_vertex(sc->nodes + s * n1, n1, vg)) continue;
    if (nshare >= cap) { cap *= 2; share = (INT*)realloc(share, cap * sizeof(INT)); }
    share[nshare++] = s;
  }
  /* Bisect is, creating new midpoint, then bisect the others reusing it */
  INT vnew = haz_bisect_new(sc, is);
  for (k = 0; k < nshare; k++)
    if (sc->child0[share[k]] < 0) haz_bisect_reuse(sc, share[k], vnew, v0, vg);
  free(share);
  if (own_v2s) v2s_free_data(sc);
  return 0;
}
/******************************************************************/
/*!
 * \fn void refine(const INT ref_levels, scomplex *sc,ivector *marked)
 *
 * \brief Refines a simplicial complex.
 *
 * \param sc: scomplex containing the whole hierarchy of refinements
 *
 * \param marked: input ivector containing all simplices from the
 *               finest level which are marked for refinement; If
 *               marked is null then uniformly renfines the grid
 *               ref_levels.
 *
 *
 * \param ref_levels number of refinements. If marked is not null,
 * then this is ignored and only one refinement is done;
 *
 * \return void
 *
 * \note The bisection edge is chosen according to sc->bisection_type:
 *       BISECT_DGS_LENGTH (default): DGS bisection; the vertex coloring of
 *         the initial mesh uses the edge lengths (dgs_init_geometric);
 *       BISECT_DGS_GREEDY: DGS bisection with the greedy vertex coloring;
 *       BISECT_LONGEST_EDGE: every simplex is bisected at its longest edge
 *         (no coloring).
 *
 * \note For DGS, the first call (sc->level==0) performs the initialization
 *       (vertex coloring + simplex reordering) from:
 *       Diening, L., Gehring, L., Storn, J. Adaptive Mesh
 *       Refinement for Arbitrary Initial Triangulations.
 *       Found. Comput. Math. (2025).
 *       DOI: 10.1007/s10208-025-09698-7
 *
 */
void refine(const INT ref_levels, scomplex* sc, ivector* marked) {
  if (ref_levels <= 0) return;
  /*somethind to be done*/
  INT j = -1, i, nsold, nsfine = -1;
  if (!sc->level) {
    /* sc->level this is set to 0 in haz_scomplex_init */
    /* form neighboring list on the coarsest level */
    find_nbr(sc->ns, sc->nv, sc->dim, sc->nodes, sc->nbr);
    /*
     * DGS initialization (Diening-Gehring-Storn, FoCM 2025):
     * Color the vertices and reorder each simplex accordingly.
     * This works for ANY conforming initial triangulation and
     * does not require the reflected-neighbor (Traxler) ordering.
     * Skipped if the caller already initialized (dgs_init_geometric),
     * and for BISECT_LONGEST_EDGE, which needs no coloring.
     */
    if (sc->bisection_type == BISECT_DGS_LENGTH && !sc->gen_N) {
      dgs_init_geometric(sc, NULL, NULL);
      if (sc->print_level > 0)
        fprintf(stdout,
                "\n%%%% DGS initialization: %lld colors used (N=%lld)\n",
                (long long)(sc->dgs_N + 1), (long long)sc->dgs_N);
    } else if (sc->bisection_type == BISECT_DGS_GREEDY && !sc->gen_N) {
      INT* color = (INT*)calloc(sc->nv, sizeof(INT));
      INT N = set_color(sc, color);
      /* dgs_initialize permutes both nodes and nbr arrays consistently,
         so no need to recompute neighbors. */
      dgs_initialize(sc, color, N);
      free(color);
      if (sc->print_level > 0)
        fprintf(stdout,
                "\n%%%% DGS initialization: %lld colors used (N=%lld)\n",
                (long long)(N + 1), (long long)N);
    }
    /* Traxler BFS tree initialization commented out — using DGS only */
    /* { */
    /*   INT *wrk=calloc(5*(sc->dim+2),sizeof(INT)); */
    /*   /\* construct bfs tree for the dual graph *\/ */
    /*   abfstree(0,sc,wrk,print_level); */
    /*   if(wrk) free(wrk); */
    /* } */
  }
  if ((!marked)) {
    // just refine everything that was not refined:
    for (i = 0; i < ref_levels; i++) {
      v2s_build(sc);
      amr_cap_begin(sc);
      nsold = sc->ns;
      for (j = 0; j < nsold; j++)
        if (sc->child0[j] < 0 && sc->childn[j] < 0)
          haz_refine_simplex(sc, j, -1);
      amr_cap_end(sc);
      v2s_free_data(sc);
      sc->level++;
    }
    for (j = 0; j < sc->ns; j++)
      sc->marked[j] = TRUE;  // not sure we need this.
    // we are done here;
    return;
  } else if (!sc->level) {
    // we have not refined anything yet and marked is set, so
    if ((marked->row) && (marked->val))
      for (j = 0; j < sc->ns; j++) sc->marked[j] = marked->val[j];
    else {
      //      issue a warning and mark everything for refinement;
      for (j = 0; j < sc->ns; j++) sc->marked[j] = TRUE;
    }
  } else {
    /* we come here if we have refined few times and in such case we
       need to re-mark our simplices on the finest level using the
       values of marked at abs(sc->child0[j]+1) which were set from
       the previous visit here */
    for (j = 0; j < sc->ns; j++) {
      if (sc->child0[j] < 0 || sc->childn[j] < 0) {
        nsfine = abs(sc->child0[j] + 1);
        sc->marked[j] = marked->val[nsfine];
      }
    }
  }
  /*
   * refine everything that is marked on the finest level and is
   * not yet refined: (marked>0 and child<0)
   */
  v2s_build(sc);
  amr_cap_begin(sc);
  nsold = sc->ns;
  for (j = 0; j < nsold; j++)
    if (sc->marked[j] && (sc->child0[j] < 0 && sc->childn[j] < 0))
      haz_refine_simplex(sc, j, -1);
  amr_cap_end(sc);
  v2s_free_data(sc);
  /*
   *  compute volumes (the volumes on the coarsest grid should be set in
   * generate_initial_grid, but just in case we are coming here from
   * some other function we compute these here too.
   */
  INT node, in1;
  void* wrk1 = malloc((sc->dim + 1) * (sc->dim * sizeof(REAL) + sizeof(INT)));
  REAL* xs = calloc((sc->dim + 1) * sc->dim, sizeof(REAL));
  for (i = 0; i < sc->ns; ++i) {
    if (sc->child0[i] < 0 || sc->childn[i] < 0) {
      in1 = i * (sc->dim + 1);
      for (j = 0; j <= sc->dim; ++j) {
        node = sc->nodes[in1 + j];
        memcpy((xs + j * sc->dim), (sc->x + node * sc->dim), sc->dim * sizeof(REAL));
      }
      sc->vols[i] = volume_compute(sc->dim, sc->factorial, xs, wrk1);
    }
  }
  free(wrk1);
  free(xs);
  sc->level++;
  return;
}
/**********************************************************************/
/*!
* \fn scomplex* make_uniform_mesh(const INT dim,const INT mesh_ref_levels,const INT mesh_ref_type,const INT set_bndry_codes)
*
* \brief makes a mesh_ref_levels of refined mesh on the unit cube in dimension dim.
*
* \param dim               Dimension of computational domain
* \param mesh_ref_levels   Number of refinement levels
*
* \param mesh_ref_type     if > 10: uniform refinement ;
*                          if < 10: nearest vertex bisection ;
*
* \param set_bndry_codes   if .eq. 0: the boundary codes come from sc->bndry[];
*                          if .ne. 0  the boundary codes are set
*
* \return scomplex* with the mesh and FEM data.
*
* \note 20210815 (ltz)
* \note Works in 2D and 3D
*
*/
scomplex* make_uniform_mesh(const INT dim,const INT mesh_ref_levels,const INT mesh_ref_type,const INT set_bndry_codes)
{

  // Loop Counters
  INT jlevel;

  // Create a simplicial complex
  scomplex **sc_all=NULL,*sc=NULL;
  fprintf(stdout,"\n%%%%---------------------------------------------------------------------");
  fprintf(stdout,"\n%%%%Meshing...");
  // Get the coarsest mesh on the cube in dimension dim and set the refinement type.
  sc_all=mesh_cube_init(dim,1,mesh_ref_type);
  sc=sc_all[0];
  if(sc->ref_type>10){
    // Uniform (Freudenthal) refinement for any dimension
    for(jlevel=0;jlevel<mesh_ref_levels;++jlevel){
      uniformrefine(sc);
      sc_vols(sc);
    }
    // Get boundaries
    find_nbr(sc->ns,sc->nv,sc->dim,sc->nodes,sc->nbr);
    sc_vols(sc);
  } else {
    // DGS bisection refinement (works for any dimension)
    refine(mesh_ref_levels, sc, NULL);
  }
  fprintf(stdout,"Done.\n");
  scfinalize(sc, NULL, (INT)1);
  sc_vols(sc);
  if (FALSE) {// (do not export)/(export) the mesh to vtu: [FALSE/TRUE]
    vtu_data vdata;
    vtu_data_init(sc, &vdata);
    sc_write_vtk("mesh.vtu", &vdata);
    vtu_data_free(&vdata);
  }
  fprintf(stdout,"%%%%---------------------------------------------------------------------\n");
  // Build FEM data directly on the simplicial complex (dim <= 3 only)
  if (dim <= 3) sc_build_fem_data(sc);
  // Free the pointer array but NOT the scomplex itself (caller owns it)
  free(sc_all);
  return sc;
}
