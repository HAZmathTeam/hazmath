/*! \file src/graphs/amd.c
 *
 * \brief Approximate minimum degree (AMD) ordering of a symmetric sparse
 *        pattern, following P. R. Amestoy, T. A. Davis, I. S. Duff,
 *        SIAM J. Matrix Anal. Appl. 17 (1996) 886--905.
 *
 *  Created by Ludmil Zikatanov on 20261130 (with AI assistance, Claude
 *  Opus 5.5, Anthropic).
 *
 * \note No quadratic loops: every step works on the lists of the pivot,
 *       of its element and of the variables adjacent to it.
 */
#include "hazmath.h"
#include <stdint.h>
#include <string.h>
#include <math.h>

/* status of a vertex */
#define AMD_VAR 0   /* principal variable */
#define AMD_ELEM 1  /* element */
#define AMD_DEAD 2  /* absorbed element, merged or eliminated-with-pivot variable */
#define AMD_DENSE 3 /* dense vertex, ordered last */

/* bijective mixing of 64-bit integers (splitmix64 finalizer) */
static inline uint64_t amd_mix(uint64_t x)
{
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

typedef struct {
  INT n;
  INT *iw, iwlen, pfree;            /* list storage */
  INT *pe, *len, *elen, *nv, *st, *deg, *dext;
  INT *head, *next, *prev;          /* degree lists */
  INT *mnext, *mtail;               /* vertices of a supervariable */
  int64_t *w, *mark;                /* w_e and set marks */
  uint64_t *hkey;
  INT *hhead, *hnext, *buf;
} amd_ws;

static void amd_insert(amd_ws *a, INT i, INT d)
{
  a->deg[i] = d;
  a->prev[i] = -1;
  a->next[i] = a->head[d];
  if (a->head[d] >= 0) a->prev[a->head[d]] = i;
  a->head[d] = i;
}

static void amd_remove(amd_ws *a, INT i)
{
  if (a->prev[i] >= 0) a->next[a->prev[i]] = a->next[i];
  else a->head[a->deg[i]] = a->next[i];
  if (a->next[i] >= 0) a->prev[a->next[i]] = a->prev[i];
}

/* append the vertices of supervariable b to those of a */
static void amd_append(amd_ws *a, INT x, INT y)
{
  a->mnext[a->mtail[x]] = y;
  a->mtail[x] = a->mtail[y];
}

/* move all current lists to the beginning of iw */
static void amd_compact(amd_ws *a)
{
  INT i, q, t, dst = 0, first;
  INT *iw = a->iw;
  for (i = 0; i < a->n; i++)
    if ((a->st[i] == AMD_VAR || a->st[i] == AMD_ELEM) && a->len[i] > 0) {
      q = a->pe[i];
      a->pe[i] = iw[q];   /* keep the first entry */
      iw[q] = -(i + 1);   /* and mark the list start */
    }
  q = 0;
  while (q < a->pfree) {
    if (iw[q] < 0) {
      i = -iw[q] - 1;
      first = a->pe[i];
      a->pe[i] = dst;
      iw[dst++] = first;
      for (t = 1; t < a->len[i]; t++) iw[dst++] = iw[q + t];
      q += a->len[i];
    } else {
      q++;
    }
  }
  a->pfree = dst;
}

/*!
 * \fn INT haz_amd(const INT n, const INT *ia, const INT *ja, INT *perm, INT *iperm)
 *
 * \brief Approximate minimum degree ordering of the pattern of A+A^T.
 *
 * \param n      number of rows (and columns) of A
 * \param ia,ja  CSR pattern of A, 0-based; the diagonal and duplicate
 *               entries are ignored; A need not be symmetric
 * \param perm   output: perm[k] is the vertex eliminated k-th
 * \param iperm  output (if not NULL): iperm[perm[k]] = k
 *
 * \return 0 on success, negative on failure (out of memory = -1,
 *         internal error = -2)
 */
INT haz_amd(const INT n, const INT *ia, const INT *ja, INT *perm, INT *iperm)
{
  INT i, j, k, t, e, p, nnz2, T, ndense = 0, nsparse, nel = 0, kout = 0;
  INT mindeg = 0, status = 0;
  int64_t wflg = 1, stamp = 0;
  amd_ws A, *a = &A;
  INT *cnt = NULL, *xadj = NULL, *adj = NULL;
  if (n <= 0) return 0;
  memset(a, 0, sizeof(amd_ws));
  a->n = n;

  /*** 1. symmetrize the pattern, drop the diagonal and duplicates */
  cnt = (INT *)calloc(n + 1, sizeof(INT));
  xadj = (INT *)calloc(n + 1, sizeof(INT));
  a->mark = (int64_t *)calloc(n, sizeof(int64_t));
  if (!cnt || !xadj || !a->mark) { status = -1; goto done; }
  for (i = 0; i < n; i++)
    for (k = ia[i]; k < ia[i + 1]; k++)
      if ((j = ja[k]) != i) { cnt[i]++; cnt[j]++; }
  for (i = 0; i < n; i++) xadj[i + 1] = xadj[i] + cnt[i];
  nnz2 = xadj[n];
  adj = (INT *)calloc(nnz2 > 0 ? nnz2 : 1, sizeof(INT));
  if (!adj) { status = -1; goto done; }
  for (i = 0; i < n; i++) cnt[i] = xadj[i];
  for (i = 0; i < n; i++)
    for (k = ia[i]; k < ia[i + 1]; k++)
      if ((j = ja[k]) != i) { adj[cnt[i]++] = j; adj[cnt[j]++] = i; }
  /* remove duplicates row by row; cnt[i] = new length */
  for (i = 0; i < n; i++) {
    INT w0 = xadj[i];
    stamp++;
    for (k = xadj[i]; k < xadj[i + 1]; k++)
      if (a->mark[j = adj[k]] != stamp) { a->mark[j] = stamp; adj[w0++] = j; }
    cnt[i] = w0 - xadj[i];
  }

  /*** dense vertices */
  a->st = (INT *)calloc(n, sizeof(INT));
  if (!a->st) { status = -1; goto done; }
  {
    double thr = 10.0 * sqrt((double)n);
    if (thr < 16.0) thr = 16.0;
    for (i = 0; i < n; i++)
      if ((double)cnt[i] > thr) { a->st[i] = AMD_DENSE; ndense++; }
  }
  nsparse = n - ndense;

  /*** allocate the workspace */
  T = 0;
  for (i = 0; i < n; i++)
    if (a->st[i] != AMD_DENSE)
      for (k = xadj[i]; k < xadj[i] + cnt[i]; k++)
        if (a->st[adj[k]] != AMD_DENSE) T++;
  a->iwlen = T + T / 5 + 2 * n;
  a->iw = (INT *)calloc(a->iwlen, sizeof(INT));
  a->pe = (INT *)calloc(n, sizeof(INT));
  a->len = (INT *)calloc(n, sizeof(INT));
  a->elen = (INT *)calloc(n, sizeof(INT));
  a->nv = (INT *)calloc(n, sizeof(INT));
  a->deg = (INT *)calloc(n, sizeof(INT));
  a->dext = (INT *)calloc(n, sizeof(INT));
  a->head = (INT *)calloc(n + 1, sizeof(INT));
  a->next = (INT *)calloc(n, sizeof(INT));
  a->prev = (INT *)calloc(n, sizeof(INT));
  a->mnext = (INT *)calloc(n, sizeof(INT));
  a->mtail = (INT *)calloc(n, sizeof(INT));
  a->w = (int64_t *)calloc(n, sizeof(int64_t));
  a->hkey = (uint64_t *)calloc(n, sizeof(uint64_t));
  a->hhead = (INT *)calloc(n, sizeof(INT));
  a->hnext = (INT *)calloc(n, sizeof(INT));
  a->buf = (INT *)calloc(n, sizeof(INT));
  if (!a->iw || !a->pe || !a->len || !a->elen || !a->nv || !a->deg || !a->dext ||
      !a->head || !a->next || !a->prev || !a->mnext || !a->mtail || !a->w ||
      !a->hkey || !a->hhead || !a->hnext || !a->buf) { status = -1; goto done; }

  /* lists A_i, weights, degrees, degree lists */
  for (i = 0; i <= n; i++) a->head[i] = -1;
  for (i = 0; i < n; i++) { a->hhead[i] = -1; a->mnext[i] = -1; a->mtail[i] = i; }
  a->pfree = 0;
  for (i = 0; i < n; i++) {
    if (a->st[i] == AMD_DENSE) continue;
    a->pe[i] = a->pfree;
    for (k = xadj[i]; k < xadj[i] + cnt[i]; k++)
      if (a->st[j = adj[k]] != AMD_DENSE) a->iw[a->pfree++] = j;
    a->len[i] = a->pfree - a->pe[i];
    a->elen[i] = 0;
    a->nv[i] = 1;
    amd_insert(a, i, a->len[i]);
  }
  free(adj); adj = NULL;
  free(xadj); xadj = NULL;
  free(cnt); cnt = NULL;

  /*** main loop */
  while (nel < nsparse) {
    INT need, pLp, nLp, nvpiv, degme, ip, pi, li, ei, wpos, keptE;
    uint64_t h;

    /*** 2. pivot of minimal approximate degree */
    while (mindeg <= n && a->head[mindeg] < 0) mindeg++;
    if (mindeg > n) { status = -2; goto done; }
    p = a->head[mindeg];
    amd_remove(a, p);
    nvpiv = a->nv[p];

    /* room for L_p */
    need = a->len[p] - a->elen[p];
    for (t = 0; t < a->elen[p]; t++) {
      e = a->iw[a->pe[p] + t];
      if (a->st[e] == AMD_ELEM) need += a->len[e];
    }
    if (a->pfree + need > a->iwlen) {
      amd_compact(a);
      if (a->pfree + need > a->iwlen) { status = -2; goto done; }
    }

    /* L_p = (A_p U union of L_e, e in E_p) \ {p}, eq. (1) */
    stamp++;
    a->mark[p] = stamp;
    pLp = a->pfree;
    nLp = 0;
    for (t = 0; t < a->len[p]; t++) {
      INT x = a->iw[a->pe[p] + t];
      if (t < a->elen[p]) {
        if (a->st[x] != AMD_ELEM) continue;
        for (k = a->pe[x]; k < a->pe[x] + a->len[x]; k++) {
          j = a->iw[k];
          if (a->st[j] == AMD_VAR && a->mark[j] != stamp) {
            a->mark[j] = stamp;
            a->iw[pLp + nLp++] = j;
            amd_remove(a, j);
          }
        }
        a->st[x] = AMD_DEAD; /* absorbed into p */
        a->len[x] = 0;
      } else {
        if (a->st[x] == AMD_VAR && a->mark[x] != stamp) {
          a->mark[x] = stamp;
          a->iw[pLp + nLp++] = x;
          amd_remove(a, x);
        }
      }
    }
    a->pfree += nLp;
    a->st[p] = AMD_ELEM;
    a->pe[p] = pLp;
    a->len[p] = nLp;
    a->elen[p] = 0;

    /*** 3. w_e = nu(L_e \ L_p) */
    for (ip = pLp; ip < pLp + nLp; ip++) {
      i = a->iw[ip];
      for (t = a->pe[i]; t < a->pe[i] + a->elen[i]; t++) {
        e = a->iw[t];
        if (a->st[e] != AMD_ELEM) continue;
        if (a->w[e] < wflg) a->w[e] = wflg + a->deg[e];
        a->w[e] -= a->nv[i];
      }
    }

    /*** 4. rewrite E_i and A_i; aggressive absorption; mass elimination */
    for (ip = pLp; ip < pLp + nLp; ip++) {
      INT dpart = 0;
      i = a->iw[ip];
      pi = a->pe[i]; li = a->len[i]; ei = a->elen[i];
      if (li < 1) { status = -2; goto done; } /* should not happen */
      memcpy(a->buf, a->iw + pi, li * sizeof(INT));
      wpos = pi;
      a->iw[wpos++] = p;
      h = amd_mix((uint64_t)p);
      keptE = 1;
      for (t = 0; t < ei; t++) {
        e = a->buf[t];
        if (a->st[e] != AMD_ELEM) continue;
        int64_t we = a->w[e] - wflg;
        if (we == 0) {          /* L_e in L_p: absorb */
          a->st[e] = AMD_DEAD;
          a->len[e] = 0;
          continue;
        }
        dpart += (INT)we;
        a->iw[wpos++] = e;
        h += amd_mix((uint64_t)e);
        keptE++;
      }
      a->elen[i] = keptE;
      for (t = ei; t < li; t++) {
        j = a->buf[t];
        if (a->st[j] != AMD_VAR || a->mark[j] == stamp) continue;
        dpart += a->nv[j];
        a->iw[wpos++] = j;
        h += amd_mix((uint64_t)j);
      }
      a->len[i] = wpos - pi;
      if (a->len[i] > li) { status = -2; goto done; } /* cannot happen: the list of i only shrinks */
      if (keptE == 1 && a->len[i] == 1) {
        /* E_i = {p}, A_i empty: eliminate with p */
        a->st[i] = AMD_DEAD;
        a->len[i] = 0;
        nvpiv += a->nv[i];
        a->nv[i] = 0;
        amd_append(a, p, i);
      } else {
        a->dext[i] = dpart;
        a->hkey[i] = h;
        k = (INT)(h % (uint64_t)n);
        a->hnext[i] = a->hhead[k];
        a->hhead[k] = i;
      }
    }

    /*** 5. merge indistinguishable variables */
    for (ip = pLp; ip < pLp + nLp; ip++) {
      INT b, ii, jj, q;
      i = a->iw[ip];
      if (a->st[i] != AMD_VAR) continue;
      b = (INT)(a->hkey[i] % (uint64_t)n);
      if (a->hhead[b] < 0) continue;
      for (ii = a->hhead[b]; ii >= 0; ii = a->hnext[ii]) {
        if (a->st[ii] != AMD_VAR) continue;
        stamp++;
        for (q = a->pe[ii]; q < a->pe[ii] + a->len[ii]; q++) a->mark[a->iw[q]] = stamp;
        for (jj = a->hnext[ii]; jj >= 0; jj = a->hnext[jj]) {
          INT same = 1;
          if (a->st[jj] != AMD_VAR || a->hkey[jj] != a->hkey[ii] ||
              a->len[jj] != a->len[ii] || a->elen[jj] != a->elen[ii]) continue;
          for (q = a->pe[jj]; q < a->pe[jj] + a->len[jj]; q++)
            if (a->mark[a->iw[q]] != stamp) { same = 0; break; }
          if (!same) continue;
          a->nv[ii] += a->nv[jj];
          a->nv[jj] = 0;
          a->st[jj] = AMD_DEAD;
          a->len[jj] = 0;
          amd_append(a, ii, jj);
        }
      }
      a->hhead[b] = -1;
    }

    /*** 6. approximate degrees, compress L_p */
    degme = 0;
    k = pLp;
    for (ip = pLp; ip < pLp + nLp; ip++) {
      i = a->iw[ip];
      if (a->st[i] != AMD_VAR) continue;
      a->iw[k++] = i;
      degme += a->nv[i];
    }
    nLp = k - pLp;
    a->len[p] = nLp;
    nel += nvpiv;
    for (ip = pLp; ip < pLp + nLp; ip++) {
      INT d, d2, d3;
      i = a->iw[ip];
      d = nsparse - nel - a->nv[i];
      d2 = a->deg[i] + degme - a->nv[i];
      d3 = a->dext[i] + degme - a->nv[i];
      if (d2 < d) d = d2;
      if (d3 < d) d = d3;
      if (d < 0) d = 0;
      amd_insert(a, i, d);
      if (d < mindeg) mindeg = d;
    }
    a->deg[p] = degme;  /* nu(L_p), kept */
    a->nv[p] = nvpiv;
    if (nLp == 0) a->st[p] = AMD_DEAD;
    wflg += (int64_t)n + 1;

    /*** 7. order the vertices of the pivot */
    for (j = p; j >= 0; j = a->mnext[j]) perm[kout++] = j;
  }

  /* dense vertices last */
  for (i = 0; i < n; i++) if (a->st[i] == AMD_DENSE) perm[kout++] = i;
  if (kout != n) { status = -2; goto done; }
  if (iperm) for (k = 0; k < n; k++) iperm[perm[k]] = k;

done:
  free(cnt); free(xadj); free(adj);
  free(a->iw); free(a->pe); free(a->len); free(a->elen); free(a->nv); free(a->st);
  free(a->deg); free(a->dext); free(a->head); free(a->next); free(a->prev);
  free(a->mnext); free(a->mtail); free(a->w); free(a->mark); free(a->hkey);
  free(a->hhead); free(a->hnext); free(a->buf);
  return status;
}
