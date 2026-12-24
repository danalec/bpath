/* CSR graph representation and generators for the standalone Dial suite. */

#ifndef DIAL_GRAPH_H
#define DIAL_GRAPH_H

#include "dial_util.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  int n;
  int64_t m;    /* arcs */
  int64_t *off; /* n + 1 offsets into dst/wt */
  int32_t *dst;
  int64_t *wt;
  int64_t scale; /* 1 = integral weights; B = weights are multiples of 1/B */
  int64_t max_weight;
  int max_degree;
  int64_t sum_weight;
} dial_graph;

typedef struct {
  uint64_t s;
} dial_rng;

static inline uint64_t dial_rng_next(dial_rng *r) {
  uint64_t z = (r->s += 0x9E3779B97F4A7C15ull);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  return z ^ (z >> 31);
}

static inline int64_t dial_rng_range(dial_rng *r, int64_t lo, int64_t hi) {
  uint64_t span = (uint64_t)(hi - lo) + 1ull;
  if (span == 0)
    return (int64_t)dial_rng_next(r);
  return lo + (int64_t)(dial_rng_next(r) % span);
}

static inline void dial_graph_build(dial_graph *g, int n, const int32_t *eu,
                                    const int32_t *ev, const int64_t *ew,
                                    int64_t m, int64_t scale) {
  memset(g, 0, sizeof(*g));
  if (n < 1)
    dial_die("dial_graph_build: n must be at least 1, got %d", n);
  g->n = n;
  g->m = m;
  g->scale = scale;
  g->off = (int64_t *)dial_xcalloc((size_t)n + 1, sizeof(int64_t));
  g->dst = (int32_t *)dial_xmalloc((size_t)(m ? m : 1) * sizeof(int32_t));
  g->wt = (int64_t *)dial_xmalloc((size_t)(m ? m : 1) * sizeof(int64_t));

  for (int64_t i = 0; i < m; ++i) {
    if (eu[i] < 0 || eu[i] >= n)
      dial_die("dial_graph_build: arc %lld has source %d outside [0, %d)",
               (long long)i, (int)eu[i], n);
    if (ev[i] < 0 || ev[i] >= n)
      dial_die("dial_graph_build: arc %lld has target %d outside [0, %d)",
               (long long)i, (int)ev[i], n);
    if (ew[i] < 0)
      dial_die("dial_graph_build: arc %lld has negative weight %lld",
               (long long)i, (long long)ew[i]);
  }
  for (int64_t i = 0; i < m; ++i)
    g->off[eu[i] + 1]++;
  for (int v = 0; v < n; ++v)
    g->off[v + 1] += g->off[v];

  int64_t *cursor =
      (int64_t *)dial_xmalloc((size_t)(n ? n : 1) * sizeof(int64_t));
  memcpy(cursor, g->off, (size_t)n * sizeof(int64_t));
  for (int64_t i = 0; i < m; ++i) {
    int32_t u = eu[i];
    int64_t at = cursor[u]++;
    g->dst[at] = ev[i];
    g->wt[at] = ew[i];
  }
  free(cursor);

  g->max_weight = 0;
  g->max_degree = 0;
  g->sum_weight = 0;
  for (int v = 0; v < n; ++v) {
    int64_t deg = g->off[v + 1] - g->off[v];
    if (deg > g->max_degree)
      g->max_degree = (int)deg;
    for (int64_t i = g->off[v]; i < g->off[v + 1]; ++i) {
      if (g->wt[i] > g->max_weight)
        g->max_weight = g->wt[i];
      g->sum_weight += g->wt[i];
    }
  }
}

static inline void dial_graph_free(dial_graph *g) {
  free(g->off);
  free(g->dst);
  free(g->wt);
  memset(g, 0, sizeof(*g));
}

static inline void dial_graph_rescale(dial_graph *g, int64_t factor) {
  if (factor == 1)
    return;
  for (int64_t i = 0; i < g->m; ++i) {
    g->wt[i] = dial_mul_checked(g->wt[i], factor, "scaled weight");
  }
  g->max_weight = dial_mul_checked(g->max_weight, factor, "scaled max weight");
  g->sum_weight = dial_mul_checked(g->sum_weight, factor, "scaled weight sum");
  g->scale *= factor;
}

static inline uint64_t dial_graph_window(const dial_graph *g) {
  return (uint64_t)(g->max_degree > 0 ? g->max_degree : 1) *
         (uint64_t)g->max_weight;
}

typedef struct {
  int32_t *u;
  int32_t *v;
  int64_t *w;
  int64_t n;   /* arcs stored */
  int64_t cap; /* arcs the buffer can hold */
} dial_edgelist;

#define DIAL_ELIST_MIN 64

static inline void dial_elist_reserve(dial_edgelist *e, int64_t want) {
  if (want <= e->cap)
    return;
  int64_t cap = e->cap ? e->cap : DIAL_ELIST_MIN;
  while (cap < want) {
    if (cap > ((int64_t)1 << 40))
      dial_die("dial edge list overflow");
    cap *= 2;
  }
  /* realloc(NULL, size) is malloc(size), so the first reserve needs no special
   * case. */
  e->u = (int32_t *)dial_xrealloc(e->u, (size_t)cap * sizeof(int32_t));
  e->v = (int32_t *)dial_xrealloc(e->v, (size_t)cap * sizeof(int32_t));
  e->w = (int64_t *)dial_xrealloc(e->w, (size_t)cap * sizeof(int64_t));
  e->cap = cap;
}

static inline void dial_elist_push(dial_edgelist *e, int32_t u, int32_t v,
                                   int64_t w) {
  if (e->n >= e->cap)
    dial_elist_reserve(e, e->n + 1);
  e->u[e->n] = u;
  e->v[e->n] = v;
  e->w[e->n] = w;
  ++e->n;
}

static inline void dial_elist_push2(dial_edgelist *e, int32_t u, int32_t v,
                                    int64_t w) {
  if (e->n + 2 > e->cap)
    dial_elist_reserve(e, e->n + 2);
  e->u[e->n] = u;
  e->v[e->n] = v;
  e->w[e->n] = w;
  ++e->n;
  e->u[e->n] = v;
  e->v[e->n] = u;
  e->w[e->n] = w;
  ++e->n;
}

static inline void dial_elist_free(dial_edgelist *e) {
  free(e->u);
  free(e->v);
  free(e->w);
  e->u = NULL;
  e->v = NULL;
  e->w = NULL;
  e->n = 0;
  e->cap = 0;
}

static inline void dial_gen_er(dial_graph *g, int n, int avg_deg, int64_t wmin,
                               int64_t wmax, uint64_t seed) {
  dial_rng rng = {seed};
  dial_edgelist el = {NULL, NULL, NULL, 0, 0};
  int64_t bound = 2 * (int64_t)n * avg_deg;
  dial_elist_reserve(&el, bound);
  for (int v = 0; v < n; ++v) {
    for (int k = 0; k < avg_deg; ++k) {
      int u = (int)(dial_rng_next(&rng) % (uint64_t)n);
      if (u == v)
        continue;
      dial_elist_push2(&el, (int32_t)v, (int32_t)u,
                       dial_rng_range(&rng, wmin, wmax));
    }
  }
  if (el.n > bound)
    dial_die("dial_gen_er: produced %lld arcs, bound is %lld", (long long)el.n,
             (long long)bound);
  dial_graph_build(g, n, el.u, el.v, el.w, el.n, 1);
  dial_elist_free(&el);
}

/* 2D grid, 4-neighbour, wrapped into a rectangle of w * h vertices. */
static inline void dial_gen_grid(dial_graph *g, int w, int h, int64_t wmin,
                                 int64_t wmax, uint64_t seed) {
  dial_rng rng = {seed};
  int n = w * h;
  int64_t expect = 2 * ((int64_t)w * (h - 1) + (int64_t)h * (w - 1));
  dial_edgelist el = {NULL, NULL, NULL, 0, 0};
  dial_elist_reserve(&el, expect);
  for (int y = 0; y < h; ++y) {
    for (int x = 0; x < w; ++x) {
      int u = y * w + x;
      if (x + 1 < w)
        dial_elist_push2(&el, (int32_t)u, (int32_t)(u + 1),
                         dial_rng_range(&rng, wmin, wmax));
      if (y + 1 < h)
        dial_elist_push2(&el, (int32_t)u, (int32_t)(u + w),
                         dial_rng_range(&rng, wmin, wmax));
    }
  }
  if (el.n != expect)
    dial_die("dial_gen_grid: produced %lld arcs, expected %lld",
             (long long)el.n, (long long)expect);
  dial_graph_build(g, n, el.u, el.v, el.w, el.n, 1);
  dial_elist_free(&el);
}

static inline void dial_gen_chain(dial_graph *g, int n, int64_t wmin,
                                  int64_t wmax, uint64_t seed) {
  dial_rng rng = {seed};
  int64_t expect = n > 1 ? 2 * (int64_t)(n - 1) : 0;
  dial_edgelist el = {NULL, NULL, NULL, 0, 0};
  dial_elist_reserve(&el, expect);
  for (int v = 0; v + 1 < n; ++v)
    dial_elist_push2(&el, (int32_t)v, (int32_t)(v + 1),
                     dial_rng_range(&rng, wmin, wmax));
  if (el.n != expect)
    dial_die("dial_gen_chain: produced %lld arcs, expected %lld",
             (long long)el.n, (long long)expect);
  dial_graph_build(g, n, el.u, el.v, el.w, el.n, 1);
  dial_elist_free(&el);
}

static inline int dial_graph_load_dimacs(dial_graph *g, const char *path) {
  FILE *f = fopen(path, "rb");
  if (!f)
    return 0;
  char line[512];
  int n = -1;
  int64_t m = -1;
  int seen_header = 0;
  dial_edgelist el = {NULL, NULL, NULL, 0, 0};
  int ok = 0;

  while (fgets(line, sizeof(line), f)) {
    if (line[0] == 'c' || line[0] == '\n' || line[0] == '\r')
      continue;
    if (line[0] == 'p') {
      char sp[8];
      int pn;
      long long pm;
      if (sscanf(line, "p %7s %d %lld", sp, &pn, &pm) != 3)
        continue;
      if (seen_header) {
        fprintf(stderr, "DIMACS: more than one problem line\n");
        break;
      }
      if (strcmp(sp, "sp") != 0 && strcmp(sp, "max") != 0) {
        fprintf(stderr,
                "DIMACS: unsupported problem type '%s' (need sp or max)\n", sp);
        fclose(f);
        dial_elist_free(&el);
        return 0;
      }
      seen_header = 1;
      n = pn;
      m = pm;
      continue;
    }
    if (line[0] == 'a') {
      long long u, v, w;
      if (sscanf(line, "a %lld %lld %lld", &u, &v, &w) != 3)
        continue;
      if (u < 1 || v < 1 || u > n || v > n || w < 0)
        continue;
      dial_elist_push2(&el, (int32_t)(u - 1), (int32_t)(v - 1), w);
    }
  }
  fclose(f);
  if (seen_header && m >= 0 && el.n != 2 * m)
    fprintf(stderr, "DIMACS: header claims %lld arcs, read %lld\n",
            (long long)m, (long long)(el.n / 2));
  if (n > 0 && el.n > 0) {
    dial_graph_build(g, n, el.u, el.v, el.w, el.n, 1);
    ok = 1;
  }
  dial_elist_free(&el);
  return ok;
}

static inline int64_t *dial_unscale(const int64_t *dist, int n, int64_t scale) {
  if (scale == 1)
    return NULL;
  if (n <= 0)
    return NULL;
  int64_t *out = (int64_t *)dial_xmalloc((size_t)n * sizeof(int64_t));
  for (int64_t i = 0; i < n; ++i) {
    if (dist[i] == DIAL_INF_DIST) {
      out[i] = DIAL_INF_DIST;
      continue;
    }
    if (dist[i] % scale != 0) {
      free(out);
      return NULL;
    }
    out[i] = dist[i] / scale;
  }
  return out;
}

#ifdef __cplusplus
}
#endif

#endif /* DIAL_GRAPH_H */
