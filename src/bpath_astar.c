// bpath_astar.c -- Goal-directed point-to-point shortest-path solvers:
//   * bpath_bi_graph   : forward + transposed reverse CSR graph in O(n + m)
//   * bpath_landmarks  : farthest-point peripheral ALT tables in vertex-major
//                        [v * k + l] layout with finite upper caps (max_from,
//                        max_to), zero-malloc stack query buffer (k <= 32),
//                        and runtime-dispatched AVX-512VL / AVX2 / SSE2 / NEON
//                        fused (h_f, h_b) lower-bound reductions
//   * A*, Bidirectional Dijkstra (with generational Dial2 u32 fast path),
//     unidirectional ALT, and symmetric Goldberg-Harrelson Bi-ALT.

#include "bpath_internal.h"

#if BPATH_HAVE_X86_SIMD
#include <immintrin.h>
#elif BPATH_HAVE_NEON
#include <arm_neon.h>
#endif

#define BP_STACK_LM_CAP 32u

static inline double astar_sanitize_h(double h) {
  return (h > 0.0 && isfinite(h)) ? h : 0.0;
}

// ---- BiCsrGraph (O(n + m) CSR transpose) ----------------------------------

bpath_status bpath_bi_graph_from_csr(const bpath_graph *fwd, int copy_fwd,
                                     bpath_bi_graph *out) {
  if (fwd == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (out == NULL)
    return BPATH_ERR_NULL_OUT;
  assert(dmmsy_graph_ok(fwd) && "malformed CSR: see dmmsy_graph_ok");

  memset(out, 0, sizeof(*out));
  const node_t n = fwd->n;
  const node_t m = fwd->m;

  node_t *in_deg = (node_t *)xcalloc((size_t)(n ? n : 1u), sizeof(node_t));
  for (node_t i = 0; i < m; i++)
    in_deg[fwd->edges[i].v]++;

  node_t *rev_off = (node_t *)xmalloc(sizeof(node_t) * ((size_t)n + 1u));
  rev_off[0] = 0;
  node_t acc = 0;
  for (node_t u = 0; u < n; u++) {
    acc += in_deg[u];
    rev_off[u + 1u] = acc;
  }
  free(in_deg);

  Edge *rev_edges = (Edge *)xmalloc(sizeof(Edge) * (size_t)(m ? m : 1u));
  node_t *cursor = (node_t *)xmalloc(sizeof(node_t) * (size_t)(n ? n : 1u));
  if (n > 0u)
    memcpy(cursor, rev_off, sizeof(node_t) * (size_t)n);
  for (node_t u = 0; u < n; u++) {
    for (node_t i = fwd->offset[u]; i < fwd->offset[u + 1u]; i++) {
      Edge e = fwd->edges[i];
      node_t pos = cursor[e.v]++;
      rev_edges[pos].v = u;
      rev_edges[pos].w = e.w;
    }
  }
  free(cursor);

  if (copy_fwd) {
    out->fwd.n = n;
    out->fwd.m = m;
    out->fwd.mean_weight = fwd->mean_weight;
    out->fwd.offset = (node_t *)xmalloc(sizeof(node_t) * ((size_t)n + 1u));
    memcpy(out->fwd.offset, fwd->offset, sizeof(node_t) * ((size_t)n + 1u));
    out->fwd.edges = (Edge *)xmalloc(sizeof(Edge) * (size_t)(m ? m : 1u));
    if (m > 0u)
      memcpy(out->fwd.edges, fwd->edges, sizeof(Edge) * (size_t)m);
    out->owns_fwd = 1;
  } else {
    out->fwd = *fwd;
    out->owns_fwd = 0;
  }

  out->rev.n = n;
  out->rev.m = m;
  out->rev.offset = rev_off;
  out->rev.edges = rev_edges;
  out->rev.mean_weight = fwd->mean_weight;
  return BPATH_OK;
}

void bpath_bi_graph_free(bpath_bi_graph *g) {
  if (g == NULL)
    return;
  free_graph(&g->rev);
  if (g->owns_fwd)
    free_graph(&g->fwd);
  memset(g, 0, sizeof(*g));
}

// ---- Landmarks (farthest-point sampling + SIMD lower bounds) --------------

bpath_status bpath_landmarks_build_ws(bpath_workspace *ws,
                                      const bpath_bi_graph *g, node_t k,
                                      bpath_landmarks *out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (out == NULL)
    return BPATH_ERR_NULL_OUT;

  memset(out, 0, sizeof(*out));
  const node_t n = g->fwd.n;
  if (k > n)
    k = n;
  out->n = n;
  out->k = k;
  if (n == 0u || k == 0u)
    return BPATH_OK;

  weight_t *d_from = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)n);
  weight_t *d_to = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)n);
  uint8_t *chosen = (uint8_t *)xcalloc((size_t)n, sizeof(uint8_t));
  double *min_score = (double *)xmalloc(sizeof(double) * (size_t)n);
  for (node_t v = 0; v < n; v++)
    min_score[v] = (double)INFINITY;

  node_t s0 = 0u;
  bpath_status st = bpath_solve_ws(ws, &g->fwd, &s0, NULL, 1u, NULL, d_from,
                                   NULL, NULL, NULL);
  if (st != BPATH_OK) {
    free(d_from);
    free(d_to);
    free(chosen);
    free(min_score);
    return st;
  }
  node_t first_lm = 0u;
  double best_d0 = -1.0;
  for (node_t v = 0; v < n; v++) {
    double dv = (double)d_from[v];
    if (isfinite(dv) && dv > best_d0) {
      best_d0 = dv;
      first_lm = v;
    }
  }

  size_t nk = (size_t)n * (size_t)k;
  out->selected = (node_t *)xmalloc(sizeof(node_t) * (size_t)k);
  out->from_l = (double *)xmalloc(sizeof(double) * nk);
  out->to_l = (double *)xmalloc(sizeof(double) * nk);
  out->max_from = (double *)xmalloc(sizeof(double) * (size_t)k);
  out->max_to = (double *)xmalloc(sizeof(double) * (size_t)k);

  for (node_t idx = 0; idx < k; idx++) {
    node_t lm;
    if (idx == 0u) {
      lm = first_lm;
    } else {
      node_t best_v = 0u;
      double best_finite = -1.0;
      node_t unreached_v = NODE_MAX;
      for (node_t v = 0; v < n; v++) {
        if (chosen[v])
          continue;
        double sc = min_score[v];
        if (isfinite(sc)) {
          if (sc > best_finite) {
            best_finite = sc;
            best_v = v;
          }
        } else if (unreached_v == NODE_MAX) {
          unreached_v = v;
        }
      }
      if (best_finite >= 0.0)
        lm = best_v;
      else
        lm = (unreached_v != NODE_MAX) ? unreached_v : 0u;
    }

    chosen[lm] = 1u;
    out->selected[idx] = lm;

    st = bpath_solve_ws(ws, &g->fwd, &lm, NULL, 1u, NULL, d_from, NULL, NULL,
                        NULL);
    if (st == BPATH_OK) {
      st = bpath_solve_ws(ws, &g->rev, &lm, NULL, 1u, NULL, d_to, NULL, NULL,
                          NULL);
    }
    if (st != BPATH_OK) {
      free(d_from);
      free(d_to);
      free(chosen);
      free(min_score);
      bpath_landmarks_free(out);
      return st;
    }

    double mf = 0.0;
    double mt = 0.0;
    for (node_t v = 0; v < n; v++) {
      double df = (double)d_from[v];
      double dt = (double)d_to[v];
      size_t off = (size_t)v * (size_t)k + (size_t)idx;
      out->from_l[off] = df;
      out->to_l[off] = dt;
      if (isfinite(df) && df > mf)
        mf = df;
      if (isfinite(dt) && dt > mt)
        mt = dt;
      double reach = (double)INFINITY;
      if (isfinite(df) && isfinite(dt))
        reach = (df < dt) ? df : dt;
      else if (isfinite(df))
        reach = df;
      else if (isfinite(dt))
        reach = dt;
      if (reach < min_score[v])
        min_score[v] = reach;
    }
    out->max_from[idx] = mf;
    out->max_to[idx] = mt;
  }

  free(d_from);
  free(d_to);
  free(chosen);
  free(min_score);
  return BPATH_OK;
}

bpath_status bpath_landmarks_build(const bpath_bi_graph *g, node_t k,
                                   bpath_landmarks *out) {
  return bpath_landmarks_build_ws(dmmsy_ws_thread_or(NULL), g, k, out);
}

void bpath_landmarks_free(bpath_landmarks *lm) {
  if (lm == NULL)
    return;
  free(lm->selected);
  free(lm->from_l);
  free(lm->to_l);
  free(lm->max_from);
  free(lm->max_to);
  memset(lm, 0, sizeof(*lm));
}

double bpath_landmarks_heuristic_forward(const bpath_landmarks *lm, node_t u,
                                         node_t goal) {
  if (lm == NULL || lm->k == 0u || u >= lm->n || goal >= lm->n || u == goal)
    return 0.0;
  const size_t k = (size_t)lm->k;
  const double *from_u = lm->from_l + (size_t)u * k;
  const double *to_u = lm->to_l + (size_t)u * k;
  const double *from_t = lm->from_l + (size_t)goal * k;
  const double *to_t = lm->to_l + (size_t)goal * k;
  const double *max_to = lm->max_to;

  double acc = 0.0;
  for (size_t i = 0; i < k; i++) {
    double tf = isfinite(from_t[i]) ? from_t[i] : 0.0;
    double b1 = tf - from_u[i];
    double tu_cap = (to_u[i] < max_to[i]) ? to_u[i] : max_to[i];
    double b2 = tu_cap - to_t[i];
    if (b1 > acc)
      acc = b1;
    if (b2 > acc)
      acc = b2;
  }
  return acc;
}

double bpath_landmarks_heuristic_backward(const bpath_landmarks *lm,
                                          node_t start, node_t u) {
  return bpath_landmarks_heuristic_forward(lm, start, u);
}

// ---- Prepared zero-malloc (k <= 32) SIMD ALT structures -------------------

typedef struct {
  const double *from_l;
  const double *to_l;
  const double *max_to;
  double *tf;
  double *tt;
  double tf_stack[BP_STACK_LM_CAP];
  double tt_stack[BP_STACK_LM_CAP];
  size_t k;
  int heap_alloc;
} BPathPrepGoal;

static void prep_goal_init(BPathPrepGoal *p, const bpath_landmarks *lm,
                           node_t goal) {
  size_t k = (size_t)lm->k;
  p->from_l = lm->from_l;
  p->to_l = lm->to_l;
  p->max_to = lm->max_to;
  p->k = k;
  if (k <= BP_STACK_LM_CAP) {
    p->tf = p->tf_stack;
    p->tt = p->tt_stack;
    p->heap_alloc = 0;
  } else {
    p->tf = (double *)xmalloc(sizeof(double) * k);
    p->tt = (double *)xmalloc(sizeof(double) * k);
    p->heap_alloc = 1;
  }
  const double *g_from = lm->from_l + (size_t)goal * k;
  const double *g_to = lm->to_l + (size_t)goal * k;
  for (size_t i = 0; i < k; i++) {
    p->tf[i] = isfinite(g_from[i]) ? g_from[i] : 0.0;
    p->tt[i] = g_to[i];
  }
}

static void prep_goal_free(BPathPrepGoal *p) {
  if (p->heap_alloc) {
    free(p->tf);
    free(p->tt);
  }
}

typedef struct {
  const double *from_l;
  const double *to_l;
  const double *max_from;
  const double *max_to;
  double *tf;
  double *tt;
  double *sf;
  double *st;
  double tf_stack[BP_STACK_LM_CAP];
  double tt_stack[BP_STACK_LM_CAP];
  double sf_stack[BP_STACK_LM_CAP];
  double st_stack[BP_STACK_LM_CAP];
  size_t k;
  int heap_alloc;
} BPathPrepBi;

static void prep_bi_init(BPathPrepBi *p, const bpath_landmarks *lm,
                         node_t start, node_t goal) {
  size_t k = (size_t)lm->k;
  p->from_l = lm->from_l;
  p->to_l = lm->to_l;
  p->max_from = lm->max_from;
  p->max_to = lm->max_to;
  p->k = k;
  if (k <= BP_STACK_LM_CAP) {
    p->tf = p->tf_stack;
    p->tt = p->tt_stack;
    p->sf = p->sf_stack;
    p->st = p->st_stack;
    p->heap_alloc = 0;
  } else {
    p->tf = (double *)xmalloc(sizeof(double) * k);
    p->tt = (double *)xmalloc(sizeof(double) * k);
    p->sf = (double *)xmalloc(sizeof(double) * k);
    p->st = (double *)xmalloc(sizeof(double) * k);
    p->heap_alloc = 1;
  }
  const double *g_from = lm->from_l + (size_t)goal * k;
  const double *g_to = lm->to_l + (size_t)goal * k;
  const double *s_from = lm->from_l + (size_t)start * k;
  const double *s_to = lm->to_l + (size_t)start * k;
  for (size_t i = 0; i < k; i++) {
    p->tf[i] = isfinite(g_from[i]) ? g_from[i] : 0.0;
    p->tt[i] = g_to[i];
    p->sf[i] = s_from[i];
    p->st[i] = isfinite(s_to[i]) ? s_to[i] : 0.0;
  }
}

static void prep_bi_free(BPathPrepBi *p) {
  if (p->heap_alloc) {
    free(p->tf);
    free(p->tt);
    free(p->sf);
    free(p->st);
  }
}

// ---- Monomorphized Tier Instantiations (base, AVX2, AVX-512VL) ------------

#define BP_A_TIER BP_TIER_SIMD128
#define BP_A_ATTR
#define BP_AFN(id) bp_a_base_##id
#include "bpath_astar_inc.h"
#undef BP_A_TIER
#undef BP_A_ATTR
#undef BP_AFN

#if BPATH_HAVE_X86_TARGET_ATTR
#define BP_A_TIER BP_TIER_AVX2
#define BP_A_ATTR BPATH_TARGET_AVX2
#define BP_AFN(id) bp_a_avx2_##id
#include "bpath_astar_inc.h"
#undef BP_A_TIER
#undef BP_A_ATTR
#undef BP_AFN

#define BP_A_TIER BP_TIER_AVX512
#define BP_A_ATTR BPATH_TARGET_AVX512
#define BP_AFN(id) bp_a_avx512_##id
#include "bpath_astar_inc.h"
#undef BP_A_TIER
#undef BP_A_ATTR
#undef BP_AFN
#endif

// ---- Runtime Dispatchers --------------------------------------------------

static bpath_status astar_run(dmmsy_workspace *owner, const CSRGraph *g,
                              node_t start, node_t goal,
                              bpath_heuristic_fn heuristic, void *user_ctx,
                              const bpath_landmarks *lm, node_t *path_buf,
                              node_t path_cap, bpath_path_result *out) {
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (out == NULL)
    return BPATH_ERR_NULL_OUT;
  if (path_buf == NULL && path_cap > 0u)
    return BPATH_ERR_NULL_OUT;
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");
  if (start >= g->n)
    return BPATH_ERR_BAD_SOURCE;
  if (goal >= g->n)
    return BPATH_ERR_BAD_TARGET;

  if (start == goal) {
    out->found = 1;
    out->dist = (weight_t)0.0;
    out->path_len = 1u;
    if (path_buf != NULL) {
      if (path_cap < 1u)
        return BPATH_ERR_TRUNCATED;
      path_buf[0] = start;
    }
    return BPATH_OK;
  }

  BPathWS *ws = bpath_ws_acquire(owner, g->n);
  const uint64_t *nbr_vw = bpath_peek_cached_nbr_vw(ws, g);

  BPathPrepGoal prep;
  const BPathPrepGoal *prep_ptr = NULL;
  if (lm != NULL && lm->k > 0u && lm->n == g->n) {
    prep_goal_init(&prep, lm, goal);
    prep_ptr = &prep;
  }

  bpath_status st;
#if BPATH_HAVE_X86_TARGET_ATTR
  uint8_t tier = bpath_max_supported_tier();
  if (tier >= BPATH_K_AVX512) {
    st =
        bp_a_avx512_astar_run_tier(ws, g, nbr_vw, start, goal, heuristic,
                                   user_ctx, prep_ptr, path_buf, path_cap, out);
  } else if (tier >= BPATH_K_AVX2) {
    st = bp_a_avx2_astar_run_tier(ws, g, nbr_vw, start, goal, heuristic,
                                  user_ctx, prep_ptr, path_buf, path_cap, out);
  } else
#endif
  {
    st = bp_a_base_astar_run_tier(ws, g, nbr_vw, start, goal, heuristic,
                                  user_ctx, prep_ptr, path_buf, path_cap, out);
  }

  if (prep_ptr != NULL)
    prep_goal_free(&prep);
  return st;
}

static bpath_status bidir_run(dmmsy_workspace *owner, const bpath_bi_graph *g,
                              const bpath_landmarks *lm, node_t start,
                              node_t goal, node_t *path_buf, node_t path_cap,
                              bpath_path_result *out) {
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (out == NULL)
    return BPATH_ERR_NULL_OUT;
  if (path_buf == NULL && path_cap > 0u)
    return BPATH_ERR_NULL_OUT;
  assert(dmmsy_graph_ok(&g->fwd) && "malformed forward CSR");
  assert(dmmsy_graph_ok(&g->rev) && "malformed reverse CSR");
  if (start >= g->fwd.n)
    return BPATH_ERR_BAD_SOURCE;
  if (goal >= g->fwd.n)
    return BPATH_ERR_BAD_TARGET;

  if (start == goal) {
    out->found = 1;
    out->dist = (weight_t)0.0;
    out->path_len = 1u;
    if (path_buf != NULL) {
      if (path_cap < 1u)
        return BPATH_ERR_TRUNCATED;
      path_buf[0] = start;
    }
    return BPATH_OK;
  }

  BPathWS *ws = bpath_ws_acquire(owner, g->fwd.n);
  int use_alt = (lm != NULL && lm->k > 0u && lm->n == g->fwd.n);
#if BPATH_HAVE_X86_TARGET_ATTR
  uint8_t tier = bpath_max_supported_tier();
#endif

#if !defined(BPATH_NODE_64) && !defined(BPATH_WEIGHT_FLOAT)
  if (!use_alt) {
    BPathGraphCache *gcf = bpath_prepare_graph(ws, &g->fwd, 0);
    BPathGraphCache *gcr = bpath_prepare_graph(ws, &g->rev, 0);
    if (gcf->all_int && gcf->ring_ok && gcf->scale == 1u && gcf->nbr_vw_valid &&
        gcr->nbr_vw_valid && g->fwd.n <= (node_t)INT32_MAX &&
        (double)g->fwd.n * (double)gcf->max_w < (double)INT32_MAX) {
#if BPATH_HAVE_X86_TARGET_ATTR
      if (tier >= BPATH_K_AVX512)
        return bp_a_avx512_bidir_dial_int_tier(ws, g, gcf, gcr, start, goal,
                                               path_buf, path_cap, out);
      if (tier >= BPATH_K_AVX2)
        return bp_a_avx2_bidir_dial_int_tier(ws, g, gcf, gcr, start, goal,
                                             path_buf, path_cap, out);
#endif
      return bp_a_base_bidir_dial_int_tier(ws, g, gcf, gcr, start, goal,
                                           path_buf, path_cap, out);
    }
  }
#endif

  const uint64_t *fwd_vw = bpath_peek_cached_nbr_vw(ws, &g->fwd);
  const uint64_t *rev_vw = bpath_peek_cached_nbr_vw(ws, &g->rev);

  BPathPrepBi prep;
  const BPathPrepBi *prep_ptr = NULL;
  if (use_alt) {
    prep_bi_init(&prep, lm, start, goal);
    prep_ptr = &prep;
  }

  bpath_status st;
#if BPATH_HAVE_X86_TARGET_ATTR
  if (tier >= BPATH_K_AVX512) {
    st = bp_a_avx512_bidir_radix_tier(ws, g, fwd_vw, rev_vw, prep_ptr, start,
                                      goal, path_buf, path_cap, out);
  } else if (tier >= BPATH_K_AVX2) {
    st = bp_a_avx2_bidir_radix_tier(ws, g, fwd_vw, rev_vw, prep_ptr, start,
                                    goal, path_buf, path_cap, out);
  } else
#endif
  {
    st = bp_a_base_bidir_radix_tier(ws, g, fwd_vw, rev_vw, prep_ptr, start,
                                    goal, path_buf, path_cap, out);
  }

  if (prep_ptr != NULL)
    prep_bi_free(&prep);
  return st;
}

// ---- Public entry points --------------------------------------------------

bpath_status bpath_shortest_path_astar_ws(
    bpath_workspace *ws, const bpath_graph *g, node_t start, node_t goal,
    bpath_heuristic_fn heuristic, void *user_ctx, node_t *path_buf,
    node_t path_cap, bpath_path_result *out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return astar_run(ws, g, start, goal, heuristic, user_ctx, NULL, path_buf,
                   path_cap, out);
}

bpath_status bpath_shortest_path_astar(const bpath_graph *g, node_t start,
                                       node_t goal,
                                       bpath_heuristic_fn heuristic,
                                       void *user_ctx, node_t *path_buf,
                                       node_t path_cap,
                                       bpath_path_result *out) {
  return astar_run(dmmsy_ws_thread_or(NULL), g, start, goal, heuristic,
                   user_ctx, NULL, path_buf, path_cap, out);
}

bpath_status bpath_shortest_path_alt_ws(bpath_workspace *ws,
                                        const bpath_graph *g,
                                        const bpath_landmarks *lm, node_t start,
                                        node_t goal, node_t *path_buf,
                                        node_t path_cap,
                                        bpath_path_result *out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return astar_run(ws, g, start, goal, NULL, NULL, lm, path_buf, path_cap, out);
}

bpath_status bpath_shortest_path_alt(const bpath_graph *g,
                                     const bpath_landmarks *lm, node_t start,
                                     node_t goal, node_t *path_buf,
                                     node_t path_cap, bpath_path_result *out) {
  return astar_run(dmmsy_ws_thread_or(NULL), g, start, goal, NULL, NULL, lm,
                   path_buf, path_cap, out);
}

bpath_status bpath_shortest_path_bidirectional_ws(
    bpath_workspace *ws, const bpath_bi_graph *g, node_t start, node_t goal,
    node_t *path_buf, node_t path_cap, bpath_path_result *out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return bidir_run(ws, g, NULL, start, goal, path_buf, path_cap, out);
}

bpath_status bpath_shortest_path_bidirectional(const bpath_bi_graph *g,
                                               node_t start, node_t goal,
                                               node_t *path_buf,
                                               node_t path_cap,
                                               bpath_path_result *out) {
  return bidir_run(dmmsy_ws_thread_or(NULL), g, NULL, start, goal, path_buf,
                   path_cap, out);
}

bpath_status bpath_shortest_path_bidirectional_alt_ws(
    bpath_workspace *ws, const bpath_bi_graph *g, const bpath_landmarks *lm,
    node_t start, node_t goal, node_t *path_buf, node_t path_cap,
    bpath_path_result *out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return bidir_run(ws, g, lm, start, goal, path_buf, path_cap, out);
}

bpath_status bpath_shortest_path_bidirectional_alt(
    const bpath_bi_graph *g, const bpath_landmarks *lm, node_t start,
    node_t goal, node_t *path_buf, node_t path_cap, bpath_path_result *out) {
  return bidir_run(dmmsy_ws_thread_or(NULL), g, lm, start, goal, path_buf,
                   path_cap, out);
}
