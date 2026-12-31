// test_bpath.c -- Verification suite for the generalized bpath engine.
//
// Checks API status contracts, dense & sparse parity against an independent
// Bellman-Ford reference across all four executors (heap4, dial2, radix16,
// radix2) and auto-dispatch, negative seed potentials, inclusive/exclusive
// budgets, Voronoi root provenance, cardinality-capped stopping (k_stop_exact),
// target-set early stopping (ANY/ALL), min-out-arc pruning, workspace reuse,
// and cache invalidation.

#include "../include/bpath.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t g_rng = UINT64_C(0xD1B54A32D192ED03);
static int g_checks = 0;

static uint64_t rng_next(void) {
  uint64_t z = (g_rng += UINT64_C(0x9E3779B97F4A7C15));
  z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
  return z ^ (z >> 31);
}

static node_t rng_below(node_t hi) {
  return (node_t)(rng_next() % hi);
}

static double rng_unit(void) {
  return (double)(rng_next() >> 11) * (1.0 / 9007199254740992.0);
}

#define CHECK(cond, msg)                                                       \
  do {                                                                         \
    g_checks++;                                                                \
    if (!(cond)) {                                                             \
      fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg));        \
      exit(1);                                                                 \
    }                                                                          \
  } while (0)

typedef enum {
  R_INT = 0,
  R_UNIF = 1,
  R_EXP = 2,
  R_TINY = 3,
  R_ZERO_MIX = 4
} WeightKind;

static CSRGraph make_graph(node_t n, node_t m, WeightKind wk) {
  CSRGraph g;
  g.n = n;
  g.m = m;
  g.offset = (node_t *)xcalloc((size_t)n + 1u, sizeof(node_t));
  g.edges = (Edge *)xmalloc(sizeof(Edge) * (size_t)(m ? m : 1u));
  node_t *us = (node_t *)xmalloc(sizeof(node_t) * (size_t)(m ? m : 1u));
  node_t *vs = (node_t *)xmalloc(sizeof(node_t) * (size_t)(m ? m : 1u));
  weight_t *ws = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)(m ? m : 1u));
  double sum = 0.0;
  for (node_t i = 0; i < m; i++) {
    us[i] = rng_below(n);
    vs[i] = rng_below(n);
    g.offset[us[i] + 1]++;
    double w = 0.0;
    if (wk == R_INT)
      w = (double)(1u + rng_below(100u));
    else if (wk == R_UNIF)
      w = rng_unit() * 100.0;
    else if (wk == R_EXP)
      w = pow(10.0, -6.0 + 15.0 * rng_unit());
    else if (wk == R_TINY)
      w = 1e-9 + rng_unit() * 1e-6;
    else
      w = (rng_below(4u) == 0u) ? 0.0 : (double)(1u + rng_below(20u));
    ws[i] = (weight_t)w;
    sum += w;
  }
  for (node_t i = 0; i < n; i++)
    g.offset[i + 1] += g.offset[i];
  node_t *cur = (node_t *)xmalloc(sizeof(node_t) * (size_t)n);
  memcpy(cur, g.offset, sizeof(node_t) * (size_t)n);
  for (node_t i = 0; i < m; i++) {
    node_t pos = cur[us[i]]++;
    g.edges[pos].v = vs[i];
    g.edges[pos].w = ws[i];
  }
  g.mean_weight = m ? (weight_t)(sum / (double)m) : (weight_t)0.0;
  free(cur);
  free(us);
  free(vs);
  free(ws);
  return g;
}

// Independent Bellman-Ford reference supporting arbitrary signed seed_d and
// both inclusive (<= B) and exclusive (< B) budgets.
static void bf_oracle(const CSRGraph *g, const node_t *src,
                      const weight_t *seed_d, node_t len_src, weight_t budget,
                      int exclusive, weight_t *d_ref) {
  int bounded = (budget < BPATH_UNBOUNDED);
  for (node_t i = 0; i < g->n; i++)
    d_ref[i] = WEIGHT_MAX;
  for (node_t i = 0; i < len_src; i++) {
    weight_t sd = seed_d ? seed_d[i] : (weight_t)0.0;
    if (!isnan(sd) && sd != WEIGHT_MAX)
      d_ref[src[i]] = sd;
  }
  for (int changed = 1; changed;) {
    changed = 0;
    for (node_t u = 0; u < g->n; u++) {
      weight_t du = d_ref[u];
      if (du == WEIGHT_MAX)
        continue;
      if (bounded && (exclusive ? !(du < budget) : !(du <= budget)))
        continue;
      for (node_t i = g->offset[u]; i < g->offset[u + 1]; i++) {
        node_t v = g->edges[i].v;
        weight_t nd = du + g->edges[i].w;
        if (bounded && (exclusive ? !(nd < budget) : !(nd <= budget)))
          continue;
        if (nd < d_ref[v]) {
          d_ref[v] = nd;
          changed = 1;
        }
      }
    }
  }
}

static int approx_eq(weight_t a, weight_t b) {
  if (a == WEIGHT_MAX && b == WEIGHT_MAX)
    return 1;
  if (a == WEIGHT_MAX || b == WEIGHT_MAX)
    return 0;
  double scale = fabs((double)a) + fabs((double)b) + 1.0;
#ifdef BPATH_WEIGHT_FLOAT
  return fabs((double)a - (double)b) <= 1e-4 * scale;
#else
  return fabs((double)a - (double)b) <= 1e-9 * scale;
#endif
}

// Verify Voronoi root + predecessor chain integrity on every settled vertex.
static void check_forest(const CSRGraph *g, const weight_t *d, const node_t *pr,
                         const node_t *root, const node_t *src,
                         const weight_t *seed_d, node_t len_src) {
  uint8_t *is_seed = (uint8_t *)xcalloc(g->n, sizeof(uint8_t));
  for (node_t i = 0; i < len_src; i++) {
    weight_t sd = seed_d ? seed_d[i] : (weight_t)0.0;
    if (!isnan(sd) && sd != WEIGHT_MAX)
      is_seed[src[i]] = 1;
  }
  for (node_t v = 0; v < g->n; v++) {
    if (d[v] == WEIGHT_MAX) {
      CHECK(pr[v] == NODE_MAX && root[v] == NODE_MAX,
            "unlabelled vertex must have NODE_MAX pr and root");
      continue;
    }
    CHECK(root[v] < g->n && is_seed[root[v]],
          "root[v] must be a labelled seed");
    // Walk predecessors back to root[v] within n steps.
    node_t cur = v;
    node_t steps = 0;
    while (pr[cur] != NODE_MAX) {
      node_t p = pr[cur];
      CHECK(p < g->n && root[p] == root[v], "predecessor root mismatch");
      // Verify an arc (p -> cur) explains d[cur] == d[p] + w.
      int found = 0;
      for (node_t e = g->offset[p]; e < g->offset[p + 1]; e++) {
        if (g->edges[e].v == cur && approx_eq(d[p] + g->edges[e].w, d[cur])) {
          found = 1;
          break;
        }
      }
      CHECK(found, "predecessor arc does not match distance");
      cur = p;
      steps++;
      CHECK(steps <= g->n, "predecessor cycle detected");
    }
    CHECK(cur == root[v], "predecessor chain did not terminate at root[v]");
  }
  free(is_seed);
}

static void test_status_errors(void) {
  CSRGraph g = make_graph(16, 48, R_INT);
  bpath_workspace *ws = bpath_workspace_create();
  weight_t d[16];
  node_t src[2] = {0, 1};
  node_t dup[2] = {3, 3};
  node_t bad_src[1] = {16};
  node_t bad_tgt[1] = {16};
  bpath_entry entries[4];
  node_t out_len = 0;

  CHECK(bpath_solve_ws(NULL, &g, src, NULL, 2, NULL, d, NULL, NULL, NULL) ==
            BPATH_ERR_NULL_WORKSPACE,
        "NULL workspace rejected");
  CHECK(bpath_solve_ws(ws, NULL, src, NULL, 2, NULL, d, NULL, NULL, NULL) ==
            BPATH_ERR_NULL_GRAPH,
        "NULL graph rejected");
  CHECK(bpath_solve_ws(ws, &g, src, NULL, 2, NULL, NULL, NULL, NULL, NULL) ==
            BPATH_ERR_NULL_OUT,
        "NULL d_out rejected");
  CHECK(bpath_solve_ws(ws, &g, src, NULL, 0, NULL, d, NULL, NULL, NULL) ==
            BPATH_ERR_NO_SEEDS,
        "zero seeds rejected");
  CHECK(bpath_solve_ws(ws, &g, NULL, NULL, 2, NULL, d, NULL, NULL, NULL) ==
            BPATH_ERR_NULL_SEEDS,
        "NULL src rejected");
  CHECK(bpath_solve_ws(ws, &g, bad_src, NULL, 1, NULL, d, NULL, NULL, NULL) ==
            BPATH_ERR_BAD_SOURCE,
        "out-of-range source rejected");
  CHECK(bpath_solve_ws(ws, &g, dup, NULL, 2, NULL, d, NULL, NULL, NULL) ==
            BPATH_ERR_DUPLICATE_SEEDS,
        "duplicate seeds rejected");

  bpath_opts o = bpath_opts_default();
  o.budget = (weight_t)NAN;
  CHECK(bpath_solve_ws(ws, &g, src, NULL, 2, &o, d, NULL, NULL, NULL) ==
            BPATH_ERR_BAD_BUDGET,
        "NaN budget rejected");

  o = bpath_opts_default();
  o.len_targets = 1;
  o.targets = NULL;
  CHECK(bpath_solve_ws(ws, &g, src, NULL, 2, &o, d, NULL, NULL, NULL) ==
            BPATH_ERR_NULL_TARGETS,
        "NULL targets rejected");

  o.targets = bad_tgt;
  CHECK(bpath_solve_ws(ws, &g, src, NULL, 2, &o, d, NULL, NULL, NULL) ==
            BPATH_ERR_BAD_TARGET,
        "out-of-range target rejected");

  // Sparse truncation when out_cap is too small.
  bpath_result res;
  bpath_status st = bpath_query_sparse_ws(ws, &g, src, NULL, 2, NULL, entries,
                                          2, &out_len, &res);
  if (res.settled_count > 2) {
    CHECK(st == BPATH_ERR_TRUNCATED && out_len == 2,
          "sparse small buffer reports BPATH_ERR_TRUNCATED");
  }
  // Sparse count-only mode (out_buf == NULL, out_cap == 0).
  st = bpath_query_sparse_ws(ws, &g, src, NULL, 2, NULL, NULL, 0, &out_len,
                             &res);
  CHECK(st == BPATH_OK && out_len == res.settled_count,
        "sparse count-only mode succeeds");

  CHECK(bpath_status_str(BPATH_OK)[0] == 'o', "status_str ok");
  CHECK(bpath_executor_str(BPATH_EXEC_RADIX16)[0] == 'r', "executor_str r16");

  bpath_workspace_destroy(ws);
  free_graph(&g);
}

static void test_all_executors_and_regimes(void) {
  static const uint32_t exec_flags[5] = {0u, BPATH_FORCE_HEAP, BPATH_FORCE_DIAL,
                                         BPATH_FORCE_RADIX16,
                                         BPATH_FORCE_RADIX2};
  bpath_workspace *ws = bpath_workspace_create();

  for (int wk = 0; wk < 5; wk++) {
    node_t n = 180;
    CSRGraph g = make_graph(n, 4 * n, (WeightKind)wk);
    weight_t *d_ref = (weight_t *)xmalloc(sizeof(weight_t) * n);
    weight_t *d_out = (weight_t *)xmalloc(sizeof(weight_t) * n);
    node_t *pr_out = (node_t *)xmalloc(sizeof(node_t) * n);
    node_t *rt_out = (node_t *)xmalloc(sizeof(node_t) * n);
    bpath_entry *sp_buf = (bpath_entry *)xmalloc(sizeof(bpath_entry) * n);

    node_t src[6];
    weight_t sd[6];
    for (node_t i = 0; i < 6; i++) {
      src[i] = i * 25u + 3u;
      if (wk == R_INT)
        sd[i] = (weight_t)(i * 7u);
      else if (wk == R_EXP)
        sd[i] = (i == 0) ? (weight_t)-50.0 : (weight_t)(i * 12.5);
      else if (wk == R_TINY)
        sd[i] = (i == 5) ? WEIGHT_MAX : (weight_t)(i * 1e-7);
      else
        sd[i] = (i == 2) ? (weight_t)-10.5 : (weight_t)(i * 3.25);
    }

    for (int bmode = 0; bmode < 3; bmode++) {
      bpath_opts base = bpath_opts_default();
      if (bmode == 1) {
        base.budget = (wk == R_TINY) ? (weight_t)1.5e-6 : (weight_t)35.0;
      } else if (bmode == 2) {
        base.budget = (wk == R_TINY) ? (weight_t)1.5e-6 : (weight_t)35.0;
        base.flags |= BPATH_BOUND_EXCLUSIVE | BPATH_PRUNE_MINW;
      }
      int excl = (base.flags & BPATH_BOUND_EXCLUSIVE) != 0u;
      bf_oracle(&g, src, sd, 6, base.budget, excl, d_ref);

      for (int ef = 0; ef < 5; ef++) {
        bpath_opts o = base;
        o.flags |= exec_flags[ef];
        bpath_result res;
        bpath_status st =
            bpath_solve_ws(ws, &g, src, sd, 6, &o, d_out, pr_out, rt_out, &res);
        CHECK(st == BPATH_OK, "dense solve succeeded");
        for (node_t v = 0; v < n; v++)
          CHECK(approx_eq(d_out[v], d_ref[v]),
                "dense distance matches Bellman-Ford oracle");
        check_forest(&g, d_out, pr_out, rt_out, src, sd, 6);

        // Sparse query must emit exact in-budget set in monotone order.
        node_t sp_len = 0;
        bpath_result sres;
        st = bpath_query_sparse_ws(ws, &g, src, sd, 6, &o, sp_buf, n, &sp_len,
                                   &sres);
        CHECK(st == BPATH_OK && sp_len == sres.settled_count,
              "sparse query succeeded");
        uint8_t *seen = (uint8_t *)xcalloc(n, sizeof(uint8_t));
        for (node_t i = 0; i < sp_len; i++) {
          node_t v = sp_buf[i].v;
          CHECK(v < n && !seen[v], "sparse output contains unique vertices");
          seen[v] = 1;
          CHECK(approx_eq(sp_buf[i].d, d_ref[v]),
                "sparse distance matches oracle");
          if (i > 0)
            CHECK(sp_buf[i].d >= sp_buf[i - 1].d,
                  "sparse output must be monotonically non-decreasing");
        }
        int bounded = (base.budget < BPATH_UNBOUNDED);
        for (node_t v = 0; v < n; v++) {
          int expect_in = (d_ref[v] != WEIGHT_MAX) &&
                          (!bounded || (excl ? (d_ref[v] < base.budget)
                                             : (d_ref[v] <= base.budget)));
          CHECK((int)seen[v] == expect_in,
                "sparse settled set equals exact in-budget set");
        }
        free(seen);
      }
    }

    free(d_ref);
    free(d_out);
    free(pr_out);
    free(rt_out);
    free(sp_buf);
    free_graph(&g);
  }
  bpath_workspace_destroy(ws);
}

static void test_k_stop_and_targets(void) {
  bpath_workspace *ws = bpath_workspace_create();
  for (int wk = 0; wk < 3; wk++) {
    node_t n = 300;
    CSRGraph g = make_graph(n, 5 * n, (WeightKind)wk);
    weight_t *d_full = (weight_t *)xmalloc(sizeof(weight_t) * n);
    weight_t *d_part = (weight_t *)xmalloc(sizeof(weight_t) * n);
    bpath_entry *sp = (bpath_entry *)xmalloc(sizeof(bpath_entry) * n);

    node_t src[3] = {5, 70, 190};
    weight_t sd[3] = {0.0, (wk == R_INT) ? 4.0 : -2.5, 1.0};
    bf_oracle(&g, src, sd, 3, BPATH_UNBOUNDED, 0, d_full);

    // 1. Cardinality cap K (k_stop_exact + BaseCase raised boundary B').
    const node_t ks[3] = {1, 17, 120};
    for (int ki = 0; ki < 3; ki++) {
      bpath_opts o = bpath_opts_default();
      o.max_settled = ks[ki];
      node_t sp_len = 0;
      bpath_result res;
      bpath_status st =
          bpath_query_sparse_ws(ws, &g, src, sd, 3, &o, sp, n, &sp_len, &res);
      CHECK(st == BPATH_OK && sp_len == ks[ki] && res.early_stopped == 1,
            "k-stop settled exact K vertices");
      uint8_t *settled = (uint8_t *)xcalloc(n, sizeof(uint8_t));
      for (node_t i = 0; i < sp_len; i++) {
        settled[sp[i].v] = 1;
        CHECK(approx_eq(sp[i].d, d_full[sp[i].v]),
              "k-stop settled vertex has exact true distance");
        if (i > 0)
          CHECK(sp[i].d >= sp[i - 1].d, "k-stop emission is monotone");
      }
      CHECK(approx_eq(res.boundary, sp[sp_len - 1].d),
            "boundary equals K-th settled distance");
      // Theorem k_stop_exact: every v with D(v) < B' must be settled!
      for (node_t v = 0; v < n; v++) {
        if (d_full[v] != WEIGHT_MAX && d_full[v] < res.boundary - 1e-9)
          CHECK(settled[v], "every vertex strictly below B' was settled");
      }
      free(settled);
    }

    // 2. Target set ANY_TARGET and ALL_TARGETS (with duplicate targets).
    node_t tgts[5] = {12, 88, 150, 88, 240};
    weight_t min_t = WEIGHT_MAX;
    for (int i = 0; i < 5; i++)
      if (d_full[tgts[i]] < min_t)
        min_t = d_full[tgts[i]];

    bpath_opts oa = bpath_opts_default();
    oa.targets = tgts;
    oa.len_targets = 5;
    oa.flags = BPATH_STOP_ANY_TARGET;
    bpath_result ra;
    CHECK(bpath_solve_ws(ws, &g, src, sd, 3, &oa, d_part, NULL, NULL, &ra) ==
              BPATH_OK,
          "ANY_TARGET dense solve ok");
    if (min_t < WEIGHT_MAX) {
      CHECK(ra.early_stopped == 1 && approx_eq(ra.boundary, min_t),
            "ANY_TARGET stopped at minimum target distance");
    }

    bpath_opts ob = bpath_opts_default();
    ob.targets = tgts;
    ob.len_targets = 5;
    ob.flags = BPATH_STOP_ALL_TARGETS;
    bpath_result rb;
    CHECK(bpath_solve_ws(ws, &g, src, sd, 3, &ob, d_part, NULL, NULL, &rb) ==
              BPATH_OK,
          "ALL_TARGETS dense solve ok");
    for (int i = 0; i < 5; i++) {
      CHECK(approx_eq(d_part[tgts[i]], d_full[tgts[i]]),
            "ALL_TARGETS settled every target at exact distance");
    }

    free(d_full);
    free(d_part);
    free(sp);
    free_graph(&g);
  }
  bpath_workspace_destroy(ws);
}

static void test_workspace_reuse_and_invalidation(void) {
  bpath_workspace *ws = bpath_workspace_create();
  // Repeated sparse queries & growth across graph sizes.
  for (int iter = 0; iter < 60; iter++) {
    node_t n = (iter < 30) ? 64u : 512u;
    CSRGraph g = make_graph(n, 3 * n, (iter & 1) ? R_INT : R_UNIF);
    node_t s = rng_below(n);
    bpath_opts o = bpath_opts_default();
    o.budget = 20.0;
    bpath_entry *sp = (bpath_entry *)xmalloc(sizeof(bpath_entry) * n);
    node_t sp_len = 0;
    bpath_result res;
    CHECK(bpath_query_sparse_ws(ws, &g, &s, NULL, 1, &o, sp, n, &sp_len,
                                &res) == BPATH_OK,
          "repeated sparse query on reused workspace ok");
    free(sp);
    free_graph(&g);
  }

  // In-place weight mutation + cache invalidation test.
  CSRGraph g = make_graph(32, 96, R_INT);
  weight_t d1[32], d2[32], dref[32];
  CHECK(bpath_sssp_ws(ws, &g, 0, d1, NULL) == BPATH_OK, "initial sssp ok");
  for (node_t i = 0; i < g.m; i++)
    g.edges[i].w = (weight_t)1e8; // forces Radix fallback after invalidation
  CHECK(bpath_invalidate_graph_cache_ws(ws) == BPATH_OK, "invalidate cache ok");
  CHECK(bpath_sssp_ws(ws, &g, 0, d2, NULL) == BPATH_OK,
        "post-mutation sssp ok");
  node_t s0 = 0;
  bf_oracle(&g, &s0, NULL, 1, BPATH_UNBOUNDED, 0, dref);
  for (node_t v = 0; v < 32; v++)
    CHECK(approx_eq(d2[v], dref[v]),
          "post-invalidation distances match mutated graph");

  bpath_workspace_destroy(ws);
  free_graph(&g);
}

// ---- v0.2 Oracle, Fuzz, and Stress Suites ---------------------------------

// Independent O(n^2) quadratic Dijkstra oracle (zero priority-queue code).
static void naive_dijkstra_oracle(const CSRGraph *g, node_t start,
                                  weight_t *dist) {
  node_t n = g->n;
  uint8_t *used = (uint8_t *)xcalloc((size_t)n, sizeof(uint8_t));
  for (node_t i = 0; i < n; i++)
    dist[i] = WEIGHT_MAX;
  dist[start] = (weight_t)0.0;
  for (node_t step = 0; step < n; step++) {
    node_t best_u = NODE_MAX;
    weight_t best_d = WEIGHT_MAX;
    for (node_t u = 0; u < n; u++) {
      if (!used[u] && dist[u] < best_d) {
        best_d = dist[u];
        best_u = u;
      }
    }
    if (best_u == NODE_MAX)
      break;
    used[best_u] = 1u;
    for (node_t e = g->offset[best_u]; e < g->offset[best_u + 1u]; e++) {
      node_t v = g->edges[e].v;
      weight_t nd = best_d + g->edges[e].w;
      if (nd < dist[v])
        dist[v] = nd;
    }
  }
  free(used);
}

// Independent O(n^2) time-dependent FIFO Dijkstra oracle.
static void naive_td_oracle(const CSRGraph *g, node_t start, weight_t depart_t,
                            bpath_travel_time_fn tt_fn, void *user_ctx,
                            weight_t *dist) {
  node_t n = g->n;
  uint8_t *used = (uint8_t *)xcalloc((size_t)n, sizeof(uint8_t));
  for (node_t i = 0; i < n; i++)
    dist[i] = WEIGHT_MAX;
  dist[start] = depart_t;
  for (node_t step = 0; step < n; step++) {
    node_t best_u = NODE_MAX;
    weight_t best_d = WEIGHT_MAX;
    for (node_t u = 0; u < n; u++) {
      if (!used[u] && dist[u] < best_d) {
        best_d = dist[u];
        best_u = u;
      }
    }
    if (best_u == NODE_MAX)
      break;
    used[best_u] = 1u;
    for (node_t e = g->offset[best_u]; e < g->offset[best_u + 1u]; e++) {
      weight_t tt = tt_fn(e, best_d, user_ctx);
      if (isfinite(tt)) {
        node_t v = g->edges[e].v;
        weight_t nd = best_d + tt;
        if (nd < dist[v])
          dist[v] = nd;
      }
    }
  }
  free(used);
}

static CSRGraph make_csr_from_arcs(node_t n, const node_t *us, const node_t *vs,
                                   const weight_t *ws, node_t m) {
  CSRGraph g;
  g.n = n;
  g.m = m;
  g.offset = (node_t *)xcalloc((size_t)n + 1u, sizeof(node_t));
  g.edges = (Edge *)xmalloc(sizeof(Edge) * (size_t)(m ? m : 1u));
  double sum = 0.0;
  for (node_t i = 0; i < m; i++) {
    g.offset[us[i] + 1u]++;
    sum += (double)ws[i];
  }
  for (node_t i = 0; i < n; i++)
    g.offset[i + 1u] += g.offset[i];
  node_t *cur = (node_t *)xmalloc(sizeof(node_t) * (size_t)(n ? n : 1u));
  if (n > 0u)
    memcpy(cur, g.offset, sizeof(node_t) * (size_t)n);
  for (node_t i = 0; i < m; i++) {
    node_t pos = cur[us[i]]++;
    g.edges[pos].v = vs[i];
    g.edges[pos].w = ws[i];
  }
  g.mean_weight = m ? (weight_t)(sum / (double)m) : (weight_t)0.0;
  free(cur);
  return g;
}

static weight_t verify_path_cost(const CSRGraph *g, const node_t *path,
                                 node_t len, node_t start, node_t goal) {
  CHECK(len >= 1u, "path must be non-empty");
  CHECK(path[0] == start && path[len - 1u] == goal, "path endpoints match");
  weight_t sum = (weight_t)0.0;
  for (node_t i = 0; i + 1u < len; i++) {
    node_t u = path[i];
    node_t v = path[i + 1u];
    weight_t best_w = WEIGHT_MAX;
    for (node_t e = g->offset[u]; e < g->offset[u + 1u]; e++) {
      if (g->edges[e].v == v && g->edges[e].w < best_w)
        best_w = g->edges[e].w;
    }
    CHECK(best_w != WEIGHT_MAX, "path edge exists in CSR");
    sum += best_w;
  }
  return sum;
}

static void test_all_simd_kernels_and_parallel_arcs(void) {
  static const uint32_t kernel_flags[7] = {0u,
                                           BPATH_KERNEL_SCALAR,
                                           BPATH_KERNEL_SWAR,
                                           BPATH_KERNEL_SWAR_PIPE,
                                           BPATH_KERNEL_SIMD128,
                                           BPATH_KERNEL_AVX2,
                                           BPATH_KERNEL_AVX512};
  static const uint32_t exec_flags[5] = {0u, BPATH_FORCE_HEAP, BPATH_FORCE_DIAL,
                                         BPATH_FORCE_RADIX16,
                                         BPATH_FORCE_RADIX2};

  uint8_t det = bpath_detected_kernel();
  CHECK(bpath_kernel_is_supported(det), "detected kernel is supported");
  CHECK(bpath_kernel_str(det)[0] != 'u', "detected kernel has valid name");

  bpath_workspace *ws = bpath_workspace_create();

  // Parallel arcs + zero-weight cycles across 4-wide/2-wide MLP lanes.
  for (int is_int = 0; is_int < 2; is_int++) {
    weight_t off = is_int ? (weight_t)0.0 : (weight_t)0.25;
    node_t us[12] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2};
    node_t vs[12] = {1, 1, 2, 1, 2, 2, 1, 3, 3, 3, 3, 3};
    weight_t ws_arr[12];
    static const double base_w[12] = {20, 5, 19, 3, 9, 4, 2, 15, 8, 6, 2, 1};
    for (int i = 0; i < 12; i++)
      ws_arr[i] = (weight_t)base_w[i] + off;
    CSRGraph g = make_csr_from_arcs(4, us, vs, ws_arr, 12);

    weight_t ref_d[4];
    naive_dijkstra_oracle(&g, 0, ref_d);
    node_t s0 = 0;
    for (int kf = 0; kf < 7; kf++) {
      for (int ef = 0; ef < 5; ef++) {
        weight_t d[4];
        node_t pr[4];
        node_t rt[4];
        bpath_opts o = bpath_opts_default();
        o.flags = kernel_flags[kf] | exec_flags[ef];
        CHECK(bpath_solve_ws(ws, &g, &s0, NULL, 1, &o, d, pr, rt, NULL) ==
                  BPATH_OK,
              "parallel-arc kernel x executor solve ok");
        for (int v = 0; v < 4; v++)
          CHECK(approx_eq(d[v], ref_d[v]), "parallel-arc distance exact");
      }
    }
    free_graph(&g);
  }

  // Medium random int & float graphs across all 7 kernels x 5 executors.
  for (int wk = 0; wk < 2; wk++) {
    node_t n = 260;
    CSRGraph g = make_graph(n, 4 * n, wk == 0 ? R_INT : R_UNIF);
    weight_t *ref_d = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)n);
    weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)n);
    node_t *pr = (node_t *)xmalloc(sizeof(node_t) * (size_t)n);
    node_t *rt = (node_t *)xmalloc(sizeof(node_t) * (size_t)n);

    node_t seeds[3] = {0, 77, 200};
    bf_oracle(&g, seeds, NULL, 3, BPATH_UNBOUNDED, 0, ref_d);

    for (int kf = 0; kf < 7; kf++) {
      for (int ef = 0; ef < 5; ef++) {
        bpath_opts o = bpath_opts_default();
        o.flags = kernel_flags[kf] | exec_flags[ef];
        CHECK(bpath_solve_ws(ws, &g, seeds, NULL, 3, &o, d, pr, rt, NULL) ==
                  BPATH_OK,
              "kernel x executor multi-source solve ok");
        for (node_t v = 0; v < n; v++)
          CHECK(approx_eq(d[v], ref_d[v]),
                "kernel x executor distance matches oracle");
      }
    }

    // Verify shortest_path Dial2 u32 fast path preserves ws->sp isolation!
    if (wk == 0) {
      bpath_entry *sp = (bpath_entry *)xmalloc(sizeof(bpath_entry) * (size_t)n);
      node_t sp_len = 0;
      bpath_opts bo = bpath_opts_default();
      bo.budget = (weight_t)25.0;
      node_t s0 = 0;
      CHECK(bpath_query_sparse_ws(ws, &g, &s0, NULL, 1, &bo, sp, n, &sp_len,
                                  NULL) == BPATH_OK,
            "sparse query before p2p ok");
      weight_t sd_before = WEIGHT_MAX;
      node_t spr_before = NODE_MAX;
      node_t srt_before = NODE_MAX;
      int had_0 =
          bpath_sparse_node_ws(ws, 0, &sd_before, &spr_before, &srt_before);
      CHECK(had_0 && sd_before == (weight_t)0.0 && srt_before == 0u,
            "sparse_node reports seed 0 before p2p");

      node_t *pbuf = (node_t *)xmalloc(sizeof(node_t) * (size_t)n);
      bpath_path_result pres;
      CHECK(bpath_shortest_path_ws(ws, &g, 0, 150, pbuf, n, &pres) == BPATH_OK,
            "p2p Dial2 u32 ok");
      weight_t sd_after = WEIGHT_MAX;
      int had_0_after = bpath_sparse_node_ws(ws, 0, &sd_after, NULL, NULL);
      CHECK(had_0_after && sd_after == (weight_t)0.0,
            "p2p Dial2 u32 preserves sparse_node buffer");
      free(pbuf);
      free(sp);
    }

    free(ref_d);
    free(d);
    free(pr);
    free(rt);
    free_graph(&g);
  }
  bpath_workspace_destroy(ws);
}

typedef struct {
  node_t w;
  node_t h;
} GridCtx;

static weight_t grid_manhattan_h(node_t u, void *user_ctx) {
  const GridCtx *gc = (const GridCtx *)user_ctx;
  node_t ux = u % gc->w;
  node_t uy = u / gc->w;
  return (weight_t)((gc->w - 1u - ux) + (gc->h - 1u - uy));
}

static void test_oracle_fuzz_bidir_and_alt_k_gt_32(void) {
  bpath_workspace *ws = bpath_workspace_create();

  // Sparse disconnected directed graph with zero weights + dead ends.
  const node_t n = 180u;
  const node_t m = 520u;
  node_t *us = (node_t *)xmalloc(sizeof(node_t) * (size_t)m);
  node_t *vs = (node_t *)xmalloc(sizeof(node_t) * (size_t)m);
  weight_t *ws_arr = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)m);
  for (node_t i = 0; i < m; i++) {
    us[i] = rng_below(n);
    vs[i] = rng_below(n);
    uint64_t r = rng_next() % 20u;
    ws_arr[i] = (r == 0u) ? (weight_t)0.0 : (weight_t)((double)r * 0.375);
  }
  CSRGraph g = make_csr_from_arcs(n, us, vs, ws_arr, m);
  free(us);
  free(vs);
  free(ws_arr);

  bpath_bi_graph bi;
  CHECK(bpath_bi_graph_from_csr(&g, 0, &bi) == BPATH_OK, "bi_graph build ok");

  weight_t *oracle = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)n);
  node_t *pbuf = (node_t *)xmalloc(sizeof(node_t) * (size_t)n);

  // Exercises k=0, 1, 4, 16, 17 (AVX2+SSE2+scalar tail), and 35 (>32 heap!).
  static const node_t ks[6] = {0u, 1u, 4u, 16u, 17u, 35u};
  for (int ki = 0; ki < 6; ki++) {
    bpath_landmarks lm;
    CHECK(bpath_landmarks_build_ws(ws, &bi, ks[ki], &lm) == BPATH_OK,
          "landmarks build ok");
    CHECK(lm.k == ks[ki], "landmark count matches");

    for (int trial = 0; trial < 35; trial++) {
      node_t s = rng_below(n);
      node_t t = rng_below(n);
      naive_dijkstra_oracle(&g, s, oracle);
      weight_t ref = oracle[t];

      bpath_path_result r_sp, r_ast, r_bi, r_alt, r_bialt;
      CHECK(bpath_shortest_path_ws(ws, &g, s, t, pbuf, n, &r_sp) == BPATH_OK,
            "shortest_path ok");
      if (ref == WEIGHT_MAX) {
        CHECK(!r_sp.found, "sp unreachable matches oracle");
      } else {
        CHECK(r_sp.found && approx_eq(r_sp.dist, ref), "sp matches oracle");
        CHECK(approx_eq(verify_path_cost(&g, pbuf, r_sp.path_len, s, t),
                        r_sp.dist),
              "sp path cost matches");
      }

      CHECK(bpath_shortest_path_astar_ws(ws, &g, s, t, NULL, NULL, pbuf, n,
                                         &r_ast) == BPATH_OK,
            "astar zero-h ok");
      if (ref == WEIGHT_MAX) {
        CHECK(!r_ast.found, "astar unreachable matches oracle");
      } else {
        CHECK(r_ast.found && approx_eq(r_ast.dist, ref),
              "astar matches oracle");
        CHECK(approx_eq(verify_path_cost(&g, pbuf, r_ast.path_len, s, t),
                        r_ast.dist),
              "astar path cost matches");
      }

      CHECK(bpath_shortest_path_bidirectional_ws(ws, &bi, s, t, pbuf, n,
                                                 &r_bi) == BPATH_OK,
            "bidir ok");
      if (ref == WEIGHT_MAX) {
        CHECK(!r_bi.found, "bidir unreachable matches oracle");
      } else {
        CHECK(r_bi.found && approx_eq(r_bi.dist, ref), "bidir matches oracle");
        CHECK(approx_eq(verify_path_cost(&g, pbuf, r_bi.path_len, s, t),
                        r_bi.dist),
              "bidir path cost matches");
      }

      CHECK(bpath_shortest_path_alt_ws(ws, &g, &lm, s, t, pbuf, n, &r_alt) ==
                BPATH_OK,
            "alt ok");
      if (ref == WEIGHT_MAX) {
        CHECK(!r_alt.found, "alt unreachable matches oracle");
      } else {
        CHECK(r_alt.found && approx_eq(r_alt.dist, ref), "alt matches oracle");
        CHECK(approx_eq(verify_path_cost(&g, pbuf, r_alt.path_len, s, t),
                        r_alt.dist),
              "alt path cost matches");
      }

      CHECK(bpath_shortest_path_bidirectional_alt_ws(ws, &bi, &lm, s, t, pbuf,
                                                     n, &r_bialt) == BPATH_OK,
            "bi-alt ok");
      if (ref == WEIGHT_MAX) {
        CHECK(!r_bialt.found, "bi-alt unreachable matches oracle");
      } else {
        CHECK(r_bialt.found && approx_eq(r_bialt.dist, ref),
              "bi-alt matches oracle");
        CHECK(approx_eq(verify_path_cost(&g, pbuf, r_bialt.path_len, s, t),
                        r_bialt.dist),
              "bi-alt path cost matches");
      }
    }
    bpath_landmarks_free(&lm);
  }

  // Also test bidirectional Dial2 u32 + A* Manhattan heuristic on integer grid.
  {
    const node_t gw = 35u, gh = 35u, gn = gw * gh;
    node_t max_m = gn * 4u;
    node_t *gu = (node_t *)xmalloc(sizeof(node_t) * (size_t)max_m);
    node_t *gv = (node_t *)xmalloc(sizeof(node_t) * (size_t)max_m);
    weight_t *gww = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)max_m);
    node_t gm = 0u;
    for (node_t y = 0; y < gh; y++) {
      for (node_t x = 0; x < gw; x++) {
        node_t u = y * gw + x;
        if (x + 1u < gw) {
          weight_t w = (weight_t)(1u + rng_below(10u));
          gu[gm] = u;
          gv[gm] = u + 1u;
          gww[gm++] = w;
          gu[gm] = u + 1u;
          gv[gm] = u;
          gww[gm++] = w;
        }
        if (y + 1u < gh) {
          weight_t w = (weight_t)(1u + rng_below(10u));
          gu[gm] = u;
          gv[gm] = u + gw;
          gww[gm++] = w;
          gu[gm] = u + gw;
          gv[gm] = u;
          gww[gm++] = w;
        }
      }
    }
    CSRGraph gg = make_csr_from_arcs(gn, gu, gv, gww, gm);
    free(gu);
    free(gv);
    free(gww);

    bpath_bi_graph gbi;
    CHECK(bpath_bi_graph_from_csr(&gg, 1, &gbi) == BPATH_OK,
          "grid bi_graph copy ok");
    bpath_landmarks glm;
    CHECK(bpath_landmarks_build_ws(ws, &gbi, 16u, &glm) == BPATH_OK,
          "grid landmarks ok");

    node_t *gp = (node_t *)xmalloc(sizeof(node_t) * (size_t)gn);
    bpath_path_result r_ref, r_a, r_b, r_ba;
    CHECK(bpath_shortest_path_ws(ws, &gg, 0, gn - 1u, gp, gn, &r_ref) ==
              BPATH_OK,
          "grid sp ok");
    GridCtx gctx = {gw, gh};
    CHECK(bpath_shortest_path_astar_ws(ws, &gg, 0, gn - 1u, grid_manhattan_h,
                                       &gctx, gp, gn, &r_a) == BPATH_OK,
          "grid astar ok");
    CHECK(bpath_shortest_path_bidirectional_ws(ws, &gbi, 0, gn - 1u, gp, gn,
                                               &r_b) == BPATH_OK,
          "grid bidir Dial2 u32 ok");
    CHECK(bpath_shortest_path_bidirectional_alt_ws(ws, &gbi, &glm, 0, gn - 1u,
                                                   gp, gn, &r_ba) == BPATH_OK,
          "grid bi-alt ok");
    CHECK(r_ref.found && r_a.found && r_b.found && r_ba.found,
          "all grid solvers found diagonal path");
    CHECK(approx_eq(r_ref.dist, r_a.dist) && approx_eq(r_ref.dist, r_b.dist) &&
              approx_eq(r_ref.dist, r_ba.dist),
          "all grid solvers agree on optimal distance");
    // Truncated buffer contract check.
    bpath_path_result r_trunc;
    CHECK(bpath_shortest_path_bidirectional_alt_ws(ws, &gbi, &glm, 0, gn - 1u,
                                                   gp, 2u, &r_trunc) ==
              BPATH_ERR_TRUNCATED,
          "small path buffer returns BPATH_ERR_TRUNCATED");
    CHECK(r_trunc.found && r_trunc.path_len == r_ba.path_len,
          "truncated result still reports true path_len");

    free(gp);
    bpath_landmarks_free(&glm);
    bpath_bi_graph_free(&gbi);
    free_graph(&gg);
  }

  free(oracle);
  free(pbuf);
  bpath_bi_graph_free(&bi);
  free_graph(&g);
  bpath_workspace_destroy(ws);
}

static void test_oracle_fuzz_turns_vs_line_graph(void) {
  bpath_workspace *ws = bpath_workspace_create();

  // 1. Canonical P-turn loop + penalty + U-turn test.
  {
    node_t us[8] = {0, 1, 1, 2, 3, 4, 1, 0};
    node_t vs[8] = {1, 5, 2, 3, 4, 1, 0, 5};
    weight_t ws_arr[8] = {2, 2, 1, 1, 1, 1, 1, 20};
    CSRGraph g = make_csr_from_arcs(6, us, vs, ws_arr, 8);
    node_t pbuf[16];
    bpath_path_result res;

    bpath_turn_table tt_free;
    CHECK(bpath_turn_table_create(NULL, 0, (weight_t)0.0, &tt_free) == BPATH_OK,
          "empty turn table ok");
    CHECK(bpath_shortest_path_with_turns_ws(ws, &g, &tt_free, 0, 5, pbuf, 16,
                                            &res) == BPATH_OK,
          "free turns ok");
    CHECK(res.found && approx_eq(res.dist, (weight_t)4.0) && res.path_len == 3u,
          "free turn route 0->1->5 cost 4");
    bpath_turn_table_free(&tt_free);

    bpath_turn_rule r_forb = bpath_turn_forbidden(0, 1, 5);
    bpath_turn_table tt_loop;
    CHECK(bpath_turn_table_create(&r_forb, 1, WEIGHT_MAX, &tt_loop) == BPATH_OK,
          "p-loop turn table ok");
    CHECK(bpath_shortest_path_with_turns_ws(ws, &g, &tt_loop, 0, 5, pbuf, 16,
                                            &res) == BPATH_OK,
          "p-loop turns ok");
    CHECK(res.found && approx_eq(res.dist, (weight_t)8.0) &&
              res.path_len == 7u && pbuf[0] == 0 && pbuf[1] == 1 &&
              pbuf[2] == 2 && pbuf[3] == 3 && pbuf[4] == 4 && pbuf[5] == 1 &&
              pbuf[6] == 5,
          "p-loop revisits vertex 1 legally with cost 8");
    bpath_turn_table_free(&tt_loop);

    bpath_turn_rule r_pen = bpath_turn_penalty(0, 1, 5, (weight_t)2.5);
    bpath_turn_table tt_pen;
    CHECK(bpath_turn_table_create(&r_pen, 1, WEIGHT_MAX, &tt_pen) == BPATH_OK,
          "penalty turn table ok");
    CHECK(bpath_shortest_path_with_turns_ws(ws, &g, &tt_pen, 0, 5, pbuf, 16,
                                            &res) == BPATH_OK,
          "penalty turns ok");
    CHECK(res.found && approx_eq(res.dist, (weight_t)6.5) && res.path_len == 3u,
          "penalized direct route cost 6.5");
    bpath_turn_table_free(&tt_pen);
    free_graph(&g);
  }

  // 2. Fuzz 80 random queries against an explicit line graph L(G).
  const node_t n = 45u;
  const node_t m = 170u;
  node_t *us = (node_t *)xmalloc(sizeof(node_t) * (size_t)m);
  node_t *vs = (node_t *)xmalloc(sizeof(node_t) * (size_t)m);
  weight_t *ws_arr = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)m);
  for (node_t i = 0; i < m; i++) {
    us[i] = rng_below(n);
    vs[i] = rng_below(n);
    ws_arr[i] = (weight_t)((double)(rng_next() % 16u) * 0.5);
  }
  CSRGraph g = make_csr_from_arcs(n, us, vs, ws_arr, m);
  free(us);
  free(vs);
  free(ws_arr);

  bpath_turn_rule rules[90];
  for (int i = 0; i < 90; i++) {
    rules[i].u = rng_below(n);
    rules[i].v = rng_below(n);
    rules[i].w = rng_below(n);
    uint64_t kind = rng_next() % 3u;
    if (kind == 0u)
      rules[i].penalty = WEIGHT_MAX;
    else if (kind == 1u)
      rules[i].penalty = (weight_t)((double)(rng_next() % 12u) * 0.25);
    else
      rules[i].penalty = (weight_t)0.0;
  }
  bpath_turn_table turns;
  CHECK(bpath_turn_table_create(rules, 90u, WEIGHT_MAX, &turns) == BPATH_OK,
        "fuzz turn table ok");

  node_t *arc_tail = (node_t *)xmalloc(sizeof(node_t) * (size_t)m);
  for (node_t u = 0; u < n; u++)
    for (node_t ei = g.offset[u]; ei < g.offset[u + 1u]; ei++)
      arc_tail[ei] = u;

  node_t max_lg = m * 20u + 2u * m + 16u;
  node_t *lu = (node_t *)xmalloc(sizeof(node_t) * (size_t)max_lg);
  node_t *lv = (node_t *)xmalloc(sizeof(node_t) * (size_t)max_lg);
  weight_t *lw = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)max_lg);
  weight_t *lg_d = (weight_t *)xmalloc(sizeof(weight_t) * ((size_t)m + 2u));
  node_t *pbuf = (node_t *)xmalloc(sizeof(node_t) * ((size_t)m + 2u));

  for (int trial = 0; trial < 80; trial++) {
    node_t s = rng_below(n);
    node_t t = rng_below(n);
    bpath_path_result got;
    CHECK(bpath_shortest_path_with_turns_ws(ws, &g, &turns, s, t, pbuf, m + 2u,
                                            &got) == BPATH_OK,
          "fuzz turns ok");
    if (s == t) {
      CHECK(got.found && got.dist == (weight_t)0.0 && got.path_len == 1u &&
                pbuf[0] == s,
            "s==t turn route");
      continue;
    }

    node_t s_node = m;
    node_t t_node = m + 1u;
    node_t lm_cnt = 0u;
    for (node_t ei = g.offset[s]; ei < g.offset[s + 1u]; ei++) {
      lu[lm_cnt] = s_node;
      lv[lm_cnt] = ei;
      lw[lm_cnt++] = g.edges[ei].w;
    }
    for (node_t e_in = 0; e_in < m; e_in++) {
      node_t u = arc_tail[e_in];
      node_t v = g.edges[e_in].v;
      if (v == t) {
        lu[lm_cnt] = e_in;
        lv[lm_cnt] = t_node;
        lw[lm_cnt++] = (weight_t)0.0;
      }
      for (node_t e_out = g.offset[v]; e_out < g.offset[v + 1u]; e_out++) {
        weight_t pen = bpath_turn_table_penalty(&turns, u, v, g.edges[e_out].v);
        if (isfinite(pen)) {
          lu[lm_cnt] = e_in;
          lv[lm_cnt] = e_out;
          lw[lm_cnt++] = pen + g.edges[e_out].w;
        }
      }
    }
    CSRGraph lg = make_csr_from_arcs(m + 2u, lu, lv, lw, lm_cnt);
    naive_dijkstra_oracle(&lg, s_node, lg_d);
    weight_t oracle = lg_d[t_node];
    free_graph(&lg);

    if (oracle == WEIGHT_MAX) {
      CHECK(!got.found, "turns unreachable matches line-graph oracle");
    } else {
      CHECK(got.found && approx_eq(got.dist, oracle),
            "turns cost matches line-graph oracle");
      CHECK(got.path_len >= 2u && pbuf[0] == s && pbuf[got.path_len - 1u] == t,
            "turns path endpoints match");
      weight_t total = (weight_t)0.0;
      for (node_t idx = 0; idx + 1u < got.path_len; idx++) {
        node_t pu = pbuf[idx];
        node_t pv = pbuf[idx + 1u];
        weight_t ew = WEIGHT_MAX;
        for (node_t e = g.offset[pu]; e < g.offset[pu + 1u]; e++)
          if (g.edges[e].v == pv && g.edges[e].w < ew)
            ew = g.edges[e].w;
        CHECK(ew != WEIGHT_MAX, "turns edge exists");
        total += ew;
        if (idx > 0u) {
          weight_t pen =
              bpath_turn_table_penalty(&turns, pbuf[idx - 1u], pu, pv);
          CHECK(isfinite(pen), "turns path took no forbidden turn");
          total += pen;
        }
      }
      CHECK(approx_eq(total, got.dist), "turns path cost matches distance");
    }
  }

  free(arc_tail);
  free(lu);
  free(lv);
  free(lw);
  free(lg_d);
  free(pbuf);
  bpath_turn_table_free(&turns);
  free_graph(&g);
  bpath_workspace_destroy(ws);
}

typedef struct {
  const bpath_profile *profiles;
  const CSRGraph *g;
} TdCtx;

static weight_t td_eval_cb(node_t arc_idx, weight_t depart_t, void *user_ctx) {
  const TdCtx *ctx = (const TdCtx *)user_ctx;
  return (weight_t)bpath_profile_eval(&ctx->profiles[arc_idx],
                                      (double)depart_t);
}

static weight_t td_highway_cb(node_t arc_idx, weight_t depart_t,
                              void *user_ctx) {
  const TdCtx *ctx = (const TdCtx *)user_ctx;
  Edge e = ctx->g->edges[arc_idx];
  if (e.v == 1u)
    return (weight_t)bpath_profile_eval(&ctx->profiles[0], (double)depart_t);
  return e.w;
}

static void test_fifo_time_dependent_and_interleaving_stress(void) {
  // 1. FIFO validation: reject interior and periodic wrap-around violations.
  bpath_profile bad;
  bpath_profile_point bad_int[2] = {{0.0, 20.0}, {10.0, 8.0}};
  CHECK(bpath_profile_create(bad_int, 2, 0.0, &bad) == BPATH_ERR_INVALID_WEIGHT,
        "interior FIFO violation rejected");
  bpath_profile_point bad_wrap[2] = {{0.0, 10.0}, {23.5, 12.0}};
  CHECK(bpath_profile_create(bad_wrap, 2, 24.0, &bad) ==
            BPATH_ERR_INVALID_WEIGHT,
        "wrap-around FIFO violation rejected");

  // 2. Rush-hour switch test.
  bpath_profile_point hw_pts[3] = {{0.0, 10.0}, {8.0, 26.0}, {20.0, 14.0}};
  bpath_profile hw;
  CHECK(bpath_profile_create(hw_pts, 3, 24.0, &hw) == BPATH_OK,
        "valid periodic profile ok");
  node_t us[4] = {0, 1, 0, 2};
  node_t vs[4] = {1, 3, 2, 3};
  weight_t ws_arr[4] = {10, 5, 12, 10};
  CSRGraph g4 = make_csr_from_arcs(4, us, vs, ws_arr, 4);
  bpath_workspace *ws = bpath_workspace_create();
  TdCtx hw_ctx = {&hw, &g4};
  node_t p4[8];
  bpath_path_result r_off, r_peak;
  CHECK(bpath_shortest_path_time_dependent_ws(ws, &g4, 0, 3, (weight_t)0.0,
                                              td_highway_cb, &hw_ctx, p4, 8,
                                              &r_off) == BPATH_OK,
        "off-peak td ok");
  CHECK(r_off.found && approx_eq(r_off.dist, (weight_t)15.0) &&
            r_off.path_len == 3u && p4[1] == 1u,
        "off-peak chooses highway 0->1->3");
  CHECK(bpath_shortest_path_time_dependent_ws(ws, &g4, 0, 3, (weight_t)8.0,
                                              td_highway_cb, &hw_ctx, p4, 8,
                                              &r_peak) == BPATH_OK,
        "peak td ok");
  CHECK(r_peak.found && approx_eq(r_peak.dist, (weight_t)30.0) &&
            r_peak.path_len == 3u && p4[1] == 2u,
        "peak avoids highway 0->2->3");
  bpath_profile_free(&hw);
  free_graph(&g4);

  // 3. Interleaving stress test on ONE shared workspace (200 steps).
  const node_t n = 70u;
  const node_t m = 260u;
  CSRGraph g = make_graph(n, m, R_INT);
  bpath_bi_graph bi;
  CHECK(bpath_bi_graph_from_csr(&g, 0, &bi) == BPATH_OK, "stress bi_graph ok");
  bpath_landmarks lm;
  CHECK(bpath_landmarks_build_ws(ws, &bi, 8u, &lm) == BPATH_OK,
        "stress landmarks ok");

  bpath_profile *profs =
      (bpath_profile *)xmalloc(sizeof(bpath_profile) * (size_t)m);
  for (node_t ei = 0; ei < m; ei++) {
    double base = (double)g.edges[ei].w;
    double amp = (double)(rng_next() % 8u) * 0.5;
    bpath_profile_point pts[3] = {
        {0.0, base}, {10.0, base + amp}, {20.0, base}};
    CHECK(bpath_profile_create(pts, 3, 30.0, &profs[ei]) == BPATH_OK,
          "stress profile ok");
  }
  TdCtx td_ctx = {profs, &g};

  bpath_turn_rule trs[2] = {bpath_turn_forbidden(0, 1, 2),
                            bpath_turn_penalty(1, 2, 3, (weight_t)2.0)};
  bpath_turn_table turns;
  CHECK(bpath_turn_table_create(trs, 2, (weight_t)4.0, &turns) == BPATH_OK,
        "stress turns ok");

  weight_t *dense_d = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)n);
  weight_t *ora_d = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)n);
  bpath_entry *sp_buf = (bpath_entry *)xmalloc(sizeof(bpath_entry) * (size_t)n);
  node_t *pbuf = (node_t *)xmalloc(sizeof(node_t) * ((size_t)m + 2u));

  for (int step = 0; step < 200; step++) {
    node_t s = rng_below(n);
    node_t t = rng_below(n);
    switch (step % 5) {
    case 0: {
      weight_t t0 = (weight_t)((double)(rng_next() % 50u) * 0.5);
      CHECK(bpath_solve_time_dependent_ws(ws, &g, &s, 1, t0, td_eval_cb,
                                          &td_ctx, dense_d, NULL,
                                          NULL) == BPATH_OK,
            "interleave td dense ok");
      naive_td_oracle(&g, s, t0, td_eval_cb, &td_ctx, ora_d);
      for (node_t v = 0; v < n; v++)
        CHECK(approx_eq(dense_d[v], ora_d[v]), "td dense matches oracle");
      bpath_path_result rtd;
      CHECK(bpath_shortest_path_time_dependent_ws(ws, &g, s, t, t0, td_eval_cb,
                                                  &td_ctx, pbuf, n,
                                                  &rtd) == BPATH_OK,
            "interleave td p2p ok");
      if (ora_d[t] == WEIGHT_MAX)
        CHECK(!rtd.found, "td p2p unreachable");
      else
        CHECK(rtd.found && approx_eq(rtd.dist, ora_d[t]), "td p2p matches");
      break;
    }
    case 1: {
      bpath_path_result rt;
      CHECK(bpath_shortest_path_with_turns_ws(ws, &g, &turns, s, t, pbuf,
                                              m + 2u, &rt) == BPATH_OK,
            "interleave turns ok");
      break;
    }
    case 2: {
      bpath_opts o = bpath_opts_default();
      o.budget = (weight_t)45.0;
      node_t sp_len = 0;
      CHECK(bpath_query_sparse_ws(ws, &g, &s, NULL, 1, &o, sp_buf, n, &sp_len,
                                  NULL) == BPATH_OK,
            "interleave sparse ok");
      for (node_t i = 0; i < sp_len; i++) {
        weight_t sd = WEIGHT_MAX;
        node_t srt = NODE_MAX;
        CHECK(bpath_sparse_node_ws(ws, sp_buf[i].v, &sd, NULL, &srt) &&
                  approx_eq(sd, sp_buf[i].d) && srt == s,
              "interleave sparse_node consistent");
      }
      break;
    }
    case 3: {
      bpath_path_result r1, r2, r3;
      CHECK(bpath_shortest_path_ws(ws, &g, s, t, pbuf, n, &r1) == BPATH_OK,
            "interleave sp ok");
      CHECK(bpath_shortest_path_bidirectional_ws(ws, &bi, s, t, pbuf, n, &r2) ==
                BPATH_OK,
            "interleave bidir ok");
      CHECK(bpath_shortest_path_bidirectional_alt_ws(ws, &bi, &lm, s, t, pbuf,
                                                     n, &r3) == BPATH_OK,
            "interleave bi-alt ok");
      CHECK(r1.found == r2.found && r1.found == r3.found,
            "interleave p2p reachability agrees");
      if (r1.found)
        CHECK(approx_eq(r1.dist, r2.dist) && approx_eq(r1.dist, r3.dist),
              "interleave p2p distances agree");
      break;
    }
    default: {
      CHECK(bpath_sssp_ws(ws, &g, s, dense_d, NULL) == BPATH_OK,
            "interleave sssp ok");
      naive_dijkstra_oracle(&g, s, ora_d);
      for (node_t v = 0; v < n; v++)
        CHECK(approx_eq(dense_d[v], ora_d[v]),
              "interleave sssp matches oracle");
      break;
    }
    }
  }

  for (node_t ei = 0; ei < m; ei++)
    bpath_profile_free(&profs[ei]);
  free(profs);
  free(dense_d);
  free(ora_d);
  free(sp_buf);
  free(pbuf);
  bpath_turn_table_free(&turns);
  bpath_landmarks_free(&lm);
  bpath_bi_graph_free(&bi);
  free_graph(&g);
  bpath_workspace_destroy(ws);
}

static void test_compact_8byte_f32_mode(void) {
  bpath_workspace *ws = bpath_workspace_create();
  bpath_compact_workspace *cws = bpath_compact_workspace_create();

  // Non-multiple-of-8 vertex count (1203) exercises SIMD u32->f32 tails.
  for (int mode = 0; mode < 2; mode++) {
    const uint32_t n = 1203u;
    const uint32_t m = 5000u;
    CSRGraph g64 = make_graph((node_t)n, (node_t)m, mode == 0 ? R_INT : R_UNIF);

    bpath_compact_graph cg;
    CHECK(bpath_compact_graph_from_csr(&g64, &cg) == BPATH_OK,
          "compact_graph_from_csr ok");
    CHECK(cg.n == n && cg.m == m, "compact graph dims match");
    CHECK(bpath_compact_graph_memory_bytes(&cg) ==
              ((size_t)n + 1u) * 4u + (size_t)m * 8u,
          "compact graph memory is exact 8 B/arc + 4 B/offset");

    weight_t *d64 = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)n);
    float *dc = (float *)xmalloc(sizeof(float) * (size_t)n);
    uint32_t *prc = (uint32_t *)xmalloc(sizeof(uint32_t) * (size_t)n);
    bpath_result cres;

    CHECK(bpath_sssp_ws(ws, &g64, 0, d64, NULL) == BPATH_OK, "ref sssp ok");
    CHECK(bpath_sssp_compact(cws, &cg, 0u, dc, prc, &cres) == BPATH_OK,
          "sssp_compact ok");
    CHECK(cres.executor_used ==
              (mode == 0 ? BPATH_EXEC_DIAL2 : BPATH_EXEC_RADIX16),
          "compact executor matches weight mode");

    for (uint32_t v = 0; v < n; v++) {
      if (d64[v] == WEIGHT_MAX) {
        CHECK(isinf(dc[v]), "compact unreachable matches");
      } else if (mode == 0) {
        CHECK(dc[v] == (float)d64[v], "compact int sssp exact");
      } else {
        double scale = fabs((double)d64[v]) + 1.0;
        CHECK(fabs((double)dc[v] - (double)d64[v]) <= 1e-3 * scale,
              "compact float sssp matches f64");
      }
    }

    // P2P compact + sparse_node check.
    uint32_t *cpbuf = (uint32_t *)xmalloc(sizeof(uint32_t) * (size_t)n);
    node_t *p64buf = (node_t *)xmalloc(sizeof(node_t) * (size_t)n);
    static const uint32_t goals[4] = {0u, 17u, 450u, 1202u};
    for (int gi = 0; gi < 4; gi++) {
      bpath_path_result r64;
      bpath_compact_path_result rc;
      CHECK(bpath_shortest_path_ws(ws, &g64, 0, (node_t)goals[gi], p64buf,
                                   (node_t)n, &r64) == BPATH_OK,
            "ref p2p ok");
      CHECK(bpath_shortest_path_compact(cws, &cg, 0u, goals[gi], cpbuf, n,
                                        &rc) == BPATH_OK,
            "compact p2p ok");
      CHECK(r64.found == rc.found, "compact p2p reachability matches");
      if (rc.found) {
        CHECK(cpbuf[0] == 0u && cpbuf[rc.path_len - 1u] == goals[gi],
              "compact p2p endpoints match");
        double scale = fabs((double)r64.dist) + 1.0;
        CHECK(fabs((double)rc.dist - (double)r64.dist) <= 1e-3 * scale,
              "compact p2p dist matches");
      }
    }

    // Driving distance & Voronoi compact + error contracts.
    bpath_compact_entry *cout =
        (bpath_compact_entry *)xmalloc(sizeof(bpath_compact_entry) * (size_t)n);
    bpath_entry *out64 =
        (bpath_entry *)xmalloc(sizeof(bpath_entry) * (size_t)n);
    uint32_t clen = 0u;
    uint32_t s3[3] = {3u, 27u, 64u};
    node_t s3n[3] = {3u, 27u, 64u};
    CHECK(bpath_driving_distance_compact(cws, &cg, s3, 1u, (float)NAN, cout, n,
                                         &clen, NULL) == BPATH_ERR_BAD_BUDGET,
          "compact NaN budget rejected");
    CHECK(bpath_driving_distance_compact(cws, &cg, s3, 1u, -1.0f, cout, n,
                                         &clen, &cres) == BPATH_OK &&
              clen == 0u && cres.settled_count == 0u,
          "compact negative budget returns empty");
    CHECK(!bpath_compact_sparse_node(cws, 3u, NULL, NULL, NULL),
          "compact sparse_node cleared after negative budget");

    float bgt = (mode == 0) ? 120.0f : 35.0f;
    bpath_opts bo = bpath_opts_default();
    bo.budget = (weight_t)bgt;
    node_t len64 = 0u;
    CHECK(bpath_query_sparse_ws(ws, &g64, s3n, NULL, 3, &bo, out64, (node_t)n,
                                &len64, NULL) == BPATH_OK,
          "ref voronoi ok");
    CHECK(bpath_voronoi_compact(cws, &cg, s3, 3u, bgt, cout, n, &clen, &cres) ==
              BPATH_OK,
          "voronoi_compact ok");
    CHECK(clen == (uint32_t)cres.settled_count, "voronoi_compact len matches");
    if (mode == 0)
      CHECK(clen == (uint32_t)len64, "int voronoi_compact exact count");
    float prev_d = 0.0f;
    for (uint32_t i = 0; i < clen; i++) {
      CHECK(cout[i].d >= prev_d && cout[i].d <= bgt,
            "voronoi_compact monotone & in budget");
      prev_d = cout[i].d;
      float sd = 0.0f;
      uint32_t spr = 0u, srt = 0u;
      CHECK(bpath_compact_sparse_node(cws, cout[i].v, &sd, &spr, &srt) &&
                sd == cout[i].d && spr == cout[i].pr && srt == cout[i].root,
            "compact sparse_node matches emitted entry");
    }

    free(d64);
    free(dc);
    free(prc);
    free(cpbuf);
    free(p64buf);
    free(cout);
    free(out64);
    bpath_compact_graph_free(&cg);
    free_graph(&g64);
  }

  // Test bpath_compact_graph_from_arcs directly.
  {
    uint32_t su[4] = {0, 1, 2, 0};
    uint32_t dv[4] = {1, 2, 3, 3};
    float wt[4] = {2.0f, 3.0f, 4.0f, 20.0f};
    bpath_compact_graph cg;
    CHECK(bpath_compact_graph_from_arcs(4u, su, dv, wt, 4u, &cg) == BPATH_OK,
          "compact_graph_from_arcs ok");
    uint32_t pbuf[4];
    bpath_compact_path_result res;
    CHECK(bpath_shortest_path_compact(cws, &cg, 0u, 3u, pbuf, 4u, &res) ==
              BPATH_OK,
          "compact_graph_from_arcs sp ok");
    CHECK(res.found && res.dist == 9.0f && res.path_len == 4u && pbuf[0] == 0 &&
              pbuf[1] == 1 && pbuf[2] == 2 && pbuf[3] == 3,
          "compact_graph_from_arcs route 0->1->2->3 = 9");
    bpath_compact_graph_free(&cg);
  }

  bpath_compact_workspace_destroy(cws);
  bpath_workspace_destroy(ws);
}

static void test_dial_multisource_seed_gaps(void) {
  // Two disconnected clusters with a 1e9 empty-queue seed gap and 16
  // interleaved degree-0 seeds inside [cur+1, cur+C] on a 65536-slot ring
  // (max_w = 40000 -> occ1_words = 16), exercised across all kernel tiers.
  const node_t n = 24u;
  CSRGraph g;
  g.n = n;
  g.m = 3u;
  g.offset = (node_t *)xcalloc((size_t)n + 1u, sizeof(node_t));
  g.edges = (Edge *)xcalloc(3u, sizeof(Edge));
  // 0 -> 1 (w=40000), 1 -> 2 (w=500), 20 -> 21 (w=300)
  g.offset[0] = 0u;
  g.offset[1] = 1u;
  g.offset[2] = 2u;
  for (node_t u = 3u; u <= 20u; u++)
    g.offset[u] = 2u;
  for (node_t u = 21u; u <= n; u++)
    g.offset[u] = 3u;
  g.edges[0].v = 1u;
  g.edges[0].w = (weight_t)40000.0;
  g.edges[1].v = 2u;
  g.edges[1].w = (weight_t)500.0;
  g.edges[2].v = 21u;
  g.edges[2].w = (weight_t)300.0;
  g.mean_weight = (weight_t)((40000.0 + 500.0 + 300.0) / 3.0);

#ifdef BPATH_WEIGHT_FLOAT
  const weight_t far_seed = (weight_t)1000000.0;
#else
  const weight_t far_seed = (weight_t)1000000000.0;
#endif
  const weight_t far_v21 = far_seed + (weight_t)300.0;

  node_t seeds[18];
  weight_t sd[18];
  seeds[0] = 0u;
  sd[0] = (weight_t)0.0;
  for (node_t i = 0; i < 16u; i++) {
    seeds[1u + i] = 3u + i;
    sd[1u + i] = (weight_t)(100.0 * (double)(i + 1u));
  }
  seeds[17] = 20u;
  sd[17] = far_seed;

  const uint32_t tiers[6] = {BPATH_KERNEL_SCALAR,    BPATH_KERNEL_SWAR,
                             BPATH_KERNEL_SWAR_PIPE, BPATH_KERNEL_SIMD128,
                             BPATH_KERNEL_AVX2,      BPATH_KERNEL_AVX512};
  bpath_workspace *ws = bpath_workspace_create();
  weight_t d[24];
  node_t pr[24], rt[24];
  for (int t = 0; t < 6; t++) {
    bpath_opts opts = bpath_opts_default();
    opts.flags = BPATH_FORCE_DIAL | tiers[t];
    bpath_result res;
    CHECK(bpath_solve_ws(ws, &g, seeds, sd, 18u, &opts, d, pr, rt, &res) ==
              BPATH_OK,
          "dial multisource seed gaps ok");
    CHECK(res.executor_used == BPATH_EXEC_DIAL2,
          "dial multisource used dial2 executor");
    CHECK(d[0] == (weight_t)0.0 && d[1] == (weight_t)40000.0 &&
              d[2] == (weight_t)40500.0,
          "dial cluster 1 exact across interleaved seeds");
    for (node_t i = 0; i < 16u; i++)
      CHECK(d[3u + i] == sd[1u + i] && rt[3u + i] == (3u + i),
            "interleaved degree-0 seed exact");
    CHECK(d[20] == far_seed && d[21] == far_v21 && rt[21] == 20u,
          "dial cluster 2 exact after empty-ring jump");
  }

  // Exercise run_dial_phase via bmsp_bpath_ws as well.
  CHECK(bmsp_bpath_ws(ws, &g, seeds, sd, 18u, (weight_t)0.0, d, pr) == DMMSY_OK,
        "bmsp_bpath_ws multisource seed gaps ok");
  CHECK(d[1] == (weight_t)40000.0 && d[2] == (weight_t)40500.0 &&
            d[21] == far_v21,
        "bmsp_bpath_ws distances exact across empty-ring jump");

  bpath_workspace_destroy(ws);
  free_graph(&g);
}

int main(void) {
  test_status_errors();
  test_all_executors_and_regimes();
  test_k_stop_and_targets();
  test_workspace_reuse_and_invalidation();
  test_all_simd_kernels_and_parallel_arcs();
  test_oracle_fuzz_bidir_and_alt_k_gt_32();
  test_oracle_fuzz_turns_vs_line_graph();
  test_fifo_time_dependent_and_interleaving_stress();
  test_compact_8byte_f32_mode();
  test_dial_multisource_seed_gaps();
  bpath_workspace_thread_release();
  printf("test_bpath: ALL PASSED (%d checks)\n", g_checks);
  return 0;
}
