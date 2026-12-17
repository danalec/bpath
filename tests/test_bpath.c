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
  return fabs((double)a - (double)b) <= 1e-9 * scale;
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

int main(void) {
  test_status_errors();
  test_all_executors_and_regimes();
  test_k_stop_and_targets();
  test_workspace_reuse_and_invalidation();
  bpath_workspace_thread_release();
  printf("test_bpath: ALL PASSED (%d checks)\n", g_checks);
  return 0;
}
