// probe_bpath.c -- Non-SSSP & all-regime benchmark harness for bpath.
//
// Measures four workloads against dijkstra_ref (4-ary heap baseline):
//   A) Sublinear sparse isochrones (B-balls on n = 200k, m = 1M)
//   B) Multi-source Voronoi / facility location (|S| = 16, 128, 1024;
//      including signed negative initial potentials)
//   C) Cardinality-stopped k-NN / DMSSY BaseCase (K = 32, 512, 4096, 32768)
//   D) All-regime SSSP adaptive dispatch across 1k..1M (int, unif, exp, tiny)

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif

#include "../include/bpath.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifdef _WIN32
#include <windows.h>
static double now_ms(void) {
  static LARGE_INTEGER freq;
  if (!freq.QuadPart)
    QueryPerformanceFrequency(&freq);
  LARGE_INTEGER c;
  QueryPerformanceCounter(&c);
  return 1000.0 * (double)c.QuadPart / (double)freq.QuadPart;
}
#else
static double now_ms(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec * 1e3 + (double)ts.tv_nsec * 1e-6;
}
#endif

static uint64_t g_rng = UINT64_C(0x243F6A8885A308D3);
static uint64_t rng_next(void) {
  uint64_t z = (g_rng += UINT64_C(0x9E3779B97F4A7C15));
  z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
  return z ^ (z >> 31);
}
static double rng_unit(void) {
  return (double)(rng_next() >> 11) * (1.0 / 9007199254740992.0);
}

typedef enum { W_INT = 0, W_UNIF = 1, W_EXP = 2, W_TINY = 3 } WReg;

static CSRGraph build_graph(node_t n, node_t deg, WReg wr, uint64_t seed) {
  g_rng = seed;
  node_t m = n * deg;
  CSRGraph g;
  g.n = n;
  g.m = m;
  g.offset = (node_t *)xmalloc(sizeof(node_t) * ((size_t)n + 1u));
  g.edges = (Edge *)xmalloc(sizeof(Edge) * (size_t)m);
  double sum = 0.0;
  for (node_t u = 0; u < n; u++) {
    g.offset[u] = u * deg;
    for (node_t k = 0; k < deg; k++) {
      node_t v = (node_t)(rng_next() % n);
      if (v == u)
        v = (v + 1u) % n;
      double w;
      if (wr == W_INT)
        w = (double)(1u + (node_t)(rng_next() % 100u));
      else if (wr == W_UNIF)
        w = rng_unit() * 100.0;
      else if (wr == W_EXP)
        w = pow(10.0, -6.0 + 15.0 * rng_unit());
      else
        w = 1e-9 + rng_unit() * 1e-6;
      g.edges[u * deg + k].v = v;
      g.edges[u * deg + k].w = (weight_t)w;
      sum += w;
    }
  }
  g.offset[n] = m;
  g.mean_weight = (weight_t)(sum / (double)m);
  return g;
}

static int cmp_dbl(const void *a, const void *b) {
  double da = *(const double *)a, db = *(const double *)b;
  return (da > db) - (da < db);
}

static double median_of(double *a, int k) {
  qsort(a, (size_t)k, sizeof(double), cmp_dbl);
  return a[k / 2];
}

int main(void) {
  const int REPS = 5;
  bpath_workspace *ws = bpath_workspace_create();
  printf(
      "# bpath non-SSSP and adaptive dispatch probe (reps=%d, median ms)\n\n",
      REPS);

  // ---- Suite A: Sublinear sparse isochrones on n=200k, m=1M ----
  {
    node_t n = 200000;
    CSRGraph g = build_graph(n, 5, W_UNIF, UINT64_C(0x1111));
    weight_t *d_ref = (weight_t *)xmalloc(sizeof(weight_t) * n);
    bpath_entry *sp = (bpath_entry *)xmalloc(sizeof(bpath_entry) * n);
    node_t s0 = 0;

    // Warmup + baseline full Dijkstra
    dijkstra_ref(&g, s0, d_ref, NULL);
    double td[5];
    for (int r = 0; r < REPS; r++) {
      double t0 = now_ms();
      dijkstra_ref(&g, s0, d_ref, NULL);
      td[r] = now_ms() - t0;
    }
    double dij_ms = median_of(td, REPS);

    printf("## Suite A: Sublinear sparse isochrones (n=%u, m=%u, real_unif)\n",
           n, g.m);
    printf("%-10s %10s %12s %12s %9s %8s\n", "budget", "settled", "bpath_sp_ms",
           "dijkstra_ms", "speedup", "exec");
    const weight_t budgets[4] = {80.0, 120.0, 160.0, 210.0};
    for (int bi = 0; bi < 4; bi++) {
      bpath_opts o = bpath_opts_default();
      o.budget = budgets[bi];
      o.flags = BPATH_PRUNE_MINW;
      node_t sp_len = 0;
      bpath_result res;
      bpath_query_sparse_ws(ws, &g, &s0, NULL, 1, &o, sp, n, &sp_len, &res);
      double tb[5];
      for (int r = 0; r < REPS; r++) {
        double t0 = now_ms();
        bpath_query_sparse_ws(ws, &g, &s0, NULL, 1, &o, sp, n, &sp_len, &res);
        tb[r] = now_ms() - t0;
      }
      double bm = median_of(tb, REPS);
      printf("%-10.1f %10u %12.4f %12.4f %8.2fx %8s\n", (double)budgets[bi],
             res.settled_count, bm, dij_ms, dij_ms / bm,
             bpath_executor_str(res.executor_used));
    }
    printf("\n");
    free(d_ref);
    free(sp);
    free_graph(&g);
  }

  // ---- Suite B: Multi-source Voronoi (dense zero-copy with root_out) ----
  {
    node_t n = 200000;
    CSRGraph g = build_graph(n, 5, W_UNIF, UINT64_C(0x2222));
    weight_t *d_bp = (weight_t *)xmalloc(sizeof(weight_t) * n);
    weight_t *d_hp = (weight_t *)xmalloc(sizeof(weight_t) * n);
    node_t *pr = (node_t *)xmalloc(sizeof(node_t) * n);
    node_t *rt = (node_t *)xmalloc(sizeof(node_t) * n);

    printf(
        "## Suite B: Multi-source Voronoi (n=%u, m=%u, real_unif, root_out)\n",
        n, g.m);
    printf("%-16s %8s %11s %11s %9s %8s\n", "seeds_mode", "|S|", "bpath_ms",
           "heap4_ms", "speedup", "exec");
    const node_t scounts[3] = {16, 128, 1024};
    for (int signed_mode = 0; signed_mode < 2; signed_mode++) {
      for (int si = 0; si < 3; si++) {
        node_t k = scounts[si];
        node_t *src = (node_t *)xmalloc(sizeof(node_t) * k);
        weight_t *sd = (weight_t *)xmalloc(sizeof(weight_t) * k);
        for (node_t i = 0; i < k; i++) {
          src[i] = i * (n / k);
          sd[i] = signed_mode ? (weight_t)(-50.0 + (double)(i % 100u))
                              : (weight_t)0.0;
        }
        bpath_opts oa = bpath_opts_default();
        bpath_opts oh = bpath_opts_default();
        oh.flags = BPATH_FORCE_HEAP;
        bpath_result res;
        bpath_solve_ws(ws, &g, src, sd, k, &oa, d_bp, pr, rt, &res);
        bpath_solve_ws(ws, &g, src, sd, k, &oh, d_hp, pr, rt, NULL);
        for (node_t v = 0; v < n; v++) {
          if (fabs((double)d_bp[v] - (double)d_hp[v]) > 1e-6) {
            fprintf(stderr, "MISMATCH in Suite B at v=%u\n", v);
            exit(1);
          }
        }
        double ta[5], th[5];
        for (int r = 0; r < REPS; r++) {
          double t0 = now_ms();
          bpath_solve_ws(ws, &g, src, sd, k, &oa, d_bp, pr, rt, &res);
          ta[r] = now_ms() - t0;
          t0 = now_ms();
          bpath_solve_ws(ws, &g, src, sd, k, &oh, d_hp, pr, rt, NULL);
          th[r] = now_ms() - t0;
        }
        double ma = median_of(ta, REPS), mh = median_of(th, REPS);
        printf("%-16s %8u %11.3f %11.3f %8.2fx %8s\n",
               signed_mode ? "signed_pot" : "zero_seeds", k, ma, mh, mh / ma,
               bpath_executor_str(res.executor_used));
        free(src);
        free(sd);
      }
    }
    printf("\n");
    free(d_bp);
    free(d_hp);
    free(pr);
    free(rt);
    free_graph(&g);
  }

  // ---- Suite C: Cardinality-stopped k-NN / DMSSY BaseCase ----
  {
    node_t n = 200000;
    CSRGraph g = build_graph(n, 5, W_UNIF, UINT64_C(0x3333));
    bpath_entry *sp = (bpath_entry *)xmalloc(sizeof(bpath_entry) * n);
    weight_t *d_ref = (weight_t *)xmalloc(sizeof(weight_t) * n);
    node_t s0 = 0;

    dijkstra_ref(&g, s0, d_ref, NULL);
    double td[5];
    for (int r = 0; r < REPS; r++) {
      double t0 = now_ms();
      dijkstra_ref(&g, s0, d_ref, NULL);
      td[r] = now_ms() - t0;
    }
    double dij_ms = median_of(td, REPS);

    printf("## Suite C: Cardinality-stopped k-NN / BaseCase (n=%u, m=%u)\n", n,
           g.m);
    printf("%-10s %12s %12s %9s %10s %8s\n", "K", "bpath_sp_ms", "dijkstra_ms",
           "speedup", "boundary", "exec");
    const node_t ks[4] = {32, 512, 4096, 32768};
    for (int ki = 0; ki < 4; ki++) {
      bpath_opts o = bpath_opts_default();
      o.max_settled = ks[ki];
      node_t sp_len = 0;
      bpath_result res;
      bpath_query_sparse_ws(ws, &g, &s0, NULL, 1, &o, sp, n, &sp_len, &res);
      double tb[5];
      for (int r = 0; r < REPS; r++) {
        double t0 = now_ms();
        bpath_query_sparse_ws(ws, &g, &s0, NULL, 1, &o, sp, n, &sp_len, &res);
        tb[r] = now_ms() - t0;
      }
      double bm = median_of(tb, REPS);
      printf("%-10u %12.4f %12.4f %8.2fx %10.3f %8s\n", ks[ki], bm, dij_ms,
             dij_ms / bm, (double)res.boundary,
             bpath_executor_str(res.executor_used));
    }
    printf("\n");
    free(sp);
    free(d_ref);
    free_graph(&g);
  }

  // ---- Suite D: All-regime adaptive SSSP dispatch (1k..1M) ----
  {
    static const char *rnames[4] = {"int[1..100]", "real_unif[0,100)",
                                    "real_exp[1e-6..1e9]",
                                    "real_tiny[1e-9..1e-6]"};
    const node_t sizes[4] = {1000, 10000, 100000, 1000000};
    printf("## Suite D: All-regime adaptive SSSP dispatch (deg=2, 1k..1M)\n");
    printf("%-22s %9s %11s %11s %9s %8s\n", "regime", "n", "bpath_ms",
           "dijkstra_ms", "speedup", "exec");
    for (int ri = 0; ri < 4; ri++) {
      for (int si = 0; si < 4; si++) {
        node_t n = sizes[si];
        CSRGraph g = build_graph(
            n, 2, (WReg)ri,
            UINT64_C(0x4444) ^
                ((uint64_t)(ri + 1) * UINT64_C(0x9E3779B97F4A7C15)) ^
                (uint64_t)n);
        node_t s = dmmsy_source_with_arcs(&g);
        weight_t *db = (weight_t *)xmalloc(sizeof(weight_t) * n);
        weight_t *dr = (weight_t *)xmalloc(sizeof(weight_t) * n);
        bpath_result res;
        bpath_solve_ws(ws, &g, &s, NULL, 1, NULL, db, NULL, NULL, &res);
        dijkstra_ref(&g, s, dr, NULL);
        for (node_t v = 0; v < n; v++) {
          if (db[v] != WEIGHT_MAX && dr[v] != WEIGHT_MAX &&
              fabs((double)db[v] - (double)dr[v]) >
                  1e-6 * (fabs((double)dr[v]) + 1.0)) {
            fprintf(stderr, "MISMATCH Suite D %s n=%u v=%u\n", rnames[ri], n,
                    v);
            exit(1);
          }
        }
        double tb[3], td[3];
        for (int r = 0; r < 3; r++) {
          double t0 = now_ms();
          bpath_solve_ws(ws, &g, &s, NULL, 1, NULL, db, NULL, NULL, &res);
          tb[r] = now_ms() - t0;
          t0 = now_ms();
          dijkstra_ref(&g, s, dr, NULL);
          td[r] = now_ms() - t0;
        }
        double mb = median_of(tb, 3), md = median_of(td, 3);
        printf("%-22s %9u %11.3f %11.3f %8.2fx %8s\n", rnames[ri], n, mb, md,
               md / mb, bpath_executor_str(res.executor_used));
        free(db);
        free(dr);
        free_graph(&g);
      }
    }
  }

  bpath_workspace_destroy(ws);
  bpath_workspace_thread_release();
  return 0;
}
