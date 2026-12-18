// probe_v02.c -- Reproducible v0.2 microarchitecture & capability benchmark
// harness (mirrors bpath-rs/crates/bpath-simd/benches/vs_petgraph.rs with
// identical splitmix64 RNG seeds, graph topologies, budgets, and queries):
//   1) Base SSSP & sublinear isochrone scaling across SIMD kernel tiers
//      (scalar, simd128, avx2, avx512, auto, radix16) on 250K & 500K road
//      grids and 200K & 500K random graphs (m = 5n)
//   2) Goal-directed P2P (unidirectional, bidirectional Dial2 u32, ALT(16),
//      and symmetric Goldberg-Harrelson Bi-ALT(16))
//   3) Continental 8 B/arc float32 compact mode (SSSP, driving_distance, P2P)
//   4) Real-world urban routing (periodic FIFO time-dependent & arc-state
//      turn restrictions without line-graph expansion)
//
// Usage:
//   ./probe_v02            (full 250K / 500K benchmark sweep)
//   ./probe_v02 --quick    (fast 10K smoke sweep)

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif

#include "../include/bpath.h"

#include <math.h>
#include <stdint.h>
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

static uint64_t splitmix64(uint64_t *state) {
  *state += UINT64_C(0x9E3779B97F4A7C15);
  uint64_t z = *state;
  z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
  return z ^ (z >> 31);
}

static int cmp_dbl(const void *a, const void *b) {
  double da = *(const double *)a;
  double db = *(const double *)b;
  return (da > db) - (da < db);
}

static double median(double *xs, size_t n) {
  qsort(xs, n, sizeof(double), cmp_dbl);
  return xs[n / 2u];
}

typedef enum { REG_INT100 = 0, REG_UNIF100 = 1, REG_WIDE1E6 = 2 } Regime;

static double draw_weight(uint64_t r, Regime reg) {
  if (reg == REG_INT100)
    return (double)((r % 100u) + 1u);
  if (reg == REG_UNIF100)
    return (double)(r >> 11) * (100.0 / 9007199254740992.0);
  return pow(10.0, ((double)(r & 0xFFFFu) / 65535.0) * 6.0 - 2.0);
}

static CSRGraph build_grid(uint32_t w, uint32_t h, Regime reg) {
  uint32_t n = w * h;
  size_t max_m = (size_t)n * 4u;
  node_t *us = (node_t *)xmalloc(sizeof(node_t) * max_m);
  node_t *vs = (node_t *)xmalloc(sizeof(node_t) * max_m);
  weight_t *ws = (weight_t *)xmalloc(sizeof(weight_t) * max_m);
  node_t *deg = (node_t *)xcalloc((size_t)n, sizeof(node_t));

  uint64_t rng = (reg == REG_INT100)
                     ? UINT64_C(0x12345678)
                     : ((reg == REG_UNIF100) ? UINT64_C(0x87654321)
                                             : UINT64_C(0xCAFEBABE));
  node_t m = 0u;
  double sum_w = 0.0;

  for (uint32_t y = 0u; y < h; y++) {
    for (uint32_t x = 0u; x < w; x++) {
      node_t u = (node_t)(y * w + x);
      if (x + 1u < w) {
        double wt_d = draw_weight(splitmix64(&rng), reg);
        weight_t wt = (weight_t)wt_d;
        node_t v = u + 1u;
        us[m] = u;
        vs[m] = v;
        ws[m++] = wt;
        deg[u]++;
        us[m] = v;
        vs[m] = u;
        ws[m++] = wt;
        deg[v]++;
        sum_w += 2.0 * wt_d;
      }
      if (y + 1u < h) {
        double wt_d = draw_weight(splitmix64(&rng), reg);
        weight_t wt = (weight_t)wt_d;
        node_t v = u + (node_t)w;
        us[m] = u;
        vs[m] = v;
        ws[m++] = wt;
        deg[u]++;
        us[m] = v;
        vs[m] = u;
        ws[m++] = wt;
        deg[v]++;
        sum_w += 2.0 * wt_d;
      }
    }
  }

  CSRGraph g;
  g.n = (node_t)n;
  g.m = m;
  g.offset = (node_t *)xmalloc(sizeof(node_t) * ((size_t)n + 1u));
  g.offset[0] = 0u;
  for (uint32_t i = 0u; i < n; i++)
    g.offset[i + 1u] = g.offset[i] + deg[i];
  free(deg);

  g.edges = (Edge *)xmalloc(sizeof(Edge) * (size_t)(m ? m : 1u));
  node_t *cur = (node_t *)xmalloc(sizeof(node_t) * (size_t)n);
  memcpy(cur, g.offset, sizeof(node_t) * (size_t)n);
  for (node_t i = 0u; i < m; i++) {
    node_t pos = cur[us[i]]++;
    g.edges[pos].v = vs[i];
    g.edges[pos].w = ws[i];
  }
  g.mean_weight = m ? (weight_t)(sum_w / (double)m) : (weight_t)0.0;
  free(cur);
  free(us);
  free(vs);
  free(ws);
  return g;
}

static CSRGraph build_random_m5n(uint32_t n, uint32_t m, Regime reg) {
  node_t *us = (node_t *)xmalloc(sizeof(node_t) * (size_t)m);
  node_t *vs = (node_t *)xmalloc(sizeof(node_t) * (size_t)m);
  weight_t *ws = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)m);
  node_t *deg = (node_t *)xcalloc((size_t)n, sizeof(node_t));

  uint64_t rng =
      (reg == REG_INT100) ? UINT64_C(0x55AA1234) : UINT64_C(0x99BB4321);
  double sum_w = 0.0;
  for (uint32_t i = 0u; i < m; i++) {
    node_t u = (node_t)(splitmix64(&rng) % (uint64_t)n);
    node_t v = (node_t)(splitmix64(&rng) % (uint64_t)n);
    double wt_d = draw_weight(splitmix64(&rng), reg);
    us[i] = u;
    vs[i] = v;
    ws[i] = (weight_t)wt_d;
    deg[u]++;
    sum_w += wt_d;
  }

  CSRGraph g;
  g.n = (node_t)n;
  g.m = (node_t)m;
  g.offset = (node_t *)xmalloc(sizeof(node_t) * ((size_t)n + 1u));
  g.offset[0] = 0u;
  for (uint32_t i = 0u; i < n; i++)
    g.offset[i + 1u] = g.offset[i] + deg[i];
  free(deg);

  g.edges = (Edge *)xmalloc(sizeof(Edge) * (size_t)(m ? m : 1u));
  node_t *cur = (node_t *)xmalloc(sizeof(node_t) * (size_t)n);
  memcpy(cur, g.offset, sizeof(node_t) * (size_t)n);
  for (uint32_t i = 0u; i < m; i++) {
    node_t pos = cur[us[i]]++;
    g.edges[pos].v = vs[i];
    g.edges[pos].w = ws[i];
  }
  g.mean_weight = m ? (weight_t)(sum_w / (double)m) : (weight_t)0.0;
  free(cur);
  free(us);
  free(vs);
  free(ws);
  return g;
}

static double time_solve(bpath_workspace *ws, const CSRGraph *g, node_t src,
                         uint32_t flags, weight_t *d_out, size_t reps) {
  bpath_opts o = bpath_opts_default();
  o.flags = flags;
  (void)bpath_solve_ws(ws, g, &src, NULL, 1u, &o, d_out, NULL, NULL, NULL);
  double samples[32];
  for (size_t r = 0u; r < reps; r++) {
    double t0 = now_ms();
    (void)bpath_solve_ws(ws, g, &src, NULL, 1u, &o, d_out, NULL, NULL, NULL);
    samples[r] = now_ms() - t0;
  }
  return median(samples, reps);
}

static void bench_one(const char *name, const CSRGraph *g, node_t src,
                      weight_t iso_budget, size_t reps, int do_p2p_50hop,
                      uint32_t w, uint32_t h) {
  bpath_workspace *ws = bpath_workspace_create();
  weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)g->n);
  bpath_result res;
  (void)bpath_solve_ws(ws, g, &src, NULL, 1u, NULL, d, NULL, NULL, &res);

  double m_scalar = time_solve(ws, g, src, BPATH_KERNEL_SCALAR, d, reps);
  double m_simd128 = time_solve(ws, g, src, BPATH_KERNEL_SIMD128, d, reps);
  double m_avx2 = time_solve(ws, g, src, BPATH_KERNEL_AVX2, d, reps);
  double m_avx512 = time_solve(ws, g, src, BPATH_KERNEL_AVX512, d, reps);
  double m_auto = time_solve(ws, g, src, 0u, d, reps);
  double m_r16 = time_solve(ws, g, src, BPATH_FORCE_RADIX16, d, reps);

  bpath_entry *sp = (bpath_entry *)xmalloc(sizeof(bpath_entry) * (size_t)g->n);
  bpath_opts bo = bpath_opts_default();
  bo.budget = iso_budget;
  node_t iso_cnt = 0u;
  (void)bpath_query_sparse_ws(ws, g, &src, NULL, 1u, &bo, sp, g->n, &iso_cnt,
                              NULL);
  double t_iso[64];
  size_t ireps = reps * 3u;
  for (size_t r = 0u; r < ireps; r++) {
    double t0 = now_ms();
    (void)bpath_query_sparse_ws(ws, g, &src, NULL, 1u, &bo, sp, g->n, &iso_cnt,
                                NULL);
    t_iso[r] = now_ms() - t0;
  }
  double m_iso = median(t_iso, ireps);

  printf("%-34s | n=%7u | exec=%-7s | scalar=%6.2f | simd128=%6.2f | "
         "avx2=%6.2f | avx512=%6.2f | auto=%6.2f | r16=%6.2f | "
         "iso(%4u)=%6.3f ms\n",
         name, (unsigned)g->n, bpath_executor_str(res.executor_used), m_scalar,
         m_simd128, m_avx2, m_avx512, m_auto, m_r16, (unsigned)iso_cnt, m_iso);

  if (do_p2p_50hop) {
    node_t goal = (node_t)((h / 2u + 25u) * w + (w / 2u + 25u));
    node_t *pbuf = (node_t *)xmalloc(sizeof(node_t) * (size_t)g->n);
    bpath_path_result pres;
    double t_p2p[64];
    for (size_t r = 0u; r < ireps; r++) {
      double t0 = now_ms();
      (void)bpath_shortest_path_ws(ws, g, src, goal, pbuf, g->n, &pres);
      t_p2p[r] = now_ms() - t0;
    }
    printf("  -> P2P shortest_path (%uK int, 50-hop) | bpath-c99=%6.3f ms "
           "(dist=%.1f, hops=%u)\n",
           (unsigned)(g->n / 1000u), median(t_p2p, ireps), (double)pres.dist,
           (unsigned)pres.path_len);
    free(pbuf);
  }

  free(sp);
  free(d);
  bpath_workspace_destroy(ws);
}

typedef struct {
  const Edge *edges;
  const bpath_profile *prof;
} BenchTdCtx;

static weight_t bench_td_cb(node_t ei, weight_t dt, void *uctx) {
  const BenchTdCtx *c = (const BenchTdCtx *)uctx;
  return (weight_t)((double)c->edges[ei].w *
                    bpath_profile_eval(c->prof, (double)dt * 0.001));
}

static void bench_breakthroughs_grid(uint32_t gw, uint32_t gh, size_t reps) {
  const uint32_t gn = gw * gh;
  printf("\n=== v0.2 Breakthroughs on %uK Road Grid (%ux%u, ~%uK arcs) ===\n",
         (unsigned)(gn / 1000u), (unsigned)gw, (unsigned)gh,
         (unsigned)((gn * 4u) / 1000u));
  CSRGraph csr_int = build_grid(gw, gh, REG_INT100);
  CSRGraph csr_flt = build_grid(gw, gh, REG_UNIF100);
  bpath_bi_graph bi;
  (void)bpath_bi_graph_from_csr(&csr_int, 0, &bi);
  bpath_workspace *ws = bpath_workspace_create();
  bpath_landmarks lm;
  (void)bpath_landmarks_build_ws(ws, &bi, 16u, &lm);

  node_t *pbuf = (node_t *)xmalloc(sizeof(node_t) * (size_t)gn);
  uint32_t *cpbuf = (uint32_t *)xmalloc(sizeof(uint32_t) * (size_t)gn);
  const char *labels[2] = {"Interior Corridor P2P                    ",
                           "Full-Diagonal P2P (0 -> n-1)             "};
  node_t starts[2] = {(node_t)((gh / 2u) * gw + (gw * 35u) / 100u), 0u};
  node_t goals[2] = {(node_t)((gh / 2u) * gw + (gw * 65u) / 100u),
                     (node_t)(gn - 1u)};

  size_t alt_reps = reps * 2u + 1u;
  for (int c = 0; c < 2; c++) {
    node_t s = starts[c];
    node_t t = goals[c];
    bpath_path_result r_uni, r_bi, r_alt, r_bialt;
    double t_uni[16], t_bi[16], t_alt[32], t_bialt[32];

    (void)bpath_shortest_path_ws(ws, &csr_int, s, t, pbuf, (node_t)gn, &r_uni);
    (void)bpath_shortest_path_bidirectional_ws(ws, &bi, s, t, pbuf, (node_t)gn,
                                               &r_bi);

    for (size_t r = 0u; r < reps; r++) {
      double t0 = now_ms();
      (void)bpath_shortest_path_ws(ws, &csr_int, s, t, pbuf, (node_t)gn,
                                   &r_uni);
      t_uni[r] = now_ms() - t0;
    }
    for (size_t r = 0u; r < reps; r++) {
      double t0 = now_ms();
      (void)bpath_shortest_path_bidirectional_ws(ws, &bi, s, t, pbuf,
                                                 (node_t)gn, &r_bi);
      t_bi[r] = now_ms() - t0;
    }
    for (size_t r = 0u; r < alt_reps; r++) {
      double t0 = now_ms();
      (void)bpath_shortest_path_alt_ws(ws, &csr_int, &lm, s, t, pbuf,
                                       (node_t)gn, &r_alt);
      t_alt[r] = now_ms() - t0;
    }
    for (size_t r = 0u; r < alt_reps; r++) {
      double t0 = now_ms();
      (void)bpath_shortest_path_bidirectional_alt_ws(ws, &bi, &lm, s, t, pbuf,
                                                     (node_t)gn, &r_bialt);
      t_bialt[r] = now_ms() - t0;
    }
    double m_uni = median(t_uni, reps);
    double m_bi = median(t_bi, reps);
    double m_alt = median(t_alt, alt_reps);
    double m_bialt = median(t_bialt, alt_reps);
    double best = (m_alt < m_bialt) ? m_alt : m_bialt;
    printf("%s | uni=%6.2f ms | bidir=%6.2f ms | ALT(16)=%6.3f ms | "
           "Bi-ALT(16)=%6.3f ms (%.1fx vs uni, dist=%.0f/%.0f)\n",
           labels[c], m_uni, m_bi, m_alt, m_bialt,
           (best > 0.0) ? (m_uni / best) : 0.0, (double)r_uni.dist,
           (double)r_bialt.dist);
  }

  bpath_compact_graph gc_int, gc_flt;
  (void)bpath_compact_graph_from_csr(&csr_int, &gc_int);
  (void)bpath_compact_graph_from_csr(&csr_flt, &gc_flt);
  bpath_compact_workspace *wsc = bpath_compact_workspace_create();
  float *dc = (float *)xmalloc(sizeof(float) * (size_t)gn);
  weight_t *d_full = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)gn);
  uint32_t src = (gh / 2u) * gw + (gw / 2u);
  node_t src_n = (node_t)src;

  (void)bpath_sssp_compact(wsc, &gc_int, src, dc, NULL, NULL);
  (void)bpath_sssp_ws(ws, &csr_int, src_n, d_full, NULL);
  double tc_int[16], t64_int[16], tc_flt[16], t64_flt[16];
  for (size_t r = 0u; r < reps; r++) {
    double t0 = now_ms();
    (void)bpath_sssp_compact(wsc, &gc_int, src, dc, NULL, NULL);
    tc_int[r] = now_ms() - t0;
    t0 = now_ms();
    (void)bpath_sssp_ws(ws, &csr_int, src_n, d_full, NULL);
    t64_int[r] = now_ms() - t0;
  }
  (void)bpath_sssp_compact(wsc, &gc_flt, src, dc, NULL, NULL);
  (void)bpath_sssp_ws(ws, &csr_flt, src_n, d_full, NULL);
  for (size_t r = 0u; r < reps; r++) {
    double t0 = now_ms();
    (void)bpath_sssp_compact(wsc, &gc_flt, src, dc, NULL, NULL);
    tc_flt[r] = now_ms() - t0;
    t0 = now_ms();
    (void)bpath_sssp_ws(ws, &csr_flt, src_n, d_full, NULL);
    t64_flt[r] = now_ms() - t0;
  }
  double cg_mib =
      (double)bpath_compact_graph_memory_bytes(&gc_flt) / (1024.0 * 1024.0);
  double csr_mib = (double)(((size_t)csr_flt.n + 1u) * sizeof(node_t) +
                            (size_t)csr_flt.m * sizeof(Edge)) /
                   (1024.0 * 1024.0);
  printf("CompactGraph (8 B/arc f32)               | RAM=%.2f MiB vs CSR %.2f "
         "MiB (-%.1f%%) | SSSP int=%5.2f ms (vs full %5.2f ms) | SSSP "
         "unif-f32=%5.2f ms (vs full %5.2f ms)\n",
         cg_mib, csr_mib, (1.0 - cg_mib / csr_mib) * 100.0,
         median(tc_int, reps), median(t64_int, reps), median(tc_flt, reps),
         median(t64_flt, reps));

  bpath_compact_entry *c_iso =
      (bpath_compact_entry *)xmalloc(sizeof(bpath_compact_entry) * (size_t)gn);
  uint32_t c_iso_len = 0u;
  double tc_iso[32], tc_p2p[16];
  for (size_t r = 0u; r < alt_reps; r++) {
    double t0 = now_ms();
    (void)bpath_driving_distance_compact(wsc, &gc_int, &src, 1u, 900.0f, c_iso,
                                         gn, &c_iso_len, NULL);
    tc_iso[r] = now_ms() - t0;
  }
  bpath_compact_path_result cpr;
  for (size_t r = 0u; r < reps; r++) {
    double t0 = now_ms();
    (void)bpath_shortest_path_compact(wsc, &gc_int, 0u, gn - 1u, cpbuf, gn,
                                      &cpr);
    tc_p2p[r] = now_ms() - t0;
  }
  printf("CompactGraph Sublinear Sparse            | "
         "driving_distance_compact(%u settled)=%6.3f ms | "
         "shortest_path_compact(0->n-1)=%5.2f ms\n",
         (unsigned)c_iso_len, median(tc_iso, alt_reps), median(tc_p2p, reps));

  uint32_t hop = (gw >= 100u && gh >= 100u) ? 25u : 5u;
  node_t u_start = (node_t)((gh / 2u) * gw + (gw / 2u));
  node_t u_goal = (node_t)((gh / 2u + hop) * gw + (gw / 2u + hop));
  bpath_profile_point pts[3] = {{0.0, 1.0}, {8.0, 1.8}, {20.0, 1.2}};
  bpath_profile prof;
  (void)bpath_profile_create(pts, 3u, 24.0, &prof);
  BenchTdCtx td_ctx = {csr_int.edges, &prof};
  bpath_path_result pr_td, pr_tr;
  double t_td[32], t_tr[32];
  for (size_t r = 0u; r < alt_reps; r++) {
    double t0 = now_ms();
    (void)bpath_shortest_path_time_dependent_ws(
        ws, &csr_int, u_start, u_goal, (weight_t)7.5, bench_td_cb, &td_ctx,
        pbuf, (node_t)gn, &pr_td);
    t_td[r] = now_ms() - t0;
  }
  bpath_turn_rule tr =
      bpath_turn_forbidden(u_start, u_start + 1u, u_start + (node_t)gw + 1u);
  bpath_turn_table turns;
  (void)bpath_turn_table_create(&tr, 1u, WEIGHT_MAX, &turns);
  for (size_t r = 0u; r < alt_reps; r++) {
    double t0 = now_ms();
    (void)bpath_shortest_path_with_turns_ws(ws, &csr_int, &turns, u_start,
                                            u_goal, pbuf, (node_t)gn, &pr_tr);
    t_tr[r] = now_ms() - t0;
  }
  printf("Urban %u-hop Real-World Routing          | FIFO Time-Dependent "
         "P2P=%6.3f ms | Turn-Restricted Arc-State P2P=%6.3f ms\n",
         (unsigned)(hop * 2u), median(t_td, alt_reps), median(t_tr, alt_reps));

  bpath_turn_table_free(&turns);
  bpath_profile_free(&prof);
  free(c_iso);
  free(dc);
  free(d_full);
  bpath_compact_workspace_destroy(wsc);
  bpath_compact_graph_free(&gc_int);
  bpath_compact_graph_free(&gc_flt);
  free(cpbuf);
  free(pbuf);
  bpath_landmarks_free(&lm);
  bpath_bi_graph_free(&bi);
  bpath_workspace_destroy(ws);
  free_graph(&csr_int);
  free_graph(&csr_flt);
}

int main(int argc, char **argv) {
  int quick = 0;
  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--quick") == 0)
      quick = 1;
  }

  printf(
      "=== bpath C99 v0.2 Auto-Detected Kernel: %s (AVX2=%d, AVX512=%d) ===\n",
      bpath_kernel_str(bpath_detected_kernel()),
      bpath_kernel_is_supported(BPATH_K_AVX2),
      bpath_kernel_is_supported(BPATH_K_AVX512));

  if (quick) {
    CSRGraph g = build_grid(100u, 100u, REG_INT100);
    bench_one("Road Grid 10K (int [1..100])", &g, (node_t)(50u * 100u + 50u),
              (weight_t)300.0, 3u, 1, 100u, 100u);
    free_graph(&g);
    bench_breakthroughs_grid(100u, 100u, 3u);
    bpath_workspace_thread_release();
    return 0;
  }

  {
    CSRGraph g = build_grid(500u, 500u, REG_INT100);
    bench_one("Road Grid 250K (int [1..100])", &g, (node_t)(250u * 500u + 250u),
              (weight_t)900.0, 7u, 0, 500u, 500u);
    free_graph(&g);
  }
  {
    CSRGraph g = build_grid(500u, 500u, REG_UNIF100);
    bench_one("Road Grid 250K (unif [0,100))", &g, (node_t)(250u * 500u + 250u),
              (weight_t)900.0, 7u, 0, 500u, 500u);
    free_graph(&g);
  }
  {
    CSRGraph g = build_grid(500u, 500u, REG_WIDE1E6);
    bench_one("Road Grid 250K (float 10^6 span)", &g,
              (node_t)(250u * 500u + 250u), (weight_t)15.0, 7u, 0, 500u, 500u);
    free_graph(&g);
  }
  {
    CSRGraph g = build_grid(1000u, 500u, REG_INT100);
    bench_one("Road Grid 500K (int [1..100])", &g,
              (node_t)(250u * 1000u + 500u), (weight_t)900.0, 5u, 1, 1000u,
              500u);
    free_graph(&g);
  }
  {
    CSRGraph g = build_grid(1000u, 500u, REG_UNIF100);
    bench_one("Road Grid 500K (unif [0,100))", &g,
              (node_t)(250u * 1000u + 500u), (weight_t)900.0, 5u, 0, 1000u,
              500u);
    free_graph(&g);
  }
  {
    CSRGraph g = build_grid(1000u, 500u, REG_WIDE1E6);
    bench_one("Road Grid 500K (float 10^6 span)", &g,
              (node_t)(250u * 1000u + 500u), (weight_t)15.0, 5u, 0, 1000u,
              500u);
    free_graph(&g);
  }
  {
    CSRGraph g = build_random_m5n(200000u, 1000000u, REG_INT100);
    bench_one("Random 200K m=1M (int [1..100])", &g, 0u, (weight_t)90.0, 7u, 0,
              0u, 0u);
    free_graph(&g);
  }
  {
    CSRGraph g = build_random_m5n(200000u, 1000000u, REG_UNIF100);
    bench_one("Random 200K m=1M (unif [0,100))", &g, 0u, (weight_t)90.0, 7u, 0,
              0u, 0u);
    free_graph(&g);
  }
  {
    CSRGraph g = build_random_m5n(500000u, 2500000u, REG_INT100);
    bench_one("Random 500K m=2.5M (int [1..100])", &g, 0u, (weight_t)80.0, 5u,
              0, 0u, 0u);
    free_graph(&g);
  }
  {
    CSRGraph g = build_random_m5n(500000u, 2500000u, REG_UNIF100);
    bench_one("Random 500K m=2.5M (unif [0,100))", &g, 0u, (weight_t)80.0, 5u,
              0, 0u, 0u);
    free_graph(&g);
  }
  bench_breakthroughs_grid(1000u, 500u, 7u);
  bpath_workspace_thread_release();
  return 0;
}
