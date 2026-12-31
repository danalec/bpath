// Prototype IEEE-754 64-bit monotone Radix Heap compared side-by-side
// against dijkstra_ref (4-ary heap), bpath (Dial bitmap ring + heap
// fallback), and duan7 (DMSSY O(m log^{2/3} n) decomposition).
//
// IEEE-754 order preservation: for finite non-negative doubles (after
// normalizing -0.0 to +0.0), standard unsigned 64-bit integer order on the
// raw bit pattern is identical to numerical <= on double. Every finite
// non-negative real weight therefore maps losslessly and monotonically to
// uint64_t with zero quantisation, zero ring-window limit, and bit-exact
// equality with dijkstra_ref.
//
// Build target: probe_radix (via CMakeLists.txt).

#ifndef _WIN32
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#endif

#include "../include/common.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <windows.h>
static double now_sec(void) {
  LARGE_INTEGER f, c;
  QueryPerformanceFrequency(&f);
  QueryPerformanceCounter(&c);
  return (double)c.QuadPart / (double)f.QuadPart;
}
#else
#include <time.h>
static double now_sec(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}
#endif

// ---------------------------------------------------------------------------
// Deterministic RNG and graph generators
// ---------------------------------------------------------------------------

static uint64_t rng_state = 0x243F6A8885A308D3ull;
static uint64_t rnd(void) {
  rng_state ^= rng_state << 13;
  rng_state ^= rng_state >> 7;
  rng_state ^= rng_state << 17;
  return rng_state;
}
static node_t rnd_below(node_t n) {
  return (node_t)(rnd() % (uint64_t)n);
}
static double rnd_unit(void) {
  return (double)(rnd() >> 11) * (1.0 / (double)(1ull << 53));
}

typedef enum { W_INT, W_REAL_UNIFORM, W_REAL_EXP, W_REAL_TINY } weight_regime;

static const char *regime_name(weight_regime r) {
  switch (r) {
  case W_INT:
    return "int[1..100]";
  case W_REAL_UNIFORM:
    return "real_unif[0,100)";
  case W_REAL_EXP:
    return "real_exp[1e-6..1e9]";
  default:
    return "real_tiny[1e-9..1e-6]";
  }
}

static CSRGraph build_const_deg(node_t n, node_t deg, weight_regime wr) {
  CSRGraph g;
  g.n = n;
  g.m = n * deg;
  g.offset = (node_t *)xmalloc(sizeof(node_t) * (size_t)(n + 1));
  g.edges = (Edge *)xmalloc(sizeof(Edge) * (size_t)g.m);
  node_t acc = 0;
  weight_t sum = 0.0;
  for (node_t v = 0; v < n; v++) {
    g.offset[v] = acc;
    for (node_t d = 0; d < deg; d++) {
      weight_t w;
      if (wr == W_INT) {
        w = (weight_t)(1 + rnd() % 100ull);
      } else if (wr == W_REAL_UNIFORM) {
        w = (weight_t)(rnd_unit() * 100.0);
      } else if (wr == W_REAL_EXP) {
        // Spans ~15 orders of magnitude: forces Dial ring capacity refusal and
        // exercises high dynamic range in the Radix Heap.
        w = (weight_t)(exp(rnd_unit() * 34.53877639) * 1e-6);
      } else {
        // Sub-quantum tiny weights: tests precision preservation via Radix Heap
        // instead of collapsing to bucket 0 under Dial scale 1000.
        w = (weight_t)(1e-9 + rnd_unit() * 1e-6);
      }
      g.edges[acc].v = rnd_below(n);
      g.edges[acc].w = w;
      sum += w;
      acc++;
    }
  }
  g.offset[n] = acc;
  g.mean_weight = g.m ? sum / (weight_t)g.m : 0.0;
  return g;
}

// ---------------------------------------------------------------------------
// 64-bit IEEE-754 monotone Radix Heap
// ---------------------------------------------------------------------------

static inline uint64_t weight_to_u64(weight_t x) {
#ifdef BPATH_WEIGHT_FLOAT
  if (x == 0.0f)
    return 0ull;
  uint32_t u = 0;
  memcpy(&u, &x, sizeof(u));
  return (uint64_t)u;
#else
  if (x == 0.0)
    return 0ull;
  uint64_t u = 0;
  memcpy(&u, &x, sizeof(u));
  return u;
#endif
}

static inline int bucket_of(uint64_t key, uint64_t last) {
  uint64_t diff = key ^ last;
  if (diff == 0)
    return 0;
#if defined(__GNUC__) || defined(__clang__)
  return 64 - __builtin_clzll(diff);
#else
  int b = 1;
  while (diff >>= 1)
    b++;
  return b;
#endif
}

static inline int ctz64(uint64_t x) {
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_ctzll(x);
#else
  int c = 0;
  while ((x & 1ull) == 0ull) {
    x >>= 1;
    c++;
  }
  return c;
#endif
}

typedef struct {
  uint64_t key;
  node_t v;
} RadixEnt;

typedef struct {
  RadixEnt *e;
  node_t len, cap;
} RadixBucket;

typedef struct {
  node_t n;
  uint64_t *d_bits;
  RadixBucket bkt[65];
  uint64_t nonempty_hi; // bit (b - 1) set iff bkt[b].len > 0, for b in 1..64
  uint64_t last;
  uint64_t pushes;
  uint64_t pops;
  uint64_t stale_skips;
  uint64_t redistributions;
  uint64_t redist_moves;
} RadixWS;

static RadixWS *radix_ws_create(node_t n) {
  RadixWS *ws = (RadixWS *)xcalloc(1, sizeof(RadixWS));
  ws->n = n;
  ws->d_bits = (uint64_t *)xmalloc(sizeof(uint64_t) * (size_t)n);
  return ws;
}

static void radix_ws_ensure(RadixWS **wsp, node_t n) {
  if (*wsp && (*wsp)->n == n)
    return;
  if (*wsp) {
    for (int b = 0; b < 65; b++)
      free((*wsp)->bkt[b].e);
    free((*wsp)->d_bits);
    free(*wsp);
  }
  *wsp = radix_ws_create(n);
}

static void radix_ws_free(RadixWS *ws) {
  if (!ws)
    return;
  for (int b = 0; b < 65; b++)
    free(ws->bkt[b].e);
  free(ws->d_bits);
  free(ws);
}

static inline void radix_push(RadixWS *ws, uint64_t key, node_t v) {
  int b = bucket_of(key, ws->last);
  RadixBucket *bk = &ws->bkt[b];
  if (bk->len == bk->cap) {
    node_t ncap = bk->cap ? bk->cap * 2 : 64;
    bk->e = (RadixEnt *)xrealloc(bk->e, sizeof(RadixEnt) * (size_t)ncap);
    bk->cap = ncap;
  }
  bk->e[bk->len].key = key;
  bk->e[bk->len].v = v;
  bk->len++;
  if (b > 0)
    ws->nonempty_hi |= (1ull << (b - 1));
  ws->pushes++;
}

static dmmsy_status radix_sssp(const CSRGraph *g, node_t src, weight_t *d_out,
                               node_t *pr_out, RadixWS **wsp) {
  if (!g)
    return DMMSY_ERR_NULL_GRAPH;
  if (!d_out)
    return DMMSY_ERR_NULL_OUTPUT;
  if (src >= g->n)
    return DMMSY_ERR_BAD_SOURCE;
  const node_t one_src[1] = {src};
  const weight_t one_lab[1] = {0.0};
  if (dmmsy_degenerate(g, one_src, one_lab, 1, d_out, pr_out))
    return DMMSY_OK;

  node_t n = g->n;
  radix_ws_ensure(wsp, n);
  RadixWS *ws = *wsp;

  uint64_t inf_bits = weight_to_u64(WEIGHT_MAX);
  for (node_t i = 0; i < n; i++) {
    d_out[i] = WEIGHT_MAX;
    ws->d_bits[i] = inf_bits;
    if (pr_out)
      pr_out[i] = NODE_MAX;
  }
  for (int b = 0; b < 65; b++)
    ws->bkt[b].len = 0;
  ws->nonempty_hi = 0;
  ws->last = 0;
  ws->pushes = 0;
  ws->pops = 0;
  ws->stale_skips = 0;
  ws->redistributions = 0;
  ws->redist_moves = 0;

  d_out[src] = 0.0;
  ws->d_bits[src] = 0ull;
  radix_push(ws, 0ull, src);

  for (;;) {
    while (ws->bkt[0].len == 0) {
      if (ws->nonempty_hi == 0)
        return DMMSY_OK;
      int b = 1 + ctz64(ws->nonempty_hi);
      RadixBucket *bk = &ws->bkt[b];
      node_t len = bk->len;
      uint64_t min_k = UINT64_MAX;
      int have_live = 0;
      for (node_t i = 0; i < len; i++) {
        uint64_t k = bk->e[i].key;
        node_t v = bk->e[i].v;
        if (k != ws->d_bits[v]) {
          ws->stale_skips++;
          continue;
        }
        if (!have_live || k < min_k) {
          min_k = k;
          have_live = 1;
        }
      }
      ws->nonempty_hi &= ~(1ull << (b - 1));
      if (!have_live) {
        bk->len = 0;
        continue;
      }
      ws->redistributions++;
      ws->last = min_k;
      // Every live entry in bucket b shares the top bits down to bit (b - 1)
      // with both the old `last` and `min_k`, so re-bucketing against `min_k`
      // strictly lands in buckets < b and never aliases `bk`.
      for (node_t i = 0; i < len; i++) {
        uint64_t k = bk->e[i].key;
        node_t v = bk->e[i].v;
        if (k != ws->d_bits[v])
          continue;
        ws->redist_moves++;
        radix_push(ws, k, v);
      }
      bk->len = 0;
    }

    RadixBucket *b0 = &ws->bkt[0];
    RadixEnt top = b0->e[--b0->len];
    node_t u = top.v;
    if (top.key != ws->d_bits[u]) {
      ws->stale_skips++;
      continue;
    }
    ws->pops++;
    weight_t du = d_out[u];
    node_t beg = g->offset[u];
    node_t end = g->offset[u + 1];
    for (node_t e = beg; e < end; e++) {
      node_t v = g->edges[e].v;
      weight_t nd = du + g->edges[e].w;
      uint64_t nd_bits = weight_to_u64(nd);
      if (nd_bits < ws->d_bits[v]) {
        d_out[v] = nd;
        ws->d_bits[v] = nd_bits;
        if (pr_out)
          pr_out[v] = u;
        radix_push(ws, nd_bits, v);
      }
    }
  }
}

// ---------------------------------------------------------------------------
// Harness
// ---------------------------------------------------------------------------

static double compare_to_ref(const weight_t *d, const weight_t *dref, node_t n,
                             int *exact, int require_bit_exact) {
  double maxerr = 0.0;
  *exact = 1;
  for (node_t v = 0; v < n; v++) {
    double a = d[v], b = dref[v];
    if (a == WEIGHT_MAX && b == WEIGHT_MAX)
      continue;
    if (a == WEIGHT_MAX || b == WEIGHT_MAX) {
      *exact = 0;
      continue;
    }
    if (require_bit_exact && weight_to_u64(d[v]) != weight_to_u64(dref[v]))
      *exact = 0;
    double err = fabs(a - b);
    if (err > maxerr)
      maxerr = err;
    if (err > 1e-12)
      *exact = 0;
  }
  return maxerr;
}

static int cmp_double(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x < y) ? -1 : (x > y);
}

typedef enum { E_DIJKSTRA, E_bpath, E_DUAN7, E_RADIX } bench_eng;

static const char *eng_name(bench_eng e) {
  switch (e) {
  case E_DIJKSTRA:
    return "dijkstra";
  case E_bpath:
    return "bpath";
  case E_DUAN7:
    return "duan7";
  default:
    return "radix2";
  }
}

static void bench_graph(const CSRGraph *g, node_t src, int reps, int run_duan7,
                        int expect_bit_exact_bpath, RadixWS **rws) {
  node_t n = g->n;
  weight_t *dref = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)n);
  weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)n);
  node_t *pr = (node_t *)xmalloc(sizeof(node_t) * (size_t)n);
  node_t *pref = (node_t *)xmalloc(sizeof(node_t) * (size_t)n);
  dijkstra_ref(g, src, dref, pref);

  double med[4] = {0.0, 0.0, 0.0, 0.0};
  int ran[4] = {0, 0, 0, 0};
  double *times = (double *)xmalloc(sizeof(double) * (size_t)reps);

  for (int ei = 0; ei < 4; ei++) {
    bench_eng e = (bench_eng)ei;
    if (e == E_DUAN7 && !run_duan7)
      continue;
    int exact = 1, failed = 0;
    double maxerr = 0.0;
    for (int r = 0; r < reps; r++) {
      double t0 = now_sec();
      dmmsy_status st = DMMSY_OK;
      if (e == E_DIJKSTRA)
        st = dijkstra_ref(g, src, d, pr);
      else if (e == E_bpath)
        st = ssp_bpath(g, src, d, pr);
      else if (e == E_DUAN7)
        st = ssp_duan7(g, src, d, pr);
      else
        st = radix_sssp(g, src, d, pr, rws);
      double t1 = now_sec();
      times[r] = (t1 - t0) * 1000.0;
      if (st != DMMSY_OK) {
        printf("  %-10s status %d (%s)\n", eng_name(e), (int)st,
               dmmsy_status_str(st));
        failed = 1;
        break;
      }
      if (r == 0)
        maxerr = compare_to_ref(d, dref, n, &exact,
                                e == E_RADIX ||
                                    (e == E_bpath && expect_bit_exact_bpath));
    }
    if (!failed) {
      qsort(times, (size_t)reps, sizeof(double), cmp_double);
      med[ei] = times[reps / 2];
      ran[ei] = 1;
      printf("  %-10s %10.3f ms   %s", eng_name(e), med[ei],
             exact ? "exact" : "INEXACT");
      if (!exact)
        printf(" (maxerr=%.3g)", maxerr);
      if (e == E_RADIX && *rws) {
        double mpp = (*rws)->pops
                         ? (double)(*rws)->redist_moves / (double)(*rws)->pops
                         : 0.0;
        printf("  [pops=%llu redists=%llu moves/pop=%.2f stale=%llu]",
               (unsigned long long)(*rws)->pops,
               (unsigned long long)(*rws)->redistributions, mpp,
               (unsigned long long)(*rws)->stale_skips);
      }
      printf("\n");
    }
  }
  if (ran[E_DIJKSTRA] && ran[E_bpath] && med[E_bpath] > 0.0) {
    printf("  speedup bpath vs dijkstra: %.2fx\n",
           med[E_DIJKSTRA] / med[E_bpath]);
  }
  if (ran[E_DIJKSTRA] && ran[E_RADIX] && med[E_RADIX] > 0.0) {
    printf("  speedup radix2 vs dijkstra: %.2fx\n",
           med[E_DIJKSTRA] / med[E_RADIX]);
  }

  free(times);
  free(dref);
  free(d);
  free(pr);
  free(pref);
}

int main(int argc, char **argv) {
  int reps = 3;
  int nsizes = 5;
  int run_duan7 = 1;
  node_t sizes[] = {1000, 10000, 100000, 1000000, 10000000};

  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--reps") == 0 && i + 1 < argc)
      reps = atoi(argv[++i]);
    else if (strcmp(argv[i], "--sizes") == 0 && i + 1 < argc)
      nsizes = atoi(argv[++i]);
    else if (strcmp(argv[i], "--no-duan7") == 0)
      run_duan7 = 0;
  }
  if (nsizes < 1)
    nsizes = 1;
  if (nsizes > 5)
    nsizes = 5;
  if (reps < 1)
    reps = 1;

  RadixWS *rws = NULL;

  printf("# bpath (Dial + Base-16 IEEE-754 Radix fallback) vs dijkstra vs "
         "radix2 vs duan7\n");
  printf("# reps=%d, times in milliseconds (median of reps)\n", reps);

  const weight_regime regimes[4] = {W_INT, W_REAL_UNIFORM, W_REAL_EXP,
                                    W_REAL_TINY};
  for (int ri = 0; ri < 4; ri++) {
    int bit_exact_dd =
        (regimes[ri] == W_REAL_EXP || regimes[ri] == W_REAL_TINY);
    for (int si = 0; si < nsizes; si++) {
      node_t n = sizes[si];
      rng_state = UINT64_C(0x243F6A8885A308D3) ^
                  ((uint64_t)(ri + 1) * UINT64_C(0x9E3779B97F4A7C15)) ^
                  (uint64_t)n;
      CSRGraph g = build_const_deg(n, 2, regimes[ri]);
      node_t src = dmmsy_source_with_arcs(&g);
      printf("\nregime=%s deg=2 n=%u m=%u\n", regime_name(regimes[ri]),
             (unsigned)g.n, (unsigned)g.m);
      bench_graph(&g, src, reps, run_duan7, bit_exact_dd, &rws);
      free_graph(&g);
    }
  }

  // Random graphs (m = 5n) at larger sizes to compare bpath, radix2,
  // dijkstra.
  const node_t rand_sizes[2] = {100000, 1000000};
  const int rand_lim = (nsizes >= 4) ? 2 : (nsizes == 3 ? 1 : 0);
  for (int ri = 1; ri <= 3; ri++) {
    int bit_exact_dd =
        (regimes[ri] == W_REAL_EXP || regimes[ri] == W_REAL_TINY);
    for (int si = 0; si < rand_lim; si++) {
      node_t n = rand_sizes[si];
      rng_state = 0x517CC1B727220A95ull ^ ((uint64_t)ri << 32) ^ (uint64_t)n;
      CSRGraph g = build_const_deg(n, 5, regimes[ri]);
      node_t src = dmmsy_source_with_arcs(&g);
      printf("\nregime=%s deg=5 n=%u m=%u\n", regime_name(regimes[ri]),
             (unsigned)g.n, (unsigned)g.m);
      bench_graph(&g, src, reps, 0, bit_exact_dd, &rws);
      free_graph(&g);
    }
  }

  radix_ws_free(rws);
  dmmsy_workspace_thread_release();
  return 0;
}
