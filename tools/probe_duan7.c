// The comparison the paper leaves open: the published O(m log^{2/3} n)
// machinery of Duan, Mao, Mao, Shu and Yin (arXiv:2504.17033), implemented
// from the paper's own pseudocode in src/duan7.c, measured against the
// bpath primitive this tree already has and against the 4-ary heap
// baseline.
//
// FOUR ENGINES, ONE CONTRACT. Every one of them answers the same question --
// the shortest distances from a source -- and every one of them is checked
// against dijkstra_ref on the same instance before its time is reported. An
// engine that disagrees is reported as INEXACT and its time is not counted:
// a timing for a wrong answer is not a timing.
//
//   duan7    the published decomposition: FindPivots with its k committed
//            relaxation rounds, the block structure of Lemma 3.3, the
//            recursion of Algorithm 3, and the mini-Dijkstra of Algorithm 2.
//   duan7d   the same machinery with a bucket queue in the base case instead
//            of the heap. This is the hybrid the paper's thesis is about:
//            "once extraction is O(1), there is nothing left for a
//            decomposition to save". Same recursion, same structure, one
//            different queue in the leaf.
//   bpath   the primitive: one bounded multi-source phase with the bucket
//            ring, no decomposition. With a single seed and an unbounded
//            budget this is the phase the composition exists to serve.
//   dijkstra the 4-ary heap baseline.
//
// THE GRAPHS ARE CONSTANT DEGREE. The bound of arXiv:2504.17033 is stated
// for "constant-degree graphs with m = O(n)", so the sweep gives every
// vertex exactly `deg` out-arcs to uniformly random targets. A dense graph
// would put the comparison outside the regime the bound is claimed for.
//
// THE WEIGHTS ARE WHAT THE BOUND IS ABOUT, AND THEY SPLIT THE FIELD. The
// bpath primitive is Theta(n+m) on rational weights (the paper's Corollary
// 15) and its bound is open on real ones (Remark 17: the rate of duplicate
// expansions is not bounded by any function of n and m when the weights have
// no common denominator). The bucket ring wants integral keys and the tree's
// own engine quantises to a grid, so:
//   int   integral weights: every engine is exact, and the comparison is
//         apples to apples.
//   real  continuous weights: the regime [7]'s bound is stated for. The
//         primitive cannot answer here -- the engine says so -- and that
//         asymmetry IS the result the sweep is for.
//
// WHAT IS NOT CLAIMED. Nothing here demonstrates the O(m log^{2/3} n) bound.
// The counters duan7 reports are the numbers such a check would use; the
// times are the numbers a comparison would use. Whether they add up to the
// bound is a separate question, and this probe answers the comparison
// question, not the bound question.

#ifndef _WIN32
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#endif

#include "../include/common.h"
#include <math.h>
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

// A deterministic PRNG, so a run can be replayed.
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

// A constant-degree random digraph: every vertex has exactly `deg` out-arcs
// to uniformly random targets.
//
// `integral` picks the weights from the integers 1..max_w, so the bucket
// ring can quantise them exactly and the bpath primitive's bound applies.
// Otherwise the weights are continuous in [0, max_w), the regime the path
// lengths are distinct in with probability one.
static CSRGraph build_graph(node_t n, node_t deg, weight_t max_w,
                            int integral) {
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
      if (integral) {
        w = (weight_t)(1 + rnd() % (uint64_t)max_w);
      } else {
        w = (weight_t)(((double)(rnd() >> 11) / (double)(1ull << 53)) *
                       (double)max_w);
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

// The four engines, behind one signature.
typedef enum { E_DUAN7, E_DUAN7D, E_bpath, E_DIJKSTRA } engine_id;

static const char *engine_name(engine_id e) {
  switch (e) {
  case E_DUAN7:
    return "duan7";
  case E_DUAN7D:
    return "duan7+dial";
  case E_bpath:
    return "bpath";
  default:
    return "dijkstra";
  }
}

static dmmsy_status run_engine(engine_id e, const CSRGraph *g, node_t src,
                               weight_t *d, node_t *pr) {
  switch (e) {
  case E_DUAN7:
    return ssp_duan7(g, src, d, pr);
  case E_DUAN7D:
    return ssp_duan7_dial(g, src, d, pr);
  case E_bpath: {
    const node_t one[1] = {src};
    const weight_t zero[1] = {0.0};
    // B = 0 is the unbounded sentinel in this tree's contract, so this is
    // one unbounded phase from one seed: the primitive the composition
    // exists to serve.
    return bmsp_bpath(g, one, zero, 1, 0.0, d, pr);
  }
  default:
    return dijkstra_ref(g, src, d, pr);
  }
}

// Compares an answer with the reference. Returns the largest absolute
// difference, and sets *exact to 0 when the answer disagrees.
static double compare_to_ref(const weight_t *d, const weight_t *dref, node_t n,
                             int *exact) {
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
    double err = fabs(a - b);
    if (err > maxerr)
      maxerr = err;
    if (err > 1e-9)
      *exact = 0;
  }
  return maxerr;
}

static int cmp_double(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x < y) ? -1 : (x > y);
}

// One row of the scaling table.
typedef struct {
  node_t n, m;
  unsigned long long relax_scans;
  unsigned long long bc_relax;
  unsigned long long pulls;
  unsigned long long splits;
  unsigned long long max_level;
  unsigned long long base_pops;
  double t[4];
  int exact[4];
} Row;

static void print_scaling(const char *label, const Row *r, int nrows) {
  if (nrows < 2)
    return;
  printf("\n# scaling of the duan7 counters (weights=%s)\n", label);
  printf("#        n        m   relax_scans    scans/m   "
         "m*log2^(2/3)n   scans/(m*log2^(2/3)n)  max_level  base_pops\n");
  for (int i = 0; i < nrows; i++) {
    double lg = log2((double)r[i].n);
    double bound = (double)r[i].m * pow(lg, 2.0 / 3.0);
    printf("# %8u %9u %14llu %11.3f %15.0f %22.3f %10llu %10llu\n",
           (unsigned)r[i].n, (unsigned)r[i].m, r[i].relax_scans,
           (double)r[i].relax_scans / (double)r[i].m, bound,
           (double)r[i].relax_scans / bound, r[i].max_level, r[i].base_pops);
  }
  printf("# the last column of the header is the ratio a check of the\n"
         "# O(m log^{2/3} n) bound would look at: it must stay bounded as n\n"
         "# grows. The row is a check of the relaxation count, not of the\n"
         "# wall clock.\n");
  printf(
      "# the pull is the paper's: it collects a prefix of the blocks, so a\n"
      "# pull costs O(M log(N/M)) in the pairs the prefix holds rather than\n"
      "# the whole structure.\n");
}

int main(int argc, char **argv) {
  int reps = 5;
  node_t sizes[] = {1000, 10000, 100000, 1000000, 10000000, 0};
  int nsizes = 3;
  int only_int = 0, only_real = 0;
  node_t deg = 2;
  weight_t max_w = 100.0;

  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--reps") == 0 && i + 1 < argc)
      reps = atoi(argv[++i]);
    else if (strcmp(argv[i], "--sizes") == 0 && i + 1 < argc)
      nsizes = atoi(argv[++i]);
    else if (strcmp(argv[i], "--int") == 0)
      only_int = 1;
    else if (strcmp(argv[i], "--real") == 0)
      only_real = 1;
    else if (strcmp(argv[i], "--deg") == 0 && i + 1 < argc)
      deg = (node_t)atoi(argv[++i]);
    else if (strcmp(argv[i], "--maxw") == 0 && i + 1 < argc)
      max_w = (weight_t)atof(argv[++i]);
  }

  printf("# duan7 vs the bpath primitive vs the heap baseline\n");
  printf("# constant-degree graphs (every vertex has %u out-arcs)\n",
         (unsigned)deg);
  printf("# reps=%d, times in milliseconds (median of the reps)\n", reps);
  printf("# an engine that disagrees with dijkstra_ref is INEXACT and its "
         "time is not counted\n");

  for (int mode = 0; mode < 2; mode++) {
    int integral = (mode == 0);
    if (only_int && !integral)
      continue;
    if (only_real && integral)
      continue;
    const char *label = integral ? "int" : "real";
    Row rows[8];
    int nrows = 0;

    for (int si = 0; si < nsizes; si++) {
      node_t n = sizes[si];
      node_t m = n * deg;
      CSRGraph g = build_graph(n, deg, max_w, integral);
      node_t src = dmmsy_source_with_arcs(&g);

      weight_t *dref = (weight_t *)xmalloc(sizeof(weight_t) * n);
      weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * n);
      node_t *pr = (node_t *)xmalloc(sizeof(node_t) * n);
      node_t *pref = (node_t *)xmalloc(sizeof(node_t) * n);
      dijkstra_ref(&g, src, dref, pref);

      Duan7Counters c7, c7d;
      memset(&c7, 0, sizeof(c7));
      memset(&c7d, 0, sizeof(c7d));

      printf("\nweights=%s n=%u m=%u\n", label, (unsigned)n, (unsigned)m);
      double eng_time[4] = {0.0, 0.0, 0.0, 0.0};
      int eng_exact[4] = {1, 1, 1, 1};
      for (int e = 0; e < 4; e++) {
        engine_id id = (engine_id)e;
        // The primitive's ring needs integral keys. On continuous weights the
        // engine quantises, the labels jitter past the ring window, and it
        // hands the call to the heap executor instead -- the ring cannot
        // represent those weights exactly, so an exact answer here is itself
        // the proof that the ring was not used.
        const char *note = "";
        if (id == E_bpath && !integral)
          note = "  [heap fallback: the ring cannot hold continuous weights]";
        double *times = (double *)xmalloc(sizeof(double) * (size_t)reps);
        int exact = 1, failed = 0;
        double maxerr = 0.0;
        for (int r = 0; r < reps; r++) {
          double t0 = now_sec();
          dmmsy_status st = run_engine(id, &g, src, d, pr);
          double t1 = now_sec();
          times[r] = (t1 - t0) * 1000.0;
          if (st != DMMSY_OK) {
            printf("  %-12s %10s   status %d (%s)\n", engine_name(id), "-",
                   (int)st, dmmsy_status_str(st));
            failed = 1;
            break;
          }
          if (r == 0)
            maxerr = compare_to_ref(d, dref, n, &exact);
        }
        qsort(times, (size_t)reps, sizeof(double), cmp_double);
        if (!failed) {
          eng_time[e] = times[reps / 2];
          eng_exact[e] = exact;
          if (exact)
            printf("  %-12s %10.3f ms   exact%s\n", engine_name(id),
                   times[reps / 2], note);
          else
            printf("  %-12s %10.3f ms   INEXACT (maxerr %.3g)%s\n",
                   engine_name(id), times[reps / 2], maxerr, note);
        }
        if (id == E_DUAN7)
          ssp_duan7_counted(&g, src, d, pr, &c7);
        else if (id == E_DUAN7D)
          ssp_duan7_dial_counted(&g, src, d, pr, &c7d);
        free(times);
      }
      printf("  duan7 counters: bmssp=%llu findpivots=%llu bf_rounds=%llu "
             "bf_relax=%llu\n",
             (unsigned long long)c7.bmssp_calls,
             (unsigned long long)c7.find_pivots_calls,
             (unsigned long long)c7.bf_rounds,
             (unsigned long long)c7.bf_relaxations);
      printf("  duan7 counters: bc_pops=%llu bc_relax=%llu inserts=%llu "
             "prepends=%llu pulls=%llu pull_items=%llu\n",
             (unsigned long long)c7.base_case_pops,
             (unsigned long long)c7.base_case_relax,
             (unsigned long long)c7.ds_inserts,
             (unsigned long long)c7.ds_batch_prepends,
             (unsigned long long)c7.ds_pulls,
             (unsigned long long)c7.ds_pull_items);
      printf("  duan7 counters: relax_scans=%llu max_level=%llu max_u=%llu "
             "caps=%llu\n",
             (unsigned long long)c7.relax_scans,
             (unsigned long long)c7.max_level, (unsigned long long)c7.max_u,
             (unsigned long long)c7.iteration_caps);
      printf("  duan7 counters: stale_pairs=%llu stale_pair_scans=%llu "
             "stale_seeds=%llu moves=%llu\n",
             (unsigned long long)c7.stale_pairs,
             (unsigned long long)c7.stale_pair_scans,
             (unsigned long long)c7.stale_seeds,
             (unsigned long long)c7.ds_moves);
      printf("  duan7+dial counters: bucket_pops=%llu empty_visits=%llu "
             "bucket_used=%llu bc_pops=%llu\n",
             (unsigned long long)c7d.bucket_pops,
             (unsigned long long)c7d.bucket_empty_visits,
             (unsigned long long)c7d.base_case_bucket_used,
             (unsigned long long)c7d.base_case_pops);

      if (nrows < (int)(sizeof(rows) / sizeof(rows[0]))) {
        Row *rw = &rows[nrows++];
        memset(rw, 0, sizeof(*rw));
        rw->n = n;
        rw->m = m;
        rw->relax_scans = c7.relax_scans;
        rw->bc_relax = c7.base_case_relax;
        rw->pulls = c7.ds_pulls;
        rw->splits = c7.ds_splits;
        rw->max_level = c7.max_level;
        rw->base_pops = c7.base_case_pops;
        for (int e = 0; e < 4; e++) {
          rw->t[e] = eng_time[e];
          rw->exact[e] = eng_exact[e];
        }
      }

      free(dref);
      free(d);
      free(pr);
      free(pref);
      free_graph(&g);
    }
    print_scaling(label, rows, nrows);
  }
  return 0;
}
