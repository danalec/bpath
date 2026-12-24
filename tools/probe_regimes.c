// Does the decomposition ever beat its own base case?
//
// probe_composition.c measures the composition against a heap baseline on
// thirteen bounded multi-source workloads and shows it winning every one
// of them. It does not answer the other question, which is whether the
// decomposition buys anything over running one bounded phase -- and on
// every workload it carries the composition is still 1.7-1.9x behind that
// phase (PERFORMANCE.md section 9.4).
//
// The mechanism is measured in section 9.5: the recursion's leaf phase
// writes estimates, not exact labels, and the root phase then redoes them,
// so the total is two passes over a ball one pass answers. That reasoning
// predicts the overhead is a function of the recursion alone and cannot go
// below 1. This rig tests the prediction rather than assuming it, by
// sweeping the axes the decomposition could plausibly win on:
//
//   - |S| from below the sampler's k to far above it, which is what turns
//     the recursion on and deepens it. Below k the recursion never runs,
//     so the composition IS the base case and the ratio must be exactly 1;
//     that row is the rig's control.
//   - graph density, since a phase scans every arc it reaches and denser
//     graphs give the sub-problems more to avoid
//   - graph shape: a long chain against a random graph
//   - a finite budget, which truncates the ball and is the one case where
//     a sub-problem could in principle cover a strict subset of it
//
// Two engines, seven rounds with two warmups, median and IQR, cache flush
// before each. Every workload is verified: the two engines must agree with
// each other exactly before either is timed, so a ratio below 1 can never
// be the composition answering a different question.
#define _POSIX_C_SOURCE 200809L

#include "../include/common.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifdef _WIN32
#include <windows.h>
#endif

static double qpc_sec(void) {
#ifdef _WIN32
  LARGE_INTEGER freq, counter;
  QueryPerformanceFrequency(&freq);
  QueryPerformanceCounter(&counter);
  return (double)counter.QuadPart / (double)freq.QuadPart;
#else
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
#endif
}

static unsigned char *g_flush_buf;
static size_t g_flush_bytes = 256u << 20;

static void flush_cache(void) {
  if (!g_flush_buf)
    return;
  for (size_t i = 0; i < g_flush_bytes; i += 64)
    g_flush_buf[i] = (unsigned char)(g_flush_buf[i] + 1);
}

static int cmp_double(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

// A unit-weight chain: the extreme diameter case, where the distance span
// the queue has to bridge is as large as it can be.
static CSRGraph chain_graph(node_t n, weight_t w) {
  CSRGraph g;
  g.n = n;
  g.m = (n > 1) ? (n - 1) : 0;
  g.offset = (node_t *)xmalloc(sizeof(node_t) * (n + 1));
  g.edges = (Edge *)xmalloc(sizeof(Edge) * (g.m ? g.m : 1));
  for (node_t i = 0; i < n; i++)
    g.offset[i] = i - 1 + 1;
  g.offset[n] = g.m;
  for (node_t i = 0; i < g.m; i++) {
    g.edges[i].v = i + 1;
    g.edges[i].w = w;
  }
  g.mean_weight = w;
  return g;
}

typedef enum { ENG_SINGLE, ENG_COMPO } Engine;

static void engine_run(Engine e, CSRGraph *g, const node_t *src,
                       const weight_t *sd, node_t len, weight_t B, weight_t *d,
                       node_t *pr) {
  if (e == ENG_COMPO) {
    bpath_set_pivot_mode(0);
    bpath_set_phase_placement(DMMSY_PHASE_LEAVES_AND_ROOT);
  } else {
    bpath_set_pivot_mode(2); // recursion off: one bounded phase
  }
  bmsp_bpath(g, src, sd, len, B, d, pr);
}

int main(int argc, char **argv) {
  (void)argc;
  (void)argv;
  srand(20261014);
#ifdef _WIN32
  SetPriorityClass(GetCurrentProcess(), HIGH_PRIORITY_CLASS);
  SetThreadAffinityMask(GetCurrentThread(), 1);
#endif
  g_flush_buf = (unsigned char *)xmalloc(g_flush_bytes);
  if (g_flush_buf)
    memset(g_flush_buf, 0, g_flush_bytes);

  printf("bpath regime probe: does the decomposition ever beat one phase?\n");
  printf("ms median +- iqr over 7 rounds, cache flush before each; "
         "ratio = compo / single\n");
  printf("depth is the recursion's high-water mark; depth 1 means the "
         "recursion never ran\n\n");
  printf("%-16s %-8s %-6s %-6s | %-17s | %-17s | %6s | %5s\n", "regime", "n",
         "|S|", "B", "single", "compo", "ratio", "depth");

  double best = 1e30;
  double control_ratio = 0.0;
  char best_desc[128] = "";

  struct {
    const char *what;
    weight_t B, maxw;
    node_t n, len, m;
    int chain;
  } cases[] = {
      // |S| sweep. The sampler's k is max(4, floor(log2^(1/3) n)), which at
      // n = 30000 is 4, so |S| = 4 is the control row: no recursion, ratio
      // exactly 1. Everything above it deepens the recursion.
      {"seeds", 0.0, 100.0, 30000, 4, 0, 0},
      {"seeds", 0.0, 100.0, 30000, 8, 0, 0},
      {"seeds", 0.0, 100.0, 30000, 16, 0, 0},
      {"seeds", 0.0, 100.0, 30000, 32, 0, 0},
      {"seeds", 0.0, 100.0, 30000, 64, 0, 0},
      {"seeds", 0.0, 100.0, 30000, 128, 0, 0},
      {"seeds", 0.0, 100.0, 30000, 256, 0, 0},
      {"seeds", 0.0, 100.0, 30000, 512, 0, 0},
      {"seeds", 0.0, 100.0, 30000, 1024, 0, 0},
      {"seeds", 0.0, 100.0, 30000, 2048, 0, 0},
      // density
      {"sparse", 0.0, 100.0, 30000, 128, 2, 0},
      {"dense", 0.0, 100.0, 30000, 128, 20, 0},
      // shape
      {"chain", 0.0, 1.0, 30000, 128, 0, 1},
      // finite budget: the one case where a sub-problem could cover a
      // strict subset of the ball
      {"budget", 300.0, 100.0, 30000, 128, 0, 0},
      {"budget", 300.0, 100.0, 30000, 512, 0, 0},
      // and the size axis at the source count where the overhead was worst
      {"size", 0.0, 100.0, 10000, 256, 0, 0},
      {"size", 0.0, 100.0, 100000, 256, 0, 0},
  };
  const int ncases = (int)(sizeof(cases) / sizeof(cases[0]));

  for (int c = 0; c < ncases; c++) {
    node_t n = cases[c].n;
    node_t len = cases[c].len;
    weight_t B = cases[c].B;
    CSRGraph g = cases[c].chain
                     ? chain_graph(n, 1.0)
                     : random_graph(n, cases[c].m ? cases[c].m * n : 5 * n,
                                    cases[c].maxw);
    node_t *src = (node_t *)xmalloc(sizeof(node_t) * len);
    weight_t *sd = (weight_t *)xmalloc(sizeof(weight_t) * len);
    for (node_t i = 0; i < len; i++) {
      src[i] = (node_t)rand() % n;
      for (node_t j = 0; j < i; j++)
        if (src[j] == src[i]) {
          i--;
          break;
        }
      sd[i] = 0.0;
    }

    weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * n);
    weight_t *d_chk = (weight_t *)xmalloc(sizeof(weight_t) * n);
    node_t *pr = (node_t *)xmalloc(sizeof(node_t) * n);

    double med[2], iqr[2];
    for (int e = 0; e < 2; e++) {
      Engine eng = (Engine)e;
      engine_run(eng, &g, src, sd, len, B, d, pr);
      if (e == 0) {
        memcpy(d_chk, d, sizeof(weight_t) * n);
      } else {
        for (node_t i = 0; i < n; i++) {
          if (d[i] == WEIGHT_MAX && d_chk[i] == WEIGHT_MAX)
            continue;
          if (d[i] == WEIGHT_MAX || d_chk[i] == WEIGHT_MAX ||
              (d[i] > d_chk[i] + 1e-6) || (d[i] < d_chk[i] - 1e-6)) {
            printf("MISMATCH(%s at %u: %g vs %g)\n", cases[c].what, i, d[i],
                   d_chk[i]);
            exit(1);
          }
        }
      }
      double samples[7];
      for (int r = 0; r < 9; r++) {
        flush_cache();
        double t0 = qpc_sec();
        engine_run(eng, &g, src, sd, len, B, d, pr);
        double t1 = qpc_sec();
        if (r >= 2)
          samples[r - 2] = (t1 - t0) * 1000.0;
      }
      qsort(samples, 7, sizeof(double), cmp_double);
      med[e] = samples[3];
      iqr[e] = samples[5] - samples[1];
    }

    // The recursion's high-water mark, read after the composition ran.
    CompositionStats cs;
    bpath_composition_reset();
    engine_run(ENG_COMPO, &g, src, sd, len, B, d, pr);
    bpath_composition_stats(&cs);

    double ratio = med[ENG_COMPO] / med[ENG_SINGLE];
    // depth 1 means the recursion never entered: both engines ran one
    // bounded phase and nothing else, which makes that row the control.
    if (cs.max_depth <= 1)
      control_ratio = ratio;
    printf("%-16s %-8u %-6u %-6.0f | %8.3f +-%-6.3f | %8.3f +-%-6.3f | "
           "%6.3f | %5llu\n",
           cases[c].what, n, len, (double)B, med[ENG_SINGLE], iqr[ENG_SINGLE],
           med[ENG_COMPO], iqr[ENG_COMPO], ratio,
           (unsigned long long)cs.max_depth);

    if (ratio < best) {
      best = ratio;
      snprintf(best_desc, sizeof(best_desc), "%s n=%u |S|=%u B=%.0f",
               cases[c].what, n, len, (double)B);
    }

    free(d);
    free(d_chk);
    free(pr);
    free(src);
    free(sd);
    free_graph(&g);
  }

  printf("\nlowest ratio: %.3f at %s\n", best, best_desc);
  printf("ratio < 1 anywhere would mean the decomposition beats one phase.\n");

  // The control row is the rig's own sanity check, not a result: at |S| = 4
  // the recursion never runs and both engines execute the identical code
  // path, so its ratio has to be 1 within noise. A control outside that band
  // means the rig is comparing something other than what it claims.
  if (control_ratio < 0.90 || control_ratio > 1.10) {
    printf("FAIL: control row (|S| = 4, no recursion) measured %.3f, "
           "expected 1.00 within noise -- the rig is broken\n",
           control_ratio);
    free(g_flush_buf);
    return 1;
  }
  printf("control row (|S| = 4, no recursion): %.3f -- both engines run the "
         "same code path there, so this is the rig checking itself\n",
         control_ratio);
  free(g_flush_buf);
  return 0;
}
