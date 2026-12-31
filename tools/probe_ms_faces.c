// The three multi-source faces, side by side.
//
// probe_regimes.c asks whether the decomposition ever beats one bounded
// phase. This rig asks the other question the new entry points make
// askable: given the SAME decomposition and the SAME contract, what does
// the choice of Phase buy? Three engines run the B-bounded multi-source
// problem from a seeded set:
//
//   dial  -- bmsp_bpath,          phases on the exact bucket ring
//   duan  -- bmsp_duan,            phases on a 4-ary heap
//   res   -- bmsp_duan_research,   phases on the sibling heap variant
//
// All three must answer IDENTICALLY before any of them is timed -- the
// agreement check is this rig's integrity check, the analogue of the
// control row in probe_regimes.c (there the two engines share a code path
// at |S| = k; here they never do, so exact output agreement is what the
// rig gets to hold on to). Seven rounds with two warmups, cache flush
// before each, median and IQR, process pinned and raised.
//
// What the columns mean: `dial/duan` is the time ratio of the heap phase
// to the bucket phase on the same decomposition. The recursion above the
// seam is shared verbatim; the depth column (read from the composition
// trace after a fresh dial run) says how deep it went.
//
//   gcc -O2 tools/probe_ms_faces.c src/common.c src/workspace.c
//       src/dijkstra.c src/dmmsy_opt.c src/dmmsy_res.c src/bpath_dial.c
//       -I include -o build/probe_ms_faces.exe
//   build/probe_ms_faces.exe
//
// The published table is the run retained as results/runs/probe_ms_faces.txt.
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
  return (double)ts.tv_sec + (double)ts.tv_nsec / 1e9;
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
    g.offset[i] = i;
  g.offset[n] = g.m;
  for (node_t i = 0; i < g.m; i++) {
    g.edges[i].v = i + 1;
    g.edges[i].w = w;
  }
  g.mean_weight = w;
  return g;
}

typedef enum { ENG_DIAL, ENG_DUAN, ENG_RES, ENG_COUNT } Engine;

static const char *engine_name(Engine e) {
  static const char *names[ENG_COUNT] = {"dial", "duan", "res "};
  return names[e];
}

static void engine_run(Engine e, CSRGraph *g, const node_t *src,
                       const weight_t *sd, node_t len, weight_t B, weight_t *d,
                       node_t *pr) {
  dmmsy_status st;
  switch (e) {
  case ENG_DIAL:
    st = bmsp_bpath(g, src, sd, len, B, d, pr);
    break;
  case ENG_DUAN:
    st = bmsp_duan(g, src, sd, len, B, d, pr);
    break;
  default:
    st = bmsp_duan_research(g, src, sd, len, B, d, pr);
    break;
  }
  if (st != DMMSY_OK) {
    fprintf(stderr, "%s failed: %s (status %d)\n", engine_name(e),
            dmmsy_status_str(st), (int)st);
    exit(1);
  }
}

int main(void) {
  srand(20261015);
  // The production default (AUTO) collapses the bucket face to its base
  // case -- the regime test of PERFORMANCE.md 9.5 -- which would compare
  // different decompositions. Pin the recursion on so all three faces run
  // the same one and the only variable left is the Phase executor.
  bpath_set_recursion(DMMSY_RECURSION_ALWAYS);
#ifdef _WIN32
  SetPriorityClass(GetCurrentProcess(), HIGH_PRIORITY_CLASS);
  SetThreadAffinityMask(GetCurrentThread(), 1);
#endif
  g_flush_buf = (unsigned char *)xmalloc(g_flush_bytes);
  if (g_flush_buf)
    memset(g_flush_buf, 0, g_flush_bytes);

  printf("bpath multi-source faces: what does the choice of Phase buy?\n");
  printf("ms median +- iqr over 7 rounds, cache flush before each\n");
  printf("ratio = engine / dial on the same decomposition; depth is the "
         "recursion's high-water mark\n");
  printf("every workload is checked for exact output agreement across all "
         "three faces before timing\n\n");
  printf("%-10s %-8s %-6s %-6s | %-15s | %-15s | %-15s | %6s | %6s | %5s\n",
         "regime", "n", "|S|", "B", "dial", "duan", "res", "duan/d", "res/d",
         "depth");

  struct {
    const char *what;
    weight_t B, maxw;
    node_t n, len, m;
    int chain;
  } cases[] = {
      // |S| against the sampler's k = max(4, floor(log2^(1/3) n)), which is
      // 4 at n = 30000: below it the recursion never enters, above it the
      // recursion deepens and the phases below multiply.
      {"seeds", 0.0, 100.0, 30000, 4, 0, 0},
      {"seeds", 0.0, 100.0, 30000, 16, 0, 0},
      {"seeds", 0.0, 100.0, 30000, 128, 0, 0},
      {"seeds", 0.0, 100.0, 30000, 1024, 0, 0},
      // the same with a finite budget, which truncates the ball every
      // phase scans
      {"budget", 300.0, 100.0, 30000, 16, 0, 0},
      {"budget", 300.0, 100.0, 30000, 128, 0, 0},
      {"budget", 300.0, 100.0, 30000, 1024, 0, 0},
      // density and shape
      {"sparse", 0.0, 100.0, 30000, 128, 2, 0},
      {"dense", 0.0, 100.0, 30000, 128, 20, 0},
      {"chain", 0.0, 1.0, 30000, 128, 0, 1},
      // and the size axis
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

    double med[ENG_COUNT], iqr[ENG_COUNT];
    for (int e = 0; e < ENG_COUNT; e++) {
      engine_run((Engine)e, &g, src, sd, len, B, d, pr);
      if (e == 0) {
        memcpy(d_chk, d, sizeof(weight_t) * n);
      } else {
        for (node_t i = 0; i < n; i++) {
          if (d[i] == WEIGHT_MAX && d_chk[i] == WEIGHT_MAX)
            continue;
          if (d[i] == WEIGHT_MAX || d_chk[i] == WEIGHT_MAX ||
              (d[i] > d_chk[i] + 1e-6) || (d[i] < d_chk[i] - 1e-6)) {
            printf("MISMATCH(%s at %u: %s %g vs dial %g)\n", cases[c].what, i,
                   engine_name((Engine)e), (double)d[i], (double)d_chk[i]);
            exit(1);
          }
        }
      }
      double samples[7];
      for (int r = 0; r < 9; r++) {
        flush_cache();
        double t0 = qpc_sec();
        engine_run((Engine)e, &g, src, sd, len, B, d, pr);
        double t1 = qpc_sec();
        if (r >= 2)
          samples[r - 2] = (t1 - t0) * 1000.0;
      }
      qsort(samples, 7, sizeof(double), cmp_double);
      med[e] = samples[3];
      iqr[e] = samples[5] - samples[1];
    }

    // The recursion's high-water mark, read after a fresh dial run.
    CompositionStats cs;
    bpath_composition_reset();
    engine_run(ENG_DIAL, &g, src, sd, len, B, d, pr);
    bpath_composition_stats(&cs);

    printf("%-10s %-8u %-6u %-6.0f | %7.3f +-%-5.3f | %7.3f +-%-5.3f | "
           "%7.3f +-%-5.3f | %6.3f | %6.3f | %5llu\n",
           cases[c].what, n, len, (double)B, med[ENG_DIAL], iqr[ENG_DIAL],
           med[ENG_DUAN], iqr[ENG_DUAN], med[ENG_RES], iqr[ENG_RES],
           med[ENG_DUAN] / med[ENG_DIAL], med[ENG_RES] / med[ENG_DIAL],
           (unsigned long long)cs.max_depth);

    free(d);
    free(d_chk);
    free(pr);
    free(src);
    free(sd);
    free_graph(&g);
  }

  printf("\nagreement: all three faces answered identically on every "
         "workload.\n");
  printf("ratio < 1 anywhere would mean a heap phase beats the bucket phase "
         "on the same decomposition.\n");
  return 0;
}
