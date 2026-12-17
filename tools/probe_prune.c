// Comparative column for the prepared prune tier: the same bounded
// multi-source call with the valve closed and open.
//
//   gcc -O2 -DNDEBUG tools/probe_prune.c src/common.c src/dijkstra.c
//       src/dmmsy_opt.c src/dmmsy_res.c src/dmmsy_bound.c src/bpath_dial.c
//       src/duan7.c src/bpath.c src/workspace.c
//       -I include -o build/probe_prune -lm
//   ./build/probe_prune <n> <seeds> <reps>
//
// The source list is CMakeLists.txt's DMMSY_SOURCES, in the same order.
//
// One graph (random_graph(n, 5n, w in [0,100)), one seed set, one sweep over
// budgets; per row the fastest of <reps> calls through bmsp_bpath with
// bpath_set_prune(DMMSY_PRUNE_OFF) and again with DMMSY_PRUNE_ON. The last
// column is the tier's own counter, reset before each mode so it reports one
// run: expansions the prepared min-out-arc bound dropped. The counters are
// cumulative per thread, which is why the reset is there -- without it the
// column reports the whole process and the budgets read alike.
//
// What the tier is: a discard-only skip in the phase expand loop, gated to
// bounded phases. The B=inf row is the control -- it must show zero skips and
// no measurable difference, because the tier is not on that path at all.
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 199309L
#endif
#include "../include/common.h"
#include <stdio.h>
#include <stdlib.h>

// The clock. Windows has no clock_gettime, so the probe used to be a Linux
// tool only -- which is why it was never a target in CMakeLists.txt and the
// table it produces could not be rebuilt from the tree. The pattern is
// tools/probe_duan7.c's.
#ifdef _WIN32
#include <windows.h>
static double now_ms(void) {
  LARGE_INTEGER f, c;
  QueryPerformanceFrequency(&f);
  QueryPerformanceCounter(&c);
  return (double)c.QuadPart / (double)f.QuadPart * 1e3;
}
#else
#include <time.h>
static double now_ms(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec * 1e3 + (double)ts.tv_nsec / 1e6;
}
#endif

int main(int argc, char **argv) {
  node_t n = (argc > 1) ? (node_t)atoll(argv[1]) : 100000;
  int seeds = (argc > 2) ? atoi(argv[2]) : 64;
  int reps = (argc > 3) ? atoi(argv[3]) : 9;

  srand(1234);
  CSRGraph g = random_graph(n, (node_t)(5 * (uint64_t)n), 100.0);
  node_t *s = (node_t *)xmalloc(sizeof(node_t) * (size_t)seeds);
  weight_t *sd = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)seeds);
  for (int i = 0; i < seeds; i++) {
    s[i] = (node_t)(((uint64_t)i * 2654435761u) % (uint64_t)n);
    sd[i] = 0.0;
  }
  weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * n);
  node_t *pr = (node_t *)xmalloc(sizeof(node_t) * n);
  const weight_t budgets[] = {25.0, 50.0, 100.0, 250.0, 500.0, 1000.0, 0.0};
  const char *bname[] = {"25", "50", "100", "250", "500", "1000", "inf"};
  const int nb = (int)(sizeof(budgets) / sizeof(budgets[0]));

  printf("n=%llu m=%llu seeds=%d, fastest of %d calls (ms)\n",
         (unsigned long long)g.n, (unsigned long long)g.m, seeds, reps);
  printf("%-6s %12s %12s %8s %10s\n", "B", "prune OFF", "prune ON", "speedup",
         "skips");
  for (int b = 0; b < nb; b++) {
    double best[2] = {1e30, 1e30};
    uint64_t skips = 0;
    int calls = 0;
    for (int mode = 0; mode < 2; mode++) {
      bpath_set_prune(mode);
      bpath_composition_reset(); // the counters are cumulative per thread
      for (int r = 0; r < reps; r++) {
        for (node_t i = 0; i < n; i++) {
          d[i] = WEIGHT_MAX;
          pr[i] = NODE_MAX;
        }
        for (int i = 0; i < seeds; i++)
          d[s[i]] = sd[i];
        double t0 = now_ms();
        if (bmsp_bpath(&g, s, sd, (node_t)seeds, budgets[b], d, pr) !=
            DMMSY_OK) {
          fprintf(stderr, "bmsp_bpath returned a status\n");
          return 1;
        }
        double dt = now_ms() - t0;
        if (dt < best[mode])
          best[mode] = dt;
        if (mode == 1) {
          CompositionStats cs;
          bpath_composition_stats(&cs);
          skips = cs.prune_expand_skips;
          calls = r + 1;
        }
      }
    }
    bpath_set_prune(DMMSY_PRUNE_OFF);
    printf("%-6s %12.3f %12.3f %7.2fx %10llu\n", bname[b], best[0], best[1],
           best[0] / best[1],
           (unsigned long long)(skips / (uint64_t)(calls ? calls : 1)));
  }
  free(s);
  free(sd);
  free(d);
  free(pr);
  free_graph(&g);
  return 0;
}
