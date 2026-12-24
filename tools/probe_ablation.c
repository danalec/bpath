// probe_ablation.c -- Reproducible compile-time ablation rig for bpath's
// Dial bucket ring (src/bpath_dial.c).
//
// Builds cleanly against any combination of:
//   default       : DIAL_CAP_RING_TO_N=1, two-level occupancy bitmap
//   nocap         : -DDIAL_CAP_RING_TO_N=0 (disables Theta(n) ring sizing)
//   linear        : -DDIAL_LINEAR_CURSOR (disables two-level bitmap cursor)
//   linear_nocap  : -DDIAL_LINEAR_CURSOR -DDIAL_CAP_RING_TO_N=0
//
// Measures median wall-clock time (ms) over --reps trials after 1 warmup on
// m = 5n uniform real [0, 100) directed graphs (same generator/seed stream as
// benchmark.c), checking distance parity with dijkstra_ref_ws before timing.

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif

#include "../include/common.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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
#include <time.h>
static double now_ms(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec * 1e3 + (double)ts.tv_nsec * 1e-6;
}
#endif

static const char *build_variant(void) {
#if defined(DIAL_LINEAR_CURSOR) && defined(DIAL_CAP_RING_TO_N) &&              \
    (DIAL_CAP_RING_TO_N == 0)
  return "linear_nocap";
#elif defined(DIAL_LINEAR_CURSOR)
  return "linear";
#elif defined(DIAL_CAP_RING_TO_N) && (DIAL_CAP_RING_TO_N == 0)
  return "nocap";
#else
  return "default";
#endif
}

static int cmp_dbl(const void *a, const void *b) {
  double da = *(const double *)a;
  double db = *(const double *)b;
  return (da > db) - (da < db);
}

static void abort_status(const char *who, dmmsy_status st) {
  fprintf(stderr, "FATAL: %s returned %s (%d)\n", who, dmmsy_status_str(st),
          (int)st);
  exit(1);
}

int main(int argc, char **argv) {
  int reps = 5;
  const char *tag = build_variant();
  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--reps") == 0 && i + 1 < argc) {
      int r = atoi(argv[++i]);
      if (r >= 1 && r <= 25)
        reps = r;
    } else if (strcmp(argv[i], "--tag") == 0 && i + 1 < argc) {
      tag = argv[++i];
    }
  }

  static const node_t sizes[5] = {1000u, 10000u, 100000u, 500000u, 1000000u};
  dmmsy_workspace *ws_dij = dmmsy_workspace_create();
  dmmsy_workspace *ws_bp = dmmsy_workspace_create();
  if (!ws_dij || !ws_bp) {
    fprintf(stderr, "FATAL: workspace allocation failed\n");
    dmmsy_workspace_destroy(ws_dij);
    dmmsy_workspace_destroy(ws_bp);
    return 1;
  }

  printf("# probe_ablation variant=%s reps=%d\n", tag, reps);
  printf("%-14s %9s %11s %11s %11s %9s\n", "variant", "n", "m", "dijkstra_ms",
         "bpath_ms", "speedup");

  double t_dij[25];
  double t_bp[25];
  for (size_t si = 0; si < sizeof(sizes) / sizeof(sizes[0]); si++) {
    node_t n = sizes[si];
    node_t m = n * 5u;
    srand(1234u + (unsigned)si);
    CSRGraph g = random_graph(n, m, (weight_t)100.0);
    node_t src = dmmsy_source_with_arcs(&g);

    weight_t *d_dij = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)n);
    weight_t *d_bp = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)n);

    // Warmup + exact distance parity check before timing.
    dmmsy_status st = dijkstra_ref_ws(ws_dij, &g, src, d_dij, NULL);
    if (st != DMMSY_OK)
      abort_status("dijkstra_ref_ws", st);
    st = ssp_bpath_ws(ws_bp, &g, src, d_bp, NULL);
    if (st != DMMSY_OK)
      abort_status("ssp_bpath_ws", st);

    for (node_t v = 0; v < n; v++) {
      int inf_dij = (d_dij[v] >= WEIGHT_MAX * (weight_t)0.5);
      int inf_bp = (d_bp[v] >= WEIGHT_MAX * (weight_t)0.5);
      if (inf_dij != inf_bp) {
        fprintf(stderr, "FATAL: reachability mismatch at n=%u v=%u\n",
                (unsigned)n, (unsigned)v);
        return 1;
      }
      if (!inf_dij) {
        double diff = fabs((double)d_dij[v] - (double)d_bp[v]);
        double tol = 1e-6 * ((double)d_dij[v] > 1.0 ? (double)d_dij[v] : 1.0);
        if (diff > tol) {
          fprintf(stderr,
                  "FATAL: distance mismatch at n=%u v=%u dij=%.9g bp=%.9g\n",
                  (unsigned)n, (unsigned)v, (double)d_dij[v], (double)d_bp[v]);
          return 1;
        }
      }
    }

    for (int r = 0; r < reps; r++) {
      double t0 = now_ms();
      st = dijkstra_ref_ws(ws_dij, &g, src, d_dij, NULL);
      double t1 = now_ms();
      if (st != DMMSY_OK)
        abort_status("dijkstra_ref_ws", st);
      t_dij[r] = t1 - t0;

      t0 = now_ms();
      st = ssp_bpath_ws(ws_bp, &g, src, d_bp, NULL);
      t1 = now_ms();
      if (st != DMMSY_OK)
        abort_status("ssp_bpath_ws", st);
      t_bp[r] = t1 - t0;
    }

    qsort(t_dij, (size_t)reps, sizeof(double), cmp_dbl);
    qsort(t_bp, (size_t)reps, sizeof(double), cmp_dbl);
    double med_dij = t_dij[reps / 2];
    double med_bp = t_bp[reps / 2];
    double spd = med_bp > 0.0 ? med_dij / med_bp : 0.0;

    printf("%-14s %9u %11u %11.3f %11.3f %8.2fx\n", tag, (unsigned)n,
           (unsigned)m, med_dij, med_bp, spd);
    fflush(stdout);

    free(d_dij);
    free(d_bp);
    free_graph(&g);
  }

  dmmsy_workspace_destroy(ws_dij);
  dmmsy_workspace_destroy(ws_bp);
  return 0;
}
