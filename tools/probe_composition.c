// Measurement rig for the composition: the first timings of bpath as a
// bounded multi-source solver, against the obvious baseline (a textbook
// bounded multi-source heap Dijkstra), plus the internal A/B that shows
// what the recursion itself buys.
//
// Engines per workload:
//   compo     -- bmsp_bpath with the FindPivots sampler and the default
//                phase placement (leaves_and_root: interior levels feed
//                the recursion without running their own phase)
//   compo@lv  -- the same entry point at the reference placement
//                (every_level: one phase per recursion level), kept as
//                the A/B that measures what the placement buys
//   single    -- the same entry point with the recursion switched off
//                (bpath_set_pivot_mode(2)): one bounded phase
//   position  -- the pre-FindPivots positional sampler (mode 1), which
//                caps the recursion at one level
//   heap      -- textbook bounded multi-source Dijkstra on the same 4-ary
//                heap the engines use, with the same workspace-reuse
//                contract (no allocation inside the timed region)
//
// Built twice against the same source:
//   timing    -> plain release build
//   counted   -> -DDIAL_COUNT, which additionally reports the queue's
//                push/pop/expansion accounting per engine (this is where
//                the duplicate-expansion question of the paper gets its
//                empirical answer: expansions/n is the factor by which
//                vertices expand more than once across the phases)
//
// Timing: wall clock, a cache flush before every sample, 2 warmup
// rounds then 11 measured, median and IQR. The main harness times with
// RDTSC; the wall clock is plenty for ratios this large and keeps this
// rig self-contained.
#define _POSIX_C_SOURCE 200809L

#include "../include/common.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifdef _WIN32
#include <windows.h>
#endif

#ifdef DIAL_COUNT
void dial_counts(uint64_t *out);
void dial_counts_reset(void);
#endif

// Wall clock, on both sides. This used to fall back to clock() under POSIX,
// which was wrong twice over: clock() was never declared here (so the file did
// not compile under -std=c99 on Linux at all -- the CI lint step is what
// caught it), and it measures CPU time consumed, not elapsed time, so a rig
// that is measuring memory latency would report something unrelated to the
// quantity it is trying to compare.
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
  if (g_flush_buf)
    memset(g_flush_buf, 0, g_flush_bytes);
}

static int cmp_double(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

// ---------------------------------------------------------------------------
// The baseline: bounded multi-source Dijkstra on the shared 4-ary heap.
// Same contract as bmsp_bpath -- in-budget labels exact, nothing
// written above the budget, seeds keep or improve their labels.
// ---------------------------------------------------------------------------
static void heap_bmsp(CSRGraph *g, const node_t *src, const weight_t *sd,
                      node_t len, weight_t B, weight_t *d, node_t *pr,
                      Fast4AryHeap *h) {
  const bool bounded = (B > 0.0);
  const weight_t bound_f = bounded ? B : WEIGHT_MAX;
  for (node_t i = 0; i < g->n; i++) {
    d[i] = WEIGHT_MAX;
    pr[i] = NODE_MAX;
  }
  node_t sz = 0, dcnt = 0;
  for (node_t i = 0; i < len; i++) {
    if (sd[i] == WEIGHT_MAX || (bounded && sd[i] > bound_f))
      continue;
    d[src[i]] = sd[i];
    push_dec(h, &sz, &dcnt, src[i], sd[i]);
  }
  while (sz > 0) {
    weight_t du;
    node_t u;
    pop_min(h, &sz, &du, &u);
    if (du > d[u])
      continue;
    for (node_t i = g->offset[u]; i < g->offset[u + 1]; i++) {
      node_t v = g->edges[i].v;
      weight_t nd = du + g->edges[i].w;
      if (nd < d[v] && nd <= bound_f) {
        d[v] = nd;
        pr[v] = u;
        push_dec(h, &sz, &dcnt, v, nd);
      }
    }
  }
  // Workspace reuse across calls, like the engines: clear only the
  // positions this call dirtied.
  for (node_t i = 0; i < dcnt; i++)
    h->pos[h->dirty[i]] = 0;
}

typedef enum { ENG_COMPO, ENG_COMPO_REF, ENG_SINGLE, ENG_POS, ENG_HEAP } Engine;

static const char *engine_name(Engine e) {
  switch (e) {
  case ENG_COMPO:
    return "compo   ";
  case ENG_COMPO_REF:
    return "compo@lv";
  case ENG_SINGLE:
    return "single  ";
  case ENG_POS:
    return "position";
  case ENG_HEAP:
    return "heap    ";
  }
  return "?";
}

static void engine_run(Engine e, CSRGraph *g, const node_t *src,
                       const weight_t *sd, node_t len, weight_t B, weight_t *d,
                       node_t *pr, Fast4AryHeap *h) {
  switch (e) {
  case ENG_COMPO:
    bpath_set_pivot_mode(0);
    bpath_set_phase_placement(DMMSY_PHASE_LEAVES_AND_ROOT);
    bmsp_bpath(g, src, sd, len, B, d, pr);
    break;
  case ENG_COMPO_REF:
    bpath_set_pivot_mode(0);
    bpath_set_phase_placement(DMMSY_PHASE_EVERY_LEVEL);
    bmsp_bpath(g, src, sd, len, B, d, pr);
    break;
  case ENG_SINGLE:
    bpath_set_pivot_mode(2);
    bmsp_bpath(g, src, sd, len, B, d, pr);
    break;
  case ENG_POS:
    bpath_set_pivot_mode(1);
    bmsp_bpath(g, src, sd, len, B, d, pr);
    break;
  case ENG_HEAP:
    heap_bmsp(g, src, sd, len, B, d, pr, h);
    break;
  }
}

int main(int argc, char **argv) {
  srand(20261012);
#ifdef _WIN32
  SetPriorityClass(GetCurrentProcess(), HIGH_PRIORITY_CLASS);
  SetThreadAffinityMask(GetCurrentThread(), 1);
#endif
  g_flush_buf = (unsigned char *)xmalloc(g_flush_bytes);
  if (g_flush_buf)
    memset(g_flush_buf, 0, g_flush_bytes);

  node_t sizes[3] = {30000, 100000, 300000};
  node_t seed_counts[4] = {8, 32, 128, 512};
  (void)argc;
  (void)argv;

  printf("bpath composition probe: bounded multi-source relaxation\n");
  printf("columns: ms median +- iqr over 11 rounds, cache flush before "
         "each\n\n");
  /* Five engines run per row, so five labels -- the header used to name
     four and leave the reference column unlabelled. */
  printf("%-22s %-6s %-5s %-4s | %-19s | %-19s | %-19s | %-19s | %-19s\n",
         "workload", "n", "|S|", "B", engine_name(ENG_COMPO),
         engine_name(ENG_COMPO_REF), engine_name(ENG_SINGLE),
         engine_name(ENG_POS), engine_name(ENG_HEAP));

  int n_configs = 0;
  for (int mode = 0; mode < 5; mode++) {
    for (int rep = 0; rep < 4; rep++) {
      node_t n, len;
      weight_t B;
      const char *what;
      if (mode == 0) { // size sweep
        if (rep >= 3)
          continue;
        n = sizes[rep];
        len = 128;
        B = 0.0;
        what = "size";
      } else if (mode == 1) { // seed sweep
        n = 100000;
        len = seed_counts[rep];
        B = 0.0;
        what = "seeds";
      } else if (mode == 2) { // budget sweep
        if (rep > 1)
          continue;
        n = 100000;
        len = 128;
        B = (rep == 0) ? 0.0 : 900.0;
        what = "budget";
      } else if (mode == 3) { // label spread
        if (rep > 1)
          continue;
        n = 100000;
        len = 128;
        B = (rep == 0) ? 0.0 : 900.0;
        what = "labels";
      } else { // tie-heavy: every arc weight exactly 1, the worst case
               // for quantisation collisions and re-expansions
        if (rep > 1)
          continue;
        n = 100000;
        len = 128;
        B = 0.0;
        what = "ties";
      }

      CSRGraph g = random_graph(n, 5 * n, 100.0);
      if (mode == 4)
        for (node_t i = 0; i < g.m; i++)
          g.edges[i].w = 1.0;
      node_t *src = (node_t *)xmalloc(sizeof(node_t) * len);
      weight_t *sd = (weight_t *)xmalloc(sizeof(weight_t) * len);
      for (node_t i = 0; i < len; i++) {
        src[i] = (node_t)rand() % n;
        for (node_t j = 0; j < i; j++)
          if (src[j] == src[i]) {
            i--;
            break;
          }
        sd[i] = (mode == 3) ? (weight_t)(rand() % 500) : 0.0;
      }

      weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * n);
      weight_t *d_chk = (weight_t *)xmalloc(sizeof(weight_t) * n);
      node_t *pr = (node_t *)xmalloc(sizeof(node_t) * n);
      node_t *pr_chk = (node_t *)xmalloc(sizeof(node_t) * n);
      Fast4AryHeap heap;
      init_heap(&heap, n);

      printf("%-22s %-6u %-5u %-4.0f |", what, n, len, B);

      double med[5], iqr[5];
      for (int e = 0; e < 5; e++) {
        Engine eng = (Engine)e;
        // warm the workspace; also the correctness check for this engine
        engine_run(eng, &g, src, sd, len, B, d, pr, &heap);
        if (e == 0) {
          memcpy(d_chk, d, sizeof(weight_t) * n);
          memcpy(pr_chk, pr, sizeof(node_t) * n);
        } else {
          for (node_t i = 0; i < n; i++) {
            if (d[i] == WEIGHT_MAX && d_chk[i] == WEIGHT_MAX)
              continue;
            if (d[i] == WEIGHT_MAX || d_chk[i] == WEIGHT_MAX ||
                (d[i] > d_chk[i] + 1e-6) || (d[i] < d_chk[i] - 1e-6)) {
              printf(" MISMATCH(engine %d at %u: %g vs %g)", e, i, d[i],
                     d_chk[i]);
              break;
            }
          }
        }

        double samples[11];
        for (int r = 0; r < 13; r++) {
          flush_cache();
          double t0 = qpc_sec();
          engine_run(eng, &g, src, sd, len, B, d, pr, &heap);
          double t1 = qpc_sec();
          if (r >= 2)
            samples[r - 2] = (t1 - t0) * 1000.0;
        }
        qsort(samples, 11, sizeof(double), cmp_double);
        med[e] = samples[5];
        iqr[e] = samples[8] - samples[2];
        printf(" %8.3f +-%-8.3f |", med[e], iqr[e]);
      }
      printf("\n");

#ifdef DIAL_COUNT
      // Queue accounting: one counted run per recursion setting. The
      // composition's expansions/n is the duplicate-expansion factor the
      // paper leaves open; (pops - expansions)/pops is the stale rate.
      for (int e = 0; e < 3; e++) {
        Engine eng =
            (e == 0) ? ENG_COMPO : (e == 1 ? ENG_COMPO_REF : ENG_SINGLE);
        engine_run(eng, &g, src, sd, len, B, d, pr, &heap); // warm
        dial_counts_reset();
        bpath_composition_reset();
        engine_run(eng, &g, src, sd, len, B, d, pr, &heap);
        uint64_t c[6];
        dial_counts(c);
        CompositionStats ce;
        bpath_composition_stats(&ce);
        printf("%-22s %-6s %-5s %-4s | %s pushes=%-9llu pops=%-9llu "
               "expansions=%-9llu (x%.3f/n) stale=%-6llu relabels=%-9llu\n",
               "  queue", "", "", "", engine_name(eng),
               (unsigned long long)c[2], (unsigned long long)c[5],
               (unsigned long long)c[3], (double)c[3] / (double)(n ? n : 1),
               (unsigned long long)(c[5] - c[3]),
               (unsigned long long)ce.relabels);
      }

      // Where the re-walking lives: one counted run of the composition, with
      // expansions split by recursion level and by which half of that level
      // spent them -- its own phase, or the recursive call beneath it. The
      // totals alone cannot tell those two apart.
      bpath_composition_reset();
      dial_counts_reset();
      engine_run(ENG_COMPO, &g, src, sd, len, B, d, pr, &heap);
      CompositionStats cs;
      bpath_composition_stats(&cs);
      printf("%-22s %-11s | expansions by depth, composition\n", "  depth", "");
      for (int dep = 0; dep < 8; dep++) {
        unsigned long long ph = (unsigned long long)cs.phase_expands[dep];
        unsigned long long rc = (unsigned long long)cs.rec_expands[dep];
        if (ph == 0 && rc == 0)
          break;
        printf("%-22s d%-4d %5s | phase=%-10llu rec=%-10llu total=%llu\n",
               "  depth", dep, "", ph, rc, ph + rc);
      }
      // Corrections: relaxations that improved a vertex already carrying a
      // finite label. Inside one phase these are zero, so root_relabels is
      // what the root level's phase spends fixing what the recursion left
      // too high -- the direct measure of how much of the recursion's work
      // fails to survive into the answer.
      printf("%-22s %-11s | relabels=%-10llu root_relabels=%llu\n",
             "  relabels", "", (unsigned long long)cs.relabels,
             (unsigned long long)cs.root_relabels);
#endif

      free(d);
      free(d_chk);
      free(pr);
      free(pr_chk);
      free_heap(&heap);
      free(src);
      free(sd);
      free_graph(&g);
      n_configs++;
    }
  }
  printf("\n%d workloads.\n", n_configs);
  return 0;
}
