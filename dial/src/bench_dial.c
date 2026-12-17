/* bench_dial.c -- the benchmark driver.
 *
 * Build:
 *   gcc -std=c11 -O3 -march=native -I include src/bench_dial.c -o
 * build/bench_dial
 *
 * Run:
 *   build/bench_dial --out build/bench.csv
 *   build/bench_dial --max-n 100000            # a fast single-size run
 *   build/bench_dial --road data/USA-road-d.W.gr --out build/bench.csv
 *
 * Output. The main CSV carries exactly the requested columns --
 *
 *   graph, n, m, weight_range, algorithm, time_ms, pushes, empty_bucket_visits
 *
 * -- plus a trailing `status`. The status column is an addition, and it exists
 * for one reason: some runs do not finish. A linear Dial cursor on a chain
 * with weights near 10^6 needs of order 10^11 cursor steps to finish a
 * 10^5-vertex search, and a window the ring cannot hold sends the adaptive
 * engine to the heap. Both cases have to be visible in the file, because a row
 * quietly carrying a truncated number would be worse than no row at all.
 * `status` is `ok` when the run completed and produced a distance vector,
 * `budget` when the linear cursor stopped at its visit cap, `skipped` when the
 * ring could not hold the window, and `unvalidated` when two engines disagreed.
 *
 * A second CSV (--extra) carries the metadata that does not belong in the
 * headline table: ring size, queue setup time, bitmap word reads, settled
 * count, the window C, and which branch the adaptive engine actually took.
 *
 * Every configuration runs every engine and compares the distance vectors
 * element by element. A mismatch marks the configuration and is printed; it
 * never silently produces a timing row.
 */
#if defined(_MSC_VER) || defined(__clang__)
#ifndef _CRT_SECURE_NO_WARNINGS
#define _CRT_SECURE_NO_WARNINGS 1
#endif
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "dial_dijkstra.h"
#include "dial_graph.h"
#include "dial_heaps.h"
#include "dial_queue.h"
#include "dial_util.h"

#define MAX_CONFIGS 256
#define N_ENGINES 5

typedef enum { WR_SMALL, WR_MEDIUM, WR_LARGE } weight_range;
typedef enum { FAM_ER, FAM_GRID, FAM_CHAIN, FAM_ROAD } family;

typedef struct {
  family fam;
  int n;
  int degree;
  weight_range wr;
  const char *label;
} config;

static const char *wr_name(weight_range wr) {
  return wr == WR_SMALL ? "small" : (wr == WR_MEDIUM ? "medium" : "large");
}

static void wr_bounds(weight_range wr, int64_t *lo, int64_t *hi) {
  switch (wr) {
  case WR_SMALL:
    *lo = 1;
    *hi = 100;
    break;
  case WR_MEDIUM:
    *lo = 100;
    *hi = 10000;
    break;
  default:
    *lo = 1000000;
    *hi = 1001000;
    break;
  }
}

static config g_configs[MAX_CONFIGS];
static int g_config_count = 0;
static const char *g_road_path = NULL;
static uint64_t g_linear_budget = 200000000ull;
static uint32_t g_ring_bits = DIAL_MAX_RING_BITS;
static uint64_t g_seed = 20261012ull;
static int g_repeats_small = 3;
static int g_max_n = 0;
static int g_mismatches = 0;
static FILE *g_csv = NULL;
static FILE *g_extra = NULL;

static void add_config(family fam, int n, int degree, weight_range wr,
                       const char *label) {
  if (g_config_count >= MAX_CONFIGS)
    dial_die("too many configurations");
  config *c = &g_configs[g_config_count++];
  c->fam = fam;
  c->n = n;
  c->degree = degree;
  c->wr = wr;
  c->label = label;
}

/* The sweep. Sizes are 10^4, 10^5, 10^6, 10^7 unless --max-n pins one.
 * Density varies below 10^7 and is pinned to the sparse case at 10^7, where
 * three densities would triple the wall time of the largest size without
 * adding information. The chain runs all three weight ranges at every size
 * because it is the case that separates the two cursors. The grid and the
 * random graphs run all three ranges up to 10^6: the large range there pushes
 * the window past the ring ceiling for the denser instances, which is the
 * only place the sweep exercises the heap fallback. */
static void build_configs(void) {
  static const int sizes[] = {10000, 100000, 1000000, 10000000};
  static const int degrees[] = {4, 10, 20};
  int picked[4];
  int count = 0;

  if (g_max_n > 0) {
    picked[count++] = g_max_n;
  } else {
    for (int i = 0; i < 4; ++i)
      picked[count++] = sizes[i];
  }

  for (int i = 0; i < count; ++i) {
    const int n = picked[i];
    const int smallest = (n >= 10000000);
    for (int w = 0; w < 3; ++w)
      add_config(FAM_CHAIN, n, 2, (weight_range)w, "chain");
    for (int w = 0; w < (smallest ? 2 : 3); ++w)
      add_config(FAM_GRID, n, 4, (weight_range)w, "grid");
    int degree_count = smallest ? 1 : 3;
    for (int d = 0; d < degree_count; ++d) {
      for (int w = 0; w < (smallest ? 2 : 3); ++w) {
        add_config(FAM_ER, n, degrees[d], (weight_range)w, "er");
      }
    }
  }
}

static const char *g_engine_names[N_ENGINES] = {"bucket_bitmap", "linear_dial",
                                                "binary_heap", "fourary_heap",
                                                "pairing_heap"};

static void run_engine(int idx, const dial_graph *g, dial_search *out) {
  switch (idx) {
  case 0:
    dial_dijkstra_bucket(g, 0, g_ring_bits, out);
    break;
  case 1:
    dial_dijkstra_linear(g, 0, g_linear_budget, out);
    break;
  case 2:
    dial_dijkstra_binary(g, 0, out);
    break;
  case 3:
    dial_dijkstra_fourary(g, 0, out);
    break;
  default:
    dial_dijkstra_pairing(g, 0, out);
    break;
  }
}

static void build_graph(const config *cfg, dial_graph *g) {
  int64_t lo, hi;
  wr_bounds(cfg->wr, &lo, &hi);
  const uint64_t salt = (uint64_t)cfg->n * 131u + (uint64_t)cfg->degree;
  switch (cfg->fam) {
  case FAM_ER:
    dial_gen_er(g, cfg->n, cfg->degree, lo, hi, g_seed + salt);
    break;
  case FAM_GRID: {
    /* Side length such that side * (side+1) > n, then take n vertices. */
    int side = 1;
    while ((int64_t)side * (side + 1) <= cfg->n)
      ++side;
    dial_gen_grid(g, side, cfg->n / side, lo, hi, g_seed + salt);
    break;
  }
  case FAM_CHAIN:
    dial_gen_chain(g, cfg->n, lo, hi, g_seed + salt);
    break;
  case FAM_ROAD:
    if (!dial_graph_load_dimacs(g, g_road_path)) {
      fprintf(stderr, "road: could not load %s\n", g_road_path);
      exit(3);
    }
    break;
  }
}

/* `algorithm` always names the engine that was requested, so the reader can
 * tell "the bucket engine ran" from "the bucket engine declined". What
 * happened is the status column's job. The adaptive row is the one exception:
 * it is labelled adaptive:<engine> because which branch it took is the entire
 * content of that row. */
static void write_rows(const config *cfg, const dial_graph *g,
                       const dial_search *r, const char *status,
                       const char *label) {
  fprintf(g_csv, "%s,%d,%lld,%s,%s,%.3f,%llu,%llu,%s\n", cfg->label, g->n,
          (long long)g->m, wr_name(cfg->wr), label, r->time_ms,
          (unsigned long long)r->pushes,
          (unsigned long long)r->empty_bucket_visits, status);

  int reachable = 0;
  if (r->dist) {
    for (int i = 0; i < g->n; ++i)
      reachable += (r->dist[i] != DIAL_INF_DIST);
  }
  fprintf(g_extra,
          "%s,%d,%lld,%s,%s,%s,%.3f,%.3f,%llu,%llu,%llu,%llu,%llu,%u,%llu,%d,%"
          "lld,%d,0,%llu\n",
          cfg->label, g->n, (long long)g->m, wr_name(cfg->wr), label, status,
          r->time_ms, r->setup_ms, (unsigned long long)r->pushes,
          (unsigned long long)r->pops, (unsigned long long)r->settled,
          (unsigned long long)r->empty_bucket_visits,
          (unsigned long long)r->bitmap_word_reads, r->ring_slots,
          (unsigned long long)dial_graph_window(g), g->max_degree,
          (long long)g->max_weight, reachable, (unsigned long long)g_seed);
}

/* Keeps the fastest complete run of `repeats` attempts: the minimum is the run
 * least disturbed by the machine, and a speedup claimed from a single sample
 * is not a speedup. */
static void run_best(int idx, const dial_graph *g, int repeats,
                     dial_search *out) {
  memset(out, 0, sizeof(*out));
  for (int r = 0; r < repeats; ++r) {
    dial_search cur;
    memset(&cur, 0, sizeof(cur));
    run_engine(idx, g, &cur);
    if (r == 0) {
      *out = cur;
    } else if (!cur.aborted && cur.dist &&
               (!out->dist || cur.time_ms < out->time_ms)) {
      dial_search_free(out);
      *out = cur;
    } else {
      dial_search_free(&cur);
    }
  }
}

static void run_config(const config *cfg) {
  dial_graph g;
  build_graph(cfg, &g);
  if (g.n <= 0) {
    fprintf(stderr, "%s: empty graph, skipped\n", cfg->label);
    dial_graph_free(&g);
    return;
  }

  fprintf(stderr, "  %-6s n=%-9d m=%-11lld %-6s", cfg->label, g.n,
          (long long)g.m, wr_name(cfg->wr));
  fflush(stderr);

  dial_search ref;
  memset(&ref, 0, sizeof(ref));
  int have_ref = 0;
  int cfg_bad = 0;
  int repeats = (g.n <= 100000) ? g_repeats_small : 1;

  for (int e = 0; e <= N_ENGINES;
       ++e) { /* 0..N_ENGINES-1 plus the adaptive engine */
    dial_search r;
    memset(&r, 0, sizeof(r));
    if (e < N_ENGINES) {
      run_best(e, &g, repeats, &r);
    } else {
      dial_dijkstra_adaptive(&g, 0, g_ring_bits, &r);
    }

    const char *status = "ok";
    int completed = r.dist != NULL;
    /* r.engine is NULL until an engine assigns one: dial_search_init memsets
     * the struct and a run that produced nothing may not have got as far as
     * naming itself. The label below guards it; this one did not, and
     * strstr(NULL, ...) is undefined behaviour rather than a wrong answer. */
    if (!completed)
      status = (r.engine && strstr(r.engine, "skipped")) ? "skipped" : "budget";

    char label[96];
    if (e == N_ENGINES) {
      snprintf(label, sizeof(label), "adaptive:%s",
               r.engine ? r.engine : "unknown");
    } else {
      snprintf(label, sizeof(label), "%s", g_engine_names[e]);
    }

    int ref_taken = 0;
    if (completed) {
      if (!have_ref) {
        ref = r;
        ref_taken = 1;
        have_ref = 1;
        /* Refuse a row that measures nothing. A source with no out-arc labels
         * itself and stops: settled says 1, every engine agrees, the run is
         * "ok", and the table then times an empty graph. Half of n is a floor
         * and not a target -- every configuration this sweep has ever run
         * reaches all of it. bench_dial has always measured from vertex 0,
         * which is a sink in the generator stream of the parent project's
         * driver at n = 10000, and the same draw is one seed away here. */
        int reach = 0;
        for (int i = 0; i < g.n; ++i)
          reach += (ref.dist[i] != DIAL_INF_DIST);
        if (reach * 2 < g.n) {
          fprintf(stderr,
                  "\n%s: the search from vertex 0 reached %d of %d vertices, "
                  "so this configuration would time an empty graph\n",
                  cfg->label, reach, g.n);
          exit(4);
        }
      } else if (!dial_search_equal(ref.dist, r.dist, g.n)) {
        long long at = dial_search_first_diff(ref.dist, r.dist, g.n);
        fprintf(stderr, "\n    MISMATCH: %s differs from %s at vertex %lld\n",
                r.engine ? r.engine : g_engine_names[e], ref.engine, at);
        cfg_bad = 1;
        status = "unvalidated";
      }
    }

    /* The row is written while r.dist is still live. It used to be handed to
     * ref before this write, which cost the reference row -- the first engine
     * that completed, bucket_bitmap whenever the ring fits -- its reachable
     * count: write_rows computes it from r->dist and a NULL vector reports 0.
     * Every other row of the config was right, so the checked-in
     * results/bench_extra.csv carried reachable=0 on exactly one row per
     * config while settled on that same row said 10,000. Ownership moves
     * below, after the write, and the move is what keeps the row honest. */
    write_rows(cfg, &g, &r, status, label);
    if (ref_taken)
      r.dist = NULL; /* ownership moved into ref */
    dial_search_free(&r);
  }

  if (cfg_bad)
    ++g_mismatches;
  fprintf(stderr, "%s\n", cfg_bad ? "  <-- MISMATCH" : "ok");
  dial_search_free(&ref);
  dial_graph_free(&g);
}

static void usage(void) {
  fprintf(
      stderr,
      "usage: bench_dial [options]\n"
      "  --out PATH          main CSV (default build/bench.csv)\n"
      "  --extra PATH        metadata CSV (default build/bench_extra.csv)\n"
      "  --road PATH         DIMACS road network to include\n"
      "  --max-n N           run only size N\n"
      "  --ring-cap-bits B   cap the ring at 2^B slots (default %u)\n"
      "  --linear-budget V   visit cap for the linear cursor (default %llu)\n"
      "  --repeats N         repeats for n <= 10^5 (default %d)\n"
      "  --seed N            generator seed\n"
      "  --help\n",
      DIAL_MAX_RING_BITS, (unsigned long long)g_linear_budget, g_repeats_small);
}

int main(int argc, char **argv) {
  const char *out_path = "build/bench.csv";
  const char *extra_path = "build/bench_extra.csv";
  const char *road = NULL;

  for (int i = 1; i < argc; ++i) {
    if (!strcmp(argv[i], "--out") && i + 1 < argc)
      out_path = argv[++i];
    else if (!strcmp(argv[i], "--extra") && i + 1 < argc)
      extra_path = argv[++i];
    else if (!strcmp(argv[i], "--road") && i + 1 < argc)
      road = argv[++i];
    else if (!strcmp(argv[i], "--max-n") && i + 1 < argc)
      g_max_n = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--ring-cap-bits") && i + 1 < argc)
      g_ring_bits = (uint32_t)atoi(argv[++i]);
    else if (!strcmp(argv[i], "--linear-budget") && i + 1 < argc)
      g_linear_budget = strtoull(argv[++i], NULL, 10);
    else if (!strcmp(argv[i], "--repeats") && i + 1 < argc)
      g_repeats_small = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--seed") && i + 1 < argc)
      g_seed = strtoull(argv[++i], NULL, 10);
    else if (!strcmp(argv[i], "--help")) {
      usage();
      return 0;
    } else {
      fprintf(stderr, "unknown option '%s'\n", argv[i]);
      usage();
      return 1;
    }
  }

  if (dial_clock_selfcheck())
    return 2;

  build_configs();
  if (road) {
    g_road_path = road;
    add_config(FAM_ROAD, 0, 0, WR_MEDIUM, "road");
  }

  g_csv = fopen(out_path, "wb");
  if (!g_csv)
    dial_die("cannot write %s", out_path);
  g_extra = fopen(extra_path, "wb");
  if (!g_extra)
    dial_die("cannot write %s", extra_path);
  fprintf(g_csv, "graph,n,m,weight_range,algorithm,time_ms,pushes,empty_bucket_"
                 "visits,status\n");
  // clang-analyzer 19 reports "Null pointer passed to 1st parameter expecting
  // 'nonnull'" here, and its own note trail says 'g_extra' is non-null and
  // takes the false branch two lines above, with dial_die marked noreturn in
  // between. The finding contradicts the path it prints. clang 23 (the
  // Windows toolchain) reports nothing.
  //
  // It is suppressed rather than worked around because it could not be
  // reproduced away from this file. Three standalone repros -- checked global
  // with fputs, checked global with fprintf, two globals, a local control and
  // a genuine true positive, then the same set again with real format
  // arguments -- are all clean except the intended true positive, and removing
  // statements from main one at a time only moves the line number. So the
  // mechanism is not known, and the alternatives are both worse: contorting a
  // provably-correct stream guard to satisfy a checker nobody can characterise,
  // or leaving a red gate on every push.
  // NOLINTNEXTLINE(clang-analyzer-core.NonNullParamChecker)
  fprintf(g_extra, "graph,n,m,weight_range,algorithm,status,time_ms,setup_ms,"
                   "pushes,pops,settled,"
                   "empty_bucket_visits,bitmap_word_reads,ring_slots,window,"
                   "max_degree,max_weight,"
                   "reachable,source,seed\n");

  fprintf(stderr,
          "bench_dial: %d configurations, ring cap 2^%u, linear budget %llu\n",
          g_config_count, g_ring_bits, (unsigned long long)g_linear_budget);
  double wall0 = dial_now_ms();
  for (int i = 0; i < g_config_count; ++i)
    run_config(&g_configs[i]);
  double wall1 = dial_now_ms();

  if (g_csv != NULL)
    fclose(g_csv);
  if (g_extra != NULL)
    fclose(g_extra);
  fprintf(stderr,
          "bench_dial: %d configurations, %.1f s wall, %d mismatching\n",
          g_config_count, (wall1 - wall0) / 1000.0, g_mismatches);
  fprintf(stderr, "wrote %s and %s\n", out_path, extra_path);
  return g_mismatches ? 1 : 0;
}
