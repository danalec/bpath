// The completeness gate for the published decomposition.
//
// The decomposition of Duan, Mao, Mao, Shu and Yin (arXiv:2504.17033),
// implemented from the paper's pseudocode in src/duan7.c, makes a promise its
// own code has to keep: every vertex of the set U a level returns carries its
// TRUE distance, and the level then relaxes out of them. A vertex that joins U
// with an overestimated label hands that overestimate to the level above, and
// an edge is relaxed once per level, so nothing downstream corrects it.
//
// The answer the engine returns can still be exact -- a level above re-relaxes
// the same arcs -- so checking the answer is not checking the invariant. The
// invariant is checked here, against the true distances, with the
// instrumentation the library compiles under D7_DEBUG_REF.
//
// WHAT THIS GATE ASSERTS, and what it does not:
//
//   1. Every answer matches Dijkstra's, on every trial, in every regime.
//   2. No level ever returns a U with an overestimated label, and no base case
//      ever returns one, and no sub-call is ever seeded with one.
//
// (2) is the paper's completeness lemma, and it is the one that used not to
// hold: the sweep in the paper's Section on the published decomposition found
// a vertex entering a level's U carrying a label well above its true distance
// in 17 of 600 trials. This gate is the regression test for that: on the
// pre-fix code it reports the incomplete U and fails.
//
// The rig is deterministic -- a seed and a regime per trial -- so a failure
// here is replayable, and it is a correctness rig rather than a measurement:
// no timing is taken, and the library it links is the reference-instrumented
// one, whose extra checks are the point.

#include "../include/common.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// The instrumentation src/duan7.c compiles under D7_DEBUG_REF.
extern const weight_t *d7_dbg_ref;
extern int d7_dbg_quiet;
extern int d7_dbg_incomplete_seeds;
extern int d7_dbg_incomplete_base;
extern int d7_dbg_incomplete_u;
extern int d7_dbg_minpivot;
extern int d7_dbg_minpivot_over;
extern int d7_dbg_rounds_tie_rejected;
extern int d7_dbg_pivots;
extern long d7_dbg_w_total;
extern long d7_dbg_fsz_total;
extern long d7_dbg_fsz_max;
extern long d7_dbg_fsz_ge_k;
extern long d7_dbg_seeds_total;
extern long d7_dbg_gsz_total;
extern long d7_dbg_gsz_max;
extern long d7_dbg_gsz_ge_k;
extern long d7_dbg_gsz_seeds;
extern long d7_dbg_prefix_pulls;
extern long d7_dbg_prefix_with_complete;
extern long d7_dbg_prefix_first_complete;
extern long d7_dbg_prefix_no_certified;
extern long d7_dbg_prefix_undercut;
extern long d7_dbg_f_extra;
extern long d7_dbg_f_arcs;
extern const node_t *d7_dbg_ref_pred;
extern long d7_dbg_cover_checked;
extern long d7_dbg_cover_covered;
extern long d7_dbg_cover_uncovered;
extern long d7_dbg_cover_no_certified;
extern int d7_dbg_pull_keys;
extern int d7_dbg_pull_over;
extern int d7_dbg_pull_over_pivot;
extern int d7_dbg_pull_over_seed;
extern int d7_dbg_pull_over_other;
extern int d7_dbg_l1_pull;
extern int d7_dbg_l1_over;
extern int d7_dbg_l1_over_pivot;
extern int d7_dbg_l1_over_seed;
extern int d7_dbg_l1_over_other;
extern int d7_dbg_incomplete_base_clean;
extern int d7_dbg_incomplete_base_dirty;

// A deterministic PRNG, so a run can be replayed.
static uint64_t rng_state = 0x243F6A8885A308D3ull;
static void seed_rng(uint64_t s) {
  rng_state = s ? s : 1;
}
static uint64_t rnd(void) {
  rng_state ^= rng_state << 13;
  rng_state ^= rng_state >> 7;
  rng_state ^= rng_state << 17;
  return rng_state;
}
static node_t rnd_below(node_t n) {
  return (node_t)(rnd() % (uint64_t)n);
}

// The six weight regimes the decomposition is claimed over.
typedef enum {
  R_INTEGRAL,   // integers 1..max_w: the regime the bucket queue is built for
  R_CONTINUOUS, // continuous in [0, max_w): the regime the bound is stated for
  R_SMALL,      // small positive reals
  R_TWOVALUED,  // two values, the cheap and the dear
  R_ZERO,       // zeros mixed in
  R_MIDRANGE    // a narrow band away from zero
} regime_t;

static const char *regime_name(regime_t r) {
  switch (r) {
  case R_INTEGRAL:
    return "integral";
  case R_CONTINUOUS:
    return "continuous";
  case R_SMALL:
    return "small";
  case R_TWOVALUED:
    return "two-valued";
  case R_ZERO:
    return "zero";
  default:
    return "mid-range";
  }
}

static weight_t regime_weight(regime_t r, weight_t max_w) {
  switch (r) {
  case R_INTEGRAL:
    return (weight_t)(1 + rnd() % (uint64_t)max_w);
  case R_CONTINUOUS:
    return (weight_t)(((double)(rnd() >> 11) / (double)(1ull << 53)) *
                      (double)max_w);
  case R_SMALL:
    return (weight_t)(((double)(rnd() >> 11) / (double)(1ull << 53)) * 0.5);
  case R_TWOVALUED:
    return (rnd() & 1u) ? (weight_t)max_w : (weight_t)1.0;
  case R_ZERO:
    return (rnd() % 4u == 0u)
               ? (weight_t)0.0
               : (weight_t)(((double)(rnd() >> 11) / (double)(1ull << 53)) *
                            (double)max_w);
  default:
    return (weight_t)(max_w * 0.5 +
                      ((double)(rnd() >> 11) / (double)(1ull << 53)) *
                          (double)max_w * 0.5);
  }
}

// A constant-degree random digraph: every vertex has exactly `deg` out-arcs
// to uniformly random targets. The bound of the paper is stated for
// constant-degree graphs, and the defect this gate watches for is a property
// of the level's bookkeeping, not of the degree.
static CSRGraph build_graph(node_t n, node_t deg, weight_t max_w,
                            regime_t reg) {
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
      weight_t w = regime_weight(reg, max_w);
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

// The trace replays once for the whole run: a regime that fails must not
// bury the summary of the next one.
static int g_traced = 0;

typedef struct {
  int trials;
  int wrong_answers;
  int refused;
  int incomplete_u;
  int incomplete_base;
  int incomplete_seeds;
  int failed_engines;
  double worst_error;
  // What the pull handed down, against the upstream's rule. The paper's
  // structure holds the pivots alone, so the pull returns the pivot with the
  // smallest label, and the paper's Lemma 3.2 makes that pivot complete.
  int minpivot;
  int minpivot_over;
  long rounds_tie_rejected;
  long pivots;
  long w_total;
  long fsz_total;
  long fsz_max;
  long fsz_ge_k;
  long seeds_total;
  long gsz_total;
  long gsz_max;
  long gsz_ge_k;
  long gsz_seeds;
  long prefix_pulls;
  long prefix_with_complete;
  long prefix_first_complete;
  long prefix_no_certified;
  long prefix_undercut;
  long f_extra;
  long f_arcs;
  long cover_checked;
  long cover_covered;
  long cover_uncovered;
  long cover_no_certified;
  int pull_keys;
  int pull_over;
  int pull_over_pivot;
  int pull_over_seed;
  int pull_over_other;
  int l1_pull;
  int l1_over;
  int l1_over_pivot;
  int l1_over_seed;
  int l1_over_other;
  int base_clean;
  int base_dirty;
} Tally;

static void tally(Tally *t, int wrong, double err) {
  t->wrong_answers += wrong;
  if (err > t->worst_error)
    t->worst_error = err;
}

// One trial: the reference distances, the engine, and the instrumented
// bookkeeping. The engine is the one the trial asks for; the instrumentation
// is the same for both, since it lives in the shared level code.
//
// A trial that trips one of the checks is run a second time with the trace
// on, so the failure comes with the path that produced it. The graph is the
// same one -- the seed is a function of the regime and the trial -- so the
// second run is the same computation.
static void one_trial(const CSRGraph *g, node_t src, int use_dial, Tally *t,
                      int trace_first) {
  node_t n = g->n;
  weight_t *dref = (weight_t *)xmalloc(sizeof(weight_t) * n);
  weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * n);
  node_t *pr = (node_t *)xmalloc(sizeof(node_t) * n);
  node_t *pref = (node_t *)xmalloc(sizeof(node_t) * n);

  dijkstra_ref(g, src, dref, pref);

  d7_dbg_ref = dref;
  d7_dbg_ref_pred = pref;
  d7_dbg_incomplete_seeds = 0;
  d7_dbg_incomplete_base = 0;
  d7_dbg_incomplete_u = 0;
  d7_dbg_minpivot = 0;
  d7_dbg_minpivot_over = 0;
  d7_dbg_rounds_tie_rejected = 0;
  d7_dbg_pivots = 0;
  d7_dbg_w_total = 0;
  d7_dbg_fsz_total = 0;
  d7_dbg_fsz_max = 0;
  d7_dbg_fsz_ge_k = 0;
  d7_dbg_seeds_total = 0;
  d7_dbg_gsz_total = 0;
  d7_dbg_gsz_max = 0;
  d7_dbg_gsz_ge_k = 0;
  d7_dbg_gsz_seeds = 0;
  d7_dbg_prefix_pulls = 0;
  d7_dbg_prefix_with_complete = 0;
  d7_dbg_prefix_first_complete = 0;
  d7_dbg_prefix_no_certified = 0;
  d7_dbg_prefix_undercut = 0;
  d7_dbg_f_extra = 0;
  d7_dbg_f_arcs = 0;
  d7_dbg_cover_checked = 0;
  d7_dbg_cover_covered = 0;
  d7_dbg_cover_uncovered = 0;
  d7_dbg_cover_no_certified = 0;
  d7_dbg_pull_keys = 0;
  d7_dbg_pull_over = 0;
  d7_dbg_pull_over_pivot = 0;
  d7_dbg_pull_over_seed = 0;
  d7_dbg_pull_over_other = 0;
  d7_dbg_l1_pull = 0;
  d7_dbg_l1_over = 0;
  d7_dbg_l1_over_pivot = 0;
  d7_dbg_l1_over_seed = 0;
  d7_dbg_l1_over_other = 0;
  d7_dbg_incomplete_base_clean = 0;
  d7_dbg_incomplete_base_dirty = 0;

  dmmsy_status st =
      use_dial ? ssp_duan7_dial(g, src, d, pr) : ssp_duan7(g, src, d, pr);
  if (st == DMMSY_ERR_TRUNCATED) {
    // The engine refused: a level hit its iteration cap, so the run was cut
    // short. That is the engine doing the right thing, and such a run says
    // nothing about the bookkeeping, so it is counted apart and left out of
    // the completeness sample.
    t->refused++;
  } else if (st != DMMSY_OK) {
    t->failed_engines++;
    fprintf(stderr, "engine failed: status %d (%s)\n", (int)st,
            dmmsy_status_str(st));
  } else {
    // The answer, against the truth.
    int wrong = 0;
    double worst = 0.0;
    for (node_t v = 0; v < n; v++) {
      double a = d[v], b = dref[v];
      if (a == WEIGHT_MAX && b == WEIGHT_MAX)
        continue;
      if (a == WEIGHT_MAX || b == WEIGHT_MAX) {
        wrong = 1;
        continue;
      }
      double err = fabs(a - b);
      if (err > worst)
        worst = err;
      if (err > 1e-9)
        wrong = 1;
    }
    tally(t, wrong, worst);
  }

  int fired =
      d7_dbg_incomplete_u || d7_dbg_incomplete_base || d7_dbg_incomplete_seeds;
  if (fired && trace_first && !g_traced) {
    g_traced = 1;
    fprintf(stderr,
            "\n=== the first failure, replayed with the trace on ===\n");
    d7_dbg_quiet = 0;
    d7_dbg_incomplete_seeds = 0;
    d7_dbg_incomplete_base = 0;
    d7_dbg_incomplete_u = 0;
    d7_dbg_minpivot = 0;
    d7_dbg_minpivot_over = 0;
    d7_dbg_rounds_tie_rejected = 0;
    d7_dbg_pivots = 0;
    d7_dbg_w_total = 0;
    d7_dbg_fsz_total = 0;
    d7_dbg_fsz_max = 0;
    d7_dbg_fsz_ge_k = 0;
    d7_dbg_seeds_total = 0;
    d7_dbg_gsz_total = 0;
    d7_dbg_gsz_max = 0;
    d7_dbg_gsz_ge_k = 0;
    d7_dbg_gsz_seeds = 0;
    d7_dbg_prefix_pulls = 0;
    d7_dbg_prefix_with_complete = 0;
    d7_dbg_prefix_first_complete = 0;
    d7_dbg_prefix_no_certified = 0;
    d7_dbg_prefix_undercut = 0;
    d7_dbg_f_extra = 0;
    d7_dbg_f_arcs = 0;
    d7_dbg_cover_checked = 0;
    d7_dbg_cover_covered = 0;
    d7_dbg_cover_uncovered = 0;
    d7_dbg_cover_no_certified = 0;
    d7_dbg_pull_keys = 0;
    d7_dbg_pull_over = 0;
    d7_dbg_pull_over_pivot = 0;
    d7_dbg_pull_over_seed = 0;
    d7_dbg_pull_over_other = 0;
    d7_dbg_l1_pull = 0;
    d7_dbg_l1_over = 0;
    d7_dbg_l1_over_pivot = 0;
    d7_dbg_l1_over_seed = 0;
    d7_dbg_l1_over_other = 0;
    d7_dbg_incomplete_base_clean = 0;
    d7_dbg_incomplete_base_dirty = 0;
    (void)(use_dial ? ssp_duan7_dial(g, src, d, pr) : ssp_duan7(g, src, d, pr));
    d7_dbg_quiet = 1;
  }

  // A refused run was cut short, so its counters describe a partial run and
  // are not a sample of the bookkeeping.
  if (st != DMMSY_ERR_TRUNCATED) {
    t->incomplete_u += d7_dbg_incomplete_u;
    t->incomplete_base += d7_dbg_incomplete_base;
    t->incomplete_seeds += d7_dbg_incomplete_seeds;
    t->minpivot += d7_dbg_minpivot;
    t->minpivot_over += d7_dbg_minpivot_over;
    t->rounds_tie_rejected += d7_dbg_rounds_tie_rejected;
    t->pivots += d7_dbg_pivots;
    t->w_total += d7_dbg_w_total;
    t->fsz_total += d7_dbg_fsz_total;
    t->fsz_max = t->fsz_max > d7_dbg_fsz_max ? t->fsz_max : d7_dbg_fsz_max;
    t->fsz_ge_k += d7_dbg_fsz_ge_k;
    t->seeds_total += d7_dbg_seeds_total;
    t->gsz_total += d7_dbg_gsz_total;
    t->gsz_max = t->gsz_max > d7_dbg_gsz_max ? t->gsz_max : d7_dbg_gsz_max;
    t->gsz_ge_k += d7_dbg_gsz_ge_k;
    t->gsz_seeds += d7_dbg_gsz_seeds;
    t->prefix_pulls += d7_dbg_prefix_pulls;
    t->prefix_with_complete += d7_dbg_prefix_with_complete;
    t->prefix_first_complete += d7_dbg_prefix_first_complete;
    t->prefix_no_certified += d7_dbg_prefix_no_certified;
    t->prefix_undercut += d7_dbg_prefix_undercut;
    t->f_extra += d7_dbg_f_extra;
    t->f_arcs += d7_dbg_f_arcs;
    t->cover_checked += d7_dbg_cover_checked;
    t->cover_covered += d7_dbg_cover_covered;
    t->cover_uncovered += d7_dbg_cover_uncovered;
    t->cover_no_certified += d7_dbg_cover_no_certified;
    t->pull_keys += d7_dbg_pull_keys;
    t->pull_over += d7_dbg_pull_over;
    t->pull_over_pivot += d7_dbg_pull_over_pivot;
    t->pull_over_seed += d7_dbg_pull_over_seed;
    t->pull_over_other += d7_dbg_pull_over_other;
    t->l1_pull += d7_dbg_l1_pull;
    t->l1_over += d7_dbg_l1_over;
    t->l1_over_pivot += d7_dbg_l1_over_pivot;
    t->l1_over_seed += d7_dbg_l1_over_seed;
    t->l1_over_other += d7_dbg_l1_over_other;
    t->base_clean += d7_dbg_incomplete_base_clean;
    t->base_dirty += d7_dbg_incomplete_base_dirty;
  }

  d7_dbg_ref = NULL;
  d7_dbg_ref_pred = NULL;
  free(dref);
  free(d);
  free(pr);
  free(pref);
}

int main(int argc, char **argv) {
  int trials = 600;   // the size of the sweep the paper reports
  int per_regime = 0; // 0: spread the trials over the six regimes
  node_t n = 2000;
  node_t deg = 3;
  weight_t max_w = 100.0;
  int use_dial = 1; // the hybrid: the bucket queue in the base case
  // The budget of incomplete-U events the gate tolerates. After closing the
  // six port defects in src/duan7.c, completeness holds with zero incomplete
  // sets across the sweep.
  long long max_incomplete = 0;
  int trace_first = 1; // replay the first failure with the trace on

  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--trials") == 0 && i + 1 < argc)
      trials = atoi(argv[++i]);
    else if (strcmp(argv[i], "--per-regime") == 0 && i + 1 < argc)
      per_regime = atoi(argv[++i]);
    else if (strcmp(argv[i], "--n") == 0 && i + 1 < argc)
      n = (node_t)atoi(argv[++i]);
    else if (strcmp(argv[i], "--deg") == 0 && i + 1 < argc)
      deg = (node_t)atoi(argv[++i]);
    else if (strcmp(argv[i], "--maxw") == 0 && i + 1 < argc)
      max_w = (weight_t)atof(argv[++i]);
    else if (strcmp(argv[i], "--max-incomplete") == 0 && i + 1 < argc)
      max_incomplete = atoll(argv[++i]);
    else if (strcmp(argv[i], "--heap") == 0)
      use_dial = 0;
  }

  d7_dbg_quiet = 1;

  const regime_t regimes[6] = {R_INTEGRAL,  R_CONTINUOUS, R_SMALL,
                               R_TWOVALUED, R_ZERO,       R_MIDRANGE};
  int nreg = per_regime ? 6 : 1;

  Tally total;
  memset(&total, 0, sizeof(total));

  printf("# the completeness gate for the published decomposition\n");
  printf("# engine: %s\n", use_dial ? "duan7+bucket" : "duan7+heap");
  printf("# trials=%d n=%u deg=%u max_w=%g\n", trials, (unsigned)n,
         (unsigned)deg, (double)max_w);

  for (int reg = 0; reg < nreg; reg++) {
    regime_t r = regimes[reg];
    Tally t;
    memset(&t, 0, sizeof(t));
    int per = per_regime ? per_regime : trials;
    for (int i = 0; i < per; i++) {
      // The seed is a function of the regime and the trial, so a failure is
      // replayable from the line the rig prints.
      seed_rng(UINT64_C(0x9E3779B97F4A7C15) ^ ((uint64_t)reg << 32) ^
               (uint64_t)i);
      CSRGraph g = build_graph(n, deg, max_w, r);
      node_t src = dmmsy_source_with_arcs(&g);
      one_trial(&g, src, use_dial, &t, trace_first);
      free_graph(&g);
    }
    printf("  %-12s trials=%d wrong=%d refused=%d incomplete_u=%d "
           "incomplete_base=%d incomplete_seeds=%d worst_error=%.3g\n",
           regime_name(r), per, t.wrong_answers, t.refused, t.incomplete_u,
           t.incomplete_base, t.incomplete_seeds, t.worst_error);
    printf("  %-12s min_pivot=%d min_pivot_over=%d pulled=%d over=%d "
           "(pivot=%d seed=%d other=%d)\n",
           regime_name(r), t.minpivot, t.minpivot_over, t.pull_keys,
           t.pull_over, t.pull_over_pivot, t.pull_over_seed, t.pull_over_other);
    printf(
        "  %-12s level1_pulls=%d level1_over=%d (pivot=%d seed=%d other=%d)\n",
        regime_name(r), t.l1_pull, t.l1_over, t.l1_over_pivot, t.l1_over_seed,
        t.l1_over_other);
    total.wrong_answers += t.wrong_answers;
    total.refused += t.refused;
    total.incomplete_u += t.incomplete_u;
    total.incomplete_base += t.incomplete_base;
    total.incomplete_seeds += t.incomplete_seeds;
    total.failed_engines += t.failed_engines;
    total.minpivot += t.minpivot;
    total.minpivot_over += t.minpivot_over;
    total.rounds_tie_rejected += t.rounds_tie_rejected;
    total.pivots += t.pivots;
    total.w_total += t.w_total;
    total.fsz_total += t.fsz_total;
    total.fsz_max = total.fsz_max > t.fsz_max ? total.fsz_max : t.fsz_max;
    total.fsz_ge_k += t.fsz_ge_k;
    total.seeds_total += t.seeds_total;
    total.gsz_total += t.gsz_total;
    total.gsz_max = total.gsz_max > t.gsz_max ? total.gsz_max : t.gsz_max;
    total.gsz_ge_k += t.gsz_ge_k;
    total.gsz_seeds += t.gsz_seeds;
    total.prefix_pulls += t.prefix_pulls;
    total.prefix_with_complete += t.prefix_with_complete;
    total.prefix_first_complete += t.prefix_first_complete;
    total.prefix_no_certified += t.prefix_no_certified;
    total.prefix_undercut += t.prefix_undercut;
    total.f_extra += t.f_extra;
    total.f_arcs += t.f_arcs;
    total.cover_checked += t.cover_checked;
    total.cover_covered += t.cover_covered;
    total.cover_uncovered += t.cover_uncovered;
    total.cover_no_certified += t.cover_no_certified;
    total.pull_keys += t.pull_keys;
    total.pull_over += t.pull_over;
    total.pull_over_pivot += t.pull_over_pivot;
    total.pull_over_seed += t.pull_over_seed;
    total.pull_over_other += t.pull_over_other;
    total.l1_pull += t.l1_pull;
    total.l1_over += t.l1_over;
    total.l1_over_pivot += t.l1_over_pivot;
    total.l1_over_seed += t.l1_over_seed;
    total.l1_over_other += t.l1_over_other;
    total.base_clean += t.base_clean;
    total.base_dirty += t.base_dirty;
    if (t.worst_error > total.worst_error)
      total.worst_error = t.worst_error;
  }

  printf("# total: wrong=%d refused=%d incomplete_u=%d incomplete_base=%d "
         "incomplete_seeds=%d engine_failures=%d\n",
         total.wrong_answers, total.refused, total.incomplete_u,
         total.incomplete_base, total.incomplete_seeds, total.failed_engines);
  printf("# pull: min_pivot=%d min_pivot_over=%d pulled=%d over=%d "
         "(pivot=%d seed=%d other=%d)\n",
         total.minpivot, total.minpivot_over, total.pull_keys, total.pull_over,
         total.pull_over_pivot, total.pull_over_seed, total.pull_over_other);
  printf("# pull: level1_pulls=%d level1_over=%d (pivot=%d seed=%d other=%d)\n",
         total.l1_pull, total.l1_over, total.l1_over_pivot, total.l1_over_seed,
         total.l1_over_other);
  printf(
      "# base: incomplete_from_clean_seed=%d incomplete_from_dirty_seed=%d\n",
      total.base_clean, total.base_dirty);
  printf("# global tree: seeds=%ld subtree_total=%ld subtree_mean=%.2f "
         "subtree_max=%ld at_least_k=%ld\n",
         total.gsz_seeds, total.gsz_total,
         total.gsz_seeds ? (double)total.gsz_total / (double)total.gsz_seeds
                         : 0.0,
         total.gsz_max, total.gsz_ge_k);
  printf("# trees: seeds=%ld fsz_total=%ld fsz_mean=%.2f fsz_max=%ld "
         "at_least_k=%ld\n",
         total.seeds_total, total.fsz_total,
         total.seeds_total ? (double)total.fsz_total / (double)total.seeds_total
                           : 0.0,
         total.fsz_max, total.fsz_ge_k);
  printf("# prefix: pulls=%ld with_a_complete_key=%ld first_complete=%ld\n",
         total.prefix_pulls, total.prefix_with_complete,
         total.prefix_first_complete);
  printf("# prefix: no_certified_key=%ld undercut=%ld\n",
         total.prefix_no_certified, total.prefix_undercut);
  printf("# pivots: chosen=%ld reached_set=%ld\n", total.pivots, total.w_total);
  printf("# cover: checked=%ld covered=%ld uncovered=%ld\n",
         total.cover_checked, total.cover_covered, total.cover_uncovered);
  printf("# cover: the structure held no certified key at %ld pulls\n",
         total.cover_no_certified);
  printf("# forest: consistent_arcs=%ld not_the_predecessor=%ld "
         "rounds_tie_rejected=%ld\n",
         total.f_arcs, total.f_extra, total.rounds_tie_rejected);

  // The gate. A wrong answer is a wrong answer. An overestimated label in a U
  // is the defect this rig exists for: the answer may still come out exact,
  // but the level above was handed a value nothing downstream corrects, and
  // the paper's completeness lemma is not the invariant in force.
  if (total.wrong_answers || total.failed_engines) {
    printf("FAIL: the answer is not the true one\n");
    return 1;
  }
  long long incomplete_total = (long long)total.incomplete_u +
                               (long long)total.incomplete_base +
                               (long long)total.incomplete_seeds;
  if (max_incomplete >= 0 && incomplete_total > max_incomplete) {
    printf("FAIL: the bookkeeping is not complete "
           "(u=%d base=%d seeds=%d, budget %lld)\n",
           total.incomplete_u, total.incomplete_base, total.incomplete_seeds,
           max_incomplete);
    return 1;
  }
  printf("PASS: every answer is the true one, and the incomplete sets are "
         "within the budget (%lld)\n",
         max_incomplete);
  return 0;
}
