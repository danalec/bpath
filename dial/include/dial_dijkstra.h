/* dial_dijkstra.h -- single-source Dijkstra over each of the queues above.
 * Header-only C11.
 *
 * This file is the *consumer* half of the experiment. It knows nothing about
 * buckets, bitmaps, or cursors: it needs four things from a queue -- push, pop,
 * empty, and the key of the last popped entry -- and everything else about the
 * queue is invisible from here. The bucket queue in dial_queue.h is therefore a
 * drop-in replacement for std::priority_queue and nothing more.
 *
 * The search loop is written out once per engine rather than shared behind a
 * macro or a function pointer, for two reasons: the body is identical by
 * construction (same source text, four different queue types), and each loop
 * then gets a monomorphic call site, which is what a -O3 comparison needs.
 * The guard against the copies drifting apart is not the copy discipline but
 * dial_search_equal(): every engine is run on every graph and the resulting
 * distance vectors are compared element by element.
 *
 * The DMMSY decomposition, the budgeted phases, and multi-source relaxation are
 * deliberately out of scope here. This is plain single-source Dijkstra with the
 * priority queue swapped.
 */
#ifndef DIAL_DIJKSTRA_H
#define DIAL_DIJKSTRA_H

/* dial_util.h first: it carries the CRT compatibility defines that have to be
 * visible before any system header declares the functions we call. */
#include "dial_util.h"

#include <stdint.h>
#include <string.h>

#include "dial_graph.h"
#include "dial_heaps.h"
#include "dial_queue.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  int64_t *dist;   /* n entries, DIAL_INF_DIST where unreachable */
  double time_ms;  /* distance init + relaxation loop            */
  double setup_ms; /* queue construction, reported separately     */
  uint64_t pushes;
  uint64_t pops;
  uint64_t settled;
  uint64_t empty_bucket_visits;
  uint64_t bitmap_word_reads;
  uint64_t aliasing_violations; /* must be zero for a run to be trusted */
  uint32_t ring_slots;
  uint64_t visit_budget; /* the linear cursor's cap, for the record */
  int aborted;           /* the linear cursor ran out of budget     */
  const char *engine;    /* which engine actually ran (fallback aware) */
} dial_search;

static inline void dial_search_init(dial_search *r) {
  memset(r, 0, sizeof(*r));
}
static inline void dial_search_free(dial_search *r) {
  free(r->dist);
  r->dist = NULL;
}

static inline int64_t *dial_dist_init(int n, int source) {
  /* n and source are checked rather than trusted: every caller passes g.n >= 1,
   * but a negative n would size the allocation from a negative count and let
   * the loop below run past the buffer, and an out-of-range source would write
   * outside it. Failing loudly is the difference between a bad input and a
   * silent heap corruption. */
  if (n < 1)
    dial_die("dial_dist_init: n must be at least 1, got %d", n);
  if (source < 0 || source >= n)
    dial_die("dial_dist_init: source %d outside [0,%d)", source, n);
  int64_t *dist = (int64_t *)dial_xmalloc((size_t)n * sizeof(int64_t));
  for (int i = 0; i < n; ++i)
    dist[i] = DIAL_INF_DIST;
  dist[source] = 0;
  return dist;
}

/* ------------------------------------------------------- the bucket queue --
 */

/* Contract, because it is easy to get wrong: on the "window does not fit" path
 * below the function returns with out->dist left NULL and out->engine set to
 * "skipped_window_too_wide". A skipped run has no distance vector, so a caller
 * MUST check out->dist (or out->engine) before dereferencing it -- there is no
 * sentinel distance to compare against, because there is no array to compare
 * in. The same applies to dial_dijkstra_linear.
 *
 * This is the F3 lesson applied to the standalone queue: "it did not run" has
 * to be something a caller can observe, not something it has to infer from a
 * NULL it stumbles into. */
static inline void dial_dijkstra_bucket(const dial_graph *g, int source,
                                        uint32_t max_ring_bits,
                                        dial_search *out) {
  dial_search_init(out);
  out->engine = "bucket_bitmap";
  uint64_t window = dial_graph_window(g);
  /* Check before allocating: dial_queue_init aborts on a window above the ring
   * ceiling, and "the ring does not fit" is a result to report, not a crash. */
  if (!dial_ring_fits(window, max_ring_bits)) {
    out->engine = "skipped_window_too_wide";
    return;
  }

  double s0 = dial_now_ms();
  dial_ring_queue q;
  dial_queue_init(&q, window, /*strict=*/1, /*linear=*/0);
  double s1 = dial_now_ms();
  out->setup_ms = s1 - s0;
  out->ring_slots = dial_queue_ring_slots(&q);

  double t0 = dial_now_ms();
  int64_t *dist = dial_dist_init(g->n, source);
  dial_queue_push(&q, source, 0);
  while (!dial_queue_empty(&q)) {
    int32_t u = dial_queue_pop(&q);
    int64_t du = dial_queue_last_key(&q);
    /* u is in [0, n): it is either `source`, which dial_dist_init just range
     * checked, or some g->dst[i], and dial_graph_build range checks every CSR
     * endpoint at build time and refuses the graph otherwise. The analyzer
     * cannot connect that build-time check to this read through two pointer
     * fields (out->dist and g->dst), so it treats the index as unbounded.
     * clang 23 does not report this; clang 19 does, and both are right about
     * what they can see. The suppression has to sit on its own line directly
     * above the code -- inside the block comment above it would apply to the
     * second line of the comment instead of to the statement. */
    // NOLINTNEXTLINE(clang-analyzer-core.UndefinedBinaryOperatorResult)
    if (du != dist[u])
      continue; /* stale: a later relaxation improved u */
    out->settled++;
    for (int64_t i = g->off[u]; i < g->off[u + 1]; ++i) {
      int32_t v = g->dst[i];
      int64_t nd = du + g->wt[i];
      if (nd < dist[v]) {
        dist[v] = nd;
        dial_queue_push(&q, v, nd);
      }
    }
  }
  double t1 = dial_now_ms();

  out->time_ms = t1 - t0;
  out->dist = dist;
  out->pushes = q.st.pushes;
  out->pops = q.st.pops;
  out->empty_bucket_visits = q.st.empty_bucket_visits;
  out->bitmap_word_reads = q.st.bitmap_word_reads;
  out->aliasing_violations = q.st.aliasing_violations;
  dial_queue_destroy(&q);
}

/* ------------------------------------------------------- the linear cursor --
 */

/* Pure Dial: the same ring and the same buckets, but the cursor steps one slot
 * at a time. This is the variant the bitmap is measured against, and the one
 * that goes quadratic on a chain with wide weights. `budget` caps the number of
 * empty slots it is allowed to walk past; on reaching it the run stops and is
 * reported as aborted, because a truncated search has no distance vector worth
 * publishing. */
static inline void dial_dijkstra_linear(const dial_graph *g, int source,
                                        uint64_t budget, dial_search *out) {
  dial_search_init(out);
  out->engine = "linear_dial";
  out->visit_budget = budget;
  uint64_t window = dial_graph_window(g);
  if (!dial_ring_fits(window, DIAL_MAX_RING_BITS)) {
    out->engine = "skipped_window_too_wide";
    return;
  }

  double s0 = dial_now_ms();
  dial_ring_queue q;
  dial_queue_init(&q, window, /*strict=*/1, /*linear=*/1);
  q.visit_budget = budget;
  double s1 = dial_now_ms();
  out->setup_ms = s1 - s0;
  out->ring_slots = dial_queue_ring_slots(&q);

  double t0 = dial_now_ms();
  int64_t *dist = dial_dist_init(g->n, source);
  dial_queue_push(&q, source, 0);
  while (!dial_queue_empty(&q)) {
    int32_t u = dial_queue_pop(&q);
    if (u == DIAL_POP_BUDGET_EXHAUSTED) {
      out->aborted = 1;
      break;
    }
    int64_t du = dial_queue_last_key(&q);
    if (du != dist[u])
      continue;
    out->settled++;
    for (int64_t i = g->off[u]; i < g->off[u + 1]; ++i) {
      int32_t v = g->dst[i];
      int64_t nd = du + g->wt[i];
      if (nd < dist[v]) {
        dist[v] = nd;
        dial_queue_push(&q, v, nd);
      }
    }
  }
  double t1 = dial_now_ms();

  out->time_ms = t1 - t0;
  out->dist = out->aborted ? NULL : dist;
  if (out->aborted)
    free(dist);
  out->pushes = q.st.pushes;
  out->pops = q.st.pops;
  out->empty_bucket_visits = q.st.empty_bucket_visits;
  out->bitmap_word_reads = q.st.bitmap_word_reads;
  out->aliasing_violations = q.st.aliasing_violations;
  dial_queue_destroy(&q);
}

/* ------------------------------------------------------------- the heaps -- */

static inline void dial_dijkstra_binary(const dial_graph *g, int source,
                                        dial_search *out) {
  dial_search_init(out);
  out->engine = "binary_heap";
  dial_binary_heap q;
  bh_init(&q);
  double t0 = dial_now_ms();
  int64_t *dist = dial_dist_init(g->n, source);
  bh_push(&q, 0, source);
  while (!bh_empty(&q)) {
    dial_entry e = bh_pop(&q);
    if (e.key != dist[e.val])
      continue;
    out->settled++;
    for (int64_t i = g->off[e.val]; i < g->off[e.val + 1]; ++i) {
      int32_t v = g->dst[i];
      int64_t nd = e.key + g->wt[i];
      if (nd < dist[v]) {
        dist[v] = nd;
        bh_push(&q, nd, v);
      }
    }
  }
  double t1 = dial_now_ms();
  out->time_ms = t1 - t0;
  out->dist = dist;
  out->pushes = q.pushes;
  out->pops = q.pops;
  bh_destroy(&q);
}

static inline void dial_dijkstra_fourary(const dial_graph *g, int source,
                                         dial_search *out) {
  dial_search_init(out);
  out->engine = "fourary_heap";
  dial_fourary_heap q;
  fh_init(&q);
  double t0 = dial_now_ms();
  int64_t *dist = dial_dist_init(g->n, source);
  fh_push(&q, 0, source);
  while (!fh_empty(&q)) {
    dial_entry e = fh_pop(&q);
    if (e.key != dist[e.val])
      continue;
    out->settled++;
    for (int64_t i = g->off[e.val]; i < g->off[e.val + 1]; ++i) {
      int32_t v = g->dst[i];
      int64_t nd = e.key + g->wt[i];
      if (nd < dist[v]) {
        dist[v] = nd;
        fh_push(&q, nd, v);
      }
    }
  }
  double t1 = dial_now_ms();
  out->time_ms = t1 - t0;
  out->dist = dist;
  out->pushes = q.pushes;
  out->pops = q.pops;
  fh_destroy(&q);
}

static inline void dial_dijkstra_pairing(const dial_graph *g, int source,
                                         dial_search *out) {
  dial_search_init(out);
  out->engine = "pairing_heap";
  dial_pairing_heap q;
  ph_init(&q);
  double t0 = dial_now_ms();
  int64_t *dist = dial_dist_init(g->n, source);
  ph_push(&q, 0, source);
  while (!ph_empty(&q)) {
    dial_entry e = ph_pop(&q);
    if (e.key != dist[e.val])
      continue;
    out->settled++;
    for (int64_t i = g->off[e.val]; i < g->off[e.val + 1]; ++i) {
      int32_t v = g->dst[i];
      int64_t nd = e.key + g->wt[i];
      if (nd < dist[v]) {
        dist[v] = nd;
        ph_push(&q, nd, v);
      }
    }
  }
  double t1 = dial_now_ms();
  out->time_ms = t1 - t0;
  out->dist = dist;
  out->pushes = q.pushes;
  out->pops = q.pops;
  ph_destroy(&q);
}

/* ------------------------------------------------------------ the fallback --
 */

/* The adaptive engine: use the queue when the live window fits the ring, and a
 * heap when it does not. This is the drop-in behaviour the objective asks for,
 * and it is why arbitrary reals are a documented scope limit rather than a
 * defect -- a real-valued weight has no bounded integer scaling, so the window
 * is unbounded, the ring is not, and the heap is the correct answer. The
 * decision is taken before any queue is allocated, and which branch ran is
 * recorded in out->engine so a CSV row can never claim a speedup it did not
 * get. */
static inline void dial_dijkstra_adaptive(const dial_graph *g, int source,
                                          uint32_t max_ring_bits,
                                          dial_search *out) {
  uint64_t window = dial_graph_window(g);
  if (dial_ring_fits(window, max_ring_bits)) {
    dial_dijkstra_bucket(g, source, max_ring_bits, out);
    return;
  }
  dial_dijkstra_binary(g, source, out);
  out->engine = "binary_heap_fallback";
}

/* --------------------------------------------------------- cross-checking --
 */

/* Element-wise comparison of two distance vectors. DIAL_INF_DIST must match
 * exactly, since "both unreached" is a claim about the graph, not a number. */
static inline int dial_search_equal(const int64_t *a, const int64_t *b, int n) {
  if (!a || !b)
    return 0;
  for (int i = 0; i < n; ++i) {
    if (a[i] != b[i])
      return 0;
  }
  return 1;
}

static inline long long dial_search_first_diff(const int64_t *a,
                                               const int64_t *b, int n) {
  for (int i = 0; i < n; ++i) {
    if (a[i] != b[i])
      return i;
  }
  return -1;
}

#ifdef __cplusplus
}
#endif

#endif /* DIAL_DIJKSTRA_H */
