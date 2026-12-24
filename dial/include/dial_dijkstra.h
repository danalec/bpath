/* Dijkstra drivers over dial_ring_queue and reference heaps. */

#ifndef DIAL_DIJKSTRA_H
#define DIAL_DIJKSTRA_H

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

static inline void dial_dijkstra_bucket(const dial_graph *g, int source,
                                        uint32_t max_ring_bits,
                                        dial_search *out) {
  dial_search_init(out);
  out->engine = "bucket_bitmap";
  uint64_t window = dial_graph_window(g);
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
    // NOLINTNEXTLINE(clang-analyzer-core.UndefinedBinaryOperatorResult) -- u <
    // g->n from valid CSR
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
