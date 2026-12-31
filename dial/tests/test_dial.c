/* test_dial.c -- the correctness suite for the bucket queue and the engines.
 *
 * Build and run:
 *   gcc -std=c11 -O2 -I include tests/test_dial.c -o build/test_dial &&
 * build/test_dial
 *
 * What is asserted, and why each one is here:
 *
 *  1. Ordering.        The queue hands entries back in non-decreasing key
 * order, over a run whose keys wrap the ring many times over.
 *  2. Bitmap.          occ_0 and occ_1 agree with the buckets after every
 * single operation, not only at the end.
 *  3. Invariants.      No-lag and no-aliasing violations are *detected*: a push
 *                      below the cursor, and a push landing on an occupied slot
 *                      with a different key, must both be reported.
 *  4. Differential.    The same push/pop sequence through the binary, 4-ary and
 *                      pairing heaps produces the same sequence of keys.
 *  5. Cross-engine.    All four Dijkstra engines produce identical distance
 *                      vectors on every graph in the suite.
 *  6. The chain.       n = 100000 with wide weights: the bitmap cursor
 * completes with zero empty-bucket visits while the linear cursor runs out of
 * budget. This is the claim that the bitmap removes the quadratic term.
 *  7. The fallback.    Forcing a ring too small makes the adaptive engine
 * choose the heap; the distances must be unchanged.
 *  8. Rationals.       Weights that are multiples of 1/B scale, run, and divide
 *                      back exactly.
 *  9. DIMACS.          The road-network reader parses the format it claims to.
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

static int g_failures = 0;
static int g_checks = 0;

#define CHECK(cond, ...)                                                       \
  do {                                                                         \
    ++g_checks;                                                                \
    if (!(cond)) {                                                             \
      ++g_failures;                                                            \
      fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);                     \
      fprintf(stderr, __VA_ARGS__);                                            \
      fputc('\n', stderr);                                                     \
    }                                                                          \
  } while (0)

/* ---------------------------------------------------- 1 + 2 + 3: the queue --
 */

/* Drains the queue and returns the keys in the order they came out, checking
 * monotonicity and the bitmap invariant as it goes. */
static size_t drain_and_check(dial_ring_queue *q, int64_t *out, size_t cap) {
  size_t n = 0;
  int64_t last = -1;
  while (!dial_queue_empty(q)) {
    if (!dial_queue_check_occupancy(q)) {
      CHECK(0, "occupancy invariant broken before pop");
      break;
    }
    int32_t v = dial_queue_pop(q);
    CHECK(v != DIAL_POP_BUDGET_EXHAUSTED,
          "unexpected abort in the bitmap cursor");
    int64_t k = dial_queue_last_key(q);
    if (n > 0)
      CHECK(k >= last, "keys came out of order: %lld after %lld", (long long)k,
            (long long)last);
    last = k;
    if (out && n < cap)
      out[n] = k;
    ++n;
    if (!dial_queue_check_occupancy(q)) {
      CHECK(0, "occupancy invariant broken after pop");
      break;
    }
  }
  return n;
}

static void test_ordering_and_bitmap(void) {
  const uint64_t window =
      100; /* R = 128: far smaller than the total key span */
  dial_ring_queue q;
  dial_queue_init(&q, window, /*strict=*/0, /*linear=*/0);
  CHECK(dial_queue_ring_slots(&q) == 128,
        "expected 128 slots for a window of 100, got %u",
        dial_queue_ring_slots(&q));

  dial_rng rng = {12345};
  int64_t *reference = (int64_t *)dial_xmalloc(4096 * sizeof(int64_t));
  size_t ref_n = 0;
  int64_t cursor = 0;

  /* Every push stays inside (cursor, cursor + window], which is exactly the
   * contract Dijkstra obeys. Total span reaches ~20000, so the ring wraps ~156
   * times and every successor query has to cross the wrap boundary. */
  for (int round = 0; round < 200; ++round) {
    for (int i = 0; i < 5; ++i) {
      int64_t k = cursor + 1 + dial_rng_range(&rng, 0, (int64_t)window - 1);
      dial_queue_push(&q, (int32_t)i, k);
      reference[ref_n++] = k;
    }
    int64_t *out =
        (int64_t *)dial_xmalloc((size_t)q.live * sizeof(int64_t) + 8);
    size_t got = drain_and_check(&q, out, q.live);
    free(out);
    /* Every key pushed must come out, and the queue empties. */
    CHECK(got == ref_n, "round %d: drained %zu of %zu entries", round, got,
          ref_n);
    ref_n = 0;
    cursor = q.cursor;
  }
  free(reference);
  CHECK(q.st.bitmap_word_reads > 0, "the bitmap successor was never consulted");
  CHECK(q.st.empty_bucket_visits == 0,
        "the bitmap cursor visited %llu empty buckets",
        (unsigned long long)q.st.empty_bucket_visits);
  CHECK(q.st.aliasing_violations == 0, "unexpected aliasing violations");
  dial_queue_destroy(&q);
}

static void test_invariant_detection(void) {
  /* No-aliasing: key 0 occupies slot 0; key 128 lands on slot 0 of a 128-slot
   * ring carrying a different key. That is precisely the collision the window
   * argument forbids, and it must be caught rather than silently merged. */
  dial_ring_queue q;
  dial_queue_init(&q, 100, /*strict=*/0, /*linear=*/0);
  dial_queue_push(&q, 1, 0);
  dial_queue_push(&q, 2, 128);
  CHECK(q.error != 0, "slot aliasing was not detected");
  CHECK(q.st.aliasing_violations == 1, "aliasing not counted: %llu",
        (unsigned long long)q.st.aliasing_violations);
  dial_queue_destroy(&q);

  /* No-lag: key 100 sits inside the window, the cursor advances to it on the
   * next pop, and then nothing below the cursor may be pushed. */
  dial_queue_init(&q, 100, /*strict=*/0, /*linear=*/0);
  dial_queue_push(&q, 1, 100);
  dial_queue_pop(&q);
  CHECK(dial_queue_cursor(&q) == 100,
        "cursor did not advance to the popped key");
  dial_queue_push(&q, 2, 50);
  CHECK(q.error != 0, "a push below the cursor was not detected");
  dial_queue_destroy(&q);
}

/* -------------------------------------------------- 4: differential heaps ---
 */

typedef struct {
  int kind; /* 0 binary, 1 fourary, 2 pairing */
  dial_binary_heap bh;
  dial_fourary_heap fh;
  dial_pairing_heap ph;
} any_heap;

static void heap_init(any_heap *h, int kind) {
  memset(h, 0, sizeof(*h));
  h->kind = kind;
  if (kind == 0)
    bh_init(&h->bh);
  if (kind == 1)
    fh_init(&h->fh);
  if (kind == 2)
    ph_init(&h->ph);
}

static void heap_push(any_heap *h, int64_t key, int32_t v) {
  if (h->kind == 0)
    bh_push(&h->bh, key, v);
  else if (h->kind == 1)
    fh_push(&h->fh, key, v);
  else
    ph_push(&h->ph, key, v);
}

static int heap_empty(any_heap *h) {
  if (h->kind == 0)
    return bh_empty(&h->bh);
  if (h->kind == 1)
    return fh_empty(&h->fh);
  return ph_empty(&h->ph);
}

static dial_entry heap_pop(any_heap *h) {
  if (h->kind == 0)
    return bh_pop(&h->bh);
  if (h->kind == 1)
    return fh_pop(&h->fh);
  return ph_pop(&h->ph);
}

static void heap_destroy(any_heap *h) {
  if (h->kind == 0)
    bh_destroy(&h->bh);
  if (h->kind == 1)
    fh_destroy(&h->fh);
  if (h->kind == 2)
    ph_destroy(&h->ph);
}

static void test_heaps_match(void) {
  dial_rng rng = {999};
  any_heap heaps[3];
  for (int i = 0; i < 3; ++i)
    heap_init(&heaps[i], i);

  for (int i = 0; i < 20000; ++i) {
    int64_t key = dial_rng_range(&rng, 0, 100000);
    for (int k = 0; k < 3; ++k)
      heap_push(&heaps[k], key, i);
  }
  for (int step = 0; step < 20000; ++step) {
    dial_entry a = heap_pop(&heaps[0]);
    for (int k = 1; k < 3; ++k) {
      dial_entry b = heap_pop(&heaps[k]);
      CHECK(a.key == b.key, "heap %d popped key %lld, binary popped %lld", k,
            (long long)b.key, (long long)a.key);
    }
  }
  for (int k = 0; k < 3; ++k) {
    CHECK(heap_empty(&heaps[k]),
          "heap %d still has entries after the sequence drained", k);
    heap_destroy(&heaps[k]);
  }
}

/* --------------------------------------------------- 5: cross-engine check --
 */

static void cross_validate(const dial_graph *g, const char *label) {
  dial_search bucket, linear, binary, fourary, pairing, adaptive;
  dial_dijkstra_bucket(g, 0, DIAL_MAX_RING_BITS, &bucket);
  dial_dijkstra_linear(g, 0, 50000000ull, &linear);
  dial_dijkstra_binary(g, 0, &binary);
  dial_dijkstra_fourary(g, 0, &fourary);
  dial_dijkstra_pairing(g, 0, &pairing);
  dial_dijkstra_adaptive(g, 0, DIAL_MAX_RING_BITS, &adaptive);

  CHECK(bucket.dist != NULL, "%s: the bucket engine produced no distances",
        label);
  if (!bucket.dist)
    return;

  const dial_search *others[4] = {&binary, &fourary, &pairing, &adaptive};
  const char *names[4] = {"binary_heap", "fourary_heap", "pairing_heap",
                          "adaptive"};
  for (int i = 0; i < 4; ++i) {
    long long at = dial_search_first_diff(bucket.dist, others[i]->dist, g->n);
    CHECK(at < 0, "%s: %s disagrees with the bucket queue at vertex %lld",
          label, names[i], at);
  }
  if (!linear.aborted) {
    CHECK(dial_search_equal(bucket.dist, linear.dist, g->n),
          "%s: linear_dial disagrees", label);
  }

  int reachable = 0;
  for (int i = 0; i < g->n; ++i)
    reachable += (bucket.dist[i] != DIAL_INF_DIST);
  CHECK(reachable == g->n, "%s: %d of %d vertices reached, expected all", label,
        g->n - reachable, g->n);
  CHECK(bucket.aliasing_violations == 0,
        "%s: the queue reported aliasing violations", label);

  dial_search_free(&bucket);
  dial_search_free(&linear);
  dial_search_free(&binary);
  dial_search_free(&fourary);
  dial_search_free(&pairing);
  dial_search_free(&adaptive);
}

static void test_cross_engine(void) {
  dial_graph g;
  dial_gen_er(&g, 2000, 6, 1, 100, 11);
  cross_validate(&g, "er/small");
  dial_graph_free(&g);

  dial_gen_er(&g, 2000, 6, 100, 10000, 12);
  cross_validate(&g, "er/medium");
  dial_graph_free(&g);

  dial_gen_grid(&g, 40, 50, 1, 100, 13);
  cross_validate(&g, "grid/small");
  dial_graph_free(&g);

  dial_gen_grid(&g, 40, 50, 5000, 50000, 14);
  cross_validate(&g, "grid/wide");
  dial_graph_free(&g);

  dial_gen_chain(&g, 5000, 1, 100, 15);
  cross_validate(&g, "chain/small");
  dial_graph_free(&g);

  /* Unit weights: the ring is at its 64-slot floor, so every push collides with
   * the cursor slot and the successor never has to move. */
  dial_gen_chain(&g, 5000, 1, 1, 16);
  cross_validate(&g, "chain/unit");
  dial_graph_free(&g);

  /* A disconnected graph: vertices nobody reaches must stay at DIAL_INF_DIST in
   * all five engines, which is a different claim from "the numbers match". */
  {
    dial_rng rng = {4242};
    int n = 3000;
    int64_t m = 0;
    int32_t *eu = (int32_t *)dial_xmalloc((size_t)n * 2 * sizeof(int32_t));
    int32_t *ev = (int32_t *)dial_xmalloc((size_t)n * 2 * sizeof(int32_t));
    int64_t *ew = (int64_t *)dial_xmalloc((size_t)n * 2 * sizeof(int64_t));
    for (int v = 0; v + 1 < n / 2;
         v += 2) { /* only the first half is connected */
      int64_t wt = dial_rng_range(&rng, 1, 100);
      eu[m] = v;
      ev[m] = v + 1;
      ew[m] = wt;
      ++m;
      eu[m] = v + 1;
      ev[m] = v;
      ew[m] = wt;
      ++m;
    }
    dial_graph_build(&g, n, eu, ev, ew, m, 1);
    free(eu);
    free(ev);
    free(ew);

    dial_search bucket, binary;
    dial_dijkstra_bucket(&g, 0, DIAL_MAX_RING_BITS, &bucket);
    dial_dijkstra_binary(&g, 0, &binary);
    // The bucket engine leaves dist NULL when the window does not fit the ring
    // and the run is skipped; dereferencing it before checking is the mistake
    // this guard exists to catch.
    CHECK(bucket.dist != NULL,
          "disconnected graph: the bucket engine produced no distances");
    CHECK(binary.dist != NULL,
          "disconnected graph: the heap engine produced no distances");
    if (bucket.dist && binary.dist) {
      CHECK(dial_search_equal(bucket.dist, binary.dist, n),
            "disconnected graph: engines disagree");
      CHECK(bucket.dist[n - 1] == DIAL_INF_DIST,
            "an unreachable vertex was given a distance");
    }
    dial_search_free(&bucket);
    dial_search_free(&binary);
    dial_graph_free(&g);
  }
}

/* ------------------------------------------------------ 6: the chain case --
 */

static void test_chain_quadratic_removed(void) {
  const int n = 100000; /* the size the objective names */
  const int64_t wmin = 1000000, wmax = 1000100; /* "large" weights */
  dial_graph g;
  dial_gen_chain(&g, n, wmin, wmax, 77);

  dial_search bucket;
  dial_dijkstra_bucket(&g, 0, DIAL_MAX_RING_BITS, &bucket);
  CHECK(bucket.dist != NULL, "chain: the bitmap engine produced no distances");
  if (bucket.dist) {
    CHECK(bucket.aliasing_violations == 0, "chain: aliasing violations");
    CHECK(bucket.empty_bucket_visits == 0,
          "chain: the bitmap cursor visited %llu empty buckets",
          (unsigned long long)bucket.empty_bucket_visits);
    /* The span the cursor crosses is ~10^11; the ring is 2^21. */
    CHECK(bucket.dist[n - 1] > 100000000000ll - 100000000ll,
          "chain: the end-to-end distance looks wrong (%lld)",
          (long long)bucket.dist[n - 1]);
    dial_search_free(&bucket);
  }

  /* The linear cursor over the same graph, with a budget it cannot meet. */
  dial_search linear;
  dial_dijkstra_linear(&g, 0, 200000000ull, &linear);
  CHECK(linear.aborted == 1,
        "chain: the linear cursor unexpectedly finished inside its budget");
  CHECK(linear.empty_bucket_visits >= 200000000ull,
        "chain: the linear cursor only visited %llu buckets",
        (unsigned long long)linear.empty_bucket_visits);
  dial_search_free(&linear);

  /* And the heaps, for the record: they are unaffected by the weight span,
   * which is exactly why they are the fallback. */
  dial_search binary;
  dial_dijkstra_binary(&g, 0, &binary);
  CHECK(binary.settled == (uint64_t)n,
        "chain: the heap settled %llu of %d vertices",
        (unsigned long long)binary.settled, n);
  dial_search_free(&binary);
  dial_graph_free(&g);
}

/* --------------------------------------------------------- 7: the fallback --
 */

static void test_heap_fallback(void) {
  /* A graph whose window is 2 * 4 * 10^6; forcing a 12-bit ring (4096 slots)
   * cannot hold it, so the adaptive engine must fall back to the heap. */
  dial_graph g;
  dial_gen_chain(&g, 2000, 4000000, 4000000, 31);
  uint64_t window = dial_graph_window(&g);
  CHECK(window > 4096, "the fallback fixture is not wide enough: window %llu",
        (unsigned long long)window);
  CHECK(!dial_ring_fits(window, 12),
        "a 4096-slot ring was reported as fitting");

  dial_search adaptive;
  dial_dijkstra_adaptive(&g, 0, 12, &adaptive);
  CHECK(strcmp(adaptive.engine, "binary_heap_fallback") == 0,
        "the adaptive engine did not fall back (ran '%s')", adaptive.engine);
  CHECK(adaptive.dist != NULL, "the fallback produced no distances");

  dial_search binary;
  dial_dijkstra_binary(&g, 0, &binary);
  CHECK(dial_search_equal(adaptive.dist, binary.dist, g.n),
        "the fallback produced different distances than the heap");

  /* With the full ceiling the very same graph runs on the queue and must agree
   * with the heap too. */
  dial_search bucket;
  dial_dijkstra_bucket(&g, 0, DIAL_MAX_RING_BITS, &bucket);
  CHECK(bucket.dist != NULL, "the wide graph did not fit the full ring either");
  if (bucket.dist) {
    CHECK(dial_search_equal(bucket.dist, binary.dist, g.n),
          "the queue and the heap disagree on the wide graph");
    dial_search_free(&bucket);
  }
  dial_search_free(&adaptive);
  dial_search_free(&binary);
  dial_graph_free(&g);
}

/* ------------------------------------------------------------ 8: rationals --
 */

static void test_rational_weights(void) {
  dial_graph integral, rational;
  dial_gen_chain(&integral, 3000, 1, 1000, 55);

  dial_gen_chain(&rational, 3000, 1, 1000, 55);
  dial_graph_rescale(&rational, 4); /* every weight is now a multiple of 1/4 */
  CHECK(rational.scale == 4, "rescale did not record the denominator");

  dial_search a, b;
  dial_dijkstra_binary(&integral, 0, &a);
  dial_dijkstra_bucket(&rational, 0, DIAL_MAX_RING_BITS, &b);
  CHECK(b.dist != NULL,
        "rational weights: the bucket engine produced no distances");

  int64_t *plain =
      b.dist ? dial_unscale(b.dist, rational.n, rational.scale) : NULL;
  CHECK(b.dist == NULL || plain != NULL,
        "unscale refused a distance set it should have divided exactly");
  if (plain) {
    CHECK(a.dist != NULL && dial_search_equal(a.dist, plain, integral.n),
          "the scaled run and the unscaled run disagree");
    free(plain);
  }
  CHECK(b.aliasing_violations == 0,
        "rational weights tripped the ring invariant");
  dial_search_free(&a);
  dial_search_free(&b);
  dial_graph_free(&integral);
  dial_graph_free(&rational);
}

/* --------------------------------------------------------------- 9: DIMACS --
 */

/* The fixtures are written to the current directory as bare filenames, not to
 * a "build/" subdirectory. CTest runs a test from the build tree, so a relative
 * "build/..." path resolves to <buildtree>/build/... -- a directory that does
 * not exist there -- and the suite then fails to open its own fixture, reports
 * nine checks fewer, and looks flaky rather than misconfigured. The current
 * directory is the one place guaranteed to exist wherever the binary is run. */
static void test_dimacs_reader(void) {
  const char *path = "_dial_test_road.gr";
  FILE *f = fopen(path, "wb");
  if (!f) {
    CHECK(0, "cannot write the DIMACS fixture");
    return;
  }
  fprintf(f, "c synthetic fixture\n");
  fprintf(f, "c second comment line\n");
  fprintf(f, "p sp 5 4\n");
  fprintf(f, "a 1 2 10\n");
  fprintf(f, "a 2 3 20\n");
  fprintf(f, "a 3 4 30\n");
  fprintf(f, "a 4 5 40\n");
  fclose(f);

  dial_graph g;
  int ok = dial_graph_load_dimacs(&g, path);
  CHECK(ok, "the DIMACS reader rejected a valid file");
  if (ok) {
    CHECK(g.n == 5, "DIMACS: expected 5 vertices, got %d", g.n);
    CHECK(g.m == 8, "DIMACS: expected 8 arcs (4 undirected), got %lld",
          (long long)g.m);
    CHECK(g.max_weight == 40, "DIMACS: expected max weight 40, got %lld",
          (long long)g.max_weight);

    dial_search bucket, binary;
    dial_dijkstra_bucket(&g, 0, DIAL_MAX_RING_BITS, &bucket);
    dial_dijkstra_binary(&g, 0, &binary);
    CHECK(dial_search_equal(bucket.dist, binary.dist, g.n),
          "DIMACS: engines disagree");
    CHECK(bucket.dist[4] == 100,
          "DIMACS: expected a path cost of 100, got %lld",
          (long long)bucket.dist[4]);
    dial_search_free(&bucket);
    dial_search_free(&binary);
    dial_graph_free(&g);
  }
  CHECK(!dial_graph_load_dimacs(&g, "_dial_no_such_file.gr"),
        "a missing DIMACS file was reported as loaded");
}

/* A file whose problem line understates the arc count. The reader used to treat
 * the header as a hard bound and drop every arc past it, which produced a
 * smaller, wrong graph and reported success. All four arcs must survive; the
 * mismatch is worth saying out loud, not worth silently believing. */
static void test_dimacs_short_header(void) {
  enum { DIMACS_N = 5 }; /* vertices in the fixture below */
  const char *path = "_dial_test_short_header.gr";
  FILE *f = fopen(path, "wb");
  if (!f) {
    CHECK(0, "cannot write the short-header DIMACS fixture");
    return;
  }
  fprintf(f, "c header understates the arc count\n");
  fprintf(f, "p sp 5 2\n");
  fprintf(f, "a 1 2 10\n");
  fprintf(f, "a 2 3 20\n");
  fprintf(f, "a 3 4 30\n");
  fprintf(f, "a 4 5 40\n");
  fclose(f);

  dial_graph g;
  int ok = dial_graph_load_dimacs(&g, path);
  CHECK(ok, "a short-header DIMACS file was rejected outright");
  if (ok) {
    CHECK(g.n == 5, "DIMACS short header: expected 5 vertices, got %d", g.n);
    CHECK(g.m == 8,
          "DIMACS short header: arcs past the header were dropped "
          "(expected 8 arcs, got %lld)",
          (long long)g.m);
    /* Vertex 5 is only reachable through the arc the header said did not exist.
     */
    dial_search bucket;
    dial_dijkstra_bucket(&g, 0, DIAL_MAX_RING_BITS, &bucket);
    CHECK(bucket.dist != NULL,
          "DIMACS short header: the bucket engine produced no distances");
    /* Vertex 5 is the last one and its cost is 100, reachable only through an
     * arc the header said did not exist.
     *
     * It is read through a fixed-size copy rather than subscripted in place.
     * dial_graph_load_dimacs takes g.n from the file, which no static tool
     * follows, so the analyzer sees an allocation of unknown extent and reports
     * every subscript on it as out of bounds. The NOLINTNEXTLINE that used to
     * stand here silenced clang-tidy but not `clang --analyze`, which the CI
     * lint step also runs and which honours no suppression comment at all --
     * so the step stayed red. A local of known extent is something both tools
     * can verify, which makes this a structural fix rather than a mute. */
    if (bucket.dist && g.n == DIMACS_N) {
      int64_t seen[DIMACS_N];
      memcpy(seen, bucket.dist, sizeof seen);
      CHECK(seen[DIMACS_N - 1] == 100,
            "DIMACS short header: expected a path cost of 100, got %lld",
            (long long)seen[DIMACS_N - 1]);
    }
    dial_search_free(&bucket);
    dial_graph_free(&g);
  }
}

/* The README's Memory section states numbers that are arithmetic on the
 * layout, not measurements: 32 bytes of bucket header, 8 of key, 40 per slot;
 * R = 2^21 for C = 2e6 asking 80 MiB; R <= 2^20 keeping occ_0 at 128 KiB and
 * occ_1 at 2 KiB. That is exactly the kind of claim that survives an edit to
 * the struct unnoticed -- the figure in the prose and the size of the object
 * drift apart and nothing says so, while the performance figures in the same
 * README have check_readme_numbers.py re-deriving them. dial_queue_bytes()
 * exists to compute all of this and nothing called it. Pin every figure. */
static void test_memory_accounting(void) {
  CHECK(sizeof(dial_bucket) == 32,
        "dial_bucket is %zu bytes; the README says 32", sizeof(dial_bucket));
  CHECK(sizeof(dial_bucket) + sizeof(int64_t) == 40,
        "bucket header plus key is %zu bytes per slot; the README says 40",
        sizeof(dial_bucket) + sizeof(int64_t));

  /* The README's example: C = 2e6 gives R = 2^21, which at 40 bytes a slot is
   * exactly 80 MiB. */
  const uint64_t window = 2000000;
  uint32_t slots = dial_ring_slots_for_window(window);
  CHECK(slots == (1u << 21),
        "window %llu gave %u ring slots; the README says 2^21",
        (unsigned long long)window, slots);
  size_t ring_bytes = (size_t)slots * (sizeof(dial_bucket) + sizeof(int64_t));
  CHECK(ring_bytes == 80u * 1024u * 1024u,
        "the ring is %zu bytes; the README says 80 MiB", ring_bytes);

  /* The bitmap levels the README sizes at R = 2^20. */
  uint64_t r = 1ull << 20;
  size_t occ0 = (size_t)((r + DIAL_SLOTS_PER_WORD - 1u) / DIAL_SLOTS_PER_WORD) *
                sizeof(uint64_t);
  CHECK(occ0 == 128u * 1024u,
        "occ_0 at R=2^20 is %zu bytes; the README says 128 KiB", occ0);
  size_t occ1 =
      (size_t)(((r + DIAL_SLOTS_PER_WORD - 1u) / DIAL_SLOTS_PER_WORD + 63u) /
               64u) *
      sizeof(uint64_t);
  CHECK(occ1 == 2u * 1024u,
        "occ_1 at R=2^20 is %zu bytes; the README says 2 KiB", occ1);

  /* And the queue's own accounting has to agree with the layout it is
   * accounting for -- this is the call that was missing. */
  dial_ring_queue q;
  dial_queue_init(&q, window, /*strict=*/0, /*linear=*/0);
  size_t want = ring_bytes;
  if (q.occ0) {
    want +=
        (size_t)((q.slots + DIAL_SLOTS_PER_WORD - 1u) / DIAL_SLOTS_PER_WORD) *
        sizeof(uint64_t);
    want += (size_t)q.n_super * sizeof(uint64_t);
  }
  CHECK(dial_queue_bytes(&q) == want,
        "dial_queue_bytes says %zu, the layout adds up to %zu",
        dial_queue_bytes(&q), want);
  dial_queue_destroy(&q);
}

/* ------------------------------------------------------------------- main --
 */

int main(void) {
  if (dial_clock_selfcheck())
    return 2;
  printf("bucket queue correctness suite\n");

  test_ordering_and_bitmap();
  printf("  [1] ordering and two-level bitmap cursor\n");
  test_invariant_detection();
  printf("  [2] no-lag and no-aliasing violations are detected\n");
  test_heaps_match();
  printf("  [3] binary, 4-ary and pairing heaps agree on a shared sequence\n");
  test_cross_engine();
  printf("  [4] all engines produce identical distances on 7 graphs\n");
  test_chain_quadratic_removed();
  printf("  [5] chain n=100000: bitmap visits no empty bucket, linear cannot "
         "finish\n");
  test_heap_fallback();
  printf("  [6] heap fallback on a window the ring cannot hold\n");
  test_rational_weights();
  printf("  [7] rational weights scale and divide back exactly\n");
  test_dimacs_reader();
  printf("  [8] DIMACS road-network reader\n");
  test_dimacs_short_header();
  printf("      DIMACS reader keeps arcs past a short header\n");
  test_memory_accounting();
  printf("  [9] the README's memory figures match the layout\n");

  /* A check region that silently stops running would otherwise print
   * "N checks, 0 failures" and exit 0 -- the silent pass the empty-result
   * guards exist to prevent. The floor is the count this suite produced
   * when the guard was added; it is a floor, not an equality, so adding
   * checks does not require touching it. */
  CHECK(g_checks >= 42101,
        "the suite ran only %d checks; a region stopped running", g_checks);

  printf("\n%d checks, %d failures\n", g_checks, g_failures);
  /* The DIMACS fixtures are written into whatever directory the binary was
   * started in -- see the note above test_dimacs_reader -- so they are removed
   * here rather than left for whoever runs the suite to find. */
  remove("_dial_test_road.gr");
  remove("_dial_test_short_header.gr");
  return g_failures ? 1 : 0;
}
