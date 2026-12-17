// The hardening tests behind the testing track. Run directly,
// or through the CMake `check` target; the ASan/UBSan presets run it too
// (C6). Everything here is self-contained -- its own reference
// implementations included -- so it shares no code with the engines and
// no bug can cancel out between them.
//
//   C1  rand_below: termination across n, chi-squared uniformity
//   C2  workspace-reuse stress: repeated and interleaved calls
//   C3  heap invariants: push_dec/pop_min against a sorted reference
//   C4  adversarial graph corpus: the pathological shapes
//   C5  property harness: random graphs x seeds x budgets vs reference
//   C10 ring-boundary construction: two live entries at the window edge
//   C11 benchmark source selection: the measured source owns an arc and
//       covers the graph, on a fixture and on the real generator
//   F3  graph precondition validator: dmmsy_graph_ok accepts what the
//       engines can run and refuses the CSRs that fault them
#include "../include/common.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_failures = 0;

#define CHECK(cond, ...)                                                       \
  do {                                                                         \
    if (!(cond)) {                                                             \
      g_failures++;                                                            \
      printf("FAIL %s:%d: ", __FILE__, __LINE__);                              \
      printf(__VA_ARGS__);                                                     \
      printf("\n");                                                            \
    }                                                                          \
  } while (0)

// ---------------------------------------------------------------------------
// Independent references
// ---------------------------------------------------------------------------

// Bellman-Ford multi-source under the composition's contract: in-budget
// labels exact (B = 0 means unbounded, boundary inclusive), nothing
// written above the budget except the seeds' own given labels.
static void bf_multi(CSRGraph *g, const node_t *src, const weight_t *sd,
                     node_t len, weight_t B, weight_t *d, node_t *pr) {
  const int bounded = (B > 0.0);
  for (node_t i = 0; i < g->n; i++) {
    d[i] = WEIGHT_MAX;
    pr[i] = NODE_MAX;
  }
  for (node_t i = 0; i < len; i++)
    if (sd[i] != WEIGHT_MAX)
      d[src[i]] = sd[i];
  for (int changed = 1; changed;) {
    changed = 0;
    for (node_t u = 0; u < g->n; u++) {
      if (d[u] == WEIGHT_MAX)
        continue;
      for (node_t i = g->offset[u]; i < g->offset[u + 1]; i++) {
        node_t v = g->edges[i].v;
        weight_t nd = d[u] + g->edges[i].w;
        if (nd < d[v] && (!bounded || nd <= B)) {
          d[v] = nd;
          pr[v] = u;
          changed = 1;
        }
      }
    }
  }
}

static int d_eq(weight_t a, weight_t b) {
  if (a == WEIGHT_MAX && b == WEIGHT_MAX)
    return 1;
  if (a == WEIGHT_MAX || b == WEIGHT_MAX)
    return 0;
  return fabs(a - b) <= 1e-6 * (1.0 + fabs(a));
}

// Mismatch count between two label arrays, exact. The parity gate asserts
// zero; the negative control asserts non-zero on a corrupted copy, which
// is how the gate proves it can fail instead of trusting that it would.
static int d_diff_count(const weight_t *a, const weight_t *b, node_t n) {
  int bad = 0;
  for (node_t i = 0; i < n; i++)
    if (!(a[i] == b[i]))
      bad++;
  return bad;
}

// Every predecessor chain must reach a root (pr == NODE_MAX) in at most n
// steps. A cycle of equal-cost arcs is locally optimal and passes the
// distance comparison while making path reconstruction hang -- the
// tie-graph 7 <-> 2-cycle is exactly that shape.
static void check_pr_terminates(const char *what, const node_t *pr,
                                const weight_t *d, node_t n) {
  for (node_t v = 0; v < n; v++) {
    if (d[v] == WEIGHT_MAX)
      continue;
    node_t cur = v;
    node_t steps = 0;
    while (pr[cur] != NODE_MAX && steps <= n) {
      if (pr[cur] >= n) {
        CHECK(0, "%s: pr chain from %llu leaves the graph at %llu", what,
              NODE_U(v), NODE_U(pr[cur]));
        return;
      }
      cur = pr[cur];
      steps++;
    }
    CHECK(pr[cur] == NODE_MAX,
          "%s: pr chain from %llu has no root within %llu steps", what,
          NODE_U(v), NODE_U(n));
  }
}

static void check_multi(const char *what, CSRGraph *g, const node_t *src,
                        const weight_t *sd, node_t len, weight_t B,
                        int check_preds) {
  // Every multi-source face runs against the same Bellman-Ford contract:
  // the bucket composition and the two heap-base variants. The engines
  // share one output buffer on purpose, poisoned before each invocation.
  typedef dmmsy_status (*bmspf)(const CSRGraph *, const node_t *,
                                const weight_t *, node_t, weight_t, weight_t *,
                                node_t *);
  static const struct {
    const char *name;
    bmspf fn;
  } engines[] = {
      {"bmsp_bpath", bmsp_bpath},
      {"bmsp_duan", bmsp_duan},
      {"bmsp_duan_research", bmsp_duan_research},
  };
  weight_t *d_ref = (weight_t *)xmalloc(sizeof(weight_t) * g->n);
  weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * g->n);
  node_t *pr_ref = (node_t *)xmalloc(sizeof(node_t) * g->n);
  node_t *pr = (node_t *)xmalloc(sizeof(node_t) * g->n);
  bf_multi(g, src, sd, len, B, d_ref, pr_ref);

  for (unsigned e = 0; e < sizeof(engines) / sizeof(engines[0]); e++) {
    for (node_t i = 0; i < g->n; i++) {
      d[i] = (weight_t)NAN;
      pr[i] = NODE_MAX - 1;
    }
    CHECK(engines[e].fn(g, src, sd, len, B, d, pr) == DMMSY_OK,
          "%s: %s did not return OK", what, engines[e].name);
    // Under DIAL_WINDOW_CHECK (the check builds) a push outside the ring
    // window is counted even when the distances happen to come out right;
    // every other build leaves the counter at zero and this passes
    // trivially (and the heap engines never touch the ring at all).
    {
      CompositionStats cs;
      bpath_composition_stats(&cs);
      CHECK(cs.window_overflows == 0,
            "%s: %s: %llu push(es) landed outside the ring window", what,
            engines[e].name, (unsigned long long)cs.window_overflows);
      bpath_composition_reset();
    }
    check_pr_terminates(what, pr, d, g->n);
    for (node_t i = 0; i < g->n; i++) {
      if (!d_eq(d[i], d_ref[i])) {
        CHECK(0,
              "%s: %s d[%llu]=%g reference %g (n=%llu m=%llu len=%llu "
              "B=%g)",
              what, engines[e].name, NODE_U(i), (double)d[i], (double)d_ref[i],
              NODE_U(g->n), NODE_U(g->m), NODE_U(len), (double)B);
        break;
      }
      if (check_preds && pr[i] != pr_ref[i]) {
        CHECK(0,
              "%s: %s pr[%llu]=%llu reference %llu (n=%llu m=%llu "
              "len=%llu B=%g)",
              what, engines[e].name, NODE_U(i), NODE_U(pr[i]),
              NODE_U(pr_ref[i]), NODE_U(g->n), NODE_U(g->m), NODE_U(len),
              (double)B);
        break;
      }
    }
  }
  free(d_ref);
  free(d);
  free(pr_ref);
  free(pr);
}

// SSSP: every engine against the Bellman-Ford single-source case. The
// engines share one output buffer on purpose, so it is poisoned before
// each invocation: an entry an engine forgets to write would otherwise
// keep the previous engine's correct value and pass the comparison.
static void check_sssp(const char *what, CSRGraph *g, node_t s) {
  typedef dmmsy_status (*sspf)(const CSRGraph *, node_t, weight_t *, node_t *);
  static const struct {
    const char *name;
    sspf fn;
  } engines[] = {
      {"dijkstra_ref", dijkstra_ref},
      {"ssp_duan", ssp_duan},
      {"ssp_duan_research", ssp_duan_research},
      {"ssp_bpath", ssp_bpath},
  };
  weight_t *d_ref = (weight_t *)xmalloc(sizeof(weight_t) * g->n);
  weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * g->n);
  node_t *pr_ref = (node_t *)xmalloc(sizeof(node_t) * g->n);
  node_t *pr = (node_t *)xmalloc(sizeof(node_t) * g->n);
  node_t one[1] = {s};
  weight_t zero[1] = {0.0};
  bf_multi(g, one, zero, 1, 0.0, d_ref, pr_ref);
  check_pr_terminates("reference", pr_ref, d_ref, g->n);

  for (unsigned e = 0; e < sizeof(engines) / sizeof(engines[0]); e++) {
    for (node_t i = 0; i < g->n; i++) {
      d[i] = (weight_t)NAN;
      pr[i] = NODE_MAX - 1;
    }
    CHECK(engines[e].fn(g, s, d, pr) == DMMSY_OK, "%s: %s did not return OK",
          what, engines[e].name);
    for (node_t i = 0; i < g->n; i++)
      if (!d_eq(d[i], d_ref[i])) {
        CHECK(0, "%s: %s d[%llu]=%g reference %g", what, engines[e].name,
              NODE_U(i), (double)d[i], (double)d_ref[i]);
        break;
      }
    check_pr_terminates(what, pr, d, g->n);
  }
  free(d_ref);
  free(d);
  free(pr_ref);
  free(pr);
}

// ---------------------------------------------------------------------------
// Small graph builders
// ---------------------------------------------------------------------------
static CSRGraph make_graph(node_t n, node_t m) {
  CSRGraph g;
  g.n = n;
  g.m = m;
  g.offset = (node_t *)xcalloc((size_t)n + 1, sizeof(node_t));
  g.edges = (Edge *)xmalloc(sizeof(Edge) * (m ? m : 1));
  g.mean_weight = 0.0;
  return g;
}

// Turns the counting array into CSR. THE CONVENTION, which this function
// defines and builder_finish must follow: before the call, offset[i] holds
// the number of arcs leaving vertex i; after it, offset[i] holds the index
// of the first of them, so offset[0] == 0, offset[n] == m, and the array is
// non-decreasing.
//
// The two used to disagree by one: builder_finish counted into offset[u + 1]
// while this walked offset[i] as vertex i's own count, so every arc leaving
// vertex 0 was counted at offset[1], read back as vertex 0's count being 0,
// and left stranded past offset[n]. The engines and the Bellman-Ford
// reference then agreed -- both reading the same truncated ranges -- and
// every corpus case stayed green on a graph that was missing vertex 0's
// out-arcs. For the star that is all 39 of them, so "star" was 40 isolated
// vertices; for C10 it removed the hub that puts two live entries at opposite
// ends of the bucket window, which is the entire point of that case. The
// graphs now carry dmmsy_graph_ok's structural check, so a mismatch of this
// kind fails loudly instead of quietly testing less than it claims to.
static void finish_graph(CSRGraph *g) {
  node_t run = 0;
  for (node_t i = 0; i <= g->n; i++) {
    node_t c = g->offset[i];
    g->offset[i] = run;
    run += c;
  }
  assert(run == g->m && "finish_graph: the arc counts do not add up to m");
  double sum = 0.0;
  for (node_t i = 0; i < g->m; i++)
    sum += g->edges[i].w;
  g->mean_weight = g->m ? sum / (double)g->m : 0.0;
}

// Small graph builders. Edges are recorded as (u,v,w) triples and sorted
// by source at finish, because CSR requires each vertex's arcs to be
// contiguous -- the corpus graphs deliberately emit them out of order.
typedef struct {
  node_t u, v;
  weight_t w;
} Trip;

typedef struct {
  node_t n, m;
  Trip *t;
  node_t at;
} Builder;

static Builder builder_start(node_t n, node_t m) {
  Builder b;
  b.n = n;
  b.m = m;
  b.t = (Trip *)xmalloc(sizeof(Trip) * (m ? m : 1));
  b.at = 0;
  return b;
}
static void builder_edge(Builder *b, node_t u, node_t v, weight_t w) {
  assert(b->at < b->m && "builder_edge: more edges than declared");
  b->t[b->at].u = u;
  b->t[b->at].v = v;
  b->t[b->at].w = w;
  b->at++;
}
static int cmp_trip(const void *a, const void *b) {
  node_t x = ((const Trip *)a)->u, y = ((const Trip *)b)->u;
  return (x > y) - (x < y);
}
static CSRGraph builder_finish(Builder *b) {
  assert(b->at == b->m && "builder: fewer edges added than declared");
  CSRGraph g = make_graph(b->n, b->m);
  qsort(b->t, b->m, sizeof(Trip), cmp_trip);
  for (node_t i = 0; i < b->m; i++) {
    g.edges[i].v = b->t[i].v;
    g.edges[i].w = b->t[i].w;
    // Counted at the vertex's own index, which is the convention
    // finish_graph converts from. See the note there.
    g.offset[b->t[i].u]++;
  }
  free(b->t);
  finish_graph(&g);
  return g;
}

// ---------------------------------------------------------------------------
// C1: rand_below
// ---------------------------------------------------------------------------
static void test_rand_below(void) {
  printf("C1  rand_below... ");
  node_t sizes[] = {1,     2,      3,       7,           100,        65535,
                    65536, 123457, 1048577, 1073741823u, 1073741824u};
  for (size_t s = 0; s < sizeof(sizes) / sizeof(sizes[0]); s++) {
    node_t n = sizes[s];
    for (int i = 0; i < 1000; i++) {
      node_t v = rand_below(n);
      CHECK(v < n, "rand_below(%llu) returned %llu", NODE_U(n), NODE_U(v));
      if (v >= n)
        break;
    }
  }
  // Chi-squared uniformity over 32 buckets, 200k draws. The 99.99%
  // critical value for 31 degrees of freedom is about 65; real modulo
  // bias lands far above it.
  {
    enum { BUCKETS = 32, DRAWS = 200000 };
    static long cnt[BUCKETS];
    for (int i = 0; i < DRAWS; i++)
      cnt[rand_below(BUCKETS)]++;
    double expect = (double)DRAWS / (double)BUCKETS, chi2 = 0.0;
    for (int i = 0; i < BUCKETS; i++) {
      double dv = (double)cnt[i] - expect;
      chi2 += dv * dv / expect;
    }
    CHECK(chi2 < 65.0, "chi-squared %.1f over %d buckets (bias?)", chi2,
          BUCKETS);
  }
  printf("done\n");
}

// ---------------------------------------------------------------------------
// The benchmark's source selection
//
// A harness that measures by running from vertex 0 measures that vertex. On
// the seeded stream of random_graph, the n=10000 m=50000 row draws vertex 0
// with out-degree 0: the search settles one vertex, every engine agrees on the
// distances -- agreeing that nothing else is reachable is correct -- verify_on
// passes, and the row published 0.001 ms against the 1.01 ms it measures from a
// source with an arc. This is the regression test for that: the source must
// own an arc, and the search from it must cover the graph.
// ---------------------------------------------------------------------------
static node_t settled_count(const CSRGraph *g, node_t src, weight_t *d) {
  node_t reach = 0;
  CHECK(dijkstra_ref(g, src, d, NULL) == DMMSY_OK,
        "dijkstra_ref failed from %llu", NODE_U(src));
  for (node_t v = 0; v < g->n; v++)
    if (d[v] != WEIGHT_MAX)
      reach++;
  return reach;
}

static void test_source_selection(void) {
  printf("C11 benchmark source selection... ");
  {
    // Vertex 0 isolated; vertices 1..7 in a directed cycle, so the choice has
    // to leave the sink and the search from it must reach all seven.
    Builder b = builder_start(8, 7);
    for (node_t v = 1; v < 7; v++)
      builder_edge(&b, v, v + 1, (weight_t)1.0);
    builder_edge(&b, 7, 1, (weight_t)1.0);
    CSRGraph g = builder_finish(&b);

    CHECK(g.offset[1] == g.offset[0],
          "fixture is wrong: vertex 0 owns %llu arcs, expected none",
          NODE_U(g.offset[1] - g.offset[0]));

    node_t s = dmmsy_source_with_arcs(&g);
    CHECK(s != 0, "dmmsy_source_with_arcs returned the isolated vertex 0");
    CHECK(g.offset[s + 1] > g.offset[s],
          "dmmsy_source_with_arcs returned %llu, which owns no arc", NODE_U(s));

    weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * g.n);
    // The pre-fix choice, recorded as the contrast: it is not wrong, it just
    // measures nothing.
    CHECK(settled_count(&g, 0, d) == 1,
          "vertex 0 must settle alone here; if it does not, this fixture no "
          "longer reproduces the bug");
    CHECK(settled_count(&g, s, d) == 7,
          "search from %llu settled %llu of 7 reachable vertices", NODE_U(s),
          NODE_U(settled_count(&g, s, d)));
    free(d);
    free_graph(&g);
  }
  {
    // A graph with no arcs at all has no such vertex. 0 is the documented
    // answer and it is the one the engines' m == 0 short-circuit expects.
    Builder b = builder_start(4, 0);
    CSRGraph g = builder_finish(&b);
    CHECK(dmmsy_source_with_arcs(&g) == 0,
          "an edgeless graph must return 0, got %llu",
          NODE_U(dmmsy_source_with_arcs(&g)));
    free_graph(&g);
  }
  {
    // The helper on the real generator, at the sizes the benchmark table
    // uses. These are fresh draws -- srand(1234), then straight to (n, m) --
    // which is NOT the stream position the driver draws its rows from: by the
    // time it reaches the table it has already consumed the correctness and
    // composition suites. So what is under test is the helper's choice on
    // graphs like the driver's, not the driver's own graphs. Those are covered
    // where they are measured: report_search_coverage in src/benchmark.c
    // prints each row's reach and refuses a row that would time an empty
    // graph.
    srand(1234);
    const node_t sizes[] = {1000, 5000, 10000, 25000, 100000, 1000000};
    const node_t arcs[] = {5000, 25000, 50000, 125000, 500000, 5000000};
    for (size_t i = 0; i < sizeof(sizes) / sizeof(sizes[0]); i++) {
      CSRGraph g = random_graph(sizes[i], arcs[i], 100.0);
      node_t s = dmmsy_source_with_arcs(&g);
      CHECK(g.offset[s + 1] > g.offset[s],
            "n=%llu: chosen source %llu owns no arc", NODE_U(sizes[i]),
            NODE_U(s));
      if (sizes[i] <= 10000) {
        weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * g.n);
        node_t reach = settled_count(&g, s, d);
        // Half the graph is the driver's own floor, not a target.
        CHECK((uint64_t)reach * 2u >= (uint64_t)g.n,
              "n=%llu: search from %llu reached %llu vertices, under half",
              NODE_U(sizes[i]), NODE_U(s), NODE_U(reach));
        free(d);
      }
      free_graph(&g);
    }
  }
  printf("done\n");
}

// ---------------------------------------------------------------------------
// C3: heap invariants
// ---------------------------------------------------------------------------
static void test_heap(void) {
  printf("C3  heap invariants... ");
  enum { N = 200, OPS = 4000 };
  Fast4AryHeap h;
  init_heap(&h, N);
  static weight_t ref[N];
  static int in_heap[N];
  node_t sz = 0, dcnt = 0;
  for (int i = 0; i < N; i++) {
    ref[i] = WEIGHT_MAX;
    in_heap[i] = 0;
  }
  srand(4242);
  for (int op = 0; op < OPS; op++) {
    node_t v = (node_t)(rand() % N);
    weight_t d = (weight_t)(rand() % 1000) / 8.0;
    // The heap's contract: a popped node is never re-inserted (relaxation
    // is strict, weights are non-negative). Respect it here, which also
    // keeps dirty[] within its n slots.
    if (!in_heap[v] && ref[v] != WEIGHT_MAX)
      continue;
    if (d < ref[v]) {
      ref[v] = d;
      push_dec(&h, &sz, &dcnt, v, d);
      in_heap[v] = 1;
      // heap ordering, 4-ary: parent ((i-2)/4+1) <= child
      for (node_t i = 2; i <= sz; i++) {
        node_t par = (i - 2) / 4 + 1;
        CHECK(h.nodes[par].v <= h.nodes[i].v,
              "heap order violated at %llu: parent %g > child %g", NODE_U(i),
              h.nodes[par].v, h.nodes[i].v);
        if (h.nodes[par].v > h.nodes[i].v)
          break;
      }
    }
    if (sz > 0 && (op % 3 == 0)) {
      // pop must agree with a scan of the reference values. Ties are fine:
      // any minimal element may come out, so compare the value only and
      // trust the heap's choice of node.
      weight_t best = WEIGHT_MAX;
      for (node_t i = 0; i < N; i++)
        if (in_heap[i] && ref[i] < best)
          best = ref[i];
      weight_t mv;
      node_t mn;
      pop_min(&h, &sz, &mv, &mn);
      CHECK(mv == best, "pop_min returned value %g, reference minimum %g", mv,
            best);
      CHECK(in_heap[mn], "pop_min returned node %llu that is not in the heap",
            NODE_U(mn));
      in_heap[mn] = 0;
    }
  }
  free_heap(&h);
  printf("done\n");
}

// ---------------------------------------------------------------------------
// C4 + C10: the adversarial corpus
// ---------------------------------------------------------------------------
static void test_corpus(void) {
  printf("C4/C10 adversarial corpus... ");
  node_t seeds[8];

  { // single node, no arcs
    CSRGraph g = make_graph(1, 0);
    finish_graph(&g);
    seeds[0] = 0;
    check_sssp("single-node", &g, 0);
    weight_t sd[2] = {0.0, 3.0};
    node_t s2[2] = {0, 0};
    check_multi("single-node multi", &g, s2, sd, 1, 0.0, 0);
    free_graph(&g);
  }
  { // single edge
    Builder b = builder_start(2, 1);
    builder_edge(&b, 0, 1, 4.0);
    CSRGraph g = builder_finish(&b);
    check_sssp("single-edge", &g, 0);
    check_sssp("single-edge rev", &g, 1);
    free_graph(&g);
  }
  { // line, plus self-loops and parallel edges at the hub
    node_t n = 64;
    Builder b = builder_start(n, n + 3);
    for (node_t i = 0; i + 1 < n; i++)
      builder_edge(&b, i, i + 1, 1.5);
    builder_edge(&b, 5, 5, 0.5);   // self-loop
    builder_edge(&b, 5, 6, 2.0);   // parallel edge, heavier
    builder_edge(&b, 5, 6, 1.5);   // parallel edge, equal
    builder_edge(&b, 10, 10, 0.0); // zero-weight self-loop
    CSRGraph g = builder_finish(&b);
    check_sssp("line", &g, 0);
    check_sssp("line mid", &g, 30);
    seeds[0] = 0;
    seeds[1] = 33;
    seeds[2] = 63;
    check_multi("line multi", &g, seeds, (weight_t[3]){0, 0, 0}, 3, 0.0, 1);
    check_multi("line multi B", &g, seeds, (weight_t[3]){0, 5, 0}, 3, 20.0, 1);
    free_graph(&g);
  }
  { // star with a zero-weight 2-cycle in the middle
    node_t n = 40;
    Builder b = builder_start(n, n);
    for (node_t i = 1; i < n; i++)
      builder_edge(&b, 0, i, (weight_t)i * 0.5);
    builder_edge(&b, 1, 2, 0.0);
    CSRGraph g = builder_finish(&b);
    check_sssp("star", &g, 0);
    seeds[0] = 0;
    seeds[1] = 17;
    seeds[2] = 39;
    check_multi("star multi", &g, seeds, (weight_t[3]){0, 0, 0}, 3, 0.0, 0);
    free_graph(&g);
  }
  { // disconnected halves
    node_t n = 50;
    Builder b = builder_start(n, n - 2);
    for (node_t i = 0; i + 1 < n / 2; i++)
      builder_edge(&b, i, i + 1, 1.0);
    for (node_t i = n / 2; i + 1 < n; i++)
      builder_edge(&b, i, i + 1, 1.0);
    CSRGraph g = builder_finish(&b);
    check_sssp("disconnected", &g, 0);
    check_sssp("disconnected other", &g, 40);
    seeds[0] = 0;
    seeds[1] = 40;
    check_multi("disconnected multi", &g, seeds, (weight_t[2]){0, 0}, 2, 0.0,
                1);
    free_graph(&g);
  }
  { // complete graph K_30 with equal weights, longest path = n*max_w
    node_t n = 30;
    node_t m = n * (n - 1);
    Builder b = builder_start(n, m);
    for (node_t u = 0; u < n; u++)
      for (node_t v = 0; v < n; v++)
        if (u != v)
          builder_edge(&b, u, v, 7.0);
    CSRGraph g = builder_finish(&b);
    check_sssp("complete equal", &g, 0);
    for (int i = 0; i < 6; i++)
      seeds[i] = (node_t)(i * 5);
    check_multi("complete multi", &g, seeds, (weight_t[6]){0, 0, 0, 0, 0, 0}, 6,
                0.0, 0);
    check_multi("complete multi B", &g, seeds, (weight_t[6]){0, 9, 0, 2, 0, 0},
                6, 7.0, 0);
    free_graph(&g);
  }
  { // all-zero weights: every path ties
    CSRGraph g = random_graph(200, 1000, 1.0);
    for (node_t i = 0; i < g.m; i++)
      g.edges[i].w = 0.0;
    g.mean_weight = 0.0;
    check_sssp("all-zero", &g, 3);
    for (int i = 0; i < 8; i++)
      seeds[i] = (node_t)(i * 17);
    check_multi("all-zero multi", &g, seeds,
                (weight_t[8]){0, 0, 0, 0, 0, 0, 0, 0}, 8, 0.0, 0);
    free_graph(&g);
  }
  { // C10: two live entries at opposite ends of the window. A hub fans
    // out into a heavy chain and a near-weightless one; the two entries
    // are queued at once and sit floor(max_w*scale) apart -- the widest
    // spread the invariant allows. The A15 asserts inside dial_push
    // would fire if the window were ever exceeded here.
    node_t n = 120;
    Builder b = builder_start(n, n - 1);
    builder_edge(&b, 0, 1, 10.0);
    builder_edge(&b, 0, 60, 0.001);
    for (node_t i = 1; i + 1 < 60; i++)
      builder_edge(&b, i, i + 1, 10.0);
    for (node_t i = 60; i + 1 < n; i++)
      builder_edge(&b, i, i + 1, 10.0);
    CSRGraph g = builder_finish(&b);
    check_sssp("ring-boundary", &g, 0);
    seeds[0] = 0;
    seeds[1] = 60;
    check_multi("ring-boundary multi", &g, seeds, (weight_t[2]){0, 0}, 2, 0.0,
                1);
    check_multi("ring-boundary multi B", &g, seeds, (weight_t[2]){0, 25}, 2,
                310.0, 1);
    free_graph(&g);
  }
  printf("done\n");
}

// ---------------------------------------------------------------------------
// C2: workspace reuse
// ---------------------------------------------------------------------------
static void test_workspace_reuse(void) {
  printf("C2  workspace-reuse stress... ");
  CSRGraph ga = random_graph(300, 1500, 50.0);
  CSRGraph gb = random_graph(250, 1250, 80.0);
  node_t s[5];
  weight_t sd[5] = {0, 0, 0, 0, 0};
  for (int i = 0; i < 5; i++)
    s[i] = (node_t)(i * 41);
  for (int round = 0; round < 25; round++) {
    CSRGraph *g = (round & 1) ? &gb : &ga; // alternate sizes
    check_sssp("reuse sssp", g, s[round % 5]);
    check_multi("reuse multi", g, s, sd, 5, (round % 3) ? 0.0 : 120.0, 0);
  }
  free_graph(&ga);
  free_graph(&gb);
  printf("done\n");
}

// ---------------------------------------------------------------------------
// C5: property harness
// ---------------------------------------------------------------------------
static void test_property(void) {
  printf("C5  property harness... ");
  srand(987654321);
  for (int t = 0; t < 30; t++) {
    node_t n = (node_t)(2 + rand() % 2000);
    node_t m = (node_t)rand() % (5 * n + 1);
    static const weight_t maxws[4] = {0.0, 1.0, 100.0, 100000.0};
    weight_t max_w = maxws[t % 4];
    CSRGraph g = random_graph(n, m, max_w);

    node_t len = 1 + (node_t)rand() % (n < 24 ? n : 24);
    node_t *s = (node_t *)xmalloc(sizeof(node_t) * len);
    weight_t *sd = (weight_t *)xmalloc(sizeof(weight_t) * len);
    for (node_t i = 0; i < len; i++) {
      s[i] = rand_below(n);
      int dup = 0;
      for (node_t j = 0; j < i; j++)
        if (s[j] == s[i]) {
          dup = 1;
          break;
        }
      if (dup) {
        i--;
        continue;
      }
      sd[i] = (t % 5 == 4) ? WEIGHT_MAX : (weight_t)(rand() % 1000);
    }
    weight_t B = (t % 3 == 0) ? 0.0 : (weight_t)(rand() % 2000);

    int continuous = (max_w > 0.0);
    char what[64];
    snprintf(what, sizeof(what), "prop t=%d", t);
    check_sssp(what, &g, s[0]);
    check_multi(what, &g, s, sd, len, B, continuous && t % 2 == 0);
    free(s);
    free(sd);
    free_graph(&g);
  }
  printf("done\n");
}

// ---------------------------------------------------------------------------
// F2/F3: the explicit workspace and the status returns
// ---------------------------------------------------------------------------
//
// The thread-local arrangement made the reuse contract untestable from outside
// -- there was no handle to hold and nothing to compare. With an explicit one,
// three things become checkable that were previously only assumed:
//
//  * two workspaces hold independent state, so interleaving two graphs of
//    different sizes through them cannot leak one graph's sizes into the other
//    (the defect class C2 exists to catch);
//  * destroying and recreating a workspace does not change a single answer;
//  * every documented misuse returns its status instead of corrupting
//    something a caller has to notice later.
static void test_explicit_workspace(void) {
  printf("F2  explicit workspace... ");
  CSRGraph ga = random_graph(400, 2000, 60.0);
  CSRGraph gb = random_graph(311, 1555, 90.0);

  dmmsy_workspace *wa = dmmsy_workspace_create();
  dmmsy_workspace *wb = dmmsy_workspace_create();
  CHECK(wa != NULL && wb != NULL && wa != wb,
        "two workspaces must be distinct handles");

  // Interleave the two graphs through the two workspaces, several rounds, so
  // each one keeps a workspace sized for a different graph at the same time.
  for (int round = 0; round < 12; round++) {
    weight_t daf[400], dbf[311];
    node_t paf[400], pbf[311];

    dmmsy_status sa =
        ssp_bpath_ws(wa, &ga, (node_t)(round * 13) % ga.n, daf, paf);
    dmmsy_status sb =
        ssp_bpath_ws(wb, &gb, (node_t)(round * 7) % gb.n, dbf, pbf);
    CHECK(sa == DMMSY_OK, "ssp_bpath_ws on wa returned %d (%s)", (int)sa,
          dmmsy_status_str(sa));
    CHECK(sb == DMMSY_OK, "ssp_bpath_ws on wb returned %d (%s)", (int)sb,
          dmmsy_status_str(sb));

    // The same call through the thread-local form must agree with the
    // explicit one: the workspace is where the buffers live, not the answer.
    node_t i = (node_t)(round * 13) % ga.n;
    weight_t dtl[400];
    node_t ptl[400];
    dmmsy_status st = ssp_bpath(&ga, i, dtl, ptl);
    CHECK(st == DMMSY_OK, "ssp_bpath returned %d", (int)st);
    // Two distances agree if both are unreachable, or their difference is
    // within tolerance. Testing it as fabs(a-b) <= eps alone would report a
    // mismatch on every unreachable vertex, because inf - inf is NaN and every
    // comparison against NaN is false.
    for (node_t v = 0; v < ga.n; v++) {
      int agree = (dtl[v] == WEIGHT_MAX && daf[v] == WEIGHT_MAX) ||
                  fabs(dtl[v] - daf[v]) <= 1e-9;
      CHECK(agree,
            "explicit and implicit workspaces disagree at v=%llu: %g vs %g",
            NODE_U(v), (double)dtl[v], (double)daf[v]);
    }
  }

  // Same n, different m, through one workspace: the rebuild rule is keyed
  // on (n, m) together, and every case above changed both at once. This is
  // the m-only half -- a dropped `|| ws->m != m` leaves the push arrays
  // sized for the smaller arc count and the next call overruns them when
  // m grows.
  {
    const node_t n = 300;
    const node_t mvals[3] = {1000, 50000, 10};
    dmmsy_workspace *w = dmmsy_workspace_create();
    weight_t *dref = (weight_t *)xmalloc(sizeof(weight_t) * n);
    weight_t *dw = (weight_t *)xmalloc(sizeof(weight_t) * n);
    node_t *prw = (node_t *)xmalloc(sizeof(node_t) * n);
    node_t *prref = (node_t *)xmalloc(sizeof(node_t) * n);
    for (int t = 0; t < 3; t++) {
      CSRGraph g = random_graph(n, mvals[t], 30.0);
      node_t one[1] = {5};
      weight_t zero[1] = {0.0};
      bf_multi(&g, one, zero, 1, 0.0, dref, prref);
      CHECK(ssp_bpath_ws(w, &g, 5, dw, prw) == DMMSY_OK,
            "ssp_bpath_ws at n=%llu m=%llu did not run", NODE_U(n),
            NODE_U(mvals[t]));
      for (node_t i = 0; i < n; i++)
        if (!d_eq(dw[i], dref[i])) {
          CHECK(0, "same-n resize: d[%llu]=%g reference %g (m=%llu)", NODE_U(i),
                (double)dw[i], (double)dref[i], NODE_U(mvals[t]));
          break;
        }
      free_graph(&g);
    }
    dmmsy_workspace_destroy(w);
    free(dref);
    free(dw);
    free(prw);
    free(prref);
  }

  // Reset hands the buffers back but keeps the workspace usable, and must not
  // change an answer.
  dmmsy_workspace_reset(wa);
  {
    weight_t d1[400], d2[400];
    node_t p1[400], p2[400];
    CHECK(ssp_bpath_ws(wa, &ga, 3, d1, p1) == DMMSY_OK, "post-reset call 1");
    CHECK(ssp_bpath_ws(wa, &ga, 3, d2, p2) == DMMSY_OK, "post-reset call 2");
    for (node_t v = 0; v < ga.n; v++)
      CHECK(d1[v] == d2[v], "reset changed the answer at v=%llu", NODE_U(v));
  }

  dmmsy_workspace_destroy(wa);
  dmmsy_workspace_destroy(wb);
  dmmsy_workspace_destroy(NULL); // must be a no-op, not a crash
  free_graph(&ga);
  free_graph(&gb);
  printf("done\n");
}

// ---------------------------------------------------------------------------
// F4: two threads sharing one graph, one workspace each -- the usage the
// header blesses. The composition counters follow the calling thread; as
// plain globals mutated with ++ they were a data race, so the sums a test
// asserts on were whatever the interleaving left behind. Each worker runs
// a deterministic number of rounds with its own seed shape and must read
// back exactly its own counts.
// ---------------------------------------------------------------------------
#ifdef _WIN32
#include <windows.h>
typedef HANDLE thread_handle;
#define THREAD_CALL WINAPI
typedef DWORD thread_ret;
#else
#include <pthread.h>
typedef pthread_t thread_handle;
#define THREAD_CALL
typedef void *thread_ret;
#endif

typedef struct {
  CSRGraph *g;
  dmmsy_workspace *w;
  node_t *src;
  weight_t *sd;
  node_t len;
  weight_t B;
  int rounds;
  uint64_t want_injected;
  uint64_t want_unlabelled;
  int failures;
} Worker;

static int worker_run(Worker *wk) {
  int bad = 0;
  weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * wk->g->n);
  node_t *pr = (node_t *)xmalloc(sizeof(node_t) * wk->g->n);
  bpath_composition_reset();
  for (int r = 0; r < wk->rounds; r++) {
    dmmsy_status st =
        bmsp_bpath_ws(wk->w, wk->g, wk->src, wk->sd, wk->len, wk->B, d, pr);
    if (st != DMMSY_OK)
      bad++;
  }
  CompositionStats cs;
  bpath_composition_stats(&cs);
  if (cs.seeds_injected != wk->want_injected) {
    CHECK(0, "F4: this thread injected %llu seeds, expected %llu",
          (unsigned long long)cs.seeds_injected,
          (unsigned long long)wk->want_injected);
    bad++;
  }
  if (cs.seeds_unlabelled != wk->want_unlabelled) {
    CHECK(0, "F4: this thread saw %llu unlabelled seeds, expected %llu",
          (unsigned long long)cs.seeds_unlabelled,
          (unsigned long long)wk->want_unlabelled);
    bad++;
  }
  free(d);
  free(pr);
  return bad;
}

static thread_ret THREAD_CALL worker_main(void *p) {
  Worker *wk = (Worker *)p;
  wk->failures = worker_run(wk);
  return 0;
}

static void test_concurrent_workspaces(void) {
  printf("F4  two threads, one graph, one workspace each... ");
  CSRGraph g = random_graph(500, 2500, 40.0);

  // Thread A: all seeds labelled and in budget -- every round injects all
  // three and sees no unlabelled ones. Thread B: one label WEIGHT_MAX, so
  // its own counters must show exactly one unlabelled per round. Shared
  // counters could not satisfy both readings at once.
  node_t src[3] = {0, 7, 41};
  weight_t sd_a[3] = {0.0, 1.0, 2.0};
  weight_t sd_b[3] = {0.0, WEIGHT_MAX, 2.0};
  Worker wa = {
      &g, dmmsy_workspace_create(), src, sd_a, 3, 0.0, 200, 200ull * 3, 0, 0};
  Worker wb = {
      &g, dmmsy_workspace_create(), src, sd_b, 3, 0.0, 200, 200ull * 2, 200, 0};
  CHECK(wa.w != NULL && wb.w != NULL && wa.w != wb.w,
        "F4: the two workspaces are not distinct handles");

  thread_handle ta, tb;
#ifdef _WIN32
  ta = CreateThread(NULL, 0, worker_main, &wa, 0, NULL);
  tb = CreateThread(NULL, 0, worker_main, &wb, 0, NULL);
  WaitForSingleObject(ta, INFINITE);
  WaitForSingleObject(tb, INFINITE);
  CloseHandle(ta);
  CloseHandle(tb);
#else
  pthread_create(&ta, NULL, worker_main, &wa);
  pthread_create(&tb, NULL, worker_main, &wb);
  pthread_join(ta, NULL);
  pthread_join(tb, NULL);
#endif
  CHECK(wa.failures == 0 && wb.failures == 0,
        "F4: a worker reported %d + %d "
        "failures",
        wa.failures, wb.failures);

  dmmsy_workspace_destroy(wa.w);
  dmmsy_workspace_destroy(wb.w);
  free_graph(&g);
  printf("done\n");
}

// ---------------------------------------------------------------------------
// F3: the CSR precondition predicate
// ---------------------------------------------------------------------------
// dmmsy_graph_ok is public and every engine asserts it on entry, but nothing
// called it until this case: a guard no test reaches is a guard whose
// behaviour nobody knows. The cases below are the shapes an engine cannot
// survive. Each used to pass the check, and each is not a wrong answer but a
// memory fault -- an arc head past n indexes the n-sized label, predecessor
// and position arrays out of bounds, and a range running past m reads arcs
// the caller never allocated.
static void test_graph_validator(void) {
  printf("F3  graph precondition validator... ");

  // The shapes A14 handles: no vertices at all, and vertices with no arcs.
  // Both may legally pass NULL arrays, and both must be accepted -- a
  // validator that rejected them would abort on every engine's own early
  // return.
  {
    CSRGraph g;
    g.n = 0;
    g.m = 0;
    g.offset = NULL;
    g.edges = NULL;
    g.mean_weight = 0.0;
    CHECK(dmmsy_graph_ok(&g), "the empty graph was rejected");
  }
  {
    CSRGraph g = make_graph(4, 0);
    finish_graph(&g);
    Edge *ed_keep = g.edges;
    g.edges = NULL; // legal: no arcs to point at
    CHECK(dmmsy_graph_ok(&g), "an edgeless graph with NULL edges was rejected");
    g.edges = ed_keep;
    CHECK(dmmsy_graph_ok(&g), "an edgeless graph was rejected");
    free_graph(&g);
  }
  CHECK(!dmmsy_graph_ok(NULL), "a NULL graph was accepted");

  // One well-formed chain, then one field broken at a time. The chain is the
  // positive control: if it is ever rejected the validator is over-strict and
  // every debug build aborts on graphs it should accept.
  {
    CSRGraph g = make_graph(3, 2);
    node_t off[4] = {0, 1, 2, 2};
    Edge ed[2] = {{1, 1.0}, {2, 2.0}};
    memcpy(g.offset, off, sizeof(off));
    memcpy(g.edges, ed, sizeof(ed));
    g.mean_weight = 1.5;
    CHECK(dmmsy_graph_ok(&g), "a well-formed chain was rejected");

    // Heads. These are the writes that leave the array.
    g.edges[1].v = 3; // == n, one past the last label slot
    CHECK(!dmmsy_graph_ok(&g), "an arc head equal to n was accepted");
    g.edges[1].v = 99;
    CHECK(!dmmsy_graph_ok(&g), "an arc head past n was accepted");
    g.edges[1].v = 2;
    CHECK(dmmsy_graph_ok(&g), "the chain was still rejected after restoring v");

    // Weights. A9/A10 -- these already failed the check before this case
    // existed, and are here so the whole predicate is covered by one.
    g.edges[0].w = -1.0;
    CHECK(!dmmsy_graph_ok(&g), "a negative arc weight was accepted");
    g.edges[0].w = (weight_t)INFINITY;
    CHECK(!dmmsy_graph_ok(&g), "an infinite arc weight was accepted");
    g.edges[0].w = (weight_t)NAN;
    CHECK(!dmmsy_graph_ok(&g), "a NaN arc weight was accepted");
    g.edges[0].w = WEIGHT_MAX;
    CHECK(!dmmsy_graph_ok(&g), "a WEIGHT_MAX arc weight was accepted");
    g.edges[0].w = 1.0;
    CHECK(dmmsy_graph_ok(&g), "the chain was still rejected after restoring w");

    // offset[n] past m reads arcs that were never allocated; short of m it
    // silently drops the tail instead, which is the same defect seen from
    // the other side.
    g.offset[3] = 5;
    CHECK(!dmmsy_graph_ok(&g), "offset[n] past m was accepted");
    g.offset[3] = 1;
    CHECK(!dmmsy_graph_ok(&g), "offset[n] short of m was accepted");
    g.offset[3] = 2;

    // Non-monotonic ranges make a vertex's arcs run backwards, so the scan
    // skips them and the answer is short a vertex.
    g.offset[1] = 2;
    g.offset[2] = 1;
    CHECK(!dmmsy_graph_ok(&g), "a non-monotonic offset was accepted");
    g.offset[1] = 1;
    g.offset[2] = 2;

    // A non-zero first offset leaves the leading arcs unreachable. Monotonic
    // and offset[n] == m both still hold here, which is the point: neither
    // of those two alone catches it.
    g.offset[0] = 1;
    CHECK(!dmmsy_graph_ok(&g), "a non-zero offset[0] was accepted");
    g.offset[0] = 0;
    CHECK(dmmsy_graph_ok(&g),
          "the chain was still rejected after restoring it");

    // A count with no array behind it. The original pointers are kept, not
    // the contents, because free_graph below owns them and must not be handed
    // a stack address.
    node_t *off_keep = g.offset;
    Edge *ed_keep = g.edges;
    g.offset = NULL;
    CHECK(!dmmsy_graph_ok(&g), "NULL offset with n > 0 was accepted");
    g.offset = off_keep;
    CHECK(dmmsy_graph_ok(&g),
          "the chain was still rejected after restoring offset");
    g.edges = NULL;
    CHECK(!dmmsy_graph_ok(&g), "NULL edges with m > 0 was accepted");
    g.edges = ed_keep;
    CHECK(dmmsy_graph_ok(&g),
          "the chain was still rejected after restoring edges");
    free_graph(&g);
  }

  // The generators must satisfy the predicate the engines assert on. This is
  // what stops a stricter validator from being written against the small
  // hand-built graphs alone: random_graph is the shape every published number
  // was measured on.
  {
    CSRGraph g = random_graph(500, 4000, 30.0);
    CHECK(dmmsy_graph_ok(&g),
          "random_graph produced a graph the check rejects");
    free_graph(&g);
  }
  printf("done\n");
}

// Seed labels come from the caller and are not restricted beyond "not
// WEIGHT_MAX". A label the bucket ring cannot place -- past 2^64/scale, or
// negative, or NaN -- must not be cast into a bucket index (UB); the call
// answers on the heap instead, with the same contract. The 1e17 label
// sits just past what scale 1000 can quantise, 1e300 past every double
// cast, and both must land exactly on the Bellman-Ford reference.
static void test_extreme_seed_labels(void) {
  printf("F3  extreme seed labels... ");
  CSRGraph g = random_graph(120, 400, 25.0);
  node_t s[3] = {0, 7, 41};

  weight_t big[3] = {1e17, 1e17 + 4.0, WEIGHT_MAX};
  check_multi("label 1e17", &g, s, big, 3, 2e17, 0);
  weight_t huge[3] = {1e300, 1e300, WEIGHT_MAX};
  check_multi("label 1e300", &g, s, huge, 3, 2e300, 0);
  weight_t neg[3] = {-1.0, -2.5, 0.0};
  check_multi("negative labels", &g, s, neg, 3, 0.0, 0);

  // NaN is outside the contract's domain entirely; it must still not
  // crash, hang or read out of bounds. The contents are not checked.
  weight_t nanl[3] = {(weight_t)NAN, 0.0, WEIGHT_MAX};
  weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * g.n);
  node_t *pr = (node_t *)xmalloc(sizeof(node_t) * g.n);
  CHECK(bmsp_bpath(&g, s, nanl, 3, 0.0, d, pr) == DMMSY_OK,
        "the NaN-label call did not return OK");

  free(d);
  free(pr);
  free_graph(&g);

  // Base-16 IEEE-754 Radix Heap fallback: wide exponential spread and tiny
  // sub-quantum weights ([1e-9, 1e-6]) must bypass the ring and match exact
  // Dijkstra / Bellman-Ford.
  {
    CSRGraph eg = random_graph(200, 1000, (weight_t)1.0);
    for (node_t i = 0; i < eg.m; i++)
      eg.edges[i].w = (i & 1) ? (weight_t)1e9 : (weight_t)1e-6;
    weight_t *dd = (weight_t *)xmalloc(sizeof(weight_t) * eg.n);
    weight_t *dr = (weight_t *)xmalloc(sizeof(weight_t) * eg.n);
    CHECK(ssp_bpath(&eg, 0, dd, NULL) == DMMSY_OK,
          "radix fallback ssp exponential failed");
    CHECK(dijkstra_ref(&eg, 0, dr, NULL) == DMMSY_OK, "radix ref failed");
    for (node_t i = 0; i < eg.n; i++)
      CHECK(d_eq(dd[i], dr[i]), "ssp exp mismatch at %llu", NODE_U(i));
    for (node_t i = 0; i < eg.m; i++)
      eg.edges[i].w = (weight_t)1e-9 + (weight_t)(i % 17) * (weight_t)1e-10;
    CHECK(ssp_bpath(&eg, 0, dd, NULL) == DMMSY_OK,
          "radix fallback ssp sub-quantum failed");
    CHECK(dijkstra_ref(&eg, 0, dr, NULL) == DMMSY_OK, "radix tiny ref failed");
    for (node_t i = 0; i < eg.n; i++)
      CHECK(d_eq(dd[i], dr[i]), "ssp tiny mismatch at %llu", NODE_U(i));
    free(dd);
    free(dr);
    free_graph(&eg);
  }
  {
    CSRGraph mg = random_graph(120, 400, 100000.0);
    for (node_t i = 0; i < mg.m; i++)
      mg.edges[i].w = (i & 1) ? (weight_t)50000.0 : (weight_t)0.25;
    weight_t mseed[3] = {0.0, (weight_t)15000.0, WEIGHT_MAX};
    // Binary weights {0.25, 50000.0} admit equal-cost path ties across RNGs.
    check_multi("bmsp radix fallback", &mg, s, mseed, 3, (weight_t)120000.0, 0);
    free_graph(&mg);
  }
  printf("done\n");
}

// The ring window is sized floor(max_w*scale)+2 buckets, which is enough
// only while the COMPUTED quantised distances stay inside the exact
// spread: the weight_t label sum, the double product and the +0.5 step
// each round, and their errors add. ring_precision_ok bounds them; these
// are the three inputs that walked past a looser bound (2^52 in double,
// nothing weight_t-aware for float) and aliased the ring -- each left
// vertices unlabelled in release builds and tripped the A15 window assert
// in debug ones. Each must match Bellman-Ford exactly.
static void test_ring_window_boundary(void) {
  printf("F3  ring window boundary... ");
  {
    // Label just under the old double bound, ring tight at floor+2 = 2^16:
    // the relaxed label quantises onto the seed's own bucket and is
    // dropped as stale. Vertices 2 and 3 were the ones left unlabelled.
    Builder b = builder_start(32768, 3);
    builder_edge(&b, 0, 1, (weight_t)65.5349);
    builder_edge(&b, 1, 2, (weight_t)1.0);
    builder_edge(&b, 1, 3, (weight_t)1.0);
    CSRGraph g = builder_finish(&b);
    node_t s[1] = {0};
    weight_t lab[1] = {(weight_t)4503597479921.8701};
    check_multi("alias at the old double bound", &g, s, lab, 1, 0.0, 0);
    free_graph(&g);
  }
  {
    // The weight_t addition term alone: label in [2^41, 2^42) whose ulp
    // makes fl(L + w) round up past the window. The 2-arc chain is the
    // minimal shape where the dropped entry costs a vertex its label.
    Builder b = builder_start(3, 2);
    builder_edge(&b, 0, 1, (weight_t)32.766845750000002);
    builder_edge(&b, 1, 2, (weight_t)32.766845750000002);
    CSRGraph g = builder_finish(&b);
    node_t s[1] = {0};
    weight_t lab[1] = {(weight_t)4300000000000.0112};
    check_multi("label-add rounding past the window", &g, s, lab, 1, 0.0, 0);
    free_graph(&g);
  }
  {
    // The same recipe one arc shorter: with a single hop the answer is
    // correct whatever the window does, so this case is the one where the
    // DIAL_WINDOW_CHECK counter is the only thing that can speak. Pre-fix
    // the relaxed label quantised exactly onto the seed's bucket. n stays
    // 32768 -- the ring is capped to n, and with a small n the geometry
    // that produces the violation is not the one under test.
    Builder b = builder_start(32768, 1);
    builder_edge(&b, 0, 1, (weight_t)65.5349);
    CSRGraph g = builder_finish(&b);
    node_t s[1] = {0};
    weight_t lab[1] = {(weight_t)4503597479921.8701};
    check_multi("one-arc window violation", &g, s, lab, 1, 0.0, 0);
    free_graph(&g);
  }
  {
    // BPATH_WEIGHT_FLOAT has a 24-bit mantissa: at label 2^30 the float
    // ulp is 128 buckets at scale 1, so the same alias happens far below
    // any double-derived bound. In the double configuration this is an
    // ordinary call; in the float one it is the regression.
    Builder b = builder_start(8, 5);
    builder_edge(&b, 0, 1, (weight_t)30.0);
    builder_edge(&b, 0, 2, (weight_t)70.0);
    builder_edge(&b, 0, 4, (weight_t)100.0);
    builder_edge(&b, 2, 3, (weight_t)10.0);
    builder_edge(&b, 4, 5, (weight_t)10.0);
    CSRGraph g = builder_finish(&b);
    node_t s[1] = {0};
    weight_t lab[1] = {(weight_t)1073741824.0}; // 2^30
    check_multi("float-mantissa alias at 2^30", &g, s, lab, 1, 0.0, 0);
    free_graph(&g);
  }
  printf("done\n");
}

// The max_w cache key reads g->mean_weight with a memcpy that must fit the
// field: under BPATH_WEIGHT_FLOAT the field is 4 bytes, so an exactly
// sized CSRGraph allocation is what puts a redzone where a fixed 8-byte
// read would run off the end. In the double configuration this is just a
// call; under ASan + -DBPATH_WEIGHT_FLOAT it is the regression test.
static void test_exact_alloc_graph(void) {
  printf("F3  exact-size CSRGraph allocation... ");
  CSRGraph *g = (CSRGraph *)xmalloc(sizeof(CSRGraph));
  *g = random_graph(64, 300, 20.0);
  weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * g->n);
  node_t *pr = (node_t *)xmalloc(sizeof(node_t) * g->n);
  node_t one[1] = {0};
  weight_t lab[1] = {0.0};
  CHECK(ssp_bpath(g, 0, d, pr) == DMMSY_OK, "ssp_bpath on the exact alloc");
  CHECK(bmsp_bpath(g, one, lab, 1, 0.0, d, pr) == DMMSY_OK,
        "bmsp_bpath on the exact alloc");
  free(d);
  free(pr);
  free_graph(g);
  free(g);
  printf("done\n");
}

// F5  the graph-preparation freshness gate. The max_w cache answers on
// (edge pointer, m, mean_weight bit pattern); an in-place weight edit that
// leaves those identical is invisible to the key -- the documented blind
// spot, not a bug. These cases pin the observable behaviour: what the
// cache counts, what invalidate forces, and that the answers track the
// graph either way.
static void test_graph_cache_freshness(void) {
  printf("F5  graph-preparation freshness gate... ");
  CompositionStats cs;
  dmmsy_workspace *ws = dmmsy_workspace_create();
  Builder b = builder_start(64, 200);
  for (int i = 0; i < 200; i++)
    builder_edge(&b, (node_t)(rand() % 64), (node_t)(rand() % 64),
                 (weight_t)(1.0 + (rand() % 50) / 10.0));
  CSRGraph g = builder_finish(&b);
  weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * g.n);
  weight_t *dref = (weight_t *)xmalloc(sizeof(weight_t) * g.n);
  node_t *pr = (node_t *)xmalloc(sizeof(node_t) * g.n);

  // Cold cache: exactly one scan, no hit.
  bpath_composition_reset();
  CHECK(ssp_bpath_ws(ws, &g, 0, d, pr) == DMMSY_OK, "F5: first call");
  bpath_composition_stats(&cs);
  CHECK(cs.prepare_scans == 1 && cs.prepare_cache_hits == 0,
        "F5: first call did not scan exactly once (scans=%llu hits=%llu)",
        (unsigned long long)cs.prepare_scans,
        (unsigned long long)cs.prepare_cache_hits);

  // Unchanged graph: the cache answers and the O(m) scan stays skipped.
  bpath_composition_reset();
  CHECK(ssp_bpath_ws(ws, &g, 0, d, pr) == DMMSY_OK, "F5: second call");
  bpath_composition_stats(&cs);
  CHECK(cs.prepare_cache_hits == 1 && cs.prepare_scans == 0,
        "F5: second call did not answer from the cache (scans=%llu hits=%llu)",
        (unsigned long long)cs.prepare_scans,
        (unsigned long long)cs.prepare_cache_hits);

  // The blind spot: shrink the weights in place, leaving mean_weight --
  // part of the key -- exactly as it was. Shrinking on purpose: growing
  // would make the real max_w exceed the cached geometry, which violates
  // the ring window and aborts an asserts build -- the exact danger the
  // contract warns about -- so the wrong-answer demonstration is
  // deliberately not asserted here. A15 is its detector.
  for (node_t i = 0; i < g.m; i++)
    g.edges[i].w = g.edges[i].w * (weight_t)0.5 + (weight_t)0.25;
  bpath_composition_reset();
  CHECK(ssp_bpath_ws(ws, &g, 0, d, pr) == DMMSY_OK, "F5: blind-spot call");
  bpath_composition_stats(&cs);
  CHECK(cs.prepare_cache_hits == 1 && cs.prepare_scans == 0,
        "F5: an in-place weight edit that leaves the key alone did not hit "
        "the cache (scans=%llu hits=%llu)",
        (unsigned long long)cs.prepare_scans,
        (unsigned long long)cs.prepare_cache_hits);
  CHECK(dijkstra_ref(&g, 0, dref, NULL) == DMMSY_OK, "F5: dijkstra_ref");
  for (node_t i = 0; i < g.n; i++)
    CHECK(d_eq(d[i], dref[i]), "F5: d[%llu]=%g reference %g", NODE_U(i),
          (double)d[i], (double)dref[i]);

  // The gate: invalidate drops the key and the next call re-scans.
  CHECK(bpath_dial_invalidate_graph_cache_ws(NULL) == DMMSY_ERR_NULL_WORKSPACE,
        "F5: the _ws form accepted a NULL workspace");
  CHECK(bpath_dial_invalidate_graph_cache_ws(ws) == DMMSY_OK,
        "F5: the _ws form refused a valid workspace");
  bpath_composition_reset();
  CHECK(ssp_bpath_ws(ws, &g, 0, d, pr) == DMMSY_OK,
        "F5: call after invalidate");
  bpath_composition_stats(&cs);
  CHECK(cs.prepare_scans == 1 && cs.prepare_cache_hits == 0,
        "F5: invalidate did not force a re-scan (scans=%llu hits=%llu)",
        (unsigned long long)cs.prepare_scans,
        (unsigned long long)cs.prepare_cache_hits);
  CHECK(dijkstra_ref(&g, 0, dref, NULL) == DMMSY_OK, "F5: dijkstra_ref");
  for (node_t i = 0; i < g.n; i++)
    CHECK(d_eq(d[i], dref[i]), "F5: post-invalidate d[%llu]=%g reference %g",
          NODE_U(i), (double)d[i], (double)dref[i]);

  // The thread-local form, through the no-workspace entry point.
  CHECK(ssp_bpath(&g, 0, d, pr) == DMMSY_OK, "F5: thread-local call");
  for (node_t i = 0; i < g.m; i++)
    g.edges[i].w = g.edges[i].w * (weight_t)0.5 + (weight_t)0.25;
  bpath_dial_invalidate_graph_cache();
  bpath_composition_reset();
  CHECK(ssp_bpath(&g, 0, d, pr) == DMMSY_OK,
        "F5: thread-local call after invalidate");
  bpath_composition_stats(&cs);
  CHECK(cs.prepare_scans == 1 && cs.prepare_cache_hits == 0,
        "F5: the thread-local invalidate did not force a re-scan "
        "(scans=%llu hits=%llu)",
        (unsigned long long)cs.prepare_scans,
        (unsigned long long)cs.prepare_cache_hits);
  CHECK(dijkstra_ref(&g, 0, dref, NULL) == DMMSY_OK, "F5: dijkstra_ref");
  for (node_t i = 0; i < g.n; i++)
    CHECK(d_eq(d[i], dref[i]), "F5: thread-local d[%llu]=%g reference %g",
          NODE_U(i), (double)d[i], (double)dref[i]);

  free(d);
  free(dref);
  free(pr);
  free_graph(&g);
  dmmsy_workspace_destroy(ws);
  printf("done\n");
}

// F6  the prepared prune tier, behind its switch. The tier is
// discard-only: it skips expansions whose every out-arc candidate exceeds
// the budget, so the pruned run must be bit-identical to the unpruned one
// -- that parity is the gate, and the negative control below is what
// proves the gate can fail. The counters show the gate does something.
static void test_prune_tier(void) {
  printf("F6  prepared prune tier (gated)... ");
  CompositionStats cs_off, cs_on;

  // (a) Vacuity + parity on a chain cut by the budget: w = 10, B = 35
  // labels 0..30, and the vertex at 30 has its only out-arc candidate at
  // 40 -- dead work the tier must drop, and only the tier.
  {
    Builder b = builder_start(40, 39);
    for (node_t i = 0; i < 39; i++)
      builder_edge(&b, i, i + 1, (weight_t)10.0);
    CSRGraph g = builder_finish(&b);
    node_t s[1] = {0};
    weight_t sd[1] = {0.0};
    weight_t B = (weight_t)35.0;
    weight_t *d_off = (weight_t *)xmalloc(sizeof(weight_t) * g.n);
    weight_t *d_on = (weight_t *)xmalloc(sizeof(weight_t) * g.n);
    weight_t *d_ref = (weight_t *)xmalloc(sizeof(weight_t) * g.n);
    node_t *pr_off = (node_t *)xmalloc(sizeof(node_t) * g.n);
    node_t *pr_on = (node_t *)xmalloc(sizeof(node_t) * g.n);
    node_t *pr_ref = (node_t *)xmalloc(sizeof(node_t) * g.n);

    bpath_set_prune(DMMSY_PRUNE_OFF);
    bpath_composition_reset();
    CHECK(bmsp_bpath(&g, s, sd, 1, B, d_off, pr_off) == DMMSY_OK,
          "F6: chain OFF run");
    bpath_composition_stats(&cs_off);
    CHECK(cs_off.prune_expand_skips == 0,
          "F6: the OFF run skipped %llu expansions",
          (unsigned long long)cs_off.prune_expand_skips);

    bpath_set_prune(DMMSY_PRUNE_ON);
    bpath_composition_reset();
    CHECK(bmsp_bpath(&g, s, sd, 1, B, d_on, pr_on) == DMMSY_OK,
          "F6: chain ON run");
    bpath_composition_stats(&cs_on);
    CHECK(cs_on.prune_expand_skips >= 1,
          "F6: the ON run skipped nothing -- vacuity failed");
    CHECK(cs_on.budget_rejects <= cs_off.budget_rejects,
          "F6: pruning added budget rejects (%llu > %llu)",
          (unsigned long long)cs_on.budget_rejects,
          (unsigned long long)cs_off.budget_rejects);

    // The parity gate: the prune writes nothing the plain path would.
    CHECK(d_diff_count(d_off, d_on, g.n) == 0,
          "F6: prune ON changed the labels");
    CHECK(memcmp(pr_off, pr_on, sizeof(node_t) * g.n) == 0,
          "F6: prune ON changed the predecessors");

    // Correctness net against the independent reference.
    bf_multi(&g, s, sd, 1, B, d_ref, pr_ref);
    for (node_t i = 0; i < g.n; i++)
      CHECK(d_eq(d_on[i], d_ref[i]), "F6: d[%llu]=%g reference %g", NODE_U(i),
            (double)d_on[i], (double)d_ref[i]);
    check_pr_terminates("F6 chain", pr_on, d_on, g.n);

    // Negative control: corrupt one label in a copy and require the
    // comparator to notice. A parity gate that cannot report a difference
    // is indistinguishable from one that passes. The corruption targets
    // the first FINITE label: adding 1 to WEIGHT_MAX is still infinity and
    // the comparator would rightly call that identical.
    for (node_t i = 0; i < g.n; i++) {
      if (d_on[i] != WEIGHT_MAX) {
        d_on[i] += (weight_t)1.0;
        break;
      }
    }
    CHECK(d_diff_count(d_off, d_on, g.n) > 0,
          "F6: the parity comparator cannot fail");

    free(d_off);
    free(d_on);
    free(d_ref);
    free(pr_off);
    free(pr_on);
    free(pr_ref);
    free_graph(&g);
  }

  // (b) The recursion path: forced recursion over a long chain with more
  // seeds than the pivot threshold, so the pivot branch, the budgeted
  // phases and their boundaries all run with the tier on. Same parity
  // gate, and the boundary vertices guarantee the tier fires.
  {
    Builder b = builder_start(200, 199);
    for (node_t i = 0; i < 199; i++)
      builder_edge(&b, i, i + 1, (weight_t)10.0);
    CSRGraph g = builder_finish(&b);
    node_t s[8] = {0, 25, 50, 75, 100, 125, 150, 175};
    weight_t sd[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    weight_t B = (weight_t)35.0;
    weight_t *d_off = (weight_t *)xmalloc(sizeof(weight_t) * g.n);
    weight_t *d_on = (weight_t *)xmalloc(sizeof(weight_t) * g.n);
    weight_t *d_ref = (weight_t *)xmalloc(sizeof(weight_t) * g.n);
    node_t *pr_off = (node_t *)xmalloc(sizeof(node_t) * g.n);
    node_t *pr_on = (node_t *)xmalloc(sizeof(node_t) * g.n);
    node_t *pr_ref = (node_t *)xmalloc(sizeof(node_t) * g.n);

    bpath_set_recursion(DMMSY_RECURSION_ALWAYS);
    bpath_set_prune(DMMSY_PRUNE_OFF);
    bpath_composition_reset();
    CHECK(bmsp_bpath(&g, s, sd, 8, B, d_off, pr_off) == DMMSY_OK,
          "F6: recursion OFF run");
    bpath_composition_stats(&cs_off);

    bpath_set_prune(DMMSY_PRUNE_ON);
    bpath_composition_reset();
    CHECK(bmsp_bpath(&g, s, sd, 8, B, d_on, pr_on) == DMMSY_OK,
          "F6: recursion ON run");
    bpath_composition_stats(&cs_on);
    CHECK(cs_on.prune_expand_skips >= 1,
          "F6: the recursion ON run skipped nothing -- vacuity failed");
    CHECK(cs_off.prune_expand_skips == 0,
          "F6: the recursion OFF run skipped %llu expansions",
          (unsigned long long)cs_off.prune_expand_skips);
    CHECK(d_diff_count(d_off, d_on, g.n) == 0,
          "F6: prune ON changed the labels under the recursion");
    CHECK(memcmp(pr_off, pr_on, sizeof(node_t) * g.n) == 0,
          "F6: prune ON changed the predecessors under the recursion");

    bf_multi(&g, s, sd, 8, B, d_ref, pr_ref);
    for (node_t i = 0; i < g.n; i++)
      CHECK(d_eq(d_on[i], d_ref[i]), "F6: recursion d[%llu]=%g reference %g",
            NODE_U(i), (double)d_on[i], (double)d_ref[i]);
    check_pr_terminates("F6 recursion", pr_on, d_on, g.n);

    free(d_off);
    free(d_on);
    free(d_ref);
    free(pr_off);
    free(pr_on);
    free(pr_ref);
    free_graph(&g);
    bpath_set_recursion(DMMSY_RECURSION_AUTO);
    bpath_set_prune(DMMSY_PRUNE_OFF);
  }

  printf("done\n");
}

static void test_status_returns(void) {
  printf("F3  status returns... ");
  CSRGraph g = random_graph(200, 1000, 40.0);
  weight_t d[200];
  node_t p[200];

  CHECK(dijkstra_ref(NULL, 0, d, p) == DMMSY_ERR_NULL_GRAPH,
        "a NULL graph was not reported");
  CHECK(dijkstra_ref(&g, 0, NULL, p) == DMMSY_ERR_NULL_OUTPUT,
        "a NULL distance array was not reported");
  CHECK(dijkstra_ref(&g, g.n, d, p) == DMMSY_ERR_BAD_SOURCE,
        "an out-of-range source was not reported");
  CHECK(dijkstra_ref(&g, g.n + 1000, d, p) == DMMSY_ERR_BAD_SOURCE,
        "a far out-of-range source was not reported");

  CHECK(dijkstra_ref_ws(NULL, &g, 0, d, p) == DMMSY_ERR_NULL_WORKSPACE,
        "a NULL workspace was not reported");
  CHECK(ssp_bpath_ws(NULL, &g, 0, d, p) == DMMSY_ERR_NULL_WORKSPACE,
        "a NULL workspace was not reported by the Dial engine");
  // The NULL-workspace check has to fire before the seed validation, so the
  // other arguments have to be individually valid -- a non-NULL seed array and
  // a matching label array.
  node_t ws_src[1] = {0};
  weight_t ws_lab[1] = {0.0};
  CHECK(bmsp_bpath_ws(NULL, &g, ws_src, ws_lab, 1, 0.0, d, p) ==
            DMMSY_ERR_NULL_WORKSPACE,
        "a NULL workspace was not reported by bmsp");
  CHECK(bpath_dial_invalidate_graph_cache_ws(NULL) == DMMSY_ERR_NULL_WORKSPACE,
        "a NULL workspace was not reported by the cache invalidation");
  // The five _ws forms share one contract, so all five are held to it. Two
  // of them were outside this check, and the research form is the one entry
  // point in the API that nothing anywhere calls -- the Duan form is at
  // least reached through the bucket engine's heap hand-off.
  CHECK(ssp_duan_ws(NULL, &g, 0, d, p) == DMMSY_ERR_NULL_WORKSPACE,
        "a NULL workspace was not reported by the Duan engine");
  CHECK(ssp_duan_research_ws(NULL, &g, 0, d, p) == DMMSY_ERR_NULL_WORKSPACE,
        "a NULL workspace was not reported by the research engine");

  // And the two must actually run and agree with their plain forms, so an
  // entry point that has never executed cannot sit in the API looking
  // tested. The workspace is reused across both on purpose: that is the
  // path the rebuild-on-size-change rule in dmmsy_ws_put lives on.
  {
    weight_t d2[200];
    node_t p2[200];
    dmmsy_workspace *w = dmmsy_workspace_create();
    CHECK(ssp_duan_ws(w, &g, 0, d, p) == DMMSY_OK, "ssp_duan_ws did not run");
    CHECK(ssp_duan(&g, 0, d2, p2) == DMMSY_OK, "ssp_duan did not run");
    for (node_t i = 0; i < g.n; i++)
      CHECK(d_eq(d[i], d2[i]), "ssp_duan_ws d[%llu]=%g, plain form %g",
            NODE_U(i), (double)d[i], (double)d2[i]);
    CHECK(ssp_duan_research_ws(w, &g, 0, d, p) == DMMSY_OK,
          "ssp_duan_research_ws did not run");
    CHECK(ssp_duan_research(&g, 0, d2, p2) == DMMSY_OK,
          "ssp_duan_research did not run");
    for (node_t i = 0; i < g.n; i++)
      CHECK(d_eq(d[i], d2[i]), "ssp_duan_research_ws d[%llu]=%g, plain form %g",
            NODE_U(i), (double)d[i], (double)d2[i]);
    dmmsy_workspace_destroy(w);
  }

  node_t one[1] = {0};
  weight_t lab[1] = {0.0};
  CHECK(bmsp_bpath(&g, one, lab, 0, 0.0, d, p) == DMMSY_ERR_NO_SEEDS,
        "zero seeds was not reported");
  CHECK(bmsp_bpath(&g, NULL, lab, 1, 0.0, d, p) == DMMSY_ERR_NULL_SEEDS,
        "a NULL seed array was not reported");
  CHECK(bmsp_bpath(&g, one, NULL, 1, 0.0, d, p) == DMMSY_ERR_NULL_SEEDS,
        "a NULL seed label array was not reported");

  node_t dup[3] = {5, 9, 5};
  weight_t dlab[3] = {0.0, 1.0, 2.0};
  CHECK(bmsp_bpath(&g, dup, dlab, 3, 0.0, d, p) == DMMSY_ERR_DUPLICATE_SEEDS,
        "a repeated seed was not reported");

  node_t oor[1] = {g.n + 3};
  CHECK(bmsp_bpath(&g, oor, lab, 1, 0.0, d, p) == DMMSY_ERR_BAD_SOURCE,
        "an out-of-range seed was not reported");

  // The two heap-base multi-source faces share the same validation and
  // were never handed a bad argument before they existed.
  CHECK(bmsp_duan(&g, dup, dlab, 3, 0.0, d, p) == DMMSY_ERR_DUPLICATE_SEEDS,
        "bmsp_duan accepted a repeated seed");
  CHECK(bmsp_duan_research(&g, dup, dlab, 3, 0.0, d, p) ==
            DMMSY_ERR_DUPLICATE_SEEDS,
        "bmsp_duan_research accepted a repeated seed");
  CHECK(bmsp_duan(&g, one, NULL, 1, 0.0, d, p) == DMMSY_ERR_NULL_SEEDS,
        "bmsp_duan accepted a NULL seed label array");
  CHECK(bmsp_duan_research_ws(NULL, &g, one, lab, 1, 0.0, d, p) ==
            DMMSY_ERR_NULL_WORKSPACE,
        "a NULL workspace was not reported by bmsp_duan_research");
  CHECK(bmsp_duan_ws(NULL, &g, one, lab, 1, 0.0, d, p) ==
            DMMSY_ERR_NULL_WORKSPACE,
        "a NULL workspace was not reported by bmsp_duan");

  weight_t neg = -1.0;
  CHECK(bmsp_bpath(&g, one, lab, 1, neg, d, p) == DMMSY_ERR_BAD_BUDGET,
        "a negative budget was not reported");

  // Every status has a description, including one from outside the enum, so a
  // diagnostic can never itself fault.
  for (int s = DMMSY_OK; s <= DMMSY_ERR_TRUNCATED; s++)
    CHECK(dmmsy_status_str((dmmsy_status)s) != NULL, "status %d has no text",
          s);
  CHECK(dmmsy_status_str((dmmsy_status)999) != NULL,
        "an out-of-range status has no text");

  // A rejected call must not have written anything.
  weight_t probe[200];
  for (int i = 0; i < 200; i++)
    probe[i] = 12345.0;
  CHECK(bmsp_bpath(&g, dup, dlab, 3, 0.0, probe, p) != DMMSY_OK,
        "the duplicate-seed call unexpectedly succeeded");
  for (int i = 0; i < 200; i++)
    CHECK(probe[i] == 12345.0,
          "a call rejected by validation still wrote d[%d]", i);

  // The three engines beyond the baseline share its validation but were
  // never handed a bad argument: a regression that drops the check from
  // one of them passed every suite here.
  CHECK(ssp_duan(NULL, 0, d, p) == DMMSY_ERR_NULL_GRAPH,
        "ssp_duan accepted a NULL graph");
  CHECK(ssp_duan(&g, 0, NULL, p) == DMMSY_ERR_NULL_OUTPUT,
        "ssp_duan accepted a NULL distance array");
  CHECK(ssp_duan(&g, g.n, d, p) == DMMSY_ERR_BAD_SOURCE,
        "ssp_duan accepted an out-of-range source");
  CHECK(ssp_duan_research(NULL, 0, d, p) == DMMSY_ERR_NULL_GRAPH,
        "ssp_duan_research accepted a NULL graph");
  CHECK(ssp_duan_research(&g, 0, NULL, p) == DMMSY_ERR_NULL_OUTPUT,
        "ssp_duan_research accepted a NULL distance array");
  CHECK(ssp_duan_research(&g, g.n, d, p) == DMMSY_ERR_BAD_SOURCE,
        "ssp_duan_research accepted an out-of-range source");
  CHECK(ssp_bpath(NULL, 0, d, p) == DMMSY_ERR_NULL_GRAPH,
        "ssp_bpath accepted a NULL graph");
  CHECK(ssp_bpath(&g, 0, NULL, p) == DMMSY_ERR_NULL_OUTPUT,
        "ssp_bpath accepted a NULL distance array");
  CHECK(ssp_bpath(&g, g.n, d, p) == DMMSY_ERR_BAD_SOURCE,
        "ssp_bpath accepted an out-of-range source");

  // pr_out is optional; d_out is not. Every entry point must run to
  // completion with pr_out == NULL -- an engine that reads it
  // unconditionally crashes exactly there.
  CHECK(dijkstra_ref(&g, 3, d, NULL) == DMMSY_OK,
        "dijkstra_ref did not run with pr_out NULL");
  CHECK(ssp_duan(&g, 3, d, NULL) == DMMSY_OK,
        "ssp_duan did not run with pr_out NULL");
  CHECK(ssp_duan_research(&g, 3, d, NULL) == DMMSY_OK,
        "ssp_duan_research did not run with pr_out NULL");
  CHECK(ssp_bpath(&g, 3, d, NULL) == DMMSY_OK,
        "ssp_bpath did not run with pr_out NULL");
  CHECK(bmsp_bpath(&g, one, lab, 1, 0.0, d, NULL) == DMMSY_OK,
        "bmsp_bpath did not run with pr_out NULL");

  // A NaN budget is a bad budget, like a negative one.
  weight_t nan_b = (weight_t)NAN;
  CHECK(bmsp_bpath(&g, one, lab, 1, nan_b, d, p) == DMMSY_ERR_BAD_BUDGET,
        "a NaN budget was not reported");

  // On n == 0 every source id is out of range, so the entry points report
  // BAD_SOURCE and the degenerate base case is only reachable by asking
  // the predicate directly -- which must still say "nothing to do".
  {
    CSRGraph g0;
    g0.n = 0;
    g0.m = 0;
    g0.offset = NULL;
    g0.edges = NULL;
    g0.mean_weight = 0.0;
    CHECK(dijkstra_ref(&g0, 0, d, p) == DMMSY_ERR_BAD_SOURCE,
          "a source on the empty graph was not reported out of range");
    CHECK(dmmsy_degenerate(&g0, one, lab, 1, d, p) == 1,
          "the empty graph was not recognised as degenerate");
  }

  free_graph(&g);
  printf("done\n");
}

static void test_dmssy_bound_large(void) {
  printf("F7  ssp_dmssy batch lane growth... ");
  srand(777);
  CSRGraph g = random_graph(8000, 40000, (weight_t)100.0);
  weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * g.n);
  weight_t *dr = (weight_t *)xmalloc(sizeof(weight_t) * g.n);
  node_t *pr = (node_t *)xmalloc(sizeof(node_t) * g.n);
  CHECK(dijkstra_ref(&g, 0, dr, NULL) == DMMSY_OK, "F7: dijkstra_ref");
  CHECK(ssp_dmssy(&g, 0, d, pr) == DMMSY_OK, "F7: ssp_dmssy");
  for (node_t i = 0; i < g.n; i++)
    CHECK(d_eq(d[i], dr[i]), "F7: d[%llu]=%g ref %g", NODE_U(i), (double)d[i],
          (double)dr[i]);
  check_pr_terminates("F7 dmssy", pr, d, g.n);
  free(d);
  free(dr);
  free(pr);
  free_graph(&g);
  printf("done\n");
}

int main(void) {
  setvbuf(stdout, NULL, _IONBF, 0); // keep progress visible on abort
  printf("bpath hardening suite\n");
  test_rand_below();
  test_source_selection();
  test_heap();
  test_corpus();
  test_workspace_reuse();
  test_property();
  test_explicit_workspace();
  test_graph_validator();
  test_extreme_seed_labels();
  test_ring_window_boundary();
  test_exact_alloc_graph();
  test_concurrent_workspaces();
  test_graph_cache_freshness();
  test_prune_tier();
  test_status_returns();
  test_dmssy_bound_large();
  // Hand back the implicit workspaces the no-workspace entry points allocated,
  // so LeakSanitizer sees a clean process rather than a process-lifetime
  // allocation it has to be told to ignore.
  dmmsy_workspace_thread_release();
  if (g_failures) {
    printf("HARDENING FAILURES: %d\n", g_failures);
    return 1;
  }
  printf("All hardening tests passed.\n");
  return 0;
}
