#include "../include/common.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

// xmalloc and friends: allocation that cannot fail quietly. Every failure
// prints what was requested and aborts instead of continuing with NULL,
// which is how the engines would otherwise "fail" -- as a mystery crash
// somewhere downstream.
void *xmalloc(size_t sz) {
  void *p = malloc(sz);
  if (!p && sz) {
    fprintf(stderr, "xmalloc: failed to allocate %zu bytes\n", sz);
    abort();
  }
  return p;
}

void *xcalloc(size_t n, size_t sz) {
  void *p = calloc(n, sz);
  if (!p && n && sz) {
    fprintf(stderr, "xcalloc: failed to allocate %zu bytes\n", n * sz);
    abort();
  }
  return p;
}

void *xrealloc(void *q, size_t sz) {
  void *p = realloc(q, sz);
  if (!p && sz) {
    fprintf(stderr, "xrealloc: failed to reallocate %zu bytes\n", sz);
    abort();
  }
  return p;
}

// A9/A10: arc weights must be finite and non-negative, and the CSR's own
// shape must hold. Debug builds fail loudly on entry to any engine; release
// builds take both as the documented precondition, because checking them
// there would cost an O(n + m) scan per call.
int dmmsy_graph_ok(const CSRGraph *g) {
  // Pointers first. The loops below dereference both arrays, so a graph that
  // claims arcs but passes NULL for them crashed inside the validator rather
  // than being rejected. n == 0 / m == 0 legitimately pass NULL -- that is the
  // degenerate case A14 handles -- so only a non-zero count demands a pointer.
  if (!g)
    return 0;
  if (g->n > 0 && !g->offset)
    return 0;
  if (g->m > 0 && !g->edges)
    return 0;

  // Structure. This was the gap: the two lines that read
  // edges[offset[u] .. offset[u+1]) and the one that indexes d[v] with an
  // arc head ran against `// size n + 1` and `// size m` in common.h -- a
  // comment, not a check. A graph whose ranges run past m reads arcs that
  // were never allocated, and one whose head is >= n writes past the end of
  // d, pr, h_pos and the FindPivots stamps; both are memory faults, not
  // wrong answers, so nothing downstream could recover from them. The
  // scan already pays for one pass over the arcs and one over offset, and
  // only in debug builds.
  if (g->n > 0) {
    // Non-decreasing ranges, covering exactly the arcs that exist. With
    // offset[0] == 0 and offset[n] == m, monotonicity also bounds every
    // intermediate entry by m, which is what makes the arc loop below
    // in range.
    if (g->offset[0] != 0 || g->offset[g->n] != g->m)
      return 0;
    for (node_t i = 0; i < g->n; i++)
      if (g->offset[i] > g->offset[i + 1])
        return 0;
  }

  for (node_t i = 0; i < g->m; i++) {
    if (g->edges[i].v >= g->n)
      return 0;
    weight_t w = g->edges[i].w;
    if (!(w >= 0.0) || w == WEIGHT_MAX)
      return 0;
  }
  return 1;
}

// A14: the degenerate cases, made explicit. n == 0 has nothing to write.
// m == 0 has no relaxations to perform, so the answer is the seeds' own
// labels and nothing else. Every engine calls this and returns when the
// graph is degenerate, rather than letting the loops below discover it.
int dmmsy_degenerate(const CSRGraph *g, const node_t *src,
                     const weight_t *seed_d, node_t len_src, weight_t *d_out,
                     node_t *pr_out) {
  if (g->n == 0)
    return 1;
  if (g->m > 0)
    return 0;
  if (d_out)
    for (node_t i = 0; i < g->n; i++)
      d_out[i] = WEIGHT_MAX;
  if (pr_out)
    for (node_t i = 0; i < g->n; i++)
      pr_out[i] = NODE_MAX;
  if (d_out)
    for (node_t i = 0; i < len_src; i++)
      if (seed_d[i] != WEIGHT_MAX)
        d_out[src[i]] = seed_d[i];
  return 1;
}

// Shared algorithm parameters
Params get_params(node_t n) {
  Params p;
  double log2n = log2((double)n);
  p.k = (node_t)fmax(4.0, floor(pow(log2n, 1.0 / 3.0)));
  p.t = (node_t)fmax(2.0, floor(pow(log2n, 2.0 / 3.0)));
  return p;
}

// 4-Ary Heap

void init_heap(Fast4AryHeap *h, node_t n) {
  h->nodes = (HeapNode *)xmalloc(sizeof(HeapNode) * (n + 1));
  h->pos = (node_t *)xcalloc(n, sizeof(node_t)); // 0 means not in heap
  h->dirty = (node_t *)xmalloc(sizeof(node_t) * n);
  h->max_size = n;
}

void free_heap(Fast4AryHeap *h) {
  if (h->nodes)
    free(h->nodes);
  if (h->pos)
    free(h->pos);
  if (h->dirty)
    free(h->dirty);
}

static inline void push_up(Fast4AryHeap *h, node_t i) {
  HeapNode node = h->nodes[i];
  while (i > 1) {
    node_t par = (i - 2) / 4 + 1; // 4-ary parent
    HeapNode pnode = h->nodes[par];
    if (pnode.v <= node.v)
      break;
    h->nodes[i] = pnode;
    h->pos[pnode.i] = i;
    i = par;
  }
  h->nodes[i] = node;
  h->pos[node.i] = i;
}

void push_dec(Fast4AryHeap *h, node_t *sz, node_t *dcnt, node_t n, weight_t d) {
  node_t p = h->pos[n];
  node_t i;
  if (p == 0 || p == NODE_MAX) {
    // dirty[] is sized n and counts insert events, which is safe only
    // because a popped node is never re-inserted under non-negative
    // weights and strict "<". A violation of that invariant must fail
    // here rather than corrupt the heap.
    assert(*dcnt < h->max_size && "heap dirty[] overrun: node re-inserted");
    assert(*sz < h->max_size && "heap overflow: more live entries than nodes");
    (*sz)++;
    (*dcnt)++;
    i = *sz;
    h->dirty[*dcnt - 1] = n; // 0-indexed dirty
  } else {
    i = p;
    if (d >= h->nodes[i].v)
      return;
  }

  // Assign temporary value to be pushed up
  h->nodes[i].v = d;
  h->nodes[i].i = n;
  push_up(h, i);
}

static inline void push_down(Fast4AryHeap *h, node_t i, node_t sz) {
  HeapNode node = h->nodes[i];
  while (true) {
    node_t c1 = (i * 4) - 2;
    if (c1 > sz)
      break;

    node_t mc = c1;
    weight_t mcv = h->nodes[c1].v;
    HeapNode mc_node = h->nodes[c1];

    if (c1 + 1 <= sz && h->nodes[c1 + 1].v < mcv) {
      mc = c1 + 1;
      mc_node = h->nodes[mc];
      mcv = mc_node.v;
    }
    if (c1 + 2 <= sz && h->nodes[c1 + 2].v < mcv) {
      mc = c1 + 2;
      mc_node = h->nodes[mc];
      mcv = mc_node.v;
    }
    if (c1 + 3 <= sz && h->nodes[c1 + 3].v < mcv) {
      mc = c1 + 3;
      mc_node = h->nodes[mc];
      mcv = mc_node.v;
    }

    if (node.v <= mcv)
      break;

    h->nodes[i] = mc_node;
    h->pos[mc_node.i] = i;
    i = mc;
  }
  h->nodes[i] = node;
  h->pos[node.i] = i;
}

void pop_min(Fast4AryHeap *h, node_t *sz, weight_t *mv, node_t *mn) {
  HeapNode min_node = h->nodes[1];
  *mv = min_node.v;
  *mn = min_node.i;

  h->pos[*mn] = NODE_MAX;

  if (*sz == 1) {
    (*sz)--;
    return;
  }

  HeapNode last_node = h->nodes[*sz];
  (*sz)--;

  h->nodes[1] = last_node;
  h->pos[last_node.i] = 1;
  push_down(h, 1, *sz);
}

// Basic random double
static inline double rand_double(void) {
  return (double)rand() / (double)RAND_MAX;
}

// The Windows CRT exposes RAND_MAX == 32767, i.e. only 15 usable bits,
// so one draw cannot reach the node counts this benchmark uses. Two
// draws cover 30 bits, which is enough for n and m up to 2^30.
static inline uint32_t rand30(void) {
  return ((uint32_t)rand() << 15) | (uint32_t)rand();
}

// Uniform node in [0, n). `rand() % n` is biased unless n happens to
// divide RAND_MAX + 1, and cannot produce anything at all above
// RAND_MAX + 1. Draw 30 bits and reject the biased tail instead. The
// tail is at most n - 1 out of 2^30, so the loop is O(1). Exposed for
// the unit tests (C1: termination across n and chi-squared uniformity).
node_t rand_below(node_t n) {
  if (n <= 1)
    return 0;
  const uint64_t span = 1ull << 30;
  uint64_t limit = span - (span % (uint64_t)n);
  uint32_t r;
  do {
    r = rand30();
  } while ((uint64_t)r >= limit);
  return (node_t)(r % n);
}

// Random Graph Generator (same as CSRGraph.jl)
// Warning: This generates the graph randomly similarly to Julia
CSRGraph random_graph(node_t n, node_t m, weight_t max_w) {
  // A12: nonsensical arguments fail here, loudly, instead of dividing by
  // zero in rand_below or saturating every edge to INT32_MAX below.
  assert(n >= 1 && "random_graph: n must be at least 1");
  assert(max_w >= 0.0 && "random_graph: max_w must be non-negative");

  // Generate edges
  node_t *counts = (node_t *)xcalloc(n, sizeof(node_t));

  // We recreate edges to count and properly build CSR
  typedef struct {
    node_t u, v;
    weight_t w;
  } TempEdge;
  TempEdge *temp_edges = xmalloc(sizeof(TempEdge) * m);

  for (node_t i = 0; i < m; i++) {
    // Random 1 to n in Julia equates to 0 to n-1 in C
    node_t u = rand_below(n);
    node_t v = rand_below(n);
    weight_t w = rand_double() * max_w;
    temp_edges[i].u = u;
    temp_edges[i].v = v;
    temp_edges[i].w = w;
    counts[u]++;
  }

  CSRGraph g;
  g.n = n;
  g.m = m;
  g.offset = xmalloc(sizeof(node_t) * (n + 1));
  g.edges = xmalloc(sizeof(Edge) * m);

  // Prefix sums
  g.offset[0] = 0;
  for (node_t i = 0; i < n; i++) {
    g.offset[i + 1] = g.offset[i] + counts[i];
  }

  // Reuse counts as running index
  for (node_t i = 0; i < n; i++)
    counts[i] = 0;

  weight_t sum_w = 0.0;
  for (node_t i = 0; i < m; i++) {
    node_t u = temp_edges[i].u;
    node_t idx = g.offset[u] + counts[u];
    g.edges[idx].v = temp_edges[i].v;
    g.edges[idx].w = temp_edges[i].w;
    sum_w += temp_edges[i].w;
    counts[u]++;
  }
  g.mean_weight = (m > 0) ? (sum_w / (weight_t)m) : 0.0;

  free(counts);
  free(temp_edges);
  return g;
}

void free_graph(CSRGraph *g) {
  if (g->offset) {
    free(g->offset);
    g->offset = NULL;
  }
  if (g->edges) {
    free(g->edges);
    g->edges = NULL;
  }
}

// CSR stores each vertex's arcs contiguously, so the out-degree of v is the
// difference of two neighbours and no scan of the arc array is needed. The
// first vertex that owns at least one arc is the answer; a graph with no arcs
// has no such vertex and returns 0, which is the degenerate case the engines
// already short-circuit on m == 0.
node_t dmmsy_source_with_arcs(const CSRGraph *g) {
  for (node_t v = 0; v < g->n; v++)
    if (g->offset[v + 1] > g->offset[v])
      return v;
  return 0;
}
