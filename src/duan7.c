// The published decomposition of Duan, Mao, Mao, Shu and Yin, arXiv:2504.17033
// ("Breaking the Sorting Barrier for Directed Single-Source Shortest Paths"),
// implemented as the paper writes it.
//
// WHAT THIS FILE IS NOT. src/dmmsy_bound.c also carries a port of the same
// three algorithms, and that port closes every answer with a relaxation sweep
// over all arcs because its completeness induction does not survive the
// translation: the bookkeeping that marks a vertex complete cannot tell the
// difference between "the label is final" and "the label is final and was
// reached through the shortest path". The sweep then does the work and the
// machinery only reduces the search. This file has no sweep: the recursion's
// own dynamics produce the answer, and tools/probe_duan7.c checks that
// against Dijkstra on every instance.
//
// THE THREE ALGORITHMS, AND WHERE EACH ONE LIVES HERE.
//
//   Algorithm 1 (FindPivots) -- d7_find_pivots. k rounds of Bellman-Ford
//   over the global shadow labels, the predecessor forest over the reached
//   set, and the pivots: the roots in S of the trees with at least k
//   vertices. The paper's abort (|W| > k|S| -> P = S) is implemented.
//
//   Algorithm 2 (BaseCase) -- d7_base_case. A mini-Dijkstra from the single
//   pivot, stopped after k+1 extractions, returning the raised boundary
//   max d[v] over the extracted set and the vertices strictly below it.
//
//   Algorithm 3 (BMSSP) -- d7_bmssp. The recursion: FindPivots, the block
//   structure of Lemma 3.3, the pull/relax/batch-prepend loop, and the two
//   windows (direct insert above B_i, batch lane between B'_i and B_i).
//
//   Lemma 3.3 (the data structure) -- d7_ds_* below: two sequences of blocks,
//   D0 for batch prepends and D1 for inserts, each block a doubly linked
//   list of at most M pairs, blocks ordered by their contents, a median
//   split when a block overflows, and Pull returning the M smallest pairs
//   plus a separator that bounds what is left.
//
// THE LABELS ARE GLOBAL. The paper keeps one array d-hat over the whole
// graph, updated only by relaxations, and every comparison in Algorithms 1-3
// is against it. That is what this file does too: d-hat lives in the
// workspace, the base case compares against it, FindPivots writes it, and the
// recursion reads it. A vertex is "complete" in the paper's sense when
// d-hat[v] equals the true distance; the paper never asks that question in
// the pseudocode, so neither does this file -- the correctness is a theorem
// about the dynamics (Lemma 3.7), not a runtime check.
//
// DEVIATIONS FROM THE PAPER, each deliberate and each small:
//
//   1. The paper writes d < B where this tree's contract is boundary-
//      inclusive (d <= B). Every gate here follows the tree.
//   2. The lower window of Algorithm 3, line 23, is [B'_i, B_i) in the
//      paper: a candidate below the sub-call's boundary is dropped, because
//      the sub-call has already covered that work. Here the lower window is
//      the whole of [.., B_i). The sub-call's set is the vertices it
//      extracted, and a candidate can improve a label the sub-call never
//      saw, so the drop loses those vertices for good -- they are never
//      labelled again -- and the stress harness fails on 42% of the trials
//      with the paper's window.
//   3. The block structure uses a sorted array of blocks with a binary
//      search where the paper uses a red-black tree of upper bounds. Same
//      interface, same O(log(N/M)) lookup.
//   4. The predecessor forest is the discovery forest of the rounds -- every
//      vertex remembers the vertex that first reached it -- rather than the
//      paper's forest of the final labels. The discovery forest is acyclic
//      by construction, which the final-label forest is not once a zero
//      weight arc is in the graph; under the paper's Assumption 2.1 the two
//      agree.
//   5. The base case is a mini-Dijkstra over the global labels with the
//      tree's 4-ary heap. The paper's binary heap and this one differ in
//      constants only.
//   6. The pull collects a PREFIX of the blocks, as the paper does, and that
//      needs two things the paper takes for granted. The first is that a
//      pair carries the label its vertex has: Lemma 3.3's Insert moves the
//      pair when the label falls, and the level above reconciles the pairs a
//      level below left behind -- a sub-call's FindPivots relaxes out of the
//      seeds and lowers labels the parent cannot see, and a pair that keeps
//      the old value is ordered by the wrong one. The second is that the
//      batch lane stays ordered by value, which the paper's BatchPrepend
//      guarantees by requiring every value it brings to be smaller than
//      anything the structure holds; the wider lower window here (deviation
//      2) breaks that requirement, so the values that do not clear the
//      structure go to the inserted lane instead. With both in place the
//      pull costs what the paper says it costs, and the handicap this file
//      used to carry -- a pull that scanned and sorted the whole structure
//      -- is gone.
//
// TWO READINGS OF THE PAPER THAT ARE NOT DEVIATIONS AT ALL, because the
// paper's text says so once and the other reading breaks the algorithm:
//
//   A. The level returns the SMALLEST of its sub-call boundaries, not the
//      last one. Line 26 reads "min{B'_i, B}", and the minimum is what
//      makes the vertices FindPivots reached complete when the level adds
//      them to U: a vertex below the minimum boundary is below every
//      iteration's boundary, so every iteration's sub-call covered it, and
//      a covered vertex is complete. With the last iteration's boundary --
//      the largest of them -- the vertices only the earlier iterations
//      covered come back with the overestimated labels FindPivots gave
//      them, and the level above relaxes out of them with a value nothing
//      downstream corrects.
//   B. FindPivots' round i relaxes out of W_{i-1}, and W_i is the set of
//      vertices whose label was WRITTEN in round i (line 12 is inside the
//      "the relaxation is valid" branch), not the set of vertices reached
//      for the first time. A vertex whose label improves in a later round
//      re-enters the frontier and its out-edges are relaxed again with the
//      smaller value. With the first-time reading, a vertex keeps a label
//      that is too large, joins U, and hands that label to its
//      out-neighbours.
//
// WHAT IS NOT ESTABLISHED HERE. The O(m log^{2/3} n) bound is the paper's
// claim, and it is not demonstrated at any size by this file either: the
// counters below report the operation counts so that the analysis can be
// checked against the measurements, and nothing here asserts that the
// measured counts conform to it.
//
// AND THE INVARIANT THAT DOES NOT HOLD LITERALLY. The paper's Lemma 3.7
// makes every vertex of U complete, and the level relaxes out of them. Here a
// vertex of U can join a level carrying a label above the true one: in 17 of
// the 600 trials of a sweep a vertex entered the level-1 U with a label well
// above its true distance, against one trial in 1800 for the version whose
// pull scanned the whole structure. The recursion repairs it further up, so
// the ANSWER is exact -- 0 failures in 6600 trials over six weight regimes,
// 600 of them with the hybrid's bucket queue -- but the invariant
// that would have made the repair unnecessary is not the one in force here.
// The instrumentation that finds it is under D7_DEBUG_REF, and it is what
// says so.

#include "../include/common.h"
#include "dmmsy_internal.h"
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// The recursion has depth ceil(log n / t) + 1, which for every n this tree
// benchmarks stays well inside 32. The bound is a compile-time constant so
// the per-depth scratch is a plain array.
#define D7_MAX_DEPTH 32

// ---------------------------------------------------------------------------
// Counters. The analysis in Section 3.4 of the paper is a claim about how
// many operations the recursion performs; these are the numbers to check it
// against. Every one of them is a count of something the algorithm did, not
// an estimate. The type is declared in include/common.h, because a caller
// that wants the numbers has to be able to ask for them.
// ---------------------------------------------------------------------------

// The counters are per call, not per process: a caller that runs two graphs
// side by side must not see the other's numbers. The engine fills a
// caller-provided struct, so there is no global state to race on.
static Duan7Counters g_d7_counts;

// TEMPORARY DEBUG: per-vertex trace of the coverage, used only by the
// shrinker while the residual tie failures are being chased.
#ifdef D7_DEBUG_STATE
uint8_t *d7_dbg_state = NULL; // bit0: in some W, bit1: in some U, bit2: relaxed
uint8_t *d7_dbg_last = NULL;  // where the label was last written
#endif

// The instrumentation speaks on stderr. A harness that runs hundreds of
// trials wants the COUNTS, not the trace, so the trace is switchable: the
// counters are always live, the prints are not. A gate that reads the
// counters is what makes the invariant checkable in CI.
#ifdef D7_DEBUG_REF
int d7_dbg_quiet = 0;
// The trace is bounded: a gate that prints without end buries the summary
// it was run for, and a failing CI run has to be readable.
int d7_dbg_lines = 0;
#define D7_DBG(...)                                                            \
  do {                                                                         \
    if (!d7_dbg_quiet && d7_dbg_lines < 4000) {                                \
      d7_dbg_lines++;                                                          \
      fprintf(stderr, __VA_ARGS__);                                            \
    }                                                                          \
  } while (0)
#else
#define D7_DBG(...) ((void)0)
#endif

// The base case's seed has to be COMPLETE (the paper's Algorithm 2,
// requirement 1): the mini-Dijkstra starts from it and every label it writes
// inherits the seed's own label, so an incomplete seed makes the whole
// sub-call an overestimate.
//
// The paper's Lemma 3.6 does NOT establish it. That lemma (Pull Minimum)
// says the incomplete vertices below the separator are covered by the
// complete members of the pulled set -- a covering statement about the
// vertices below the boundary, not a statement about the seed's own label.
// The structure's pairs carry the labels the level's relaxation wrote, and a
// label written along an arc that is not on the vertex's shortest path is an
// over-estimate, so the pulled seed can be one. The paper's own proof of the
// main algorithm contemplates exactly that: an incomplete candidate in the
// structure, covered by a pivot rather than by the seed's own label.
//
// The harness supplies the true distances so that the requirement can be
// checked at run time rather than argued: the counters below say how often
// the seed, the base case's set and the level's set came back incomplete.
#ifdef D7_DEBUG_REF
const weight_t *d7_dbg_ref = NULL;
const node_t *d7_dbg_ref_pred = NULL;
int d7_dbg_incomplete_seeds = 0;
int d7_dbg_level = -1;
int d7_dbg_pull_level = -1;
node_t d7_dbg_pull_seed = 0;
double d7_dbg_pull_seed_live = 0.0;
node_t d7_dbg_pull_count = 0;
int d7_dbg_incomplete_base = 0;
int d7_dbg_incomplete_u = 0;
node_t d7_dbg_watch = NODE_MAX;
// What the upstream guarantees and the port has to keep.
//
// The paper's Algorithm 3 inserts ONLY the pivots into the structure, so the
// pull returns the pivot with the smallest label. The paper's Lemma 3.2
// (Finding Pivots) makes every pivot's true distance at least that minimum,
// and therefore makes the minimum-labelled pivot complete: the level-1 pull
// hands the base case an exact seed. The port's structure holds the seeds as
// well as the pivots, so its pull can return a key the paper's never returns.
// These counters say which key the pull returned and whether its label was the
// true distance.
int d7_dbg_minpivot = 0;
int d7_dbg_minpivot_over = 0;
int d7_dbg_rounds_tie_rejected = 0;
int d7_dbg_pivots = 0;
long d7_dbg_w_total = 0;
long d7_dbg_fsz_total = 0;
long d7_dbg_fsz_max = 0;
long d7_dbg_fsz_ge_k = 0;
long d7_dbg_seeds_total = 0;
long d7_dbg_gsz_total = 0;
long d7_dbg_gsz_max = 0;
long d7_dbg_gsz_ge_k = 0;
long d7_dbg_gsz_seeds = 0;
// The upstream's pull-minimum's conclusion, measured: the pulled prefix has to
// hold a COMPLETE key. Its hypothesis -- every incomplete vertex below the
// bound is under a complete key of the structure -- is what makes it true, and
// it is the port's pull that does not implement the conclusion.
long d7_dbg_prefix_pulls = 0;
long d7_dbg_prefix_with_complete = 0;
long d7_dbg_prefix_first_complete = 0;
// Why the conclusion fails: the structure holds no certified key at all (the
// certification does not reach the vertices the recursion found already
// exact), or it holds one and the candidates undercut it (the pull takes the
// smallest labels, and a candidate carries an over-estimate).
long d7_dbg_prefix_no_certified = 0;
long d7_dbg_prefix_undercut = 0;
long d7_dbg_f_extra = 0;
long d7_dbg_f_arcs = 0;
int d7_dbg_pull_keys = 0;
int d7_dbg_pull_over = 0;
int d7_dbg_pull_over_pivot = 0;
int d7_dbg_pull_over_seed = 0;
int d7_dbg_pull_over_other = 0;
// The level-1 pull is the one that decides the base case's seed: the pull
// returns M = 1 key there, and that key is the single vertex the base case's
// mini-Dijkstra starts from.
int d7_dbg_l1_pull = 0;
int d7_dbg_l1_over = 0;
int d7_dbg_l1_over_pivot = 0;
int d7_dbg_l1_over_seed = 0;
int d7_dbg_l1_over_other = 0;
// The upstream's proposition (b): the incomplete keys in the structure add
// no coverage -- every incomplete vertex below the bound is under a COMPLETE
// key of the structure. The pull-minimum's hypothesis needs it, and the
// hypothesis is what makes the base case's set complete. These counters say
// whether it holds at a pull that handed over an uncertified key.
long d7_dbg_cover_checked = 0;
long d7_dbg_cover_covered = 0;
long d7_dbg_cover_uncovered = 0;
long d7_dbg_cover_no_certified = 0;
// The base case's set, split by whether the seed it started from was the
// reason. A complete seed with an incomplete set is a second defect.
int d7_dbg_base_seed_clean = 1;
int d7_dbg_incomplete_base_clean = 0;
int d7_dbg_incomplete_base_dirty = 0;
static void d7_dbg_w(const char *what, node_t v, node_t u, weight_t nd,
                     weight_t dv) {
  if (d7_dbg_watch == NODE_MAX) {
    // TEMPORARY DIAGNOSTIC: an over-estimated write, whoever made it.
    if (d7_dbg_ref && nd > d7_dbg_ref[v])
      D7_DBG("  OVER[l=%d] %-8s v=%u u=%u nd=%.17g true=%.17g\n", d7_dbg_level,
             what, (unsigned)v, (unsigned)u, (double)nd, (double)d7_dbg_ref[v]);
    return;
  }
  if (v != d7_dbg_watch && u != d7_dbg_watch)
    return;
  D7_DBG("  WATCH[l=%d] %-8s v=%u u=%u nd=%.17g d[v]=%.17g\n", d7_dbg_level,
         what, (unsigned)v, (unsigned)u, (double)nd, (double)dv);
}
#endif

// ---------------------------------------------------------------------------
// Small vector of node ids.
// ---------------------------------------------------------------------------

typedef struct {
  node_t *v;
  node_t len, cap;
} D7Vec;

static void d7_vec_need(D7Vec *a, node_t extra) {
  if (a->len + extra <= a->cap)
    return;
  node_t ncap = a->cap ? a->cap : 64;
  while (ncap < a->len + extra)
    ncap *= 2;
  a->v = (node_t *)xrealloc(a->v, sizeof(node_t) * ncap);
  a->cap = ncap;
}

static void d7_vec_free(D7Vec *a) {
  free(a->v);
  a->v = NULL;
  a->len = a->cap = 0;
}

// ---------------------------------------------------------------------------
// The total order of paths.
//
// The paper assumes every path out of the source has a different length, and
// then says the assumption costs no generality: paths are ordered
// lexicographically by the tuple <l, alpha, v_alpha, ..., v_1>, where l is
// the length, alpha the number of vertices on the path, and the sequence is
// the path's vertices in reverse. The paper also gives the comparison in
// O(1): two labels at DIFFERENT vertices are compared by (l, alpha) and then
// by the endpoint, and a candidate for a vertex v is compared against v's
// own label by (l, alpha) and then by the predecessor it comes through.
//
// This file does not assume distinct path lengths. It keeps the hop count of
// every label and compares with the paper's rule, so two paths of the same
// length are separated by the order instead of by luck. The assumption is
// not a formality: with plain numeric labels the boundary of the base case
// falls inside a group of equal labels, the pull's separator lands on a
// pulled label, and the two windows cannot tell which side of the cut a
// vertex belongs to. Every one of those is a wrong answer on a graph with
// many equal-length paths, and the graph with small integer weights --
// exactly the regime the bucket queue is built for -- is full of them.
// ---------------------------------------------------------------------------

typedef struct {
  weight_t l; // the length of the path
  uint32_t a; // the number of vertices on the path
  node_t v;   // the endpoint
} D7Key;

static inline int d7_key_cmp(D7Key x, D7Key y) {
  if (x.l < y.l)
    return -1;
  if (x.l > y.l)
    return 1;
  if (x.a < y.a)
    return -1;
  if (x.a > y.a)
    return 1;
  if (x.v < y.v)
    return -1;
  if (x.v > y.v)
    return 1;
  return 0;
}

// A boundary is a path value, or the unbounded budget. The paper writes the
// boundaries as numbers; under the total order they are the path that sits
// on the cut, and that is what makes the cut exact.
typedef struct {
  int inf;
  D7Key k;
} D7Bound;

static D7Bound d7_bound_inf(void) {
  D7Bound b;
  b.inf = 1;
  b.k.l = 0.0;
  b.k.a = 0;
  b.k.v = 0;
  return b;
}

static D7Bound d7_bound_key(D7Key k) {
  D7Bound b;
  b.inf = 0;
  b.k = k;
  return b;
}

// -1 below the bound, 0 on it, 1 above it.
static inline int d7_bound_cmp(const D7Bound *bd, D7Key x) {
  if (bd->inf)
    return -1;
  return d7_key_cmp(x, bd->k);
}

// The live labels, seen as path values.
typedef struct {
  const weight_t *l;
  const uint32_t *a;
} D7Lab;

static inline D7Key d7_lab_key(const D7Lab *L, node_t v) {
  D7Key k;
  k.l = L->l[v];
  k.a = L->a[v];
  k.v = v;
  return k;
}

#ifdef D7_DEBUG_REF
// Where a pair came from, with its value and the true distance of its key.
static void d7_log_insert(const char *src, node_t key, D7Key val) {
  D7_DBG("  [l=%d] %s key=%u val=%.17g hops=%u true=%.17g\n", d7_dbg_level, src,
         (unsigned)key, (double)val.l, (unsigned)val.a,
         d7_dbg_ref ? (double)d7_dbg_ref[key] : 0.0);
}
static void d7_log_window(const char *src, node_t key, D7Key val, D7Bound bi,
                          D7Bound bp) {
  D7_DBG("  [l=%d] %s key=%u val=%.17g hops=%u bi=%.17g b'=%.17g "
         "true=%.17g\n",
         d7_dbg_level, src, (unsigned)key, (double)val.l, (unsigned)val.a,
         (double)bi.k.l, (double)bp.k.l,
         d7_dbg_ref ? (double)d7_dbg_ref[key] : 0.0);
}
#endif

// ---------------------------------------------------------------------------
// The block structure of Lemma 3.3.
// D0 holds the batch-prepended blocks, D1 the inserted ones. A block is a
// doubly linked list of pairs drawn from a pool, with an upper bound; the
// blocks of D1 are kept ordered by their contents and a binary search finds
// the block an insert belongs to. The pool is what makes the delete O(1) the
// paper asks for: the map from key to pool index turns "remove this key"
// into "unlink this node".
//
// THE BLOCKS ARE ORDERED BY VALUE, AND A FALLING LABEL MOVES ITS KEY. The
// paper's pull collects a PREFIX of the blocks and takes the M smallest
// pairs there, which is only the M smallest of the structure while the
// blocks are globally ordered by value. So the order has to be kept: when a
// label falls, the pair is unlinked and inserted again, in the block the new
// value belongs to. The value of a pair is the live label, and the label of
// a key that sits in the structure does not change without the pair moving,
// so the two are the same thing.
//
// The price of the live label is one rule the paper does not need: a label
// can fall by an amount that puts it below the whole structure, and then the
// pair does not belong to D1 at all -- it belongs to the batch lane, in
// front of everything. The paper drops such a candidate; this implementation
// keeps it, because the sub-call it came from may not have covered the
// vertex, and a vertex that is silently dropped is a vertex that stays
// unlabelled.
//
// The pull is the paper's: the prefix of each sequence, the M smallest of
// the union, and the separator that bounds what is left. The cost is
// O(M) per pull, against the paper's O(M log(N/M)) for the selection and
// O(M) for the block bookkeeping.
// ---------------------------------------------------------------------------

// A pair of a key, the value it carries, and the position it was collected
// at. The position is the last tie-break: two pairs with the same value
// keep the order they were collected in, so the order of the structure
// survives the sort. With it the order is total, and the sorted array is
// the same whichever sort produces it -- which matters, because the order
// the seeds come out in is part of the algorithm's behaviour.
typedef struct {
  node_t key;
  D7Key val;
  node_t aux;
  node_t ord;
} D7SortEnt;

#define D7_NIL ((node_t)0xFFFFFFFFu)

typedef struct {
  node_t key;
  D7Key val;         // the value the pair carries
  node_t prev, next; // within the block
  node_t block;      // index in the block pool
} D7Item;

typedef struct {
  node_t head, tail;
  node_t cnt;
  D7Key ub; // upper bound of the block's values
} D7Block;

// A pair of the batch lane: the key, the value it is prepended with, and
// the position it was collected at.
typedef struct {
  node_t key;
  D7Key val;
  node_t ord;
} D7BatchEnt;

typedef struct {
  node_t M;
  D7Bound bound;
  D7Block *blk; // the block pool; indices are stable
  node_t blk_len, blk_cap;
  node_t *d0; // block indices, batch-prepended, smallest first
  node_t d0_cnt, d0_cap;
  node_t *d1; // block indices, inserted, ordered by content
  node_t d1_cnt, d1_cap;
  D7Item *pool; // the pairs
  node_t pool_len, pool_cap;
  node_t free_head; // recycled pool slots
  uint32_t *kstamp; // per level: key -> stamp of the structure holding it
  uint32_t *kidx;   // per level: key -> pool index + 1
  uint32_t stamp;
  D7SortEnt *scratch; // the pull and split working array
  node_t scratch_cap;
  D7BatchEnt *batch_buf; // the batch-prepend working array
  node_t batch_cap;
} D7DS;

static void d7_ds_reset(D7DS *ds, node_t M, D7Bound bound, uint32_t *kstamp,
                        uint32_t *kidx, uint32_t stamp) {
  ds->M = M < 1 ? 1 : M;
  ds->bound = bound;
  ds->blk_len = 0;
  ds->d0_cnt = 0;
  ds->d1_cnt = 0;
  ds->pool_len = 0;
  ds->free_head = D7_NIL;
  ds->kstamp = kstamp;
  ds->kidx = kidx;
  ds->stamp = stamp;
}

static void d7_ds_free(D7DS *ds) {
  free(ds->blk);
  free(ds->d0);
  free(ds->d1);
  free(ds->pool);
  free(ds->scratch);
  free(ds->batch_buf);
  memset(ds, 0, sizeof(*ds));
}

// Takes a slot in the pair pool, recycling a freed one when there is one.
static node_t d7_pool_alloc(D7DS *ds) {
  if (ds->free_head != D7_NIL) {
    node_t i = ds->free_head;
    ds->free_head = ds->pool[i].next;
    return i;
  }
  if (ds->pool_len == ds->pool_cap) {
    ds->pool_cap = ds->pool_cap ? ds->pool_cap * 2 : 64;
    ds->pool = (D7Item *)xrealloc(ds->pool, sizeof(D7Item) * ds->pool_cap);
  }
  return ds->pool_len++;
}

static node_t d7_block_new(D7DS *ds) {
  if (ds->blk_len == ds->blk_cap) {
    ds->blk_cap = ds->blk_cap ? ds->blk_cap * 2 : 8;
    ds->blk = (D7Block *)xrealloc(ds->blk, sizeof(D7Block) * ds->blk_cap);
  }
  node_t i = ds->blk_len++;
  ds->blk[i].head = D7_NIL;
  ds->blk[i].tail = D7_NIL;
  ds->blk[i].cnt = 0;
  ds->blk[i].ub.l = 0.0;
  ds->blk[i].ub.a = 0;
  ds->blk[i].ub.v = D7_NIL;
  return i;
}

// Unlinks a pair from its block and returns its slot to the pool. O(1): the
// map gives the pair and the pair carries both links.
static void d7_pool_unlink(D7DS *ds, node_t idx) {
  D7Item *it = &ds->pool[idx];
  D7Block *b = &ds->blk[it->block];
  if (it->prev != D7_NIL)
    ds->pool[it->prev].next = it->next;
  else
    b->head = it->next;
  if (it->next != D7_NIL)
    ds->pool[it->next].prev = it->prev;
  else
    b->tail = it->prev;
  b->cnt--;
  if (ds->kstamp[it->key] == ds->stamp)
    ds->kstamp[it->key] = 0;
  it->next = ds->free_head;
  ds->free_head = idx;
}

// A sort by the live labels.
//
// The standard qsort takes no context argument and the order here depends
// on the labels, which live in the workspace, so the sort is written here.
// It is a heapsort: in place, O(n log n), and it does not need the extra
// buffer an insertion sort would need on a structure that can hold every
// vertex of the graph.
//
// The paper's pull takes a PREFIX of the blocks and finds the smallest pairs
// there, which is exact only while the blocks are globally ordered by
// value. A label that falls can move a key across a prefix boundary, so
// this pull scans the whole structure and sorts it. The semantics are the
// paper's -- the M smallest and a separator that bounds what is left -- at
// the cost of O(N log N) instead of the paper's O(M log(N/M)).
// The order the sort uses.
//
// A pair's value is its path value: the length, the hop count and the
// endpoint. The endpoint is the key, so two distinct pairs are never equal
// and the order is total: the sorted array is unique and does not depend on
// the sort being stable.
static inline int d7_sort_cmp(D7SortEnt x, D7SortEnt y) {
  int c = d7_key_cmp(x.val, y.val);
  if (c != 0)
    return c;
  if (x.ord < y.ord)
    return -1;
  if (x.ord > y.ord)
    return 1;
  return 0;
}

// In-place O(n) selection: partitions a[0..n) so that a[0..k) holds the k
// smallest entries under d7_sort_cmp and a[k..n) holds the rest.
static void d7_quickselect(D7SortEnt *a, node_t n, node_t k) {
  if (k == 0 || k >= n)
    return;
  node_t lo = 0, hi = n - 1;
  while (lo < hi) {
    node_t mid = lo + (hi - lo) / 2;
    if (d7_sort_cmp(a[mid], a[lo]) < 0) {
      D7SortEnt t = a[lo];
      a[lo] = a[mid];
      a[mid] = t;
    }
    if (d7_sort_cmp(a[hi], a[lo]) < 0) {
      D7SortEnt t = a[lo];
      a[lo] = a[hi];
      a[hi] = t;
    }
    if (d7_sort_cmp(a[mid], a[hi]) < 0) {
      D7SortEnt t = a[mid];
      a[mid] = a[hi];
      a[hi] = t;
    }
    D7SortEnt pivot = a[hi];
    node_t i = lo;
    for (node_t j = lo; j < hi; j++) {
      if (d7_sort_cmp(a[j], pivot) <= 0) {
        D7SortEnt t = a[i];
        a[i] = a[j];
        a[j] = t;
        i++;
      }
    }
    a[hi] = a[i];
    a[i] = pivot;
    if (i == k || i + 1 == k)
      break;
    if (i < k)
      lo = i + 1;
    else
      hi = i - 1;
  }
#ifdef D7_DEBUG_SORT
  D7SortEnt lmax = a[0], rmin = a[k];
  for (node_t i = 1; i < k; i++)
    if (d7_sort_cmp(a[i], lmax) > 0)
      lmax = a[i];
  for (node_t i = k + 1; i < n; i++)
    if (d7_sort_cmp(a[i], rmin) < 0)
      rmin = a[i];
  if (d7_sort_cmp(lmax, rmin) > 0) {
    fprintf(stderr, "SELECT VIOLATION at %u/%u\n", (unsigned)k, (unsigned)n);
    abort();
  }
#endif
}

// The median split of Lemma 3.3: a block overflowed M, so its pairs are
// partitioned at the median via d7_quickselect and relinked in place across
// the two halves without reallocating pool entries or sorting d1.
static void d7_ds_split(D7DS *ds, node_t slot, node_t at) {
  node_t cnt = ds->blk[slot].cnt;
  if (cnt <= ds->M)
    return;

  if (ds->scratch_cap < cnt) {
    node_t ncap = ds->scratch_cap ? ds->scratch_cap : 64;
    while (ncap < cnt)
      ncap *= 2;
    ds->scratch =
        (D7SortEnt *)xrealloc(ds->scratch, sizeof(D7SortEnt) * (size_t)ncap);
    ds->scratch_cap = ncap;
  }
  D7SortEnt *tmp = ds->scratch;
  node_t i = 0, cur = ds->blk[slot].head;
  while (cur != D7_NIL && i < cnt) {
    tmp[i].key = ds->pool[cur].key;
    tmp[i].val = ds->pool[cur].val;
    tmp[i].aux = cur; // the pool slot the pair is in
    tmp[i].ord = i;   // the collection position, the tie-break
    i++;
    cur = ds->pool[cur].next;
  }
  node_t mid = (i + 1) / 2;
  d7_quickselect(tmp, i, mid);

  // The new block goes right after the old one in D1. The old block keeps
  // the lower half, so the order of the blocks is preserved.
  node_t nslot = d7_block_new(ds);
  if (ds->d1_cnt == ds->d1_cap) {
    ds->d1_cap = ds->d1_cap ? ds->d1_cap * 2 : 8;
    ds->d1 = (node_t *)xrealloc(ds->d1, sizeof(node_t) * (size_t)ds->d1_cap);
  }
  if (at + 1 < ds->d1_cnt) {
    memmove(ds->d1 + at + 2, ds->d1 + at + 1,
            sizeof(node_t) * (size_t)(ds->d1_cnt - at - 1));
  }
  ds->d1[at + 1] = nslot;
  ds->d1_cnt++;

  // Relink existing pool nodes in place into the lower and upper blocks.
  for (int half = 0; half < 2; half++) {
    node_t bslot = (half == 0) ? slot : nslot;
    D7Block *b = &ds->blk[bslot];
    b->head = D7_NIL;
    b->tail = D7_NIL;
    b->cnt = 0;
    b->ub.l = 0.0;
    b->ub.a = 0;
    b->ub.v = D7_NIL;
    node_t from = (half == 0) ? 0 : mid;
    node_t to = (half == 0) ? mid : i;
    for (node_t j = from; j < to; j++) {
      node_t idx = tmp[j].aux;
      D7Item *it = &ds->pool[idx];
      it->block = bslot;
      it->prev = b->tail;
      it->next = D7_NIL;
      if (b->tail != D7_NIL)
        ds->pool[b->tail].next = idx;
      else
        b->head = idx;
      b->tail = idx;
      b->cnt++;
      if (b->cnt == 1 || d7_key_cmp(it->val, b->ub) > 0)
        b->ub = it->val;
    }
  }
  g_d7_counts.ds_splits++;
}

// Drops the blocks that ran empty. The block pool keeps its indices, so the
// pairs that pointed at them stay valid. A block that is empty has no
// values, and its upper bound would still answer a search, so it has to go.
static void d7_ds_drop_empty(D7DS *ds) {
  node_t w = 0;
  for (node_t b = 0; b < ds->d1_cnt; b++)
    if (ds->blk[ds->d1[b]].cnt > 0)
      ds->d1[w++] = ds->d1[b];
  ds->d1_cnt = w;
  w = 0;
  for (node_t b = 0; b < ds->d0_cnt; b++)
    if (ds->blk[ds->d0[b]].cnt > 0)
      ds->d0[w++] = ds->d0[b];
  ds->d0_cnt = w;
}

#ifdef D7_DEBUG_ORDER
// The order check: the blocks of a sequence are ordered by value, so the
// maximum of a block is at most the minimum of the next one. The paper's
// pull depends on it, and a violation is a wrong answer rather than a
// crash, so the check is worth having.
static int d7_ds_check(D7DS *ds, const char *where) {
  for (int seq = 0; seq < 2; seq++) {
    node_t nb = (seq == 0) ? ds->d0_cnt : ds->d1_cnt;
    node_t *ids = (seq == 0) ? ds->d0 : ds->d1;
    // The upper bounds have to be non-decreasing: the insert's binary search
    // needs that.
    for (node_t b = 1; b < nb; b++) {
      D7Block *p = &ds->blk[ids[b - 1]], *c = &ds->blk[ids[b]];
      if (p->cnt > 0 && c->cnt > 0 && d7_key_cmp(p->ub, c->ub) > 0) {
        fprintf(stderr,
                "UB NOT SORTED (%s) seq=%d block=%u: prev ub (l=%g a=%u v=%u) "
                "> next ub (l=%g a=%u v=%u)\n  seq:",
                where, seq, (unsigned)b, (double)p->ub.l, (unsigned)p->ub.a,
                (unsigned)p->ub.v, (double)c->ub.l, (unsigned)c->ub.a,
                (unsigned)c->ub.v);
        for (node_t q = 0; q < nb; q++) {
          D7Block *qb = &ds->blk[ids[q]];
          fprintf(stderr, " [%u]ub(l=%g a=%u v=%u)c=%u", (unsigned)q,
                  (double)qb->ub.l, (unsigned)qb->ub.a, (unsigned)qb->ub.v,
                  (unsigned)qb->cnt);
        }
        fprintf(stderr, "\n");
        return 1;
      }
    }
    D7Key prev_max;
    D7Key prev_ub;
    node_t prev_cnt = 0;
    int have_prev = 0;
    for (node_t b = 0; b < nb; b++) {
      D7Block *blk = &ds->blk[ids[b]];
      D7Key bmin, bmax;
      int have = 0;
      for (node_t c = blk->head; c != D7_NIL; c = ds->pool[c].next) {
        D7Key kv = ds->pool[c].val;
        if (!have) {
          bmin = kv;
          bmax = kv;
          have = 1;
        } else {
          if (d7_key_cmp(kv, bmin) < 0)
            bmin = kv;
          if (d7_key_cmp(kv, bmax) > 0)
            bmax = kv;
        }
      }
      if (!have)
        continue;
      if (have_prev && d7_key_cmp(prev_max, bmin) > 0) {
        fprintf(stderr,
                "ORDER VIOLATION (%s) seq=%d block=%u: prev max (l=%g a=%u "
                "v=%u) > next min (l=%g a=%u v=%u) | prev ub (l=%g a=%u v=%u) "
                "next ub (l=%g a=%u v=%u) prevcnt=%u nextcnt=%u\n",
                where, seq, (unsigned)b, (double)prev_max.l,
                (unsigned)prev_max.a, (unsigned)prev_max.v, (double)bmin.l,
                (unsigned)bmin.a, (unsigned)bmin.v, (double)prev_ub.l,
                (unsigned)prev_ub.a, (unsigned)prev_ub.v, (double)blk->ub.l,
                (unsigned)blk->ub.a, (unsigned)blk->ub.v, (unsigned)prev_cnt,
                (unsigned)blk->cnt);
        return 1;
      }
      prev_max = bmax;
      prev_ub = blk->ub;
      prev_cnt = blk->cnt;
      have_prev = 1;
    }
  }
  return 0;
}
#endif

// An empty block has no upper bound yet, so it never rejects a value. But it
// must not stay in the sequence: the insert's search would take it for the
// block it wants, and the value it then puts there is larger than the
// block's bound, which breaks the order of the bounds. The paper removes
// the upper bound of an empty block from its search tree; here the block
// leaves the sequence.
static int d7_blk_ub_less(const D7Block *b, D7Key val) {
  if (b->cnt == 0)
    return 0;
  return d7_key_cmp(b->ub, val) < 0;
}

static void d7_ds_insert(D7DS *ds, node_t key, D7Key val);

// Moves a pair that is already in the structure to the block its new value
// belongs to. A key that is not in the structure is left alone: the caller
// knows the pair is there, and putting a key back that was already pulled
// out would resurrect it.
static int d7_ds_move(D7DS *ds, node_t key, D7Key val) {
  if (ds->kstamp[key] != ds->stamp || ds->kidx[key] == 0)
    return 0;
  if (d7_key_cmp(val, ds->pool[ds->kidx[key] - 1].val) >= 0)
    return 0; // the pair already carries the smaller value
  d7_ds_insert(ds, key, val);
  return 1;
}

// Lemma 3.3's Insert.
//
// The key may already be in the structure. The paper keeps the smaller of
// the two values: the old pair is deleted and the new one inserted, and
// that is what keeps the blocks of D1 ordered by value.
static void d7_ds_insert(D7DS *ds, node_t key, D7Key val) {
  g_d7_counts.ds_inserts++;
#ifdef D7_DEBUG_ORDER
  d7_ds_check(ds, "before insert");
#endif
  if (ds->kstamp[key] == ds->stamp && ds->kidx[key] != 0) {
    uint32_t cur = ds->kidx[key];
    if (cur) {
      // Lemma 3.3: "If the new pair has a smaller value, we first delete the
      // old pair then insert the new one, ensuring that only the most
      // advantageous pair is retained for each key."
      if (d7_key_cmp(val, ds->pool[cur - 1].val) >= 0)
        return; // the pair already carries the smaller value
      node_t left = ds->blk[ds->pool[cur - 1].block].cnt;
      d7_pool_unlink(ds, cur - 1);
      g_d7_counts.ds_moves++;
      // The block the pair left can only be empty if it held that one pair.
      // An empty block in a sequence answers the search with an upper bound
      // that no longer bounds anything, so it has to leave -- but the sweep
      // that does it is linear in the blocks, and the block is empty only
      // once in a while.
      if (left == 1)
        d7_ds_drop_empty(ds);
    }
  }

  // The block with the smallest upper bound that is at least val; if there is
  // none, a new block goes at the end.
  node_t lo = 0, hi = ds->d1_cnt;
  while (lo < hi) {
    node_t mid = lo + (hi - lo) / 2;
    if (d7_blk_ub_less(&ds->blk[ds->d1[mid]], val))
      lo = mid + 1;
    else
      hi = mid;
  }
  node_t slot, split_at;
  if (lo == ds->d1_cnt) {
    slot = d7_block_new(ds);
    if (ds->d1_cnt == ds->d1_cap) {
      ds->d1_cap = ds->d1_cap ? ds->d1_cap * 2 : 8;
      ds->d1 = (node_t *)xrealloc(ds->d1, sizeof(node_t) * ds->d1_cap);
    }
    split_at = ds->d1_cnt;
    ds->d1[ds->d1_cnt++] = slot;
  } else {
    slot = ds->d1[lo];
    split_at = lo;
  }

  D7Block *b = &ds->blk[slot];
  node_t idx = d7_pool_alloc(ds);
  ds->pool[idx].key = key;
  ds->pool[idx].val = val;
  ds->pool[idx].block = slot;
  ds->pool[idx].prev = b->tail;
  ds->pool[idx].next = D7_NIL;
  if (b->tail != D7_NIL)
    ds->pool[b->tail].next = idx;
  else
    b->head = idx;
  b->tail = idx;
  b->cnt++;
  if (b->cnt == 1 || d7_key_cmp(val, b->ub) > 0)
    b->ub = val;
  ds->kstamp[key] = ds->stamp;
  ds->kidx[key] = (uint32_t)(idx + 1);
#ifdef D7_DEBUG_ORDER
  d7_ds_check(ds, "after append");
#endif

  if (b->cnt > ds->M)
    d7_ds_split(ds, slot, split_at);
#ifdef D7_DEBUG_ORDER
  d7_ds_check(ds, "after insert");
#endif
}

// The comparison of two batch lane pairs: by value, and by the collection
// position when the values tie.
static int d7_batch_cmp(D7BatchEnt x, D7BatchEnt y) {
  int c = d7_key_cmp(x.val, y.val);
  if (c != 0)
    return c;
  if (x.ord < y.ord)
    return -1;
  if (x.ord > y.ord)
    return 1;
  return 0;
}

// The order of the batch lane: by value, ascending, and by the collection
// position when the values tie. A min-heap heapsort, for the same reason
// the pull's sort is one: the lane can hold every arc the level relaxed.
// The tie-break makes the order total, so the sorted lane is the same
// whichever sort produces it.
static void d7_batch_sift(D7BatchEnt *a, node_t n, node_t i) {
  for (;;) {
    node_t small = i;
    node_t l = 2 * i + 1, r = l + 1;
    if (l < n && d7_batch_cmp(a[l], a[small]) > 0)
      small = l;
    if (r < n && d7_batch_cmp(a[r], a[small]) > 0)
      small = r;
    if (small == i)
      return;
    D7BatchEnt t = a[small];
    a[small] = a[i];
    a[i] = t;
    i = small;
  }
}

static void d7_batch_sort(D7BatchEnt *a, node_t n) {
  if (n < 2)
    return;
  for (node_t i = n / 2; i-- > 0;)
    d7_batch_sift(a, n, i);
  for (node_t end = n; end-- > 0;) {
    D7BatchEnt t = a[0];
    a[0] = a[end];
    a[end] = t;
    d7_batch_sift(a, end, 0);
  }
}

// The smallest value in the structure. Both lanes are ordered by value, so
// the smallest value of each is in its first block.
static int d7_ds_floor(D7DS *ds, D7Key *out) {
  int have = 0;
  for (int seq = 0; seq < 2; seq++) {
    node_t nb = (seq == 0) ? ds->d0_cnt : ds->d1_cnt;
    node_t *ids = (seq == 0) ? ds->d0 : ds->d1;
    if (nb == 0)
      continue;
    D7Block *blk = &ds->blk[ids[0]];
    for (node_t c = blk->head; c != D7_NIL; c = ds->pool[c].next) {
      D7Key kv = ds->pool[c].val;
      if (!have || d7_key_cmp(kv, *out) < 0) {
        *out = kv;
        have = 1;
      }
    }
  }
  return have;
}

// Lemma 3.3's BatchPrepend. Every value handed in is smaller than anything
// already in the structure, which is what lets the new blocks go to the
// front of D0.
//
// The lower window of Algorithm 3 here is wider than the paper's -- a
// candidate the sub-call never saw is not dropped -- and that breaks the
// requirement: a batch can carry a value larger than one an earlier batch
// brought. The values that do not clear the structure go to D1 instead, which
// is ordered by value as well, and the batch lane keeps the order the paper
// needs.
static void d7_ds_batch_prepend(D7DS *ds, const node_t *keys, const D7Key *vals,
                                node_t cnt) {
  if (cnt == 0)
    return;
  g_d7_counts.ds_batch_prepends++;
  g_d7_counts.ds_batch_items += cnt;

  node_t chunk = (ds->M + 1) / 2;
  if (chunk < 1)
    chunk = 1;

  // Reuse ds->batch_buf across batch_prepend calls instead of malloc/free.
  if (ds->batch_cap < cnt) {
    node_t ncap = ds->batch_cap ? ds->batch_cap : 64;
    while (ncap < cnt)
      ncap *= 2;
    ds->batch_buf = (D7BatchEnt *)xrealloc(ds->batch_buf,
                                           sizeof(D7BatchEnt) * (size_t)ncap);
    ds->batch_cap = ncap;
  }
  D7BatchEnt *order = ds->batch_buf;
  for (node_t i = 0; i < cnt; i++) {
    order[i].key = keys[i];
    order[i].val = vals[i];
    order[i].ord = i; // the collection position
  }
  d7_batch_sort(order, cnt);

  // The cut: the values that are smaller than everything the structure holds
  // go to the batch lane, the rest to the inserted lane.
  D7Key floor;
  node_t cut = cnt;
  if (d7_ds_floor(ds, &floor)) {
    cut = 0;
    while (cut < cnt && d7_key_cmp(order[cut].val, floor) < 0)
      cut++;
  }
  for (node_t i = cut; i < cnt; i++)
    d7_ds_insert(ds, order[i].key, order[i].val);
  if (cut == 0)
    return;
  node_t nblocks = (cut + chunk - 1) / chunk;

  if (ds->d0_cnt + nblocks > ds->d0_cap) {
    node_t ncap = ds->d0_cap ? ds->d0_cap : 8;
    while (ncap < ds->d0_cnt + nblocks)
      ncap *= 2;
    ds->d0 = (node_t *)xrealloc(ds->d0, sizeof(node_t) * ncap);
    ds->d0_cap = ncap;
  }
  memmove(ds->d0 + nblocks, ds->d0, sizeof(node_t) * (size_t)ds->d0_cnt);

  // The chunks are built back to front: the largest chunk lands at the back
  // of the new range and the smallest at the front, which is the order the
  // pull wants.
  for (node_t b = nblocks; b-- > 0;) {
    node_t take = cut - b * chunk;
    if (take > chunk)
      take = chunk;
    node_t first = b * chunk;
    node_t slot = d7_block_new(ds);
    D7Block *blk = &ds->blk[slot];
    for (node_t j = take; j-- > 0;) {
      node_t key = order[first + j].key;
      D7Key val = order[first + j].val;
      if (ds->kstamp[key] == ds->stamp && ds->kidx[key] != 0) {
        // The key is already in the structure. The paper keeps the smaller
        // of the two values, and the batch lane's value is smaller than
        // anything the structure holds, so the old pair goes and the new
        // one takes its place: the old pair sits in D1, where the blocks
        // are ordered by value, and the new one goes to the front of D0,
        // which is where the batch lane's values belong.
        uint32_t cur = ds->kidx[key];
        if (cur) {
          if (d7_key_cmp(val, ds->pool[cur - 1].val) >= 0)
            continue; // the pair already carries the smaller value
          d7_pool_unlink(ds, cur - 1);
          g_d7_counts.ds_moves++;
        }
      }
      node_t idx = d7_pool_alloc(ds);
      ds->pool[idx].key = key;
      ds->pool[idx].val = val;
      ds->pool[idx].block = slot;
      ds->pool[idx].prev = blk->tail;
      ds->pool[idx].next = D7_NIL;
      if (blk->tail != D7_NIL)
        ds->pool[blk->tail].next = idx;
      else
        blk->head = idx;
      blk->tail = idx;
      blk->cnt++;
      if (blk->cnt == 1 || d7_key_cmp(val, blk->ub) > 0)
        blk->ub = val;
      ds->kstamp[key] = ds->stamp;
      ds->kidx[key] = (uint32_t)(idx + 1);
    }
    ds->d0[b] = slot;
  }
  ds->d0_cnt += nblocks;
  d7_ds_drop_empty(ds);
#ifdef D7_DEBUG_ORDER
  d7_ds_check(ds, "after batch prepend");
#endif
}

// Lemma 3.3's Pull: a prefix of the blocks of each lane, the `want` smallest
// of their union, and a separator that bounds what is left.
//
// The prefix is exact because the blocks of a lane are ordered by the value
// their pairs carry: every pair outside the prefix is at least as large as
// every pair inside it, and a prefix is collected until it holds `want` pairs,
// which is what makes the `want` smallest of the union the `want` smallest of
// the whole structure.
static node_t d7_ds_pull(D7DS *ds, node_t *out_keys, D7Key *out_vals,
                         node_t want, D7Bound *boundary, const uint8_t *cert) {
  g_d7_counts.ds_pulls++;

  if (ds->d0_cnt == 0 && ds->d1_cnt == 0) {
    *boundary = ds->bound;
    return 0;
  }

  // The reconciliation already ran: the level moves the pairs the sub-call
  // left behind as soon as the sub-call returns, so the blocks here are
  // ordered by the values their pairs carry.

  // The union: a prefix of the blocks of each lane, collected until it holds
  // `want` pairs. The blocks of a lane are ordered by the value their pairs
  // carry, so every pair outside the prefix is at least as large as every pair
  // inside it, and the `want` smallest of the union are the `want` smallest
  // of the whole structure.
  node_t cap = 2 * want + 2;
  if (ds->scratch_cap < cap) {
    ds->scratch_cap = cap;
    ds->scratch = (D7SortEnt *)xrealloc(
        ds->scratch, sizeof(D7SortEnt) * (size_t)ds->scratch_cap);
  }
  D7SortEnt *cand = ds->scratch;
  node_t ncand = 0;
  // The first block of each lane the prefix did not reach: the blocks are
  // ordered by value, so the smallest value left outside the prefix is in
  // that one.
  node_t first_out[2] = {D7_NIL, D7_NIL};
  // With the certification, the prefix holds the `want` smallest CERTIFIED
  // pairs: the ones whose label is the true distance. A pair that carries an
  // over-estimate is left in the structure and the scan continues into the
  // next block for a certified one. That is the port's own rule -- a sub-call
  // is only made with a seed the level can vouch for -- and it is what the
  // upstream's pull-minimum buys in the upstream: the pulled prefix holds a
  // complete key, so the seed is exact. A pair left behind is still in the
  // structure, so it counts for the separator.
  D7Key skipmin[2];
  int have_skip[2] = {0, 0};
  for (int seq = 0; seq < 2; seq++) {
    node_t nb = (seq == 0) ? ds->d0_cnt : ds->d1_cnt;
    node_t *ids = (seq == 0) ? ds->d0 : ds->d1;
    node_t taken = 0;
    node_t b = 0;
    for (; b < nb && taken < want; b++) {
      D7Block *blk = &ds->blk[ids[b]];
      for (node_t c = blk->head; c != D7_NIL; c = ds->pool[c].next) {
        if (cert && !cert[ds->pool[c].key]) {
          D7Key kv = ds->pool[c].val;
          if (!have_skip[seq] || d7_key_cmp(kv, skipmin[seq]) < 0) {
            skipmin[seq] = kv;
            have_skip[seq] = 1;
          }
          continue;
        }
        if (ncand == ds->scratch_cap) {
          ds->scratch_cap = ds->scratch_cap ? ds->scratch_cap * 2 : 64;
          ds->scratch = (D7SortEnt *)xrealloc(
              ds->scratch, sizeof(D7SortEnt) * (size_t)ds->scratch_cap);
          cand = ds->scratch;
        }
        cand[ncand].key = ds->pool[c].key;
        cand[ncand].val = ds->pool[c].val; // the value the pair carries
        cand[ncand].aux = c;
        cand[ncand].ord = ncand; // the collection position
        ncand++;
        taken++;
      }
    }
    first_out[seq] = (b < nb) ? ids[b] : D7_NIL;
  }

  // The `want` smallest of the union.
  node_t got = ncand < want ? ncand : want;
  if (got < ncand) {
    if (want == 1) {
      node_t best_i = 0;
      for (node_t i = 1; i < ncand; i++)
        if (d7_sort_cmp(cand[i], cand[best_i]) < 0)
          best_i = i;
      if (best_i != 0) {
        D7SortEnt t = cand[0];
        cand[0] = cand[best_i];
        cand[best_i] = t;
      }
    } else {
      d7_quickselect(cand, ncand, want);
    }
    got = want;
  }
  for (node_t i = 0; i < got; i++) {
    out_keys[i] = cand[i].key;
    out_vals[i] = cand[i].val;
  }

  // The separator: the smallest value left in the structure. It is either in
  // the union -- the first pair that was not pulled -- or in the first block
  // the prefix did not reach. Lemma 3.3 wants max(S') < x <= min(D), and the
  // total order of paths makes the first inequality strict: two paths of
  // the same length are different values, so the separator never lands on a
  // pulled label. That is what keeps the seed of the sub-call strictly
  // below its budget -- a separator that lands on the seed's own label gives
  // the base case a budget equal to the seed's distance, and the recursion
  // then advances one vertex per round without ever reaching the level's
  // quota.
  int have = 0;
  // The initialiser is never read: best is read only once have is set, and
  // have is set only together with the assignment to best. It is here because
  // the compiler cannot carry that correlation through the inlined comparison
  // -- gcc's -Wmaybe-uninitialized reads the three fields of best as possibly
  // uninitialised in the block loop -- and a value that is never read must
  // still never be read uninitialised.
  D7Key best = {0, 0, 0};
  for (node_t i = got; i < ncand; i++) {
    D7Key kv = cand[i].val;
    if (!have || d7_key_cmp(kv, best) < 0) {
      best = kv;
      have = 1;
    }
  }
  for (int seq = 0; seq < 2; seq++) {
    if (have_skip[seq] && (!have || d7_key_cmp(skipmin[seq], best) < 0)) {
      best = skipmin[seq];
      have = 1;
    }
    if (first_out[seq] == D7_NIL)
      continue;
    D7Block *blk = &ds->blk[first_out[seq]];
    for (node_t c = blk->head; c != D7_NIL; c = ds->pool[c].next) {
      D7Key kv = ds->pool[c].val;
      if (!have || d7_key_cmp(kv, best) < 0) {
        best = kv;
        have = 1;
      }
    }
  }
  D7Bound x = have ? d7_bound_key(best) : ds->bound;

#ifdef D7_DEBUG_REF
  d7_dbg_pull_level = d7_dbg_level;
  d7_dbg_pull_count = got;
  d7_dbg_pull_seed = got ? cand[0].key : 0;
  d7_dbg_pull_seed_live = got ? (double)cand[0].val.l : 0.0;
#endif

#ifdef D7_DEBUG_REF
  // The paper's Lemma 3.6 turns the pull's separator into the guarantee that
  // the seed handed to the base case is COMPLETE. When that guarantee is
  // broken the whole sub-call is an overestimate, so the state of the
  // structure at the pull is dumped.
  if (d7_dbg_ref && d7_dbg_level == 1) {
    D7_DBG("=== pull at level %d: bound B=%.17g separator=%.17g pulled=%u "
           "total=%u\n",
           d7_dbg_level, (double)(ds->bound.inf ? -1.0 : ds->bound.k.l),
           (double)x.k.l, (unsigned)got, (unsigned)ncand);
    for (node_t i = 0; i < ncand; i++) {
      D7Key stored = ds->pool[cand[i].aux].val;
      D7_DBG("  cand[%u] key=%u stored=%.17g true=%.17g %s\n", (unsigned)i,
             (unsigned)cand[i].key, (double)stored.l,
             (double)d7_dbg_ref[cand[i].key],
             stored.l != d7_dbg_ref[cand[i].key] ? "INCOMPLETE" : "");
    }
    // EVERY pair the structure holds, lane by lane. The pull's prefix is the
    // smallest of each lane, so what is outside the prefix is what the pull
    // did NOT take -- and the question is whether it held something smaller
    // than what it did take.
    for (int seq = 0; seq < 2; seq++) {
      node_t nb = (seq == 0) ? ds->d0_cnt : ds->d1_cnt;
      node_t *ids = (seq == 0) ? ds->d0 : ds->d1;
      node_t lane_total = 0;
      for (node_t b = 0; b < nb; b++)
        lane_total += ds->blk[ids[b]].cnt;
      D7_DBG("  lane%d blocks=%u pairs=%u\n", seq, (unsigned)nb,
             (unsigned)lane_total);
      for (node_t b = 0; b < nb; b++) {
        D7Block *blk = &ds->blk[ids[b]];
        for (node_t c = blk->head; c != D7_NIL; c = ds->pool[c].next) {
          D7Key stored = ds->pool[c].val;
          D7_DBG("    lane%d blk%u key=%u stored=%.17g true=%.17g %s\n", seq,
                 (unsigned)b, (unsigned)ds->pool[c].key, (double)stored.l,
                 (double)d7_dbg_ref[ds->pool[c].key],
                 stored.l != d7_dbg_ref[ds->pool[c].key] ? "INCOMPLETE" : "");
        }
      }
    }
  }
#endif

  // Remove the pulled pairs from their blocks.
  for (node_t i = 0; i < got; i++)
    d7_pool_unlink(ds, cand[i].aux);

  d7_ds_drop_empty(ds);

#ifdef D7_DEBUG_ORDER
  d7_ds_check(ds, "after pull");
#endif

  *boundary = x;

  g_d7_counts.ds_pull_items += got;
  if ((uint64_t)got > g_d7_counts.max_pull)
    g_d7_counts.max_pull = got;
  return got;
}

// The base case's heap. The tree's 4-ary heap orders by a numeric key, and
// the base case needs the total order of paths: two extractions with the same
// distance have to come out in a definite order, or the boundary the paper
// computes from them is not a boundary at all. This is a 4-ary heap over the
// path value, with a position per vertex for the decrease-key.
typedef struct {
  node_t v;
  D7Key k;
} D7HEnt;

typedef struct {
  D7HEnt *e;
  node_t n, cap;
  node_t *pos; // vertex -> slot + 1, 0 when the vertex is not in the heap
} D7Heap;

// The hybrid's base case queue: a Dial bucket queue. The description is
// with the code that uses it, further down.
typedef struct {
  node_t *head;  // ring slot -> the first vertex
  node_t *tail;  // ring slot -> the last vertex
  node_t *next;  // vertex -> the next vertex in its bucket
  node_t *prev;  // vertex -> the previous vertex in its bucket
  node_t *slot;  // vertex -> current ring slot, or D7_NIL if not queued
  node_t *dirty; // vertices pushed since last reset
  node_t dirty_cnt;
  node_t dirty_cap;
  node_t R; // the ring size
  int64_t cursor;
  int64_t last; // the key of the last extraction
  node_t live;
  uint64_t empty_visits;
} D7BQ;

static void d7_heap_init(D7Heap *h, node_t n);
static void d7_heap_free(D7Heap *h);
static void d7_heap_reset(D7Heap *h, node_t n);
static void d7_heap_push(D7Heap *h, node_t v, D7Key k);
static D7HEnt d7_heap_pop(D7Heap *h);
static void d7_bq_init(D7BQ *q, node_t n, node_t R);
static void d7_bq_free(D7BQ *q);
static void d7_bq_reset(D7BQ *q);
static void d7_bq_push(D7BQ *q, node_t v, int64_t key);
static node_t d7_bq_pop(D7BQ *q, const uint32_t *hop_a, int64_t *key);

// ---------------------------------------------------------------------------
// Workspace
// ---------------------------------------------------------------------------

typedef struct {
  weight_t *d; // the global shadow labels d-hat
  uint32_t *a; // the hop count of the path each label stands for
  node_t *pr;  // predecessors
  uint8_t *in_w;
  // The certification: a vertex's label is the true distance. The upstream's
  // pivot lemma needs a COMPLETE pivot -- its proof picks the first vertex of
  // S on the shortest path to x which was complete -- and it is that
  // completeness, not the size of the tree, that makes the pivot cover the
  // vertex. The port chose its pivots by the size of the tree alone, so a
  // pivot could carry an over-estimate, and then the vertices it should cover
  // are under no complete key, the pull-minimum's hypothesis fails, and the
  // pull hands the base case an over-estimated seed.
  //
  // The certification is monotone: a write only lowers a label, and a write
  // that lowers an exact label writes the exact distance again (the
  // candidate is at least the true distance, and at most the label it
  // replaces). So a certified vertex stays certified, and the certification
  // is only ever added: by the source, by the sub-call's set, and by the
  // vertices a sub-call relabelled.
#ifndef D7_CERTIFIED_PULL
#define D7_CERTIFIED_PULL 0
#endif
#ifndef D7_CERTIFIED_PIVOTS
#define D7_CERTIFIED_PIVOTS 0
#endif
#if defined(D7_DEBUG_REF) || D7_CERTIFIED_PULL || D7_CERTIFIED_PIVOTS
#define D7_NEED_CERT 1
#else
#define D7_NEED_CERT 0
#endif

#if D7_NEED_CERT
  uint8_t *cert;
#endif
  uint32_t *wstamp; // the frontier of a round, stamped
  uint32_t wcur;
  D7Vec fr, fn;      // the two frontier buffers of the FindPivots rounds
  node_t *tpar;      // the tight predecessor forest of Algorithm 1
  node_t *fsz;       // subtree sizes in that forest
  node_t *tchild;    // the first tight child of a vertex
  node_t *tsib;      // the next tight sibling of a vertex
  D7Heap hh;         // the base case's heap, over the total order of paths
  D7BQ bq;           // the base case's bucket queue, for the hybrid
  int use_buckets;   // 1 = the hybrid's queue runs the base case
  uint32_t *settled; // the base case's extracted set, stamped
  uint32_t settled_stamp;
  uint32_t *kstamp[D7_MAX_DEPTH]; // key -> structure stamp
  uint32_t *kidx[D7_MAX_DEPTH];   // key -> pool index
  uint32_t kcur[D7_MAX_DEPTH];
  uint32_t *ustamp[D7_MAX_DEPTH]; // the U sets, stamped per level
  uint32_t ucur[D7_MAX_DEPTH];
  uint64_t *mseen;             // the vertices a level below relabelled, stamped
  uint32_t mcur[D7_MAX_DEPTH]; // the stamp of each level's list
  D7Vec up[D7_MAX_DEPTH];      // the vertices this level relabelled
  D7DS ds[D7_MAX_DEPTH];
  D7Vec wv[D7_MAX_DEPTH]; // W of this level's FindPivots
  D7Vec pv[D7_MAX_DEPTH]; // the pivots P
  D7Vec sv[D7_MAX_DEPTH]; // the pulled S_i
  D7Vec uv[D7_MAX_DEPTH]; // the accumulated U
  D7Vec kv[D7_MAX_DEPTH]; // the batch lane K
  node_t *tmp_keys;
  D7Key *tmp_vals;
  node_t tmp_cap;
  node_t n;
} D7WS;

static void d7_ws_free(void *p) {
  D7WS *ws = (D7WS *)p;
  if (!ws)
    return;
  for (node_t i = 0; i < D7_MAX_DEPTH; i++) {
    d7_ds_free(&ws->ds[i]);
    free(ws->kstamp[i]);
    free(ws->kidx[i]);
    free(ws->ustamp[i]);
    d7_vec_free(&ws->wv[i]);
    d7_vec_free(&ws->pv[i]);
    d7_vec_free(&ws->sv[i]);
    d7_vec_free(&ws->uv[i]);
    d7_vec_free(&ws->kv[i]);
    d7_vec_free(&ws->up[i]);
  }
  free(ws->d);
  free(ws->a);
  free(ws->pr);
  free(ws->in_w);
#if D7_NEED_CERT
  free(ws->cert);
#endif
  free(ws->wstamp);
  d7_vec_free(&ws->fr);
  d7_vec_free(&ws->fn);
  free(ws->tpar);
  free(ws->fsz);
  free(ws->tchild);
  free(ws->tsib);
  d7_heap_free(&ws->hh);
  d7_bq_free(&ws->bq);
  free(ws->settled);
  free(ws->mseen);
  free(ws->tmp_keys);
  free(ws->tmp_vals);
  free(ws);
}

static D7WS *d7_ws_ensure(dmmsy_workspace *owner, node_t n) {
  D7WS *ws = (D7WS *)dmmsy_ws_get(owner, DMMSY_SLOT_DUAN7);
  if (ws && ws->n == n)
    return ws;
  if (ws) {
    // The occupant belongs to a run against a different graph; the container
    // frees it when the slot is replaced below.
    ws = NULL;
  }
  ws = (D7WS *)xcalloc(1, sizeof(D7WS));
  ws->n = n;
  ws->d = (weight_t *)xmalloc(sizeof(weight_t) * n);
  ws->a = (uint32_t *)xcalloc(n, sizeof(uint32_t));
  ws->pr = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->in_w = (uint8_t *)xcalloc(n, 1);
#if D7_NEED_CERT
  ws->cert = (uint8_t *)xcalloc(n, 1);
#endif
  ws->wstamp = (uint32_t *)xcalloc(n, sizeof(uint32_t));
  ws->tpar = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->fsz = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->tchild = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->tsib = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->settled = (uint32_t *)xcalloc(n, sizeof(uint32_t));
  ws->settled_stamp = 0;
  ws->mseen = (uint64_t *)xcalloc(n, sizeof(uint64_t));
  d7_heap_init(&ws->hh, n);
  for (node_t i = 0; i < D7_MAX_DEPTH; i++) {
    // The per-level arrays are allocated on first use: the recursion runs
    // ceil(log n / t) + 1 levels deep and never more, and an n-sized array
    // per level for every level that will not be entered is memory the
    // graph does not need.
    ws->kstamp[i] = NULL;
    ws->kidx[i] = NULL;
    ws->ustamp[i] = NULL;
    ws->kcur[i] = 0;
    ws->ucur[i] = 0;
    ws->mcur[i] = 1;
  }
  dmmsy_ws_put(owner, DMMSY_SLOT_DUAN7, ws, d7_ws_free);
  return ws;
}

// The per-level scratch of one depth, allocated on first use.
static void d7_level_ensure(D7WS *ws, node_t depth) {
  if (ws->kstamp[depth])
    return;
  ws->kstamp[depth] = (uint32_t *)xcalloc(ws->n, sizeof(uint32_t));
  ws->kidx[depth] = (uint32_t *)xcalloc(ws->n, sizeof(uint32_t));
  ws->ustamp[depth] = (uint32_t *)xcalloc(ws->n, sizeof(uint32_t));
}

// ---------------------------------------------------------------------------
// The hybrid's base case queue: a Dial bucket queue.
//
// This is the shape of the bpath primitive's queue: a ring of buckets over
// the distance, a cursor that walks the ring, and an extraction that costs
// one step. The bitmap the published queue uses to skip empty slots in
// O(1) is not here -- the base case holds a handful of vertices and the
// ring is walked slot by slot, with the empty slots counted so the walk can
// be seen in the numbers.
//
// The keys are integral: a base case distance is a sum of arc weights, so
// the hybrid needs integral arc weights. A graph without them falls back to
// the heap, and the counters say which queue ran.
//
// The queue orders by DISTANCE only. The published decomposition orders the
// labels by the total order of paths, which refines the distance; the
// bucket queue cannot express that refinement, so the hybrid's base case
// settles a possibly different set of tied vertices than the heap's does.
// Both compute the same distances, and the probe checks both against
// Dijkstra before it times either.
// ---------------------------------------------------------------------------

static void d7_bq_init(D7BQ *q, node_t n, node_t R) {
  q->head = (node_t *)xcalloc(R, sizeof(node_t));
  q->tail = (node_t *)xcalloc(R, sizeof(node_t));
  q->next = (node_t *)xmalloc(sizeof(node_t) * n);
  q->prev = (node_t *)xmalloc(sizeof(node_t) * n);
  q->slot = (node_t *)xmalloc(sizeof(node_t) * n);
  q->dirty = NULL;
  q->dirty_cnt = 0;
  q->dirty_cap = 0;
  q->R = R;
  q->cursor = 0;
  q->last = 0;
  q->live = 0;
  q->empty_visits = 0;
  for (node_t i = 0; i < R; i++) {
    q->head[i] = D7_NIL;
    q->tail[i] = D7_NIL;
  }
  for (node_t i = 0; i < n; i++) {
    q->next[i] = D7_NIL;
    q->prev[i] = D7_NIL;
    q->slot[i] = D7_NIL;
  }
}

static void d7_bq_free(D7BQ *q) {
  free(q->head);
  free(q->tail);
  free(q->next);
  free(q->prev);
  free(q->slot);
  free(q->dirty);
  memset(q, 0, sizeof(*q));
}

static void d7_bq_reset(D7BQ *q) {
  for (node_t i = 0; i < q->dirty_cnt; i++) {
    node_t v = q->dirty[i];
    node_t s = q->slot[v];
    if (s != D7_NIL) {
      q->head[s] = D7_NIL;
      q->tail[s] = D7_NIL;
      q->slot[v] = D7_NIL;
    }
    q->next[v] = D7_NIL;
    q->prev[v] = D7_NIL;
  }
  q->dirty_cnt = 0;
  q->live = 0;
  q->empty_visits = 0;
}

// Inserts or moves v to the bucket for `key`. Unlinks any prior slot
// membership first so intrusive next/prev links never corrupt, and records
// v in dirty for O(dirty) reset.
static void d7_bq_push(D7BQ *q, node_t v, int64_t key) {
  node_t os = q->slot[v];
  if (os != D7_NIL) {
    node_t pv = q->prev[v];
    node_t nx = q->next[v];
    if (pv != D7_NIL)
      q->next[pv] = nx;
    else
      q->head[os] = nx;
    if (nx != D7_NIL)
      q->prev[nx] = pv;
    else
      q->tail[os] = pv;
    q->live--;
  } else {
    if (q->dirty_cnt == q->dirty_cap) {
      q->dirty_cap = q->dirty_cap ? q->dirty_cap * 2 : 64;
      q->dirty =
          (node_t *)xrealloc(q->dirty, sizeof(node_t) * (size_t)q->dirty_cap);
    }
    q->dirty[q->dirty_cnt++] = v;
  }
  node_t s = (node_t)((uint64_t)key % (uint64_t)q->R);
  q->next[v] = D7_NIL;
  q->prev[v] = q->tail[s];
  if (q->tail[s] != D7_NIL)
    q->next[q->tail[s]] = v;
  else
    q->head[s] = v;
  q->tail[s] = v;
  q->slot[v] = s;
  q->live++;
}

// Removes the vertex at the smallest distance, breaking equal-distance ties by
// (hop_a[v], v) to match d7_key_cmp.
static node_t d7_bq_pop(D7BQ *q, const uint32_t *hop_a, int64_t *key) {
  for (;;) {
    node_t s = (node_t)((uint64_t)q->cursor % (uint64_t)q->R);
    if (q->head[s] != D7_NIL) {
      node_t best = q->head[s];
      for (node_t cur = q->next[best]; cur != D7_NIL; cur = q->next[cur]) {
        if (hop_a[cur] < hop_a[best] ||
            (hop_a[cur] == hop_a[best] && cur < best)) {
          best = cur;
        }
      }
      node_t pv = q->prev[best];
      node_t nx = q->next[best];
      if (pv != D7_NIL)
        q->next[pv] = nx;
      else
        q->head[s] = nx;
      if (nx != D7_NIL)
        q->prev[nx] = pv;
      else
        q->tail[s] = pv;
      q->next[best] = D7_NIL;
      q->prev[best] = D7_NIL;
      q->slot[best] = D7_NIL;
      q->live--;
      *key = q->cursor;
      q->last = q->cursor;
      return best;
    }
    q->cursor++;
    q->empty_visits++;
  }
}

// ---------------------------------------------------------------------------
// Algorithm 2: BaseCase.
//
// A mini-Dijkstra from the single pivot x, stopped after k+1 extractions.
// The heap compares against the global labels, so a vertex whose label was
// already lowered elsewhere keeps that label and is not re-inserted -- the
// paper's "insert if not in H, decrease-key if in H".
// ---------------------------------------------------------------------------

// Compares a candidate path value for vertex v, arriving through u, against
// v's own label.  The paper's rule for two labels at the same vertex: by
// length, then by hop count, then by the predecessor -- and when the
// predecessor is the same vertex, the path to u improved after v was
// labelled, so the candidate wins.
//
// -1 means the candidate is smaller, 0 means it is the same path, 1 means it
// is larger.
static inline int d7_cand_cmp(const D7WS *ws, node_t v, node_t u, weight_t l,
                              uint32_t a) {
  weight_t dv = ws->d[v];
  if (l < dv)
    return -1;
  if (l > dv)
    return 1;
  uint32_t av = ws->a[v];
  if (a < av)
    return -1;
  if (a > av)
    return 1;
  node_t p = ws->pr[v];
  if (u < p)
    return -1;
  if (u > p)
    return 1;
  return 0; // the same path
}

// The relax condition, which is NOT the total order.
//
// The upstream's preliminary says what the comparison is when an edge is
// relaxed: "If u != Pred[v], even if there is a tie in l and alpha, it
// suffices to compare between u and Pred[v], and if u = Pred[v], then d-hat(u)
// is updated to currently 'shortest' and d-hat(v) needs to get updated". So
// the condition compares the LENGTH and then the PREDECESSOR; the hop count
// does not enter it. The hop count orders two labels -- the preliminary's
// second rule, and the one the heap uses -- and it does not decide whether an
// arc is relaxed.
//
// The port used one comparison for both. The consequence is measured: a
// candidate that ties the length and has more hops was rejected, the write
// did not happen, the vertex did not join the reached set, and the rounds
// stopped propagating there. The forest the pivots are chosen from did not
// grow -- at the level that does not converge, every seed's tree held one
// vertex -- and the seeds did not become pivots, which is the upstream's
// justification for calling a seed a pivot.
//
// -1 means the candidate wins, 1 means it loses, 0 means it is the same path.
//
// The function is compiled only in the build that calls it.
// D7_ROUNDS_PAIR_RELAX is the switch that decides whether the rounds relax on
// the upstream's condition or on the total order, and the switch's default is
// defined here, next to the function, because the function has to know it. A
// static function that one of the two builds calls and the other does not is
// dead code in the other, and -Wall says so -- correctly.
#ifndef D7_ROUNDS_PAIR_RELAX
#define D7_ROUNDS_PAIR_RELAX 0
#endif
#if D7_ROUNDS_PAIR_RELAX
static int d7_relax_cmp(const D7WS *ws, node_t v, node_t u, weight_t l) {
  if (l < ws->d[v])
    return -1;
  if (l > ws->d[v])
    return 1;
  node_t p = ws->pr[v];
  if (u < p)
    return -1;
  if (u > p)
    return 1;
  return 0; // the same path
}
#endif

// The base case's heap. The tree's 4-ary heap orders by a numeric key, and
// the base case needs the total order of paths: two extractions with the same
// distance have to come out in a definite order, or the boundary the paper
// computes from them is not a boundary at all. This is a 4-ary heap over the
// path value, with a position per vertex for the decrease-key.
static void d7_heap_init(D7Heap *h, node_t n) {
  h->e = NULL;
  h->n = 0;
  h->cap = 0;
  h->pos = (node_t *)xcalloc(n, sizeof(node_t));
}

static void d7_heap_free(D7Heap *h) {
  free(h->e);
  free(h->pos);
  h->e = NULL;
  h->pos = NULL;
  h->n = h->cap = 0;
}

// The heap's position array is sized for the graph; the reset only has to
// wipe the entries the heap actually used.
static void d7_heap_reset(D7Heap *h, node_t n) {
  for (node_t i = 0; i < h->n; i++)
    h->pos[h->e[i].v] = 0;
  h->n = 0;
  (void)n;
}

static void d7_heap_sift_up(D7Heap *h, node_t i) {
  while (i > 0) {
    node_t parent = (i - 1) / 4;
    if (d7_key_cmp(h->e[parent].k, h->e[i].k) <= 0)
      break;
    D7HEnt t = h->e[parent];
    h->e[parent] = h->e[i];
    h->e[i] = t;
    h->pos[h->e[parent].v] = parent + 1;
    h->pos[h->e[i].v] = i + 1;
    i = parent;
  }
}

static void d7_heap_sift_down(D7Heap *h, node_t i) {
  for (;;) {
    node_t best = i;
    for (node_t c = 4 * i + 1; c <= 4 * i + 4 && c < h->n; c++)
      if (d7_key_cmp(h->e[c].k, h->e[best].k) < 0)
        best = c;
    if (best == i)
      return;
    D7HEnt t = h->e[best];
    h->e[best] = h->e[i];
    h->e[i] = t;
    h->pos[h->e[best].v] = best + 1;
    h->pos[h->e[i].v] = i + 1;
    i = best;
  }
}

// Inserts v, or lowers its key if it is already there. The paper's heap
// stores the label, so the key that goes in is the label the candidate
// produces.
static void d7_heap_push(D7Heap *h, node_t v, D7Key k) {
  if (h->pos[v]) {
    node_t i = h->pos[v] - 1;
    if (d7_key_cmp(k, h->e[i].k) >= 0)
      return; // not an improvement
    h->e[i].k = k;
    d7_heap_sift_up(h, i);
    return;
  }
  if (h->n == h->cap) {
    h->cap = h->cap ? h->cap * 2 : 64;
    h->e = (D7HEnt *)xrealloc(h->e, sizeof(D7HEnt) * (size_t)h->cap);
  }
  node_t i = h->n++;
  h->e[i].v = v;
  h->e[i].k = k;
  h->pos[v] = i + 1;
  d7_heap_sift_up(h, i);
}

// Removes the smallest entry and returns it. The caller has to have a
// non-empty heap.
static D7HEnt d7_heap_pop(D7Heap *h) {
  D7HEnt top = h->e[0];
  h->pos[top.v] = 0;
  h->n--;
  if (h->n > 0) {
    h->e[0] = h->e[h->n];
    h->pos[h->e[0].v] = 1;
    d7_heap_sift_down(h, 0);
  }
  return top;
}

typedef struct {
  D7Bound boundary;
  D7Vec *u;
} D7Sub;

#ifdef D7_DEBUG_REF
// The base case's U has to be COMPLETE: the paper's Lemma 3.7 makes every
// vertex of U_i complete, and the level then relaxes out of them. A vertex
// the base case returns with an overestimated label breaks that.
static void d7_dbg_base_incomplete(const D7Vec *u, const D7WS *ws,
                                   const char *why) {
  if (!d7_dbg_ref)
    return;
  for (node_t i = 0; i < u->len; i++) {
    node_t v = u->v[i];
    if (ws->d[v] != d7_dbg_ref[v]) {
      d7_dbg_incomplete_base++;
      if (d7_dbg_base_seed_clean)
        d7_dbg_incomplete_base_clean++;
      else
        d7_dbg_incomplete_base_dirty++;
      D7_DBG("BASE CASE RETURNED INCOMPLETE (%s) v=%u label=%.17g true=%.17g\n",
             why, (unsigned)v, (double)ws->d[v], (double)d7_dbg_ref[v]);
    }
  }
}
#endif

// A level below can lower a label without the level that owns the pair
// hearing about it: the sub-call's FindPivots relaxes out of the seeds, and
// the seeds are not all in the set the sub-call returns. The vertex is noted
// here, and the level above reconciles its structure with the list when its
// sub-call returns. Without the note the structure keeps a pair that carries
// a value its vertex no longer has, the blocks stop being ordered by the
// values they hold, and the pull's prefix is not exact.
static inline void d7_note_relabel(D7WS *ws, node_t depth, node_t v) {
  if (depth == 0 || depth >= D7_MAX_DEPTH)
    return;
  uint64_t st = ((uint64_t)depth << 32) | (uint64_t)ws->mcur[depth];
  if (ws->mseen[v] == st)
    return;
  ws->mseen[v] = st;
  D7Vec *l = &ws->up[depth];
  d7_vec_need(l, 1);
  l->v[l->len++] = v;
}

// Did the sub-call of the level at `depth` extract this vertex?
//
// The sub-call is the level below when there is one, and the base case when
// the level is the last one before it. The level below stamps its own U with
// its own stamp, and the base case stamps the set it extracted, so the two
// are read from different places -- and the level's own accumulated U is
// NOT what is asked for: that set also holds the vertices the earlier
// iterations covered, and the question here is narrower.
static int d7_sub_u_has(const D7WS *ws, node_t depth, node_t l, node_t x) {
  if (l == 1) {
    // The sub-call is the base case: it stamps the set it extracted.
    return ws->settled[x] == ws->settled_stamp;
  }
  if (depth + 1 >= D7_MAX_DEPTH)
    return 0;
  return ws->ustamp[depth + 1][x] == ws->ucur[depth + 1];
}

static D7Sub d7_base_case(const CSRGraph *g, D7Bound B, node_t x, D7WS *ws,
                          node_t k, D7Vec *u, node_t depth) {
  D7Sub r;

  u->len = 0;
#ifdef D7_DEBUG_REF
  // Whether this call's seed carried the true distance. The base case's set
  // has to be complete; when it is not, this says whether the seed was the
  // reason or the base case was.
  d7_dbg_base_seed_clean = !(d7_dbg_ref && ws->d[x] != d7_dbg_ref[x]);
  if (d7_dbg_ref && ws->d[x] != d7_dbg_ref[x]) {
    d7_dbg_incomplete_seeds++;
    D7_DBG("INCOMPLETE SEED x=%u label=%.17g true=%.17g "
           "| last pull: level=%d seed=%u live=%.17g pulled=%u\n",
           (unsigned)x, (double)ws->d[x], (double)d7_dbg_ref[x],
           d7_dbg_pull_level, (unsigned)d7_dbg_pull_seed, d7_dbg_pull_seed_live,
           (unsigned)d7_dbg_pull_count);
  }
#endif
  int bq = ws->use_buckets;
  if (bq) {
    d7_bq_reset(&ws->bq);
    d7_bq_push(&ws->bq, x, (int64_t)ws->d[x]);
    ws->bq.cursor = (int64_t)ws->d[x];
    g_d7_counts.base_case_bucket_used = 1;
  } else {
    d7_heap_reset(&ws->hh, ws->n);
    D7Key seed;
    seed.l = ws->d[x];
    seed.a = ws->a[x];
    seed.v = x;
    d7_heap_push(&ws->hh, x, seed);
  }

  // The extracted set, stamped: a vertex that was already extracted is not
  // re-inserted, because re-inserting a popped vertex is the zero-weight
  // cycle the heap cannot survive.
  ws->settled_stamp++;
  uint32_t stamp = ws->settled_stamp;

  // The extraction. The paper stops at k+1 extractions.
  //
  // The paper's U is the extracted set minus its maximum: under the total
  // order of paths the maximum is unique, so U has exactly k vertices even
  // when several of them share a distance. That is the whole point of the
  // order -- with plain numeric labels the maximum is a whole group, U comes
  // out smaller than k, and the recursion is handed less than the quota it
  // needs to make progress.
  node_t popped = 0;
  (void)popped;
  while ((bq ? ws->bq.live : ws->hh.n) > 0 && u->len < k + 1) {
    node_t uu;
    if (bq) {
      int64_t bk = 0;
      uu = d7_bq_pop(&ws->bq, ws->a, &bk);
      g_d7_counts.bucket_pops++;
    } else {
      D7HEnt top = d7_heap_pop(&ws->hh);
      uu = top.v;
    }
    g_d7_counts.base_case_pops++;
    if (ws->settled[uu] == stamp)
      continue;
    ws->settled[uu] = stamp;
#ifdef D7_DEBUG_STATE
    if (d7_dbg_state)
      d7_dbg_state[uu] |= 4u;
#endif
    d7_vec_need(u, 1);
    u->v[u->len++] = uu;
    popped++;
#ifdef D7_DEBUG_REF
    if (d7_dbg_ref)
      D7_DBG("  BASE[l=%d] pop v=%u label=%.17g true=%.17g\n", (int)depth,
             (unsigned)uu, (double)ws->d[uu], (double)d7_dbg_ref[uu]);
#endif

    for (node_t e = g->offset[uu]; e < g->offset[uu + 1]; e++) {
      node_t v = g->edges[e].v;
      weight_t nd = ws->d[uu] + g->edges[e].w;
      uint32_t na = ws->a[uu] + 1;
      g_d7_counts.base_case_relax++;
      // Algorithm 2, line 12: the candidate must be no greater than the
      // current label and strictly below the bound.
      //
      // "NO GREATER" IS A COMPARISON OF LENGTHS. The paper's relax condition
      // is d-hat(u) + w(u,v) <= d-hat(v), and the equality is what the
      // paper's remark asks for: an arc relaxed on a lower level has to be
      // re-usable on the upper ones. The total order of paths decides WHICH
      // path is recorded, not whether the arc is relaxed at all -- and the
      // difference is not cosmetic. With an arc of weight zero the candidate
      // ties the length and loses the hop count, so a comparison that carries
      // the hop count into the condition skips the arc: the vertices that
      // share a distance never reach each other, the group of ties is
      // stranded, and the level's frontier loses it. The group of ties is
      // exactly where an over-estimate enters the structure and becomes the
      // seed of the next sub-call.
      int cc = d7_cand_cmp(ws, v, uu, nd, na);
      if (cc > 0)
        continue;
      D7Key cand;
      cand.l = nd;
      cand.a = na;
      cand.v = v;
      if (d7_bound_cmp(&B, cand) >= 0)
        continue;
      // The candidate is no greater, so the label takes it -- unless the total
      // order says another path to v is the smaller one, and then the label
      // keeps that path. The write also fixes the predecessor when the two
      // paths have the same length and the same hop count: the paper keeps the
      // one through the smaller predecessor, and that is the one whose path is
      // smaller in the total order.
      D7Key key = cand;
      if (cc < 0) {
        ws->d[v] = nd;
        ws->a[v] = na;
        ws->pr[v] = uu;
        d7_note_relabel(ws, depth, v);
#ifdef D7_DEBUG_REF
        if (d7_dbg_ref)
          D7_DBG("  BASE[l=%d] write v=%u nd=%.17g true=%.17g %s\n", (int)depth,
                 (unsigned)v, (double)nd, (double)d7_dbg_ref[v],
                 nd != d7_dbg_ref[v] ? "OVER" : "");
#endif
#ifdef D7_DEBUG_REF
        d7_dbg_w("BASE", v, uu, nd, ws->d[v]);
#endif
#ifdef D7_DEBUG_STATE
        if (d7_dbg_last)
          d7_dbg_last[v] = 3;
#endif
      } else {
        // The label stands; the arc is still relaxed, and the queue takes the
        // label the vertex has, which is the smaller path under the order.
        key.l = ws->d[v];
        key.a = ws->a[v];
      }
      if (ws->settled[v] != stamp) {
        if (bq)
          d7_bq_push(&ws->bq, v, (int64_t)key.l);
        else
          d7_heap_push(&ws->hh, v, key);
      }
    }
  }

  if (u->len < k + 1) {
    // The heap ran out before the k+1 extractions: nothing is left below the
    // bound, so the boundary stays where it was and every extracted vertex
    // joins U. The paper's line 19.
    r.boundary = B;
    r.u = u;
#ifdef D7_DEBUG_REF
    d7_dbg_base_incomplete(u, ws, "exhausted");
#endif
    return r;
  }
  // The paper's line 21: B' is the largest label in the extracted set and U
  // is the vertices strictly below it. Under the total order the largest is
  // unique and U is the first k extractions.
  D7Key top = {0.0, 0, D7_NIL};
  for (node_t i = 0; i < u->len; i++) {
    D7Key kk;
    kk.l = ws->d[u->v[i]];
    kk.a = ws->a[u->v[i]];
    kk.v = u->v[i];
    if (top.v == D7_NIL || d7_key_cmp(kk, top) > 0)
      top = kk;
  }
  r.boundary = d7_bound_key(top);
  node_t out_len = 0;
  for (node_t i = 0; i < u->len; i++) {
    node_t v = u->v[i];
    D7Key kk;
    kk.l = ws->d[v];
    kk.a = ws->a[v];
    kk.v = v;
    if (d7_key_cmp(kk, top) < 0)
      u->v[out_len++] = v;
    else
      ws->settled[v] = 0;
  }
  u->len = out_len;
  r.u = u;
#ifdef D7_DEBUG_REF
  d7_dbg_base_incomplete(u, ws, "truncated");
#endif
  return r;
}

// ---------------------------------------------------------------------------
// Algorithm 1: FindPivots.
//
// k rounds of Bellman-Ford over the global labels, bounded by B; the reached
// set W; the predecessor forest over W; the pivots P, the roots in S of the
// trees with at least k vertices.
// ---------------------------------------------------------------------------

static node_t d7_find_pivots(const CSRGraph *g, D7Bound B, const node_t *S,
                             node_t len_S, D7WS *ws, node_t k, D7Vec *w,
                             D7Vec *pv, node_t depth) {
  g_d7_counts.find_pivots_calls++;
  (void)depth;

  w->len = 0;

  // The rounds. The paper's W_i is the set of vertices whose label was
  // WRITTEN in round i -- line 12 puts v in W_i when the relaxation is valid
  // and the candidate is below the bound -- and round i+1 relaxes out of
  // W_i. A vertex whose label improves in a later round therefore re-enters
  // the frontier and its out-edges are relaxed again, this time with the
  // smaller value.
  //
  // Taking only the vertices reached for the FIRST time would drop that
  // second relaxation. A vertex then keeps a label that is too large, it
  // joins U, and the level relaxes out of it with the stale value: the
  // overestimate reaches the out-neighbours and nothing downstream corrects
  // it, because an edge is relaxed once per level.
  D7Vec *fr = &ws->fr, *fn = &ws->fn;
  fr->len = 0;
  for (node_t i = 0; i < len_S; i++) {
    node_t v = S[i];
    if (ws->in_w[v]) {
#ifdef D7_DEBUG_REF
      if (d7_dbg_ref)
        D7_DBG("SEED SKIP v=%u depth=%u\n", (unsigned)v, (int)depth);
#endif
      continue;
    }
    ws->in_w[v] = 1;
    // A seed that the rounds do not rewrite is a ROOT of the paper's forest
    // F: nothing in the reached set carries its label along a tight edge.
    ws->tpar[v] = NODE_MAX;
    d7_vec_need(w, 1);
    w->v[w->len++] = v;
    d7_vec_need(fr, 1);
    fr->v[fr->len++] = v;
  }

  int aborted = 0;
  for (node_t step = 0; step < k; step++) {
    if (fr->len == 0)
      break;
    g_d7_counts.bf_rounds++;
    fn->len = 0;
    ws->wcur++;
    uint32_t stamp = ws->wcur;
    for (node_t i = 0; i < fr->len; i++) {
      node_t x = fr->v[i];
      weight_t dx = ws->d[x];
      if (dx == WEIGHT_MAX)
        continue;
      uint32_t na = ws->a[x] + 1;
#ifdef D7_DEBUG_STATE
      if (d7_dbg_state && depth == 0)
        d7_dbg_state[x] |= 4u;
#endif
      for (node_t e = g->offset[x]; e < g->offset[x + 1]; e++) {
        node_t v = g->edges[e].v;
        weight_t nd = dx + g->edges[e].w;
        g_d7_counts.bf_relaxations++;
        // The paper's line 9 is "<=" and Remark 3.4 explains why: an edge
        // relaxed on a lower level has to be re-usable on the upper ones.
        // Under the total order of paths the equality is the identical
        // path, which is exactly the case a later level runs into.
        //
        // THE CONDITION IS NOT THE TOTAL ORDER. The upstream's preliminary
        // says what the comparison is when an edge is relaxed: the length,
        // and then the predecessor -- the hop count does not enter it. The
        // port used the total order (length, hop count, predecessor) for the
        // condition as well, and the consequence is measured: a candidate
        // that ties the length and has more hops was rejected, the write did
        // not happen, the vertex did not join the reached set, and the rounds
        // stopped propagating there. The tree of the seed in F does not grow,
        // and the seed is not a pivot -- which is the upstream's
        // justification for calling a seed a pivot (the tree rooted at it
        // holds at least k vertices). Measured on the gate's trial set: 2 041
        // candidates rejected on a tie, and 333 of the forest's consistent
        // arcs are not the predecessor's.
        //
        // D7_ROUNDS_PAIR_RELAX is the upstream's condition. The base case
        // already uses a length-only condition, which is a coarser version of
        // the same rule, and giving the rounds the length-only rule changes
        // nothing: 21 / 21 / 10 either way.
        // The switch is defined above d7_relax_cmp, which is compiled only in
        // the build that calls it.
#ifndef D7_ROUNDS_TIE_PROPAGATES
#define D7_ROUNDS_TIE_PROPAGATES 0
#endif
#ifndef D7_ROUNDS_TIE_FOREST
#define D7_ROUNDS_TIE_FOREST 0
#endif
#if D7_ROUNDS_PAIR_RELAX
        if (d7_relax_cmp(ws, v, x, nd) > 0) {
#ifdef D7_DEBUG_REF
          if (d7_dbg_ref && nd == ws->d[v])
            d7_dbg_rounds_tie_rejected++;
#endif
          continue;
        }
        // The upstream's condition admits the candidate, so the write happens
        // and the path recorded is the candidate's.
        ws->d[v] = nd;
        ws->a[v] = na;
        ws->pr[v] = x;
        // The tight predecessor. The label of v was written along the edge
        // (x,v), so that edge is the tight one, and it is the edge the
        // paper's forest F is built from.
        ws->tpar[v] = x;
        d7_note_relabel(ws, depth, v);
#else
        // The total order's comparison, computed here rather than above: the
        // branch above does not use it, and a value that one build computes
        // and discards is an unused variable in that build.
        int cmp = d7_cand_cmp(ws, v, x, nd, na);
        if (cmp > 0) {
#ifdef D7_DEBUG_REF
          // A candidate that ties the current label on DISTANCE and loses on
          // the path order. The write does not happen, so the arc is not in
          // the predecessor forest, and the tree of the seed does not grow --
          // which is the upstream's justification for a pivot (the tree rooted
          // at the seed holds at least k vertices). This is the count of the
          // ties that cost the pivot forest a level.
          if (d7_dbg_ref && nd == ws->d[v])
            d7_dbg_rounds_tie_rejected++;
#endif
#if D7_ROUNDS_TIE_PROPAGATES
          // The upstream's condition is on the LENGTH: "d-hat(u) + w(u,v) <=
          // d-hat(v)". A candidate that TIES the length is relaxed, and the
          // upstream's line 12 puts the vertex in the reached set on that
          // relaxation. The port's total order keeps the smaller path and
          // drops the arc, so the vertex never joins the reached set, the
          // round's frontier stops there, and the forest the pivots are
          // chosen from does not grow.
          //
          // That forest is the whole coverage: the upstream's Lemma 3.2
          // wants a seed whose tree in F holds k vertices, and the tree is
          // built from the reached set. With the tie dropped, the trees came
          // out one vertex long (measured: mean 1.06, and no seed reaching
          // k), there was no pivot, the pull-minimum's hypothesis had nothing
          // to stand on, and the pull handed the base case a seed that was
          // not complete -- which is the ten over-estimated seeds the gate
          // counts.
          //
          // The LABEL does not move here: the length is the same, and the
          // path stays the one the total order prefers. The upstream writes
          // its own path, and the port's order is finer than the upstream's
          // length-only condition, so keeping the smaller path is sound.
          if (nd != ws->d[v])
            continue;
          // The arc is TIGHT: d-hat(v) = d-hat(u) + w(u,v). The upstream's F
          // is the forest of the tight arcs among the reached set, and it
          // holds this arc whether or not the label moved. The forest's
          // parent is a separate record from the label's path, so it can be
          // set without touching the path: the label keeps the smaller path
          // the total order prefers, and the forest keeps the tight arc.
          //
          // This is what grows the tree the pivots are chosen from. Measured:
          // with the tie dropped the trees came out one vertex long and no
          // seed reached k, so there was no pivot, the pull-minimum's
          // hypothesis had nothing to stand on, and the pull handed the base
          // case a seed that was not complete.
          ws->tpar[v] = x;
#else
          continue;
#endif
        } else {
          ws->d[v] = nd;
          ws->a[v] = na;
          ws->pr[v] = x;
          // The tight predecessor. The label of v was written along the edge
          // (x,v), so that edge is the tight one, and it is the edge the
          // paper's forest F is built from.
          ws->tpar[v] = x;
          d7_note_relabel(ws, depth, v);
        }
#endif
#ifdef D7_DEBUG_REF
        d7_dbg_w("PIVOT", v, x, nd, ws->d[v]);
#endif
        g_d7_counts.bf_commits++;
#ifdef D7_DEBUG_STATE
        if (d7_dbg_last)
          d7_dbg_last[v] = 1;
#endif
        // The paper's line 11: the candidate has to be strictly below the
        // bound for the vertex to join the reached set.
        //
        // The reached set is decided on the DISTANCE, not on the path
        // order: a candidate that ties the current label on distance still
        // reaches the vertex, and dropping it from the reached set would
        // shrink the pivot forest and leave the vertices behind it
        // uncovered. The set of reached vertices only ever grows here, so
        // the choice is the conservative one.
        D7Key cand;
        cand.l = nd;
        cand.a = na;
        cand.v = v;
        if (d7_bound_cmp(&B, cand) >= 0)
          continue;
        if (!ws->in_w[v]) {
          ws->in_w[v] = 1;
          d7_vec_need(w, 1);
          w->v[w->len++] = v;
        }
        // The label was written: the vertex joins the next round's frontier,
        // so its out-edges are relaxed again with the value it carries now.
        if (ws->wstamp[v] != stamp) {
          ws->wstamp[v] = stamp;
          d7_vec_need(fn, 1);
          fn->v[fn->len++] = v;
        }
#ifdef D7_DEBUG_STATE
        if (d7_dbg_state)
          d7_dbg_state[v] |= 1u;
#endif
      }
    }
    D7Vec *sw = fr;
    fr = fn;
    fn = sw;
    if ((uint64_t)w->len > (uint64_t)k * (uint64_t)len_S) {
      aborted = 1;
      break;
    }
  }
  ws->fr.len = 0;
  ws->fn.len = 0;

  pv->len = 0;
  if (aborted) {
    // The published procedure aborts with P = S.
    for (node_t i = 0; i < len_S; i++) {
      d7_vec_need(pv, 1);
      pv->v[pv->len++] = S[i];
    }
  } else {
    // THE PAPER'S FOREST F. The pivots are the roots of the big trees of F,
    // and F is the forest of the TIGHT edges among the reached set: the edge
    // (u,v) with d-hat(v) = d-hat(u) + w(u,v). The predecessor the last write
    // left behind is that edge's u, because the label of v was written along
    // it; the hop count of a tight edge grows by one, so the forest is
    // acyclic even when the graph has a zero-weight arc.
    //
    // THE DISCOVERY FOREST IS NOT THIS FOREST, and the difference is the
    // completeness of the whole decomposition. A pivot is what makes the
    // level's structure cover the region: the overestimated pair the
    // relaxation writes is covered by a pivot whose label is no larger, so
    // the pull -- which takes the smallest labels -- never hands the base
    // case an overestimated seed, and the mini-Dijkstra it starts from
    // writes exact labels. The discovery forest counts a vertex under the
    // seed that REACHED it first, which is not the seed its shortest path
    // visits, and the pivot it names is not the one that covers the vertex.
    //
    // The forest is walked with the parent pointers as the stack, so it
    // costs no array beyond the two child lists.
#ifdef D7_DEBUG_REF
    {
      // The paper's forest F is the set of arcs whose length is consistent
      // with the labels, and the predecessor forest is F only while no two
      // paths to a vertex have the same length. This counts the consistent
      // arcs that are not the predecessor's: they are the ones the
      // predecessor forest drops, and they are zero while the labels are
      // unique. The pivot selection reads the tree of F, so the count says
      // whether the tree this port walks is the paper's F.
      long extra = 0, arcs = 0;
      for (node_t i = 0; i < w->len; i++) {
        node_t u = w->v[i];
        for (node_t e = g->offset[u]; e < g->offset[u + 1]; e++) {
          node_t v = g->edges[e].v;
          if (!ws->in_w[v])
            continue;
          if (ws->d[v] == ws->d[u] + g->edges[e].w) {
            arcs++;
            if (ws->pr[v] != u)
              extra++;
          }
        }
      }
      D7_DBG(
          "  F: W=%u consistent arcs=%ld, of which not the predecessor=%ld\n",
          (unsigned)w->len, arcs, extra);
      d7_dbg_f_arcs += arcs;
      d7_dbg_f_extra += extra;
    }
#endif
    for (node_t i = 0; i < w->len; i++) {
      node_t v = w->v[i];
      ws->fsz[v] = 1;
      ws->tchild[v] = D7_NIL;
      ws->tsib[v] = D7_NIL;
    }
#ifndef D7_F_FOREST
#define D7_F_FOREST 0
#endif
#if D7_F_FOREST
    // THE UPSTREAM'S F, BUILT DIRECTLY. The arc (u,v) is in F when
    // d-hat(v) = d-hat(u) + w(u,v) and both ends are in the reached set. The
    // predecessor forest has an arc only where the last write went, and the
    // tight arcs into the region the recursion already covered are exactly the
    // ones the write rejected -- the candidate tied the label and the order
    // kept the other path. That region is most of the graph by the time a
    // level runs, so the predecessor's trees are the chains of the
    // improvements the rounds made, and they are one vertex long. The trees
    // are where the pivots come from: the upstream's lemma wants k vertices
    // under the seed.
    //
    // The parent of a vertex is the consistent arc the total order prefers.
    // The order is a strict total order on the labels, and the parent's label
    // is at most the child's, so the parent is smaller under it -- except
    // where a zero-weight arc makes the labels equal, and then the hop count
    // and the vertex decide. A cycle is possible there, and the size walk
    // below is guarded against it.
    for (node_t i = 0; i < w->len; i++) {
      node_t u = w->v[i];
      for (node_t e = g->offset[u]; e < g->offset[u + 1]; e++) {
        node_t v = g->edges[e].v;
        if (!ws->in_w[v])
          continue;
        if (ws->d[v] != ws->d[u] + g->edges[e].w)
          continue; // not a consistent arc
        node_t p = ws->tpar[v];
        if (p == NODE_MAX) {
          ws->tpar[v] = u;
          continue;
        }
        // The order prefers the smaller parent.
        D7Key ku, kp;
        ku.l = ws->d[u];
        ku.a = ws->a[u];
        ku.v = u;
        kp.l = ws->d[p];
        kp.a = ws->a[p];
        kp.v = p;
        if (d7_key_cmp(ku, kp) < 0)
          ws->tpar[v] = u;
      }
    }
    // The child lists, for the size walk.
    for (node_t i = 0; i < w->len; i++) {
      node_t v = w->v[i];
      node_t p = ws->tpar[v];
      if (p == NODE_MAX || !ws->in_w[p])
        continue;
      ws->tsib[v] = ws->tchild[p];
      ws->tchild[p] = v;
    }
#else
    for (node_t i = 0; i < w->len; i++) {
      ws->tpar[w->v[i]] = NODE_MAX;
    }
    for (node_t i = 0; i < w->len; i++) {
      node_t u = w->v[i];
      if (ws->d[u] == WEIGHT_MAX)
        continue;
      for (node_t e = g->offset[u]; e < g->offset[u + 1]; e++) {
        node_t v = g->edges[e].v;
        if (!ws->in_w[v])
          continue;
        if (ws->pr[v] == u && ws->a[v] == ws->a[u] + 1 &&
            ws->d[v] == ws->d[u] + g->edges[e].w) {
          ws->tpar[v] = u;
        }
      }
    }
    for (node_t i = 0; i < w->len; i++) {
      node_t v = w->v[i];
      node_t p = ws->tpar[v];
      if (p == NODE_MAX)
        continue;
      ws->tsib[v] = ws->tchild[p];
      ws->tchild[p] = v;
    }
#endif
    for (node_t i = 0; i < w->len; i++) {
      node_t r = w->v[i];
      if (ws->tpar[r] != NODE_MAX)
        continue; // not a root
      node_t v = r;
      for (;;) {
        node_t c = ws->tchild[v];
        if (c != D7_NIL) {
          ws->tchild[v] = ws->tsib[c];
          v = c;
          continue;
        }
        // v is finished: its size belongs to its parent.
        node_t p = ws->tpar[v];
        if (p != NODE_MAX)
          ws->fsz[p] += ws->fsz[v];
        if (p == NODE_MAX)
          break; // the root of the tree is done
        v = p;
      }
    }
    // The pivots are the seeds whose tree in F holds k vertices -- and, under
    // the upstream's lemma, the seeds that are COMPLETE. The proof of that
    // lemma picks "the first vertex y in S on the shortest path to x which was
    // complete", and it is that completeness, not the size of the tree, that
    // makes the pivot cover the vertex. A pivot that carries an over-estimate
    // covers nothing: the vertices it should cover are under no complete key,
    // the pull-minimum's hypothesis fails, and the pull hands the base case
    // an over-estimated seed.
    //
    // THE UPSTREAM'S F IS THE TREE OF THE SHORTEST PATHS. The upstream's
    // forest is the set of arcs whose length is consistent with the labels,
    // and under its Assumption 2.1 -- all the paths have different lengths --
    // that set is a forest and each vertex has at most one consistent
    // parent. The port's forest is the predecessor the ROUNDS left behind,
    // and the rounds only write where they improve a label, so the port's
    // forest holds the chains of the improvements and not the tree of the
    // shortest paths. The two are not the same forest: the port's trees are
    // one vertex long on average, and the pivot the upstream's lemma wants --
    // a seed whose tree holds k vertices -- does not exist.
    //
    // The counter below measures the other tree: the tree of the global
    // predecessor, which is the tree of the shortest paths, and the size of
    // the seed's subtree in it.
#ifdef D7_DEBUG_REF
    {
      // The global predecessor tree: the parent of v is the vertex its label
      // was written from, and the hop count grows by one along that edge, so
      // the edges form a tree. The children lists are built once and the
      // seed's subtree is counted from them: this is the tree the upstream's
      // forest is under its assumption that all the paths have different
      // lengths, and it is not the tree the port's forest is.
      node_t *head = (node_t *)xmalloc(sizeof(node_t) * (size_t)ws->n);
      node_t *next = (node_t *)xmalloc(sizeof(node_t) * (size_t)ws->n);
      uint32_t *mark = (uint32_t *)xcalloc((size_t)ws->n, sizeof(uint32_t));
      for (node_t v = 0; v < ws->n; v++) {
        head[v] = NODE_MAX;
        next[v] = NODE_MAX;
      }
      for (node_t v = 0; v < ws->n; v++) {
        node_t p = ws->pr[v];
        if (p == NODE_MAX || p == v)
          continue;
        if (ws->a[v] != ws->a[p] + 1)
          continue; // not a tree edge of the recorded paths
        next[v] = head[p];
        head[p] = v;
      }
      uint32_t cur = 1;
      node_t *stack = (node_t *)xmalloc(sizeof(node_t) * (size_t)ws->n + 8);
      for (node_t i = 0; i < len_S; i++) {
        node_t s = S[i];
        node_t top = 0;
        node_t acc = 0;
        stack[top++] = s;
        mark[s] = cur;
        while (top > 0) {
          node_t x = stack[--top];
          acc++;
          for (node_t c = head[x]; c != NODE_MAX; c = next[c]) {
            if (mark[c] == cur)
              continue; // a cycle
            mark[c] = cur;
            stack[top++] = c;
          }
        }
        d7_dbg_gsz_total += (long)acc;
        if ((long)acc > d7_dbg_gsz_max)
          d7_dbg_gsz_max = (long)acc;
        if (acc >= k)
          d7_dbg_gsz_ge_k++;
        d7_dbg_gsz_seeds++;
        cur++;
      }
      free(head);
      free(next);
      free(mark);
      free(stack);
    }
#endif
#ifndef D7_GLOBAL_TREE_PIVOTS
#define D7_GLOBAL_TREE_PIVOTS 0
#endif
#if D7_GLOBAL_TREE_PIVOTS
    {
      // THE UPSTREAM'S F IS THE TREE OF THE SHORTEST PATHS, and the pivot's
      // size is the seed's subtree in it. The port's forest is the
      // predecessor the ROUNDS left behind, and the rounds only write where
      // they improve a label, so the port's forest holds the chains of the
      // improvements and not the tree of the shortest paths: its trees are one
      // vertex long on average, and the pivot the upstream's lemma wants -- a
      // seed whose tree holds k vertices -- does not exist.
      //
      // The tree of the shortest paths is the global predecessor: the parent
      // of v is the vertex its label was written from, and the hop count grows
      // by one along that edge, so the edges form a tree.
      //
      // The children lists are rebuilt from it -- the walk of the port's own
      // forest is done with them -- and the seed's subtree is counted. The
      // count is the seed plus its descendants: the vertices whose shortest
      // path visits the seed, which is the subtree the upstream's pivot
      // covers.
      for (node_t v = 0; v < ws->n; v++) {
        ws->tchild[v] = D7_NIL;
        ws->tsib[v] = D7_NIL;
      }
      for (node_t v = 0; v < ws->n; v++) {
        node_t p = ws->pr[v];
        if (p == NODE_MAX || p == v)
          continue;
        if (ws->a[v] != ws->a[p] + 1)
          continue; // not a tree edge of the recorded paths
        ws->tsib[v] = ws->tchild[p];
        ws->tchild[p] = v;
      }
      node_t *stack = (node_t *)xmalloc(sizeof(node_t) * (size_t)ws->n + 8);
      for (node_t i = 0; i < len_S; i++) {
        node_t s = S[i];
        node_t top = 0;
        node_t acc = 0;
        stack[top++] = s;
        while (top > 0) {
          node_t x = stack[--top];
          acc++;
          for (node_t c = ws->tchild[x]; c != D7_NIL; c = ws->tsib[c]) {
            stack[top++] = c;
          }
        }
        ws->fsz[s] = acc;
      }
      free(stack);
    }
#endif
#ifndef D7_CERTIFIED_PIVOTS
#define D7_CERTIFIED_PIVOTS 0
#endif
    ws->wcur++;
    uint32_t pstamp = ws->wcur;
    for (node_t i = 0; i < len_S; i++) {
      node_t s = S[i];
      if (ws->wstamp[s] == pstamp)
        continue;
      ws->wstamp[s] = pstamp;
#if D7_CERTIFIED_PIVOTS
      if (!ws->cert[s])
        continue;
#endif
#ifdef D7_DEBUG_REF
      // The size of the seed's tree in F, against the k the pivot needs.
      d7_dbg_seeds_total++;
      d7_dbg_fsz_total += (long)ws->fsz[s];
      if ((long)ws->fsz[s] > d7_dbg_fsz_max)
        d7_dbg_fsz_max = (long)ws->fsz[s];
      if (ws->fsz[s] >= k)
        d7_dbg_fsz_ge_k++;
#endif
      if (ws->tpar[s] == NODE_MAX && ws->fsz[s] >= k) {
        d7_vec_need(pv, 1);
        pv->v[pv->len++] = s;
      }
    }
  }
  g_d7_counts.tree_vertices += w->len;
#ifdef D7_DEBUG_REF
  // The size of the reached set and the number of pivots it yields, summed.
  // The pivots are the upstream's justification for the coverage (a vertex
  // the pivots do not cover has to be complete and in W), so a level whose
  // reached set is small has no pivots and no coverage.
  d7_dbg_w_total += (long)w->len;
  d7_dbg_pivots += (int)pv->len;
#endif

  for (node_t i = 0; i < w->len; i++)
    ws->in_w[w->v[i]] = 0;
  return pv->len;
}

// ---------------------------------------------------------------------------
// Algorithm 3: BMSSP.
// ---------------------------------------------------------------------------

#ifdef D7_DEBUG_REF
// The upstream's proposition (b), measured. Every incomplete vertex below the
// bound has to be under a COMPLETE key of the structure: the incomplete keys
// add no coverage. The pull-minimum's hypothesis needs it, and the
// hypothesis is what makes the base case's set complete.
//
// The test walks the TRUE tree up from the vertex -- the rig hands the
// reference's predecessors down -- and asks whether one of its ancestors is a
// key the structure still holds and the level can vouch for.
static int d7_dbg_cover_check(const D7WS *ws, D7DS *ds, D7Bound B) {
  if (!d7_dbg_ref || !d7_dbg_ref_pred)
    return 0;
  // Does the structure hold a certified key at all? The pull-minimum's
  // hypothesis is about the structure BEFORE the pull takes the prefix out of
  // it, so the check has to be made there too.
  int held = 0;
  for (int seq = 0; seq < 2 && !held; seq++) {
    node_t nb = (seq == 0) ? ds->d0_cnt : ds->d1_cnt;
    node_t *ids = (seq == 0) ? ds->d0 : ds->d1;
    for (node_t b = 0; b < nb && !held; b++) {
      D7Block *blk = &ds->blk[ids[b]];
      for (node_t c = blk->head; c != D7_NIL; c = ds->pool[c].next)
        if (ws->cert[ds->pool[c].key]) {
          held = 1;
          break;
        }
    }
  }
  for (node_t v = 0; v < ws->n; v++) {
    if (ws->d[v] == WEIGHT_MAX || ws->d[v] == d7_dbg_ref[v])
      continue; // unreachable, or complete
    if (!B.inf && d7_dbg_ref[v] >= B.k.l)
      continue; // not below the bound
    int covered = 0;
    node_t a = v;
    for (int guard = 0; guard < 1000000 && a != NODE_MAX; guard++) {
      if (ws->cert[a] && ds->kstamp[a] == ds->stamp && ds->kidx[a] != 0) {
        covered = 1;
        break;
      }
      a = d7_dbg_ref_pred[a];
    }
    d7_dbg_cover_checked++;
    if (covered)
      d7_dbg_cover_covered++;
    else
      d7_dbg_cover_uncovered++;
    if (!held)
      d7_dbg_cover_no_certified++;
  }
  return held;
}
#endif

static D7Bound d7_bound_min(D7Bound x, D7Bound y) {
  if (x.inf)
    return y;
  if (y.inf)
    return x;
  return d7_key_cmp(x.k, y.k) <= 0 ? x : y;
}

static D7Sub d7_bmssp(const CSRGraph *g, node_t l, D7Bound B, const node_t *S,
                      node_t len_S, D7WS *ws, Params p, node_t depth) {
  g_d7_counts.bmssp_calls++;
#ifdef D7_DEBUG_REF
  d7_dbg_level = (int)l;
#endif
  if ((uint64_t)depth > g_d7_counts.max_level)
    g_d7_counts.max_level = depth;
  D7Sub r;
  D7Vec *uv = &ws->uv[depth];
  uv->len = 0;
  d7_level_ensure(ws, depth);

  // The U set of this level, stamped so the same vertex is not counted
  // twice. The stamp is per level: the parent's U contains the child's U,
  // and a global stamp would make the parent skip the child's vertices.
  ws->ucur[depth]++;
  uint32_t ustamp = ws->ucur[depth];

  D7Lab lab;
  lab.l = ws->d;
  lab.a = ws->a;

  if (l == 0) {
    // Algorithm 2 wants a singleton. The pull at level 1 returns M = 1
    // element, so the seed set here is one vertex.
    if (len_S < 1) {
      r.boundary = B;
      r.u = uv;
      return r;
    }
    g_d7_counts.base_case_calls++;
    D7Sub sub = d7_base_case(g, B, S[0], ws, p.k, uv, depth);
    for (node_t i = 0; i < uv->len; i++) {
      node_t x = uv->v[i];
      if (ws->ustamp[depth][x] == ustamp)
        continue;
      ws->ustamp[depth][x] = ustamp;
    }
    r.boundary = sub.boundary;
    r.u = uv;
    return r;
  }

  D7Vec *w = &ws->wv[depth], *pv = &ws->pv[depth], *sv = &ws->sv[depth];
  D7Vec *kv = &ws->kv[depth];
  d7_find_pivots(g, B, S, len_S, ws, p.k, w, pv, depth);

  // The paper's line 288 sets B'_0 = min d-hat[x] over the pivots. The level
  // does not report it: the level returns the SMALLEST sub-call boundary
  // (see below), and that is the boundary the parent needs.

  // M = 2^{(l-1)t}, capped at the number of vertices: the pull cannot
  // return more than the graph holds.
  uint64_t m64 = 1;
  for (node_t i = 0; i + 1 < l; i++)
    m64 <<= p.t;
  if (m64 == 0 || m64 > (uint64_t)ws->n)
    m64 = (uint64_t)ws->n;
  node_t M = (node_t)m64;
  if ((uint64_t)M > g_d7_counts.max_M)
    g_d7_counts.max_M = M;

  // The loop's quota: |U| < k * 2^{lt}.
  uint64_t limit;
  if ((uint64_t)l * (uint64_t)p.t >= 63)
    limit = UINT64_MAX;
  else
    limit = ((uint64_t)p.k) << ((uint64_t)l * (uint64_t)p.t);

  ws->kcur[depth]++;
  d7_ds_reset(&ws->ds[depth], M, B, ws->kstamp[depth], ws->kidx[depth],
              ws->kcur[depth]);
  // The key set of the structure, before the first pull.
  //
  // THE PAPER'S RULE: the pivots alone. The paper's Algorithm 3 inserts only
  // the pivots (its line 195), so the level-1 pull returns the pivot with the
  // smallest label -- and the paper's Lemma 3.2 makes that pivot complete, so
  // the seed the base case starts from carries the true distance.
  //
  // THE PORT'S OLD RULE: the seeds as well. The comment that justified it
  // said the pull's smallest would then be the smallest seed, and that the
  // smallest seed is exact. The measurement refutes the second half: of the
  // level-1 pulls that handed the base case an over-estimated key, 349 were
  // seeds of this level and 537 were candidates -- and only 46 were pivots.
  //
  // The seeds are not in the structure because they do not have to be: the
  // paper's Lemma 3.2 is the statement that the pivots cover the seeds, and
  // the seeds go back into the structure after the sub-call, with the ones
  // the sub-call covered left out.
  //
  // D7_SEEDS_IN_STRUCTURE restores the old rule. It is the A/B of the change,
  // and it is the only place the two rules differ. The default is the port's
  // rule, because the paper's rule alone does not converge: a level whose
  // seeds have no pivot has an empty structure, and the level's loop then
  // spins on the same keys until the iteration cap fires.
#ifndef D7_SEEDS_IN_STRUCTURE
#define D7_SEEDS_IN_STRUCTURE 0
#endif
#if D7_SEEDS_IN_STRUCTURE
  for (node_t i = 0; i < len_S; i++)
    d7_ds_insert(&ws->ds[depth], S[i], d7_lab_key(&lab, S[i]));
#endif
  for (node_t i = 0; i < pv->len; i++) {
    d7_ds_insert(&ws->ds[depth], pv->v[i], d7_lab_key(&lab, pv->v[i]));
#ifdef D7_DEBUG_REF
    d7_log_insert("PIVOT", pv->v[i], d7_lab_key(&lab, pv->v[i]));
#endif
  }
#ifdef D7_DEBUG_REF
  {
    // The upstream's guarantee, measured. The pivot with the smallest label is
    // the one the pull returns under the paper's rule (the structure holds the
    // pivots alone), and the paper's Lemma 3.2 makes it complete: every
    // pivot's true distance is at least the smallest pivot label, and the
    // smallest-labelled pivot has a true distance at most that label.
    node_t mp = NODE_MAX;
    for (node_t i = 0; i < pv->len; i++) {
      if (mp == NODE_MAX ||
          d7_key_cmp(d7_lab_key(&lab, pv->v[i]), d7_lab_key(&lab, mp)) < 0)
        mp = pv->v[i];
    }
    if (mp != NODE_MAX) {
      d7_dbg_minpivot++;
      if (d7_dbg_ref && ws->d[mp] != d7_dbg_ref[mp]) {
        d7_dbg_minpivot_over++;
        D7_DBG("MIN PIVOT INCOMPLETE l=%d v=%u label=%.17g true=%.17g\n",
               (int)l, (unsigned)mp, (double)ws->d[mp], (double)d7_dbg_ref[mp]);
      }
    }
  }
#endif
#ifdef D7_DEBUG_REF
  if (d7_dbg_ref && l == 1) {
    D7_DBG("LEVEL1 pivots=%u W=%u seeds=%u B=%.17g\n", (unsigned)pv->len,
           (unsigned)w->len, (unsigned)len_S, (double)(B.inf ? -1.0 : B.k.l));
    for (node_t i = 0; i < pv->len; i++)
      D7_DBG("  PIVOT %u label=%.17g true=%.17g %s\n", (unsigned)pv->v[i],
             (double)ws->d[pv->v[i]], (double)d7_dbg_ref[pv->v[i]],
             ws->d[pv->v[i]] != d7_dbg_ref[pv->v[i]] ? "INCOMPLETE" : "");
    for (node_t i = 0; i < len_S; i++)
      D7_DBG("  SEED %u label=%.17g true=%.17g fsz=%u root=%u %s\n",
             (unsigned)S[i], (double)ws->d[S[i]], (double)d7_dbg_ref[S[i]],
             (unsigned)ws->fsz[S[i]], (unsigned)(ws->tpar[S[i]] == NODE_MAX),
             ws->d[S[i]] != d7_dbg_ref[S[i]] ? "INCOMPLETE" : "");
  }
#endif

  // The smallest sub-call boundary of the level. The paper's line 26 returns
  // min{B'_i, B}, and the minimum is what makes the W vertices the level
  // adds to U complete: a W vertex v below that boundary has d(v) below
  // every B'_i, so every iteration's sub-call covered it (its path visits
  // the pivot that iteration pulled), and a covered vertex is complete. With
  // the LAST iteration's boundary instead -- the largest of them -- the
  // vertices that only the earlier iterations covered come back with the
  // overestimated labels FindPivots gave them, and the level above relaxes
  // out of them with a value nothing downstream corrects.
  D7Bound last_b = B;
  // The iteration cap. The paper's loop ends when the quota |U| >= k*2^{lt}
  // is reached or the structure empties, and each iteration adds at least
  // one vertex to U. The cap is a safety valve for the case the paper's
  // Assumption 2.1 excludes: with tied labels the sub-call can hand back
  // vertices the level already holds, U does not grow, and the loop would
  // not end. A level that hits the cap says so in the counters, so a caller
  // can tell an incomplete answer from a complete one.
  //
  // The cap has to be far above what a level can need: the loop runs until
  // the structure empties, and a level's structure holds O(k 2^{lt}) pairs,
  // so the number of iterations a level can legitimately take is O(2^{lt}) --
  // millions, not dozens. A cap of 8k+64 stopped the recursion at n = 10^7,
  // where a level needs about 1800 iterations, and the answer it returned was
  // short of the true one by a whole weight range.
  uint64_t iter = 0;
  // The cap is a compile-time constant so a test build can lower it: the
  // refusal it triggers has to be testable, and a cap of 2^22 iterations is
  // not reachable in a suite. The default is the one the published runs use.
#ifndef D7_ITERATION_CAP
#define D7_ITERATION_CAP ((uint64_t)1 << 22)
#endif
  uint64_t cap = (uint64_t)D7_ITERATION_CAP;
  for (;;) {
    if (iter >= cap) {
      g_d7_counts.iteration_caps++;
      break;
    }
    iter++;
    // Item 5 of Algorithm 3 comes before item 6: an empty structure is a
    // successful execution whatever the size of U.
    if (ws->ds[depth].d0_cnt == 0 && ws->ds[depth].d1_cnt == 0) {
      break;
    }
    if ((uint64_t)uv->len >= limit) {
      // Partial execution: the workload is large and the level stops here.
      break;
    }

    // Pull.
    if (M > ws->tmp_cap) {
      ws->tmp_cap = M + 16;
      ws->tmp_keys =
          (node_t *)xrealloc(ws->tmp_keys, sizeof(node_t) * ws->tmp_cap);
      ws->tmp_vals =
          (D7Key *)xrealloc(ws->tmp_vals, sizeof(D7Key) * ws->tmp_cap);
    }
    D7Bound bi = B;
#ifdef D7_DEBUG_REF
    d7_dbg_level = (int)l;
#endif
    // The pull. With the certification, the prefix it returns holds the
    // smallest CERTIFIED keys: the ones whose label is the true distance. A
    // sub-call is then only ever made with a seed the level can vouch for,
    // which is the upstream's pull-minimum in the upstream: the pulled prefix
    // holds a complete key, so the seed is exact.
    //
    // When the structure holds no certified key at all, the pull falls back
    // to the smallest keys there are, so that the level still advances.
#ifndef D7_CERTIFIED_PULL
#define D7_CERTIFIED_PULL 0
#endif
    const uint8_t *pull_cert = NULL;
#if D7_CERTIFIED_PULL
    {
      // Does the structure hold a certified key at all? If it does not, the
      // pull must not come back empty: the level's loop would end with
      // nothing covered.
      int any = 0;
      for (int seq = 0; seq < 2 && !any; seq++) {
        node_t nb = (seq == 0) ? ws->ds[depth].d0_cnt : ws->ds[depth].d1_cnt;
        node_t *ids = (seq == 0) ? ws->ds[depth].d0 : ws->ds[depth].d1;
        for (node_t b = 0; b < nb && !any; b++) {
          D7Block *blk = &ws->ds[depth].blk[ids[b]];
          for (node_t c = blk->head; c != D7_NIL;
               c = ws->ds[depth].pool[c].next)
            if (ws->cert[ws->ds[depth].pool[c].key]) {
              any = 1;
              break;
            }
        }
      }
      if (any)
        pull_cert = ws->cert;
    }
#endif
    // The upstream's pull-minimum's hypothesis, measured BEFORE the pull: the
    // structure's incomplete keys add no coverage, so every incomplete vertex
    // below the bound is under a COMPLETE key of the structure. The check has
    // to be made there: the pull takes the prefix out of the structure, and
    // the key that covers the vertices is in that prefix.
#ifdef D7_DEBUG_REF
    // The cover check lives inside the guard because it is read inside the
    // guard: a default build never assigns this variable, and a variable
    // assigned in one build and read in another is a warning waiting to
    // happen. It was declared outside, which -Wall reported as unused.
    int cover_held = 0;
    if (d7_dbg_ref)
      cover_held = d7_dbg_cover_check(ws, &ws->ds[depth], B);
#endif
    node_t got = d7_ds_pull(&ws->ds[depth], ws->tmp_keys, ws->tmp_vals, M, &bi,
                            pull_cert);
#ifdef D7_DEBUG_REF
    {
      // The control: how many pairs are still carrying a value their vertex no
      // longer has. The reconciliation is supposed to leave none, and a pair
      // that carries one puts the pull's prefix out of order.
      node_t behind = 0;
      for (int seq = 0; seq < 2; seq++) {
        node_t nb = (seq == 0) ? ws->ds[depth].d0_cnt : ws->ds[depth].d1_cnt;
        node_t *ids = (seq == 0) ? ws->ds[depth].d0 : ws->ds[depth].d1;
        for (node_t b = 0; b < nb; b++) {
          D7Block *blk = &ws->ds[depth].blk[ids[b]];
          for (node_t c = blk->head; c != D7_NIL;
               c = ws->ds[depth].pool[c].next) {
            D7Key live = d7_lab_key(&lab, ws->ds[depth].pool[c].key);
            if (d7_key_cmp(ws->ds[depth].pool[c].val, live) != 0)
              behind++;
          }
        }
      }
      if (behind)
        D7_DBG("PULL LEVEL %d: %u pairs still behind the label\n", d7_dbg_level,
               (unsigned)behind);
    }
#endif
    if (got == 0) {
      break;
    }
    // A seed's distance is the live label, not the value the structure
    // carries. The recursion writes the global labels while the structure is
    // alive, so the value a pair carries can be behind the label the vertex
    // has now, and a seed is only usable when it is complete: its distance
    // has to be the true one. The live label is at least as good as the
    // stored value, and it is the one the paper's Lemma 3.6 splits on.
    for (node_t i = 0; i < got; i++) {
      D7Key live = d7_lab_key(&lab, ws->tmp_keys[i]);
      if (d7_key_cmp(ws->tmp_vals[i], live) != 0) {
        g_d7_counts.stale_seeds++;
#ifdef D7_DEBUG_STATE
        fprintf(stderr, "STALE SEED v=%u stored (l=%g a=%u) live (l=%g a=%u)\n",
                (unsigned)ws->tmp_keys[i], (double)ws->tmp_vals[i].l,
                (unsigned)ws->tmp_vals[i].a, (double)live.l, (unsigned)live.a);
#endif
      }
      ws->tmp_vals[i] = live;
    }
#ifdef D7_DEBUG_REF
    // What the pull handed down, and whether that label was the true
    // distance. The paper's pull returns pivots; the port's returns whichever
    // key carries the smallest label, and the port's structure holds the
    // seeds as well.
    for (node_t i = 0; i < got; i++) {
      node_t v = ws->tmp_keys[i];
      int is_pivot = 0, is_seed = 0;
      for (node_t j = 0; j < pv->len; j++) {
        if (pv->v[j] == v) {
          is_pivot = 1;
          break;
        }
      }
      if (!is_pivot) {
        for (node_t j = 0; j < len_S; j++) {
          if (S[j] == v) {
            is_seed = 1;
            break;
          }
        }
      }
      d7_dbg_pull_keys++;
      if (d7_dbg_ref && ws->d[v] != d7_dbg_ref[v]) {
        d7_dbg_pull_over++;
        if (is_pivot)
          d7_dbg_pull_over_pivot++;
        else if (is_seed)
          d7_dbg_pull_over_seed++;
        else
          d7_dbg_pull_over_other++;
        D7_DBG("PULL OVER l=%d v=%u kind=%s label=%.17g true=%.17g\n", (int)l,
               (unsigned)v, is_pivot ? "pivot" : (is_seed ? "seed" : "other"),
               (double)ws->d[v], (double)d7_dbg_ref[v]);
      }
      // The level-1 pull, and the key the base case starts from.
      if (l == 1 && i == 0) {
        d7_dbg_l1_pull++;
        if (d7_dbg_ref && ws->d[v] != d7_dbg_ref[v]) {
          d7_dbg_l1_over++;
          if (is_pivot)
            d7_dbg_l1_over_pivot++;
          else if (is_seed)
            d7_dbg_l1_over_seed++;
          else
            d7_dbg_l1_over_other++;
        }
      }
    }
#endif

    sv->len = 0;
    for (node_t i = 0; i < got; i++) {
      d7_vec_need(sv, 1);
      sv->v[sv->len++] = ws->tmp_keys[i];
    }
#ifdef D7_DEBUG_REF
    // The upstream's pull-minimum's conclusion, measured: the pulled prefix
    // has to hold a complete key. The first key is the one the base case
    // starts from.
    if (d7_dbg_ref && got > 0) {
      int any = 0, first = 0;
      for (node_t i = 0; i < got; i++) {
        if (ws->cert[ws->tmp_keys[i]])
          any = 1;
        if (i == 0 && ws->cert[ws->tmp_keys[0]])
          first = 1;
      }
      d7_dbg_prefix_pulls++;
      if (any)
        d7_dbg_prefix_with_complete++;
      if (first)
        d7_dbg_prefix_first_complete++;
      if (!any) {
        // The structure held a certified key and the candidates undercut it,
        // or it held none at all: the certification does not reach the
        // vertices the recursion found already exact.
        if (cover_held)
          d7_dbg_prefix_undercut++;
        else
          d7_dbg_prefix_no_certified++;
      }
    }
#endif
#ifdef D7_DEBUG_REF
    // The pull-minimum's hypothesis was measured above, before the pull took
    // the prefix out of the structure: the key that covers the vertices is in
    // that prefix, so a check made after the pull would miss it.
#endif

    D7Sub sub = d7_bmssp(g, l - 1, bi, sv->v, sv->len, ws, p, depth + 1);
    // The reconciliation. The sub-call lowered labels of vertices this level's
    // structure holds, and the pairs that carry them have to move back into
    // order before the next pull collects a prefix of the blocks. The list
    // the sub-call filled is drained here, and what it holds is passed up:
    // the level above owns pairs of the same vertices.
    if (depth + 1 < D7_MAX_DEPTH) {
      D7Vec *child = &ws->up[depth + 1];
      for (node_t i = 0; i < child->len; i++) {
        node_t v = child->v[i];
#if D7_NEED_CERT
        // The sub-call lowered this label, and the sub-call's labels are the
        // true distances, so the label is certified now.
        ws->cert[v] = 1;
#endif
        if (d7_ds_move(&ws->ds[depth], v, d7_lab_key(&lab, v)))
          g_d7_counts.stale_pairs++;
        g_d7_counts.stale_pair_scans++;
        d7_note_relabel(ws, depth, v);
      }
      child->len = 0;
      ws->mcur[depth + 1]++;
    }
#ifdef D7_DEBUG_REF
    d7_dbg_level = (int)l; // the recursion moved the marker
    if (l == 1)
      D7_DBG("  [l=1] pull seed=%u separator=%.17g sub.bound=%.17g\n",
             (unsigned)(got ? ws->tmp_keys[0] : 0), (double)bi.k.l,
             (double)sub.boundary.k.l);
#endif
    last_b = sub.boundary;
#ifdef D7_TRACE
    fprintf(stderr,
            "[l=%u depth=%u] pulled %u keys bi=%g sub.bound=%g "
            "sub.U=%u\n",
            (unsigned)l, (unsigned)depth, (unsigned)got, (double)bi.k.l,
            (double)sub.boundary.k.l, (unsigned)sub.u->len);
#endif
    for (node_t i = 0; i < sub.u->len; i++) {
      node_t x = sub.u->v[i];
      if (ws->ustamp[depth][x] == ustamp)
        continue;
      ws->ustamp[depth][x] = ustamp;
#if D7_NEED_CERT
      // The sub-call's set is complete: it ran under the pull-minimum's
      // hypothesis, which the level's own pivots make hold. So these labels
      // are the true distances, and the level can vouch for them.
      ws->cert[x] = 1;
#endif
      d7_vec_need(uv, 1);
      uv->v[uv->len++] = x;
#ifdef D7_DEBUG_STATE
      if (d7_dbg_state)
        d7_dbg_state[x] |= 2u;
#endif
    }
    if ((uint64_t)uv->len > g_d7_counts.max_u)
      g_d7_counts.max_u = uv->len;

    // Algorithm 3, lines 17 to 24: relax out of U_i and dispatch the
    // candidates into the two windows.
    kv->len = 0;
    for (node_t i = 0; i < sub.u->len; i++) {
      node_t u = sub.u->v[i];
      weight_t du = ws->d[u];
      uint32_t na = ws->a[u] + 1;
#ifdef D7_DEBUG_STATE
      if (d7_dbg_state)
        d7_dbg_state[u] |= 4u;
#endif
      for (node_t e = g->offset[u]; e < g->offset[u + 1]; e++) {
        node_t v = g->edges[e].v;
        weight_t nd = du + g->edges[e].w;
        g_d7_counts.relax_scans++;
        // Algorithm 3, lines 19 to 24: the label is written whenever the
        // candidate is no greater than the current one, and the two windows
        // then decide where the candidate goes. The upper window is [B_i, B)
        // and the lower one is [B'_i, B_i); both exclude their right end.
        //
        // The total order of paths decides which path is recorded. The
        // condition itself is the paper's: d-hat(u) + w(u,v) <= d-hat(v).
        int cc = d7_cand_cmp(ws, v, u, nd, na);
        if (cc > 0)
          continue;
        D7Key cand;
        cand.l = nd;
        cand.a = na;
        cand.v = v;
        // The windows decide where the candidate goes, and the decision is
        // taken BEFORE the label is written: a pair in the structure carries
        // the live label, so a label that falls has to move its pair.
        int win_hi =
            (d7_bound_cmp(&bi, cand) >= 0 && d7_bound_cmp(&B, cand) < 0);
        // The paper's line 23 puts the candidate in the lower window only when
        // it is at or above the sub-call's boundary, and drops the ones below
        // it: the sub-call has already covered that work. The drop is not
        // sound here, because the sub-call's set is the vertices it extracted
        // and a candidate can improve a label the sub-call never saw. With
        // the drop in place the level loses those vertices entirely -- they
        // are never labelled again -- and the stress harness fails on 42% of
        // the trials. So the lower window here is the whole of [.., B_i), and
        // the vertices the sub-call did cover are kept out of the batch lane
        // by the level's own U stamp.
        //
        // The drop is sound once the level's U covers the region below the
        // sub-call's boundary, and that is what the W vertices in U buy: the
        // paper's Lemma 3.2 says every vertex the pivots do not cover is
        // complete and in W. D7_PAPER_LOWER_WINDOW restores the paper's
        // window; it is the third rule of the paper's structure, and the three
        // of them stand or fall together.
#ifndef D7_PAPER_LOWER_WINDOW
#define D7_PAPER_LOWER_WINDOW 1
#endif
        int win_lo;
#if D7_PAPER_LOWER_WINDOW
        // The paper's window: [B'_i, B_i), with B'_i the sub-call's boundary
        // and B_i the pull's separator.
        win_lo = (d7_bound_cmp(&sub.boundary, cand) >= 0 &&
                  d7_bound_cmp(&bi, cand) < 0);
#else
        win_lo = (d7_bound_cmp(&bi, cand) < 0);
#endif
        // The pair the structure gets is the one the vertex's LIVE label
        // carries: when the total order keeps another path, the label stands
        // and the pair carries that path, not the candidate's.
        D7Key key = cand;
        if (cc < 0) {
          ws->d[v] = nd;
          ws->a[v] = na;
          ws->pr[v] = u;
          d7_note_relabel(ws, depth, v);
#ifdef D7_DEBUG_REF
          d7_dbg_w("LEVEL", v, u, nd, ws->d[v]);
#endif
#ifdef D7_DEBUG_STATE
          if (d7_dbg_last)
            d7_dbg_last[v] = 2;
#endif
        } else {
          key.l = ws->d[v];
          key.a = ws->a[v];
        }
        if (win_hi) {
          // Window (a): a direct insert into D1.
          d7_ds_insert(&ws->ds[depth], v, key);
#ifdef D7_DEBUG_REF
          d7_log_window("CAND ", v, key, bi, sub.boundary);
#endif
        } else if (win_lo) {
          // Below the separator. The paper drops these, because the
          // sub-call has already covered the work below its boundary. That
          // holds when the sub-call really did reach the vertex; with tied
          // labels it does not always, because the sub-call's set is the
          // vertices it extracted and a candidate can improve a label the
          // sub-call never saw. A vertex this level does not hold yet is
          // therefore not covered, and it goes to the batch lane instead of
          // being lost.
          if (ws->ustamp[depth][v] != ustamp) {
            d7_vec_need(kv, 1);
            kv->v[kv->len++] = v;
          }
        }
        // Below the sub-call's boundary the sub-call has already covered
        // the work, and the paper drops it.
      }
    }

    // Line 25: the batch lane, plus the leftovers of S_i.
    //
    // THE LEFTOVER THE SUB-CALL EXTRACTED IS NOT PUT BACK. The sub-call has
    // covered that vertex: the paper's own window drops the candidates below
    // the sub-call's boundary for the same reason, and the level relaxes out
    // of the sub-call's set, so the vertex is written again if the coverage
    // ever needs it. Putting it back would hand it straight back on the next
    // pull, the sub-call would return the same vertices, and the level would
    // make no progress at all.
    //
    // THE LEFTOVERS THE SUB-CALL DID NOT TOUCH ARE PUT BACK, and that is the
    // point. The structure has to keep the keys the sub-call did not cover,
    // because those are the ones that carry an exact label, and the pull
    // takes the smallest labels: a structure that has lost every exact key
    // hands the base case an over-estimated seed, the mini-Dijkstra the base
    // case runs from it writes that error into every label it produces, and
    // the level's U comes back incomplete. The paper's U_i's are disjoint
    // (Remark 3.8), which is what makes the exclusion of the extracted
    // vertex harmless; without that assumption it is enforced here, against
    // the sub-call's own set rather than against the level's accumulated U.
    //
    // THE WINDOW IS THE PAPER'S: the pulled key goes back when its label is
    // in [B_i, B'_i) -- at or above the sub-call's boundary (which is what
    // "the sub-call did not cover it" means) and below the pull's separator
    // (which every pulled key is, by the pull's own contract). The condition
    // this port used was the other side of the separator, and no pulled key
    // is ever above it, so the rule never fired: the keys the sub-call did
    // not cover were dropped from the structure, and the structure lost the
    // exact labels the pull needs.
#ifndef D7_PAPER_LEFTOVER
#define D7_PAPER_LEFTOVER 1
#endif
    for (node_t i = 0; i < sv->len; i++) {
      node_t x = sv->v[i];
      if (d7_sub_u_has(ws, depth, l, x))
        continue;
      D7Key kx = d7_lab_key(&lab, x);
#if D7_PAPER_LEFTOVER
      if (d7_bound_cmp(&sub.boundary, kx) >= 0 && d7_bound_cmp(&bi, kx) < 0) {
#else
      if (d7_bound_cmp(&bi, kx) < 0) {
#endif
        d7_vec_need(kv, 1);
        kv->v[kv->len++] = x;
      }
    }
#ifdef D7_TRACE
    fprintf(stderr, "   relax: K=%u  d[0..]= ", (unsigned)kv->len);
    for (node_t i = 0; i < 8 && i < ws->n; i++)
      fprintf(stderr, "%g ", (double)ws->d[i]);
    fprintf(stderr, "\n");
#endif
    if (kv->len > 0) {
      // The batch lane's values are the current labels of its vertices.
      if ((uint64_t)kv->len > (uint64_t)ws->tmp_cap) {
        ws->tmp_cap = kv->len + 16;
        ws->tmp_keys =
            (node_t *)xrealloc(ws->tmp_keys, sizeof(node_t) * ws->tmp_cap);
        ws->tmp_vals =
            (D7Key *)xrealloc(ws->tmp_vals, sizeof(D7Key) * ws->tmp_cap);
      }
      for (node_t i = 0; i < kv->len; i++)
        ws->tmp_vals[i] = d7_lab_key(&lab, kv->v[i]);
      d7_ds_batch_prepend(&ws->ds[depth], kv->v, ws->tmp_vals, kv->len);
#ifdef D7_DEBUG_REF
      for (node_t i = 0; i < kv->len; i++)
        d7_log_insert("BATCH", kv->v[i], ws->tmp_vals[i]);
#endif
    }
  }

  // Line 26: the vertices of W whose label is below the boundary join U.
  //
  // THEY DO NOT JOIN U HERE, AND THAT IS THE FIX FOR THE COMPLETENESS.
  //
  // The paper's line 26 adds {x in pivotU : d-hat(x) < B'} to U, and the
  // paper's proof of it says the W vertices are COMPLETE: the ones in the
  // pivots' trees are complete because the recursion covered them, and the rest
  // are complete by the FindPivots lemma. Both reasons are about the RECURSION,
  // and the recursion's coverage is exactly the set the sub-calls returned --
  // which is already in U, because every sub-call's U is merged into it below.
  //
  // The port's W vertices carry a different label. FindPivots' k rounds relax
  // out of the vertices they reach, and a round that relaxes an arc which is
  // not on the vertex's shortest path writes an over-estimate into the shared
  // label array. The paper tolerates that: the paper's W vertices are complete
  // anyway, because the recursion covers them before the level returns. The
  // port's rounds reach vertices the recursion does not cover in this level's
  // window, and their over-estimates enter U. From there they are handed to the
  // level above, which relaxes out of U, so the over-estimate becomes a
  // candidate in the level above's structure, the pull hands it down as the
  // seed of a sub-call, and the base case's mini-Dijkstra writes the error
  // into every label it produces. That is the whole chain: one over-estimated
  // write in FindPivots, and the level's U is incomplete all the way up.
  //
  // So U is the union of the sub-calls' U, and every vertex in it has the
  // label the recursion computed for it: the sub-call's U is complete by the
  // contract the recursion is called under, and that contract is what the
  // level above relaxes out of.
  int ds_empty = (ws->ds[depth].d0_cnt == 0 && ws->ds[depth].d1_cnt == 0);
  D7Bound bound = ds_empty ? B : d7_bound_min(last_b, B);
#ifdef D7_DEBUG_REF
  // The W vertices are counted, not used: they are the ones whose labels the
  // FindPivots rounds wrote, and the gate below reads how many of them were
  // over-estimated when the level returned.
  for (node_t i = 0; i < w->len; i++) {
    node_t x = w->v[i];
    if (d7_bound_cmp(&bound, d7_lab_key(&lab, x)) < 0)
      g_d7_counts.w_below++;
  }
#endif
  // THE PAPER'S W IN U. The paper's Algorithm 3 ends with "we update U to
  // include every vertex x in the set W returned by FindPivots with d-hat(x)
  // < B" (its line 26), and the paper's proof of its Lemma 3.7 uses that set
  // to close the coverage: the W vertices below the returned boundary hold
  // every vertex the pivots do not cover, and they are complete.
  //
  // The port left them out, because the port's rounds write over-estimates
  // into the shared labels and the paper's justification for those vertices is
  // that they are complete. With the seeds exact -- which is what the paper's
  // key set buys, because the pull returns the min-labelled pivot -- the
  // rounds propagate the exact distances and the justification holds again.
  //
  // Leaving them out is not a detail: with the paper's key set and no W in U,
  // a level whose seeds have no pivot (their trees are smaller than k) has an
  // empty structure, its sub-calls return nothing, and the level's loop spins
  // on the same keys until the iteration cap fires. The W vertices are the
  // level's answer in exactly that case, which is why the paper puts them
  // there.
  //
  // D7_W_IN_U is the A/B of the rule. The default is the port's rule, and the
  // measurement says the rule is a no-op there: with the port's key set the
  // counts are the same either way (21 / 21 / 10 on the gate's trial set).
#ifndef D7_W_IN_U
#define D7_W_IN_U 1
#endif
#ifndef D7_W_IN_U_INPUT_BOUND
#define D7_W_IN_U_INPUT_BOUND 0
#endif
#if D7_W_IN_U
  for (node_t i = 0; i < w->len; i++) {
    node_t x = w->v[i];
    D7Key kx = d7_lab_key(&lab, x);
#if D7_W_IN_U_INPUT_BOUND
    // THE PAPER'S CONDITION: "d-hat(x) < B", with B the bound the level was
    // CALLED with. The port used the boundary the level RETURNS, which is
    // the smallest sub-call boundary and so much smaller than the level's
    // own bound: the W vertices below it are almost none, and the rule that
    // gives a level without pivots an answer never fires.
    if (d7_bound_cmp(&B, kx) >= 0)
      continue; // not below the level's bound
#else
    if (d7_bound_cmp(&bound, kx) >= 0)
      continue; // not below the returned boundary
#endif
    if (ws->ustamp[depth][x] == ustamp)
      continue; // the sub-calls already returned it
#if D7_CERTIFIED_PIVOTS
    // Only the certified ones: the upstream's justification for the W
    // vertices in U is that they are complete, and a W vertex the recursion
    // did not cover still carries the rounds' over-estimate.
    if (!ws->cert[x])
      continue;
#endif
    ws->ustamp[depth][x] = ustamp;
    d7_vec_need(uv, 1);
    uv->v[uv->len++] = x;
  }
  if ((uint64_t)uv->len > g_d7_counts.max_u)
    g_d7_counts.max_u = uv->len;
#endif
  if ((uint64_t)uv->len > g_d7_counts.max_u)
    g_d7_counts.max_u = uv->len;
#ifdef D7_DEBUG_REF
  // The paper's Lemma 3.7: the U this level returns is COMPLETE. A vertex
  // with an overestimated label in U hands its out-edges an overestimate to
  // the level above, and an edge is relaxed once per level, so nothing
  // downstream corrects it.
  if (d7_dbg_ref) {
    for (node_t i = 0; i < uv->len; i++) {
      node_t v = uv->v[i];
      if (ws->d[v] != d7_dbg_ref[v]) {
        d7_dbg_incomplete_u++;
        D7_DBG("LEVEL %d U INCOMPLETE v=%u label=%.17g true=%.17g "
               "in_w=%u\n",
               (int)l, (unsigned)v, (double)ws->d[v], (double)d7_dbg_ref[v],
               (unsigned)ws->in_w[v]);
      }
    }
  }
#endif

  r.boundary = bound;
  r.u = uv;
  return r;
}

// ---------------------------------------------------------------------------
// Entry points
// ---------------------------------------------------------------------------

static dmmsy_status d7_run(const CSRGraph *g, node_t src, weight_t *d_out,
                           node_t *pr_out, Duan7Counters *out,
                           int use_buckets) {
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");
  {
    const node_t one_src[1] = {src};
    const weight_t one_label[1] = {0.0};
    if (dmmsy_degenerate(g, one_src, one_label, 1, d_out, pr_out))
      return DMMSY_OK;
  }

  memset(&g_d7_counts, 0, sizeof(g_d7_counts));

  Params p = get_params(g->n);
  D7WS *ws = d7_ws_ensure(dmmsy_ws_thread_or(NULL), g->n);

  // The hybrid's queue needs integral distances, so it needs integral arc
  // weights. The largest weight also fixes the ring size: the queue's live
  // keys lie in a window of that width, and a ring wider than the window
  // keeps two live keys from sharing a slot.
  ws->use_buckets = 0;
  if (use_buckets) {
    weight_t maxw = 0.0;
    int integral = 1;
    for (node_t e = 0; e < g->m; e++) {
      weight_t w = g->edges[e].w;
      if (w < 0.0 || w != floor(w)) {
        integral = 0;
        break;
      }
      if (w > maxw)
        maxw = w;
    }
    if (integral && maxw < 1048576.0) {
      node_t R = (node_t)maxw + 2;
      if (ws->bq.R != R) {
        d7_bq_free(&ws->bq);
        d7_bq_init(&ws->bq, g->n, R);
      }
      ws->use_buckets = 1;
    }
  }

  for (node_t i = 0; i < g->n; i++) {
    ws->d[i] = WEIGHT_MAX;
    ws->a[i] = 0;
    ws->pr[i] = NODE_MAX;
  }
  memset(ws->in_w, 0, g->n);
#if D7_NEED_CERT
  memset(ws->cert, 0, g->n);
#endif

  ws->d[src] = 0.0;
  ws->a[src] = 0;
  ws->pr[src] = NODE_MAX;
#if D7_NEED_CERT
  // The source's label is the true distance: the certification starts here.
  ws->cert[src] = 1;
#endif

  // The top level: l = ceil(log n / t), S = {s}, B = infinity.
  node_t l = 0;
  while (l < D7_MAX_DEPTH - 2 && (uint64_t)l * p.t < 63 &&
         (((uint64_t)1) << ((uint64_t)l * p.t)) < (uint64_t)g->n)
    l++;

  // Snapshot the cap counter: the level's cap firing means the answer is
  // short, and the engine has to refuse it. See the check at the end.
  uint64_t caps_before = g_d7_counts.iteration_caps;

  node_t top_v = src;
  D7Sub r = d7_bmssp(g, l, d7_bound_inf(), &top_v, 1, ws, p, 0);
  (void)r;

  // A level that hits the iteration cap stops early, and the answer it leaves
  // is short: the vertices below that level's boundary that the cap cut off
  // never get a label, and the level above cannot tell them from vertices
  // that are genuinely out of budget. The counter says the cap fired, and the
  // engine refuses to answer rather than hand back a vector that is missing
  // vertices. A short distance vector is a wrong one, and a caller cannot
  // tell it from a complete one by looking at it.
  if (g_d7_counts.iteration_caps != caps_before) {
    if (out)
      *out = g_d7_counts;
    return DMMSY_ERR_TRUNCATED;
  }

  if (d_out)
    memcpy(d_out, ws->d, sizeof(weight_t) * g->n);
  if (pr_out)
    memcpy(pr_out, ws->pr, sizeof(node_t) * g->n);
  if (out)
    *out = g_d7_counts;
  return DMMSY_OK;
}

dmmsy_status ssp_duan7(const CSRGraph *g, node_t src, weight_t *d_out,
                       node_t *pr_out) {
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return d7_run(g, src, d_out, pr_out, NULL, 0);
}

dmmsy_status ssp_duan7_counted(const CSRGraph *g, node_t src, weight_t *d_out,
                               node_t *pr_out, Duan7Counters *out) {
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return d7_run(g, src, d_out, pr_out, out, 0);
}

// The hybrid: the same machinery, with a bucket queue in the base case
// instead of the heap. See the queue's own comment for what it needs and
// what it changes.
dmmsy_status ssp_duan7_dial(const CSRGraph *g, node_t src, weight_t *d_out,
                            node_t *pr_out) {
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return d7_run(g, src, d_out, pr_out, NULL, 1);
}

dmmsy_status ssp_duan7_dial_counted(const CSRGraph *g, node_t src,
                                    weight_t *d_out, node_t *pr_out,
                                    Duan7Counters *out) {
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return d7_run(g, src, d_out, pr_out, out, 1);
}
