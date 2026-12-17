#ifndef DMMSY_COMMON_H
#define DMMSY_COMMON_H

// The MSVC CRT deprecates fopen and friends (C4996). These headers
// are the project's front door, so the opt-out belongs here rather than in
// every translation unit that includes them.
#if defined(_MSC_VER) && !defined(_CRT_SECURE_NO_WARNINGS)
#define _CRT_SECURE_NO_WARNINGS 1
#endif

// GCC/Clang attributes, thread-local storage, and builtins, with their MSVC
// equivalents. __thread is a GCC/Clang extension; MSVC spells it
// __declspec(thread), which is supported for static and dynamically loaded
// modules -- the only case that does not silently read zero is a DLL loaded
// dynamically, which this library never is.
// dial_next_occ and dial_push are on the queue's hot path and must not be
// outlined: without the forced inlining the two-level successor loses ~9%.
// The macro is safe here; the function that uses uint64_t is defined below,
// once <stdint.h> has been seen.
#if defined(_MSC_VER)
#include <intrin.h>
#define DMMSY_ALWAYS_INLINE __forceinline
#define DMMSY_THREAD_LOCAL __declspec(thread)
#else
#define DMMSY_ALWAYS_INLINE inline __attribute__((always_inline))
#define DMMSY_THREAD_LOCAL __thread
#endif

#include <assert.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

// Index of the lowest set bit, which __builtin_ctzll gives on GCC/Clang and
// _BitScanForward64 on MSVC. Both are undefined for zero and return garbage
// there, so the precondition is asserted rather than left to the comment:
// debug builds fail loudly at the call, release builds take it as documented,
// which is the same split the engine entry points use for A9/A10. Every call
// site currently guards the value first -- `if (w0)`, `if (s)`, `if (ww)` in
// the bitmap successor -- which is exactly the sort of thing a later edit can
// drop without the header noticing.
#if defined(_MSC_VER)
static inline uint32_t dmmsy_ctz64(uint64_t x) {
  unsigned long index;
  assert(x != 0);
  _BitScanForward64(&index, x);
  return (uint32_t)index;
}
static inline uint32_t dmmsy_bsr64(uint64_t x) {
  unsigned long index;
  assert(x != 0);
  _BitScanReverse64(&index, x);
  return (uint32_t)index;
}
#else
static inline uint32_t dmmsy_ctz64(uint64_t x) {
  assert(x != 0);
  return (uint32_t)__builtin_ctzll(x);
}
static inline uint32_t dmmsy_bsr64(uint64_t x) {
  assert(x != 0);
  return 63u - (uint32_t)__builtin_clzll(x);
}
#endif

// The numeric core is parameterised on these two typedefs. The
// defaults are what every published number was measured with. Overriding them
// costs nothing in the source -- the engines are written against weight_t and
// node_t throughout -- but the build carries obligations that are checked by
// tests/fixtures rather than assumed:
//
//   BPATH_WEIGHT_FLOAT   -D -> float distances. Halves the distance traffic,
//                          which is the dominant streaming read in the
//                          relaxation loop. WEIGHT_MAX becomes
//                          (weight_t)INFINITY, and quantised distances are
//                          uint64 either way, so the bucket engine's exactness
//                          is unaffected; only the accumulation in weight_t
//                          loses bits, so float graphs will not reproduce
//                          double results bit for bit.
//   BPATH_NODE_64        -D -> uint64_t node ids, opening graphs past 2^32
//                          arcs. The cost is 4 bytes per HeapNode and per CSR
//                          offset, so the CSR grows by about 50%.
//
// Legacy aliases DMMSY_WEIGHT_FLOAT and DMMSY_NODE_64 are still accepted.
// Both are verified by the type sweep at the end of tools/run_matrix.ps1,
// which rebuilds and reruns the full suites in each configuration.
#if defined(DMMSY_WEIGHT_FLOAT) && !defined(BPATH_WEIGHT_FLOAT)
#define BPATH_WEIGHT_FLOAT
#endif
#if defined(DMMSY_NODE_64) && !defined(BPATH_NODE_64)
#define BPATH_NODE_64
#endif

#ifdef BPATH_WEIGHT_FLOAT
typedef float weight_t;
#else
typedef double weight_t;
#endif

#ifdef BPATH_NODE_64
typedef uint64_t node_t;
#else
typedef uint32_t node_t;
#endif

// Infinity equivalent for the distance type. INFINITY is standard C99; the
// previous __builtin_inf() is a GNU/Clang extension and does not compile
// under MSVC.
#define WEIGHT_MAX ((weight_t)INFINITY)
#define NODE_MAX ((node_t) - 1)

// Print helper for node_t. `%u` is correct for the default uint32_t and wrong
// for the uint64_t that BPATH_NODE_64 selects, and a mismatched printf format
// is undefined behaviour that happens to work -- so the widening happens at
// the call site instead, where the compiler can see it.
#define NODE_U(x) ((unsigned long long)(x))

// Edge structure
typedef struct {
  node_t v;
  weight_t w;
} Edge;

// CSR Graph structure. The shapes the engines rely on, all of them checked
// by dmmsy_graph_ok below: offset is non-decreasing with offset[0] == 0 and
// offset[n] == m, so vertex u's arcs are exactly edges[offset[u] ..
// offset[u+1]) and that range stays inside the m arcs; every arc head is a
// vertex id in [0, n). A CSR that breaks any of these makes an engine read
// arcs it was never given or index an n-sized array with an id past its end.
typedef struct {
  node_t n;
  node_t m;
  node_t *offset; // size n + 1, non-decreasing, offset[n] == m
  Edge *edges;    // size m, every v in [0, n)
  weight_t mean_weight;
} CSRGraph;

// Fast 4-Ary Heap Node
typedef struct {
  weight_t v;
  node_t i;
} HeapNode;

// Fast 4-Ary Heap
typedef struct {
  HeapNode *nodes; // 1-indexed, size n + 1
  node_t *pos;     // size n
  node_t *dirty;   // size n
  node_t max_size;
} Fast4AryHeap;

// Algorithm parameters structure
typedef struct {
  node_t k;
  node_t t;
} Params;

// Function prototypes
Params get_params(node_t n);

// Allocation that cannot fail quietly : prints what was
// requested and aborts, instead of continuing with NULL.
void *xmalloc(size_t sz);
void *xcalloc(size_t n, size_t sz);
void *xrealloc(void *q, size_t sz);

// Precondition check, run on entry to every engine in debug builds: the CSR
// shape above (offset ranges in bounds, arc heads inside [0, n)) and A9/A10,
// every arc weight finite and non-negative. Release builds take all of it as
// the documented precondition: checking there would cost an O(n + m) scan per
// call. It is a predicate rather than an assert so a caller -- or a test --
// can ask the question directly and get an answer instead of a trap.
int dmmsy_graph_ok(const CSRGraph *g);

// Explicit degenerate base case : returns 1 when the graph
// has nothing for an engine to do (n == 0, or m == 0), having written the
// seeds' own labels into d_out; 0 when there is real work. Each engine
// calls this and returns early rather than letting the loops discover it.
// Through the entry points only the m == 0 half is reachable: on n == 0
// the validators report first -- DMMSY_ERR_NO_SEEDS for an empty seed
// list, DMMSY_ERR_BAD_SOURCE for any source id on an empty graph -- and
// no engine runs. The n == 0 branch is for callers -- and tests -- that
// ask this predicate directly.
int dmmsy_degenerate(const CSRGraph *g, const node_t *src,
                     const weight_t *seed_d, node_t len_src, weight_t *d_out,
                     node_t *pr_out);

// Uniform node in [0, n) with rejection sampling -- no modulo bias,
// termination for every n <= 2^30. Exposed for the unit tests.
node_t rand_below(node_t n);

// Heap functions
void init_heap(Fast4AryHeap *h, node_t n);
void free_heap(Fast4AryHeap *h);
void push_dec(Fast4AryHeap *h, node_t *sz, node_t *dcnt, node_t n, weight_t d);
void pop_min(Fast4AryHeap *h, node_t *sz, weight_t *mv, node_t *mn);

// Graph Generation
CSRGraph random_graph(node_t n, node_t m, weight_t max_w);
void free_graph(CSRGraph *g);

// The lowest-numbered vertex with at least one out-arc; 0 when the graph has
// no arcs at all. A search from a vertex with no out-arc settles exactly one
// vertex and reports that as the answer, so a harness that measures by running
// from vertex 0 measures whatever that vertex happens to be in this graph, not
// the graph. That is not hypothetical: with random_graph's own srand(1234)
// stream, the n=10000 m=50000 row draws vertex 0 with out-degree 0, and the
// row timed 0.001 ms against 1.01 ms while every engine agreed on the
// distances, because agreeing on "only the source is reachable" is correct.
node_t dmmsy_source_with_arcs(const CSRGraph *g);

// ------------------------------------------------------- status (F3) ---
//
// Declared before the engines because they return it. The prototypes used to
// say `int`, which is the same width and the same value, and wrong in the
// only way a declaration can be: it told a reader the engines return a
// number, while every call site in this tree -- and the documented contract
// -- already treats the answer as a status to switch on.

typedef enum {
  DMMSY_OK = 0,
  DMMSY_ERR_NULL_GRAPH,      // g was NULL
  DMMSY_ERR_NULL_OUTPUT,     // d_out was NULL: there is no working array
  DMMSY_ERR_BAD_SOURCE,      // src >= g->n
  DMMSY_ERR_NO_SEEDS,        // len_src == 0
  DMMSY_ERR_NULL_SEEDS,      // src or seed_d was NULL
  DMMSY_ERR_DUPLICATE_SEEDS, // src[] repeated a vertex
  DMMSY_ERR_BAD_BUDGET,      // B < 0 and not the 0-means-unbounded sentinel
  DMMSY_ERR_NULL_WORKSPACE,  // a _ws entry point was handed NULL
  // An internal bound cut the work short: the level's iteration cap fired, or
  // the bucket ring's window invariant was violated. The answer such a run
  // holds is short or unordered, so the engine refuses to answer rather than
  // hand back a vector it cannot vouch for. The output buffers are left as
  // they were -- poisoned, in the suites' convention -- and the counters say
  // which bound fired. This is the ninth status; the first eight describe a
  // call that never started, this one describes a call that did not finish.
  DMMSY_ERR_TRUNCATED
} dmmsy_status;

// A short, allocation-free description for diagnostics. Never returns NULL,
// including for a value outside the enumeration.
const char *dmmsy_status_str(dmmsy_status s);

// Shortest-path engines. Each writes n distances into d_out and, when pr_out
// is non-NULL, n predecessor ids into it.
//
// d_out is required, not optional: the distances are the engine's working
// state, not a report it produces at the end, so there is nothing to compute
// without them. pr_out may be NULL to skip that copy. (The header used to say
// both were optional, which the engines never honoured outside the degenerate
// path -- a caller who believed it and passed NULL for d_out got a crash.)
//
// Precondition: a well-formed CSR whose arc weights are all finite and
// non-negative -- see dmmsy_graph_ok and dmmsy_status for what is checked
// and what is only asserted.
//
// F3: these return dmmsy_status rather than void. Every misuse the engine can
// detect for the price of O(1) is reported; the ones that would cost O(n + m)
// are still preconditions and are asserted in debug builds only. The
// distinction is deliberate: a scan per call costs more than the class of
// mistake it catches, and paying it to look careful is how a fast path stops
// being one.
dmmsy_status dijkstra_ref(const CSRGraph *g, node_t src, weight_t *d_out,
                          node_t *pr_out);
dmmsy_status ssp_duan(const CSRGraph *g, node_t src, weight_t *d_out,
                      node_t *pr_out);
dmmsy_status ssp_duan_research(const CSRGraph *g, node_t src, weight_t *d_out,
                               node_t *pr_out);
dmmsy_status ssp_bpath(const CSRGraph *g, node_t src, weight_t *d_out,
                       node_t *pr_out);

// Bounded multi-source relaxation -- the full bpath composition, not
// just its single-source special case. Seeds src[0..len_src) at the
// caller-supplied labels seed_d[0..len_src) (a WEIGHT_MAX label means
// "no label"; the entries of src must be distinct) and solves the
// B-bounded problem from that seeded set through the recursive pivot
// decomposition: it samples pivots, recurses on them at the SAME budget B,
// then runs the bounded phase at budget B. The budget must not shrink --
// the phase below relaxes only on strict improvement, so its frontier stops
// at every vertex the recursive level already labelled, and that is sound
// only because that level covered the pivots' subtrees to the full budget.
// An earlier version halved it at each level and the resulting coverage gap
// dropped in-budget vertices entirely. B = 0.0 means unbounded; B > 0
// bounds the LABEL, inclusively.
//
// Contract. Write D(v) = min over seeds s of (seed_d[s] + dist(s,v)).
//  - every v with D(v) <= B gets d_out[v] = D(v) exactly;
//  - no vertex outside that budget is labelled (except seeds, which keep
//    the label they were given, or a better in-budget one);
//  - every label written is a genuine walk length from the seeds, and
//    pr_out follows the improving relaxation.
// When the arc weights or the reachable labels cannot be quantised
// exactly into any bucket ring -- too spread out for the cap, or so
// large that the quantised values jitter past the ring window -- the
// composition runs its phases on a heap instead of truncating; the
// contract is identical either way.
//
// Returns DMMSY_ERR_DUPLICATE_SEEDS when src[] repeats a vertex, which the
// contract above forbids and which used to be undefined behaviour.
dmmsy_status bmsp_bpath(const CSRGraph *g, const node_t *src,
                        const weight_t *seed_d, node_t len_src, weight_t B,
                        weight_t *d_out, node_t *pr_out);

// The same multi-source contract on the two heap-base variants: the same
// recursive decomposition (recursing at the SAME budget B), with the
// 4-ary heap as the Phase instead of the bucket ring. The contract above
// is theirs verbatim -- in-budget labels exact, B inclusive, B = 0
// unbounded, WEIGHT_MAX means "no label", out-of-budget seeds keep their
// given label but do not expand -- because it is the same decomposition
// with a different Phase. These are the faces where the budgeted
// recursion is reachable at all: their single-source forms always take
// the base case.
dmmsy_status bmsp_duan(const CSRGraph *g, const node_t *src,
                       const weight_t *seed_d, node_t len_src, weight_t B,
                       weight_t *d_out, node_t *pr_out);
dmmsy_status bmsp_duan_research(const CSRGraph *g, const node_t *src,
                                const weight_t *seed_d, node_t len_src,
                                weight_t B, weight_t *d_out, node_t *pr_out);

// The published decomposition itself: Algorithms 1-3 of Duan, Mao, Mao, Shu
// and Yin (arXiv:2504.17033) -- FindPivots with its k committed relaxation
// rounds, BaseCase's mini-Dijkstra that returns a raised boundary, and the
// recursion with bound increments over the partial-sorting block structure
// of Lemma 3.3. The contract is the one above verbatim, so this face can be
// measured against the other three on equal terms and validated by the same
// suite. What it is NOT: a demonstration of the O(m log^{2/3} n) bound --
// that is the paper's claim and stays unclaimed here at every size.
dmmsy_status bmsp_dmssy(const CSRGraph *g, const node_t *src,
                        const weight_t *seed_d, node_t len_src, weight_t B,
                        weight_t *d_out, node_t *pr_out);
dmmsy_status ssp_dmssy(const CSRGraph *g, node_t src, weight_t *d_out,
                       node_t *pr_out);

// ------------------------------------------------------- duan7 (face) ---
//
// The same published decomposition, implemented from the paper's own
// pseudocode instead of from the port that sits in src/dmmsy_bound.c. The
// difference is not cosmetic: that port closes every answer with a
// relaxation sweep over all arcs because its completeness induction does
// not survive the translation, so the machinery there reduces the search
// and the sweep does the work. This one has no sweep -- the recursion's
// dynamics produce the answer -- and it carries the operation counters the
// paper's Section 3.4 analysis is a claim about.
//
// The contract is the same one bmsp_bpath has: exact labels, nothing
// labelled past the budget except the seeds' own given labels, B = 0
// unbounded. What it is NOT: a demonstration of the O(m log^{2/3} n) bound.
// That is the paper's claim and stays unclaimed here at every size; the
// counters below are what a check of it would use.
typedef struct {
  uint64_t bmssp_calls;       // Algorithm 3 invocations
  uint64_t find_pivots_calls; // Algorithm 1 invocations
  uint64_t bf_rounds;         // Bellman-Ford rounds in Algorithm 1
  uint64_t bf_relaxations;    // arcs examined by Algorithm 1
  uint64_t bf_commits;        // labels Algorithm 1 lowered
  uint64_t base_case_calls;   // Algorithm 2 invocations
  uint64_t base_case_pops;    // extractions in Algorithm 2
  uint64_t base_case_relax;   // arcs examined by Algorithm 2
  uint64_t ds_inserts;        // Lemma 3.3 Insert calls
  uint64_t ds_batch_prepends; // Lemma 3.3 BatchPrepend calls
  uint64_t ds_batch_items;    // pairs handed to BatchPrepend
  uint64_t ds_pulls;          // Lemma 3.3 Pull calls
  uint64_t ds_pull_items;     // pairs returned by Pull
  uint64_t ds_splits;         // median splits
  uint64_t ds_moves;          // pairs unlinked so a fallen label could move
  uint64_t stale_seeds;       // seeds whose stored value was behind the label
  uint64_t stale_pairs;       // pairs a level below left behind, whose stored
                              // value was behind the live label of their key
  uint64_t stale_pair_scans;  // the pairs the reconciliation looked at
  uint64_t relax_scans;       // arcs relaxed by Algorithm 3 step 18
  uint64_t max_level;         // deepest recursion level entered
  uint64_t max_u;             // largest |U| seen at any level
  uint64_t max_pull;          // largest single Pull
  uint64_t max_M;             // largest block parameter M used
  uint64_t tree_vertices;     // vertices in the forest of Algorithm 1
  uint64_t iteration_caps;    // levels that hit the iteration cap
  uint64_t bucket_pops;       // extractions the hybrid's bucket queue made
  uint64_t
      bucket_empty_visits; // empty ring slots the hybrid's cursor stepped over
  uint64_t base_case_bucket_used; // 1 = the hybrid's queue ran the base case
  uint64_t w_below;               // W vertices below the level's boundary: the
                                  // ones the paper's line 26 would have added
                                  // to U, and the ones the port leaves out
                                  // because their label is the over-estimate
                                  // FindPivots' rounds wrote
} Duan7Counters;

// The single-source face of the decomposition above. Same answer as
// dijkstra_ref, reached by the published machinery instead of by the heap.
dmmsy_status ssp_duan7(const CSRGraph *g, node_t src, weight_t *d_out,
                       node_t *pr_out);
// The same, with the operation counters of the last call handed back. The
// counters are per call: a caller that runs two graphs side by side does not
// see the other's numbers.
dmmsy_status ssp_duan7_counted(const CSRGraph *g, node_t src, weight_t *d_out,
                               node_t *pr_out, Duan7Counters *out);
// The hybrid: the same machinery with a bucket queue in the base case instead
// of the heap. It is the measurement the bpath paper's claim needs -- the
// decomposition with an O(1) extraction -- and it answers for the same
// distances.
//
// The bucket queue orders by the distance, so it needs integral arc weights;
// on a graph without them the base case falls back to the heap and
// base_case_bucket_used says so. The counters carry the same meaning as
// above.
dmmsy_status ssp_duan7_dial(const CSRGraph *g, node_t src, weight_t *d_out,
                            node_t *pr_out);
dmmsy_status ssp_duan7_dial_counted(const CSRGraph *g, node_t src,
                                    weight_t *d_out, node_t *pr_out,
                                    Duan7Counters *out);

// ------------------------------------------------ workspace (F2) ---

// Opaque, caller-owned scratch. Each engine keeps a thread-local one so the
// zero-setup call sites keep working, but a caller that wants two engines
// running against two graphs at once -- or two threads sharing one graph
// without a thread-local, or a hard cap on allocation -- holds these
// explicitly and passes them to the _ws entry points below.
//
// THE REUSE CONTRACT, which is where two of the closed defects lived:
//
//   * A workspace caches allocation by (n, m). Changing either frees the old
//     buffers and rebuilds; everything else about the call is cheap.
//   * Within a fixed (n, m) the workspace persists across calls and is RESET
//     PER CALL by the engine: the dirty lists that record what the previous
//     call touched are walked and cleared, and distances are re-initialised
//     to WEIGHT_MAX. An engine that forgets to clear its dirty list returns
//     the previous call's state as if it were this call's.
//   * The Dial engine additionally caches max_w keyed on (edge pointer, m,
//     mean_weight bit pattern), and caches the representability verdict
//     *with* it. Both were separate bugs: the key without the verdict made a
//     second call on an unrepresentable graph answer from a stale ring.
//     The key's limit, so callers are not misled: it detects a different
//     graph, a different arc count, and any weight change that moves the
//     mean -- but not two unrelated graphs that share an edge pointer, an arc
//     count and a mean_weight bit pattern. Telling those apart is the O(m)
//     scan the cache exists to skip. Graphs whose weights are unrelated
//     should therefore get a workspace each, or the second one's ring
//     geometry is the first one's -- or call
//     bpath_dial_invalidate_graph_cache() /
//     bpath_dial_invalidate_graph_cache_ws() between them: that drops the
//     cached scan so the next call re-derives the geometry.
//   * A workspace is NOT safe to share across threads. Use one per thread, or
//     serialise access. The composition counters are thread-local and
//     follow the calling thread, not the workspace.
typedef struct dmmsy_workspace dmmsy_workspace;

// Allocates an empty workspace. Cheap: the buffers themselves are still
// allocated lazily, on each engine's first use, so a caller that only ever
// runs one engine does not pay for the other three.
dmmsy_workspace *dmmsy_workspace_create(void);

// Releases every buffer the engines put in it, then the workspace. Safe on
// NULL. After this the handle is dangling and must not be reused.
void dmmsy_workspace_destroy(dmmsy_workspace *ws);

// Frees every buffer but keeps the workspace usable, so the next call pays
// the same allocation cost it would on a fresh one. This is the seam a
// memory-capped caller uses to hand scratch back between phases.
void dmmsy_workspace_reset(dmmsy_workspace *ws);

// Releases the CALLING THREAD's implicit workspace -- the one the no-workspace
// entry points allocate and reuse. A caller that used those should call this
// before exiting: otherwise the buffers are a process-lifetime allocation,
// which a leak checker will report and a long-running process never reclaims.
// Not automatic on purpose; registering an atexit handler inside a library is
// a side effect the caller did not ask for and cannot decline.
void dmmsy_workspace_thread_release(void);

// Drops the Dial engine's cached graph preparation -- the max_w scan and
// ring geometry keyed on (edge pointer, m, mean_weight bit pattern) -- so
// the next call on this workspace re-scans. This is the caller's answer to
// the key's blind spot named above: an in-place weight edit that leaves the
// key identical is invisible to the cache, and this says "the weights
// changed" in a way the engine cannot discover on its own. The prepared
// min-out-arc bounds are re-derived by the same scan. Nothing else is
// touched: labels, dirty lists and ring buffers are per-call state.
void bpath_dial_invalidate_graph_cache(void);
// Explicit-workspace form; DMMSY_ERR_NULL_WORKSPACE on NULL, like the _ws
// entry points.
dmmsy_status bpath_dial_invalidate_graph_cache_ws(dmmsy_workspace *ws);

// Explicit-workspace entry points. Identical behaviour to the names above,
// including the status they return; the difference is only where the scratch
// comes from. A NULL ws is DMMSY_ERR_NULL_WORKSPACE rather than a silent
// fallback to the thread-local, because a caller that passed a workspace and
// silently got a different one has a bug the caller needs to see.
dmmsy_status dijkstra_ref_ws(dmmsy_workspace *ws, const CSRGraph *g, node_t src,
                             weight_t *d_out, node_t *pr_out);
dmmsy_status ssp_duan_ws(dmmsy_workspace *ws, const CSRGraph *g, node_t src,
                         weight_t *d_out, node_t *pr_out);
dmmsy_status ssp_duan_research_ws(dmmsy_workspace *ws, const CSRGraph *g,
                                  node_t src, weight_t *d_out, node_t *pr_out);
dmmsy_status ssp_bpath_ws(dmmsy_workspace *ws, const CSRGraph *g, node_t src,
                          weight_t *d_out, node_t *pr_out);
dmmsy_status bmsp_bpath_ws(dmmsy_workspace *ws, const CSRGraph *g,
                           const node_t *src, const weight_t *seed_d,
                           node_t len_src, weight_t B, weight_t *d_out,
                           node_t *pr_out);
dmmsy_status bmsp_duan_ws(dmmsy_workspace *ws, const CSRGraph *g,
                          const node_t *src, const weight_t *seed_d,
                          node_t len_src, weight_t B, weight_t *d_out,
                          node_t *pr_out);
dmmsy_status bmsp_duan_research_ws(dmmsy_workspace *ws, const CSRGraph *g,
                                   const node_t *src, const weight_t *seed_d,
                                   node_t len_src, weight_t B, weight_t *d_out,
                                   node_t *pr_out);
dmmsy_status ssp_dmssy_ws(dmmsy_workspace *ws, const CSRGraph *g, node_t src,
                          weight_t *d_out, node_t *pr_out);
dmmsy_status bmsp_dmssy_ws(dmmsy_workspace *ws, const CSRGraph *g,
                           const node_t *src, const weight_t *seed_d,
                           node_t len_src, weight_t B, weight_t *d_out,
                           node_t *pr_out);

// Trace of what the composition actually did on its last and past calls,
// so a test can assert that every branch executed instead of trusting
// that it did. O(1) per phase and per seed; the single per-edge counter
// fires only in bounded phases, which the SSSP benchmark path never runs.
typedef struct {
  uint64_t phases;              // phase executions
  uint64_t bounded_phases;      // phases with a finite budget
  uint64_t unbounded_phases;    // phases with budget 0
  uint64_t heap_phases;         // phases run on the heap hand-off
  uint64_t pivot_branches;      // times the pivot branch was taken
  uint64_t max_depth;           // deepest recursion level entered
  uint64_t find_pivots_calls;   // sampler invocations
  uint64_t pivots_chosen;       // pivots the sampler returned, summed
  uint64_t recursion_skips;     // levels whose sample was not a strict
                                // reduction and so skipped the recursion
  uint64_t seeds_injected;      // seeds admitted to a phase
  uint64_t seeds_unlabelled;    // seeds skipped: WEIGHT_MAX label
  uint64_t seeds_out_of_budget; // seeds skipped: label above the budget
  uint64_t seeds_settled;       // seeds skipped: already expanded at the
                                // label they carry (re-expansion cannot
                                // improve a neighbour)
  uint64_t budget_rejects;      // relaxations refused by the budget
  // Under DIAL_WINDOW_CHECK only: pushes that landed outside the ring
  // window, where two live entries can alias onto one bucket and the
  // extraction order silently breaks. The assert that guards this in
  // debug builds is compiled out of the documented --check run, so the
  // check builds define DIAL_WINDOW_CHECK and count it here instead;
  // every other build leaves this at zero. The check suites assert zero.
  uint64_t window_overflows;
  // Improvements of a vertex that already carried a finite label -- a
  // correction, as opposed to a first labelling. A single phase makes some
  // of its own (a vertex re-relaxed before it is popped), so the figure is
  // only meaningful against that baseline. root_relabels, the root level's
  // share, is what the root phase spends fixing labels the recursion left
  // too high; measured against a single phase's own corrections it is how
  // much of the recursion's work failed to survive into the answer.
  uint64_t relabels;      // corrections, all phases
  uint64_t root_relabels; // corrections made by the root level's phase
  // Prepared-tier telemetry. O(1) per event and absent from the published
  // unbounded path: the graph-preparation cache's outcome fires once per
  // call, and the prune counter only in bounded phases with
  // bpath_set_prune(DMMSY_PRUNE_ON). No per-arc counter exists here on
  // purpose -- one in the relax loop would tax the hot path exactly the
  // way the removed per-edge bound checks did (see README, decision 3).
  uint64_t prepare_scans;      // O(m) graph-preparation scans actually run
  uint64_t prepare_cache_hits; // preparations answered from the cache
  uint64_t prune_expand_skips; // expansions dropped by the prepared
                               // min-out-arc bound (prune tier, bounded only)
  // Under DIAL_COUNT only: expansions attributed to each recursion level,
  // split between that level's own phase and the recursive call beneath it.
  // This is what separates "the recursion re-walks" from "one phase is
  // expensive", which the totals alone cannot.
  uint64_t phase_expands[8]; // expansions in this level's run_dial_phase
  uint64_t rec_expands[8];   // expansions inside this level's recursion
} CompositionStats;

// The composition counters are per-thread: each thread counts its own
// calls, and this reads back the calling thread's copy. Concurrent calls
// through the _ws entry points are safe and counted independently.
void bpath_composition_stats(CompositionStats *out);
void bpath_composition_reset(void);

// Pivot-sampler selection, for experiments and the anti-vacuity tests:
//   0 (default) -- FindPivots-style: k rounds of bounded relaxation over
//                 shadow labels, then roots of large trees in the
//                 predecessor forest (Algorithm 1 of Duan et al., minus
//                 its label commits; see src/bpath_dial.c).
//   1           -- the positional sampler (every step-th source), kept
//                 from before FindPivots; caps the recursion at depth 1.
//   2           -- no recursion at all: the composition degenerates to a
//                 single bounded phase (the baseline the recursion is
//                 measured against).
// Configuration, set once before use: not safe to change while any engine
// is running on another thread.
void bpath_set_pivot_mode(int mode);

// Where the composition runs its phases. Both shapes are exact; they differ
// only in how much work they do.
//
//   0 -- DMMSY_PHASE_EVERY_LEVEL (the reference shape). Each recursion level
//        runs Phase(S, B) over its own source set before descending.
//   1 -- DMMSY_PHASE_LEAVES_AND_ROOT (default). The interior levels descend
//        without phasing; only the base-case level and the top level run one.
//        Safe because a skipped phase writes nothing, whereas a phase run at
//        a reduced budget writes labels that are too large and the level
//        above then stops at them. That is the difference between this and
//        the halved-budget variant the composition suite rejects.
//        Measured at n=100k, |S|=128: 314,269 expansions fall to 192,751
//        (PERFORMANCE.md section 9.4), which moves the composition ahead of
//        the heap baseline on every workload measured.
// (Same configuration note as set_pivot_mode: set once before use.)
void bpath_set_phase_placement(int shape);

// Whether the composition recurses at all. The decomposition saves
// extractions; this queue extracts in O(1), so on every workload measured
// the recursion only adds a phase -- the deepest level runs the full
// bounded problem and the levels above correct its labels. The regime
// test pays nothing to run and removes that: below k sources there is
// nothing to decompose and above it the base case is what the recursion
// bottoms out in anyway.
//   0 (default) -- AUTO: recurse only where extraction is not O(1), i.e.
//                 on the heap phases. The bucket executor collapses to
//                 one bounded phase and the overhead is nil.
//   1           -- ALWAYS: run the recursion regardless (the composition
//                 suites use this so the machinery stays exercised).
//   2           -- NEVER: one bounded phase, whatever the executor.
void bpath_set_recursion(int mode);

// The prepared prune tier: a discard-only skip in the phase expand loop,
// using per-vertex minimum out-arc weights prepared with max_w in the same
// cold O(m) scan. Bounded phases only. 0 (default) keeps every call on the
// unpruned path -- the tier stays gated until the measured case for it
// exists, and the parity tests are what analyse both sides.
//   0 (default) -- OFF
//   1           -- ON
// (Same configuration note as set_pivot_mode: set once before use.)
void bpath_set_prune(int mode);

#define DMMSY_RECURSION_AUTO 0
#define DMMSY_RECURSION_ALWAYS 1
#define DMMSY_RECURSION_NEVER 2

#define DMMSY_PHASE_EVERY_LEVEL 0
#define DMMSY_PHASE_LEAVES_AND_ROOT 1

#define DMMSY_PRUNE_OFF 0
#define DMMSY_PRUNE_ON 1

#ifdef DIAL_COUNT
// Optional bucket-visit instrumentation (compile-time only; never enabled in
// release builds). out[6] receives: visits, empty, pushes, expands, edges,
// pops.
void dial_counts(uint64_t *out);
void dial_counts_reset(void);
#endif

#ifdef __cplusplus
}
#endif

#endif // DMMSY_COMMON_H
