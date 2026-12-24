// Public C99 API for CSR graphs, workspaces, status codes, and engine entry
// points.

#ifndef DMMSY_COMMON_H
#define DMMSY_COMMON_H

#if defined(_MSC_VER) && !defined(_CRT_SECURE_NO_WARNINGS)
#define _CRT_SECURE_NO_WARNINGS 1
#endif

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

#define WEIGHT_MAX ((weight_t)INFINITY)
#define NODE_MAX ((node_t) - 1)

#define NODE_U(x) ((unsigned long long)(x))

// Edge structure
typedef struct {
  node_t v;
  weight_t w;
} Edge;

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

void *xmalloc(size_t sz);
void *xcalloc(size_t n, size_t sz);
void *xrealloc(void *q, size_t sz);

int dmmsy_graph_ok(const CSRGraph *g);

int dmmsy_degenerate(const CSRGraph *g, const node_t *src,
                     const weight_t *seed_d, node_t len_src, weight_t *d_out,
                     node_t *pr_out);

node_t rand_below(node_t n);

// Heap functions
void init_heap(Fast4AryHeap *h, node_t n);
void free_heap(Fast4AryHeap *h);
void push_dec(Fast4AryHeap *h, node_t *sz, node_t *dcnt, node_t n, weight_t d);
void pop_min(Fast4AryHeap *h, node_t *sz, weight_t *mv, node_t *mn);

// Graph Generation
CSRGraph random_graph(node_t n, node_t m, weight_t max_w);
void free_graph(CSRGraph *g);

node_t dmmsy_source_with_arcs(const CSRGraph *g);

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
  DMMSY_ERR_TRUNCATED
} dmmsy_status;

const char *dmmsy_status_str(dmmsy_status s);

dmmsy_status dijkstra_ref(const CSRGraph *g, node_t src, weight_t *d_out,
                          node_t *pr_out);
dmmsy_status ssp_duan(const CSRGraph *g, node_t src, weight_t *d_out,
                      node_t *pr_out);
dmmsy_status ssp_duan_research(const CSRGraph *g, node_t src, weight_t *d_out,
                               node_t *pr_out);
dmmsy_status ssp_bpath(const CSRGraph *g, node_t src, weight_t *d_out,
                       node_t *pr_out);

dmmsy_status bmsp_bpath(const CSRGraph *g, const node_t *src,
                        const weight_t *seed_d, node_t len_src, weight_t B,
                        weight_t *d_out, node_t *pr_out);

dmmsy_status bmsp_duan(const CSRGraph *g, const node_t *src,
                       const weight_t *seed_d, node_t len_src, weight_t B,
                       weight_t *d_out, node_t *pr_out);
dmmsy_status bmsp_duan_research(const CSRGraph *g, const node_t *src,
                                const weight_t *seed_d, node_t len_src,
                                weight_t B, weight_t *d_out, node_t *pr_out);

dmmsy_status bmsp_dmssy(const CSRGraph *g, const node_t *src,
                        const weight_t *seed_d, node_t len_src, weight_t B,
                        weight_t *d_out, node_t *pr_out);
dmmsy_status ssp_dmssy(const CSRGraph *g, node_t src, weight_t *d_out,
                       node_t *pr_out);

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
} Duan7Counters;

dmmsy_status ssp_duan7(const CSRGraph *g, node_t src, weight_t *d_out,
                       node_t *pr_out);
dmmsy_status ssp_duan7_counted(const CSRGraph *g, node_t src, weight_t *d_out,
                               node_t *pr_out, Duan7Counters *out);
dmmsy_status ssp_duan7_dial(const CSRGraph *g, node_t src, weight_t *d_out,
                            node_t *pr_out);
dmmsy_status ssp_duan7_dial_counted(const CSRGraph *g, node_t src,
                                    weight_t *d_out, node_t *pr_out,
                                    Duan7Counters *out);

typedef struct dmmsy_workspace dmmsy_workspace;

dmmsy_workspace *dmmsy_workspace_create(void);

void dmmsy_workspace_destroy(dmmsy_workspace *ws);

void dmmsy_workspace_reset(dmmsy_workspace *ws);

void dmmsy_workspace_thread_release(void);

void bpath_dial_invalidate_graph_cache(void);
// Explicit-workspace form; DMMSY_ERR_NULL_WORKSPACE on NULL, like the _ws
// entry points.
dmmsy_status bpath_dial_invalidate_graph_cache_ws(dmmsy_workspace *ws);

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
  uint64_t window_overflows;
  uint64_t relabels;           // corrections, all phases
  uint64_t root_relabels;      // corrections made by the root level's phase
  uint64_t prepare_scans;      // O(m) graph-preparation scans actually run
  uint64_t prepare_cache_hits; // preparations answered from the cache
  uint64_t prune_expand_skips; // expansions dropped by the prepared
  uint64_t phase_expands[8];   // expansions in this level's run_dial_phase
  uint64_t rec_expands[8];     // expansions inside this level's recursion
} CompositionStats;

void bpath_composition_stats(CompositionStats *out);
void bpath_composition_reset(void);

void bpath_set_pivot_mode(int mode);

void bpath_set_phase_placement(int shape);

void bpath_set_recursion(int mode);

void bpath_set_prune(int mode);

#define DMMSY_RECURSION_AUTO 0
#define DMMSY_RECURSION_ALWAYS 1
#define DMMSY_RECURSION_NEVER 2

#define DMMSY_PHASE_EVERY_LEVEL 0
#define DMMSY_PHASE_LEAVES_AND_ROOT 1

#define DMMSY_PRUNE_OFF 0
#define DMMSY_PRUNE_ON 1

#ifdef DIAL_COUNT
void dial_counts(uint64_t *out);
void dial_counts_reset(void);
#endif

#ifdef __cplusplus
}
#endif

#endif // DMMSY_COMMON_H
