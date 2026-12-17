// bpath.h -- Public C99 API for bpath (Bounded Multi-Source Shortest Paths).
//
// Generalizes the span-independent two-level-bitmap Dial ring and
// Base-16/Base-2 IEEE-754 monotone Radix Heap beyond unbounded single-source
// shortest paths:
//
//   BPath(G, S, d_0, B, K, T)
//
// Supports:
//   * arbitrary multi-source seed sets S with finite signed initial potentials
//     d_0[i] (passing seed_d == NULL initializes every seed to 0.0);
//   * inclusive (D(v) <= B) or exclusive (D(v) < B) distance budgets, as well
//     as unbounded queries (budget == BPATH_UNBOUNDED);
//   * exact cardinality-capped stopping (max_settled = K > 0), returning the
//     raised monotone boundary B' such that every v with D(v) < B' is settled;
//   * target-set early stopping (ANY_TARGET or ALL_TARGETS over T);
//   * zero-copy dense output (bpath_solve_ws: d_out, optional pr_out/root_out)
//     AND truly sublinear O(|E_B| + |V_B|) generation-stamped sparse output
//     (bpath_query_sparse_ws) without O(n) buffer clears;
//   * adaptive exact 4-executor dispatch (heap4, dial2, radix16, radix2) with
//     bit-exact IEEE-754 monotonicity.
//
// SSSP is the special case |S| = 1, d_0 = 0, budget = BPATH_UNBOUNDED.

#ifndef BPATH_H
#define BPATH_H

#include "common.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef CSRGraph bpath_graph;
typedef dmmsy_workspace bpath_workspace;

#define BPATH_UNBOUNDED WEIGHT_MAX

typedef enum {
  BPATH_OK = 0,
  BPATH_ERR_NULL_GRAPH,
  BPATH_ERR_NULL_OUT,
  BPATH_ERR_NULL_WORKSPACE,
  BPATH_ERR_NO_SEEDS,
  BPATH_ERR_NULL_SEEDS,
  BPATH_ERR_BAD_SOURCE,
  BPATH_ERR_DUPLICATE_SEEDS,
  BPATH_ERR_BAD_BUDGET,
  BPATH_ERR_BAD_TARGET,
  BPATH_ERR_NULL_TARGETS,
  BPATH_ERR_TRUNCATED
} bpath_status;

const char *bpath_status_str(bpath_status st);

typedef enum {
  BPATH_BOUND_INCLUSIVE = 0u,
  BPATH_BOUND_EXCLUSIVE = 1u << 0,
  BPATH_STOP_ANY_TARGET = 1u << 1,
  BPATH_STOP_ALL_TARGETS = 1u << 2,
  BPATH_PRUNE_MINW = 1u << 3,
  BPATH_FORCE_HEAP = 1u << 4,
  BPATH_FORCE_DIAL = 1u << 5,
  BPATH_FORCE_RADIX16 = 1u << 6,
  BPATH_FORCE_RADIX2 = 1u << 7
} bpath_flags;

typedef enum {
  BPATH_EXEC_HEAP4 = 0,
  BPATH_EXEC_DIAL2 = 1,
  BPATH_EXEC_RADIX16 = 2,
  BPATH_EXEC_RADIX2 = 3
} bpath_executor;

const char *bpath_executor_str(uint8_t exec);

typedef struct {
  weight_t budget;       // BPATH_UNBOUNDED for unbounded; finite budget else
  node_t max_settled;    // 0 = unlimited; K > 0 stops after K settled nodes
  const node_t *targets; // optional target set T (NULL when len_targets == 0)
  node_t len_targets;
  uint32_t flags; // bitmask of bpath_flags
} bpath_opts;

// Default options: unbounded, no cardinality cap, no target filter, inclusive.
static inline bpath_opts bpath_opts_default(void) {
  bpath_opts o;
  o.budget = BPATH_UNBOUNDED;
  o.max_settled = 0;
  o.targets = NULL;
  o.len_targets = 0;
  o.flags = BPATH_BOUND_INCLUSIVE;
  return o;
}

typedef struct {
  node_t settled_count;  // number of vertices settled during this call
  weight_t boundary;     // raised boundary B' (last settled distance on early
                         // stop, or budget when the frontier drained naturally)
  uint8_t executor_used; // bpath_executor value
  uint8_t early_stopped; // 1 if stopped by max_settled or target predicate
} bpath_result;

typedef struct {
  node_t v;
  node_t pr;
  node_t root;
  weight_t d;
} bpath_entry;

// Workspace lifecycle aliases (thin wrappers over dmmsy_workspace).
static inline bpath_workspace *bpath_workspace_create(void) {
  return dmmsy_workspace_create();
}
static inline void bpath_workspace_reset(bpath_workspace *ws) {
  dmmsy_workspace_reset(ws);
}
static inline void bpath_workspace_destroy(bpath_workspace *ws) {
  dmmsy_workspace_destroy(ws);
}
static inline void bpath_workspace_thread_release(void) {
  dmmsy_workspace_thread_release();
}

// Invalidate cached graph weight statistics (max_w, min_pos_w, minw[]) after
// mutating edge weights in place at the same edges pointer.
void bpath_invalidate_graph_cache(void);
bpath_status bpath_invalidate_graph_cache_ws(bpath_workspace *ws);

// Dense bounded multi-source solver (zero-copy directly into caller arrays).
//   * seed_d == NULL treats every seed as having initial label 0.0.
//   * seed_d[i] == WEIGHT_MAX means "unlabelled seed".
//   * d_out is required (length g->n). pr_out and root_out are optional.
//   * opts == NULL uses bpath_opts_default(). res_out is optional.
bpath_status bpath_solve_ws(bpath_workspace *ws, const bpath_graph *g,
                            const node_t *src, const weight_t *seed_d,
                            node_t len_src, const bpath_opts *opts,
                            weight_t *d_out, node_t *pr_out, node_t *root_out,
                            bpath_result *res_out);

bpath_status bpath_solve(const bpath_graph *g, const node_t *src,
                         const weight_t *seed_d, node_t len_src,
                         const bpath_opts *opts, weight_t *d_out,
                         node_t *pr_out, node_t *root_out,
                         bpath_result *res_out);

// Sublinear O(|E_B| + |V_B|) sparse bounded multi-source query using
// generation-stamped workspace storage (never clears O(n) arrays per query).
//   * Settled vertices are emitted into out_buf[0..*out_len) in monotone
//     non-decreasing distance order.
//   * If out_buf != NULL and more than out_cap vertices settle, fills out_cap
//     entries, sets *out_len = out_cap, populates res_out, and returns
//     BPATH_ERR_TRUNCATED.
//   * If out_buf == NULL && out_cap == 0, counts settled vertices without
//     emitting entries (*out_len receives the settled count if non-NULL).
bpath_status bpath_query_sparse_ws(bpath_workspace *ws, const bpath_graph *g,
                                   const node_t *src, const weight_t *seed_d,
                                   node_t len_src, const bpath_opts *opts,
                                   bpath_entry *out_buf, node_t out_cap,
                                   node_t *out_len, bpath_result *res_out);

bpath_status bpath_query_sparse(const bpath_graph *g, const node_t *src,
                                const weight_t *seed_d, node_t len_src,
                                const bpath_opts *opts, bpath_entry *out_buf,
                                node_t out_cap, node_t *out_len,
                                bpath_result *res_out);

// Convenience SSSP wrapper: |S| = 1, d_0 = 0.0, unbounded.
bpath_status bpath_sssp_ws(bpath_workspace *ws, const bpath_graph *g,
                           node_t src, weight_t *d_out, node_t *pr_out);

bpath_status bpath_sssp(const bpath_graph *g, node_t src, weight_t *d_out,
                        node_t *pr_out);

#ifdef __cplusplus
}
#endif

#endif // BPATH_H
