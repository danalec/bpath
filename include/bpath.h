// bpath.h -- Public C99 API for bpath (Bounded Multi-Source Shortest Paths).
//
// Generalizes the span-independent occupancy-bitmap Dial ring and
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
//     bit-exact IEEE-754 monotonicity and runtime CPUID+XGETBV SIMD dispatch
//     (AVX-512VL -> AVX2+BMI1/2 -> SSE2/NEON -> portable 64-bit SWAR);
//   * v0.2 goal-directed point-to-point search (bpath_bi_graph,
//     bpath_landmarks, A*, bidirectional Dijkstra, ALT, Bi-ALT);
//   * v0.2 road-network routing (FIFO piecewise-linear time-dependent profiles
//     and edge-based turn restrictions/penalties without line-graph blowup);
//   * v0.2 continental 8-byte/arc 32-bit float compact mode
//     (bpath_compact_graph, bpath_compact_workspace, Radix16F32 + Dial2 u32).
//
// SSSP is the special case |S| = 1, d_0 = 0, budget = BPATH_UNBOUNDED.

#ifndef BPATH_H
#define BPATH_H

#include "common.h"

#include <stddef.h>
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
  BPATH_ERR_TRUNCATED,
  BPATH_ERR_INVALID_WEIGHT,
  BPATH_ERR_INVALID_SEED_POTENTIALS,
  BPATH_ERR_BAD_ARG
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
  BPATH_FORCE_RADIX2 = 1u << 7,
  BPATH_KERNEL_SCALAR = 1u << 8,
  BPATH_KERNEL_SWAR = 1u << 9,
  BPATH_KERNEL_SWAR_PIPE = 1u << 10,
  BPATH_KERNEL_SIMD128 = 1u << 11,
  BPATH_KERNEL_AVX2 = 1u << 12,
  BPATH_KERNEL_AVX512 = 1u << 13
} bpath_flags;

typedef enum {
  BPATH_EXEC_HEAP4 = 0,
  BPATH_EXEC_DIAL2 = 1,
  BPATH_EXEC_RADIX16 = 2,
  BPATH_EXEC_RADIX2 = 3
} bpath_executor;

const char *bpath_executor_str(uint8_t exec);

typedef enum {
  BPATH_K_SCALAR = 0,
  BPATH_K_SWAR = 1,
  BPATH_K_SWAR_PIPE = 2,
  BPATH_K_SIMD128 = 3,
  BPATH_K_AVX2 = 4,
  BPATH_K_AVX512 = 5
} bpath_kernel;

// Runtime CPUID + OSXSAVE + XGETBV(0) cached SIMD tier detection.
uint8_t bpath_detected_kernel(void);
int bpath_kernel_is_supported(uint8_t kernel);
const char *bpath_kernel_str(uint8_t kernel);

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

typedef struct {
  weight_t dist;   // shortest-path cost (WEIGHT_MAX if unreachable)
  node_t path_len; // number of vertices in path (0 if unreachable)
  int found;       // 1 if reachable, 0 if unreachable
} bpath_path_result;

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

// Invalidate cached graph weight statistics (max_w, min_pos_w, minw[],
// nbr_vw[]) after mutating edge weights in place at the same edges pointer.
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

// Inspect (d, pr, root) for vertex v from the latest sparse query on ws.
// Returns 1 if v was reached in the latest sparse query, 0 otherwise.
int bpath_sparse_node_ws(const bpath_workspace *ws, node_t v, weight_t *d_out,
                         node_t *pr_out, node_t *root_out);

// Convenience SSSP wrapper: |S| = 1, d_0 = 0.0, unbounded.
bpath_status bpath_sssp_ws(bpath_workspace *ws, const bpath_graph *g,
                           node_t src, weight_t *d_out, node_t *pr_out);

bpath_status bpath_sssp(const bpath_graph *g, node_t src, weight_t *d_out,
                        node_t *pr_out);

// Sublinear point-to-point shortest path (s -> t) with generational Dial2 u32
// fast path on exact integer graphs and Radix16/Heap4 fallback elsewhere.
//   * path_buf may be NULL with path_cap == 0 for distance-only queries.
//   * If reachable and path_buf != NULL but path_cap < out->path_len, returns
//     BPATH_ERR_TRUNCATED with out->dist, out->path_len, and out->found = 1.
bpath_status bpath_shortest_path_ws(bpath_workspace *ws, const bpath_graph *g,
                                    node_t start, node_t goal, node_t *path_buf,
                                    node_t path_cap, bpath_path_result *out);

bpath_status bpath_shortest_path(const bpath_graph *g, node_t start,
                                 node_t goal, node_t *path_buf, node_t path_cap,
                                 bpath_path_result *out);

// ============================================================================
// v0.2 Goal-Directed Point-to-Point Search (BiCsrGraph, Landmarks, A*, ALT)
// ============================================================================

typedef struct {
  CSRGraph fwd;
  CSRGraph rev;
  int owns_fwd;
} bpath_bi_graph;

// Build a bidirectional graph from an existing forward CSRGraph in O(n + m).
// If copy_fwd == 0, `out->fwd` borrows `fwd`'s buffers (caller keeps `fwd`
// alive until bpath_bi_graph_free). If copy_fwd != 0, `out->fwd` owns a deep
// copy.
bpath_status bpath_bi_graph_from_csr(const bpath_graph *fwd, int copy_fwd,
                                     bpath_bi_graph *out);
void bpath_bi_graph_free(bpath_bi_graph *g);

typedef struct {
  node_t *selected; // length k
  double *from_l;   // vertex-major [v * k + l], length n * k
  double *to_l;     // vertex-major [v * k + l], length n * k
  double *max_from; // finite upper cap per landmark, length k
  double *max_to;   // finite upper cap per landmark, length k
  node_t n;
  node_t k;
} bpath_landmarks;

bpath_status bpath_landmarks_build_ws(bpath_workspace *ws,
                                      const bpath_bi_graph *g, node_t k,
                                      bpath_landmarks *out);
bpath_status bpath_landmarks_build(const bpath_bi_graph *g, node_t k,
                                   bpath_landmarks *out);
void bpath_landmarks_free(bpath_landmarks *lm);
double bpath_landmarks_heuristic_forward(const bpath_landmarks *lm, node_t u,
                                         node_t goal);
double bpath_landmarks_heuristic_backward(const bpath_landmarks *lm,
                                          node_t start, node_t u);

typedef weight_t (*bpath_heuristic_fn)(node_t u, void *user_ctx);

bpath_status bpath_shortest_path_astar_ws(
    bpath_workspace *ws, const bpath_graph *g, node_t start, node_t goal,
    bpath_heuristic_fn heuristic, void *user_ctx, node_t *path_buf,
    node_t path_cap, bpath_path_result *out);

bpath_status bpath_shortest_path_astar(const bpath_graph *g, node_t start,
                                       node_t goal,
                                       bpath_heuristic_fn heuristic,
                                       void *user_ctx, node_t *path_buf,
                                       node_t path_cap, bpath_path_result *out);

bpath_status bpath_shortest_path_bidirectional_ws(
    bpath_workspace *ws, const bpath_bi_graph *g, node_t start, node_t goal,
    node_t *path_buf, node_t path_cap, bpath_path_result *out);

bpath_status bpath_shortest_path_bidirectional(const bpath_bi_graph *g,
                                               node_t start, node_t goal,
                                               node_t *path_buf,
                                               node_t path_cap,
                                               bpath_path_result *out);

bpath_status bpath_shortest_path_alt_ws(bpath_workspace *ws,
                                        const bpath_graph *g,
                                        const bpath_landmarks *lm, node_t start,
                                        node_t goal, node_t *path_buf,
                                        node_t path_cap,
                                        bpath_path_result *out);

bpath_status bpath_shortest_path_alt(const bpath_graph *g,
                                     const bpath_landmarks *lm, node_t start,
                                     node_t goal, node_t *path_buf,
                                     node_t path_cap, bpath_path_result *out);

bpath_status bpath_shortest_path_bidirectional_alt_ws(
    bpath_workspace *ws, const bpath_bi_graph *g, const bpath_landmarks *lm,
    node_t start, node_t goal, node_t *path_buf, node_t path_cap,
    bpath_path_result *out);

bpath_status bpath_shortest_path_bidirectional_alt(
    const bpath_bi_graph *g, const bpath_landmarks *lm, node_t start,
    node_t goal, node_t *path_buf, node_t path_cap, bpath_path_result *out);

// ============================================================================
// v0.2 Road-Network Routing (FIFO Time-Dependent & Turn Restrictions)
// ============================================================================

typedef struct {
  double t;
  double w;
} bpath_profile_point;

typedef struct {
  bpath_profile_point *pts;
  size_t len;
  double period; // > 0.0 for periodic wrap-around; 0.0 for non-periodic
} bpath_profile;

// Construct and validate a FIFO (slope >= -1.0 including wrap-around) profile.
bpath_status bpath_profile_create(const bpath_profile_point *pts, size_t len,
                                  double period, bpath_profile *out);
void bpath_profile_free(bpath_profile *p);
double bpath_profile_eval(const bpath_profile *p, double depart_t);

typedef weight_t (*bpath_travel_time_fn)(node_t arc_idx, weight_t depart_t,
                                         void *user_ctx);

bpath_status bpath_solve_time_dependent_ws(
    bpath_workspace *ws, const bpath_graph *g, const node_t *src,
    node_t len_src, weight_t departure_time, bpath_travel_time_fn tt_fn,
    void *user_ctx, weight_t *arrival_out, node_t *pr_out,
    bpath_result *res_out);

bpath_status bpath_solve_time_dependent(const bpath_graph *g, const node_t *src,
                                        node_t len_src, weight_t departure_time,
                                        bpath_travel_time_fn tt_fn,
                                        void *user_ctx, weight_t *arrival_out,
                                        node_t *pr_out, bpath_result *res_out);

bpath_status bpath_shortest_path_time_dependent_ws(
    bpath_workspace *ws, const bpath_graph *g, node_t start, node_t goal,
    weight_t departure_time, bpath_travel_time_fn tt_fn, void *user_ctx,
    node_t *path_buf, node_t path_cap, bpath_path_result *out);

bpath_status bpath_shortest_path_time_dependent(
    const bpath_graph *g, node_t start, node_t goal, weight_t departure_time,
    bpath_travel_time_fn tt_fn, void *user_ctx, node_t *path_buf,
    node_t path_cap, bpath_path_result *out);

typedef struct {
  weight_t penalty; // WEIGHT_MAX = forbidden turn
  node_t u;
  node_t v;
  node_t w;
} bpath_turn_rule;

typedef struct {
  bpath_turn_rule *rules;
  size_t len;
  weight_t u_turn_penalty; // WEIGHT_MAX = forbidden U-turn (u -> v -> u)
  uint64_t uv_filter[64];  // 4096-bit L1 approach filter on (u, v)
} bpath_turn_table;

static inline bpath_turn_rule bpath_turn_forbidden(node_t u, node_t v,
                                                   node_t w) {
  bpath_turn_rule r;
  r.penalty = WEIGHT_MAX;
  r.u = u;
  r.v = v;
  r.w = w;
  return r;
}

static inline bpath_turn_rule bpath_turn_penalty(node_t u, node_t v, node_t w,
                                                 weight_t penalty) {
  bpath_turn_rule r;
  r.penalty = penalty;
  r.u = u;
  r.v = v;
  r.w = w;
  return r;
}

bpath_status bpath_turn_table_create(const bpath_turn_rule *rules, size_t len,
                                     weight_t u_turn_penalty,
                                     bpath_turn_table *out);
void bpath_turn_table_free(bpath_turn_table *tt);
weight_t bpath_turn_table_penalty(const bpath_turn_table *tt, node_t u,
                                  node_t v, node_t w);

// Arc-state point-to-point shortest path honoring turn restrictions & penalties
// directly over CSR arcs 0..m (supports P-loops, zero line-graph blowup).
bpath_status
bpath_shortest_path_with_turns_ws(bpath_workspace *ws, const bpath_graph *g,
                                  const bpath_turn_table *turns, node_t start,
                                  node_t goal, node_t *path_buf,
                                  node_t path_cap, bpath_path_result *out);

bpath_status bpath_shortest_path_with_turns(const bpath_graph *g,
                                            const bpath_turn_table *turns,
                                            node_t start, node_t goal,
                                            node_t *path_buf, node_t path_cap,
                                            bpath_path_result *out);

// ============================================================================
// v0.2 Continental Compact Mode (8 B/arc SWAR + 32-bit float distances)
// ============================================================================

typedef struct {
  uint32_t *offset; // size n + 1
  uint64_t *arcs;   // size m: ((w_u32 << 32) | v) or ((w_f32_bits << 32) | v)
  uint32_t n;
  uint32_t m;
  float max_w;
  uint32_t dial_ring_size;
  uint8_t all_int;
  uint8_t int_packed;
  uint8_t dial_ring_ok;
} bpath_compact_graph;

typedef struct {
  uint32_t v;
  uint32_t pr;
  uint32_t root;
  float d;
} bpath_compact_entry;

typedef struct {
  float dist;
  uint32_t path_len;
  int found;
} bpath_compact_path_result;

typedef struct bpath_compact_workspace bpath_compact_workspace;

bpath_status bpath_compact_graph_from_csr(const bpath_graph *g,
                                          bpath_compact_graph *out);
bpath_status bpath_compact_graph_from_arcs(uint32_t n, const uint32_t *src_u,
                                           const uint32_t *dst_v,
                                           const float *weights, uint32_t m,
                                           bpath_compact_graph *out);
void bpath_compact_graph_free(bpath_compact_graph *g);
size_t bpath_compact_graph_memory_bytes(const bpath_compact_graph *g);

bpath_compact_workspace *bpath_compact_workspace_create(void);
void bpath_compact_workspace_destroy(bpath_compact_workspace *ws);
int bpath_compact_sparse_node(const bpath_compact_workspace *ws, uint32_t v,
                              float *d_out, uint32_t *pr_out,
                              uint32_t *root_out);

bpath_status bpath_solve_compact(bpath_compact_workspace *ws,
                                 const bpath_compact_graph *g,
                                 const uint32_t *seeds, uint32_t len_seeds,
                                 float *dist_out, uint32_t *pr_out,
                                 bpath_result *res_out);

bpath_status bpath_sssp_compact(bpath_compact_workspace *ws,
                                const bpath_compact_graph *g, uint32_t src,
                                float *dist_out, uint32_t *pr_out,
                                bpath_result *res_out);

bpath_status bpath_driving_distance_compact(bpath_compact_workspace *ws,
                                            const bpath_compact_graph *g,
                                            const uint32_t *seeds,
                                            uint32_t len_seeds, float budget,
                                            bpath_compact_entry *out_buf,
                                            uint32_t out_cap, uint32_t *out_len,
                                            bpath_result *res_out);

bpath_status bpath_voronoi_compact(bpath_compact_workspace *ws,
                                   const bpath_compact_graph *g,
                                   const uint32_t *seeds, uint32_t len_seeds,
                                   float max_cost, bpath_compact_entry *out_buf,
                                   uint32_t out_cap, uint32_t *out_len,
                                   bpath_result *res_out);

bpath_status bpath_shortest_path_compact(bpath_compact_workspace *ws,
                                         const bpath_compact_graph *g,
                                         uint32_t start, uint32_t goal,
                                         uint32_t *path_buf, uint32_t path_cap,
                                         bpath_compact_path_result *out);

#ifdef __cplusplus
}
#endif

#endif // BPATH_H
