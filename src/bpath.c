// bpath.c -- Generalized Bounded Multi-Source Shortest Paths (bpath).
//
// Unifies four exact monotone priority-queue executors behind one contract:
//   * BPATH_EXEC_HEAP4   : 4-ary comparison heap (small n / tiny K)
//   * BPATH_EXEC_DIAL2   : two-level occupancy-bitmap circular ring
//   * BPATH_EXEC_RADIX16 : Base-16 IEEE-754 monotone Radix Heap (in-place
//                          single-pass compaction + bulk r_b0 ties)
//   * BPATH_EXEC_RADIX2  : Base-2 IEEE-754 monotone Radix Heap (65 L1-hot
//                          buckets for extreme exponential weight spreads)
//
// Both dense zero-copy output (bpath_solve_ws) and O(|E_B| + |V_B|) sublinear
// generation-stamped sparse output (bpath_query_sparse_ws) share the same
// specialized core so there is no drift between modes.

#include "../include/bpath.h"
#include "dmmsy_internal.h"

#include <assert.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define BP_DIAL_SCALE_DEFAULT 1000.0
#define BP_DIAL_RING_CAP (1u << 20)
#define BP_DIAL_MIN_RING 64u
#define BP_SMALL_N_CUTOFF 2048u
#define BP_SMALL_K_CUTOFF 64u
#define BP_RADIX2_N_CUTOFF 2000000u

typedef struct {
  node_t node;
  node_t next;
} BPathDialNode;

typedef struct {
  node_t v;
  uint64_t q;
} BPathSeedEnt;

typedef struct {
  uint64_t key;
  node_t v;
} BPathRadixEnt;

typedef struct {
  BPathRadixEnt *e;
  node_t len;
  node_t cap;
} BPathRadixBkt;

typedef struct {
  // 8-byte aligned pointers, 64-bit masks/keys, and doubles first to minimize
  // struct padding (verified by clang-analyzer-optin.performance.Padding).
  uint32_t *seed_stamp;
  uint32_t *tgt_stamp;
  uint32_t *sp_stamp;
  weight_t *sp_d;
  node_t *sp_pr;
  node_t *sp_root;
  weight_t *h_d;
  node_t *h_v;
  node_t *bucket_head;
  uint64_t *bucket_q;
  uint64_t *occ0;
  uint64_t *occ1;
  BPathDialNode *pushes;
  uint64_t cur_q;
  BPathSeedEnt *seed_buf;
  uint64_t r16_last;
  uint64_t r2_nonempty;
  uint64_t r2_last;
  const Edge *mw_edges;
  uint64_t mw_mean_bits;
  weight_t max_w;
  weight_t min_pos_w;
  uint64_t scale;
  weight_t *minw;

  BPathRadixBkt r16_b0;
  BPathRadixBkt r2_bkt[65];
  BPathRadixBkt r16_bkt[256];

  // 4-byte fields.
  node_t cap_n;
  node_t cap_m;
  uint32_t seed_gen;
  uint32_t tgt_gen;
  uint32_t sp_gen;
  node_t h_cap;
  node_t push_cap;
  node_t push_cnt;
  node_t free_head;
  node_t live;
  node_t ring_size;
  node_t ring_mask;
  node_t occ0_words;
  node_t occ1_words;
  node_t seed_cap;
  node_t mw_m;
  int all_int;
  node_t prep_ring_size;
  int ring_ok;
  int minw_valid;

  // 2-byte fields.
  uint16_t r16_gmask;
  uint16_t r16_dmask[16];
} BPathWS;

static void bpath_ws_free(void *p) {
  BPathWS *ws = (BPathWS *)p;
  if (ws == NULL)
    return;
  free(ws->seed_stamp);
  free(ws->tgt_stamp);
  free(ws->sp_stamp);
  free(ws->sp_d);
  free(ws->sp_pr);
  free(ws->sp_root);
  free(ws->h_d);
  free(ws->h_v);
  free(ws->bucket_head);
  free(ws->bucket_q);
  free(ws->occ0);
  free(ws->occ1);
  free(ws->pushes);
  free(ws->seed_buf);
  free(ws->r16_b0.e);
  for (int i = 0; i < 256; i++)
    free(ws->r16_bkt[i].e);
  for (int i = 0; i < 65; i++)
    free(ws->r2_bkt[i].e);
  free(ws->minw);
  free(ws);
}

static BPathWS *get_bpath_ws(dmmsy_workspace *owner, node_t n, node_t m) {
  BPathWS *ws = (BPathWS *)dmmsy_ws_get(owner, DMMSY_SLOT_BPATH);
  if (ws == NULL) {
    ws = (BPathWS *)xcalloc(1, sizeof(BPathWS));
    ws->cap_n = n;
    ws->cap_m = m;
    dmmsy_ws_put(owner, DMMSY_SLOT_BPATH, ws, bpath_ws_free);
    return ws;
  }
  if (n > ws->cap_n) {
    // Grow vertex-indexed buffers lazily; free existing arrays so ensure_*
    // reallocates them cleanly to the new capacity on demand.
    free(ws->seed_stamp);
    ws->seed_stamp = NULL;
    ws->seed_gen = 0;
    free(ws->tgt_stamp);
    ws->tgt_stamp = NULL;
    ws->tgt_gen = 0;
    free(ws->sp_stamp);
    ws->sp_stamp = NULL;
    free(ws->sp_d);
    ws->sp_d = NULL;
    free(ws->sp_pr);
    ws->sp_pr = NULL;
    free(ws->sp_root);
    ws->sp_root = NULL;
    ws->sp_gen = 0;
    free(ws->minw);
    ws->minw = NULL;
    ws->minw_valid = 0;
    ws->mw_edges = NULL;
    ws->cap_n = n;
  }
  if (m > ws->cap_m)
    ws->cap_m = m;
  return ws;
}

static void bpath_ensure_seed_stamp(BPathWS *ws) {
  if (ws->seed_stamp == NULL) {
    ws->seed_stamp = (uint32_t *)xcalloc(ws->cap_n, sizeof(uint32_t));
    ws->seed_gen = 0;
  }
  ws->seed_gen++;
  if (ws->seed_gen == 0) {
    memset(ws->seed_stamp, 0, sizeof(uint32_t) * (size_t)ws->cap_n);
    ws->seed_gen = 1;
  }
}

static void bpath_ensure_tgt_stamp(BPathWS *ws) {
  if (ws->tgt_stamp == NULL) {
    ws->tgt_stamp = (uint32_t *)xcalloc(ws->cap_n, sizeof(uint32_t));
    ws->tgt_gen = 0;
  }
  ws->tgt_gen++;
  if (ws->tgt_gen == 0) {
    memset(ws->tgt_stamp, 0, sizeof(uint32_t) * (size_t)ws->cap_n);
    ws->tgt_gen = 1;
  }
}

static void bpath_ensure_sparse(BPathWS *ws) {
  if (ws->sp_stamp == NULL) {
    ws->sp_stamp = (uint32_t *)xcalloc(ws->cap_n, sizeof(uint32_t));
    ws->sp_d = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)ws->cap_n);
    ws->sp_pr = (node_t *)xmalloc(sizeof(node_t) * (size_t)ws->cap_n);
    ws->sp_root = (node_t *)xmalloc(sizeof(node_t) * (size_t)ws->cap_n);
    ws->sp_gen = 0;
  }
  ws->sp_gen++;
  if (ws->sp_gen == 0) {
    memset(ws->sp_stamp, 0, sizeof(uint32_t) * (size_t)ws->cap_n);
    ws->sp_gen = 1;
  }
}

static void bpath_ensure_heap(BPathWS *ws, node_t need) {
  if (need <= ws->h_cap)
    return;
  node_t ncap = ws->h_cap ? ws->h_cap * 2 : 64;
  while (ncap < need)
    ncap *= 2;
  ws->h_d = (weight_t *)xrealloc(ws->h_d, sizeof(weight_t) * (size_t)ncap);
  ws->h_v = (node_t *)xrealloc(ws->h_v, sizeof(node_t) * (size_t)ncap);
  ws->h_cap = ncap;
}

static void bpath_ensure_dial(BPathWS *ws, node_t n, node_t m) {
  if (ws->bucket_head == NULL) {
    ws->bucket_head = (node_t *)xcalloc(BP_DIAL_RING_CAP, sizeof(node_t));
    ws->bucket_q = (uint64_t *)xcalloc(BP_DIAL_RING_CAP, sizeof(uint64_t));
    ws->occ0 = (uint64_t *)xcalloc(BP_DIAL_RING_CAP / 64u, sizeof(uint64_t));
    ws->occ1 =
        (uint64_t *)xcalloc(BP_DIAL_RING_CAP / 4096u + 1u, sizeof(uint64_t));
    ws->ring_size = 0;
  }
  node_t want = m + n + 16u;
  if (ws->push_cap < want) {
    ws->push_cap = want;
    ws->pushes = (BPathDialNode *)xrealloc(ws->pushes, sizeof(BPathDialNode) *
                                                           ((size_t)want + 1u));
  }
}

static void bpath_dial_set_ring(BPathWS *ws, node_t r) {
  if (ws->ring_size == r)
    return;
  ws->ring_size = r;
  ws->ring_mask = r - 1u;
  ws->occ0_words = r / 64u;
  ws->occ1_words = ws->occ0_words >= 64u ? ws->occ0_words / 64u : 1u;
  memset(ws->occ0, 0, sizeof(uint64_t) * (BP_DIAL_RING_CAP / 64u));
  memset(ws->occ1, 0, sizeof(uint64_t) * (BP_DIAL_RING_CAP / 4096u + 1u));
}

static void bpath_fill_minw(BPathWS *ws, const CSRGraph *g) {
  if (ws->minw == NULL)
    ws->minw = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)ws->cap_n);
  if (g->edges && g->offset) {
    for (node_t u = 0; u < g->n; u++) {
      weight_t mn = WEIGHT_MAX;
      for (node_t i = g->offset[u]; i < g->offset[u + 1]; i++) {
        weight_t w = g->edges[i].w;
        if (w < mn)
          mn = w;
      }
      ws->minw[u] = mn;
    }
  } else {
    for (node_t u = 0; u < g->n; u++)
      ws->minw[u] = WEIGHT_MAX;
  }
  ws->minw_valid = 1;
}

const char *bpath_status_str(bpath_status st) {
  switch (st) {
  case BPATH_OK:
    return "ok";
  case BPATH_ERR_NULL_GRAPH:
    return "graph pointer is NULL";
  case BPATH_ERR_NULL_OUT:
    return "output buffer is NULL";
  case BPATH_ERR_NULL_WORKSPACE:
    return "workspace pointer is NULL";
  case BPATH_ERR_NO_SEEDS:
    return "len_src is zero";
  case BPATH_ERR_NULL_SEEDS:
    return "src pointer is NULL";
  case BPATH_ERR_BAD_SOURCE:
    return "source vertex is outside [0, n)";
  case BPATH_ERR_DUPLICATE_SEEDS:
    return "src[] contains a repeated vertex";
  case BPATH_ERR_BAD_BUDGET:
    return "budget is NaN";
  case BPATH_ERR_BAD_TARGET:
    return "target vertex is outside [0, n)";
  case BPATH_ERR_NULL_TARGETS:
    return "targets pointer is NULL with len_targets > 0";
  case BPATH_ERR_TRUNCATED:
    return "output buffer capacity exceeded or ring window overflowed";
  default:
    return "unknown bpath status";
  }
}

const char *bpath_executor_str(uint8_t exec) {
  switch (exec) {
  case BPATH_EXEC_HEAP4:
    return "heap4";
  case BPATH_EXEC_DIAL2:
    return "dial2";
  case BPATH_EXEC_RADIX16:
    return "radix16";
  case BPATH_EXEC_RADIX2:
    return "radix2";
  default:
    return "unknown";
  }
}

void bpath_invalidate_graph_cache(void) {
  dmmsy_workspace *owner = dmmsy_ws_thread_or(NULL);
  BPathWS *ws = (BPathWS *)dmmsy_ws_get(owner, DMMSY_SLOT_BPATH);
  if (ws != NULL) {
    ws->mw_edges = NULL;
    ws->mw_m = 0;
    ws->mw_mean_bits = 0;
    ws->minw_valid = 0;
  }
}

bpath_status bpath_invalidate_graph_cache_ws(bpath_workspace *ws) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  BPathWS *b = (BPathWS *)dmmsy_ws_get(ws, DMMSY_SLOT_BPATH);
  if (b != NULL) {
    b->mw_edges = NULL;
    b->mw_m = 0;
    b->mw_mean_bits = 0;
    b->minw_valid = 0;
  }
  return BPATH_OK;
}

// ---- order bijection & helpers -------------------------------------------

static DMMSY_ALWAYS_INLINE uint64_t bpath_weight_to_ord64(weight_t x) {
#ifdef BPATH_WEIGHT_FLOAT
  if (x == (weight_t)0.0)
    x = (weight_t)0.0;
  uint32_t u = 0;
  memcpy(&u, &x, sizeof(u));
  uint32_t mask = (u & 0x80000000u) ? 0xFFFFFFFFu : 0x80000000u;
  return (uint64_t)(u ^ mask);
#else
  if (x == 0.0)
    x = 0.0;
  uint64_t u = 0;
  memcpy(&u, &x, sizeof(u));
  uint64_t mask = (u & 0x8000000000000000ull) ? 0xFFFFFFFFFFFFFFFFull
                                              : 0x8000000000000000ull;
  return u ^ mask;
#endif
}

static DMMSY_ALWAYS_INLINE int bpath_in_budget(weight_t x, weight_t budget,
                                               int bounded, int exclusive) {
  if (!bounded)
    return 1;
  return exclusive ? (x < budget) : (x <= budget);
}

static DMMSY_ALWAYS_INLINE int bpath_prune_skip(weight_t du, weight_t minw_u,
                                                weight_t budget, int bounded,
                                                int exclusive) {
  if (!bounded)
    return 0;
  if (minw_u == WEIGHT_MAX)
    return 1;
  weight_t lb = du + minw_u;
  return exclusive ? (lb >= budget) : (lb > budget);
}

static node_t bpath_ring_size_for(weight_t max_w, uint64_t scale) {
  double q = (double)max_w * (double)scale;
  if (!(q >= 0.0) || q >= (double)(BP_DIAL_RING_CAP - 1u))
    return 0;
  uint64_t need = (uint64_t)q + 2u;
  node_t r = BP_DIAL_MIN_RING;
  while (r < need)
    r <<= 1;
  return r;
}

static int bpath_label_quant_ok(weight_t x, uint64_t scale) {
  double q = (double)x * (double)scale + 0.5;
  return (q >= 0.0) && (q < 0x1p64);
}

static int bpath_ring_precision_ok(const BPathWS *ws, const CSRGraph *g,
                                   weight_t dmax, weight_t budget,
                                   int bounded) {
  weight_t reach = dmax + (weight_t)g->n * ws->max_w;
  if (bounded && budget < reach)
    reach = budget;
#ifdef BPATH_WEIGHT_FLOAT
  return ((double)reach * (double)ws->scale < 0x1p21);
#else
  return ((double)reach * (double)ws->scale < 0x1p50);
#endif
}

static void bpath_prepare(BPathWS *ws, const CSRGraph *g, int need_prune) {
  uint64_t mean_bits = 0;
  memcpy(&mean_bits, &g->mean_weight, sizeof(g->mean_weight));
  if (ws->mw_edges == g->edges && ws->mw_m == g->m &&
      ws->mw_mean_bits == mean_bits) {
    if (need_prune && !ws->minw_valid)
      bpath_fill_minw(ws, g);
    return;
  }

  weight_t mw = 0.0;
  weight_t mp = WEIGHT_MAX;
  int all_int = 1;

  if (need_prune) {
    if (ws->minw == NULL)
      ws->minw = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)ws->cap_n);
    if (g->edges && g->offset) {
      for (node_t u = 0; u < g->n; u++) {
        weight_t mn = WEIGHT_MAX;
        for (node_t i = g->offset[u]; i < g->offset[u + 1]; i++) {
          weight_t w = g->edges[i].w;
          if (w > mw)
            mw = w;
          if (w > (weight_t)0.0 && w < mp)
            mp = w;
          if (w < mn)
            mn = w;
          if (all_int && floor((double)w) != (double)w)
            all_int = 0;
        }
        ws->minw[u] = mn;
      }
    } else {
      for (node_t u = 0; u < g->n; u++)
        ws->minw[u] = WEIGHT_MAX;
    }
    ws->minw_valid = 1;
  } else {
    if (g->edges && g->m > 0) {
      const Edge *edges = g->edges;
      node_t m = g->m;
      for (node_t i = 0; i < m; i++) {
        weight_t w = edges[i].w;
        if (w > mw)
          mw = w;
        if (w > (weight_t)0.0 && w < mp)
          mp = w;
        if (all_int && floor((double)w) != (double)w)
          all_int = 0;
      }
    }
    ws->minw_valid = 0;
  }

  ws->max_w = mw;
  ws->min_pos_w = mp;
  ws->all_int = all_int;
  ws->mw_edges = g->edges;
  ws->mw_m = g->m;
  ws->mw_mean_bits = mean_bits;

  // For exact integral weights that fit directly in the ring, scale = 1 gives
  // an exact bijection (zero rounding, zero within-bucket ties of distinct
  // distances). Otherwise use the largest safe scale capped to ~n buckets.
  uint64_t scale;
  node_t r;
  if (all_int && bpath_ring_size_for(mw, 1u) != 0) {
    scale = 1u;
    r = bpath_ring_size_for(mw, 1u);
  } else {
    scale = (uint64_t)BP_DIAL_SCALE_DEFAULT;
    r = bpath_ring_size_for(mw, scale);
    if (r != 0) {
      node_t rn = BP_DIAL_MIN_RING;
      while (rn < (uint64_t)g->n + 1u && rn < BP_DIAL_RING_CAP)
        rn <<= 1;
      if (rn < r) {
        uint64_t s = 1u;
        if (mw > (weight_t)0.0) {
          double cap = ((double)rn - 2.0) / (double)mw;
          s = (cap > 1.0) ? (uint64_t)cap : 1u;
        }
        if (s < scale) {
          scale = s;
          r = bpath_ring_size_for(mw, scale);
        }
      }
    }
    while (r == 0 && scale > 1u) {
      scale /= 2u;
      r = bpath_ring_size_for(mw, scale);
    }
  }

  if (r == 0 || (mw > (weight_t)0.0 && (double)mw * (double)scale < 1.0)) {
    ws->ring_ok = 0;
    ws->scale = 1u;
    ws->prep_ring_size = 0;
  } else {
    ws->ring_ok = 1;
    ws->scale = scale;
    ws->prep_ring_size = r;
  }
}

// ---- shared dense/sparse state accessors ---------------------------------

typedef struct {
  weight_t *d;
  node_t *pr;
  node_t *root;
  uint32_t *stamp;
  uint32_t gen;
  bpath_entry *out_buf;
  node_t out_cap;
  node_t out_cnt;
  int out_overflow;
  node_t settled_cnt;
  weight_t last_settled;
  int early_stopped;
  int window_overflow;
  node_t remaining_targets;
  int stop_any_target;
  int has_targets;
  node_t max_settled;
  weight_t budget;
  int bounded;
  int exclusive;
  int prune;
} BPathCtx;

static DMMSY_ALWAYS_INLINE weight_t ctx_get_d(const BPathCtx *ctx, node_t v,
                                              int is_sparse) {
  if (is_sparse)
    return (ctx->stamp[v] == ctx->gen) ? ctx->d[v] : WEIGHT_MAX;
  return ctx->d[v];
}

static DMMSY_ALWAYS_INLINE void ctx_set_state(BPathCtx *ctx, node_t v,
                                              weight_t nd, node_t p, node_t rt,
                                              int is_sparse, int has_root) {
  if (is_sparse)
    ctx->stamp[v] = ctx->gen;
  ctx->d[v] = nd;
  if (ctx->pr != NULL)
    ctx->pr[v] = p;
  if (has_root)
    ctx->root[v] = rt;
}

static DMMSY_ALWAYS_INLINE int ctx_on_settle(BPathWS *ws, BPathCtx *ctx,
                                             node_t u, weight_t du,
                                             int is_sparse, int has_stop) {
  ctx->settled_cnt++;
  ctx->last_settled = du;
  if (is_sparse && ctx->out_buf != NULL) {
    if (ctx->out_cnt < ctx->out_cap) {
      bpath_entry *e = &ctx->out_buf[ctx->out_cnt++];
      e->v = u;
      e->pr = ctx->pr[u];
      e->root = ctx->root[u];
      e->d = du;
    } else {
      ctx->out_overflow = 1;
    }
  }
  if (has_stop) {
    if (ctx->has_targets && ws->tgt_stamp[u] == ws->tgt_gen) {
      ws->tgt_stamp[u] = 0;
      ctx->remaining_targets--;
      if (ctx->stop_any_target || ctx->remaining_targets == 0) {
        ctx->early_stopped = 1;
        return 1;
      }
    }
    if (ctx->max_settled > 0 && ctx->settled_cnt >= ctx->max_settled) {
      ctx->early_stopped = 1;
      return 1;
    }
  }
  return 0;
}

// ---- Executor 0: 4-ary heap ----------------------------------------------

static DMMSY_ALWAYS_INLINE void bp_heap_push(BPathWS *ws, node_t *hlen,
                                             weight_t dist, node_t v) {
  node_t sz = *hlen;
  if (sz == ws->h_cap)
    bpath_ensure_heap(ws, sz + 1u);
  weight_t *hd = ws->h_d;
  node_t *hv = ws->h_v;
  node_t i = sz++;
  while (i > 0) {
    node_t p = (i - 1u) >> 2;
    if (hd[p] <= dist)
      break;
    hd[i] = hd[p];
    hv[i] = hv[p];
    i = p;
  }
  hd[i] = dist;
  hv[i] = v;
  *hlen = sz;
}

static DMMSY_ALWAYS_INLINE void bp_heap_pop(BPathWS *ws, node_t *hlen,
                                            weight_t *out_d, node_t *out_v) {
  weight_t *hd = ws->h_d;
  node_t *hv = ws->h_v;
  *out_d = hd[0];
  *out_v = hv[0];
  node_t sz = --(*hlen);
  if (sz == 0)
    return;
  weight_t ld = hd[sz];
  node_t lv = hv[sz];
  node_t i = 0;
  for (;;) {
    node_t c = (i << 2) + 1u;
    if (c >= sz)
      break;
    node_t best = c;
    weight_t bd = hd[c];
    node_t end = c + 4u;
    if (end > sz)
      end = sz;
    for (node_t j = c + 1u; j < end; j++) {
      if (hd[j] < bd) {
        bd = hd[j];
        best = j;
      }
    }
    if (ld <= bd)
      break;
    hd[i] = bd;
    hv[i] = hv[best];
    i = best;
  }
  hd[i] = ld;
  hv[i] = lv;
}

static DMMSY_ALWAYS_INLINE void run_heap4_impl(BPathWS *ws, const CSRGraph *g,
                                               const node_t *src,
                                               node_t len_src, BPathCtx *ctx,
                                               int is_sparse, int has_root,
                                               int has_stop) {
  bpath_ensure_heap(ws, len_src + 64u);
  node_t hlen = 0;
  const node_t *offset = g->offset;
  const Edge *edges = g->edges;
  const weight_t budget = ctx->budget;
  const int bounded = ctx->bounded;
  const int exclusive = ctx->exclusive;
  const int prune = ctx->prune;

  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    weight_t ds = ctx_get_d(ctx, s, is_sparse);
    if (ds == WEIGHT_MAX || !bpath_in_budget(ds, budget, bounded, exclusive))
      continue;
    bp_heap_push(ws, &hlen, ds, s);
  }

  while (hlen > 0) {
    weight_t du;
    node_t u;
    bp_heap_pop(ws, &hlen, &du, &u);
    if (du != ctx_get_d(ctx, u, is_sparse))
      continue;
    if (ctx_on_settle(ws, ctx, u, du, is_sparse, has_stop))
      break;
    if (prune && bpath_prune_skip(du, ws->minw[u], budget, bounded, exclusive))
      continue;
    node_t rt_u = has_root ? ctx->root[u] : NODE_MAX;
    node_t u_end = offset[u + 1];
    for (node_t i = offset[u]; i < u_end; i++) {
      node_t v = edges[i].v;
      weight_t nd = du + edges[i].w;
      if (nd < ctx_get_d(ctx, v, is_sparse) &&
          bpath_in_budget(nd, budget, bounded, exclusive)) {
        ctx_set_state(ctx, v, nd, u, rt_u, is_sparse, has_root);
        bp_heap_push(ws, &hlen, nd, v);
      }
    }
  }
}

// ---- Executor 1: Two-level occupancy-bitmap Dial ring --------------------

static int cmp_bp_seed(const void *a, const void *b) {
  uint64_t qa = ((const BPathSeedEnt *)a)->q;
  uint64_t qb = ((const BPathSeedEnt *)b)->q;
  return (qa > qb) - (qa < qb);
}

static DMMSY_ALWAYS_INLINE node_t bp_dial_next_occ(const BPathWS *ws,
                                                   node_t b) {
  const uint32_t bit = b & 63u;
  uint64_t w0 = ws->occ0[b >> 6];
  if (bit < 63u)
    w0 &= ~((2ull << bit) - 1u);
  else
    w0 = 0;
  if (w0)
    return ((b >> 6) << 6) | (uint32_t)dmmsy_ctz64(w0);

  const uint32_t w1 = (b >> 6) >> 6;
  const uint32_t b1 = (b >> 6) & 63u;
  const node_t nw0m = ws->occ0_words - 1u;
  const node_t nw1m = ws->occ1_words - 1u;
  for (uint32_t turn = 0; turn <= ws->occ1_words; turn++) {
    uint32_t j = (w1 + turn) & (uint32_t)nw1m;
    uint64_t s = ws->occ1[j];
    if (turn == 0) {
      if (b1 < 63u)
        s &= ~((2ull << b1) - 1u);
      else
        s = 0;
    }
    if (s) {
      uint32_t wi =
          (((uint32_t)j << 6) + (uint32_t)dmmsy_ctz64(s)) & (uint32_t)nw0m;
      uint64_t ww = ws->occ0[wi];
      if (ww)
        return (wi << 6) | (uint32_t)dmmsy_ctz64(ww);
    }
  }
  return NODE_MAX;
}

static DMMSY_ALWAYS_INLINE void bp_dial_push(BPathWS *ws, BPathCtx *ctx,
                                             node_t v, uint64_t q) {
  if (q < ws->cur_q || q - ws->cur_q > (uint64_t)ws->ring_mask) {
    ctx->window_overflow = 1;
    return;
  }
  node_t b = (node_t)(q & ws->ring_mask);
  node_t idx;
  if (ws->free_head != 0) {
    idx = ws->free_head;
    ws->free_head = ws->pushes[idx].next;
  } else {
    if (ws->push_cnt >= ws->push_cap) {
      ws->push_cap *= 2u;
      ws->pushes = (BPathDialNode *)xrealloc(
          ws->pushes, sizeof(BPathDialNode) * ((size_t)ws->push_cap + 1u));
    }
    idx = ws->push_cnt++;
  }
  ws->pushes[idx].node = v;
  node_t prev = ws->bucket_head[b];
  ws->pushes[idx].next = prev;
  if (prev == 0) {
    ws->bucket_q[b] = q;
    ws->occ0[b >> 6] |= (1ull << (b & 63u));
    ws->occ1[(b >> 6) >> 6] |= (1ull << ((b >> 6) & 63u));
  }
  ws->bucket_head[b] = idx;
  ws->live++;
}

// O(remaining occupied buckets) cleanup after an early stop so the next call
// sees an empty ring without paying an O(R) memset.
static void bp_dial_cleanup(BPathWS *ws) {
  for (node_t j = 0; j < ws->occ1_words; j++) {
    uint64_t s = ws->occ1[j];
    while (s) {
      uint32_t b1 = dmmsy_ctz64(s);
      s &= s - 1u;
      node_t wi = (j << 6) | b1;
      uint64_t w = ws->occ0[wi];
      while (w) {
        uint32_t b0 = dmmsy_ctz64(w);
        w &= w - 1u;
        ws->bucket_head[(wi << 6) | b0] = 0;
      }
      ws->occ0[wi] = 0;
    }
    ws->occ1[j] = 0;
  }
  ws->live = 0;
  ws->free_head = 0;
  ws->push_cnt = 1;
}

static DMMSY_ALWAYS_INLINE void run_dial2_impl(BPathWS *ws, const CSRGraph *g,
                                               const node_t *src,
                                               node_t len_src, BPathCtx *ctx,
                                               int is_sparse, int has_root,
                                               int has_stop) {
  bpath_ensure_dial(ws, g->n, g->m);
  bpath_dial_set_ring(ws, ws->prep_ring_size);

  const uint64_t scale = ws->scale;
  const node_t mask = ws->ring_mask;
  const node_t *offset = g->offset;
  const Edge *edges = g->edges;
  const weight_t budget = ctx->budget;
  const int bounded = ctx->bounded;
  const int exclusive = ctx->exclusive;
  const int prune = ctx->prune;

  ws->push_cnt = 1;
  ws->free_head = 0;
  ws->live = 0;

  if (len_src > ws->seed_cap) {
    ws->seed_cap = len_src;
    ws->seed_buf = (BPathSeedEnt *)xrealloc(ws->seed_buf, sizeof(BPathSeedEnt) *
                                                              (size_t)len_src);
  }
  BPathSeedEnt *se = ws->seed_buf;
  node_t ns = 0;
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    weight_t ds = ctx_get_d(ctx, s, is_sparse);
    if (ds == WEIGHT_MAX || !bpath_in_budget(ds, budget, bounded, exclusive))
      continue;
    se[ns].v = s;
    se[ns].q = (uint64_t)((double)ds * (double)scale + 0.5);
    ns++;
  }
  if (ns == 0)
    return;
  if (ns > 1)
    qsort(se, (size_t)ns, sizeof(BPathSeedEnt), cmp_bp_seed);

  uint64_t cur = se[0].q;
  ws->cur_q = cur;
  node_t si = 0;
  while (si < ns && se[si].q == cur) {
    bp_dial_push(ws, ctx, se[si].v, cur);
    si++;
  }

  int stopped = 0;
  for (;;) {
    node_t b = (node_t)(cur & mask);
    node_t *head = ws->bucket_head + b;
    while (*head != 0) {
      node_t p = *head;
      node_t u = ws->pushes[p].node;
      *head = ws->pushes[p].next;
      ws->pushes[p].next = ws->free_head;
      ws->free_head = p;
      ws->live--;

      weight_t du = ctx_get_d(ctx, u, is_sparse);
      uint64_t q = (uint64_t)((double)du * (double)scale + 0.5);
      if (q != cur)
        continue;

      if (ctx_on_settle(ws, ctx, u, du, is_sparse, has_stop)) {
        stopped = 1;
        break;
      }
      if (prune &&
          bpath_prune_skip(du, ws->minw[u], budget, bounded, exclusive))
        continue;
      node_t rt_u = has_root ? ctx->root[u] : NODE_MAX;
      node_t u_end = offset[u + 1];
      for (node_t i = offset[u]; i < u_end; i++) {
        node_t v = edges[i].v;
        weight_t nd = du + edges[i].w;
        if (nd < ctx_get_d(ctx, v, is_sparse) &&
            bpath_in_budget(nd, budget, bounded, exclusive)) {
          ctx_set_state(ctx, v, nd, u, rt_u, is_sparse, has_root);
          bp_dial_push(ws, ctx, v,
                       (uint64_t)((double)nd * (double)scale + 0.5));
          if (ctx->window_overflow) {
            stopped = 1;
            break;
          }
        }
      }
      if (stopped)
        break;
    }

    if (stopped) {
      bp_dial_cleanup(ws);
      return;
    }

    ws->occ0[b >> 6] &= ~(1ull << (b & 63u));
    if (ws->occ0[b >> 6] == 0)
      ws->occ1[(b >> 6) >> 6] &= ~(1ull << ((b >> 6) & 63u));

    if (ws->live == 0 && si >= ns)
      break;

    node_t nb = bp_dial_next_occ(ws, b);
    uint64_t nq = (nb != NODE_MAX) ? ws->bucket_q[nb] : UINT64_MAX;
    if (si < ns && se[si].q < nq)
      nq = se[si].q;
    if (nq == UINT64_MAX)
      break;
    cur = nq;
    ws->cur_q = cur;
    while (si < ns && se[si].q <= cur) {
      bp_dial_push(ws, ctx, se[si].v, se[si].q);
      si++;
    }
  }
}

// ---- Executor 2: Base-16 IEEE-754 monotone Radix Heap --------------------

static DMMSY_ALWAYS_INLINE void bp_rbkt_push(BPathRadixBkt *bk, uint64_t key,
                                             node_t v) {
  if (bk->len == bk->cap) {
    node_t ncap = bk->cap ? bk->cap * 2u : 16u;
    bk->e =
        (BPathRadixEnt *)xrealloc(bk->e, sizeof(BPathRadixEnt) * (size_t)ncap);
    bk->cap = ncap;
  }
  bk->e[bk->len].key = key;
  bk->e[bk->len].v = v;
  bk->len++;
}

static DMMSY_ALWAYS_INLINE void bp_rbkt_reserve(BPathRadixBkt *bk, node_t add) {
  node_t need = bk->len + add;
  if (need <= bk->cap)
    return;
  node_t ncap = bk->cap ? bk->cap * 2u : 16u;
  while (ncap < need)
    ncap *= 2u;
  bk->e =
      (BPathRadixEnt *)xrealloc(bk->e, sizeof(BPathRadixEnt) * (size_t)ncap);
  bk->cap = ncap;
}

static DMMSY_ALWAYS_INLINE void bp_r16_push(BPathWS *ws, uint64_t key,
                                            node_t v) {
  assert(key >= ws->r16_last && "radix16 monotonicity violated");
  if (key == ws->r16_last) {
    bp_rbkt_push(&ws->r16_b0, key, v);
    return;
  }
  uint32_t g = dmmsy_bsr64(key ^ ws->r16_last) >> 2;
  uint32_t dig = (uint32_t)((key >> (g << 2)) & 15u);
  assert(g < 16u && dig > 0u && dig < 16u);
  bp_rbkt_push(&ws->r16_bkt[(g << 4) | dig], key, v);
  ws->r16_dmask[g] |= (uint16_t)(1u << dig);
  ws->r16_gmask |= (uint16_t)(1u << g);
}

static void bp_r16_clear(BPathWS *ws) {
  ws->r16_b0.len = 0;
  for (uint32_t gm = ws->r16_gmask; gm; gm &= gm - 1u) {
    uint32_t gi = dmmsy_ctz64((uint64_t)gm);
    for (uint32_t dm = ws->r16_dmask[gi]; dm; dm &= dm - 1u) {
      uint32_t di = dmmsy_ctz64((uint64_t)dm);
      ws->r16_bkt[(gi << 4) | di].len = 0;
    }
    ws->r16_dmask[gi] = 0;
  }
  ws->r16_gmask = 0;
  ws->r16_last = 0ull;
}

static DMMSY_ALWAYS_INLINE void run_radix16_impl(BPathWS *ws, const CSRGraph *g,
                                                 const node_t *src,
                                                 node_t len_src, BPathCtx *ctx,
                                                 int is_sparse, int has_root,
                                                 int has_stop) {
  const node_t *offset = g->offset;
  const Edge *edges = g->edges;
  const weight_t budget = ctx->budget;
  const int bounded = ctx->bounded;
  const int exclusive = ctx->exclusive;
  const int prune = ctx->prune;

  bp_r16_clear(ws);
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    weight_t ds = ctx_get_d(ctx, s, is_sparse);
    if (ds == WEIGHT_MAX || !bpath_in_budget(ds, budget, bounded, exclusive))
      continue;
    bp_r16_push(ws, bpath_weight_to_ord64(ds), s);
  }

  for (;;) {
    node_t u;
    weight_t du;
    if (ws->r16_b0.len > 0) {
      BPathRadixEnt top = ws->r16_b0.e[--ws->r16_b0.len];
      u = top.v;
      du = ctx_get_d(ctx, u, is_sparse);
      if (top.key != bpath_weight_to_ord64(du))
        continue;
    } else {
      if (ws->r16_gmask == 0)
        break;
      uint32_t gi = dmmsy_ctz64((uint64_t)ws->r16_gmask);
      uint32_t di = dmmsy_ctz64((uint64_t)ws->r16_dmask[gi]);
      ws->r16_dmask[gi] &= (uint16_t)~(1u << di);
      if (ws->r16_dmask[gi] == 0)
        ws->r16_gmask &= (uint16_t)~(1u << gi);

      BPathRadixBkt *bk = &ws->r16_bkt[(gi << 4) | di];
      node_t len = bk->len;
      if (len == 1u) {
        BPathRadixEnt only = bk->e[0];
        bk->len = 0;
        u = only.v;
        du = ctx_get_d(ctx, u, is_sparse);
        if (only.key != bpath_weight_to_ord64(du))
          continue;
        ws->r16_last = only.key;
      } else {
        uint64_t min_k = UINT64_MAX;
        uint64_t max_k = 0ull;
        weight_t min_du = WEIGHT_MAX;
        node_t min_idx = 0;
        node_t live = 0;
        for (node_t i = 0; i < len; i++) {
          uint64_t k = bk->e[i].key;
          node_t v = bk->e[i].v;
          weight_t dv = ctx_get_d(ctx, v, is_sparse);
          if (k != bpath_weight_to_ord64(dv))
            continue;
          bk->e[live].key = k;
          bk->e[live].v = v;
          if (live == 0 || k < min_k) {
            min_k = k;
            min_du = dv;
            min_idx = live;
          }
          if (live == 0 || k > max_k)
            max_k = k;
          live++;
        }
        bk->len = 0;
        if (live == 0)
          continue;
        ws->r16_last = min_k;
        u = bk->e[min_idx].v;
        du = min_du;
        if (live > 1u) {
          bk->e[min_idx] = bk->e[live - 1u];
          node_t rem = live - 1u;
          if (min_k == max_k) {
            bp_rbkt_reserve(&ws->r16_b0, rem);
            memcpy(ws->r16_b0.e + ws->r16_b0.len, bk->e,
                   sizeof(BPathRadixEnt) * (size_t)rem);
            ws->r16_b0.len += rem;
          } else {
            for (node_t i = 0; i < rem; i++)
              bp_r16_push(ws, bk->e[i].key, bk->e[i].v);
          }
        }
      }
    }

    if (ctx_on_settle(ws, ctx, u, du, is_sparse, has_stop)) {
      bp_r16_clear(ws);
      return;
    }
    if (prune && bpath_prune_skip(du, ws->minw[u], budget, bounded, exclusive))
      continue;
    node_t rt_u = has_root ? ctx->root[u] : NODE_MAX;
    node_t u_end = offset[u + 1];
    for (node_t i = offset[u]; i < u_end; i++) {
      node_t v = edges[i].v;
      weight_t nd = du + edges[i].w;
      if (nd < ctx_get_d(ctx, v, is_sparse) &&
          bpath_in_budget(nd, budget, bounded, exclusive)) {
        ctx_set_state(ctx, v, nd, u, rt_u, is_sparse, has_root);
        bp_r16_push(ws, bpath_weight_to_ord64(nd), v);
      }
    }
  }
}

// ---- Executor 3: Base-2 IEEE-754 monotone Radix Heap ---------------------
// 65 compact bucket headers fit in ~1 KiB of L1 cache, preventing L1/L2
// thrashing on graphs with 10^7 nodes and 15+ decades of weight spread.

static DMMSY_ALWAYS_INLINE void bp_r2_push(BPathWS *ws, uint64_t key,
                                           node_t v) {
  assert(key >= ws->r2_last && "radix2 monotonicity violated");
  if (key == ws->r2_last) {
    bp_rbkt_push(&ws->r2_bkt[0], key, v);
    return;
  }
  uint32_t b = dmmsy_bsr64(key ^ ws->r2_last) + 1u;
  assert(b >= 1u && b <= 64u);
  bp_rbkt_push(&ws->r2_bkt[b], key, v);
  ws->r2_nonempty |= (1ull << (b - 1u));
}

static void bp_r2_clear(BPathWS *ws) {
  ws->r2_bkt[0].len = 0;
  for (uint64_t m = ws->r2_nonempty; m; m &= m - 1u) {
    uint32_t b = dmmsy_ctz64(m) + 1u;
    ws->r2_bkt[b].len = 0;
  }
  ws->r2_nonempty = 0ull;
  ws->r2_last = 0ull;
}

static DMMSY_ALWAYS_INLINE void run_radix2_impl(BPathWS *ws, const CSRGraph *g,
                                                const node_t *src,
                                                node_t len_src, BPathCtx *ctx,
                                                int is_sparse, int has_root,
                                                int has_stop) {
  const node_t *offset = g->offset;
  const Edge *edges = g->edges;
  const weight_t budget = ctx->budget;
  const int bounded = ctx->bounded;
  const int exclusive = ctx->exclusive;
  const int prune = ctx->prune;

  bp_r2_clear(ws);
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    weight_t ds = ctx_get_d(ctx, s, is_sparse);
    if (ds == WEIGHT_MAX || !bpath_in_budget(ds, budget, bounded, exclusive))
      continue;
    bp_r2_push(ws, bpath_weight_to_ord64(ds), s);
  }

  for (;;) {
    node_t u;
    weight_t du;
    if (ws->r2_bkt[0].len > 0) {
      BPathRadixEnt top = ws->r2_bkt[0].e[--ws->r2_bkt[0].len];
      u = top.v;
      du = ctx_get_d(ctx, u, is_sparse);
      if (top.key != bpath_weight_to_ord64(du))
        continue;
    } else {
      if (ws->r2_nonempty == 0ull)
        break;
      uint32_t bit = dmmsy_ctz64(ws->r2_nonempty);
      ws->r2_nonempty &= ws->r2_nonempty - 1u;
      BPathRadixBkt *bk = &ws->r2_bkt[bit + 1u];
      node_t len = bk->len;
      if (len == 1u) {
        BPathRadixEnt only = bk->e[0];
        bk->len = 0;
        u = only.v;
        du = ctx_get_d(ctx, u, is_sparse);
        if (only.key != bpath_weight_to_ord64(du))
          continue;
        ws->r2_last = only.key;
      } else {
        uint64_t min_k = UINT64_MAX;
        uint64_t max_k = 0ull;
        weight_t min_du = WEIGHT_MAX;
        node_t min_idx = 0;
        node_t live = 0;
        for (node_t i = 0; i < len; i++) {
          uint64_t k = bk->e[i].key;
          node_t v = bk->e[i].v;
          weight_t dv = ctx_get_d(ctx, v, is_sparse);
          if (k != bpath_weight_to_ord64(dv))
            continue;
          bk->e[live].key = k;
          bk->e[live].v = v;
          if (live == 0 || k < min_k) {
            min_k = k;
            min_du = dv;
            min_idx = live;
          }
          if (live == 0 || k > max_k)
            max_k = k;
          live++;
        }
        bk->len = 0;
        if (live == 0)
          continue;
        ws->r2_last = min_k;
        u = bk->e[min_idx].v;
        du = min_du;
        if (live > 1u) {
          bk->e[min_idx] = bk->e[live - 1u];
          node_t rem = live - 1u;
          if (min_k == max_k) {
            bp_rbkt_reserve(&ws->r2_bkt[0], rem);
            memcpy(ws->r2_bkt[0].e + ws->r2_bkt[0].len, bk->e,
                   sizeof(BPathRadixEnt) * (size_t)rem);
            ws->r2_bkt[0].len += rem;
          } else {
            for (node_t i = 0; i < rem; i++)
              bp_r2_push(ws, bk->e[i].key, bk->e[i].v);
          }
        }
      }
    }

    if (ctx_on_settle(ws, ctx, u, du, is_sparse, has_stop)) {
      bp_r2_clear(ws);
      return;
    }
    if (prune && bpath_prune_skip(du, ws->minw[u], budget, bounded, exclusive))
      continue;
    node_t rt_u = has_root ? ctx->root[u] : NODE_MAX;
    node_t u_end = offset[u + 1];
    for (node_t i = offset[u]; i < u_end; i++) {
      node_t v = edges[i].v;
      weight_t nd = du + edges[i].w;
      if (nd < ctx_get_d(ctx, v, is_sparse) &&
          bpath_in_budget(nd, budget, bounded, exclusive)) {
        ctx_set_state(ctx, v, nd, u, rt_u, is_sparse, has_root);
        bp_r2_push(ws, bpath_weight_to_ord64(nd), v);
      }
    }
  }
}

// ---- Adaptive executor selection -----------------------------------------

static uint8_t bpath_select_executor(const BPathWS *ws, const CSRGraph *g,
                                     const weight_t *seed_d, node_t len_src,
                                     const bpath_opts *opts, int is_sparse,
                                     int has_stop) {
  const uint32_t fl = opts->flags;
  const int bounded = (opts->budget < BPATH_UNBOUNDED);

  // Inspect caller seed labels for Dial compatibility.
  int dial_seeds_ok = ws->ring_ok;
  int all_seeds_int = 1;
  weight_t dmax = 0.0;
  if (seed_d != NULL) {
    for (node_t i = 0; i < len_src; i++) {
      weight_t sd = seed_d[i];
      if (sd == WEIGHT_MAX)
        continue;
      if (isnan(sd) || sd < (weight_t)0.0) {
        dial_seeds_ok = 0;
        all_seeds_int = 0;
        break;
      }
      if (floor((double)sd) != (double)sd)
        all_seeds_int = 0;
      if (dial_seeds_ok && !bpath_label_quant_ok(sd, ws->scale))
        dial_seeds_ok = 0;
      if (sd > dmax)
        dmax = sd;
    }
  }
  if (dial_seeds_ok &&
      !bpath_ring_precision_ok(ws, g, dmax, opts->budget, bounded))
    dial_seeds_ok = 0;

  // Exact single-pop monotonicity on Dial requires scale == 1 and exact
  // integral labels so two distinct distances never share a bucket.
  int dial_exact_order =
      (dial_seeds_ok && ws->all_int && all_seeds_int && ws->scale == 1u);

  if (fl & BPATH_FORCE_HEAP)
    return BPATH_EXEC_HEAP4;
  if (fl & BPATH_FORCE_RADIX2)
    return BPATH_EXEC_RADIX2;
  if (fl & BPATH_FORCE_RADIX16)
    return BPATH_EXEC_RADIX16;
  if (fl & BPATH_FORCE_DIAL) {
    if (dial_seeds_ok && (!is_sparse && !has_stop ? 1 : dial_exact_order))
      return BPATH_EXEC_DIAL2;
    return BPATH_EXEC_RADIX16;
  }

  // Tiny cardinality cap: 4-ary heap has minimal setup overhead.
  if (opts->max_settled > 0 && opts->max_settled <= BP_SMALL_K_CUTOFF)
    return BPATH_EXEC_HEAP4;

  // Sparse or early-stopped queries require strict monotone single-pop order.
  if (is_sparse || has_stop) {
    if (dial_exact_order && g->n > 256u)
      return BPATH_EXEC_DIAL2;
    if (g->n <= BP_SMALL_N_CUTOFF)
      return BPATH_EXEC_HEAP4;
    if (g->n >= BP_RADIX2_N_CUTOFF && ws->min_pos_w > (weight_t)0.0 &&
        (double)ws->max_w / (double)ws->min_pos_w >= 1e6)
      return BPATH_EXEC_RADIX2;
    return BPATH_EXEC_RADIX16;
  }

  // Dense full-budget / unbounded queries:
  // 1. Exact integer ring wins from small n up to 10M+.
  if (dial_exact_order)
    return BPATH_EXEC_DIAL2;

  // 2. Tiny graphs on continuous/real weights: 4-ary heap avoids setup cost.
  if (g->n <= BP_SMALL_N_CUTOFF)
    return BPATH_EXEC_HEAP4;

  // 3. Moderate-spread uniform reals that fit the ring safely: Dial2 wins
  //    2.5-3.7x against 4-ary heap Dijkstra. Use max_w / mean_weight (rather
  //    than min_pos_w, which is noisy from a single small uniform draw).
  if (dial_seeds_ok && (ws->max_w == (weight_t)0.0 ||
                        (g->mean_weight > (weight_t)0.0 &&
                         (double)ws->max_w / (double)g->mean_weight <= 1e4)))
    return BPATH_EXEC_DIAL2;

  // 4. Ultra-wide exponential spread at large n: Base-2 Radix keeps all 65
  //    buckets L1-resident.
  if (g->n >= BP_RADIX2_N_CUTOFF && ws->min_pos_w > (weight_t)0.0 &&
      (double)ws->max_w / (double)ws->min_pos_w >= 1e6)
    return BPATH_EXEC_RADIX2;

  // 5. General fallback: Base-16 IEEE-754 monotone Radix Heap.
  return BPATH_EXEC_RADIX16;
}

static void bpath_dispatch(BPathWS *ws, const CSRGraph *g, const node_t *src,
                           node_t len_src, BPathCtx *ctx, uint8_t exec,
                           int is_sparse, int has_root, int has_stop) {
  if (!is_sparse && !has_root && !has_stop) {
    // Hot dense path (e.g. SSSP or unbounded/budgeted multi-source without
    // root_out/targets/K): compile-time constants strip all extra checks.
    switch (exec) {
    case BPATH_EXEC_HEAP4:
      run_heap4_impl(ws, g, src, len_src, ctx, 0, 0, 0);
      return;
    case BPATH_EXEC_DIAL2:
      run_dial2_impl(ws, g, src, len_src, ctx, 0, 0, 0);
      return;
    case BPATH_EXEC_RADIX2:
      run_radix2_impl(ws, g, src, len_src, ctx, 0, 0, 0);
      return;
    default:
      run_radix16_impl(ws, g, src, len_src, ctx, 0, 0, 0);
      return;
    }
  }
  if (!is_sparse) {
    switch (exec) {
    case BPATH_EXEC_HEAP4:
      run_heap4_impl(ws, g, src, len_src, ctx, 0, has_root, has_stop);
      return;
    case BPATH_EXEC_DIAL2:
      run_dial2_impl(ws, g, src, len_src, ctx, 0, has_root, has_stop);
      return;
    case BPATH_EXEC_RADIX2:
      run_radix2_impl(ws, g, src, len_src, ctx, 0, has_root, has_stop);
      return;
    default:
      run_radix16_impl(ws, g, src, len_src, ctx, 0, has_root, has_stop);
      return;
    }
  }
  // Sparse mode (always tracks pr & root internally for bpath_entry output).
  switch (exec) {
  case BPATH_EXEC_HEAP4:
    run_heap4_impl(ws, g, src, len_src, ctx, 1, 1, has_stop);
    return;
  case BPATH_EXEC_DIAL2:
    run_dial2_impl(ws, g, src, len_src, ctx, 1, 1, has_stop);
    return;
  case BPATH_EXEC_RADIX2:
    run_radix2_impl(ws, g, src, len_src, ctx, 1, 1, has_stop);
    return;
  default:
    run_radix16_impl(ws, g, src, len_src, ctx, 1, 1, has_stop);
    return;
  }
}

// ---- shared validation & setup -------------------------------------------

static bpath_status bpath_validate_args(BPathWS *ws, const CSRGraph *g,
                                        const node_t *src,
                                        const weight_t *seed_d, node_t len_src,
                                        const bpath_opts *opts,
                                        node_t *out_unique_targets) {
  (void)seed_d;
  if (len_src == 0)
    return BPATH_ERR_NO_SEEDS;
  if (src == NULL)
    return BPATH_ERR_NULL_SEEDS;
  if (isnan(opts->budget))
    return BPATH_ERR_BAD_BUDGET;
  if (opts->len_targets > 0 && opts->targets == NULL)
    return BPATH_ERR_NULL_TARGETS;

  // Fast O(1) path for single-source calls; O(|S|) generation-stamped dedup
  // when multiple seeds are supplied.
  if (len_src == 1u) {
    if (src[0] >= g->n)
      return BPATH_ERR_BAD_SOURCE;
  } else {
    bpath_ensure_seed_stamp(ws);
    uint32_t sgen = ws->seed_gen;
    for (node_t i = 0; i < len_src; i++) {
      node_t s = src[i];
      if (s >= g->n)
        return BPATH_ERR_BAD_SOURCE;
      if (ws->seed_stamp[s] == sgen)
        return BPATH_ERR_DUPLICATE_SEEDS;
      ws->seed_stamp[s] = sgen;
    }
  }

  // O(|T|) target validation & deduplication via generation stamp.
  node_t unique_t = 0;
  if (opts->len_targets > 0) {
    bpath_ensure_tgt_stamp(ws);
    uint32_t tgen = ws->tgt_gen;
    for (node_t i = 0; i < opts->len_targets; i++) {
      node_t t = opts->targets[i];
      if (t >= g->n)
        return BPATH_ERR_BAD_TARGET;
      if (ws->tgt_stamp[t] != tgen) {
        ws->tgt_stamp[t] = tgen;
        unique_t++;
      }
    }
  }
  *out_unique_targets = unique_t;
  return BPATH_OK;
}

static bpath_status bpath_solve_run(dmmsy_workspace *owner, const CSRGraph *g,
                                    const node_t *src, const weight_t *seed_d,
                                    node_t len_src, const bpath_opts *opts_in,
                                    weight_t *d_out, node_t *pr_out,
                                    node_t *root_out, bpath_result *res_out) {
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (d_out == NULL)
    return BPATH_ERR_NULL_OUT;
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");

  bpath_opts opts = opts_in ? *opts_in : bpath_opts_default();
  if (g->n == 0)
    return BPATH_ERR_BAD_SOURCE;

  BPathWS *ws = get_bpath_ws(owner, g->n, g->m);
  node_t unique_t = 0;
  bpath_status vst =
      bpath_validate_args(ws, g, src, seed_d, len_src, &opts, &unique_t);
  if (vst != BPATH_OK)
    return vst;

  const int bounded = (opts.budget < BPATH_UNBOUNDED);
  const int exclusive = ((opts.flags & BPATH_BOUND_EXCLUSIVE) != 0u);
  const int prune = ((opts.flags & BPATH_PRUNE_MINW) != 0u) && bounded;
  const int has_root = (root_out != NULL);
  const int has_stop = (opts.max_settled > 0 || unique_t > 0);

  // Zero-copy initialization directly into caller output buffers.
  for (node_t i = 0; i < g->n; i++)
    d_out[i] = WEIGHT_MAX;
  if (pr_out != NULL) {
    for (node_t i = 0; i < g->n; i++)
      pr_out[i] = NODE_MAX;
  }
  if (root_out != NULL) {
    for (node_t i = 0; i < g->n; i++)
      root_out[i] = NODE_MAX;
  }
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    weight_t sd = (seed_d != NULL) ? seed_d[i] : (weight_t)0.0;
    if (isnan(sd))
      sd = WEIGHT_MAX;
    d_out[s] = sd;
    if (sd != WEIGHT_MAX && root_out != NULL)
      root_out[s] = s;
  }

  bpath_prepare(ws, g, prune);
  uint8_t exec =
      bpath_select_executor(ws, g, seed_d, len_src, &opts, 0, has_stop);

  BPathCtx ctx;
  memset(&ctx, 0, sizeof(ctx));
  ctx.d = d_out;
  ctx.pr = pr_out;
  ctx.root = root_out;
  ctx.last_settled = opts.budget;
  ctx.remaining_targets = unique_t;
  ctx.stop_any_target = ((opts.flags & BPATH_STOP_ANY_TARGET) != 0u);
  ctx.has_targets = (unique_t > 0);
  ctx.max_settled = opts.max_settled;
  ctx.budget = opts.budget;
  ctx.bounded = bounded;
  ctx.exclusive = exclusive;
  ctx.prune = prune;

  bpath_dispatch(ws, g, src, len_src, &ctx, exec, 0, has_root, has_stop);

  if (res_out != NULL) {
    res_out->settled_count = ctx.settled_cnt;
    res_out->boundary = ctx.early_stopped ? ctx.last_settled : opts.budget;
    res_out->executor_used = exec;
    res_out->early_stopped = (uint8_t)ctx.early_stopped;
  }
  return ctx.window_overflow ? BPATH_ERR_TRUNCATED : BPATH_OK;
}

static bpath_status bpath_sparse_run(dmmsy_workspace *owner, const CSRGraph *g,
                                     const node_t *src, const weight_t *seed_d,
                                     node_t len_src, const bpath_opts *opts_in,
                                     bpath_entry *out_buf, node_t out_cap,
                                     node_t *out_len, bpath_result *res_out) {
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (out_buf == NULL && out_cap > 0)
    return BPATH_ERR_NULL_OUT;
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");

  bpath_opts opts = opts_in ? *opts_in : bpath_opts_default();
  if (g->n == 0)
    return BPATH_ERR_BAD_SOURCE;

  BPathWS *ws = get_bpath_ws(owner, g->n, g->m);
  node_t unique_t = 0;
  bpath_status vst =
      bpath_validate_args(ws, g, src, seed_d, len_src, &opts, &unique_t);
  if (vst != BPATH_OK)
    return vst;

  const int bounded = (opts.budget < BPATH_UNBOUNDED);
  const int exclusive = ((opts.flags & BPATH_BOUND_EXCLUSIVE) != 0u);
  const int prune = ((opts.flags & BPATH_PRUNE_MINW) != 0u) && bounded;
  const int has_stop = (opts.max_settled > 0 || unique_t > 0);

  // O(1) generation increment replaces O(n) distance array initialization.
  bpath_ensure_sparse(ws);
  uint32_t gen = ws->sp_gen;
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    weight_t sd = (seed_d != NULL) ? seed_d[i] : (weight_t)0.0;
    if (isnan(sd) || sd == WEIGHT_MAX)
      continue;
    if (!bpath_in_budget(sd, opts.budget, bounded, exclusive))
      continue;
    ws->sp_stamp[s] = gen;
    ws->sp_d[s] = sd;
    ws->sp_pr[s] = NODE_MAX;
    ws->sp_root[s] = s;
  }

  bpath_prepare(ws, g, prune);
  uint8_t exec =
      bpath_select_executor(ws, g, seed_d, len_src, &opts, 1, has_stop);

  BPathCtx ctx;
  memset(&ctx, 0, sizeof(ctx));
  ctx.d = ws->sp_d;
  ctx.pr = ws->sp_pr;
  ctx.root = ws->sp_root;
  ctx.stamp = ws->sp_stamp;
  ctx.gen = gen;
  ctx.out_buf = out_buf;
  ctx.out_cap = out_cap;
  ctx.last_settled = opts.budget;
  ctx.remaining_targets = unique_t;
  ctx.stop_any_target = ((opts.flags & BPATH_STOP_ANY_TARGET) != 0u);
  ctx.has_targets = (unique_t > 0);
  ctx.max_settled = opts.max_settled;
  ctx.budget = opts.budget;
  ctx.bounded = bounded;
  ctx.exclusive = exclusive;
  ctx.prune = prune;

  bpath_dispatch(ws, g, src, len_src, &ctx, exec, 1, 1, has_stop);

  if (out_len != NULL)
    *out_len = (out_buf != NULL) ? ctx.out_cnt : ctx.settled_cnt;
  if (res_out != NULL) {
    res_out->settled_count = ctx.settled_cnt;
    res_out->boundary = ctx.early_stopped ? ctx.last_settled : opts.budget;
    res_out->executor_used = exec;
    res_out->early_stopped = (uint8_t)ctx.early_stopped;
  }
  if (ctx.window_overflow || ctx.out_overflow)
    return BPATH_ERR_TRUNCATED;
  return BPATH_OK;
}

// ---- Public entry points -------------------------------------------------

bpath_status bpath_solve_ws(bpath_workspace *ws, const bpath_graph *g,
                            const node_t *src, const weight_t *seed_d,
                            node_t len_src, const bpath_opts *opts,
                            weight_t *d_out, node_t *pr_out, node_t *root_out,
                            bpath_result *res_out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return bpath_solve_run(ws, g, src, seed_d, len_src, opts, d_out, pr_out,
                         root_out, res_out);
}

bpath_status bpath_solve(const bpath_graph *g, const node_t *src,
                         const weight_t *seed_d, node_t len_src,
                         const bpath_opts *opts, weight_t *d_out,
                         node_t *pr_out, node_t *root_out,
                         bpath_result *res_out) {
  return bpath_solve_run(dmmsy_ws_thread_or(NULL), g, src, seed_d, len_src,
                         opts, d_out, pr_out, root_out, res_out);
}

bpath_status bpath_query_sparse_ws(bpath_workspace *ws, const bpath_graph *g,
                                   const node_t *src, const weight_t *seed_d,
                                   node_t len_src, const bpath_opts *opts,
                                   bpath_entry *out_buf, node_t out_cap,
                                   node_t *out_len, bpath_result *res_out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return bpath_sparse_run(ws, g, src, seed_d, len_src, opts, out_buf, out_cap,
                          out_len, res_out);
}

bpath_status bpath_query_sparse(const bpath_graph *g, const node_t *src,
                                const weight_t *seed_d, node_t len_src,
                                const bpath_opts *opts, bpath_entry *out_buf,
                                node_t out_cap, node_t *out_len,
                                bpath_result *res_out) {
  return bpath_sparse_run(dmmsy_ws_thread_or(NULL), g, src, seed_d, len_src,
                          opts, out_buf, out_cap, out_len, res_out);
}

bpath_status bpath_sssp_ws(bpath_workspace *ws, const bpath_graph *g,
                           node_t src, weight_t *d_out, node_t *pr_out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return bpath_solve_run(ws, g, &src, NULL, 1u, NULL, d_out, pr_out, NULL,
                         NULL);
}

bpath_status bpath_sssp(const bpath_graph *g, node_t src, weight_t *d_out,
                        node_t *pr_out) {
  return bpath_solve_run(dmmsy_ws_thread_or(NULL), g, &src, NULL, 1u, NULL,
                         d_out, pr_out, NULL, NULL);
}
