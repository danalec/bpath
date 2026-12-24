// Circular two-level-bitmap Dial ring, Radix-16 fallback, and bounded
// multi-source solver.

#include "../include/common.h"
#include "dmmsy_internal.h"
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define DIAL_SCALE_DEFAULT 1000.0
#define DIAL_RING_CAP (1u << 20)
#define DIAL_MIN_RING 64
#ifndef DIAL_CAP_RING_TO_N
#define DIAL_CAP_RING_TO_N 1
#endif

typedef struct {
  node_t node;
  node_t next;
} PushEntry;

typedef struct {
  uint64_t q;
  node_t v;
} SrcEntry;

typedef struct {
  weight_t *d;
  node_t *pr;
  node_t *dirty_d;
  node_t ds_cnt;
  weight_t *cur_d;
  node_t *cur_pr;
  int track_settled;
  int track_dirty;

  PushEntry *pushes; // growable; index 0 reserved as NIL sentinel (lazy ring)
  node_t push_cap;
  node_t push_cnt;
  node_t free_head;
  node_t live; // entries currently queued, across all buckets

  node_t *bucket_head; // R entries, indexed by q & ring_mask
  uint64_t *bucket_q;  // R entries: quantised distance currently held
  uint64_t cur_q;      // cursor's quantised distance (A15 window assert)
  uint64_t *occ0;      // R/64 words: one bit per non-empty bucket
  uint64_t *occ1;      // R/4096 words: one bit per non-empty occ0 word
  node_t ring_size;    // power of two, >= DIAL_MIN_RING
  node_t ring_mask;    // ring_size - 1
  node_t occ0_words;   // ring_size / 64, power of two
  node_t occ1_words;   // max(1, occ0_words / 64)
  uint64_t scale;      // quantisation steps per unit weight

  SrcEntry *src_list;
  node_t src_cap;

  weight_t *settled_at;

  int use_heap;

  struct DialRadixBucket {
    struct DialRadixEnt *e;
    node_t len, cap;
  } r_b0, r_bkt[256];
  uint16_t r_gmask;
  uint16_t r_dmask[16];
  uint64_t r_last;

  const Edge *mw_edges;
  node_t mw_m;
  uint64_t mw_mean_bits;
  weight_t max_w;
  int ring_ok;
  int minw_valid;

  weight_t *minw;

  node_t **piv_bufs;
  node_t *piv_caps;
  node_t max_depth;
  node_t n;
  node_t m;

  // FindPivots scratch (allocated lazily only if pivot recursion runs).
  weight_t *fp_sh;   // shadow labels
  uint32_t *fp_shst; // shadow-initialised stamp (lazy, see fp_shget)
  node_t *fp_par;    // shadow predecessor forest
  node_t *fp_root;   // memoised forest root
  node_t *fp_cnt;    // subtree sizes by root
  node_t *fp_front;  // W, in BFS discovery order
  node_t *fp_stack;  // root-climb scratch
  uint32_t *fp_st;   // in-W stamp
  uint32_t *fp_sst;  // in-S stamp
  uint32_t fp_stamp;
} DialWorkSpace;

static void dial_ws_free(void *p) {
  DialWorkSpace *ws = (DialWorkSpace *)p;
  if (ws == NULL)
    return;
  if (ws->piv_bufs != NULL) {
    for (node_t i = 0; i < ws->max_depth; i++)
      free(ws->piv_bufs[i]);
    free(ws->piv_bufs);
  }
  free(ws->piv_caps);
  free(ws->fp_sh);
  free(ws->fp_shst);
  free(ws->fp_par);
  free(ws->fp_root);
  free(ws->fp_cnt);
  free(ws->fp_front);
  free(ws->fp_stack);
  free(ws->fp_st);
  free(ws->fp_sst);
  free(ws->d);
  free(ws->pr);
  free(ws->dirty_d);
  free(ws->settled_at);
  free(ws->minw);
  free(ws->pushes);
  free(ws->bucket_head);
  free(ws->bucket_q);
  free(ws->occ0);
  free(ws->occ1);
  free(ws->src_list);
  free(ws->r_b0.e);
  for (int i = 0; i < 256; i++)
    free(ws->r_bkt[i].e);
  free(ws);
}

static void dial_ensure_ring(DialWorkSpace *ws) {
  if (ws->bucket_head != NULL)
    return;
  ws->push_cap = ws->m + ws->n + 16;
  // Index 0 is the NIL sentinel; pushes start at 1.
  ws->pushes = (PushEntry *)xmalloc(sizeof(PushEntry) * (ws->push_cap + 1));
  ws->pushes[0].node = NODE_MAX;
  ws->pushes[0].next = NODE_MAX;
  ws->push_cnt = 1;
  ws->free_head = 0;
  ws->live = 0;
  ws->bucket_head = (node_t *)xcalloc(DIAL_RING_CAP, sizeof(node_t));
  ws->bucket_q = (uint64_t *)xmalloc(sizeof(uint64_t) * DIAL_RING_CAP);
  ws->occ0 = (uint64_t *)xcalloc(DIAL_RING_CAP / 64, sizeof(uint64_t));
  ws->occ1 = (uint64_t *)xcalloc(DIAL_RING_CAP / 4096 + 1, sizeof(uint64_t));
  ws->ring_size = DIAL_MIN_RING;
  ws->ring_mask = DIAL_MIN_RING - 1;
  ws->occ0_words = DIAL_MIN_RING / 64;
  ws->occ1_words = 1;
  ws->scale = (uint64_t)DIAL_SCALE_DEFAULT;
}

static void dial_ensure_internal_labels(DialWorkSpace *ws) {
  if (ws->d != NULL)
    return;
  node_t n = ws->n;
  ws->d = (weight_t *)xmalloc(sizeof(weight_t) * n);
  ws->pr = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->dirty_d = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->ds_cnt = 0;
  for (node_t i = 0; i < n; i++) {
    ws->d[i] = WEIGHT_MAX;
    ws->pr[i] = NODE_MAX;
  }
}

static void dial_ensure_settled(DialWorkSpace *ws) {
  if (ws->settled_at != NULL)
    return;
  node_t n = ws->n;
  ws->settled_at = (weight_t *)xmalloc(sizeof(weight_t) * n);
  for (node_t i = 0; i < n; i++)
    ws->settled_at[i] = (weight_t)NAN;
}

static void dial_ensure_fp(DialWorkSpace *ws) {
  if (ws->fp_sh != NULL)
    return;
  node_t n = ws->n;
  ws->fp_sh = (weight_t *)xmalloc(sizeof(weight_t) * n);
  ws->fp_shst = (uint32_t *)xcalloc(n, sizeof(uint32_t));
  ws->fp_par = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->fp_root = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->fp_cnt = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->fp_front = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->fp_stack = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->fp_st = (uint32_t *)xcalloc(n, sizeof(uint32_t));
  ws->fp_sst = (uint32_t *)xcalloc(n, sizeof(uint32_t));
  ws->fp_stamp = 0;
}

static void dial_ensure_piv_bufs(DialWorkSpace *ws, node_t k) {
  if (ws->piv_bufs != NULL)
    return;
  ws->piv_bufs = (node_t **)xmalloc(sizeof(node_t *) * ws->max_depth);
  ws->piv_caps = (node_t *)xmalloc(sizeof(node_t) * ws->max_depth);
  node_t buf_size = k > 4 ? k : 4;
  for (node_t i = 0; i < ws->max_depth; i++) {
    ws->piv_bufs[i] = (node_t *)xmalloc(sizeof(node_t) * buf_size);
    ws->piv_caps[i] = buf_size;
  }
}

static DialWorkSpace *get_dial_ws(dmmsy_workspace *owner, node_t n, node_t m,
                                  Params p) {
  DialWorkSpace *ws = (DialWorkSpace *)dmmsy_ws_get(owner, DMMSY_SLOT_DIAL);
  if (ws != NULL && (ws->n != n || ws->m != m)) {
    ws = NULL;
  }
  if (ws == NULL) {
    ws = (DialWorkSpace *)xcalloc(1, sizeof(DialWorkSpace));
    ws->n = n;
    ws->m = m;
    ws->max_depth = p.t + 2;

    ws->src_cap = p.k + 2;
    ws->src_list = (SrcEntry *)xmalloc(sizeof(SrcEntry) * ws->src_cap);
    ws->use_heap = 0;
    ws->mw_edges = NULL;
    ws->mw_m = 0;
    ws->mw_mean_bits = 0;
    ws->max_w = 0.0;
    ws->minw_valid = 0;
    dmmsy_ws_put(owner, DMMSY_SLOT_DIAL, ws, dial_ws_free);
  }
  return ws;
}

#ifdef DIAL_COUNT
static uint64_t g_dial_visits, g_dial_empty, g_dial_pushes, g_dial_expands,
    g_dial_edges, g_dial_pops;
void dial_counts(uint64_t *out) {
  out[0] = g_dial_visits;
  out[1] = g_dial_empty;
  out[2] = g_dial_pushes;
  out[3] = g_dial_expands;
  out[4] = g_dial_edges;
  out[5] = g_dial_pops;
}
void dial_counts_reset(void) {
  g_dial_visits = g_dial_empty = g_dial_pushes = g_dial_expands = g_dial_edges =
      g_dial_pops = 0;
}
#define CNT(x) (x)++
#else
#define CNT(x) ((void)0)
#endif

DMMSY_THREAD_LOCAL CompositionStats g_compo;
void bpath_composition_stats(CompositionStats *out) {
  *out = g_compo;
}
void bpath_composition_reset(void) {
  memset(&g_compo, 0, sizeof(g_compo));
}

static node_t ring_size_for(weight_t max_w, uint64_t scale) {
  double q = (double)max_w * (double)scale;
  if (!(q >= 0.0) || q >= (double)(DIAL_RING_CAP - 1))
    return 0;
  uint64_t need = (uint64_t)q + 2;
  node_t r = DIAL_MIN_RING;
  while (r < need)
    r <<= 1;
  return r;
}

static int label_quant_ok(weight_t x, uint64_t scale) {
  double q = (double)x * (double)scale + 0.5;
  return (q >= 0.0) && (q < 0x1p64);
}

static int ring_precision_ok(const DialWorkSpace *ws, const CSRGraph *g,
                             weight_t dmax, weight_t B) {
  weight_t reach = dmax + (weight_t)g->n * ws->max_w;
  if (B > 0.0 && B < reach)
    reach = B;
#ifdef BPATH_WEIGHT_FLOAT
  return (reach * (double)ws->scale < 0x1p21); // 2^(24-3)
#else
  return (reach * (double)ws->scale < 0x1p50); // 2^(53-3)
#endif
}

static void dial_set_ring(DialWorkSpace *ws, node_t r) {
  if (ws->ring_size == r)
    return;
  ws->ring_size = r;
  ws->ring_mask = r - 1;
  ws->occ0_words = r / 64;
  ws->occ1_words = ws->occ0_words >= 64 ? ws->occ0_words / 64 : 1;
  memset(ws->occ0, 0, sizeof(uint64_t) * (DIAL_RING_CAP / 64));
  memset(ws->occ1, 0, sizeof(uint64_t) * (DIAL_RING_CAP / 4096 + 1));
}

#ifndef DIAL_LINEAR_CURSOR
static DMMSY_ALWAYS_INLINE node_t dial_next_occ(const DialWorkSpace *ws,
                                                node_t b, node_t max_delta) {
  if (ws->live == 0 || max_delta == 0)
    return NODE_MAX;
  const uint32_t bit = b & 63u;

  // (1) remainder of b's own level-0 word
  uint64_t w0 = ws->occ0[b >> 6];
  if (bit < 63u)
    w0 &= ~((2ull << bit) - 1);
  else
    w0 = 0;
  if (w0) {
    node_t cand = ((b >> 6) << 6) | (uint32_t)dmmsy_ctz64(w0);
    return ((cand - b) <= max_delta) ? cand : NODE_MAX;
  }

  // (2) hop over empty level-0 words using the level-1 summary, stopping at
  // max_delta
  const uint32_t w0_idx = b >> 6;
  const uint32_t w1 = w0_idx >> 6;
  const uint32_t b1 = w0_idx & 63u;
  const node_t nw0m = ws->occ0_words - 1;
  const node_t nw1m = ws->occ1_words - 1;
  uint32_t max_turns = (ws->occ1_words <= 1u)
                           ? ws->occ1_words
                           : (((b & 4095u) + max_delta) >> 12);
  if (max_turns > ws->occ1_words)
    max_turns = ws->occ1_words;
  for (uint32_t turn = 0; turn <= max_turns; turn++) {
    uint32_t j = (w1 + turn) & (uint32_t)nw1m;
    uint64_t s = ws->occ1[j];
    if (turn == 0) {
      if (b1 < 63u)
        s &= ~((2ull << b1) - 1);
      else
        s = 0;
    }
    if (s) {
      uint32_t wi =
          (((uint32_t)j << 6) + (uint32_t)dmmsy_ctz64(s)) & (uint32_t)nw0m;
      uint64_t ww = ws->occ0[wi];
      if (ww) {
        node_t cand = (wi << 6) | (uint32_t)dmmsy_ctz64(ww);
        return (((cand - b) & ws->ring_mask) <= max_delta) ? cand : NODE_MAX;
      }
    }
  }
  return NODE_MAX;
}
#endif

static DMMSY_ALWAYS_INLINE void dial_push(DialWorkSpace *ws, node_t v,
                                          uint64_t q) {
  CNT(g_dial_pushes);
  assert(q >= ws->cur_q && q - ws->cur_q <= (uint64_t)ws->ring_mask &&
         "queue window overflow: two live entries would alias");
#ifdef DIAL_WINDOW_CHECK
  if (q < ws->cur_q || q - ws->cur_q > (uint64_t)ws->ring_mask)
    g_compo.window_overflows++;
#endif
  node_t b = (node_t)(q & ws->ring_mask);
  node_t idx;
  if (ws->free_head != 0) {
    idx = ws->free_head;
    ws->free_head = ws->pushes[idx].next;
  } else {
    assert(ws->push_cnt < ws->push_cap &&
           "push count exceeded m+n+16: the m+n bound is wrong");
    if (ws->push_cnt >= ws->push_cap) {
      ws->push_cap *= 2;
      ws->pushes = (PushEntry *)xrealloc(ws->pushes, sizeof(PushEntry) *
                                                         (ws->push_cap + 1));
      assert(ws->pushes != NULL && "pushes realloc failed");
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

static int cmp_src_entry(const void *a, const void *b) {
  uint64_t x = ((const SrcEntry *)a)->q, y = ((const SrcEntry *)b)->q;
  return (x > y) - (x < y);
}

static int g_prune = DMMSY_PRUNE_OFF;
void bpath_set_prune(int mode) {
  g_prune = mode;
}

static void run_heap_phase(DialWorkSpace *ws, const CSRGraph *g,
                           const node_t *src_buf, node_t off_src,
                           node_t len_src, weight_t bound);

static void run_dial_phase(DialWorkSpace *ws, const CSRGraph *g,
                           const node_t *src_buf, node_t off_src,
                           node_t len_src, weight_t bound) {
  if (ws->use_heap) {
    run_heap_phase(ws, g, src_buf, off_src, len_src, bound);
    return;
  }

  weight_t *d = ws->cur_d;
  node_t *pr = ws->cur_pr;
  const int track_settled = ws->track_settled;
  const int track_dirty = ws->track_dirty;
  const Edge *edges = g->edges;
  const node_t *offset = g->offset;
  const uint64_t scale = ws->scale;
  const node_t mask = ws->ring_mask;
  const bool bounded = (bound > 0.0);
  const weight_t bound_f = bounded ? bound : WEIGHT_MAX;

  g_compo.phases++;
  if (bounded)
    g_compo.bounded_phases++;
  else
    g_compo.unbounded_phases++;

  assert(ws->live == 0 && "phase entered with a non-empty bucket queue");

  ws->push_cnt = 1; // index 0 reserved
  ws->free_head = 0;
  ws->live = 0;

  SrcEntry *e = ws->src_list;
  if (len_src > ws->src_cap) {
    ws->src_cap = len_src;
    e = ws->src_list =
        (SrcEntry *)xrealloc(ws->src_list, sizeof(SrcEntry) * ws->src_cap);
    assert(ws->src_list != NULL && "src_list realloc failed");
  }
  node_t ns = 0;
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src_buf[off_src + i];
    weight_t ds = d[s];
    if (ds == WEIGHT_MAX) {
      g_compo.seeds_unlabelled++;
      continue;
    }
    if (bounded && ds > bound_f) {
      g_compo.seeds_out_of_budget++;
      continue;
    }
    if (track_settled && ws->settled_at[s] == ds) {
      g_compo.seeds_settled++;
      continue;
    }
    e[ns].q = (uint64_t)(ds * (double)scale + 0.5);
    e[ns].v = s;
    ns++;
  }
  if (ns > 1)
    qsort(e, ns, sizeof(SrcEntry), cmp_src_entry);
  g_compo.seeds_injected += ns;

  if (ns == 0)
    return;

  uint64_t cur = e[0].q;
  ws->cur_q = cur;
  node_t si = 0;
  while (si < ns && e[si].q == cur) {
    dial_push(ws, e[si].v, cur);
    si++;
  }

  for (;;) {
    node_t b = (node_t)(cur & mask);
    node_t *head = ws->bucket_head + b;

#ifdef DIAL_COUNT
    CNT(g_dial_visits);
    if (*head == 0)
      CNT(g_dial_empty);
#endif

    while (*head != 0) {
      node_t p = *head;
      node_t u = ws->pushes[p].node;
      CNT(g_dial_pops);
      *head = ws->pushes[p].next;
      ws->pushes[p].next = ws->free_head; // slot is unlinked; reuse it
      ws->free_head = p;
      ws->live--;

      weight_t du = d[u];
      uint64_t q = (uint64_t)(du * (double)scale + 0.5);
      assert(q <= cur &&
             "a live entry ahead of the cursor: the ring has aliased");
      if (q != cur)
        continue;

      if (g_prune && bounded && du + ws->minw[u] > bound_f) {
        g_compo.prune_expand_skips++;
        continue;
      }

      if (track_settled)
        ws->settled_at[u] = du; // expanded here at exactly this label
      node_t u_end = offset[u + 1];
      CNT(g_dial_expands);
      for (node_t i = offset[u]; i < u_end; i++) {
        CNT(g_dial_edges);
        node_t v = edges[i].v;
        weight_t nd = du + edges[i].w;
        weight_t dv = d[v];
        if (nd < dv) {
          if (nd > bound_f) {
            g_compo.budget_rejects++;
            continue;
          }
          if (track_dirty) {
            if (dv == WEIGHT_MAX)
              ws->dirty_d[ws->ds_cnt++] = v;
            else
              g_compo.relabels++; // a correction, not a first labelling
          }
          d[v] = nd;
          if (pr)
            pr[v] = u;
          dial_push(ws, v, (uint64_t)(nd * (double)scale + 0.5));
        }
      }
    }

    // Bucket is drained: mark it empty in both bitmap levels.
    ws->occ0[b >> 6] &= ~(1ull << (b & 63u));
    if (ws->occ0[b >> 6] == 0)
      ws->occ1[(b >> 6) >> 6] &= ~(1ull << ((b >> 6) & 63u));

    if (ws->live == 0 && si >= ns)
      break;

    uint64_t nq;
    if (ws->live == 0) {
      nq = (si < ns) ? e[si].q : UINT64_MAX;
    } else {
#ifdef DIAL_LINEAR_CURSOR
      nq = cur + 1;
      if (si < ns && e[si].q < nq)
        nq = e[si].q;
#else
      uint64_t seed_q = (si < ns) ? e[si].q : UINT64_MAX;
      uint64_t max_d64 = (seed_q > cur && (seed_q - cur - 1u) < (uint64_t)mask)
                             ? (seed_q - cur - 1u)
                             : (uint64_t)mask;
      node_t nb = dial_next_occ(ws, b, (node_t)max_d64);
      nq = (nb != NODE_MAX) ? ws->bucket_q[nb] : seed_q;
#endif
    }
    if (nq == UINT64_MAX)
      break; // nothing queued and no seed left
    cur = nq;
    ws->cur_q = cur;
    while (si < ns && e[si].q <= cur) {
      dial_push(ws, e[si].v, e[si].q);
      si++;
    }
  }
}

typedef struct DialRadixEnt {
  uint64_t key;
  node_t v;
} DialRadixEnt;

static DMMSY_ALWAYS_INLINE uint64_t weight_to_ord64(weight_t x) {
#ifdef BPATH_WEIGHT_FLOAT
  if (x == (weight_t)0.0)
    x = (weight_t)0.0; // canonicalize -0.0f -> +0.0f
  uint32_t u = 0;
  memcpy(&u, &x, sizeof(u));
  uint32_t mask = (u & 0x80000000u) ? 0xFFFFFFFFu : 0x80000000u;
  return (uint64_t)(u ^ mask);
#else
  if (x == 0.0)
    x = 0.0; // canonicalize -0.0 -> +0.0
  uint64_t u = 0;
  memcpy(&u, &x, sizeof(u));
  uint64_t mask = (u & 0x8000000000000000ull) ? 0xFFFFFFFFFFFFFFFFull
                                              : 0x8000000000000000ull;
  return u ^ mask;
#endif
}

static DMMSY_ALWAYS_INLINE void radix_push_bucket(struct DialRadixBucket *bk,
                                                  uint64_t key, node_t v) {
  if (bk->len == bk->cap) {
    node_t ncap = bk->cap ? bk->cap * 2 : 16;
    bk->e =
        (DialRadixEnt *)xrealloc(bk->e, sizeof(DialRadixEnt) * (size_t)ncap);
    bk->cap = ncap;
  }
  bk->e[bk->len].key = key;
  bk->e[bk->len].v = v;
  bk->len++;
}

static DMMSY_ALWAYS_INLINE void radix_reserve_b0(struct DialRadixBucket *b0,
                                                 node_t add) {
  node_t need = b0->len + add;
  if (need <= b0->cap)
    return;
  node_t ncap = b0->cap ? b0->cap * 2 : 16;
  while (ncap < need)
    ncap *= 2;
  b0->e = (DialRadixEnt *)xrealloc(b0->e, sizeof(DialRadixEnt) * (size_t)ncap);
  b0->cap = ncap;
}

static DMMSY_ALWAYS_INLINE void radix_push(DialWorkSpace *ws, uint64_t key,
                                           node_t v) {
  assert(key >= ws->r_last && "radix heap monotonicity violated");
  if (key == ws->r_last) {
    radix_push_bucket(&ws->r_b0, key, v);
    return;
  }
  uint32_t g = dmmsy_bsr64(key ^ ws->r_last) >> 2;
  uint32_t dig = (uint32_t)((key >> (g << 2)) & 15u);
  assert(g < 16 && dig > 0 && dig < 16);
  radix_push_bucket(&ws->r_bkt[(g << 4) | dig], key, v);
  ws->r_dmask[g] |= (uint16_t)(1u << dig);
  ws->r_gmask |= (uint16_t)(1u << g);
}

static void run_heap_phase(DialWorkSpace *ws, const CSRGraph *g,
                           const node_t *src_buf, node_t off_src,
                           node_t len_src, weight_t bound) {
  weight_t *d = ws->cur_d;
  node_t *pr = ws->cur_pr;
  const int track_settled = ws->track_settled;
  const int track_dirty = ws->track_dirty;
  const Edge *edges = g->edges;
  const node_t *offset = g->offset;
  const bool bounded = (bound > 0.0);
  const weight_t bound_f = bounded ? bound : WEIGHT_MAX;

  g_compo.phases++;
  g_compo.heap_phases++;
  if (bounded)
    g_compo.bounded_phases++;
  else
    g_compo.unbounded_phases++;

  ws->r_b0.len = 0;
  for (uint32_t gm = ws->r_gmask; gm; gm &= gm - 1) {
    uint32_t g_i = dmmsy_ctz64((uint64_t)gm);
    for (uint32_t dm = ws->r_dmask[g_i]; dm; dm &= dm - 1) {
      uint32_t dig_i = dmmsy_ctz64((uint64_t)dm);
      ws->r_bkt[(g_i << 4) | dig_i].len = 0;
    }
    ws->r_dmask[g_i] = 0;
  }
  ws->r_gmask = 0;
  ws->r_last = 0ull;

  for (node_t i = 0; i < len_src; i++) {
    node_t s = src_buf[off_src + i];
    weight_t ds = d[s];
    if (isnan(ds) || ds == WEIGHT_MAX) {
      g_compo.seeds_unlabelled++;
      continue;
    }
    if (bounded && ds > bound_f) {
      g_compo.seeds_out_of_budget++;
      continue;
    }
    if (track_settled && ws->settled_at[s] == ds) {
      g_compo.seeds_settled++;
      continue;
    }
    g_compo.seeds_injected++;
    radix_push(ws, weight_to_ord64(ds), s);
  }

  for (;;) {
    node_t u;
    weight_t du;
    if (ws->r_b0.len > 0) {
      DialRadixEnt top = ws->r_b0.e[--ws->r_b0.len];
      u = top.v;
      du = d[u];
      if (top.key != weight_to_ord64(du))
        continue;
    } else {
      if (ws->r_gmask == 0)
        break;
      uint32_t g_i = dmmsy_ctz64((uint64_t)ws->r_gmask);
      uint32_t dig_i = dmmsy_ctz64((uint64_t)ws->r_dmask[g_i]);
      ws->r_dmask[g_i] &= (uint16_t)~(1u << dig_i);
      if (ws->r_dmask[g_i] == 0)
        ws->r_gmask &= (uint16_t)~(1u << g_i);

      struct DialRadixBucket *bk = &ws->r_bkt[(g_i << 4) | dig_i];
      node_t len = bk->len;
      if (len == 1) {
        DialRadixEnt only = bk->e[0];
        bk->len = 0;
        u = only.v;
        du = d[u];
        if (only.key != weight_to_ord64(du))
          continue;
        ws->r_last = only.key;
      } else {
        uint64_t min_k = UINT64_MAX;
        uint64_t max_k = 0ull;
        weight_t min_du = WEIGHT_MAX;
        node_t min_idx = 0;
        node_t live = 0;
        for (node_t i = 0; i < len; i++) {
          uint64_t k = bk->e[i].key;
          node_t v = bk->e[i].v;
          weight_t dv = d[v];
          if (k != weight_to_ord64(dv))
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
        ws->r_last = min_k;
        u = bk->e[min_idx].v;
        du = min_du;
        if (live > 1) {
          bk->e[min_idx] = bk->e[live - 1];
          node_t rem = live - 1;
          if (min_k == max_k) {
            radix_reserve_b0(&ws->r_b0, rem);
            memcpy(ws->r_b0.e + ws->r_b0.len, bk->e,
                   sizeof(DialRadixEnt) * (size_t)rem);
            ws->r_b0.len += rem;
          } else {
            for (node_t i = 0; i < rem; i++)
              radix_push(ws, bk->e[i].key, bk->e[i].v);
          }
        }
      }
    }

    if (g_prune && bounded && du + ws->minw[u] > bound_f) {
      g_compo.prune_expand_skips++;
      continue;
    }
    if (track_settled)
      ws->settled_at[u] = du;
    node_t u_end = offset[u + 1];
    for (node_t i = offset[u]; i < u_end; i++) {
      node_t v = edges[i].v;
      weight_t nd = du + edges[i].w;
      weight_t dv = d[v];
      if (nd < dv) {
        if (nd > bound_f) {
          g_compo.budget_rejects++;
          continue;
        }
        if (track_dirty) {
          if (dv == WEIGHT_MAX)
            ws->dirty_d[ws->ds_cnt++] = v;
          else
            g_compo.relabels++;
        }
        d[v] = nd;
        if (pr)
          pr[v] = u;
        radix_push(ws, weight_to_ord64(nd), v);
      }
    }
  }
}

static int g_pivot_mode = 0;
void bpath_set_pivot_mode(int mode) {
  g_pivot_mode = mode;
}

static int g_phase_placement = DMMSY_PHASE_LEAVES_AND_ROOT;
void bpath_set_phase_placement(int shape) {
  g_phase_placement = shape;
}

static int g_recursion_mode = DMMSY_RECURSION_AUTO;
void bpath_set_recursion(int mode) {
  g_recursion_mode = mode;
}

static bool recursion_collapses(const DialWorkSpace *ws) {
  if (g_recursion_mode == DMMSY_RECURSION_NEVER)
    return true;
  return g_recursion_mode == DMMSY_RECURSION_AUTO && !ws->use_heap;
}

static DMMSY_ALWAYS_INLINE weight_t fp_shget(DialWorkSpace *ws, node_t v,
                                             uint32_t stamp) {
  if (ws->fp_shst[v] != stamp) {
    ws->fp_shst[v] = stamp;
    ws->fp_sh[v] = ws->cur_d[v];
  }
  return ws->fp_sh[v];
}

static node_t find_pivots(DialWorkSpace *ws, const CSRGraph *g,
                          const node_t *src_buf, node_t off_src, node_t len_src,
                          weight_t B, node_t k, node_t *out_pivots) {
  dial_ensure_fp(ws);
  const weight_t *d = ws->cur_d;
  const Edge *edges = g->edges;
  const node_t *offset = g->offset;
  node_t *par = ws->fp_par;
  node_t *root = ws->fp_root;
  node_t *cnt = ws->fp_cnt;
  node_t *front = ws->fp_front;
  node_t *stack = ws->fp_stack;
  const bool bounded = (B > 0.0);
  const uint64_t w_cap = (uint64_t)k * (uint64_t)len_src;

  uint32_t stamp = ++ws->fp_stamp;
  if (stamp == 0) {
    memset(ws->fp_st, 0, sizeof(uint32_t) * g->n);
    memset(ws->fp_sst, 0, sizeof(uint32_t) * g->n);
    memset(ws->fp_shst, 0, sizeof(uint32_t) * g->n);
    stamp = ws->fp_stamp = 1;
  }

  node_t lo = 0, hi = 0;
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src_buf[off_src + i];
    ws->fp_sst[s] = stamp;
    if (d[s] == WEIGHT_MAX || (bounded && d[s] > B))
      continue;
    if (ws->fp_st[s] == stamp)
      continue;
    ws->fp_st[s] = stamp;
    par[s] = NODE_MAX;
    root[s] = NODE_MAX;
    cnt[s] = 0;
    front[hi++] = s;
  }

  for (node_t r = 0; r < k && lo < hi; r++) {
    node_t layer_end = hi;
    while (lo < layer_end) {
      node_t u = front[lo++];
      weight_t du = fp_shget(ws, u, stamp);
      if (du == WEIGHT_MAX)
        continue;
      node_t u_end = offset[u + 1];
      for (node_t i = offset[u]; i < u_end; i++) {
        node_t v = edges[i].v;
        weight_t nd = du + edges[i].w;
        weight_t sv = fp_shget(ws, v, stamp);
        if (nd > sv)
          continue;
        if (bounded && nd > B)
          continue;
        if (nd < sv) {
          ws->fp_sh[v] = nd;
          ws->fp_shst[v] = stamp;
          par[v] = u;
        } else if (ws->fp_st[v] != stamp) {
          par[v] = u; // first touch through a tight arc
        }
        if (ws->fp_st[v] != stamp) {
          if ((uint64_t)hi >= w_cap)
            continue;
          ws->fp_st[v] = stamp;
          root[v] = NODE_MAX;
          cnt[v] = 0;
          front[hi++] = v;
        }
      }
    }
  }

  // Forest roots with path compression, subtree sizes counted by root.
  for (node_t idx = 0; idx < hi; idx++) {
    node_t x = front[idx];
    node_t top = 0;
    while (root[x] == NODE_MAX) {
      if (top >= hi) {
        root[x] = x;
        break;
      }
      stack[top++] = x;
      node_t px = par[x];
      if (px == NODE_MAX || ws->fp_st[px] != stamp) {
        root[x] = x;
        break;
      }
      x = px;
    }
    node_t r = root[x];
    while (top > 0)
      root[stack[--top]] = r;
    cnt[r]++;
  }

  node_t np = 0;
  for (node_t idx = 0; idx < hi; idx++) {
    node_t v = front[idx];
    if (ws->fp_sst[v] == stamp && root[v] == v && cnt[v] >= k)
      out_pivots[np++] = v;
  }
  return np;
}

static void bmsp_rec_dial(const CSRGraph *g, const node_t *src_buf,
                          node_t off_src, node_t len_src, weight_t B, node_t dp,
                          DialWorkSpace *ws, Params p) {
  if ((node_t)(dp + 1) > g_compo.max_depth)
    g_compo.max_depth = (uint64_t)dp + 1;

  if (dp >= p.t || len_src <= p.k || recursion_collapses(ws)) {
#ifdef DIAL_COUNT
    uint64_t t0 = g_dial_expands;
#endif
    run_dial_phase(ws, g, src_buf, off_src, len_src, B);
#ifdef DIAL_COUNT
    if (dp < 8)
      g_compo.phase_expands[dp] += g_dial_expands - t0;
#endif
    return;
  }

  g_compo.pivot_branches++;
  dial_ensure_piv_bufs(ws, p.k);
  node_t *pivots = ws->piv_bufs[dp + 2];
  if (len_src > ws->piv_caps[dp + 2]) {
    ws->piv_caps[dp + 2] = len_src;
    pivots = ws->piv_bufs[dp + 2] = (node_t *)xrealloc(
        ws->piv_bufs[dp + 2], sizeof(node_t) * (size_t)len_src);
    assert(pivots != NULL && "piv_bufs realloc failed");
  }

  node_t curr_np;
  if (g_pivot_mode == 1) {
    node_t np = (len_src < p.k) ? len_src : p.k;
    if (np == 0)
      return;
    node_t step = len_src / np;
    if (step == 0)
      step = 1;
    curr_np = 0;
    node_t limit = len_src < (step * p.k) ? len_src : (step * p.k);
    for (node_t i = 0; i < limit; i += step)
      pivots[curr_np++] = src_buf[off_src + i];
  } else if (g_pivot_mode == 2) {
    curr_np = 0; // single-phase baseline: skip the recursion entirely
  } else {
    g_compo.find_pivots_calls++;
    curr_np = find_pivots(ws, g, src_buf, off_src, len_src, B, p.k, pivots);
    g_compo.pivots_chosen += curr_np;
  }

#ifdef DIAL_COUNT
  uint64_t t_rec = g_dial_expands;
#endif
  if (curr_np > 0 && curr_np < len_src)
    bmsp_rec_dial(g, pivots, 0, curr_np, B, dp + 1, ws, p);
  else
    g_compo.recursion_skips++;
#ifdef DIAL_COUNT
  if (dp < 8)
    g_compo.rec_expands[dp] += g_dial_expands - t_rec;
  uint64_t t_phase = g_dial_expands;
#endif

  if (g_phase_placement == DMMSY_PHASE_EVERY_LEVEL || dp == 0) {
    uint64_t t_rel = g_compo.relabels;
    run_dial_phase(ws, g, src_buf, off_src, len_src, B);
    if (dp == 0)
      g_compo.root_relabels = g_compo.relabels - t_rel;
  }
#ifdef DIAL_COUNT
  if (dp < 8)
    g_compo.phase_expands[dp] += g_dial_expands - t_phase;
#endif
}

static void dial_reset_labels(DialWorkSpace *ws, node_t n) {
  if (ws->ds_cnt > (n >> 2)) {
    for (node_t i = 0; i < n; i++) {
      ws->d[i] = WEIGHT_MAX;
      ws->pr[i] = NODE_MAX;
    }
    if (ws->settled_at != NULL) {
      for (node_t i = 0; i < n; i++)
        ws->settled_at[i] = (weight_t)NAN;
    }
  } else {
    for (node_t i = 0; i < ws->ds_cnt; i++) {
      node_t idx = ws->dirty_d[i];
      ws->d[idx] = WEIGHT_MAX;
      ws->pr[idx] = NODE_MAX;
    }
    if (ws->settled_at != NULL) {
      for (node_t i = 0; i < ws->ds_cnt; i++)
        ws->settled_at[ws->dirty_d[i]] = (weight_t)NAN;
    }
  }
  ws->ds_cnt = 0;
}

static void dial_fill_minw(DialWorkSpace *ws, const CSRGraph *g) {
  if (ws->minw == NULL)
    ws->minw = (weight_t *)xmalloc(sizeof(weight_t) * g->n);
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

static bool dial_prepare(DialWorkSpace *ws, const CSRGraph *g) {
  uint64_t mean_bits = 0;
  memcpy(&mean_bits, &g->mean_weight, sizeof(g->mean_weight));
  if (ws->mw_edges == g->edges && ws->mw_m == g->m &&
      ws->mw_mean_bits == mean_bits) {
    g_compo.prepare_cache_hits++;
    if (g_prune != DMMSY_PRUNE_OFF && !ws->minw_valid)
      dial_fill_minw(ws, g);
    if (ws->ring_ok)
      dial_ensure_ring(ws);
    return ws->ring_ok != 0;
  }

  weight_t mw = 0.0;
  if (g_prune != DMMSY_PRUNE_OFF) {
    if (ws->minw == NULL)
      ws->minw = (weight_t *)xmalloc(sizeof(weight_t) * g->n);
    if (g->edges && g->offset) {
      for (node_t u = 0; u < g->n; u++) {
        weight_t mn = WEIGHT_MAX;
        for (node_t i = g->offset[u]; i < g->offset[u + 1]; i++) {
          weight_t w = g->edges[i].w;
          if (w > mw)
            mw = w;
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
  } else {
    // When prune is OFF, scan edges sequentially without allocating or
    // writing per-vertex minw.
    if (g->edges && g->m > 0) {
      const Edge *edges = g->edges;
      node_t m = g->m;
      for (node_t i = 0; i < m; i++) {
        weight_t w = edges[i].w;
        if (w > mw)
          mw = w;
      }
    }
    ws->minw_valid = 0;
  }
  ws->max_w = mw;
  ws->mw_edges = g->edges;
  ws->mw_m = g->m;
  ws->mw_mean_bits = mean_bits;
  g_compo.prepare_scans++;

  uint64_t scale = (uint64_t)DIAL_SCALE_DEFAULT;
  node_t r = ring_size_for(mw, scale);
  if (r != 0) {
    node_t rn = DIAL_MIN_RING;
#if DIAL_CAP_RING_TO_N
    while (rn < (uint64_t)g->n + 1u && rn < DIAL_RING_CAP)
      rn <<= 1;
#else
    while (rn < DIAL_RING_CAP)
      rn <<= 1;
#endif
    if (rn < r) {
      uint64_t s = 1;
      if (mw > 0.0) {
        double cap = ((double)rn - 2.0) / mw;
        s = (cap > 1.0) ? (uint64_t)cap : 1u;
      }
      if (s < scale) {
        scale = s;
        r = ring_size_for(mw, scale);
      }
    }
  }
  while (r == 0 && scale > 1) {
    scale /= 2;
    r = ring_size_for(mw, scale);
  }
  if (r == 0 || (mw > (weight_t)0.0 && (double)mw * (double)scale < 1.0)) {
    ws->ring_ok = 0;
    return false; // spread too wide or sub-quantum: run exact Radix Heap
  }
  dial_ensure_ring(ws);
  ws->scale = scale;
  dial_set_ring(ws, r);
  ws->ring_ok = 1;
  assert((uint64_t)floor((double)ws->max_w * (double)scale) + 1 <
             (uint64_t)ws->ring_size &&
         "ring window aliasing: floor(max_w*scale)+1 must fit the ring");
  return true;
}

void bpath_dial_invalidate_graph_cache(void) {
  dmmsy_workspace *owner = dmmsy_ws_thread_or(NULL);
  DialWorkSpace *ws = (DialWorkSpace *)dmmsy_ws_get(owner, DMMSY_SLOT_DIAL);
  if (ws != NULL) {
    ws->mw_edges = NULL;
    ws->mw_m = 0;
    ws->mw_mean_bits = 0;
    ws->minw_valid = 0;
  }
}

dmmsy_status bpath_dial_invalidate_graph_cache_ws(dmmsy_workspace *ws) {
  if (ws == NULL)
    return DMMSY_ERR_NULL_WORKSPACE;
  DialWorkSpace *d = (DialWorkSpace *)dmmsy_ws_get(ws, DMMSY_SLOT_DIAL);
  if (d != NULL) {
    d->mw_edges = NULL;
    d->mw_m = 0;
    d->mw_mean_bits = 0;
    d->minw_valid = 0;
  }
  return DMMSY_OK;
}

static dmmsy_status ssp_bpath_run(const CSRGraph *g, node_t src,
                                  weight_t *d_out, node_t *pr_out,
                                  dmmsy_workspace *owner) {
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");
  {
    const node_t one_src[1] = {src};
    const weight_t one_label[1] = {0.0};
    if (dmmsy_degenerate(g, one_src, one_label, 1, d_out, pr_out))
      return DMMSY_OK;
  }

  Params p = get_params(g->n);
  DialWorkSpace *ws = get_dial_ws(owner, g->n, g->m, p);
  ws->use_heap =
      (dial_prepare(ws, g) && ring_precision_ok(ws, g, 0.0, 0.0)) ? 0 : 1;

  const node_t one_src[1] = {src};
#ifdef DIAL_WINDOW_CHECK
  bool direct = (ws->use_heap != 0);
#else
  bool direct = true;
#endif
  uint64_t overflows_before = g_compo.window_overflows;

  if (direct) {
    for (node_t i = 0; i < g->n; i++)
      d_out[i] = WEIGHT_MAX;
    if (pr_out != NULL) {
      for (node_t i = 0; i < g->n; i++)
        pr_out[i] = NODE_MAX;
    }
    d_out[src] = 0.0;
    ws->cur_d = d_out;
    ws->cur_pr = pr_out;
    ws->track_settled = 0;
    ws->track_dirty = 0;
    bmsp_rec_dial(g, one_src, 0, 1, 0.0, 0, ws, p);
    if (g_compo.window_overflows != overflows_before)
      return DMMSY_ERR_TRUNCATED;
    return DMMSY_OK;
  }

  dial_ensure_internal_labels(ws);
  dial_reset_labels(ws, g->n);
  ws->d[src] = 0.0;
  ws->pr[src] = NODE_MAX;
  ws->dirty_d[0] = src;
  ws->ds_cnt = 1;
  ws->cur_d = ws->d;
  ws->cur_pr = ws->pr;
  ws->track_settled = 0;
  ws->track_dirty = 1;

  // SSSP is BMSSP with one seed at label 0 and an unbounded budget.
  bmsp_rec_dial(g, one_src, 0, 1, 0.0, 0, ws, p);

  if (g_compo.window_overflows != overflows_before)
    return DMMSY_ERR_TRUNCATED;

  if (d_out)
    memcpy(d_out, ws->d, sizeof(weight_t) * g->n);
  if (pr_out)
    memcpy(pr_out, ws->pr, sizeof(node_t) * g->n);
  return DMMSY_OK;
}

dmmsy_status ssp_bpath(const CSRGraph *g, node_t src, weight_t *d_out,
                       node_t *pr_out) {
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return ssp_bpath_run(g, src, d_out, pr_out, dmmsy_ws_thread_or(NULL));
}

dmmsy_status ssp_bpath_ws(dmmsy_workspace *ws, const CSRGraph *g, node_t src,
                          weight_t *d_out, node_t *pr_out) {
  if (ws == NULL)
    return DMMSY_ERR_NULL_WORKSPACE;
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return ssp_bpath_run(g, src, d_out, pr_out, ws);
}

static dmmsy_status bmsp_bpath_run(const CSRGraph *g, const node_t *src,
                                   const weight_t *seed_d, node_t len_src,
                                   weight_t B, weight_t *d_out, node_t *pr_out,
                                   dmmsy_workspace *owner) {
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");
  if (dmmsy_degenerate(g, src, seed_d, len_src, d_out, pr_out))
    return DMMSY_OK;

  Params p = get_params(g->n);
  DialWorkSpace *ws = get_dial_ws(owner, g->n, g->m, p);

  dial_ensure_internal_labels(ws);
  dial_ensure_settled(ws);
  dial_reset_labels(ws, g->n);
  ws->cur_d = ws->d;
  ws->cur_pr = ws->pr;
  ws->track_settled = 1;
  ws->track_dirty = 1;
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    assert(s < g->n && "seed id out of range");
    assert(ws->ds_cnt < g->n && "seed list has duplicates");
    ws->d[s] = seed_d[i];
    ws->pr[s] = NODE_MAX;
    if (seed_d[i] != WEIGHT_MAX)
      ws->dirty_d[ws->ds_cnt++] = s;
  }

  ws->use_heap = dial_prepare(ws, g) ? 0 : 1;
  if (!ws->use_heap) {
    weight_t dmax = 0.0;
    for (node_t i = 0; i < len_src; i++) {
      if (seed_d[i] == WEIGHT_MAX)
        continue;
      if (!label_quant_ok(seed_d[i], ws->scale)) {
        ws->use_heap = 1;
        break;
      }
      if (seed_d[i] > dmax)
        dmax = seed_d[i];
    }
    if (!ws->use_heap && !ring_precision_ok(ws, g, dmax, B))
      ws->use_heap = 1;
  }

  uint64_t overflows_before = g_compo.window_overflows;
  bmsp_rec_dial(g, src, 0, len_src, B, 0, ws, p);

  if (g_compo.window_overflows != overflows_before)
    return DMMSY_ERR_TRUNCATED;

  if (d_out)
    memcpy(d_out, ws->d, sizeof(weight_t) * g->n);
  if (pr_out)
    memcpy(pr_out, ws->pr, sizeof(node_t) * g->n);
  return DMMSY_OK;
}

dmmsy_status bmsp_bpath(const CSRGraph *g, const node_t *src,
                        const weight_t *seed_d, node_t len_src, weight_t B,
                        weight_t *d_out, node_t *pr_out) {
  dmmsy_status st =
      dmmsy_check_multi(g, src, seed_d, len_src, B, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return bmsp_bpath_run(g, src, seed_d, len_src, B, d_out, pr_out,
                        dmmsy_ws_thread_or(NULL));
}

dmmsy_status bmsp_bpath_ws(dmmsy_workspace *ws, const CSRGraph *g,
                           const node_t *src, const weight_t *seed_d,
                           node_t len_src, weight_t B, weight_t *d_out,
                           node_t *pr_out) {
  if (ws == NULL)
    return DMMSY_ERR_NULL_WORKSPACE;
  dmmsy_status st =
      dmmsy_check_multi(g, src, seed_d, len_src, B, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return bmsp_bpath_run(g, src, seed_d, len_src, B, d_out, pr_out, ws);
}
