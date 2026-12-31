// Experimental implementation of the Duan-Mao-Mao-Shu-Yin (arXiv:2504.17033)
// decomposition.

#include "../include/common.h"
#include "dmmsy_internal.h"
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define D7_MAX_DEPTH 32

static Duan7Counters g_d7_counts;

#ifdef D7_DEBUG_STATE
uint8_t *d7_dbg_state = NULL; // bit0: in some W, bit1: in some U, bit2: relaxed
uint8_t *d7_dbg_last = NULL;  // where the label was last written
#endif

#ifdef D7_DEBUG_REF
int d7_dbg_quiet = 0;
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
long d7_dbg_prefix_pulls = 0;
long d7_dbg_prefix_with_complete = 0;
long d7_dbg_prefix_first_complete = 0;
long d7_dbg_prefix_no_certified = 0;
long d7_dbg_prefix_undercut = 0;
long d7_dbg_f_extra = 0;
long d7_dbg_f_arcs = 0;
int d7_dbg_pull_keys = 0;
int d7_dbg_pull_over = 0;
int d7_dbg_pull_over_pivot = 0;
int d7_dbg_pull_over_seed = 0;
int d7_dbg_pull_over_other = 0;
int d7_dbg_l1_pull = 0;
int d7_dbg_l1_over = 0;
int d7_dbg_l1_over_pivot = 0;
int d7_dbg_l1_over_seed = 0;
int d7_dbg_l1_over_other = 0;
long d7_dbg_cover_checked = 0;
long d7_dbg_cover_covered = 0;
long d7_dbg_cover_uncovered = 0;
long d7_dbg_cover_no_certified = 0;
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

static int d7_blk_ub_less(const D7Block *b, D7Key val) {
  if (b->cnt == 0)
    return 0;
  return d7_key_cmp(b->ub, val) < 0;
}

static void d7_ds_insert(D7DS *ds, node_t key, D7Key val);

static int d7_ds_move(D7DS *ds, node_t key, D7Key val) {
  if (ds->kstamp[key] != ds->stamp || ds->kidx[key] == 0)
    return 0;
  if (d7_key_cmp(val, ds->pool[ds->kidx[key] - 1].val) >= 0)
    return 0; // the pair already carries the smaller value
  d7_ds_insert(ds, key, val);
  return 1;
}

static void d7_ds_insert(D7DS *ds, node_t key, D7Key val) {
  g_d7_counts.ds_inserts++;
#ifdef D7_DEBUG_ORDER
  d7_ds_check(ds, "before insert");
#endif
  if (ds->kstamp[key] == ds->stamp && ds->kidx[key] != 0) {
    uint32_t cur = ds->kidx[key];
    if (cur) {
      if (d7_key_cmp(val, ds->pool[cur - 1].val) >= 0)
        return; // the pair already carries the smaller value
      node_t left = ds->blk[ds->pool[cur - 1].block].cnt;
      d7_pool_unlink(ds, cur - 1);
      g_d7_counts.ds_moves++;
      if (left == 1)
        d7_ds_drop_empty(ds);
    }
  }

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

static node_t d7_ds_pull(D7DS *ds, node_t *out_keys, D7Key *out_vals,
                         node_t want, D7Bound *boundary, const uint8_t *cert) {
  g_d7_counts.ds_pulls++;

  if (ds->d0_cnt == 0 && ds->d1_cnt == 0) {
    *boundary = ds->bound;
    return 0;
  }

  node_t cap = 2 * want + 2;
  if (ds->scratch_cap < cap) {
    ds->scratch_cap = cap;
    ds->scratch = (D7SortEnt *)xrealloc(
        ds->scratch, sizeof(D7SortEnt) * (size_t)ds->scratch_cap);
  }
  D7SortEnt *cand = ds->scratch;
  node_t ncand = 0;
  node_t first_out[2] = {D7_NIL, D7_NIL};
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

  int have = 0;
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

typedef struct {
  node_t v;
  D7Key k;
} D7HEnt;

typedef struct {
  D7HEnt *e;
  node_t n, cap;
  node_t *pos; // vertex -> slot + 1, 0 when the vertex is not in the heap
} D7Heap;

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

typedef struct {
  weight_t *d; // the global shadow labels d-hat
  uint32_t *a; // the hop count of the path each label stands for
  node_t *pr;  // predecessors
  uint8_t *in_w;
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

  ws->settled_stamp++;
  uint32_t stamp = ws->settled_stamp;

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
      int cc = d7_cand_cmp(ws, v, uu, nd, na);
      if (cc > 0)
        continue;
      D7Key cand;
      cand.l = nd;
      cand.a = na;
      cand.v = v;
      if (d7_bound_cmp(&B, cand) >= 0)
        continue;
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
    r.boundary = B;
    r.u = u;
#ifdef D7_DEBUG_REF
    d7_dbg_base_incomplete(u, ws, "exhausted");
#endif
    return r;
  }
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

static node_t d7_find_pivots(const CSRGraph *g, D7Bound B, const node_t *S,
                             node_t len_S, D7WS *ws, node_t k, D7Vec *w,
                             D7Vec *pv, node_t depth) {
  g_d7_counts.find_pivots_calls++;
  (void)depth;

  w->len = 0;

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
        ws->d[v] = nd;
        ws->a[v] = na;
        ws->pr[v] = x;
        ws->tpar[v] = x;
        d7_note_relabel(ws, depth, v);
#else
        int cmp = d7_cand_cmp(ws, v, x, nd, na);
        if (cmp > 0) {
#ifdef D7_DEBUG_REF
          if (d7_dbg_ref && nd == ws->d[v])
            d7_dbg_rounds_tie_rejected++;
#endif
#if D7_ROUNDS_TIE_PROPAGATES
          if (nd != ws->d[v])
            continue;
          ws->tpar[v] = x;
#else
          continue;
#endif
        } else {
          ws->d[v] = nd;
          ws->a[v] = na;
          ws->pr[v] = x;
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
#ifdef D7_DEBUG_REF
    {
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
#ifdef D7_DEBUG_REF
    {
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
  d7_dbg_w_total += (long)w->len;
  d7_dbg_pivots += (int)pv->len;
#endif

  for (node_t i = 0; i < w->len; i++)
    ws->in_w[w->v[i]] = 0;
  return pv->len;
}

#ifdef D7_DEBUG_REF
static int d7_dbg_cover_check(const D7WS *ws, D7DS *ds, D7Bound B) {
  if (!d7_dbg_ref || !d7_dbg_ref_pred)
    return 0;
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

  ws->ucur[depth]++;
  uint32_t ustamp = ws->ucur[depth];

  D7Lab lab;
  lab.l = ws->d;
  lab.a = ws->a;

  if (l == 0) {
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

  D7Bound last_b = B;
  uint64_t iter = 0;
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
#ifndef D7_CERTIFIED_PULL
#define D7_CERTIFIED_PULL 0
#endif
    const uint8_t *pull_cert = NULL;
#if D7_CERTIFIED_PULL
    {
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
#ifdef D7_DEBUG_REF
    int cover_held = 0;
    if (d7_dbg_ref)
      cover_held = d7_dbg_cover_check(ws, &ws->ds[depth], B);
#endif
    node_t got = d7_ds_pull(&ws->ds[depth], ws->tmp_keys, ws->tmp_vals, M, &bi,
                            pull_cert);
#ifdef D7_DEBUG_REF
    {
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
        if (cover_held)
          d7_dbg_prefix_undercut++;
        else
          d7_dbg_prefix_no_certified++;
      }
    }
#endif
#ifdef D7_DEBUG_REF
#endif

    D7Sub sub = d7_bmssp(g, l - 1, bi, sv->v, sv->len, ws, p, depth + 1);
    if (depth + 1 < D7_MAX_DEPTH) {
      D7Vec *child = &ws->up[depth + 1];
      for (node_t i = 0; i < child->len; i++) {
        node_t v = child->v[i];
#if D7_NEED_CERT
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
        int cc = d7_cand_cmp(ws, v, u, nd, na);
        if (cc > 0)
          continue;
        D7Key cand;
        cand.l = nd;
        cand.a = na;
        cand.v = v;
        int win_hi =
            (d7_bound_cmp(&bi, cand) >= 0 && d7_bound_cmp(&B, cand) < 0);
#ifndef D7_PAPER_LOWER_WINDOW
#define D7_PAPER_LOWER_WINDOW 1
#endif
        int win_lo;
#if D7_PAPER_LOWER_WINDOW
        win_lo = (d7_bound_cmp(&sub.boundary, cand) >= 0 &&
                  d7_bound_cmp(&bi, cand) < 0);
#else
        win_lo = (d7_bound_cmp(&bi, cand) < 0);
#endif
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
          if (ws->ustamp[depth][v] != ustamp) {
            d7_vec_need(kv, 1);
            kv->v[kv->len++] = v;
          }
        }
      }
    }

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

  int ds_empty = (ws->ds[depth].d0_cnt == 0 && ws->ds[depth].d1_cnt == 0);
  D7Bound bound = ds_empty ? B : d7_bound_min(last_b, B);
#ifdef D7_DEBUG_REF
  for (node_t i = 0; i < w->len; i++) {
    node_t x = w->v[i];
    if (d7_bound_cmp(&bound, d7_lab_key(&lab, x)) < 0)
      g_d7_counts.w_below++;
  }
#endif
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
    if (d7_bound_cmp(&B, kx) >= 0)
      continue; // not below the level's bound
#else
    if (d7_bound_cmp(&bound, kx) >= 0)
      continue; // not below the returned boundary
#endif
    if (ws->ustamp[depth][x] == ustamp)
      continue; // the sub-calls already returned it
#if D7_CERTIFIED_PIVOTS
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

  uint64_t caps_before = g_d7_counts.iteration_caps;

  node_t top_v = src;
  D7Sub r = d7_bmssp(g, l, d7_bound_inf(), &top_v, 1, ws, p, 0);
  (void)r;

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
