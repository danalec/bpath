// Bounded pivot-decomposition baseline with final relaxation sweep.

#include "../include/common.h"
#include "dmmsy_internal.h"
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define BOUND_MAX_DEPTH 64

typedef struct {
  node_t *v;
  node_t len, cap;
} NVec;

typedef struct {
  node_t key;
  weight_t val;
} DSItem;

typedef struct {
  DSItem *v;
  node_t len, cap;
} IVec;

static void nv_need(NVec *a, node_t extra) {
  if (a->len + extra <= a->cap)
    return;
  node_t ncap = a->cap ? a->cap : 64;
  while (ncap < a->len + extra)
    ncap *= 2;
  a->v = (node_t *)xrealloc(a->v, sizeof(node_t) * ncap);
  a->cap = ncap;
}

static void iv_need(IVec *a, node_t extra) {
  if (a->len + extra <= a->cap)
    return;
  node_t ncap = a->cap ? a->cap : 64;
  while (ncap < a->len + extra)
    ncap *= 2;
  a->v = (DSItem *)xrealloc(a->v, sizeof(DSItem) * ncap);
  a->cap = ncap;
}

typedef struct {
  DSItem *it;
  node_t cnt, cap;
  weight_t ub;
  int sorted;
} DSBlock;

typedef struct {
  node_t M;
  weight_t bound;
  DSBlock *pre;
  node_t pre_cnt, pre_cap;
  DSBlock *ord;
  node_t ord_cnt, ord_cap;
} BlockDS;

static int cmp_item(const void *a, const void *b) {
  weight_t x = ((const DSItem *)a)->val, y = ((const DSItem *)b)->val;
  return (x < y) ? -1 : (x > y);
}

static void ds_init(BlockDS *d, node_t M, weight_t bound) {
  d->M = M < 1 ? 1 : M;
  d->bound = bound;
  d->pre_cnt = 0;
  d->ord_cnt = 0;
}

static void ds_free(BlockDS *d) {
  for (node_t i = 0; i < d->pre_cnt; i++)
    free(d->pre[i].it);
  for (node_t i = 0; i < d->ord_cnt; i++)
    free(d->ord[i].it);
  free(d->pre);
  free(d->ord);
  d->pre = NULL;
  d->ord = NULL;
  d->pre_cap = d->ord_cap = 0;
  d->pre_cnt = d->ord_cnt = 0;
}

static void ds_insert(BlockDS *d, node_t key, weight_t val);

static void ds_insert_st(BlockDS *d, node_t key, weight_t val, uint32_t *in_d,
                         uint32_t stamp) {
  if (in_d[key] == stamp)
    return; // a live key already: the smaller of the two values is kept by
            // whichever pair is pulled, and the other goes stale
  in_d[key] = stamp;
  ds_insert(d, key, val);
}

static void ds_insert(BlockDS *d, node_t key, weight_t val) {
  node_t lo = 0, hi = d->ord_cnt;
  while (lo < hi) {
    node_t mid = lo + (hi - lo) / 2;
    if (d->ord[mid].ub < val)
      lo = mid + 1;
    else
      hi = mid;
  }
  DSBlock *b;
  if (lo == d->ord_cnt) {
    if (d->ord_cnt == d->ord_cap) {
      d->ord_cap = d->ord_cap ? d->ord_cap * 2 : 8;
      d->ord = (DSBlock *)xrealloc(d->ord, sizeof(DSBlock) * d->ord_cap);
    }
    b = &d->ord[d->ord_cnt++];
    b->cap = d->M + 1;
    b->it = (DSItem *)xmalloc(sizeof(DSItem) * (size_t)b->cap);
    b->cnt = 0;
    b->ub = val;
    b->sorted = 1;
  } else {
    b = &d->ord[lo];
  }
  b->it[b->cnt].key = key;
  b->it[b->cnt].val = val;
  b->cnt++;
  if (val > b->ub)
    b->ub = val;
  b->sorted = 0;

  if (b->cnt > d->M) {
    DSItem *it = b->it;
    node_t cnt = b->cnt;
    qsort(it, cnt, sizeof(DSItem), cmp_item);
    node_t mid = cnt / 2;
    if (d->ord_cnt == d->ord_cap) {
      d->ord_cap = d->ord_cap ? d->ord_cap * 2 : 8;
      d->ord = (DSBlock *)xrealloc(d->ord, sizeof(DSBlock) * d->ord_cap);
    }
    b = &d->ord[lo];
    memmove(&d->ord[lo + 2], &d->ord[lo + 1],
            sizeof(DSBlock) * (size_t)(d->ord_cnt - lo - 1));
    DSBlock *nb = &d->ord[lo + 1];
    nb->cap = d->M + 1;
    nb->it = (DSItem *)xmalloc(sizeof(DSItem) * (size_t)nb->cap);
    nb->cnt = cnt - mid;
    memcpy(nb->it, it + mid, sizeof(DSItem) * (size_t)nb->cnt);
    nb->ub = nb->it[nb->cnt - 1].val;
    nb->sorted = 1;
    d->ord_cnt++;
    b->it = it;
    b->cnt = mid;
    b->ub = it[mid - 1].val;
    b->sorted = 1;
  }
}

static void ds_batch_prepend(BlockDS *d, DSItem *items, node_t cnt) {
  if (cnt == 0)
    return;
  qsort(items, cnt, sizeof(DSItem), cmp_item);
  node_t chunk = d->M < 2 ? 1 : (d->M + 1) / 2;
  node_t nblocks = (cnt + chunk - 1) / chunk;
  if (d->pre_cnt + nblocks > d->pre_cap) {
    node_t ncap = d->pre_cap ? d->pre_cap : 8;
    while (ncap < d->pre_cnt + nblocks)
      ncap *= 2;
    d->pre = (DSBlock *)xrealloc(d->pre, sizeof(DSBlock) * ncap);
    d->pre_cap = ncap;
  }
  memmove(d->pre + nblocks, d->pre, sizeof(DSBlock) * (size_t)d->pre_cnt);
  for (node_t i = 0; i < nblocks; i++) {
    node_t take = (cnt - i * chunk < chunk) ? cnt - i * chunk : chunk;
    DSBlock *b = &d->pre[i];
    b->cap = take;
    b->it = (DSItem *)xmalloc(sizeof(DSItem) * (size_t)(take ? take : 1));
    memcpy(b->it, items + i * chunk, sizeof(DSItem) * (size_t)take);
    b->cnt = take;
    b->ub = take ? b->it[take - 1].val : d->bound;
    b->sorted = 1;
  }
  d->pre_cnt += nblocks;
}

static int ds_item_valid(const DSItem *it, const weight_t *lab,
                         const uint8_t *done) {
  return !done[it->key] && it->val <= lab[it->key];
}

static node_t ds_drain(DSBlock *b, DSItem *out, node_t want, node_t got,
                       const weight_t *lab, const uint8_t *done,
                       uint32_t *in_d) {
  if (!b->sorted) {
    qsort(b->it, b->cnt, sizeof(DSItem), cmp_item);
    b->sorted = 1;
  }
  node_t i = 0;
  while (i < b->cnt && got < want) {
    if (ds_item_valid(&b->it[i], lab, done))
      out[got++] = b->it[i];
    else if (in_d)
      in_d[b->it[i].key] = 0; // stale or done: the stamp must not outlive it
    i++;
  }
  memmove(b->it, b->it + i, sizeof(DSItem) * (size_t)(b->cnt - i));
  b->cnt -= i;
  return got;
}

static node_t ds_pull(BlockDS *d, DSItem *out, node_t want, weight_t *bi,
                      const weight_t *lab, const uint8_t *done,
                      uint32_t *in_d) {
  node_t got = 0;
  for (node_t i = 0; i < d->pre_cnt && got < want; i++)
    got = ds_drain(&d->pre[i], out, want, got, lab, done, in_d);
  for (node_t i = 0; i < d->ord_cnt && got < want; i++)
    got = ds_drain(&d->ord[i], out, want, got, lab, done, in_d);

  node_t w = 0;
  for (node_t i = 0; i < d->pre_cnt; i++) {
    if (d->pre[i].cnt > 0)
      d->pre[w++] = d->pre[i];
    else
      free(d->pre[i].it);
  }
  d->pre_cnt = w;
  w = 0;
  for (node_t i = 0; i < d->ord_cnt; i++) {
    if (d->ord[i].cnt > 0)
      d->ord[w++] = d->ord[i];
    else
      free(d->ord[i].it);
  }
  d->ord_cnt = w;

  *bi = d->bound;
  if (got > 0 && out[got - 1].val > *bi)
    *bi = out[got - 1].val;
  if (d->pre_cnt > 0) {
    DSBlock *b = &d->pre[0];
    if (!b->sorted) {
      qsort(b->it, b->cnt, sizeof(DSItem), cmp_item);
      b->sorted = 1;
    }
    *bi = b->it[0].val;
  } else if (d->ord_cnt > 0) {
    DSBlock *b = &d->ord[0];
    if (!b->sorted) {
      qsort(b->it, b->cnt, sizeof(DSItem), cmp_item);
      b->sorted = 1;
    }
    *bi = b->it[0].val;
  }
  if (*bi > d->bound)
    *bi = d->bound;
  return got;
}

typedef struct {
  weight_t *d;
  node_t *pr;
  uint8_t *in_w;
  uint8_t *in_u; // complete set, global: a vertex stays complete
  node_t *parent;
  node_t *fsz;
  NVec wv[BOUND_MAX_DEPTH]; // W of this level's find_pivots
  NVec pv[BOUND_MAX_DEPTH]; // pivots P
  NVec sv[BOUND_MAX_DEPTH]; // S_i of the current pull
  NVec uv[BOUND_MAX_DEPTH]; // U accumulated at this level
  IVec kv[BOUND_MAX_DEPTH]; // K of the current iteration
  Fast4AryHeap h;
  node_t *h_dirty;
  node_t h_dirty_cnt;
  BlockDS ds[BOUND_MAX_DEPTH];
  uint32_t *in_d;
  uint32_t stamp[BOUND_MAX_DEPTH];
  node_t n;
} BoundWS;

static void bound_ws_free(void *p) {
  BoundWS *ws = (BoundWS *)p;
  if (ws == NULL)
    return;
  for (node_t i = 0; i < BOUND_MAX_DEPTH; i++) {
    ds_free(&ws->ds[i]);
    free(ws->wv[i].v);
    free(ws->pv[i].v);
    free(ws->sv[i].v);
    free(ws->uv[i].v);
    free(ws->kv[i].v);
  }
  free(ws->d);
  free(ws->pr);
  free(ws->in_w);
  free(ws->in_u);
  free(ws->in_d);
  free(ws->parent);
  free(ws->fsz);
  free(ws->h.nodes);
  free(ws->h.pos);
  free(ws->h_dirty);
  free(ws);
}

static BoundWS *bound_ws_ensure(dmmsy_workspace *owner, node_t n) {
  BoundWS *ws = (BoundWS *)dmmsy_ws_get(owner, DMMSY_SLOT_BOUND);
  if (ws != NULL && ws->n != n)
    ws = NULL;
  if (ws == NULL) {
    ws = (BoundWS *)xcalloc(1, sizeof(BoundWS));
    ws->n = n;
    ws->d = (weight_t *)xmalloc(sizeof(weight_t) * n);
    ws->pr = (node_t *)xmalloc(sizeof(node_t) * n);
    ws->in_w = (uint8_t *)xcalloc(n, 1); // markers: xmalloc does not
    // zero, and a garbage mark keeps every vertex out of W
    ws->in_u = (uint8_t *)xmalloc(n);
    ws->in_d = (uint32_t *)xcalloc(n, sizeof(uint32_t));
    memset(ws->in_u, 0, n);
    ws->parent = (node_t *)xmalloc(sizeof(node_t) * n);
    ws->fsz = (node_t *)xmalloc(sizeof(node_t) * n);
    ws->h.nodes = (HeapNode *)xmalloc(sizeof(HeapNode) * (n + 1));
    ws->h.pos = (node_t *)xcalloc(n, sizeof(node_t));
    ws->h.dirty = ws->h_dirty = (node_t *)xmalloc(sizeof(node_t) * n);
    ws->h.max_size = n;
    ws->h_dirty_cnt = 0;
    dmmsy_ws_put(owner, DMMSY_SLOT_BOUND, ws, bound_ws_free);
  }
  return ws;
}

typedef struct {
  weight_t boundary;
  node_t *u;
  node_t u_len;
} SubResult;

static void u_add(BoundWS *ws, NVec *uv, node_t v) {
  if (ws->in_u[v])
    return;
  ws->in_u[v] = 1;
  nv_need(uv, 1);
  uv->v[uv->len++] = v;
}

static SubResult base_case(const CSRGraph *g, weight_t B, const node_t *S,
                           node_t len_S, BoundWS *ws, NVec *u, node_t k) {
  SubResult r;

  for (node_t i = 0; i < ws->h_dirty_cnt; i++)
    ws->h.pos[ws->h_dirty[i]] = 0;
  ws->h_dirty_cnt = 0;

  Fast4AryHeap *h = &ws->h;
  node_t sz = 0, dcnt = 0;
  u->len = 0;
  for (node_t i = 0; i < len_S; i++) {
    u_add(ws, u, S[i]);
    ws->in_w[S[i]] = 1;
    push_dec(h, &sz, &dcnt, S[i], ws->d[S[i]]);
  }

  while (sz > 0 && u->len < k + 1) {
    weight_t du;
    node_t x;
    pop_min(h, &sz, &du, &x);
    if (!ws->in_w[x]) {
      ws->in_w[x] = 1;
      u_add(ws, u, x);
    }
    // Seeds are popped too: their arcs carry the search forward.
    for (node_t e = g->offset[x]; e < g->offset[x + 1]; e++) {
      node_t v = g->edges[e].v;
      weight_t nd = du + g->edges[e].w;
      if (nd <= ws->d[v] && nd <= B) {
        if (nd < ws->d[v]) {

          ws->d[v] = nd;
          ws->pr[v] = x;
          ws->in_u[v] = 0; // re-open: its arcs are stale at the old label
        }
        if (!ws->in_w[v])
          push_dec(h, &sz, &dcnt, v, nd);
      }
    }
  }
  ws->h_dirty_cnt = dcnt;
  for (node_t i = 0; i < u->len; i++)
    ws->in_w[u->v[i]] = 0;
  for (node_t i = 0; i < len_S; i++)
    ws->in_w[S[i]] = 0;

  if (u->len <= k) {
    r.boundary = B;
  } else {
    weight_t mx = ws->d[u->v[0]];
    for (node_t i = 1; i < u->len; i++)
      if (ws->d[u->v[i]] > mx)
        mx = ws->d[u->v[i]];
    r.boundary = mx;
    node_t w = 0;
    for (node_t i = 0; i < u->len; i++)
      if (ws->d[u->v[i]] < mx) {
        u->v[w++] = u->v[i];
      } else {
        ws->in_u[u->v[i]] = 0; // filtered out of U: not complete after all
      }
    u->len = w;
  }
  r.u = u->v;
  r.u_len = u->len;
  return r;
}

static node_t find_pivots(const CSRGraph *g, weight_t B, const node_t *S,
                          node_t len_S, BoundWS *ws, node_t k, NVec *w,
                          NVec *pv) {
  w->len = 0;
  nv_need(w, len_S);
  for (node_t i = 0; i < len_S; i++) {
    node_t v = S[i];
    ws->in_w[v] = 1;
    ws->parent[v] = NODE_MAX;
    w->v[w->len++] = v;
  }

  node_t prev_off = 0, prev_cnt = len_S;
  int aborted = 0;
  for (node_t step = 0; step < k && prev_cnt > 0; step++) {
    node_t cur_off = w->len;
    for (node_t i = 0; i < prev_cnt; i++) {
      node_t x = w->v[prev_off + i];
      if (ws->d[x] == WEIGHT_MAX)
        continue; // an unreached frontier entry: nothing to relax from
      for (node_t e = g->offset[x]; e < g->offset[x + 1]; e++) {
        node_t v = g->edges[e].v;
        weight_t nd = ws->d[x] + g->edges[e].w;
        if (nd <= ws->d[v] && nd <= B) {
          if (nd < ws->d[v]) {

            ws->d[v] = nd;
            ws->pr[v] = x;
            ws->in_u[v] = 0; // re-open: its arcs are stale at the old label
          }
          if (!ws->in_w[v]) {
            ws->in_w[v] = 1;
            ws->parent[v] = x;
            nv_need(w, 1);
            w->v[w->len++] = v;
          }
        }
      }
    }
    prev_cnt = w->len - cur_off;
    prev_off = cur_off;
    if ((uint64_t)w->len > (uint64_t)k * (uint64_t)len_S) {
      aborted = 1;
      break;
    }
  }

  pv->len = 0;
  if (aborted) {
    // The published procedure aborts with P = S once W outruns k|S|.
    nv_need(pv, len_S);
    for (node_t i = 0; i < len_S; i++)
      pv->v[pv->len++] = S[i];
  } else {
    for (node_t i = 0; i < w->len; i++)
      ws->fsz[w->v[i]] = 1;
    for (node_t i = w->len; i-- > 1;) {
      node_t v = w->v[i];
      node_t par = ws->parent[v];
      if (par != NODE_MAX)
        ws->fsz[par] += ws->fsz[v];
    }
    for (node_t i = 0; i < len_S; i++)
      if (ws->fsz[S[i]] >= k) {
        nv_need(pv, 1);
        pv->v[pv->len++] = S[i];
      }
  }

  for (node_t i = 0; i < w->len; i++)
    ws->in_w[w->v[i]] = 0;
  return pv->len;
}

static SubResult bmssp(const CSRGraph *g, node_t l, weight_t B, const node_t *S,
                       node_t len_S, BoundWS *ws, Params p, node_t depth) {
  SubResult r;
  NVec *uv = &ws->uv[depth];
  uv->len = 0;

  if (l == 0)
    return base_case(g, B, S, len_S, ws, uv, p.k);

  NVec *w = &ws->wv[depth], *pv = &ws->pv[depth], *sv = &ws->sv[depth];
  IVec *kv = &ws->kv[depth];
  find_pivots(g, B, S, len_S, ws, p.k, w, pv);

  // B'_0 = min d[x] for x in P (B when P is empty).
  weight_t best = B;
  if (pv->len > 0) {
    best = ws->d[pv->v[0]];
    for (node_t i = 1; i < pv->len; i++)
      if (ws->d[pv->v[i]] < best)
        best = ws->d[pv->v[i]];
  }

  uint64_t m64 = ((uint64_t)1) << ((l - 1) * (uint64_t)p.t);
  if (m64 == 0 || m64 > (uint64_t)ws->n)
    m64 = ws->n;
  uint64_t limit;
  if (l * (uint64_t)p.t >= 63)
    limit = UINT64_MAX;
  else
    limit = ((uint64_t)p.k) << (l * (uint64_t)p.t);
  if (limit == 0)
    limit = ws->n;

  ws->stamp[depth]++;
  ds_init(&ws->ds[depth], (node_t)m64, B);
  for (node_t i = 0; i < pv->len; i++)
    ds_insert_st(&ws->ds[depth], pv->v[i], ws->d[pv->v[i]], ws->in_d,
                 ws->stamp[depth]);

  int tail_done = 0;
  for (;;) {
    while ((uint64_t)uv->len < limit) {
      weight_t bi;
      kv->len = 0;
      iv_need(kv, (node_t)m64);
      node_t got = ds_pull(&ws->ds[depth], kv->v, (node_t)m64, &bi, ws->d,
                           ws->in_u, ws->in_d);
      if (got == 0)
        break;
      kv->len = got;

      sv->len = 0;
      nv_need(sv, got);
      for (node_t i = 0; i < got; i++) {
        sv->v[sv->len++] = kv->v[i].key;
        ws->in_d[kv->v[i].key] = 0;
      }

      SubResult sub = bmssp(g, l - 1, bi, sv->v, sv->len, ws, p, depth + 1);
      if (sub.boundary < best)
        best = sub.boundary;
      for (node_t i = 0; i < sub.u_len; i++)
        u_add(ws, uv, sub.u[i]);

      kv->len = 0;
      for (node_t i = 0; i < sub.u_len; i++) {
        node_t x = sub.u[i];
        for (node_t e = g->offset[x]; e < g->offset[x + 1]; e++) {
          node_t v = g->edges[e].v;
          weight_t nd = ws->d[x] + g->edges[e].w;
          if (nd > B)
            continue;
          int complete = ws->in_u[v];
          int reopened = 0;
          if (nd <= ws->d[v]) {
            if (nd < ws->d[v]) {

              ws->d[v] = nd;
              ws->pr[v] = x;
              if (complete) {
                ws->in_u[v] = 0;
                complete = 0;
                reopened = 1;
              }
            }
            if (complete)
              continue; // complete: nothing left to hand back to D
            if (nd >= bi || reopened) {
              ds_insert_st(&ws->ds[depth], v, nd, ws->in_d, ws->stamp[depth]);
            } else if (nd >= sub.boundary) {
              iv_need(kv, 1);
              kv->v[kv->len].key = v;
              kv->v[kv->len].val = nd;
              kv->len++;
            }
          }
        }
      }
      for (node_t i = 0; i < sv->len; i++) {
        node_t x = sv->v[i];
        if (ws->in_u[x])
          continue;
        if (ws->d[x] >= sub.boundary && ws->d[x] < bi) {
          iv_need(kv, 1);
          kv->v[kv->len].key = x;
          kv->v[kv->len].val = ws->d[x];
          kv->len++;
        }
      }
      for (node_t i = 0; i < kv->len; i++)
        ws->in_d[kv->v[i].key] = ws->stamp[depth];
      ds_batch_prepend(&ws->ds[depth], kv->v, kv->len);
    }

    if (tail_done)
      break;
    tail_done = 1;
    for (node_t i = 0; i < w->len; i++)
      if (ws->d[w->v[i]] < best)
        u_add(ws, uv, w->v[i]);
    int fed = 0;
    for (node_t i = 0; i < w->len; i++) {
      node_t x = w->v[i];
      for (node_t e = g->offset[x]; e < g->offset[x + 1]; e++) {
        node_t v = g->edges[e].v;
        if (ws->in_u[v])
          continue;
        weight_t nd = ws->d[x] + g->edges[e].w;
        if (nd > B)
          continue;
        if (nd <= ws->d[v]) {
          if (nd < ws->d[v]) {

            ws->d[v] = nd;
            ws->pr[v] = x;
            ws->in_u[v] = 0; // re-open: its arcs are stale at the old label
          }
          ds_insert_st(&ws->ds[depth], v, nd, ws->in_d, ws->stamp[depth]);
          fed = 1;
        }
      }
    }
    if (!fed)
      break;
  }

  ds_free(&ws->ds[depth]);
  r.boundary = best;
  r.u = uv->v;
  r.u_len = uv->len;
  return r;
}

static dmmsy_status bound_run(const CSRGraph *g, const node_t *src,
                              const weight_t *seed_d, node_t len_src,
                              weight_t B, weight_t *d_out, node_t *pr_out,
                              dmmsy_workspace *owner) {
  Params p = get_params(g->n);
  BoundWS *ws = bound_ws_ensure(owner, g->n);
  weight_t Beff = (B == 0) ? WEIGHT_MAX : B;

  for (node_t i = 0; i < g->n; i++) {
    ws->d[i] = WEIGHT_MAX;
    ws->pr[i] = NODE_MAX;
  }
  memset(ws->in_u, 0, g->n); // the complete set is per call, not per level
  NVec *sv = &ws->sv[0];
  sv->len = 0;
  for (node_t i = 0; i < len_src; i++) {
    if (seed_d[i] == WEIGHT_MAX)
      continue;
    ws->d[src[i]] = seed_d[i];
    if (seed_d[i] <= Beff) {
      nv_need(sv, 1);
      sv->v[sv->len++] = src[i];
    }
  }
  if (sv->len == 0) {
    // No labelled seed within budget: keep each seed's given label and stop.
    if (d_out)
      memcpy(d_out, ws->d, sizeof(weight_t) * g->n);
    if (pr_out)
      memcpy(pr_out, ws->pr, sizeof(node_t) * g->n);
    return DMMSY_OK;
  }

  node_t l = 0;
  while (l < BOUND_MAX_DEPTH - 1 && (uint64_t)l * p.t < 63 &&
         (((uint64_t)1) << ((uint64_t)l * p.t)) < (uint64_t)g->n)
    l++;
  if (l >= BOUND_MAX_DEPTH)
    l = BOUND_MAX_DEPTH - 1;

  SubResult r = bmssp(g, l, Beff, sv->v, sv->len, ws, p, 0);
  (void)r;

  for (;;) {
    int changed = 0;
    for (node_t u = 0; u < g->n; u++) {
      if (ws->d[u] == WEIGHT_MAX)
        continue;
      for (node_t e = g->offset[u]; e < g->offset[u + 1]; e++) {
        node_t v = g->edges[e].v;
        weight_t nd = ws->d[u] + g->edges[e].w;
        if (nd <= Beff && nd < ws->d[v]) {
          ws->d[v] = nd;
          ws->pr[v] = u;
          changed = 1;
        }
      }
    }
    if (!changed)
      break;
  }

  if (d_out)
    memcpy(d_out, ws->d, sizeof(weight_t) * g->n);
  if (pr_out)
    memcpy(pr_out, ws->pr, sizeof(node_t) * g->n);
  return DMMSY_OK;
}

dmmsy_status bmsp_dmssy(const CSRGraph *g, const node_t *src,
                        const weight_t *seed_d, node_t len_src, weight_t B,
                        weight_t *d_out, node_t *pr_out) {
  dmmsy_status st =
      dmmsy_check_multi(g, src, seed_d, len_src, B, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return bound_run(g, src, seed_d, len_src, B, d_out, pr_out,
                   dmmsy_ws_thread_or(NULL));
}

dmmsy_status bmsp_dmssy_ws(dmmsy_workspace *ws, const CSRGraph *g,
                           const node_t *src, const weight_t *seed_d,
                           node_t len_src, weight_t B, weight_t *d_out,
                           node_t *pr_out) {
  if (ws == NULL)
    return DMMSY_ERR_NULL_WORKSPACE;
  dmmsy_status st =
      dmmsy_check_multi(g, src, seed_d, len_src, B, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return bound_run(g, src, seed_d, len_src, B, d_out, pr_out, ws);
}

dmmsy_status ssp_dmssy(const CSRGraph *g, node_t src, weight_t *d_out,
                       node_t *pr_out) {
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  node_t s = src;
  weight_t z = 0.0;
  return bound_run(g, &s, &z, 1, 0, d_out, pr_out, dmmsy_ws_thread_or(NULL));
}

dmmsy_status ssp_dmssy_ws(dmmsy_workspace *ws, const CSRGraph *g, node_t src,
                          weight_t *d_out, node_t *pr_out) {
  if (ws == NULL)
    return DMMSY_ERR_NULL_WORKSPACE;
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  node_t s = src;
  weight_t z = 0.0;
  return bound_run(g, &s, &z, 1, 0, d_out, pr_out, ws);
}
