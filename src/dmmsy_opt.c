#include "../include/common.h"
#include "dmmsy_internal.h"
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  weight_t *d;
  node_t *pr;
  HeapNode *h_nodes; // n + 1
  node_t *h_pos;     // n
  node_t *dirty_h;   // n
  node_t dh_cnt;
  node_t *dirty_d; // n
  node_t ds_cnt;
  node_t **piv_bufs; // Number of max depth levels
  node_t max_depth;
  node_t n;
} WorkSpace;

static void opt_ws_free(void *p) {
  WorkSpace *ws = (WorkSpace *)p;
  if (ws == NULL)
    return;
  for (node_t i = 0; i < ws->max_depth; i++)
    free(ws->piv_bufs[i]);
  free(ws->piv_bufs);
  free(ws->d);
  free(ws->pr);
  free(ws->h_nodes);
  free(ws->h_pos);
  free(ws->dirty_h);
  free(ws->dirty_d);
  free(ws);
}

static WorkSpace *get_workspace(dmmsy_workspace *owner, node_t n, Params p) {
  WorkSpace *ws = (WorkSpace *)dmmsy_ws_get(owner, DMMSY_SLOT_OPT);
  if (ws != NULL && ws->n != n) {
    // The put below releases the occupant this one replaces; freeing it here
    // would leave the slot naming freed memory.
    ws = NULL;
  }
  if (ws == NULL) {
    ws = (WorkSpace *)xmalloc(sizeof(WorkSpace));
    ws->n = n;
    ws->d = (weight_t *)xmalloc(sizeof(weight_t) * n);
    ws->pr = (node_t *)xmalloc(sizeof(node_t) * n);
    ws->h_nodes = (HeapNode *)xmalloc(sizeof(HeapNode) * (n + 1));
    ws->h_pos = (node_t *)xmalloc(sizeof(node_t) * n);
    ws->dirty_h = (node_t *)xmalloc(sizeof(node_t) * n);
    ws->dh_cnt = 0;
    ws->dirty_d = (node_t *)xmalloc(sizeof(node_t) * n);
    ws->ds_cnt = 0;

    ws->max_depth = p.t + 2;
    ws->piv_bufs = (node_t **)xmalloc(sizeof(node_t *) * ws->max_depth);
    node_t buf_size = p.k > 4 ? p.k : 4;

    for (node_t i = 0; i < ws->max_depth; i++) {
      ws->piv_bufs[i] = (node_t *)xmalloc(sizeof(node_t) * buf_size);
    }

    // Final init
    for (node_t i = 0; i < n; i++)
      ws->h_pos[i] = 0;
    for (node_t i = 0; i < n; i++) {
      ws->d[i] = WEIGHT_MAX;
      ws->pr[i] = NODE_MAX;
    }
    dmmsy_ws_put(owner, DMMSY_SLOT_OPT, ws, opt_ws_free);
  }
  return ws;
}

static inline void bmsp_rec(const CSRGraph *g, const node_t *src_buf,
                            node_t off_src, node_t len_src, weight_t B,
                            node_t dp, WorkSpace *ws, Params p) {
  if (dp >= p.t || len_src <= p.k) {
    if (ws->dh_cnt > 0) {
      for (node_t i = 0; i < ws->dh_cnt; i++)
        ws->h_pos[ws->dirty_h[i]] = 0;
      ws->dh_cnt = 0;
    }

    Fast4AryHeap h;
    h.nodes = ws->h_nodes;
    h.pos = ws->h_pos;
    h.dirty = ws->dirty_h;
    h.max_size = g->n;

    node_t sz = 0, dcnt = 0;
    // B == 0 means unbounded, as in the contract; B bounds the LABEL
    // inclusively. A seed with no label (WEIGHT_MAX) or one above the
    // budget keeps whatever it carries but does not expand -- exactly the
    // phase contract the Dial executor implements.
    const bool bounded = (B > 0.0);
    const weight_t bound_f = bounded ? B : WEIGHT_MAX;

    for (node_t i = 0; i < len_src; i++) {
      node_t s = src_buf[off_src + i];
      weight_t ds = ws->d[s];
      if (ds == WEIGHT_MAX || (bounded && ds > B))
        continue;
      push_dec(&h, &sz, &dcnt, s, ds);
    }
    ws->dh_cnt = dcnt;

    while (sz > 0) {
      weight_t du;
      node_t u;
      pop_min(&h, &sz, &du, &u);

      if (du > ws->d[u])
        continue;

      node_t u_off = g->offset[u];
      node_t u_end = g->offset[u + 1];

      for (node_t i = u_off; i < u_end; i++) {
        node_t v = g->edges[i].v;
        weight_t w = g->edges[i].w;
        weight_t nd = du + w;

        if (nd < ws->d[v]) {
          // Out-of-budget vertices are not labelled at all: the contract
          // writes only labels <= B beyond the seeds.
          if (nd > bound_f)
            continue;
          if (ws->d[v] == WEIGHT_MAX) {
            ws->dirty_d[ws->ds_cnt++] = v;
          }
          ws->d[v] = nd;
          ws->pr[v] = u;
          push_dec(&h, &sz, &ws->dh_cnt, v, nd);
        }
      }
    }
    return;
  }

  node_t np = (len_src < p.k) ? len_src : p.k;
  // np == 0 would need len_src == 0 and p.k == 0. get_params floors k at 4, and
  // this branch is only reached when len_src > p.k, so it cannot happen -- but
  // "the analyzer could not prove it" is a weaker guarantee than a check.
  // clang --analyze reports core.DivideZero here without this guard (D5).
  if (np == 0)
    return;
  node_t *pivots = ws->piv_bufs[dp + 2];
  node_t step = len_src / np;
  if (step == 0)
    step = 1;

  node_t curr_np = 0;
  node_t bound = len_src < (step * p.k) ? len_src : (step * p.k);

  for (node_t i = 0; i < bound; i += step) {
    pivots[curr_np++] = src_buf[off_src + i];
  }

  bmsp_rec(g, pivots, 0, curr_np, B, dp + 1, ws, p);

  // Main loop processing
  if (ws->dh_cnt > 0) {
    for (node_t i = 0; i < ws->dh_cnt; i++)
      ws->h_pos[ws->dirty_h[i]] = 0;
    ws->dh_cnt = 0;
  }

  Fast4AryHeap h;
  h.nodes = ws->h_nodes;
  h.pos = ws->h_pos;
  h.dirty = ws->dirty_h;
  h.max_size = g->n;

  node_t sz = 0, dcnt = 0;
  bool has_work = false;

  const bool bounded = (B > 0.0); // B == 0 means unbounded, as in the contract

  for (node_t i = 0; i < len_src; i++) {
    node_t s = src_buf[off_src + i];
    weight_t dv = ws->d[s];
    // B bounds the LABEL inclusively: a seed sitting exactly at B is
    // labelled and in the phase, only its relaxations fall out of budget.
    if (!bounded || dv <= B) {
      push_dec(&h, &sz, &dcnt, s, dv);
      has_work = true;
    }
  }
  ws->dh_cnt = dcnt;

  if (!has_work)
    return;

  while (sz > 0) {
    weight_t du;
    node_t u;
    pop_min(&h, &sz, &du, &u);

    if (du > ws->d[u])
      continue;

    node_t u_off = g->offset[u];
    node_t u_end = g->offset[u + 1];

    for (node_t i = u_off; i < u_end; i++) {
      node_t v = g->edges[i].v;
      weight_t w = g->edges[i].w;
      weight_t nd = du + w;

      if (nd < ws->d[v]) {
        // Out-of-budget vertices are not labelled at all: the contract
        // writes only labels <= B beyond the seeds, and a phase that
        // labelled past B would copy them out as if they were answers.
        if (bounded && nd > B)
          continue;
        if (ws->d[v] == WEIGHT_MAX) {
          ws->dirty_d[ws->ds_cnt++] = v;
        }
        ws->d[v] = nd;
        ws->pr[v] = u;
        push_dec(&h, &sz, &ws->dh_cnt, v, nd);
      }
    }
  }
}

static dmmsy_status ssp_duan_run(const CSRGraph *g, node_t src, weight_t *d_out,
                                 node_t *pr_out, dmmsy_workspace *owner) {
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");
  {
    const node_t one_src[1] = {src};
    const weight_t one_label[1] = {0.0};
    if (dmmsy_degenerate(g, one_src, one_label, 1, d_out, pr_out))
      return DMMSY_OK;
  }

  Params p = get_params(g->n);
  WorkSpace *ws = get_workspace(owner, g->n, p);

  if (ws->ds_cnt > (g->n >> 2)) {
    for (node_t i = 0; i < g->n; i++) {
      ws->d[i] = WEIGHT_MAX;
      ws->pr[i] = NODE_MAX;
    }
  } else {
    for (node_t i = 0; i < ws->ds_cnt; i++) {
      node_t idx = ws->dirty_d[i];
      ws->d[idx] = WEIGHT_MAX;
      ws->pr[idx] = NODE_MAX;
    }
  }

  ws->ds_cnt = 1;
  ws->d[src] = 0.0;
  ws->pr[src] = NODE_MAX;
  ws->dirty_d[0] = src;
  // Deliberately do NOT zero dh_cnt here: bmsp_rec's leading cleanup
  // uses it to clear the h_pos entries left dirty by the previous call.
  // Zeroing it first would skip that cleanup and leave stale positions
  // behind, which push_dec then reads as live heap indices.

  double log2_n1 = log2((double)(g->n + 1));
  (void)log2_n1; // the SSSP call asks for the unbounded case explicitly
  weight_t B = 0.0;

  ws->piv_bufs[1][0] = src;
  bmsp_rec(g, ws->piv_bufs[1], 0, 1, B, 0, ws, p);

  if (d_out)
    memcpy(d_out, ws->d, sizeof(weight_t) * g->n);
  if (pr_out)
    memcpy(pr_out, ws->pr, sizeof(node_t) * g->n);
  return DMMSY_OK;
}

dmmsy_status ssp_duan(const CSRGraph *g, node_t src, weight_t *d_out,
                      node_t *pr_out) {
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return ssp_duan_run(g, src, d_out, pr_out, dmmsy_ws_thread_or(NULL));
}

dmmsy_status ssp_duan_ws(dmmsy_workspace *ws, const CSRGraph *g, node_t src,
                         weight_t *d_out, node_t *pr_out) {
  if (ws == NULL)
    return DMMSY_ERR_NULL_WORKSPACE;
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return ssp_duan_run(g, src, d_out, pr_out, ws);
}

// The multi-source face of the same composition: bmsp_rec's recursion and
// budget semantics over a caller-supplied seeded set, on the heap. The
// contract is bmsp_bpath's -- in-budget labels exact, nothing labelled
// past B beyond the seeds' own given labels, B = 0 unbounded -- because it
// is the same decomposition with a different Phase.
static dmmsy_status bmsp_duan_run(const CSRGraph *g, const node_t *src,
                                  const weight_t *seed_d, node_t len_src,
                                  weight_t B, weight_t *d_out, node_t *pr_out,
                                  dmmsy_workspace *owner) {
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");
  if (dmmsy_degenerate(g, src, seed_d, len_src, d_out, pr_out))
    return DMMSY_OK;

  Params p = get_params(g->n);
  WorkSpace *ws = get_workspace(owner, g->n, p);

  if (ws->ds_cnt > (g->n >> 2)) {
    for (node_t i = 0; i < g->n; i++)
      ws->d[i] = WEIGHT_MAX;
    for (node_t i = 0; i < g->n; i++)
      ws->pr[i] = NODE_MAX;
  } else {
    for (node_t i = 0; i < ws->ds_cnt; i++) {
      node_t idx = ws->dirty_d[i];
      ws->d[idx] = WEIGHT_MAX;
      ws->pr[idx] = NODE_MAX;
    }
  }

  ws->ds_cnt = 0;
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    assert(s < g->n && "seed id out of range");
    ws->d[s] = seed_d[i];
    ws->pr[s] = NODE_MAX;
    // Only genuinely labelled seeds join the dirty list: an unlabelled
    // one is already at its reset value.
    if (seed_d[i] != WEIGHT_MAX)
      ws->dirty_d[ws->ds_cnt++] = s;
  }

  bmsp_rec(g, src, 0, len_src, B, 0, ws, p);

  if (d_out)
    memcpy(d_out, ws->d, sizeof(weight_t) * g->n);
  if (pr_out)
    memcpy(pr_out, ws->pr, sizeof(node_t) * g->n);
  return DMMSY_OK;
}

dmmsy_status bmsp_duan(const CSRGraph *g, const node_t *src,
                       const weight_t *seed_d, node_t len_src, weight_t B,
                       weight_t *d_out, node_t *pr_out) {
  dmmsy_status st =
      dmmsy_check_multi(g, src, seed_d, len_src, B, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return bmsp_duan_run(g, src, seed_d, len_src, B, d_out, pr_out,
                       dmmsy_ws_thread_or(NULL));
}

dmmsy_status bmsp_duan_ws(dmmsy_workspace *ws, const CSRGraph *g,
                          const node_t *src, const weight_t *seed_d,
                          node_t len_src, weight_t B, weight_t *d_out,
                          node_t *pr_out) {
  if (ws == NULL)
    return DMMSY_ERR_NULL_WORKSPACE;
  dmmsy_status st =
      dmmsy_check_multi(g, src, seed_d, len_src, B, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return bmsp_duan_run(g, src, seed_d, len_src, B, d_out, pr_out, ws);
}
