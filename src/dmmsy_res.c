#include "../include/common.h"
#include "dmmsy_internal.h"
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  weight_t *d;
  node_t *pr;
  HeapNode *h_nodes;
  node_t *h_pos;
  node_t *dirty_h;
  node_t dh_cnt; // entries dirty_h covered, for the next phase's reset
  node_t *dirty_d;
  node_t ds_cnt;
  node_t **piv_bufs;
  node_t max_depth;
  node_t *active_buf;
  node_t n;
} ResearchWorkspace;

static void res_ws_free(void *p) {
  ResearchWorkspace *ws = (ResearchWorkspace *)p;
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
  free(ws->active_buf);
  free(ws);
}

static ResearchWorkspace *get_research_ws(dmmsy_workspace *owner, node_t n,
                                          Params p) {
  ResearchWorkspace *ws =
      (ResearchWorkspace *)dmmsy_ws_get(owner, DMMSY_SLOT_RES);
  // Rebuilding drops the local pointer rather than recursing. A recursive
  // call would re-read the slot and rebuild from the occupant this one is
  // about to replace, so the release happens exactly once -- in
  // dmmsy_ws_put, below -- and nothing reads the slot in between.
  if (ws != NULL && ws->n != n) {
    ws = NULL;
  }
  if (ws == NULL) {
    ws = (ResearchWorkspace *)xmalloc(sizeof(ResearchWorkspace));
    ws->n = n;
    ws->d = (weight_t *)xmalloc(sizeof(weight_t) * n);
    ws->pr = (node_t *)xmalloc(sizeof(node_t) * n);
    ws->h_nodes = (HeapNode *)xmalloc(sizeof(HeapNode) * (n + 1));
    ws->h_pos = (node_t *)xcalloc(n, sizeof(node_t)); // zeroed
    ws->dirty_h = (node_t *)xmalloc(sizeof(node_t) * n);
    ws->dh_cnt = 0;
    ws->dirty_d = (node_t *)xmalloc(sizeof(node_t) * n);
    ws->ds_cnt = 0;
    ws->active_buf = (node_t *)xmalloc(sizeof(node_t) * n);

    ws->max_depth = p.t + 2;
    ws->piv_bufs = (node_t **)xmalloc(sizeof(node_t *) * ws->max_depth);
    node_t buf_size = p.k > 4 ? p.k : 4;

    for (node_t i = 0; i < ws->max_depth; i++) {
      ws->piv_bufs[i] = (node_t *)xmalloc(sizeof(node_t) * buf_size);
    }
    for (node_t i = 0; i < n; i++) {
      ws->d[i] = WEIGHT_MAX;
      ws->pr[i] = NODE_MAX;
    }
    dmmsy_ws_put(owner, DMMSY_SLOT_RES, ws, res_ws_free);
  }
  return ws;
}

static inline void bmsp_research(const CSRGraph *g, const node_t *src,
                                 node_t src_len, weight_t B, node_t dp,
                                 ResearchWorkspace *ws, Params p) {
  if (dp >= p.t || src_len <= p.k) {
    // Reset only the heap positions the previous phase dirtied: the dirty
    // list is exactly the set of positions taken, and zeroing all of n per
    // phase is the O(n) cost the sibling engine's incremental reset
    // exists to avoid.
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
    // budget keeps whatever it carries but does not expand.
    const bool bounded = (B > 0.0);
    const weight_t bound_f = bounded ? B : WEIGHT_MAX;

    for (node_t i = 0; i < src_len; i++) {
      node_t s = src[i];
      weight_t ds = ws->d[s];
      if (ds == WEIGHT_MAX || (bounded && ds > B))
        continue;
      push_dec(&h, &sz, &dcnt, s, ds);
    }

    while (sz > 0) {
      weight_t du;
      node_t u;
      pop_min(&h, &sz, &du, &u);

      if (du > ws->d[u])
        continue;

      node_t si = g->offset[u], ei = g->offset[u + 1];
      for (node_t i = si; i < ei; i++) {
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
          push_dec(&h, &sz, &dcnt, v, nd);
        }
      }
    }
    ws->dh_cnt = dcnt;
    return;
  }

  node_t np = (src_len < p.k) ? src_len : p.k;
  // See dmmsy_opt.c: unreachable (p.k >= 4 and src_len > p.k here), but guarded
  // so clang --analyze can prove it rather than report core.DivideZero (D5).
  if (np == 0)
    return;
  node_t *pivots = ws->piv_bufs[dp + 2];
  node_t step = src_len / np;
  if (step == 0)
    step = 1;
  node_t curr_np = 0;
  node_t bound = src_len < (step * p.k) ? src_len : (step * p.k);

  for (node_t i = 0; i < bound; i += step) {
    pivots[curr_np++] = src[i];
  }

  bmsp_research(g, pivots, curr_np, B, dp + 1, ws, p);

  // Same incremental reset as the base case above.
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
  const bool bounded = (B > 0.0); // B == 0 means unbounded, as in the contract

  for (node_t i = 0; i < src_len; i++) {
    node_t s = src[i];
    // B bounds the LABEL inclusively: a seed sitting exactly at B is
    // labelled and in the phase, only its relaxations fall out of budget.
    if (!bounded || ws->d[s] <= B) {
      push_dec(&h, &sz, &dcnt, s, ws->d[s]);
    }
  }

  while (sz > 0) {
    weight_t du;
    node_t u;
    pop_min(&h, &sz, &du, &u);

    if (du > ws->d[u])
      continue;

    node_t si = g->offset[u], ei = g->offset[u + 1];
    for (node_t i = si; i < ei; i++) {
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
        push_dec(&h, &sz, &dcnt, v, nd);
      }
    }
  }
  ws->dh_cnt = dcnt;
}

static dmmsy_status ssp_duan_research_run(const CSRGraph *g, node_t src,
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
  ResearchWorkspace *ws = get_research_ws(owner, g->n, p);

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

  ws->ds_cnt = 1;
  ws->d[src] = 0.0;
  ws->pr[src] = NODE_MAX;
  ws->dirty_d[0] = src;

  double log2_n1 = log2((double)(g->n + 1));
  (void)log2_n1; // the SSSP call asks for the unbounded case explicitly
  weight_t B = 0.0;

  ws->active_buf[0] = src;

  bmsp_research(g, ws->active_buf, 1, B, 0, ws, p);

  if (d_out)
    memcpy(d_out, ws->d, sizeof(weight_t) * g->n);
  if (pr_out)
    memcpy(pr_out, ws->pr, sizeof(node_t) * g->n);
  return DMMSY_OK;
}

dmmsy_status ssp_duan_research(const CSRGraph *g, node_t src, weight_t *d_out,
                               node_t *pr_out) {
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return ssp_duan_research_run(g, src, d_out, pr_out, dmmsy_ws_thread_or(NULL));
}

dmmsy_status ssp_duan_research_ws(dmmsy_workspace *ws, const CSRGraph *g,
                                  node_t src, weight_t *d_out, node_t *pr_out) {
  if (ws == NULL)
    return DMMSY_ERR_NULL_WORKSPACE;
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return ssp_duan_research_run(g, src, d_out, pr_out, ws);
}

// The multi-source face of the same composition: bmsp_research's
// recursion and budget semantics over a caller-supplied seeded set, on
// the heap. The contract is bmsp_bpath's -- in-budget labels exact,
// nothing labelled past B beyond the seeds' own given labels, B = 0
// unbounded -- because it is the same decomposition with a different
// Phase.
static dmmsy_status bmsp_duan_research_run(const CSRGraph *g, const node_t *src,
                                           const weight_t *seed_d,
                                           node_t len_src, weight_t B,
                                           weight_t *d_out, node_t *pr_out,
                                           dmmsy_workspace *owner) {
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");
  if (dmmsy_degenerate(g, src, seed_d, len_src, d_out, pr_out))
    return DMMSY_OK;

  Params p = get_params(g->n);
  ResearchWorkspace *ws = get_research_ws(owner, g->n, p);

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

  bmsp_research(g, src, len_src, B, 0, ws, p);

  if (d_out)
    memcpy(d_out, ws->d, sizeof(weight_t) * g->n);
  if (pr_out)
    memcpy(pr_out, ws->pr, sizeof(node_t) * g->n);
  return DMMSY_OK;
}

dmmsy_status bmsp_duan_research(const CSRGraph *g, const node_t *src,
                                const weight_t *seed_d, node_t len_src,
                                weight_t B, weight_t *d_out, node_t *pr_out) {
  dmmsy_status st =
      dmmsy_check_multi(g, src, seed_d, len_src, B, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return bmsp_duan_research_run(g, src, seed_d, len_src, B, d_out, pr_out,
                                dmmsy_ws_thread_or(NULL));
}

dmmsy_status bmsp_duan_research_ws(dmmsy_workspace *ws, const CSRGraph *g,
                                   const node_t *src, const weight_t *seed_d,
                                   node_t len_src, weight_t B, weight_t *d_out,
                                   node_t *pr_out) {
  if (ws == NULL)
    return DMMSY_ERR_NULL_WORKSPACE;
  dmmsy_status st =
      dmmsy_check_multi(g, src, seed_d, len_src, B, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return bmsp_duan_research_run(g, src, seed_d, len_src, B, d_out, pr_out, ws);
}
