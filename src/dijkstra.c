#include "../include/common.h"
#include "dmmsy_internal.h"
#include <assert.h>
#include <stdlib.h>

// Dijkstra standard reference implementation. Kept around as a
// performance baseline for the DMSSY family — it's the O(m + n log n)
// bound the DMSSY paper claims to break.
//
// Workspace contract: allocated on first use and reused across calls, rebuilt
// only when n changes, stored in a slot of a caller-owned workspace (the
// thread's own unless one was passed). That is exactly what the DMSSY engines
// do, and it has to match for the comparison to mean anything — the previous
// version called init_heap/free_heap per call, malloc'ing 16n bytes, calloc'ing
// 4n bytes and freeing all three again on every invocation, a handicap no
// engine under test pays.

typedef struct {
  HeapNode *nodes; // n + 1
  node_t *pos;     // n
  node_t *dirty;   // n: every node this call inserted, for the next reset
  node_t dirty_cnt;
  node_t n;
} DijkstraWS;

static void dij_ws_free(void *p) {
  DijkstraWS *ws = (DijkstraWS *)p;
  if (ws == NULL)
    return;
  free(ws->nodes);
  free(ws->pos);
  free(ws->dirty);
  free(ws);
}

// Growth is keyed on n alone, so a caller alternating two graphs of the same
// size pays no rebuild -- that is the whole point of the reuse contract, and
// it is what the hardening suite's C2 stress case asserts.
static DijkstraWS *dij_ws_ensure(dmmsy_workspace *ws, node_t n) {
  DijkstraWS *d = (DijkstraWS *)dmmsy_ws_get(ws, DMMSY_SLOT_DIJ);
  if (d != NULL && d->n != n) {
    // The put below releases the occupant this one replaces. Freeing it here
    // would leave the slot naming memory already handed back to the
    // allocator, which is the window dmmsy_ws_put now closes.
    d = NULL;
  }
  if (d == NULL) {
    d = (DijkstraWS *)xmalloc(sizeof(DijkstraWS));
    d->n = n;
    d->nodes = (HeapNode *)xmalloc(sizeof(HeapNode) * (n + 1));
    d->pos = (node_t *)xcalloc(n, sizeof(node_t)); // 0 means not in heap
    d->dirty = (node_t *)xmalloc(sizeof(node_t) * n);
    d->dirty_cnt = 0;
    dmmsy_ws_put(ws, DMMSY_SLOT_DIJ, d, dij_ws_free);
  }
  return d;
}

static dmmsy_status dijkstra_run(const CSRGraph *g, node_t src, weight_t *d,
                                 node_t *pr, dmmsy_workspace *ws) {
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");
  const node_t one_src[1] = {src};
  const weight_t one_label[1] = {0.0};
  if (dmmsy_degenerate(g, one_src, one_label, 1, d, pr))
    return DMMSY_OK;
  node_t n = g->n;

  // Reset every entry of the CALLER's arrays. A dirty-list reset -- what
  // the DMSSY engines do for their own buffers -- is not sound here: the
  // history lives in the workspace but the buffer does not, so a second
  // caller (or the same caller with another array) hands in contents this
  // engine never wrote and the partial reset walks straight past them.
  // The engines pay the same O(n) on their output memcpy, so the sweep is
  // not a handicap the comparison can see.
  for (node_t i = 0; i < n; i++) {
    d[i] = WEIGHT_MAX;
    if (pr)
      pr[i] = NODE_MAX;
  }

  d[src] = 0;

  DijkstraWS *work = dij_ws_ensure(ws, n);

  // Reset only the positions the previous call dirtied, rather than
  // re-zeroing all n of them the way init_heap's calloc did.
  for (node_t i = 0; i < work->dirty_cnt; i++)
    work->pos[work->dirty[i]] = 0;
  work->dirty_cnt = 0;

  Fast4AryHeap h;
  h.nodes = work->nodes;
  h.pos = work->pos;
  h.dirty = work->dirty;
  h.max_size = n;

  node_t sz = 0, dcnt = 0;
  push_dec(&h, &sz, &dcnt, src, 0.0);

  while (sz > 0) {
    weight_t du;
    node_t u;
    pop_min(&h, &sz, &du, &u);

    if (du > d[u])
      continue;

    node_t u_off = g->offset[u];
    node_t u_end = g->offset[u + 1];

    for (node_t i = u_off; i < u_end; i++) {
      Edge e = g->edges[i];
      node_t v = e.v;
      weight_t w = e.w;
      weight_t nd = du + w;

      if (nd < d[v]) {
        d[v] = nd;
        if (pr)
          pr[v] = u;
        push_dec(&h, &sz, &dcnt, v, nd);
      }
    }
  }

  work->dirty_cnt = dcnt;
  return DMMSY_OK;
}

dmmsy_status dijkstra_ref(const CSRGraph *g, node_t src, weight_t *d,
                          node_t *pr) {
  dmmsy_status st = dmmsy_check_single(g, src, d, pr);
  if (st != DMMSY_OK)
    return st;
  return dijkstra_run(g, src, d, pr, dmmsy_ws_thread_or(NULL));
}

dmmsy_status dijkstra_ref_ws(dmmsy_workspace *ws, const CSRGraph *g, node_t src,
                             weight_t *d, node_t *pr) {
  if (ws == NULL)
    return DMMSY_ERR_NULL_WORKSPACE;
  dmmsy_status st = dmmsy_check_single(g, src, d, pr);
  if (st != DMMSY_OK)
    return st;
  return dijkstra_run(g, src, d, pr, ws);
}
