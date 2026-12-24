// Reusable caller-owned workspace container and shared argument validation.

#include "../include/common.h"
#include "dmmsy_internal.h"

#include <stddef.h>
#include <stdlib.h>
#include <string.h>

struct dmmsy_workspace {
  void *slot[DMMSY_SLOT_COUNT];
  void (*dtor[DMMSY_SLOT_COUNT])(void *);
};

dmmsy_workspace *dmmsy_workspace_create(void) {
  dmmsy_workspace *ws = (dmmsy_workspace *)xcalloc(1, sizeof(dmmsy_workspace));
  return ws;
}

void dmmsy_workspace_reset(dmmsy_workspace *ws) {
  if (ws == NULL)
    return;
  for (int i = 0; i < DMMSY_SLOT_COUNT; i++) {
    if (ws->slot[i] != NULL && ws->dtor[i] != NULL)
      ws->dtor[i](ws->slot[i]);
    ws->slot[i] = NULL;
    ws->dtor[i] = NULL;
  }
}

void dmmsy_workspace_destroy(dmmsy_workspace *ws) {
  if (ws == NULL)
    return;
  dmmsy_workspace_reset(ws);
  free(ws);
}

void *dmmsy_ws_get(dmmsy_workspace *ws, int slot) {
  if (ws == NULL || slot < 0 || slot >= DMMSY_SLOT_COUNT)
    return NULL;
  return ws->slot[slot];
}

const void *dmmsy_ws_get_const(const dmmsy_workspace *ws, int slot) {
  if (ws == NULL || slot < 0 || slot >= DMMSY_SLOT_COUNT)
    return NULL;
  return ws->slot[slot];
}

void dmmsy_ws_put(dmmsy_workspace *ws, int slot, void *p,
                  void (*dtor)(void *)) {
  if (ws == NULL || slot < 0 || slot >= DMMSY_SLOT_COUNT)
    return;
  if (ws->slot[slot] != NULL && ws->slot[slot] != p && ws->dtor[slot] != NULL)
    ws->dtor[slot](ws->slot[slot]);
  ws->slot[slot] = p;
  ws->dtor[slot] = dtor;
}

static DMMSY_THREAD_LOCAL dmmsy_workspace *thread_ws = NULL;

dmmsy_workspace *dmmsy_ws_thread_or(dmmsy_workspace *ws) {
  if (ws != NULL)
    return ws;
  if (thread_ws == NULL)
    thread_ws = dmmsy_workspace_create();
  return thread_ws;
}

void dmmsy_workspace_thread_release(void) {
  if (thread_ws != NULL) {
    dmmsy_workspace_destroy(thread_ws);
    thread_ws = NULL;
  }
}

const char *dmmsy_status_str(dmmsy_status s) {
  switch (s) {
  case DMMSY_OK:
    return "ok";
  case DMMSY_ERR_NULL_GRAPH:
    return "graph pointer is NULL";
  case DMMSY_ERR_NULL_OUTPUT:
    return "distance output is NULL";
  case DMMSY_ERR_BAD_SOURCE:
    return "source is outside [0, n)";
  case DMMSY_ERR_NO_SEEDS:
    return "len_src is zero";
  case DMMSY_ERR_NULL_SEEDS:
    return "seed array pointer is NULL";
  case DMMSY_ERR_DUPLICATE_SEEDS:
    return "src[] contains a repeated vertex";
  case DMMSY_ERR_BAD_BUDGET:
    return "budget is negative";
  case DMMSY_ERR_NULL_WORKSPACE:
    return "workspace pointer is NULL";
  case DMMSY_ERR_TRUNCATED:
    return "the run was cut short: an internal bound fired and the answer is "
           "not a complete one";
  default:
    return "unknown status";
  }
}

dmmsy_status dmmsy_check_single(const CSRGraph *g, node_t src,
                                const void *d_out, const void *pr_out) {
  (void)pr_out; // optional; see the contract note on the engines
  if (g == NULL)
    return DMMSY_ERR_NULL_GRAPH;
  if (d_out == NULL)
    return DMMSY_ERR_NULL_OUTPUT;
  if (src >= g->n)
    return DMMSY_ERR_BAD_SOURCE;
  return DMMSY_OK;
}

dmmsy_status dmmsy_check_multi(const CSRGraph *g, const node_t *src,
                               const weight_t *seed_d, node_t len_src,
                               weight_t B, const void *d_out,
                               const void *pr_out) {
  (void)pr_out;
  if (g == NULL)
    return DMMSY_ERR_NULL_GRAPH;
  if (d_out == NULL)
    return DMMSY_ERR_NULL_OUTPUT;
  if (len_src == 0)
    return DMMSY_ERR_NO_SEEDS;
  if (src == NULL || seed_d == NULL)
    return DMMSY_ERR_NULL_SEEDS;
  if (!(B >= 0.0)) // also catches NaN
    return DMMSY_ERR_BAD_BUDGET;
  for (node_t i = 0; i < len_src; i++) {
    if (src[i] >= g->n)
      return DMMSY_ERR_BAD_SOURCE;
    for (node_t j = i + 1; j < len_src; j++)
      if (src[i] == src[j])
        return DMMSY_ERR_DUPLICATE_SEEDS;
  }
  return DMMSY_OK;
}
