// workspace.c -- the caller-owned scratch container .
//
// Every engine in src/ keeps a thread-local workspace so that the zero-setup
// call sites (ssp_bpath(g, src, d, pr)) keep working. That thread-local
// indirection is what F2 is about: it makes the reuse contract untestable from
// outside, it stops two engines or two graphs from running side by side, and it
// puts an unbounded allocation behind a call that looks like a pure function.
//
// This file adds the explicit form without removing the implicit one. A
// dmmsy_workspace is a small container of engine-private slots; each engine
// registers its storage and its destructor the first time it needs them, so
// the container stays ignorant of what any engine allocates inside it. That is
// why this is not a header full of struct definitions: the engines' layouts are
// their own business and change for their own reasons.
//
// Laziness is preserved deliberately. dmmsy_workspace_create() allocates the
// container and nothing else, because a caller who only ever runs one engine
// should not pay for the other three's buffers -- which is exactly what the
// thread-local arrangement did.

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
  // Release whatever the slot held. Replacing an occupant without running its
  // destructor leaks, and leaving that to the caller meant every one of the
  // four engines had to free first -- which left the slot pointing at memory
  // already handed back to the allocator until this line overwrote it. Doing
  // it here makes the correct thing the default and closes that window. The
  // `!= p` guard is for a re-put of the same pointer, which would otherwise
  // free what is about to be stored.
  if (ws->slot[slot] != NULL && ws->slot[slot] != p && ws->dtor[slot] != NULL)
    ws->dtor[slot](ws->slot[slot]);
  ws->slot[slot] = p;
  ws->dtor[slot] = dtor;
}

// The implicit form's storage. One per thread, shared by all four engines --
// which is what it always was, except that the pointer to it was duplicated
// into four files that each had to remember not to leak it. Sharing the
// container does not share a workspace between engines: the slots are separate,
// so two engines on one thread each get their own buffers, exactly as before.
static DMMSY_THREAD_LOCAL dmmsy_workspace *thread_ws = NULL;

dmmsy_workspace *dmmsy_ws_thread_or(dmmsy_workspace *ws) {
  if (ws != NULL)
    return ws;
  if (thread_ws == NULL)
    thread_ws = dmmsy_workspace_create();
  return thread_ws;
}

// Releases the calling thread's implicit workspace. A caller that used the
// no-workspace entry points and wants the buffers back should call this before
// exiting -- the alternative is a process-lifetime allocation that a leak
// checker reports and a long-running process never reclaims.
//
// This is not automatic on purpose: registering an atexit handler inside a
// library is a side effect a caller did not ask for and cannot decline, and it
// would fire on whichever thread happened to exit last.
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

// --- argument validation shared by every entry point ---------------------
//
// F3's whole content is here: what used to be a NULL dereference or an
// out-of-range read is now a value the caller can branch on. These checks are
// O(1) except for the seed scan, which is O(len_src^2) -- acceptable because
// len_src is the number of sources a caller chose to pass, and it is bounded
// by the pivot list size p.k for every recursive call.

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
