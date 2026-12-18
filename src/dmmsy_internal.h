// dmmsy_internal.h -- shared between the engines and workspace.c, not part of
// the public API. Nothing outside src/ should include this.
//
// It carries the four things that had nowhere to live before the workspace
// became caller-owned: the slot ids the container hands out, the container's
// accessors, the shared argument validation behind the F3 status codes, and the
// one place that decides whether a call uses the caller's workspace or the
// thread-local one. Keeping that last decision in a single function is what
// stops the six entry points from drifting apart in their error handling.

#ifndef DMMSY_INTERNAL_H
#define DMMSY_INTERNAL_H

#include "../include/common.h"

// Engine slots. The order is internal; nothing outside src/ may depend on it.
// One definition, here, so the container and the four engines cannot drift.
typedef enum {
  DMMSY_SLOT_DIJ = 0,
  DMMSY_SLOT_OPT,
  DMMSY_SLOT_RES,
  DMMSY_SLOT_DIAL,
  DMMSY_SLOT_BOUND,
  DMMSY_SLOT_DUAN7,
  DMMSY_SLOT_BPATH,
  DMMSY_SLOT_COUNT
} dmmsy_slot;

void *dmmsy_ws_get(dmmsy_workspace *ws, int slot);
const void *dmmsy_ws_get_const(const dmmsy_workspace *ws, int slot);
// Stores p and takes ownership of it. Anything the slot already held is
// released through its own destructor first, so replacing an occupant cannot
// leak and a caller must not free the old one itself -- doing both is a
// double free. Passing the same pointer that is already stored is a no-op
// apart from the destructor bookkeeping.
void dmmsy_ws_put(dmmsy_workspace *ws, int slot, void *p, void (*dtor)(void *));

// Returns the caller's workspace, or the thread's own when ws is NULL. The
// engines call this once at the top of every entry point, which is why a NULL
// here is never itself an error for the thread-local forms -- only the _ws
// forms reject NULL, because a caller who passed a workspace and silently got
// a different one has a bug only they can see.
dmmsy_workspace *dmmsy_ws_thread_or(dmmsy_workspace *ws);

// The shared argument validation behind the F3 status codes. Both return the
// same dmmsy_status the engines return, so no entry point has to translate
// between the two.
dmmsy_status dmmsy_check_single(const CSRGraph *g, node_t src,
                                const void *d_out, const void *pr_out);
dmmsy_status dmmsy_check_multi(const CSRGraph *g, const node_t *src,
                               const weight_t *seed_d, node_t len_src,
                               weight_t B, const void *d_out,
                               const void *pr_out);

#endif // DMMSY_INTERNAL_H
