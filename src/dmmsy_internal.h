// Shared internal declarations for the DMSSY and Dial engines.

#ifndef DMMSY_INTERNAL_H
#define DMMSY_INTERNAL_H

#include "../include/common.h"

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
void dmmsy_ws_put(dmmsy_workspace *ws, int slot, void *p, void (*dtor)(void *));

dmmsy_workspace *dmmsy_ws_thread_or(dmmsy_workspace *ws);

dmmsy_status dmmsy_check_single(const CSRGraph *g, node_t src,
                                const void *d_out, const void *pr_out);
dmmsy_status dmmsy_check_multi(const CSRGraph *g, const node_t *src,
                               const weight_t *seed_d, node_t len_src,
                               weight_t B, const void *d_out,
                               const void *pr_out);

#endif // DMMSY_INTERNAL_H
