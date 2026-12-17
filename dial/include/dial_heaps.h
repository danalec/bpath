/* dial_heaps.h -- the three priority-queue baselines the bucket queue is
 * measured against. Header-only C11.
 *
 *   dial_binary_heap   an array binary min-heap: what std::priority_queue does,
 *                      spelled out so the comparison does not depend on a
 *                      library version.
 *   dial_fourary_heap  the same storage with d = 4, so a sift touches one cache
 *                      line per level instead of two.
 *   dial_pairing_heap  the classic two-pass (pair left-to-right, then meld
 *                      right-to-left) pairing heap.
 *
 * All three expose the same four operations as the bucket queue -- push, pop,
 * empty, and a key accessor -- and all three keep entries that later
 * relaxation has made stale, exactly as the bucket queue does. The Dijkstra
 * loop is therefore literally the same code for every engine; only the queue
 * underneath changes.
 *
 * Ties are broken on the key alone. Comparing the payload as well (as
 * std::priority_queue<pair<long long,int>> does) would make the heap baselines
 * do strictly more work than the bucket queue, which stores no order inside a
 * bucket at all.
 */
#ifndef DIAL_HEAPS_H
#define DIAL_HEAPS_H

/* dial_util.h first: it carries the CRT compatibility defines that have to be
 * visible before any system header declares the functions we call. */
#include "dial_util.h"

#include <stdint.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  int64_t key;
  int32_t val;
} dial_entry;

static inline void dial_entry_grow(dial_entry **a, size_t *cap, size_t need) {
  size_t ncap = *cap ? *cap : 16;
  while (ncap < need)
    ncap *= 2;
  *a = (dial_entry *)dial_xrealloc(*a, ncap * sizeof(dial_entry));
  *cap = ncap;
}

/* ------------------------------------------------------- binary min-heap -- */

typedef struct {
  dial_entry *a;
  size_t size, cap;
  uint64_t pushes, pops;
} dial_binary_heap;

static inline void bh_init(dial_binary_heap *h) {
  memset(h, 0, sizeof(*h));
}
static inline void bh_destroy(dial_binary_heap *h) {
  free(h->a);
  memset(h, 0, sizeof(*h));
}
static inline int bh_empty(const dial_binary_heap *h) {
  return h->size == 0;
}

static inline void bh_push(dial_binary_heap *h, int64_t key, int32_t val) {
  if (h->size == h->cap)
    dial_entry_grow(&h->a, &h->cap, h->size + 1);
  size_t i = h->size++;
  while (i > 0) {
    size_t parent = (i - 1) >> 1;
    if (h->a[parent].key <= key)
      break;
    h->a[i] = h->a[parent];
    i = parent;
  }
  h->a[i].key = key;
  h->a[i].val = val;
  h->pushes++;
}

static inline dial_entry bh_pop(dial_binary_heap *h) {
  dial_entry top = h->a[0];
  h->size--;
  h->pops++;
  if (h->size > 0) {
    dial_entry last = h->a[h->size];
    size_t i = 0;
    for (;;) {
      size_t l = 2 * i + 1, r = l + 1, best = i;
      int64_t bestkey = last.key;
      if (l < h->size && h->a[l].key < bestkey) {
        best = l;
        bestkey = h->a[l].key;
      }
      /* No need to update bestkey for r: bestkey is re-seeded from last.key at
       * the top of every iteration and the loop only reads `best` afterwards.
       */
      if (r < h->size && h->a[r].key < bestkey)
        best = r;
      if (best == i)
        break;
      h->a[i] = h->a[best];
      i = best;
    }
    h->a[i] = last;
  }
  return top;
}

/* --------------------------------------------------------- 4-ary min-heap --
 */

typedef struct {
  dial_entry *a;
  size_t size, cap;
  uint64_t pushes, pops;
} dial_fourary_heap;

#define DIAL_FOURARY 4u

static inline void fh_init(dial_fourary_heap *h) {
  memset(h, 0, sizeof(*h));
}
static inline void fh_destroy(dial_fourary_heap *h) {
  free(h->a);
  memset(h, 0, sizeof(*h));
}
static inline int fh_empty(const dial_fourary_heap *h) {
  return h->size == 0;
}

static inline void fh_push(dial_fourary_heap *h, int64_t key, int32_t val) {
  if (h->size == h->cap)
    dial_entry_grow(&h->a, &h->cap, h->size + 1);
  size_t i = h->size++;
  while (i > 0) {
    size_t parent = (i - 1) / DIAL_FOURARY;
    if (h->a[parent].key <= key)
      break;
    h->a[i] = h->a[parent];
    i = parent;
  }
  h->a[i].key = key;
  h->a[i].val = val;
  h->pushes++;
}

static inline dial_entry fh_pop(dial_fourary_heap *h) {
  dial_entry top = h->a[0];
  h->size--;
  h->pops++;
  if (h->size > 0) {
    dial_entry last = h->a[h->size];
    size_t i = 0;
    for (;;) {
      size_t first = DIAL_FOURARY * i + 1;
      if (first >= h->size)
        break;
      size_t best = first;
      int64_t bestkey = h->a[first].key;
      for (size_t c = first + 1; c < first + DIAL_FOURARY && c < h->size; ++c) {
        if (h->a[c].key < bestkey) {
          best = c;
          bestkey = h->a[c].key;
        }
      }
      if (bestkey >= last.key)
        break;
      h->a[i] = h->a[best];
      i = best;
    }
    h->a[i] = last;
  }
  return top;
}

/* ------------------------------------------------------------ pairing heap --
 */

typedef struct {
  int64_t key;
  int32_t val;
  int32_t child;   /* first child, or -1                                  */
  int32_t sibling; /* next sibling, or -1; the free-list link when dead     */
} dial_pair_node;

typedef struct {
  dial_pair_node *nodes;
  size_t size, cap; /* high-water mark of the node array */
  int32_t root;
  int32_t free_head; /* recycled nodes from popped roots, chained on child */
  int32_t *scratch;
  size_t scratch_cap;
  uint64_t pushes, pops;
} dial_pairing_heap;

static inline void ph_init(dial_pairing_heap *h) {
  memset(h, 0, sizeof(*h));
  h->root = -1;
  h->free_head = -1;
}

static inline void ph_destroy(dial_pairing_heap *h) {
  free(h->nodes);
  free(h->scratch);
  memset(h, 0, sizeof(*h));
  h->root = -1;
  h->free_head = -1;
}

static inline int ph_empty(const dial_pairing_heap *h) {
  return h->root < 0;
}

/* Popped roots are recycled: without this, a 10^7-push run would hold 10^7 live
 * nodes even though only a few hundred are reachable at any moment. */
static inline int32_t ph_alloc(dial_pairing_heap *h) {
  if (h->free_head >= 0) {
    int32_t i = h->free_head;
    h->free_head = h->nodes[i].child;
    return i;
  }
  if (h->size == h->cap) {
    h->cap = h->cap ? h->cap * 2 : 16;
    h->nodes = (dial_pair_node *)dial_xrealloc(h->nodes,
                                               h->cap * sizeof(dial_pair_node));
  }
  return (int32_t)h->size++;
}

static inline void ph_release(dial_pairing_heap *h, int32_t i) {
  h->nodes[i].child = h->free_head;
  h->free_head = i;
}

/* Meld two heaps. No decrease-key is implemented, so nodes carry no parent
 * pointer: stale entries are handled by pushing a duplicate, exactly as the
 * bucket queue does. */
static inline int32_t ph_meld(dial_pairing_heap *h, int32_t a, int32_t b) {
  if (a < 0)
    return b;
  if (b < 0)
    return a;
  for (;;) {
    if (h->nodes[a].key <= h->nodes[b].key) {
      int32_t oldfirst = h->nodes[a].child;
      h->nodes[b].sibling = oldfirst;
      h->nodes[a].child = b;
      return a;
    }
    int32_t t = a;
    a = b;
    b = t;
  }
}

static inline void ph_push(dial_pairing_heap *h, int64_t key, int32_t val) {
  int32_t i = ph_alloc(h);
  h->nodes[i].key = key;
  h->nodes[i].val = val;
  h->nodes[i].child = -1;
  h->nodes[i].sibling = -1;
  h->root = ph_meld(h, h->root, i);
  h->pushes++;
}

static inline dial_entry ph_pop(dial_pairing_heap *h) {
  int32_t r = h->root;
  dial_entry out;
  out.key = h->nodes[r].key;
  out.val = h->nodes[r].val;
  h->pops++;

  /* Detach the whole child list into the scratch buffer. The next pointer must
   * be read before the link is cleared, or the walk stops after one node and
   * the rest of the list stays welded to a dead parent. */
  size_t n = 0;
  int32_t x = h->nodes[r].child;
  h->nodes[r].child = -1;
  while (x >= 0) {
    int32_t next = h->nodes[x].sibling;
    h->nodes[x].sibling = -1;
    if (n == h->scratch_cap) {
      h->scratch_cap = h->scratch_cap ? h->scratch_cap * 2 : 16;
      h->scratch = (int32_t *)dial_xrealloc(h->scratch,
                                            h->scratch_cap * sizeof(int32_t));
    }
    h->scratch[n++] = x;
    x = next;
  }

  /* First pass: meld neighbours left to right. Writes always trail the reads,
   * so overwriting scratch[m] while consuming scratch[i], scratch[i+1] is safe.
   */
  size_t m = 0;
  for (size_t i = 0; i + 1 < n; i += 2)
    h->scratch[m++] = ph_meld(h, h->scratch[i], h->scratch[i + 1]);
  if (n & 1)
    h->scratch[m++] = h->scratch[n - 1];

  /* Second pass: meld the results right to left, deepest pair first. */
  int32_t res = -1;
  for (size_t i = m; i-- > 0;)
    res = ph_meld(h, h->scratch[i], res);
  h->root = res;

  ph_release(h, r);
  return out;
}

#ifdef __cplusplus
}
#endif

#endif /* DIAL_HEAPS_H */
