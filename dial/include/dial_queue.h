/* dial_queue.h -- an improved Dial queue: a circular ring of buckets plus a
 * two-level occupancy bitmap that answers "which bucket comes next" in O(1)
 * word reads without ever naming an empty one.
 *
 * Header-only C11. This file knows nothing about shortest paths, graphs, or
 * Dijkstra: it takes (vertex, integer distance) pairs and returns them in
 * non-decreasing key order, exactly as a priority queue does. It is the piece
 * that is meant to be reused.
 *
 * ------------------------------------------------------------------ layout --
 *
 *   slots      R = next_pow2(window + 2), a power of two, at least 64
 *   buckets[b] a growable int32 array of vertices held at ring slot b
 *   key[b]     the one live key stored in slot b (meaningful when occupied)
 *   occ_0      bitmap over R slots;     bit b set iff buckets[b] is non-empty
 *   occ_1      bitmap over occ_0 words; bit w set iff occ_0[w] is non-zero
 *   cursor     a monotone integer key; cursor_slot = cursor & (R - 1)
 *
 * One super-block spans 64 words of occ_0, i.e. 64 * 64 = 4096 slots.
 *
 * ------------------------------------------------------ the non-aliasing ----
 *
 * Why a ring of O(C) slots is enough, where C = sigma * W:
 *
 * Dijkstra pushes only while draining the cursor. An entry created at cursor c
 * has key d(v) + w with 0 <= w <= W, so it satisfies c <= key <= c + W. Every
 * entry pushed during the drain at c therefore lands in [c, c + W], and every
 * entry already queued was created at some cursor c' <= c, so by induction no
 * live entry is below the current cursor. The worst case for the upper end is a
 * sink that receives sigma in-arcs, each relaxing it to within W of c at once:
 * the whole live set then lies in [c, c + C] with C = sigma * W.
 *
 * That interval holds C + 1 integers. If R >= C + 1 then two distinct live keys
 * cannot be congruent modulo R: congruence forces |q1 - q2| >= R > C, while the
 * window forces |q1 - q2| <= C. Hence the map q -> q mod R is injective on the
 * live set, every entry in a slot carries the same key, `key[b]` is well
 * defined, and a pop from cursor mod R always yields exactly the cursor.
 *
 * Both halves of that argument are enforced here rather than assumed. A push
 * below the cursor, or a push landing on a slot that already holds a different
 * key, is an invariant violation: it is counted in `aliasing_violations` and
 * aborts the run in strict mode. The ring is correct because a violation cannot
 * pass unnoticed, not because the caller was careful.
 *
 * ---------------------------------------------------------- the successor ---
 *
 * next_occupied(b) masks occ_0[b/64] above b. If that word is empty it masks
 * occ_1[b/4096] above b/64 to hop over whole zero words, and walks super-blocks
 * only until one is non-zero. Cost is O(1 + gap/4096) word reads and,
 * crucially, zero inspections of the skipped slots. A linear Dial cursor
 * instead pays one empty-bucket visit per skipped slot, which on a chain with
 * wide weights is the whole running time. Both variants live in this file
 * behind the `linear` flag so the comparison measures the cursor and nothing
 * else.
 *
 * ----------------------------------------------------------------- usage ---
 *
 *   dial_ring_queue q;
 *   dial_queue_init(&q, sigma * W, 1);
 *   dial_queue_push(&q, v, dist);
 *   while (!dial_queue_empty(&q)) {
 *     int32_t u = dial_queue_pop(&q);
 *     int64_t d = dial_queue_last_key(&q);
 *     if (d != dist[u]) continue;          // stale entry
 *     ...
 *   }
 *   dial_queue_destroy(&q);
 *
 * Keys must be integral and non-negative. Rational weights are handled by
 * scaling them to integers before they reach the queue (see dial_graph.h);
 * arbitrary reals have no finite scaling and are out of scope by construction.
 */
#ifndef DIAL_QUEUE_H
#define DIAL_QUEUE_H

/* dial_util.h first: it carries the CRT compatibility defines that have to be
 * visible before any system header declares the functions we call. */
#include "dial_util.h"

#include <stdint.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

/* 64 slots per occ_0 word; 64 words per occ_1 bit; 4096 slots per super-block.
 */
#define DIAL_SLOTS_PER_WORD 64u
#define DIAL_WORDS_PER_SUPER 64u
#define DIAL_SLOTS_PER_SUPER (DIAL_SLOTS_PER_WORD * DIAL_WORDS_PER_SUPER)
#define DIAL_MIN_RING 64u
#define DIAL_MAX_RING_BITS                                                     \
  24u /* hard ceiling: occ_0 at 2^16 words, occ_1 at 2^10 */

/* Vertices are non-negative, so -1 is available as a control return. */
#define DIAL_POP_BUDGET_EXHAUSTED (-1)
#define DIAL_NO_SUCH_SLOT 0xFFFFFFFFu

typedef struct {
  uint64_t pushes; /* insertions                                   */
  uint64_t pops;   /* extractions, stale entries included         */
  uint64_t empty_bucket_visits; /* empty slots tested by the cursor */
  uint64_t bitmap_word_reads; /* occ_0/occ_1 words read by successor queries  */
  uint64_t successor_queries; /* cursor advances                              */
  uint64_t aliasing_violations; /* live-window violations (must stay zero) */
} dial_queue_stats;

/* One bucket: the C spelling of `std::vector<int>`, with room for the first few
 * vertices inline so that the common one-vertex bucket never touches malloc.
 *
 * `heap` is never NULL: a fresh bucket points at its own inline array and the
 * first growth swaps in a real allocation. Keeping one array pointer instead of
 * a "NULL means inline" flag makes "size < cap" a fact about a single region
 * rather than a question about which region the caller must pick -- simpler to
 * read, and something a bounds checker can follow. */
#ifndef DIAL_BUCKET_INLINE
#define DIAL_BUCKET_INLINE 4
#endif

typedef struct {
  int32_t
      *heap; /* points at inl until the first growth, then at malloc'd memory */
  uint32_t size;
  uint32_t cap; /* capacity of the current storage */
  int32_t inl[DIAL_BUCKET_INLINE];
} dial_bucket;

static inline void dial_bucket_init(dial_bucket *b) {
  b->heap = b->inl;
  b->size = 0;
  b->cap = (uint32_t)DIAL_BUCKET_INLINE;
}

/* Returns the bucket to its just-constructed state, freeing grown storage. */
static inline void dial_bucket_release(dial_bucket *b) {
  if (b->heap != b->inl)
    free(b->heap);
  dial_bucket_init(b);
}

typedef struct {
  uint64_t window; /* C, the largest distance separating two live entries */
  uint32_t slots;  /* R, a power of two                                  */
  uint32_t mask;   /* R - 1                                              */
  uint32_t n_super;
  uint32_t super_mask;

  dial_bucket *buckets;
  int64_t *key;
  uint64_t *
      occ0; /* NULL in linear mode: the linear cursor never consults a bitmap */
  uint64_t *occ1;

  int64_t cursor;
  int64_t last_key;
  uint32_t cursor_slot;
  size_t live;

  int linear; /* 1 = one-slot-at-a-time cursor (pure Dial)          */
  int strict; /* 1 = abort on an invariant violation               */
  int error;  /* 1 once an invariant was violated (always recorded) */
  char error_msg[256];

  uint64_t
      visit_budget; /* linear mode: stop after this many empty-slot visits */
  int budget_hit;

  dial_queue_stats st;
} dial_ring_queue;

/* ------------------------------------------------------------ ring sizing --
 */

static inline uint64_t dial_next_pow2(uint64_t v) {
  if (v <= 1)
    return 1;
  if (v > (1ull << 62))
    return 1ull << 62;
  return 1ull << (64 - dial_clz64(v - 1));
}

/* R must be >= C + 2: one slack slot above the C + 1 distances the window can
 * hold, which is exactly what makes q -> q mod R injective on the live set. */
static inline uint32_t dial_ring_slots_for_window(uint64_t window) {
  uint64_t need = dial_next_pow2(window + 2);
  if (need < DIAL_MIN_RING)
    need = DIAL_MIN_RING;
  if (need > (1ull << DIAL_MAX_RING_BITS)) {
    dial_die(
        "dial: a window of %llu needs %llu ring slots, above the hard ceiling",
        (unsigned long long)window, (unsigned long long)need);
  }
  return (uint32_t)need;
}

/* Non-throwing variant: does the window fit in max_ring_bits slots? Used by the
 * adaptive engine to choose between the queue and a heap before paying for it.
 */
static inline int dial_ring_fits(uint64_t window, uint32_t max_ring_bits) {
  uint64_t need = dial_next_pow2(window + 2);
  if (need < DIAL_MIN_RING)
    need = DIAL_MIN_RING;
  if (need > (1ull << DIAL_MAX_RING_BITS))
    return 0;
  /* need is a power of two, so it fits exactly when its exponent fits. */
  unsigned bits = 64u - (unsigned)dial_clz64(need);
  return bits <= max_ring_bits;
}

/* ----------------------------------------------------------------- bits ----
 */

static inline int dial_lowest_set_bit(uint64_t x) {
  return dial_ctz64(x);
} /* x != 0 */

/* Bits strictly above `bit`; all ones below 63, zero at 63, because
 * ~0ull << 64 is undefined and the level-1 hop needs exactly this mask. */
static inline uint64_t dial_mask_above(unsigned bit) {
  return bit >= 63u ? 0ull : (~0ull << (bit + 1u));
}

/* --------------------------------------------------------------- buckets ---
 */

/* Doubles the bucket's storage, never going below 8 so the first few growths
 * are not spent at 4 -> 8 -> 16. Split out of push so there is exactly one
 * allocation site: the capacity is computed, allocated and written back here,
 * and the caller does not have to reason about a size stored into the struct it
 * came from. The `ncap <= b->cap` test closes the uint32 wraparound -- a
 * doubled capacity past 2^31 becomes 0, which would reallocate zero bytes and
 * leave the write below out of bounds. */
static inline void dial_bucket_grow(dial_bucket *b) {
  uint32_t ncap = b->cap < 8u ? 8u : b->cap * 2u;
  if (ncap <= b->cap)
    dial_die("dial_bucket: capacity overflow at %u entries", b->cap);
  int32_t *mem = (int32_t *)dial_xmalloc((size_t)ncap * sizeof(int32_t));
  memcpy(mem, b->heap, (size_t)b->size * sizeof(int32_t));
  if (b->heap != b->inl)
    free(b->heap);
  b->heap = mem;
  b->cap = ncap;
}

static inline void dial_bucket_push(dial_bucket *b, int32_t v) {
  if (b->size >= b->cap)
    dial_bucket_grow(b);
  /* NOLINTNEXTLINE(clang-analyzer-security.ArrayBound)
   * A false positive on the realloc idiom: the analyzer cannot relate the
   * allocation in dial_bucket_grow to the capacity written back into b, so it
   * keeps the pre-growth bound (DIAL_BUCKET_INLINE) alongside the post-growth
   * size and concludes the write lands past the end. The invariant is the
   * `size >= cap` test on the line above and the `ncap <= cap` wraparound test
   * inside the growth; both are now explicit and neither is inferred. */
  b->heap[b->size++] = v;
}

static inline int32_t dial_bucket_pop(dial_bucket *b) { /* size > 0 */
  return b->heap[--b->size];
}

/* ---------------------------------------------------------------- errors ---
 */

static inline void dial_queue_fail(dial_ring_queue *q, const char *msg) {
  snprintf(q->error_msg, sizeof(q->error_msg), "%s", msg);
  q->error = 1;
  if (q->strict)
    dial_die("dial_queue: invariant violated: %s", msg);
}

/* ------------------------------------------------------- bitmap successor --
 */

static inline void dial_mark_occupied(dial_ring_queue *q, uint32_t slot) {
  q->occ0[slot / DIAL_SLOTS_PER_WORD] |= 1ull << (slot % DIAL_SLOTS_PER_WORD);
  q->occ1[slot / DIAL_SLOTS_PER_SUPER] |=
      1ull << ((slot / DIAL_SLOTS_PER_WORD) % DIAL_WORDS_PER_SUPER);
}

static inline void dial_clear_occupied(dial_ring_queue *q, uint32_t slot) {
  uint32_t w = slot / DIAL_SLOTS_PER_WORD;
  q->occ0[w] &= ~(1ull << (slot % DIAL_SLOTS_PER_WORD));
  if (q->occ0[w] == 0)
    q->occ1[w / DIAL_WORDS_PER_SUPER] &= ~(1ull << (w % DIAL_WORDS_PER_SUPER));
}

/* Smallest occupied slot strictly after b in ring order, or DIAL_NO_SUCH_SLOT.
 * Never inspects an empty slot: the gaps are skipped through occ_1.
 *
 * "In ring order" wraps, and it wraps at three different granularities, which
 * is the whole subtlety of a two-level bitmap. Starting from b, the regions
 * ahead of it are, in order:
 *
 *   1. the bits above b%64 inside b's own occ_0 word;
 *   2. the words above w0 inside b's super-block, then the later super-blocks;
 *   3. the words below w0 inside b's super-block;
 *   4. the bits below b%64 inside word w0 again.
 *
 * Region 4 is the one that is easy to miss and it is not degenerate: when b
 * sits in the last word of a super-block, slots 0, 1, 2 ... are exactly the
 * slots that follow it, and they share word 0 with it. Missing it makes the
 * successor report an empty ring whenever the only live entries happen to sit
 * at low indices, which is the common case for a chain. */
static inline uint32_t dial_next_occupied(dial_ring_queue *q, uint32_t b) {
  if (q->live == 0)
    return DIAL_NO_SUCH_SLOT;
  const uint32_t w0 = b / DIAL_SLOTS_PER_WORD;
  const unsigned lo = b % DIAL_SLOTS_PER_WORD;

  /* Region 1. */
  uint64_t tail = q->occ0[w0] & (~0ull << lo);
  if (tail) {
    q->st.bitmap_word_reads++;
    return w0 * DIAL_SLOTS_PER_WORD + (uint32_t)dial_lowest_set_bit(tail);
  }

  /* Region 2. */
  const uint32_t k0 = w0 % DIAL_WORDS_PER_SUPER;
  const uint32_t s0 = w0 / DIAL_WORDS_PER_SUPER;
  uint64_t here = q->occ1[s0] & dial_mask_above(k0);
  if (here) {
    q->st.bitmap_word_reads++;
    uint32_t word =
        s0 * DIAL_WORDS_PER_SUPER + (uint32_t)dial_lowest_set_bit(here);
    return word * DIAL_SLOTS_PER_WORD +
           (uint32_t)dial_lowest_set_bit(q->occ0[word]);
  }
  uint32_t s = s0;
  for (;;) {
    s = (s + 1u) & q->super_mask;
    if (s == s0)
      break; /* a full turn of the super-blocks */
    q->st.bitmap_word_reads++;
    uint64_t mask = q->occ1[s];
    if (mask) {
      uint32_t word =
          s * DIAL_WORDS_PER_SUPER + (uint32_t)dial_lowest_set_bit(mask);
      return word * DIAL_SLOTS_PER_WORD +
             (uint32_t)dial_lowest_set_bit(q->occ0[word]);
    }
  }

  /* Region 3: words below w0 in b's own super-block. Word w0 itself is already
   * exhausted by region 1. */
  uint64_t low_words = q->occ1[s0] & ((1ull << k0) - 1ull);
  if (low_words) {
    q->st.bitmap_word_reads++;
    uint32_t word =
        s0 * DIAL_WORDS_PER_SUPER + (uint32_t)dial_lowest_set_bit(low_words);
    return word * DIAL_SLOTS_PER_WORD +
           (uint32_t)dial_lowest_set_bit(q->occ0[word]);
  }

  /* Region 4: the bits below b inside word w0, reached by wrapping the ring. */
  uint64_t low_bits = q->occ0[w0] & ((1ull << lo) - 1ull);
  if (low_bits) {
    q->st.bitmap_word_reads++;
    return w0 * DIAL_SLOTS_PER_WORD + (uint32_t)dial_lowest_set_bit(low_bits);
  }
  return DIAL_NO_SUCH_SLOT;
}

/* --------------------------------------------------------------- the API ---
 */

/* linear != 0 selects the one-slot-at-a-time cursor used as the comparison
 * baseline; it allocates no bitmaps and never sets empty_bucket_visits to
 * anything but the number of empty slots it actually walked past. */
static inline void dial_queue_init(dial_ring_queue *q, uint64_t window,
                                   int strict, int linear) {
  memset(q, 0, sizeof(*q));
  q->window = window;
  q->slots = dial_ring_slots_for_window(window);
  q->mask = q->slots - 1u;
  q->n_super = (q->slots + DIAL_SLOTS_PER_SUPER - 1u) / DIAL_SLOTS_PER_SUPER;
  q->super_mask = q->n_super - 1u;
  q->buckets = (dial_bucket *)dial_xcalloc(q->slots, sizeof(dial_bucket));
  /* Each bucket starts pointing at its own inline array, so a fresh bucket
   * never calls malloc for the common one-vertex case. */
  for (uint32_t s = 0; s < q->slots; ++s)
    dial_bucket_init(&q->buckets[s]);
  q->key = (int64_t *)dial_xcalloc(q->slots, sizeof(int64_t));
  if (!linear) {
    q->occ0 = (uint64_t *)dial_xcalloc((q->slots + DIAL_SLOTS_PER_WORD - 1u) /
                                           DIAL_SLOTS_PER_WORD,
                                       sizeof(uint64_t));
    q->occ1 = (uint64_t *)dial_xcalloc(q->n_super, sizeof(uint64_t));
  }
  q->strict = strict;
  q->linear = linear;
}

static inline void dial_queue_destroy(dial_ring_queue *q) {
  if (!q->buckets)
    return;
  for (uint32_t s = 0; s < q->slots; ++s)
    dial_bucket_release(&q->buckets[s]);
  free(q->buckets);
  free(q->key);
  free(q->occ0);
  free(q->occ1);
  memset(q, 0, sizeof(*q));
}

static inline void dial_queue_push(dial_ring_queue *q, int32_t vertex,
                                   int64_t key) {
  if (key < 0) {
    q->st.aliasing_violations++;
    dial_queue_fail(q, "negative key: the ring addresses slots by key & mask");
    return;
  }
  /* No-lag half of the invariant: an entry created now cannot predate the
   * cursor. */
  if (key < q->cursor) {
    q->st.aliasing_violations++;
    dial_queue_fail(
        q, "key below the cursor: the cursor could not advance monotonically");
    return;
  }
  uint32_t b = (uint32_t)((uint64_t)key & q->mask);
  dial_bucket *bk = &q->buckets[b];
  /* No-aliasing half: slot b is occupied by a live key, and it must be this
   * one. */
  if (bk->size != 0 && q->key[b] != key) {
    q->st.aliasing_violations++;
    dial_queue_fail(q,
                    "slot aliasing: the live window no longer fits the ring");
    return;
  }
  if (bk->size == 0) {
    /* An entry landing in the cursor's own slot must carry the cursor's own
     * key, or pop() would report a key that belongs to a different entry. The
     * window argument (key - cursor < R) is what rules this out in correct
     * use; this check is what makes a violation of it impossible to miss. */
    if (b == q->cursor_slot && key != q->cursor) {
      q->st.aliasing_violations++;
      dial_queue_fail(
          q, "an entry reached the cursor slot carrying a different key");
      return;
    }
    q->key[b] = key;
    if (!q->linear)
      dial_mark_occupied(q, b);
  }
  dial_bucket_push(bk, vertex);
  q->live++;
  q->st.pushes++;
}

static inline int dial_queue_empty(const dial_ring_queue *q) {
  return q->live == 0;
}

/* Returns the vertex with the smallest key, removing that entry. Stale entries
 * (superseded by a later relaxation) are not filtered here, exactly as a
 * priority queue does not: compare last_key() against your own distance array.
 * Returns DIAL_POP_BUDGET_EXHAUSTED if the linear cursor ran out of budget. */
static inline int32_t dial_queue_pop(dial_ring_queue *q) {
  if (q->live == 0) {
    dial_queue_fail(q, "pop on an empty queue");
    return DIAL_POP_BUDGET_EXHAUSTED;
  }
  uint32_t b = q->cursor_slot;
  if (q->buckets[b].size == 0) {
    q->st.successor_queries++;
    if (q->linear) {
      /* Pure Dial: step one slot at a time and pay for every empty one. The
       * budget is on the cumulative count for the whole run, not on this one
       * advance -- a chain with wide weights spreads the same 10^11 cursor
       * steps over 10^5 separate advances, and a per-advance budget would
       * never fire. */
      do {
        q->cursor++;
        b = (uint32_t)((uint64_t)q->cursor & q->mask);
        if (++q->st.empty_bucket_visits > q->visit_budget) {
          q->budget_hit = 1;
          return DIAL_POP_BUDGET_EXHAUSTED;
        }
      } while (q->buckets[b].size == 0);
      q->cursor_slot = b;
    } else {
      uint32_t next = dial_next_occupied(q, b);
      if (next == DIAL_NO_SUCH_SLOT) {
        dial_queue_fail(q, "live count is nonzero but no slot is occupied");
        return DIAL_POP_BUDGET_EXHAUSTED;
      }
      b = next;
      q->cursor_slot = b;
      if (q->key[b] < q->cursor) {
        q->st.aliasing_violations++;
        dial_queue_fail(q, "successor moved the cursor backwards");
        return DIAL_POP_BUDGET_EXHAUSTED;
      }
      q->cursor = q->key[b];
    }
  }
  dial_bucket *bk = &q->buckets[b];
  int32_t v = dial_bucket_pop(bk);
  q->last_key = q->cursor;
  q->live--;
  q->st.pops++;
  if (bk->size == 0 && !q->linear)
    dial_clear_occupied(q, b);
  return v;
}

static inline int64_t dial_queue_last_key(const dial_ring_queue *q) {
  return q->last_key;
}
static inline int64_t dial_queue_cursor(const dial_ring_queue *q) {
  return q->cursor;
}
static inline uint32_t dial_queue_ring_slots(const dial_ring_queue *q) {
  return q->slots;
}
static inline size_t dial_queue_size(const dial_ring_queue *q) {
  return q->live;
}

/* Invariant audit used by the tests: both bitmap levels agree with the buckets,
 * and no occupied slot holds a key below the cursor. */
static inline int dial_queue_check_occupancy(const dial_ring_queue *q) {
  for (uint32_t s = 0; s < q->slots; ++s) {
    int occupied = q->buckets[s].size != 0;
    if (!q->linear) {
      int bit = (int)((q->occ0[s / DIAL_SLOTS_PER_WORD] >>
                       (s % DIAL_SLOTS_PER_WORD)) &
                      1u);
      if (bit != occupied)
        return 0;
      if (occupied && q->key[s] < q->cursor)
        return 0;
    } else if (occupied && q->key[s] < q->cursor) {
      return 0;
    }
  }
  if (q->linear)
    return 1;
  uint32_t words = (q->slots + DIAL_SLOTS_PER_WORD - 1u) / DIAL_SLOTS_PER_WORD;
  for (uint32_t w = 0; w < words; ++w) {
    int nonzero = q->occ0[w] != 0;
    int bit = (int)((q->occ1[w / DIAL_WORDS_PER_SUPER] >>
                     (w % DIAL_WORDS_PER_SUPER)) &
                    1u);
    if (bit != nonzero)
      return 0;
  }
  return 1;
}

/* Heap bytes held by the queue, for the README's memory accounting. */
static inline size_t dial_queue_bytes(const dial_ring_queue *q) {
  size_t bytes = (size_t)q->slots * sizeof(dial_bucket) +
                 (size_t)q->slots * sizeof(int64_t);
  if (q->occ0) {
    bytes += ((q->slots + DIAL_SLOTS_PER_WORD - 1u) / DIAL_SLOTS_PER_WORD) *
             sizeof(uint64_t);
    bytes += (size_t)q->n_super * sizeof(uint64_t);
  }
  return bytes;
}

#ifdef __cplusplus
}
#endif

#endif /* DIAL_QUEUE_H */
