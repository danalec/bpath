#include "../include/common.h"
#include "dmmsy_internal.h"
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

// bpath — DMSSY with a Dial base case.
//
// Same recursive pivot decomposition as dmmsy_opt.c, but the recursion
// base case and the main bounded phase run Dial (bucketized) instead of
// the Fast4AryHeap.
//
// Queue design (this is where the speed comes from):
//
//  - Circular bucket ring. The queue holds at most one window of
//    C_MAX = floor(max_w * SCALE) + 1 consecutive quantised distances at
//    any time, because every entry is produced by relaxing an arc out of
//    the node currently being settled. So R = next_pow2(C_MAX + 1)
//    buckets suffice, indexed by `q & (R - 1)`, and the whole ring is
//    R*4 bytes. With max_w = 100 and SCALE = 1000 that is 128 KiB — L2
//    resident — instead of the 8 MiB head+version pair the previous
//    absolute-indexed array needed.
//
//  - O(1) cursor successor over a two-level occupancy bitmap. Dial only
//    requires monotone extraction, so the queue never needs the minimum of
//    an arbitrary set of buckets -- only the successor of the one it just
//    drained. occ0 holds one bit per ring slot and occ1 one bit per word of
//    occ0, so dial_next_occ hops over all-zero words instead of touching
//    them. This is what removes the distance span from the running time.
//
//    HISTORY, because this comment used to be wrong: an earlier version
//    claimed that a `min_q` lower bound "skips empty buckets". It did not.
//    The cursor advanced `cur + 1` per iteration, so it visited every index
//    between two populated buckets. Measured with -DDIAL_COUNT: 86-90% of
//    visits on random graphs drained nothing, and on a chain of n nodes at
//    weight w it was Theta(n^2) -- a 100k chain at w=100 cost 9,999,900,001
//    visits to move 100,000 entries. Small graphs still won, but because the
//    ring is sized to n (DIAL_CAP_RING_TO_N), not because of a skip.
//    Reproduce with tools/probe_visits.c, built with and without
//    -DDIAL_LINEAR_CURSOR.
//
//  - No version stamping. A bucket is cleared by draining it, which is
//    sound because nothing can be pushed behind the sweep position
//    (weights are non-negative).
//
//  - No DIAL_MAX_BUDGET clamp. The clamp existed only to bound the
//    absolute bucket index and silently dropped every relaxation whose
//    quantised distance landed past it — a wrong answer, not a slow one.
//    With a ring the index is bounded by R instead of by the distances,
//    so the queue is exact for any distance.
//
//  - max_w is cached keyed on (edges pointer, m, mean_weight bits):
//    recomputing it is O(m) and would dominate the per-call cost.

#define DIAL_SCALE_DEFAULT 1000.0
// Upper bound on ring entries. Also the fallback trigger: a graph whose
// max arc weight cannot be quantised into this many buckets is handed to
// the heap engine instead of being answered incorrectly.
#define DIAL_RING_CAP (1u << 20)
#define DIAL_MIN_RING 64
// Cap the ring at Theta(n) and coarsen sigma to match. 0 disables the cap
// and is used only by the scale-selection experiment.
#ifndef DIAL_CAP_RING_TO_N
#define DIAL_CAP_RING_TO_N 1
#endif

typedef struct {
  node_t node;
  node_t next;
} PushEntry;

// One seed of a phase: the vertex and its quantised label. Pairs travel
// together through the sort -- an earlier version sorted only the labels
// and then indexed the unsorted source list with the sorted position,
// which silently paired every seed with the wrong label whenever the
// caller's source list was not already sorted by distance.
typedef struct {
  uint64_t q;
  node_t v;
} SrcEntry;

typedef struct {
  weight_t *d;
  node_t *pr;
  node_t *dirty_d;
  node_t ds_cnt;
  // Active distance/predecessor target for the current phase. ssp_bpath_run
  // writes directly into caller output when safe (zero memcpy), whereas
  // bmsp_bpath_run and DIAL_WINDOW_CHECK stage in ws->d/ws->pr.
  weight_t *cur_d;
  node_t *cur_pr;
  int track_settled;
  int track_dirty;

  PushEntry *pushes; // growable; index 0 reserved as NIL sentinel (lazy ring)
  node_t push_cap;
  node_t push_cnt;
  // Freed slots are threaded onto a free list through pushes[].next so a
  // push reuses a slot that is already resident instead of extending the
  // array. Without it the pops read a region the size of every push ever
  // made (11.7 MB at n = 1M) when only the live window (~4 MB) is hot.
  node_t free_head;
  node_t live; // entries currently queued, across all buckets

  node_t *bucket_head; // R entries, indexed by q & ring_mask
  uint64_t *bucket_q;  // R entries: quantised distance currently held
  uint64_t cur_q;      // cursor's quantised distance (A15 window assert)
  uint64_t *occ0;      // R/64 words: one bit per non-empty bucket
  uint64_t *occ1;      // R/4096 words: one bit per non-empty occ0 word
  node_t ring_size;    // power of two, >= DIAL_MIN_RING
  node_t ring_mask;    // ring_size - 1
  node_t occ0_words;   // ring_size / 64, power of two
  node_t occ1_words;   // max(1, occ0_words / 64)
  uint64_t scale;      // quantisation steps per unit weight

  // Seed list as (quantised label, vertex) pairs, sorted by label for
  // lazy injection. Grown on demand: the root phase receives the caller's
  // full source list, which is NOT bounded by p.k -- only the pivot lists
  // of recursive calls are.
  SrcEntry *src_list;
  node_t src_cap;

  // The label each vertex was last expanded at, NaN when never. Allocated
  // lazily only for multi-phase bmsp_* calls; single-phase ssp_bpath never
  // injects settled seeds across phases.
  weight_t *settled_at;

  // Phase executor switch. 0 = Dial ring (the product), 1 = base-16 IEEE-754
  // Radix Heap (exact fallback when weights exceed ring capacity/precision or
  // fall below one quantum). The recursion above the seam is identical either
  // way.
  int use_heap;

  // Base-16 (4-bit) monotone IEEE-754 Radix Heap, allocated lazily on first
  // fallback call. Zero shadow d_bits[] array: stale checks reinterpret
  // cur_d[v] directly via weight_to_ord64(cur_d[v]).
  struct DialRadixBucket {
    struct DialRadixEnt *e;
    node_t len, cap;
  } r_b0, r_bkt[256];
  uint16_t r_gmask;
  uint16_t r_dmask[16];
  uint64_t r_last;

  // max_w cache, so repeated calls on the same graph skip the O(m) scan.
  //
  // WHAT THE KEY DOES AND DOES NOT GUARANTEE, which the comment here used
  // to overstate. The key is (edge pointer, m, mean_weight bit pattern).
  // It catches a different graph, a different arc count, and any weight
  // change that moves the mean -- which is most of them, since the mean is
  // a function of the weights. It does NOT catch a second graph the
  // allocator placed at the same address with the same m and a mean
  // identical to the last bit pattern, and it cannot: telling those apart
  // is the O(m) scan the cache exists to avoid. Such a hit reuses the first
  // graph's max_w, so if the new graph's weights are more spread out the
  // window no longer fits the ring and two live entries alias -- wrong
  // extraction order, and in a release build nothing reports it (A15 asserts
  // it in debug). A caller who runs two graphs whose weights are unrelated
  // and whose mean_weight happens to coincide should not read a correct
  // answer out of a cache hit; say so in the header, which does.
  const Edge *mw_edges;
  node_t mw_m;
  uint64_t mw_mean_bits;
  weight_t max_w;
  // Whether the cached graph's weights are representable at all. Must be
  // part of the cache: on a hit the lookup must not re-assert "ring
  // ready" for a graph that previously failed to fit any ring, or the
  // second call on such a graph silently runs the bucket engine with a
  // stale ring and answers wrong.
  int ring_ok;
  int minw_valid;

  // Minimum out-arc weight per vertex, prepared lazily when the prune tier is
  // enabled; WEIGHT_MAX for a sink. Zero memory or scan cost when prune is OFF.
  weight_t *minw;

  node_t **piv_bufs;
  node_t *piv_caps;
  node_t max_depth;
  node_t n;
  node_t m;

  // FindPivots scratch (allocated lazily only if pivot recursion runs).
  weight_t *fp_sh;   // shadow labels
  uint32_t *fp_shst; // shadow-initialised stamp (lazy, see fp_shget)
  node_t *fp_par;    // shadow predecessor forest
  node_t *fp_root;   // memoised forest root
  node_t *fp_cnt;    // subtree sizes by root
  node_t *fp_front;  // W, in BFS discovery order
  node_t *fp_stack;  // root-climb scratch
  uint32_t *fp_st;   // in-W stamp
  uint32_t *fp_sst;  // in-S stamp
  uint32_t fp_stamp;
} DialWorkSpace;

// Registered as the workspace container's destructor, so it takes void * and
// frees the struct itself -- the container never owns anything else.
static void dial_ws_free(void *p) {
  DialWorkSpace *ws = (DialWorkSpace *)p;
  if (ws == NULL)
    return;
  if (ws->piv_bufs != NULL) {
    for (node_t i = 0; i < ws->max_depth; i++)
      free(ws->piv_bufs[i]);
    free(ws->piv_bufs);
  }
  free(ws->piv_caps);
  free(ws->fp_sh);
  free(ws->fp_shst);
  free(ws->fp_par);
  free(ws->fp_root);
  free(ws->fp_cnt);
  free(ws->fp_front);
  free(ws->fp_stack);
  free(ws->fp_st);
  free(ws->fp_sst);
  free(ws->d);
  free(ws->pr);
  free(ws->dirty_d);
  free(ws->settled_at);
  free(ws->minw);
  free(ws->pushes);
  free(ws->bucket_head);
  free(ws->bucket_q);
  free(ws->occ0);
  free(ws->occ1);
  free(ws->src_list);
  free(ws->r_b0.e);
  for (int i = 0; i < 256; i++)
    free(ws->r_bkt[i].e);
  free(ws);
}

static void dial_ensure_ring(DialWorkSpace *ws) {
  if (ws->bucket_head != NULL)
    return;
  ws->push_cap = ws->m + ws->n + 16;
  // Index 0 is the NIL sentinel; pushes start at 1.
  ws->pushes = (PushEntry *)xmalloc(sizeof(PushEntry) * (ws->push_cap + 1));
  ws->pushes[0].node = NODE_MAX;
  ws->pushes[0].next = NODE_MAX;
  ws->push_cnt = 1;
  ws->free_head = 0;
  ws->live = 0;
  ws->bucket_head = (node_t *)xcalloc(DIAL_RING_CAP, sizeof(node_t));
  ws->bucket_q = (uint64_t *)xmalloc(sizeof(uint64_t) * DIAL_RING_CAP);
  ws->occ0 = (uint64_t *)xcalloc(DIAL_RING_CAP / 64, sizeof(uint64_t));
  ws->occ1 = (uint64_t *)xcalloc(DIAL_RING_CAP / 4096 + 1, sizeof(uint64_t));
  ws->ring_size = DIAL_MIN_RING;
  ws->ring_mask = DIAL_MIN_RING - 1;
  ws->occ0_words = DIAL_MIN_RING / 64;
  ws->occ1_words = 1;
  ws->scale = (uint64_t)DIAL_SCALE_DEFAULT;
}

static void dial_ensure_internal_labels(DialWorkSpace *ws) {
  if (ws->d != NULL)
    return;
  node_t n = ws->n;
  ws->d = (weight_t *)xmalloc(sizeof(weight_t) * n);
  ws->pr = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->dirty_d = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->ds_cnt = 0;
  for (node_t i = 0; i < n; i++) {
    ws->d[i] = WEIGHT_MAX;
    ws->pr[i] = NODE_MAX;
  }
}

static void dial_ensure_settled(DialWorkSpace *ws) {
  if (ws->settled_at != NULL)
    return;
  node_t n = ws->n;
  ws->settled_at = (weight_t *)xmalloc(sizeof(weight_t) * n);
  // NaN, not zero: the settled skip compares for equality with the current
  // label, and uninitialised memory matching a label would drop injection.
  for (node_t i = 0; i < n; i++)
    ws->settled_at[i] = (weight_t)NAN;
}

static void dial_ensure_fp(DialWorkSpace *ws) {
  if (ws->fp_sh != NULL)
    return;
  node_t n = ws->n;
  ws->fp_sh = (weight_t *)xmalloc(sizeof(weight_t) * n);
  ws->fp_shst = (uint32_t *)xcalloc(n, sizeof(uint32_t));
  ws->fp_par = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->fp_root = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->fp_cnt = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->fp_front = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->fp_stack = (node_t *)xmalloc(sizeof(node_t) * n);
  ws->fp_st = (uint32_t *)xcalloc(n, sizeof(uint32_t));
  ws->fp_sst = (uint32_t *)xcalloc(n, sizeof(uint32_t));
  ws->fp_stamp = 0;
}

static void dial_ensure_piv_bufs(DialWorkSpace *ws, node_t k) {
  if (ws->piv_bufs != NULL)
    return;
  ws->piv_bufs = (node_t **)xmalloc(sizeof(node_t *) * ws->max_depth);
  ws->piv_caps = (node_t *)xmalloc(sizeof(node_t) * ws->max_depth);
  node_t buf_size = k > 4 ? k : 4;
  for (node_t i = 0; i < ws->max_depth; i++) {
    ws->piv_bufs[i] = (node_t *)xmalloc(sizeof(node_t) * buf_size);
    ws->piv_caps[i] = buf_size;
  }
}

static DialWorkSpace *get_dial_ws(dmmsy_workspace *owner, node_t n, node_t m,
                                  Params p) {
  DialWorkSpace *ws = (DialWorkSpace *)dmmsy_ws_get(owner, DMMSY_SLOT_DIAL);
  if (ws != NULL && (ws->n != n || ws->m != m)) {
    // The put below releases the occupant this one replaces; freeing it here
    // would leave the slot naming freed memory.
    ws = NULL;
  }
  if (ws == NULL) {
    ws = (DialWorkSpace *)xcalloc(1, sizeof(DialWorkSpace));
    ws->n = n;
    ws->m = m;
    ws->max_depth = p.t + 2;

    // Seed lists grow to the phase's len_src on demand. Recursive calls
    // carry at most p.k pivots, but the root phase carries the caller's
    // whole source list, so this cannot be sized up front from p.k --
    // doing exactly that is what used to drop every seed past p.k + 2.
    ws->src_cap = p.k + 2;
    ws->src_list = (SrcEntry *)xmalloc(sizeof(SrcEntry) * ws->src_cap);
    ws->use_heap = 0;
    ws->mw_edges = NULL;
    ws->mw_m = 0;
    ws->mw_mean_bits = 0;
    ws->max_w = 0.0;
    ws->minw_valid = 0;
    // Register inside the build branch, before the return. Putting this after
    // `return ws;` leaves the slot empty forever: every call then reads NULL,
    // rebuilds the whole workspace, and leaks the previous one -- which is a
    // 280 MB leak per call and a benchmark that quietly measures its own
    // allocator. The sanitizer leg is what caught that.
    dmmsy_ws_put(owner, DMMSY_SLOT_DIAL, ws, dial_ws_free);
  }
  return ws;
}

// ---- optional instrumentation (compile-time, off by default) --------------
// DIAL_COUNT exposes bucket-visit accounting so tools/probe_*.c can report
// what the queue actually does. It is never defined for a release build:
// the counters are plain globals and would cost a store per bucket.
#ifdef DIAL_COUNT
static uint64_t g_dial_visits, g_dial_empty, g_dial_pushes, g_dial_expands,
    g_dial_edges, g_dial_pops;
void dial_counts(uint64_t *out) {
  out[0] = g_dial_visits;
  out[1] = g_dial_empty;
  out[2] = g_dial_pushes;
  out[3] = g_dial_expands;
  out[4] = g_dial_edges;
  out[5] = g_dial_pops;
}
void dial_counts_reset(void) {
  g_dial_visits = g_dial_empty = g_dial_pushes = g_dial_expands = g_dial_edges =
      g_dial_pops = 0;
}
#define CNT(x) (x)++
#else
#define CNT(x) ((void)0)
#endif

// ---- composition trace (always on) ---------------------------------------
// Counts what the recursion and its phases actually did, so a test can
// assert that every branch of the composition executed and a reader can
// see the shape of the recursion instead of taking it on faith. The
// counters are O(1) per phase and per seed; the only per-edge one,
// budget_rejects, fires solely in bounded phases, which the single-source
// benchmark path never runs. Cost on the measured SSSP path: nil.
//
// The counters are thread-local: the header blesses two threads sharing
// one graph with one workspace each, and plain globals mutated with `++`
// from both would be a data race -- undefined behaviour, and the stats a
// test asserts on would become whatever the interleaving left behind.
// Each thread now counts its own calls and reads them back through the
// same thread's bpath_composition_stats.
DMMSY_THREAD_LOCAL CompositionStats g_compo;
void bpath_composition_stats(CompositionStats *out) {
  *out = g_compo;
}
void bpath_composition_reset(void) {
  memset(&g_compo, 0, sizeof(g_compo));
}

// Ring sizing. The queue never holds two entries more than C_MAX apart,
// so C_MAX + 1 distinct buckets are enough; R must be a power of two so
// the index is a mask rather than a division. Returns 0 when the arc
// weights cannot be quantised into the cap at this scale.
static node_t ring_size_for(weight_t max_w, uint64_t scale) {
  // Quantise in double first: the cast below is UB for values outside
  // [0, 2^64), and a NaN would silently become 0. The rejection bound is
  // exactly the old one -- need > DIAL_RING_CAP is floor(q) > CAP-2,
  // which is q >= CAP-1 -- so which graphs get a ring does not move.
  double q = (double)max_w * (double)scale;
  if (!(q >= 0.0) || q >= (double)(DIAL_RING_CAP - 1))
    return 0;
  uint64_t need = (uint64_t)q + 2;
  node_t r = DIAL_MIN_RING;
  while (r < need)
    r <<= 1;
  return r;
}

// A label the ring cannot place is not a label the ring may see: the
// double->uint64_t cast is UB outside [0, 2^64) and a NaN would silently
// become 0. bmsp takes caller-supplied labels, so such a call answers on
// the heap instead -- the contract is identical either way.
static int label_quant_ok(weight_t x, uint64_t scale) {
  double q = (double)x * (double)scale + 0.5;
  return (q >= 0.0) && (q < 0x1p64);
}

// The ring needs more from a label than "fits in uint64": floor(d*scale)
// must be exact enough that the window bound holds in the COMPUTED
// quantised values, not in the real ones. The spread between two live
// entries' quantised distances carries three rounding terms -- the
// weight_t label sum (ulp(reach) * scale), the double product (ulp of
// reach*scale, counted twice), and the +0.5 quantisation step -- which
// together can push the computed spread floor(max_w*scale)+2 buckets up,
// exactly what ring_size_for sizes the ring to. Keeping reach*scale below
// 2^(mant-3), mant the weight_t mantissa, holds the sum of those terms
// under 0.875 bucket: the spread then stays below floor(max_w*scale)+2
// with room to spare. Observed without this bound: a 3-seed call at label
// 1e17 left 15 vertices unlabelled in the default configuration, and a
// label at 2^30 does the same under BPATH_WEIGHT_FLOAT, whose 24-bit
// mantissa jitters far sooner. Debug builds trap any violation as the A15
// window assert; release builds silently drop vertices. Labels grow from
// the seeds by at most (n-1)*max_w; a bounded phase never labels past B.
// Anything looser runs the same contract on the heap.
static int ring_precision_ok(const DialWorkSpace *ws, const CSRGraph *g,
                             weight_t dmax, weight_t B) {
  weight_t reach = dmax + (weight_t)g->n * ws->max_w;
  if (B > 0.0 && B < reach)
    reach = B;
#ifdef BPATH_WEIGHT_FLOAT
  return (reach * (double)ws->scale < 0x1p21); // 2^(24-3)
#else
  return (reach * (double)ws->scale < 0x1p50); // 2^(53-3)
#endif
}

// Point the ring geometry at R. The occupancy bitmaps are cleared because
// the ring index of every live bucket just changed meaning.
static void dial_set_ring(DialWorkSpace *ws, node_t r) {
  if (ws->ring_size == r)
    return;
  ws->ring_size = r;
  ws->ring_mask = r - 1;
  ws->occ0_words = r / 64;
  ws->occ1_words = ws->occ0_words >= 64 ? ws->occ0_words / 64 : 1;
  memset(ws->occ0, 0, sizeof(uint64_t) * (DIAL_RING_CAP / 64));
  memset(ws->occ1, 0, sizeof(uint64_t) * (DIAL_RING_CAP / 4096 + 1));
}

#ifndef DIAL_LINEAR_CURSOR
// Smallest occupied bucket strictly after `b`, in ring order, or NODE_MAX.
// Two levels of bitmap so a long stretch of empty buckets costs O(1)
// instead of one iteration per bucket. This is what makes the queue's cost
// independent of the distance span: the walk never touches an empty
// bucket, only the occ0/occ1 words that contain a live entry.
static DMMSY_ALWAYS_INLINE node_t dial_next_occ(const DialWorkSpace *ws,
                                                node_t b) {
  const uint32_t bit = b & 63u;

  // (1) remainder of b's own level-0 word
  uint64_t w0 = ws->occ0[b >> 6];
  if (bit < 63u)
    w0 &= ~((2ull << bit) - 1);
  else
    w0 = 0;
  if (w0)
    return ((b >> 6) << 6) | (uint32_t)dmmsy_ctz64(w0);

  // (2) hop over empty level-0 words using the level-1 summary
  const uint32_t w1 = (b >> 6) >> 6;
  const uint32_t b1 = (b >> 6) & 63u;
  const node_t nw0m = ws->occ0_words - 1;
  const node_t nw1m = ws->occ1_words - 1;
  for (uint32_t turn = 0; turn <= ws->occ1_words; turn++) {
    uint32_t j = (w1 + turn) & (uint32_t)nw1m;
    uint64_t s = ws->occ1[j];
    if (turn == 0) {
      if (b1 < 63u)
        s &= ~((2ull << b1) - 1);
      else
        s = 0;
    }
    if (s) {
      uint32_t wi =
          (((uint32_t)j << 6) + (uint32_t)dmmsy_ctz64(s)) & (uint32_t)nw0m;
      uint64_t ww = ws->occ0[wi];
      if (ww)
        return (wi << 6) | (uint32_t)dmmsy_ctz64(ww);
    }
  }
  return NODE_MAX;
}
#endif

static DMMSY_ALWAYS_INLINE void dial_push(DialWorkSpace *ws, node_t v,
                                          uint64_t q) {
  CNT(g_dial_pushes);
  // A15: the no-aliasing invariant, asserted on every push. Every live
  // entry must sit within one ring of the cursor; two entries R apart
  // would share a bucket and silently corrupt the extraction order.
  assert(q >= ws->cur_q && q - ws->cur_q <= (uint64_t)ws->ring_mask &&
         "queue window overflow: two live entries would alias");
#ifdef DIAL_WINDOW_CHECK
  // The assert is compiled out of the documented --check build (-DNDEBUG),
  // which left the invariant unenforced exactly where the check suites
  // run. This counts the same violation instead of trapping: cheap,
  // always-visible to the suites, zero in every build that does not
  // define the flag.
  if (q < ws->cur_q || q - ws->cur_q > (uint64_t)ws->ring_mask)
    g_compo.window_overflows++;
#endif
  node_t b = (node_t)(q & ws->ring_mask);
  node_t idx;
  if (ws->free_head != 0) {
    idx = ws->free_head;
    ws->free_head = ws->pushes[idx].next;
  } else {
    // A8: the theoretical bound is m+n pushes (one per relaxation plus one
    // per seed). The doubling realloc below is the safety net, but a
    // violation means the bound is wrong -- fail loudly here instead of
    // quietly growing past it.
    assert(ws->push_cnt < ws->push_cap &&
           "push count exceeded m+n+16: the m+n bound is wrong");
    if (ws->push_cnt >= ws->push_cap) {
      ws->push_cap *= 2;
      ws->pushes = (PushEntry *)xrealloc(ws->pushes, sizeof(PushEntry) *
                                                         (ws->push_cap + 1));
      assert(ws->pushes != NULL && "pushes realloc failed");
    }
    idx = ws->push_cnt++;
  }
  ws->pushes[idx].node = v;
  node_t prev = ws->bucket_head[b];
  ws->pushes[idx].next = prev;
  // Empty -> occupied is the only transition that has to record the
  // bucket's quantised distance and raise the bitmaps. The test reuses the
  // head we just read instead of re-loading the bitmap, and `prev == 0`
  // is the rare case (one bucket holds many entries), so it predicts.
  if (prev == 0) {
    ws->bucket_q[b] = q;
    ws->occ0[b >> 6] |= (1ull << (b & 63u));
    ws->occ1[(b >> 6) >> 6] |= (1ull << ((b >> 6) & 63u));
  }
  ws->bucket_head[b] = idx;
  ws->live++;
}

static int cmp_src_entry(const void *a, const void *b) {
  uint64_t x = ((const SrcEntry *)a)->q, y = ((const SrcEntry *)b)->q;
  return (x > y) - (x < y);
}

// Prepared prune tier; see common.h for the contract. Default OFF: the
// tier stays gated until the measured case for it exists. The switch is
// here rather than with the other setters because the phase executors
// below read it in their expand loops.
static int g_prune = DMMSY_PRUNE_OFF;
void bpath_set_prune(int mode) {
  g_prune = mode;
}

static void run_heap_phase(DialWorkSpace *ws, const CSRGraph *g,
                           const node_t *src_buf, node_t off_src,
                           node_t len_src, weight_t bound);

static void run_dial_phase(DialWorkSpace *ws, const CSRGraph *g,
                           const node_t *src_buf, node_t off_src,
                           node_t len_src, weight_t bound) {
  if (ws->use_heap) {
    run_heap_phase(ws, g, src_buf, off_src, len_src, bound);
    return;
  }

  weight_t *d = ws->cur_d;
  node_t *pr = ws->cur_pr;
  const int track_settled = ws->track_settled;
  const int track_dirty = ws->track_dirty;
  const Edge *edges = g->edges;
  const node_t *offset = g->offset;
  const uint64_t scale = ws->scale;
  const node_t mask = ws->ring_mask;
  const bool bounded = (bound > 0.0);
  const weight_t bound_f = bounded ? bound : WEIGHT_MAX;

  g_compo.phases++;
  if (bounded)
    g_compo.bounded_phases++;
  else
    g_compo.unbounded_phases++;

  // The ring is deliberately NOT cleared between phases: the occupancy
  // bitmaps and the bucket heads are left exactly as the previous phase's
  // last drain left them, which is empty. That is sound only because a
  // phase runs until `live == 0` with no seed left, so the invariant is
  // "enters empty, leaves empty" -- and nothing in the code said so. An
  // early return added later (the ns == 0 one below is the shape of it)
  // would leave stale bits set and the next phase would hop to a bucket
  // that no longer describes its contents. The check is O(1) and compiles
  // out of release builds.
  assert(ws->live == 0 && "phase entered with a non-empty bucket queue");

  ws->push_cnt = 1; // index 0 reserved
  ws->free_head = 0;
  ws->live = 0;

  // Seed list. Sources carry different distances (this matters once the
  // recursion feeds pivots back in), so they are injected in
  // nondecreasing quantised order: the ring window is measured from the
  // smallest queued entry, and a seed far above it would alias. The
  // (label, vertex) pairs are sorted together and injected lazily as the
  // cursor reaches them. Seeds the budget cannot reach are dropped here:
  // a seed above the budget can never produce an in-budget relaxation.
  SrcEntry *e = ws->src_list;
  if (len_src > ws->src_cap) {
    ws->src_cap = len_src;
    e = ws->src_list =
        (SrcEntry *)xrealloc(ws->src_list, sizeof(SrcEntry) * ws->src_cap);
    assert(ws->src_list != NULL && "src_list realloc failed");
  }
  node_t ns = 0;
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src_buf[off_src + i];
    weight_t ds = d[s];
    if (ds == WEIGHT_MAX) {
      g_compo.seeds_unlabelled++;
      continue;
    }
    if (bounded && ds > bound_f) {
      g_compo.seeds_out_of_budget++;
      continue;
    }
    if (track_settled && ws->settled_at[s] == ds) {
      // Expanded at exactly this label already: every out-arc was
      // relaxed at this value and later labels only fall, so nothing
      // can be improved through it. The composition's interior phases
      // and overlapping leaves are made of exactly this re-scan.
      g_compo.seeds_settled++;
      continue;
    }
    e[ns].q = (uint64_t)(ds * (double)scale + 0.5);
    e[ns].v = s;
    ns++;
  }
  if (ns > 1)
    qsort(e, ns, sizeof(SrcEntry), cmp_src_entry);
  g_compo.seeds_injected += ns;

  if (ns == 0)
    return;

  uint64_t cur = e[0].q;
  ws->cur_q = cur;
  node_t si = 0;
  while (si < ns && e[si].q == cur) {
    dial_push(ws, e[si].v, cur);
    si++;
  }

  for (;;) {
    node_t b = (node_t)(cur & mask);
    node_t *head = ws->bucket_head + b;

#ifdef DIAL_COUNT
    CNT(g_dial_visits);
    // Emptiness must be sampled before anything is pushed into this bucket:
    // the drain below can prepend to `head` via zero-weight arcs, and those
    // entries belong to this visit, not to the next one.
    if (*head == 0)
      CNT(g_dial_empty);
#endif

    // Pop from the head. Pushes during this drain may target the current
    // bucket — a zero-weight arc gives nd == du, the same quantised
    // distance — and because pushes always prepend while pops always take
    // the head, they are picked up by the next iteration here. (A
    // snapshot walk over `next` would skip them.) Order inside a bucket
    // is irrelevant: every entry carries the same quantised distance and
    // the stale check below drops re-relaxed duplicates.
    // NOTE: pushes[] is re-read through ws each time because dial_push may
    // realloc it, invalidating any cached pointer.
    while (*head != 0) {
      node_t p = *head;
      node_t u = ws->pushes[p].node;
      CNT(g_dial_pops);
      *head = ws->pushes[p].next;
      ws->pushes[p].next = ws->free_head; // slot is unlinked; reuse it
      ws->free_head = p;
      ws->live--;

      weight_t du = d[u];
      uint64_t q = (uint64_t)(du * (double)scale + 0.5);
      // Stale check: pushes always land at or after the relaxer's bucket
      // (weights are non-negative), so a q_u below cur means u was
      // re-relaxed after this push and already expanded at its current
      // distance. A q_u above cur cannot happen for a live entry: the cursor
      // only advances and re-relaxation only lowers a label, so an entry
      // pushed at cur can never move past it. Asserted rather than left
      // here, because the stale check discards an entry on either side of
      // cur and a real violation would present as a dropped vertex rather
      // than as a broken queue.
      assert(q <= cur &&
             "a live entry ahead of the cursor: the ring has aliased");
      if (q != cur)
        continue;

      // Prepared prune tier (bpath_set_prune(DMMSY_PRUNE_ON), bounded
      // phases only). minw[u] is u's minimum out-arc weight, prepared with
      // max_w in the same cold scan. Every out-arc candidate is
      // fl(du + w) with w >= minw[u], and IEEE addition is monotone, so
      // du + minw[u] > bound_f makes every candidate label exceed the
      // budget: the improvement test would fail or the budget check would
      // fire on all of them, so the whole expansion is dead work.
      // Discard-only and zero-false-negative: no vertex whose label could
      // be <= B is skipped, u keeps its label, and this runs before
      // settled_at is set so "settled" still means "out-arcs relaxed".
      if (g_prune && bounded && du + ws->minw[u] > bound_f) {
        g_compo.prune_expand_skips++;
        continue;
      }

      if (track_settled)
        ws->settled_at[u] = du; // expanded here at exactly this label
      node_t u_end = offset[u + 1];
      CNT(g_dial_expands);
      for (node_t i = offset[u]; i < u_end; i++) {
        CNT(g_dial_edges);
        node_t v = edges[i].v;
        weight_t nd = du + edges[i].w;
        weight_t dv = d[v];
        if (nd < dv) {
          if (nd > bound_f) {
            g_compo.budget_rejects++;
            continue;
          }
          if (track_dirty) {
            if (dv == WEIGHT_MAX)
              ws->dirty_d[ws->ds_cnt++] = v;
            else
              g_compo.relabels++; // a correction, not a first labelling
          }
          d[v] = nd;
          if (pr)
            pr[v] = u;
          dial_push(ws, v, (uint64_t)(nd * (double)scale + 0.5));
        }
      }
    }

    // Bucket is drained: mark it empty in both bitmap levels.
    ws->occ0[b >> 6] &= ~(1ull << (b & 63u));
    if (ws->occ0[b >> 6] == 0)
      ws->occ1[(b >> 6) >> 6] &= ~(1ull << ((b >> 6) & 63u));

    if (ws->live == 0 && si >= ns)
      break;

    // Jump straight to the next populated bucket. Scanning empty buckets
    // one at a time makes the queue cost Theta(distance span), which on a
    // chain of n nodes is Theta(n^2); dial_next_occ is O(1) and makes the
    // queue cost a function of the number of pushes instead.
    //
    // DIAL_LINEAR_CURSOR restores the one-bucket-at-a-time walk this replaced.
    // It exists to measure the counterfactual for the paper's visit tables and
    // is never defined for a release build: it is Theta(span), so it is a
    // measurement rig, not a configuration.
#ifdef DIAL_LINEAR_CURSOR
    uint64_t nq = cur + 1;
    if (si < ns && e[si].q < nq)
      nq = e[si].q;
#else
    node_t nb = dial_next_occ(ws, b);
    uint64_t nq = (nb != NODE_MAX) ? ws->bucket_q[nb] : UINT64_MAX;
    if (si < ns && e[si].q < nq)
      nq = e[si].q;
#endif
    if (nq == UINT64_MAX)
      break; // nothing queued and no seed left
    cur = nq;
    ws->cur_q = cur;
    while (si < ns && e[si].q <= cur) {
      dial_push(ws, e[si].v, e[si].q);
      si++;
    }
  }
}

// Bijective order-preserving mapping from any finite IEEE-754 weight_t
// (negative, -0.0 canonicalized to +0.0, or non-negative) to uint64_t.
// Standard unsigned < on the returned integers is identical to < on finite
// floats/doubles, enabling an exact zero-quantisation Radix Heap.
typedef struct DialRadixEnt {
  uint64_t key;
  node_t v;
} DialRadixEnt;

static DMMSY_ALWAYS_INLINE uint64_t weight_to_ord64(weight_t x) {
#ifdef BPATH_WEIGHT_FLOAT
  if (x == (weight_t)0.0)
    x = (weight_t)0.0; // canonicalize -0.0f -> +0.0f
  uint32_t u = 0;
  memcpy(&u, &x, sizeof(u));
  uint32_t mask = (u & 0x80000000u) ? 0xFFFFFFFFu : 0x80000000u;
  return (uint64_t)(u ^ mask);
#else
  if (x == 0.0)
    x = 0.0; // canonicalize -0.0 -> +0.0
  uint64_t u = 0;
  memcpy(&u, &x, sizeof(u));
  uint64_t mask = (u & 0x8000000000000000ull) ? 0xFFFFFFFFFFFFFFFFull
                                              : 0x8000000000000000ull;
  return u ^ mask;
#endif
}

static DMMSY_ALWAYS_INLINE void radix_push_bucket(struct DialRadixBucket *bk,
                                                  uint64_t key, node_t v) {
  if (bk->len == bk->cap) {
    node_t ncap = bk->cap ? bk->cap * 2 : 16;
    bk->e =
        (DialRadixEnt *)xrealloc(bk->e, sizeof(DialRadixEnt) * (size_t)ncap);
    bk->cap = ncap;
  }
  bk->e[bk->len].key = key;
  bk->e[bk->len].v = v;
  bk->len++;
}

static DMMSY_ALWAYS_INLINE void radix_reserve_b0(struct DialRadixBucket *b0,
                                                 node_t add) {
  node_t need = b0->len + add;
  if (need <= b0->cap)
    return;
  node_t ncap = b0->cap ? b0->cap * 2 : 16;
  while (ncap < need)
    ncap *= 2;
  b0->e = (DialRadixEnt *)xrealloc(b0->e, sizeof(DialRadixEnt) * (size_t)ncap);
  b0->cap = ncap;
}

static DMMSY_ALWAYS_INLINE void radix_push(DialWorkSpace *ws, uint64_t key,
                                           node_t v) {
  assert(key >= ws->r_last && "radix heap monotonicity violated");
  if (key == ws->r_last) {
    radix_push_bucket(&ws->r_b0, key, v);
    return;
  }
  uint32_t g = dmmsy_bsr64(key ^ ws->r_last) >> 2;
  uint32_t dig = (uint32_t)((key >> (g << 2)) & 15u);
  assert(g < 16 && dig > 0 && dig < 16);
  radix_push_bucket(&ws->r_bkt[(g << 4) | dig], key, v);
  ws->r_dmask[g] |= (uint16_t)(1u << dig);
  ws->r_gmask |= (uint16_t)(1u << g);
}

// The same Phase contract, executed on a base-16 IEEE-754 monotone Radix Heap
// instead of the circular ring (see dial_prepare). Zero quantisation error,
// bit-exact with comparison Dijkstra, and at most 16 redistributions per key
// on 64-bit doubles (8 on 32-bit floats). The heap_phases counter is kept for
// composition telemetry parity.
static void run_heap_phase(DialWorkSpace *ws, const CSRGraph *g,
                           const node_t *src_buf, node_t off_src,
                           node_t len_src, weight_t bound) {
  weight_t *d = ws->cur_d;
  node_t *pr = ws->cur_pr;
  const int track_settled = ws->track_settled;
  const int track_dirty = ws->track_dirty;
  const Edge *edges = g->edges;
  const node_t *offset = g->offset;
  const bool bounded = (bound > 0.0);
  const weight_t bound_f = bounded ? bound : WEIGHT_MAX;

  g_compo.phases++;
  g_compo.heap_phases++;
  if (bounded)
    g_compo.bounded_phases++;
  else
    g_compo.unbounded_phases++;

  ws->r_b0.len = 0;
  for (uint32_t gm = ws->r_gmask; gm; gm &= gm - 1) {
    uint32_t g_i = dmmsy_ctz64((uint64_t)gm);
    for (uint32_t dm = ws->r_dmask[g_i]; dm; dm &= dm - 1) {
      uint32_t dig_i = dmmsy_ctz64((uint64_t)dm);
      ws->r_bkt[(g_i << 4) | dig_i].len = 0;
    }
    ws->r_dmask[g_i] = 0;
  }
  ws->r_gmask = 0;
  ws->r_last = 0ull;

  for (node_t i = 0; i < len_src; i++) {
    node_t s = src_buf[off_src + i];
    weight_t ds = d[s];
    if (isnan(ds) || ds == WEIGHT_MAX) {
      g_compo.seeds_unlabelled++;
      continue;
    }
    if (bounded && ds > bound_f) {
      g_compo.seeds_out_of_budget++;
      continue;
    }
    if (track_settled && ws->settled_at[s] == ds) {
      g_compo.seeds_settled++;
      continue;
    }
    g_compo.seeds_injected++;
    radix_push(ws, weight_to_ord64(ds), s);
  }

  for (;;) {
    node_t u;
    weight_t du;
    if (ws->r_b0.len > 0) {
      DialRadixEnt top = ws->r_b0.e[--ws->r_b0.len];
      u = top.v;
      du = d[u];
      if (top.key != weight_to_ord64(du))
        continue;
    } else {
      if (ws->r_gmask == 0)
        break;
      uint32_t g_i = dmmsy_ctz64((uint64_t)ws->r_gmask);
      uint32_t dig_i = dmmsy_ctz64((uint64_t)ws->r_dmask[g_i]);
      ws->r_dmask[g_i] &= (uint16_t)~(1u << dig_i);
      if (ws->r_dmask[g_i] == 0)
        ws->r_gmask &= (uint16_t)~(1u << g_i);

      struct DialRadixBucket *bk = &ws->r_bkt[(g_i << 4) | dig_i];
      node_t len = bk->len;
      if (len == 1) {
        DialRadixEnt only = bk->e[0];
        bk->len = 0;
        u = only.v;
        du = d[u];
        if (only.key != weight_to_ord64(du))
          continue;
        ws->r_last = only.key;
      } else {
        // Single-pass in-place compaction: check d[v] once, discard stale
        // entries, track min/max live keys, pop one minimum directly for
        // immediate expansion, and bulk-append equal-key ties into r_b0 or
        // redistribute strictly greater keys down into lower groups g' < g_i.
        uint64_t min_k = UINT64_MAX;
        uint64_t max_k = 0ull;
        weight_t min_du = WEIGHT_MAX;
        node_t min_idx = 0;
        node_t live = 0;
        for (node_t i = 0; i < len; i++) {
          uint64_t k = bk->e[i].key;
          node_t v = bk->e[i].v;
          weight_t dv = d[v];
          if (k != weight_to_ord64(dv))
            continue;
          bk->e[live].key = k;
          bk->e[live].v = v;
          if (live == 0 || k < min_k) {
            min_k = k;
            min_du = dv;
            min_idx = live;
          }
          if (live == 0 || k > max_k)
            max_k = k;
          live++;
        }
        bk->len = 0;
        if (live == 0)
          continue;
        ws->r_last = min_k;
        u = bk->e[min_idx].v;
        du = min_du;
        if (live > 1) {
          bk->e[min_idx] = bk->e[live - 1];
          node_t rem = live - 1;
          if (min_k == max_k) {
            radix_reserve_b0(&ws->r_b0, rem);
            memcpy(ws->r_b0.e + ws->r_b0.len, bk->e,
                   sizeof(DialRadixEnt) * (size_t)rem);
            ws->r_b0.len += rem;
          } else {
            for (node_t i = 0; i < rem; i++)
              radix_push(ws, bk->e[i].key, bk->e[i].v);
          }
        }
      }
    }

    if (g_prune && bounded && du + ws->minw[u] > bound_f) {
      g_compo.prune_expand_skips++;
      continue;
    }
    if (track_settled)
      ws->settled_at[u] = du;
    node_t u_end = offset[u + 1];
    for (node_t i = offset[u]; i < u_end; i++) {
      node_t v = edges[i].v;
      weight_t nd = du + edges[i].w;
      weight_t dv = d[v];
      if (nd < dv) {
        if (nd > bound_f) {
          g_compo.budget_rejects++;
          continue;
        }
        if (track_dirty) {
          if (dv == WEIGHT_MAX)
            ws->dirty_d[ws->ds_cnt++] = v;
          else
            g_compo.relabels++;
        }
        d[v] = nd;
        if (pr)
          pr[v] = u;
        radix_push(ws, weight_to_ord64(nd), v);
      }
    }
  }
}

// ---- pivot sampling ------------------------------------------------------

static int g_pivot_mode = 0;
void bpath_set_pivot_mode(int mode) {
  g_pivot_mode = mode;
}

// Where the composition runs its phases; see common.h for the contract. The
// default is the leaves-and-root shape: it is exact for the same reason the
// halved-budget shape is not, which is that a skipped phase writes nothing
// while a phase at a reduced budget writes labels that are too large.
static int g_phase_placement = DMMSY_PHASE_LEAVES_AND_ROOT;
void bpath_set_phase_placement(int shape) {
  g_phase_placement = shape;
}

// Whether the recursion runs; see common.h for the regime contract. The
// bucket executor's extraction is O(1), where the decomposition saves
// nothing and costs a phase, so AUTO collapses it there and keeps it for
// the heap hand-off, where extraction is not free. Measured in
// PERFORMANCE.md 9.5: with the recursion forced, the deepest level runs
// 0.999 of one phase and the level above spends 0.94 of one phase
// correcting its labels -- 1.93x the work one phase does alone.
static int g_recursion_mode = DMMSY_RECURSION_AUTO;
void bpath_set_recursion(int mode) {
  g_recursion_mode = mode;
}

// True when this call should skip the sampler and the recursion and run
// its single bounded phase directly.
static bool recursion_collapses(const DialWorkSpace *ws) {
  if (g_recursion_mode == DMMSY_RECURSION_NEVER)
    return true;
  return g_recursion_mode == DMMSY_RECURSION_AUTO && !ws->use_heap;
}

// FindPivots -- Algorithm 1 of Duan, Mao, Mao, Shu and Yin -- in the
// label-preserving form this composition needs. The published procedure
// commits the label improvements its k relaxation rounds discover; here
// the rounds run over shadow labels and commit nothing. That deviation is
// deliberate and load-bearing: the composition's correctness rests on
// every label present when a phase runs coming from a level that solved
// the full B-bounded problem (see bmsp_rec_dial below), and a
// sampler-written label carries no such coverage guarantee. Sampling
// quality is unaffected -- the rounds and the forest are the same
// computation.
//
// Returns in out_pivots the roots, lying in S, of trees of at least k
// vertices in the predecessor forest over W, the set reached by k rounds
// of bounded relaxation from S. |P| <= |W|/k. W is capped at k|S| vertices
// -- the size at which the published procedure aborts with P = S; here the
// expansion just stops there and the forest still runs, because this
// composition recurses only on a strict reduction of the source set.
// The sampler runs over shadow labels so it cannot move the real ones.
// The shadow is initialised on first touch rather than by a full n-array
// copy: the ball is capped at k|S| vertices, so the memcpy this replaces
// was O(n) per sampler call to move a few hundred values -- n full copies
// per composition at the largest sizes.
static DMMSY_ALWAYS_INLINE weight_t fp_shget(DialWorkSpace *ws, node_t v,
                                             uint32_t stamp) {
  if (ws->fp_shst[v] != stamp) {
    ws->fp_shst[v] = stamp;
    ws->fp_sh[v] = ws->cur_d[v];
  }
  return ws->fp_sh[v];
}

static node_t find_pivots(DialWorkSpace *ws, const CSRGraph *g,
                          const node_t *src_buf, node_t off_src, node_t len_src,
                          weight_t B, node_t k, node_t *out_pivots) {
  dial_ensure_fp(ws);
  const weight_t *d = ws->cur_d;
  const Edge *edges = g->edges;
  const node_t *offset = g->offset;
  node_t *par = ws->fp_par;
  node_t *root = ws->fp_root;
  node_t *cnt = ws->fp_cnt;
  node_t *front = ws->fp_front;
  node_t *stack = ws->fp_stack;
  const bool bounded = (B > 0.0);
  const uint64_t w_cap = (uint64_t)k * (uint64_t)len_src;

  uint32_t stamp = ++ws->fp_stamp;
  if (stamp == 0) {
    memset(ws->fp_st, 0, sizeof(uint32_t) * g->n);
    memset(ws->fp_sst, 0, sizeof(uint32_t) * g->n);
    memset(ws->fp_shst, 0, sizeof(uint32_t) * g->n);
    stamp = ws->fp_stamp = 1;
  }

  node_t lo = 0, hi = 0;
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src_buf[off_src + i];
    ws->fp_sst[s] = stamp;
    if (d[s] == WEIGHT_MAX || (bounded && d[s] > B))
      continue;
    if (ws->fp_st[s] == stamp)
      continue;
    ws->fp_st[s] = stamp;
    par[s] = NODE_MAX;
    root[s] = NODE_MAX;
    cnt[s] = 0;
    front[hi++] = s;
  }

  for (node_t r = 0; r < k && lo < hi; r++) {
    node_t layer_end = hi;
    while (lo < layer_end) {
      node_t u = front[lo++];
      weight_t du = fp_shget(ws, u, stamp);
      if (du == WEIGHT_MAX)
        continue;
      node_t u_end = offset[u + 1];
      for (node_t i = offset[u]; i < u_end; i++) {
        node_t v = edges[i].v;
        weight_t nd = du + edges[i].w;
        weight_t sv = fp_shget(ws, v, stamp);
        if (nd > sv)
          continue;
        if (bounded && nd > B)
          continue;
        if (nd < sv) {
          ws->fp_sh[v] = nd;
          ws->fp_shst[v] = stamp;
          par[v] = u;
        } else if (ws->fp_st[v] != stamp) {
          par[v] = u; // first touch through a tight arc
        }
        if (ws->fp_st[v] != stamp) {
          // The published procedure aborts with P = S when |W| would
          // exceed k|S|; here W simply stops growing at the same cap and
          // the forest still runs on it. The time bound is the same, and
          // this composition recurses only on a strict reduction of the
          // source set -- returning S would recurse on nothing new.
          if ((uint64_t)hi >= w_cap)
            continue;
          ws->fp_st[v] = stamp;
          root[v] = NODE_MAX;
          cnt[v] = 0;
          front[hi++] = v;
        }
      }
    }
  }

  // Forest roots with path compression, subtree sizes counted by root.
  for (node_t idx = 0; idx < hi; idx++) {
    node_t x = front[idx];
    node_t top = 0;
    while (root[x] == NODE_MAX) {
      if (top >= hi) {
        // Cycle guard: cannot happen, refuses to hang anyway. Checked
        // before the push so it also refuses to write past the stack,
        // which has n entries and hi can reach.
        root[x] = x;
        break;
      }
      stack[top++] = x;
      node_t px = par[x];
      if (px == NODE_MAX || ws->fp_st[px] != stamp) {
        root[x] = x;
        break;
      }
      x = px;
    }
    node_t r = root[x];
    while (top > 0)
      root[stack[--top]] = r;
    cnt[r]++;
  }

  node_t np = 0;
  for (node_t idx = 0; idx < hi; idx++) {
    node_t v = front[idx];
    if (ws->fp_sst[v] == stamp && root[v] == v && cnt[v] >= k)
      out_pivots[np++] = v;
  }
  return np;
}

static void bmsp_rec_dial(const CSRGraph *g, const node_t *src_buf,
                          node_t off_src, node_t len_src, weight_t B, node_t dp,
                          DialWorkSpace *ws, Params p) {
  if ((node_t)(dp + 1) > g_compo.max_depth)
    g_compo.max_depth = (uint64_t)dp + 1;

  if (dp >= p.t || len_src <= p.k || recursion_collapses(ws)) {
    // Base case: one bounded phase at this level's budget. (An earlier
    // version passed 0.0 here -- unbounded -- so the B/2 threaded through
    // the recursion was discarded on arrival and the composition never
    // stopped at its budget. The SSSP entry point is what wants the
    // unbounded case, and it asks for it with B = 0.)
#ifdef DIAL_COUNT
    uint64_t t0 = g_dial_expands;
#endif
    run_dial_phase(ws, g, src_buf, off_src, len_src, B);
#ifdef DIAL_COUNT
    if (dp < 8)
      g_compo.phase_expands[dp] += g_dial_expands - t0;
#endif
    return;
  }

  g_compo.pivot_branches++;
  dial_ensure_piv_bufs(ws, p.k);
  node_t *pivots = ws->piv_bufs[dp + 2];
  if (len_src > ws->piv_caps[dp + 2]) {
    ws->piv_caps[dp + 2] = len_src;
    pivots = ws->piv_bufs[dp + 2] = (node_t *)xrealloc(
        ws->piv_bufs[dp + 2], sizeof(node_t) * (size_t)len_src);
    assert(pivots != NULL && "piv_bufs realloc failed");
  }

  node_t curr_np;
  if (g_pivot_mode == 1) {
    // Positional sampler: every step-th source, at most k of them. This
    // is the pre-FindPivots behaviour, kept for A/B measurement and the
    // anti-vacuity tests; it caps the recursion at one level, because
    // the recursive call then always meets the len_src <= k guard.
    node_t np = (len_src < p.k) ? len_src : p.k;
    // See dmmsy_opt.c: unreachable (p.k >= 4 and len_src > p.k here), guarded
    // so clang --analyze can prove it rather than report core.DivideZero (D5).
    if (np == 0)
      return;
    node_t step = len_src / np;
    if (step == 0)
      step = 1;
    curr_np = 0;
    node_t limit = len_src < (step * p.k) ? len_src : (step * p.k);
    for (node_t i = 0; i < limit; i += step)
      pivots[curr_np++] = src_buf[off_src + i];
  } else if (g_pivot_mode == 2) {
    curr_np = 0; // single-phase baseline: skip the recursion entirely
  } else {
    g_compo.find_pivots_calls++;
    curr_np = find_pivots(ws, g, src_buf, off_src, len_src, B, p.k, pivots);
    g_compo.pivots_chosen += curr_np;
  }

  // Recurse on the pivots at the SAME budget, then run the phase on the
  // full source list. The budget must not shrink: the phase below relaxes
  // only on strict improvement, so its frontier stops at every vertex the
  // recursive level already labelled -- and it is only correct to stop
  // there because that level covered the pivots' subtrees to the full
  // budget. Halving the budget (as an earlier version did) leaves a
  // coverage gap that drops in-budget vertices entirely; the composition
  // suite's "chain multi-source B=15" case is the regression test. The
  // original DMSSY decomposition likewise issues recursive calls until
  // the bound reaches B.
  //
  // The recursion is entered only on a strict reduction of the source
  // set. The sampler commits no labels, so skipping it is always safe,
  // and recursing on S itself would buy nothing but a repeated sample.
#ifdef DIAL_COUNT
  uint64_t t_rec = g_dial_expands;
#endif
  if (curr_np > 0 && curr_np < len_src)
    bmsp_rec_dial(g, pivots, 0, curr_np, B, dp + 1, ws, p);
  else
    g_compo.recursion_skips++;
#ifdef DIAL_COUNT
  if (dp < 8)
    g_compo.rec_expands[dp] += g_dial_expands - t_rec;
  uint64_t t_phase = g_dial_expands;
#endif

  if (g_phase_placement == DMMSY_PHASE_EVERY_LEVEL || dp == 0) {
    uint64_t t_rel = g_compo.relabels;
    run_dial_phase(ws, g, src_buf, off_src, len_src, B);
    if (dp == 0)
      g_compo.root_relabels = g_compo.relabels - t_rel;
  }
#ifdef DIAL_COUNT
  if (dp < 8)
    g_compo.phase_expands[dp] += g_dial_expands - t_phase;
#endif
}

// Reset the label arrays for a fresh call, using the dirty list from the
// previous one. The full sweep threshold (a quarter of the vertices
// touched) keeps the amortised cost linear.
static void dial_reset_labels(DialWorkSpace *ws, node_t n) {
  if (ws->ds_cnt > (n >> 2)) {
    for (node_t i = 0; i < n; i++) {
      ws->d[i] = WEIGHT_MAX;
      ws->pr[i] = NODE_MAX;
    }
    if (ws->settled_at != NULL) {
      for (node_t i = 0; i < n; i++)
        ws->settled_at[i] = (weight_t)NAN;
    }
  } else {
    for (node_t i = 0; i < ws->ds_cnt; i++) {
      node_t idx = ws->dirty_d[i];
      ws->d[idx] = WEIGHT_MAX;
      ws->pr[idx] = NODE_MAX;
    }
    if (ws->settled_at != NULL) {
      for (node_t i = 0; i < ws->ds_cnt; i++)
        ws->settled_at[ws->dirty_d[i]] = (weight_t)NAN;
    }
  }
  ws->ds_cnt = 0;
}

static void dial_fill_minw(DialWorkSpace *ws, const CSRGraph *g) {
  if (ws->minw == NULL)
    ws->minw = (weight_t *)xmalloc(sizeof(weight_t) * g->n);
  if (g->edges && g->offset) {
    for (node_t u = 0; u < g->n; u++) {
      weight_t mn = WEIGHT_MAX;
      for (node_t i = g->offset[u]; i < g->offset[u + 1]; i++) {
        weight_t w = g->edges[i].w;
        if (w < mn)
          mn = w;
      }
      ws->minw[u] = mn;
    }
  } else {
    for (node_t u = 0; u < g->n; u++)
      ws->minw[u] = WEIGHT_MAX;
  }
  ws->minw_valid = 1;
}

// max_w cache and ring geometry. Skips the O(m) scan when the graph is
// unchanged. Returns true when the ring is ready; false when the arc
// weights are too spread out for any ring, in which case the caller runs
// the same contract on the Radix Heap executor instead of truncating.
static bool dial_prepare(DialWorkSpace *ws, const CSRGraph *g) {
  // weight_t is 4 bytes under BPATH_WEIGHT_FLOAT and mean_weight is the
  // last member of CSRGraph: copying 8 bytes here read past the struct.
  // Zero-extend from the real width; the key stays deterministic either
  // way, which is what the cache needs from it.
  uint64_t mean_bits = 0;
  memcpy(&mean_bits, &g->mean_weight, sizeof(g->mean_weight));
  if (ws->mw_edges == g->edges && ws->mw_m == g->m &&
      ws->mw_mean_bits == mean_bits) {
    g_compo.prepare_cache_hits++;
    if (g_prune != DMMSY_PRUNE_OFF && !ws->minw_valid)
      dial_fill_minw(ws, g);
    if (ws->ring_ok)
      dial_ensure_ring(ws);
    return ws->ring_ok != 0;
  }

  weight_t mw = 0.0;
  if (g_prune != DMMSY_PRUNE_OFF) {
    if (ws->minw == NULL)
      ws->minw = (weight_t *)xmalloc(sizeof(weight_t) * g->n);
    // Fuse the max-weight scan (for ring sizing) and per-vertex min-out scan
    // (for the prepared prune tier) into a single cold pass over the edges.
    if (g->edges && g->offset) {
      for (node_t u = 0; u < g->n; u++) {
        weight_t mn = WEIGHT_MAX;
        for (node_t i = g->offset[u]; i < g->offset[u + 1]; i++) {
          weight_t w = g->edges[i].w;
          if (w > mw)
            mw = w;
          if (w < mn)
            mn = w;
        }
        ws->minw[u] = mn;
      }
    } else {
      for (node_t u = 0; u < g->n; u++)
        ws->minw[u] = WEIGHT_MAX;
    }
    ws->minw_valid = 1;
  } else {
    // When prune is OFF, scan edges sequentially without allocating or
    // writing per-vertex minw.
    if (g->edges && g->m > 0) {
      const Edge *edges = g->edges;
      node_t m = g->m;
      for (node_t i = 0; i < m; i++) {
        weight_t w = edges[i].w;
        if (w > mw)
          mw = w;
      }
    }
    ws->minw_valid = 0;
  }
  ws->max_w = mw;
  ws->mw_edges = g->edges;
  ws->mw_m = g->m;
  ws->mw_mean_bits = mean_bits;
  g_compo.prepare_scans++;

  // Pick the largest scale whose window still fits the ring, then cap
  // the ring at the size the graph can actually keep busy. A 1M-bucket
  // ring for a 1k-node graph is 4 MiB of buckets walked once per call
  // to move 1.5k entries; sizing it to ~n keeps the whole queue inside
  // L1/L2 at small n and costs nothing at large n, where the
  // fine-grained scale already makes R >= n.
  uint64_t scale = (uint64_t)DIAL_SCALE_DEFAULT;
  node_t r = ring_size_for(mw, scale);
  if (r != 0) {
    node_t rn = DIAL_MIN_RING;
#if DIAL_CAP_RING_TO_N
    while (rn < (uint64_t)g->n + 1u && rn < DIAL_RING_CAP)
      rn <<= 1;
#else
    while (rn < DIAL_RING_CAP)
      rn <<= 1;
#endif
    if (rn < r) {
      // Coarsen the scale until the window fits the smaller ring. The
      // window is floor(max_w*scale)+1 wide and must be < r, so
      // scale <= (r-2)/max_w; anything above that makes two live
      // entries alias and silently corrupts the extraction order.
      uint64_t s = 1;
      if (mw > 0.0) {
        double cap = ((double)rn - 2.0) / mw;
        s = (cap > 1.0) ? (uint64_t)cap : 1u;
      }
      if (s < scale) {
        scale = s;
        r = ring_size_for(mw, scale);
      }
    }
  }
  while (r == 0 && scale > 1) {
    scale /= 2;
    r = ring_size_for(mw, scale);
  }
  if (r == 0 || (mw > (weight_t)0.0 && (double)mw * (double)scale < 1.0)) {
    ws->ring_ok = 0;
    return false; // spread too wide or sub-quantum: run exact Radix Heap
  }
  dial_ensure_ring(ws);
  ws->scale = scale;
  dial_set_ring(ws, r);
  ws->ring_ok = 1;
  // A15: the window floor(max_w*scale)+1 must fit the ring, or two live
  // entries can share a bucket and the extraction order silently breaks.
  // ring_size_for constructs exactly this; the assert pins it down.
  assert((uint64_t)floor((double)ws->max_w * (double)scale) + 1 <
             (uint64_t)ws->ring_size &&
         "ring window aliasing: floor(max_w*scale)+1 must fit the ring");
  return true;
}

// Freshness gate for the preparation cache: drops the whole key, not just
// the pointer -- an edgeless graph has edges == NULL with m == 0, which is
// a valid key and would match a pointer-only invalidation.
void bpath_dial_invalidate_graph_cache(void) {
  dmmsy_workspace *owner = dmmsy_ws_thread_or(NULL);
  DialWorkSpace *ws = (DialWorkSpace *)dmmsy_ws_get(owner, DMMSY_SLOT_DIAL);
  if (ws != NULL) {
    ws->mw_edges = NULL;
    ws->mw_m = 0;
    ws->mw_mean_bits = 0;
    ws->minw_valid = 0;
  }
}

dmmsy_status bpath_dial_invalidate_graph_cache_ws(dmmsy_workspace *ws) {
  if (ws == NULL)
    return DMMSY_ERR_NULL_WORKSPACE;
  DialWorkSpace *d = (DialWorkSpace *)dmmsy_ws_get(ws, DMMSY_SLOT_DIAL);
  if (d != NULL) {
    d->mw_edges = NULL;
    d->mw_m = 0;
    d->mw_mean_bits = 0;
    d->minw_valid = 0;
  }
  return DMMSY_OK;
}

static dmmsy_status ssp_bpath_run(const CSRGraph *g, node_t src,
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
  DialWorkSpace *ws = get_dial_ws(owner, g->n, g->m, p);
  ws->use_heap =
      (dial_prepare(ws, g) && ring_precision_ok(ws, g, 0.0, 0.0)) ? 0 : 1;

  const node_t one_src[1] = {src};
#ifdef DIAL_WINDOW_CHECK
  bool direct = (ws->use_heap != 0);
#else
  bool direct = true;
#endif
  uint64_t overflows_before = g_compo.window_overflows;

  if (direct) {
    // Write directly into caller arrays and omit settled_at/dirty_d tracking
    // on the single-phase SSSP path (matches dijkstra_ref, zero memcpy).
    for (node_t i = 0; i < g->n; i++)
      d_out[i] = WEIGHT_MAX;
    if (pr_out != NULL) {
      for (node_t i = 0; i < g->n; i++)
        pr_out[i] = NODE_MAX;
    }
    d_out[src] = 0.0;
    ws->cur_d = d_out;
    ws->cur_pr = pr_out;
    ws->track_settled = 0;
    ws->track_dirty = 0;
    bmsp_rec_dial(g, one_src, 0, 1, 0.0, 0, ws, p);
    if (g_compo.window_overflows != overflows_before)
      return DMMSY_ERR_TRUNCATED;
    return DMMSY_OK;
  }

  dial_ensure_internal_labels(ws);
  dial_reset_labels(ws, g->n);
  ws->d[src] = 0.0;
  ws->pr[src] = NODE_MAX;
  ws->dirty_d[0] = src;
  ws->ds_cnt = 1;
  ws->cur_d = ws->d;
  ws->cur_pr = ws->pr;
  ws->track_settled = 0;
  ws->track_dirty = 1;

  // SSSP is BMSSP with one seed at label 0 and an unbounded budget.
  bmsp_rec_dial(g, one_src, 0, 1, 0.0, 0, ws, p);

  // The ring's window invariant is what keeps the extraction order the order
  // the labels say. A push that lands outside the window aliases another
  // live entry, and the answer comes back unordered -- a wrong answer, not a
  // slow one. The counter is live in the check builds; where it is not
  // compiled in it stays at zero and this costs nothing.
  if (g_compo.window_overflows != overflows_before)
    return DMMSY_ERR_TRUNCATED;

  if (d_out)
    memcpy(d_out, ws->d, sizeof(weight_t) * g->n);
  if (pr_out)
    memcpy(pr_out, ws->pr, sizeof(node_t) * g->n);
  return DMMSY_OK;
}

dmmsy_status ssp_bpath(const CSRGraph *g, node_t src, weight_t *d_out,
                       node_t *pr_out) {
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return ssp_bpath_run(g, src, d_out, pr_out, dmmsy_ws_thread_or(NULL));
}

dmmsy_status ssp_bpath_ws(dmmsy_workspace *ws, const CSRGraph *g, node_t src,
                          weight_t *d_out, node_t *pr_out) {
  if (ws == NULL)
    return DMMSY_ERR_NULL_WORKSPACE;
  dmmsy_status st = dmmsy_check_single(g, src, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return ssp_bpath_run(g, src, d_out, pr_out, ws);
}

static dmmsy_status bmsp_bpath_run(const CSRGraph *g, const node_t *src,
                                   const weight_t *seed_d, node_t len_src,
                                   weight_t B, weight_t *d_out, node_t *pr_out,
                                   dmmsy_workspace *owner) {
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");
  if (dmmsy_degenerate(g, src, seed_d, len_src, d_out, pr_out))
    return DMMSY_OK;

  Params p = get_params(g->n);
  DialWorkSpace *ws = get_dial_ws(owner, g->n, g->m, p);

  dial_ensure_internal_labels(ws);
  dial_ensure_settled(ws);
  dial_reset_labels(ws, g->n);
  ws->cur_d = ws->d;
  ws->cur_pr = ws->pr;
  ws->track_settled = 1;
  ws->track_dirty = 1;
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    assert(s < g->n && "seed id out of range");
    assert(ws->ds_cnt < g->n && "seed list has duplicates");
    ws->d[s] = seed_d[i];
    ws->pr[s] = NODE_MAX;
    // Record only genuinely labelled seeds: an unlabelled one is already
    // at its reset value, and if a phase later labels it the transition
    // check records it there. Recording it here too would book it twice.
    if (seed_d[i] != WEIGHT_MAX)
      ws->dirty_d[ws->ds_cnt++] = s;
  }

  ws->use_heap = dial_prepare(ws, g) ? 0 : 1;
  // Seed labels come from the caller. The ring must refuse the ones it
  // cannot represent exactly -- unquantisable ones would cast UB into a
  // bucket index, and ones so large that d*scale jitters past the window
  // alias buckets -- and answer on the heap instead, where the contract
  // is identical either way.
  if (!ws->use_heap) {
    weight_t dmax = 0.0;
    for (node_t i = 0; i < len_src; i++) {
      if (seed_d[i] == WEIGHT_MAX)
        continue;
      if (!label_quant_ok(seed_d[i], ws->scale)) {
        ws->use_heap = 1;
        break;
      }
      if (seed_d[i] > dmax)
        dmax = seed_d[i];
    }
    if (!ws->use_heap && !ring_precision_ok(ws, g, dmax, B))
      ws->use_heap = 1;
  }

  uint64_t overflows_before = g_compo.window_overflows;
  bmsp_rec_dial(g, src, 0, len_src, B, 0, ws, p);

  // A push outside the ring window aliases another live entry and the
  // extraction order breaks; the answer would come back unordered. The
  // engine refuses it rather than hand back a vector it cannot vouch for.
  if (g_compo.window_overflows != overflows_before)
    return DMMSY_ERR_TRUNCATED;

  if (d_out)
    memcpy(d_out, ws->d, sizeof(weight_t) * g->n);
  if (pr_out)
    memcpy(pr_out, ws->pr, sizeof(node_t) * g->n);
  return DMMSY_OK;
}

dmmsy_status bmsp_bpath(const CSRGraph *g, const node_t *src,
                        const weight_t *seed_d, node_t len_src, weight_t B,
                        weight_t *d_out, node_t *pr_out) {
  dmmsy_status st =
      dmmsy_check_multi(g, src, seed_d, len_src, B, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return bmsp_bpath_run(g, src, seed_d, len_src, B, d_out, pr_out,
                        dmmsy_ws_thread_or(NULL));
}

dmmsy_status bmsp_bpath_ws(dmmsy_workspace *ws, const CSRGraph *g,
                           const node_t *src, const weight_t *seed_d,
                           node_t len_src, weight_t B, weight_t *d_out,
                           node_t *pr_out) {
  if (ws == NULL)
    return DMMSY_ERR_NULL_WORKSPACE;
  dmmsy_status st =
      dmmsy_check_multi(g, src, seed_d, len_src, B, d_out, pr_out);
  if (st != DMMSY_OK)
    return st;
  return bmsp_bpath_run(g, src, seed_d, len_src, B, d_out, pr_out, ws);
}
