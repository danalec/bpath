// bpath_internal.h -- Internal structures and helpers shared across bpath.c,
// bpath_astar.c, bpath_routing.c, and bpath_compact.c.
// Not part of the public API; nothing outside src/ should include this.

#ifndef BPATH_INTERNAL_H
#define BPATH_INTERNAL_H

#include "../include/bpath.h"
#include "dmmsy_internal.h"

#include <assert.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if defined(__x86_64__) || defined(_M_X64)
#define BPATH_HAVE_X86_SIMD 1
#else
#define BPATH_HAVE_X86_SIMD 0
#endif

#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__) &&        \
    !defined(_MSC_VER)
#define BPATH_HAVE_X86_TARGET_ATTR 1
#define BPATH_TARGET_AVX2 __attribute__((target("avx2,bmi,bmi2,lzcnt")))
#define BPATH_TARGET_AVX512                                                    \
  __attribute__((                                                              \
      target("avx512f,avx512cd,avx512dq,avx512vl,avx2,bmi,bmi2,lzcnt")))
#else
#define BPATH_HAVE_X86_TARGET_ATTR 0
#define BPATH_TARGET_AVX2
#define BPATH_TARGET_AVX512
#endif

#if defined(_MSC_VER) || defined(__cplusplus)
#define BPATH_RESTRICT __restrict
#else
#define BPATH_RESTRICT restrict
#endif

#if defined(__GNUC__) || defined(__clang__)
#define BPATH_PREFETCH_R(ptr) __builtin_prefetch((ptr), 0, 1)
#define BPATH_PREFETCH_W(ptr) __builtin_prefetch((ptr), 1, 1)
#else
#define BPATH_PREFETCH_R(ptr) ((void)(ptr))
#define BPATH_PREFETCH_W(ptr) ((void)(ptr))
#endif

#if defined(__aarch64__) || defined(_M_ARM64)
#define BPATH_HAVE_NEON 1
#else
#define BPATH_HAVE_NEON 0
#endif

#if defined(_MSC_VER)
#define BPATH_COLD_NOINLINE __declspec(noinline)
#elif defined(__GNUC__) || defined(__clang__)
#define BPATH_COLD_NOINLINE __attribute__((cold, noinline))
#else
#define BPATH_COLD_NOINLINE
#endif

#define BP_TIER_SCALAR 0
#define BP_TIER_SWAR 1
#define BP_TIER_SWAR_PIPE 2
#define BP_TIER_SIMD128 3
#define BP_TIER_AVX2 4
#define BP_TIER_AVX512 5

#define BP_DIAL_SCALE_DEFAULT UINT64_C(1000)
#define BP_DIAL_RING_CAP ((node_t)1u << 20)
#define BP_DIAL_MIN_RING ((node_t)64u)
#define BP_SMALL_N_CUTOFF ((node_t)2048u)
#define BP_SMALL_K_CUTOFF ((node_t)64u)
#define BP_RADIX2_N_CUTOFF ((node_t)2000000u)

// ---- IEEE-754 order bijections (pure unsigned C99, branchless) ------------

static inline weight_t bpath_canon_zero(weight_t x) {
  return (x == (weight_t)0.0) ? (weight_t)0.0 : x;
}

static inline uint64_t bpath_weight_to_ord64(weight_t x) {
  x = bpath_canon_zero(x);
#ifdef BPATH_WEIGHT_FLOAT
  uint32_t u = 0;
  memcpy(&u, &x, sizeof(u));
  uint32_t mask = (0u - (u >> 31)) | UINT32_C(0x80000000);
  return (uint64_t)(u ^ mask);
#else
  uint64_t u = 0;
  memcpy(&u, &x, sizeof(u));
  uint64_t mask = (UINT64_C(0) - (u >> 63)) | (UINT64_C(1) << 63);
  return u ^ mask;
#endif
}

static inline weight_t bpath_ord64_to_weight(uint64_t o) {
#ifdef BPATH_WEIGHT_FLOAT
  uint32_t u32 = (uint32_t)o;
  uint32_t mask = (0u - ((~u32) >> 31)) | UINT32_C(0x80000000);
  uint32_t bits = u32 ^ mask;
  float out = 0.0f;
  memcpy(&out, &bits, sizeof(out));
  return out;
#else
  uint64_t mask = (UINT64_C(0) - ((~o) >> 63)) | (UINT64_C(1) << 63);
  uint64_t bits = o ^ mask;
  double out = 0.0;
  memcpy(&out, &bits, sizeof(out));
  return out;
#endif
}

// Fast bit-direct encoding when every label is guaranteed >= +0.0.
static inline uint64_t bpath_pos_to_ord64(weight_t x) {
  x = bpath_canon_zero(x);
#ifdef BPATH_WEIGHT_FLOAT
  uint32_t u = 0;
  memcpy(&u, &x, sizeof(u));
  return (uint64_t)u;
#else
  uint64_t u = 0;
  memcpy(&u, &x, sizeof(u));
  return u;
#endif
}

static inline weight_t bpath_ord64_to_pos(uint64_t o) {
#ifdef BPATH_WEIGHT_FLOAT
  uint32_t bits = (uint32_t)o;
  float out = 0.0f;
  memcpy(&out, &bits, sizeof(out));
  return out;
#else
  double out = 0.0;
  memcpy(&out, &o, sizeof(out));
  return out;
#endif
}

// Direct raw-bit load of an already-canonicalized non-negative weight_t.
static inline uint64_t bpath_load_pos_key(const weight_t *p) {
#ifdef BPATH_WEIGHT_FLOAT
  uint32_t u = 0;
  memcpy(&u, p, sizeof(u));
  return (uint64_t)u;
#else
  uint64_t u = 0;
  memcpy(&u, p, sizeof(u));
  return u;
#endif
}

static inline int bpath_is_exact_int_f64(double x) {
  uint64_t bits = 0;
  memcpy(&bits, &x, sizeof(bits));
  bits &= UINT64_C(0x7FFFFFFFFFFFFFFF);
  double a = 0.0;
  memcpy(&a, &bits, sizeof(a));
  return isfinite(x) && (a >= 4503599627370496.0 || ((double)(uint64_t)a == a));
}

static inline node_t bpath_ring_size_for(weight_t max_w, uint64_t scale) {
  double q = ceil((double)max_w * (double)scale);
  if (!(q >= 0.0) || q >= (double)(BP_DIAL_RING_CAP - 1u))
    return 0;
  uint64_t need = (uint64_t)q + 2u;
  node_t r = BP_DIAL_MIN_RING;
  while ((uint64_t)r < need && r < BP_DIAL_RING_CAP)
    r <<= 1;
  return ((uint64_t)r >= need) ? r : 0;
}

// ---- Workspace sub-structures (alignment-ordered, zero excessive padding) -

typedef struct {
  uint32_t *stamp;
  node_t cap;
  uint32_t gen;
} BPathGenStamp;

typedef struct {
  uint32_t *stamp;
  weight_t *d;
  node_t *pr;
  node_t *root;
  node_t cap;
  uint32_t gen;
} BPathSparseBuf;

typedef struct {
  weight_t *d;
  node_t *v;
  node_t cap;
} BPathHeap4;

#ifdef BPATH_NODE_64
typedef struct {
  node_t node;
  node_t next;
} BPathDialNode64;
#endif

typedef struct {
  node_t *bucket_head; // sized lazily to ring_cap, 0 = NIL
  uint64_t *occ0;      // sized lazily to ring_cap / 64
#ifndef BPATH_NODE_64
  uint64_t *pushes; // SWAR packed: ((uint64_t)next << 32) | (uint64_t)node
#else
  BPathDialNode64 *pushes;
#endif
  uint64_t occ1[256];
  uint64_t occ2[4];
  uint64_t cur_q;
  node_t ring_cap;
  node_t ring_size;
  node_t ring_mask;
  node_t occ0_words;
  node_t occ1_words;
  node_t push_cap;
  node_t push_cnt;
  node_t free_head;
  node_t live;
} BPathDial2;

typedef struct {
  uint64_t q;
  node_t v;
} BPathSeedEnt;

typedef struct {
  uint64_t key;
  node_t v;
} BPathRadixEnt;

typedef struct {
  BPathRadixEnt *e;
  node_t len;
  node_t cap;
} BPathRadixBkt;

typedef struct {
  uint64_t last;
  uint64_t occ[4];
  BPathRadixBkt b0;
  BPathRadixBkt bkt[256];
} BPathRadix16;

typedef struct {
  uint64_t last;
  uint64_t nonempty;
  BPathRadixBkt b0;
  BPathRadixBkt bkt[64];
} BPathRadix2;

typedef struct {
  const Edge *mw_edges;
  weight_t *minw;
  uint64_t *nbr_vw; // 8 B/arc SWAR ((w_u32 << 32) | v_u32) for exact int graphs
  uint64_t mw_mean_bits;
  uint64_t scale;
  weight_t max_w;
  weight_t min_pos_w;
  node_t mw_m;
  node_t mw_n;
  node_t minw_cap;
  node_t nbr_vw_cap;
  node_t prep_ring_size;
  int all_int;
  int ring_ok;
  int minw_valid;
  int nbr_vw_valid;
} BPathGraphCache;

typedef struct {
  BPathGraphCache gcache[2];
  BPathGenStamp seed;
  BPathGenStamp tgt;
  BPathGenStamp settled;
  BPathGenStamp bi_settled;
  BPathSparseBuf sp;
  BPathSparseBuf bi_sp;
  BPathHeap4 heap4;
  BPathDial2 dial2;
  BPathDial2 *bi_dial2;
  BPathRadix16 radix16;
  BPathRadix16 *bi_radix16;
  BPathRadix2 radix2;
  uint32_t *dist_u32;
  BPathSeedEnt *seed_buf;
  node_t dist_u32_cap;
  node_t seed_cap;
  node_t cap_n;
  int gcache_next;
} BPathWS;

// ---- Shared internal functions (implemented in src/bpath.c) ---------------

uint8_t bpath_max_supported_tier(void);
BPathWS *bpath_ws_acquire(dmmsy_workspace *owner, node_t n);
BPathGraphCache *bpath_prepare_graph(BPathWS *ws, const CSRGraph *g,
                                     int need_prune);
uint32_t bpath_gen_next(BPathGenStamp *gs, node_t n);
uint32_t bpath_sparse_next(BPathSparseBuf *sb, node_t n);

void bpath_dial_prepare(BPathDial2 *d, node_t ring_size, node_t init_reserve);
void bpath_dial_cleanup(BPathDial2 *d);
void bpath_dial_free(BPathDial2 *d);
BPATH_COLD_NOINLINE void bpath_dial_grow_pushes(BPathDial2 *d);

BPATH_COLD_NOINLINE void bpath_rbkt_grow(BPathRadixBkt *bk, node_t need);
void bpath_r16_clear(BPathRadix16 *r, uint64_t init_last);
void bpath_r16_free(BPathRadix16 *r);
void bpath_r2_clear(BPathRadix2 *r, uint64_t init_last);
void bpath_r2_free(BPathRadix2 *r);

bpath_status bpath_reconstruct_forward(const node_t *pr, node_t start,
                                       node_t goal, node_t *path_buf,
                                       node_t path_cap, node_t *out_len);
bpath_status bpath_reconstruct_bidir(const node_t *fwd_pr, const node_t *rev_pr,
                                     node_t start, node_t meet,
                                     node_t *path_buf, node_t path_cap,
                                     node_t *out_len);

// O(1) non-mutating peek for a pre-cached 8 B/arc SWAR nbr_vw table on ws.
static inline const uint64_t *bpath_peek_cached_nbr_vw(const BPathWS *ws,
                                                       const CSRGraph *g) {
#if !defined(BPATH_NODE_64) && !defined(BPATH_WEIGHT_FLOAT)
  for (int s = 0; s < 2; s++) {
    const BPathGraphCache *gc = &ws->gcache[s];
    if (gc->nbr_vw_valid && gc->mw_edges == g->edges && gc->mw_m == g->m &&
        gc->mw_n == g->n)
      return gc->nbr_vw;
  }
#else
  (void)ws;
  (void)g;
#endif
  return NULL;
}

#endif // BPATH_INTERNAL_H
