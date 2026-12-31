// bpath.c -- Generalized Bounded Multi-Source Shortest Paths (bpath).
//
// Unifies four exact monotone priority-queue executors behind one contract:
//   * BPATH_EXEC_HEAP4   : 4-ary comparison heap (SIMD / SWAR tournament)
//   * BPATH_EXEC_DIAL2   : bucket_q-less 3-level occupancy-bitmap circular ring
//                          with 64-bit SWAR free-list arena and pure-u32 +
//                          8 B/arc nbr_vw integer fast path
//   * BPATH_EXEC_RADIX16 : Base-16 IEEE-754 monotone Radix Heap (4-word SWAR
//                          occ[4], direct-bit positive keys, 2/4-way MLP,
//                          bulk tie memcpy, AVX-512VL 4-wide re-bucketing)
//   * BPATH_EXEC_RADIX2  : Base-2 IEEE-754 monotone Radix Heap (65 L1-hot
//                          buckets for extreme exponential weight spreads)
//
// Runtime CPUID + OSXSAVE + XGETBV(0) detection (cached in an atomic) selects
// whole-solver monomorphized kernels:
//   AVX-512VL (F+CD+DQ+VL) + BMI1/2 -> AVX2 + BMI1/2 -> SSE2/NEON -> SWAR.

#include "bpath_internal.h"

#if BPATH_HAVE_X86_SIMD
#if defined(_MSC_VER)
#include <immintrin.h>
#include <intrin.h>
#else
#include <cpuid.h>
#include <immintrin.h>
#endif
#elif BPATH_HAVE_NEON
#include <arm_neon.h>
#endif

// ---- Runtime SIMD detection (CPUID + OSXSAVE + XGETBV(0), atomic-cached) --

#define BP_TIER_UNINIT 0xFFu

#if defined(_MSC_VER)
static volatile long g_bp_detected_tier = (long)BP_TIER_UNINIT;
#else
static uint8_t g_bp_detected_tier = BP_TIER_UNINIT;
#endif

#if BPATH_HAVE_X86_SIMD && !defined(_MSC_VER)
static uint64_t bp_xgetbv0(void) {
  uint32_t eax = 0;
  uint32_t edx = 0;
  __asm__ __volatile__(".byte 0x0f, 0x01, 0xd0"
                       : "=a"(eax), "=d"(edx)
                       : "c"(0u));
  return ((uint64_t)edx << 32) | (uint64_t)eax;
}
#endif

static BPATH_COLD_NOINLINE uint8_t bp_detect_tier_slow(void) {
  uint8_t tier = BPATH_K_SWAR_PIPE;
#if BPATH_HAVE_X86_SIMD
  tier = BPATH_K_SIMD128;
#if BPATH_HAVE_X86_TARGET_ATTR
  {
    unsigned int eax = 0, ebx = 0, ecx = 0, edx = 0;
    __cpuid(0, eax, ebx, ecx, edx);
    unsigned int max_leaf = eax;
    __cpuid(1, eax, ebx, ecx, edx);
    int osxsave = (ecx & (1u << 27)) != 0u;
    int avx_bit = (ecx & (1u << 28)) != 0u;
    if (max_leaf >= 7u && osxsave && avx_bit) {
      uint64_t xcr0 = bp_xgetbv0();
      int os_ymm = (xcr0 & 0x06ull) == 0x06ull;
      int os_zmm = (xcr0 & 0xE6ull) == 0xE6ull;
      unsigned int ext_eax = 0, ext_ebx = 0, ext_ecx = 0, ext_edx = 0;
      __cpuid(0x80000000u, ext_eax, ext_ebx, ext_ecx, ext_edx);
      int has_lzcnt = 0;
      if (ext_eax >= 0x80000001u) {
        __cpuid(0x80000001u, ext_eax, ext_ebx, ext_ecx, ext_edx);
        has_lzcnt = (ext_ecx & (1u << 5)) != 0u;
      }
      __cpuid_count(7, 0, eax, ebx, ecx, edx);
      int has_avx2_bmi = os_ymm && has_lzcnt && ((ebx & (1u << 3)) != 0u) &&
                         ((ebx & (1u << 5)) != 0u) && ((ebx & (1u << 8)) != 0u);
      int has_avx512 = has_avx2_bmi && os_zmm && ((ebx & (1u << 16)) != 0u) &&
                       ((ebx & (1u << 17)) != 0u) &&
                       ((ebx & (1u << 28)) != 0u) && ((ebx & (1u << 31)) != 0u);
      if (has_avx512)
        tier = BPATH_K_AVX512;
      else if (has_avx2_bmi)
        tier = BPATH_K_AVX2;
    }
  }
#endif
#elif BPATH_HAVE_NEON
  tier = BPATH_K_SIMD128;
#endif

#if defined(_MSC_VER)
  _InterlockedExchange(&g_bp_detected_tier, (long)tier);
#elif defined(__GNUC__) || defined(__clang__)
  __atomic_store_n(&g_bp_detected_tier, tier, __ATOMIC_RELAXED);
#else
  g_bp_detected_tier = tier;
#endif
  return tier;
}

uint8_t bpath_max_supported_tier(void) {
#if defined(_MSC_VER)
  long t = _InterlockedOr(&g_bp_detected_tier, 0);
  if ((uint32_t)t != BP_TIER_UNINIT)
    return (uint8_t)t;
  return bp_detect_tier_slow();
#elif defined(__GNUC__) || defined(__clang__)
  uint8_t t = __atomic_load_n(&g_bp_detected_tier, __ATOMIC_RELAXED);
  if (t != BP_TIER_UNINIT)
    return t;
  return bp_detect_tier_slow();
#else
  if (g_bp_detected_tier != BP_TIER_UNINIT)
    return g_bp_detected_tier;
  return bp_detect_tier_slow();
#endif
}

uint8_t bpath_detected_kernel(void) {
  return bpath_max_supported_tier();
}

int bpath_kernel_is_supported(uint8_t kernel) {
  if (kernel <= BPATH_K_SWAR_PIPE)
    return 1;
  return kernel <= bpath_max_supported_tier();
}

const char *bpath_kernel_str(uint8_t kernel) {
  switch (kernel) {
  case BPATH_K_SCALAR:
    return "scalar";
  case BPATH_K_SWAR:
    return "swar";
  case BPATH_K_SWAR_PIPE:
    return "swar-pipe";
  case BPATH_K_SIMD128:
    return "simd128";
  case BPATH_K_AVX2:
    return "avx2";
  case BPATH_K_AVX512:
    return "avx512";
  default:
    return "unknown";
  }
}

static uint8_t bp_resolve_kernel(uint32_t flags) {
  uint8_t max_t = bpath_max_supported_tier();
  if (flags & BPATH_KERNEL_SCALAR)
    return BPATH_K_SCALAR;
  if (flags & BPATH_KERNEL_SWAR)
    return BPATH_K_SWAR;
  if (flags & BPATH_KERNEL_SWAR_PIPE)
    return BPATH_K_SWAR_PIPE;
  if (flags & BPATH_KERNEL_SIMD128)
    return (BPATH_K_SIMD128 < max_t) ? BPATH_K_SIMD128 : max_t;
  if (flags & BPATH_KERNEL_AVX2)
    return (BPATH_K_AVX2 < max_t) ? BPATH_K_AVX2 : max_t;
  if (flags & BPATH_KERNEL_AVX512)
    return max_t;
  return max_t;
}

// ---- Shared workspace & queue lifecycle -----------------------------------

uint32_t bpath_gen_next(BPathGenStamp *gs, node_t n) {
  if (gs->cap < n) {
    free(gs->stamp);
    gs->stamp = (uint32_t *)xcalloc((size_t)(n ? n : 1u), sizeof(uint32_t));
    gs->cap = n ? n : 1u;
    gs->gen = 0u;
  }
  gs->gen++;
  if (gs->gen == 0u) {
    memset(gs->stamp, 0, sizeof(uint32_t) * (size_t)gs->cap);
    gs->gen = 1u;
  }
  return gs->gen;
}

uint32_t bpath_sparse_next(BPathSparseBuf *sb, node_t n) {
  if (sb->cap < n) {
    node_t alloc_n = n ? n : 1u;
    free(sb->stamp);
    free(sb->d);
    free(sb->pr);
    free(sb->root);
    sb->stamp = (uint32_t *)xcalloc((size_t)alloc_n, sizeof(uint32_t));
    sb->d = (weight_t *)xmalloc(sizeof(weight_t) * (size_t)alloc_n);
    sb->pr = (node_t *)xmalloc(sizeof(node_t) * (size_t)alloc_n);
    sb->root = (node_t *)xmalloc(sizeof(node_t) * (size_t)alloc_n);
    sb->cap = alloc_n;
    sb->gen = 0u;
  }
  sb->gen++;
  if (sb->gen == 0u) {
    memset(sb->stamp, 0, sizeof(uint32_t) * (size_t)sb->cap);
    sb->gen = 1u;
  }
  return sb->gen;
}

void bpath_dial_cleanup(BPathDial2 *d) {
  for (uint32_t g2 = 0; g2 < 4u; g2++) {
    uint64_t m2 = d->occ2[g2];
    d->occ2[g2] = 0ull;
    while (m2 != 0ull) {
      uint32_t b2 = dmmsy_ctz64(m2);
      m2 &= m2 - 1u;
      node_t w1 = ((node_t)g2 << 6) | (node_t)b2;
      uint64_t m1 = d->occ1[w1];
      d->occ1[w1] = 0ull;
      while (m1 != 0ull) {
        uint32_t b1 = dmmsy_ctz64(m1);
        m1 &= m1 - 1u;
        node_t w0 = (w1 << 6) | (node_t)b1;
        if (w0 < (d->ring_cap >> 6)) {
          uint64_t m0 = d->occ0[w0];
          d->occ0[w0] = 0ull;
          while (m0 != 0ull) {
            uint32_t b0 = dmmsy_ctz64(m0);
            m0 &= m0 - 1u;
            node_t slot = (w0 << 6) | (node_t)b0;
            if (slot < d->ring_cap)
              d->bucket_head[slot] = 0u;
          }
        }
      }
    }
  }
  d->live = 0u;
  d->free_head = 0u;
  d->push_cnt = 1u;
}

void bpath_dial_prepare(BPathDial2 *d, node_t ring_size, node_t init_reserve) {
  assert(ring_size >= BP_DIAL_MIN_RING && (ring_size & (ring_size - 1u)) == 0u);
  if (d->live != 0u || (d->occ2[0] | d->occ2[1] | d->occ2[2] | d->occ2[3]) != 0)
    bpath_dial_cleanup(d);

  if (d->ring_cap < ring_size) {
    node_t old_cap = d->ring_cap;
    node_t old_w0 = old_cap >> 6;
    node_t new_w0 = ring_size >> 6;
    d->bucket_head =
        (node_t *)xrealloc(d->bucket_head, sizeof(node_t) * (size_t)ring_size);
    memset(d->bucket_head + old_cap, 0,
           sizeof(node_t) * (size_t)(ring_size - old_cap));
    d->occ0 = (uint64_t *)xrealloc(d->occ0, sizeof(uint64_t) * (size_t)new_w0);
    memset(d->occ0 + old_w0, 0, sizeof(uint64_t) * (size_t)(new_w0 - old_w0));
    d->ring_cap = ring_size;
  }

  node_t want = (init_reserve < 256u) ? 256u : init_reserve;
  if (d->push_cap < want) {
    d->push_cap = want;
#ifndef BPATH_NODE_64
    d->pushes =
        (uint64_t *)xrealloc(d->pushes, sizeof(uint64_t) * ((size_t)want + 1u));
#else
    d->pushes = (BPathDialNode64 *)xrealloc(d->pushes, sizeof(BPathDialNode64) *
                                                           ((size_t)want + 1u));
#endif
  }

  d->ring_size = ring_size;
  d->ring_mask = ring_size - 1u;
  d->occ0_words = ring_size >> 6;
  d->occ1_words = (d->occ0_words + 63u) >> 6;
  d->push_cnt = 1u;
  d->free_head = 0u;
  d->live = 0u;
}

BPATH_COLD_NOINLINE void bpath_dial_grow_pushes(BPathDial2 *d) {
  node_t ncap = d->push_cap ? d->push_cap * 2u : 4096u;
  d->push_cap = ncap;
#ifndef BPATH_NODE_64
  d->pushes =
      (uint64_t *)xrealloc(d->pushes, sizeof(uint64_t) * ((size_t)ncap + 1u));
#else
  d->pushes = (BPathDialNode64 *)xrealloc(d->pushes, sizeof(BPathDialNode64) *
                                                         ((size_t)ncap + 1u));
#endif
}

void bpath_dial_free(BPathDial2 *d) {
  if (d == NULL)
    return;
  free(d->bucket_head);
  free(d->occ0);
  free(d->pushes);
  memset(d, 0, sizeof(*d));
}

BPATH_COLD_NOINLINE void bpath_rbkt_grow(BPathRadixBkt *bk, node_t need) {
  node_t ncap = bk->cap ? bk->cap * 2u : 16u;
  while (ncap < need)
    ncap *= 2u;
  bk->e =
      (BPathRadixEnt *)xrealloc(bk->e, sizeof(BPathRadixEnt) * (size_t)ncap);
  bk->cap = ncap;
}

void bpath_r16_clear(BPathRadix16 *r, uint64_t init_last) {
  r->b0.len = 0u;
  for (uint32_t w = 0; w < 4u; w++) {
    uint64_t m = r->occ[w];
    r->occ[w] = 0ull;
    while (m != 0ull) {
      uint32_t bit = dmmsy_ctz64(m);
      m &= m - 1u;
      r->bkt[(w << 6) | bit].len = 0u;
    }
  }
  r->last = init_last;
}

void bpath_r16_free(BPathRadix16 *r) {
  if (r == NULL)
    return;
  free(r->b0.e);
  for (int i = 0; i < 256; i++)
    free(r->bkt[i].e);
  memset(r, 0, sizeof(*r));
}

void bpath_r2_clear(BPathRadix2 *r, uint64_t init_last) {
  r->b0.len = 0u;
  uint64_t m = r->nonempty;
  r->nonempty = 0ull;
  while (m != 0ull) {
    uint32_t bit = dmmsy_ctz64(m);
    m &= m - 1u;
    r->bkt[bit].len = 0u;
  }
  r->last = init_last;
}

void bpath_r2_free(BPathRadix2 *r) {
  if (r == NULL)
    return;
  free(r->b0.e);
  for (int i = 0; i < 64; i++)
    free(r->bkt[i].e);
  memset(r, 0, sizeof(*r));
}

static void bp_graph_cache_free(BPathGraphCache *gc) {
  free(gc->minw);
  free(gc->nbr_vw);
  memset(gc, 0, sizeof(*gc));
}

static void bpath_ws_free(void *p) {
  BPathWS *ws = (BPathWS *)p;
  if (ws == NULL)
    return;
  bp_graph_cache_free(&ws->gcache[0]);
  bp_graph_cache_free(&ws->gcache[1]);
  free(ws->seed.stamp);
  free(ws->tgt.stamp);
  free(ws->settled.stamp);
  free(ws->bi_settled.stamp);
  free(ws->sp.stamp);
  free(ws->sp.d);
  free(ws->sp.pr);
  free(ws->sp.root);
  free(ws->bi_sp.stamp);
  free(ws->bi_sp.d);
  free(ws->bi_sp.pr);
  free(ws->bi_sp.root);
  free(ws->heap4.d);
  free(ws->heap4.v);
  bpath_dial_free(&ws->dial2);
  if (ws->bi_dial2 != NULL) {
    bpath_dial_free(ws->bi_dial2);
    free(ws->bi_dial2);
  }
  bpath_r16_free(&ws->radix16);
  if (ws->bi_radix16 != NULL) {
    bpath_r16_free(ws->bi_radix16);
    free(ws->bi_radix16);
  }
  bpath_r2_free(&ws->radix2);
  free(ws->dist_u32);
  free(ws->seed_buf);
  free(ws);
}

BPathWS *bpath_ws_acquire(dmmsy_workspace *owner, node_t n) {
  BPathWS *ws = (BPathWS *)dmmsy_ws_get(owner, DMMSY_SLOT_BPATH);
  if (ws == NULL) {
    ws = (BPathWS *)xcalloc(1, sizeof(BPathWS));
    ws->cap_n = n;
    dmmsy_ws_put(owner, DMMSY_SLOT_BPATH, ws, bpath_ws_free);
    return ws;
  }
  if (n > ws->cap_n)
    ws->cap_n = n;
  return ws;
}

// ---- Graph metadata & 8 B/arc SWAR nbr_vw cache (2-slot) ------------------

static void bp_fill_minw(BPathGraphCache *gc, const CSRGraph *g) {
  if (gc->minw_cap < g->n) {
    gc->minw = (weight_t *)xrealloc(gc->minw, sizeof(weight_t) * (size_t)g->n);
    gc->minw_cap = g->n;
  }
  if (g->edges != NULL && g->offset != NULL) {
    for (node_t u = 0; u < g->n; u++) {
      weight_t mn = WEIGHT_MAX;
      for (node_t i = g->offset[u]; i < g->offset[u + 1u]; i++) {
        weight_t w = g->edges[i].w;
        if (w < mn)
          mn = w;
      }
      gc->minw[u] = mn;
    }
  } else {
    for (node_t u = 0; u < g->n; u++)
      gc->minw[u] = WEIGHT_MAX;
  }
  gc->minw_valid = 1;
}

BPathGraphCache *bpath_prepare_graph(BPathWS *ws, const CSRGraph *g,
                                     int need_prune) {
  uint64_t mean_bits = 0;
  memcpy(&mean_bits, &g->mean_weight, sizeof(g->mean_weight));

  for (int slot = 0; slot < 2; slot++) {
    BPathGraphCache *gc = &ws->gcache[slot];
    if (gc->mw_edges == g->edges && gc->mw_m == g->m && gc->mw_n == g->n &&
        gc->mw_mean_bits == mean_bits) {
      if (need_prune && !gc->minw_valid)
        bp_fill_minw(gc, g);
      return gc;
    }
  }

  int pick = ws->gcache_next & 1;
  ws->gcache_next = pick ^ 1;
  BPathGraphCache *gc = &ws->gcache[pick];

  weight_t mw = (weight_t)0.0;
  weight_t mp = WEIGHT_MAX;
  int all_int = 1;

  if (need_prune) {
    if (gc->minw_cap < g->n) {
      gc->minw =
          (weight_t *)xrealloc(gc->minw, sizeof(weight_t) * (size_t)g->n);
      gc->minw_cap = g->n;
    }
    if (g->edges != NULL && g->offset != NULL) {
      for (node_t u = 0; u < g->n; u++) {
        weight_t mn = WEIGHT_MAX;
        for (node_t i = g->offset[u]; i < g->offset[u + 1u]; i++) {
          weight_t w = g->edges[i].w;
          if (w > mw)
            mw = w;
          if (w > (weight_t)0.0 && w < mp)
            mp = w;
          if (w < mn)
            mn = w;
          if (all_int && !bpath_is_exact_int_f64((double)w))
            all_int = 0;
        }
        gc->minw[u] = mn;
      }
    } else {
      for (node_t u = 0; u < g->n; u++)
        gc->minw[u] = WEIGHT_MAX;
    }
    gc->minw_valid = 1;
  } else {
    if (g->edges != NULL && g->m > 0) {
      const Edge *edges = g->edges;
      node_t m = g->m;
      for (node_t i = 0; i < m; i++) {
        weight_t w = edges[i].w;
        if (w > mw)
          mw = w;
        if (w > (weight_t)0.0 && w < mp)
          mp = w;
        if (all_int && !bpath_is_exact_int_f64((double)w))
          all_int = 0;
      }
    }
    gc->minw_valid = 0;
  }

  gc->max_w = mw;
  gc->min_pos_w = mp;
  gc->all_int = all_int;
  gc->mw_edges = g->edges;
  gc->mw_m = g->m;
  gc->mw_n = g->n;
  gc->mw_mean_bits = mean_bits;

  uint64_t scale;
  node_t r;
  if (all_int && bpath_ring_size_for(mw, 1u) != 0) {
    scale = 1u;
    r = bpath_ring_size_for(mw, 1u);
  } else {
    scale = BP_DIAL_SCALE_DEFAULT;
    r = bpath_ring_size_for(mw, scale);
    if (r != 0) {
      node_t rn = BP_DIAL_MIN_RING;
      while ((uint64_t)rn < (uint64_t)g->n + 1u && rn < BP_DIAL_RING_CAP)
        rn <<= 1;
      if (rn < r) {
        uint64_t s = 1u;
        if (mw > (weight_t)0.0) {
          double cap = ((double)rn - 2.0) / (double)mw;
          s = (cap > 1.0) ? (uint64_t)cap : 1u;
        }
        if (s < scale) {
          scale = s;
          r = bpath_ring_size_for(mw, scale);
        }
      }
    }
    while (r == 0 && scale > 1u) {
      scale /= 2u;
      r = bpath_ring_size_for(mw, scale);
    }
  }

  if (r == 0 || (mw > (weight_t)0.0 && (double)mw * (double)scale < 1.0)) {
    gc->ring_ok = 0;
    gc->scale = 1u;
    gc->prep_ring_size = 0u;
  } else {
    gc->ring_ok = 1;
    gc->scale = scale;
    gc->prep_ring_size = r;
  }

  // Build 8 B/arc SWAR packed nbr_vw cache for exact u32 integer graphs.
  gc->nbr_vw_valid = 0;
#if !defined(BPATH_NODE_64) && !defined(BPATH_WEIGHT_FLOAT)
  if (gc->all_int && gc->ring_ok && gc->scale == 1u && g->m > 0 &&
      g->edges != NULL && mw <= (weight_t)UINT32_MAX &&
      (double)g->n * (double)mw < (double)INT32_MAX) {
    if (gc->nbr_vw_cap < g->m) {
      gc->nbr_vw =
          (uint64_t *)xrealloc(gc->nbr_vw, sizeof(uint64_t) * (size_t)g->m);
      gc->nbr_vw_cap = g->m;
    }
    uint64_t *dst = gc->nbr_vw;
    const Edge *src_e = g->edges;
    node_t m = g->m;
    for (node_t i = 0; i < m; i++) {
      uint32_t wu = (uint32_t)src_e[i].w;
      dst[i] = ((uint64_t)wu << 32) | (uint64_t)src_e[i].v;
    }
    gc->nbr_vw_valid = 1;
  }
#endif

  return gc;
}

static void bp_invalidate_ws(BPathWS *ws) {
  if (ws == NULL)
    return;
  for (int slot = 0; slot < 2; slot++) {
    ws->gcache[slot].mw_edges = NULL;
    ws->gcache[slot].mw_m = 0;
    ws->gcache[slot].mw_n = 0;
    ws->gcache[slot].mw_mean_bits = 0;
    ws->gcache[slot].minw_valid = 0;
    ws->gcache[slot].nbr_vw_valid = 0;
  }
}

void bpath_invalidate_graph_cache(void) {
  dmmsy_workspace *owner = dmmsy_ws_thread_or(NULL);
  BPathWS *ws = (BPathWS *)dmmsy_ws_get(owner, DMMSY_SLOT_BPATH);
  bp_invalidate_ws(ws);
}

bpath_status bpath_invalidate_graph_cache_ws(bpath_workspace *ws) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  BPathWS *b = (BPathWS *)dmmsy_ws_get(ws, DMMSY_SLOT_BPATH);
  bp_invalidate_ws(b);
  return BPATH_OK;
}

// ---- Path reconstruction (zero heap allocation) ---------------------------

bpath_status bpath_reconstruct_forward(const node_t *pr, node_t start,
                                       node_t goal, node_t *path_buf,
                                       node_t path_cap, node_t *out_len) {
  node_t len = 0;
  node_t cur = goal;
  for (;;) {
    len++;
    if (cur == start)
      break;
    cur = pr[cur];
    if (cur == NODE_MAX)
      break;
  }
  *out_len = len;
  if (path_buf == NULL)
    return (path_cap == 0u) ? BPATH_OK : BPATH_ERR_NULL_OUT;
  if (path_cap < len)
    return BPATH_ERR_TRUNCATED;

  node_t idx = len;
  cur = goal;
  for (;;) {
    path_buf[--idx] = cur;
    if (cur == start || idx == 0u)
      break;
    cur = pr[cur];
    if (cur == NODE_MAX)
      break;
  }
  return BPATH_OK;
}

bpath_status bpath_reconstruct_bidir(const node_t *fwd_pr, const node_t *rev_pr,
                                     node_t start, node_t meet,
                                     node_t *path_buf, node_t path_cap,
                                     node_t *out_len) {
  node_t flen = 0;
  node_t cur = meet;
  for (;;) {
    flen++;
    if (cur == start)
      break;
    cur = fwd_pr[cur];
    if (cur == NODE_MAX)
      break;
  }
  node_t blen = 0;
  cur = rev_pr[meet];
  while (cur != NODE_MAX) {
    blen++;
    cur = rev_pr[cur];
  }
  node_t total = flen + blen;
  *out_len = total;
  if (path_buf == NULL)
    return (path_cap == 0u) ? BPATH_OK : BPATH_ERR_NULL_OUT;
  if (path_cap < total)
    return BPATH_ERR_TRUNCATED;

  node_t idx = flen;
  cur = meet;
  for (;;) {
    path_buf[--idx] = cur;
    if (cur == start || idx == 0u)
      break;
    cur = fwd_pr[cur];
    if (cur == NODE_MAX)
      break;
  }
  idx = flen;
  cur = rev_pr[meet];
  while (cur != NODE_MAX) {
    path_buf[idx++] = cur;
    cur = rev_pr[cur];
  }
  return BPATH_OK;
}

// ---- Status / Executor Strings --------------------------------------------

const char *bpath_status_str(bpath_status st) {
  switch (st) {
  case BPATH_OK:
    return "ok";
  case BPATH_ERR_NULL_GRAPH:
    return "graph pointer is NULL";
  case BPATH_ERR_NULL_OUT:
    return "output buffer is NULL";
  case BPATH_ERR_NULL_WORKSPACE:
    return "workspace pointer is NULL";
  case BPATH_ERR_NO_SEEDS:
    return "len_src is zero";
  case BPATH_ERR_NULL_SEEDS:
    return "src pointer is NULL";
  case BPATH_ERR_BAD_SOURCE:
    return "source vertex is outside [0, n)";
  case BPATH_ERR_DUPLICATE_SEEDS:
    return "src[] contains a repeated vertex";
  case BPATH_ERR_BAD_BUDGET:
    return "budget is NaN";
  case BPATH_ERR_BAD_TARGET:
    return "target vertex is outside [0, n)";
  case BPATH_ERR_NULL_TARGETS:
    return "targets pointer is NULL with len_targets > 0";
  case BPATH_ERR_TRUNCATED:
    return "output buffer capacity exceeded or ring window overflowed";
  case BPATH_ERR_INVALID_WEIGHT:
    return "weight, profile, or penalty is invalid";
  case BPATH_ERR_INVALID_SEED_POTENTIALS:
    return "seed potential or departure time is invalid";
  case BPATH_ERR_BAD_ARG:
    return "invalid argument";
  default:
    return "unknown bpath status";
  }
}

const char *bpath_executor_str(uint8_t exec) {
  switch (exec) {
  case BPATH_EXEC_HEAP4:
    return "heap4";
  case BPATH_EXEC_DIAL2:
    return "dial2";
  case BPATH_EXEC_RADIX16:
    return "radix16";
  case BPATH_EXEC_RADIX2:
    return "radix2";
  default:
    return "unknown";
  }
}

// ---- Shared context & predicates used by bpath_kernels_inc.h --------------

typedef struct {
  weight_t *d;
  node_t *pr;
  node_t *root;
  uint32_t *stamp;
  bpath_entry *out_buf;
  weight_t last_settled;
  weight_t budget;
  uint32_t gen;
  node_t out_cap;
  node_t out_cnt;
  node_t settled_cnt;
  node_t remaining_targets;
  node_t max_settled;
  int out_overflow;
  int early_stopped;
  int window_overflow;
  int stop_any_target;
  int has_targets;
  int bounded;
  int exclusive;
  int prune;
} BPathCtx;

static int bp_cmp_seed(const void *a, const void *b) {
  uint64_t qa = ((const BPathSeedEnt *)a)->q;
  uint64_t qb = ((const BPathSeedEnt *)b)->q;
  return (qa > qb) - (qa < qb);
}

static inline int bp_in_budget(weight_t x, weight_t budget, int bounded,
                               int exclusive) {
  if (!bounded)
    return 1;
  return exclusive ? (x < budget) : (x <= budget);
}

static inline int bp_prune_skip(weight_t du, weight_t minw_u, weight_t budget,
                                int bounded, int exclusive) {
  if (!bounded)
    return 0;
  if (minw_u == WEIGHT_MAX)
    return 1;
  weight_t lb = du + minw_u;
  return exclusive ? (lb >= budget) : (lb > budget);
}

static inline weight_t bp_ctx_get_d(const BPathCtx *ctx, node_t v,
                                    int is_sparse) {
  if (is_sparse)
    return (ctx->stamp[v] == ctx->gen) ? ctx->d[v] : WEIGHT_MAX;
  return ctx->d[v];
}

static inline void bp_ctx_set_state(BPathCtx *ctx, node_t v, weight_t nd,
                                    node_t p, node_t rt, int is_sparse,
                                    int has_root) {
  if (is_sparse)
    ctx->stamp[v] = ctx->gen;
  ctx->d[v] = nd;
  if (ctx->pr != NULL)
    ctx->pr[v] = p;
  if (has_root)
    ctx->root[v] = rt;
}

static inline int bp_ctx_on_settle(BPathWS *ws, BPathCtx *ctx, node_t u,
                                   weight_t du, int is_sparse, int has_stop) {
  ctx->settled_cnt++;
  ctx->last_settled = du;
  if (is_sparse && ctx->out_buf != NULL) {
    if (ctx->out_cnt < ctx->out_cap) {
      bpath_entry *e = &ctx->out_buf[ctx->out_cnt++];
      e->v = u;
      e->pr = ctx->pr[u];
      e->root = ctx->root[u];
      e->d = du;
    } else {
      ctx->out_overflow = 1;
    }
  }
  if (has_stop) {
    if (ctx->has_targets && ws->tgt.stamp[u] == ws->tgt.gen) {
      ws->tgt.stamp[u] = 0u;
      ctx->remaining_targets--;
      if (ctx->stop_any_target || ctx->remaining_targets == 0u) {
        ctx->early_stopped = 1;
        return 1;
      }
    }
    if (ctx->max_settled > 0u && ctx->settled_cnt >= ctx->max_settled) {
      ctx->early_stopped = 1;
      return 1;
    }
  }
  return 0;
}

// ---- Monomorphized kernel tier instantiations -----------------------------

#define BP_K_TAG scalar
#define BP_K_TIER BP_TIER_SCALAR
#define BP_K_ATTR
#include "bpath_kernels_inc.h"

#define BP_K_TAG swar
#define BP_K_TIER BP_TIER_SWAR
#define BP_K_ATTR
#include "bpath_kernels_inc.h"

#define BP_K_TAG swar_pipe
#define BP_K_TIER BP_TIER_SWAR_PIPE
#define BP_K_ATTR
#include "bpath_kernels_inc.h"

#define BP_K_TAG simd128
#define BP_K_TIER BP_TIER_SIMD128
#define BP_K_ATTR
#include "bpath_kernels_inc.h"

#if BPATH_HAVE_X86_TARGET_ATTR
#define BP_K_TAG avx2
#define BP_K_TIER BP_TIER_AVX2
#define BP_K_ATTR BPATH_TARGET_AVX2
#include "bpath_kernels_inc.h"

#define BP_K_TAG avx512
#define BP_K_TIER BP_TIER_AVX512
#define BP_K_ATTR BPATH_TARGET_AVX512
#include "bpath_kernels_inc.h"
#endif

// ---- Adaptive executor selection & validation -----------------------------

static int bp_label_quant_ok(weight_t x, uint64_t scale) {
  double q = (double)x * (double)scale + 0.5;
  return (q >= 0.0) && (q < 0x1p64);
}

static int bp_ring_precision_ok(const BPathGraphCache *gc, const CSRGraph *g,
                                weight_t dmax, weight_t budget, int bounded) {
  weight_t reach = dmax + (weight_t)g->n * gc->max_w;
  if (bounded && budget < reach)
    reach = budget;
#ifdef BPATH_WEIGHT_FLOAT
  return ((double)reach * (double)gc->scale < 0x1p21);
#else
  return ((double)reach * (double)gc->scale < 0x1p50);
#endif
}

typedef struct {
  weight_t min_seed_d;
  weight_t max_seed_d;
  node_t unique_targets;
  int any_neg_seed;
  int all_int_seeds;
  int dial_seeds_ok;
} BPathSeedSummary;

static bpath_status bp_validate_args(BPathWS *ws, const CSRGraph *g,
                                     const node_t *src, const weight_t *seed_d,
                                     node_t len_src, const bpath_opts *opts,
                                     BPathSeedSummary *sum) {
  if (len_src == 0u)
    return BPATH_ERR_NO_SEEDS;
  if (src == NULL)
    return BPATH_ERR_NULL_SEEDS;
  if (isnan(opts->budget))
    return BPATH_ERR_BAD_BUDGET;
  if (opts->len_targets > 0u && opts->targets == NULL)
    return BPATH_ERR_NULL_TARGETS;

  sum->min_seed_d = WEIGHT_MAX;
  sum->max_seed_d = (weight_t)0.0;
  sum->any_neg_seed = 0;
  sum->all_int_seeds = 1;
  sum->dial_seeds_ok = 1;

  // Fast O(1) single-seed path avoids allocating/touching ws->seed.stamp.
  if (len_src == 1u) {
    node_t s = src[0];
    if (s >= g->n)
      return BPATH_ERR_BAD_SOURCE;
    weight_t sd = (seed_d != NULL) ? seed_d[0] : (weight_t)0.0;
    if (!isnan(sd) && sd != WEIGHT_MAX) {
      sd = bpath_canon_zero(sd);
      sum->min_seed_d = sd;
      if (sd > sum->max_seed_d)
        sum->max_seed_d = sd;
      if (sd < (weight_t)0.0) {
        sum->any_neg_seed = 1;
        sum->all_int_seeds = 0;
        sum->dial_seeds_ok = 0;
      } else if (!bpath_is_exact_int_f64((double)sd)) {
        sum->all_int_seeds = 0;
      }
    }
  } else {
    uint32_t sgen = bpath_gen_next(&ws->seed, g->n);
    for (node_t i = 0; i < len_src; i++) {
      node_t s = src[i];
      if (s >= g->n)
        return BPATH_ERR_BAD_SOURCE;
      if (ws->seed.stamp[s] == sgen)
        return BPATH_ERR_DUPLICATE_SEEDS;
      ws->seed.stamp[s] = sgen;
      weight_t sd = (seed_d != NULL) ? seed_d[i] : (weight_t)0.0;
      if (!isnan(sd) && sd != WEIGHT_MAX) {
        sd = bpath_canon_zero(sd);
        if (sd < sum->min_seed_d)
          sum->min_seed_d = sd;
        if (sd > sum->max_seed_d)
          sum->max_seed_d = sd;
        if (sd < (weight_t)0.0) {
          sum->any_neg_seed = 1;
          sum->all_int_seeds = 0;
          sum->dial_seeds_ok = 0;
        } else if (sum->all_int_seeds && !bpath_is_exact_int_f64((double)sd)) {
          sum->all_int_seeds = 0;
        }
      }
    }
  }

  node_t unique_t = 0;
  if (opts->len_targets > 0u) {
    uint32_t tgen = bpath_gen_next(&ws->tgt, g->n);
    for (node_t i = 0; i < opts->len_targets; i++) {
      node_t t = opts->targets[i];
      if (t >= g->n)
        return BPATH_ERR_BAD_TARGET;
      if (ws->tgt.stamp[t] != tgen) {
        ws->tgt.stamp[t] = tgen;
        unique_t++;
      }
    }
  }
  sum->unique_targets = unique_t;
  return BPATH_OK;
}

static uint8_t bp_select_executor(const BPathGraphCache *gc, const CSRGraph *g,
                                  const BPathSeedSummary *sum,
                                  const bpath_opts *opts, int is_sparse,
                                  int has_stop, int *out_dial_exact_order) {
  const uint32_t fl = opts->flags;
  const int bounded = (opts->budget < BPATH_UNBOUNDED);

  int dial_seeds_ok = gc->ring_ok && sum->dial_seeds_ok;
  if (dial_seeds_ok && !bp_label_quant_ok(sum->max_seed_d, gc->scale))
    dial_seeds_ok = 0;
  if (dial_seeds_ok &&
      !bp_ring_precision_ok(gc, g, sum->max_seed_d, opts->budget, bounded))
    dial_seeds_ok = 0;

  int dial_exact_order =
      (dial_seeds_ok && gc->all_int && sum->all_int_seeds && gc->scale == 1u);
  *out_dial_exact_order = dial_exact_order;

  if (fl & BPATH_FORCE_HEAP)
    return BPATH_EXEC_HEAP4;
  if (fl & BPATH_FORCE_RADIX2)
    return BPATH_EXEC_RADIX2;
  if (fl & BPATH_FORCE_RADIX16)
    return BPATH_EXEC_RADIX16;
  if (fl & BPATH_FORCE_DIAL) {
    if (dial_seeds_ok && ((!is_sparse && !has_stop) || dial_exact_order))
      return BPATH_EXEC_DIAL2;
    return BPATH_EXEC_RADIX16;
  }

  if (opts->max_settled > 0u && opts->max_settled <= BP_SMALL_K_CUTOFF)
    return BPATH_EXEC_HEAP4;

  if (is_sparse || has_stop) {
    if (dial_exact_order && g->n > 256u)
      return BPATH_EXEC_DIAL2;
    if (g->n <= BP_SMALL_N_CUTOFF)
      return BPATH_EXEC_HEAP4;
    if (g->n >= BP_RADIX2_N_CUTOFF && gc->min_pos_w > (weight_t)0.0 &&
        (double)gc->max_w / (double)gc->min_pos_w >= 1e6)
      return BPATH_EXEC_RADIX2;
    return BPATH_EXEC_RADIX16;
  }

  if (dial_exact_order)
    return BPATH_EXEC_DIAL2;
  if (g->n <= BP_SMALL_N_CUTOFF)
    return BPATH_EXEC_HEAP4;
  if (g->n >= BP_RADIX2_N_CUTOFF && gc->min_pos_w > (weight_t)0.0 &&
      (double)gc->max_w / (double)gc->min_pos_w >= 1e6)
    return BPATH_EXEC_RADIX2;
  return BPATH_EXEC_RADIX16;
}

static void bp_dispatch_tier(uint8_t tier, BPathWS *ws, const CSRGraph *g,
                             const BPathGraphCache *gc, const node_t *src,
                             node_t len_src, BPathCtx *ctx, uint8_t exec,
                             uint64_t init_last, int is_sparse, int has_root,
                             int has_stop, int is_signed) {
  switch (tier) {
  case BPATH_K_SCALAR:
    dispatch_scalar(ws, g, gc, src, len_src, ctx, exec, init_last, is_sparse,
                    has_root, has_stop, is_signed);
    return;
  case BPATH_K_SWAR:
    dispatch_swar(ws, g, gc, src, len_src, ctx, exec, init_last, is_sparse,
                  has_root, has_stop, is_signed);
    return;
  case BPATH_K_SWAR_PIPE:
    dispatch_swar_pipe(ws, g, gc, src, len_src, ctx, exec, init_last, is_sparse,
                       has_root, has_stop, is_signed);
    return;
#if BPATH_HAVE_X86_TARGET_ATTR
  case BPATH_K_AVX2:
    dispatch_avx2(ws, g, gc, src, len_src, ctx, exec, init_last, is_sparse,
                  has_root, has_stop, is_signed);
    return;
  case BPATH_K_AVX512:
    dispatch_avx512(ws, g, gc, src, len_src, ctx, exec, init_last, is_sparse,
                    has_root, has_stop, is_signed);
    return;
#endif
  default:
    dispatch_simd128(ws, g, gc, src, len_src, ctx, exec, init_last, is_sparse,
                     has_root, has_stop, is_signed);
    return;
  }
}

// ---- Core dense / sparse / P2P drivers ------------------------------------

static bpath_status bpath_solve_run(dmmsy_workspace *owner, const CSRGraph *g,
                                    const node_t *src, const weight_t *seed_d,
                                    node_t len_src, const bpath_opts *opts_in,
                                    weight_t *d_out, node_t *pr_out,
                                    node_t *root_out, bpath_result *res_out) {
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (d_out == NULL)
    return BPATH_ERR_NULL_OUT;
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");

  bpath_opts opts = opts_in ? *opts_in : bpath_opts_default();
  if (g->n == 0u)
    return BPATH_ERR_BAD_SOURCE;

  BPathWS *ws = bpath_ws_acquire(owner, g->n);
  BPathSeedSummary sum;
  bpath_status vst = bp_validate_args(ws, g, src, seed_d, len_src, &opts, &sum);
  if (vst != BPATH_OK)
    return vst;

  const int bounded = (opts.budget < BPATH_UNBOUNDED);
  const int exclusive = ((opts.flags & BPATH_BOUND_EXCLUSIVE) != 0u);
  const int prune = ((opts.flags & BPATH_PRUNE_MINW) != 0u) && bounded;
  const int has_root = (root_out != NULL);
  const int has_stop = (opts.max_settled > 0u || sum.unique_targets > 0u);
  const uint8_t tier = bp_resolve_kernel(opts.flags);

  BPathGraphCache *gc = bpath_prepare_graph(ws, g, prune);
  int dial_exact_order = 0;
  uint8_t exec =
      bp_select_executor(gc, g, &sum, &opts, 0, has_stop, &dial_exact_order);

  // If no finite seed exists, fill outputs and return immediately.
  if (sum.min_seed_d == WEIGHT_MAX) {
    for (node_t i = 0; i < g->n; i++)
      d_out[i] = WEIGHT_MAX;
    if (pr_out != NULL)
      memset(pr_out, 0xFF, sizeof(node_t) * (size_t)g->n);
    if (root_out != NULL)
      memset(root_out, 0xFF, sizeof(node_t) * (size_t)g->n);
    if (res_out != NULL) {
      res_out->settled_count = 0u;
      res_out->boundary = opts.budget;
      res_out->executor_used = exec;
      res_out->early_stopped = 0u;
    }
    return BPATH_OK;
  }

#if !defined(BPATH_NODE_64) && !defined(BPATH_WEIGHT_FLOAT)
  // Pure-u32 integer Dial2 dense fast path (4 B dist_u32 + 8 B nbr_vw + SIMD
  // write-out). Skipped when BPATH_KERNEL_SCALAR is explicitly requested.
  if (exec == BPATH_EXEC_DIAL2 && dial_exact_order && gc->nbr_vw_valid &&
      tier != BPATH_K_SCALAR && !bounded && !has_stop && !prune &&
      g->n <= (node_t)INT32_MAX &&
      ((double)sum.max_seed_d + (double)g->n * (double)gc->max_w) <
          (double)INT32_MAX) {
    node_t settled = 0;
    switch (tier) {
    case BPATH_K_SWAR:
      settled = run_dial_u32_dense_swar(ws, g, gc, src, seed_d, len_src, d_out,
                                        pr_out, root_out);
      break;
    case BPATH_K_SWAR_PIPE:
      settled = run_dial_u32_dense_swar_pipe(ws, g, gc, src, seed_d, len_src,
                                             d_out, pr_out, root_out);
      break;
#if BPATH_HAVE_X86_TARGET_ATTR
    case BPATH_K_AVX2:
      settled = run_dial_u32_dense_avx2(ws, g, gc, src, seed_d, len_src, d_out,
                                        pr_out, root_out);
      break;
    case BPATH_K_AVX512:
      settled = run_dial_u32_dense_avx512(ws, g, gc, src, seed_d, len_src,
                                          d_out, pr_out, root_out);
      break;
#endif
    default:
      settled = run_dial_u32_dense_simd128(ws, g, gc, src, seed_d, len_src,
                                           d_out, pr_out, root_out);
      break;
    }
    if (res_out != NULL) {
      res_out->settled_count = settled;
      res_out->boundary = opts.budget;
      res_out->executor_used = BPATH_EXEC_DIAL2;
      res_out->early_stopped = 0u;
    }
    return BPATH_OK;
  }
#endif

  // Zero-copy initialization directly into caller output buffers.
  for (node_t i = 0; i < g->n; i++)
    d_out[i] = WEIGHT_MAX;
  if (pr_out != NULL)
    memset(pr_out, 0xFF, sizeof(node_t) * (size_t)g->n);
  if (root_out != NULL)
    memset(root_out, 0xFF, sizeof(node_t) * (size_t)g->n);
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    weight_t sd = (seed_d != NULL) ? seed_d[i] : (weight_t)0.0;
    if (isnan(sd))
      sd = WEIGHT_MAX;
    else
      sd = bpath_canon_zero(sd);
    d_out[s] = sd;
    if (sd != WEIGHT_MAX && root_out != NULL)
      root_out[s] = s;
  }

  BPathCtx ctx;
  memset(&ctx, 0, sizeof(ctx));
  ctx.d = d_out;
  ctx.pr = pr_out;
  ctx.root = root_out;
  ctx.last_settled = opts.budget;
  ctx.remaining_targets = sum.unique_targets;
  ctx.stop_any_target = ((opts.flags & BPATH_STOP_ANY_TARGET) != 0u);
  ctx.has_targets = (sum.unique_targets > 0u);
  ctx.max_settled = opts.max_settled;
  ctx.budget = opts.budget;
  ctx.bounded = bounded;
  ctx.exclusive = exclusive;
  ctx.prune = prune;

  uint64_t init_last = sum.any_neg_seed ? bpath_weight_to_ord64(sum.min_seed_d)
                                        : bpath_pos_to_ord64(sum.min_seed_d);

  bp_dispatch_tier(tier, ws, g, gc, src, len_src, &ctx, exec, init_last, 0,
                   has_root, has_stop, sum.any_neg_seed);

  if (res_out != NULL) {
    res_out->settled_count = ctx.settled_cnt;
    res_out->boundary = ctx.early_stopped ? ctx.last_settled : opts.budget;
    res_out->executor_used = exec;
    res_out->early_stopped = (uint8_t)ctx.early_stopped;
  }
  return ctx.window_overflow ? BPATH_ERR_TRUNCATED : BPATH_OK;
}

static bpath_status bpath_sparse_run(dmmsy_workspace *owner, const CSRGraph *g,
                                     const node_t *src, const weight_t *seed_d,
                                     node_t len_src, const bpath_opts *opts_in,
                                     bpath_entry *out_buf, node_t out_cap,
                                     node_t *out_len, bpath_result *res_out) {
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (out_buf == NULL && out_cap > 0u)
    return BPATH_ERR_NULL_OUT;
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");

  bpath_opts opts = opts_in ? *opts_in : bpath_opts_default();
  if (g->n == 0u)
    return BPATH_ERR_BAD_SOURCE;

  BPathWS *ws = bpath_ws_acquire(owner, g->n);
  BPathSeedSummary sum;
  bpath_status vst = bp_validate_args(ws, g, src, seed_d, len_src, &opts, &sum);
  if (vst != BPATH_OK)
    return vst;

  const int bounded = (opts.budget < BPATH_UNBOUNDED);
  const int exclusive = ((opts.flags & BPATH_BOUND_EXCLUSIVE) != 0u);
  const int prune = ((opts.flags & BPATH_PRUNE_MINW) != 0u) && bounded;
  const int has_stop = (opts.max_settled > 0u || sum.unique_targets > 0u);
  const uint8_t tier = bp_resolve_kernel(opts.flags);

  // O(1) generation increment replaces O(n) distance array initialization.
  uint32_t gen = bpath_sparse_next(&ws->sp, g->n);
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    weight_t sd = (seed_d != NULL) ? seed_d[i] : (weight_t)0.0;
    if (isnan(sd) || sd == WEIGHT_MAX)
      continue;
    sd = bpath_canon_zero(sd);
    if (!bp_in_budget(sd, opts.budget, bounded, exclusive))
      continue;
    ws->sp.stamp[s] = gen;
    ws->sp.d[s] = sd;
    ws->sp.pr[s] = NODE_MAX;
    ws->sp.root[s] = s;
  }

  BPathGraphCache *gc = bpath_prepare_graph(ws, g, prune);
  int dial_exact_order = 0;
  uint8_t exec =
      bp_select_executor(gc, g, &sum, &opts, 1, has_stop, &dial_exact_order);

  if (sum.min_seed_d == WEIGHT_MAX) {
    if (out_len != NULL)
      *out_len = 0u;
    if (res_out != NULL) {
      res_out->settled_count = 0u;
      res_out->boundary = opts.budget;
      res_out->executor_used = exec;
      res_out->early_stopped = 0u;
    }
    return BPATH_OK;
  }

  BPathCtx ctx;
  memset(&ctx, 0, sizeof(ctx));
  ctx.d = ws->sp.d;
  ctx.pr = ws->sp.pr;
  ctx.root = ws->sp.root;
  ctx.stamp = ws->sp.stamp;
  ctx.gen = gen;
  ctx.out_buf = out_buf;
  ctx.out_cap = out_cap;
  ctx.last_settled = opts.budget;
  ctx.remaining_targets = sum.unique_targets;
  ctx.stop_any_target = ((opts.flags & BPATH_STOP_ANY_TARGET) != 0u);
  ctx.has_targets = (sum.unique_targets > 0u);
  ctx.max_settled = opts.max_settled;
  ctx.budget = opts.budget;
  ctx.bounded = bounded;
  ctx.exclusive = exclusive;
  ctx.prune = prune;

  uint64_t init_last = sum.any_neg_seed ? bpath_weight_to_ord64(sum.min_seed_d)
                                        : bpath_pos_to_ord64(sum.min_seed_d);

  bp_dispatch_tier(tier, ws, g, gc, src, len_src, &ctx, exec, init_last, 1, 1,
                   has_stop, sum.any_neg_seed);

  if (out_len != NULL)
    *out_len = (out_buf != NULL) ? ctx.out_cnt : ctx.settled_cnt;
  if (res_out != NULL) {
    res_out->settled_count = ctx.settled_cnt;
    res_out->boundary = ctx.early_stopped ? ctx.last_settled : opts.budget;
    res_out->executor_used = exec;
    res_out->early_stopped = (uint8_t)ctx.early_stopped;
  }
  if (ctx.window_overflow || ctx.out_overflow)
    return BPATH_ERR_TRUNCATED;
  return BPATH_OK;
}

static bpath_status bpath_shortest_path_run(dmmsy_workspace *owner,
                                            const CSRGraph *g, node_t start,
                                            node_t goal, node_t *path_buf,
                                            node_t path_cap,
                                            bpath_path_result *out) {
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (out == NULL)
    return BPATH_ERR_NULL_OUT;
  if (path_buf == NULL && path_cap > 0u)
    return BPATH_ERR_NULL_OUT;
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");
  if (start >= g->n)
    return BPATH_ERR_BAD_SOURCE;
  if (goal >= g->n)
    return BPATH_ERR_BAD_TARGET;

  if (start == goal) {
    out->found = 1;
    out->dist = (weight_t)0.0;
    out->path_len = 1u;
    if (path_buf != NULL) {
      if (path_cap < 1u)
        return BPATH_ERR_TRUNCATED;
      path_buf[0] = start;
    }
    return BPATH_OK;
  }

  BPathWS *ws = bpath_ws_acquire(owner, g->n);
  BPathGraphCache *gc = bpath_prepare_graph(ws, g, 0);

#if !defined(BPATH_NODE_64) && !defined(BPATH_WEIGHT_FLOAT)
  if (gc->nbr_vw_valid && gc->all_int && gc->ring_ok && gc->scale == 1u &&
      g->n <= (node_t)INT32_MAX &&
      (double)g->n * (double)gc->max_w < (double)INT32_MAX) {
    uint8_t tier = bpath_max_supported_tier();
#if BPATH_HAVE_X86_TARGET_ATTR
    if (tier == BPATH_K_AVX512)
      return run_p2p_dial_u32_avx512(ws, g, gc, start, goal, path_buf, path_cap,
                                     out);
    if (tier == BPATH_K_AVX2)
      return run_p2p_dial_u32_avx2(ws, g, gc, start, goal, path_buf, path_cap,
                                   out);
#endif
    (void)tier;
    return run_p2p_dial_u32_simd128(ws, g, gc, start, goal, path_buf, path_cap,
                                    out);
  }
#else
  (void)gc;
#endif

  bpath_opts opts = bpath_opts_default();
  opts.targets = &goal;
  opts.len_targets = 1u;
  opts.flags = BPATH_STOP_ANY_TARGET;
  bpath_status st =
      bpath_sparse_run(owner, g, &start, NULL, 1u, &opts, NULL, 0u, NULL, NULL);
  if (st != BPATH_OK)
    return st;

  if (ws->sp.gen == 0u || ws->sp.stamp[goal] != ws->sp.gen) {
    out->found = 0;
    out->dist = WEIGHT_MAX;
    out->path_len = 0u;
    return BPATH_OK;
  }
  out->found = 1;
  out->dist = ws->sp.d[goal];
  return bpath_reconstruct_forward(ws->sp.pr, start, goal, path_buf, path_cap,
                                   &out->path_len);
}

// ---- Public entry points --------------------------------------------------

bpath_status bpath_solve_ws(bpath_workspace *ws, const bpath_graph *g,
                            const node_t *src, const weight_t *seed_d,
                            node_t len_src, const bpath_opts *opts,
                            weight_t *d_out, node_t *pr_out, node_t *root_out,
                            bpath_result *res_out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return bpath_solve_run(ws, g, src, seed_d, len_src, opts, d_out, pr_out,
                         root_out, res_out);
}

bpath_status bpath_solve(const bpath_graph *g, const node_t *src,
                         const weight_t *seed_d, node_t len_src,
                         const bpath_opts *opts, weight_t *d_out,
                         node_t *pr_out, node_t *root_out,
                         bpath_result *res_out) {
  return bpath_solve_run(dmmsy_ws_thread_or(NULL), g, src, seed_d, len_src,
                         opts, d_out, pr_out, root_out, res_out);
}

bpath_status bpath_query_sparse_ws(bpath_workspace *ws, const bpath_graph *g,
                                   const node_t *src, const weight_t *seed_d,
                                   node_t len_src, const bpath_opts *opts,
                                   bpath_entry *out_buf, node_t out_cap,
                                   node_t *out_len, bpath_result *res_out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return bpath_sparse_run(ws, g, src, seed_d, len_src, opts, out_buf, out_cap,
                          out_len, res_out);
}

bpath_status bpath_query_sparse(const bpath_graph *g, const node_t *src,
                                const weight_t *seed_d, node_t len_src,
                                const bpath_opts *opts, bpath_entry *out_buf,
                                node_t out_cap, node_t *out_len,
                                bpath_result *res_out) {
  return bpath_sparse_run(dmmsy_ws_thread_or(NULL), g, src, seed_d, len_src,
                          opts, out_buf, out_cap, out_len, res_out);
}

int bpath_sparse_node_ws(const bpath_workspace *ws, node_t v, weight_t *d_out,
                         node_t *pr_out, node_t *root_out) {
  if (ws == NULL)
    return 0;
  const BPathWS *b = (const BPathWS *)dmmsy_ws_get_const(ws, DMMSY_SLOT_BPATH);
  if (b == NULL || b->sp.gen == 0u || v >= b->sp.cap)
    return 0;
  if (b->sp.stamp[v] != b->sp.gen)
    return 0;
  if (d_out != NULL)
    *d_out = b->sp.d[v];
  if (pr_out != NULL)
    *pr_out = b->sp.pr[v];
  if (root_out != NULL)
    *root_out = b->sp.root[v];
  return 1;
}

bpath_status bpath_sssp_ws(bpath_workspace *ws, const bpath_graph *g,
                           node_t src, weight_t *d_out, node_t *pr_out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return bpath_solve_run(ws, g, &src, NULL, 1u, NULL, d_out, pr_out, NULL,
                         NULL);
}

bpath_status bpath_sssp(const bpath_graph *g, node_t src, weight_t *d_out,
                        node_t *pr_out) {
  return bpath_solve_run(dmmsy_ws_thread_or(NULL), g, &src, NULL, 1u, NULL,
                         d_out, pr_out, NULL, NULL);
}

bpath_status bpath_shortest_path_ws(bpath_workspace *ws, const bpath_graph *g,
                                    node_t start, node_t goal, node_t *path_buf,
                                    node_t path_cap, bpath_path_result *out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return bpath_shortest_path_run(ws, g, start, goal, path_buf, path_cap, out);
}

bpath_status bpath_shortest_path(const bpath_graph *g, node_t start,
                                 node_t goal, node_t *path_buf, node_t path_cap,
                                 bpath_path_result *out) {
  return bpath_shortest_path_run(dmmsy_ws_thread_or(NULL), g, start, goal,
                                 path_buf, path_cap, out);
}
