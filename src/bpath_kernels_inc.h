// bpath_kernels_inc.h -- Multi-tier monomorphized solver kernels.
//
// Included once per execution tier in src/bpath.c with:
//   BP_K_TAG  : identifier suffix (scalar, swar, swar_pipe, simd128, avx2,
//               avx512)
//   BP_K_TIER : integer constant (BPATH_K_SCALAR .. BPATH_K_AVX512)
//   BP_K_ATTR : compiler target attribute (empty, BPATH_TARGET_AVX2, or
//               BPATH_TARGET_AVX512)
//
// Every hot helper inside this file carries BP_K_ATTR so GCC and Clang inline
// 100% of queue, bitmap, and relaxation operations into the tier entry point
// with full ISA codegen (BMI1/BMI2, SSE2/NEON, AVX2, 256-bit EVEX AVX-512VL)
// and zero target-attribute mismatch errors.

#include "bpath_internal.h"

#ifdef BP_K_TAG

#define BP_CAT2(a, b) a##_##b
#define BP_CAT(a, b) BP_CAT2(a, b)
#define BP_FN(name) BP_CAT(name, BP_K_TAG)

// ---- Tier-local bit operations --------------------------------------------

static BP_K_ATTR DMMSY_ALWAYS_INLINE uint32_t BP_FN(ctz64)(uint64_t x) {
  assert(x != 0);
#if defined(_MSC_VER)
  unsigned long idx = 0;
  _BitScanForward64(&idx, x);
  return (uint32_t)idx;
#else
  return (uint32_t)__builtin_ctzll(x);
#endif
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE uint32_t BP_FN(bsr64)(uint64_t x) {
  assert(x != 0);
#if defined(_MSC_VER)
  unsigned long idx = 0;
  _BitScanReverse64(&idx, x);
  return (uint32_t)idx;
#else
  return 63u - (uint32_t)__builtin_clzll(x);
#endif
}

// ---- Tier-local Heap4 -----------------------------------------------------

static BP_K_ATTR DMMSY_ALWAYS_INLINE void
BP_FN(heap_push)(BPathHeap4 *h, node_t *hlen, weight_t dist, node_t v) {
  node_t sz = *hlen;
  if (sz == h->cap) {
    node_t ncap = h->cap ? h->cap * 2u : 64u;
    h->d = (weight_t *)xrealloc(h->d, sizeof(weight_t) * (size_t)ncap);
    h->v = (node_t *)xrealloc(h->v, sizeof(node_t) * (size_t)ncap);
    h->cap = ncap;
  }
  weight_t *hd = h->d;
  node_t *hv = h->v;
  node_t i = sz++;
  while (i > 0) {
    node_t p = (i - 1u) >> 2;
    if (hd[p] <= dist)
      break;
    hd[i] = hd[p];
    hv[i] = hv[p];
    i = p;
  }
  hd[i] = dist;
  hv[i] = v;
  *hlen = sz;
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE void BP_FN(heap_min4)(const weight_t *ptr,
                                                           node_t c1,
                                                           node_t *out_best,
                                                           weight_t *out_bd) {
#if !defined(BPATH_WEIGHT_FLOAT) && BPATH_HAVE_X86_SIMD &&                     \
    (BP_K_TIER == BP_TIER_AVX512)
  __m256d v = _mm256_loadu_pd(ptr);
  __m256d m1 = _mm256_min_pd(v, _mm256_permute_pd(v, 0x5));
  __m256d m2 = _mm256_min_pd(m1, _mm256_permute2f128_pd(m1, m1, 0x01));
  double min_val = _mm256_cvtsd_f64(m2);
  uint32_t mask = (uint32_t)_mm256_cmp_pd_mask(v, m2, _CMP_EQ_OQ);
  node_t off = (node_t)(BP_FN(ctz64)((uint64_t)(mask | 16u)) & 3u);
  *out_best = c1 + off;
  *out_bd = min_val;
#elif !defined(BPATH_WEIGHT_FLOAT) && BPATH_HAVE_X86_SIMD &&                   \
    (BP_K_TIER == BP_TIER_AVX2)
  __m256d v = _mm256_loadu_pd(ptr);
  __m256d m1 = _mm256_min_pd(v, _mm256_permute_pd(v, 0x5));
  __m256d m2 = _mm256_min_pd(m1, _mm256_permute2f128_pd(m1, m1, 0x01));
  double min_val = _mm256_cvtsd_f64(m2);
  uint32_t mask =
      (uint32_t)_mm256_movemask_pd(_mm256_cmp_pd(v, m2, _CMP_EQ_OQ));
  node_t off = (node_t)(BP_FN(ctz64)((uint64_t)(mask | 16u)) & 3u);
  *out_best = c1 + off;
  *out_bd = min_val;
#elif !defined(BPATH_WEIGHT_FLOAT) && BPATH_HAVE_X86_SIMD &&                   \
    (BP_K_TIER == BP_TIER_SIMD128)
  __m128d v01 = _mm_loadu_pd(ptr);
  __m128d v23 = _mm_loadu_pd(ptr + 2);
  __m128d m02 = _mm_min_pd(v01, v23);
  __m128d m = _mm_min_sd(m02, _mm_unpackhi_pd(m02, m02));
  double min_val = _mm_cvtsd_f64(m);
  __m128d bcast = _mm_unpacklo_pd(m, m);
  uint32_t mask = (uint32_t)_mm_movemask_pd(_mm_cmpeq_pd(v01, bcast)) |
                  ((uint32_t)_mm_movemask_pd(_mm_cmpeq_pd(v23, bcast)) << 2);
  node_t off = (node_t)(BP_FN(ctz64)((uint64_t)(mask | 16u)) & 3u);
  *out_best = c1 + off;
  *out_bd = min_val;
#elif !defined(BPATH_WEIGHT_FLOAT) && BPATH_HAVE_NEON &&                       \
    (BP_K_TIER == BP_TIER_SIMD128)
  float64x2_t v01 = vld1q_f64(ptr);
  float64x2_t v23 = vld1q_f64(ptr + 2);
  float64x2_t m02 = vminq_f64(v01, v23);
  double min_val = vminvq_f64(m02);
  float64x2_t bcast = vdupq_n_f64(min_val);
  uint64x2_t c01 = vceqq_f64(v01, bcast);
  uint64x2_t c23 = vceqq_f64(v23, bcast);
  uint32_t mask = (uint32_t)(vgetq_lane_u64(c01, 0) & 1u) |
                  ((uint32_t)(vgetq_lane_u64(c01, 1) & 1u) << 1) |
                  ((uint32_t)(vgetq_lane_u64(c23, 0) & 1u) << 2) |
                  ((uint32_t)(vgetq_lane_u64(c23, 1) & 1u) << 3);
  node_t off = (node_t)(BP_FN(ctz64)((uint64_t)(mask | 16u)) & 3u);
  *out_best = c1 + off;
  *out_bd = min_val;
#elif BP_K_TIER == BP_TIER_SCALAR
  node_t b = c1;
  weight_t bd = ptr[0];
  if (ptr[1] < bd) {
    bd = ptr[1];
    b = c1 + 1u;
  }
  if (ptr[2] < bd) {
    bd = ptr[2];
    b = c1 + 2u;
  }
  if (ptr[3] < bd) {
    bd = ptr[3];
    b = c1 + 3u;
  }
  *out_best = b;
  *out_bd = bd;
#else
  weight_t d0 = ptr[0];
  weight_t d1 = ptr[1];
  weight_t d2 = ptr[2];
  weight_t d3 = ptr[3];
  node_t b01 = (d1 < d0) ? (c1 + 1u) : c1;
  weight_t m01 = (d1 < d0) ? d1 : d0;
  node_t b23 = (d3 < d2) ? (c1 + 3u) : (c1 + 2u);
  weight_t m23 = (d3 < d2) ? d3 : d2;
  *out_best = (m23 < m01) ? b23 : b01;
  *out_bd = (m23 < m01) ? m23 : m01;
#endif
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE void
BP_FN(heap_pop)(BPathHeap4 *h, node_t *hlen, weight_t *out_d, node_t *out_v) {
  weight_t *hd = h->d;
  node_t *hv = h->v;
  *out_d = hd[0];
  *out_v = hv[0];
  node_t sz = --(*hlen);
  if (sz == 0)
    return;
  weight_t ld = hd[sz];
  node_t lv = hv[sz];
  node_t i = 0;
  for (;;) {
    node_t c = (i << 2) + 1u;
    if (c >= sz)
      break;
    node_t best;
    weight_t bd;
    if (c + 3u < sz) {
      BP_FN(heap_min4)(hd + c, c, &best, &bd);
    } else {
      best = c;
      bd = hd[c];
      for (node_t j = c + 1u; j < sz; j++) {
        if (hd[j] < bd) {
          bd = hd[j];
          best = j;
        }
      }
    }
    if (ld <= bd)
      break;
    hd[i] = bd;
    hv[i] = hv[best];
    i = best;
  }
  hd[i] = ld;
  hv[i] = lv;
}

// ---- Tier-local Dial2 (zero bucket_q, 64-bit SWAR pushes, 3-level occ) ----

static BP_K_ATTR DMMSY_ALWAYS_INLINE void
BP_FN(dial_push_unchecked)(BPathDial2 *d, node_t v, uint64_t q) {
  node_t b = (node_t)(q & (uint64_t)d->ring_mask);
  node_t prev = d->bucket_head[b];
  node_t idx;
#ifndef BPATH_NODE_64
  uint64_t packed = ((uint64_t)prev << 32) | (uint64_t)v;
  if (d->free_head != 0) {
    idx = d->free_head;
    d->free_head = (node_t)(d->pushes[idx] >> 32);
    d->pushes[idx] = packed;
  } else {
    if (d->push_cnt >= d->push_cap)
      bpath_dial_grow_pushes(d);
    idx = d->push_cnt++;
    d->pushes[idx] = packed;
  }
#else
  if (d->free_head != 0) {
    idx = d->free_head;
    d->free_head = d->pushes[idx].next;
  } else {
    if (d->push_cnt >= d->push_cap)
      bpath_dial_grow_pushes(d);
    idx = d->push_cnt++;
  }
  d->pushes[idx].node = v;
  d->pushes[idx].next = prev;
#endif
  if (prev == 0) {
    node_t w0 = b >> 6;
    d->occ0[w0] |= (UINT64_C(1) << (b & 63u));
    node_t w1 = w0 >> 6;
    d->occ1[w1] |= (UINT64_C(1) << (w0 & 63u));
    d->occ2[w1 >> 6] |= (UINT64_C(1) << (w1 & 63u));
  }
  d->bucket_head[b] = idx;
  d->live++;
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE int
BP_FN(dial_try_push)(BPathDial2 *d, node_t v, uint64_t q) {
  if (q < d->cur_q || q - d->cur_q > (uint64_t)d->ring_mask)
    return 0;
  BP_FN(dial_push_unchecked)(d, v, q);
  return 1;
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE node_t BP_FN(dial_pop_slot)(BPathDial2 *d,
                                                                 node_t b) {
  node_t p = d->bucket_head[b];
  if (p == 0)
    return NODE_MAX;
#ifndef BPATH_NODE_64
  uint64_t entry = d->pushes[p];
  d->bucket_head[b] = (node_t)(entry >> 32);
  d->pushes[p] = ((uint64_t)d->free_head << 32);
  d->free_head = p;
  d->live--;
  return (node_t)(uint32_t)entry;
#else
  node_t u = d->pushes[p].node;
  d->bucket_head[b] = d->pushes[p].next;
  d->pushes[p].next = d->free_head;
  d->free_head = p;
  d->live--;
  return u;
#endif
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE void BP_FN(dial_clear_slot)(BPathDial2 *d,
                                                                 node_t b) {
  node_t w0 = b >> 6;
  uint64_t m0 = d->occ0[w0] & ~(UINT64_C(1) << (b & 63u));
  d->occ0[w0] = m0;
  if (m0 == 0) {
    node_t w1 = w0 >> 6;
    uint64_t m1 = d->occ1[w1] & ~(UINT64_C(1) << (w0 & 63u));
    d->occ1[w1] = m1;
    if (m1 == 0)
      d->occ2[w1 >> 6] &= ~(UINT64_C(1) << (w1 & 63u));
  }
}

// Find next occupied ring slot strictly after `b` within `max_delta` slots and
// return `cur + delta` without any `bucket_q[]` table (1 <= delta <= mask).
static BP_K_ATTR DMMSY_ALWAYS_INLINE uint64_t BP_FN(dial_next_q)(
    const BPathDial2 *d, node_t b, uint64_t cur, node_t max_delta) {
  if (d->live == 0 || max_delta == 0)
    return UINT64_MAX;
  const uint32_t bit = (uint32_t)(b & 63u);
  const node_t w0_idx = b >> 6;
  const uint64_t rem0 =
      (bit < 63u) ? (d->occ0[w0_idx] & (~UINT64_C(0) << (bit + 1u))) : 0ull;
  if (rem0 != 0) {
    node_t nb = (w0_idx << 6) | (node_t)BP_FN(ctz64)(rem0);
    node_t delta = (nb - b) & d->ring_mask;
    return (delta <= max_delta) ? (cur + (uint64_t)delta) : UINT64_MAX;
  }

#if BP_K_TIER != BP_TIER_SCALAR
  if (d->occ1_words == 1u) {
    uint64_t o1 = d->occ1[0];
    if (o1 == 0)
      return UINT64_MAX;
    uint64_t hi = (w0_idx < 63u)
                      ? (o1 & (~UINT64_C(0) << ((uint32_t)w0_idx + 1u)))
                      : 0ull;
    node_t nw0 = (node_t)BP_FN(ctz64)(hi ? hi : o1);
    uint64_t ww = d->occ0[nw0];
    node_t nb = (nw0 << 6) | (node_t)BP_FN(ctz64)(ww);
    node_t delta = (nb - b) & d->ring_mask;
    return (delta <= max_delta) ? (cur + (uint64_t)delta) : UINT64_MAX;
  }
#endif

#if BP_K_TIER == BP_TIER_SCALAR
  {
    node_t w1 = w0_idx >> 6;
    uint32_t b1 = (uint32_t)(w0_idx & 63u);
    node_t nw1 = d->occ1_words;
    node_t max_turns = (nw1 <= 1u) ? nw1 : (((b & 4095u) + max_delta) >> 12);
    if (max_turns > nw1)
      max_turns = nw1;
    for (node_t turn = 0; turn <= max_turns; turn++) {
      node_t j = w1 + turn;
      if (j >= nw1)
        j -= nw1;
      uint64_t s = d->occ1[j];
      if (turn == 0)
        s = (b1 < 63u) ? (s & (~UINT64_C(0) << (b1 + 1u))) : 0ull;
      if (s != 0) {
        node_t wi = (j << 6) | (node_t)BP_FN(ctz64)(s);
        uint64_t ww = d->occ0[wi];
        node_t nb = (wi << 6) | (node_t)BP_FN(ctz64)(ww);
        node_t delta = (nb - b) & d->ring_mask;
        return (delta <= max_delta) ? (cur + (uint64_t)delta) : UINT64_MAX;
      }
    }
    return UINT64_MAX;
  }
#else
  {
    node_t w1 = w0_idx >> 6;
    uint32_t b1 = (uint32_t)(w0_idx & 63u);
    uint64_t rem1 =
        (b1 < 63u) ? (d->occ1[w1] & (~UINT64_C(0) << (b1 + 1u))) : 0ull;
    if (rem1 != 0) {
      node_t wi = (w1 << 6) | (node_t)BP_FN(ctz64)(rem1);
      uint64_t ww = d->occ0[wi];
      node_t nb = (wi << 6) | (node_t)BP_FN(ctz64)(ww);
      node_t delta = (nb - b) & d->ring_mask;
      return (delta <= max_delta) ? (cur + (uint64_t)delta) : UINT64_MAX;
    }
    uint32_t g2 = (uint32_t)(w1 >> 6);
    uint32_t b2 = (uint32_t)(w1 & 63u);
    uint64_t rem2 =
        (b2 < 63u) ? (d->occ2[g2] & (~UINT64_C(0) << (b2 + 1u))) : 0ull;
    node_t tw1 = 0;
    if (rem2 != 0) {
      tw1 = ((node_t)g2 << 6) | (node_t)BP_FN(ctz64)(rem2);
    } else {
#if BPATH_HAVE_X86_SIMD &&                                                     \
    (BP_K_TIER == BP_TIER_AVX2 || BP_K_TIER == BP_TIER_AVX512)
      __m256i v = _mm256_loadu_si256((const __m256i *)(const void *)d->occ2);
#if BP_K_TIER == BP_TIER_AVX512
      uint32_t m4 =
          (uint32_t)_mm256_cmpneq_epi64_mask(v, _mm256_setzero_si256());
#else
      __m256i eq0 = _mm256_cmpeq_epi64(v, _mm256_setzero_si256());
      uint32_t m4 =
          ((uint32_t)_mm256_movemask_pd(_mm256_castsi256_pd(eq0))) ^ 0xFu;
#endif
      if (m4 == 0)
        return UINT64_MAX;
      uint32_t rot = ((m4 >> (g2 + 1u)) | (m4 << (3u - g2))) & 0xFu;
      uint32_t step = BP_FN(ctz64)((uint64_t)rot) + 1u;
      uint32_t ng = (g2 + step) & 3u;
      tw1 = ((node_t)ng << 6) | (node_t)BP_FN(ctz64)(d->occ2[ng]);
#else
      int found = 0;
      for (uint32_t step = 1u; step <= 4u; step++) {
        uint32_t ng = (g2 + step) & 3u;
        if (d->occ2[ng] != 0) {
          tw1 = ((node_t)ng << 6) | (node_t)BP_FN(ctz64)(d->occ2[ng]);
          found = 1;
          break;
        }
      }
      if (!found)
        return UINT64_MAX;
#endif
    }
    uint64_t s1 = d->occ1[tw1];
    if (s1 == 0)
      return UINT64_MAX;
    node_t wi = (tw1 << 6) | (node_t)BP_FN(ctz64)(s1);
    uint64_t ww = d->occ0[wi];
    node_t nb = (wi << 6) | (node_t)BP_FN(ctz64)(ww);
    node_t delta = (nb - b) & d->ring_mask;
    return (delta <= max_delta) ? (cur + (uint64_t)delta) : UINT64_MAX;
  }
#endif
}

// ---- Tier-local Radix16 (flat 4-word occ[4] SWAR bitmap) ------------------

static BP_K_ATTR DMMSY_ALWAYS_INLINE void
BP_FN(rbkt_push)(BPathRadixBkt *bk, uint64_t key, node_t v) {
  if (bk->len == bk->cap)
    bpath_rbkt_grow(bk, bk->len + 1u);
  bk->e[bk->len].key = key;
  bk->e[bk->len].v = v;
  bk->len++;
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE void
BP_FN(r16_push)(BPathRadix16 *r, uint64_t key, node_t v) {
  assert(key >= r->last && "radix16 monotonicity violated");
  if (key == r->last) {
    BP_FN(rbkt_push)(&r->b0, key, v);
    return;
  }
  uint32_t lvl = (BP_FN(bsr64)(key ^ r->last) >> 2) & 15u;
  uint32_t dig = (uint32_t)((key >> (lvl << 2)) & 15u);
  uint32_t bidx = (lvl << 4) | dig;
  r->occ[bidx >> 6] |= (UINT64_C(1) << (bidx & 63u));
  BP_FN(rbkt_push)(&r->bkt[bidx], key, v);
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE int BP_FN(r16_pop_bkt)(BPathRadix16 *r) {
  if (r->occ[0] != 0) {
    uint32_t b = BP_FN(ctz64)(r->occ[0]);
    r->occ[0] &= r->occ[0] - 1u;
    return (int)b;
  }
  if (r->occ[1] != 0) {
    uint32_t b = BP_FN(ctz64)(r->occ[1]);
    r->occ[1] &= r->occ[1] - 1u;
    return (int)(64u | b);
  }
  if (r->occ[2] != 0) {
    uint32_t b = BP_FN(ctz64)(r->occ[2]);
    r->occ[2] &= r->occ[2] - 1u;
    return (int)(128u | b);
  }
  if (r->occ[3] != 0) {
    uint32_t b = BP_FN(ctz64)(r->occ[3]);
    r->occ[3] &= r->occ[3] - 1u;
    return (int)(192u | b);
  }
  return -1;
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE void
BP_FN(r16_rebucket)(BPathRadix16 *r, const BPathRadixEnt *src, node_t rem,
                    uint64_t min_k, uint64_t max_k) {
  if (min_k == max_k) {
    if (r->b0.len + rem > r->b0.cap)
      bpath_rbkt_grow(&r->b0, r->b0.len + rem);
    memcpy(r->b0.e + r->b0.len, src, sizeof(BPathRadixEnt) * (size_t)rem);
    r->b0.len += rem;
    return;
  }
  node_t j = 0;
#if !defined(BPATH_NODE_64) && BPATH_HAVE_X86_SIMD &&                          \
    (BP_K_TIER == BP_TIER_AVX512)
  if (rem >= 8u && sizeof(BPathRadixEnt) == 16u) {
    __m256i min_v = _mm256_set1_epi64x((long long)min_k);
    __m256i c63 = _mm256_set1_epi64x(63);
    __m256i c15 = _mm256_set1_epi64x(15);
    while (j + 4u <= rem) {
      __m256d e01 = _mm256_loadu_pd((const double *)(const void *)(src + j));
      __m256d e23 =
          _mm256_loadu_pd((const double *)(const void *)(src + j + 2u));
      __m256i k0213 = _mm256_castpd_si256(_mm256_shuffle_pd(e01, e23, 0x0));
      __m256i keys = _mm256_permute4x64_epi64(k0213, 0xD8);
      uint32_t neq = (uint32_t)_mm256_cmpneq_epi64_mask(keys, min_v);
      if (neq == 0u) {
        if (r->b0.len + 4u > r->b0.cap)
          bpath_rbkt_grow(&r->b0, r->b0.len + 4u);
        memcpy(r->b0.e + r->b0.len, src + j, sizeof(BPathRadixEnt) * 4u);
        r->b0.len += 4u;
      } else {
        __m256i lz = _mm256_lzcnt_epi64(_mm256_xor_si256(keys, min_v));
        __m256i bsr = _mm256_sub_epi64(c63, lz);
        __m256i lvl = _mm256_and_si256(_mm256_srli_epi64(bsr, 2), c15);
        __m256i dig = _mm256_and_si256(
            _mm256_srlv_epi64(keys, _mm256_slli_epi64(lvl, 2)), c15);
        __m128i nbs = _mm256_cvtepi64_epi32(
            _mm256_or_si256(_mm256_slli_epi64(lvl, 4), dig));
        uint64_t nb01 = (uint64_t)_mm_cvtsi128_si64(nbs);
        uint64_t nb23 = (uint64_t)_mm_cvtsi128_si64(_mm_srli_si128(nbs, 8));
        uint32_t b_arr[4];
        b_arr[0] = (uint32_t)nb01;
        b_arr[1] = (uint32_t)(nb01 >> 32);
        b_arr[2] = (uint32_t)nb23;
        b_arr[3] = (uint32_t)(nb23 >> 32);
        for (uint32_t lane = 0; lane < 4u; lane++) {
          BPathRadixEnt ent = src[j + lane];
          if ((neq & (1u << lane)) == 0u) {
            BP_FN(rbkt_push)(&r->b0, ent.key, ent.v);
          } else {
            uint32_t nb = b_arr[lane];
            r->occ[nb >> 6] |= (UINT64_C(1) << (nb & 63u));
            BP_FN(rbkt_push)(&r->bkt[nb], ent.key, ent.v);
          }
        }
      }
      j += 4u;
    }
  }
#endif
  while (j < rem) {
    BPathRadixEnt ent = src[j];
    if (ent.key == min_k) {
      BP_FN(rbkt_push)(&r->b0, ent.key, ent.v);
    } else {
      uint32_t lvl = (BP_FN(bsr64)(ent.key ^ min_k) >> 2) & 15u;
      uint32_t dig = (uint32_t)((ent.key >> (lvl << 2)) & 15u);
      uint32_t nb = (lvl << 4) | dig;
      r->occ[nb >> 6] |= (UINT64_C(1) << (nb & 63u));
      BP_FN(rbkt_push)(&r->bkt[nb], ent.key, ent.v);
    }
    j++;
  }
}

// ---- Tier-local Radix2 ----------------------------------------------------

static BP_K_ATTR DMMSY_ALWAYS_INLINE void
BP_FN(r2_push)(BPathRadix2 *r, uint64_t key, node_t v) {
  assert(key >= r->last && "radix2 monotonicity violated");
  if (key == r->last) {
    BP_FN(rbkt_push)(&r->b0, key, v);
    return;
  }
  uint32_t bit = BP_FN(bsr64)(key ^ r->last) & 63u;
  r->nonempty |= (UINT64_C(1) << bit);
  BP_FN(rbkt_push)(&r->bkt[bit], key, v);
}

// ---- Vectorized u32 -> double write-out (default double/u32 build) --------

#if !defined(BPATH_NODE_64) && !defined(BPATH_WEIGHT_FLOAT)

static BP_K_ATTR DMMSY_ALWAYS_INLINE void
BP_FN(convert_u32_to_f64)(const uint32_t *src, double *dst, node_t n) {
  node_t i = 0;
#if BPATH_HAVE_X86_SIMD && (BP_K_TIER == BP_TIER_AVX512)
  __m256i neg1 = _mm256_set1_epi32(-1);
  __m256d inf = _mm256_set1_pd((double)INFINITY);
  while (i + 8u <= n) {
    __m256i raw = _mm256_loadu_si256((const __m256i *)(const void *)(src + i));
    __mmask8 valid = _mm256_cmpneq_epi32_mask(raw, neg1);
    __m128i lo4 = _mm256_castsi256_si128(raw);
    __m128i hi4 = _mm256_extracti128_si256(raw, 1);
    __m256d out_lo =
        _mm256_mask_cvtepu32_pd(inf, (__mmask8)(valid & 0xFu), lo4);
    __m256d out_hi = _mm256_mask_cvtepu32_pd(inf, (__mmask8)(valid >> 4), hi4);
    _mm256_storeu_pd(dst + i, out_lo);
    _mm256_storeu_pd(dst + i + 4u, out_hi);
    i += 8u;
  }
#elif BPATH_HAVE_X86_SIMD && (BP_K_TIER == BP_TIER_AVX2)
  // Caller guarantees every reachable distance < INT32_MAX so direct signed
  // cvtepi32_pd is bit-exact for every reachable lane.
  __m256i neg1 = _mm256_set1_epi32(-1);
  __m256d inf = _mm256_set1_pd((double)INFINITY);
  while (i + 8u <= n) {
    __m256i raw = _mm256_loadu_si256((const __m256i *)(const void *)(src + i));
    __m256i is_inf = _mm256_cmpeq_epi32(raw, neg1);
    __m128i lo4 = _mm256_castsi256_si128(raw);
    __m128i hi4 = _mm256_extracti128_si256(raw, 1);
    __m256d f_lo = _mm256_cvtepi32_pd(lo4);
    __m256d f_hi = _mm256_cvtepi32_pd(hi4);
    __m256d m_lo = _mm256_castsi256_pd(
        _mm256_cvtepi32_epi64(_mm256_castsi256_si128(is_inf)));
    __m256d m_hi = _mm256_castsi256_pd(
        _mm256_cvtepi32_epi64(_mm256_extracti128_si256(is_inf, 1)));
    _mm256_storeu_pd(dst + i, _mm256_blendv_pd(f_lo, inf, m_lo));
    _mm256_storeu_pd(dst + i + 4u, _mm256_blendv_pd(f_hi, inf, m_hi));
    i += 8u;
  }
#elif BPATH_HAVE_X86_SIMD && (BP_K_TIER == BP_TIER_SIMD128)
  __m128i neg1 = _mm_set1_epi32(-1);
  __m128d inf = _mm_set1_pd((double)INFINITY);
  while (i + 4u <= n) {
    __m128i raw = _mm_loadu_si128((const __m128i *)(const void *)(src + i));
    __m128i is_inf = _mm_cmpeq_epi32(raw, neg1);
    __m128d f_lo = _mm_cvtepi32_pd(raw);
    __m128d f_hi = _mm_cvtepi32_pd(_mm_srli_si128(raw, 8));
    __m128d m_lo = _mm_castsi128_pd(_mm_unpacklo_epi32(is_inf, is_inf));
    __m128d m_hi = _mm_castsi128_pd(_mm_unpackhi_epi32(is_inf, is_inf));
    _mm_storeu_pd(dst + i,
                  _mm_or_pd(_mm_andnot_pd(m_lo, f_lo), _mm_and_pd(m_lo, inf)));
    _mm_storeu_pd(dst + i + 2u,
                  _mm_or_pd(_mm_andnot_pd(m_hi, f_hi), _mm_and_pd(m_hi, inf)));
    i += 4u;
  }
#elif BPATH_HAVE_NEON && (BP_K_TIER == BP_TIER_SIMD128)
  uint64x2_t max_u64 = vdupq_n_u64((uint64_t)UINT32_MAX);
  float64x2_t inf = vdupq_n_f64((double)INFINITY);
  while (i + 4u <= n) {
    uint32x4_t raw = vld1q_u32(src + i);
    uint64x2_t lo64 = vmovl_u32(vget_low_u32(raw));
    uint64x2_t hi64 = vmovl_u32(vget_high_u32(raw));
    float64x2_t f_lo = vcvtq_f64_u64(lo64);
    float64x2_t f_hi = vcvtq_f64_u64(hi64);
    vst1q_f64(dst + i, vbslq_f64(vceqq_u64(lo64, max_u64), inf, f_lo));
    vst1q_f64(dst + i + 2u, vbslq_f64(vceqq_u64(hi64, max_u64), inf, f_hi));
    i += 4u;
  }
#endif
  while (i < n) {
    uint32_t s = src[i];
    dst[i] = (s == UINT32_MAX) ? (double)INFINITY : (double)s;
    i++;
  }
}

#if BP_K_TIER != BP_TIER_SCALAR

// Pure-u32 integer Dial2 dense solver (4 B/vertex dist_u32 + 8 B/arc nbr_vw).
static BP_K_ATTR DMMSY_ALWAYS_INLINE node_t BP_FN(dial_u32_dense_impl)(
    BPathWS *ws, const CSRGraph *g, const BPathGraphCache *gc,
    const node_t *src, const weight_t *seed_d, node_t len_src, weight_t *d_out,
    node_t *pr_out, node_t *root_out, int has_pr, int has_root) {
  const node_t n = g->n;
  if (ws->dist_u32_cap < n) {
    ws->dist_u32 =
        (uint32_t *)xrealloc(ws->dist_u32, sizeof(uint32_t) * (size_t)n);
    ws->dist_u32_cap = n;
  }
  uint32_t *dist = ws->dist_u32;
  memset(dist, 0xFF, sizeof(uint32_t) * (size_t)n);
  if (has_pr)
    memset(pr_out, 0xFF, sizeof(node_t) * (size_t)n);
  if (has_root)
    memset(root_out, 0xFF, sizeof(node_t) * (size_t)n);

  node_t init_res = n;
  if (init_res < 4096u)
    init_res = 4096u;
  if (init_res > (1u << 18))
    init_res = (1u << 18);
  bpath_dial_prepare(&ws->dial2, gc->prep_ring_size, init_res);

  if (len_src > ws->seed_cap) {
    ws->seed_cap = len_src;
    ws->seed_buf = (BPathSeedEnt *)xrealloc(ws->seed_buf, sizeof(BPathSeedEnt) *
                                                              (size_t)len_src);
  }
  BPathSeedEnt *se = ws->seed_buf;
  node_t ns = 0;
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    weight_t ds = (seed_d != NULL) ? seed_d[i] : 0.0;
    if (!isfinite(ds))
      continue;
    uint32_t q0 = (uint32_t)ds;
    dist[s] = q0;
    if (has_root)
      root_out[s] = s;
    se[ns].q = (uint64_t)q0;
    se[ns].v = s;
    ns++;
  }
  if (ns == 0) {
    BP_FN(convert_u32_to_f64)(dist, d_out, n);
    return 0;
  }
  if (ns > 1u)
    qsort(se, (size_t)ns, sizeof(BPathSeedEnt), bp_cmp_seed);

  BPathDial2 *dial = &ws->dial2;
  uint64_t cur = se[0].q;
  dial->cur_q = cur;
  node_t si = 0;
  while (si < ns && se[si].q == cur) {
    BP_FN(dial_push_unchecked)(dial, se[si].v, cur);
    si++;
  }

  const node_t *offset = g->offset;
  const uint64_t *nbr_vw = gc->nbr_vw;
  const node_t mask = dial->ring_mask;
  node_t settled = 0;

  for (;;) {
    node_t b = (node_t)(cur & (uint64_t)mask);
    uint32_t du = (uint32_t)cur;
    for (;;) {
      node_t u = BP_FN(dial_pop_slot)(dial, b);
      if (u == NODE_MAX)
        break;
      if (dist[u] != du)
        continue;
      settled++;
      node_t rt_u = has_root ? root_out[u] : NODE_MAX;
      node_t i = offset[u];
      node_t end = offset[u + 1u];

#if (BP_K_TIER == BP_TIER_AVX2) || (BP_K_TIER == BP_TIER_AVX512)
      while (i + 4u <= end) {
        uint64_t vw0 = nbr_vw[i];
        uint64_t vw1 = nbr_vw[i + 1u];
        uint64_t vw2 = nbr_vw[i + 2u];
        uint64_t vw3 = nbr_vw[i + 3u];
        {
          uint32_t v = (uint32_t)vw0;
          uint32_t nd = du + (uint32_t)(vw0 >> 32);
          if (nd < dist[v]) {
            dist[v] = nd;
            if (has_pr)
              pr_out[v] = u;
            if (has_root)
              root_out[v] = rt_u;
            BP_FN(dial_push_unchecked)(dial, v, (uint64_t)nd);
          }
        }
        {
          uint32_t v = (uint32_t)vw1;
          uint32_t nd = du + (uint32_t)(vw1 >> 32);
          if (nd < dist[v]) {
            dist[v] = nd;
            if (has_pr)
              pr_out[v] = u;
            if (has_root)
              root_out[v] = rt_u;
            BP_FN(dial_push_unchecked)(dial, v, (uint64_t)nd);
          }
        }
        {
          uint32_t v = (uint32_t)vw2;
          uint32_t nd = du + (uint32_t)(vw2 >> 32);
          if (nd < dist[v]) {
            dist[v] = nd;
            if (has_pr)
              pr_out[v] = u;
            if (has_root)
              root_out[v] = rt_u;
            BP_FN(dial_push_unchecked)(dial, v, (uint64_t)nd);
          }
        }
        {
          uint32_t v = (uint32_t)vw3;
          uint32_t nd = du + (uint32_t)(vw3 >> 32);
          if (nd < dist[v]) {
            dist[v] = nd;
            if (has_pr)
              pr_out[v] = u;
            if (has_root)
              root_out[v] = rt_u;
            BP_FN(dial_push_unchecked)(dial, v, (uint64_t)nd);
          }
        }
        i += 4u;
      }
#endif
#if (BP_K_TIER >= BP_TIER_SWAR_PIPE)
      while (i + 2u <= end) {
        uint64_t vw0 = nbr_vw[i];
        uint64_t vw1 = nbr_vw[i + 1u];
        uint32_t v0 = (uint32_t)vw0;
        uint32_t nd0 = du + (uint32_t)(vw0 >> 32);
        uint32_t v1 = (uint32_t)vw1;
        uint32_t nd1 = du + (uint32_t)(vw1 >> 32);
        uint32_t dv0 = dist[v0];
        uint32_t dv1 = dist[v1];
        if (nd0 < dv0) {
          dist[v0] = nd0;
          if (has_pr)
            pr_out[v0] = u;
          if (has_root)
            root_out[v0] = rt_u;
          BP_FN(dial_push_unchecked)(dial, v0, (uint64_t)nd0);
        }
        uint32_t cur_dv1 = (v1 == v0) ? dist[v1] : dv1;
        if (nd1 < cur_dv1) {
          dist[v1] = nd1;
          if (has_pr)
            pr_out[v1] = u;
          if (has_root)
            root_out[v1] = rt_u;
          BP_FN(dial_push_unchecked)(dial, v1, (uint64_t)nd1);
        }
        i += 2u;
      }
#endif
      while (i < end) {
        uint64_t vw = nbr_vw[i];
        uint32_t v = (uint32_t)vw;
        uint32_t nd = du + (uint32_t)(vw >> 32);
        if (nd < dist[v]) {
          dist[v] = nd;
          if (has_pr)
            pr_out[v] = u;
          if (has_root)
            root_out[v] = rt_u;
          BP_FN(dial_push_unchecked)(dial, v, (uint64_t)nd);
        }
        i++;
      }
    }

    BP_FN(dial_clear_slot)(dial, b);
    if (dial->live == 0 && si >= ns)
      break;
    uint64_t nq;
    if (dial->live == 0) {
      nq = (si < ns) ? se[si].q : UINT64_MAX;
    } else {
      uint64_t seed_q = (si < ns) ? se[si].q : UINT64_MAX;
      uint64_t max_d64 = (seed_q > cur && (seed_q - cur - 1u) < (uint64_t)mask)
                             ? (seed_q - cur - 1u)
                             : (uint64_t)mask;
      nq = BP_FN(dial_next_q)(dial, b, cur, (node_t)max_d64);
      if (nq == UINT64_MAX)
        nq = seed_q;
    }
    if (nq == UINT64_MAX)
      break;
    cur = nq;
    dial->cur_q = cur;
    while (si < ns && se[si].q <= cur) {
      BP_FN(dial_push_unchecked)(dial, se[si].v, se[si].q);
      si++;
    }
  }

  BP_FN(convert_u32_to_f64)(dist, d_out, n);
  return settled;
}

static BP_K_ATTR node_t BP_FN(run_dial_u32_dense)(
    BPathWS *ws, const CSRGraph *g, const BPathGraphCache *gc,
    const node_t *src, const weight_t *seed_d, node_t len_src, weight_t *d_out,
    node_t *pr_out, node_t *root_out) {
  if (pr_out == NULL && root_out == NULL)
    return BP_FN(dial_u32_dense_impl)(ws, g, gc, src, seed_d, len_src, d_out,
                                      NULL, NULL, 0, 0);
  if (pr_out != NULL && root_out == NULL)
    return BP_FN(dial_u32_dense_impl)(ws, g, gc, src, seed_d, len_src, d_out,
                                      pr_out, NULL, 1, 0);
  if (pr_out == NULL)
    return BP_FN(dial_u32_dense_impl)(ws, g, gc, src, seed_d, len_src, d_out,
                                      NULL, root_out, 0, 1);
  return BP_FN(dial_u32_dense_impl)(ws, g, gc, src, seed_d, len_src, d_out,
                                    pr_out, root_out, 1, 1);
}

#if (BP_K_TIER == BP_TIER_SIMD128) || (BP_K_TIER == BP_TIER_AVX2) ||           \
    (BP_K_TIER == BP_TIER_AVX512)
// Sublinear generational Dial2 u32 point-to-point fast path (s -> t).
// Uses ws->bi_sp so ws->sp remains untouched for bpath_sparse_node_ws().
static BP_K_ATTR bpath_status BP_FN(run_p2p_dial_u32)(
    BPathWS *ws, const CSRGraph *g, const BPathGraphCache *gc, node_t start,
    node_t goal, node_t *path_buf, node_t path_cap, bpath_path_result *out) {
  const node_t n = g->n;
  uint32_t b_gen = bpath_sparse_next(&ws->bi_sp, n);
  bpath_dial_prepare(&ws->dial2, gc->prep_ring_size, 4096u);

  uint32_t *stamp = ws->bi_sp.stamp;
  node_t *dist_u32 = ws->bi_sp.root; // stores uint32_t distances
  node_t *pr = ws->bi_sp.pr;
  BPathDial2 *dial = &ws->dial2;

  stamp[start] = b_gen;
  dist_u32[start] = 0u;
  pr[start] = NODE_MAX;
  dial->cur_q = 0ull;
  BP_FN(dial_push_unchecked)(dial, start, 0ull);

  const node_t *offset = g->offset;
  const uint64_t *nbr_vw = gc->nbr_vw;
  const node_t mask = dial->ring_mask;
  uint64_t cur_q = 0ull;
  int found = 0;
  uint32_t found_d = 0u;

  for (;;) {
    node_t slot = (node_t)(cur_q & (uint64_t)mask);
    uint32_t du = (uint32_t)cur_q;
    for (;;) {
      node_t u = BP_FN(dial_pop_slot)(dial, slot);
      if (u == NODE_MAX)
        break;
      if (dist_u32[u] != du)
        continue;
      if (u == goal) {
        found = 1;
        found_d = du;
        break;
      }
      node_t ei = offset[u];
      node_t e_end = offset[u + 1u];
      while (ei < e_end) {
        uint64_t vw = nbr_vw[ei];
        uint32_t v = (uint32_t)vw;
        uint32_t nd = du + (uint32_t)(vw >> 32);
        if (stamp[v] != b_gen || nd < dist_u32[v]) {
          stamp[v] = b_gen;
          dist_u32[v] = nd;
          pr[v] = u;
          BP_FN(dial_push_unchecked)(dial, v, (uint64_t)nd);
        }
        ei++;
      }
    }
    if (found)
      break;
    BP_FN(dial_clear_slot)(dial, slot);
    uint64_t nq = BP_FN(dial_next_q)(dial, slot, cur_q, mask);
    if (nq == UINT64_MAX)
      break;
    cur_q = nq;
    dial->cur_q = nq;
  }

  bpath_dial_cleanup(dial);
  if (!found) {
    out->found = 0;
    out->dist = WEIGHT_MAX;
    out->path_len = 0;
    return BPATH_OK;
  }
  out->found = 1;
  out->dist = (weight_t)found_d;
  return bpath_reconstruct_forward(pr, start, goal, path_buf, path_cap,
                                   &out->path_len);
}
#endif

#endif // BP_K_TIER != BPATH_K_SCALAR
#endif // !BPATH_NODE_64 && !BPATH_WEIGHT_FLOAT

// ---- Tier-local Generalized Monomorphized Engines -------------------------

static BP_K_ATTR DMMSY_ALWAYS_INLINE uint64_t BP_FN(enc_key)(weight_t x,
                                                             int is_signed) {
  return is_signed ? bpath_weight_to_ord64(x) : bpath_pos_to_ord64(x);
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE weight_t BP_FN(dec_key)(uint64_t k,
                                                             int is_signed) {
  return is_signed ? bpath_ord64_to_weight(k) : bpath_ord64_to_pos(k);
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE uint64_t BP_FN(ctx_cur_key)(
    const BPathCtx *ctx, node_t v, int is_sparse, int is_signed) {
  if (is_sparse) {
    if (ctx->stamp[v] != ctx->gen)
      return BP_FN(enc_key)(WEIGHT_MAX, is_signed);
    return is_signed ? bpath_weight_to_ord64(ctx->d[v])
                     : bpath_load_pos_key(ctx->d + v);
  }
  return is_signed ? bpath_weight_to_ord64(ctx->d[v])
                   : bpath_load_pos_key(ctx->d + v);
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE void
BP_FN(run_heap4_impl)(BPathWS *ws, const CSRGraph *g, const BPathGraphCache *gc,
                      const node_t *src, node_t len_src, BPathCtx *ctx,
                      int is_sparse, int has_root, int has_stop) {
  BPathHeap4 *h = &ws->heap4;
  node_t hlen = 0;
  const node_t *offset = g->offset;
  const Edge *edges = g->edges;
  const weight_t budget = ctx->budget;
  const int bounded = ctx->bounded;
  const int exclusive = ctx->exclusive;
  const int prune = ctx->prune;

  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    weight_t ds = bp_ctx_get_d(ctx, s, is_sparse);
    if (ds == WEIGHT_MAX || !bp_in_budget(ds, budget, bounded, exclusive))
      continue;
    BP_FN(heap_push)(h, &hlen, ds, s);
  }

  while (hlen > 0) {
    weight_t du;
    node_t u;
    BP_FN(heap_pop)(h, &hlen, &du, &u);
    if (du != bp_ctx_get_d(ctx, u, is_sparse))
      continue;
    if (bp_ctx_on_settle(ws, ctx, u, du, is_sparse, has_stop))
      break;
    if (prune && bp_prune_skip(du, gc->minw[u], budget, bounded, exclusive))
      continue;
    node_t rt_u = has_root ? ctx->root[u] : NODE_MAX;
    node_t i = offset[u];
    node_t u_end = offset[u + 1u];
    while (i < u_end) {
      node_t v = edges[i].v;
      weight_t nd = du + edges[i].w;
      if (nd < bp_ctx_get_d(ctx, v, is_sparse) &&
          bp_in_budget(nd, budget, bounded, exclusive)) {
        bp_ctx_set_state(ctx, v, nd, u, rt_u, is_sparse, has_root);
        BP_FN(heap_push)(h, &hlen, nd, v);
      }
      i++;
    }
  }
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE void
BP_FN(run_dial2_impl)(BPathWS *ws, const CSRGraph *g, const BPathGraphCache *gc,
                      const node_t *src, node_t len_src, BPathCtx *ctx,
                      int is_sparse, int has_root, int has_stop) {
  node_t init_res = is_sparse ? 1024u : g->n;
  if (!is_sparse) {
    if (init_res < 4096u)
      init_res = 4096u;
    if (init_res > (1u << 18))
      init_res = (1u << 18);
  }
  bpath_dial_prepare(&ws->dial2, gc->prep_ring_size, init_res);
  BPathDial2 *dial = &ws->dial2;

  const uint64_t scale = gc->scale;
  const double scale_d = (double)scale;
  const node_t mask = dial->ring_mask;
  const node_t *offset = g->offset;
  const Edge *edges = g->edges;
  const weight_t budget = ctx->budget;
  const int bounded = ctx->bounded;
  const int exclusive = ctx->exclusive;
  const int prune = ctx->prune;

  if (len_src > ws->seed_cap) {
    ws->seed_cap = len_src;
    ws->seed_buf = (BPathSeedEnt *)xrealloc(ws->seed_buf, sizeof(BPathSeedEnt) *
                                                              (size_t)len_src);
  }
  BPathSeedEnt *se = ws->seed_buf;
  node_t ns = 0;
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    weight_t ds = bp_ctx_get_d(ctx, s, is_sparse);
    if (ds == WEIGHT_MAX || !bp_in_budget(ds, budget, bounded, exclusive))
      continue;
    se[ns].v = s;
    se[ns].q = (uint64_t)((double)ds * scale_d + 0.5);
    ns++;
  }
  if (ns == 0)
    return;
  if (ns > 1u)
    qsort(se, (size_t)ns, sizeof(BPathSeedEnt), bp_cmp_seed);

  uint64_t cur = se[0].q;
  dial->cur_q = cur;
  node_t si = 0;
  int stopped = 0;
  while (si < ns && se[si].q == cur) {
    if (!BP_FN(dial_try_push)(dial, se[si].v, cur)) {
      ctx->window_overflow = 1;
      stopped = 1;
      break;
    }
    si++;
  }

  for (;;) {
    if (stopped) {
      bpath_dial_cleanup(dial);
      return;
    }
    node_t b = (node_t)(cur & (uint64_t)mask);
    for (;;) {
      node_t u = BP_FN(dial_pop_slot)(dial, b);
      if (u == NODE_MAX)
        break;
      weight_t du = bp_ctx_get_d(ctx, u, is_sparse);
      uint64_t q = (uint64_t)((double)du * scale_d + 0.5);
      if (q != cur)
        continue;
      if (bp_ctx_on_settle(ws, ctx, u, du, is_sparse, has_stop)) {
        stopped = 1;
        break;
      }
      if (prune && bp_prune_skip(du, gc->minw[u], budget, bounded, exclusive))
        continue;
      node_t rt_u = has_root ? ctx->root[u] : NODE_MAX;
      node_t i = offset[u];
      node_t u_end = offset[u + 1u];
      while (i < u_end) {
        node_t v = edges[i].v;
        weight_t nd = du + edges[i].w;
        if (nd < bp_ctx_get_d(ctx, v, is_sparse) &&
            bp_in_budget(nd, budget, bounded, exclusive)) {
          bp_ctx_set_state(ctx, v, nd, u, rt_u, is_sparse, has_root);
          if (!BP_FN(dial_try_push)(dial, v,
                                    (uint64_t)((double)nd * scale_d + 0.5))) {
            ctx->window_overflow = 1;
            stopped = 1;
            break;
          }
        }
        i++;
      }
      if (stopped)
        break;
    }
    if (stopped) {
      bpath_dial_cleanup(dial);
      return;
    }
    BP_FN(dial_clear_slot)(dial, b);
    if (dial->live == 0 && si >= ns)
      break;
    uint64_t nq;
    if (dial->live == 0) {
      nq = (si < ns) ? se[si].q : UINT64_MAX;
    } else {
      uint64_t seed_q = (si < ns) ? se[si].q : UINT64_MAX;
      uint64_t max_d64 = (seed_q > cur && (seed_q - cur - 1u) < (uint64_t)mask)
                             ? (seed_q - cur - 1u)
                             : (uint64_t)mask;
      nq = BP_FN(dial_next_q)(dial, b, cur, (node_t)max_d64);
      if (nq == UINT64_MAX)
        nq = seed_q;
    }
    if (nq == UINT64_MAX)
      break;
    cur = nq;
    dial->cur_q = cur;
    while (si < ns && se[si].q <= cur) {
      if (!BP_FN(dial_try_push)(dial, se[si].v, se[si].q)) {
        ctx->window_overflow = 1;
        stopped = 1;
        break;
      }
      si++;
    }
  }
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE void
BP_FN(run_radix16_impl)(BPathWS *ws, const CSRGraph *g,
                        const BPathGraphCache *gc, const node_t *src,
                        node_t len_src, BPathCtx *ctx, uint64_t init_last,
                        int is_sparse, int has_pr, int has_root, int has_stop,
                        int is_signed, int is_fast) {
  const node_t *BPATH_RESTRICT offset = g->offset;
  const Edge *BPATH_RESTRICT edges = g->edges;
  const weight_t budget = ctx->budget;
  const int bounded = is_fast ? 0 : ctx->bounded;
  const int exclusive = is_fast ? 0 : ctx->exclusive;
  const int prune = is_fast ? 0 : ctx->prune;
  weight_t *BPATH_RESTRICT d = ctx->d;
  node_t *BPATH_RESTRICT pr = ctx->pr;
  node_t *BPATH_RESTRICT root = ctx->root;
  BPathRadix16 *BPATH_RESTRICT r = &ws->radix16;

#define BP_R16_CUR_KEY(vid)                                                    \
  (!is_sparse ? (!is_signed ? bpath_load_pos_key(&d[(vid)])                    \
                            : BP_FN(enc_key)(d[(vid)], 1))                     \
              : BP_FN(ctx_cur_key)(ctx, (vid), 1, is_signed))

  bpath_r16_clear(r, init_last);
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    weight_t ds = bp_ctx_get_d(ctx, s, is_sparse);
    if (ds == WEIGHT_MAX ||
        (!is_fast && !bp_in_budget(ds, budget, bounded, exclusive)))
      continue;
    BP_FN(r16_push)(r, BP_FN(enc_key)(ds, is_signed), s);
  }

  for (;;) {
    node_t u;
    weight_t du;
    if (r->b0.len > 0) {
      BPathRadixEnt top = r->b0.e[--r->b0.len];
      u = top.v;
      if (top.key != BP_R16_CUR_KEY(u))
        continue;
      du = BP_FN(dec_key)(top.key, is_signed);
    } else {
      int bidx = BP_FN(r16_pop_bkt)(r);
      if (bidx < 0)
        break;
      BPathRadixBkt *bk = &r->bkt[bidx];
      node_t len = bk->len;
      if (len == 0)
        continue;
      if (len == 1u) {
        BPathRadixEnt only = bk->e[0];
        bk->len = 0;
        u = only.v;
        if (only.key != BP_R16_CUR_KEY(u))
          continue;
        r->last = only.key;
        du = BP_FN(dec_key)(only.key, is_signed);
      } else {
        BPathRadixEnt *BPATH_RESTRICT pe = bk->e;
        uint64_t min_k = UINT64_MAX;
        uint64_t max_k = 0ull;
        node_t min_idx = 0;
        node_t live = 0;
        node_t i = 0;
#if (BP_K_TIER == BP_TIER_AVX2) || (BP_K_TIER == BP_TIER_AVX512)
        while (i + 4u <= len) {
          BPathRadixEnt e0 = pe[i];
          BPathRadixEnt e1 = pe[i + 1u];
          BPathRadixEnt e2 = pe[i + 2u];
          BPathRadixEnt e3 = pe[i + 3u];
          uint64_t k0 = BP_R16_CUR_KEY(e0.v);
          uint64_t k1 = BP_R16_CUR_KEY(e1.v);
          uint64_t k2 = BP_R16_CUR_KEY(e2.v);
          uint64_t k3 = BP_R16_CUR_KEY(e3.v);
          if (e0.key == k0) {
            pe[live] = e0;
            if (e0.key < min_k) {
              min_k = e0.key;
              min_idx = live;
            }
            if (e0.key > max_k)
              max_k = e0.key;
            live++;
          }
          if (e1.key == k1) {
            pe[live] = e1;
            if (e1.key < min_k) {
              min_k = e1.key;
              min_idx = live;
            }
            if (e1.key > max_k)
              max_k = e1.key;
            live++;
          }
          if (e2.key == k2) {
            pe[live] = e2;
            if (e2.key < min_k) {
              min_k = e2.key;
              min_idx = live;
            }
            if (e2.key > max_k)
              max_k = e2.key;
            live++;
          }
          if (e3.key == k3) {
            pe[live] = e3;
            if (e3.key < min_k) {
              min_k = e3.key;
              min_idx = live;
            }
            if (e3.key > max_k)
              max_k = e3.key;
            live++;
          }
          i += 4u;
        }
#endif
#if (BP_K_TIER >= BP_TIER_SWAR_PIPE)
        while (i + 2u <= len) {
          BPathRadixEnt e0 = pe[i];
          BPathRadixEnt e1 = pe[i + 1u];
          uint64_t k0 = BP_R16_CUR_KEY(e0.v);
          uint64_t k1 = BP_R16_CUR_KEY(e1.v);
          if (e0.key == k0) {
            pe[live] = e0;
            if (e0.key < min_k) {
              min_k = e0.key;
              min_idx = live;
            }
            if (e0.key > max_k)
              max_k = e0.key;
            live++;
          }
          if (e1.key == k1) {
            pe[live] = e1;
            if (e1.key < min_k) {
              min_k = e1.key;
              min_idx = live;
            }
            if (e1.key > max_k)
              max_k = e1.key;
            live++;
          }
          i += 2u;
        }
#endif
        while (i < len) {
          BPathRadixEnt ent = pe[i];
          if (ent.key == BP_R16_CUR_KEY(ent.v)) {
            pe[live] = ent;
            if (ent.key < min_k) {
              min_k = ent.key;
              min_idx = live;
            }
            if (ent.key > max_k)
              max_k = ent.key;
            live++;
          }
          i++;
        }
        bk->len = 0;
        if (live == 0)
          continue;
        r->last = min_k;
        u = pe[min_idx].v;
        du = BP_FN(dec_key)(min_k, is_signed);
        if (live > 1u) {
          node_t rem = live - 1u;
          pe[min_idx] = pe[rem];
          BP_FN(r16_rebucket)(r, pe, rem, min_k, max_k);
        }
      }
    }

    if (is_fast) {
      ctx->settled_cnt++;
      ctx->last_settled = du;
    } else {
      if (bp_ctx_on_settle(ws, ctx, u, du, is_sparse, has_stop)) {
        bpath_r16_clear(r, 0ull);
#undef BP_R16_CUR_KEY
        return;
      }
      if (prune && bp_prune_skip(du, gc->minw[u], budget, bounded, exclusive))
        continue;
    }
    node_t rt_u = has_root ? root[u] : NODE_MAX;
    node_t i = offset[u];
    node_t u_end = offset[u + 1u];

#define BP_R16_COMMIT(rv_, nd_)                                                \
  do {                                                                         \
    if (is_sparse)                                                             \
      ctx->stamp[(rv_)] = ctx->gen;                                            \
    d[(rv_)] = (nd_);                                                          \
    if (has_pr)                                                                \
      pr[(rv_)] = u;                                                           \
    if (has_root)                                                              \
      root[(rv_)] = rt_u;                                                      \
    BP_FN(r16_push)(r, BP_FN(enc_key)((nd_), is_signed), (rv_));               \
  } while (0)

#define BP_R16_RELAX_ONE(edge_val)                                             \
  do {                                                                         \
    node_t rv_ = (edge_val).v;                                                 \
    weight_t nd_ = du + (edge_val).w;                                          \
    weight_t dv_ = is_sparse ? bp_ctx_get_d(ctx, rv_, 1) : d[rv_];             \
    if (nd_ < dv_ &&                                                           \
        (is_fast || bp_in_budget(nd_, budget, bounded, exclusive))) {          \
      BP_R16_COMMIT(rv_, nd_);                                                 \
    }                                                                          \
  } while (0)

#if (BP_K_TIER == BP_TIER_AVX2) || (BP_K_TIER == BP_TIER_AVX512)
    while (i + 4u <= u_end) {
      Edge e0 = edges[i];
      Edge e1 = edges[i + 1u];
      Edge e2 = edges[i + 2u];
      Edge e3 = edges[i + 3u];
      BP_R16_RELAX_ONE(e0);
      BP_R16_RELAX_ONE(e1);
      BP_R16_RELAX_ONE(e2);
      BP_R16_RELAX_ONE(e3);
      i += 4u;
    }
#endif
#if (BP_K_TIER >= BP_TIER_SWAR_PIPE)
    while (i + 2u <= u_end) {
      Edge e0 = edges[i];
      Edge e1 = edges[i + 1u];
      weight_t nd0 = du + e0.w;
      weight_t nd1 = du + e1.w;
      weight_t dv0 = is_sparse ? bp_ctx_get_d(ctx, e0.v, 1) : d[e0.v];
      weight_t dv1 = is_sparse ? bp_ctx_get_d(ctx, e1.v, 1) : d[e1.v];
      if (nd0 < dv0 &&
          (is_fast || bp_in_budget(nd0, budget, bounded, exclusive)))
        BP_R16_COMMIT(e0.v, nd0);
      if (e1.v == e0.v)
        dv1 = is_sparse ? bp_ctx_get_d(ctx, e1.v, 1) : d[e1.v];
      if (nd1 < dv1 &&
          (is_fast || bp_in_budget(nd1, budget, bounded, exclusive)))
        BP_R16_COMMIT(e1.v, nd1);
      i += 2u;
    }
#endif
    while (i < u_end) {
      Edge e0 = edges[i];
      BP_R16_RELAX_ONE(e0);
      i++;
    }
#undef BP_R16_RELAX_ONE
#undef BP_R16_COMMIT
  }
#undef BP_R16_CUR_KEY
}

static BP_K_ATTR DMMSY_ALWAYS_INLINE void BP_FN(run_radix2_impl)(
    BPathWS *ws, const CSRGraph *g, const BPathGraphCache *gc,
    const node_t *src, node_t len_src, BPathCtx *ctx, uint64_t init_last,
    int is_sparse, int has_root, int has_stop, int is_signed) {
  const node_t *offset = g->offset;
  const Edge *edges = g->edges;
  const weight_t budget = ctx->budget;
  const int bounded = ctx->bounded;
  const int exclusive = ctx->exclusive;
  const int prune = ctx->prune;
  BPathRadix2 *r = &ws->radix2;

  bpath_r2_clear(r, init_last);
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    weight_t ds = bp_ctx_get_d(ctx, s, is_sparse);
    if (ds == WEIGHT_MAX || !bp_in_budget(ds, budget, bounded, exclusive))
      continue;
    BP_FN(r2_push)(r, BP_FN(enc_key)(ds, is_signed), s);
  }

  for (;;) {
    node_t u;
    weight_t du;
    if (r->b0.len > 0) {
      BPathRadixEnt top = r->b0.e[--r->b0.len];
      u = top.v;
      if (top.key != BP_FN(ctx_cur_key)(ctx, u, is_sparse, is_signed))
        continue;
      du = BP_FN(dec_key)(top.key, is_signed);
    } else {
      if (r->nonempty == 0ull)
        break;
      uint32_t bit = BP_FN(ctz64)(r->nonempty);
      r->nonempty &= r->nonempty - 1u;
      BPathRadixBkt *bk = &r->bkt[bit];
      node_t len = bk->len;
      if (len == 0)
        continue;
      if (len == 1u) {
        BPathRadixEnt only = bk->e[0];
        bk->len = 0;
        u = only.v;
        if (only.key != BP_FN(ctx_cur_key)(ctx, u, is_sparse, is_signed))
          continue;
        r->last = only.key;
        du = BP_FN(dec_key)(only.key, is_signed);
      } else {
        BPathRadixEnt *pe = bk->e;
        uint64_t min_k = UINT64_MAX;
        uint64_t max_k = 0ull;
        node_t min_idx = 0;
        node_t live = 0;
        for (node_t i = 0; i < len; i++) {
          BPathRadixEnt ent = pe[i];
          if (ent.key != BP_FN(ctx_cur_key)(ctx, ent.v, is_sparse, is_signed))
            continue;
          pe[live] = ent;
          if (live == 0 || ent.key < min_k) {
            min_k = ent.key;
            min_idx = live;
          }
          if (live == 0 || ent.key > max_k)
            max_k = ent.key;
          live++;
        }
        bk->len = 0;
        if (live == 0)
          continue;
        r->last = min_k;
        u = pe[min_idx].v;
        du = BP_FN(dec_key)(min_k, is_signed);
        if (live > 1u) {
          node_t rem = live - 1u;
          pe[min_idx] = pe[rem];
          if (min_k == max_k) {
            if (r->b0.len + rem > r->b0.cap)
              bpath_rbkt_grow(&r->b0, r->b0.len + rem);
            memcpy(r->b0.e + r->b0.len, pe,
                   sizeof(BPathRadixEnt) * (size_t)rem);
            r->b0.len += rem;
          } else {
            for (node_t j = 0; j < rem; j++)
              BP_FN(r2_push)(r, pe[j].key, pe[j].v);
          }
        }
      }
    }

    if (bp_ctx_on_settle(ws, ctx, u, du, is_sparse, has_stop)) {
      bpath_r2_clear(r, 0ull);
      return;
    }
    if (prune && bp_prune_skip(du, gc->minw[u], budget, bounded, exclusive))
      continue;
    node_t rt_u = has_root ? ctx->root[u] : NODE_MAX;
    node_t u_end = offset[u + 1u];
    for (node_t i = offset[u]; i < u_end; i++) {
      node_t v = edges[i].v;
      weight_t nd = du + edges[i].w;
      if (nd < bp_ctx_get_d(ctx, v, is_sparse) &&
          bp_in_budget(nd, budget, bounded, exclusive)) {
        bp_ctx_set_state(ctx, v, nd, u, rt_u, is_sparse, has_root);
        BP_FN(r2_push)(r, BP_FN(enc_key)(nd, is_signed), v);
      }
    }
  }
}

// Tier-level dispatcher (monomorphizes hot dense non-negative path).
static BP_K_ATTR void
BP_FN(dispatch)(BPathWS *ws, const CSRGraph *g, const BPathGraphCache *gc,
                const node_t *src, node_t len_src, BPathCtx *ctx, uint8_t exec,
                uint64_t init_last, int is_sparse, int has_root, int has_stop,
                int is_signed) {
  const int has_pr = (ctx->pr != NULL);
  const int is_fast = (!is_sparse && !has_root && !has_stop && !is_signed &&
                       !ctx->bounded && !ctx->prune);
  if (is_fast) {
    switch (exec) {
    case BPATH_EXEC_HEAP4:
      BP_FN(run_heap4_impl)(ws, g, gc, src, len_src, ctx, 0, 0, 0);
      return;
    case BPATH_EXEC_DIAL2:
      BP_FN(run_dial2_impl)(ws, g, gc, src, len_src, ctx, 0, 0, 0);
      return;
    case BPATH_EXEC_RADIX2:
      BP_FN(run_radix2_impl)(ws, g, gc, src, len_src, ctx, init_last, 0, 0, 0,
                             0);
      return;
    default:
      if (has_pr)
        BP_FN(run_radix16_impl)(ws, g, gc, src, len_src, ctx, init_last, 0, 1,
                                0, 0, 0, 1);
      else
        BP_FN(run_radix16_impl)(ws, g, gc, src, len_src, ctx, init_last, 0, 0,
                                0, 0, 0, 1);
      return;
    }
  }
  if (!is_sparse) {
    switch (exec) {
    case BPATH_EXEC_HEAP4:
      BP_FN(run_heap4_impl)(ws, g, gc, src, len_src, ctx, 0, has_root,
                            has_stop);
      return;
    case BPATH_EXEC_DIAL2:
      BP_FN(run_dial2_impl)(ws, g, gc, src, len_src, ctx, 0, has_root,
                            has_stop);
      return;
    case BPATH_EXEC_RADIX2:
      BP_FN(run_radix2_impl)(ws, g, gc, src, len_src, ctx, init_last, 0,
                             has_root, has_stop, is_signed);
      return;
    default:
      BP_FN(run_radix16_impl)(ws, g, gc, src, len_src, ctx, init_last, 0,
                              has_pr, has_root, has_stop, is_signed, 0);
      return;
    }
  }
  switch (exec) {
  case BPATH_EXEC_HEAP4:
    BP_FN(run_heap4_impl)(ws, g, gc, src, len_src, ctx, 1, 1, has_stop);
    return;
  case BPATH_EXEC_DIAL2:
    BP_FN(run_dial2_impl)(ws, g, gc, src, len_src, ctx, 1, 1, has_stop);
    return;
  case BPATH_EXEC_RADIX2:
    BP_FN(run_radix2_impl)(ws, g, gc, src, len_src, ctx, init_last, 1, 1,
                           has_stop, is_signed);
    return;
  default:
    BP_FN(run_radix16_impl)(ws, g, gc, src, len_src, ctx, init_last, 1, 1, 1,
                            has_stop, is_signed, 0);
    return;
  }
}

#undef BP_FN
#undef BP_CAT
#undef BP_CAT2
#undef BP_K_TAG
#undef BP_K_TIER
#undef BP_K_ATTR

#endif // BP_K_TAG
