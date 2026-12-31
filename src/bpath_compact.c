// bpath_compact.c -- Continental-scale 50%-memory compact 32-bit float graph
// and solver (bpath_compact_graph + bpath_compact_workspace):
//   * 8 bytes per CSR arc: uint64_t SWAR ((w_u32 << 32) | v) or
//     ((w_f32_bits << 32) | v), halving memory footprint and L2/L3 bandwidth.
//   * 4 bytes per vertex distance (float) with runtime-dispatched AVX-512VL /
//     AVX2 / SSE2 / NEON u32 -> float write-out.
//   * Radix16F32: 128 buckets tracked in 2 registers (uint64_t occ[2]) with
//     8-byte packed entries ((key_u32 << 32) | v_u32), 2-way MLP compaction,
//     and bulk tie memcpy.
//   * CompactDial2: bucket_q-less 3-level occupancy ring with 64-bit SWAR
//     free-list arena and 4-way MLP relaxation.

#include "bpath_internal.h"

#if BPATH_HAVE_X86_SIMD
#if defined(_MSC_VER)
#include <immintrin.h>
#include <intrin.h>
#else
#include <immintrin.h>
#endif
#elif BPATH_HAVE_NEON
#include <arm_neon.h>
#endif

#define BP_COMPACT_MAX_EXACT_F32_INT 16777216.0f
#define BP_COMPACT_RING_CAP (1u << 20)
#define BP_COMPACT_MIN_RING 64u

static inline uint32_t c_f32_to_bits(float x) {
  x = (x == 0.0f) ? 0.0f : x;
  uint32_t u = 0;
  memcpy(&u, &x, sizeof(u));
  return u;
}

static inline float c_bits_to_f32(uint32_t u) {
  float x = 0.0f;
  memcpy(&x, &u, sizeof(x));
  return x;
}

static inline int c_is_exact_int_f32(float x) {
  uint32_t bits = 0;
  memcpy(&bits, &x, sizeof(bits));
  bits &= UINT32_C(0x7FFFFFFF);
  float a = 0.0f;
  memcpy(&a, &bits, sizeof(a));
  return isfinite(x) &&
         (a >= BP_COMPACT_MAX_EXACT_F32_INT || ((float)(uint32_t)a == a));
}

static inline uint32_t c_bsr32(uint32_t x) {
  assert(x != 0u);
#if defined(_MSC_VER)
  unsigned long idx = 0;
  _BitScanReverse(&idx, x);
  return (uint32_t)idx;
#else
  return 31u - (uint32_t)__builtin_clz(x);
#endif
}

static inline uint32_t c_ring_size_for(float max_w) {
  double q = ceil((double)max_w);
  if (!(q >= 0.0) || q >= (double)(BP_COMPACT_RING_CAP - 1u))
    return 0u;
  uint64_t need = (uint64_t)q + 2u;
  uint32_t r = BP_COMPACT_MIN_RING;
  while ((uint64_t)r < need && r < BP_COMPACT_RING_CAP)
    r <<= 1;
  return ((uint64_t)r >= need) ? r : 0u;
}

// ---- Radix16F32 (128 buckets in uint64_t occ[2], 8 B packed entries) ------

typedef struct {
  uint64_t *e;
  uint32_t len;
  uint32_t cap;
} CompactBkt;

typedef struct {
  uint64_t occ[2];
  CompactBkt b0;
  CompactBkt bkt[128];
  uint32_t last;
} Radix16F32;

static BPATH_COLD_NOINLINE void cbkt_grow(CompactBkt *bk, uint32_t need) {
  uint32_t ncap = bk->cap ? bk->cap * 2u : 16u;
  while (ncap < need)
    ncap *= 2u;
  bk->e = (uint64_t *)xrealloc(bk->e, sizeof(uint64_t) * (size_t)ncap);
  bk->cap = ncap;
}

static inline void cbkt_push(CompactBkt *bk, uint64_t packed) {
  if (bk->len == bk->cap)
    cbkt_grow(bk, bk->len + 1u);
  bk->e[bk->len++] = packed;
}

static void r16f32_clear(Radix16F32 *r, uint32_t init_last) {
  r->b0.len = 0u;
  for (uint32_t w = 0; w < 2u; w++) {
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

static void r16f32_free(Radix16F32 *r) {
  free(r->b0.e);
  for (int i = 0; i < 128; i++)
    free(r->bkt[i].e);
  memset(r, 0, sizeof(*r));
}

static inline void r16f32_push(Radix16F32 *r, uint32_t key, uint32_t v) {
  assert(key >= r->last && "Radix16F32 monotonicity violated");
  uint64_t packed = ((uint64_t)key << 32) | (uint64_t)v;
  if (key == r->last) {
    cbkt_push(&r->b0, packed);
    return;
  }
  uint32_t lvl = (c_bsr32(key ^ r->last) >> 2) & 7u;
  uint32_t dig = (key >> (lvl << 2)) & 15u;
  uint32_t bidx = (lvl << 4) | dig;
  r->occ[bidx >> 6] |= (UINT64_C(1) << (bidx & 63u));
  cbkt_push(&r->bkt[bidx], packed);
}

static inline int r16f32_pop_bkt(Radix16F32 *r) {
  if (r->occ[0] != 0ull) {
    uint32_t b = dmmsy_ctz64(r->occ[0]);
    r->occ[0] &= r->occ[0] - 1u;
    return (int)b;
  }
  if (r->occ[1] != 0ull) {
    uint32_t b = dmmsy_ctz64(r->occ[1]);
    r->occ[1] &= r->occ[1] - 1u;
    return (int)(64u | b);
  }
  return -1;
}

// Pop live minimum from Radix16F32 against dense float[] or stamped uint32[].
static inline int r16f32_pop_live_dense(Radix16F32 *r, const float *dist,
                                        uint32_t *out_k, uint32_t *out_v) {
  while (r->b0.len > 0u) {
    uint64_t e = r->b0.e[--r->b0.len];
    uint32_t ek = (uint32_t)(e >> 32);
    uint32_t ev = (uint32_t)e;
    uint32_t cur = 0;
    memcpy(&cur, &dist[ev], sizeof(cur));
    if (ek == cur) {
      *out_k = ek;
      *out_v = ev;
      return 1;
    }
  }
  for (;;) {
    int bidx = r16f32_pop_bkt(r);
    if (bidx < 0)
      return 0;
    CompactBkt *bk = &r->bkt[bidx];
    uint32_t len = bk->len;
    if (len == 0u)
      continue;
    if (len == 1u) {
      uint64_t e = bk->e[0];
      bk->len = 0u;
      uint32_t ek = (uint32_t)(e >> 32);
      uint32_t ev = (uint32_t)e;
      uint32_t cur = 0;
      memcpy(&cur, &dist[ev], sizeof(cur));
      if (ek == cur) {
        r->last = ek;
        *out_k = ek;
        *out_v = ev;
        return 1;
      }
      continue;
    }
    uint64_t *pe = bk->e;
    uint32_t min_k = UINT32_MAX;
    uint32_t max_k = 0u;
    uint32_t min_idx = 0u;
    uint32_t live = 0u;
    uint32_t i = 0u;
    while (i + 2u <= len) {
      uint64_t e0 = pe[i];
      uint64_t e1 = pe[i + 1u];
      uint32_t k0 = (uint32_t)(e0 >> 32);
      uint32_t k1 = (uint32_t)(e1 >> 32);
      uint32_t c0 = 0, c1 = 0;
      memcpy(&c0, &dist[(uint32_t)e0], sizeof(c0));
      memcpy(&c1, &dist[(uint32_t)e1], sizeof(c1));
      if (k0 == c0) {
        pe[live] = e0;
        if (k0 < min_k) {
          min_k = k0;
          min_idx = live;
        }
        if (k0 > max_k)
          max_k = k0;
        live++;
      }
      if (k1 == c1) {
        pe[live] = e1;
        if (k1 < min_k) {
          min_k = k1;
          min_idx = live;
        }
        if (k1 > max_k)
          max_k = k1;
        live++;
      }
      i += 2u;
    }
    while (i < len) {
      uint64_t e = pe[i];
      uint32_t ek = (uint32_t)(e >> 32);
      uint32_t cur = 0;
      memcpy(&cur, &dist[(uint32_t)e], sizeof(cur));
      if (ek == cur) {
        pe[live] = e;
        if (ek < min_k) {
          min_k = ek;
          min_idx = live;
        }
        if (ek > max_k)
          max_k = ek;
        live++;
      }
      i++;
    }
    bk->len = 0u;
    if (live == 0u)
      continue;
    r->last = min_k;
    uint32_t chosen_v = (uint32_t)pe[min_idx];
    if (live > 1u) {
      uint32_t rem = live - 1u;
      pe[min_idx] = pe[rem];
      if (min_k == max_k) {
        if (r->b0.len + rem > r->b0.cap)
          cbkt_grow(&r->b0, r->b0.len + rem);
        memcpy(r->b0.e + r->b0.len, pe, sizeof(uint64_t) * (size_t)rem);
        r->b0.len += rem;
      } else {
        for (uint32_t j = 0; j < rem; j++) {
          uint64_t e = pe[j];
          r16f32_push(r, (uint32_t)(e >> 32), (uint32_t)e);
        }
      }
    }
    *out_k = min_k;
    *out_v = chosen_v;
    return 1;
  }
}

static inline int r16f32_pop_live_sparse(Radix16F32 *r, const uint32_t *stamp,
                                         const uint32_t *d_bits, uint32_t gen,
                                         uint32_t *out_k, uint32_t *out_v) {
  while (r->b0.len > 0u) {
    uint64_t e = r->b0.e[--r->b0.len];
    uint32_t ek = (uint32_t)(e >> 32);
    uint32_t ev = (uint32_t)e;
    if (stamp[ev] == gen && ek == d_bits[ev]) {
      *out_k = ek;
      *out_v = ev;
      return 1;
    }
  }
  for (;;) {
    int bidx = r16f32_pop_bkt(r);
    if (bidx < 0)
      return 0;
    CompactBkt *bk = &r->bkt[bidx];
    uint32_t len = bk->len;
    if (len == 0u)
      continue;
    if (len == 1u) {
      uint64_t e = bk->e[0];
      bk->len = 0u;
      uint32_t ek = (uint32_t)(e >> 32);
      uint32_t ev = (uint32_t)e;
      if (stamp[ev] == gen && ek == d_bits[ev]) {
        r->last = ek;
        *out_k = ek;
        *out_v = ev;
        return 1;
      }
      continue;
    }
    uint64_t *pe = bk->e;
    uint32_t min_k = UINT32_MAX;
    uint32_t max_k = 0u;
    uint32_t min_idx = 0u;
    uint32_t live = 0u;
    uint32_t i = 0u;
    while (i + 2u <= len) {
      uint64_t e0 = pe[i];
      uint64_t e1 = pe[i + 1u];
      uint32_t k0 = (uint32_t)(e0 >> 32);
      uint32_t k1 = (uint32_t)(e1 >> 32);
      uint32_t v0 = (uint32_t)e0;
      uint32_t v1 = (uint32_t)e1;
      if (stamp[v0] == gen && k0 == d_bits[v0]) {
        pe[live] = e0;
        if (k0 < min_k) {
          min_k = k0;
          min_idx = live;
        }
        if (k0 > max_k)
          max_k = k0;
        live++;
      }
      if (stamp[v1] == gen && k1 == d_bits[v1]) {
        pe[live] = e1;
        if (k1 < min_k) {
          min_k = k1;
          min_idx = live;
        }
        if (k1 > max_k)
          max_k = k1;
        live++;
      }
      i += 2u;
    }
    while (i < len) {
      uint64_t e = pe[i];
      uint32_t ek = (uint32_t)(e >> 32);
      uint32_t ev = (uint32_t)e;
      if (stamp[ev] == gen && ek == d_bits[ev]) {
        pe[live] = e;
        if (ek < min_k) {
          min_k = ek;
          min_idx = live;
        }
        if (ek > max_k)
          max_k = ek;
        live++;
      }
      i++;
    }
    bk->len = 0u;
    if (live == 0u)
      continue;
    r->last = min_k;
    uint32_t chosen_v = (uint32_t)pe[min_idx];
    if (live > 1u) {
      uint32_t rem = live - 1u;
      pe[min_idx] = pe[rem];
      if (min_k == max_k) {
        if (r->b0.len + rem > r->b0.cap)
          cbkt_grow(&r->b0, r->b0.len + rem);
        memcpy(r->b0.e + r->b0.len, pe, sizeof(uint64_t) * (size_t)rem);
        r->b0.len += rem;
      } else {
        for (uint32_t j = 0; j < rem; j++) {
          uint64_t e = pe[j];
          r16f32_push(r, (uint32_t)(e >> 32), (uint32_t)e);
        }
      }
    }
    *out_k = min_k;
    *out_v = chosen_v;
    return 1;
  }
}

// ---- Self-contained 32-bit CompactDial2 (zero bucket_q, 64-bit SWAR) ------

typedef struct {
  uint32_t *bucket_head;
  uint64_t *occ0;
  uint64_t *pushes;
  uint64_t occ1[256];
  uint64_t occ2[4];
  uint64_t cur_q;
  uint32_t ring_cap;
  uint32_t ring_size;
  uint32_t ring_mask;
  uint32_t occ0_words;
  uint32_t occ1_words;
  uint32_t push_cap;
  uint32_t push_cnt;
  uint32_t free_head;
  uint32_t live;
} CompactDial2;

static void cdial_cleanup(CompactDial2 *d) {
  for (uint32_t g2 = 0; g2 < 4u; g2++) {
    uint64_t m2 = d->occ2[g2];
    d->occ2[g2] = 0ull;
    while (m2 != 0ull) {
      uint32_t b2 = dmmsy_ctz64(m2);
      m2 &= m2 - 1u;
      uint32_t w1 = (g2 << 6) | b2;
      uint64_t m1 = d->occ1[w1];
      d->occ1[w1] = 0ull;
      while (m1 != 0ull) {
        uint32_t b1 = dmmsy_ctz64(m1);
        m1 &= m1 - 1u;
        uint32_t w0 = (w1 << 6) | b1;
        if (w0 < (d->ring_cap >> 6)) {
          uint64_t m0 = d->occ0[w0];
          d->occ0[w0] = 0ull;
          while (m0 != 0ull) {
            uint32_t b0 = dmmsy_ctz64(m0);
            m0 &= m0 - 1u;
            uint32_t slot = (w0 << 6) | b0;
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

static void cdial_prepare(CompactDial2 *d, uint32_t ring_size,
                          uint32_t init_res) {
  assert(ring_size >= BP_COMPACT_MIN_RING &&
         (ring_size & (ring_size - 1u)) == 0u);
  if (d->live != 0u || (d->occ2[0] | d->occ2[1] | d->occ2[2] | d->occ2[3]) != 0)
    cdial_cleanup(d);

  if (d->ring_cap < ring_size) {
    uint32_t old_cap = d->ring_cap;
    uint32_t old_w0 = old_cap >> 6;
    uint32_t new_w0 = ring_size >> 6;
    d->bucket_head = (uint32_t *)xrealloc(d->bucket_head,
                                          sizeof(uint32_t) * (size_t)ring_size);
    memset(d->bucket_head + old_cap, 0,
           sizeof(uint32_t) * (size_t)(ring_size - old_cap));
    d->occ0 = (uint64_t *)xrealloc(d->occ0, sizeof(uint64_t) * (size_t)new_w0);
    memset(d->occ0 + old_w0, 0, sizeof(uint64_t) * (size_t)(new_w0 - old_w0));
    d->ring_cap = ring_size;
  }

  uint32_t want = (init_res < 256u) ? 256u : init_res;
  if (d->push_cap < want) {
    d->push_cap = want;
    d->pushes =
        (uint64_t *)xrealloc(d->pushes, sizeof(uint64_t) * ((size_t)want + 1u));
  }
  d->ring_size = ring_size;
  d->ring_mask = ring_size - 1u;
  d->occ0_words = ring_size >> 6;
  d->occ1_words = (d->occ0_words + 63u) >> 6;
  d->push_cnt = 1u;
  d->free_head = 0u;
  d->live = 0u;
}

static BPATH_COLD_NOINLINE void cdial_grow(CompactDial2 *d) {
  uint32_t ncap = d->push_cap ? d->push_cap * 2u : 4096u;
  d->push_cap = ncap;
  d->pushes =
      (uint64_t *)xrealloc(d->pushes, sizeof(uint64_t) * ((size_t)ncap + 1u));
}

static void cdial_free(CompactDial2 *d) {
  free(d->bucket_head);
  free(d->occ0);
  free(d->pushes);
  memset(d, 0, sizeof(*d));
}

static inline void cdial_push(CompactDial2 *d, uint32_t v, uint64_t q) {
  uint32_t b = (uint32_t)(q & (uint64_t)d->ring_mask);
  uint32_t prev = d->bucket_head[b];
  uint64_t packed = ((uint64_t)prev << 32) | (uint64_t)v;
  uint32_t idx;
  if (d->free_head != 0u) {
    idx = d->free_head;
    d->free_head = (uint32_t)(d->pushes[idx] >> 32);
    d->pushes[idx] = packed;
  } else {
    if (d->push_cnt >= d->push_cap)
      cdial_grow(d);
    idx = d->push_cnt++;
    d->pushes[idx] = packed;
  }
  if (prev == 0u) {
    uint32_t w0 = b >> 6;
    d->occ0[w0] |= (UINT64_C(1) << (b & 63u));
    uint32_t w1 = w0 >> 6;
    d->occ1[w1] |= (UINT64_C(1) << (w0 & 63u));
    d->occ2[w1 >> 6] |= (UINT64_C(1) << (w1 & 63u));
  }
  d->bucket_head[b] = idx;
  d->live++;
}

static inline uint32_t cdial_pop(CompactDial2 *d, uint32_t b) {
  uint32_t p = d->bucket_head[b];
  if (p == 0u)
    return UINT32_MAX;
  uint64_t ent = d->pushes[p];
  d->bucket_head[b] = (uint32_t)(ent >> 32);
  d->pushes[p] = ((uint64_t)d->free_head << 32);
  d->free_head = p;
  d->live--;
  return (uint32_t)ent;
}

static inline void cdial_clear_slot(CompactDial2 *d, uint32_t b) {
  uint32_t w0 = b >> 6;
  uint64_t m0 = d->occ0[w0] & ~(UINT64_C(1) << (b & 63u));
  d->occ0[w0] = m0;
  if (m0 == 0ull) {
    uint32_t w1 = w0 >> 6;
    uint64_t m1 = d->occ1[w1] & ~(UINT64_C(1) << (w0 & 63u));
    d->occ1[w1] = m1;
    if (m1 == 0ull)
      d->occ2[w1 >> 6] &= ~(UINT64_C(1) << (w1 & 63u));
  }
}

static inline uint64_t cdial_next_q(const CompactDial2 *d, uint32_t b,
                                    uint64_t cur) {
  if (d->live == 0u)
    return UINT64_MAX;
  uint32_t bit = b & 63u;
  uint32_t w0 = b >> 6;
  uint64_t rem0 =
      (bit < 63u) ? (d->occ0[w0] & (~UINT64_C(0) << (bit + 1u))) : 0ull;
  if (rem0 != 0ull) {
    uint32_t nb = (w0 << 6) | dmmsy_ctz64(rem0);
    return cur + (uint64_t)((nb - b) & d->ring_mask);
  }
  if (d->occ1_words == 1u) {
    uint64_t o1 = d->occ1[0];
    if (o1 == 0ull)
      return UINT64_MAX;
    uint64_t hi = (w0 < 63u) ? (o1 & (~UINT64_C(0) << (w0 + 1u))) : 0ull;
    uint32_t nw0 = dmmsy_ctz64(hi ? hi : o1);
    uint32_t nb = (nw0 << 6) | dmmsy_ctz64(d->occ0[nw0]);
    return cur + (uint64_t)((nb - b) & d->ring_mask);
  }
  uint32_t w1 = w0 >> 6;
  uint32_t b1 = w0 & 63u;
  uint64_t rem1 =
      (b1 < 63u) ? (d->occ1[w1] & (~UINT64_C(0) << (b1 + 1u))) : 0ull;
  if (rem1 != 0ull) {
    uint32_t wi = (w1 << 6) | dmmsy_ctz64(rem1);
    uint32_t nb = (wi << 6) | dmmsy_ctz64(d->occ0[wi]);
    return cur + (uint64_t)((nb - b) & d->ring_mask);
  }
  uint32_t g2 = w1 >> 6;
  uint32_t b2 = w1 & 63u;
  uint64_t rem2 =
      (b2 < 63u) ? (d->occ2[g2] & (~UINT64_C(0) << (b2 + 1u))) : 0ull;
  uint32_t tw1 = 0u;
  if (rem2 != 0ull) {
    tw1 = (g2 << 6) | dmmsy_ctz64(rem2);
  } else {
    int found = 0;
    for (uint32_t step = 1u; step <= 4u; step++) {
      uint32_t ng = (g2 + step) & 3u;
      if (d->occ2[ng] != 0ull) {
        tw1 = (ng << 6) | dmmsy_ctz64(d->occ2[ng]);
        found = 1;
        break;
      }
    }
    if (!found)
      return UINT64_MAX;
  }
  uint64_t s1 = d->occ1[tw1];
  if (s1 == 0ull)
    return UINT64_MAX;
  uint32_t wi = (tw1 << 6) | dmmsy_ctz64(s1);
  uint32_t nb = (wi << 6) | dmmsy_ctz64(d->occ0[wi]);
  return cur + (uint64_t)((nb - b) & d->ring_mask);
}

// ---- CompactGraph Construction --------------------------------------------

static bpath_status compact_build_from_parts(uint32_t n, uint32_t *offset,
                                             const uint32_t *dst_v,
                                             const float *weights, uint32_t m,
                                             bpath_compact_graph *out) {
  float max_w = 0.0f;
  int all_int = 1;
  for (uint32_t i = 0; i < m; i++) {
    if (dst_v[i] >= n)
      return BPATH_ERR_BAD_TARGET;
    float w = weights[i];
    if (!isfinite(w) || w < 0.0f)
      return BPATH_ERR_INVALID_WEIGHT;
    if (w > max_w)
      max_w = w;
    if (all_int && !c_is_exact_int_f32(w))
      all_int = 0;
  }

  int int_packed = all_int && (max_w <= BP_COMPACT_MAX_EXACT_F32_INT);
  uint64_t *arcs = (uint64_t *)xmalloc(sizeof(uint64_t) * (size_t)(m ? m : 1u));
  if (int_packed) {
    for (uint32_t i = 0; i < m; i++)
      arcs[i] = ((uint64_t)(uint32_t)weights[i] << 32) | (uint64_t)dst_v[i];
  } else {
    for (uint32_t i = 0; i < m; i++)
      arcs[i] =
          ((uint64_t)c_f32_to_bits(weights[i]) << 32) | (uint64_t)dst_v[i];
  }

  uint32_t ring = int_packed ? c_ring_size_for(max_w) : 0u;

  out->offset = offset;
  out->arcs = arcs;
  out->n = n;
  out->m = m;
  out->max_w = max_w;
  out->dial_ring_size = ring;
  out->all_int = (uint8_t)all_int;
  out->int_packed = (uint8_t)int_packed;
  out->dial_ring_ok = (uint8_t)(ring != 0u);
  return BPATH_OK;
}

bpath_status bpath_compact_graph_from_csr(const bpath_graph *g,
                                          bpath_compact_graph *out) {
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (out == NULL)
    return BPATH_ERR_NULL_OUT;
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");
  memset(out, 0, sizeof(*out));
  if ((uint64_t)g->n >= (uint64_t)UINT32_MAX ||
      (uint64_t)g->m >= (uint64_t)UINT32_MAX)
    return BPATH_ERR_BAD_ARG;

  uint32_t n = (uint32_t)g->n;
  uint32_t m = (uint32_t)g->m;
  uint32_t *offset = (uint32_t *)xmalloc(sizeof(uint32_t) * ((size_t)n + 1u));
  for (uint32_t i = 0; i <= n; i++)
    offset[i] = (uint32_t)g->offset[i];

  uint32_t *dst_v =
      (uint32_t *)xmalloc(sizeof(uint32_t) * (size_t)(m ? m : 1u));
  float *weights = (float *)xmalloc(sizeof(float) * (size_t)(m ? m : 1u));
  for (uint32_t i = 0; i < m; i++) {
    dst_v[i] = (uint32_t)g->edges[i].v;
    weights[i] = (float)g->edges[i].w;
  }

  bpath_status st = compact_build_from_parts(n, offset, dst_v, weights, m, out);
  free(dst_v);
  free(weights);
  if (st != BPATH_OK) {
    free(offset);
    memset(out, 0, sizeof(*out));
  }
  return st;
}

bpath_status bpath_compact_graph_from_arcs(uint32_t n, const uint32_t *src_u,
                                           const uint32_t *dst_v,
                                           const float *weights, uint32_t m,
                                           bpath_compact_graph *out) {
  if (out == NULL)
    return BPATH_ERR_NULL_OUT;
  memset(out, 0, sizeof(*out));
  if (n == UINT32_MAX || m == UINT32_MAX)
    return BPATH_ERR_BAD_ARG;
  if (m > 0u && (src_u == NULL || dst_v == NULL || weights == NULL))
    return BPATH_ERR_BAD_ARG;

  uint32_t *deg = (uint32_t *)xcalloc((size_t)(n ? n : 1u), sizeof(uint32_t));
  for (uint32_t i = 0; i < m; i++) {
    if (src_u[i] >= n || dst_v[i] >= n) {
      free(deg);
      return BPATH_ERR_BAD_SOURCE;
    }
    if (!isfinite(weights[i]) || weights[i] < 0.0f) {
      free(deg);
      return BPATH_ERR_INVALID_WEIGHT;
    }
    deg[src_u[i]]++;
  }

  uint32_t *offset = (uint32_t *)xmalloc(sizeof(uint32_t) * ((size_t)n + 1u));
  offset[0] = 0u;
  uint32_t acc = 0u;
  for (uint32_t u = 0; u < n; u++) {
    acc += deg[u];
    offset[u + 1u] = acc;
  }
  free(deg);

  uint32_t *cursor =
      (uint32_t *)xmalloc(sizeof(uint32_t) * (size_t)(n ? n : 1u));
  if (n > 0u)
    memcpy(cursor, offset, sizeof(uint32_t) * (size_t)n);
  uint32_t *ord_v =
      (uint32_t *)xmalloc(sizeof(uint32_t) * (size_t)(m ? m : 1u));
  float *ord_w = (float *)xmalloc(sizeof(float) * (size_t)(m ? m : 1u));
  for (uint32_t i = 0; i < m; i++) {
    uint32_t pos = cursor[src_u[i]]++;
    ord_v[pos] = dst_v[i];
    ord_w[pos] = weights[i];
  }
  free(cursor);

  bpath_status st = compact_build_from_parts(n, offset, ord_v, ord_w, m, out);
  free(ord_v);
  free(ord_w);
  if (st != BPATH_OK) {
    free(offset);
    memset(out, 0, sizeof(*out));
  }
  return st;
}

void bpath_compact_graph_free(bpath_compact_graph *g) {
  if (g == NULL)
    return;
  free(g->offset);
  free(g->arcs);
  memset(g, 0, sizeof(*g));
}

size_t bpath_compact_graph_memory_bytes(const bpath_compact_graph *g) {
  if (g == NULL)
    return 0u;
  return ((size_t)g->n + 1u) * sizeof(uint32_t) +
         (size_t)g->m * sizeof(uint64_t);
}

// ---- CompactWorkspace -----------------------------------------------------

struct bpath_compact_workspace {
  uint32_t *seed_stamp;
  uint32_t *sp_stamp;
  uint32_t *sp_d_bits;
  uint32_t *sp_pr;
  uint32_t *sp_root;
  uint32_t *dist_u32;
  CompactDial2 dial2;
  Radix16F32 radix16;
  uint32_t seed_cap;
  uint32_t seed_gen;
  uint32_t sp_cap;
  uint32_t sp_root_cap;
  uint32_t sp_gen;
  uint32_t sp_single_root;
  uint32_t dist_u32_cap;
  uint8_t sp_int_mode;
  uint8_t sp_has_single_root;
};

bpath_compact_workspace *bpath_compact_workspace_create(void) {
  return (bpath_compact_workspace *)xcalloc(1, sizeof(bpath_compact_workspace));
}

void bpath_compact_workspace_destroy(bpath_compact_workspace *ws) {
  if (ws == NULL)
    return;
  free(ws->seed_stamp);
  free(ws->sp_stamp);
  free(ws->sp_d_bits);
  free(ws->sp_pr);
  free(ws->sp_root);
  free(ws->dist_u32);
  cdial_free(&ws->dial2);
  r16f32_free(&ws->radix16);
  free(ws);
}

static uint32_t cws_seed_next(bpath_compact_workspace *ws, uint32_t n) {
  if (ws->seed_cap < n) {
    uint32_t alloc_n = n ? n : 1u;
    free(ws->seed_stamp);
    ws->seed_stamp = (uint32_t *)xcalloc((size_t)alloc_n, sizeof(uint32_t));
    ws->seed_cap = alloc_n;
    ws->seed_gen = 0u;
  }
  ws->seed_gen++;
  if (ws->seed_gen == 0u) {
    memset(ws->seed_stamp, 0, sizeof(uint32_t) * (size_t)ws->seed_cap);
    ws->seed_gen = 1u;
  }
  return ws->seed_gen;
}

static uint32_t cws_sp_next(bpath_compact_workspace *ws, uint32_t n,
                            int int_mode, int has_single_root,
                            uint32_t single_root) {
  if (ws->sp_cap < n) {
    uint32_t alloc_n = n ? n : 1u;
    free(ws->sp_stamp);
    free(ws->sp_d_bits);
    free(ws->sp_pr);
    ws->sp_stamp = (uint32_t *)xcalloc((size_t)alloc_n, sizeof(uint32_t));
    ws->sp_d_bits = (uint32_t *)xmalloc(sizeof(uint32_t) * (size_t)alloc_n);
    ws->sp_pr = (uint32_t *)xmalloc(sizeof(uint32_t) * (size_t)alloc_n);
    ws->sp_cap = alloc_n;
    ws->sp_gen = 0u;
  }
  if (!has_single_root && ws->sp_root_cap < n) {
    uint32_t alloc_n = n ? n : 1u;
    ws->sp_root =
        (uint32_t *)xrealloc(ws->sp_root, sizeof(uint32_t) * (size_t)alloc_n);
    ws->sp_root_cap = alloc_n;
  }
  ws->sp_int_mode = (uint8_t)int_mode;
  ws->sp_has_single_root = (uint8_t)has_single_root;
  ws->sp_single_root = single_root;
  ws->sp_gen++;
  if (ws->sp_gen == 0u) {
    memset(ws->sp_stamp, 0, sizeof(uint32_t) * (size_t)ws->sp_cap);
    ws->sp_gen = 1u;
  }
  return ws->sp_gen;
}

int bpath_compact_sparse_node(const bpath_compact_workspace *ws, uint32_t v,
                              float *d_out, uint32_t *pr_out,
                              uint32_t *root_out) {
  if (ws == NULL || ws->sp_gen == 0u || v >= ws->sp_cap)
    return 0;
  if (ws->sp_stamp[v] != ws->sp_gen)
    return 0;
  if (d_out != NULL) {
    uint32_t raw = ws->sp_d_bits[v];
    *d_out = ws->sp_int_mode ? (float)raw : c_bits_to_f32(raw);
  }
  if (pr_out != NULL)
    *pr_out = ws->sp_pr[v];
  if (root_out != NULL)
    *root_out = ws->sp_has_single_root ? ws->sp_single_root : ws->sp_root[v];
  return 1;
}

static bpath_status c_validate_seeds(bpath_compact_workspace *ws, uint32_t n,
                                     const uint32_t *seeds,
                                     uint32_t len_seeds) {
  if (len_seeds == 0u)
    return BPATH_ERR_NO_SEEDS;
  if (seeds == NULL)
    return BPATH_ERR_NULL_SEEDS;
  if (len_seeds == 1u) {
    if (seeds[0] >= n)
      return BPATH_ERR_BAD_SOURCE;
    return BPATH_OK;
  }
  uint32_t sgen = cws_seed_next(ws, n);
  for (uint32_t i = 0; i < len_seeds; i++) {
    uint32_t s = seeds[i];
    if (s >= n)
      return BPATH_ERR_BAD_SOURCE;
    if (ws->seed_stamp[s] == sgen)
      return BPATH_ERR_DUPLICATE_SEEDS;
    ws->seed_stamp[s] = sgen;
  }
  return BPATH_OK;
}

// ---- SIMD u32 -> float write-out ------------------------------------------

#if BPATH_HAVE_X86_TARGET_ATTR
static BPATH_TARGET_AVX512 void
c_write_u32_to_f32_avx512(const uint32_t *src, float *dst, uint32_t n) {
  __m256i unreach = _mm256_set1_epi32(-1);
  __m256 inf = _mm256_set1_ps((float)INFINITY);
  uint32_t i = 0u;
  while (i + 8u <= n) {
    __m256i v = _mm256_loadu_si256((const __m256i *)(const void *)(src + i));
    __mmask8 reach = _mm256_cmpneq_epi32_mask(v, unreach);
    __m256 out = _mm256_mask_cvtepi32_ps(inf, reach, v);
    _mm256_storeu_ps(dst + i, out);
    i += 8u;
  }
  while (i < n) {
    uint32_t d = src[i];
    dst[i] = (d == UINT32_MAX) ? (float)INFINITY : (float)d;
    i++;
  }
}

static BPATH_TARGET_AVX2 void c_write_u32_to_f32_avx2(const uint32_t *src,
                                                      float *dst, uint32_t n) {
  __m256i unreach = _mm256_set1_epi32(-1);
  __m256 inf = _mm256_set1_ps((float)INFINITY);
  uint32_t i = 0u;
  while (i + 8u <= n) {
    __m256i v = _mm256_loadu_si256((const __m256i *)(const void *)(src + i));
    __m256i eq = _mm256_cmpeq_epi32(v, unreach);
    __m256 cvt = _mm256_cvtepi32_ps(v);
    __m256 out = _mm256_blendv_ps(cvt, inf, _mm256_castsi256_ps(eq));
    _mm256_storeu_ps(dst + i, out);
    i += 8u;
  }
  while (i < n) {
    uint32_t d = src[i];
    dst[i] = (d == UINT32_MAX) ? (float)INFINITY : (float)d;
    i++;
  }
}
#endif

static void c_write_u32_to_f32_base(const uint32_t *src, float *dst,
                                    uint32_t n) {
  uint32_t i = 0u;
#if BPATH_HAVE_X86_SIMD
  __m128i unreach = _mm_set1_epi32(-1);
  __m128 inf = _mm_set1_ps((float)INFINITY);
  while (i + 4u <= n) {
    __m128i v = _mm_loadu_si128((const __m128i *)(const void *)(src + i));
    __m128i eq = _mm_cmpeq_epi32(v, unreach);
    __m128 cvt = _mm_cvtepi32_ps(v);
    __m128 eq_ps = _mm_castsi128_ps(eq);
    __m128 out = _mm_or_ps(_mm_andnot_ps(eq_ps, cvt), _mm_and_ps(eq_ps, inf));
    _mm_storeu_ps(dst + i, out);
    i += 4u;
  }
#elif BPATH_HAVE_NEON
  uint32x4_t unreach = vdupq_n_u32(UINT32_MAX);
  float32x4_t inf = vdupq_n_f32((float)INFINITY);
  while (i + 4u <= n) {
    uint32x4_t v = vld1q_u32(src + i);
    uint32x4_t eq = vceqq_u32(v, unreach);
    float32x4_t cvt = vcvtq_f32_u32(v);
    vst1q_f32(dst + i, vbslq_f32(eq, inf, cvt));
    i += 4u;
  }
#endif
  while (i < n) {
    uint32_t d = src[i];
    dst[i] = (d == UINT32_MAX) ? (float)INFINITY : (float)d;
    i++;
  }
}

// ---- Dense Compact Solvers (Dial2 u32 + Radix16F32) -----------------------

static inline uint32_t solve_compact_dial_core(bpath_compact_workspace *ws,
                                               const bpath_compact_graph *g,
                                               const uint32_t *seeds,
                                               uint32_t len_seeds,
                                               uint32_t *pr_out, int has_pr,
                                               uint64_t *out_last_q) {
  const uint32_t n = g->n;
  if (ws->dist_u32_cap < n) {
    ws->dist_u32 =
        (uint32_t *)xrealloc(ws->dist_u32, sizeof(uint32_t) * (size_t)n);
    ws->dist_u32_cap = n;
  }
  uint32_t *dist = ws->dist_u32;
  memset(dist, 0xFF, sizeof(uint32_t) * (size_t)n);

  uint32_t init_res = n;
  if (init_res < 4096u)
    init_res = 4096u;
  if (init_res > (1u << 18))
    init_res = (1u << 18);
  cdial_prepare(&ws->dial2, g->dial_ring_size, init_res);
  CompactDial2 *dial = &ws->dial2;
  dial->cur_q = 0ull;
  for (uint32_t i = 0; i < len_seeds; i++) {
    dist[seeds[i]] = 0u;
    cdial_push(dial, seeds[i], 0ull);
  }

  const uint32_t *offset = g->offset;
  const uint64_t *arcs = g->arcs;
  const uint32_t mask = dial->ring_mask;
  uint32_t settled = 0u;
  uint64_t cur_q = 0ull;

  for (;;) {
    uint32_t slot = (uint32_t)(cur_q & (uint64_t)mask);
    uint32_t du = (uint32_t)cur_q;
    for (;;) {
      uint32_t u = cdial_pop(dial, slot);
      if (u == UINT32_MAX)
        break;
      if (dist[u] != du)
        continue;
      settled++;
      uint32_t ei = offset[u];
      uint32_t e_end = offset[u + 1u];
      while (ei + 4u <= e_end) {
        uint64_t a0 = arcs[ei];
        uint64_t a1 = arcs[ei + 1u];
        uint64_t a2 = arcs[ei + 2u];
        uint64_t a3 = arcs[ei + 3u];
        {
          uint32_t v = (uint32_t)a0;
          uint32_t nd = du + (uint32_t)(a0 >> 32);
          if (nd < dist[v]) {
            dist[v] = nd;
            if (has_pr)
              pr_out[v] = u;
            cdial_push(dial, v, (uint64_t)nd);
          }
        }
        {
          uint32_t v = (uint32_t)a1;
          uint32_t nd = du + (uint32_t)(a1 >> 32);
          if (nd < dist[v]) {
            dist[v] = nd;
            if (has_pr)
              pr_out[v] = u;
            cdial_push(dial, v, (uint64_t)nd);
          }
        }
        {
          uint32_t v = (uint32_t)a2;
          uint32_t nd = du + (uint32_t)(a2 >> 32);
          if (nd < dist[v]) {
            dist[v] = nd;
            if (has_pr)
              pr_out[v] = u;
            cdial_push(dial, v, (uint64_t)nd);
          }
        }
        {
          uint32_t v = (uint32_t)a3;
          uint32_t nd = du + (uint32_t)(a3 >> 32);
          if (nd < dist[v]) {
            dist[v] = nd;
            if (has_pr)
              pr_out[v] = u;
            cdial_push(dial, v, (uint64_t)nd);
          }
        }
        ei += 4u;
      }
      while (ei < e_end) {
        uint64_t a = arcs[ei];
        uint32_t v = (uint32_t)a;
        uint32_t nd = du + (uint32_t)(a >> 32);
        if (nd < dist[v]) {
          dist[v] = nd;
          if (has_pr)
            pr_out[v] = u;
          cdial_push(dial, v, (uint64_t)nd);
        }
        ei++;
      }
    }
    cdial_clear_slot(dial, slot);
    uint64_t nq = cdial_next_q(dial, slot, cur_q);
    if (nq == UINT64_MAX)
      break;
    cur_q = nq;
    dial->cur_q = nq;
  }

  *out_last_q = cur_q;
  return settled;
}

static inline uint32_t
solve_compact_r16_core(bpath_compact_workspace *ws,
                       const bpath_compact_graph *g, const uint32_t *seeds,
                       uint32_t len_seeds, float *dist_out, uint32_t *pr_out,
                       int has_pr, double *out_boundary) {
  const uint32_t n = g->n;
  for (uint32_t i = 0; i < n; i++)
    dist_out[i] = (float)INFINITY;
  Radix16F32 *r = &ws->radix16;
  r16f32_clear(r, 0u);
  for (uint32_t i = 0; i < len_seeds; i++) {
    dist_out[seeds[i]] = 0.0f;
    r16f32_push(r, 0u, seeds[i]);
  }

  const uint32_t *offset = g->offset;
  const uint64_t *arcs = g->arcs;
  const int int_packed = (int)g->int_packed;
  uint32_t settled = 0u;
  double boundary = 0.0;
  uint32_t cur_k = 0u;
  uint32_t u = 0u;

  while (r16f32_pop_live_dense(r, dist_out, &cur_k, &u)) {
    settled++;
    float du = c_bits_to_f32(cur_k);
    boundary = (double)du;

    uint32_t ei = offset[u];
    uint32_t e_end = offset[u + 1u];
    if (!int_packed) {
      while (ei + 4u <= e_end) {
        uint64_t a0 = arcs[ei];
        uint64_t a1 = arcs[ei + 1u];
        uint64_t a2 = arcs[ei + 2u];
        uint64_t a3 = arcs[ei + 3u];
        {
          uint32_t v = (uint32_t)a0;
          float nd = du + c_bits_to_f32((uint32_t)(a0 >> 32));
          if (nd < dist_out[v]) {
            dist_out[v] = nd;
            if (has_pr)
              pr_out[v] = u;
            uint32_t nk = c_f32_to_bits(nd);
            r16f32_push(r, (nk < cur_k) ? cur_k : nk, v);
          }
        }
        {
          uint32_t v = (uint32_t)a1;
          float nd = du + c_bits_to_f32((uint32_t)(a1 >> 32));
          if (nd < dist_out[v]) {
            dist_out[v] = nd;
            if (has_pr)
              pr_out[v] = u;
            uint32_t nk = c_f32_to_bits(nd);
            r16f32_push(r, (nk < cur_k) ? cur_k : nk, v);
          }
        }
        {
          uint32_t v = (uint32_t)a2;
          float nd = du + c_bits_to_f32((uint32_t)(a2 >> 32));
          if (nd < dist_out[v]) {
            dist_out[v] = nd;
            if (has_pr)
              pr_out[v] = u;
            uint32_t nk = c_f32_to_bits(nd);
            r16f32_push(r, (nk < cur_k) ? cur_k : nk, v);
          }
        }
        {
          uint32_t v = (uint32_t)a3;
          float nd = du + c_bits_to_f32((uint32_t)(a3 >> 32));
          if (nd < dist_out[v]) {
            dist_out[v] = nd;
            if (has_pr)
              pr_out[v] = u;
            uint32_t nk = c_f32_to_bits(nd);
            r16f32_push(r, (nk < cur_k) ? cur_k : nk, v);
          }
        }
        ei += 4u;
      }
    }
    while (ei < e_end) {
      uint64_t a = arcs[ei];
      uint32_t v = (uint32_t)a;
      uint32_t hi = (uint32_t)(a >> 32);
      float w = int_packed ? (float)hi : c_bits_to_f32(hi);
      float nd = du + w;
      if (nd < dist_out[v]) {
        dist_out[v] = nd;
        if (has_pr)
          pr_out[v] = u;
        uint32_t nk = c_f32_to_bits(nd);
        r16f32_push(r, (nk < cur_k) ? cur_k : nk, v);
      }
      ei++;
    }
  }
  *out_boundary = boundary;
  return settled;
}

#if BPATH_HAVE_X86_TARGET_ATTR
static BPATH_TARGET_AVX512 uint32_t solve_compact_dial_avx512(
    bpath_compact_workspace *ws, const bpath_compact_graph *g,
    const uint32_t *seeds, uint32_t len_seeds, float *dist_out,
    uint32_t *pr_out, uint64_t *out_last_q) {
  uint32_t s = (pr_out != NULL)
                   ? solve_compact_dial_core(ws, g, seeds, len_seeds, pr_out, 1,
                                             out_last_q)
                   : solve_compact_dial_core(ws, g, seeds, len_seeds, NULL, 0,
                                             out_last_q);
  c_write_u32_to_f32_avx512(ws->dist_u32, dist_out, g->n);
  return s;
}

static BPATH_TARGET_AVX2 uint32_t solve_compact_dial_avx2(
    bpath_compact_workspace *ws, const bpath_compact_graph *g,
    const uint32_t *seeds, uint32_t len_seeds, float *dist_out,
    uint32_t *pr_out, uint64_t *out_last_q) {
  uint32_t s = (pr_out != NULL)
                   ? solve_compact_dial_core(ws, g, seeds, len_seeds, pr_out, 1,
                                             out_last_q)
                   : solve_compact_dial_core(ws, g, seeds, len_seeds, NULL, 0,
                                             out_last_q);
  c_write_u32_to_f32_avx2(ws->dist_u32, dist_out, g->n);
  return s;
}

static BPATH_TARGET_AVX2 uint32_t solve_compact_r16_avx2(
    bpath_compact_workspace *ws, const bpath_compact_graph *g,
    const uint32_t *seeds, uint32_t len_seeds, float *dist_out,
    uint32_t *pr_out, double *out_boundary) {
  return (pr_out != NULL)
             ? solve_compact_r16_core(ws, g, seeds, len_seeds, dist_out, pr_out,
                                      1, out_boundary)
             : solve_compact_r16_core(ws, g, seeds, len_seeds, dist_out, NULL,
                                      0, out_boundary);
}
#endif

bpath_status bpath_solve_compact(bpath_compact_workspace *ws,
                                 const bpath_compact_graph *g,
                                 const uint32_t *seeds, uint32_t len_seeds,
                                 float *dist_out, uint32_t *pr_out,
                                 bpath_result *res_out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (dist_out == NULL)
    return BPATH_ERR_NULL_OUT;
  if (g->n == 0u)
    return BPATH_ERR_BAD_SOURCE;

  bpath_status vst = c_validate_seeds(ws, g->n, seeds, len_seeds);
  if (vst != BPATH_OK)
    return vst;

  if (pr_out != NULL)
    memset(pr_out, 0xFF, sizeof(uint32_t) * (size_t)g->n);

  uint8_t tier = bpath_max_supported_tier();
  if (g->int_packed && g->dial_ring_ok &&
      (uint64_t)g->n * (uint64_t)g->max_w < (uint64_t)INT32_MAX) {
    uint64_t last_q = 0ull;
    uint32_t settled = 0u;
#if BPATH_HAVE_X86_TARGET_ATTR
    if (tier == BPATH_K_AVX512) {
      settled = solve_compact_dial_avx512(ws, g, seeds, len_seeds, dist_out,
                                          pr_out, &last_q);
    } else if (tier == BPATH_K_AVX2) {
      settled = solve_compact_dial_avx2(ws, g, seeds, len_seeds, dist_out,
                                        pr_out, &last_q);
    } else
#endif
    {
      (void)tier;
      settled = (pr_out != NULL)
                    ? solve_compact_dial_core(ws, g, seeds, len_seeds, pr_out,
                                              1, &last_q)
                    : solve_compact_dial_core(ws, g, seeds, len_seeds, NULL, 0,
                                              &last_q);
      c_write_u32_to_f32_base(ws->dist_u32, dist_out, g->n);
    }
    if (res_out != NULL) {
      res_out->settled_count = (node_t)settled;
      res_out->boundary = (weight_t)last_q;
      res_out->executor_used = BPATH_EXEC_DIAL2;
      res_out->early_stopped = 0u;
    }
    return BPATH_OK;
  }

  double boundary = 0.0;
  uint32_t settled = 0u;
#if BPATH_HAVE_X86_TARGET_ATTR
  if (tier >= BPATH_K_AVX2) {
    settled = solve_compact_r16_avx2(ws, g, seeds, len_seeds, dist_out, pr_out,
                                     &boundary);
  } else
#endif
  {
    settled = (pr_out != NULL)
                  ? solve_compact_r16_core(ws, g, seeds, len_seeds, dist_out,
                                           pr_out, 1, &boundary)
                  : solve_compact_r16_core(ws, g, seeds, len_seeds, dist_out,
                                           NULL, 0, &boundary);
  }
  if (res_out != NULL) {
    res_out->settled_count = (node_t)settled;
    res_out->boundary = (weight_t)boundary;
    res_out->executor_used = BPATH_EXEC_RADIX16;
    res_out->early_stopped = 0u;
  }
  return BPATH_OK;
}

bpath_status bpath_sssp_compact(bpath_compact_workspace *ws,
                                const bpath_compact_graph *g, uint32_t src,
                                float *dist_out, uint32_t *pr_out,
                                bpath_result *res_out) {
  return bpath_solve_compact(ws, g, &src, 1u, dist_out, pr_out, res_out);
}

// ---- Sparse Compact Driving Distance / Voronoi ----------------------------

static inline bpath_status
dd_compact_dial_core(bpath_compact_workspace *ws, const bpath_compact_graph *g,
                     const uint32_t *seeds, uint32_t len_seeds, float budget,
                     uint32_t budget_u32, bpath_compact_entry *out_buf,
                     uint32_t out_cap, uint32_t *out_len, bpath_result *res_out,
                     int multi) {
  const uint32_t n = g->n;
  const uint32_t seed0 = seeds[0];
  uint32_t sp_gen = cws_sp_next(ws, n, 1, !multi, seed0);
  cdial_prepare(&ws->dial2, g->dial_ring_size, 4096u);

  uint32_t *stamp = ws->sp_stamp;
  uint32_t *d_u32 = ws->sp_d_bits;
  uint32_t *pr = ws->sp_pr;
  uint32_t *root = ws->sp_root;
  CompactDial2 *dial = &ws->dial2;
  dial->cur_q = 0ull;

  for (uint32_t i = 0; i < len_seeds; i++) {
    uint32_t s = seeds[i];
    stamp[s] = sp_gen;
    d_u32[s] = 0u;
    pr[s] = UINT32_MAX;
    if (multi)
      root[s] = s;
    cdial_push(dial, s, 0ull);
  }

  const uint32_t *offset = g->offset;
  const uint64_t *arcs = g->arcs;
  const uint32_t mask = dial->ring_mask;
  uint64_t cur_q = 0ull;
  uint32_t settled = 0u;
  uint32_t out_cnt = 0u;
  int overflow = 0;

  for (;;) {
    uint32_t slot = (uint32_t)(cur_q & (uint64_t)mask);
    uint32_t du = (uint32_t)cur_q;
    for (;;) {
      uint32_t u = cdial_pop(dial, slot);
      if (u == UINT32_MAX)
        break;
      if (d_u32[u] != du)
        continue;
      uint32_t u_root = multi ? root[u] : seed0;
      if (out_buf != NULL) {
        if (out_cnt < out_cap) {
          bpath_compact_entry *e = &out_buf[out_cnt++];
          e->v = u;
          e->pr = pr[u];
          e->root = u_root;
          e->d = (float)du;
        } else {
          overflow = 1;
        }
      }
      settled++;

      uint32_t ei = offset[u];
      uint32_t e_end = offset[u + 1u];
      while (ei < e_end) {
        uint64_t a = arcs[ei];
        uint32_t v = (uint32_t)a;
        uint32_t nd = du + (uint32_t)(a >> 32);
        if (nd <= budget_u32) {
          if (stamp[v] != sp_gen || nd < d_u32[v]) {
            stamp[v] = sp_gen;
            d_u32[v] = nd;
            pr[v] = u;
            if (multi)
              root[v] = u_root;
            cdial_push(dial, v, (uint64_t)nd);
          }
        }
        ei++;
      }
    }
    cdial_clear_slot(dial, slot);
    uint64_t nq = cdial_next_q(dial, slot, cur_q);
    if (nq == UINT64_MAX)
      break;
    cur_q = nq;
    dial->cur_q = nq;
  }

  if (out_len != NULL)
    *out_len = (out_buf != NULL) ? out_cnt : settled;
  if (res_out != NULL) {
    res_out->settled_count = (node_t)settled;
    res_out->boundary = (weight_t)budget;
    res_out->executor_used = BPATH_EXEC_DIAL2;
    res_out->early_stopped = 0u;
  }
  return overflow ? BPATH_ERR_TRUNCATED : BPATH_OK;
}

static inline bpath_status
dd_compact_r16_core(bpath_compact_workspace *ws, const bpath_compact_graph *g,
                    const uint32_t *seeds, uint32_t len_seeds, float budget,
                    bpath_compact_entry *out_buf, uint32_t out_cap,
                    uint32_t *out_len, bpath_result *res_out, int multi) {
  const uint32_t n = g->n;
  const uint32_t seed0 = seeds[0];
  const uint32_t budget_bits = c_f32_to_bits(budget);
  uint32_t sp_gen = cws_sp_next(ws, n, 0, !multi, seed0);

  uint32_t *stamp = ws->sp_stamp;
  uint32_t *d_bits = ws->sp_d_bits;
  uint32_t *pr = ws->sp_pr;
  uint32_t *root = ws->sp_root;
  Radix16F32 *r = &ws->radix16;
  r16f32_clear(r, 0u);

  for (uint32_t i = 0; i < len_seeds; i++) {
    uint32_t s = seeds[i];
    stamp[s] = sp_gen;
    d_bits[s] = 0u;
    pr[s] = UINT32_MAX;
    if (multi)
      root[s] = s;
    r16f32_push(r, 0u, s);
  }

  const uint32_t *offset = g->offset;
  const uint64_t *arcs = g->arcs;
  const int int_packed = (int)g->int_packed;
  uint32_t settled = 0u;
  uint32_t out_cnt = 0u;
  int overflow = 0;
  uint32_t cur_k = 0u;
  uint32_t u = 0u;

  while (r16f32_pop_live_sparse(r, stamp, d_bits, sp_gen, &cur_k, &u)) {
    float du = c_bits_to_f32(cur_k);
    uint32_t u_root = multi ? root[u] : seed0;
    if (out_buf != NULL) {
      if (out_cnt < out_cap) {
        bpath_compact_entry *e = &out_buf[out_cnt++];
        e->v = u;
        e->pr = pr[u];
        e->root = u_root;
        e->d = du;
      } else {
        overflow = 1;
      }
    }
    settled++;

    uint32_t ei = offset[u];
    uint32_t e_end = offset[u + 1u];
    while (ei < e_end) {
      uint64_t a = arcs[ei];
      uint32_t v = (uint32_t)a;
      uint32_t hi = (uint32_t)(a >> 32);
      float w = int_packed ? (float)hi : c_bits_to_f32(hi);
      uint32_t nd_bits = c_f32_to_bits(du + w);
      if (nd_bits <= budget_bits) {
        if (stamp[v] != sp_gen || nd_bits < d_bits[v]) {
          stamp[v] = sp_gen;
          d_bits[v] = nd_bits;
          pr[v] = u;
          if (multi)
            root[v] = u_root;
          r16f32_push(r, (nd_bits < cur_k) ? cur_k : nd_bits, v);
        }
      }
      ei++;
    }
  }

  if (out_len != NULL)
    *out_len = (out_buf != NULL) ? out_cnt : settled;
  if (res_out != NULL) {
    res_out->settled_count = (node_t)settled;
    res_out->boundary = (weight_t)budget;
    res_out->executor_used = BPATH_EXEC_RADIX16;
    res_out->early_stopped = 0u;
  }
  return overflow ? BPATH_ERR_TRUNCATED : BPATH_OK;
}

#if BPATH_HAVE_X86_TARGET_ATTR
static BPATH_TARGET_AVX2 bpath_status dd_compact_dial_avx2(
    bpath_compact_workspace *ws, const bpath_compact_graph *g,
    const uint32_t *seeds, uint32_t len_seeds, float budget,
    uint32_t budget_u32, bpath_compact_entry *out_buf, uint32_t out_cap,
    uint32_t *out_len, bpath_result *res_out) {
  return (len_seeds == 1u)
             ? dd_compact_dial_core(ws, g, seeds, len_seeds, budget, budget_u32,
                                    out_buf, out_cap, out_len, res_out, 0)
             : dd_compact_dial_core(ws, g, seeds, len_seeds, budget, budget_u32,
                                    out_buf, out_cap, out_len, res_out, 1);
}

static BPATH_TARGET_AVX2 bpath_status
dd_compact_r16_avx2(bpath_compact_workspace *ws, const bpath_compact_graph *g,
                    const uint32_t *seeds, uint32_t len_seeds, float budget,
                    bpath_compact_entry *out_buf, uint32_t out_cap,
                    uint32_t *out_len, bpath_result *res_out) {
  return (len_seeds == 1u)
             ? dd_compact_r16_core(ws, g, seeds, len_seeds, budget, out_buf,
                                   out_cap, out_len, res_out, 0)
             : dd_compact_r16_core(ws, g, seeds, len_seeds, budget, out_buf,
                                   out_cap, out_len, res_out, 1);
}
#endif

bpath_status bpath_driving_distance_compact(bpath_compact_workspace *ws,
                                            const bpath_compact_graph *g,
                                            const uint32_t *seeds,
                                            uint32_t len_seeds, float budget,
                                            bpath_compact_entry *out_buf,
                                            uint32_t out_cap, uint32_t *out_len,
                                            bpath_result *res_out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (out_buf == NULL && out_cap > 0u)
    return BPATH_ERR_NULL_OUT;
  if (isnan(budget))
    return BPATH_ERR_BAD_BUDGET;
  if (g->n == 0u)
    return BPATH_ERR_BAD_SOURCE;

  bpath_status vst = c_validate_seeds(ws, g->n, seeds, len_seeds);
  if (vst != BPATH_OK)
    return vst;

  int use_dial =
      g->int_packed && g->dial_ring_ok &&
      (!isfinite(budget) || budget <= BP_COMPACT_MAX_EXACT_F32_INT) &&
      ((uint64_t)g->n * (uint64_t)g->max_w < (uint64_t)INT32_MAX);

  if (budget < 0.0f) {
    (void)cws_sp_next(ws, g->n, use_dial, 0, 0u);
    if (out_len != NULL)
      *out_len = 0u;
    if (res_out != NULL) {
      res_out->settled_count = 0u;
      res_out->boundary = (weight_t)budget;
      res_out->executor_used = use_dial ? BPATH_EXEC_DIAL2 : BPATH_EXEC_RADIX16;
      res_out->early_stopped = 0u;
    }
    return BPATH_OK;
  }

  uint8_t tier = bpath_max_supported_tier();
  if (use_dial) {
    uint32_t budget_u32 = isfinite(budget) ? (uint32_t)budget : UINT32_MAX;
#if BPATH_HAVE_X86_TARGET_ATTR
    if (tier >= BPATH_K_AVX2)
      return dd_compact_dial_avx2(ws, g, seeds, len_seeds, budget, budget_u32,
                                  out_buf, out_cap, out_len, res_out);
#endif
    (void)tier;
    return (len_seeds == 1u)
               ? dd_compact_dial_core(ws, g, seeds, len_seeds, budget,
                                      budget_u32, out_buf, out_cap, out_len,
                                      res_out, 0)
               : dd_compact_dial_core(ws, g, seeds, len_seeds, budget,
                                      budget_u32, out_buf, out_cap, out_len,
                                      res_out, 1);
  }

#if BPATH_HAVE_X86_TARGET_ATTR
  if (tier >= BPATH_K_AVX2)
    return dd_compact_r16_avx2(ws, g, seeds, len_seeds, budget, out_buf,
                               out_cap, out_len, res_out);
#endif
  return (len_seeds == 1u)
             ? dd_compact_r16_core(ws, g, seeds, len_seeds, budget, out_buf,
                                   out_cap, out_len, res_out, 0)
             : dd_compact_r16_core(ws, g, seeds, len_seeds, budget, out_buf,
                                   out_cap, out_len, res_out, 1);
}

bpath_status bpath_voronoi_compact(bpath_compact_workspace *ws,
                                   const bpath_compact_graph *g,
                                   const uint32_t *seeds, uint32_t len_seeds,
                                   float max_cost, bpath_compact_entry *out_buf,
                                   uint32_t out_cap, uint32_t *out_len,
                                   bpath_result *res_out) {
  return bpath_driving_distance_compact(ws, g, seeds, len_seeds, max_cost,
                                        out_buf, out_cap, out_len, res_out);
}

// ---- Point-to-Point Compact Shortest Path ---------------------------------

static bpath_status c_reconstruct_path(const uint32_t *pr, uint32_t start,
                                       uint32_t goal, uint32_t *path_buf,
                                       uint32_t path_cap, uint32_t *out_len) {
  uint32_t len = 0u;
  uint32_t cur = goal;
  for (;;) {
    len++;
    if (cur == start)
      break;
    cur = pr[cur];
    if (cur == UINT32_MAX)
      break;
  }
  *out_len = len;
  if (path_buf == NULL)
    return (path_cap == 0u) ? BPATH_OK : BPATH_ERR_NULL_OUT;
  if (path_cap < len)
    return BPATH_ERR_TRUNCATED;

  uint32_t idx = len;
  cur = goal;
  for (;;) {
    path_buf[--idx] = cur;
    if (cur == start || idx == 0u)
      break;
    cur = pr[cur];
    if (cur == UINT32_MAX)
      break;
  }
  return BPATH_OK;
}

static inline bpath_status
sp_compact_dial_core(bpath_compact_workspace *ws, const bpath_compact_graph *g,
                     uint32_t start, uint32_t goal, uint32_t *path_buf,
                     uint32_t path_cap, bpath_compact_path_result *out) {
  uint32_t sp_gen = cws_sp_next(ws, g->n, 1, 1, start);
  cdial_prepare(&ws->dial2, g->dial_ring_size, 4096u);

  uint32_t *stamp = ws->sp_stamp;
  uint32_t *d_u32 = ws->sp_d_bits;
  uint32_t *pr = ws->sp_pr;
  CompactDial2 *dial = &ws->dial2;

  stamp[start] = sp_gen;
  d_u32[start] = 0u;
  pr[start] = UINT32_MAX;
  dial->cur_q = 0ull;
  cdial_push(dial, start, 0ull);

  const uint32_t *offset = g->offset;
  const uint64_t *arcs = g->arcs;
  const uint32_t mask = dial->ring_mask;
  uint64_t cur_q = 0ull;
  int found = 0;
  uint32_t found_d = 0u;

  for (;;) {
    uint32_t slot = (uint32_t)(cur_q & (uint64_t)mask);
    uint32_t du = (uint32_t)cur_q;
    for (;;) {
      uint32_t u = cdial_pop(dial, slot);
      if (u == UINT32_MAX)
        break;
      if (d_u32[u] != du)
        continue;
      if (u == goal) {
        found = 1;
        found_d = du;
        break;
      }
      uint32_t ei = offset[u];
      uint32_t e_end = offset[u + 1u];
      while (ei < e_end) {
        uint64_t a = arcs[ei];
        uint32_t v = (uint32_t)a;
        uint32_t nd = du + (uint32_t)(a >> 32);
        if (stamp[v] != sp_gen || nd < d_u32[v]) {
          stamp[v] = sp_gen;
          d_u32[v] = nd;
          pr[v] = u;
          cdial_push(dial, v, (uint64_t)nd);
        }
        ei++;
      }
    }
    if (found)
      break;
    cdial_clear_slot(dial, slot);
    uint64_t nq = cdial_next_q(dial, slot, cur_q);
    if (nq == UINT64_MAX)
      break;
    cur_q = nq;
    dial->cur_q = nq;
  }

  cdial_cleanup(dial);
  if (!found) {
    out->found = 0;
    out->dist = (float)INFINITY;
    out->path_len = 0u;
    return BPATH_OK;
  }
  out->found = 1;
  out->dist = (float)found_d;
  return c_reconstruct_path(pr, start, goal, path_buf, path_cap,
                            &out->path_len);
}

static inline bpath_status
sp_compact_r16_core(bpath_compact_workspace *ws, const bpath_compact_graph *g,
                    uint32_t start, uint32_t goal, uint32_t *path_buf,
                    uint32_t path_cap, bpath_compact_path_result *out) {
  uint32_t sp_gen = cws_sp_next(ws, g->n, 0, 1, start);
  uint32_t *stamp = ws->sp_stamp;
  uint32_t *d_bits = ws->sp_d_bits;
  uint32_t *pr = ws->sp_pr;
  Radix16F32 *r = &ws->radix16;

  stamp[start] = sp_gen;
  d_bits[start] = 0u;
  pr[start] = UINT32_MAX;
  r16f32_clear(r, 0u);
  r16f32_push(r, 0u, start);

  const uint32_t *offset = g->offset;
  const uint64_t *arcs = g->arcs;
  const int int_packed = (int)g->int_packed;
  uint32_t cur_k = 0u;
  uint32_t u = 0u;

  while (r16f32_pop_live_sparse(r, stamp, d_bits, sp_gen, &cur_k, &u)) {
    float du = c_bits_to_f32(cur_k);
    if (u == goal) {
      out->found = 1;
      out->dist = du;
      return c_reconstruct_path(pr, start, goal, path_buf, path_cap,
                                &out->path_len);
    }
    uint32_t ei = offset[u];
    uint32_t e_end = offset[u + 1u];
    while (ei < e_end) {
      uint64_t a = arcs[ei];
      uint32_t v = (uint32_t)a;
      uint32_t hi = (uint32_t)(a >> 32);
      float w = int_packed ? (float)hi : c_bits_to_f32(hi);
      uint32_t nd_bits = c_f32_to_bits(du + w);
      if (stamp[v] != sp_gen || nd_bits < d_bits[v]) {
        stamp[v] = sp_gen;
        d_bits[v] = nd_bits;
        pr[v] = u;
        r16f32_push(r, (nd_bits < cur_k) ? cur_k : nd_bits, v);
      }
      ei++;
    }
  }

  out->found = 0;
  out->dist = (float)INFINITY;
  out->path_len = 0u;
  return BPATH_OK;
}

#if BPATH_HAVE_X86_TARGET_ATTR
static BPATH_TARGET_AVX2 bpath_status
sp_compact_dial_avx2(bpath_compact_workspace *ws, const bpath_compact_graph *g,
                     uint32_t start, uint32_t goal, uint32_t *path_buf,
                     uint32_t path_cap, bpath_compact_path_result *out) {
  return sp_compact_dial_core(ws, g, start, goal, path_buf, path_cap, out);
}

static BPATH_TARGET_AVX2 bpath_status
sp_compact_r16_avx2(bpath_compact_workspace *ws, const bpath_compact_graph *g,
                    uint32_t start, uint32_t goal, uint32_t *path_buf,
                    uint32_t path_cap, bpath_compact_path_result *out) {
  return sp_compact_r16_core(ws, g, start, goal, path_buf, path_cap, out);
}
#endif

bpath_status bpath_shortest_path_compact(bpath_compact_workspace *ws,
                                         const bpath_compact_graph *g,
                                         uint32_t start, uint32_t goal,
                                         uint32_t *path_buf, uint32_t path_cap,
                                         bpath_compact_path_result *out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (out == NULL)
    return BPATH_ERR_NULL_OUT;
  if (path_buf == NULL && path_cap > 0u)
    return BPATH_ERR_NULL_OUT;
  if (start >= g->n)
    return BPATH_ERR_BAD_SOURCE;
  if (goal >= g->n)
    return BPATH_ERR_BAD_TARGET;

  if (start == goal) {
    out->found = 1;
    out->dist = 0.0f;
    out->path_len = 1u;
    if (path_buf != NULL) {
      if (path_cap < 1u)
        return BPATH_ERR_TRUNCATED;
      path_buf[0] = start;
    }
    return BPATH_OK;
  }

  uint8_t tier = bpath_max_supported_tier();
  if (g->int_packed && g->dial_ring_ok &&
      (uint64_t)g->n * (uint64_t)g->max_w < (uint64_t)INT32_MAX) {
#if BPATH_HAVE_X86_TARGET_ATTR
    if (tier >= BPATH_K_AVX2)
      return sp_compact_dial_avx2(ws, g, start, goal, path_buf, path_cap, out);
#endif
    (void)tier;
    return sp_compact_dial_core(ws, g, start, goal, path_buf, path_cap, out);
  }

#if BPATH_HAVE_X86_TARGET_ATTR
  if (tier >= BPATH_K_AVX2)
    return sp_compact_r16_avx2(ws, g, start, goal, path_buf, path_cap, out);
#endif
  return sp_compact_r16_core(ws, g, start, goal, path_buf, path_cap, out);
}
