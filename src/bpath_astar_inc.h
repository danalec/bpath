// bpath_astar_inc.h -- Monomorphized goal-directed P2P kernels instantiated
// per SIMD tier (base SSE2/NEON/scalar, AVX2+BMI1/2+LZCNT, AVX-512VL).
//
// Caller defines before #include:
//   BP_A_TIER   : BP_TIER_SIMD128 | BP_TIER_AVX2 | BP_TIER_AVX512
//   BP_A_ATTR   : target attribute macro (empty, BPATH_TARGET_AVX2, ...)
//   BP_AFN(id)  : identifier paste macro (e.g. bp_a_avx512_##id)

#include "bpath_internal.h"

#ifdef BP_A_TIER

static BP_A_ATTR DMMSY_ALWAYS_INLINE uint32_t BP_AFN(ctz64)(uint64_t x) {
  assert(x != 0ull);
#if defined(_MSC_VER)
  unsigned long idx = 0;
  _BitScanForward64(&idx, x);
  return (uint32_t)idx;
#else
  return (uint32_t)__builtin_ctzll(x);
#endif
}

static BP_A_ATTR DMMSY_ALWAYS_INLINE uint32_t BP_AFN(bsr64)(uint64_t x) {
  assert(x != 0ull);
#if defined(_MSC_VER)
  unsigned long idx = 0;
  _BitScanReverse64(&idx, x);
  return (uint32_t)idx;
#else
  return 63u - (uint32_t)__builtin_clzll(x);
#endif
}

static BP_A_ATTR DMMSY_ALWAYS_INLINE uint64_t BP_AFN(pos_to_ord64)(double x) {
  double c = (x > 0.0) ? x : 0.0;
  uint64_t u = 0ull;
  memcpy(&u, &c, sizeof(u));
  return u;
}

static BP_A_ATTR DMMSY_ALWAYS_INLINE double BP_AFN(ord64_to_pos)(uint64_t k) {
  double x = 0.0;
  memcpy(&x, &k, sizeof(x));
  return x;
}

static BP_A_ATTR DMMSY_ALWAYS_INLINE double BP_AFN(eval_fwd)(
    size_t k, const double *BPATH_RESTRICT from_u,
    const double *BPATH_RESTRICT to_u, const double *BPATH_RESTRICT max_to,
    const double *BPATH_RESTRICT tf, const double *BPATH_RESTRICT tt) {
  size_t i = 0u;
  double acc = 0.0;
#if BPATH_HAVE_X86_SIMD &&                                                     \
    ((BP_A_TIER == BP_TIER_AVX2) || (BP_A_TIER == BP_TIER_AVX512))
  __m256d best256 = _mm256_setzero_pd();
  while (i + 4u <= k) {
    __m256d fu = _mm256_loadu_pd(from_u + i);
    __m256d tu =
        _mm256_min_pd(_mm256_loadu_pd(to_u + i), _mm256_loadu_pd(max_to + i));
    __m256d b1 = _mm256_sub_pd(_mm256_loadu_pd(tf + i), fu);
    __m256d b2 = _mm256_sub_pd(tu, _mm256_loadu_pd(tt + i));
    best256 = _mm256_max_pd(_mm256_max_pd(b1, b2), best256);
    i += 4u;
  }
  __m128d best128 = _mm_max_pd(_mm256_castpd256_pd128(best256),
                               _mm256_extractf128_pd(best256, 1));
  if (i + 2u <= k) {
    __m128d fu = _mm_loadu_pd(from_u + i);
    __m128d tu = _mm_min_pd(_mm_loadu_pd(to_u + i), _mm_loadu_pd(max_to + i));
    __m128d b1 = _mm_sub_pd(_mm_loadu_pd(tf + i), fu);
    __m128d b2 = _mm_sub_pd(tu, _mm_loadu_pd(tt + i));
    best128 = _mm_max_pd(_mm_max_pd(b1, b2), best128);
    i += 2u;
  }
  acc = _mm_cvtsd_f64(_mm_max_sd(best128, _mm_unpackhi_pd(best128, best128)));
#elif BPATH_HAVE_X86_SIMD
  __m128d best = _mm_setzero_pd();
  while (i + 2u <= k) {
    __m128d fu = _mm_loadu_pd(from_u + i);
    __m128d tu = _mm_min_pd(_mm_loadu_pd(to_u + i), _mm_loadu_pd(max_to + i));
    __m128d b1 = _mm_sub_pd(_mm_loadu_pd(tf + i), fu);
    __m128d b2 = _mm_sub_pd(tu, _mm_loadu_pd(tt + i));
    best = _mm_max_pd(_mm_max_pd(b1, b2), best);
    i += 2u;
  }
  acc = _mm_cvtsd_f64(_mm_max_sd(best, _mm_unpackhi_pd(best, best)));
#elif BPATH_HAVE_NEON
  float64x2_t best = vdupq_n_f64(0.0);
  while (i + 2u <= k) {
    float64x2_t fu = vld1q_f64(from_u + i);
    float64x2_t tu = vminq_f64(vld1q_f64(to_u + i), vld1q_f64(max_to + i));
    float64x2_t b1 = vsubq_f64(vld1q_f64(tf + i), fu);
    float64x2_t b2 = vsubq_f64(tu, vld1q_f64(tt + i));
    best = vmaxq_f64(best, vmaxq_f64(b1, b2));
    i += 2u;
  }
  acc = vmaxvq_f64(best);
#endif
  while (i < k) {
    double b1 = tf[i] - from_u[i];
    double tu = (to_u[i] < max_to[i]) ? to_u[i] : max_to[i];
    double b2 = tu - tt[i];
    if (b1 > acc)
      acc = b1;
    if (b2 > acc)
      acc = b2;
    i++;
  }
  return acc;
}

static BP_A_ATTR DMMSY_ALWAYS_INLINE void BP_AFN(eval_both)(
    size_t k, const double *BPATH_RESTRICT from_u,
    const double *BPATH_RESTRICT to_u, const double *BPATH_RESTRICT max_from,
    const double *BPATH_RESTRICT max_to, const double *BPATH_RESTRICT tf,
    const double *BPATH_RESTRICT tt, const double *BPATH_RESTRICT sf,
    const double *BPATH_RESTRICT st, double *BPATH_RESTRICT out_hf,
    double *BPATH_RESTRICT out_hb) {
  size_t i = 0u;
  double acc_f = 0.0;
  double acc_b = 0.0;
#if BPATH_HAVE_X86_SIMD &&                                                     \
    ((BP_A_TIER == BP_TIER_AVX2) || (BP_A_TIER == BP_TIER_AVX512))
  __m256d bf256 = _mm256_setzero_pd();
  __m256d bb256 = _mm256_setzero_pd();
  while (i + 4u <= k) {
    __m256d fu = _mm256_loadu_pd(from_u + i);
    __m256d tu = _mm256_loadu_pd(to_u + i);
    __m256d b1_f = _mm256_sub_pd(_mm256_loadu_pd(tf + i), fu);
    __m256d b2_f = _mm256_sub_pd(_mm256_min_pd(tu, _mm256_loadu_pd(max_to + i)),
                                 _mm256_loadu_pd(tt + i));
    bf256 = _mm256_max_pd(_mm256_max_pd(b1_f, b2_f), bf256);

    __m256d b1_b =
        _mm256_sub_pd(_mm256_min_pd(fu, _mm256_loadu_pd(max_from + i)),
                      _mm256_loadu_pd(sf + i));
    __m256d b2_b = _mm256_sub_pd(_mm256_loadu_pd(st + i), tu);
    bb256 = _mm256_max_pd(_mm256_max_pd(b1_b, b2_b), bb256);
    i += 4u;
  }
  __m128d bf128 = _mm_max_pd(_mm256_castpd256_pd128(bf256),
                             _mm256_extractf128_pd(bf256, 1));
  __m128d bb128 = _mm_max_pd(_mm256_castpd256_pd128(bb256),
                             _mm256_extractf128_pd(bb256, 1));
  if (i + 2u <= k) {
    __m128d fu = _mm_loadu_pd(from_u + i);
    __m128d tu = _mm_loadu_pd(to_u + i);
    __m128d b1_f = _mm_sub_pd(_mm_loadu_pd(tf + i), fu);
    __m128d b2_f = _mm_sub_pd(_mm_min_pd(tu, _mm_loadu_pd(max_to + i)),
                              _mm_loadu_pd(tt + i));
    bf128 = _mm_max_pd(_mm_max_pd(b1_f, b2_f), bf128);

    __m128d b1_b = _mm_sub_pd(_mm_min_pd(fu, _mm_loadu_pd(max_from + i)),
                              _mm_loadu_pd(sf + i));
    __m128d b2_b = _mm_sub_pd(_mm_loadu_pd(st + i), tu);
    bb128 = _mm_max_pd(_mm_max_pd(b1_b, b2_b), bb128);
    i += 2u;
  }
  acc_f = _mm_cvtsd_f64(_mm_max_sd(bf128, _mm_unpackhi_pd(bf128, bf128)));
  acc_b = _mm_cvtsd_f64(_mm_max_sd(bb128, _mm_unpackhi_pd(bb128, bb128)));
#elif BPATH_HAVE_X86_SIMD
  __m128d best_f = _mm_setzero_pd();
  __m128d best_b = _mm_setzero_pd();
  while (i + 2u <= k) {
    __m128d fu = _mm_loadu_pd(from_u + i);
    __m128d tu = _mm_loadu_pd(to_u + i);
    __m128d b1_f = _mm_sub_pd(_mm_loadu_pd(tf + i), fu);
    __m128d b2_f = _mm_sub_pd(_mm_min_pd(tu, _mm_loadu_pd(max_to + i)),
                              _mm_loadu_pd(tt + i));
    best_f = _mm_max_pd(_mm_max_pd(b1_f, b2_f), best_f);

    __m128d b1_b = _mm_sub_pd(_mm_min_pd(fu, _mm_loadu_pd(max_from + i)),
                              _mm_loadu_pd(sf + i));
    __m128d b2_b = _mm_sub_pd(_mm_loadu_pd(st + i), tu);
    best_b = _mm_max_pd(_mm_max_pd(b1_b, b2_b), best_b);
    i += 2u;
  }
  acc_f = _mm_cvtsd_f64(_mm_max_sd(best_f, _mm_unpackhi_pd(best_f, best_f)));
  acc_b = _mm_cvtsd_f64(_mm_max_sd(best_b, _mm_unpackhi_pd(best_b, best_b)));
#elif BPATH_HAVE_NEON
  float64x2_t best_f = vdupq_n_f64(0.0);
  float64x2_t best_b = vdupq_n_f64(0.0);
  while (i + 2u <= k) {
    float64x2_t fu = vld1q_f64(from_u + i);
    float64x2_t tu = vld1q_f64(to_u + i);
    float64x2_t b1_f = vsubq_f64(vld1q_f64(tf + i), fu);
    float64x2_t b2_f =
        vsubq_f64(vminq_f64(tu, vld1q_f64(max_to + i)), vld1q_f64(tt + i));
    best_f = vmaxq_f64(best_f, vmaxq_f64(b1_f, b2_f));

    float64x2_t b1_b =
        vsubq_f64(vminq_f64(fu, vld1q_f64(max_from + i)), vld1q_f64(sf + i));
    float64x2_t b2_b = vsubq_f64(vld1q_f64(st + i), tu);
    best_b = vmaxq_f64(best_b, vmaxq_f64(b1_b, b2_b));
    i += 2u;
  }
  acc_f = vmaxvq_f64(best_f);
  acc_b = vmaxvq_f64(best_b);
#endif
  while (i < k) {
    double fu = from_u[i];
    double tu = to_u[i];
    double b1_f = tf[i] - fu;
    double b2_f = ((tu < max_to[i]) ? tu : max_to[i]) - tt[i];
    if (b1_f > acc_f)
      acc_f = b1_f;
    if (b2_f > acc_f)
      acc_f = b2_f;
    double b1_b = ((fu < max_from[i]) ? fu : max_from[i]) - sf[i];
    double b2_b = st[i] - tu;
    if (b1_b > acc_b)
      acc_b = b1_b;
    if (b2_b > acc_b)
      acc_b = b2_b;
    i++;
  }
  *out_hf = acc_f;
  *out_hb = acc_b;
}

static BP_A_ATTR DMMSY_ALWAYS_INLINE void
BP_AFN(rbkt_push)(BPathRadixBkt *bk, uint64_t key, node_t v) {
  if (bk->len == bk->cap)
    bpath_rbkt_grow(bk, bk->len + 1u);
  bk->e[bk->len].key = key;
  bk->e[bk->len].v = v;
  bk->len++;
}

static BP_A_ATTR DMMSY_ALWAYS_INLINE void
BP_AFN(r16_push)(BPathRadix16 *r, uint64_t key, node_t v) {
  assert(key >= r->last && "radix16 monotonicity violated");
  if (key == r->last) {
    BP_AFN(rbkt_push)(&r->b0, key, v);
    return;
  }
  uint32_t lvl = (BP_AFN(bsr64)(key ^ r->last) >> 2) & 15u;
  uint32_t dig = (uint32_t)((key >> (lvl << 2)) & 15u);
  uint32_t bidx = (lvl << 4) | dig;
  r->occ[bidx >> 6] |= (UINT64_C(1) << (bidx & 63u));
  BP_AFN(rbkt_push)(&r->bkt[bidx], key, v);
}

static BP_A_ATTR DMMSY_ALWAYS_INLINE int BP_AFN(r16_pop_bkt)(BPathRadix16 *r) {
  if (r->occ[0] != 0ull) {
    uint32_t b = BP_AFN(ctz64)(r->occ[0]);
    r->occ[0] &= r->occ[0] - 1ull;
    return (int)b;
  }
  if (r->occ[1] != 0ull) {
    uint32_t b = BP_AFN(ctz64)(r->occ[1]);
    r->occ[1] &= r->occ[1] - 1ull;
    return (int)(64u | b);
  }
  if (r->occ[2] != 0ull) {
    uint32_t b = BP_AFN(ctz64)(r->occ[2]);
    r->occ[2] &= r->occ[2] - 1ull;
    return (int)(128u | b);
  }
  if (r->occ[3] != 0ull) {
    uint32_t b = BP_AFN(ctz64)(r->occ[3]);
    r->occ[3] &= r->occ[3] - 1ull;
    return (int)(192u | b);
  }
  return -1;
}

static BP_A_ATTR DMMSY_ALWAYS_INLINE int
BP_AFN(r16_pop_unsettled)(BPathRadix16 *BPATH_RESTRICT r,
                          const uint32_t *BPATH_RESTRICT s_stamp,
                          uint32_t s_gen, uint64_t *BPATH_RESTRICT out_k,
                          node_t *BPATH_RESTRICT out_v) {
  while (r->b0.len > 0u) {
    BPathRadixEnt e = r->b0.e[--r->b0.len];
    if (s_stamp[e.v] != s_gen) {
      *out_k = e.key;
      *out_v = e.v;
      return 1;
    }
  }
  for (;;) {
    int bidx = BP_AFN(r16_pop_bkt)(r);
    if (bidx < 0)
      return 0;
    BPathRadixBkt *bk = &r->bkt[bidx];
    node_t len = bk->len;
    if (len == 0u)
      continue;
    if (len == 1u) {
      BPathRadixEnt only = bk->e[0];
      bk->len = 0u;
      if (s_stamp[only.v] != s_gen) {
        r->last = only.key;
        *out_k = only.key;
        *out_v = only.v;
        return 1;
      }
      continue;
    }
    BPathRadixEnt *BPATH_RESTRICT pe = bk->e;
    uint64_t min_k = UINT64_MAX;
    uint64_t max_k = 0ull;
    node_t min_idx = 0u;
    node_t live = 0u;
    node_t i = 0u;
    while (i + 2u <= len) {
      BPathRadixEnt e0 = pe[i];
      BPathRadixEnt e1 = pe[i + 1u];
      int ok0 = (s_stamp[e0.v] != s_gen);
      int ok1 = (s_stamp[e1.v] != s_gen);
      if (ok0) {
        pe[live] = e0;
        if (e0.key < min_k) {
          min_k = e0.key;
          min_idx = live;
        }
        if (e0.key > max_k)
          max_k = e0.key;
        live++;
      }
      if (ok1) {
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
    while (i < len) {
      BPathRadixEnt e = pe[i];
      if (s_stamp[e.v] != s_gen) {
        pe[live] = e;
        if (e.key < min_k) {
          min_k = e.key;
          min_idx = live;
        }
        if (e.key > max_k)
          max_k = e.key;
        live++;
      }
      i++;
    }
    bk->len = 0u;
    if (live == 0u)
      continue;
    r->last = min_k;
    node_t chosen_v = pe[min_idx].v;
    if (live > 1u) {
      node_t rem = live - 1u;
      pe[min_idx] = pe[rem];
      if (min_k == max_k) {
        if (r->b0.len + rem > r->b0.cap)
          bpath_rbkt_grow(&r->b0, r->b0.len + rem);
        memcpy(r->b0.e + r->b0.len, pe, sizeof(BPathRadixEnt) * (size_t)rem);
        r->b0.len += rem;
      } else {
        node_t j = 0u;
#if !defined(BPATH_NODE_64) && BPATH_HAVE_X86_SIMD &&                          \
    (BP_A_TIER == BP_TIER_AVX512)
        if (rem >= 8u && sizeof(BPathRadixEnt) == 16u) {
          __m256i min_v = _mm256_set1_epi64x((long long)min_k);
          __m256i c63 = _mm256_set1_epi64x(63);
          __m256i c15 = _mm256_set1_epi64x(15);
          while (j + 4u <= rem) {
            __m256d p01 =
                _mm256_loadu_pd((const double *)(const void *)(pe + j));
            __m256d p23 =
                _mm256_loadu_pd((const double *)(const void *)(pe + j + 2u));
            __m256i k0213 =
                _mm256_castpd_si256(_mm256_shuffle_pd(p01, p23, 0x0));
            __m256i keys = _mm256_permute4x64_epi64(k0213, 0xD8);
            uint32_t neq = (uint32_t)_mm256_cmpneq_epi64_mask(keys, min_v);
            if (neq == 0u) {
              if (r->b0.len + 4u > r->b0.cap)
                bpath_rbkt_grow(&r->b0, r->b0.len + 4u);
              memcpy(r->b0.e + r->b0.len, pe + j, sizeof(BPathRadixEnt) * 4u);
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
              uint64_t nb23 =
                  (uint64_t)_mm_cvtsi128_si64(_mm_srli_si128(nbs, 8));
              uint32_t b_arr[4];
              b_arr[0] = (uint32_t)nb01;
              b_arr[1] = (uint32_t)(nb01 >> 32);
              b_arr[2] = (uint32_t)nb23;
              b_arr[3] = (uint32_t)(nb23 >> 32);
              for (uint32_t lane = 0u; lane < 4u; lane++) {
                BPathRadixEnt ent = pe[j + lane];
                if ((neq & (1u << lane)) == 0u) {
                  BP_AFN(rbkt_push)(&r->b0, ent.key, ent.v);
                } else {
                  uint32_t nb = b_arr[lane];
                  r->occ[nb >> 6] |= (UINT64_C(1) << (nb & 63u));
                  BP_AFN(rbkt_push)(&r->bkt[nb], ent.key, ent.v);
                }
              }
            }
            j += 4u;
          }
        }
#endif
        while (j < rem) {
          BPathRadixEnt ent = pe[j];
          BP_AFN(r16_push)(r, ent.key, ent.v);
          j++;
        }
      }
    }
    *out_k = min_k;
    *out_v = chosen_v;
    return 1;
  }
}

static BP_A_ATTR bpath_status BP_AFN(astar_run_tier)(
    BPathWS *ws, const CSRGraph *g, const uint64_t *nbr_vw, node_t start,
    node_t goal, bpath_heuristic_fn heuristic, void *user_ctx,
    const BPathPrepGoal *prep_alt, node_t *path_buf, node_t path_cap,
    bpath_path_result *out) {
  const node_t n = g->n;
  uint32_t sp_gen = bpath_sparse_next(&ws->sp, n);
  uint32_t s_gen = bpath_gen_next(&ws->settled, n);

  uint32_t *BPATH_RESTRICT s_stamp = ws->settled.stamp;
  uint32_t *BPATH_RESTRICT st = ws->sp.stamp;
  weight_t *BPATH_RESTRICT d = ws->sp.d;
  node_t *BPATH_RESTRICT pr = ws->sp.pr;
  const node_t *BPATH_RESTRICT offset = g->offset;
  const Edge *BPATH_RESTRICT edges = g->edges;

  if (prep_alt != NULL) {
    const size_t k = prep_alt->k;
    const double *BPATH_RESTRICT from_l = prep_alt->from_l;
    const double *BPATH_RESTRICT to_l = prep_alt->to_l;
    const double *BPATH_RESTRICT max_to = prep_alt->max_to;
    const double *BPATH_RESTRICT tf = prep_alt->tf;
    const double *BPATH_RESTRICT tt = prep_alt->tt;

    double h0 = BP_AFN(eval_fwd)(k, from_l + (size_t)start * k,
                                 to_l + (size_t)start * k, max_to, tf, tt);
    uint64_t k0 = BP_AFN(pos_to_ord64)(h0);
    st[start] = sp_gen;
    d[start] = (weight_t)0.0;
    pr[start] = NODE_MAX;
    ws->sp.root[start] = start;

    bpath_r16_clear(&ws->radix16, k0);
    BP_AFN(r16_push)(&ws->radix16, k0, start);

    uint64_t cur_k = 0ull;
    node_t u = 0u;
#if !defined(BPATH_NODE_64) && !defined(BPATH_WEIGHT_FLOAT)
    if (nbr_vw != NULL) {
      const uint64_t *BPATH_RESTRICT vw_arr = nbr_vw;
      while (
          BP_AFN(r16_pop_unsettled)(&ws->radix16, s_stamp, s_gen, &cur_k, &u)) {
        s_stamp[u] = s_gen;
        double gu = (double)d[u];
        if (u == goal) {
          out->found = 1;
          out->dist = (weight_t)gu;
          return bpath_reconstruct_forward(pr, start, goal, path_buf, path_cap,
                                           &out->path_len);
        }
        node_t ei = offset[u];
        node_t e_end = offset[u + 1u];
        while (ei < e_end) {
          uint64_t vw = vw_arr[ei];
          node_t v = (node_t)(uint32_t)vw;
          if (s_stamp[v] != s_gen) {
            double nd = gu + (double)(uint32_t)(vw >> 32);
            if (st[v] != sp_gen || (weight_t)nd < d[v]) {
              st[v] = sp_gen;
              d[v] = (weight_t)nd;
              pr[v] = u;
              double hv =
                  (v == goal)
                      ? 0.0
                      : BP_AFN(eval_fwd)(k, from_l + (size_t)v * k,
                                         to_l + (size_t)v * k, max_to, tf, tt);
              uint64_t fk = BP_AFN(pos_to_ord64)(nd + hv);
              if (fk < cur_k)
                fk = cur_k;
              BP_AFN(r16_push)(&ws->radix16, fk, v);
            }
          }
          ei++;
        }
      }
      out->found = 0;
      out->dist = WEIGHT_MAX;
      out->path_len = 0u;
      return BPATH_OK;
    }
#else
    (void)nbr_vw;
#endif
    while (
        BP_AFN(r16_pop_unsettled)(&ws->radix16, s_stamp, s_gen, &cur_k, &u)) {
      s_stamp[u] = s_gen;
      double gu = (double)d[u];
      if (u == goal) {
        out->found = 1;
        out->dist = (weight_t)gu;
        return bpath_reconstruct_forward(pr, start, goal, path_buf, path_cap,
                                         &out->path_len);
      }
      node_t ei = offset[u];
      node_t e_end = offset[u + 1u];
      while (ei < e_end) {
        Edge e = edges[ei];
        node_t v = e.v;
        if (s_stamp[v] != s_gen) {
          double nd = gu + (double)e.w;
          if (st[v] != sp_gen || (weight_t)nd < d[v]) {
            st[v] = sp_gen;
            d[v] = (weight_t)nd;
            pr[v] = u;
            double hv =
                (v == goal)
                    ? 0.0
                    : BP_AFN(eval_fwd)(k, from_l + (size_t)v * k,
                                       to_l + (size_t)v * k, max_to, tf, tt);
            uint64_t fk = BP_AFN(pos_to_ord64)(nd + hv);
            if (fk < cur_k)
              fk = cur_k;
            BP_AFN(r16_push)(&ws->radix16, fk, v);
          }
        }
        ei++;
      }
    }
    out->found = 0;
    out->dist = WEIGHT_MAX;
    out->path_len = 0u;
    return BPATH_OK;
  }

  double h0 = (heuristic != NULL)
                  ? astar_sanitize_h((double)heuristic(start, user_ctx))
                  : 0.0;
  uint64_t k0 = BP_AFN(pos_to_ord64)(h0);
  st[start] = sp_gen;
  d[start] = (weight_t)0.0;
  pr[start] = NODE_MAX;
  ws->sp.root[start] = start;

  bpath_r16_clear(&ws->radix16, k0);
  BP_AFN(r16_push)(&ws->radix16, k0, start);

  uint64_t cur_k = 0ull;
  node_t u = 0u;
  while (BP_AFN(r16_pop_unsettled)(&ws->radix16, s_stamp, s_gen, &cur_k, &u)) {
    s_stamp[u] = s_gen;
    double gu = (double)d[u];
    if (u == goal) {
      out->found = 1;
      out->dist = (weight_t)gu;
      return bpath_reconstruct_forward(pr, start, goal, path_buf, path_cap,
                                       &out->path_len);
    }
    node_t ei = offset[u];
    node_t e_end = offset[u + 1u];
    while (ei < e_end) {
      Edge e = edges[ei];
      node_t v = e.v;
      if (s_stamp[v] != s_gen) {
        double nd = gu + (double)e.w;
        if (st[v] != sp_gen || (weight_t)nd < d[v]) {
          st[v] = sp_gen;
          d[v] = (weight_t)nd;
          pr[v] = u;
          double hv = 0.0;
          if (v != goal && heuristic != NULL)
            hv = astar_sanitize_h((double)heuristic(v, user_ctx));
          uint64_t fk = BP_AFN(pos_to_ord64)(nd + hv);
          if (fk < cur_k)
            fk = cur_k;
          BP_AFN(r16_push)(&ws->radix16, fk, v);
        }
      }
      ei++;
    }
  }
  out->found = 0;
  out->dist = WEIGHT_MAX;
  out->path_len = 0u;
  return BPATH_OK;
}

static BP_A_ATTR bpath_status BP_AFN(bidir_radix_tier)(
    BPathWS *ws, const bpath_bi_graph *g, const uint64_t *fwd_vw,
    const uint64_t *rev_vw, const BPathPrepBi *prep_bi, node_t start,
    node_t goal, node_t *path_buf, node_t path_cap, bpath_path_result *out) {
  const node_t n = g->fwd.n;
  const int use_alt = (prep_bi != NULL);

  uint32_t f_gen = bpath_sparse_next(&ws->sp, n);
  uint32_t b_gen = bpath_sparse_next(&ws->bi_sp, n);
  uint32_t f_sgen = bpath_gen_next(&ws->settled, n);
  uint32_t b_sgen = bpath_gen_next(&ws->bi_settled, n);
  if (ws->bi_radix16 == NULL)
    ws->bi_radix16 = (BPathRadix16 *)xcalloc(1, sizeof(BPathRadix16));

  double pf_start = 0.0;
  double pb_goal = 0.0;
  if (use_alt) {
    double hf_s = 0.0, hb_s = 0.0, hf_t = 0.0, hb_t = 0.0;
    size_t sb = (size_t)start * prep_bi->k;
    size_t gb = (size_t)goal * prep_bi->k;
    BP_AFN(eval_both)(prep_bi->k, prep_bi->from_l + sb, prep_bi->to_l + sb,
                      prep_bi->max_from, prep_bi->max_to, prep_bi->tf,
                      prep_bi->tt, prep_bi->sf, prep_bi->st, &hf_s, &hb_s);
    BP_AFN(eval_both)(prep_bi->k, prep_bi->from_l + gb, prep_bi->to_l + gb,
                      prep_bi->max_from, prep_bi->max_to, prep_bi->tf,
                      prep_bi->tt, prep_bi->sf, prep_bi->st, &hf_t, &hb_t);
    pf_start = 0.5 * (hf_s - hb_s);
    pb_goal = 0.5 * (hb_t - hf_t);
  }
  double cf = (-pf_start > 0.0) ? -pf_start : 0.0;
  double cb = (-pb_goal > 0.0) ? -pb_goal : 0.0;
  uint64_t kf0 = BP_AFN(pos_to_ord64)(pf_start + cf);
  uint64_t kb0 = BP_AFN(pos_to_ord64)(pb_goal + cb);

  uint32_t *BPATH_RESTRICT fs_ptr = ws->settled.stamp;
  uint32_t *BPATH_RESTRICT bs_ptr = ws->bi_settled.stamp;
  uint32_t *BPATH_RESTRICT fst_ptr = ws->sp.stamp;
  uint32_t *BPATH_RESTRICT bst_ptr = ws->bi_sp.stamp;
  weight_t *BPATH_RESTRICT fd_ptr = ws->sp.d;
  weight_t *BPATH_RESTRICT bd_ptr = ws->bi_sp.d;
  node_t *BPATH_RESTRICT fpr_ptr = ws->sp.pr;
  node_t *BPATH_RESTRICT bpr_ptr = ws->bi_sp.pr;

  fst_ptr[start] = f_gen;
  fd_ptr[start] = (weight_t)0.0;
  fpr_ptr[start] = NODE_MAX;

  bst_ptr[goal] = b_gen;
  bd_ptr[goal] = (weight_t)0.0;
  bpr_ptr[goal] = NODE_MAX;

  BPathRadix16 *BPATH_RESTRICT fq = &ws->radix16;
  BPathRadix16 *BPATH_RESTRICT bq = ws->bi_radix16;
  bpath_r16_clear(fq, kf0);
  BP_AFN(r16_push)(fq, kf0, start);
  bpath_r16_clear(bq, kb0);
  BP_AFN(r16_push)(bq, kb0, goal);

  const node_t *BPATH_RESTRICT fwd_off = g->fwd.offset;
  const Edge *BPATH_RESTRICT fwd_edg = g->fwd.edges;
  const node_t *BPATH_RESTRICT rev_off = g->rev.offset;
  const Edge *BPATH_RESTRICT rev_edg = g->rev.edges;
#if defined(BPATH_NODE_64) || defined(BPATH_WEIGHT_FLOAT)
  (void)fwd_vw;
  (void)rev_vw;
#endif

  double mu = (double)INFINITY;
  node_t meet = NODE_MAX;
  int has_f = 0, has_b = 0;
  uint64_t kf = 0ull, kb = 0ull;
  node_t uf = 0u, ub = 0u;

  for (;;) {
    if (!has_f) {
      has_f = BP_AFN(r16_pop_unsettled)(fq, fs_ptr, f_sgen, &kf, &uf);
      if (!has_f)
        break;
    }
    if (!has_b) {
      has_b = BP_AFN(r16_pop_unsettled)(bq, bs_ptr, b_sgen, &kb, &ub);
      if (!has_b)
        break;
    }

    if (isfinite(mu)) {
      double top_sum =
          (BP_AFN(ord64_to_pos)(kf) - cf) + (BP_AFN(ord64_to_pos)(kb) - cb);
      double thresh = use_alt ? (mu - (fabs(mu) * 1e-12 + 1e-12)) : mu;
      if (top_sum >= thresh)
        break;
    }

    if (kf <= kb) {
      uint64_t cur_k = kf;
      node_t u = uf;
      has_f = 0;
      fs_ptr[u] = f_sgen;
      double gu = (double)fd_ptr[u];
      if (bst_ptr[u] == b_gen) {
        double cand = gu + (double)bd_ptr[u];
        if (cand < mu) {
          mu = cand;
          meet = u;
        }
      }
      node_t ei = fwd_off[u];
      node_t e_end = fwd_off[u + 1u];
      while (ei < e_end) {
        node_t v;
        double ew;
#if !defined(BPATH_NODE_64) && !defined(BPATH_WEIGHT_FLOAT)
        if (fwd_vw != NULL) {
          uint64_t vw = fwd_vw[ei];
          v = (node_t)(uint32_t)vw;
          ew = (double)(uint32_t)(vw >> 32);
        } else
#endif
        {
          Edge e = fwd_edg[ei];
          v = e.v;
          ew = (double)e.w;
        }
        if (fs_ptr[v] != f_sgen) {
          double nd = gu + ew;
          if (nd < mu) {
            if (fst_ptr[v] != f_gen || (weight_t)nd < fd_ptr[v]) {
              fst_ptr[v] = f_gen;
              fd_ptr[v] = (weight_t)nd;
              fpr_ptr[v] = u;
              if (bst_ptr[v] == b_gen) {
                double cand = nd + (double)bd_ptr[v];
                if (cand < mu) {
                  mu = cand;
                  meet = v;
                }
              }
              uint64_t key_f;
              if (use_alt) {
                double hf = 0.0, hb = 0.0;
                size_t vb = (size_t)v * prep_bi->k;
                BP_AFN(eval_both)(prep_bi->k, prep_bi->from_l + vb,
                                  prep_bi->to_l + vb, prep_bi->max_from,
                                  prep_bi->max_to, prep_bi->tf, prep_bi->tt,
                                  prep_bi->sf, prep_bi->st, &hf, &hb);
                if (isfinite(mu) && nd + hf > mu + (fabs(mu) * 1e-12 + 1e-12)) {
                  ei++;
                  continue;
                }
                key_f = BP_AFN(pos_to_ord64)(nd + 0.5 * (hf - hb) + cf);
              } else {
                key_f = BP_AFN(pos_to_ord64)(nd);
              }
              if (key_f < cur_k)
                key_f = cur_k;
              BP_AFN(r16_push)(fq, key_f, v);
            }
          }
        }
        ei++;
      }
    } else {
      uint64_t cur_k = kb;
      node_t u = ub;
      has_b = 0;
      bs_ptr[u] = b_sgen;
      double gu = (double)bd_ptr[u];
      if (fst_ptr[u] == f_gen) {
        double cand = (double)fd_ptr[u] + gu;
        if (cand < mu) {
          mu = cand;
          meet = u;
        }
      }
      node_t ei = rev_off[u];
      node_t e_end = rev_off[u + 1u];
      while (ei < e_end) {
        node_t v;
        double ew;
#if !defined(BPATH_NODE_64) && !defined(BPATH_WEIGHT_FLOAT)
        if (rev_vw != NULL) {
          uint64_t vw = rev_vw[ei];
          v = (node_t)(uint32_t)vw;
          ew = (double)(uint32_t)(vw >> 32);
        } else
#endif
        {
          Edge e = rev_edg[ei];
          v = e.v;
          ew = (double)e.w;
        }
        if (bs_ptr[v] != b_sgen) {
          double nd = gu + ew;
          if (nd < mu) {
            if (bst_ptr[v] != b_gen || (weight_t)nd < bd_ptr[v]) {
              bst_ptr[v] = b_gen;
              bd_ptr[v] = (weight_t)nd;
              bpr_ptr[v] = u;
              if (fst_ptr[v] == f_gen) {
                double cand = (double)fd_ptr[v] + nd;
                if (cand < mu) {
                  mu = cand;
                  meet = v;
                }
              }
              uint64_t key_b;
              if (use_alt) {
                double hf = 0.0, hb = 0.0;
                size_t vb = (size_t)v * prep_bi->k;
                BP_AFN(eval_both)(prep_bi->k, prep_bi->from_l + vb,
                                  prep_bi->to_l + vb, prep_bi->max_from,
                                  prep_bi->max_to, prep_bi->tf, prep_bi->tt,
                                  prep_bi->sf, prep_bi->st, &hf, &hb);
                if (isfinite(mu) && nd + hb > mu + (fabs(mu) * 1e-12 + 1e-12)) {
                  ei++;
                  continue;
                }
                key_b = BP_AFN(pos_to_ord64)(nd + 0.5 * (hb - hf) + cb);
              } else {
                key_b = BP_AFN(pos_to_ord64)(nd);
              }
              if (key_b < cur_k)
                key_b = cur_k;
              BP_AFN(r16_push)(bq, key_b, v);
            }
          }
        }
        ei++;
      }
    }
  }

  if (meet == NODE_MAX) {
    out->found = 0;
    out->dist = WEIGHT_MAX;
    out->path_len = 0u;
    return BPATH_OK;
  }
  out->found = 1;
  out->dist = (weight_t)mu;
  return bpath_reconstruct_bidir(fpr_ptr, bpr_ptr, start, meet, path_buf,
                                 path_cap, &out->path_len);
}

#if !defined(BPATH_NODE_64) && !defined(BPATH_WEIGHT_FLOAT)
static BP_A_ATTR DMMSY_ALWAYS_INLINE void
BP_AFN(bi_dial_push_u)(BPathDial2 *d, uint32_t v, uint64_t q) {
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
      bpath_dial_grow_pushes(d);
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

static BP_A_ATTR DMMSY_ALWAYS_INLINE uint32_t BP_AFN(bi_dial_pop)(BPathDial2 *d,
                                                                  uint32_t b) {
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

static BP_A_ATTR DMMSY_ALWAYS_INLINE void
BP_AFN(bi_dial_clear_slot)(BPathDial2 *d, uint32_t b) {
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

static BP_A_ATTR DMMSY_ALWAYS_INLINE uint64_t
BP_AFN(bi_dial_next_q)(const BPathDial2 *d, uint32_t b, uint64_t cur) {
  if (d->live == 0u)
    return UINT64_MAX;
  uint32_t bit = b & 63u;
  uint32_t w0 = b >> 6;
  uint64_t rem0 =
      (bit < 63u) ? (d->occ0[w0] & (~UINT64_C(0) << (bit + 1u))) : 0ull;
  if (rem0 != 0ull) {
    uint32_t nb = (w0 << 6) | BP_AFN(ctz64)(rem0);
    return cur + (uint64_t)((nb - b) & d->ring_mask);
  }
  if (d->occ1_words == 1u) {
    uint64_t o1 = d->occ1[0];
    if (o1 == 0ull)
      return UINT64_MAX;
    uint64_t hi = (w0 < 63u) ? (o1 & (~UINT64_C(0) << (w0 + 1u))) : 0ull;
    uint32_t nw0 = BP_AFN(ctz64)(hi ? hi : o1);
    uint32_t nb = (nw0 << 6) | BP_AFN(ctz64)(d->occ0[nw0]);
    return cur + (uint64_t)((nb - b) & d->ring_mask);
  }
  uint32_t w1 = w0 >> 6;
  uint32_t b1 = w0 & 63u;
  uint64_t rem1 =
      (b1 < 63u) ? (d->occ1[w1] & (~UINT64_C(0) << (b1 + 1u))) : 0ull;
  if (rem1 != 0ull) {
    uint32_t wi = (w1 << 6) | BP_AFN(ctz64)(rem1);
    uint32_t nb = (wi << 6) | BP_AFN(ctz64)(d->occ0[wi]);
    return cur + (uint64_t)((nb - b) & d->ring_mask);
  }
  uint32_t g2 = w1 >> 6;
  uint32_t b2 = w1 & 63u;
  uint64_t rem2 =
      (b2 < 63u) ? (d->occ2[g2] & (~UINT64_C(0) << (b2 + 1u))) : 0ull;
  uint32_t tw1 = 0u;
  if (rem2 != 0ull) {
    tw1 = (g2 << 6) | BP_AFN(ctz64)(rem2);
  } else {
    int found = 0;
    for (uint32_t step = 1u; step <= 4u; step++) {
      uint32_t ng = (g2 + step) & 3u;
      if (d->occ2[ng] != 0ull) {
        tw1 = (ng << 6) | BP_AFN(ctz64)(d->occ2[ng]);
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
  uint32_t wi = (tw1 << 6) | BP_AFN(ctz64)(s1);
  uint32_t nb = (wi << 6) | BP_AFN(ctz64)(d->occ0[wi]);
  return cur + (uint64_t)((nb - b) & d->ring_mask);
}

static BP_A_ATTR bpath_status BP_AFN(bidir_dial_int_tier)(
    BPathWS *ws, const bpath_bi_graph *g, const BPathGraphCache *gcf,
    const BPathGraphCache *gcr, uint32_t start, uint32_t goal,
    uint32_t *path_buf, uint32_t path_cap, bpath_path_result *out) {
  const uint32_t n = g->fwd.n;
  if (ws->bi_dial2 == NULL)
    ws->bi_dial2 = (BPathDial2 *)xcalloc(1, sizeof(BPathDial2));

  uint32_t f_gen = bpath_sparse_next(&ws->sp, n);
  uint32_t b_gen = bpath_sparse_next(&ws->bi_sp, n);
  BPathDial2 *BPATH_RESTRICT d_fwd = &ws->dial2;
  BPathDial2 *BPATH_RESTRICT d_rev = ws->bi_dial2;
  bpath_dial_prepare(d_fwd, gcf->prep_ring_size, 4096u);
  bpath_dial_prepare(d_rev, gcr->prep_ring_size, 4096u);

  uint32_t *BPATH_RESTRICT fst = ws->sp.stamp;
  uint32_t *BPATH_RESTRICT fd = ws->sp.root;
  uint32_t *BPATH_RESTRICT fpr = ws->sp.pr;
  uint32_t *BPATH_RESTRICT bst = ws->bi_sp.stamp;
  uint32_t *BPATH_RESTRICT bd = ws->bi_sp.root;
  uint32_t *BPATH_RESTRICT bpr = ws->bi_sp.pr;

  fst[start] = f_gen;
  fd[start] = 0u;
  fpr[start] = UINT32_MAX;
  d_fwd->cur_q = 0ull;
  BP_AFN(bi_dial_push_u)(d_fwd, start, 0ull);

  bst[goal] = b_gen;
  bd[goal] = 0u;
  bpr[goal] = UINT32_MAX;
  d_rev->cur_q = 0ull;
  BP_AFN(bi_dial_push_u)(d_rev, goal, 0ull);

  const uint32_t *BPATH_RESTRICT fwd_off = g->fwd.offset;
  const uint64_t *BPATH_RESTRICT fwd_vw = gcf->nbr_vw;
  const uint32_t *BPATH_RESTRICT rev_off = g->rev.offset;
  const uint64_t *BPATH_RESTRICT rev_vw = gcr->nbr_vw;

  uint32_t f_mask = d_fwd->ring_mask;
  uint32_t b_mask = d_rev->ring_mask;
  uint64_t qf = 0ull;
  uint64_t qb = 0ull;
  uint32_t mu = UINT32_MAX;
  uint32_t meet = UINT32_MAX;

  for (;;) {
    if (qf + qb >= (uint64_t)mu)
      break;
    int expand_fwd = (qf < qb) || (qf == qb && d_fwd->live <= d_rev->live);
    if (expand_fwd) {
      uint32_t slot = (uint32_t)(qf & (uint64_t)f_mask);
      uint32_t du = (uint32_t)qf;
      for (;;) {
        uint32_t u = BP_AFN(bi_dial_pop)(d_fwd, slot);
        if (u == UINT32_MAX)
          break;
        if (fd[u] != du)
          continue;
        if (bst[u] == b_gen) {
          uint64_t cand = (uint64_t)du + (uint64_t)bd[u];
          if (cand < (uint64_t)mu) {
            mu = (uint32_t)cand;
            meet = u;
          }
        }
        uint32_t ei = fwd_off[u];
        uint32_t e_end = fwd_off[u + 1u];
        while (ei < e_end) {
          uint64_t vw = fwd_vw[ei];
          uint32_t v = (uint32_t)vw;
          uint32_t nd = du + (uint32_t)(vw >> 32);
          if (nd < mu) {
            if (fst[v] != f_gen || nd < fd[v]) {
              fst[v] = f_gen;
              fd[v] = nd;
              fpr[v] = u;
              if (bst[v] == b_gen) {
                uint64_t cand = (uint64_t)nd + (uint64_t)bd[v];
                if (cand < (uint64_t)mu) {
                  mu = (uint32_t)cand;
                  meet = v;
                }
              }
              BP_AFN(bi_dial_push_u)(d_fwd, v, (uint64_t)nd);
            }
          }
          ei++;
        }
      }
      BP_AFN(bi_dial_clear_slot)(d_fwd, slot);
      uint64_t nq = BP_AFN(bi_dial_next_q)(d_fwd, slot, qf);
      if (nq == UINT64_MAX)
        break;
      qf = nq;
      d_fwd->cur_q = nq;
    } else {
      uint32_t slot = (uint32_t)(qb & (uint64_t)b_mask);
      uint32_t du = (uint32_t)qb;
      for (;;) {
        uint32_t u = BP_AFN(bi_dial_pop)(d_rev, slot);
        if (u == UINT32_MAX)
          break;
        if (bd[u] != du)
          continue;
        if (fst[u] == f_gen) {
          uint64_t cand = (uint64_t)fd[u] + (uint64_t)du;
          if (cand < (uint64_t)mu) {
            mu = (uint32_t)cand;
            meet = u;
          }
        }
        uint32_t ei = rev_off[u];
        uint32_t e_end = rev_off[u + 1u];
        while (ei < e_end) {
          uint64_t vw = rev_vw[ei];
          uint32_t v = (uint32_t)vw;
          uint32_t nd = du + (uint32_t)(vw >> 32);
          if (nd < mu) {
            if (bst[v] != b_gen || nd < bd[v]) {
              bst[v] = b_gen;
              bd[v] = nd;
              bpr[v] = u;
              if (fst[v] == f_gen) {
                uint64_t cand = (uint64_t)fd[v] + (uint64_t)nd;
                if (cand < (uint64_t)mu) {
                  mu = (uint32_t)cand;
                  meet = v;
                }
              }
              BP_AFN(bi_dial_push_u)(d_rev, v, (uint64_t)nd);
            }
          }
          ei++;
        }
      }
      BP_AFN(bi_dial_clear_slot)(d_rev, slot);
      uint64_t nq = BP_AFN(bi_dial_next_q)(d_rev, slot, qb);
      if (nq == UINT64_MAX)
        break;
      qb = nq;
      d_rev->cur_q = nq;
    }
  }

  bpath_dial_cleanup(d_fwd);
  bpath_dial_cleanup(d_rev);
  // Advance sp generation monotonically so bpath_sparse_node_ws never reads
  // stale sp.d values (never reset gen = 0 without clearing stamp!).
  (void)bpath_sparse_next(&ws->sp, n);

  if (meet == UINT32_MAX) {
    out->found = 0;
    out->dist = WEIGHT_MAX;
    out->path_len = 0u;
    return BPATH_OK;
  }
  out->found = 1;
  out->dist = (weight_t)mu;
  return bpath_reconstruct_bidir(fpr, bpr, start, meet, path_buf, path_cap,
                                 &out->path_len);
}
#endif

#endif // BP_A_TIER
