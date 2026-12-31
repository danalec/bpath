// bpath_routing_inc.h -- Monomorphized time-dependent and turn-restricted
// routing kernels instantiated per SIMD tier (base, AVX2+BMI1/2+LZCNT,
// AVX-512VL).
//
// Caller defines before #include:
//   BP_RT_TIER   : BP_TIER_SIMD128 | BP_TIER_AVX2 | BP_TIER_AVX512
//   BP_RT_ATTR   : target attribute macro (empty, BPATH_TARGET_AVX2, ...)
//   BP_RTFN(id)  : identifier paste macro (e.g. bp_rt_avx512_##id)

#include "bpath_internal.h"

#ifdef BP_RT_TIER

static BP_RT_ATTR DMMSY_ALWAYS_INLINE uint32_t BP_RTFN(ctz64)(uint64_t x) {
  assert(x != 0ull);
#if defined(_MSC_VER)
  unsigned long idx = 0;
  _BitScanForward64(&idx, x);
  return (uint32_t)idx;
#else
  return (uint32_t)__builtin_ctzll(x);
#endif
}

static BP_RT_ATTR DMMSY_ALWAYS_INLINE uint32_t BP_RTFN(bsr64)(uint64_t x) {
  assert(x != 0ull);
#if defined(_MSC_VER)
  unsigned long idx = 0;
  _BitScanReverse64(&idx, x);
  return (uint32_t)idx;
#else
  return 63u - (uint32_t)__builtin_clzll(x);
#endif
}

static BP_RT_ATTR DMMSY_ALWAYS_INLINE uint64_t BP_RTFN(pos_to_ord64)(double x) {
  double c = (x > 0.0) ? x : 0.0;
  uint64_t u = 0ull;
  memcpy(&u, &c, sizeof(u));
  return u;
}

static BP_RT_ATTR DMMSY_ALWAYS_INLINE void
BP_RTFN(rbkt_push)(BPathRadixBkt *bk, uint64_t key, node_t v) {
  if (bk->len == bk->cap)
    bpath_rbkt_grow(bk, bk->len + 1u);
  bk->e[bk->len].key = key;
  bk->e[bk->len].v = v;
  bk->len++;
}

static BP_RT_ATTR DMMSY_ALWAYS_INLINE void
BP_RTFN(r16_push)(BPathRadix16 *r, uint64_t key, node_t v) {
  assert(key >= r->last && "radix16 monotonicity violated");
  if (key == r->last) {
    BP_RTFN(rbkt_push)(&r->b0, key, v);
    return;
  }
  uint32_t lvl = (BP_RTFN(bsr64)(key ^ r->last) >> 2) & 15u;
  uint32_t dig = (uint32_t)((key >> (lvl << 2)) & 15u);
  uint32_t bidx = (lvl << 4) | dig;
  r->occ[bidx >> 6] |= (UINT64_C(1) << (bidx & 63u));
  BP_RTFN(rbkt_push)(&r->bkt[bidx], key, v);
}

static BP_RT_ATTR DMMSY_ALWAYS_INLINE int
BP_RTFN(r16_pop_bkt)(BPathRadix16 *r) {
  if (r->occ[0] != 0ull) {
    uint32_t b = BP_RTFN(ctz64)(r->occ[0]);
    r->occ[0] &= r->occ[0] - 1ull;
    return (int)b;
  }
  if (r->occ[1] != 0ull) {
    uint32_t b = BP_RTFN(ctz64)(r->occ[1]);
    r->occ[1] &= r->occ[1] - 1ull;
    return (int)(64u | b);
  }
  if (r->occ[2] != 0ull) {
    uint32_t b = BP_RTFN(ctz64)(r->occ[2]);
    r->occ[2] &= r->occ[2] - 1ull;
    return (int)(128u | b);
  }
  if (r->occ[3] != 0ull) {
    uint32_t b = BP_RTFN(ctz64)(r->occ[3]);
    r->occ[3] &= r->occ[3] - 1ull;
    return (int)(192u | b);
  }
  return -1;
}

static BP_RT_ATTR DMMSY_ALWAYS_INLINE int
BP_RTFN(r16_pop_unsettled)(BPathRadix16 *BPATH_RESTRICT r,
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
    int bidx = BP_RTFN(r16_pop_bkt)(r);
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
    (BP_RT_TIER == BP_TIER_AVX512)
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
                  BP_RTFN(rbkt_push)(&r->b0, ent.key, ent.v);
                } else {
                  uint32_t nb = b_arr[lane];
                  r->occ[nb >> 6] |= (UINT64_C(1) << (nb & 63u));
                  BP_RTFN(rbkt_push)(&r->bkt[nb], ent.key, ent.v);
                }
              }
            }
            j += 4u;
          }
        }
#endif
        while (j < rem) {
          BPathRadixEnt ent = pe[j];
          BP_RTFN(r16_push)(r, ent.key, ent.v);
          j++;
        }
      }
    }
    *out_k = min_k;
    *out_v = chosen_v;
    return 1;
  }
}

static BP_RT_ATTR bpath_status BP_RTFN(solve_td_tier)(
    BPathWS *ws, const CSRGraph *g, const node_t *src, node_t len_src,
    weight_t departure_time, bpath_travel_time_fn tt_fn, void *user_ctx,
    weight_t *BPATH_RESTRICT arrival_out, node_t *BPATH_RESTRICT pr_out,
    bpath_result *res_out) {
  const node_t n = g->n;
  if (len_src == 1u) {
    if (src[0] >= n)
      return BPATH_ERR_BAD_SOURCE;
  } else {
    uint32_t seed_gen = bpath_gen_next(&ws->seed, n);
    for (node_t i = 0; i < len_src; i++) {
      node_t s = src[i];
      if (s >= n)
        return BPATH_ERR_BAD_SOURCE;
      if (ws->seed.stamp[s] == seed_gen)
        return BPATH_ERR_DUPLICATE_SEEDS;
      ws->seed.stamp[s] = seed_gen;
    }
  }

  for (node_t i = 0; i < n; i++)
    arrival_out[i] = WEIGHT_MAX;
  if (pr_out != NULL)
    memset(pr_out, 0xFF, sizeof(node_t) * (size_t)n);

  uint32_t s_gen = bpath_gen_next(&ws->settled, n);
  double dep_d = (double)bpath_canon_zero(departure_time);
  uint64_t k0 = BP_RTFN(pos_to_ord64)(dep_d);
  bpath_r16_clear(&ws->radix16, k0);
  for (node_t i = 0; i < len_src; i++) {
    arrival_out[src[i]] = (weight_t)dep_d;
    BP_RTFN(r16_push)(&ws->radix16, k0, src[i]);
  }

  node_t settled_cnt = 0u;
  weight_t boundary = (weight_t)dep_d;
  uint32_t *BPATH_RESTRICT s_stamp = ws->settled.stamp;
  const node_t *BPATH_RESTRICT offset = g->offset;
  const Edge *BPATH_RESTRICT edges = g->edges;

  uint64_t cur_k = 0ull;
  node_t u = 0u;
  while (BP_RTFN(r16_pop_unsettled)(&ws->radix16, s_stamp, s_gen, &cur_k, &u)) {
    s_stamp[u] = s_gen;
    settled_cnt++;
    weight_t arr_u = arrival_out[u];
    boundary = arr_u;

    node_t ei = offset[u];
    node_t e_end = offset[u + 1u];
    while (ei < e_end) {
      node_t v = edges[ei].v;
      if (s_stamp[v] != s_gen) {
        weight_t tt = tt_fn(ei, arr_u, user_ctx);
        if (isnan(tt) || tt < (weight_t)0.0)
          return BPATH_ERR_INVALID_WEIGHT;
        if (isfinite(tt)) {
          weight_t arr_v = arr_u + tt;
          if (arr_v < arrival_out[v]) {
            arrival_out[v] = arr_v;
            if (pr_out != NULL)
              pr_out[v] = u;
            uint64_t kv = BP_RTFN(pos_to_ord64)((double)arr_v);
            if (kv < cur_k)
              kv = cur_k;
            BP_RTFN(r16_push)(&ws->radix16, kv, v);
          }
        }
      }
      ei++;
    }
  }

  if (res_out != NULL) {
    res_out->settled_count = settled_cnt;
    res_out->boundary = boundary;
    res_out->executor_used = BPATH_EXEC_RADIX16;
    res_out->early_stopped = 0u;
  }
  return BPATH_OK;
}

static BP_RT_ATTR bpath_status BP_RTFN(sp_td_tier)(
    BPathWS *ws, const CSRGraph *g, node_t start, node_t goal,
    weight_t departure_time, bpath_travel_time_fn tt_fn, void *user_ctx,
    node_t *path_buf, node_t path_cap, bpath_path_result *out) {
  const node_t n = g->n;
  uint32_t sp_gen = bpath_sparse_next(&ws->sp, n);
  uint32_t s_gen = bpath_gen_next(&ws->settled, n);

  uint32_t *BPATH_RESTRICT s_stamp = ws->settled.stamp;
  uint32_t *BPATH_RESTRICT st = ws->sp.stamp;
  weight_t *BPATH_RESTRICT d = ws->sp.d;
  node_t *BPATH_RESTRICT pr = ws->sp.pr;
  const node_t *BPATH_RESTRICT offset = g->offset;
  const Edge *BPATH_RESTRICT edges = g->edges;

  double dep_d = (double)bpath_canon_zero(departure_time);
  uint64_t k0 = BP_RTFN(pos_to_ord64)(dep_d);
  st[start] = sp_gen;
  d[start] = (weight_t)dep_d;
  pr[start] = NODE_MAX;
  ws->sp.root[start] = start;

  bpath_r16_clear(&ws->radix16, k0);
  BP_RTFN(r16_push)(&ws->radix16, k0, start);

  uint64_t cur_k = 0ull;
  node_t u = 0u;
  while (BP_RTFN(r16_pop_unsettled)(&ws->radix16, s_stamp, s_gen, &cur_k, &u)) {
    s_stamp[u] = s_gen;
    weight_t arr_u = d[u];
    if (u == goal) {
      out->found = 1;
      out->dist = arr_u;
      return bpath_reconstruct_forward(pr, start, goal, path_buf, path_cap,
                                       &out->path_len);
    }
    node_t ei = offset[u];
    node_t e_end = offset[u + 1u];
    while (ei < e_end) {
      node_t v = edges[ei].v;
      if (s_stamp[v] != s_gen) {
        weight_t tt = tt_fn(ei, arr_u, user_ctx);
        if (isnan(tt) || tt < (weight_t)0.0)
          return BPATH_ERR_INVALID_WEIGHT;
        if (isfinite(tt)) {
          weight_t arr_v = arr_u + tt;
          if (st[v] != sp_gen || arr_v < d[v]) {
            st[v] = sp_gen;
            d[v] = arr_v;
            pr[v] = u;
            uint64_t kv = BP_RTFN(pos_to_ord64)((double)arr_v);
            if (kv < cur_k)
              kv = cur_k;
            BP_RTFN(r16_push)(&ws->radix16, kv, v);
          }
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

static BP_RT_ATTR bpath_status BP_RTFN(sp_turns_tier)(
    BPathWS *ws, const CSRGraph *g, const uint64_t *nbr_vw,
    const bpath_turn_table *turns, node_t start, node_t goal, node_t *path_buf,
    node_t path_cap, bpath_path_result *out) {
  const node_t m = g->m;
  if (m == 0u || g->offset[start] == g->offset[start + 1u]) {
    out->found = 0;
    out->dist = WEIGHT_MAX;
    out->path_len = 0u;
    return BPATH_OK;
  }

  uint32_t b_gen = bpath_sparse_next(&ws->bi_sp, m);
  uint32_t s_gen = bpath_gen_next(&ws->bi_settled, m);
  bpath_r16_clear(&ws->radix16, 0ull);

  uint32_t *BPATH_RESTRICT s_stamp = ws->bi_settled.stamp;
  uint32_t *BPATH_RESTRICT st = ws->bi_sp.stamp;
  weight_t *BPATH_RESTRICT d = ws->bi_sp.d;
  node_t *BPATH_RESTRICT pr = ws->bi_sp.pr;
  node_t *BPATH_RESTRICT tail = ws->bi_sp.root;
  const node_t *BPATH_RESTRICT offset = g->offset;
  const Edge *BPATH_RESTRICT edges = g->edges;
#if defined(BPATH_NODE_64) || defined(BPATH_WEIGHT_FLOAT)
  (void)nbr_vw;
#endif

  const bpath_turn_rule *BPATH_RESTRICT rules =
      (turns != NULL) ? turns->rules : NULL;
  const size_t rules_len = (turns != NULL) ? turns->len : 0u;
  const weight_t u_turn_pen =
      (turns != NULL) ? turns->u_turn_penalty : (weight_t)0.0;
  const int u_turn_forbid = !isfinite(u_turn_pen);

  for (node_t ei = offset[start]; ei < offset[start + 1u]; ei++) {
    weight_t w = bpath_canon_zero(edges[ei].w);
    st[ei] = b_gen;
    d[ei] = w;
    pr[ei] = NODE_MAX;
    tail[ei] = start;
    BP_RTFN(r16_push)(&ws->radix16, BP_RTFN(pos_to_ord64)((double)w), ei);
  }

  uint64_t cur_k = 0ull;
  node_t e_in = 0u;
  while (
      BP_RTFN(r16_pop_unsettled)(&ws->radix16, s_stamp, s_gen, &cur_k, &e_in)) {
    s_stamp[e_in] = s_gen;
    weight_t cost_in = d[e_in];
    node_t v =
#if !defined(BPATH_NODE_64) && !defined(BPATH_WEIGHT_FLOAT)
        (nbr_vw != NULL) ? (node_t)(uint32_t)nbr_vw[e_in] : edges[e_in].v;
#else
        edges[e_in].v;
#endif
    if (v == goal) {
      node_t len = 1u;
      node_t ce = e_in;
      while (ce != NODE_MAX) {
        len++;
        ce = pr[ce];
      }
      out->found = 1;
      out->dist = cost_in;
      out->path_len = len;
      if (path_buf == NULL)
        return (path_cap == 0u) ? BPATH_OK : BPATH_ERR_NULL_OUT;
      if (path_cap < len)
        return BPATH_ERR_TRUNCATED;
      node_t idx = len;
      path_buf[--idx] = goal;
      ce = e_in;
      while (ce != NODE_MAX && idx > 0u) {
        path_buf[--idx] = tail[ce];
        ce = pr[ce];
      }
      return BPATH_OK;
    }

    node_t u = tail[e_in];
    node_t e_out = offset[v];
    node_t e_end = offset[v + 1u];

    // Resolve all explicit (u, v, *) turn rules ONCE per popped incoming arc
    // via the O(1) 4096-bit L1 filter before iterating outgoing arcs of v.
    size_t r_lo = 0u;
    size_t r_hi = 0u;
    if (rules_len > 0u) {
      uint32_t h = turn_uv_hash(u, v);
      if ((turns->uv_filter[h >> 6] & (UINT64_C(1) << (h & 63u))) != 0ull) {
        size_t lo = 0u;
        size_t hi = rules_len;
        while (lo < hi) {
          size_t mid = lo + ((hi - lo) >> 1);
          const bpath_turn_rule *rm = &rules[mid];
          if (rm->u < u || (rm->u == u && rm->v < v))
            lo = mid + 1u;
          else
            hi = mid;
        }
        r_lo = lo;
        r_hi = lo;
        while (r_hi < rules_len && rules[r_hi].u == u && rules[r_hi].v == v)
          r_hi++;
      }
    }

    if (r_lo == r_hi) {
      // Fast path (99%+ of approaches): zero explicit rules for (u, v).
#if !defined(BPATH_NODE_64) && !defined(BPATH_WEIGHT_FLOAT)
      if (nbr_vw != NULL) {
        const uint64_t *BPATH_RESTRICT vw_arr = nbr_vw;
        while (e_out < e_end) {
          if (s_stamp[e_out] != s_gen) {
            uint64_t vw = vw_arr[e_out];
            node_t wv = (node_t)(uint32_t)vw;
            weight_t ew = (weight_t)(uint32_t)(vw >> 32);
            weight_t nd;
            if (wv == u) {
              if (u_turn_forbid) {
                e_out++;
                continue;
              }
              nd = cost_in + u_turn_pen + ew;
            } else {
              nd = cost_in + ew;
            }
            if (st[e_out] != b_gen || nd < d[e_out]) {
              st[e_out] = b_gen;
              d[e_out] = nd;
              pr[e_out] = e_in;
              tail[e_out] = v;
              uint64_t ko = BP_RTFN(pos_to_ord64)((double)nd);
              if (ko < cur_k)
                ko = cur_k;
              BP_RTFN(r16_push)(&ws->radix16, ko, e_out);
            }
          }
          e_out++;
        }
        continue;
      }
#endif
      while (e_out < e_end) {
        if (s_stamp[e_out] != s_gen) {
          Edge eo = edges[e_out];
          weight_t nd;
          if (eo.v == u) {
            if (u_turn_forbid) {
              e_out++;
              continue;
            }
            nd = cost_in + u_turn_pen + eo.w;
          } else {
            nd = cost_in + eo.w;
          }
          if (st[e_out] != b_gen || nd < d[e_out]) {
            st[e_out] = b_gen;
            d[e_out] = nd;
            pr[e_out] = e_in;
            tail[e_out] = v;
            uint64_t ko = BP_RTFN(pos_to_ord64)((double)nd);
            if (ko < cur_k)
              ko = cur_k;
            BP_RTFN(r16_push)(&ws->radix16, ko, e_out);
          }
        }
        e_out++;
      }
    } else {
      // Approach (u, v) has 1+ explicit rules in [r_lo, r_hi).
      while (e_out < e_end) {
        if (s_stamp[e_out] != s_gen) {
          Edge eo = edges[e_out];
          weight_t pen = (eo.v == u) ? u_turn_pen : (weight_t)0.0;
          for (size_t ri = r_lo; ri < r_hi; ri++) {
            if (rules[ri].w == eo.v) {
              pen = rules[ri].penalty;
              break;
            }
            if (rules[ri].w > eo.v)
              break;
          }
          if (isfinite(pen)) {
            weight_t nd = cost_in + pen + eo.w;
            if (st[e_out] != b_gen || nd < d[e_out]) {
              st[e_out] = b_gen;
              d[e_out] = nd;
              pr[e_out] = e_in;
              tail[e_out] = v;
              uint64_t ko = BP_RTFN(pos_to_ord64)((double)nd);
              if (ko < cur_k)
                ko = cur_k;
              BP_RTFN(r16_push)(&ws->radix16, ko, e_out);
            }
          }
        }
        e_out++;
      }
    }
  }

  out->found = 0;
  out->dist = WEIGHT_MAX;
  out->path_len = 0u;
  return BPATH_OK;
}

#endif // BP_RT_TIER
