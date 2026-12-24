// bpath_routing.c -- Real-world road-network routing over monotone Radix16:
//   * FIFO Time-Dependent Routing: bpath_profile (validated slope >= -1.0
//     including periodic wrap-around), bpath_solve_time_dependent*, and
//     bpath_shortest_path_time_dependent*.
//   * Edge-Based Turn Restrictions & Penalties: bpath_turn_table (sorted
//     compact rule table + 4096-bit L1 (u, v) approach filter + global U-turn
//     penalty) and bpath_shortest_path_with_turns* operating directly on CSR
//     arc states 0..m with zero line-graph memory blowup (supports P-loops).

#include "bpath_internal.h"

#if BPATH_HAVE_X86_SIMD
#include <immintrin.h>
#endif

#define BP_TWO_POW_52 4503599627370496.0

static inline uint32_t turn_uv_hash(node_t u, node_t v) {
  uint64_t mix = ((uint64_t)u * UINT64_C(0x9E3779B97F4A7C15)) ^
                 ((uint64_t)v * UINT64_C(0xBF58476D1CE4E5B9));
  return (uint32_t)(mix >> 52); // 0..4095
}

static inline double rt_rem_period(double t, double period) {
  double q = t / period;
  if (q >= 0.0 && q < BP_TWO_POW_52) {
    double k = (double)(uint64_t)q;
    double r = t - k * period;
    if (r >= period)
      r -= period;
    else if (r < 0.0)
      r = 0.0;
    return r;
  }
  if (q > -BP_TWO_POW_52 && q < 0.0) {
    double k = (double)(int64_t)q;
    double r = t - k * period;
    if (r < 0.0) {
      r += period;
      if (r >= period)
        r = 0.0;
    }
    return r;
  }
  return 0.0;
}

static int cmp_profile_pt(const void *a, const void *b) {
  double ta = ((const bpath_profile_point *)a)->t;
  double tb = ((const bpath_profile_point *)b)->t;
  return (ta > tb) - (ta < tb);
}

// ---- FIFO Piecewise-Linear Travel-Time Profile ----------------------------

bpath_status bpath_profile_create(const bpath_profile_point *pts, size_t len,
                                  double period, bpath_profile *out) {
  if (out == NULL)
    return BPATH_ERR_NULL_OUT;
  memset(out, 0, sizeof(*out));
  if (pts == NULL || len == 0u)
    return BPATH_ERR_INVALID_WEIGHT;
  if (!isfinite(period) || period < 0.0)
    return BPATH_ERR_INVALID_WEIGHT;

  const int periodic = (period > 0.0);
  for (size_t i = 0; i < len; i++) {
    double t = pts[i].t;
    double w = pts[i].w;
    if (!isfinite(t) || !isfinite(w) || w < 0.0)
      return BPATH_ERR_INVALID_WEIGHT;
    if (periodic && (t < 0.0 || t > period))
      return BPATH_ERR_INVALID_WEIGHT;
  }

  bpath_profile_point *buf =
      (bpath_profile_point *)xmalloc(sizeof(bpath_profile_point) * len);
  memcpy(buf, pts, sizeof(bpath_profile_point) * len);
  if (len > 1u)
    qsort(buf, len, sizeof(bpath_profile_point), cmp_profile_pt);

  for (size_t i = 0; i + 1u < len; i++) {
    double dt = buf[i + 1u].t - buf[i].t;
    if (dt <= 0.0) {
      free(buf);
      return BPATH_ERR_INVALID_WEIGHT;
    }
    double scale = (dt > 1.0) ? dt : 1.0;
    if ((buf[i + 1u].w - buf[i].w) + dt < -1e-12 * scale) {
      free(buf);
      return BPATH_ERR_INVALID_WEIGHT;
    }
  }

  if (periodic) {
    double t_first = buf[0].t;
    double w_first = buf[0].w;
    double t_last = buf[len - 1u].t;
    double w_last = buf[len - 1u].w;
    double wrap_dt = (period - t_last) + t_first;
    double scale = (wrap_dt > 1.0) ? wrap_dt : 1.0;
    if ((w_first - w_last) + wrap_dt < -1e-12 * scale) {
      free(buf);
      return BPATH_ERR_INVALID_WEIGHT;
    }
  }

  out->pts = buf;
  out->len = len;
  out->period = period;
  return BPATH_OK;
}

void bpath_profile_free(bpath_profile *p) {
  if (p == NULL)
    return;
  free(p->pts);
  memset(p, 0, sizeof(*p));
}

static inline size_t profile_upper_bound(const bpath_profile_point *pts,
                                         size_t len, double t) {
  size_t lo = 0u;
  size_t hi = len;
  while (lo < hi) {
    size_t mid = lo + ((hi - lo) >> 1);
    if (pts[mid].t <= t)
      lo = mid + 1u;
    else
      hi = mid;
  }
  return lo;
}

double bpath_profile_eval(const bpath_profile *p, double depart_t) {
  if (p == NULL || p->pts == NULL || p->len == 0u)
    return 0.0;
  size_t len = p->len;
  if (len == 1u)
    return p->pts[0].w;

  if (p->period > 0.0) {
    double period = p->period;
    double t = rt_rem_period(depart_t, period);
    double t_first = p->pts[0].t;
    double w_first = p->pts[0].w;
    double t_last = p->pts[len - 1u].t;
    double w_last = p->pts[len - 1u].w;
    if (t >= t_last || t < t_first) {
      double wrap_dt = (period - t_last) + t_first;
      if (wrap_dt <= 0.0)
        return w_first;
      double elapsed = (t >= t_last) ? (t - t_last) : ((period - t_last) + t);
      double v = w_last + (w_first - w_last) * (elapsed / wrap_dt);
      return (v > 0.0) ? v : 0.0;
    }
    size_t idx = profile_upper_bound(p->pts, len, t);
    if (idx == 0u)
      return w_first;
    if (idx >= len)
      return w_last;
    double t0 = p->pts[idx - 1u].t;
    double w0 = p->pts[idx - 1u].w;
    double t1 = p->pts[idx].t;
    double w1 = p->pts[idx].w;
    double v = w0 + (w1 - w0) * ((t - t0) / (t1 - t0));
    return (v > 0.0) ? v : 0.0;
  }

  if (depart_t <= p->pts[0].t)
    return p->pts[0].w;
  if (depart_t >= p->pts[len - 1u].t)
    return p->pts[len - 1u].w;
  size_t idx = profile_upper_bound(p->pts, len, depart_t);
  double t0 = p->pts[idx - 1u].t;
  double w0 = p->pts[idx - 1u].w;
  double t1 = p->pts[idx].t;
  double w1 = p->pts[idx].w;
  double v = w0 + (w1 - w0) * ((depart_t - t0) / (t1 - t0));
  return (v > 0.0) ? v : 0.0;
}

// ---- TurnTable ------------------------------------------------------------

static int cmp_turn_rule(const void *a, const void *b) {
  const bpath_turn_rule *ra = (const bpath_turn_rule *)a;
  const bpath_turn_rule *rb = (const bpath_turn_rule *)b;
  if (ra->u != rb->u)
    return (ra->u > rb->u) - (ra->u < rb->u);
  if (ra->v != rb->v)
    return (ra->v > rb->v) - (ra->v < rb->v);
  return (ra->w > rb->w) - (ra->w < rb->w);
}

bpath_status bpath_turn_table_create(const bpath_turn_rule *rules, size_t len,
                                     weight_t u_turn_penalty,
                                     bpath_turn_table *out) {
  if (out == NULL)
    return BPATH_ERR_NULL_OUT;
  memset(out, 0, sizeof(*out));
  if (isnan(u_turn_penalty) || u_turn_penalty < (weight_t)0.0)
    return BPATH_ERR_INVALID_WEIGHT;
  if (len > 0u && rules == NULL)
    return BPATH_ERR_BAD_ARG;

  for (size_t i = 0; i < len; i++) {
    if (isnan(rules[i].penalty) || rules[i].penalty < (weight_t)0.0)
      return BPATH_ERR_INVALID_WEIGHT;
  }

  bpath_turn_rule *buf = NULL;
  size_t dedup_len = 0u;
  if (len > 0u) {
    buf = (bpath_turn_rule *)xmalloc(sizeof(bpath_turn_rule) * len);
    memcpy(buf, rules, sizeof(bpath_turn_rule) * len);
    if (len > 1u)
      qsort(buf, len, sizeof(bpath_turn_rule), cmp_turn_rule);

    dedup_len = 1u;
    for (size_t i = 1u; i < len; i++) {
      bpath_turn_rule *last = &buf[dedup_len - 1u];
      if (last->u == buf[i].u && last->v == buf[i].v && last->w == buf[i].w) {
        if (buf[i].penalty > last->penalty)
          last->penalty = buf[i].penalty;
      } else {
        buf[dedup_len++] = buf[i];
      }
    }
    for (size_t i = 0u; i < dedup_len; i++) {
      uint32_t h = turn_uv_hash(buf[i].u, buf[i].v);
      out->uv_filter[h >> 6] |= (UINT64_C(1) << (h & 63u));
    }
  }

  out->rules = buf;
  out->len = dedup_len;
  out->u_turn_penalty = u_turn_penalty;
  return BPATH_OK;
}

void bpath_turn_table_free(bpath_turn_table *tt) {
  if (tt == NULL)
    return;
  free(tt->rules);
  memset(tt, 0, sizeof(*tt));
}

weight_t bpath_turn_table_penalty(const bpath_turn_table *tt, node_t u,
                                  node_t v, node_t w) {
  if (tt == NULL)
    return (weight_t)0.0;
  if (tt->len > 0u) {
    uint32_t h = turn_uv_hash(u, v);
    if ((tt->uv_filter[h >> 6] & (UINT64_C(1) << (h & 63u))) != 0ull) {
      size_t lo = 0u;
      size_t hi = tt->len;
      while (lo < hi) {
        size_t mid = lo + ((hi - lo) >> 1);
        const bpath_turn_rule *r = &tt->rules[mid];
        if (r->u < u || (r->u == u && (r->v < v || (r->v == v && r->w < w)))) {
          lo = mid + 1u;
        } else if (r->u == u && r->v == v && r->w == w) {
          return r->penalty;
        } else {
          hi = mid;
        }
      }
    }
  }
  return (u == w) ? tt->u_turn_penalty : (weight_t)0.0;
}

// ---- Monomorphized Tier Instantiations (base, AVX2, AVX-512VL) ------------

#define BP_RT_TIER BP_TIER_SIMD128
#define BP_RT_ATTR
#define BP_RTFN(id) bp_rt_base_##id
#include "bpath_routing_inc.h"
#undef BP_RT_TIER
#undef BP_RT_ATTR
#undef BP_RTFN

#if BPATH_HAVE_X86_TARGET_ATTR
#define BP_RT_TIER BP_TIER_AVX2
#define BP_RT_ATTR BPATH_TARGET_AVX2
#define BP_RTFN(id) bp_rt_avx2_##id
#include "bpath_routing_inc.h"
#undef BP_RT_TIER
#undef BP_RT_ATTR
#undef BP_RTFN

#define BP_RT_TIER BP_TIER_AVX512
#define BP_RT_ATTR BPATH_TARGET_AVX512
#define BP_RTFN(id) bp_rt_avx512_##id
#include "bpath_routing_inc.h"
#undef BP_RT_TIER
#undef BP_RT_ATTR
#undef BP_RTFN
#endif

// ---- Runtime Dispatchers --------------------------------------------------

static bpath_status solve_td_run(dmmsy_workspace *owner, const CSRGraph *g,
                                 const node_t *src, node_t len_src,
                                 weight_t departure_time,
                                 bpath_travel_time_fn tt_fn, void *user_ctx,
                                 weight_t *arrival_out, node_t *pr_out,
                                 bpath_result *res_out) {
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (arrival_out == NULL)
    return BPATH_ERR_NULL_OUT;
  if (len_src == 0u)
    return BPATH_ERR_NO_SEEDS;
  if (src == NULL)
    return BPATH_ERR_NULL_SEEDS;
  if (tt_fn == NULL)
    return BPATH_ERR_BAD_ARG;
  if (!isfinite(departure_time) || departure_time < (weight_t)0.0)
    return BPATH_ERR_INVALID_SEED_POTENTIALS;
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");

  BPathWS *ws = bpath_ws_acquire(owner, g->n);
#if BPATH_HAVE_X86_TARGET_ATTR
  uint8_t tier = bpath_max_supported_tier();
  if (tier >= BPATH_K_AVX512)
    return bp_rt_avx512_solve_td_tier(ws, g, src, len_src, departure_time,
                                      tt_fn, user_ctx, arrival_out, pr_out,
                                      res_out);
  if (tier >= BPATH_K_AVX2)
    return bp_rt_avx2_solve_td_tier(ws, g, src, len_src, departure_time, tt_fn,
                                    user_ctx, arrival_out, pr_out, res_out);
#endif
  return bp_rt_base_solve_td_tier(ws, g, src, len_src, departure_time, tt_fn,
                                  user_ctx, arrival_out, pr_out, res_out);
}

static bpath_status
sp_td_run(dmmsy_workspace *owner, const CSRGraph *g, node_t start, node_t goal,
          weight_t departure_time, bpath_travel_time_fn tt_fn, void *user_ctx,
          node_t *path_buf, node_t path_cap, bpath_path_result *out) {
  if (g == NULL)
    return BPATH_ERR_NULL_GRAPH;
  if (out == NULL)
    return BPATH_ERR_NULL_OUT;
  if (path_buf == NULL && path_cap > 0u)
    return BPATH_ERR_NULL_OUT;
  if (tt_fn == NULL)
    return BPATH_ERR_BAD_ARG;
  if (!isfinite(departure_time) || departure_time < (weight_t)0.0)
    return BPATH_ERR_INVALID_SEED_POTENTIALS;
  assert(dmmsy_graph_ok(g) && "malformed CSR: see dmmsy_graph_ok");
  if (start >= g->n)
    return BPATH_ERR_BAD_SOURCE;
  if (goal >= g->n)
    return BPATH_ERR_BAD_TARGET;

  if (start == goal) {
    out->found = 1;
    out->dist = bpath_canon_zero(departure_time);
    out->path_len = 1u;
    if (path_buf != NULL) {
      if (path_cap < 1u)
        return BPATH_ERR_TRUNCATED;
      path_buf[0] = start;
    }
    return BPATH_OK;
  }

  BPathWS *ws = bpath_ws_acquire(owner, g->n);
#if BPATH_HAVE_X86_TARGET_ATTR
  uint8_t tier = bpath_max_supported_tier();
  if (tier >= BPATH_K_AVX512)
    return bp_rt_avx512_sp_td_tier(ws, g, start, goal, departure_time, tt_fn,
                                   user_ctx, path_buf, path_cap, out);
  if (tier >= BPATH_K_AVX2)
    return bp_rt_avx2_sp_td_tier(ws, g, start, goal, departure_time, tt_fn,
                                 user_ctx, path_buf, path_cap, out);
#endif
  return bp_rt_base_sp_td_tier(ws, g, start, goal, departure_time, tt_fn,
                               user_ctx, path_buf, path_cap, out);
}

static bpath_status sp_turns_run(dmmsy_workspace *owner, const CSRGraph *g,
                                 const bpath_turn_table *turns, node_t start,
                                 node_t goal, node_t *path_buf, node_t path_cap,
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
  const uint64_t *nbr_vw = bpath_peek_cached_nbr_vw(ws, g);
#if BPATH_HAVE_X86_TARGET_ATTR
  uint8_t tier = bpath_max_supported_tier();
  if (tier >= BPATH_K_AVX512)
    return bp_rt_avx512_sp_turns_tier(ws, g, nbr_vw, turns, start, goal,
                                      path_buf, path_cap, out);
  if (tier >= BPATH_K_AVX2)
    return bp_rt_avx2_sp_turns_tier(ws, g, nbr_vw, turns, start, goal, path_buf,
                                    path_cap, out);
#endif
  return bp_rt_base_sp_turns_tier(ws, g, nbr_vw, turns, start, goal, path_buf,
                                  path_cap, out);
}

// ---- Public entry points --------------------------------------------------

bpath_status bpath_solve_time_dependent_ws(
    bpath_workspace *ws, const bpath_graph *g, const node_t *src,
    node_t len_src, weight_t departure_time, bpath_travel_time_fn tt_fn,
    void *user_ctx, weight_t *arrival_out, node_t *pr_out,
    bpath_result *res_out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return solve_td_run(ws, g, src, len_src, departure_time, tt_fn, user_ctx,
                      arrival_out, pr_out, res_out);
}

bpath_status bpath_solve_time_dependent(const bpath_graph *g, const node_t *src,
                                        node_t len_src, weight_t departure_time,
                                        bpath_travel_time_fn tt_fn,
                                        void *user_ctx, weight_t *arrival_out,
                                        node_t *pr_out, bpath_result *res_out) {
  return solve_td_run(dmmsy_ws_thread_or(NULL), g, src, len_src, departure_time,
                      tt_fn, user_ctx, arrival_out, pr_out, res_out);
}

bpath_status bpath_shortest_path_time_dependent_ws(
    bpath_workspace *ws, const bpath_graph *g, node_t start, node_t goal,
    weight_t departure_time, bpath_travel_time_fn tt_fn, void *user_ctx,
    node_t *path_buf, node_t path_cap, bpath_path_result *out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return sp_td_run(ws, g, start, goal, departure_time, tt_fn, user_ctx,
                   path_buf, path_cap, out);
}

bpath_status bpath_shortest_path_time_dependent(
    const bpath_graph *g, node_t start, node_t goal, weight_t departure_time,
    bpath_travel_time_fn tt_fn, void *user_ctx, node_t *path_buf,
    node_t path_cap, bpath_path_result *out) {
  return sp_td_run(dmmsy_ws_thread_or(NULL), g, start, goal, departure_time,
                   tt_fn, user_ctx, path_buf, path_cap, out);
}

bpath_status
bpath_shortest_path_with_turns_ws(bpath_workspace *ws, const bpath_graph *g,
                                  const bpath_turn_table *turns, node_t start,
                                  node_t goal, node_t *path_buf,
                                  node_t path_cap, bpath_path_result *out) {
  if (ws == NULL)
    return BPATH_ERR_NULL_WORKSPACE;
  return sp_turns_run(ws, g, turns, start, goal, path_buf, path_cap, out);
}

bpath_status bpath_shortest_path_with_turns(const bpath_graph *g,
                                            const bpath_turn_table *turns,
                                            node_t start, node_t goal,
                                            node_t *path_buf, node_t path_cap,
                                            bpath_path_result *out) {
  return sp_turns_run(dmmsy_ws_thread_or(NULL), g, turns, start, goal, path_buf,
                      path_cap, out);
}
