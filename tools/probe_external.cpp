// probe_external.cpp -- Real-world graph & external C++/Boost baseline probe.
//
// Compares bpath against four baselines on identical pre-built CSR
// representations:
//   1. bpath                      (bpath_sssp_ws / bpath_solve_ws /
//   bpath_query_sparse_ws)
//   2. dijkstra_ref               (C 4-ary heap baseline, dijkstra_ref_ws)
//   3. std::priority_queue        (C++ standard binary heap over CSRGraph)
//   4. boost::heap::pairing_heap  (Boost Pairing Heap over CSRGraph)
//   5. boost::dijkstra_shortest_paths (Boost.Graph compressed_sparse_row_graph)
//
// Workloads:
//   - SSSP across real-world graphs in --data-dir:
//       USA-road-d.NY.gr, USA-road-d.BAY.gr (9th DIMACS)
//       belgium_osm.mtx                     (DIMACS10 / SuiteSparse)
//       roadNet-CA.txt, web-Google.txt      (SNAP)
//   - Real-road non-SSSP sparse isochrones & multi-source Voronoi
//   (USA-road-d.NY)
//   - Synthetic --self-test exercising all 3 file formats & parity invariants

#include "../include/bpath.h"

#include <boost/graph/compressed_sparse_row_graph.hpp>
#include <boost/graph/dijkstra_shortest_paths.hpp>
#include <boost/heap/pairing_heap.hpp>
#include <boost/property_map/property_map.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <limits>
#include <queue>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

struct EdgeProp {
  double weight;
};

using BoostCSR =
    boost::compressed_sparse_row_graph<boost::directedS, boost::no_property,
                                       EdgeProp, boost::no_property, node_t,
                                       node_t>;

struct RawEdge {
  node_t u;
  node_t v;
  double w;
};

struct OwnedCSR {
  CSRGraph g{};
  std::vector<node_t> offset;
  std::vector<Edge> edges;
  std::vector<std::pair<node_t, node_t>> boost_arcs;
  std::vector<EdgeProp> boost_props;
};

static double now_ms() {
  using clk = std::chrono::steady_clock;
  static const auto t0 = clk::now();
  return std::chrono::duration<double, std::milli>(clk::now() - t0).count();
}

static OwnedCSR build_csr_from_raw(node_t n, std::vector<RawEdge> &raw) {
  std::sort(raw.begin(), raw.end(), [](const RawEdge &a, const RawEdge &b) {
    if (a.u != b.u)
      return a.u < b.u;
    if (a.v != b.v)
      return a.v < b.v;
    return a.w < b.w;
  });

  OwnedCSR out;
  out.offset.assign(static_cast<size_t>(n) + 1u, 0u);
  for (const auto &e : raw) {
    if (e.u < n && e.v < n)
      out.offset[static_cast<size_t>(e.u) + 1u]++;
  }
  for (node_t i = 0; i < n; i++) {
    out.offset[static_cast<size_t>(i) + 1u] += out.offset[i];
  }

  node_t m = out.offset[n];
  out.edges.resize(m);
  out.boost_arcs.resize(m);
  out.boost_props.resize(m);

  std::vector<node_t> cursor = out.offset;
  double sum_w = 0.0;
  for (const auto &e : raw) {
    if (e.u >= n || e.v >= n)
      continue;
    node_t idx = cursor[e.u]++;
    out.edges[idx].v = e.v;
    out.edges[idx].w = static_cast<weight_t>(e.w);
    out.boost_arcs[idx] = {e.u, e.v};
    out.boost_props[idx] = {e.w};
    sum_w += e.w;
  }

  out.g.n = n;
  out.g.m = m;
  out.g.offset = out.offset.data();
  out.g.edges = out.edges.data();
  out.g.mean_weight = m > 0 ? static_cast<weight_t>(sum_w / m) : 0.0;
  return out;
}

static bool load_dimacs_gr(const std::string &path, OwnedCSR &out) {
  std::ifstream in(path);
  if (!in)
    return false;
  std::string line;
  node_t n = 0;
  std::vector<RawEdge> raw;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == 'c')
      continue;
    if (line[0] == 'p') {
      std::istringstream iss(line);
      std::string p, sp;
      node_t m_hint = 0;
      if (iss >> p >> sp >> n >> m_hint) {
        raw.reserve(m_hint);
      }
    } else if (line[0] == 'a') {
      const char *s = line.c_str() + 1;
      char *end = nullptr;
      unsigned long u = std::strtoul(s, &end, 10);
      unsigned long v = std::strtoul(end, &end, 10);
      double w = std::strtod(end, &end);
      if (u > 0 && v > 0 && w >= 0.0) {
        raw.push_back(
            {static_cast<node_t>(u - 1), static_cast<node_t>(v - 1), w});
        if (u > n)
          n = static_cast<node_t>(u);
        if (v > n)
          n = static_cast<node_t>(v);
      }
    }
  }
  if (n == 0)
    return false;
  out = build_csr_from_raw(n, raw);
  return true;
}

static bool load_mtx(const std::string &path, OwnedCSR &out) {
  std::ifstream in(path);
  if (!in)
    return false;
  std::string line;
  if (!std::getline(in, line))
    return false;
  bool symmetric = (line.find("symmetric") != std::string::npos);
  bool pattern = (line.find("pattern") != std::string::npos);
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '%')
      continue;
    break;
  }
  node_t rows = 0, cols = 0, nnz = 0;
  {
    std::istringstream iss(line);
    if (!(iss >> rows >> cols >> nnz))
      return false;
  }
  node_t n = std::max(rows, cols);
  std::vector<RawEdge> raw;
  raw.reserve(symmetric ? static_cast<size_t>(nnz) * 2u : nnz);
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '%')
      continue;
    const char *s = line.c_str();
    char *end = nullptr;
    unsigned long u = std::strtoul(s, &end, 10);
    unsigned long v = std::strtoul(end, &end, 10);
    double w = 1.0;
    if (!pattern) {
      char *wend = nullptr;
      double parsed = std::strtod(end, &wend);
      if (wend != end && parsed > 0.0)
        w = std::fabs(parsed);
    }
    if (u > 0 && v > 0) {
      node_t uu = static_cast<node_t>(u - 1);
      node_t vv = static_cast<node_t>(v - 1);
      raw.push_back({uu, vv, w});
      if (symmetric && uu != vv)
        raw.push_back({vv, uu, w});
    }
  }
  out = build_csr_from_raw(n, raw);
  return true;
}

static bool load_snap_txt(const std::string &path, OwnedCSR &out) {
  std::ifstream in(path);
  if (!in)
    return false;
  std::string line;
  std::vector<std::pair<uint64_t, uint64_t>> pairs;
  std::vector<uint64_t> ids;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    const char *s = line.c_str();
    char *end = nullptr;
    uint64_t u = std::strtoull(s, &end, 10);
    if (end == s)
      continue;
    uint64_t v = std::strtoull(end, &end, 10);
    pairs.emplace_back(u, v);
    ids.push_back(u);
    ids.push_back(v);
  }
  if (pairs.empty())
    return false;
  std::sort(ids.begin(), ids.end());
  ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
  auto remap = [&](uint64_t x) -> node_t {
    return static_cast<node_t>(std::lower_bound(ids.begin(), ids.end(), x) -
                               ids.begin());
  };
  std::vector<RawEdge> raw;
  raw.reserve(pairs.size());
  for (const auto &p : pairs) {
    raw.push_back({remap(p.first), remap(p.second), 1.0});
  }
  out = build_csr_from_raw(static_cast<node_t>(ids.size()), raw);
  return true;
}

static void run_std_pq(const CSRGraph &g, const node_t *src,
                       const weight_t *seed_d, node_t len_src,
                       std::vector<double> &d_out) {
  std::fill(d_out.begin(), d_out.end(), WEIGHT_MAX);
  using Item = std::pair<double, node_t>;
  std::priority_queue<Item, std::vector<Item>, std::greater<Item>> pq;
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    double sd = seed_d ? static_cast<double>(seed_d[i]) : 0.0;
    if (sd < d_out[s]) {
      d_out[s] = sd;
      pq.emplace(sd, s);
    }
  }
  while (!pq.empty()) {
    auto [du, u] = pq.top();
    pq.pop();
    if (du > d_out[u])
      continue;
    node_t beg = g.offset[u];
    node_t end = g.offset[u + 1];
    for (node_t ei = beg; ei < end; ei++) {
      node_t v = g.edges[ei].v;
      double nd = du + static_cast<double>(g.edges[ei].w);
      if (nd < d_out[v]) {
        d_out[v] = nd;
        pq.emplace(nd, v);
      }
    }
  }
}

struct PairingItem {
  double d;
  node_t v;
  bool operator>(const PairingItem &o) const {
    return d > o.d;
  }
};

using PairingHeap =
    boost::heap::pairing_heap<PairingItem,
                              boost::heap::compare<std::greater<PairingItem>>>;

static void run_boost_pairing(const CSRGraph &g, const node_t *src,
                              const weight_t *seed_d, node_t len_src,
                              std::vector<double> &d_out,
                              std::vector<PairingHeap::handle_type> &handles,
                              std::vector<uint8_t> &in_heap) {
  std::fill(d_out.begin(), d_out.end(), WEIGHT_MAX);
  std::fill(in_heap.begin(), in_heap.end(), 0u);
  PairingHeap pq;
  for (node_t i = 0; i < len_src; i++) {
    node_t s = src[i];
    double sd = seed_d ? static_cast<double>(seed_d[i]) : 0.0;
    if (sd < d_out[s]) {
      d_out[s] = sd;
      if (!in_heap[s]) {
        handles[s] = pq.push({sd, s});
        in_heap[s] = 1u;
      } else {
        pq.increase(handles[s], {sd, s});
      }
    }
  }
  while (!pq.empty()) {
    PairingItem top = pq.top();
    pq.pop();
    node_t u = top.v;
    in_heap[u] = 0u;
    node_t beg = g.offset[u];
    node_t end = g.offset[u + 1];
    for (node_t ei = beg; ei < end; ei++) {
      node_t v = g.edges[ei].v;
      double nd = top.d + static_cast<double>(g.edges[ei].w);
      if (nd < d_out[v]) {
        d_out[v] = nd;
        if (!in_heap[v]) {
          handles[v] = pq.push({nd, v});
          in_heap[v] = 1u;
        } else {
          pq.increase(handles[v], {nd, v});
        }
      }
    }
  }
}

static void run_boost_graph_csr(const BoostCSR &bg, node_t src,
                                std::vector<double> &d_out) {
  std::fill(d_out.begin(), d_out.end(), WEIGHT_MAX);
  auto dmap = boost::make_iterator_property_map(
      d_out.data(), boost::get(boost::vertex_index, bg));
  boost::dijkstra_shortest_paths(
      bg, src,
      boost::weight_map(boost::get(&EdgeProp::weight, bg))
          .distance_map(dmap)
          .distance_inf(WEIGHT_MAX));
}

static node_t pick_well_connected_source(const CSRGraph &g, bpath_workspace *ws,
                                         std::vector<double> &tmp_d) {
  node_t fallback = dmmsy_source_with_arcs(&g);
  node_t best_src = fallback;
  node_t best_reach = 0;
  node_t probes = 0;
  for (node_t cand = 0; cand < g.n && probes < 8; cand++) {
    if (g.offset[cand + 1] == g.offset[cand])
      continue;
    probes++;
    bpath_opts opts = bpath_opts_default();
    bpath_result res{};
    bpath_status st = bpath_solve_ws(ws, &g, &cand, nullptr, 1, &opts,
                                     tmp_d.data(), nullptr, nullptr, &res);
    if (st != BPATH_OK)
      continue;
    if (res.settled_count > best_reach) {
      best_reach = res.settled_count;
      best_src = cand;
    }
    if (best_reach >= g.n / 4u)
      break;
  }
  return best_src;
}

static void verify_parity(const char *label, const std::vector<double> &ref,
                          const std::vector<double> &cand) {
  if (ref.size() != cand.size()) {
    std::fprintf(stderr, "FATAL: size mismatch for %s\n", label);
    std::exit(1);
  }
  for (size_t i = 0; i < ref.size(); i++) {
    bool r_inf = (ref[i] >= WEIGHT_MAX * 0.5);
    bool c_inf = (cand[i] >= WEIGHT_MAX * 0.5);
    if (r_inf != c_inf) {
      std::fprintf(
          stderr,
          "FATAL: reachability mismatch for %s at v=%zu (ref=%g cand=%g)\n",
          label, i, ref[i], cand[i]);
      std::exit(1);
    }
    if (!r_inf) {
      double diff = std::fabs(ref[i] - cand[i]);
      double tol = 1e-6 * std::max(1.0, ref[i]);
      if (diff > tol) {
        std::fprintf(
            stderr,
            "FATAL: distance mismatch for %s at v=%zu (ref=%.9g cand=%.9g)\n",
            label, i, ref[i], cand[i]);
        std::exit(1);
      }
    }
  }
}

static double median_of(std::vector<double> &v) {
  std::sort(v.begin(), v.end());
  return v[v.size() / 2u];
}

struct GraphBenchmarkResult {
  std::string name;
  node_t n;
  node_t m;
  node_t src;
  node_t reachable;
  std::string exec;
  double bp_ms;
  double dij_ms;
  double stdpq_ms;
  double bheap_ms;
  double bgl_ms;
};

static GraphBenchmarkResult bench_graph(const std::string &name,
                                        const OwnedCSR &owned, int reps,
                                        bpath_workspace *ws_bp,
                                        dmmsy_workspace *ws_dij) {
  const CSRGraph &g = owned.g;
  BoostCSR bg(boost::edges_are_unsorted_multi_pass, owned.boost_arcs.begin(),
              owned.boost_arcs.end(), owned.boost_props.begin(), g.n);

  std::vector<double> d_ref(g.n), d_bp(g.n), d_pq(g.n), d_bh(g.n), d_bgl(g.n);
  std::vector<PairingHeap::handle_type> handles(g.n);
  std::vector<uint8_t> in_heap(g.n, 0u);

  node_t src = pick_well_connected_source(g, ws_bp, d_bp);

  // Warmup + parity verification across all 5 engines before any timing.
  if (dijkstra_ref_ws(ws_dij, &g, src, d_ref.data(), nullptr) != DMMSY_OK) {
    std::fprintf(stderr, "FATAL: dijkstra_ref_ws failed on %s\n", name.c_str());
    std::exit(1);
  }
  bpath_opts opts = bpath_opts_default();
  bpath_result res{};
  if (bpath_solve_ws(ws_bp, &g, &src, nullptr, 1, &opts, d_bp.data(), nullptr,
                     nullptr, &res) != BPATH_OK) {
    std::fprintf(stderr, "FATAL: bpath_solve_ws failed on %s\n", name.c_str());
    std::exit(1);
  }
  run_std_pq(g, &src, nullptr, 1, d_pq);
  run_boost_pairing(g, &src, nullptr, 1, d_bh, handles, in_heap);
  run_boost_graph_csr(bg, src, d_bgl);

  verify_parity("bpath", d_ref, d_bp);
  verify_parity("std::priority_queue", d_ref, d_pq);
  verify_parity("boost::heap::pairing_heap", d_ref, d_bh);
  verify_parity("boost::dijkstra_shortest_paths", d_ref, d_bgl);

  std::vector<double> ts_bp(reps), ts_dij(reps), ts_pq(reps), ts_bh(reps),
      ts_bgl(reps);
  for (int r = 0; r < reps; r++) {
    for (int step = 0; step < 5; step++) {
      int eng = (r + step) % 5;
      if (eng == 0) {
        double t0 = now_ms();
        bpath_sssp_ws(ws_bp, &g, src, d_bp.data(), nullptr);
        ts_bp[r] = now_ms() - t0;
      } else if (eng == 1) {
        double t0 = now_ms();
        dijkstra_ref_ws(ws_dij, &g, src, d_ref.data(), nullptr);
        ts_dij[r] = now_ms() - t0;
      } else if (eng == 2) {
        double t0 = now_ms();
        run_std_pq(g, &src, nullptr, 1, d_pq);
        ts_pq[r] = now_ms() - t0;
      } else if (eng == 3) {
        double t0 = now_ms();
        run_boost_pairing(g, &src, nullptr, 1, d_bh, handles, in_heap);
        ts_bh[r] = now_ms() - t0;
      } else {
        double t0 = now_ms();
        run_boost_graph_csr(bg, src, d_bgl);
        ts_bgl[r] = now_ms() - t0;
      }
    }
  }

  return GraphBenchmarkResult{
      name,
      g.n,
      g.m,
      src,
      res.settled_count,
      bpath_executor_str(res.executor_used),
      median_of(ts_bp),
      median_of(ts_dij),
      median_of(ts_pq),
      median_of(ts_bh),
      median_of(ts_bgl),
  };
}

static void bench_road_nonsssp(const std::string &name, const OwnedCSR &owned,
                               int reps, bpath_workspace *ws_bp,
                               dmmsy_workspace *ws_dij) {
  const CSRGraph &g = owned.g;
  std::vector<double> d_ref(g.n), d_pq(g.n), d_bh(g.n), d_bp(g.n);
  std::vector<PairingHeap::handle_type> handles(g.n);
  std::vector<uint8_t> in_heap(g.n, 0u);
  node_t src = dmmsy_source_with_arcs(&g);

  // Measure full reference Dijkstra baseline once for budget calibration.
  if (dijkstra_ref_ws(ws_dij, &g, src, d_ref.data(), nullptr) != DMMSY_OK)
    std::exit(1);

  std::vector<double> reachable_d;
  reachable_d.reserve(g.n);
  for (node_t i = 0; i < g.n; i++) {
    if (d_ref[i] < WEIGHT_MAX * 0.5)
      reachable_d.push_back(d_ref[i]);
  }
  std::sort(reachable_d.begin(), reachable_d.end());

  std::printf("\n## Non-SSSP Sparse Isochrones on %s (n=%u, m=%u)\n",
              name.c_str(), static_cast<unsigned>(g.n),
              static_cast<unsigned>(g.m));
  std::printf("%-10s %10s %11s %11s %11s %10s %9s\n", "target_k", "settled",
              "sparse_ms", "dij_full_ms", "speedup", "exec", "verified");

  std::vector<bpath_entry> out_buf(g.n);
  for (node_t target_k : {128u, 1024u, 8192u, 32768u}) {
    if (target_k >= reachable_d.size())
      continue;
    double B = reachable_d[target_k - 1u];
    bpath_opts opts = bpath_opts_default();
    opts.budget = static_cast<weight_t>(B);

    node_t out_len = 0;
    bpath_result res{};
    bpath_status st = bpath_query_sparse_ws(
        ws_bp, &g, &src, nullptr, 1, &opts, out_buf.data(),
        static_cast<node_t>(out_buf.size()), &out_len, &res);
    if (st != BPATH_OK) {
      std::fprintf(stderr, "FATAL: bpath_query_sparse_ws failed (%s)\n",
                   bpath_status_str(st));
      std::exit(1);
    }

    // Verify sparse output contains every in-budget vertex with exact distance.
    node_t expected = 0;
    for (node_t i = 0; i < g.n; i++) {
      if (d_ref[i] <= B)
        expected++;
    }
    if (out_len != expected) {
      std::fprintf(stderr, "FATAL: sparse count mismatch %u vs %u\n",
                   static_cast<unsigned>(out_len),
                   static_cast<unsigned>(expected));
      std::exit(1);
    }
    for (node_t i = 0; i < out_len; i++) {
      double diff =
          std::fabs(static_cast<double>(out_buf[i].d) - d_ref[out_buf[i].v]);
      if (diff > 1e-6 * std::max(1.0, d_ref[out_buf[i].v])) {
        std::fprintf(stderr, "FATAL: sparse distance mismatch at %u\n",
                     static_cast<unsigned>(out_buf[i].v));
        std::exit(1);
      }
    }

    std::vector<double> ts_sp(reps), ts_full(reps);
    for (int r = 0; r < reps; r++) {
      double t0 = now_ms();
      bpath_query_sparse_ws(ws_bp, &g, &src, nullptr, 1, &opts, out_buf.data(),
                            static_cast<node_t>(out_buf.size()), &out_len,
                            &res);
      ts_sp[r] = now_ms() - t0;

      t0 = now_ms();
      dijkstra_ref_ws(ws_dij, &g, src, d_ref.data(), nullptr);
      ts_full[r] = now_ms() - t0;
    }
    double ms_sp = median_of(ts_sp);
    double ms_full = median_of(ts_full);
    std::printf("%-10u %10u %11.4f %11.3f %10.1fx %10s %9s\n",
                static_cast<unsigned>(target_k), static_cast<unsigned>(out_len),
                ms_sp, ms_full, ms_full / ms_sp,
                bpath_executor_str(res.executor_used), "exact");
  }

  std::printf("\n## Multi-Source Voronoi (|S|=128) on %s\n", name.c_str());
  std::printf("%-12s %11s %11s %11s %9s %9s\n", "|S|", "bpath_ms", "std_pq_ms",
              "bheap_ms", "vs_pq", "vs_bheap");
  node_t k_seeds = 128u;
  if (g.n >= k_seeds) {
    std::vector<node_t> seeds(k_seeds);
    node_t step = g.n / k_seeds;
    for (node_t i = 0; i < k_seeds; i++)
      seeds[i] = i * step;

    bpath_opts opts = bpath_opts_default();
    bpath_result res{};
    if (bpath_solve_ws(ws_bp, &g, seeds.data(), nullptr, k_seeds, &opts,
                       d_bp.data(), nullptr, nullptr, &res) != BPATH_OK)
      std::exit(1);
    run_std_pq(g, seeds.data(), nullptr, k_seeds, d_pq);
    run_boost_pairing(g, seeds.data(), nullptr, k_seeds, d_bh, handles,
                      in_heap);
    verify_parity("voronoi bpath vs std::priority_queue", d_pq, d_bp);
    verify_parity("voronoi bpath vs boost::pairing_heap", d_pq, d_bh);

    std::vector<double> ts_bp(reps), ts_pq(reps), ts_bh(reps);
    for (int r = 0; r < reps; r++) {
      double t0 = now_ms();
      bpath_solve_ws(ws_bp, &g, seeds.data(), nullptr, k_seeds, &opts,
                     d_bp.data(), nullptr, nullptr, &res);
      ts_bp[r] = now_ms() - t0;

      t0 = now_ms();
      run_std_pq(g, seeds.data(), nullptr, k_seeds, d_pq);
      ts_pq[r] = now_ms() - t0;

      t0 = now_ms();
      run_boost_pairing(g, seeds.data(), nullptr, k_seeds, d_bh, handles,
                        in_heap);
      ts_bh[r] = now_ms() - t0;
    }
    double ms_bp = median_of(ts_bp);
    double ms_pq = median_of(ts_pq);
    double ms_bh = median_of(ts_bh);
    std::printf("%-12u %11.3f %11.3f %11.3f %8.2fx %8.2fx\n",
                static_cast<unsigned>(k_seeds), ms_bp, ms_pq, ms_bh,
                ms_pq / ms_bp, ms_bh / ms_bp);
  }
}

static int run_self_test() {
  const std::string p_gr = "/tmp/bpath_ext_test.gr";
  const std::string p_mtx = "/tmp/bpath_ext_test.mtx";
  const std::string p_txt = "/tmp/bpath_ext_test.txt";

  {
    std::ofstream f(p_gr);
    f << "c test DIMACS\np sp 6 8\n"
      << "a 1 2 5\na 1 3 12\na 2 3 4\na 2 4 9\n"
      << "a 3 5 3\na 4 6 2\na 5 4 1\na 5 6 10\n";
  }
  {
    std::ofstream f(p_mtx);
    f << "%%MatrixMarket matrix coordinate pattern symmetric\n"
      << "6 6 5\n1 2\n2 3\n3 4\n4 5\n5 6\n";
  }
  {
    std::ofstream f(p_txt);
    f << "# SNAP test with non-contiguous IDs\n"
      << "10 20\n20 30\n10 40\n40 30\n30 50\n";
  }

  bpath_workspace *ws_bp = bpath_workspace_create();
  dmmsy_workspace *ws_dij = dmmsy_workspace_create();

  OwnedCSR g_gr, g_mtx, g_txt;
  if (!load_dimacs_gr(p_gr, g_gr) || !load_mtx(p_mtx, g_mtx) ||
      !load_snap_txt(p_txt, g_txt)) {
    std::fprintf(stderr, "FAIL: self-test parser error\n");
    return 1;
  }

  auto r1 = bench_graph("self_gr", g_gr, 2, ws_bp, ws_dij);
  auto r2 = bench_graph("self_mtx", g_mtx, 2, ws_bp, ws_dij);
  auto r3 = bench_graph("self_txt", g_txt, 2, ws_bp, ws_dij);

  if (r1.n != 6 || r2.m != 10 || r3.n != 5) {
    std::fprintf(stderr, "FAIL: self-test dimension mismatch (%u, %u, %u)\n",
                 r1.n, r2.m, r3.n);
    return 1;
  }
  std::printf("OK: probe_external --self-test passed (gr/mtx/txt + all 5 "
              "engines verified)\n");

  bpath_workspace_destroy(ws_bp);
  dmmsy_workspace_destroy(ws_dij);
  std::remove(p_gr.c_str());
  std::remove(p_mtx.c_str());
  std::remove(p_txt.c_str());
  return 0;
}

} // namespace

int main(int argc, char **argv) {
  int reps = 5;
  std::string data_dir = "build/datasets";
  bool self_test = false;

  for (int i = 1; i < argc; i++) {
    if (std::strcmp(argv[i], "--self-test") == 0) {
      self_test = true;
    } else if (std::strcmp(argv[i], "--reps") == 0 && i + 1 < argc) {
      reps = std::max(1, std::atoi(argv[++i]));
    } else if (std::strcmp(argv[i], "--data-dir") == 0 && i + 1 < argc) {
      data_dir = argv[++i];
    }
  }

  if (self_test)
    return run_self_test();

  bpath_workspace *ws_bp = bpath_workspace_create();
  dmmsy_workspace *ws_dij = dmmsy_workspace_create();

  struct DatasetSpec {
    const char *name;
    const char *file;
    const char *fmt;
  };
  const DatasetSpec specs[] = {
      {"USA-road-d.NY", "USA-road-d.NY.gr", "gr"},
      {"USA-road-d.BAY", "USA-road-d.BAY.gr", "gr"},
      {"belgium_osm", "belgium_osm.mtx", "mtx"},
      {"roadNet-CA", "roadNet-CA.txt", "txt"},
      {"web-Google", "web-Google.txt", "txt"},
  };

  std::printf(
      "# probe_external (bpath vs C dijkstra_ref vs C++ std::priority_queue "
      "vs boost::pairing_heap vs boost::dijkstra_shortest_paths)\n");
  std::printf("# reps=%d data_dir=%s\n\n", reps, data_dir.c_str());
  std::printf("%-16s %9s %10s %10s %10s %9s %9s %9s %9s %9s %8s %8s\n", "graph",
              "n", "m", "reach", "exec", "bpath_ms", "dij4_ms", "stdpq_ms",
              "bheap_ms", "bgl_ms", "vs_dij4", "vs_bgl");

  std::vector<std::pair<std::string, OwnedCSR>> loaded;
  for (const auto &s : specs) {
    std::string path = data_dir + "/" + s.file;
    OwnedCSR owned;
    bool ok = false;
    if (std::strcmp(s.fmt, "gr") == 0)
      ok = load_dimacs_gr(path, owned);
    else if (std::strcmp(s.fmt, "mtx") == 0)
      ok = load_mtx(path, owned);
    else
      ok = load_snap_txt(path, owned);

    if (!ok) {
      std::fprintf(stderr, "WARN: skipping missing dataset %s\n", path.c_str());
      continue;
    }

    auto r = bench_graph(s.name, owned, reps, ws_bp, ws_dij);
    std::printf("%-16s %9u %10u %10u %10s %9.3f %9.3f %9.3f %9.3f %9.3f %7.2fx "
                "%7.2fx\n",
                r.name.c_str(), static_cast<unsigned>(r.n),
                static_cast<unsigned>(r.m), static_cast<unsigned>(r.reachable),
                r.exec.c_str(), r.bp_ms, r.dij_ms, r.stdpq_ms, r.bheap_ms,
                r.bgl_ms, r.dij_ms / r.bp_ms, r.bgl_ms / r.bp_ms);
    std::fflush(stdout);

    if (std::string(s.name) == "USA-road-d.NY" ||
        std::string(s.name) == "USA-road-d.BAY") {
      loaded.emplace_back(s.name, std::move(owned));
    }
  }

  // Note: restore raw pointers in moved OwnedCSR if any non-SSSP benchmark
  // runs.
  for (auto &kv : loaded) {
    kv.second.g.offset = kv.second.offset.data();
    kv.second.g.edges = kv.second.edges.data();
    bench_road_nonsssp(kv.first, kv.second, reps, ws_bp, ws_dij);
  }

  bpath_workspace_destroy(ws_bp);
  dmmsy_workspace_destroy(ws_dij);
  return 0;
}
