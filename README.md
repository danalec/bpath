<div align="center">

<img src="assets/banner.png" alt="bpath — Span-independent, exact bounded multi-source shortest paths in C99" width="100%">

<br/>

[![CI](https://github.com/danalec/bpath/actions/workflows/ci.yml/badge.svg)](https://github.com/danalec/bpath/actions/workflows/ci.yml)
[![CodeQL](https://github.com/danalec/bpath/actions/workflows/codeql.yml/badge.svg)](https://github.com/danalec/bpath/actions/workflows/codeql.yml)
[![License: AGPL-3.0 + Commercial](https://img.shields.io/badge/License-AGPL--3.0%20%2B%20Commercial-blue.svg)](LICENSE)
[![GitHub Stars](https://img.shields.io/github/stars/danalec/bpath?style=flat&color=yellow)](https://github.com/danalec/bpath/stargazers)

**[Paper (PDF)](paper/bpath.pdf)** &nbsp;·&nbsp; **[Conference PDF](paper/bpath_conference.pdf)** &nbsp;·&nbsp; **[Zenodo DOI](https://doi.org/10.5281/zenodo.25328477)** &nbsp;·&nbsp; **[FAQ (TL;DR)](FAQ.md)** &nbsp;·&nbsp; **[Dashboard](results/benchmark_results.html)** &nbsp;·&nbsp; **[Performance Ledger](docs/PERFORMANCE.md)** &nbsp;·&nbsp; **[Lean 4 Proofs](lean/README.md)**

<p>
  <sub>Pure C99 • Zero dependencies • Runtime <code>AVX-512VL</code> / <code>AVX2</code> / <code>SSE2</code> / <code>NEON</code> / <code>SWAR</code> • 34 Lean 4 theorems (zero <code>sorry</code>) • AGPL-3.0 + Commercial</sub>
</p>

</div>

---

**`bpath`** is an exact, zero-dependency C99 engine for **generalized bounded multi-source shortest paths** $\mathrm{BPath}(G, S, d_0, B, K, T)$ — where classic unbounded **SSSP** is just one special case ($S=\{s\},\ d_0=0,\ B=\infty,\ K=\infty,\ T=\emptyset$).

- **Beats a tuned 4-ary heap (`dij4`) and `Boost.Graph` CSR** on identical CSR graphs and flags (**1.75–2.71×** vs. `dij4`, **1.13–2.52×** vs. `Boost.Graph`, gap widens with $n$: `1.55×` at $10^3 \to$ `2.53×` at $10^6$).
- **Non-comparison queues, not a heap tweak:** replaces $\Theta(\log n)$ comparisons with bit-parallel `dial2` (2-level bitmap ring) and IEEE-754 `radix16` / `radix2` (`heap4` is only a tiny-ball cutoff for $K \le 64$).
- **Not the STOC 2025 $O(m \log^{2/3} n)$ algorithm:** that comparison–addition recursion lives separately in `src/duan7.c` as an empirical baseline (**2.0–3.2× slower** than a 4-ary heap).

### Pick the Query You Need

| Query (non-SSSP &amp; SSSP) | API | Speedup vs. baseline |
|---|---|---:|
| **Travel-time isochrones** ($B < \infty$) | `bpath_query_sparse_ws` (`budget = B`) | **12.4–1,587×** *(roads)* · up to **43,510×** |
| **Exact $k$-NN / `BaseCase`** ($K < \infty$) | `bpath_query_sparse_ws` (`max_settled = K`) | **9.37–56,106×** |
| **Multi-hub Voronoi + signed $d_0$** ($\|S\| > 1$) | `bpath_solve_ws` (`root_out`, `seed_d`) | **2.50–2.65×** vs `std::pq` · **1.57–1.95×** vs `dij4` |
| **Goal-directed P2P** ($T = \{t\}$) | `bpath_shortest_path_alt_ws` / `bidirectional_alt_ws` | **27.9–280.7×** *(vs. `bpath` P2P)* |
| **Rush-hour FIFO / forbidden turns** | `bpath_shortest_path_{time_dependent,with_turns}_ws` | **0.202 / 0.579 ms** *(500k 50-hop)* |
| **Half-RAM continental CSR** (`8 B/arc` `f32`) | `bpath_{sssp,driving_distance,voronoi}_compact` | **-47.1% RAM** · **1.46×** vs `f64` SSSP |
| **Whole-graph SSSP** (special case) | `bpath_sssp_ws` | **1.75–2.71×** vs `dij4` · **1.13–2.52×** vs Boost |

---

## Key Results

### Real-World Networks vs. External C++ Baselines

Identical pre-built contiguous CSR outside the timed loop (`results/runs/probe_realworld_2026-12-17.txt`, AMD Ryzen 7 255, `clang++ 23.1.7 -O3 -march=native`, Boost `1.92.0`, core 1 pinned, median of 5 runs):

| Network | *n* | *m* | `bpath` (ms) | `dij4` (ms) | `std::pq` (ms) | `boost::pairing` (ms) | `Boost.Graph` CSR (ms) | vs `dij4` | vs Boost |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `USA-road-d.NY` | 264 346 | 733 846 | **23.434** | 41.706 | 43.529 | 96.490 | 27.536 | **1.78×** | **1.18×** |
| `USA-road-d.BAY` | 321 270 | 800 172 | **28.570** | 50.062 | 51.362 | 113.671 | 32.244 | **1.75×** | **1.13×** |
| `belgium_osm` | 1 441 295 | 3 099 940 | **88.743** | 227.936 | 236.329 | 405.044 | 187.965 | **2.57×** | **2.12×** |
| `roadNet-CA` | 1 965 206 | 5 533 214 | **118.858** | 321.799 | 317.120 | 573.283 | 258.114 | **2.71×** | **2.17×** |
| `web-Google` | 875 713 | 5 105 039 | **68.232** | 162.411 | 132.549 | 258.132 | 171.775 | **2.38×** | **2.52×** |

- **Non-SSSP on NY / BAY:** sparse balls ($K = 128..32{,}768$) settle in **0.019–2.580 ms** (**12.4–1,587×**); 128-hub Voronoi finishes in **16.67 / 19.71 ms** (**2.65× / 2.50×** vs `std::pq`, **6.09× / 5.88×** vs `boost::pairing_heap`).

### `v0.2` Goal-Directed P2P, Road Rules & Compact Mode

Measured on bare-metal CachyOS (`results/runs/probe_v02_cachyos_2026-12-18.txt`, `clang 23.1.7 -O3 -march=native -flto -fuse-ld=lld`, core 1, `500k`-node `1000×500` grid):

| `v0.2` workload | `bpath v0.2` | Reference | Highlight |
|---|---:|---:|---|
| **Pure-`u32` `8 B/arc` SIMD SSSP** (`dial2`) | **25.59 ms** (`avx512`) / **26.30 ms** (`avx2`) | 53.25 ms (`scalar`) | **2.08×** vs scalar (`0.029 ms` isochrone) |
| **Interior Corridor P2P** | **0.472 ms** (`ALT(16)`) / **0.543 ms** (`Bi-ALT(16)`) | 13.16 ms (`uni`) / 6.86 ms (`bidir`) | **27.9×** faster P2P (zero-`malloc`) |
| **Full-Diagonal P2P** | **0.116 ms** (`ALT(16)`) / **0.142 ms** (`Bi-ALT(16)`) | 32.57 ms (`uni`) / 37.71 ms (`bidir`) | **280.7×** faster P2P |
| **`CompactGraph`** (`8 B/arc` `float32`) | **17.14 MiB**; **41.17 ms** SSSP | 32.38 MiB; 60.03 ms (`f64`) | **-47.1% RAM** · **1.46×** faster |
| **Urban 50-hop Road Rules** | **0.202 ms** (FIFO) / **0.579 ms** (Turns) | Arc-state `Radix16` | Zero line-graph blowup |

### Canonical SSSP Scaling (`gcc 16.2 -O3 -march=native`, 15 rounds, 256 MB LLC flush)

<p align="center">
  <img src="assets/chart_scaling.png" alt="Runtime scaling (log-log) up to 1M nodes" width="49%">
  <img src="assets/chart_ratio.png" alt="Runtime relative to tuned 4-ary heap Dijkstra (0.65x to 0.40x)" width="49%">
</p>

<details>
<summary><strong>Full 14-size canonical table, 200k non-SSSP sweep, compile-time ablation &amp; prune tier</strong></summary>

#### Canonical SSSP (`results/benchmark_data.csv`, $m = 5n$, uniform $[0, 100)$)

| *n* | *m* | Dijkstra (ms) | bpath (ms) | **Speedup** |
|---:|---:|---:|---:|---:|
| 1 000 | 5 000 | 0.063 ±0.028 | 0.041 ±0.006 | 1.55× |
| 5 000 | 25 000 | 0.478 ±0.104 | 0.244 ±0.046 | 1.96× |
| 10 000 | 50 000 | 1.069 ±0.190 | 0.562 ±0.139 | 1.90× |
| 25 000 | 125 000 | 2.997 ±0.406 | 1.766 ±0.225 | 1.70× |
| 50 000 | 250 000 | 6.649 ±0.600 | 3.575 ±0.419 | 1.86× |
| 75 000 | 375 000 | 10.604 ±0.420 | 5.827 ±0.391 | 1.82× |
| 100 000 | 500 000 | 14.658 ±0.206 | 7.146 ±0.461 | 2.05× |
| 150 000 | 750 000 | 23.666 ±0.647 | 10.822 ±0.492 | 2.19× |
| 200 000 | 1 000 000 | 32.688 ±0.480 | 14.418 ±0.817 | 2.27× |
| 250 000 | 1 250 000 | 41.764 ±0.670 | 17.958 ±0.335 | 2.33× |
| 350 000 | 1 750 000 | 61.991 ±1.353 | 25.534 ±1.046 | 2.43× |
| 500 000 | 2 500 000 | 96.172 ±1.682 | 38.615 ±2.261 | 2.49× |
| 750 000 | 3 750 000 | 163.065 ±6.850 | 65.953 ±3.599 | 2.47× |
| **1 000 000** | **5 000 000** | **249.667 ±11.846** | **98.687 ±4.734** | **2.53×** |

<sub>Cross-checked on a second 16 MiB L3 Linux host (AMD Ryzen 7 255): **1.78–2.55×** across the 14 canonical sizes and **1.65–4.55×** across weight regimes up to $n = 10^7$ (`docs/PERFORMANCE.md` §15). Full interactive charts: [`results/benchmark_results.html`](results/benchmark_results.html) · Offline dossier: [`results/benchmark_results_standalone.html`](results/benchmark_results_standalone.html).</sub>

#### Synthetic Non-SSSP Sweep (`n = 200,000, m = 1,000,000`, `results/runs/probe_bpath_2026-12-17.txt`)

| Non-SSSP workload | `bpath` (ms) | Baseline (ms) | Speedup | Queue |
|---|---:|---:|---:|---|
| Sparse isochrone `B = 80..210` (`46..24,418` settled) | 0.0010–1.6145 | 44.468 (full Dijkstra) | **27.5–43,510×** | `radix16` |
| Multi-source Voronoi `\|S\| = 16..1024` (zero seeds) | 20.17–20.62 | 37.22–40.26 (4-ary heap) | **1.85–1.95×** | `dial2` |
| Multi-source Voronoi `\|S\| = 16..1024` (signed `[-50, 50)`) | 23.59–24.22 | 37.09–38.59 (4-ary heap) | **1.57–1.60×** | `radix16` |
| Cardinality-stopped $k$-NN (`K = 32..32,768`) | 0.0008–4.7427 | 44.436 (full Dijkstra) | **9.37–56,106×** | `radix16` *(tiny $K$: `heap4`)* |

#### Compile-Time Ring Ablation (`results/runs/probe_ablation_2026-12-17.txt`)

| *n* | `linear_nocap` (no cap / linear) | `linear` ($\Theta(n)$ cap only) | `nocap` (bitmap only) | `default` (cap + bitmap) | Speedup (`default` vs `dij4`) |
|---:|---:|---:|---:|---:|---:|
| 1 000 | 0.642 ms | 0.029 ms | 0.036 ms | **0.019 ms** | **2.15×** |
| 10 000 | 1.358 ms | 0.601 ms | 0.753 ms | **0.484 ms** | **2.22×** |
| 100 000 | 10.459 ms | 9.619 ms | 16.270 ms | **8.571 ms** | **2.16×** |
| 500 000 | 74.163 ms | 79.418 ms | 77.732 ms | **73.248 ms** | **2.85×** |
| 1 000 000 | 202.711 ms | 202.641 ms | 207.597 ms | **271.228 ms** | **2.44×** |

</details>

---

## How It Works

<p align="center">
  <img src="assets/how_it_works.png" alt="Heap Dijkstra vs Textbook Dial vs bpath bitmap ring and IEEE-754 Radix Heap" width="100%">
</p>

1. **Bitmap circular ring (`dial2`):** $\Theta(n)$-capped power-of-two ring + 2-level occupancy bitmap (`occ0` + `occ1`) — skips empty buckets in one `ctz` instruction.
2. **Generation-stamped sparse queries (`bpath_query_sparse_ws`):** 32-bit monotonic stamp tracks visited nodes — strictly $O(|V_{\text{reached}}| + |E_{\text{reached}}|)$, zero $\Theta(n)$ wipe.
3. **Exact IEEE-754 Radix Heaps (`radix16` / `radix2`):** branchless order-preserving bijection (`ieeeOrd_strictMono`) handles continuous reals, exponential spans, and signed potentials $d_0 < 0$ with zero bucket quantization error.
4. **`8 B/arc` SWAR & runtime SIMD (`v0.2`):** packed `((uint64_t)w << 32) | v` integer fast path + atomic-cached `CPUID` + `OSXSAVE` + `XGETBV(0)` dispatch (`AVX-512VL` / `AVX2` / `SSE2` / `NEON` / `SWAR`).

### `bpath` vs. STOC 2025 (DMSSY)

| Dimension | STOC 2025 **DMSSY** (`src/duan7.c`) | **`bpath`** (`include/bpath.h`) |
|---|---|---|
| **Model** | Comparison–addition (opaque real weights) | Word-RAM / IEEE-754 (`ctz`, bit bijections, SIMD) |
| **Mechanism** | Recursive `FindPivots` + block-list DS + `BaseCase` | Non-recursive `dial2` / `radix16` / `radix2` + sparse stamps |
| **Scope** | Unbounded SSSP ($O(m \log^{2/3} n)$ claim) | Generalized non-SSSP $\mathrm{BPath}(G, S, d_0, B, K, T)$, `ALT`, FIFO, turns, `f32` |
| **Wall-clock in repo** | Empirical baseline (**`0 / 0 / 0`** complete; **2.0–3.2× slower** than heap) | Production engine (**1.75–2.71×** vs `dij4`, **1.13–2.52×** vs Boost) |

---

## Quick Start

```bash
# Recommended: Clang + LLD + Fat LTO (portable binary auto-dispatches SIMD at runtime)
cmake --preset release && cmake --build --preset release
cmake --preset release-portable && cmake --build --preset release-portable

# Build with asserts and run all 8 CTest suites
cmake --preset debug && cmake --build --preset debug && ctest --preset check
```

<sub>To run benchmarks without overwriting `results/benchmark_data.csv`, use `python3 tools/run_bench.py --core 1 --exe dmmsy_bench`.</sub>

```c
#include "include/bpath.h"

CSRGraph g = random_graph(200000, 1000000, 100.0);
bpath_workspace *ws = bpath_workspace_create();

/* 1. Generalized non-SSSP: signed potentials + budget B + k-NN cap K (zero O(n) clear) */
node_t   seeds[3]      = {0, 5, 9};
weight_t potentials[3] = {-10.0, 2.5, 0.0};
bpath_opts opts        = bpath_opts_default();
opts.budget            = 120.0;
opts.max_settled       = 1024;

bpath_entry  hits[1024];
node_t       hit_count = 0;
bpath_result res;
bpath_query_sparse_ws(ws, &g, seeds, potentials, 3, &opts, hits, 1024, &hit_count, &res);

/* 2. Special case: unbounded SSSP (S={0}, d0=0, B=inf, K=inf) */
weight_t *d = malloc(sizeof(weight_t) * g.n);
bpath_sssp_ws(ws, &g, 0, d, NULL);

bpath_workspace_destroy(ws);
free(d);
free_graph(&g);
```

---

## Reference & Verification

<details>
<summary><strong>C99 API Reference (<code>include/bpath.h</code>)</strong></summary>

| Function / Type | Purpose |
|---|---|
| `bpath_query_sparse_ws(...)` | Sublinear $O(\|E_B\| + \|V_B\|)$ generation-stamped sparse query emitting `(v, pr, root, d)`. |
| `bpath_solve_ws(...)` | Dense multi-source solver with optional signed `seed_d`, Voronoi `root_out`, and `res_out`. |
| `bpath_shortest_path_ws(...)` | Exact P2P shortest path with generational `Dial2 u32` fast path. |
| `bpath_sssp_ws(ws, g, src, d_out, pr_out)` | Zero-copy unbounded SSSP (`pr_out` optional). |
| `bpath_bi_graph_from_csr` / `bpath_landmarks_build_ws` | $O(n + m)$ reverse CSR + peripheral `ALT` landmarks with finite disconnection caps. |
| `bpath_shortest_path_{astar,bidirectional,alt,bidirectional_alt}_ws` | Goal-directed P2P solvers (fused SIMD `(h_f, h_b)`, stack buffers for $k \le 32$). |
| `bpath_profile_create` / `bpath_{solve,shortest_path}_time_dependent_ws` | FIFO-validated periodic piecewise-linear travel-time profiles. |
| `bpath_turn_table_create` / `bpath_shortest_path_with_turns_ws` | Arc-state turn rules with 4096-bit L1 `(u, v)` filter (no line-graph blowup). |
| `bpath_compact_graph_from_{csr,arcs}` / `bpath_*_compact` | `8 B/arc` `float32` compact CSR (`Radix16F32` + `CompactDial2`). |
| `bpath_detected_kernel()` / `bpath_kernel_is_supported(k)` | Runtime `CPUID` + `OSXSAVE` + `XGETBV(0)` SIMD tier detection. |
| `bpath_workspace_create()` / `bpath_workspace_destroy(ws)` | Lock-free per-thread workspace (one per thread). |
| `bpath_invalidate_graph_cache_ws(ws)` | Resets cached weight stats after mutating `g->edges` weights in place. |
| `-DBPATH_WEIGHT_FLOAT` / `-DBPATH_NODE_64` | Compile-time `float` distances and `uint64_t` node IDs. |

</details>

<details>
<summary><strong>Lean 4 Proofs (34 theorems), Tests (42,102 Dial + 393,384 API checks) &amp; Reproduction</strong></summary>

- **Lean 4 ([`lean/`](lean/README.md)):** 6 modules (`Bpath`, `Radix`, `Bms`, `Prune`, `Compose`, `Rounds`), **34 theorems**, zero `sorry`, standard axioms only (`python3 tools/check_lean_axioms.py`).
- **Standalone C11 Queue ([`dial/`](dial/README.md)):** header-only two-level-bitmap circular queue with its own 42 102-check suite and single-file amalgamation.
- **API & Hardening Tests ([`tests/`](tests/)):** `test_bpath.c` (393,384 checks across all SIMD tiers, `ALT`/`Bi-ALT`, FIFO, turns, and compact mode) + `hardening.c` (adversarial corpus, pthreads, status API).
- **One-command verification:** `./reproduce.sh --verify` (or `docker build -t bpath-ae . && docker run --rm bpath-ae`).
- **Docs:** [`docs/PERFORMANCE.md`](docs/PERFORMANCE.md) · [`docs/THEORY_AUDIT.md`](docs/THEORY_AUDIT.md) · [`CONTRIBUTING.md`](CONTRIBUTING.md) · [`SECURITY.md`](SECURITY.md) · [`CHANGELOG.md`](CHANGELOG.md).

</details>

> [!TIP]
> **Questions & Deep-Dive Critique?** See **[`FAQ.md`](FAQ.md)** — a 30-second TL;DR matrix plus 12 answers covering `dij4`/Boost fairness, STOC 2025 (`0 / 0 / 0` audit), prior art (Dial 1969, AMOT 1990, MLB 1996), IEEE-754 ULPs, adversarial spans, 24/7 daemon safety, and honest scope limits.

---

## Ecosystem & Related Projects

| Project | Stack | Scope |
|---|---|---|
| [**`bpath-rs`**](https://github.com/danalec/bpath-rs) | Rust (`#![no_std]` + SIMD) | Native Rust port (`v0.2` solver, `ALT`/`Bi-ALT`, FIFO/turns, `8 B/arc` compact CSR). |
| [**`bpath-py`**](https://github.com/danalec/bpath-py) | Python / C99 | GIL-releasing CPython bindings with zero-copy NumPy / SciPy CSR support. |
| [**`bpath-nx`**](https://github.com/danalec/bpath-nx) | NetworkX 3.x | Official NetworkX backend plugin (`backend="bpath"`). |
| [**`bpath-scipy`**](https://github.com/danalec/bpath-scipy) | SciPy / Python | Drop-in `scipy.sparse.csgraph` (`dijkstra`, `shortest_path`, `johnson`) accelerator, sparse isochrones/$k$-NN/Voronoi &amp; `scikit-learn` `Isomap`. |
| [**`bpath-pg`**](https://github.com/danalec/bpath-pg) | PostgreSQL / C99 | Shortest paths, sub-ms isochrones &amp; Voronoi extension (+ 8 Lean 4 theorems). |
| [**`bpath-bio`**](https://github.com/danalec/bpath-bio) | C99 / `pthreads` | Network medicine &amp; parallel Brandes betweenness (+ 9 Lean 4 theorems). |
| [**`bpath-isis`**](https://github.com/danalec/bpath-isis) | C99 / SIMD | Service-provider IS-IS ECMP, Flex-Algo (RFC 9350), TI-LFA (RFC 9855) &amp; N-1/N-2 resilience (+ 14 Lean 4 theorems). |

**Downstream engines using `bpath-rs`:** [**`tanukijson`**](https://github.com/danalec/tanukijson) (SIMD JSON &amp; columnar engine) · [**`rgx`**](https://github.com/danalec/rgx) (polyglot document &amp; code search CLI) · [**`rgy`**](https://github.com/danalec/rgy) (native search engine, launcher &amp; daemon).

---

## Citation, Acknowledgments & License

> Dan Alec Yamaguchi. **bpath: Span-Independent and Exact Bucket Queues for Bounded Multi-Source Relaxation.** Preprint, 2026 — not peer reviewed. [DOI `10.5281/zenodo.25328477`](https://doi.org/10.5281/zenodo.25328477) · [ORCID `0009-0002-9725-7779`](https://orcid.org/0009-0002-9725-7779) · [`CITATION.cff`](CITATION.cff) · [`.zenodo.json`](.zenodo.json)

Grateful acknowledgment to [**Leonardo Henrique Neumann**](https://github.com/leonardohn) (Unicamp) for insightful discussions and feedback.

Dual-licensed under **GNU AGPL-3.0-only** ([`LICENSE`](LICENSE)) for open-source use, or a **commercial license** ([`LICENSE-COMMERCIAL.md`](LICENSE-COMMERCIAL.md)) for closed-source / proprietary / SaaS deployments (contact `danalec@gmail.com`). Key references: Duan et al. (STOC 2025, [arXiv:2504.17033](https://arxiv.org/pdf/2504.17033)), Dial (1969), Dijkstra (1959), Ahuja–Mehlhorn–Orlin–Tarjan (1990), Ahuja–Magnanti–Orlin (1993), Cherkassky–Goldberg–Radzik (1996), Goldberg–Harrelson (2005).

## Star History

<a href="https://star-history.com/#danalec/bpath&Date">
<picture>
<source media="(prefers-color-scheme: dark)" srcset="https://api.star-history.com/svg?repos=danalec/bpath&type=Date&theme=dark">
<source media="(prefers-color-scheme: light)" srcset="https://api.star-history.com/svg?repos=danalec/bpath&type=Date">
<img alt="Star History Chart" src="https://api.star-history.com/svg?repos=danalec/bpath&type=Date">
</picture>
</a>
