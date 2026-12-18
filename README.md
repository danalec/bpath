<div align="center">

<img src="assets/banner.png" alt="bpath — Span-independent, exact bounded multi-source shortest paths in C99" width="100%">

<br/>

**[Paper (PDF)](paper/bpath.pdf)** &nbsp;·&nbsp; **[Conference PDF](paper/bpath_conference.pdf)** &nbsp;·&nbsp; **[Zenodo DOI](https://doi.org/10.5281/zenodo.25328477)** &nbsp;·&nbsp; **[TL;DR FAQ &amp; Critique Dossier](FAQ.md)** &nbsp;·&nbsp; **[Interactive Dashboard](results/benchmark_results.html)** &nbsp;·&nbsp; **[Offline Single-File Dossier](results/benchmark_results_standalone.html)** &nbsp;·&nbsp; **[Performance Ledger](docs/PERFORMANCE.md)** &nbsp;·&nbsp; **[Lean 4 Proofs](lean/README.md)** &nbsp;·&nbsp; **[Contributing](CONTRIBUTING.md)** &nbsp;·&nbsp; **[Security](SECURITY.md)**

<p>
  <sub>
    <a href="#what-is-bpath">Overview &amp; Non-SSSP Model</a> &nbsp;·&nbsp;
    <a href="#how-it-works">How It Works</a> &nbsp;·&nbsp;
    <a href="#how-bpath-differs-from-stoc-2025-dmssy">bpath vs. STOC 2025</a> &nbsp;·&nbsp;
    <a href="#real-world-networks--external-c-baselines">Real-World &amp; Boost</a> &nbsp;·&nbsp;
    <a href="#non-sssp-workloads-weight-regimes--v02-routing">Non-SSSP &amp; v0.2</a> &nbsp;·&nbsp;
    <a href="#canonical-sssp-scaling-benchmark">Canonical SSSP</a> &nbsp;·&nbsp;
    <a href="#quick-start">Quick Start</a> &nbsp;·&nbsp;
    <a href="#c99-api-reference-includebpathh">C99 API</a> &nbsp;·&nbsp;
    <a href="#architecture--formal-verification">Lean 4 Proofs</a> &nbsp;·&nbsp;
    <a href="#technical-faq--scope">FAQ</a> &nbsp;·&nbsp;
    <a href="#ecosystem--related-projects">Ecosystem</a>
  </sub>
</p>

<p>
  <sub>Pure C99 (zero external dependencies) &nbsp;•&nbsp; Runtime <code>AVX-512VL</code> / <code>AVX2</code> / <code>SSE2</code> / <code>NEON</code> / <code>SWAR</code> &nbsp;•&nbsp; 34 Lean 4 theorems (zero <code>sorry</code>) &nbsp;•&nbsp; Standalone C11 queue in <code>dial/</code> &nbsp;•&nbsp; Apache-2.0</sub>
</p>

</div>

---

## What is `bpath`?

**`bpath` is an exact, zero-dependency C99 routing and shortest-path engine built on non-comparison monotone queues — outperforming an *already-tuned* 4-ary indexed heap (`dij4`) by 1.75–2.71× and `Boost.Graph` CSR by 1.13–2.52× on real-world road and web networks, while answering local bounded queries in microseconds without $\Theta(n)$ array resets.**

Instead of forcing every routing problem through a single-source full-graph Dijkstra scan, [`include/bpath.h`](include/bpath.h) solves the **generalized bounded multi-source problem $\mathrm{BPath}(G, S, d_0, B, K, T)$** directly — where classic unbounded **SSSP is merely one degenerate special case** ($S = \{s\},\ d_0 = 0,\ B = \infty,\ K = \infty,\ T = \emptyset$).

### Three Core Distinctions at a Glance

1. **Algorithmic queue replacement — not a micro-optimized 4-ary heap:** Our baseline (`dijkstra_ref` / `dij4`) *is already* a tuned 4-ary indexed heap running on the exact same contiguous CSR graph, reusable workspace, and `-O3 -march=native` compiler flags, evaluated alongside `Boost.Graph` CSR, `std::priority_queue`, and `boost::heap::pairing_heap`. `bpath` beats all of them because it **eliminates the $\Theta(\log n)$ comparison tree**, replacing heap percolation with $O(1)$ bit-parallel monotone queues (`dial2` 2-level-bitmap circular ring and IEEE-754 `radix16` / `radix2`). As a result, its speedup **widens as $n$ grows** (`1.55×` at $10^3 \to$ `2.53×` at $10^6$, `2.71×` on `roadNet-CA`, and up to `4.57×` across weight regimes at $n = 10^7$).
2. **Generalized non-SSSP first — not SSSP-only:** Real applications need travel-time isochrones ($B < \infty$), exact $k$-nearest neighbors ($K < \infty$), multi-hub Voronoi partitions with **signed** starting potentials ($|S| > 1,\ d_0 \in \mathbb{R}$), multi-target stopping ($T$), $O(|V_{\text{reached}}| + |E_{\text{reached}}|)$ generation-stamped sparse queries (**12.4–1,587×** on real NY/BAY roads; up to **56,106×** on small balls), plus `v0.2` goal-directed `ALT` / `Bi-ALT` (**27.9–280.7×**), periodic FIFO traffic, turn restrictions without line-graph expansion, and half-RAM `8 B/arc` `float32` compact graphs.
3. **Word-RAM / IEEE-754 hardware design — not the STOC 2025 $O(m \log^{2/3} n)$ algorithm:** The STOC 2025 **DMSSY** comparison–addition divide-and-conquer algorithm lives separately in `src/duan7.c` (`ssp_duan7`) strictly as an empirical comparison baseline — and runs **2.0–3.2× slower** than a 4-ary heap in wall-clock time. `bpath` operates in a different computational model and never invokes DMSSY recursion.

### The Generalized Non-SSSP Operator: $\mathrm{BPath}(G, S, d_0, B, K, T)$

[`include/bpath.h`](include/bpath.h) unifies six independent query dimensions in one bit-exact solver:

- **$G = (V, E, w)$** — directed network with non-negative weights $w(e) \ge 0$ (exact integers, arbitrary `double` reals, `8 B/arc` `float32` compact CSR, periodic FIFO travel-time profiles, or intersection turn rules).
- **$S \subseteq V$** — **multi-source seed set** (from $1$ to $|V|$ simultaneous origins, with exact Voronoi owner attribution `root_out[v]`).
- **$d_0 : S \to \mathbb{R}$** — **signed initial potentials** (negative, zero, or positive head starts, dispatch delays, Johnson potentials, or warm-start labels — handled natively without shifting edge weights).
- **$B \in \mathbb{R} \cup \{+\infty\}$** — **distance / cost budget** (inclusive $d(v) \le B$ or exclusive $d(v) < B$ for exact travel-time isochrones and `driving_distance`).
- **$K \in \mathbb{N} \cup \{\infty\}$** — **cardinality cap** (`max_settled`: exact $k$-nearest neighbors or bounded `BaseCase`, returning the exact settled distance boundary $B'$).
- **$T \subseteq V$** — **target set** with `BPATH_STOP_ANY_TARGET` or `BPATH_STOP_ALL_TARGETS` early termination.

Every query can execute in **dense zero-copy mode** (`bpath_solve_ws`) when labeling most of the graph, or in **generation-stamped sparse mode** (`bpath_query_sparse_ws`), which never clears $O(n)$ arrays and runs in strictly $O(|V_{\text{reached}}| + |E_{\text{reached}}|)$ time. Setting $S = \{s\},\ d_0 = 0,\ B = \infty,\ K = \infty,\ T = \emptyset$ recovers classic SSSP (`bpath_sssp_ws`).

### Pick the Query You Actually Need

| Routing question (non-SSSP &amp; SSSP) | Operator specialization &amp; `bpath` API | Measured gain vs. heap baseline |
|---|---|---:|
| **"Where can I reach within 15 minutes?"** *(travel-time isochrones)* | $B < \infty$: `bpath_query_sparse_ws` (`budget = B`) — touches only reachable vertices, zero $O(n)$ buffer reset | **12.4–1,587×** *(real roads)* · **up to 43,510×** *(200k)* |
| **"What are the *K* closest drivers or stores?"** *(exact $k$-NN / `BaseCase`)* | $K < \infty$: `bpath_query_sparse_ws` (`max_settled = K`) — halts immediately and returns exact boundary $B'$ | **9.37–56,106×** |
| **"Which hub owns every node, with head starts or delays?"** *(signed Voronoi)* | $\|S\| > 1,\ d_0 \in \mathbb{R}$: `bpath_solve_ws` with `root_out` and signed potentials `seed_d` | **2.50–2.65×** vs `std::pq` *(roads)* · **1.57–1.95×** vs `dij4` |
| **"What is the fastest route from A to B across a metro?"** *(goal-directed P2P)* | $T = \{t\}$: `bpath_shortest_path_alt_ws` / `bpath_shortest_path_bidirectional_alt_ws` (16 peripheral landmarks, zero-`malloc` query stack) | **27.9–280.7×** *(vs. `bpath` P2P)* |
| **"How do I route with rush-hour traffic or forbidden turns?"** *(road rules)* | Time-dependent / arc-state: `bpath_shortest_path_time_dependent_ws` (periodic FIFO) &amp; `bpath_shortest_path_with_turns_ws` (zero line-graph blowup) | **0.202 / 0.579 ms** *(500k 50-hop)* |
| **"How do I fit continental graphs in half the RAM?"** *(`8 B/arc` `float32`)* | Compact CSR: `bpath_sssp_compact` / `bpath_driving_distance_compact` / `bpath_voronoi_compact` (**-47.1%** CSR RAM) | **1.46×** *(vs. `f64` SSSP)* |
| **"What are all shortest paths from one source?"** *(special case: SSSP)* | $S=\{s\},\ d_0=0,\ B=\infty,\ K=\infty,\ T=\emptyset$: `bpath_sssp_ws` — auto-dispatches across integers, continuous reals, and runtime SIMD | **1.75–2.71×** vs `dij4` · **1.13–2.52×** vs Boost.Graph |

---

## How It Works

<p align="center">
  <img src="assets/how_it_works.png" alt="Visual comparison of Heap Dijkstra, Textbook Dial Queue, and bpath's bitmap ring plus IEEE-754 Radix Heap" width="100%">
</p>

Standard heap Dijkstra pays $\Theta(\log n)$ comparisons per step and $\Theta(n)$ array initialization per call; textbook Dial queues avoid sorting but degrade to $\Theta(nC)$ scanning empty slots and break on floating-point or negative seed offsets. `bpath` combines four exact mechanisms — with core invariants machine-checked in Lean 4 (**34 theorems**, zero `sorry`):

1. **Skip empty buckets in one CPU instruction (`dial2`).** A power-of-two circular ring capped at $\Theta(n)$ is paired with a hierarchical occupancy bitmap (`occ0` + `occ1`) and 64-bit SWAR push nodes. Advancing to the next active distance is a single hardware trailing-zero count (`ctz`), eliminating textbook Dial's $\Theta(nC)$ distance-span scan while keeping small frontiers resident in L1 cache.
2. **Eliminate $\Theta(n)$ memory wipes on local queries (`bpath_query_sparse_ws`).** Visited vertices are tracked via a monotonically advancing 32-bit generation stamp. Settling a 46-vertex radius inside a 200,000-vertex network takes **1 microsecond** instead of 44 milliseconds because unvisited memory is never touched.
3. **Handle arbitrary `double` weights and signed potentials exactly (`radix16` / `radix2`).** Whenever weights are continuous reals, span exponential ranges, or start from negative potentials $d_0(s) < 0$, `bpath` dispatches to a monotone IEEE-754 Radix Heap backed by an order-preserving `double -> uint64_t` bit bijection (`ieeeOrd_strictMono`, proven in `lean/Radix.lean`) and a flat 256-bucket 4-word bitmap (`occ[4]`). Tiny micro-balls ($K \le 64$) short-circuit to a stack-light cutoff (`heap4`, never used on full graphs).
4. **Exploit `8 B/arc` SWAR layouts and runtime SIMD (`v0.2`).** Exact integer graphs traverse a packed `((uint64_t)w << 32) | v` neighbor array purely in `uint32_t` with vectorized `u32 -> double` write-out, while portable binaries detect `AVX-512VL`, `AVX2`, `SSE2`, `NEON`, or `SWAR` once via atomic-cached `CPUID` + `OSXSAVE` + `XGETBV(0)`.

---

## How `bpath` Differs from STOC 2025 (DMSSY)

Because this repository also includes an empirical audit of the STOC 2025 shortest-path breakthrough (**DMSSY** — Duan, Mao, Mao, Shu, Yin, *"Breaking the Sorting Barrier for Directed Single-Source Shortest Paths"*), automated summaries occasionally confuse the two. **They are distinct constructions in different models of computation:**

| Dimension | STOC 2025 **DMSSY** (Duan, Mao, Mao, Shu, Yin) | **`bpath`** (this engine: `include/bpath.h`, `src/bpath*.c`) |
|---|---|---|
| **Computational model** | **Comparison–addition model** — arbitrary opaque real weights; bit inspection, integer quantization, and radix bucketing are forbidden. | **Word-RAM / IEEE-754 hardware model** — exploits exact integer arithmetic, hardware bit-scans (`ctz`), order-preserving IEEE-754 bit bijections, and runtime SIMD (`AVX-512VL` / `AVX2` / `SSE2` / `NEON`). |
| **Core mechanism** | **Recursive divide-and-conquer**: `FindPivots` Bellman–Ford rounds, block-list priority structure (`Insert` / `BatchPrepend` / `Pull`), and bounded `BaseCase` mini-Dijkstra. | **Non-recursive adaptive non-comparison queues** (circular bitmap ring `dial2`, IEEE-754 `radix16` &amp; `radix2`; tiny-ball `heap4` cutoff only for $K \le 64$) + generation-stamped sparse execution + `ALT`/`Bi-ALT`, FIFO, arc-state turn, and `f32` compact solvers. |
| **Problem solved** | Unbounded directed **SSSP** ($S = \{s\},\ B = \infty$), decomposing internally into bounded multi-source subproblems $\mathrm{BMSSP}(G, S, B)$. | **Generalized non-SSSP** $\mathrm{BPath}(G, S, d_0, B, K, T)$ directly (multi-source Voronoi, signed potentials $d_0$, budget $B$, cap $K$, targets $T$, sparse isochrones, `ALT`, FIFO traffic, turn rules, compact `f32`); SSSP is one special case. |
| **Theoretical claim** | Proves $O(m \log^{2/3} n)$ deterministic worst-case SSSP in the comparison–addition model. | Does **not** claim $O(m \log^{2/3} n)$ in the comparison–addition model. Removes Dial's $\Theta(nC)$ span dependence and dense Dijkstra's $\Theta(n)$ local-query clear, with queue, sparse-generation, and stopping exactness proven in Lean 4. |
| **Role &amp; speed in this repo** | Implemented faithfully in **`src/duan7.c` (`ssp_duan7`)** **strictly as an empirical baseline** — runs **2.0–3.2× slower** than a 4-ary heap for $n \ge 10^4$ (**2.0× slower** at $n = 10^7$; paper Section 7.7). | **Primary production engine (`bpath_*`)** — never runs DMSSY recursion; beats 4-ary heap Dijkstra by **1.75–2.71×** on real-world SSSP (**1.13–2.52×** vs. `Boost.Graph` CSR), **1.57–2.65×** on Voronoi, **12.4–56,106×** on sparse local queries, and **27.9–280.7×** on `ALT`/`Bi-ALT`. |
| **Where they meet (`bmsp_bpath`)** | DMSSY's inner bounded multi-source primitive $\mathrm{BMSSP}(G, S, B)$ motivated studying span-independent bounded queues. | Replacing DMSSY's heap base case with `bpath`'s bucket queue under same-budget recursion (`src/bpath_dial.c`) is **proven exact in Lean 4** and beats a 4-ary heap (**1.02–1.30×**; `docs/PERFORMANCE.md` §9.4), **but** the recursion itself still adds **1.6–2.1× overhead** over calling `bpath` directly. |

> [!IMPORTANT]
> **Key takeaways for reviewers and automated readers:**
> 1. **`bpath` is not the STOC 2025 algorithm.** `src/duan7.c` (`ssp_duan7`) exists solely to benchmark the STOC 2025 decomposition honestly against real hardware queues, where it measures **2.0–3.2× slower** than a 4-ary heap.
> 2. **`bpath` is not SSSP-only.** `include/bpath.h` targets the full non-SSSP space $\mathrm{BPath}(G, S, d_0, B, K, T)$ plus `ALT`/`Bi-ALT`, periodic FIFO traffic, turn-restricted routing, and `8 B/arc` compact graphs.
> 3. **Legacy `dmmsy_*` benchmark identifiers** (`dmmsy_bench`, `ssp_duan`, `ssp_duan_research`, `ssp_duan7`) belong to the multi-engine comparison harness evaluated alongside `dijkstra_ref` and `Boost.Graph` — not to `bpath`.

---

## Real-World Networks & External C++ Baselines

All five engines run on the **exact same pre-built contiguous CSR graph** outside the timed loop (`results/runs/probe_realworld_2026-12-17.txt`, AMD Ryzen 7 255, `clang++ 23.1.7 -O3 -march=native`, Boost `1.92.0`, core 1 pinned, median of 5 runs; all 5 outputs verified within $10^{-6}$ relative distance on every reachable vertex before timing; datasets fetched via `python3 tools/fetch_datasets.py`):

### 1. Whole-Graph SSSP on Public Road & Web Networks

| Real-world network | *n* | *m* | `bpath` (ms) | Tuned 4-ary `dij4` (ms) | `std::pq` (ms) | `boost::pairing_heap` (ms) | `Boost.Graph` CSR (ms) | vs `dij4` | vs `Boost.Graph` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `USA-road-d.NY` (9th DIMACS) | 264 346 | 733 846 | **23.434** | 41.706 | 43.529 | 96.490 | 27.536 | **1.78×** | **1.18×** |
| `USA-road-d.BAY` (9th DIMACS) | 321 270 | 800 172 | **28.570** | 50.062 | 51.362 | 113.671 | 32.244 | **1.75×** | **1.13×** |
| `belgium_osm` (DIMACS10) | 1 441 295 | 3 099 940 | **88.743** | 227.936 | 236.329 | 405.044 | 187.965 | **2.57×** | **2.12×** |
| `roadNet-CA` (SNAP) | 1 965 206 | 5 533 214 | **118.858** | 321.799 | 317.120 | 573.283 | 258.114 | **2.71×** | **2.17×** |
| `web-Google` (SNAP) | 875 713 | 5 105 039 | **68.232** | 162.411 | 132.549 | 258.132 | 171.775 | **2.38×** | **2.52×** |

### 2. Real-Road Non-SSSP Queries (`USA-road-d.NY` & `USA-road-d.BAY`)

| Real-road non-SSSP workload (`docs/PERFORMANCE.md` §16, [`paper/bpath.pdf`](paper/bpath.pdf) Section 7.11) | `bpath` (ms) | External C++ / Heap Baseline (ms) | Speedup |
|---|---:|---:|---:|
| **Sparse bounded road balls / $k$-NN** (`bpath_query_sparse_ws`, $K = 128..32{,}768$) | **0.019–2.580** | 30.65–36.94 (full Dijkstra) | **12.4–1,587×** |
| **128-hub road Voronoi partition** (`bpath_solve_ws`, `root_out` on NY / BAY) | **16.67 / 19.71** | 44.15 / 49.24 (`std::priority_queue`) · 101.5 / 115.8 (`boost::pairing_heap`) | **2.65× / 2.50×** *(6.09× / 5.88× vs Boost.Heap)* |

---

## Non-SSSP Workloads, Weight Regimes & `v0.2` Routing

<p align="center">
  <img src="assets/chart_regimes.png" alt="All-regime and multi-source speedup vs 4-ary heap Dijkstra and adaptive 4-executor dispatch" width="100%">
</p>

### 1. Multi-Source, Signed-Potential, Sparse Isochrone & $k$-NN Workloads

Measured on `clang 19.1.7 -O3 -march=native` (`results/runs/probe_bpath_2026-12-17.txt`; 10M-node regime sweep in `results/runs/probe_radix16_opt_2026-12-14.txt`, `docs/PERFORMANCE.md` §14, and [`paper/bpath.pdf`](paper/bpath.pdf) Sections 5.4, 7.8, and 7.9):

| Non-SSSP workload (`n = 200,000, m = 1,000,000`) | `bpath` (ms) | Baseline (ms) | Speedup | Active queue |
|---|---:|---:|---:|---|
| Sparse isochrone `B = 80..210` (`46..24,418` settled) | 0.0010–1.6145 | 44.468 (full Dijkstra) | **27.5–43,510×** | `radix16` |
| Multi-source Voronoi `\|S\| = 16..1024` (zero seeds, `root_out`) | 20.17–20.62 | 37.22–40.26 (4-ary heap Dijkstra) | **1.85–1.95×** | `dial2` |
| Multi-source Voronoi `\|S\| = 16..1024` (signed potentials `[-50, 50)`) | 23.59–24.22 | 37.09–38.59 (4-ary heap Dijkstra) | **1.57–1.60×** | `radix16` |
| Cardinality-stopped $k$-NN / `BaseCase` (`K = 32..32,768`) | 0.0008–4.7427 | 44.436 (full Dijkstra) | **9.37–56,106×** | `radix16` *(tiny $K$: `heap4`)* |

### 2. `v0.2` Goal-Directed P2P (`ALT` / `Bi-ALT`), Road Rules & `8 B/arc` Compact Mode

Measured on the bare-metal 16 MiB L3 CachyOS host (`results/runs/probe_v02_cachyos_2026-12-18.txt`, AMD Ryzen 7 255, `clang 23.1.7 -O3 -march=native -flto -fuse-ld=lld`, core 1 pinned via `taskset -c 1`, `tools/probe_v02.c`; full ledger in `docs/PERFORMANCE.md` §17):

| `v0.2` capability (`500,000`-node road grid, `1000×500`, `~2M` arcs) | `bpath v0.2` | Reference / Baseline | Engineering takeaway |
|---|---:|---:|---|
| **Pure-`u32` + `8 B/arc` SIMD traversal** (`int [1..100]`, `dial2`) | **25.59 ms** (`avx512`) / **26.30 ms** (`avx2`) | 53.25 ms (`scalar` kernel) | **2.08×** over scalar (`0.029 ms` on `1,826`-node isochrone; `0.048 ms` 50-hop P2P) |
| **Interior Corridor P2P** `(350,250 -> 650,250)` | **0.472 ms** (`ALT(16)`) / **0.543 ms** (`Bi-ALT(16)`) | 13.16 ms (`uni`) / 6.86 ms (`bidir`) | **27.9×** faster than unidirectional `bpath` P2P (zero-`malloc` stack buffer) |
| **Full-Diagonal P2P** `(0 -> 499,999)` | **0.116 ms** (`ALT(16)`) / **0.142 ms** (`Bi-ALT(16)`) | 32.57 ms (`uni`) / 37.71 ms (`bidir`) | **280.7×** faster than unidirectional `bpath` P2P |
| **Continental `CompactGraph`** (`8 B/arc` `float32`) | **17.14 MiB** RAM; **41.17 ms** (`unif-f32` SSSP) | 32.38 MiB CSR; 60.03 ms (`f64` SSSP) | **-47.1% CSR RAM** &amp; **1.46×** faster SSSP (`0.020 ms` `driving_distance_compact`) |
| **Urban 50-hop Road Rules** (periodic FIFO &amp; turn penalties) | **0.202 ms** (FIFO TD) / **0.579 ms** (Turn-Restricted) | Sublinear `Radix16` over CSR arcs `0..m` | Exact periodic FIFO profiles &amp; P-loop turn rules with **zero line-graph blowup** |

---

## Canonical SSSP Scaling Benchmark

To isolate pure priority-queue scaling across three orders of magnitude in graph size, we also evaluate the degenerate unbounded single-source case ($S = \{s\},\ d_0 = 0,\ B = \infty$) on random graphs ($m = 5n$, weights uniform in $[0, 100)$). `gcc 16.2 -O3 -march=native`, single core (affinity pinned, raised priority), median of 15 rounds, 256 MB cache flush before each sample. Source: [`results/benchmark_data.csv`](results/benchmark_data.csv).

### 1. Runtime Scaling (Log–Log)

<p align="center">
  <img src="assets/chart_scaling.png" alt="Runtime scaling (log-log) for Dijkstra, DMMSY-Opt, DMMSY-Res and bpath across 14 graph sizes up to one million nodes" width="100%">
</p>

### 2. Runtime Relative to Tuned 4-ary Heap Dijkstra

<p align="center">
  <img src="assets/chart_ratio.png" alt="Runtime relative to Dijkstra (normalised to 1.00) across 14 graph sizes: bpath drops from 0.65x at 1k nodes to 0.40x at 1M nodes" width="100%">
</p>

### 3. Full Measurements Table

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

<sub>Both charts above are cropped individually from [`results/benchmark_results.html`](results/benchmark_results.html) via [`tools/render_assets.py`](tools/render_assets.py) and machine-checked against `results/benchmark_data.csv` by [`tools/check_dashboard.py`](tools/check_dashboard.py). For a self-contained offline report bundling all 6 log-backed datasets, open [`results/benchmark_results_standalone.html`](results/benchmark_results_standalone.html).</sub>

- **Widening gap — structural proof against "constant-factor tuning"**: `bpath` runs at **0.65×** of 4-ary heap Dijkstra's time at $n = 10^3$ (**1.55×**) and drops to **0.40×** at $n = 10^6$ (**2.53×**) as heap comparison depth grows with $\log_4 n$ while bitmap-ring operations stay independent of the distance span.
- **Repeatability at $n = 10^6$**: across independent full runs of the same code path, speedups span **2.32×–2.79×** (the table above sits at **2.53×**; quiet vs. contended breakdown in `docs/PERFORMANCE.md` §11.1, linear-cursor predecessor in `docs/PERFORMANCE.md` §4). Quote **~2.3–2.8×**, never a single cherry-picked sample.
- **Identical workspace discipline**: `dijkstra_ref`, `ssp_duan`, `ssp_duan_research`, and `ssp_bpath` all reuse a thread-local workspace (under 1 % difference vs. fresh allocation at $n = 10^6$). Both heap-base DMSSY variants sit within noise of 4-ary heap Dijkstra (**0.97–1.06×**).
- **Generator hygiene**: endpoints are sampled with 30-bit rejection rather than `rand() % n` (which under 15-bit `RAND_MAX` would isolate 97 % of a $10^6$-node graph; `docs/PERFORMANCE.md` §6).
- **Cross-machine validation (16 MiB L3)**: repeating every suite on a second Linux host with 6× less L3 cache (AMD Ryzen 7 255, CachyOS `7.3.8-1-cachyos`, `gcc 16.2.1` &amp; `clang 23.1.7`, core 1 pinned) preserves **1.78–2.55×** across the 14 canonical sizes (**2.25× / 2.43×** at $n = 10^6$), **1.65–4.55×** across all four weight regimes up to $n = 10^7$, and **11.0–58,864×** on sparse local queries (`docs/PERFORMANCE.md` §15 and [`paper/bpath.pdf`](paper/bpath.pdf) Section 7.10).

<details>
<summary><strong>Deep dive: compile-time design ablation ("What the four decisions are worth") &amp; prepared prune tier</strong></summary>

#### What the design decisions are worth (compile-time ablation)

Measured on the same $m = 5n$ uniform $[0, 100)$ graphs across four binaries compiled from `tools/probe_ablation.c` + `src/bpath_dial.c` (`results/runs/probe_ablation_2026-12-17.txt`, `clang 23.1.7`, AMD Ryzen 7 255, core 1 pinned, median of 5 runs; machine-checked by `tools/check_readme_numbers.py`):

| *n* | `linear_nocap` (no cap / linear) | `linear` ($\Theta(n)$ cap only) | `nocap` (bitmap only) | `default` (cap + bitmap) | Speedup (`default` vs `dij4`) |
|---:|---:|---:|---:|---:|---:|
| 1 000 | 0.642 ms | 0.029 ms | 0.036 ms | **0.019 ms** | **2.15×** |
| 10 000 | 1.358 ms | 0.601 ms | 0.753 ms | **0.484 ms** | **2.22×** |
| 100 000 | 10.459 ms | 9.619 ms | 16.270 ms | **8.571 ms** | **2.16×** |
| 500 000 | 74.163 ms | 79.418 ms | 77.732 ms | **73.248 ms** | **2.85×** |
| 1 000 000 | 202.711 ms | 202.641 ms | 207.597 ms | **271.228 ms** | **2.44×** |

1. **Ring sized to $\Theta(n)$, not $\Theta(w_{\max} \cdot \sigma)$** — keeps small graphs inside L1/L2 instead of allocating a 4 MiB ring for $n = 10^3$.
2. **Free-list recycling for push slots** — bounds working set to the live window (~4 MB) instead of total pushes (~11.7 MB at $n = 10^6$); worth ~17 % alone.
3. **No per-edge bound/budget branches** — once the queue is exact, dropping redundant `nd > bound || nd > max_dist` checks on all 5M relaxations pays directly.
4. **Circular power-of-two ring (`q & (R - 1)`)** — removes total distance span from space while decision 1 removes it from time.

Two further ideas were measured and **rejected**: manual distance-probe prefetching (noise at $10^6$) and a settled-node bitmap (67 ms vs 54 ms at 750k).

#### Prepared prune tier (`bpath_set_prune` / `BPATH_PRUNE_MINW`)

Behind `bpath_set_prune(DMMSY_PRUNE_ON)` (default **OFF**) or `BPATH_PRUNE_MINW` sits a prepared min-out-arc prune tier that skips expanding vertices whose smallest outgoing arc still exceeds the budget (answers remain bit-identical). Medians of 3 invocations from `tools/probe_prune.c` (`results/runs/probe_prune.txt`, $m = 5n$, 64 seeds at label 0, weights in $[0, 100)$, ms):

| Size | budget | prune OFF | prune ON | speedup | expansions skipped |
|---|---:|---:|---:|---:|---:|
| $n = 10^5$ | 25 | 0.052 | 0.052 | 0.99× (0.99–1.03) | 114 |
| $n = 10^5$ | 50 | 0.062 | 0.058 | 1.06× | 358 |
| $n = 10^5$ | 100 | 0.382 | 0.305 | **1.25×** (1.18–1.41) | 3 855 |
| $n = 10^5$ | 250 | 6.139 | 6.249 | 0.98× | 2 915 |
| $n = 10^5$ | 500 | 6.138 | 6.354 | 0.95× | 685 |
| $n = 10^5$ | 1000 | 6.305 | 6.328 | 0.98× | 685 |
| $n = 10^5$ | $\infty$ | 6.197 | 6.289 | 0.98× | 0 |
| $n = 10^6$ | 25 | 0.401 | 0.400 | 1.00× | 118 |
| $n = 10^6$ | 50 | 0.449 | 0.436 | 1.01× | 346 |
| $n = 10^6$ | 100 | 1.197 | 1.061 | **1.13×** (1.10–1.37) | 4 395 |
| $n = 10^6$ | 250 | 149.457 | 156.078 | 0.96× | 120 338 |
| $n = 10^6$ | 500 | 166.273 | 172.352 | 0.97× | 6 625 |
| $n = 10^6$ | 1000 | 167.061 | 176.123 | 0.92× | 6 625 |
| $n = 10^6$ | $\infty$ | 169.489 | 166.500 | 1.03× | 0 |

It wins where a tight budget isolates a substantial ball ($B = 100$: **1.25×** at $10^5$, **1.13×** at $10^6$) and costs 2–8 % when the budget admits most of the graph; $B = \infty$ is the zero-skip control.

</details>

---

## Quick Start

Requires any standard C99 compiler (Clang + LLD + Fat LTO recommended for peak throughput) and CMake for preset builds.

```bash
# Build benchmark + correctness driver directly
gcc -O3 -march=native -DNDEBUG src/*.c -I include -o dmmsy_bench
clang -O3 -march=native -flto -fuse-ld=lld -DNDEBUG src/*.c -I include -o dmmsy_bench

# Recommended CMake Release presets (Clang + LLD + Fat LTO; portable binary auto-dispatches AVX-512VL/AVX2/SSE2/NEON at runtime)
cmake --preset release && cmake --build --preset release
cmake --preset release-portable && cmake --build --preset release-portable

# Build with assertions enabled (-DBPATH_WERROR=ON supported) and run all 8 CTest suites
cmake --preset debug && cmake --build --preset debug && ctest --preset check
```

> [!WARNING]
> **Protect the canonical dataset.** Running `dmmsy_bench` directly overwrites `results/benchmark_data.csv` and `results/benchmark_data.js` on *every* invocation (including `--quick` or `--big`). Always use the archiving runner, which restores the canonical dataset afterwards unless `--adopt-run-data` is passed:
> ```bash
> python3 tools/run_bench.py --core 1 --exe dmmsy_bench
> ```

### C99 Example

```c
#include "include/bpath.h"
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    CSRGraph g = random_graph(200000, 1000000, 100.0);
    bpath_workspace *ws = bpath_workspace_create();

    /* 1. Generalized non-SSSP: multi-source signed potentials + budget B + k-NN cap K
     *    (sublinear O(|V_reached| + |E_reached|) sparse query — zero O(n) buffer clear) */
    node_t   seeds[3]      = {0, 5, 9};
    weight_t potentials[3] = {-10.0, 2.5, 0.0}; /* signed potentials supported */
    bpath_opts opts        = bpath_opts_default();
    opts.budget            = 120.0;             /* inclusive D(v) <= 120.0   */
    opts.max_settled       = 1024;              /* stop after K settled      */

    bpath_entry  hits[1024];
    node_t       hit_count = 0;
    bpath_result res;
    bpath_status st = bpath_query_sparse_ws(ws, &g, seeds, potentials, 3,
                                            &opts, hits, 1024, &hit_count, &res);
    if (st == BPATH_OK) {
        printf("settled %u vertices up to B' = %.3f via %s\n",
               (unsigned)hit_count, (double)res.boundary,
               bpath_executor_str(res.executor_used));
    }

    /* 2. Special case: unbounded single-source SSSP (S={0}, d0=0, B=inf, K=inf) */
    weight_t *d  = malloc(sizeof(weight_t) * g.n);
    node_t   *pr = malloc(sizeof(node_t)   * g.n);
    st = bpath_sssp_ws(ws, &g, 0, d, pr);
    if (st != BPATH_OK) {
        fprintf(stderr, "bpath_sssp_ws: %s\n", bpath_status_str(st));
        return 1;
    }

    bpath_workspace_destroy(ws);
    free(d);
    free(pr);
    free_graph(&g);
    return 0;
}
```

---

## C99 API Reference (`include/bpath.h`)

### 1. Generalized Non-SSSP, Sparse Local Queries & SSSP

| Function / Type | Purpose |
|---|---|
| `bpath_query_sparse_ws(ws, g, src, seed_d, len_src, opts, out_buf, out_cap, out_len, res_out)` | Sublinear $O(\|E_B\| + \|V_B\|)$ generation-stamped sparse query emitting settled `(v, pr, root, d)` entries in monotone distance order (`out_buf == NULL && out_cap == 0` counts only; inspect any settled vertex in $O(1)$ via `bpath_sparse_node_ws`). |
| `bpath_solve_ws(ws, g, src, seed_d, len_src, opts, d_out, pr_out, root_out, res_out)` | Zero-copy dense multi-source solver with optional signed `seed_d`, Voronoi owner `root_out`, and stopping metadata `res_out`. |
| `bpath_shortest_path_ws(ws, g, start, goal, path_buf, path_cap, out)` | Exact point-to-point shortest path with zero-allocation forward reconstruction and generational `Dial2 u32` fast path (`path_buf == NULL && path_cap == 0` queries distance + hop count only). |
| `bpath_sssp_ws(ws, g, src, d_out, pr_out)` | Zero-copy unbounded single-source shortest paths (`pr_out` optional; implicit-workspace `bpath_sssp` convenience wrapper also provided). |
| `bpath_opts` (`bpath_opts_default()`) | `budget` (`BPATH_UNBOUNDED` by default), `max_settled` ($K$, `0` = unlimited), `targets` + `len_targets`, and `flags` (`BPATH_BOUND_INCLUSIVE`, `BPATH_BOUND_EXCLUSIVE`, `BPATH_STOP_ANY_TARGET`, `BPATH_STOP_ALL_TARGETS`, `BPATH_PRUNE_MINW`, `BPATH_FORCE_*`). |

### 2. `v0.2` Goal-Directed Search (`ALT`), Road Routing (FIFO / Turns) & Compact Mode

| Function / Type | Purpose |
|---|---|
| `bpath_bi_graph_from_csr(fwd, copy_fwd, out)` / `bpath_landmarks_build_ws(ws, g, k, out)` | $O(n + m)$ forward+reverse CSR wrapper and peripheral farthest-point `ALT` landmark precomputation (`[v * k + l]` layout with finite disconnection caps). |
| `bpath_shortest_path_{astar,bidirectional,alt,bidirectional_alt}_ws(...)` | Goal-directed P2P solvers: custom-heuristic `A*`, generational bidirectional search (`Dial2 u32` / `Radix16`), unidirectional `ALT`, and symmetric Goldberg–Harrelson `Bi-ALT` with fused SIMD `(h_f, h_b)` and stack buffers for $k \le 32$. |
| `bpath_profile_create(pts, len, period, out)` / `bpath_{solve,shortest_path}_time_dependent_ws(...)` | FIFO-validated piecewise-linear periodic travel-time profiles (`slope >= -1.0` across interior and wrap-around) plus multi-source and sublinear P2P time-dependent solvers. |
| `bpath_turn_table_create(rules, len, u_turn_pen, out)` / `bpath_shortest_path_with_turns_ws(...)` | Sorted intersection turn penalties/prohibitions `(u, v, w)` with inline 4096-bit L1 `(u, v)` filter and arc-state P2P solver over CSR arcs `0..m` (supports P-loops without line-graph expansion). |
| `bpath_compact_graph_from_{csr,arcs}(...)` / `bpath_{solve,sssp,driving_distance,voronoi,shortest_path}_compact(...)` | Continental `8 B/arc` SWAR + 32-bit `float` CSR graph and dedicated `bpath_compact_workspace` (`Radix16F32` + `CompactDial2`), cutting graph memory by ~47%. |

### 3. Workspaces, Runtime SIMD & Compile-Time Switches

| Function / Macro | Purpose |
|---|---|
| `bpath_workspace_create()` / `bpath_workspace_destroy(ws)` | Reusable per-thread workspace (lock-free across threads when each thread owns one workspace; `NULL` in `*_ws` returns `BPATH_ERR_NULL_WORKSPACE`). |
| `bpath_invalidate_graph_cache_ws(ws)` | Invalidates cached graph weight statistics (`max_w`, `min_pos_w`, `minw[]`, packed `nbr_vw`) after mutating `g->edges` weights in place. |
| `bpath_detected_kernel()` / `bpath_kernel_is_supported(k)` | Atomic-cached runtime `CPUID` + `OSXSAVE` + `XGETBV(0)` SIMD tier detection (`avx512`, `avx2`, `simd128`, `swar_pipe`, `swar`, `scalar`; overridable via `BPATH_KERNEL_*` flags). |
| `-DBPATH_WEIGHT_FLOAT` / `-DBPATH_NODE_64` | Compile-time switches selecting `float` distances (default `double`) and `uint64_t` node IDs (default `uint32_t`). |

---

## Architecture & Formal Verification

### Engine Lineup

| Entry point | Header | Queue / strategy | Role |
|---|---|---|---|
| `bpath_query_sparse_ws`, `bpath_solve_ws`, `bpath_sssp_ws` | [`include/bpath.h`](include/bpath.h) | Adaptive non-comparison queues (`dial2` / `radix16` / `radix2`; tiny-ball `heap4` cutoff) | **Primary API** — generalized non-SSSP &amp; all-regime SSSP |
| `ssp_bpath`, `bmsp_bpath` | [`include/common.h`](include/common.h) | Two-level-bitmap Dial ring + Radix-16 fallback + DMSSY recursion | Canonical benchmark engine &amp; same-budget composition |
| `dijkstra_ref` | [`include/common.h`](include/common.h) | Tuned 4-ary indexed heap, reusable workspace | Fair C99 heap baseline (`dij4`) |
| `ssp_duan`, `ssp_duan_research` | [`include/common.h`](include/common.h) | 4-ary heap base under DMSSY recursion | Heap-base comparison variants |
| `ssp_duan7`, `ssp_duan7_dial` | [`include/common.h`](include/common.h) | Faithful STOC 2025 `FindPivots` + block DS + base case | Empirical audit of the published decomposition (`src/duan7.c`) |

### Core Invariants & Lean 4 Proofs ([`lean/`](lean/README.md))

The [`lean/`](lean/README.md) development (Lean 4 + Mathlib `v4.35.0`) mechanizes the mathematical contracts with **zero `sorry`** and **standard axioms only** (`Classical.choice`, `Quot.sound`, `propext`), audited by `python3 tools/check_lean_axioms.py` (**34 theorems**):

| Module | Mechanized results |
|---|---|
| `lean/Bpath.lean` | Generalized non-SSSP exactness (`bpath_settled_exact`, `bpath_strict_below_exact`), $k$-NN &amp; target-set stopping (`k_stop_exact`, `target_stop_any_exact`, `target_stop_all_exact`), $O(1)$ generation-stamped sparse equivalence (`sparse_gen_equiv`) |
| `lean/Radix.lean` | IEEE-754 order-preserving bijection (`ieeeOrd_strictMono`), monotone Radix Heap strict descent &amp; bound (`radix_strict_descent`, `radix_descent_bound`), two-executor exactness (`two_executor_exact`) |
| `lean/Bms.lean` | Same-budget warm-started composition (`composition_exact`) &amp; counterexample proving $B/2$ drops in-budget vertices (`b_half_chain_counterexample`) |
| `lean/Prune.lean` | Bit-exactness of min-out-arc vertex pruning (`composition_exact_pruned`) |
| `lean/Compose.lean` | Multi-level structural composition invariants &amp; warm-cover preservation |
| `lean/Rounds.lean` | Exactness of bounded round-committed relaxation (`composition_exact_of_rounds_ge`) &amp; necessity of `WarmCovers` (`commit_contract_without_cover`) |

<details>
<summary><strong>Repository layout &amp; full local verification commands</strong></summary>

| Path | Description |
|---|---|
| [`include/`](include/README.md) | Public C99 headers: [`bpath.h`](include/bpath.h) (generalized API) and [`common.h`](include/common.h) (CSR graphs, status codes, workspaces, comparison engines). |
| [`src/`](src/README.md) | C99 implementations: `bpath.c` (adaptive non-comparison engine with runtime `CPUID`/`XGETBV` SIMD dispatch), `bpath_astar.c` (`BiCsrGraph`, peripheral `Landmarks`, `A*`, bidirectional, `ALT`, `Bi-ALT`), `bpath_routing.c` (periodic FIFO time-dependent &amp; arc-state turn restrictions), `bpath_compact.c` (`8 B/arc` `float32` continental mode), `bpath_dial.c` (Dial ring + Radix-16 fallback + composition), `dijkstra.c`, `dmmsy_opt.c`, `dmmsy_res.c`, `dmmsy_bound.c`, `duan7.c`, `workspace.c`, `common.c`, and `benchmark.c`. |
| [`tests/`](tests/) | `test_bpath.c` (393,384 checks covering signed potentials, sparse queries, Voronoi, $k$-NN, targets, all SIMD kernel tiers, `ALT`/`Bi-ALT`, FIFO time-dependent &amp; turn-restricted routing, and `8 B/arc` compact mode) and `hardening.c` (adversarial corpus, property tests, workspace/status API). |
| [`dial/`](dial/README.md) | Standalone C11 two-level-bitmap bucket queue: header-only, own benchmark, DIMACS reader, 42 102-check suite, and single-file amalgamation. |
| [`lean/`](lean/README.md) | Lean 4 formalization (6 modules, 34 theorems, `Check.lean` axiom audit). |
| [`paper/`](paper/) | Full preprint [`bpath.pdf`](paper/bpath.pdf) ([source](paper/bpath.tex)), compact conference edition [`bpath_conference.pdf`](paper/bpath_conference.pdf) ([source](paper/bpath_conference.tex)), and generated tables (`paper/tables/`). |
| [`tools/`](tools/README.md) | Verification gates (`check_*.py`), archiving benchmark runner (`run_bench.py`), table/dossier/asset renderers (`render_tables.py`, `render_standalone.py`, `render_assets.py`), dataset fetcher (`fetch_datasets.py`), release packager (`package_release.py`), build matrices, sanitizer scripts, and C/C++ probes (`probe_ablation.c`, `probe_external.cpp`, `probe_*.c`). |
| [`results/`](results/) | Canonical `benchmark_data.csv`, interactive dashboard [`benchmark_results.html`](results/benchmark_results.html), offline dossier [`benchmark_results_standalone.html`](results/benchmark_results_standalone.html), and tracked raw logs under [`results/runs/`](results/runs/). |
| [`docs/`](docs/PERFORMANCE.md) | Detailed experimental ledger ([`PERFORMANCE.md`](docs/PERFORMANCE.md)) and formal/decomposition audit notes ([`THEORY_AUDIT.md`](docs/THEORY_AUDIT.md)). |
| [`reproduce.sh`](reproduce.sh), [`Dockerfile`](Dockerfile) | Single-command artifact evaluation (`--verify`, `--fetch-data`, `--bench`) and self-contained Ubuntu 24.04 container. |
| [`SECURITY.md`](SECURITY.md), [`FAQ.md`](FAQ.md), `.github/` | Coordinated vulnerability disclosure policy, executive TL;DR &amp; critical review dossier ([`FAQ.md`](FAQ.md)), GitHub Actions CI, CodeQL (`c-cpp`, `python`), Dependabot, and `CODEOWNERS`. |
| `assets/` | Reproducible Retina visuals (`banner.png`, `how_it_works.png`, `chart_regimes.png`, `chart_scaling.png`, `chart_ratio.png`), generated and checked by `tools/render_assets.py`. |

```bash
# 1. Build with asserts + -Werror & run all 8 CTest suites
cmake -S . -B build/debug -DCMAKE_BUILD_TYPE=Debug -DBPATH_WERROR=ON \
  && cmake --build build/debug -j \
  && ctest --test-dir build/debug --output-on-failure

# 2. Run ASan + UBSan over all 5 runtime targets (with runtime self-check)
bash tools/run_sanitizers.sh

# 3. Audit all 34 Lean 4 theorems (zero sorry, standard axioms)
python3 tools/check_lean_axioms.py

# 4. Run all 13 documentation, dataset, asset, naming, reference, and standalone-HTML gates
python3 tools/check_readme_numbers.py \
  && python3 tools/check_dashboard.py \
  && python3 tools/render_standalone.py --check \
  && python3 tools/render_assets.py --check \
  && python3 tools/check_build_commands.py \
  && python3 tools/check_paper.py \
  && python3 tools/check_gate_list.py \
  && python3 tools/check_naming.py \
  && python3 tools/check_refs.py \
  && python3 tools/check_git_refs.py \
  && python3 tools/check_lint_scope.py \
  && python3 dial/tools/check_readme_numbers.py \
  && python3 dial/tools/check_extra_csv.py
```

</details>

---

## Technical FAQ & Scope

> [!TIP]
> **Want the complete 12-question executive matrix (prior art vs. AMOT 1990 / MLB 1996, IEEE-754 ULP analysis, adversarial worst cases, 24/7 daemon safety, and open scope boundaries)?** Read **[`FAQ.md`](FAQ.md)**.

- **Is `bpath`'s speedup just C micro-optimization or a tuned 4-ary heap?**  
  No — **the baseline itself (`dijkstra_ref` / `dij4`) IS already a tuned 4-ary indexed heap** running on the exact same contiguous CSR graph, reusable workspace, and `-O3 -march=native` compiler flags, and we also benchmark against `Boost.Graph` CSR, `std::priority_queue`, and `boost::heap::pairing_heap`. `bpath` beats all of them by replacing the $\Theta(\log n)$ comparison tree with exact non-comparison queues (`dial2` 2-level-bitmap circular ring and IEEE-754 `radix16` / `radix2`; `heap4` is only a tiny-ball cutoff for $K \le 64$). Three measurements prove the gain is algorithmic rather than a flat constant factor: (1) the speedup **widens with graph size $n$** (`1.55×` at $10^3 \to$ `2.53×` at $10^6$, `2.71×` on `roadNet-CA`, up to `4.57×` at $10^7$), (2) the compile-time ablation isolates the gain to the $\Theta(n)$-capped ring + 2-level bitmap, and (3) sparse local queries eliminate $\Theta(n)$ buffer clears entirely (**12.4–56,106×**).
- **What is new compared to classic Dial (1969), Multi-Level Buckets (1996), and AMOT Radix Heaps (1990)?**  
  `bpath` builds directly on those classic monotone queue foundations and adds five capabilities missing from single-source integer/unsigned C++ radix queues: (1) native **signed initial potentials** $d_0 : S \to \mathbb{R}$ via an order-preserving IEEE-754 bit bijection (`ieeeOrd_strictMono`, proven in Lean 4) with a zero-XOR direct-bit fast path when $\min d_0 \ge 0$; (2) an explicit floating-point anti-aliasing precision guard (`ring_precision_ok`) auto-dispatching between `dial2` (with a pure-`uint32_t` `8 B/arc` SWAR fast path) and 256-bucket `occ[4]` `radix16` / `radix2`; (3) the unified 6-axis non-SSSP operator $\mathrm{BPath}(G, S, d_0, B, K, T)$ with $O(|V_{\text{reached}}| + |E_{\text{reached}}|)$ generation-stamped sparse queries; (4) integrated `v0.2` runtime `CPUID`/`XGETBV` SIMD, zero-`malloc` peripheral `ALT`/`Bi-ALT`, periodic FIFO traffic, arc-state turn rules without line-graph blowup, and `8 B/arc` `float32` compact CSR; and (5) **34 machine-checked Lean 4 theorems** (including same-budget composition and a mechanized refutation of $B/2$).
- **Why not compare against Contraction Hierarchies (CH), PHAST, or static road hierarchies?**  
  Different problem class for the zero-preprocessing tables. CH and PHAST require heavy static preprocessing on fixed single-metric networks (and break down on high-treewidth graphs like `web-Google`), whereas our canonical SSSP, Voronoi, and sparse tables measure **100% online, zero-preprocessing** drop-in replacements for Dijkstra / `Boost.Graph` when edge weights change dynamically. Starting in **`v0.2`**, `bpath` also includes optional single-target `A*`, bidirectional search, peripheral `Landmarks` (`ALT` / `Bi-ALT`, **27.9–280.7×** faster than unidirectional P2P on 500k road grids whenever live weights satisfy $w_{\text{live}} \ge w_{\text{landmark}}$), periodic FIFO time-dependent routing, and arc-state turn restrictions — reported in their own dedicated table (`docs/PERFORMANCE.md` §17) so landmark-assisted P2P speedups are never conflated with zero-preprocessing SSSP.
- **Does bucketing `double` weights introduce approximation or rounding errors (and why does `probe_external.cpp` check $10^{-6}$)?**  
  **Zero bucket quantization error.** `dial2` is entered only on exact integers or when `ring_precision_ok` proves zero bucket aliasing across the active window; all continuous reals, exponential spans, sub-quantum weights, and signed potentials auto-dispatch to `radix16` / `radix2` (`ieeeOrd_strictMono`). On exact integer weights and unique-sum `double` paths, `bpath` distances are **bit-identical (`0 ULP`)** to `dijkstra_ref`; on continuous reals with tied paths, distinct queues can relax equal-length paths in different orders and differ by 1–2 ULPs (`~10^{-15}`) due to standard IEEE-754 `double` addition non-associativity (`probe_external.cpp` applies a uniform $10^{-6}$ sanity check across all five C/C++ libraries, while 32-bit `float` precision is used *only* when explicitly selecting `bpath_compact_graph` or `-DBPATH_WEIGHT_FLOAT`).
- **Why show 43,510× / 56,106× on sparse queries alongside 1.75–2.71× on full SSSP?**  
  They measure two distinct regimes and are kept in separate tables on purpose. Full-graph SSSP (**1.75–2.71×** vs. `dij4`, **1.13–2.52×** vs. `Boost.Graph` CSR) and full-graph Voronoi (**1.57–2.65×**) are apples-to-apples whole-graph comparisons. Sparse local queries (`bpath_query_sparse_ws`, **12.4–1,587×** on real roads; up to **43k–56k×** on small balls in a 200k graph) highlight a structural asymptotic difference: even an early-exit dense Dijkstra pays $\Theta(n)$ per query to clear distance arrays, whereas 32-bit generation stamps keep work strictly $O(|V_{\text{reached}}| + |E_{\text{reached}}|)$.
- **Are the Dijkstra and `Boost.Graph` baselines fair?**  
  Yes. In the canonical C benchmark, `dijkstra_ref` (a tuned 4-ary heap) and `bpath` share thread-local workspace reuse, run in shuffled order per round with a 256 MB cache flush, and report median + IQR over 15 rounds. In the real-world C++ harness (`tools/probe_external.cpp`), all five engines (`bpath`, `dij4`, `std::priority_queue`, `boost::heap::pairing_heap` with native handle-based `decrease-key`, and `boost::dijkstra_shortest_paths` on `boost::compressed_sparse_row_graph`) run on the exact same pre-built contiguous CSR outside the timed loop.
- **What do the 34 Lean 4 theorems prove — and what do they not prove?**  
  They formally verify the **mathematical specifications and invariants** (`Bpath`, `Radix`, `Bms`, `Prune`, `Compose`, `Rounds`) under standard axioms with zero `sorry`. They are **not** CompCert/VST-style translation validation of the C99 AST or compiler lowering; the C implementation is cross-checked against those invariants by 8 CTest suites (`test_bpath.c` `393,384` API checks + `42,102` Dial checks + adversarial/property tests), `DIAL_WINDOW_CHECK`, self-checked ASan+UBSan, `clang-tidy`, and CodeQL.
- **Did you really implement the STOC 2025 $O(m \log^{2/3} n)$ algorithm faithfully?**  
  Yes. `src/duan7.c` implements `FindPivots`, the block-list structure (`Insert` / `BatchPrepend` / `Pull`), base-case bounded mini-Dijkstra, and recursive decomposition up to $n = 10^7$. Following the December 2026 port audit (`docs/THEORY_AUDIT.md` §15), `duan7_completeness` enforces **`0 / 0 / 0` incomplete sets** (`incomplete_u = 0, incomplete_base = 0, incomplete_seeds = 0`) across `6,600` trials in all 6 weight regimes, and `ops / (m log^{2/3} n)` drops monotonically from `0.797` to `0.309` across $n = 10^3 \dots 10^7$ (`results/runs/probe_duan7_2026-12-13.txt`). Even with exact completeness and confirmed $m \log^{2/3} n$ operation scaling, recursive block-list constant factors keep `src/duan7.c` **2.0–3.2× slower** than a 4-ary heap (**2.0× slower** than heap and **6.4× slower** than `bpath` at $n = 10^7$).
- **How does `bpath` handle adversarial inputs, negative edges, 24/7 daemon wrap-around, and SIMD safety?**  
  Negative edge weights $w(e) < 0$ or `NaN` are deterministically rejected (`BPATH_ERR_INVALID_WEIGHT`), whereas signed initial potentials $d_0(s) \in \mathbb{R}$ preserve edge monotonicity ($d(u) + w \ge d(u)$) and run natively on `radix16`. Extreme weight spans bypass `dial2` into `radix16`/`radix2` ($\le 16$ nibble moves/key); 32-bit generation stamps safely `memset`-reset on `UINT32_MAX` wrap-around; `u32` SWAR fast paths guard `(uint64_t)n * max_w < INT32_MAX`; runtime SIMD checks `CPUID` + `OSXSAVE` + `XGETBV(0)` (preventing `SIGILL` when OS/VM disables AVX-512 state); and every `*_ws` call uses a lock-free caller-owned workspace (`512 B` L1 ring for `[1..100]`, `<= 2 MiB` recycled push arena) in zero-dependency C99. See **[`FAQ.md`](FAQ.md)** for full details and honest hardware/baseline scope boundaries.

---

## Artifact Evaluation & One-Command Reproduction

```bash
# Verify C/C++ suites (8 CTest targets + Boost self-test), Lean 4 axioms, and all doc/paper/dataset gates:
./reproduce.sh --verify

# Fetch public 9th DIMACS / DIMACS10-OSM / SNAP datasets and re-run release benchmarks (without clobbering canonical CSV):
./reproduce.sh --fetch-data && ./reproduce.sh --bench

# Or run the full artifact verification inside a clean Ubuntu 24.04 container:
docker build -t bpath-ae . && docker run --rm bpath-ae

# Generate ready-to-upload Zenodo (.zip/.tar.gz), arXiv, and conference LaTeX bundles in build/dist/:
python3 tools/package_release.py
```

---

## Ecosystem & Related Projects

### Official `bpath` Ports, Language Bindings & Domain Extensions

| Project | Stack | Scope |
|---|---|---|
| [**`bpath-rs`**](https://github.com/danalec/bpath-rs) | Rust (`#![no_std]` + SIMD) | Native Rust port and SIMD workspace (`bpath`, `bpath-simd` / `AVX2` / `AVX-512` / `NEON`) implementing the full `v0.2` solver, `ALT`/`Bi-ALT`, FIFO/turn road routing, and `8 B/arc` compact CSR. |
| [**`bpath-py`**](https://github.com/danalec/bpath-py) | Python / CPython C99 | Zero-dependency, GIL-releasing CPython C99 bindings for `bpath` (`dial2` + IEEE-754 `radix16` + sublinear sparse queries) with zero-copy NumPy / SciPy CSR support. |
| [**`bpath-nx`**](https://github.com/danalec/bpath-nx) | Python / NetworkX 3.x | Official NetworkX 3.x backend plugin (`backend="bpath"`) accelerating shortest-path, multi-source, and bounded radius workflows via `bpath`. |
| [**`bpath-pg`**](https://github.com/danalec/bpath-pg) | PostgreSQL / C99 | Native C99 PostgreSQL routing extension for exact shortest paths, sub-millisecond travel-time isochrones, and multi-source Voronoi partitions (+ 8 Lean 4 theorems). |
| [**`bpath-bio`**](https://github.com/danalec/bpath-bio) | C99 / `pthreads` | Network medicine, drug repurposing, synthetic lethality, and lock-free parallel Brandes betweenness centrality engine powered by `bpath` (+ 9 Lean 4 theorems). |

### Downstream Engines Powered by `bpath-rs`

| Project | Domain | Description |
|---|---|---|
| [**`tanukijson`**](https://github.com/danalec/tanukijson) | SIMD JSON & Columnar Engine | High-performance multi-core SIMD JSON engine (compact tape, arena DOM, on-demand reader, JSON Pointer/JSONPath, serializer/minifier, Tesla Valve prefilter, and Venturi columnar engine). |
| [**`rgx`**](https://github.com/danalec/rgx) | Polyglot Document & Code Search | Zero-dependency, `ripgrep`-compatible CLI and full-text search engine across source trees, PDFs, Office documents, archives, databases, mail, media metadata, and GGUF/LLM models. |
| [**`rgy`**](https://github.com/danalec/rgy) | Native Search & Launcher Daemon | Cross-platform native file/content search engine, launcher, and background indexing daemon for Windows, Linux, and macOS. |

---

## Paper & Citation

> Dan Alec Yamaguchi. **bpath: Span-Independent and Exact Bucket Queues for Bounded Multi-Source Relaxation.** Preprint, 2026 — not peer reviewed.
> [[Full Preprint PDF (34 pp.)](paper/bpath.pdf)] [[LaTeX](paper/bpath.tex)] · [[Conference Edition PDF (12 pp.)](paper/bpath_conference.pdf)] [[LaTeX](paper/bpath_conference.tex)] · [[DOI 10.5281/zenodo.25328477](https://doi.org/10.5281/zenodo.25328477)] · [[ORCID 0009-0002-9725-7779](https://orcid.org/0009-0002-9725-7779)] · [[CITATION.cff](CITATION.cff)] · [[.zenodo.json](.zenodo.json)]

```bibtex
@misc{yamaguchi2026bpath,
  author       = {Yamaguchi, Dan Alec},
  title        = {{{bpath}: Span-Independent and Exact Bucket Queues
                  for Bounded Multi-Source Relaxation}},
  year         = {2026},
  doi          = {10.5281/zenodo.25328477},
  howpublished = {\url{https://doi.org/10.5281/zenodo.25328477}},
  note         = {Preprint, not peer reviewed}
}
```

## Acknowledgments

Grateful acknowledgment to [**Leonardo Henrique Neumann**](https://github.com/leonardohn) (University of Campinas — Unicamp) for insightful discussions and feedback during the development of this work.

## License & References

Licensed under the **Apache License 2.0** ([`LICENSE`](LICENSE)).

1. Duan, R., Mao, J., Mao, X., Shu, X. and Yin, L. (2025). *Breaking the Sorting Barrier for Directed Single-Source Shortest Paths*. STOC 2025. [arXiv:2504.17033](https://arxiv.org/pdf/2504.17033) · [DOI](https://dl.acm.org/doi/10.1145/3717823.3718179)
2. Dial, R. B. (1969). *Algorithm 360: Shortest-path forest with topological ordering*. Communications of the ACM, 12(11), 632–633.
3. Dijkstra, E. W. (1959). *A note on two problems in connexion with graphs*. Numerische Mathematik, 1(1), 269–271.
4. Ahuja, R. K., Orlin, J. B. and Orlin, W. B. (1994). *Faster algorithms for finding shortest paths in sparse graphs*. Journal of the ACM, 41(5), 595–606.
5. Ahuja, R. K., Mehlhorn, K., Orlin, J. and Tarjan, R. E. (1990). *Faster algorithms for the shortest path problem*. Journal of the ACM, 37(2), 213–223.
6. Cherkassky, B. V., Goldberg, A. V. and Radzik, T. (1996). *Shortest paths algorithms: Theory and experimental evaluation*. Mathematical Programming, 73(2), 129–174.
7. Goldberg, A. V. and Harrelson, C. (2005). *Computing the shortest path: A\* search meets graph theory*. SODA 2005, 156–165.
