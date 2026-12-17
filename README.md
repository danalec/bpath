<div align="center">

<img src="assets/banner.png" alt="bpath — Span-independent, exact bounded multi-source shortest paths in C99" width="100%">

<br/>

**[Paper (PDF)](paper/bpath.pdf)** &nbsp;·&nbsp; **[Zenodo DOI](https://doi.org/10.5281/zenodo.25328477)** &nbsp;·&nbsp; **[Interactive Dashboard](results/benchmark_results.html)** &nbsp;·&nbsp; **[Offline Single-File Dossier](results/benchmark_results_standalone.html)** &nbsp;·&nbsp; **[Performance Record](docs/PERFORMANCE.md)** &nbsp;·&nbsp; **[Lean 4 Proofs](lean/README.md)** &nbsp;·&nbsp; **[Contributing](CONTRIBUTING.md)** &nbsp;·&nbsp; **[Security](SECURITY.md)**

<p>
  <sub>
    <a href="#what-is-bpath">Overview</a> &nbsp;·&nbsp;
    <a href="#how-it-works">How It Works</a> &nbsp;·&nbsp;
    <a href="#all-regime--non-sssp-performance">Non-SSSP &amp; Regimes</a> &nbsp;·&nbsp;
    <a href="#canonical-sssp-benchmark">Canonical SSSP</a> &nbsp;·&nbsp;
    <a href="#quick-start">Quick Start</a> &nbsp;·&nbsp;
    <a href="#c99-api-reference-includebpathh">C99 API</a> &nbsp;·&nbsp;
    <a href="#architecture--formal-verification">Lean 4 Proofs</a> &nbsp;·&nbsp;
    <a href="#technical-faq--scope">FAQ</a>
  </sub>
</p>

<p>
  <sub>Pure C99 &nbsp;•&nbsp; Zero external dependencies &nbsp;•&nbsp; Standalone C11 bucket queue in <code>dial/</code> &nbsp;•&nbsp; Apache-2.0</sub>
</p>

</div>

---

## What is `bpath`?

Whenever software finds the fastest driving route, draws a 15-minute delivery zone on a map, assigns every neighborhood to its closest warehouse, or navigates an AI agent across a game world, it is solving a **shortest-path problem** on a weighted network of nodes and links.

Most libraries treat every routing question as the same full-network scan using **Dijkstra's algorithm with a binary or 4-ary heap**. That is safe, but it leaves a large amount of speed on the table:

- A heap keeps candidates in a sorted tree, paying a logarithmic comparison cost on every single step.
- Even when you only care about places within a 10-minute radius or the 50 closest points, a standard dense solver still allocates and clears memory for the entire graph.
- Classic bucket queues (Dial's algorithm) remove tree sorting, but stall scanning empty buckets on long routes and break down on floating-point weights, extreme weight ranges, or negative starting offsets.

**`bpath`** solves all three problems in one zero-dependency C99 engine — returning **exact** shortest-path distances, with core invariants machine-checked in Lean 4.

### Pick the Query You Actually Need

Instead of forcing every workload through single-source full-graph Dijkstra, [`include/bpath.h`](include/bpath.h) models the general problem $\mathrm{BPath}(G, S, d_0, B, K, T)$ directly:

| Real-world question | How `bpath` runs it | Measured speedup vs. Dijkstra |
|---|---|---:|
| **"Where can I reach within a time or cost limit?"** *(travel-time isochrones)* | `bpath_query_sparse_ws` with `budget = B` — touches only reachable nodes, never clears $O(n)$ memory | **27.5–43,510×** |
| **"What are the *K* closest locations?"** *($k$-nearest neighbors / `BaseCase`)* | `bpath_query_sparse_ws` with `max_settled = K` — stops immediately and returns the exact distance boundary $B'$ | **9.37–56,106×** |
| **"Which hub is closest to every node?"** *(multi-source Voronoi, optional head starts or delays)* | `bpath_solve_ws` with `root_out` and optional **signed** starting potentials `seed_d` | **1.57–1.95×** |
| **"What is the shortest path across the whole network?"** *(classic SSSP)* | `bpath_sssp_ws` — auto-dispatches across integers, uniform reals, exponential reals, and tiny floats | **1.86–4.57×** |

---

## How It Works

<p align="center">
  <img src="assets/how_it_works.png" alt="Visual comparison of Heap Dijkstra, Textbook Dial Queue, and bpath's bitmap ring plus IEEE-754 Radix Heap" width="100%">
</p>

Three concrete design choices explain the speedup — without trading away exactness:

1. **Skip empty buckets in one CPU instruction.** Instead of stepping slot-by-slot across empty gaps, `bpath` pairs a compact circular ring with a two-level occupancy bitmap (`occ0` + `occ1`). Finding the next active distance is a single hardware bit-scan (`ctz`), removing the $\Theta(nC)$ empty-bucket blow-up of textbook Dial queues on long paths.
2. **Never wipe a million-node array for a local query.** `bpath_query_sparse_ws` tracks visited nodes with a monotonically increasing 32-bit generation stamp. Answering a 46-node radius query inside a 200,000-node graph takes **1 microsecond** instead of 44 milliseconds — because untouched memory is never written.
3. **Choose the right exact queue automatically.** Before relaxing edges, `bpath` inspects the query size and weight range and picks one of four bit-exact monotone executors: `heap4` (tiny frontiers where bucket setup is unnecessary), `dial2` (integers and uniform reals that fit the circular ring), `radix16` (signed starting potentials, sub-quantum floats, or arbitrary reals via an order-preserving IEEE-754 bit mapping), or `radix2` (extreme exponential weight spreads at $n \ge 2 \times 10^6$).

> [!IMPORTANT]
> **Naming & honest scope.** **`bpath`** (`include/bpath.h`, `src/bpath.c`, `src/bpath_dial.c`) is the project and engine name, kept distinct from **DMSSY** (Duan, Mao, Mao, Shu, Yin, STOC 2025), which refers strictly to the theoretical paper and its comparison baselines (`ssp_duan`, `ssp_duan7`).
>
> **What is — and is not — claimed.** The bucket + Radix primitive beats the 4-ary heap across every measured weight regime, and the bounded DMSSY composition around it is exact and beats the heap on every measured workload (**1.02–1.30×** — `docs/PERFORMANCE.md` §9.4). However, the composition still costs **1.6–2.1×** over its own base case, and the STOC 2025 $O(m \log^{2/3} n)$ asymptotic bound implemented in `src/duan7.c` is **not** demonstrated in wall-clock time (**2.0–3.2×** slower than the heap for $n \ge 10^4$, **2.0×** at $n = 10^7$; paper Section 7.7).

---

## All-Regime & Non-SSSP Performance

<p align="center">
  <img src="assets/chart_regimes.png" alt="All-regime and multi-source speedup vs 4-ary heap Dijkstra and adaptive 4-executor dispatch" width="100%">
</p>

Measured on `clang 19.1.7 -O3 -march=native` (`results/runs/probe_bpath_2026-12-17.txt`; 10M-node regime sweep in `results/runs/probe_radix16_opt_2026-12-14.txt`, `docs/PERFORMANCE.md` §14, and [`paper/bpath.pdf`](paper/bpath.pdf) Sections 5.4, 7.8, and 7.9):

| Non-SSSP workload (`n = 200,000, m = 1,000,000`) | `bpath` (ms) | Baseline (ms) | Speedup | Executor |
|---|---:|---:|---:|---|
| Sparse isochrone `B = 80..210` (`46..24,418` settled) | 0.0010–1.6145 | 44.468 (full Dijkstra) | **27.5–43,510×** | `radix16` |
| Multi-source Voronoi `\|S\| = 16..1024` (zero seeds, `root_out`) | 20.17–20.62 | 37.22–40.26 (`heap4`) | **1.85–1.95×** | `dial2` |
| Multi-source Voronoi `\|S\| = 16..1024` (signed potentials `[-50, 50)`) | 23.59–24.22 | 37.09–38.59 (`heap4`) | **1.57–1.60×** | `radix16` |
| Cardinality-stopped $k$-NN / `BaseCase` (`K = 32..32,768`) | 0.0008–4.7427 | 44.436 (full Dijkstra) | **9.37–56,106×** | `heap4` / `radix16` |

---

## Real-World Graphs & External C++ Baselines

Measured on identical pre-built contiguous CSR graphs outside the timed loop (`results/runs/probe_realworld_2026-12-17.txt`, AMD Ryzen 7 255, `clang++ 23.1.7 -O3 -march=native`, Boost `1.92.0`, core 1 pinned, median of 5 runs; all 5 engines verified within $10^{-6}$ relative distance on every reachable vertex before timing; datasets fetched via `python3 tools/fetch_datasets.py`):

| Real-world graph | *n* | *m* | `bpath` (ms) | `dij4` (ms) | `std::pq` (ms) | `boost::pairing_heap` (ms) | Boost.Graph CSR (ms) | vs `dij4` | vs Boost.Graph |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `USA-road-d.NY` (9th DIMACS) | 264 346 | 733 846 | **23.434** | 41.706 | 43.529 | 96.490 | 27.536 | **1.78×** | **1.18×** |
| `USA-road-d.BAY` (9th DIMACS) | 321 270 | 800 172 | **28.570** | 50.062 | 51.362 | 113.671 | 32.244 | **1.75×** | **1.13×** |
| `belgium_osm` (DIMACS10) | 1 441 295 | 3 099 940 | **88.743** | 227.936 | 236.329 | 405.044 | 187.965 | **2.57×** | **2.12×** |
| `roadNet-CA` (SNAP) | 1 965 206 | 5 533 214 | **118.858** | 321.799 | 317.120 | 573.283 | 258.114 | **2.71×** | **2.17×** |
| `web-Google` (SNAP) | 875 713 | 5 105 039 | **68.232** | 162.411 | 132.549 | 258.132 | 171.775 | **2.38×** | **2.52×** |

- **Real-road non-SSSP queries (`USA-road-d.NY` / `USA-road-d.BAY`)**: sparse bounded isochrones (`bpath_query_sparse_ws`, $K = 128..32{,}768$) settle in **0.019–2.580 ms** vs **30.65–36.94 ms** full Dijkstra (**12.4× – 1,587×**); $128$-seed road Voronoi (`bpath_solve_ws`) finishes in **16.67 / 19.71 ms** vs **44.15 / 49.24 ms** multi-source `std::priority_queue` (**2.65× / 2.50×**) and **101.5 / 115.8 ms** `boost::heap::pairing_heap` (**6.09× / 5.88×**). (`docs/PERFORMANCE.md` §16, [`paper/bpath.pdf`](paper/bpath.pdf) Section 7.11)

---

## Canonical SSSP Benchmark

Unbounded single-source shortest paths on random graphs ($m = 5n$, weights uniform in $[0, 100)$). `gcc 16.2 -O3 -march=native`, single core (affinity pinned, raised priority), median of 15 rounds, 256 MB cache flush before each sample. Source: [`results/benchmark_data.csv`](results/benchmark_data.csv).

### 1. Runtime Scaling (Log–Log)

<p align="center">
  <img src="assets/chart_scaling.png" alt="Runtime scaling (log-log) for Dijkstra, DMMSY-Opt, DMMSY-Res and bpath across 14 graph sizes up to one million nodes" width="100%">
</p>

### 2. Runtime Relative to Dijkstra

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

- **Repeatability at $n = 10^6$**: across full repetitions of the same measured code path, speedups span **2.32×–2.79×** (the table above sits at **2.53×**; quiet vs. contended breakdown in `docs/PERFORMANCE.md` §11.1, linear-cursor predecessor in `docs/PERFORMANCE.md` §4). Quote **~2.3–2.8×**, not a single cherry-picked point.
- **Widening gap, not one flat ratio**: `bpath` runs at **0.65×** of Dijkstra's time at $n = 10^3$ (**1.55×**) and falls to **0.40×** at $n = 10^6$ (**2.53×**) as bucket work stops tracking the distance span.
- **Fair baseline**: `dijkstra_ref`, `ssp_duan`, `ssp_duan_research`, and `ssp_bpath` all reuse a thread-local workspace (under 1 % difference vs. fresh allocation at $n = 10^6$). Both heap-base DMSSY variants sit within noise of Dijkstra (**0.97–1.06×**).
- **Generator hygiene**: endpoints are sampled with 30-bit rejection rather than `rand() % n` (which under 15-bit `RAND_MAX` would isolate 97 % of a $10^6$-node graph; `docs/PERFORMANCE.md` §6).
- **Cross-machine validation (16 MiB L3)**: repeating all suites on a second Linux host with 6× less L3 cache (AMD Ryzen 7 255, CachyOS `7.3.8-1-cachyos`, `gcc 16.2.1` & `clang 23.1.7`, core 1 pinned) preserves **1.78–2.55×** across the 14 canonical sizes (**2.25× / 2.43×** at $n = 10^6$), **1.65–4.55×** across all four weight regimes up to $n = 10^7$, and **11.0–58,864×** on sparse local queries (`docs/PERFORMANCE.md` §15 and [`paper/bpath.pdf`](paper/bpath.pdf) Section 7.10).

<details>
<summary><strong>Deep dive: design ablation ("What the four decisions are worth") &amp; prepared prune tier</strong></summary>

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

Requires any C99 compiler (Clang with Fat LTO recommended for peak throughput) and CMake for preset builds.

```bash
# Build benchmark + correctness driver
gcc -O3 -march=native -DNDEBUG src/*.c -I include -o dmmsy_bench
clang -O3 -march=native -flto -fuse-ld=lld -DNDEBUG src/*.c -I include -o dmmsy_bench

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

    /* 1. Unbounded single-source shortest paths (zero-copy dense) */
    weight_t *d  = malloc(sizeof(weight_t) * g.n);
    node_t   *pr = malloc(sizeof(node_t)   * g.n);
    bpath_status st = bpath_sssp_ws(ws, &g, 0, d, pr);
    if (st != BPATH_OK) {
        fprintf(stderr, "bpath_sssp_ws: %s\n", bpath_status_str(st));
        return 1;
    }

    /* 2. Sublinear sparse isochrone / k-NN query (no O(n) buffer clear) */
    node_t   seeds[3]      = {0, 5, 9};
    weight_t potentials[3] = {-10.0, 2.5, 0.0}; /* signed potentials supported */
    bpath_opts opts        = bpath_opts_default();
    opts.budget            = 120.0;             /* inclusive D(v) <= 120.0   */
    opts.max_settled       = 1024;              /* stop after K settled      */

    bpath_entry  hits[1024];
    node_t       hit_count = 0;
    bpath_result res;
    st = bpath_query_sparse_ws(ws, &g, seeds, potentials, 3,
                               &opts, hits, 1024, &hit_count, &res);
    if (st == BPATH_OK) {
        printf("settled %u vertices up to B' = %.3f via %s\n",
               (unsigned)hit_count, (double)res.boundary,
               bpath_executor_str(res.executor_used));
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

| Function / Type | Purpose |
|---|---|
| `bpath_sssp_ws(ws, g, src, d_out, pr_out)` | Zero-copy unbounded single-source shortest paths (`pr_out` optional; implicit-workspace `bpath_sssp` also provided). |
| `bpath_solve_ws(ws, g, src, seed_d, len_src, opts, d_out, pr_out, root_out, res_out)` | Zero-copy dense multi-source solver with optional signed `seed_d`, Voronoi `root_out`, and stopping metadata `res_out`. |
| `bpath_query_sparse_ws(ws, g, src, seed_d, len_src, opts, out_buf, out_cap, out_len, res_out)` | Sublinear $O(\|E_B\| + \|V_B\|)$ generation-stamped sparse query emitting settled `(v, pr, root, d)` entries in monotone distance order (`out_buf == NULL && out_cap == 0` counts only). |
| `bpath_workspace_create()` / `bpath_workspace_destroy(ws)` | Reusable per-thread workspace (never shared across threads; `NULL` in `*_ws` returns `BPATH_ERR_NULL_WORKSPACE`). |
| `bpath_invalidate_graph_cache_ws(ws)` | Invalidates cached graph weight statistics (`max_w`, `min_pos_w`, `minw[]`) after mutating `g->edges` weights in place. |
| `bpath_opts` (`bpath_opts_default()`) | `budget` (`BPATH_UNBOUNDED` by default), `max_settled` ($K$, `0` = unlimited), `targets` + `len_targets`, and `flags` (`BPATH_BOUND_INCLUSIVE`, `BPATH_BOUND_EXCLUSIVE`, `BPATH_STOP_ANY_TARGET`, `BPATH_STOP_ALL_TARGETS`, `BPATH_PRUNE_MINW`, `BPATH_FORCE_*`). |
| `-DBPATH_WEIGHT_FLOAT` / `-DBPATH_NODE_64` | Compile-time switches selecting `float` distances (default `double`) and `uint64_t` node IDs (default `uint32_t`). |

---

## Architecture & Formal Verification

### Engine Lineup

| Entry point | Header | Queue / strategy | Role |
|---|---|---|---|
| `bpath_solve_ws`, `bpath_query_sparse_ws`, `bpath_sssp_ws` | [`include/bpath.h`](include/bpath.h) | Adaptive 4-executor (`heap4` / `dial2` / `radix16` / `radix2`) | **Primary API** — generalized non-SSSP & all-regime SSSP |
| `ssp_bpath`, `bmsp_bpath` | [`include/common.h`](include/common.h) | Two-level-bitmap Dial ring + Radix-16 fallback + DMSSY recursion | Canonical benchmark engine & same-budget composition |
| `dijkstra_ref` | [`include/common.h`](include/common.h) | 4-ary indexed heap, reusable workspace | Fair textbook baseline |
| `ssp_duan`, `ssp_duan_research` | [`include/common.h`](include/common.h) | 4-ary heap base under DMSSY recursion | Heap-base comparison variants |
| `ssp_duan7`, `ssp_duan7_dial` | [`include/common.h`](include/common.h) | Faithful STOC 2025 `FindPivots` + block DS + base case | Empirical audit of the published decomposition (`src/duan7.c`) |

### Core Invariants & Lean 4 Proofs ([`lean/`](lean/README.md))

The [`lean/`](lean/README.md) development (Lean 4 + Mathlib `v4.35.0`) mechanizes the mathematical contracts with **zero `sorry`** and **standard axioms only** (`Classical.choice`, `Quot.sound`, `propext`), audited by `python3 tools/check_lean_axioms.py` (**34 theorems**):

| Module | Mechanized results |
|---|---|
| `lean/Bms.lean` | Same-budget warm-started composition (`composition_exact`) & counterexample proving $B/2$ drops in-budget vertices (`b_half_chain_counterexample`) |
| `lean/Prune.lean` | Bit-exactness of min-out-arc vertex pruning (`composition_exact_pruned`) |
| `lean/Compose.lean` | Multi-level structural composition invariants & warm-cover preservation |
| `lean/Rounds.lean` | Exactness of bounded round-committed relaxation (`composition_exact_of_rounds_ge`) & necessity of `WarmCovers` (`commit_contract_without_cover`) |
| `lean/Radix.lean` | IEEE-754 order-preserving bijection (`ieeeOrd_strictMono`), monotone Radix Heap strict descent & bound (`radix_strict_descent`, `radix_descent_bound`), two-executor exactness (`two_executor_exact`) |
| `lean/Bpath.lean` | Generalized non-SSSP exactness (`bpath_settled_exact`, `bpath_strict_below_exact`), $k$-NN & target-set stopping (`k_stop_exact`, `target_stop_any_exact`, `target_stop_all_exact`), $O(1)$ generation-stamped sparse equivalence (`sparse_gen_equiv`) |

<details>
<summary><strong>Repository layout &amp; full local verification commands</strong></summary>

| Path | Description |
|---|---|
| [`include/`](include/README.md) | Public C99 headers: [`bpath.h`](include/bpath.h) (generalized API) and [`common.h`](include/common.h) (CSR graphs, status codes, workspaces, comparison engines). |
| [`src/`](src/README.md) | C99 implementations: `bpath.c` (adaptive 4-executor engine), `bpath_dial.c` (Dial ring + Radix-16 fallback + composition), `dijkstra.c`, `dmmsy_opt.c`, `dmmsy_res.c`, `dmmsy_bound.c`, `duan7.c`, `workspace.c`, `common.c`, and `benchmark.c`. |
| [`tests/`](tests/) | `test_bpath.c` (354,505 checks covering signed potentials, sparse queries, Voronoi, $k$-NN, targets, and forced executors) and `hardening.c` (adversarial corpus, property tests, workspace/status API). |
| [`dial/`](dial/README.md) | Standalone C11 two-level-bitmap bucket queue: header-only, own benchmark, DIMACS reader, 42 102-check suite, and single-file amalgamation. |
| [`lean/`](lean/README.md) | Lean 4 formalization (6 modules, 34 theorems, `Check.lean` axiom audit). |
| [`paper/`](paper/) | Full preprint [`bpath.pdf`](paper/bpath.pdf) ([source](paper/bpath.tex)), compact conference edition [`bpath_conference.pdf`](paper/bpath_conference.pdf) ([source](paper/bpath_conference.tex)), and generated tables (`paper/tables/`). |
| [`tools/`](tools/README.md) | Verification gates (`check_*.py`), archiving benchmark runner (`run_bench.py`), table/dossier/asset renderers (`render_tables.py`, `render_standalone.py`, `render_assets.py`), dataset fetcher (`fetch_datasets.py`), release packager (`package_release.py`), build matrices, sanitizer scripts, and C/C++ probes (`probe_ablation.c`, `probe_external.cpp`, `probe_*.c`). |
| [`results/`](results/) | Canonical `benchmark_data.csv`, interactive dashboard [`benchmark_results.html`](results/benchmark_results.html), offline dossier [`benchmark_results_standalone.html`](results/benchmark_results_standalone.html), and tracked raw logs under [`results/runs/`](results/runs/). |
| [`docs/`](docs/PERFORMANCE.md) | Detailed experimental ledger ([`PERFORMANCE.md`](docs/PERFORMANCE.md)) and formal/decomposition audit notes ([`THEORY_AUDIT.md`](docs/THEORY_AUDIT.md)). |
| [`reproduce.sh`](reproduce.sh), [`Dockerfile`](Dockerfile) | Single-command artifact evaluation (`--verify`, `--fetch-data`, `--bench`) and self-contained Ubuntu 24.04 container. |
| [`SECURITY.md`](SECURITY.md), `.github/` | Coordinated vulnerability disclosure policy, GitHub Actions CI, CodeQL (`c-cpp`, `python`), Dependabot, and `CODEOWNERS`. |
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

- **Why not compare against Contraction Hierarchies (CH), PHAST, or A\*?**  
  Different problem class. CH/PHAST require heavy static preprocessing and target fixed single-metric road networks; A\* requires a single target and an admissible heuristic. `bpath` is a **100% online, zero-preprocessing** exact drop-in replacement for Dijkstra / Boost.Graph when edge weights change dynamically, no heuristic is available, or queries are multi-source Voronoi, bounded isochrones, or signed-potential relaxations.
- **Does bucketing `double` weights introduce approximation or rounding errors?**  
  No. The circular Dial ring (`dial2`) is entered only when an explicit precision guard (`ring_precision_ok`) guarantees zero bucket aliasing across the active window. Arbitrary continuous reals, extreme exponential weight ranges, sub-quantum weights, and signed starting potentials auto-dispatch to the Base-16 IEEE-754 monotone Radix Heap (`radix16`), which uses an order-preserving `double -> uint64_t` bijection (`ieeeOrd_strictMono`) and produces exact shortest-path distances.
- **Why show 43,510× / 56,106× on sparse queries alongside 1.75–2.71× on full SSSP?**  
  They measure two different things and are kept in separate tables on purpose. Full-graph SSSP (**1.75–2.71×** vs. `dij4`, **1.13–2.52×** vs. Boost.Graph CSR) and full-graph Voronoi (**1.57–2.65×**) are apples-to-apples whole-graph comparisons. Sparse local queries (`bpath_query_sparse_ws`, **12.4–1,587×** on real roads; up to **43k–56k×** on small balls in a 200k graph) highlight a structural advantage: even an early-exit dense Dijkstra pays $\Theta(n)$ per query to clear distance arrays, whereas 32-bit generation stamps keep work strictly $O(|V_{\text{reached}}| + |E_{\text{reached}}|)$.
- **Are the Dijkstra and Boost.Graph baselines fair?**  
  Yes. In the canonical C benchmark, `dijkstra_ref` (a tuned 4-ary heap) and `bpath` share thread-local workspace reuse, run in shuffled order per round with a 256 MB cache flush, and report median + IQR over 15 rounds. In the real-world C++ harness (`tools/probe_external.cpp`), all five engines (`bpath`, `dij4`, `std::priority_queue`, `boost::heap::pairing_heap` with native handle-based `decrease-key`, and `boost::dijkstra_shortest_paths` on `boost::compressed_sparse_row_graph`) run on the exact same pre-built contiguous CSR outside the timed loop.
- **What do the 34 Lean 4 theorems prove — and what do they not prove?**  
  They formally verify the **mathematical specifications and invariants** (`Bms`, `Prune`, `Compose`, `Rounds`, `Radix`, `Bpath`) under standard axioms with zero `sorry`. They are **not** CompCert/VST-style translation validation of the C99 AST or compiler lowering; the C implementation is cross-checked against those invariants by 8 CTest suites (`354,505` API checks + `42,102` Dial checks + adversarial/property tests), `DIAL_WINDOW_CHECK`, self-checked ASan+UBSan, `clang-tidy`, and CodeQL.
- **Did you really implement the STOC 2025 $O(m \log^{2/3} n)$ algorithm faithfully?**  
  `src/duan7.c` implements `FindPivots`, the block-list structure (`Insert` / `BatchPrepend` / `Pull`), base-case bounded mini-Dijkstra, and recursive decomposition up to $n = 10^7$. The STOC 2025 bound is an asymptotic breakthrough in the comparison-addition model for arbitrary real weights, whereas real hardware operates on finite integers and 64-bit IEEE-754 floats; in wall-clock time `src/duan7.c` remains **2.0–3.2×** slower than a 4-ary heap (**2.0×** at $n = 10^7$), and we openly gate its measured base-case seed completeness deviation under `duan7_completeness`.
- **Why single-core C99 instead of multi-threaded / GPU / Rust?**  
  Every `*_ws` entry point takes a caller-owned workspace with no hidden global mutable state, so multi-threaded applications run independent queries concurrently across cores with zero lock contention (verified under pthreads in `tests/hardening.c`). Pure zero-dependency C99 gives a small, stable ABI that embeds cleanly into C, C++, Rust, Python, Go, and GIS/database engines, alongside a standalone C11 single-header queue in `dial/`.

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
