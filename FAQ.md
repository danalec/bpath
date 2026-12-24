# `bpath` — Technical FAQ & Critical Review Dossier (TL;DR)

This document answers the toughest questions raised by **systems engineers** (C/C++/Rust/GIS/routing practitioners) and **academic referees** (algorithm engineering, theoretical computer science, and formal verification). Every number below traces directly to a reproducible probe and an archived log under [`results/runs/`](results/runs/) or [`docs/PERFORMANCE.md`](docs/PERFORMANCE.md).

---

## 30-Second Executive TL;DR Matrix

| Critique / Question | One-Line Verdict | Primary Proof / Source |
|---|---|---|
| **"Is `bpath` just a micro-optimized 4-ary heap?"** | **No.** The *baseline* (`dij4`) is already a tuned 4-ary indexed heap on the exact same CSR & workspace; `bpath` replaces comparison trees with non-comparison bit-parallel queues (`dial2`, `radix16`, `radix2`), and its speedup **grows with $n$** (`1.55×` at $10^3 \to$ `2.53×` at $10^6$). | [Q1](#q1-is-bpaths-speedup-just-c-micro-optimization-or-a-4-ary-heap-trick) · `docs/PERFORMANCE.md` §11.1, §16 |
| **"Does it only beat your own hand-rolled baseline?"** | **No.** Beats `Boost.Graph` CSR (`1.13–2.52×`), `boost::heap::pairing_heap` (`2.50–6.09×`), `std::priority_queue`, and `dij4` (`1.75–2.71×`) on 5 public road/OSM/web networks (`USA-road-d.NY/BAY`, `belgium_osm`, `roadNet-CA`, `web-Google`). | [Q1](#q1-is-bpaths-speedup-just-c-micro-optimization-or-a-4-ary-heap-trick) · `tools/probe_external.cpp` · `docs/PERFORMANCE.md` §16.1 |
| **"Is `bpath` an implementation of STOC 2025 $O(m \log^{2/3} n)$?"** | **No.** Different computational model (Word-RAM / IEEE-754 hardware queues vs. comparison–addition recursion). STOC 2025 lives separately in `src/duan7.c` solely as an empirical baseline and runs **2.0–3.2× slower** than a 4-ary heap. | [Q2](#q2-how-does-bpath-differ-from-stoc-2025-dmssy--and-is-your-stoc-2025-baseline-faithful) · `docs/THEORY_AUDIT.md` §15 · `docs/PERFORMANCE.md` §12 |
| **"Was your STOC 2025 (`src/duan7.c`) baseline unfaithful or buggy?"** | **No.** `duan7_completeness` enforces **`0 / 0 / 0` incomplete sets** across `6,600` trials in all 6 weight regimes, and `ops / (m log^{2/3} n)` drops monotonically `0.797 → 0.309` across $10^3..10^7$ — yet constant factors keep it **6.4× slower** than `bpath` at $10^7$. | [Q2](#q2-how-does-bpath-differ-from-stoc-2025-dmssy--and-is-your-stoc-2025-baseline-faithful) · `tools/probe_duan7_complete.c` |
| **"What is new vs. Dial (1969), MLB (1996), and AMOT Radix Heaps (1990)?"** | Signed initial potentials $d_0 \in \mathbb{R}$ via total-order IEEE-754 bijection, anti-aliasing float precision guard (`ring_precision_ok`), unified 6-axis non-SSSP operator with $O(\|V_{\text{reached}}\|+\|E_{\text{reached}}\|)$ generation stamps, `v0.2` SWAR/SIMD/`ALT`/FIFO/turns/compact `f32`, and 34 Lean 4 proofs. | [Q3](#q3-dial-1969-multi-level-buckets-1996-and-amot-radix-heaps-1990-are-classic--what-is-actually-new-here) · [`paper/bpath.pdf`](paper/bpath.pdf) |
| **"Is `bpath` just an SSSP solver with early exit?"** | **No.** It solves $\mathrm{BPath}(G, S, d_0, B, K, T)$ natively: multi-source Voronoi (`root_out`), signed potentials $d_0 \in \mathbb{R}$, budgets $B$, $k$-NN caps $K$ returning exact boundary $B'$, target sets $T$, zero-reset sparse queries, `ALT`/`Bi-ALT`, periodic FIFO, and zero-line-graph turns. | [Q5](#q5-why-is-the-non-sssp-operator-mathrmbpathg-s-d_0-b-k-t-more-than-dijkstra-with-an-if-break) · [`include/bpath.h`](include/bpath.h) · `lean/Bpath.lean` |
| **"Why not compare SSSP tables against Contraction Hierarchies (CH)?"** | Different problem class: CH/CCH/PHAST require static/metric preprocessing on road topologies, whereas zero-preprocessing tables measure 100% online dynamic graphs (including `web-Google`). Preprocessed `ALT`/`Bi-ALT` (**27.9–280.7×**) is isolated in its own table. | [Q4](#q4-why-not-compare-zero-preprocessing-tables-against-contraction-hierarchies-ch-cch-crp-or-phast) · `docs/PERFORMANCE.md` §17 |
| **"Does bucketing `double` weights lose floating-point precision?"** | **Zero bucket quantization error.** `dial2` runs only when `ring_precision_ok` proves zero bucket aliasing; otherwise `radix16` uses an exact order-preserving IEEE-754 bijection (`ieeeOrd_strictMono`). | [Q6](#q6-is-bpath-bit-exact-or-10-6-approximate-on-ieee-754-floating-point-weights) · `lean/Radix.lean` |
| **"Why allow negative seed potentials $d_0 < 0$ but reject negative edges $w < 0$?"** | Monotonicity requires $d(u) + w(u,v) \ge d(u) \iff w(u,v) \ge 0$, which holds for *any* finite signed starting offset $d_0(s) \in \mathbb{R}$. Negative edges or `NaN` are deterministically rejected (`BPATH_ERR_INVALID_WEIGHT`). | [Q7](#q7-why-do-signed-initial-potentials-d_0s--0-work-while-negative-edge-weights-we--0-are-rejected) · `tests/test_bpath.c` |
| **"Are time-dependent & turn-restricted solvers exact without a line graph?"** | **Yes.** `bpath_profile` enforces the periodic FIFO condition (`slope >= -1.0` including wrap-around), and `bpath_turn_table` indexes states over CSR arcs `0..m` (supporting P-loops with zero $L(G)$ memory blowup). | [Q8](#q8-how-do-fifo-time-dependent-and-turn-restricted-routing-stay-exact-without-line-graph-blowup) · `src/bpath_routing.c` |
| **"Where are the worst cases — can adversarial inputs break `bpath`?"** | Extreme weight spans / adversarial powers of two bypass `dial2` into `radix16`/`radix2` ($\le 16$ nibble moves/key); tiny balls ($K \le 64$) bypass ring setup via `heap4`; generation wrap-around (`UINT32_MAX`), `XGETBV(0)`, and integer overflow are all guarded. | [Q9](#q9-what-are-the-adversarial-or-worst-case-inputs-for-bpath) · [Q10](#q10-is-the-c99-code-hardened-for-247-production-daemons-overflow-wrap-around-simd-sigill-ram-threads) |
| **"Do the 34 Lean 4 theorems prove the C99 code has no bugs?"** | They prove the **mathematical invariants** (`zero sorry`, standard axioms), not the C99 AST (unlike CompCert/VST). C99 parity is enforced by `435,486+` test checks, self-checked ASan+UBSan, `clang-tidy`, `clang --analyze`, and CodeQL. | [Q11](#q11-what-do-the-34-lean-4-theorems-prove--and-where-could-a-bug-still-hide) · [Q12](#q12-what-are-the-honest-current-limitations-and-open-scope-boundaries) |

---

## Part I — Algorithmic Novelty, Baselines & Prior Art

### Q1. Is `bpath`'s speedup just C micro-optimization or a 4-ary heap trick?

**TL;DR:** No — **the baseline (`dijkstra_ref` / `dij4`) *is already* a tuned 4-ary indexed heap** compiled with the exact same flags (`-O3 -march=native`), running over the exact same pre-built contiguous CSR graph and reusable thread-local workspace, alongside `Boost.Graph` CSR (`boost::dijkstra_shortest_paths`), `boost::heap::pairing_heap` (native handle-based `decrease-key`), and `std::priority_queue`.

Four independent pieces of evidence prove the speedup is structural rather than constant-factor tuning:

1. **The gap widens with graph size $n$:** On the 14-size canonical sweep (`results/benchmark_data.csv`), `bpath` takes **0.65×** of 4-ary heap Dijkstra's runtime at $n = 10^3$ (**1.55×**) and drops to **0.40×** at $n = 10^6$ (**2.53×**; **2.71×** on `roadNet-CA`, and up to **4.57×** at $n = 10^7$). A compiler or loop-unrolling tweak produces a flat ratio; replacing $\Theta(\log_4 n)$ heap comparisons with $O(1)$ hardware bit-scans (`ctz`) widens with $\log n$.
2. **`heap4` is never used on full-graph solves:** Inside `bpath`, `BPATH_EXEC_HEAP4` is strictly a micro-query fast-exit for tiny local balls ($K \le 64$) where initializing even a 512-byte ring is unnecessary. Every full-graph and medium/large query runs on `dial2`, `radix16`, or `radix2`.
3. **Compile-time 4-binary ablation (`tools/probe_ablation.c`):** Toggling *only* the $\Theta(n)$ ring cap and 2-level occupancy bitmap inside the exact same C translation unit isolates the speedup directly to those data-structure invariants (`docs/PERFORMANCE.md` §16.2).
4. **Cold-cache & cross-host survival:** Every canonical sample flushes 256 MB of LLC and randomizes engine order (`src/benchmark.c`), workspace reuse differs by `< 1%` from fresh allocation at $n = 10^6$, and repeating all benchmarks on a second Linux host with **6× smaller L3 cache** (16 MiB AMD Ryzen 7 255) preserves **1.78–2.55×** on canonical SSSP and **1.65–4.55×** across weight regimes (`docs/PERFORMANCE.md` §15).

---

### Q2. How does `bpath` differ from STOC 2025 (DMSSY) — and is your STOC 2025 baseline faithful?

**TL;DR:** `bpath` and STOC 2025 **DMSSY** (Duan, Mao, Mao, Shu, Yin, *"Breaking the Sorting Barrier for Directed Single-Source Shortest Paths"*) solve different problems in different computational models. `bpath` **never** invokes DMSSY recursion in `include/bpath.h`; `src/duan7.c` (`ssp_duan7`) is included strictly as a **verified, faithful empirical baseline** of the STOC 2025 paper.

- **Different models of computation:** DMSSY proves $O(m \log^{2/3} n)$ deterministic SSSP in the **comparison–addition model**, where weights are opaque real numbers and inspecting bits or indexing buckets is forbidden. Real CPUs operate on finite integers and IEEE-754 floating-point words (**Word-RAM / IEEE-754 model**), where `bpath` exploits two-level bitmaps (`ctz`), order-preserving IEEE-754 bit bijections, and SIMD.
- **Proof that `src/duan7.c` is faithful (not a strawman):**
  1. **Zero completeness violations (`0 / 0 / 0`):** Following the December 2026 port audit (`docs/THEORY_AUDIT.md` §15), the `duan7_completeness` CTest gate (`tools/probe_duan7_complete.c`) verifies across all 6 weight regimes (`120` gate trials in both bucket and heap modes, plus `6,600` full-sweep trials including tied zero-weight graphs) that **zero** level sets `U`, **zero** base-case sets, and **zero** recursive sub-call seeds ever carry an overestimated label (`incomplete_u = 0`, `incomplete_base = 0`, `incomplete_seeds = 0`, `wrong = 0`).
  2. **Confirmed $m \log^{2/3} n$ operation decay:** Across four orders of magnitude ($n = 10^3 \dots 10^7$ in `results/runs/probe_duan7_2026-12-13.txt`), the normalized operation ratio `ops / (m log^{2/3} n)` drops monotonically from **`0.797` down to `0.309`**, empirically confirming the paper's asymptotic operation count.
  3. **Wall-clock reality:** Even with $O(m \log^{2/3} n)$ operation scaling confirmed, recursive `FindPivots` rounds and block-list `Insert`/`BatchPrepend`/`Pull` indirection make `src/duan7.c` **2.0–3.2× slower** than a 4-ary heap for $n \ge 10^4$ (`8.88 s` vs. `4.35 s` heap and `1.38 s` `bpath` at $n = 10^7$ — **6.4× slower** than `bpath`).
- **What happens if you combine them (`bmsp_bpath`)?** Replacing DMSSY's heap base case with `bpath`'s bucket queue under same-budget warm-started recursion (`src/bpath_dial.c`, proven exact in `lean/Bms.lean`) beats a 4-ary heap (**1.02–1.30×**; `docs/PERFORMANCE.md` §9.4), **but** the recursion still adds **1.6–2.1× overhead** compared to running `bpath` directly without recursion.

---

### Q3. Dial (1969), Multi-Level Buckets (1996), and AMOT Radix Heaps (1990) are classic — what is actually new here?

**TL;DR:** `bpath` builds directly on classic monotone queue theory — Dial (1969), Denardo & Fox (1979), Ahuja, Mehlhorn, Orlin & Tarjan (1990), and Cherkassky, Goldberg & Radzik (1996) — and extends them in five concrete ways that existing single-source integer/unsigned C++ queues (such as `SPLIB` or `akiba::radix_heap`) do not provide:

1. **Signed initial potentials $d_0 : S \to \mathbb{R}$ and arbitrary IEEE-754 reals without weight shifting:** Classic bucket and unsigned radix queues assume non-negative integer keys starting at $0$. `bpath` formalizes and deploys a branchless total-order IEEE-754 signed bijection (`ieeeOrd_strictMono` in `lean/Radix.lean`, canonicalizing `-0.0 -> +0.0`) with an automatic zero-XOR direct-bit fast path when $\min_{s \in S} d_0(s) \ge 0$.
2. **Precision-guarded adaptive dispatch (`ring_precision_ok`):** Rather than forcing callers to choose between an integer Dial queue and a float heap, `bpath` inspects graph weight statistics once (cached per workspace) and enters `dial2` (including a pure-`uint32_t` `8 B/arc` SWAR fast path) *if and only if* `ring_precision_ok` guarantees zero floating-point bucket aliasing across the active window; otherwise it seamlessly dispatches to 256-bucket flat-bitmap `radix16` (`uint64_t occ[4]`) or `radix2`.
3. **Unified 6-axis non-SSSP operator $\mathrm{BPath}(G, S, d_0, B, K, T)$ + sublinear generation stamps:** Combines dense zero-copy Voronoi/multi-source execution with $O(|V_{\text{reached}}| + |E_{\text{reached}}|)$ generation-stamped sparse queries (`bpath_query_sparse_ws`) that eliminate $\Theta(n)$ initialization.
4. **Integrated `v0.2` routing & microarchitecture in pure zero-dependency C99:** Runtime `CPUID` + `OSXSAVE` + `XGETBV(0)` SIMD dispatch (`AVX-512VL`, `AVX2`, `SSE2`, `NEON`, `SWAR`), zero-`malloc` peripheral `ALT`/`Bi-ALT` with finite disconnection caps, periodic FIFO time-dependent profiles, arc-state turn restrictions with a 4096-bit L1 `(u, v)` approach filter (zero line-graph expansion), and `8 B/arc` `float32` continental `CompactGraph` (`-47.1%` CSR RAM).
5. **Machine-checked formalization (34 Lean 4 theorems, zero `sorry`):** Mechanizes the IEEE-754 bijection, alias-free in-place radix compaction (`radix_strict_descent`, `radix_descent_bound`), sparse generation equivalence (`sparse_gen_equiv`), $k$-NN/target/budget stopping contracts, min-out-arc pruning, and same-budget composition (plus a mechanized counterexample `b_half_chain_counterexample` refuting $B/2$ budget halving).

---

### Q4. Why not compare zero-preprocessing tables against Contraction Hierarchies (CH), CCH, CRP, or PHAST?

**TL;DR:** Because preprocessing hierarchies and zero-preprocessing dynamic solvers answer fundamentally different operational constraints — and conflating them in one speedup ratio is a classic benchmarking fallacy.

- **When CH / CCH / PHAST win:** Static or fixed-topology road networks with small vertex separators where seconds-to-minutes of offline hierarchy construction (or metric customization) can be amortized across thousands of point-to-point queries.
- **When zero-preprocessing `bpath` is required:**
  1. **Dynamic or per-query edge weights** (live traffic assimilation, Johnson reweighting in min-cost flow, maze rip-up-and-reroute in EDA, game/robotics dynamic obstacles) where any preprocessing cost exceeds the query itself.
  2. **Non-planar / high-treewidth graphs** (`web-Google`, social/citation graphs, financial contagion, bioinformatics networks) where road separators collapse and CH shortcuts explode.
  3. **Local sublinear balls ($B < \infty$ or $K < \infty$) and signed multi-source Voronoi**, where `bpath_query_sparse_ws` settles local neighborhoods in **1–30 µs** with zero preprocessing at all.
- **Goal-directed P2P when lightweight preprocessing *is* allowed (`v0.2`):** `bpath` provides `A*`, bidirectional search, and 16-landmark `ALT` / symmetric `Bi-ALT` (**`0.116–0.472 ms`**, **27.9–280.7×** faster than unidirectional P2P on 500k grids), reported in a dedicated table (`docs/PERFORMANCE.md` §17) so preprocessed P2P speedups are never mixed into zero-preprocessing SSSP claims.
- **Important admissibility boundary for `ALT` under live traffic:** Landmark lower bounds remain valid whenever live edge weights satisfy $w_{\text{live}}(e) \ge w_{\text{landmark}}(e)$ (e.g., landmarks built on free-flow travel times while live congestion only *increases* delays). If an edge weight drops *below* the precomputed lower-bound metric, `ALT` potentials lose admissibility until landmarks are refreshed — in that regime, use the zero-preprocessing solvers (`bpath_shortest_path_ws`, `bpath_query_sparse_ws`, `bpath_sssp_ws`).

---

## Part II — Non-SSSP Semantics & IEEE-754 Numerical Exactness

### Q5. Why is the non-SSSP operator $\mathrm{BPath}(G, S, d_0, B, K, T)$ more than "Dijkstra with an `if break`"?

**TL;DR:** Naive "early-exit Dijkstra" still allocates and clears $O(n)$ distance/predecessor arrays before relaxing edge 1, lacks signed initial potential support on bucket queues, and often gets boundary tie-breaking wrong.

`bpath` guarantees six formally specified contracts (`lean/Bpath.lean`):

1. **Sublinear $O(|V_{\text{reached}}| + |E_{\text{reached}}|)$ complexity (`sparse_gen_equiv`):** `bpath_query_sparse_ws` touches memory proportional *only* to the settled ball — yielding **12.4–1,587×** speedups on real NY/BAY road networks and up to **56,106×** on small radius/$k$-NN queries in 200k-node graphs.
2. **Exact raised monotone boundary $B'$ under cardinality cap $K$ (`k_stop_exact`):** Stopping after $K$ settled vertices returns `res.boundary = B'` with the formal guarantee that *every* vertex $v$ with true distance $D(v) < B'$ is already in the settled set and carries its exact distance.
3. **Inclusive ($D(v) \le B$) vs. strict exclusive ($D(v) < B$) budgets (`bpath_settled_exact`, `bpath_strict_below_exact`):** Essential both for exact travel-time isochrones and for recursive multi-stage composition without coverage gaps.
4. **Multi-source Voronoi attribution (`root_out[v]`):** Propagates the winning origin $s \in S$ alongside predecessor `pr_out[v]` in a single pass (**2.50–2.65×** faster than `std::priority_queue` and **5.88–6.09×** faster than `boost::pairing_heap` on 128-hub NY/BAY road Voronoi).
5. **Signed starting potentials $d_0(s) \in \mathbb{R}$:** Models dispatch head starts, preparation delays, and reduced-cost potentials directly in `radix16`.
6. **Target-set stopping (`BPATH_STOP_ANY_TARGET` / `BPATH_STOP_ALL_TARGETS`):** Proven exact (`target_stop_any_exact`, `target_stop_all_exact`) with $O(1)$ generation-stamped target tracking.

---

### Q6. Is `bpath` "bit-exact" or "$10^{-6}$ approximate" on IEEE-754 floating-point weights?

**TL;DR:** **`bpath` introduces zero bucket quantization or approximation error.** The apparent tension between "exact" and the "$10^{-6}$" check in `probe_external.cpp` comes purely from standard IEEE-754 floating-point addition non-associativity across tied paths:

- **Zero bucket aliasing:** `dial2` is selected *only* when weights are exact integers (pure-`uint32_t` arithmetic, zero FP rounding) or when `ring_precision_ok` proves distinct representable sums cannot collide in the same ring bucket. All other `double` workloads run on `radix16` / `radix2`, which compare and bucket full 64-bit IEEE-754 keys via the strict order-preserving bijection `ieeeOrd_strictMono`.
- **When distances are bit-for-bit identical (`0 ULP`):** On all integer-weighted graphs (including 9th DIMACS roads) and on any floating-point graph where shortest-path sums are unique, `bpath` produces **bit-identical** `double` distances to `dijkstra_ref`.
- **When 1–2 ULP (`~10^{-15}`) differences can occur:** IEEE-754 `double` addition is not associative: $(a + b) + c$ and $(d + e) + f$ along two mathematically equal-length paths can differ in the last 1–2 bits depending on extraction tie-breaking order across distinct priority queues (`bpath` vs. `std::priority_queue` vs. `Boost.Graph`). `probe_external.cpp` validates all five C/C++ engines within a uniform $10^{-6}$ relative check before timing (which also accommodates optional 32-bit `float` runs).
- **When 32-bit `float` precision is used:** *Only* when the caller explicitly constructs a `bpath_compact_graph` (`8 B/arc` continental mode) or compiles with `-DBPATH_WEIGHT_FLOAT`. Default `bpath_*` APIs always compute in full 64-bit `double`.

---

### Q7. Why do signed initial potentials $d_0(s) < 0$ work while negative edge weights $w(e) < 0$ are rejected?

**TL;DR:** Monotone label-setting (Dijkstra, Dial, and Radix Heaps) requires only that **relaxing an edge never produces a label smaller than the vertex currently being extracted**:

$$d(u) + w(u, v) \ge d(u) \iff w(u, v) \ge 0.$$

- Because $w(u, v) \ge 0$ holds on every arc, the sequence of extracted minimum labels $m_1 \le m_2 \le \dots$ remains **monotonically non-decreasing** even when seeds start at negative values like $d_0(s_1) = -45.5,\ d_0(s_2) = +12.0$.
- Textbook Dial queues fail on $d_0(s) < 0$ only because they use $d(v)$ directly as an unsigned array index. `bpath`'s `radix16` maps the entire signed IEEE-754 `double` line $(-\infty, +\infty)$ monotonically onto `0..UINT64_MAX` (`weight_to_ord64`), handling negative potentials natively with zero graph mutation.
- Conversely, a **negative edge weight** $w(u, v) < 0$ violates monotonicity ($d(u) + w(u, v) < d(u)$), requiring Bellman–Ford or Johnson's potential preprocessing. `bpath` validates weights and seed potentials up front and deterministically returns `BPATH_ERR_INVALID_WEIGHT` or `BPATH_ERR_INVALID_SEED_POTENTIALS` (including on `NaN` or `-INF`/`+INF` seeds) rather than looping or silently returning wrong labels.

---

### Q8. How do FIFO time-dependent and turn-restricted routing stay exact without line-graph blowup?

**TL;DR:** Both `v0.2` road-routing modules (`src/bpath_routing.c`) enforce the exact mathematical preconditions required for polynomial label-setting optimality:

1. **Periodic FIFO Time-Dependent Routing (`bpath_profile`):**
   - In general non-FIFO time-dependent networks (where departing *later* can arrive *earlier*, i.e., overtaking on a single link), finding a shortest path without waiting is **NP-hard**.
   - `bpath_profile_create` validates the **FIFO (non-overtaking) property** across every piecewise-linear segment *and* across the periodic wrap-around boundary: $\frac{\tau(t_{i+1}) - \tau(t_i)}{t_{i+1} - t_i} \ge -1.0$. Under FIFO, arrival time $A(t) = t + \tau(t)$ is monotonically non-decreasing, so `Radix16` label-setting extracts exact earliest-arrival paths in $O(m + n \log C)$-style monotone pass order (**`0.202 ms`** on 500k 50-hop urban routes).
2. **Arc-State Turn Restrictions & Penalties (`bpath_turn_table`):**
   - Building an explicit line graph $L(G)$ turns vertices into arcs and arcs into turn pairs, blowing up memory to $O\!\left(\sum_v \deg^-(v)\deg^+(v)\right)$ (often **3–6× larger** than $G$ at urban intersections).
   - Instead, `bpath_shortest_path_with_turns_ws` runs generation-stamped `Radix16` directly over the **existing CSR arc indices `0..m - 1`** (storing the tail vertex `u` per active arc state), preceded by an inline **4096-bit L1 `(u, v)` approach bitmap** inside `bpath_turn_table` that skips binary search in $O(1)$ on unrestricted intersections. This handles forbidden turns, penalized left turns, global U-turn penalties, and **P-loop maneuvers** (where the optimal path must traverse the same intersection twice via a side block to avoid a forbidden left turn) with **zero line-graph allocation** (**`0.579 ms`** on 500k 50-hop routes, verified against an explicit line-graph $L(G)$ oracle in `tests/test_bpath.c`).

---

## Part III — Systems Engineering, Adversarial Inputs & Production Safety

### Q9. What are the adversarial or worst-case inputs for `bpath`?

**TL;DR:** Every priority queue has worst-case regimes; `bpath` is engineered so adversarial inputs trigger **clean automatic dispatch** rather than catastrophic degradation:

- **Adversarial weight spans (`[1, 10^{12}]`) or exponential powers of two (`2^0, 2^1, ..., 2^{60}`):** Textbook Dial queues blow up in RAM or loop $\Theta(nC)$ times. In `bpath`, any span exceeding the $\Theta(n)$ ring cap or `ring_precision_ok` bypasses `dial2` and runs on `radix16` (or `radix2` at $n \ge 2 \times 10^6$). By `lean/Radix.lean` (`radix_descent_bound`), each 64-bit IEEE-754 key can descend through **at most 16 nibble buckets** (`8` in `float32` compact mode) over its entire lifetime, keeping worst-case queue work strictly bounded (**1.27–2.19× faster** than 4-ary heap Dijkstra even on `[1e-6, 1e9]` exponential weights; `docs/PERFORMANCE.md` §14).
- **Tiny graphs ($n < 200$) or tiny $K$-NN cutoffs ($K \le 64$):** Initializing bucket bitmaps would cost more than 20 heap swaps — so `bpath` automatically short-circuits to `heap4` (`0.0008 ms` at $K = 32$).
- **Ultra-dense graphs ($m = \Theta(n^2)$) with zero `decrease-key` pressure:** When almost all runtime is spent scanning contiguous CSR edge arrays rather than sifting the queue, *any* priority queue's relative speedup narrows toward `~1.1–1.4×` (never slower than `dij4`, because `bpath`'s relaxation loop carries zero per-edge budget branches and uses `8 B/arc` SWAR loads on integers).
- **Adversarial tied zero-weight plateaus:** Tested explicitly in `tests/hardening.c`, `tests/test_bpath.c`, and `tools/probe_duan7_complete.c` (`zero` and `two-valued` regimes).

---

### Q10. Is the C99 code hardened for 24/7 production daemons (overflow, wrap-around, SIMD `SIGILL`, RAM, threads)?

**TL;DR:** Yes — every systems failure mode common to research C code is explicitly guarded and tested:

1. **32-bit generation-stamp wrap-around (`UINT32_MAX`):** `bpath_query_sparse_ws`, bidirectional search, and arc-state turn routing advance a `uint32_t` generation counter instead of clearing $O(n)$ arrays. When `gen` reaches `UINT32_MAX` (after $4.29 \times 10^9$ queries), `bpath` automatically `memset`-clears `stamp[]` to zero and resets `gen = 1` — zero stale-stamp corruption in long-running servers.
2. **Integer fast-path overflow guard:** The pure-`uint32_t` `Dial2` + `8 B/arc` `nbr_vw` fast path is entered only when `scale == 1`, all weights are exact non-negative integers, and `(uint64_t)n * max_w < INT32_MAX`; larger integer sums transparently run in 64-bit `double` / `radix16` with zero overflow risk.
3. **OS-safe runtime SIMD detection (`CPUID` + `OSXSAVE` + `XGETBV(0)`):** Checking `CPUID` alone causes `SIGILL` crashes in virtual machines or OS kernels that disable AVX/AVX-512 register state saving. `src/bpath.c` verifies both `OSXSAVE` and `XGETBV(0)` XMM/YMM/ZMM bits before dispatching `avx2` or `avx512`, caching the result atomically, with 100% portable 64-bit `SWAR` / `scalar` C99 fallbacks on all other CPUs.
4. **Lean `v0.2` workspace RAM footprint:** Instead of pre-allocating multi-megabyte rings, `v0.2` sizes `Dial2` rings lazily to `next_pow2(ceil(max_w * scale) + 2)` (`512 B` in L1 for weights `[1..100]`), recycles 64-bit SWAR push slots via an $O(1)$ free list (`<= 2 MiB` initial cap), skips allocating `seed_stamp` on single-source calls (`len_src == 1`), and offers `bpath_compact_graph` (`8 B/arc` `float32`, **-47.1%** CSR RAM).
5. **Lock-free multi-threading & zero silent truncation:** Zero mutable global state on hot paths; one `bpath_workspace` per thread scales across cores with zero locks (verified under `pthreads` in `tests/hardening.c`). Any abnormal condition returns one of 15 explicit `bpath_status` codes (including `BPATH_ERR_TRUNCATED`) while leaving output buffers trustworthy.

---

## Part IV — Formal Verification & Honest Limitations

### Q11. What do the 34 Lean 4 theorems prove — and where could a bug still hide?

**TL;DR:** The [`lean/`](lean/README.md) development (Lean 4 + Mathlib `v4.37.1`, audited by `python3 tools/check_lean_axioms.py` for **zero `sorry`** and **standard axioms only**: `Classical.choice`, `Quot.sound`, `propext`) proves the **algorithmic and bit-level mathematical contracts**, not the C99 compiler AST:

- **Formally proven in Lean 4:**
  - `lean/Bpath.lean`: exactness of bounded/strict-below settling, $k$-NN boundary $B'$ (`k_stop_exact`), `ANY`/`ALL` target-set stopping, and $O(1)$ generation-stamped sparse equivalence (`sparse_gen_equiv`).
  - `lean/Radix.lean`: strict monotonicity and injectivity of the signed IEEE-754 bit mapping (`ieeeOrd_strictMono`, `ieeeOrd_inj`), lexicographic bucket order, strict downward nibble descent (`radix_strict_descent`), 16/8-move lifetime cap (`radix_descent_bound`), and two-executor equivalence (`two_executor_exact`).
  - `lean/Bms.lean`, `Prune.lean`, `Compose.lean`, `Rounds.lean`: same-budget warm-started recursion (`composition_exact`), mechanized counterexample proving $B/2$ drops in-budget vertices (`b_half_chain_counterexample`), bit-exact min-out-arc pruning (`composition_exact_pruned`), and bounded round-committed relaxation.
- **Where a bug could theoretically hide (and how we close it empirically):** Because this is not a CompCert/VST machine-checked proof of the C99 pointer/SIMD implementation itself, an implementation bug (off-by-one index, pointer alias, or SIMD lane mismatch) would live in the C99 translation. We close that gap via **8 CTest suites** (`393,384` oracle/fuzz checks in `tests/test_bpath.c` across *all* forced SIMD tiers + `42,102` checks in `dial/tests/test_dial.c` + adversarial/property tests in `tests/hardening.c`), `DIAL_WINDOW_CHECK`, **self-checked ASan + UBSan** (`tools/run_sanitizers.sh`), `clang-tidy`, `clang --analyze`, and GitHub CodeQL.

---

### Q12. What are the honest current limitations and open scope boundaries?

1. **Legacy academic integer-only C++ queues not yet wired into `probe_external.cpp`:** Our external C++ benchmark compares against the standard production C++ baselines (`Boost.Graph` CSR, `boost::heap::pairing_heap`, `std::priority_queue`, and tuned 4-ary heap `dij4`). Standalone research C++ integer queues (such as Goldberg's 1996 `SPLIB` MLB or `akiba/radix_heap`, which lack signed potentials, `ring_precision_ok` float dispatch, sparse generation queries, and `v0.2` routing contracts) are cited as prior art rather than re-ported into `probe_external.cpp`.
2. **Measured bare-metal hardware diversity:** All archived timing logs in `results/runs/` come from two bare-metal `x86_64` Zen Linux hosts (a 96 MiB L3 host and a 16 MiB L3 CachyOS host). Portable C99/C11 builds (`NEON` on `aarch64`, Windows MSVC, macOS, FreeBSD, and **Haiku/Renku**) are supported and CI-tested for correctness, and we deliberately refrain from publishing ARM64 or Intel Xeon speedup claims until backed by dedicated bare-metal logs under `results/runs/`.
3. **Static graphs during a single call:** Like `Boost.Graph` CSR, `CSRGraph` / `bpath_compact_graph` expects immutable topology during a query. Edge *weights* can be mutated in place between queries on the same CSR by calling `bpath_invalidate_graph_cache_ws(ws)` ($O(1)$ cache flag reset); topological edge insertions/deletions rebuild the CSR.

---

## Ecosystem & Production Adoption

Beyond this C99 reference repository (and the standalone single-header C11 queue in [`dial/`](dial/README.md)), the `bpath` family powers an ecosystem of language bindings, database/scientific extensions, and production engines:

- **Ports, Bindings & Domain Extensions:** [**`bpath-rs`**](https://github.com/danalec/bpath-rs) (`#![no_std]` Rust + SIMD), [**`bpath-py`**](https://github.com/danalec/bpath-py) (GIL-releasing CPython C99 + zero-copy NumPy/SciPy CSR), [**`bpath-nx`**](https://github.com/danalec/bpath-nx) (NetworkX 3.x `backend="bpath"` plugin), [**`bpath-pg`**](https://github.com/danalec/bpath-pg) (PostgreSQL shortest-path, isochrone & Voronoi extension), and [**`bpath-bio`**](https://github.com/danalec/bpath-bio) (C99/`pthreads` network medicine & parallel Brandes centrality), and [**`bpath-isis`**](https://github.com/danalec/bpath-isis) (C99/SIMD IS-IS ECMP, Flex-Algo, TI-LFA & N-1/N-2 resilience).
- **Downstream Systems Using `bpath-rs`:** [**`tanukijson`**](https://github.com/danalec/tanukijson) (multi-core SIMD JSON & Venturi columnar engine), [**`rgx`**](https://github.com/danalec/rgx) (zero-dependency full-text & polyglot document/archive/ML search CLI), and [**`rgy`**](https://github.com/danalec/rgy) (cross-platform native search engine, launcher & daemon).

