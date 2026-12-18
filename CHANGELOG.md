# Changelog

All notable changes to this project are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[Semantic Versioning](https://semver.org/spec/v2.0.0.html) from 1.0.0 onward.
Below 1.0.0 the commit history is the record.

Entries are written for readers deciding whether to upgrade, so they lead with
what a caller can observe, not with what a file was renamed to.

## [Unreleased]

## [0.2.0] - 2026-12-18

### Added

- **Runtime SIMD kernel auto-detection & monomorphized dispatch
  (`include/bpath.h`, `src/bpath.c`, `src/bpath_kernels_inc.h`)**: probes
  `CPUID` (`AVX`, `AVX2`, `BMI1`, `BMI2`, `LZCNT`, `AVX-512F/CD/DQ/VL`) plus
  `OSXSAVE` and `XGETBV(0)` once per process (cached atomically) and dispatches
  whole-solver monomorphized kernels (`avx512`, `avx2`, `simd128`, `swar_pipe`,
  `swar`, `scalar`) via target attributes while keeping the default binary 100%
  portable. Exposes `bpath_detected_kernel`, `bpath_kernel_is_supported`,
  `bpath_kernel_str`, and `BPATH_KERNEL_*` overrides in `bpath_opts.flags`.
- **Sublinear point-to-point shortest path & `O(1)` sparse-node lookup
  (`bpath_shortest_path*`, `bpath_sparse_node_ws`)**: reconstructs exact
  `start -> goal` vertex paths without allocating temporary arrays, using a
  sublinear generational `Dial2 u32` fast path on exact integer graphs.
- **Goal-directed point-to-point routing: `BiCsrGraph`, peripheral `Landmarks`,
  `A*`, bidirectional Dijkstra, `ALT`, and symmetric `Bi-ALT`
  (`src/bpath_astar.c`, `src/bpath_astar_inc.h`)**: `O(n + m)` CSR transpose
  (`bpath_bi_graph_from_csr`), farthest-point landmark tables in vertex-major
  `[v * k + l]` layout with finite upper caps (`max_from`, `max_to`) that
  guarantee strict triangle-inequality consistency and zero `NaN`/`+INF` on
  disconnected graphs, zero-`malloc` stack query buffers for `k <= 32`, and
  fused SIMD `(h_f, h_b)` lower-bound reductions under Goldberg-Harrelson
  symmetric `Bi-ALT`.
- **Real-world road-network routing: periodic FIFO time-dependent profiles and
  arc-state turn restrictions (`src/bpath_routing.c`,
  `src/bpath_routing_inc.h`)**: piecewise-linear travel-time profiles
  (`bpath_profile_create`, `bpath_profile_eval`) validated for the FIFO
  non-overtaking property (`slope >= -1.0` across interior and periodic
  wrap-around segments) with multi-source and P2P solvers
  (`bpath_solve_time_dependent*`, `bpath_shortest_path_time_dependent*`);
  compact sorted turn-rule tables (`bpath_turn_table_create`) accelerated by an
  inline 4096-bit L1 `(u, v)` approach filter (`uv_filter[64]`) and an
  arc-state solver (`bpath_shortest_path_with_turns*`) operating directly on
  CSR arcs `0..m` (supporting P-turn loops with zero line-graph memory blowup).
- **Continental `8 B/arc` 32-bit `float` compact mode (`src/bpath_compact.c`)**:
  packs each directed arc into one 64-bit SWAR word (`(w_u32 << 32) | v` or
  `(w_f32_bits << 32) | v`, cutting 500K-vertex CSR graph RAM by 47.1% from
  32.38 MiB to 17.14 MiB), paired with a 128-bucket `Radix16F32` queue (`occ[2]`,
  8 B entries) and a 32-bit `CompactDial2` queue with vectorized `u32 -> float`
  write-out (`bpath_solve_compact`, `bpath_sssp_compact`,
  `bpath_driving_distance_compact`, `bpath_voronoi_compact`,
  `bpath_shortest_path_compact`).
- **Expanded oracle/fuzz verification & `v0.2` benchmark harness
  (`tests/test_bpath.c`, `tools/probe_v02.c`)**: expands `tests/test_bpath.c`
  from 354,505 to 393,384 checks (`test_bpath`: 7-kernel × 5-executor parity,
  `O(n^2)` oracle fuzz for `ALT`/`Bi-ALT` up to `k = 35` on disconnected graphs, explicit line-graph
  `L(G)` turn-restriction fuzz + P-loop test, periodic FIFO oracle fuzz,
  200-step shared-workspace interleaving stress test, and `CompactGraph` parity)
  and adds `probe_v02` (`results/runs/probe_v02_cachyos_2026-12-18.txt`).

### Changed

- **Reengineered `BPATH_EXEC_DIAL2`, pure-`uint32_t` integer fast path, and
  `BPATH_EXEC_RADIX16` (`src/bpath.c`)**: removes `bucket_q` entirely from
  `BPathDial2` (sizing `bucket_head` and `occ0` lazily to `ring_size`, down to
  128 slots = 512 B in L1 for `[1..100]` weights, with 64-bit SWAR push nodes
  and `clamp(n, 4096, 1 << 18)` initial arena reserve), adds a 2-slot workspace
  graph cache with `8 B/arc` SWAR `nbr_vw` + `dist_u32` traversal and vectorized
  `u32 -> double` write-out, replaces `Radix16`'s two-level `uint16_t` masks
  with a flat 4-word `uint64_t occ[4]` bitmap + bit-direct positive IEEE-754
  keys + AVX-512VL 4-wide re-bucketing, and validates single-source calls
  (`len_src == 1`) in `O(1)` without touching `seed_stamp`.
- **Clang + LLD + Fat LTO CMake presets (`CMakeLists.txt`,
  `CMakePresets.json`)**: prefers Clang/LLVM + LLD (`-fuse-ld=lld`) + Fat LTO
  (`-flto` with `llvm-ar`/`llvm-ranlib`) by default on `Release` builds with
  graceful fallback when LTO archivers or LLD are unavailable, adds
  `release-portable` and `release-gcc` (`-flto=auto` with `gcc-ar`) presets,
  and extends `tools/check_build_commands.py` to enforce link completeness for
  `src/bpath_{astar,routing,compact}.c`.

## [0.1.0] - 2026-12-17

### Added

- **Generalized non-SSSP `bpath` API and engine (`include/bpath.h`,
  `src/bpath.c`, `tests/test_bpath.c`, `tools/probe_bpath.c`)**: introduces
  `bpath` as the unambiguous project/library name for bounded multi-source
  shortest paths (`BPath(G, S, d_0, B, K, T)`), with zero-copy dense output
  (`bpath_solve_ws`, optional Voronoi `root_out`), truly sublinear
  $O(|E_B| + |V_B|)$ generation-stamped sparse queries (`bpath_query_sparse_ws`),
  finite signed initial seed potentials, inclusive/exclusive budgets,
  cardinality-capped stopping (`max_settled = K` returning raised boundary
  $B'$), target-set early exit (`ANY_TARGET`/`ALL_TARGETS`), and adaptive
  4-executor dispatch (`heap4`, `dial2`, `radix16`, `radix2`). Verified across
  354,505 checks in `tests/test_bpath.c` (zero `clang-tidy` findings, clean
  under `-Werror` and ASan+UBSan) and measured in
  `results/runs/probe_bpath_2026-12-17.txt`.
- **Lean 4 formalization of `bpath` stopping & sparse storage (`lean/Bpath.lean`)**:
  proves signed-potential monotone exactness (`bpath_settled_exact`,
  `bpath_strict_below_exact`), cardinality-capped stopping (`k_stop_exact`),
  target-set early stopping (`target_stop_any_exact`, `target_stop_all_exact`),
  and $O(1)$ generation-stamped sparse equivalence to $O(n)$ dense resets
  (`sparse_reset_empty`, `sparse_write_spec`, `sparse_gen_equiv`), expanding
  `lean/Check.lean` and `tools/check_lean_axioms.py` to 34 audited theorems on
  standard axioms only.
- **Automated single-file offline dashboard generator (`tools/render_standalone.py`,
  `benchmark_results_standalone.html`)**: generates and `--check`-verifies a
  dependency-free single-file HTML report directly from `benchmark_data.csv`
  and all archived probe logs (including `probe_bpath_2026-12-17.txt`), with
  per-section provenance and client-side SVG/CSV exports.
- **Strict compiler warnings across CMake (`CMakeLists.txt`)**: enables
  `-Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wsign-conversion -Wcast-qual -Wstrict-prototypes -Wmissing-prototypes -Wformat=2 -Wundef`
  with opt-in `-DBPATH_WERROR=ON`, clearing all diagnostics across `src/`,
  `tests/`, `tools/`, and `dial/`.
- **Base-16 IEEE-754 monotone Radix Heap fallback (`src/bpath_dial.c`)**:
  replaces the `Fast4AryHeap` fallback in `run_heap_phase` (and directs
  `ssp_bpath_run`'s fallback path straight to `use_heap = 1`) using an
  order-preserving signed IEEE-754 bijection (`weight_to_ord64`, canonicalizing
  `-0.0` to `+0.0`), 256 growable buckets indexed by nibble group and key digit,
  34-byte occupancy masks (`r_gmask` / `r_dmask`), lazy duplicate skipping, and
  a single-element pop fast path. Subsequent single-pass in-place compaction
  (popping one minimum live key directly for expansion and bulk-appending ties
  into `r_b0` via `memcpy`), lazy allocation of optional/multi-phase workspace
  arrays (`dial_ensure_ring`, `dial_ensure_internal_labels`, `dial_ensure_settled`,
  `dial_ensure_fp`, `dial_ensure_piv_bufs`, lazy `minw`), and zero-copy
  single-phase output raise speedups over `dijkstra_ref` across all regimes
  for `n >= 10^4`: integer (`3.74–4.49×`), uniform real (`2.74–3.72×`),
  exponential real `[1e-6, 1e9]` (`1.27–2.19×`), and sub-quantum real
  `[1e-9, 1e-6]` (`1.67–1.83×`) in
  `results/runs/probe_radix16_opt_2026-12-14.txt`. Portable `dmmsy_bsr64` is
  added to `include/common.h`, `dial_prepare` gates `minw` scanning on `g_prune`
  and adds a sub-quantum guard (`max_w * scale < 1.0`), and `tests/hardening.c`
  / `tools/probe_radix.c` verify bit-exact parity.
- **Lean 4 formalization of the Radix Heap and two-executor dispatch
  (`lean/Radix.lean`)**: proves the signed IEEE-754 bijection (`ieeeOrd_lt_pow`,
  `ieeeOrd_strictMono`, `ieeeOrd_inj`), Base-`2^r` bucket invariants, strict
  group descent (`radix_strict_descent`, `radix_descent_bound`, 16 groups for
  64-bit `double`, 8 for 32-bit `float`), and `two_executor_exact`, expanding
  `lean/Check.lean` and `tools/check_lean_axioms.py` to 26 audited theorems on
  standard axioms only.
- **Paper update (`paper/bpath.tex`, `paper/bpath.pdf`)**: adds
  Theorem `thm:radix_descent`, Corollary `cor:hybrid_time`, `Radix.lean` in
  Table `tab:lean`, and full-regime measurements in Section 7.8 (`tab:radix`).

### Changed

- **The build scripts cover the whole tree.** The matrix and the sanitizers
  carried a source list from before the decomposition landed, so the
  cross-platform matrix had been failing to link (`benchmark.c` calls
  `ssp_dmssy`) and no sanitizer had ever compiled or run `src/duan7.c`. The
  lists are now `CMakeLists.txt`'s `DMMSY_SOURCES`, in the same order.
  Compiling the decomposition with `-Wall -Wextra` found three warnings in
  code no compiler had been asked about, and all three are fixed; the file
  is warning-free in ten configurations, and the completeness baseline does
  not move. The sanitizers gain a suite that *runs* the decomposition, and
  the Windows matrix passes on all four toolchains for the first time.
- **The decomposition holds the paper's three rules, and the completeness
  count falls from 52 to 44.** The level's structure now holds the pivots
  alone, the vertices the rounds reached join `U` the way the paper's line 223
  has them, and the pivots are chosen from the tree of the shortest paths —
  the paper's forest `F` — instead of the forest of discovery. The
  `duan7_completeness` gate's baseline moved with it, deliberately, in the
  same commit. The count is 44 (20 `U` + 14 base + 10 seeds), not 0: the
  coverage hypothesis the upstream's pull-minimum needs holds 91 % of the
  time in this port, and the readings that would close the rest are in
  `THEORY_AUDIT.md` § 14.
- **The forest's parent no longer survives a call.** A vertex that joined the
  reached set without a write kept the parent an earlier call left behind, a
  parent that was not in this call's reached set, so the edge was dropped and
  the vertex became a root anyway. The forest was the chains of the writes of
  every call rather than the trees of this one.

### Added

- **A prepared prune tier for bounded phases, behind
  `bpath_set_prune(DMMSY_PRUNE_ON)`, default OFF.** The expand loop drops a
  vertex whose every out-arc candidate would exceed the budget, using the
  per-vertex minimum out-arc weight prepared with `max_w` in the same cold
  O(m) scan. It is discard-only and has no false negatives: no vertex whose
  label could be within the budget is skipped, and the hardening suite's F6
  holds it to labels bit-identical to the unpruned path. It wins where the
  budget isolates a ball worth pruning -- 1.25x at n = 10^5 and 1.13x at
  n = 10^6 at B = 100 -- and costs 2-8% at large budgets, where it drops
  little that matters. The unbounded path is untouched: the tier is not on
  it. Measured by `tools/probe_prune.c`, run retained as
  `results/runs/probe_prune.txt`.
- **The graph-preparation cache can be invalidated.**
  `bpath_dial_invalidate_graph_cache()` and `bpath_dial_invalidate_graph_cache_ws(ws)`
  drop the Dial engine's cached `max_w` scan, so an in-place weight edit
  that leaves the cache's key -- the edge pointer, m and the mean_weight bit
  pattern -- identical can be announced instead of silently reusing stale
  ring geometry. `prepare_scans` and `prepare_cache_hits` make the cache's
  outcome observable, and the hardening suite's F5 pins the cold scan, the
  cache hit and the documented blind spot.
- **`prune_expand_skips` joins the composition stats**, beside
  `prepare_scans` and `prepare_cache_hits`. No per-arc counter: one in the
  relax loop would tax the hot path the README publishes.
- **A target for `tools/probe_prune.c`**, the tool that produced the README's
  prune table. It could not be rebuilt from the tree: it was not in the
  build system, and it timed itself with `clock_gettime`, which Windows
  does not have.
- **`tools/check_lean_axioms.py`**, the gate for `lean/`. It runs `lake
  build` and reads the axiom audit `lean/Check.lean` prints, and it fails
  if a theorem rests on anything but Lean's three standard axioms, if a
  theorem in its baseline disappeared, or if a new one appeared. The
  formalisation was checked by hand until now, and the instruction in
  AGENTS.md pointed at a wrapper that cannot resolve this tree's
  declarations.
- **`DMMSY_ERR_TRUNCATED`, the ninth status.** A run that could not finish
  says so: the decomposition's level hit its iteration cap, or the bucket
  ring's window invariant was violated. Either way the answer is short or
  unordered, and the engine now refuses it -- the output buffers are left
  unwritten -- instead of handing back a vector a caller cannot tell from a
  complete one. The window violation was counted in the check builds and
  nowhere else, and was never refused.
- **Two gates for the decomposition.** `duan7_completeness` replays a fixed
  trial set against the true distances and counts the sets a level returns
  incomplete; `duan7_cap_refusal` builds the library with the level's
  iteration cap lowered far enough for a graph to hit it and checks that the
  engine refuses the short answer. The second fails on the code from before
  the refusal existed.
- **Explicit workspaces.** `dmmsy_workspace_create` / `_destroy` / `_reset` and
  a `_ws` entry point for every engine (`dijkstra_ref_ws`, `ssp_duan_ws`,
  `ssp_duan_research_ws`, `ssp_bpath_ws`, `bmsp_bpath_ws`). Two
  workspaces can now be held at once, which the thread-local arrangement made
  impossible. The workspace is opaque and allocates lazily, so a caller who
  runs one engine does not pay for the other three.
- **Status returns.** Every engine returns `dmmsy_status` instead of `void`.
  A NULL graph, a NULL distance array, an out-of-range source, a zero-length
  seed list, a NULL seed array, a repeated seed, a negative budget and a NULL
  workspace are all reported rather than dereferenced. The arc-weight
  precondition stays an assertion in debug builds — checking it per call is
  an O(m) scan, and paying that to look careful is how a fast path stops being
  one.
- **Compile-time numeric types.** `-DBPATH_WEIGHT_FLOAT` selects `float`
  distances and `-DBPATH_NODE_64` selects `uint64_t` node ids. All four
  combinations are built and run by the type sweep at the end of
  `tools/run_matrix.ps1`.
- **`tools/run_sanitizers.ps1`**, running the correctness, hardening and dial
  suites under ASan and UBSan. UBSan links through `clang-cl` and MSVC's
  `link.exe`; it does not link with the MinGW linker.
- **`tools/ubsan_probe.c`**, a self-check the sanitizer script must pass before
  it will certify a suite as clean. A sanitizer runtime that links but never
  instruments looks exactly like a clean run.
- **`tools/run_matrix.ps1`** and **`tools/linux_matrix.sh`**, the cross-platform
  matrix, and **`tools/run_lint.ps1`**, one command for format, tidy and
  static analysis.
- **`tools/check_readme_numbers.py`**, which re-derives every cell of the
  README performance table from `benchmark_data.csv` and fails on a
  disagreement.
- **`tools/check_dashboard.py`**, which re-derives `benchmark_results.html`'s
  captions from the same CSV and refuses a summary card that claims a bound
  this tree does not implement. The page is the artifact a reader meets
  first, and nothing was checking it against the data it renders.
- **`README.md` cites the paper.** A Paper section carries the full
  reference, the ORCID, and a BibTeX entry, so a reader can cite the work
  without reconstructing it from the PDF's title block.
- **`dial/`** — a standalone C11 bucket queue with a two-level bitmap cursor,
  benchmarked against binary, 4-ary and pairing heaps, with graph generators,
  a DIMACS reader, a 42 102-check suite and a verified single-file
  amalgamation.
- **`.clang-format`** and **`.clang-tidy`**. The check list is enumerated
  rather than a `bugprone-*` glob, on purpose: a glob runs to roughly 34
  findings per file, which gets disabled within a week and then reads as
  coverage.
- **`tools/check_git_refs.py`**, which resolves every git object a document
  cites by hand. `git cat-file blob 6c17284a:src/ddmmsy.c` in
  `PERFORMANCE.md` is the only tie a sentence has to the code it describes,
  and rewriting the history moves every such id without changing a word of
  prose. A shallow clone or a tarball holds no old objects to resolve, so
  there the gate warns and passes rather than failing on the checkout it was
  given.
- **`tools/check_lint_scope.py`**, which checks the shape of the lint step:
  that the two lists of static-analysis exclusions name the same files, and
  that every tracked source is clang-format-clean.
- **The `O(m log^{2/3} n)` machinery of the source paper, implemented and
  measured.** `src/duan7.c` builds the decomposition of Duan, Mao, Mao, Shu
  and Yin from that paper's own pseudocode — `FindPivots` with its committed
  rounds, the block structure, the mini-Dijkstra base case and the recursion —
  and `tools/probe_duan7.c` measures it against the primitive and the heap.
  The pull is the paper's: it collects a prefix of the blocks, which needed
  the pairs to carry the labels their vertices have (the source paper's
  Insert moves the pair, and the level above reconciles the pairs a level
  below left behind) and the batch lane to stay ordered by value (the values
  that do not clear the structure go to the inserted lane). That makes the
  machinery 3.2× faster at *n* = 10⁶ — 2.2–4.3× the heap, against 6.4–19.6×
  before.
  Every operation count it performs, relaxations included, sits inside the
  bound's own scale, and the ratio falls from 0.80 to 0.35 over three
  decades. The wall clock does not follow yet: at *n* = 10⁷ a factor of 6.3
  is still missing, and the bound's advantage over the heap is a factor
  `log^{1/3} n`, which separates the two regimes only at sizes a machine's
  memory does not hold.
  **The bound is not demonstrated here.**
  Paper §7.7 has the numbers.
  `PERFORMANCE.md` §12 has them with the counters they came from.

### Changed

- **Every entry point is declared to return `dmmsy_status`.** The prototypes said
  `int` — the same width and the same values, and wrong in the only way a
  declaration can be, since every call site in the tree and the documented
  contract already treated the answer as a status to switch on. Source-compatible
  for callers; `benchmark.c`'s engine table follows suit.
- **`dmmsy_graph_ok` checks the CSR's shape, not only its weights.** It now also
  requires `offset` non-decreasing with `offset[0] == 0` and `offset[n] == m`, and
  every arc head inside `[0, n)`. Those were `// size n + 1` and `// size m` in a
  struct comment and nothing else, and violating either is a fault rather than a
  wrong answer: an arc head past `n` writes past the end of the label,
  predecessor and position arrays, and a range running past `m` reads arcs that
  were never allocated. The scan moves from O(m) to O(n + m), in debug builds
  only, and the assertion now names the check rather than the weight rule.
- The four engines now take `const CSRGraph *`.
- The benchmark aborts on a non-OK engine status instead of reporting a timing
  for a run that failed. The status is inspected after the clock stops, so the
  check does not land inside the measurement.
- The bucket queue is a slot in the workspace container rather than a
  `__thread` local.
- **`README.md` is data-first** — 244 lines, every measured table, and the
  narrative handed to `PERFORMANCE.md`. It carries the "What the speedup is
  not" section, which states the limits of the measurement rather than
  leaving a reader to infer them.
- **`screenshot.png` is the two chart panels only**, cropped out of a headless
  render of the dashboard (2048×2174, 220 KB). A picture of a table the README
  already publishes as text carries nothing, so the image holds only what text
  cannot. The render command is in `CONTRIBUTING.md`, with a warning that its
  crop coordinates are a property of the page layout rather than a constant.
- **`benchmark_results.html` is self-contained** — no CDN, no vendored
  library, no network. The two charts are inline SVG produced by the page's
  own code, with log/linear axes, dash patterns, point shapes and hover
  readouts, so the figure renders the same offline and does not move when
  someone else's package publishes.
- **The page states how the numbers were produced**, in a "How this was
  measured" block: AMD 7950X3D at a calibrated 4.192 GHz,
  gcc 16.2 `-O3 -march=native`, RDTSC serialised with `lfence` and
  cross-checked against QPC, median of 15 rounds with the interquartile range,
  256 MB cache flush before each sample, engine order shuffled every round,
  process pinned to one core at raised priority.
- **There is no control for substituting a different dataset.** A results page
  whose numbers a reader can replace is not a results page, and such a control
  silently pushes points outside the chart's y axis.
- The data table has a `<caption>`, its columns declare `scope="col"`, and both
  charts are real `<figure>`/`<figcaption>` pairs with `aria-label`.
- `tools/check_dashboard.py` asserts the page loads nothing from the network and
  uses no charting library. Verified that it can fail: a reintroduced CDN script
  tag trips both assertions.

- **The composition contract, machine-checked.** `lean/` carries a Lean
  4 development (Mathlib pinned at v4.35.0) proving the paper's contract
  section: `composition_exact` -- the warm-started phase is exact at the
  budget it was handed, by induction along an optimal walk -- and
  `b_half_chain_counterexample`, the unit chain at `B = 3` where the
  `B/2` warm state leaves in-budget vertices unlabelled, verified
  computationally (`chain_dTrue_v2` included). All three theorems build
  with zero `sorry` and only the standard axioms (`propext`,
  `Classical.choice`, `Quot.sound`); `lake build` is the gate. The
  checked statement makes the prose proof's hypotheses explicit: the
  weights and seed labels are non-negative, in-budget distances are
  attained (true on finite graphs), and the phase never raises a warm
  label.
- **The multi-source faces measured against each other.** The paper's
  contract section now states the $B$-bounded multi-source problem and
  the phase contract as definitions, proves that the ring and heap
  executors implement one contract, proves the composition exact at the
  same budget $B$ by a minimal-counterexample argument (with the $B/2$
  chain as the counter-example), and records when the ring may run. The
  measurement behind it, `tools/probe_ms_faces.c` with its run retained
  as `results/runs/probe_ms_faces.txt`, compares the three faces on twelve
  bounded multi-source workloads: the bucket phase beats the heap phases
  on the same decomposition $1.68$--$2.81\times$, the two heaps are
  indistinguishable, and all three agree exactly before any is timed.
  PERFORMANCE.md section 9.8 and the paper carry the table.
- **The multi-source face of the heap-base variants.** `bmsp_duan` and
  `bmsp_duan_research` (plus `_ws` forms) run the same recursive
  decomposition as `bmsp_bpath` -- same contract verbatim, recursing at
  the same budget B -- with the 4-ary heap as the Phase. These are the
  faces where the budgeted recursion is reachable at all: the
  single-source forms always take the base case, which is why that path
  was dead code until now. `check_multi` holds all three engines to the
  Bellman-Ford reference across the corpus, the property harness and the
  boundary recipes.
- **`DIAL_WINDOW_CHECK`**, the ring-window invariant made visible to the
  check builds. The assert that guards it is compiled out of the documented
  `--check` run, so `debug`/`asan` define the flag, count violations into
  `CompositionStats.window_overflows`, and the check suites demand zero.
  The one-arc boundary case is the regression: its distances are correct
  whatever the window does, so the counter is the only witness.
- **Two-thread concurrency test.** Two workers share one graph with one
  workspace each, the usage the header blesses, and each must read back
  exactly its own composition counters. Verified to fail on shared
  counters: four runs in five reported lost increments.

### Changed

- **The composition's overhead is now the floor: 1.00x.** Two levers, both
  measured in PERFORMANCE.md 9.5-9.6. First, a phase skips injecting any
  vertex already expanded at the label it carries (`settled_at`): its
  out-arcs were relaxed at that value and later labels only fall, so the
  re-scan cannot improve a neighbour -- this is the redundant work the
  interior phases and overlapping leaves were made of (345 of 720 seed
  injections in the composition suite). Second, a regime test
  (`bpath_set_recursion`) runs before the recursion and, where the phase
  extracts in O(1), answers with the single bounded phase instead: forced
  to recurse the composition costs 1.6-2.1x one phase (the deepest level
  runs 0.999 of one and the level above spends 0.94 of one correcting its
  labels), and with the test it measures 1.00x -- 0.91-1.09 around 1.00 on
  seventeen workloads, which is one code path timed against itself. One
  phase is Theta(n) expansions and that is the floor. The suites force the
  recursion (`DMMSY_RECURSION_ALWAYS`) so the machinery stays exercised,
  and the heap hand-off still recurses, where extraction is not free.
- **The composition runs leaner where nothing measures it.** The heap
  phase's arrays are cached in the workspace instead of allocated per
  phase, the sampler's shadow labels are initialised on first touch
  instead of copied wholesale per call, and the research engine resets its
  heap positions from the dirty list instead of zeroing all of `n` per
  phase. The SSSP benchmark path is untouched; the regimes sweep re-ran
  and its composition column falls ~10% at n = 100k (14.817 to 13.323),
  table and paper updated with a note. The Dijkstra baseline keeps its
  full sweep of the caller's arrays on purpose: a dirty-list reset is
  unsound for buffers the engine does not own (a fuzz group caught 298 of
  300 cases wrong when it was tried), and the sweep costs what the
  engines' output memcpy costs.
- **The published figures are the 15 October 2026 runs.** The SSSP table
  is a fresh full run (2.79× at n = 10⁶, inside the 2.3–2.8× band), the
  regimes sweep re-ran after the sampler change, and `screenshot.png` was
  re-rendered from the same dataset. The prior datasets and the one
  regimes run whose control row the rig refused are archived under
  `build/runs/`.

### Fixed

- **The decomposition's published measurement described a tree that no longer
  exists.** The table in `PERFORMANCE.md` §12 and in the paper §7.7 is the
  measurement of 20 October 2026, and the tree moved twice since -- the
  paper's three rules landed on 21 October -- without the table being
  re-measured. The repository's own archive of the next day already
  contradicted it: `results/runs/probe_duan7_2026-10-21.txt` gives 76.801 ms
  at n = 10^5, where the table says 33.723. The current tree measures
  212.555 ms there, and 254548.304 ms at n = 10^7 where the table says
  7565.899 -- the decomposition is 73.6x the heap, not the 2.2x the table
  claimed. The correction is a visible blockquote and a second table, the
  old one kept and dated, and the new numbers are traceable to
  `results/runs/probe_duan7_2026-10-21_ddmmsy.txt`. The completeness of the
  decomposition's sets cost time, and the published table did not say so.

- **A level that hit the iteration cap returned a short answer as if it were
  a complete one.** The cap is the safety valve against the tied labels the
  decomposition paper's assumption excludes; a level that hit it stopped
  early, and the vertices below its boundary that the cap cut off never got a
  label. The counter said so and the status did not. It does now: the engine
  refuses the answer and leaves the output unwritten.
- **The heap-base variants' base case did not honour the budget
  contract.** It expanded every seed unconditionally -- including ones
  with no label or above the budget -- and labelled relaxations past B,
  which the multi-source contract forbids. Reachable only through the new
  `bmsp_duan`/`bmsp_duan_research` faces, and now tested through them.
  The single-source entries also asked for a budget of
  `mean_weight * log2(n+1) * 4` that the base case discarded; they now
  ask for the unbounded case explicitly, which is what they mean.

- **The composition counters were a data race under the documented
  multi-thread usage.** `g_compo` was a plain global mutated with `++`
  from every phase and seed; two threads with one workspace each wrote it
  concurrently -- undefined behaviour, and the sums a test asserts on
  became whatever the interleaving left behind. The counters are
  thread-local now and `bpath_composition_stats` reads the calling
  thread's copy. TSan cannot link on this Windows toolchain (no
  `-fsanitize=thread` for the target), so the evidence is the concurrency
  test plus the suites.

- **Large seed labels corrupted the bucket path: the computed quantised
  distance rounds, and the rounding is not in the window bound.** The
  spread between two live entries' bucket indices carries three rounding
  terms -- the weight_t label sum, the double product, the +0.5 step --
  and past a label scale of roughly 2^(mantissa-3) their sum pushes the
  spread past the ring the window was sized for. A 3-seed call at label
  1e17 left 15 vertices unlabelled in the default configuration; a label
  at 2^30 does the same under `BPATH_WEIGHT_FLOAT`, whose 24-bit mantissa
  jitters far sooner. Live entries then alias onto one bucket and the
  stale check drops them: labels are written, the vertex is never
  expanded, and everything reachable only through it stays unlabelled.
  Debug builds trap it as the A15 window assert; release builds silently
  returned wrong distances. The ring now refuses any call whose reachable
  labels cannot be quantised exactly -- bound at 2^50 in double, 2^21 in
  float -- and answers on the heap executor instead, whose contract is
  identical; the same fallback covers labels that cannot be quantised at
  all (negative, NaN, past 2^64), where the old cast was undefined
  behaviour. The regressions are `test_extreme_seed_labels` and
  `test_ring_window_boundary`, whose three inputs each failed on the
  pre-fix ring; the measured SSSP path never leaves the regime where
  quantisation is exact, so no published figure moves.
- **Under `-DBPATH_WEIGHT_FLOAT` the max_w cache key read 4 bytes past
  `CSRGraph`.** `mean_weight` is the last member and `weight_t` is 4 bytes
  there, but the key was copied as a `uint64_t`. The copy now takes the
  field's real width and zero-extends, which also makes the key
  deterministic; `test_exact_alloc_graph` allocates the struct at exactly
  `sizeof(CSRGraph)` so ASan puts a redzone at the old over-read.
- **A predecessor cycle could survive every check and hang path
  reconstruction.** The optimality oracle accepts a 7 <-> 8 cycle of
  equal-cost arcs, and the tie graph is checked with predecessors disabled
  for exactly that reason. Every suite case now also walks each recorded
  chain to a root within n steps, and the shared output buffers are
  poisoned before every engine call, so an entry an engine forgets to write
  cannot pass as the previous engine's correct value. Verified that both
  guards bite: a truncated output copy and a self-cycle predecessor each
  fail the suites loudly.
- **The composition's anti-vacuity guard held only for the heap hand-off.**
  A regression sending every phase to the heap -- a `ring_size_for` that
  always returns 0, say -- passed `--check` with the bucket queue never
  executing under test. The guard now requires a ring phase to have run;
  proved by sabotaging `ring_size_for`, which the guard rejects.
- **`test_dial` had no floor on its own check count**, so a region that
  silently stopped running would print "N checks, 0 failures" and exit 0.
  The suite now fails below the count it produced when the guard landed.
- **The find_pivots cycle guard wrote before it bounded-checked**, so a
  forest cycle at full width could write one past the stack it protects.
- **`dmmsy_status_str` claimed `DMMSY_ERR_NULL_OUTPUT` means both outputs
  were NULL** while the validator rejects only a NULL `d_out` and `pr_out`
  is optional; the header now also says what the entry points do on an
  n == 0 graph (every source is out of range, `DMMSY_ERR_BAD_SOURCE`, and
  `dmmsy_degenerate`'s empty-graph branch is reachable only by asking the
  predicate directly).
- **The heap-base variants recursed at `B * 0.5` with an exclusive bound**,
  the exact shape AGENTS.md forbids for the composition and the opposite of
  the documented inclusive budget. Unreachable today (their entry points are
  single-source, so the base case always runs), it now matches the contract
  it would otherwise violate on first reach.
- **The doc tooling could pass while broken**: `check_paper` guarded its
  three regexes as one conjunction, so a reworded `\ref` form passed as long
  as `\label` still matched; `check_dashboard` crashed on a header-only CSV
  instead of naming the cause; `render_tables`' only completeness checks
  were `assert`s that `python -O` deletes; `run_bench --gate` exited green
  having compared nothing and printed "priority raised" whether or not the
  `nice()` call succeeded. Each now fails with the cause named; each guard
  is proved to bite.
- `run_bench.py` resolves the Windows `.exe` suffix, so the documented
  `--exe dmmsy_bench` command works with either spelling.
- **The regimes sweep cited a probe but no log, so its figures could not be
  checked.** The table and the paper's figures now come from the run that was
  retained, `results/runs/probe_regimes.txt`, and the table shows the ± of the
  seven rounds. Chain reads 1.109 against 1.113, the control row 0.998
  against 1.000, and the composition at n = 100k moves from 2.223 to 1.937.
  The conclusion does not: the depth column agrees in all seventeen rows, the
  chain stays the minimum among the rows where the recursion runs, and no
  regime changes status.
- **Five gates would have passed while checking nothing.** Each derives what
  it checks from a regex over prose -- documented build commands, git objects
  cited by hand, hard-coded section references, the paper's labels and refs,
  the tracked files to scan -- and a regex that stops matching leaves a gate
  printing "checked 0" and then OK. They now fail when they find nothing to
  check. Every guard is proved reachable rather than assumed: the threshold
  is forced past any real count and the gate must refuse.
- **The lint step covered 21 of 23 files and reported the tree clean.**
  `tools/ubsan_probe.c` and `tools/asan_probe.c` are excluded from
  `clang-tidy` and `clang --analyze`, and should be: each is planted
  undefined behaviour and those checks would flag it correctly. The
  exclusion also covered `clang-format`, which is not an analysis — it moves
  bytes and leaves the undefined behaviour where it was — so eight real
  violations sat in a file the gate never opened while it printed
  `FORMAT: clean`. The exclusion is scoped to the two checks that have a
  reason, and `tools/check_lint_scope.py` now fails when the two lists
  disagree or when a tracked source is not formatted. The reformat is
  proved inert: the probe is token-identical after preprocessing.
- **Four cases of the hardening corpus were running on graphs that were missing
  vertex 0's out-arcs.** The helper counted each vertex's arcs at `offset[u + 1]`
  and then converted the array as if it had counted at `offset[u]`, so the arcs of
  vertex 0 were stranded past `offset[n]` and no engine ever scanned them. Both
  the engines and the Bellman-Ford reference read the same truncated ranges, so
  every comparison still agreed and the suite stayed green: the "star" case was
  forty isolated vertices with all 39 of its hub arcs gone, and C10 — which
  exists to put two live entries at opposite ends of the bucket window — had lost
  the hub that produces them. The counting convention is now stated where it is
  defined, the sum is asserted against `m`, and the shape is covered by
  `dmmsy_graph_ok`, which is what found it.
- **The DIMACS reader dropped arcs.** It treated the `p sp` header's arc count
  as a hard bound, so a file disagreeing with its own header produced a
  smaller, wrong graph and reported success. The header is a sanity report
  and the reader grows to fit.
- **The published record contradicted itself in six places.** The performance
  summary quoted three figures matching neither the tables beside them nor the
  dataset, and called a won size a loss; one table claimed the dataset while
  showing a different run; the ablation claimed a shared baseline its two
  columns do not have; two documented reproduction commands did not link. All
  are corrected, and `tools/check_build_commands.py` now fails the tree when a
  command the docs print would not link.
- **The bucket queue did not link on MSVC.** `dial/` used `__builtin_clzll`,
  `__builtin_ctzll` and `__builtin_mul_overflow`, none of which exist there.
- **`dial_bucket_push` could write past the end of its buffer.** A capacity
  past 2³¹ doubles to 0, reallocates zero bytes, and leaves the write out of
  bounds.
- **`dial_unscale` turned a negative `n` into a near-`SIZE_MAX` allocation**,
  which failed in the allocator with a message pointing at the wrong problem.
- **A NULL `d_out` is reported, not dereferenced.** `pr_out` is optional and
  `d_out` is not, and the header says which is which.
- **A workspace rebuild read freed memory.** The research engine recursed into
  its own allocator after freeing, re-reading the slot it had just emptied.
- `node_t` is printed with a format that matches its width; `%u` does not,
  under `BPATH_NODE_64`.
- `<stddef.h>` was missing from `common.h`, so a consumer including only that
  header did not get `size_t`.
- **The dashboard advertised a complexity it does not measure.** Its summary
  strip read `O(m log^{2/3} n)`, the published bound of the DMSSY
  decomposition, beside curves that are single-source base-case measurements
  where the recursion never runs at all. It now states `O(m + C)`, the cost
  actually implemented, and names the published bound only to disclaim it.
- **The dashboard clipped a point off its own chart and overstated a trend.**
  The ratio chart's y axis was fixed at `[0.3, 1.05]`, which left the
  DMMSY-Opt point at *n* = 10³ (1.057) outside the plot area entirely — the
  one point where the heap trio is measurably off the Dijkstra line. The
  bounds are now derived from the data. Its caption also read "roughly 0.36
  across the whole range" where the ratio runs 0.50 at *n* = 10³ to 0.36 at
  *n* = 10⁶.
- **`screenshot.png` showed a superseded run.** It survived the 13 October
  re-run that regenerated every other published report, so the README's image
  reported 2.79× against a dataset that says 2.76×. It is a render of the
  current dataset, and the README records how to produce it.
- **The paper names the entry points the code exposes.** The single-source
  and multi-source forms are `ssp_bpath` and `bmsp_bpath`, and the
  multi-source signature carries its `len_src` argument.
- **The paper's composition trace counters match the suite's own output**:
  52 phases (30 bounded, 22 unbounded, 2 heap), 37 pivot branches to depth 5,
  1089 seeds of which 20 dropped above budget and 20 unlabelled, and 95
  budget rejections.
- **`common.h` states that the budget is passed down unchanged**, and why it
  must not shrink: halving it at each level leaves a coverage gap that drops
  in-budget vertices entirely.

### Removed

- **`ROADMAP.md`.** Every tracked item in it was closed — 19 of 19, with the
  document itself saying "every tracked item is closed" — so it had stopped
  being a roadmap and become a record. Its 18-defect history, the account of
  what the audit changed, and the performance ceiling that closes it are still
  in the tree's history: `git show 02c0bef8:ROADMAP.md`.
- **The four-engine table that lived in it**, which was the only unpublished
  table anywhere in the tree. The README, `PERFORMANCE.md` and paper tables
  carry the same measurements and are still gated, so nothing that a reader
  sees lost its check. `tools/check_readme_numbers.py` and
  `tools/render_tables.py` both hardcoded that table and have been unwound from
  it; the checker now covers two tables instead of three and says why.

The defect ids those comments used to carry (`ROADMAP E4`, `A11`, `F2`, …) are
stripped along with the document. Each comment still explains itself inline —
the id was provenance, not content — and a bare `(ROADMAP D2)` at the top of a
build file sends a reader looking for a file that is not in the tree. The
write-up the ids pointed at is the history above.

## [0.1.0] — 2026-10

Initial C99 implementation of the DMSSY single-source shortest path algorithm
with a Dial-bucket base case, its benchmark harness, correctness and hardening
suites, the preset build system, and the LaTeX paper. See the commit history
for the 27 commits that make up this release; the substantive ones are
`6c17284a` (eight defects and the graph generator), `905557b8` (the two-level
bitmap), `a0a51103` (the multi-source face and the five defects it exposed) and
`b6bb0f69` (a real recursion, measured for the first time).

[Unreleased]: https://github.com/danalec/bpath/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/danalec/bpath/releases/tag/v0.1.0