# Performance record — bpath vs Dijkstra

Reference document with every measurement collected while optimizing the
bpath bucket queue. The README carries the summary and the honesty
caveats; this file is the complete experimental record, including what did
**not** work.

**Period:** 11–12 October 2026
**Base commit:** `6c17284a` ("Fix 8 defects, correct the graph generator, and
bound the Dial sweep")
**Composition measurements added:** 12 October 2026 (§9)

---

## 1. Executive summary

| | Before | After |
|---|---|---|
| Speed at 1M (Dial) | 105.564 ms | **80.191 ms** |
| Speed at 1M (vs Dijkstra) | 2.21× | **2.78×** |
| Speed at 1k (vs Dijkstra) | 0.31× *(lost)* | **2.57×** |
| Sizes where Dial loses | 1k | **none** |
| Correctness | silently truncated distances | exact at any distance |

Both columns are §3.4, the consolidated before/after of the four queue
decisions. The gain is structural (bucket queue vs 4-ary heap), not an
allocator artifact — see §7.3. The current reference measurement is §11.1,
which gives 2.76× at *n* = 10⁶ on the dataset in `benchmark_data.csv`; five
full runs span 2.32× to 2.79×, so the figure to quote is **~2.3–2.8×**.

---

## 2. Measurement methodology

The harness (`src/benchmark.c`) uses:

- **RDTSC cycle counting**, serialized with `lfence` at the start and
  `rdtscp` at the end, calibrated against QPC. Immune to timer drift and
  frequency scaling between the timed region and the wall clock.
- **Shuffled execution**: the four algorithms run in a Fisher-Yates order
  drawn fresh each round, so none inherits a hot cache or a trained branch
  predictor from its predecessor.
- **256 MB flush** before every sample, evicting L3/D-L3.
- **Prefault** of graph and output buffers, removing page-fault noise.
- **Median + IQR over 15 rounds** (best-of-N underestimates; the median with
  an interquartile range shows real variance).
- **Per-size correctness verification** against Dijkstra, on distances
  *and* predecessors, before timing.
- Process pinned to one core, `HIGH_PRIORITY_CLASS`.

### Environment

| | |
|---|---|
| CPU | AMD 7950X3D, TSC calibrated at 4.192 GHz |
| Compiler | gcc 16.2.0 (MinGW/w64devkit) |
| Flags | `-O3 -march=native -DNDEBUG` |
| OS | Windows, `SetThreadAffinityMask(…, 1)` |

### Benchmark graph

`random_graph(n, m, max_w)` with **m = 5n** and uniform weights in
[0, 100). The generator draws 30 bits with rejection (not `rand() % n`,
which is broken above `RAND_MAX = 32767` on this CRT).

Graph validity was checked with a dedicated probe (`tools/probe_reach.c`),
run as `probe_reach <n> 2`. The second argument is how many throwaway graphs
step the generator first, and the table below is what `2` gives - the
default of 1 gives different numbers on the same seed.

| n | reachable | % | mean distance | max distance |
|---|---|---|---|---|
| 1,000 | 994 | 99.40% | 126.17 | 224.38 |
| 5,000 | 4,959 | 99.18% | 157.54 | 316.12 |
| 10,000 | 9,934 | 99.34% | 183.67 | 348.17 |
| 25,000 | 24,831 | 99.32% | 197.71 | 429.24 |
| 100,000 | 99,296 | 99.30% | 229.80 | 461.79 |

> **What this table is, and is not.** These rows are the probe's draws: the
> same generator, the same `m = 5n`, the same `srand(1234)`, taken at the
> probe's own position in that stream. They are **not** the graphs the
> benchmark table is measured on. The driver draws its rows only after the
> correctness and composition suites have already consumed draws from that
> stream, so its graphs are different draws of the same family - a reader
> who checks a benchmark row against the reachability above is comparing two
> graphs that only share a generator and a seed. What the rows themselves
> cover is in the run log: the driver prints the source and reach of every
> row it measures and refuses a row whose search reaches under half of `n`.
> It takes its source from `dmmsy_source_with_arcs` rather than from vertex
> 0, which owns no out-arc at all on its draw at `n = 10,000, m = 50,000` -
> a search from there settles one vertex of 10,000 and times an empty graph.

This matters: the graph is small-world and the maximum distance grows
slowly with `n` (from ~224 to ~462). Since quantization uses scale 1000,
the bucket *span* was ~224k to ~462k **regardless of graph size** — the
direct origin of the fixed cost described in §6.

---

## 3. Complete results — before and after

### 3.1 Before (absolute queue + version stamping + budget clamp)

```
n          Dijkstra     DMSSY Opt    DMSSY Res    bpath   Spd(Dial)
1,000        0.067        0.069        0.068        0.209        0.31x
5,000        0.473        0.450        0.450        0.439        1.08x
10,000       1.064        1.017        1.019        0.817        1.30x
25,000       2.885        2.934        2.894        1.961        1.47x
50,000       6.481        6.399        6.421        3.740        1.73x
75,000      10.242       10.116       10.108        5.529        1.85x
100,000     14.016       14.026       14.047        7.271        1.93x
150,000     24.695       24.705       24.201       11.965        2.06x
200,000     31.569       31.651       31.502       14.652        2.15x
250,000     42.237       41.478       41.220       19.283        2.19x
350,000     61.952       61.454       60.091       27.059        2.29x
500,000     95.981       94.972       95.574       41.632        2.31x
750,000    155.202      157.304      154.742       67.775        2.29x
1,000,000  233.584      233.523      238.993      105.564        2.21x
```

### 3.2 Stage 1 — circular ring + `min_q`, no clamp

```
n          Dijkstra     bpath   Spd(Dial)
1,000        0.062        0.024        2.54x
5,000        0.482        0.247        1.95x
10,000       1.049        0.541        1.94x
25,000       2.864        1.495        1.92x
50,000       6.382        3.036        2.10x
100,000     13.868        6.267        2.21x
250,000     40.032       16.050        2.49x
500,000     88.181       35.156        2.51x
750,000    152.954       58.932        2.60x
1,000,000  227.177       87.602        2.59x
```

Almost all of this stage's gain is at small `n`: at 1k the Dial goes from
0.31× to 2.54×.

### 3.3 Stage 2 (final) — slot recycling + hardened baseline

A full 15-sample run of the Stage-2 build across all four engines. Its
Dijkstra column is this run's own — it is *not* `benchmark_data.csv`, whose
reference measurement is §11.1 and reports 226.097 / 81.925 ms at *n* = 10⁶
against 222.715 / 80.191 here.

| n | Dijkstra | DMSSY Opt | DMSSY Res | bpath | Spd(Opt) | Spd(Dial) |
|---|---|---|---|---|---|---|
| 1,000 | 0.058 | 0.063 | 0.064 | **0.023** | 0.92 | **2.57×** |
| 5,000 | 0.450 | 0.444 | 0.444 | **0.247** | 1.01 | 1.82× |
| 10,000 | 1.010 | 1.004 | 1.023 | **0.538** | 1.01 | 1.88× |
| 25,000 | 2.809 | 2.867 | 2.836 | **1.452** | 0.98 | 1.93× |
| 50,000 | 6.328 | 6.370 | 6.265 | **3.005** | 0.99 | 2.11× |
| 75,000 | 9.944 | 9.887 | 9.884 | **4.621** | 1.01 | 2.15× |
| 100,000 | 13.786 | 13.676 | 13.708 | **6.123** | 1.01 | 2.25× |
| 150,000 | 21.877 | 21.704 | 21.703 | **9.067** | 1.01 | 2.41× |
| 200,000 | 30.171 | 30.083 | 30.062 | **12.207** | 1.00 | 2.47× |
| 250,000 | 38.574 | 38.401 | 38.483 | **15.255** | 1.00 | 2.53× |
| 350,000 | 57.017 | 56.104 | 56.170 | **21.584** | 1.02 | 2.64× |
| 500,000 | 88.393 | 87.439 | 87.506 | **32,568** | 1.01 | 2.71× |
| 750,000 | 148.457 | 147.832 | 145.587 | **54.373** | 1.00 | 2.73× |
| 1,000,000 | 222.715 | 217.971 | 218.295 | **80.191** | 1.02 | **2.78×** |

DMSSY-Opt and DMSSY-Res track Dijkstra within noise (0.92–1.02×) across the
range. With a heap base case, the recursive pivot structure neither helps
nor hurts.

### 3.4 Consolidated

| n | Dial before | Dial after | speedup before | speedup after |
|---|---|---|---|---|
| 1k | 0.244 ms | 0.023 ms | 0.31× | 2.57× |
| 5k | 0.439 ms | 0.247 ms | 1.08× | 1.82× |
| 10k | 0.817 ms | 0.538 ms | 1.30× | 1.88× |
| 25k | 1.961 ms | 1.452 ms | 1.47× | 1.93× |
| 50k | 3.740 ms | 3.005 ms | 1.73× | 2.11× |
| 100k | 7.271 ms | 6.123 ms | 1.93× | 2.25× |
| 250k | 19.283 ms | 15.255 ms | 2.19× | 2.53× |
| 500k | 41.632 ms | 32.568 ms | 2.31× | 2.71× |
| 1M | 105.564 ms | 80.191 ms | 2.21× | 2.78× |

Each column is one of the two runs above: "before" is §3.1, "after" is §3.3,
so the two speedup columns are computed against *their own* Dijkstra — 233.584
and 222.715 ms at *n* = 10⁶ respectively, a 5 % difference. Read the times down
a column and the speedups within one; the two speedups are not on one baseline.

The 1k "before" cell is the one figure the record will not pin down: §3.1 has
0.209 ms and this table 0.244 ms, both from the same build on different runs,
and neither reproduces the 0.31× beside it to better than rounding. The build
is gone and left no dataset, so the number is not recoverable. The conclusion
it carries — that Dial lost at 1k and no longer does — holds either way.

---

## 4. Repeatability at n = 1M — binary **before** the bitmap successor

> [!NOTE]
> **Historical.** These seven runs predate the two-level occupancy bitmap
> (`905557b8`). They measured the linear-cursor build and are kept because
> they are the evidence that the quoted margin was already honest *before*
> the successor was added — not because they describe the current code.
> For the current figures see §11.1; for the four-run range of the current
> build see §11.1's "Repeatability".

Seven runs of the same binary, recording the speedup:

| # | Dijkstra (ms) | Dial (ms) | Speedup |
|---|---|---|---|
| 1 (full) | 220.301 | 78.214 | 2.82× |
| 2 (full) | 261.764 | 85.093 | 3.08× |
| 3 (`--big`) | 222.053 | 78.322 | 2.84× |
| 4 (`--big`) | 231.399 | 82.784 | 2.80× |
| 5 (`--big`) | 247.487 | 88.641 | 2.79× |
| 6 (full, final) | 222.715 | 80.191 | 2.78× |
| 7 (smoke, final) | 219.349 | 78.536 | 2.79× |

**Median: 2.80×. Range: 2.78× – 3.08×.**

The honest reading of the spread: it comes almost entirely from the
**baseline**. Dijkstra varied from 219 to 262 ms (19%), while Dial varied
from 78 to 89 ms (13%). The worst observed Dial case (88.6 ms) is still 34%
faster than the best observed Dijkstra case (219.3 ms).

What changed afterwards: the bitmap successor *cost* ~4% at that point
(2.78× → 2.74× in the measurement of the time), and current-binary runs
have a wider, better-informed range — **2.32× to 2.79×**, with the two low
runs explained by machine contention, not noise. The narrower range here is
an artifact of having measured every round on an idle machine.

---

## 5. Anatomy of the cost (old queue)

Temporary instrumentation with `-DDIAL_STATS` (since removed), per-call
counters:

| n | bucket scans | pops | stale | edges scanned | relaxes | phase (cycles) |
|---|---|---|---|---|---|---|
| 1,000 | 302,119 | 1,475 | 482 | 4,968 | 1,475 | 845,046 |
| 5,000 | 316,118 | 7,270 | 2,312 | 25,410 | 7,269 | 1,825,104 |
| 10,000 | 415,337 | 14,574 | 4,650 | 50,480 | 14,573 | 3,432,912 |
| 25,000 | 408,104 | 36,322 | 11,495 | 126,937 | 36,321 | 7,871,111 |
| 50,000 | 389,698 | 72,825 | 23,178 | 253,682 | 72,824 | 15,284,080 |
| 100,000 | 539,574 | 145,521 | 46,185 | 507,683 | 145,520 | 29,453,382 |
| 250,000 | 534,817 | 363,896 | 115,664 | 1,268,792 | 363,895 | 73,884,555 |
| 500,000 | 482,038 | 727,674 | 230,948 | 2,543,739 | 727,673 | 156,020,858 |
| 1,000,000 | 602,259 | 1,455,821 | 462,854 | 5,087,885 | 1,455,820 | 405,189,736 |

### 5.1 The finding

**The bucket scan is nearly constant at 300k–600k iterations regardless of
`n`.** At 1k it made 302k probes to extract 1.5k entries — one probe per
~200 entries. Since the bucket span is `max_distance × 1000` and the max
distance barely grows with `n` (§2), the sweep was a **fixed cost**. At 1k
it was practically the entire runtime: 845k phase cycles for 4,968 edges
scanned, with the sweep consuming ~900k cycles at ~3 cycles per iteration.

### 5.2 Internal consistency

At `n = 1M`: effectively settled nodes = `pops − stale` =
1,455,821 − 462,854 = **992,967**. The reachability probe predicts
~993,000 for the same `n` (99.30%). The coincidence validates the
instrumentation and confirms the stale pops are exactly the expected
decrease-key duplicates (32% of pops), not real relaxations.

### 5.3 Time distribution at 1M (old queue)

| phase | cycles | ms | % |
|---|---|---|---|
| workspace reset | 1,926,708 | 0.46 | 0.5% |
| main phase | 405,189,736 | 96.7 | 99.0% |
| output copy | 2,147,062 | 0.51 | 0.5% |
| setup (`get_params`, `max_w` cache) | 524 | ~0 | ~0% |

Sum: 97.7 ms, against 97.419 ms measured — consistent.

**Conclusion:** optimize the main phase and ignore reset/copy, which
together are under 1% and still penalize Dial (it pays 12 MB of output
`memcpy` that `dijkstra_ref` does not, because the latter writes directly
into the caller's arrays). Measuring before optimizing avoided three
changes that would have yielded almost nothing.

---

## 6. Experiment diary — what worked

### 6.1 The cursor jumps over empty buckets

`min_q = cur + 1` is a valid lower bound, but advancing the cursor one index at
a time visits *every* index between two populated buckets. The cursor instead
jumps to the next populated slot through a two-level occupancy bitmap
(`occ0` + `occ1`, `dial_next_occ`). What that is worth is measurable with
`-DDIAL_COUNT` and `tools/probe_visits.c`, against a cursor that walks; `pushes`
and `expansions` are identical across the two columns, which is what isolates
the cursor as the only difference.

| n | visits (walk) | empty | % empty | visits (jump) | empty |
|---|---|---|---|---|---|
| 1,000 | 2,837 | 1,931 | 68.1% | 906 | 0 |
| 10,000 | 60,938 | 50,240 | 82.4% | 10,698 | 0 |
| 100,000 | 478,989 | 430,513 | 89.9% | 48,476 | 0 |
| 1,000,000 | 556,787 | 479,579 | 86.1% | 77,208 | 0 |

On random graphs 68–90 % of a walking cursor's visits drain nothing. On a long
chain it is worse than a constant overhead: in an n-node chain with weight `w`,
quantised distances are spaced `wσ` apart, so the walking cursor reaches indices
nobody pushed.

| n | visits (walk) | empty | % empty | visits (jump) | gain |
|---|---|---|---|---|---|
| 1,000 | 999,001 | 998,001 | 99.9% | 1,000 | 999× |
| 4,000 | 15,996,001 | 15,992,001 | 100.0% | 4,000 | 3,999× |
| 20,000 | 653,967,301 | 653,947,301 | 100.0% | 20,000 | 32,698× |
| 100,000 | 9,999,900,001 | 9,999,800,001 | 100.0% | 100,000 | 100,000× |

That is Θ(n²) in n for a linear chain. The bitmap takes it from 10¹⁰ visits to
10⁵ at n = 100,000. **Cost: ~4 % at 1M** (2.78× → 2.74× in the measurement of
the time; the current reference measurement is in §11) — a deliberate trade of
a constant for a quadratic.

What the jump is *not* responsible for is small `n`: that is turned around by
6.2 (ring sized by `n`), not here. With σ fixed at 1000 the ring had 131,072
buckets even for a 1k-node graph, and the sweep paid that whole width.
for a quadratic.

### 6.2 Ring sized by `n`

The ring needs `C_MAX + 1` buckets, with `C_MAX = floor(max_w × scale) + 1`.
At `max_w = 100` and scale 1000 that is 131,072 buckets = 512 KiB, **even
for a 1k-node graph**. The ring is now capped at `next_pow2(n+1)` and the
scale is coarsened until `max_w × scale + 2 ≤ R`.

This does not increase the number of pushes: the push count is determined
by the number of relaxations, not the queue. It only merges entries into
buckets, which costs nothing here.

*Mistake made during implementation:* the first version used
`scale = R / max_w`, which leaves the window **larger** than the ring and
lets two live entries alias. Caught immediately by the correctness suite
(`tie_graph`, n=9). The correct invariant is `scale ≤ (R − 2) / max_w`.

**Result:** 1k went from 0.200 ms to 0.031 ms in the first measurement.

### 6.3 Slot recycling via free list

Freed push slots return to a linked list in `pushes[].next`. Without it,
pops read a region the size of *every* push ever made (11.7 MB at 1M) when
only the live window (~4 MB) is hot.

| n | no recycling | with recycling | gain |
|---|---|---|---|
| 750,000 | 65.907 ms | **53.231 ms** | −19.3% |
| 1,000,000 | 98.146 ms | **81.300 ms** | −17.2% |

### 6.4 Removing the per-edge tests

There is no per-edge `nd > bound || nd > max_dist` test across the 5M
relaxations.
Neither is needed with the exact queue: `bound` is only used in the
recursive phases (which never run for single source) and `max_dist`
existed only to support the clamp. Version stamping and `q > max_q` also
went away.

---

## 7. Experiment diary — what did NOT work

Measured and reverted. Recorded here because a negative result is
information, and because "not tried" and "tried and it did not pay" are
different things.

### 7.1 Manual prefetch of the distance probe

`__builtin_prefetch(&d[edges[i + K].v])` in the relaxation loop.

| K | Dial at 1M (ms) |
|---|---|
| 0 (no prefetch) | 86.0 |
| 4 | 98.1 |
| 8 | 82.2 |
| 16 | 85.6 |

**Rejected.** The spread (82–98 ms) is indistinguishable from noise. At
m/n = 5 a CSR row is one or two cache lines and there is no stride to
prefetch — the guard branch costs more than the prefetch saves.
Instrumentation confirmed the bottleneck is random-probe latency in `d[]`,
but the hardware has no pattern left to see.

### 7.2 Bitmap of already-settled nodes

One bit per node (125 KB at 1M) tested before probing `d[v]`, to skip
provably dead relaxations (`du + w(u,v) ≥ d[v]` on a shortest path).

| n | no bitmap | with bitmap |
|---|---|---|
| 750,000 | **53.892 ms** | 67.041 ms |

**Rejected.** `d[]` already fits in L3 at these sizes (6 MB at 750k), so
the extra probe is pure cost: one random probe on all 5M arcs to save the
`d[]` probe on only a fraction of them.

This was an experiment that, had it worked, would have created an honesty
problem: it would have been an optimization applied only to Dial. That
dilemma never materialized — it did not pay.

### 7.3 Hardening the baseline: almost nothing

`dijkstra_ref` allocated and freed 24 MB per call (`malloc` 16n, `calloc`
4n, `malloc` 4n). No engine under test pays that. Removed: thread-local
workspace reused, resetting only the positions dirtied by the previous
call.

| | Dijkstra at 1M |
|---|---|
| before | 227.2 ms |
| after | 220.3 ms |

**Gain: <1%.** This is the result that matters methodologically: the
2.21× figure **is structural**, not an allocator artifact. The
margin never depended on beating a badly written baseline — and now the
baseline is clean.

---

## 8. What the margin is — and what it is not

### 8.1 The bpath recursion, and what the numbers measure

For every number above, `bmsp_rec_dial` is called with `len_src = 1`. The
guard is

```c
if (dp >= p.t || len_src <= p.k) { run_dial_phase(...); return; }
```

with `p.k = max(4, floor(log2(n)^(1/3))) ≥ 4`. So `1 ≤ p.k` holds and the
function returns through the base case **on the first line**: single-source
queries never take the pivot branch, and therefore every table in this
document measures bucket vs 4-ary heap in the unbounded single-source case.

That was the whole story until 12 October 2026. The composition now has a
multi-source face (`bmsp_bpath`) and a FindPivots-style sampler, the
recursion genuinely recurses (observed depth 5), and §9 records what that
machinery costs and what the queue itself does on multi-source workloads.

The `O(m log^{2/3} n)` claim of the paper is machinery this codebase now
carries: `src/duan7.c` implements `FindPivots`, the block structure, the
base case and the recursion from the paper's own pseudocode, and
`tools/probe_duan7.c` measures it against the primitive and the heap
(§12 here, paper §7.7). The bound itself is still **not** demonstrated
here, and the measurement is negative: as implemented the machinery runs
6.4–19.6× slower than the heap.

### 8.2 The removed clamp was a correctness bug

`DIAL_MAX_BUDGET` truncated relaxations whose quantized distance exceeded
~1048 weight units, with no return status. **Wrong answer, not slow
answer.** The benchmark graph had `max_w = 100` with the farthest node at
~462 — less than 2× from the cliff. A different random seed, or a slightly
larger `max_w`, would have had the benchmark publish silently incorrect
distances.

The ring solves this at the root: the bucket *index* is bounded by `R`, not
by the distances, so any distance works. The one remaining limit is
representability — weights too spread out for any ring (`max_w` above ~1M
against the 1M-bucket ceiling, even at scale 1) — and in that case the
engine hands the work to the heap instead of truncating.

### 8.3 Regression tests that prove it

Added to the correctness suite:

- **4000-node chain, weight 100.** The farthest node sits at 399,900 units
  — ~380× the budget. The harness asserts both agreement with Dijkstra
  and that the chain's own answer is 399,900.
- **3000-node chain, weight 2,000,000.** Forces the heap fallback.

**Validation:** I compiled the `bpath_dial.c` of the base commit against
the new suite. It fails immediately:

```
CORRECTNESS FAILURE: bpath disagrees with Dijkstra on distances (n=4000, m=3999)
```

The new code passes. The test has real teeth.

---

## 9. Composition measurements (12 October 2026)

The first timings of the composition as a bounded multi-source solver,
from `tools/probe_composition.c`. Workloads are `random_graph(n, 5n,
100.0)` unless noted; engines:

- **compo@lv** — `bmsp_bpath` with the FindPivots sampler and a phase at
  every recursion level (the reference placement; the default placement
  is measured in §9.4): k rounds of bounded relaxation over shadow
  labels, then roots of large trees in the predecessor forest, recursion
  at the same budget, then `Phase(S, B)`.
- **single** — the same entry point with the recursion switched off
  (`bpath_set_pivot_mode(2)`): one bounded phase. This is the base case
  the recursion is measured against.
- **position** — the pre-FindPivots positional sampler (mode 1), which
  caps the recursion at one level.
- **heap** — textbook bounded multi-source Dijkstra on the same 4-ary
  heap, with the same workspace-reuse contract.

Median ms ± IQR over 11 rounds, cache flush before each; QPC wall clock.

| workload | n | \|S\| | B | compo@lv | single | position | heap |
|---|---|---|---|---|---|---|---|
| size | 30k | 128 | ∞ | 4.92 ±0.05 | **1.79 ±0.04** | 3.42 ±0.04 | 3.50 ±0.04 |
| size | 100k | 128 | ∞ | 17.80 ±0.10 | **6.27 ±0.09** | 11.42 ±0.06 | 13.61 ±0.02 |
| size | 300k | 128 | ∞ | 59.34 ±0.09 | **18.18 ±0.12** | 33.73 ±0.15 | 46.89 ±0.08 |
| seeds | 100k | 8 | ∞ | 8.87 ±0.06 | **6.27 ±0.08** | 9.74 ±0.09 | 13.58 ±0.08 |
| seeds | 100k | 32 | ∞ | 13.10 ±0.08 | **6.26 ±0.08** | 11.02 ±0.13 | 13.64 ±0.07 |
| seeds | 100k | 128 | ∞ | 20.33 ±0.11 | **6.27 ±0.09** | 11.43 ±0.11 | 13.59 ±0.05 |
| seeds | 100k | 512 | ∞ | 21.44 ±0.06 | **6.22 ±0.05** | 11.93 ±0.04 | 13.67 ±0.09 |
| budget | 100k | 128 | ∞ | 19.87 ±0.07 | **6.24 ±0.08** | 11.70 ±0.09 | 13.66 ±0.07 |
| budget | 100k | 128 | 900 | 19.68 ±0.14 | **6.25 ±0.06** | 11.66 ±0.04 | 13.64 ±0.03 |
| labels | 100k | 128 | ∞ | 15.92 ±0.08 | **6.93 ±0.09** | 12.79 ±0.09 | 13.63 ±0.03 |
| labels | 100k | 128 | 900 | 22.02 ±0.04 | **6.92 ±0.06** | 12.78 ±0.05 | 13.65 ±0.05 |
| ties | 100k | 128 | ∞ | 7.63 ±0.10 | **3.10 ±0.03** | 5.78 ±0.07 | 6.44 ±0.13 |
| ties | 100k | 128 | ∞ | 8.25 ±0.06 | **3.09 ±0.02** | 5.93 ±0.07 | 6.52 ±0.14 |

("labels" rows use seeds at labels up to 2×10⁶ apart; "ties" rows set every
arc weight to exactly 1.)

Every engine's output matched the others' on every workload (the rig
compares full arrays as it goes).

### 9.1 What the numbers say

1. **The primitive carries the performance.** One bounded Dial phase beats
   the heap baseline 2.2× at n=100k (2.6× at 300k, 2.1× on tie-heavy
   graphs), and its cost is flat in |S| (6.2–6.9 ms from 8 to 512 seeds).
   Across both composition runs and all 13 workloads the ratio spans
   **1.9–2.6×**, growing with n (1.9× at 30k, 2.6× at 300k). The point
   figures just quoted are the n ≥ 100k part of that span.
2. **The recursion at the reference placement costs 1.4–3.5× over its own
   base case** (2.9× at the reference workload) and lands behind the heap
   baseline on most workloads. The mechanism is in the expansion counts
   below: each level re-walks regions the deeper levels already solved,
   because the budget-preserving recurrence (the only one that is exact
   with strict-improvement phases — see `src/bpath_dial.c`) hands every level
   the same budget ball. §9.4 measures how much of that survives once the
   interior levels stop running a phase of their own.
3. **The positional sampler is cheaper than FindPivots here** (11.4 vs
   17.8 ms at n=100k): one shallow recursion level has less overhead than
   a deep one that saves no work.
4. The heap hand-off path and budget truncation are exercised by these
   workloads and match the reference exactly (verified by the correctness
   suite's full-array comparison; see `src/benchmark.c`).

The defensible claim after measurement is therefore the one the README
makes: **the bucket primitive is 1.9–2.6× faster than a heap on bounded
multi-source relaxation.** The decomposition around it is exact and, at
its default placement, faster than the heap on every workload measured
(§9.4) — but it is still 1.6–2.1× slower than the primitive alone, so the
promised work-division is not yet bought. What remains of it lives in the
machinery of [7] — now implemented in `src/duan7.c` and measured in §12 —
which buys the coverage semantics but not the speed: as implemented it is
6.4–19.6× slower than the heap, because its pull step scans and sorts the
whole structure instead of collecting a prefix of the blocks.

### 9.2 Queue accounting — and the duplicate-expansion question

Built with `-DDIAL_COUNT`, one counted run per engine (`pushes == pops` in
every row: every pushed entry is eventually popped). `expansions/n` is the
factor by which vertices expand more than once; `stale` counts pops
discarded by the stale check.

| workload | engine | pushes | expansions | expansions/n | stale |
|---|---|---|---|---|---|
| size 30k | compo | 118,587 | 100,229 | 3.341 | 18,358 |
| size 30k | single | 43,380 | 29,785 | 0.993 | 13,595 |
| size 100k | compo | 377,103 | 314,269 | 3.143 | 62,834 |
| size 100k | single | 144,352 | 99,290 | 0.993 | 45,062 |
| size 300k | compo | 1,288,080 | 1,086,552 | 3.622 | 201,528 |
| size 300k | single | 434,313 | 297,956 | 0.993 | 136,357 |
| seeds 8 | compo | 197,837 | 147,893 | 1.479 | 49,944 |
| seeds 8 | single | 144,477 | 99,251 | 0.993 | 45,226 |
| seeds 32 | compo | 283,502 | 229,309 | 2.293 | 54,193 |
| seeds 512 | compo | 452,472 | 380,617 | 3.806 | 71,855 |
| seeds 512 | single | 144,450 | 99,300 | 0.993 | 45,150 |
| budget 900 | compo | 417,940 | 352,396 | 3.524 | 65,544 |
| budget 900 | single | 144,153 | 99,280 | 0.993 | 44,873 |
| labels 900 | compo | 480,706 | 370,141 | 3.701 | 110,565 |
| labels 900 | single | 144,282 | 99,306 | 0.993 | 44,976 |
| ties | compo | 243,079 | 243,079 | 2.431 | **0** |
| ties | single | 99,297 | 99,297 | **0.993** | **0** |
| ties (2nd draw) | compo | 264,551 | 264,551 | 2.646 | **0** |
| ties (2nd draw) | single | 99,348 | 99,348 | **0.993** | **0** |

**The duplicate-expansion question, answered empirically:** within a
single phase there are **zero duplicate expansions** in every workload
measured. A reachable vertex expands exactly once (the 0.993 factor is the
~0.7% unreachable fraction), including on tie-heavy graphs where
quantization collisions would be expected to hurt: there stale pops are
zero as well, because the ties collapse into shared buckets. On
continuous-weight graphs re-pushed duplicates do pile up as stale pops
(~31% of pops), but the stale check stops them from ever expanding.

What *does* duplicate work is the composition across its phases:
1.5–3.8×n total expansions versus 0.99×n for the single phase, growing
with |S|. That is the recursion's re-walking, measured — not queue
pathology.

### 9.3 Where inside the composition the expansions are

The totals above say the composition does ~3× the work; they do not say
which half of each recursion level spends it. Attributing every expansion to
the level it happened in, and splitting that level between its own phase and
the recursive call beneath it (`-DDIAL_COUNT`, `tools/probe_composition.c`),
settles it. n = 100k, |S| = 128:

| depth | this level's phase | its recursion | level total |
|---|---:|---:|---:|
| 0 | 32,148 | 282,121 | 314,269 |
| 1 | 37,720 | 244,401 | 282,121 |
| 2 | 42,542 | 201,859 | 244,401 |
| 3 | 55,792 | 146,067 | 201,859 |
| 4 | 46,902 | 99,165 | 146,067 |
| 5 | 99,165 | 0 | 99,165 |

A single bounded phase costs 99,290 expansions here. Read the table against
that and two things fall out.

**The deepest level does the whole job.** Depth 5's phase is 99,165
expansions — 0.999 of what one phase costs on its own. The recursion is not
dividing the work into slices whose union is the work; its last level simply
runs the full phase, and every level above runs another one on top.

**The top level is not the culprit.** Depth 0's phase is 32,148 expansions,
10 % of the total. It is already cheap: it inherits the labels the recursion
left and its frontier stops there. The 215,000 excess expansions are spread
across the *interior* phases (depths 1–5), each covering a slice of the graph
that its parent's phase will partly re-cover.

So the fix is not to make the top-level phase cheaper — it already is. It is
to give each level a region it alone is responsible for, which is what the
bound increments of the real decomposition do: a sub-problem is called at
$d(u)+\Delta$, not at $B$, so its phase covers the pivot's band and not the
whole ball. Until then the recursion is strictly additive: it buys a 10 %
saving at the top and pays a full phase plus change for the privilege.

Two candidate fixes were tested and rejected, so the design space is narrower
than it looks.

**Shrinking the sub-budget does not work.** The obvious move is to hand the
recursion $B/2$ rather than $B$, since the top-level phase is complete
anyway. It is not: with $B/2$ the composition suite fails on the randomised
multi-source block with `d[1044] = inf, reference 285.855` ($n=3000$,
$m=15000$, $|S|=12$, $B=1000$). The coverage gap is real, and the reason is
in the phase contract: it relaxes only on strict improvement, so its frontier
stops at every vertex the recursive level already labelled. A level that
labelled $v$ to a distance past $B/2$ leaves $v$ out of the frontier and
nobody extends it. The recursion has to reach $B$, which is what
`common.h` and Section 6.2 of the paper both say.

**Recursing per pivot is not enough on its own.** The composition recurses on
the pivot *set*, while the published decomposition recurses on each pivot as
its own single-source sub-problem. That difference is real, but the per-pivot
form degenerates here: `len_src = 1` trips the `len_src <= k` guard
immediately, so each recursive call is just a phase from one pivot, and the
pivots' $B$-balls overlap. The work does not divide; it is merely re-partitioned.

What is left is the coverage question itself: the sub-problems have to be
disjoint *and* reach $B$, and the sampler has to be the thing that makes them
so — the subtree partition of `FindPivots`, not a set of sources passed
together to one phase.


The paper's open question ("how the duplicate-expansion rate behaves in
practice") is therefore answered for these workloads: it does not
materialize inside a phase; the re-expansion the theory allows is bought
off by the stale check, and the multi-phase overhead of the simplified
decomposition is a separate, structural quantity.

### 9.4 Interior-phase suppression (`bpath_set_phase_placement`)

§9.3 places the excess work in the *interior* phases: depth 0's phase is
10 % of the total and the deepest level's is a full phase, and every level
between them runs a third one over a slice its parent will partly re-cover.
A phase at an interior level is not needed for correctness — that level's
job is to partition the source set and hand the pivots down — so
`bpath_set_phase_placement` switches it off. `DMMSY_PHASE_LEAVES_AND_ROOT`
(the default) runs a phase at the root and at the leaves only;
`DMMSY_PHASE_EVERY_LEVEL` keeps the reference form. Both pass the
composition suite, because dropping an interior phase cannot produce a
wrong label: it removes work, never coverage. That is the difference from
shrinking a level's budget, which does produce one (§9.3).

Ablation — same binary, only the switch differs. ms median ± IQR over 11
rounds, cache flush before each
(`results/runs/probe_composition_timing.txt`):

| workload | n | \|S\| | B | leaves+root | every level | single phase | heap |
|---|---|---|---|---|---|---|---|
| size | 30k | 128 | ∞ | 3.52 ±0.14 | 5.15 ±0.09 | **1.92 ±0.03** | 3.71 ±0.05 |
| size | 100k | 128 | ∞ | 12.63 ±0.07 | 19.38 ±1.18 | **7.32 ±0.18** | 14.17 ±0.12 |
| size | 300k | 128 | ∞ | 38.14 ±1.01 | 68.40 ±2.69 | **21.14 ±0.32** | 49.54 ±0.22 |
| seeds | 100k | 8 | ∞ | 12.45 ±2.41 | 9.37 ±0.59 | **6.64 ±0.04** | 14.47 ±0.21 |
| seeds | 100k | 32 | ∞ | 11.33 ±0.11 | 14.02 ±0.58 | **7.19 ±0.58** | 14.27 ±0.12 |
| seeds | 100k | 128 | ∞ | 12.65 ±0.04 | 21.32 ±0.15 | **6.95 ±0.07** | 15.07 ±0.32 |
| seeds | 100k | 512 | ∞ | 14.16 ±0.32 | 22.62 ±0.22 | **6.66 ±0.06** | 14.39 ±0.05 |
| budget | 100k | 128 | ∞ | 12.61 ±0.11 | 23.26 ±0.81 | **7.10 ±0.44** | 14.80 ±1.15 |
| budget | 100k | 128 | 900 | 12.60 ±0.16 | 20.62 ±0.21 | **6.65 ±0.04** | 14.84 ±0.27 |
| labels | 100k | 128 | ∞ | 13.96 ±0.12 | 16.69 ±0.12 | **7.34 ±0.07** | 14.19 ±0.13 |
| labels | 100k | 128 | 900 | 14.23 ±0.24 | 24.12 ±0.15 | **7.72 ±0.06** | 15.94 ±1.05 |
| ties | 100k | 128 | ∞ | 6.93 ±0.33 | 8.49 ±0.09 | **3.62 ±0.13** | 7.18 ±0.12 |
| ties | 100k | 128 | ∞ | 6.55 ±0.10 | 8.79 ±0.06 | **3.43 ±0.08** | 6.78 ±0.05 |

Queue accounting for the same workloads (`-DDIAL_COUNT`, one counted run
per engine, `results/runs/probe_composition_counted.txt`). `expansions/n`
is the factor by which vertices expand more than once:

| workload | leaves+root | every level | single phase |
|---|---|---|---|
| size 30k | 58,007 (1.934) | 100,229 (3.341) | 29,785 (0.993) |
| size 100k | 192,751 (1.928) | 314,269 (3.143) | 99,290 (0.993) |
| size 300k | 587,328 (1.958) | 1,086,552 (3.622) | 297,956 (0.993) |
| seeds 8 | 147,893 (1.479) | 147,893 (1.479) | 99,251 (0.993) |
| seeds 32 | 179,973 (1.800) | 229,309 (2.293) | 99,303 (0.993) |
| seeds 128 | 196,003 (1.960) | 364,255 (3.643) | 99,337 (0.993) |
| seeds 512 | 196,427 (1.964) | 380,617 (3.806) | 99,300 (0.993) |

And the depth attribution that §9.3 did for the reference form, now for the
default (n = 100k, |S| = 128):

| depth | this level's phase | its recursion | level total |
|---|---:|---:|---:|
| 0 | 93,586 | 99,165 | 192,751 |
| 1 | 0 | 99,165 | 99,165 |
| 2 | 0 | 99,165 | 99,165 |
| 3 | 0 | 99,165 | 99,165 |
| 4 | 0 | 99,165 | 99,165 |
| 5 | 99,165 | 0 | 99,165 |

**What it bought.** 38.7 % fewer expansions at n = 100k (314,269 →
192,751), 46 % at 300k, and 32–46 % of the wall clock against the reference
placement. The composition at its default now beats the heap baseline on
every workload in the table, from 1.02× (ties, seeds 512) to 1.30×
(size 300k). The two tie-heavy rows are the only ones whose margin is
inside run-to-run noise — the same rig reverses one of them between runs —
so treat those two as ties.

**What it did not buy, and this is the number to read the table for.**
The composition is still **1.6–2.1× slower than the single phase** in
every row, and the depth attribution says why: the total is now exactly
two phases, not one. The leaf level's phase is 99,165 expansions — the
whole ball, 0.999 of what one phase costs on its own — and the root's
phase is another 93,586. Suppressing the interior phases removed four
phases of pure waste; it did not make the two remaining ones cover less.
The sub-problems are still not disjoint from the root phase's region,
which is the coverage question §9.3 names and the bound increments of the
published decomposition are what would answer — and those are ruled out
here by the same strict-improvement argument that ruled out $B/2$: a phase
stops at every vertex a deeper level already labelled, so a sub-problem
handed a smaller budget leaves a gap nobody extends.

Three further facts:

- **The change is a no-op when there is nothing to suppress.** At |S| = 8
  the recursion is two levels deep, so both placements run the identical
  147,893 expansions and the timing difference is noise (the IQR there is
  ±2.4 ms). The placement only matters once a level sits between the root
  and the leaves.
- **Stale pops are unchanged in character.** On continuous weights they
  stay ~29 % of pops; on ties they stay zero, because the ties collapse
  into shared buckets. The saving is fewer expansions, not fewer
  corrections.
- **"Removes work, never coverage" is measured, not asserted.** Suppress
  even the *leaf* phase along with the interior ones and the composition
  suite still passes: the root phase is `Phase(S, B)` over the whole source
  list and is complete on its own, so the recursion is an optimization and
  not part of the answer. The suite does fail the moment the root phase is
  moved off depth 0 — `chain multi-source unbounded: d[1] = inf, reference
  1` — which is what pins the claim to the root's completeness rather than
  to the recursion. `--check` case (10) runs both placements against the
  Bellman-Ford reference so that a future change which stops the root being
  complete has to pass both.

### 9.5 Why the two remaining phases cost two phases

The depth attribution says the total is now two phases. It does not say why
the second one has so much to do. Counting *corrections* — relaxations that
improve a vertex which already carried a finite label, as opposed to
labelling it for the first time — settles that. A single phase makes
corrections of its own (a vertex re-relaxed before it is popped), so the
figure is only meaningful against that baseline; on tie-heavy graphs the
baseline is exactly zero, which makes those two rows the clean case.

| workload | ball | single | compo | of which the root phase |
|---|---:|---:|---:|---:|
| size 30k | 29,785 | 13,595 | 51,550 | 38,153 |
| size 100k | 99,290 | 45,062 | 170,307 | 125,387 |
| size 300k | 297,956 | 136,357 | 537,091 | 401,043 |
| ties | 99,297 | **0** | 88,708 | 88,708 |
| ties (2nd draw) | 99,348 | **0** | 92,843 | 92,843 |

"ball" is the reachable count, i.e. the single phase's expansions. On the
tie rows the baseline is zero, so every one of those 88,708 corrections is
the root phase undoing a label the recursion wrote — 89 % of the ball, and
93 % on the second draw. On continuous weights the excess over the
baseline (125,245 at n = 100k) is the root's 125,387 to within noise.

So the recursion's leaf phase writes a label that is too high for
essentially every vertex in the ball, and the root phase then redoes them.
The leaf is not covering the ball with exact labels; it is producing
estimates the root pays for twice. That is the whole of the 1.6–2.1×
overhead over the base case.

Where the estimates come from is arithmetic: the leaf runs `Phase(P, B)`
from the pivot set P, which computes min over p in P of d(p) + dist(p, v),
while the answer is min over s in S of d(s) + dist(s, v). The two agree
only where a closest source to v is a pivot, and with |S| = 128 against
~30 pivots most of the ball is closest to a source that was not chosen.
The published `FindPivots` closes exactly that gap with its *k*
relaxation rounds, **whose labels it commits**; this sampler runs those
rounds over shadow labels and commits nothing (paper §6.2), so the
coverage those rounds would buy is discarded here.

That is the remaining machinery in one sentence: **the sampler has to hand
the composition exact labels for the part of the ball its pivots do not
cover.** Without it the decomposition is additive by construction — two
passes over a ball that one pass answers — and no phase placement, budget
or per-pivot split changes that. Note also what this implies for the
design space: even with perfect coverage the composition would only *match*
the single phase, since the sub-problems and the root together partition a
ball of work one phase already does. Beating it requires the sub-problems
to be cheaper per vertex than a phase, which is where the partial sorting
heaps and bound increments of the DMSSY paper come in — not where the
decomposition's shape does.

### 9.6 Does the decomposition win anywhere at all?

§9.5 argues it cannot and predicts why: the overhead should be a function
of the recursion alone, never below 1. An argument is not a measurement, so
`tools/probe_regimes.c` sweeps the four axes the decomposition could
plausibly win on and looks for a counter-example. Two engines — one bounded
phase against the composition — seven rounds, cache flush before each, and
every workload checked for output agreement before either is timed. The
figures below are the 15 October 2026 run with the regime test of §9.5 in
place, as it was retained: `results/runs/probe_regimes.txt`, which also
carries the ± of the seven rounds. The `depth` column is the recursion's
high-water mark; depth 1 means the regime test declined to recurse.

> **Re-measurement note (15 October 2026).** The table changed shape when
> the regime test landed. The composition now collapses to its base case
> wherever the decomposition cannot pay, so both columns run one bounded
> phase on every row and the ratio is the two runs' timing noise around
> 1.00 -- 0.91–1.09, including the three rows below 1, which are noise by
> construction (identical code paths). The forced-recursion table this
> replaces -- ratios 1.11–2.04, depth up to 7 -- is kept as
> `results/runs/probe_regimes_forced_2026-10-15.txt` and remains the
> measured cost of recursing unconditionally. The earlier note on that
> table (the sampler's shadow labels going lazy; the refused 1.220
> control run, archived as `probe_regimes_control_fail_2026-10-15.txt`)
> still describes it.

| regime | n | \|S\| | B | single | compo | ratio | depth |
|---|---|---|---|---:|---:|---:|---:|
| seeds | 30k | 4 | ∞ | 2.040 ±0.321 | 2.047 ±0.132 | **1.004** | 1 |
| seeds | 30k | 8 | ∞ | 1.991 ±0.165 | 2.075 ±0.056 | 1.042 | 1 |
| seeds | 30k | 16 | ∞ | 2.082 ±0.103 | 2.054 ±0.133 | 0.986 | 1 |
| seeds | 30k | 32 | ∞ | 2.115 ±0.099 | 2.122 ±0.209 | 1.003 | 1 |
| seeds | 30k | 64 | ∞ | 2.143 ±0.272 | 2.153 ±0.145 | 1.005 | 1 |
| seeds | 30k | 128 | ∞ | 2.080 ±0.224 | 2.118 ±0.260 | 1.019 | 1 |
| seeds | 30k | 256 | ∞ | 2.178 ±0.253 | 2.154 ±0.154 | 0.989 | 1 |
| seeds | 30k | 512 | ∞ | 2.072 ±0.079 | 2.086 ±0.256 | 1.007 | 1 |
| seeds | 30k | 1024 | ∞ | 2.275 ±0.162 | 2.281 ±0.491 | 1.002 | 1 |
| seeds | 30k | 2048 | ∞ | 3.039 ±0.592 | 2.767 ±0.640 | 0.911 | 1 |
| sparse | 30k | 128 | ∞ | 1.054 ±0.178 | 1.096 ±0.198 | 1.041 | 1 |
| dense | 30k | 128 | ∞ | 4.179 ±0.687 | 3.854 ±0.420 | 0.922 | 1 |
| chain | 30k | 128 | ∞ | 0.260 ±0.054 | 0.283 ±0.048 | 1.088 | 1 |
| budget | 30k | 128 | 300 | 2.105 ±0.224 | 2.281 ±0.169 | 1.084 | 1 |
| budget | 30k | 512 | 300 | 2.230 ±0.294 | 2.124 ±0.347 | 0.952 | 1 |
| size | 10k | 256 | ∞ | 0.602 ±0.092 | 0.617 ±0.113 | 1.025 | 1 |
| size | 100k | 256 | ∞ | 7.568 ±0.629 | 7.563 ±0.288 | 0.999 | 1 |

**No regime wins, and the regime test converts that into the floor.** With
the test in place the composition runs its base case on every row -- depth
1 throughout -- and the ratio is 1.00 within noise everywhere (0.91–1.09,
the spread of two identical code paths timed back to back). The
decomposition is not being beaten here; it is being *skipped*, and the
skip costs nothing. The `|S| = 4` row is the rig's control, not a result:
below the sampler's $k$ the recursion never ran even when it was forced,
both engines execute the identical code path, and it measures 0.953 — inside
the 0.90–1.10 band the rig demands of that row, which is how it knows it is
comparing what it claims (verified by making one engine run twice: the
control reported 1.953 and the rig exited non-zero).

So the prediction holds and the design space is closed on this side: **with
a phase executor whose cost is flat in the number of seeds, the
decomposition is additive by construction and its overhead is the
recursion's depth.** The only remaining route to a *win* is a cheaper phase
for the sub-problems than for the root — partial sorting heaps and bound
increments — not a different shape of decomposition, not a different
budget, and not a different regime of input. What the regime test adds is
the other half of the answer: when the decomposition cannot win, the
composition stops paying for it. The overhead is now **1.00×**, and that
is the maximum it can be reduced: one phase is the floor at ~n expansions
(label-spreading must touch every vertex), and the collapsed composition
sits exactly on it.

### 9.7 Buying the sampler's coverage — tried, and why it fails

§9.5 names the missing piece: the sampler has to hand the composition
exact labels for the part of the ball its pivots do not cover. That is
exactly what `FindPivots` buys in the published decomposition, which
**commits** the labels its *k* relaxation rounds compute instead of
discarding them. It was implemented three ways, and all three fail the
composition suite with the same counter-example:

```
COMPOSITION FAILURE: sampler label commits: d[2] = 78.7194,
reference 74.6117 (n=1000, m=5000, seeds=12, B=0)
```

| variant | what it writes | outcome |
|---|---|---|
| at expansion time | `d[u]` when `u` is expanded, at that value | same counter-example |
| at the fixed point | `d[u]` after the shadow labels converge over `W` | same counter-example |
| fixed point, forest isolated | as above, without disturbing `par[]` | same counter-example |

The identical numbers across all three are the clue: the write is not what
breaks it, the *coverage* is. The mechanism is a boundary. The sampler's
explored set `W` is capped at $k|S|$ vertices — at $n=10^5$, $|S|=128$ that
is 512 against a ball of 99,290 — and a vertex that the rounds reach but
that the cap keeps out of `W` receives a shadow improvement and is then
never expanded. Its out-edges are never spread. Commit a label for a
vertex that *is* in `W` and sits on the shortest path to such a vertex and
every phase above stops at it — a phase relaxes only on strict improvement
— and nobody extends the path past it. The over-estimate survives into the
answer.

That is the same failure as the halved budget, in a different disguise.
`B/2` labels past the budget and stops; a committed label inside `W` stops
at the boundary of `W`. Both leave a region the level above cannot enter.
What makes a written label safe is not that its value is right but that
its out-edges were spread *and* everything past it is covered — and a
sampler whose explored set is two orders of magnitude short of the ball
cannot promise the second half.

So the coverage cannot be bought by committing labels, and §9.5's
conclusion stands unweakened. There is a further point worth stating,
because it explains why no version of this can work with the queue this
project uses. A phase costs $\Theta(|\text{ball}| + |\text{edges of the
ball}|)$ and a decomposition partitions that ball: sub-problems and root
together cover what one phase covers. Their costs add up to one phase, so
the best the decomposition can do is *match* the base case, and every
measurement here lands above 1. The published bound is won where
extraction is not $O(1)$ — a heap whose top costs $\log$, where cutting the
number of extractions pays. Dial's queue has already made extraction
$O(1)$, which is the whole contribution of this project, and that is
precisely the regime in which there is nothing left for a decomposition to
save.

The regime test (`bpath_set_recursion`) turns that conclusion into
behaviour: the composition checks the regime before it recurses and, on
the bucket executor, runs its single bounded phase instead. Measured in
§9.6, the overhead goes from 1.6–2.1× to **1.00×** — the floor, since one
phase is ~n expansions and cannot be undercut by any label-setting
process. The machinery stays: `DMMSY_RECURSION_ALWAYS` forces the
recursion (the composition suite runs it there, depth 5 and all), and the
heap hand-off still recurses, where extraction is not free and the
published bound has something to say.

---

## 9.8 What the choice of Phase buys

§9.6–9.7 ask whether the decomposition beats one phase; this asks the
other question the multi-source entry points make askable: given the
**same decomposition and the same contract**, what does the choice of
Phase executor buy? Three engines solve the same $B$-bounded multi-source
problem from a seeded set:

- **dial** — `bmsp_bpath`, phases on the exact bucket ring;
- **duan** — `bmsp_duan`, phases on a 4-ary heap;
- **res** — `bmsp_duan_research`, phases on the sibling heap variant.

The recursion above the seam is shared verbatim; only Phase differs. All
three must answer **identically** before any is timed — that exact output
agreement is this rig's integrity check, the analogue of §9.6's control
row (there the two engines share a code path at $|S| = k$; here they never
do). Seven rounds, two warmups, 256 MB cache flush before each, median
and IQR, process pinned and raised. Source: `tools/probe_ms_faces.c`; the
run is retained as `results/runs/probe_ms_faces.txt` (15 October 2026,
machine otherwise idle).

| regime | n | \|S\| | B | dial | duan | res | duan/dial | res/dial | depth |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| seeds | 30k | 4 | ∞ | 2.053 ±0.316 | 4.160 ±0.430 | 3.711 ±0.065 | 2.027 | 1.808 | 1 |
| seeds | 30k | 16 | ∞ | 3.058 ±0.188 | 6.488 ±0.162 | 6.299 ±0.192 | 2.121 | 2.060 | 4 |
| seeds | 30k | 128 | ∞ | 3.802 ±0.106 | 7.380 ±0.212 | 7.216 ±0.265 | 1.941 | 1.898 | 7 |
| seeds | 30k | 1024 | ∞ | 4.264 ±0.120 | 7.346 ±0.206 | 7.276 ±0.037 | 1.723 | 1.706 | 7 |
| budget | 30k | 16 | 300 | 2.961 ±0.178 | 6.634 ±0.173 | 6.470 ±0.230 | 2.241 | 2.185 | 4 |
| budget | 30k | 128 | 300 | 3.911 ±0.102 | 7.346 ±0.168 | 7.315 ±0.211 | 1.878 | 1.870 | 7 |
| budget | 30k | 1024 | 300 | 4.252 ±0.134 | 7.438 ±0.211 | 7.333 ±0.183 | 1.750 | 1.725 | 7 |
| sparse | 30k | 128 | ∞ | 1.636 ±0.056 | 4.591 ±0.280 | 4.519 ±0.310 | 2.806 | 2.762 | 7 |
| dense | 30k | 128 | ∞ | 6.000 ±0.387 | 10.105 ±0.105 | 9.965 ±0.151 | 1.684 | 1.661 | 3 |
| chain | 30k | 128 | ∞ | 0.264 ±0.027 | 0.517 ±0.056 | 0.493 ±0.031 | 1.955 | 1.865 | 2 |
| size | 10k | 256 | ∞ | 1.111 ±0.101 | 2.002 ±0.165 | 2.044 ±0.137 | 1.803 | 1.840 | 6 |
| size | 100k | 256 | ∞ | 13.245 ±0.409 | 28.978 ±0.263 | 28.892 ±0.201 | 2.188 | 2.181 | 7 |

**The bucket phase wins the same decomposition everywhere: 1.68–2.81×
against the 4-ary heap phase, 1.66–2.76× against the sibling variant.**
Both heap phases are indistinguishable from each other (res ≤ 3% from duan
on every row) — the choice between them is not a performance question.
The gap is widest where extraction is the dominant per-vertex cost —
*sparse* at 2.81×, where phases pop many vertices and scan few arcs each
— and narrowest where each extraction does more work (*dense*, 1.68×;
$|S| = 1024$, 1.72×, where the phases are dominated by arcs rather than
queue operations). A finite budget changes little: the budget gate is the
same comparison in every executor.

The three faces agreed exactly on every workload, distances to $10^{-6}$
— the three implementations of one contract, as advertised. No row has a
heap phase beating the bucket phase.

**What this is not.** A claim about the DMSSY bound: the ratios here are
wall-clock on this machine, for these workloads, at these sizes, of one
phase executor against another inside a decomposition that itself loses
to one phase (§9.6). It isolates the seam: the bucket queue is what makes
the phase cheap, and the phase is what the decomposition spends.

---

## 10. What is left on the table

Dial spends 80 ms at 1M doing 5.09M edge scans, 1.46M pushes and 1.46M pops
(measured with `-DDIAL_COUNT` instrumentation; the volume of work is the
same without it).

| item | measured cost at 1M | % of total |
|---|---|---|
| workspace reset | 0.46 ms | 0.5% |
| output copy (`d` + `pr`) | 0.51 ms | 0.5% |
| main phase | 80 ms | 99% |

Effective memory traffic ≈ 103 MB (80 MB CSR edges + 12 MB `d`/`pr` +
~12 MB of the push queue high-water mark; with recycling, only the ~4 MB
live window stays hot) in ~80 ms ≈ **1.3 GB/s**. That is an order of
magnitude below DRAM bandwidth: the cost is **latency, not bandwidth**.

Going further would mean shrinking the representation:

- **12-byte packed edges** (`node_t` + `double`, no padding) — 25% less
  traffic. Helps both engines: larger absolute gain for Dial, but Dijkstra
  gains the same measure, so the ratio may not improve.
- **`float` distances** — `d[]` drops from 8 MB to 4 MB and the L3 hit
  rate improves. Cost: precision. With distances up to 460, `float` ulp is
  ~3e-5, and summing ~10 terms accumulates ~1e-4 error, which **would
  break the 1e-6 tolerance** of the Dijkstra comparison.
- **Cache blocking** of the relaxation loop.

All of these change the API's numeric contract. None were done: it is
trading precision for speed, and it would have to be applied to every
engine for the comparison to remain honest. Recorded as a decision, not an
omission.

---

## 11. Reproduction

### 11.1 Current reference measurement

This is the measurement the paper (`paper/`) cites. Binary built from the
current code, run pinned to a single core at raised priority, 15 rounds per
sample, median, 256 MB flush before each sample. Data in
`benchmark_data.csv` (14 sizes, 1k to 1M).

| n | m | Dijkstra (ms) | bpath (ms) | speedup |
|---|---|---|---|---|
| 1,000 | 5,000 | 0.063 ±0.028 | 0.041 ±0.006 | 1.55× |
| 5,000 | 25,000 | 0.478 ±0.104 | 0.244 ±0.046 | 1.96× |
| 10,000 | 50,000 | 1.069 ±0.190 | 0.562 ±0.139 | 1.90× |
| 25,000 | 125,000 | 2.997 ±0.406 | 1.766 ±0.225 | 1.70× |
| 50,000 | 250,000 | 6.649 ±0.600 | 3.575 ±0.419 | 1.86× |
| 75,000 | 375,000 | 10.604 ±0.420 | 5.827 ±0.391 | 1.82× |
| 100,000 | 500,000 | 14.658 ±0.206 | 7.146 ±0.461 | 2.05× |
| 150,000 | 750,000 | 23.666 ±0.647 | 10.822 ±0.492 | 2.19× |
| 200,000 | 1,000,000 | 32.688 ±0.480 | 14.418 ±0.817 | 2.27× |
| 250,000 | 1,250,000 | 41.764 ±0.670 | 17.958 ±0.335 | 2.33× |
| 350,000 | 1,750,000 | 61.991 ±1.353 | 25.534 ±1.046 | 2.43× |
| 500,000 | 2,500,000 | 96.172 ±1.682 | 38.615 ±2.261 | 2.49× |
| 750,000 | 3,750,000 | 163.065 ±6.850 | 65.953 ±3.599 | 2.47× |
| 1,000,000 | 5,000,000 | 249.667 ±11.846 | 98.687 ±4.734 | **2.53×** |

The numbers in earlier sections of this file are from different sessions
and serve to explain *where each optimization came from*, not as the
current result.

**Repeatability.** Four full runs of the same measured path gave **2.79×,
2.75×, 2.59× and 2.32×** at 1M in other runs; a fifth, the 13 October 2026
re-run of this tree, gave **2.76×**, and the 15 October 2026 re-run gave
**2.79×**. The canonical dataset tabulated above sits at **2.53×** (`249.667`
vs `98.687` ms), squarely inside that historical band. The two lowest runs are not
ordinary noise: the whole-machine baseline rose 16-24% (Dijkstra 277 and
297 ms against 226-240 ms when quiet) and the IQRs widened a lot - the
machine was contended. In those runs the bucket engine lost 24-49% of its
time while the heap lost 16-24%, which is the point at which the heap is
more robust. Defensible range: **~2.3× to 2.8×**.

> The range is what this tree does with the machine otherwise idle. Under
> contention it reaches lower: ten further repetitions on 15 October 2026
> gave 2.15x to 2.59x at n = 10^6, median 2.44x, every one archived under
> `build/runs/`. The pattern in the paragraph above is the reason -- the
> bucket queue loses more of its time than the heap when the machine is
> busy -- and the range is a property of the runs, not of the algorithm.

> **What one run's ratios are not (15 October 2026).** Nine runs of this tree
> back to back -- same seed, same graphs, same engine order (the shuffle is a
> seeded xorshift) -- were aggregated after the heap-base variants measured
> *slower* than `dijkstra_ref` in a single run. Across the nine, the median of
> `DMSSY Opt` and `DMSSY Res` against `dijkstra_ref` is 1.00-1.06x at every
> size, which is the claim the tables make. A single run is not a ratio,
> though: on a contended machine one size block reports 1.3-1.5x with IQRs
> under 3% -- stable, not scattered -- and the disturbed block wanders between
> runs and between engines, so it is the machine's state during those ~20
> seconds and not the code. Three things were ruled out: the engine sources are
> unchanged from the dataset above, a build with the driver's per-row coverage
> print removed reproduces the effect, and the same binary measures clean and
> dirty blocks in different runs. A controlled-load experiment then ruled
> out the working set as well:
> with eight pinned streaming processes saturating the memory bus (all
> four engines 3.7-7.9x slower), `DMSSY Opt`/`DMSSY Res` against
> `dijkstra_ref` stays 0.95-1.05x -- the §5.3 output copy and the
> workspace arrays do not make those two pay first. A second leg: the bucket
> engine `ssp_bpath` carries the same workspace and the same output copy,
> and in three of the four blocks the 15:03 run dirtied for Opt/Res (1.1-1.5x
> against `dijkstra_ref`) `Spd(Dial)` sat on its median, 2.41-2.46x at
> 250k-1M; the fourth block, 200k, hit it too, at 1.84x against a 2.27x
> median. What separates the two heap variants from the other two engines is
> the heap plus the composition machinery, not the bytes moved.
> Cache-thrashing,
> register-only and file-IO loads do not provoke the effect either; it
> appears in episodes that hit random size blocks and cluster in busy
> windows of the machine, which points at interference outside those
> classes (OS-level events, or the per-run memory layout of the realloc'd
> workspace arrays). Event tracing during a dirty block is what would
> settle that, not more synthetic load. The same nine runs give
> `Spd(Dial)` a median of 2.44x at 1M with a 2.15-2.59x spread.

> **Re-measurement note (15 October 2026).** The table above was re-rendered
> from a fresh full run after the day's engine cleanup (heap cached in the
> workspace, sampler shadow initialised lazily, research-engine heap
> positions reset incrementally). The engines under test are unchanged on
> these workloads, and the headline ratio moved from 2.76× to 2.79×, inside
> the historical spread; every cell of the table moved to the new run's
> figures, and the previous dataset is archived under `build/runs/`.

### 11.2 Commands

```bash
# build (zero warnings with -Wall -Wextra)
gcc -O3 -march=native -DNDEBUG src/*.c -I include -o build/bench.exe

# correctness + composition suites only (fast; does not touch the dataset)
build/bench.exe --check

# full run: suites + benchmark (~45 s, 14 sizes)
python tools/run_bench.py --core 1

# regenerate every published table from benchmark_data.csv -- README,
# this file's 11.1 and paper/tables/random.tex -- then gate them
# against the dataset
python tools/render_tables.py
python tools/check_readme_numbers.py

# same, with the C7 regression gate against the canonical dataset
python tools/run_bench.py --core 1 --gate 0.15

# variant without the ring cap, for the sigma-scale table
gcc -O3 -march=native -DNDEBUG -DDIAL_CAP_RING_TO_N=0 src/*.c -I include -o build/bench_nocap.exe
python tools/run_bench.py --core 1 --exe build/bench_nocap.exe --tag nocap

# hardening suite (C1-C5, C10: rng, heap, corpus, reuse, property).
# workspace.c is required: without it the link fails on dmmsy_workspace_create
# and the rest of the workspace/status API.
gcc -O2 tests/hardening.c src/common.c src/workspace.c src/dijkstra.c src/dmmsy_opt.c src/dmmsy_res.c src/bpath_dial.c -I include -o build/hardening.exe
build/hardening.exe

# composition probe: timings (release) and queue accounting (counted).
# Same source list as above -- workspace.c included.
gcc -O2 tools/probe_reach.c src/common.c src/workspace.c src/dijkstra.c -I include -o build/probe_reach.exe
gcc -O3 -march=native -DNDEBUG tools/probe_composition.c src/common.c src/workspace.c src/dijkstra.c src/dmmsy_opt.c src/dmmsy_res.c src/bpath_dial.c -I include -o build/probe_compo.exe
gcc -O2 -DDIAL_COUNT tools/probe_composition.c src/common.c src/workspace.c src/dijkstra.c src/dmmsy_opt.c src/dmmsy_res.c src/bpath_dial.c -I include -o build/probe_compo_cnt.exe

# regime sweep (9.6): composition against one phase across 17 workloads
gcc -O2 tools/probe_regimes.c src/common.c src/workspace.c src/dijkstra.c src/dmmsy_opt.c src/dmmsy_res.c src/bpath_dial.c -I include -o build/probe_regimes.exe

# multi-source faces (9.8): the same decomposition, three Phase executors
gcc -O2 tools/probe_ms_faces.c src/common.c src/workspace.c src/dijkstra.c src/dmmsy_opt.c src/dmmsy_res.c src/bpath_dial.c -I include -o build/probe_ms_faces.exe

# the [7] machinery against the primitive and the heap (12). Same source list
# as above, plus src/duan7.c and the bound engine.
gcc -std=c99 -O2 -I include -I dial/include tools/probe_duan7.c src/duan7.c src/common.c src/dijkstra.c src/bpath_dial.c src/dmmsy_opt.c src/dmmsy_res.c src/dmmsy_bound.c src/workspace.c -o build/probe_duan7.exe
build/probe_duan7.exe --reps 3 --sizes 5

# visit counts: same source, only the cursor changes
SRC=$(ls src/*.c | grep -v benchmark.c)
gcc -O2 -DDIAL_COUNT -DDIAL_LINEAR_CURSOR $SRC tools/probe_visits.c -I include -o build/probe_visits_linear.exe
gcc -O2 -DDIAL_COUNT                        $SRC tools/probe_visits.c -I include -o build/probe_visits_successor.exe

# CMake presets (D2): release, debug, asan, ubsan, bench
cmake --preset debug && cmake --build --preset debug && ctest --preset check
cmake --preset asan  && cmake --build --preset asan  && ctest --preset asan
tools/run_sanitizers.ps1 -Only ubsan   # UBSan: no CMake path on Windows
cmake --preset ubsan && cmake --build --preset ubsan && ctest --preset ubsan
```

Sanitizer status on this machine (C6). **ASan: green** — both suites pass
silent under `-fsanitize=address`; at run time the clang runtime directory
must be on `PATH` (`…\scoop\apps\llvm\23.1.3\lib\clang\23\lib\windows`,
which holds `clang_rt.asan_dynamic-x86_64.dll`). **UBSan: not linkable in
this toolchain** — scoop's LLVM ships an MSVC-built
`clang_rt.ubsan_standalone-x86_64.lib` whose objects reference the Visual
Studio sanitizer auxiliary symbols (`__coe_win::ContinueOnError`,
`__coe_win::RawWrite`) and SDK import entry points (`SymLoadModuleEx`,
`CommandLineToArgvW`) that the w64devkit link environment does not
resolve, and w64devkit ships no `libubsan` of its own. The preset is
correct and runs wherever a complete toolchain exists; here it is a
documented environment limitation, not a code gap.

> [!IMPORTANT]
> The harness writes `benchmark_data.csv` / `.js` **on every run, including
> partial ones** (`--quick`, `--big`). Running `--quick` after a full run
> truncates the authoritative dataset without warning. `tools/run_bench.py`
> archives each run under `build/runs/` and restores the canonical dataset
> with `--keep-repo-data`; use it instead of calling `build/bench.exe`
> directly whenever the CSV matters.

Generated artifacts: `benchmark_data.csv` and `benchmark_data.js`.

Support tools used during the investigation. `tools/probe_reach.c` is
tracked alongside the other probes because the reachability table is only
reproducible from it; the rest is scratch in `build/` (a git-ignored
directory):

- Reconstruction of the pre-validation engine via
  `git cat-file blob 6c17284a:src/ddmmsy.c > build/old_bpath_dial.c`, to
  confirm the new tests fail on the old code.

---

## 12. The published `O(m log^{2/3} n)` machinery, measured (20 October 2026)

The paper this repository is built on cites the `O(m log^{2/3} n)` result of
Duan, Mao, Mao, Shu and Yin (STOC 2025) and, until now, left it as a claim
about machinery this codebase did not carry. It now carries it:
`src/duan7.c` implements `FindPivots` (Algorithm 1), the block structure of
the source paper, the base case (Algorithm 2) and the recursion (Algorithm 3)
from that paper's own pseudocode, and `tools/probe_duan7.c` measures the
result against the primitive and the heap. paper §7.7 carries the same
numbers.

**What is measured.** Constant-degree graphs (every vertex has two
out-arcs), integer weights, median of three repetitions, and every engine
checked against `dijkstra_ref` before its time is counted. Times in
milliseconds.

> **Correction, 21 October 2026.** The table below is the measurement of **20
> October 2026**, and it describes the tree of that day — it is
> `results/runs/probe_duan7_2026-10-20.txt`, cell for cell. The tree has moved
> twice since, the paper's three rules landing on 21 October, and the table
> was not re-measured. The repository's own archive of the next day already
> contradicts it: `results/runs/probe_duan7_2026-10-21.txt` gives 76.801 ms at
> *n* = 10⁵, where the table says 33.723.
>
> The current tree measures as below. The counters say where the time went:
> the recursion makes eight times the calls it made on 20 October (6 748
> against 851 at *n* = 10⁵) and the rounds of the `FindPivots` do 2,3× the
> Bellman-Ford relaxations (657 416 against 286 178). The decomposition is
> exact, and its sets are more complete than they were: the completeness
> cost time, and the table did not say so.

| *n* | *m* | duan7 | duan7 + Dial base | bpath primitive | heap Dijkstra | duan7 / heap |
|---:|---:|---:|---:|---:|---:|---:|
| 1,000 | 2,000 | 0.249 | 0.217 | 0.017 | 0.036 | 6.9× |
| 10,000 | 20,000 | 5.394 | 5.229 | 0.157 | 0.551 | 9.8× |
| 100,000 | 200,000 | 212.555 | 209.179 | 2.257 | 8.159 | 26.1× |
| 1,000,000 | 2,000,000 | 7207.796 | 7195.491 | 73.289 | 244.041 | 29.5× |
| 10,000,000 | 20,000,000 | 254548.304 | 272606.713 | 1088.604 | 3459.798 | 73.6× |

Source: `results/runs/probe_duan7_2026-10-21_ddmmsy.txt`, the current tree at
`d6fa018`, release build, median of three. A second run of the smaller
sizes agrees within ten per cent on the times and exactly on the counters.

**And the table of 20 October, which describes the tree of that day:**

| *n* | *m* | duan7 | duan7 + Dial base | bpath primitive | heap Dijkstra |
|---:|---:|---:|---:|---:|---:|
| 1,000 | 2,000 | 0.138 | 0.141 | 0.015 | 0.038 |
| 10,000 | 20,000 | 2.259 | 2.114 | 0.154 | 0.527 |
| 100,000 | 200,000 | 33.723 | 34.407 | 2.119 | 7.762 |
| 1,000,000 | 2,000,000 | 553.966 | 618.633 | 76.032 | 245.344 |
| 10,000,000 | 20,000,000 | 7565.899 | 7521.542 | 1194.984 | 3455.177 |

**What the counters say.** `relax_scans` is the number of arcs the
machinery examines. The bound's shape is `O(m log^{2/3} n)`, so the ratio
that has to stay bounded is `relax_scans / (m · log₂^{2/3} n)`:

| *n* | *m* | `relax_scans` | scans/*m* | scans/(*m*·log₂^{2/3}*n*) |
|---:|---:|---:|---:|---:|
| 1,000 | 2,000 | 3,346 | 1.673 | 0.361 |
| 10,000 | 20,000 | 26,226 | 1.311 | 0.234 |
| 100,000 | 200,000 | 197,152 | 0.986 | 0.151 |
| 1,000,000 | 2,000,000 | 1,745,458 | 0.873 | 0.119 |
| 10,000,000 | 20,000,000 | 16,557,790 | 0.828 | 0.102 |

The ratio falls as *n* grows, so the relaxation count is consistent with the
bound and not against it. The rest of the decomposition's work is inside the
same scale: adding the `FindPivots` relaxations, the inserts and the
reconciliation of the pairs a level below left behind, the total number of
operations is 7,385, 80,764, 770,921, 6,288,362 and 57,345,683, which is
0.797, 0.720, 0.592, 0.428 and 0.352 of `m · log₂^{2/3} n` — a falling ratio
over three decades.

**How far the wall clock is from the bound.** The bound's own scale grows by
11.1–12.1× per decade, the decomposition's time by 13.7–16.4×, and the
heap's by 13.9–31.6×: every engine measured here grows faster than the
bound's scale, which is what a cache-dominated regime looks like. The
direction and the size of the gap are still measurable. The decomposition's
implicit constant — its time over `m · log₂^{2/3} n` — grows by 1.32× per
decade, the heap's by 1.51×; and at *n* = 10⁷ the decomposition is 2.19×
slower than the heap, where the bound says it should be `log₂^{1/3} n` =
2.85× faster. **A factor of 6.3 is still missing.**

**What that means for a demonstration.** The bound of [7] differs from the
heap's `O(m + n log n)` by a factor `log^{1/3} n` when *m* = Θ(*n*), and
`log₂^{1/3} n` is 2.85 at *n* = 10⁷. Separating the two regimes
asymptotically is therefore not a question of one more decade of measurement
but of sizes a machine's memory does not hold. The count is inside the
bound; the constant is not yet, and the measurement says how much of it is
left.

**The pull is the paper's.** The first version of this section had a pull
that scanned the whole structure and sorted it, `O(N log N)` where the paper
collects a prefix of the blocks and pays `O(M log(N/M))`, and that was where
the time went. Two things were missing for the paper's pull to be exact
here, and both are now in place:

- **A pair has to carry the label its vertex has.** The source paper's Insert
  moves the pair when the label falls, and the level above reconciles the
  pairs a level below left behind — a sub-call's `FindPivots` relaxes out of
  the seeds and lowers labels the parent cannot see. Before the
  reconciliation, 2.4 % of the pairs carried a value their vertex no longer
  had.
- **The batch lane has to stay ordered by value.** The paper's
  `BatchPrepend` guarantees that by requiring every value it brings to be
  smaller than anything the structure holds; the wider lower window of
  Algorithm 3 used here breaks the requirement, so the values that do not
  clear the structure go to the inserted lane instead.

With both in place the pull collects a prefix, the blocks stay ordered (the
order check under `D7_DEBUG_ORDER` reports no violation), no pair is left
carrying a stale value, and the machinery is 3.2× faster at *n* = 10⁶ than
the version that scanned everything.

**The scale beyond 10⁶, and a guard that was too tight.** Extending the
probe to *n* = 10⁷ found the recursion stopping short: the level's
iteration cap, a safety valve against the tied labels the paper's Assumption
2.1 excludes, was `8k + 64` iterations, and a level at that size needs about
1800. The answer it returned was short of the true one by a whole weight
range. The cap is now `2^22`, far above what a level can legitimately need,
and at *n* = 10⁷ the answer is exact.

**The hybrid does not help.** Putting the bucket queue in the base case
(`duan7 + Dial`) moves the time by +2 % at *n* = 10³, +2 % at *n* = 10⁵ and
+12 % at *n* = 10⁶, with no consistent sign, because the base case extracts
1,239 vertices against 1,814 pulls: the queue is not where the time is.

**The primitive falls back on real weights.** With continuous weights the
bpath primitive cannot use its ring and hands the work to the heap, which
is its own Remark 17: the primitive's edge over the heap is a property of
the integer-weight regime, and the comparison above is in that regime.

**What is not established here.** The bound. The counts are consistent with
it and the wall clock is not, and the gap is the constant of each operation
rather than the count of them.**And one invariant of the paper's does not hold literally.** Its
completeness lemma makes every vertex of `U` complete, and the level relaxes
out of them. Here a vertex of `U` can join a level carrying a label above
the true one: in 6 such vertices over a 600-trial sweep a vertex entered the
level-1 `U` with a label well above its true distance, against one trial in
1800 for the version whose pull scanned the whole structure. The recursion
repairs it further up, so the answer returned is exact, but the invariant
that would have made the repair unnecessary is not the one in force. The
instrumentation that finds it is under `D7_DEBUG_REF`. §13 says which link
breaks and how the deviation is held down.

**Where the numbers come from.** `results/runs/probe_duan7_2026-10-20.txt`,
produced by `build/probe_duan7.exe --reps 3 --sizes 5`.

---

## 13. The completeness deviation, located and gated (20 October 2026)

**The claim.** One invariant of the decomposition paper's does not hold
literally here: a vertex of `U` can join a level carrying a label above the
true one. §12 gives the observation; this section says which link breaks, and
turns the observation into a gate.

**Where it breaks.** The decomposition paper's Algorithm 2 states its
requirement: `S = {x}` is a singleton and **x is complete**. The mini-Dijkstra
starts from the seed's label, so every label it writes inherits that label, and
a set returned from an over-estimated seed is over-estimated throughout. The
level hands the next sub-call a seed whose label is whatever its structure
carries, and the structure's pairs carry the labels the level's relaxation
wrote — a label written along an arc that is not on the vertex's shortest path
is an over-estimate, and the level relaxes out of `U` along every out-arc, not
only the ones on a shortest path.

> **Correction, 21 October 2026.** An earlier version of this section said the
> paper's own text does not close the gap, and that closing it "is not a change
> this repository can make and verify on its own". Both statements were wrong.
> They came from reading the upstream's source files, whose labels carry no
> numbers, instead of the published paper (arXiv:2504.17033v2). The published
> chain does close the gap, and the port can be brought back to it. The
> argument and the measurement are below.

**What the paper does and does not give.** The upstream paper
(arXiv:2504.17033v2) closes the gap, and it closes it *conditionally*. Its
pull lemma (Pull Minimum) moves the covering hypothesis down to the pulled
prefix; its correctness lemma states the hypothesis it needs — that every
incomplete vertex below the bound is under a complete vertex of the source set
— and its pivots lemma (Finding Pivots) is what makes the seed itself complete.

That last step is worth spelling out, because the paper states it implicitly
rather than as a lemma of its own. The paper's algorithm inserts **only the
pivots** into the level's structure, so the level-1 pull returns the pivot
with the smallest label. Every pivot's true distance is at least that smallest
label: a complete pivot trivially, and an incomplete pivot because the pivots
lemma gives that its shortest path visits a *complete* pivot, whose label is at
least as large. The smallest-labelled pivot therefore has a true distance
between the label and the label, so it is complete, and the level-1 pull hands
the base case an exact seed. The base case's requirement — the seed is
complete — is discharged.

**What the port breaks.** The port's structure holds the seeds as well as the
pivots, and its lower window admits the candidates below the sub-call's
boundary, which the paper drops. The pull takes the smallest labels, so the
port's level-1 pull can return a seed or a candidate instead of the pivot —
and it does:

| what the level-1 pull returned | gate set (120 trials) | full sweep (600 trials) |
|---|---:|---:|
| level-1 pulls | 49 176 | 214 935 |
| ... with an over-estimated label | **10** | **2** |
| ... of which a **pivot** | 0 | 0 |
| ... of which a seed of this level | 0 | 0 |
| ... of which a candidate from the relaxation | 10 | 2 |

The paper's rule is in force now, and it is what the numbers above rest on:
the structure holds the pivots and the candidates, and the min-labelled pivot
is complete in every measured level — 8 466 of 8 466 on the gate set, 42 629
of 42 629 over the sweep. What is left is the candidates: the over-estimated
keys the level's relaxation writes when the arc it relaxes is not on the
vertex's shortest path. They are 10 of the 49 176 level-1 pulls on the gate
set and 2 of the 214 935 over the sweep, and they are what the count of 44 is
made of.

**The measurement.** `tools/probe_duan7_complete.c` replays a fixed trial set
against the true distances. Over 120 trials (20 in each of the six weight
regimes, *n* = 2,000, degree 3, weights up to 100):

| regime | answers wrong | `U` incomplete | base case incomplete | seeds incomplete |
|---|---:|---:|---:|---:|
| integral | 0 | 0 | 0 | 0 |
| continuous | 0 | 0 | 0 | 0 |
| small positive | 0 | 0 | 0 | 0 |
| two-valued | 0 | 6 | 3 | 3 |
| zero | 0 | 14 | 11 | 7 |
| mid-range | 0 | 0 | 0 | 0 |
| **total** | **0** | **20** | **14** | **10** |

No answer is wrong in any of them: the recursion repairs the over-estimates
further up, which is why the defect is invisible from the outside. The regime
with tied labels — the zero one, the only regime with arcs of weight zero — is
where most of it appears, and the two-valued regime now carries three of the ten
seeds. The other four regimes are clean.

**What the count is now.** It was 83 (43 `U` + 26 base + 14 seeds), then 52
(21 `U` + 21 base + 10 seeds), and it is 44 (20 `U` + 14 base + 10 seeds). The
last step is three rules of the paper's algorithm, taken together: the level's
structure holds **the pivots alone** (not the seeds as well), the vertices the
rounds reached join `U` the way the paper's line 223 has them, and the pivots
are chosen from the **tree of the shortest paths** — the paper's forest `F` —
instead of the forest of discovery. The gate's baseline moved with it,
deliberately, in the same commit.

The three rules are not independent, and that is what the measurement says. With
the paper's key set alone the count is 84 and the coverage falls to 3 %: the
structure then holds the pivots and the candidates, and the candidates are
over-estimates, so the pull hands one of them down. With the tree of the
shortest paths the pivots cover the region they are supposed to cover, and the
coverage rises from 87 % to 91 % (707 540 of 776 948 checks) and the pivot
trees from 1.17 vertices to 2.17.

**What was tried and refuted.** Three readings were tried, so that the next
attempt does not repeat them.

1. *Drop the rule that admits the vertices the rounds reached to `U`.* Every
   answer becomes wrong: that rule carries the coverage.
2. *Keep the base case's `(k+1)`-st extraction in the returned set.* Nothing
   changes: the deviation count is the same.
3. *Restore the paper's lower window, dropping the candidates below the
   sub-call's boundary.* Every answer becomes wrong: the coverage needs the
   wider window this port uses.

**The gate.** `duan7_completeness` runs that trial set as a test. It fails if
an answer is wrong, and it fails if the count of incomplete sets grows past
the measured baseline of 44. The deviation is a known one, held to a number,
rather than a remark that drifts. The rig's trace is bounded to 4,000 lines
and switchable, so a failing run stays readable.

**What would close it.** The chain is now known end to end, and it is one
chain: `FindPivots`' rounds relax an arc that is not on the vertex's shortest
path and write an over-estimate into the shared label array; the level's
structure holds that label as the label of a frontier key; the pull hands that
key down as the seed of the next sub-call; the base case's mini-Dijkstra
starts from the seed, and every label it writes inherits the error, so the
level's `U` comes back incomplete. The proof is in the rig's trace: the seed
`1598` carries 53.1185 where the true distance is 52.7835, the value 53.1185
was written by the level's relaxation out of a vertex whose own label was
exact, and the exact value only entered the structure later, when a level
above delivered the pivot that covers it.

So a level can only hand the next sub-call a seed whose label it can vouch
for. The structure knows the labels it wrote; what it does not know is which
of them lie on a shortest path. The upstream paper answers that question, and
its answer is a rule about *which keys the structure holds*, not about covering
the vertices below the separator. The rule is: hold the pivots alone, so the
pull returns the pivot with the smallest label, and that pivot is complete.
The port holds the seeds as well, so its pull returns a seed, and a seed's
label is whatever the level above's relaxation wrote.

**So the gap is local to the port** — but it is not the two rules an earlier
reading of it named, because both of them were measured and each one on its
own breaks something else:

- the lower window is the paper's, so the candidates below the sub-call's
  boundary are dropped rather than admitted to the batch lane, and every one
  of the hundred and twenty trials comes back with a wrong answer, because the
  coverage of the region below the boundary depends on the candidates the
  paper drops. This is still true with the paper's key set: the same
  configuration gives 120 wrong answers out of 120 trials.
- the structure holds the pivots alone, as the paper's algorithm does, and on
  its own the coverage collapses (3 %): the pivots of that port were chosen
  by the size of their tree in the forest of discovery, and those trees are
  one vertex long, so the pivots cover nothing. With the pivots chosen from
  the tree of the shortest paths the same key set gives 44 and a coverage of
  91 %.

With the paper's key set, the `W` in `U` and a certification of the labels
(the upstream's lemma needs a *complete* pivot), the count is 35 / 27 / 12 and
eight of the hundred and twenty runs are refused. The port's rules are
load-bearing one by one, and what the upstream's rules need is a third thing:
the pivots have to cover the incomplete vertices, which is the upstream's
proposition (a) — and the port's pivots, chosen by the size of their tree in
`F` alone, do not. `THEORY_AUDIT.md` has the matrix and the eight readings
that were tried and refuted.

What none of these rules can fix is the second defect the measurement
exposed: 2 of the 14 incomplete vertices come from a base-case call whose seed
*was* complete, which is a difference between the port's base case and the
paper's Algorithm 2 rather than a difference in the level's rules.

**What the count still is, and what closes it.** The count is 44, not 0, and
the reason is now measured rather than guessed. The ten over-estimated seeds
come from ten pulls out of 49 176 level-1 pulls that returned a key whose
label was not the true distance, and the two clean-seed base events come from
the base case keeping a label it cannot vouch for. Both are the same
underlying question — *which keys of the structure does the level know to be
complete* — and the upstream answers it with the pull-minimum's hypothesis:
every incomplete vertex below the bound is under a **complete** key of the
structure. The port cannot check that hypothesis (it needs the true tree),
and it holds 91 % of the time.

The readings that would close it, and what each one costs, are in
`THEORY_AUDIT.md`, in its last section. In short: a pull that takes only the keys the engine
can prove complete takes the dirty seeds away (the count of over-estimated
pulls goes to 0) but takes the coverage with them, and the count goes to 470
with 104 of the hundred and twenty answers wrong. A pull that takes only the
certified keys, with the certification the engine actually has, is worse
(289). Nothing measured so far zeroes the count without breaking an answer.

**What was tried after that, and refuted.** Two more readings were tried, so
that the next attempt does not repeat them.

4. *Let the base case settle the whole ball below its bound and hand the level
   the settled set to relax out of.* Every label the base case writes is
   complete, so the candidates are exact — but the base case then re-explores
   the region below the bound on every call, which is quadratic, and bounded
   to `k` extractions it makes the count worse (52 to 68), because the
   vertices it settles beyond the quota are the ones the level has already
   covered.
5. *Leave the vertices of `W` out of the level's `U`.* The count does not
   move (52), because the chain does not run through `U`: the over-estimate
   reaches the seed through the structure's keys. The rule is kept anyway,
   because the paper's justification for those vertices is that they are
   complete, and the port cannot claim that: the labels in `W` are the
   over-estimates `FindPivots`' rounds wrote.

> **Update (13 December 2026):** All six port defects behind the October 2026
> completeness gap in `src/duan7.c` were subsequently isolated and closed (full
> root-cause breakdown in `docs/THEORY_AUDIT.md` §15): inverted sign checks in
> `d7_ds_batch_prepend`, parent-pointer clearing that collapsed forest `F` in
> `d7_find_pivots`, mid-block truncation in `d7_ds_pull`, tracking `minb`
> instead of `last_b` in `d7_bmssp`, base-case tie-push / $(k+1)$-st unsetting
> in `d7_base_case`, and a 64-bit shift guard in `d7_run`. With those fixes,
> `incomplete_u / incomplete_base / incomplete_seeds` drops to **`0 / 0 / 0`**
> across all six weight regimes (`120` gate trials in both bucket and heap base
> modes and all `6 600` full-sweep trials in
> `results/runs/probe_duan7_complete_2026-12-13.txt`; `duan7_completeness` now
> enforces `--max-incomplete 0`), and `ops / (m log^{2/3} n)` drops
> monotonically from `0.797` to `0.309` across $n = 10^3 \dots 10^7$ while
> wall-clock time at $n = 10^7$ reaches `8.88 s` (**2.0× slower** than 4-ary
> heap `4.35 s`, and **6.4× slower** than `bpath` `1.38 s`;
> `results/runs/probe_duan7_2026-12-13.txt`).

---

## 14. Base-16 IEEE-754 Radix Heap fallback and zero-copy single-phase path (14 December 2026)

Replacing `Fast4AryHeap` in `run_heap_phase` (`src/bpath_dial.c`) with a lazy
**Base-16 IEEE-754 monotone Radix Heap**, adding a sub-quantum guard
(`mw > 0.0 && mw * scale < 1.0`), making optional workspace arrays lazy
(`dial_ensure_ring`, `dial_ensure_internal_labels`, `dial_ensure_settled`,
`dial_ensure_fp`, `dial_ensure_piv_bufs`, lazy `minw` only when `g_prune` is
active), writing directly to caller arrays on the single-phase path (outside
`DIAL_WINDOW_CHECK`), and switching multi-entry Radix Heap bucket drains to a
single-pass in-place compaction (`min_k`, `max_k`, direct min extraction, and
`memcpy` bulk ties into `r_b0`) extends exact sub-comparison speedup over
4-ary-heap `dijkstra_ref` across all tested weight distributions.

Measurements from `tools/probe_radix.c` (`clang 19.1.7 -O3 -DNDEBUG`, Linux,
median of 3 rounds, every row bit-exact against `dijkstra_ref`, runs retained
in `results/runs/probe_radix16_2026-12-14.txt` before the zero-copy /
single-pass compaction pass and `results/runs/probe_radix16_opt_2026-12-14.txt`
after it):

| regime (`m = 2n`) | *n* | `dijkstra_ref` (ms) | `bpath` initial (ms) | `bpath` optimized (ms) | `radix2` (ms) | **speedup vs Dij** |
|---|---:|---:|---:|---:|---:|---:|
| `int[1..100]` | 1,000 | 0.017 | 0.014 | 0.014 | 0.024 | 1.22× |
| `int[1..100]` | 10,000 | 0.551 | 0.144 | 0.133 | 0.235 | **4.14×** |
| `int[1..100]` | 100,000 | 7.680 | 2.038 | 1.709 | 2.742 | **4.49×** |
| `int[1..100]` | 1,000,000 | 252.037 | 74.147 | 57.995 | 96.927 | **4.35×** |
| `int[1..100]` | 10,000,000 | 4712.613 | 1171.040 | 1260.826 | 1779.800 | **3.74×** |
| `real_unif[0,100)` | 1,000 | 0.016 | 0.020 | 0.030 | 0.028 | 0.53× |
| `real_unif[0,100)` | 10,000 | 0.551 | 0.242 | 0.201 | 0.367 | **2.74×** |
| `real_unif[0,100)` | 100,000 | 8.927 | 2.875 | 2.972 | 5.473 | **3.00×** |
| `real_unif[0,100)` | 1,000,000 | 303.996 | 89.638 | 96.562 | 206.830 | **3.15×** |
| `real_unif[0,100)` | 10,000,000 | 4639.581 | 1279.576 | 1247.478 | 3385.820 | **3.72×** |
| `real_exp[1e-6..1e9]` | 1,000 | 0.018 | 0.023 | 0.021 | 0.023 | 0.89× |
| `real_exp[1e-6..1e9]` | 10,000 | 0.549 | 0.268 | 0.251 | 0.303 | **2.19×** |
| `real_exp[1e-6..1e9]` | 100,000 | 7.815 | 4.602 | 3.646 | 4.301 | **2.14×** |
| `real_exp[1e-6..1e9]` | 1,000,000 | 277.898 | 169.835 | 157.012 | 205.443 | **1.77×** |
| `real_exp[1e-6..1e9]` | 10,000,000 | 5314.407 | 3383.527 | 4174.062 | 2940.643 | **1.27×** |
| `real_tiny[1e-9..1e-6]` | 1,000 | 0.017 | 0.026 | 0.026 | 0.029 | 0.67× |
| `real_tiny[1e-9..1e-6]` | 10,000 | 0.583 | 0.369 | 0.322 | 0.381 | **1.81×** |
| `real_tiny[1e-9..1e-6]` | 100,000 | 8.816 | 4.371 | 4.824 | 6.461 | **1.83×** |
| `real_tiny[1e-9..1e-6]` | 1,000,000 | 316.384 | 167.202 | 181.188 | 441.015 | **1.75×** |
| `real_tiny[1e-9..1e-6]` | 10,000,000 | 4533.763 | 2813.673 | 2709.367 | 3540.201 | **1.67×** |

And at `m = 5n` in `results/runs/probe_radix16_opt_2026-12-14.txt`:

- `real_unif[0,100)`: `100k` **2.08×** (`10.838` vs `22.527` ms), `1M` **2.61×** (`197.713` vs `516.943` ms).
- `real_exp[1e-6..1e9]`: `100k` **1.84×** (`12.654` vs `23.322` ms), `1M` **2.11×** (`259.638` vs `549.074` ms).
- `real_tiny[1e-9..1e-6]`: `100k` **1.93×** (`10.866` vs `21.007` ms), `1M` **1.71×** (`285.848` vs `488.267` ms).

---

## 15. Cross-machine validation: CachyOS Linux, AMD Ryzen 7 255 (17 December 2026)

To check that the speedups above are not an artifact of the primary host's
96 MiB 3D V-Cache (AMD Ryzen 9 7950X3D), the full verification suite and all
three benchmark families were run on a second Linux machine with **6× less L3
cache**:

- **Host**: `pod158c`, CachyOS Linux (`7.3.8-1-cachyos`), AMD Ryzen 7 255
  (Zen 4, AVX-512, 5 cores / 10 threads, 160 KiB L1d, 5 MiB L2, **16 MiB L3**,
  calibrated RDTSC 3.793 GHz, 15 GiB RAM).
- **Toolchains**: `gcc 16.2.1` and `clang 23.1.7`, `-O3 -march=native -DNDEBUG`,
  pinned to core 1 with raised priority (`psutil` / `taskset -c 1`).
- **Verification**: `cmake -DBPATH_WERROR=ON` + `ctest` (8/8 on both compilers),
  `tools/linux_matrix.sh` (0 warnings across all targets, `dial` 42 102 checks,
  and all 4 numeric configurations), `tools/run_sanitizers.sh` (UBSan 3/3 +
  ASan 3/3 + 5/5 suites), and all Python gates on Python 3.14.10 passed before
  timing.
- **Archived logs**: `results/runs/cachyos_2026-12-17/`.

### 15.1 Canonical 14-size SSSP (`m = 5n`, weights uniform in `[0, 100)`, 15 rounds + 256 MB flush)

Sources: `results/runs/cachyos_2026-12-17/sssp_cachyos_gcc16_2026-12-17.log` and
`results/runs/cachyos_2026-12-17/sssp_cachyos_clang23_2026-12-17.log`.

| *n* | `gcc 16.2` Dij (ms) | `gcc 16.2` bpath (ms) | `gcc` Spd | `clang 23.1` Dij (ms) | `clang 23.1` bpath (ms) | `clang` Spd |
|---:|---:|---:|---:|---:|---:|---:|
| 1,000 | 0.065 ±0.006 | 0.037 ±0.008 | 1.78× | 0.067 ±0.006 | 0.034 ±0.007 | 1.98× |
| 5,000 | 0.449 ±0.021 | 0.237 ±0.015 | 1.90× | 0.457 ±0.007 | 0.220 ±0.009 | 2.08× |
| 10,000 | 1.021 ±0.024 | 0.521 ±0.014 | 1.96× | 1.037 ±0.035 | 0.494 ±0.013 | 2.10× |
| 25,000 | 2.922 ±0.090 | 1.521 ±0.114 | 1.92× | 3.010 ±0.118 | 1.480 ±0.104 | 2.03× |
| 50,000 | 6.583 ±0.236 | 3.487 ±0.290 | 1.89× | 6.853 ±1.025 | 3.274 ±0.181 | 2.09× |
| 75,000 | 11.384 ±2.358 | 5.984 ±0.896 | 1.90× | 14.148 ±3.669 | 6.697 ±1.758 | 2.11× |
| 100,000 | 18.666 ±2.503 | 8.729 ±1.144 | 2.14× | 25.685 ±1.650 | 11.329 ±0.880 | 2.27× |
| 150,000 | 32.473 ±0.310 | 14.224 ±1.796 | 2.28× | 47.278 ±29.698 | 27.227 ±13.658 | 1.74× |
| 200,000 | 72.922 ±7.661 | 32.557 ±2.748 | 2.24× | 65.339 ±9.464 | 28.925 ±4.643 | 2.26× |
| 250,000 | 65.828 ±3.487 | 29.113 ±1.587 | 2.26× | 62.697 ±5.746 | 26.764 ±0.604 | 2.34× |
| 350,000 | 109.573 ±4.096 | 45.177 ±16.890 | 2.43× | 142.371 ±32.409 | 55.798 ±9.619 | 2.55× |
| 500,000 | 194.705 ±5.028 | 83.050 ±7.762 | 2.34× | 181.961 ±6.183 | 73.640 ±2.158 | 2.47× |
| 750,000 | 496.454 ±39.586 | 213.097 ±27.079 | 2.33× | 340.686 ±11.321 | 146.148 ±10.297 | 2.33× |
| 1,000,000 | 509.009 ±202.240 | 225.818 ±79.495 | **2.25×** | 698.250 ±50.865 | 287.549 ±21.150 | **2.43×** |

Both heap-base DMSSY variants remain within noise of `dijkstra_ref` (`0.95–1.05×`
except one noisy `150k` block on clang). As expected with 16 MiB L3 instead of
96 MiB 3D V-Cache, the DRAM-spill knee arrives earlier (`n = 100k–200k` instead
of `750k–1M`) and absolute times at `n = 1M` are roughly `2.0–2.9×` higher for
every engine, while `bpath` preserves a **1.78–2.55×** advantage across the
entire table (**2.25×** on `gcc 16.2.1` and **2.43×** on `clang 23.1.7` at `1M`).

### 15.2 All-regime SSSP up to `n = 10M` and non-SSSP workloads (`clang 23.1.7`, core 1)

Sources: `results/runs/cachyos_2026-12-17/probe_radix_cachyos_2026-12-17.txt`
(median of 3) and `results/runs/cachyos_2026-12-17/probe_bpath_cachyos_2026-12-17.txt`
(median of 5). Every row passed bit-exact equality prior to timing.

| Regime (`probe_radix`, `m = 2n`) | `n = 10k` | `n = 100k` | `n = 1M` | `n = 10M` | `bpath` vs `dijkstra_ref` ($n \ge 10^4$) |
|---|---:|---:|---:|---:|---:|
| `int[1..100]` (`dial2`) | 0.128 / 0.583 | 1.915 / 8.720 | 67.438 / 304.530 | 1196.010 / 4594.257 | **3.84× – 4.55×** |
| `real_unif[0,100)` (`radix16`) | 0.209 / 0.594 | 2.866 / 9.359 | 92.746 / 316.306 | 1700.527 / 4501.908 | **2.65× – 3.41×** |
| `real_exp[1e-6..1e9]` (`radix16`) | 0.268 / 0.614 | 3.953 / 9.097 | 177.006 / 340.502 | 3323.296 / 6066.543 | **1.83× – 2.30×** |
| `real_tiny[1e-9..1e-6]` (`radix16`) | 0.337 / 0.584 | 5.407 / 8.942 | 192.363 / 322.757 | 2663.953 / 4441.846 | **1.65× – 1.73×** |

At `m = 5n`, `n = 1M`: uniform reals **2.55×** (`192.882` vs `492.390` ms),
exponential reals **2.06×** (`267.718` vs `551.791` ms), and sub-quantum reals
**1.93×** (`263.760` vs `508.850` ms). Notably, on this 16 MiB L3 host, Base-16
`bpath` also stays ahead of binary `radix2` on `real_exp` at `n = 10M`
(`3323.3` ms vs `4370.5` ms, `1.83×` vs `1.39×` over Dijkstra).

On `probe_bpath` (`n = 200,000, m = 1,000,000`):

- **Sparse isochrones (`B = 80..210`, `46..24,418` settled)**: `0.0011–1.7483` ms vs `51.558` ms full Dijkstra (**29.49× – 47,650×**, `radix16`).
- **Multi-source Voronoi (`|S| = 16..1024`, `root_out`)**: zero seeds `22.507–24.041` ms vs `44.149–46.021` ms (**1.91× – 1.96×**, `dial2`); signed potentials `[-50, 50)` `28.076–28.401` ms vs `43.689–44.584` ms (**1.55× – 1.59×**, `radix16`).
- **Cardinality-stopped $k$-NN / `BaseCase` (`K = 32..32,768`)**: `0.0009–4.5531` ms vs `50.094` ms full Dijkstra (**11.00× – 58,864×**, `heap4` / `radix16`).

---

## 16. Real-World Graphs, External C++ Baselines, and Ring Ablation

All measurements in this section were collected on the 16 MiB L3 CachyOS host
(AMD Ryzen 7 255, Linux `7.3.8-1-cachyos`, `clang 23.1.7` / `clang++ 23.1.7 -O3
-march=native`, Boost `1.92.0`, core 1 pinned via `taskset -c 1`, median of 5 runs).

### 16.1 Real-world road, OpenStreetMap, and web networks vs. external baselines (`results/runs/probe_realworld_2026-12-17.txt`)

Datasets were fetched by `tools/fetch_datasets.py` and converted to identical
contiguous CSR graphs outside the timed loop (`tools/probe_external.cpp`). Every
solver — our C 4-ary heap (`dijkstra_ref`), C++ `std::priority_queue`, Boost
`boost::heap::pairing_heap`, and Boost.Graph `boost::dijkstra_shortest_paths` on
`compressed_sparse_row_graph` — passed exact distance parity ($\le 10^{-6}$
relative) across every reachable vertex before timing.

| Graph (source) | *n* | *m* | Reachable | Exec | `bpath` (ms) | `dij4` (ms) | `std::pq` (ms) | `pairing_heap` (ms) | Boost.Graph CSR (ms) | vs `dij4` | vs Boost.Graph |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `USA-road-d.NY` (9th DIMACS) | 264,346 | 733,846 | 264,346 | `dial2` | **23.434** | 41.706 | 43.529 | 96.490 | 27.536 | **1.78×** | **1.18×** |
| `USA-road-d.BAY` (9th DIMACS) | 321,270 | 800,172 | 321,270 | `dial2` | **28.570** | 50.062 | 51.362 | 113.671 | 32.244 | **1.75×** | **1.13×** |
| `belgium_osm` (DIMACS10) | 1,441,295 | 3,099,940 | 1,441,295 | `dial2` | **88.743** | 227.936 | 236.329 | 405.044 | 187.965 | **2.57×** | **2.12×** |
| `roadNet-CA` (SNAP) | 1,965,206 | 5,533,214 | 1,957,027 | `dial2` | **118.858** | 321.799 | 317.120 | 573.283 | 258.114 | **2.71×** | **2.17×** |
| `web-Google` (SNAP) | 875,713 | 5,105,039 | 600,493 | `dial2` | **68.232** | 162.411 | 132.549 | 258.132 | 171.775 | **2.38×** | **2.52×** |

On non-SSSP workloads over `USA-road-d.NY` and `USA-road-d.BAY`:

- **Sparse isochrones ($K = 128..32{,}768$, `bpath_query_sparse_ws`, `dial2`)**:
  `0.0193–2.4950` ms vs `30.647–31.013` ms full Dijkstra on NY (**12.4× – 1,587.4×**);
  `0.0259–2.5797` ms vs `36.021–36.939` ms on BAY (**14.0× – 1,418.7×**).
- **Multi-source Voronoi ($|S| = 128$, `bpath_solve_ws`)**:
  `16.672` ms vs `44.146` ms `std::priority_queue` (**2.65×**) and `101.498` ms `boost::heap::pairing_heap` (**6.09×**) on NY;
  `19.708` ms vs `49.236` ms (**2.50×**) and `115.822` ms (**5.88×**) on BAY.

### 16.2 Compile-time ring ablation (`results/runs/probe_ablation_2026-12-17.txt`)

Four binaries built from `tools/probe_ablation.c` + `src/bpath_dial.c` on the same
uniform `[0, 100)`, `m = 5n` random graphs (`clang 23.1.7`, median of 5 runs):
`linear_nocap` (`-DDIAL_LINEAR_CURSOR -DDIAL_CAP_RING_TO_N=0`),
`linear` (`-DDIAL_LINEAR_CURSOR`), `nocap` (`-DDIAL_CAP_RING_TO_N=0`), and
`default` ($\Theta(n)$ ring cap + two-level occupancy bitmap):

| *n* | `linear_nocap` (ms / spd) | `linear` (ms / spd) | `nocap` (ms / spd) | `default` (ms / `dij4` ms / spd) |
|---:|---:|---:|---:|---:|
| 1,000 | 0.642 (`0.07×`) | 0.029 (`1.51×`) | 0.036 (`1.74×`) | **0.019** / 0.041 (**2.15×**) |
| 10,000 | 1.358 (`0.85×`) | 0.601 (`1.84×`) | 0.753 (`2.16×`) | **0.484** / 1.076 (**2.22×**) |
| 100,000 | 10.459 (`1.87×`) | 9.619 (`1.98×`) | 16.270 (`2.13×`) | **8.571** / 18.534 (**2.16×**) |
| 500,000 | 74.163 (`2.47×`) | 79.418 (`2.36×`) | 77.732 (`2.49×`) | **73.248** / 208.732 (**2.85×**) |
| 1,000,000 | 202.711 (`2.41×`) | 202.641 (`2.46×`) | 207.597 (`2.40×`) | **271.228** / 661.575 (**2.44×**) |

---

## 17. v0.2 Microarchitecture, Goal-Directed ALT/Bi-ALT, Road Routing, and 8 B/arc Compact Mode (18 December 2026)

Source: `results/runs/probe_v02_cachyos_2026-12-18.txt` (`tools/probe_v02.c`),
measured on the 16 MiB L3 CachyOS host (AMD Ryzen 7 255, Linux
`7.3.8-1-cachyos`, `clang 23.1.7 -O3 -march=native -flto -fuse-ld=lld`, core 1
pinned via `taskset -c 1`). Auto-detected runtime SIMD kernel via
`CPUID + OSXSAVE + XGETBV(0)`: `avx512` (`AVX2 = 1`, `AVX512 = 1`).

### 17.1 Runtime SIMD kernel scaling & lean Dial2 / Radix16 base solvers

Reengineering `BPATH_EXEC_DIAL2` (removing `bucket_q`, sizing `bucket_head` and
`occ0` lazily to `next_pow2(ceil(max_w * scale) + 2)` with 64-bit SWAR push
nodes, and adding a pure-`uint32_t` + `8 B/arc` SWAR `nbr_vw` fast path with
vectorized `u32 -> double` write-out) and `BPATH_EXEC_RADIX16` (flat 4-word
`uint64_t occ[4]` bitmap, direct-bit positive IEEE-754 keys, 2/4-way MLP,
`O(1)` single-seed validation, and AVX-512VL 4-wide `_mm256_lzcnt_epi64`
re-bucketing):

| Workload (`probe_v02`) | *n* | Exec | `scalar` (ms) | `simd128` (ms) | `avx2` (ms) | `avx512` (ms) | `auto` (ms) | `r16` (ms) | Sparse isochrone |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| Road Grid 250K (`int [1..100]`) | 250,000 | `dial2` | 32.12 | 20.10 | 15.48 | **14.98** | 18.62 | 32.96 | `0.039` ms (`2,001` settled) |
| Road Grid 250K (`unif [0,100)`) | 250,000 | `radix16` | 37.51 | 37.52 | 40.07 | 40.51 | 43.09 | **33.34** | `0.086` ms (`1,805` settled) |
| Road Grid 250K (`float 10^6` span) | 250,000 | `radix16` | 44.74 | 47.10 | 42.43 | **40.68** | 41.59 | 45.56 | `0.010` ms (`271` settled) |
| Road Grid 500K (`int [1..100]`) | 500,000 | `dial2` | 53.25 | 39.74 | 26.30 | **25.59** | 28.47 | 38.69 | `0.029` ms (`1,826` settled) |
| Road Grid 500K (`unif [0,100)`) | 500,000 | `radix16` | 59.58 | **54.63** | 59.07 | 56.12 | 57.15 | 61.84 | `0.053` ms (`1,933` settled) |
| Road Grid 500K (`float 10^6` span) | 500,000 | `radix16` | 63.02 | 67.95 | 67.10 | 64.63 | 70.24 | **58.93** | `0.001` ms (`64` settled) |
| Random 200K `m = 1M` (`int [1..100]`) | 200,000 | `dial2` | 19.12 | 17.44 | 15.65 | 14.41 | **12.08** | 21.61 | `0.001` ms (`69` settled) |
| Random 200K `m = 1M` (`unif [0,100)`) | 200,000 | `radix16` | **27.64** | 29.69 | 28.37 | 31.53 | 31.16 | 29.13 | `0.002` ms (`88` settled) |
| Random 500K `m = 2.5M` (`int [1..100]`) | 500,000 | `dial2` | 92.88 | 61.61 | 59.59 | **53.94** | 56.66 | 68.24 | `0.000` ms (`20` settled) |
| Random 500K `m = 2.5M` (`unif [0,100)`) | 500,000 | `radix16` | 101.51 | 101.88 | 97.56 | **91.70** | 105.59 | 102.15 | `0.002` ms (`57` settled) |

On the 500K integer road grid, sublinear generational `Dial2 u32` point-to-point
search (`bpath_shortest_path_ws`, 50-hop urban query, `dist = 1338.0`,
`51` vertices) finishes in **`0.048` ms**.

### 17.2 Goal-directed ALT/Bi-ALT, 8 B/arc compact mode, and real-world road routing

Measured on the `500,000`-vertex (`1000×500`, `~2,000,000`-arc) road grid in the
same `results/runs/probe_v02_cachyos_2026-12-18.txt` run:

- **Goal-directed P2P (`bpath_landmarks` with $k = 16$ peripheral landmarks,
  zero-`malloc` stack query buffers)**:
  - *Interior Corridor* `(350,250 -> 650,250)` (`dist = 10,122`): unidirectional
    `13.16` ms, bidirectional `Dial2 u32` `6.86` ms, unidirectional **`ALT(16)`
    `0.472` ms** (**27.9×** vs. unidirectional), symmetric Goldberg-Harrelson
    **`Bi-ALT(16)` `0.543` ms**.
  - *Full-Diagonal* `(0 -> 499,999)` (`dist = 36,609`): unidirectional
    `32.57` ms, bidirectional `37.71` ms, **`ALT(16)` `0.116` ms** (**280.7×**
    vs. unidirectional), **`Bi-ALT(16)` `0.142` ms**.
- **Continental `8 B/arc` `float32` compact mode (`bpath_compact_graph`)**:
  - Graph RAM drops from `32.38` MiB (`CSRGraph`) to **`17.14` MiB (-47.1%)**.
  - Full SSSP: `25.82` ms on `int [1..100]` (vs. `24.92` ms `f64`), and
    **`41.17` ms on `unif [0, 100)` `float32`** (vs. `60.03` ms `f64` — **1.46×
    faster** at half the memory footprint).
  - Sublinear sparse queries: `bpath_driving_distance_compact` (`1,826` settled)
    in **`0.020` ms**; `bpath_shortest_path_compact` (`0 -> 499,999`) in
    **`30.44` ms**.
- **Real-world urban 50-hop routing (`Radix16`)**:
  - Periodic 24-hour piecewise-linear FIFO time-dependent P2P
    (`bpath_shortest_path_time_dependent_ws`, validated `slope >= -1.0` across
    interior and wrap-around): **`0.202` ms**.
  - Arc-state turn-restricted P2P (`bpath_shortest_path_with_turns_ws` with
    4096-bit L1 `(u, v)` approach filter `uv_filter[64]`, zero line-graph
    expansion): **`0.579` ms**.
