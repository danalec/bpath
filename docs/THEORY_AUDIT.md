# Which lemmas have to change

An audit of the DMSSY theory as the port uses it, against the paper it ports
(arXiv:2504.17033v2). Every claim below is either quoted from the paper's
sources or measured by the rig; the historical October 2026 baseline is in
`results/runs/probe_duan7_complete_2026-10-21.txt`, and the post-fix resolution
and 0-incomplete measurements are in `§15` below, backed by
`results/runs/probe_duan7_complete_2026-12-13.txt` and
`results/runs/probe_duan7_2026-12-13.txt`.

> **Update (13 December 2026):** Six concrete port defects in `src/duan7.c`
> were identified and closed (see `§15`). With those fixes, the upstream's
> own rules work cleanly: `incomplete_u / incomplete_base / incomplete_seeds`
> drops to `0 / 0 / 0` across all six weight regimes (`120` gate trials in
> both bucket and heap base modes, and all `6 600` trials of the full sweep),
> and wall-clock time at $n = 10^7$ drops from `254.5 s` (`73.6×` heap) to
> `8.88 s` (`2.0×` heap).

**The answer, up front: none of the upstream's lemmas.** The upstream's theory
is not missing a proof. It proves the seed's completeness, conditionally, and
the condition is one the port breaks. What has to change is two rules of the
port's own Algorithm 3, and seven sentences in the port's own paper.

The previous version of this file said the opposite — that the paper never
proves the seed a sub-call receives is complete. That was wrong, and it was
wrong because it was read from the source files' labels instead of from the
published paper's numbering. Section 1 is the correction, with the proof.

## 0. The upstream's chain, with its real numbering

The numbering below is the published v2's. The source files carry labels, not
numbers; the numbers come from the order the results appear in the PDF
(`build/tmp_paper/upstream_v2.pdf`, 17 pages).

| Published | Source | What it says |
|---|---|---|
| **Assumption 2.1** | `preliminary.tex:26` | all paths have different lengths. Used for two things: `Pred[v]` keeps a tree structure, and equal labels get an order. The order is the tuple `⟨l, α, v_α, …, v_1⟩` (`preliminary.tex:49`) |
| **Lemma 3.1** | `main_result.tex:35` | Bounded Multi-Source Shortest Path: the sub-routine's contract and its time |
| **Lemma 3.2** | `rebundle.tex:35` | Finding Pivots: every expected vertex is either complete and in `W`, or its shortest path visits a complete pivot |
| **Lemma 3.3** | `data_structure.tex:2` | the data structure: `Insert`, `Batch Prepend`, `Pull` |
| **Remark 3.4** | `main_result.tex:229` | the relaxation condition is `≤`, not `<`, so an edge relaxed below can be reused above |
| **Remark 3.5** | `main_result.tex:233` | the amortised time of the insertions |
| **Lemma 3.6** | `main_result.tex:336` | Pull Minimum: the hypothesis moves down to the pulled prefix |
| **Lemma 3.7** | `main_result.tex:369` | the correctness of Algorithm 3 |
| **Remark 3.8** | `main_result.tex:450` | the `U_i` are disjoint and complete |
| **Lemma 3.9** | `main_result.tex:457` | the size constraint: `|U| ≤ 4k·2^{lt}` |
| **Lemma 3.10** | `main_result.tex:472` | make progress: `min_{x∈D} d(x) ≥ B_{i-1}` |
| **Lemma 3.11** | `main_result.tex:488` | the pivot size |
| **Lemma 3.12** | `main_result.tex:500` | the time complexity |

The chain is `Lemma 3.2 → Lemma 3.3 → Lemma 3.6 → Lemma 3.7 → Remark 3.8 →
Lemmas 3.9–3.12`. The port cites `Assumption 2.1` (`src/duan7.c:64`),
`Lemma 3.2` (`src/duan7.c:211`), `Lemma 3.3` (`src/duan7.c:27`), `Lemma 3.6`
(`src/duan7.c:184`, `:1203`) and `Lemma 3.7` (`src/duan7.c:43`); it never
mentions `Lemma 3.1`, `Remark 3.4`, `Remark 3.5`, `Remark 3.8`, `Lemma 3.9`,
`Lemma 3.10`, `Lemma 3.11` or `Lemma 3.12`.

## 1. The upstream proves the seed's completeness — conditionally

**Lemma 3.7's hypothesis** (`main_result.tex:371`): *"suppose that every
incomplete vertex `v` with `d(v) < B` is in `T(S*)`"* — `T(S*)` being the union
of the subtrees of the complete vertices of `S`.

**Lemma 3.6 (Pull Minimum)** (`main_result.tex:336`) moves that hypothesis down
to the pulled prefix: if every incomplete vertex below `B` is under a complete
vertex of `S`, and `S` is split into `X = {x : d̂(x) < 𝔅}` and `Y`, then every
incomplete vertex below `𝔅` is under a complete vertex of `X`. So the
recursive call's requirement 2 holds (`main_result.tex:413`).

**What is left is requirement 1 of the base case** (`main_result.tex:137`): the
seed `x` must be complete. At level 1 the pull returns `M = 2^{(l-1)t} = 1` key,
and Algorithm 3 initialises the structure with **the pivots alone**
(`main_result.tex:195`). So the returned key is the pivot with the smallest
label. Here is the paper's argument for that pivot being complete, which is
implicit in the `i = 1` case of Lemma 3.7's proof (`main_result.tex:410-411`):

> Let `p₀` be the pivot with the smallest label, `d̂(p₀) = B₀ = min_{p∈P} d̂(p)`.
> Every pivot's true distance is at least `B₀`. A complete pivot `p` has
> `d(p) = d̂(p) ≥ B₀`. An incomplete pivot `p` belongs to the expected set `Ǔ`,
> so Lemma 3.2's second alternative gives that its shortest path visits a
> complete pivot `q ∈ P`, whence `d(p) ≥ d(q) = d̂(q) ≥ B₀`. Therefore
> `d(p₀) ≥ B₀ = d̂(p₀) ≥ d(p₀)`, so `p₀` is complete.

So the level-1 seed is complete, the base case's mini-Dijkstra starts from an
exact label, and the upstream's induction closes. **The chain is not broken in
the paper. It is broken in the port.**

## 2. What the port breaks: two rules of Algorithm 3

Both are in the same function, `d7_bmssp` (`src/duan7.c:2127`).

1. **The structure holds the seeds as well as the pivots**
   (`src/duan7.c:2247-2248`). Upstream inserts only `x ∈ pivotP`
   (`main_result.tex:195`). The port's comment says the reason: *"With the
   seeds in the structure the pull's smallest is the smallest seed, and the
   smallest seed is exact."* The measurement says the premise is false: **349
   of the 932 bad level-1 pulls returned a seed**, and their labels were not
   exact.

2. **The lower window is the whole of `[…, B_i)`** (`src/duan7.c:2548`), so the
   candidates below the sub-call's boundary go to the batch lane and come back
   into the structure. Upstream's lower window is `[B_i, B'_i)` — strictly above
   the boundary — and the candidates below it are dropped
   (`main_result.tex:86-87`, `:214-217`). **537 of the 932 bad level-1 pulls
   returned a candidate of this kind.**

Both put a key in the structure that the paper does not put there before the
first pull, and the pull takes the smallest labels. Upstream's first pull at
level 1 therefore returns the min-labelled pivot, which §1 shows is complete.
The port's can return a seed or a candidate, and the measurement says it does.

## 3. The measurement

Two runs of the rig, both archived:

- `results/runs/probe_duan7_complete_2026-10-21.txt` — the gate's fixed set,
  `--per-regime 20` (120 trials), *n* = 2 000, degree 3, the bucket queue in the
  base case;
- `results/runs/probe_duan7_complete_6600_2026-10-21.txt` — the same rig at
  `--per-regime 1100` (6 600 trials), which is the size the paper's claim rests
  on and the run that backs it: **0 wrong answers, 0 refused, 0 engine
  failures**.

The counters are new: `src/duan7.c:2270` measures the min-labelled pivot's
completeness at every level, `src/duan7.c:2423` classifies every pulled key,
`src/duan7.c:2436` isolates the level-1 pull — the one that decides the base
case's seed.

| Measurement | gate set (120 trials) | full sweep (6 600 trials) |
|---|---:|---:|
| levels measured | 1 607 | 89 005 |
| **min-labelled pivot carried an over-estimate** | **0** | **11** (all in the zero-weight regime) |
| keys pulled | 522 058 | 28 703 703 |
| pulled keys carrying an over-estimate | 2 907 (0.56 %) | 159 054 (0.55 %) — pivot 62, seed 455, candidate 158 537 |
| level-1 pulls (each hands a key to the base case) | 224 103 | 12 320 527 |
| **level-1 pulls that handed over an over-estimate** | **10** — pivot 0, seed 6, candidate 4 | **932** — pivot 46, seed 349, candidate 537 |
| incomplete `U` | 21 (all in the zero-weight regime) | 1 935 (1 781 in the zero-weight regime) |
| incomplete base-case sets | 21 — 16 from a call with an incomplete seed, **5 from a call with a complete seed** | 1 878 — 1 410 from a dirty seed, **468 from a complete seed** |
| incomplete seeds | 10 | 932 |

Three things follow, and they are the three parts of the answer.

**The upstream's guarantee is almost entirely available to the port.** The
min-labelled pivot carried an over-estimate in 11 of 89 005 measured levels —
0.012 %. The port's `FindPivots` is very nearly faithful to Lemma 3.2, and the
theorem the theory needs is very nearly true here. It is **not** true
unconditionally: 46 of the 932 bad level-1 pulls returned a pivot, all of them
in the zero-weight regime, the one regime where the total order of paths has
to break ties and Assumption 2.1 no longer holds. So route A is *necessary* and
removes about 95 % of the bad seeds, and it does not remove the rest on its
own: the residual needs the pivot set itself to be upstream's, in the tied-label
regime.

**The two rules of §2 are where the bulk of the deviation lives.** 349 of the
932 bad level-1 pulls returned a seed of this level and 537 returned a
candidate; only 46 returned a pivot. Restoring the paper's key set — the
pivots alone before the first pull, and the paper's lower window — takes the
886 away.

**The seed is not the whole story.** 468 of the 1 878 incomplete base-case
vertices came from a call whose seed was **complete**. Fixing the seed alone
does not zero the counter; there is a second defect in the base case, and it is
new to this audit. The base case's mini-Dijkstra extracts the `k+1` closest
vertices to the seed and returns all but the largest; a vertex whose shortest
path from `s` does not visit the seed gets the label `d(x) + dist(x,v)`, which
is an over-estimate of its true distance. The paper's base case has the same
shape (`main_result.tex:144-164`) and the same obligation, so this is where the
port and the paper have to be compared line by line, not where the port is
free.

## 4. Lemma by lemma

| # | Upstream | What it says | What the port does | Verdict |
|---|---|---|---|---|
| 1 | **Assumption 2.1** (`preliminary.tex:26`) | all paths have different lengths; used for the predecessor tree and for the order of equal labels | the port implements the paper's tuple order (`d7_cand_cmp`, `src/duan7.c:1551`) and its `O(1)` comparison, and the predecessor relation is a tree | **holds**, with two caveats: the port's *regimes* contain tied lengths, which the assumption excludes, and the paper uses the assumption for the tree property, which the port's paper never mentions |
| 2 | **Lemma 3.2** (Finding Pivots) (`rebundle.tex:35`) | every expected vertex is either complete and in `W`, or its shortest path visits a complete pivot | the rounds write over-estimates into the shared labels, so the first alternative is false for the `W` vertices | **must be restated for the port**: the first alternative has to become "the recursion lowered the label". The port cannot use the paper's justification for adding `W` to `U` (`main_result.tex:94-95`) |
| 3 | the tight forest `F` (`rebundle.tex:81-82`) | `F = {(u,v) ∈ E : u,v ∈ W, d̂(v) = d̂(u)+w(u,v)}`; the pivots are the seeds that root a tree of `≥ k` vertices in `F` | the port builds the predecessor forest (`ws->tpar`), which is `F` while the labels are unique | **holds as implemented**; measured: the consistent arcs that are not the predecessor arc are **0** at the traced levels |
| 4 | **Lemma 3.6** (Pull Minimum) (`main_result.tex:336`) | every incomplete `v` with `d(v) < 𝔅` is in `T(X*)`, where `X` is the pulled prefix | the port's structure holds a different key set (the seeds, the candidates below the boundary, the leftovers), so the prefix the pull returns is not the paper's | **must be restated for the port's structure**, or the structure must be brought back to the paper's key set. §1 shows the paper's version is available |
| 5 | **Algorithm 2**, requirement 1 (`main_result.tex:137`) | the seed `x` is complete | the port's level-1 pull returned a seed or a candidate 886 times out of 12 320 527, and a pivot 46 times | **violated, measured**; the paper's own argument (min-labelled pivot) says the seed should be a complete pivot, and the port's pivot set is upstream's in all but 11 of 89 005 levels |
| 6 | **Lemma 3.7**, proposition (b) (`main_result.tex:405`) | `Range(P,[B_{i-1},B)) = T(D_i,B) = T(D_i*,B)`: the incomplete keys add no coverage | the port's structure holds a different key set, so the equality has no counterpart | **must be restated for the port's structure**, or the structure must be brought back to the paper's key set |
| 7 | **Remark 3.8** (`U_i` disjoint) (`main_result.tex:450`) | the `U_i` are disjoint and complete | the port's batch lane puts the leftovers back, so a vertex can be returned twice | **must be restated**; the disjointness is what the amortisation (Remark 3.5) and the size lemmas use |
| 8 | **Lemma 3.10** (make progress) (`main_result.tex:472`) | before iteration `i`, `min_{x∈D} d(x) ≥ B_{i-1}` | the port's keys carry labels that can be over-estimates, so the minimum over the *true* distances can be below the boundary | **must be restated in terms of the labels**, with the consequence re-derived |
| 9 | **Lemma 3.9**, **3.11**, **3.12** (`main_result.tex:457`, `:488`, `:500`) | the size and time bounds | the port's `D` and its `U` differ, so the counts differ | **must be re-derived**, or the port must state that it claims none of them — it currently claims none: the published tables are base-case measurements |
| 10 | **Lemma 3.3** (the data structure) (`data_structure.tex:2`) | the pull returns the `M` smallest values and a separating bound | the port's block structure satisfies the contract; the deviation is in *which keys* the port puts in it | **holds**; the `Batch Prepend` precondition (every value smaller than everything in the structure) is the one the widened lower window breaks |

## 5. What the port's deviations cost

Each deviation was introduced because the paper's rule broke the port's
answers, and each one breaks a lemma:

- **The seeds in the structure** (the port's `FIX A`, `src/duan7.c:2247`). The
  paper inserts only the pivots (`main_result.tex:195`). The port adds the
  seeds so the pull's smallest is the smallest seed. It breaks #4 and #6 (the
  key set) and, measured, it is the source of 349 of the 932 bad level-1
  pulls.
- **The widened lower window** (the candidates below the boundary go to the
  batch lane instead of being dropped, `main_result.tex:87`). The paper's drop
  is unsound in the port because the accumulated `U` does not cover the region
  below the boundary — the accumulated `U` carries the over-estimates. It
  breaks #7 (the leftovers come back), #6, and it is the source of 537 of the
  932 bad level-1 pulls. The port's window is `src/duan7.c:2547`.
- **The leftovers in the batch lane** (`main_result.tex:220`). The port
  excludes the ones the sub-call covered (`d7_sub_u_has`). It breaks #7.

And the one the port removed, for the same reason:

- **The `W` vertices in `U`** (`main_result.tex:94`). The port leaves them out,
  because the paper's justification for them is that they are complete, and
  the port's `W` vertices carry the rounds' over-estimates. The count does not
  move (the chain does not run through `U`), but the coverage the paper
  attributes to them is gone, and the port's `U` is now only the union of the
  sub-calls' `U` — which is the paper's `∪U_i` and nothing else.

## 6. The port's own paper: the claims that must be restated

The port's paper (`paper/bpath.tex`) quotes three of the upstream's results —
`Assumption 2.1`, `Lemma 3.3` and `Lemma 3.7` — and never mentions the other
ten. The ones it quotes, it quotes as unconditional where upstream is
conditional. The source cites two more (`Lemma 3.2` and `Lemma 3.6`, at
`src/duan7.c:211` and `:184`), so the gap is between the paper and the code
as much as between the paper and the upstream.

| Upstream result | How the port's paper uses it | What it must say |
|---|---|---|
| **Lemma 3.7** (the correctness of Algorithm 3) | `bpath.tex:1583`: "Its Lemma~3.7 makes every vertex of $U$ complete, and the level relaxes out of them" — unconditional | upstream's Lemma 3.7 is **conditional**: *"suppose that every incomplete vertex $v$ with $d(v)<B$ is in $T(S^*)$"*. The port has to state the proviso, and to say that the port's `U` is therefore not covered by it. The port also has to cite the two upstream results the argument leans on — Lemma 3.2 for the pivots and Lemma 3.6 for the pull — instead of citing Lemma 3.7 alone |
| **Lemma 3.3** (the data structure) | `bpath.tex:1683-1684` states that the port's wider lower window breaks `BatchPrepend`'s precondition, and `:1685` then says "with both in place the pull is the paper's" | the second half is wrong as it stands: the port knowingly violates the precondition, so the pull-minimum and size-constraint consequences that lean on it do not apply. The port's pull is *in the shape of* upstream's, not upstream's |
| **Assumption 2.1** (unique path lengths) | `bpath.tex:1553-1555`: the implementation keeps the order "with the vertex count and the endpoint as the tie-breaks, so no assumption is made" | upstream's order is the tuple `⟨l, α, v_α, …, v_1⟩` — the **full reversed vertex sequence**, not the endpoint. The code implements upstream's rule and its `O(1)` comparison, so the prose under-describes what the code does. And upstream uses the assumption for a second purpose the port never mentions: keeping `Pred[v]` a **tree** |
| **Lemma 3.6** (Pull Minimum) | never cited | it is the result that makes the seed's completeness conditional on the pulled prefix, and it is the natural support for the port's own argument about the pull. Citing it also makes the port's deviation legible: the paper's hypothesis is a statement about the *key set*, which is exactly what the port changed |
| **Remark 3.8** (`U_i` disjointness) | never cited | the port's batch lane puts the leftovers back, so the `U_i` are not disjoint; the remark is what the amortisation and the size lemmas use |
| **Lemma 3.2** (Finding Pivots) and the tight forest `F` | never cited (the forest appears in `PERFORMANCE.md:1458-1462` and in the commit that introduced the predecessor forest) | the port now walks the predecessor forest, which *is* upstream's `F` while the labels are unique — measured, the consistent arcs that are not the predecessor's are **zero** at the traced levels. The paper should say which forest the pivots come from, and it should say that the min-labelled pivot is the key the pull returns — the argument §1 rests on — together with the measured caveat that in the tied-label regime the port's pivot set is upstream's in all but 11 of 89 005 levels |
| **Lemma 3.9** (the size of `U`) | never cited | the port's `U` is not the paper's `U` (the `W` vertices are left out), so the size bound has to be re-derived or disclaimed — the port currently claims none of the complexity results |

Two attributions also have to be fixed while the section is open:

- `bpath.tex:1762` attributes `rem:real` to upstream, but `rem:real` is the
  **port's own** remark (`bpath.tex:861-884`).
- `bpath.tex:1279-1282` and `bpath.tex:1542-1543` read as a contradiction:
  the composition's sampler commits nothing, and the decomposition's
  `FindPivots` commits. They are two different code paths
  (`src/dmmsy_opt.c`/`src/dmmsy_res.c` against `src/duan7.c`). The paper
  points from one to the other — "the machinery itself is implemented
  elsewhere in the tree" — but never says in one sentence that the sampler's
  shadow-label rounds and the decomposition's committed rounds are different
  code, so a reader has to infer it.

## 7. One deviation, seen twice

The port's completeness deviation and its data-structure deviation are the
same deviation read from two sides. The wider lower window admits the
candidates upstream drops; those candidates

1. break upstream's `Batch Prepend` precondition, because the batch lane then
   holds values that do not clear the structure, and
2. reach the level's `U` with labels that came from an arc that is not on the
   vertex's shortest path.

`bpath.tex:1627-1629` and `bpath.tex:1683-1684` state the two halves, in
two sections, without saying they are halves. The measurement says the chain
that produces the incomplete `U` starts at the *seed* — and the seed is a
candidate admitted by the same widened window, or a seed the port added to the
structure.

## 8. Three routes

**A. Paper-faithful.** Bring the structure's key set back to the paper's: the
pivots alone before the first pull (`main_result.tex:195`), and the paper's
lower window with the paper's drop (`main_result.tex:87`). §1 shows the
guarantee then holds, and §3 shows the paper's drop is what the port's own `U`
needs to be repaired before it can be restored. Measured, route A removes 886
of the 932 bad level-1 pulls — the ones that returned a seed or a candidate —
and leaves the 46 that returned a pivot, plus the base case's own defect:
468 of the 1 878 incomplete base-case vertices came from a call with a complete
seed, and that is a comparison between the port's `d7_base_case` and the
paper's Algorithm 2, line by line.

**B. Port-native.** Change the recursion's contract: a sub-call is only ever
made with a **certified** seed set, and the structure only ever holds
certified keys. The level's relaxation then does not feed the structure; the
frontier advances by the recursion's own certified sets. This is a different
algorithm from the paper's, with a different complexity profile, and the
port's paper would have to say so.

**C. Declare.** The port's paper states, lemma by lemma, which of the
upstream's results hold under the port's rules and which do not, and the
published claims say what they are. The gate keeps the deviation measured.

The measurements of §3 favour A over B: the property A needs is true in the
port in 88 994 of 89 005 measured levels, and B would replace a working rule
with a new contract.

## 9. What is left to measure

1. **The base case's own defect.** 468 of the 1 878 incomplete base-case
   vertices came from a call with a complete seed. The question is whether the
   port's `d7_base_case` extracts the same set the paper's Algorithm 2 does,
   and the answer decides whether route A can reach zero on its own.
2. **The tied-label regime.** 11 of the 89 005 levels had an over-estimated
   min-labelled pivot, all of them in the zero-weight regime, and 46 of the
   932 bad level-1 pulls returned a pivot. The question is where the port's
   pivot set stops being upstream's — the predecessor forest against the
   label-consistent forest `F`, or the tie-breaking of the total order — and
   that is the residual route A has to close.
3. **The paper's drop, restored.** With the lower window back to
   `[B_i, B'_i)`, the candidates below the boundary are dropped and the
   accumulated `U` no longer covers that region. The port's `U` has to cover
   it before the drop is sound; the gate says how far it is from doing so.
4. **The `W` vertices.** The port leaves them out of `U`; upstream puts them
   in (`main_result.tex:94`). Restoring that needs the `W` vertices to be
   complete, which is the claim the rounds' over-estimates deny.

The first is cheap: the counters are already in place.

## 10. What the three rules of the structure do, measured

The upstream's structure has three rules, and the port breaks all three. Each
is now a compile-time switch in `d7_bmssp`, so the A/B is a build flag and
not an argument:

| Switch | Upstream's rule | The port's rule |
|---|---|---|
| `D7_SEEDS_IN_STRUCTURE` | the structure holds the **pivots alone** (`main_result.tex:195`) | the seeds go in as well (`src/duan7.c:2247`) |
| `D7_W_IN_U` | the level's `U` includes the `W` vertices below the boundary (`main_result.tex:94`) | the `W` vertices are left out |
| `D7_PAPER_LOWER_WINDOW` | the lower window is `[B_i, B'_i)`, and the candidates below it are **dropped** (`main_result.tex:87`) | the lower window is the whole of `[…, B'_i)`, and the candidates below it go to the batch lane (`src/duan7.c:2547`) |

Measured over the gate's 120 trials (20 in each of the six weight regimes,
*n* = 2 000, degree 3, the bucket queue in the base case):

| key set | `W` in `U` | lower window | wrong | `U` / base / seeds incomplete |
|---|---|---|---:|---|
| port | no | port | 0 | **21 / 21 / 10** |
| port | yes | port | 0 | 21 / 21 / 10 |
| port | yes | upstream | **120** | 15 432 / 5 144 / 1 544 |
| upstream | no | port | 0 | **does not converge** |
| upstream | yes | port | 0 | 40 / 31 / 12 |
| upstream | yes | upstream | **120** | 15 432 / 5 144 / 1 544 |

Three things come out of it.

**The upstream's key set does not converge on its own.** With the pivots alone
in the structure, a level whose seeds have no pivot — the seeds' trees in `F`
are smaller than *k*, which is what the trace shows — has an empty structure.
Its sub-calls return nothing, and the level's loop then spins on the same keys
until the iteration cap fires. The trace of the stuck level: `LEVEL1 pivots=0
W=11 seeds=6`, and the six seeds each with `fsz=1`.

**The `W` vertices in `U` are what makes it converge, and they are upstream's
rule.** Upstream's Algorithm 3 ends with the `W` vertices below the boundary
going into `U`, and they are the level's answer in exactly the case above: the
pivots are the seeds that root a tree of *k* vertices in `F`, and when no seed
does, the vertices the rounds reached are the only complete ones the level
has. The port leaves them out, which is why the port needs the seeds in the
structure as a substitute.

**The upstream's drop breaks the coverage.** With the lower window back to
`[B_i, B'_i)`, every trial is wrong — the answers are short by a whole weight
range. The candidates the upstream drops are the ones the port's widened
window keeps, and the coverage of the region below the sub-call's boundary
depends on them. Upstream's justification is that the pivots cover those
vertices (its Lemma 3.2's second alternative); the port's pivots do not, and
that is the same missing link as above.

**So the blocker is one link, and it is upstream's proposition (a).** The
upstream's chain needs: every incomplete vertex below the bound is under a
*complete* pivot (`Lemma 3.2`); the pull-minimum's hypothesis then gives
requirement 2 for the recursive call (`Lemma 3.6`); and the base case's set is
complete even with an incomplete seed. The port's pivots are the seeds whose
predecessor-forest tree has *k* vertices, and measured, those trees are tiny
(`fsz=1` at the stuck level), so the port's pivots do not cover the incomplete
vertices, the hypothesis fails, the base case's requirement 2 fails, and the
base case returns a set with a vertex whose label is above the true one. The
trace shows the shape of it: the base case writes `nd = 86.906` for a vertex
whose true distance is `72.508`, because the arc it relaxed is not tight.

The next thing to measure is therefore narrow: **why are the port's trees in
`F` tiny where upstream's are not.** The candidates are the tie-breaking of
the total order (a candidate that ties the length loses to the shorter path,
so the arc is not written and the tree does not grow) and the predecessor
forest against the label-consistent forest `F` (the arc whose length is
consistent with the labels is in `F` even when the total order rejected the
write, and the port's forest does not have it). The port's own diagnostic
counts the consistent arcs that are not the predecessor's: zero at the traced
levels, which is why the audit above said the predecessor forest is `F`. That
count is the thing to re-measure over the whole trial set, not at one level.

**Measured over the whole trial set** (the counters are in the rig now, and the
log is in `results/runs/probe_duan7_complete_6600_2026-10-21.txt`):

| | gate set (120 trials) | full sweep (6 600 trials) |
|---|---:|---:|
| the forest's consistent arcs | 46 081 | 2 520 665 |
| … of which the predecessor's forest does not have | 333 (0.7 %) | 18 093 (0.7 %) |
| the rounds' candidates rejected on a tie of the length | 2 041 | 110 869 |

So the tie-breaking of the total order costs the port's forest 0.7 % of its
arcs, and the rounds reject a candidate that ties the length 110 869 times
over the sweep — each rejection is a place where the rounds stop propagating,
the seed's tree does not grow, and the seed does not become a pivot.

**And the tie is not the cause.** The base case already compares the lengths
and lets the order pick the path, and giving the rounds the same rule changes
nothing: 21 / 21 / 10 either way. The upstream's own relax condition — the
length and then the predecessor, with the hop count out of it
(`preliminary.tex:52`) — is *worse* (38 / 30 / 17), because the write then
happens more often and more over-estimated candidates enter the structure.
And the forest barely moves under it: the pivots chosen go from 4 920 to 4 925
and the reached set from 342 062 to 342 103. The tie-breaking of the total
order is not the lever, and the next thing to measure is not the tie-breaking.

**The port has pivots.** Over the gate's trial set the rounds choose 4 920
pivots and reach 342 062 vertices — so the reached set is not empty and the
pivots are not missing in general. That settles the other question: upstream's
proposition (a) — every incomplete vertex below the bound is under a
*complete* pivot — holds in all but a handful of levels, because the
hypothesis (b) that follows from it fails in only 10 of the 224 103 level-1
pulls. **The events are ten rare local failures, not a systematic failure of
the decomposition.**

**And the rare failure has a candidate mechanism.** The port's pivots are the
seeds whose tree in `F` holds *k* vertices, and the seeds' labels are
whatever the level above's pull handed down — and the level above's pull can
hand down an over-estimated candidate. Upstream's lemma needs a *complete*
pivot: its proof picks "the first vertex `y` in `S` on the shortest path to
`x` which was complete", and it is that completeness, not the size of the
tree, that makes the pivot cover. The port's pivot selection does not look at
completeness, so a pivot can be an over-estimate, and then the incomplete
vertices it should cover are under no complete key, the pull-minimum's
hypothesis fails, and the pull hands the base case an over-estimated key.
The upstream's pull-minimum says the pulled prefix contains a complete key —
at level 1 the prefix is one key, so the pulled key *is* that key — which is
the property the port loses exactly when a pivot is not complete.

So the next change is narrow and checkable: **the pivots have to be complete
seeds, and the port has to know which seeds are complete.** The port can
know it the way the upstream knows it: the pull's prefix contains a complete
key, and at level 1 the prefix is a single key.

**The certification is in the code now** (`ws->cert`, one byte per vertex: the
label is the true distance). It is monotone — a write only lowers a label, and
a write that lowers an exact label writes the exact distance again — so it is
only ever added: by the source, by the sub-call's set, and by the vertices a
sub-call relabelled. The flag `D7_CERTIFIED_PIVOTS` makes the pivot selection
use it, and `D7_W_IN_U` now filters the `W` vertices by it.

**And the certification on its own changes nothing**: 21 / 21 / 10 either way,
and the pivots are the same 4 920. The reason is now measured as well. The
port's seeds are already certified — the pivots are the same — and the bad
seeds are the *candidates*, the over-estimated pairs the level's relaxation
writes into the structure, and the pull prefers them because it takes the
smallest labels. The certification cannot fix a key that was never certified
in the first place.

**What the certification does fix is the shape of the fix.** With the
certification and the upstream's key set and the `W` in `U` (both upstream's
rules), the count falls to 35 / 27 / 12 and the clean-seed events fall from 5
to 3 — but seven runs are *refused*, the iteration cap firing: with the
upstream's key set a level whose seeds have no pivot has an empty structure,
and the `W` in `U` cannot answer it either, because the `W` vertices that are
below the boundary are certified only if the recursion covered them.

So the certification and the two upstream rules are one change and they need
the third: **the pivots have to exist**. The port chooses them by the size of
the tree in `F` alone, and the trees are tiny (`fsz=1` at the stuck level).
Upstream's lemma needs a *complete* pivot, and its proof says where the
complete pivot comes from: "the first vertex `y` in `S` on the shortest path
to `x` which was complete", and then "the tree rooted at `y` contains at least
`k` vertices" — the path from `y` to `x` is a chain of *tight* arcs, and the
tight arcs are in `F` even when the write that would have recorded them was
rejected. The port's forest is the *predecessor* forest, which has the arc
only when the write happened, and the write does not happen when the label is
already good — which is the whole covered region.

That is the next measurement, and it is a small one: the distribution of the
seeds' tree sizes in `F`, built from the label-consistent arcs rather than
from the predecessor's, against the size the pivot needs.

**And that measurement is now done, and the answer is that the trees cannot
grow.** The port's forest is the predecessor's, and the predecessor's forest
has an arc only where the write happened. The write does not happen where the
label is already the true distance — the candidate is the true distance too,
so it ties, and the order rejects the tie. The region the recursion already
covered is exactly that region, and it is most of the graph by the time a
level runs. So the forest is the chain of the improvements the rounds made,
and the chains are one vertex long.

Two flags test that reading, and both fail:

| flag | what it does | pivots | events |
|---|---|---:|---|
| — | the port's rules | 4 920 | **21 / 21 / 10** |
| `D7_ROUNDS_TIE_PROPAGATES` | a tie reaches the vertex, the way the base case already does it | 4 923 | 21 / 21 / 10 |
| `D7_ROUNDS_TIE_FOREST` | and the tie's arc goes into the forest, the upstream's `F` | 4 992 | 276 / 179 / 97 |

The reach grows (342 062 → 342 256) and the pivots barely move, and the
events get worse. So the trees are not held back by the tie, and the pivot
count is not what the coverage needs.

What the numbers say instead: the reached set is 342 062 vertices over the
trial set and the forest has 46 081 arcs, and the rounds make about 4.6 writes
per call. The rounds write so little because the labels are already good —
the recursion has fixed nearly everything. The upstream's lemma gets the
`k` vertices of a pivot's tree from the path to `x`, a path of tight arcs,
and the tight arcs into the covered region are the ones the write rejected;
the two flags above put them back, and the trees still do not grow, because
the seeds' *tight* out-arcs are few: a seed reaches a covered vertex only
through a tight arc, and there are about two thousand of those over the whole
trial set.

So the pivot argument of the upstream's lemma is not where the port's
deviation lives. The port's `F` is the upstream's `F` to within 0.7 % of its
arcs, the port's tie-breaking is the upstream's, and the port's pivots are
upstream's pivots. What is left is the two ends of the chain: the pull
hands down a key whose label is an over-estimate (10 of the 224 103 level-1
pulls), and the base case writes over-estimates of its own (`86.906` where
the truth is `72.508`). Both are the requirement 2 of the base case — every
incomplete vertex below the boundary is under the seed — failing, and the
pull-minimum's hypothesis that would make it hold is the upstream's
proposition (b): the incomplete keys in the structure add no coverage.

**One more deviation of the same shape, found in the `W` rule.** The paper's
line 94 puts the `W` vertices in `U` when their label is below `B`, the bound
the level was *called* with. The port used the boundary the level *returns*,
which is the smallest sub-call boundary and so much smaller than the level's
own bound: the `W` vertices below it are almost none, and the rule that
gives a level without pivots an answer never fires. Restoring the paper's
condition (`D7_W_IN_U_INPUT_BOUND`) makes the level's `U` hold every `W`
vertex below the level's own bound, the level's quota is reached at once and
the runs are refused: the rule as the paper writes it does not fit the port's
structure, which is what the deviation was patching.

**Proposition (b) is the one to measure next**, and it is the last link: at
the pull, for every incomplete vertex below the bound, is it under a
*certified* key of the structure? The rig has the true distances and the
true tree; the port has the structure's keys and the certification. That
measurement says whether the port's structure violates (b) in the ten failing
pulls, and by how much.

**It is measured now, and it is the whole story.** The rig hands the
reference's predecessors to the engine, and at every pull the engine asks, for
every vertex below the level's bound whose label is not the true distance,
whether one of its ancestors in the true tree is a key the structure still
holds and the level can vouch for. That is the upstream's proposition (b),
measured:

| | vertices checked | under a certified key | not under one |
|---|---:|---:|---:|
| every pull | 642 095 | 559 106 (87.1 %) | 82 989 (12.9 %) |

**And the pull-minimum's conclusion, measured at the same pulls:** the pulled
prefix holds a complete key in 227 605 of 237 938 pulls (95.7 %), and
whenever it does, the first key — the one the base case starts from — is that
complete key. Where the conclusion fails, 7 825 pulls had a certified key in
the structure and the candidates undercut it, and 2 508 pulls had no certified
key at all.

(The first reading of this measurement said 94 % where the pull handed over a
certified key and 8 % where it did not. It was made after the pull took the
prefix out of the structure, so it missed the very key that covers the
vertices; the table above is the corrected one, measured before the pull.)

**The coverage and the seed's certification are the same property**, and they
are the same loop: a pull that hands over an uncertified key gives the sub-call a
seed whose error makes the recursion cover less, the less-covered region is
the region the pull-minimum's hypothesis is about, and the hypothesis is what
the pull's certification rests on. The loop is self-perpetuating, which is
exactly what the certified pull shows: it makes the count worse (87 / 106 /
96, the events from a dirty seed going from 16 to 100) because the
certification is inherited from the recursion's set, and the recursion's set
is incomplete wherever the loop has already been.

**The upstream breaks the loop from the top, and the port does not.** The
upstream's induction is top-down: the source's completeness gives the top
level's hypothesis, the top level's pull-minimum gives the next level's
hypothesis, and so on down to the base case, whose requirement 2 then makes
its set complete. The port's pull does not implement the pull-minimum's
conclusion — it takes the `M` smallest keys — so the loop is never broken, and
the certification can only inherit it.

Two things follow, and they are the plan:

1. **The pull has to implement the pull-minimum's conclusion**: the pulled
   prefix has to hold a key that covers the incomplete vertices below the
   boundary. The port cannot compute the coverage (that needs the true tree),
   so its version is the certification — and the certification has to be
   *sound*, which means it has to come from the cover, not from the set the
   recursion returned: a vertex the recursion covered is complete whether or
   not the recursion returned it, and the port cannot tell the two apart.
2. **The pivots have to cover the incomplete vertices** — the upstream's
   proposition (a) — and the port's pivots cover 6 % of them, because their
   trees in `F` are tiny: the rounds reach almost nothing (4.6 writes per
   call) because the labels are already good, and the tight arcs into the
   covered region — the ones the write rejected — are not in the port's
   predecessor forest. The flag `D7_ROUNDS_TIE_FOREST` puts them back and the
   pivots grow (4 920 to 4 992), but the count gets worse, because the tie's
   arc changes the hop count without changing the label, and the port's
   structure is ordered by (length, hop count, predecessor) while the
   upstream's is ordered by the value. The two changes belong together: the
   blocks ordered by the value, as the upstream's are, and the tight arcs in
   the forest.

What is left, in order of what the measurements point at:

1. **The pull-minimum's conclusion, and a sound certification.** The
   certification must come from the cover, not from the returned set.
2. **The pivots' coverage (proposition (a))** — the forest must have the
   tight arcs, and the structure must be ordered the way the upstream's is,
   so that the hop count of a label can change.
3. **The base case writes over-estimates** — the trace shows it writing
   `86.906` for a vertex whose true distance is `72.508`, along an arc that is
   not tight. Upstream's base case has the same shape, and upstream's
   correctness comes from requirement 2, which fails in the port for the
   reason in 1.
4. **The base case returns vertices that are not under the seed.** It returns
   the *k+1* closest vertices to the seed, and the closest ones are not
   necessarily the ones whose shortest path visits the seed. Upstream's
   requirement 2 says the incomplete ones below the boundary are under the
   seed; the 5 events from a complete seed are the ones where it does not
   hold.

They are the same chain, and the first is the head of it.

## 12. The trees in `F`, measured

The audit's plan was to rebuild the forest over the upstream's `F` — the arcs
whose length is consistent with the labels — because the predecessor's forest
drops the tight arcs into the region the recursion already covered. The rig
now measures the trees themselves: the size of each seed's tree in `F`,
against the `k` the pivot needs (`k = 4` for the rig's graphs).

| | value |
|---|---:|
| seeds examined | 297 539 |
| **mean tree size** | **1.17** |
| largest tree | 35 |
| seeds with a tree of at least `k` vertices | 4 384 (1.5 %) |
| pivots chosen | 4 920 |

**The port's pivots are the upstream's pivots.** The seeds whose tree holds
`k` vertices are the ones that lie on shortest paths: the rounds relax out of
the reached set, and a seed's tight out-arc is the arc to a vertex whose
shortest path visits the seed, so the tree under it is the seed's subtree in
the shortest path tree, truncated at `k` arcs. That is the upstream's lemma's
own construction, and the port implements it.

**And the upstream's `F`, built directly, changes nothing.** The flag
`D7_F_FOREST` computes each vertex's parent as the consistent arc the total
order prefers, rather than the predecessor the last write left behind. The
pivots go from 4 920 to 4 987, the mean tree size stays at 1.17, the events
stay at 21 / 21 / 10, and the coverage stays at 87 %. The predecessor's
forest and the upstream's `F` agree on 99.3 % of their arcs, and the trees are
the chains of the improvements the rounds made — the rounds write about 4.6
times per call, because the labels are already good and a candidate only
improves a label on a tight arc.

**So the pivot argument is not the gap**, and the audit's plan was wrong about
that. What the measurement leaves is the coverage, and the coverage is the
proposition (b) of §11: 87 % of the incomplete vertices below the bound are
under a certified key of the structure, and 13 % are not. The
13 % that are not are the ones the recursion did not
cover, and they are the ones the upstream's first alternative of its pivot
lemma is for: *complete and in `W`*. The port's `W` in `U` rule is where they
would come from — and the certification filter on that rule excludes exactly
them, because the port cannot tell a `W` vertex the recursion covered from a
`W` vertex the rounds happened to write. The port's rule for the `W` in `U`
also uses the boundary the level returns, where the paper's uses the bound the
level was called with, so the `W` vertices it admits are almost none.

That is the next change, and it is the last one: **the `W` vertices the
upstream's lemma calls complete have to get into the level's `U`, and the port
has to be able to tell which ones those are.**

## 13. The pull-minimum's conclusion, measured

The upstream's pull-minimum's conclusion is that the pulled prefix holds a
**complete** key: its hypothesis — every incomplete vertex below the bound is
under a complete key of the structure — is what makes it true, and the
conclusion is what the base case's requirement 2 rests on. The rig now asks
it at every pull, and asks why it fails when it fails.

| | value |
|---|---:|
| pulls | 237 938 |
| **the prefix holds a complete key** | **227 605 (95.7 %)** |
| … and the first key is that complete key | 227 605 (95.7 %) |
| the conclusion fails, and the structure holds **no** certified key | 2 508 |
| the conclusion fails, and the candidates **undercut** the certified key | 7 825 |

**Three quarters of the failures are the undercutting.** The pull takes the
smallest labels, and a candidate carries an over-estimate — a label that is
small enough to sit below the certified key even though it is not the true
distance. The upstream's hypothesis (b) is exactly what prevents this: the
covering vertex `u` is complete, so `d̂(u) = d(u) ≤ d(v) ≤ d̂(v)` for the
vertices it covers, and the complete key is therefore never larger than the
candidate that undercuts it. The port's structure violates (b) in 4.3 % of
the pulls, and in those the candidate wins.

**And the pull cannot be made to prefer the complete key.** The upstream's
conclusion holds for the `M` smallest keys because the hypothesis makes the
complete key one of them. The port could take the smallest certified key
instead — and then the separator's contract breaks: the separator has to be
above every pulled label, and the complete key is larger than the `M` keys
the pull took, so there is no separator left. That is why the certified pull
(`D7_CERTIFIED_PULL`) makes the levels spin and the runs get refused: the
sub-call's budget collapses onto the seed's own distance and the level advances
one vertex per round.

So the port cannot buy the conclusion with a different pull. It has to make
the structure satisfy the hypothesis, and the hypothesis is the coverage — the
same 95.7 % / 4.3 % that the coverage measurement of §11 already showed, and
the same loop: where the coverage fails, the pull hands down an uncertified
key, and the seed's error makes the recursion cover less.

**The one thing that is not the loop is the 2 508 pulls where the structure
holds no certified key at all.** The certification reaches the source, the
recursion's set and the vertices a recursion relabelled; it does not reach the
vertices a recursion found already exact, and the port cannot tell the two
apart. That is the port's own gap, and it is the one place where the
certification can be completed without the loop: a vertex whose label a
recursion did not lower was already exact, and the port has no way of knowing
that.

## 11. What the whole chain comes down to

Three measurements, and they say the same thing.

**The events are exactly where the upstream's Assumption 2.1 fails.** The
assumption is that all the paths have different lengths, and the paper's own
comment on its forest says it out loud: "`F` is a directed forest under
Assumption 2.1" (`rebundle.tex:81`). The port's deviations all live where the
assumption breaks — the zero-weight regime, where the path lengths tie, and
the two-valued regime, where they tie too. The gate's baseline has its 21
events in the zero regime and none in the other five, and the two-valued
regime joins the list as soon as the key set is the upstream's. The port's
total order of paths and the hop count it keeps with every label are the
substitute for the assumption: they keep the algorithm running when the
assumption fails, and the price of the substitute is the completeness
deviation.

**The coverage measurement says the chain is a loop.** 87 % of the incomplete
vertices below the bound are under a certified key of the structure, and 13 %
are not. A pull that hands over an uncertified key gives
the sub-call a seed whose error makes the recursion cover less; the
less-covered region is the region the pull-minimum's hypothesis is about; the
hypothesis is what the pull's certification rests on. The loop is
self-perpetuating, and the certified pull makes it worse rather than better
for exactly that reason.

**And the upstream breaks the loop from the top, where the port does not.**
The upstream's induction is top-down: the source's completeness gives the
top level's hypothesis; the top level's pull-minimum gives the next level's
hypothesis; and so on down to the base case, whose requirement 2 then makes
its set complete. The port's pull does not implement the pull-minimum's
conclusion — it takes the `M` smallest keys — so the loop is never broken,
and the certification can only inherit it.

So the two changes that close it are the upstream's own, and they belong
together:

1. **The forest has to be the upstream's `F`** — the arcs whose length is
   consistent with the labels — and not the predecessor's. The tight arcs
   into the covered region are the ones the write rejected, and they are
   where the `k` vertices of a pivot's tree come from. The port's forest
   drops them, which is why its trees are one vertex long and its pivots
   cover 6 % of the incomplete vertices. The acyclicity that the hop count
   gives the predecessor's forest does not transfer to `F` in the regime
   where the assumption fails — a zero-weight cycle is a cycle — so `F` needs
   the tie broken by the total order, the way the port's forest already
   breaks it.
2. **The pull has to implement the pull-minimum's conclusion**: the pulled
   prefix has to hold a key that covers the incomplete vertices below the
   boundary. The port cannot compute the coverage — that needs the true tree
   — so its version is the certification, and the certification is sound
   exactly where the recursion's cover held, which the induction above
   restores from the top.

Neither is a patch, and neither is the port's current deviation. Together
they are the upstream's algorithm, with the total order of paths standing in
for the assumption the zero-weight regime breaks. Whether the port can carry
the upstream's `F` through that regime is the open question, and it is the
next thing to try.


## 14. The coverage hypothesis, and what closes it (21 October 2026)

**The question.** The chain that carries the over-estimate into `U` was
already known (§11): the rounds write an over-estimate, the structure holds
it, the pull hands it down, the base case's mini-Dijkstra starts from it and
every label it writes inherits the error. What was missing is *why the pull
ever hands down an over-estimated key*, and the answer is the upstream's own
hypothesis (b): **every incomplete vertex below the bound is under a complete
key of the structure.** The upstream's pull-minimum (Lemma 3.6) turns that
into the guarantee the base case needs — the pulled prefix holds a complete
key that covers the incomplete vertices below the separator — and that is
requirement 2 of Algorithm 2, which is what makes the base case's labels
exact.

**What the port measures.** The hypothesis is checked before every pull,
against the true tree: 707 540 of 776 948 checks are covered (91 %), and
5 309 pulls happen with no certified key in the structure at all. The pulls
that fail the hypothesis are the ten over-estimated seeds, and they carry 12
of the 14 base-case events; the other 2 come from a base-case call whose seed
was complete.

**The readings.** All of them on the gate's fixed set (120 trials), the count
as `U` / base / seeds, and "the oracle" is a diagnostic that is not a fix: it
is a pull that takes only the keys whose label the debug build can compare
with the true distance.

| reading | count | what it shows |
|---|---:|---|
| the port's rules (the baseline) | 21 / 21 / 10 | the chain, with the seeds in the structure |
| the paper's key set + the `W` in `U` + the tree of the shortest paths | **20 / 14 / 10** | the best measured; the coverage rises to 91 % |
| the tree of the shortest paths alone | 21 / 21 / 10 | the pivots do not matter while the seeds are in the structure |
| the paper's key set alone | 40 / 31 / 12 | the pivots of the forest of discovery cover nothing (3 %) |
| the paper's key set + the paper's lower window | 120 answers wrong | the coverage of the region below the boundary needs the wider window |
| a pull that takes only the certified keys | 87 / 106 / 96 | the certification the engine has is sparse, and taking farther keys costs the coverage |
| the same, with the pivots certified too | 78 / 88 / 77 | the certification is unsound: it marks the `U`s, which are incomplete in exactly the cases that matter |
| the oracle, on the port's rules | 157 / 86 / 0 | the dirty seeds go away when the pull never returns an over-estimate — and the clean-seed events triple, because the coverage falls to 72 % |
| the oracle, on the paper's rules | 104 answers wrong | the same, with the paper's key set: 330 / 140 / 0 |
| the length-only relax at the level | 39 / 30 / 19 | the paper's condition, on its own, writes more over-estimates into the shared array |
| the length-only relax at the base case | 191 / 124 / 66 | the same, and worse: the write is the upstream's, and it pollutes |
| the rounds relaxing a tied arc (the paper's `<=`) | 21 / 21 / 10 | no change: the tie is not where the over-estimates come from |

**What the readings say.** The two failures are the same failure. A pull that
never returns an over-estimated key removes the dirty seeds and no others,
because the coverage — the hypothesis the pull-minimum needs — is what the
base case's requirement 2 is, and taking a farther key is what breaks it. The
port cannot check the hypothesis: it needs the true tree, and the only
certification it has is the recursion's own word for it, which is exactly the
thing that is in doubt.

**A bug found on the way.** The forest's parent is a global array and it was
never cleared between the calls, so a vertex that joined the reached set
without a write kept a parent from an earlier call — a parent that is not in
this call's reached set, so the edge was dropped when the child lists were
built. The forest was the chains of the writes of every call, not the trees of
this one. The fix is to make the vertex a root of `F` when it joins the
reached set without a write, which is what the paper's forest says: `F` is the
set of the tight arcs, and a vertex whose label was not written in this call
has no tight arc here. With the tree of the shortest paths for the pivots,
the trees grew from 1.17 vertices to 2.17 and the coverage from 87 % to 91 %.


## 15. Resolution: the six port bugs closed (13 December 2026)

Re-examining `src/duan7.c` line by line against `arXiv:2504.17033v2` revealed
that the remaining incomplete sets (`20 / 14 / 10` in the gate; `1 935 / 1 878 / 932`
over 6 600 trials) and the rising `ops/scale` curve (`0.84 -> 1.46`) were caused
by six concrete implementation defects in the port, not by any gap in the
upstream lemmas or by tie-breaking under `Assumption 2.1`:

1. **Three inverted `d7_bound_cmp` comparisons in `d7_bmssp` (`src/duan7.c`)**:
   the helper `d7_bound_cmp(&bd, x)` returns `d7_key_cmp(x, bd->k)` (i.e., `<= 0`
   when the key `x` is smaller than or equal to the bound `bd`), yet
   `D7_PAPER_LOWER_WINDOW` (`nd >= sub.boundary`), `D7_PAPER_LEFTOVER`
   (`d[x] >= sub.boundary`), and the final `W`-in-`U` filter (`d[w] < bound`)
   had their signs backwards relative to `d7_bound_cmp` (`<= 0` instead of `>= 0`).
   That inversion is why enabling `D7_PAPER_LOWER_WINDOW` in `§14` previously
   broke every answer: it filtered *out* `[B_i, B'_i)` instead of keeping it.
2. **Destroyed forest `F` in `d7_find_pivots` (`D7_GLOBAL_TREE_PIVOTS`)**:
   an unconditional `ws->tpar[v] = NODE_MAX` inside `if (!ws->in_w[v])` cleared
   parent pointers even on first-touch additions, collapsing the forest `F` and
   forcing an $O(n)$-scan global-tree workaround (`D7_GLOBAL_TREE_PIVOTS = 1`).
   Replacing that with the tight predecessor forest over `W`
   (`ws->pr[v] == u && ws->a[v] == ws->a[u] + 1 && ws->d[v] == ws->d[u] + w`)
   built in $O(\sum_{u \in W} \deg^+(u))$ time (and setting `D7_GLOBAL_TREE_PIVOTS = 0`,
   with deduplicated root selection `ws->tpar[s] == NODE_MAX && ws->fsz[s] >= k`)
   restores Lemma 3.2 directly.
3. **Mid-block truncation in `d7_ds_pull` (`Lemma 3.3`)**: the inner element
   loop stopped early (`&& taken < want`) in the middle of a block instead of
   returning complete blocks, breaking block boundaries and separator ordering.
   Whole blocks are now collected with dynamic `scratch` growth.
4. **Wrong returned boundary in `d7_bmssp` (`Algorithm 3`, line 26)**: the loop
   tracked `minb` (the minimum of sub-call boundaries) instead of `last_b` (the
   final iteration's `B'_i`, returning `\min\{B'_q, B\}` on early exit or `B`
   when the data structure drains).
5. **Base-case relaxation and `D7BQ` queue mechanics (`d7_base_case`, `D7BQ`)**:
   base-case relaxation needed `d7_cand_cmp(...) <= 0` so equal-length ties in
   the path total order still push, in-place filtering of `U` to keys strictly
   below the $(k+1)$-st extraction while unsetting `settled[top.v] = 0`, and
   `D7BQ` needed `slot[]` + `dirty[]` unlinking on re-push with `(hop_a[v], v)`
   tie-breaking.
6. **Shift UB guard in `d7_run`**: guarded `(uint64_t)1 << ((uint64_t)l * p.t)`
   with `(uint64_t)l * p.t < 63`.

### Post-fix completeness (`results/runs/probe_duan7_complete_2026-12-13.txt`)

With the paper's own rules active (`D7_SEEDS_IN_STRUCTURE = 0`,
`D7_PAPER_LOWER_WINDOW = 1`, `D7_PAPER_LEFTOVER = 1`, `D7_W_IN_U = 1`,
`D7_W_IN_U_INPUT_BOUND = 0`, `D7_GLOBAL_TREE_PIVOTS = 0`):

| Measurement | Gate set (`120` trials, bucket & heap) | Full sweep (`6 600` trials, bucket) |
|---|---:|---:|
| `wrong` / `refused` / `engine_failures` | `0 / 0 / 0` | `0 / 0 / 0` |
| **`incomplete_u` / `incomplete_base` / `incomplete_seeds`** | **`0 / 0 / 0`** | **`0 / 0 / 0`** |
| `min_pivot` / `min_pivot_over` | `1 559 / 0` | `87 210 / 0` |
| `level1_pulls` / `level1_over` | `17 209 / 0` | `964 675 / 0` |
| `incomplete_from_clean_seed` / `_dirty_seed` | `0 / 0` | `0 / 0` |

Every regime — including `zero` (`1 100` trials, `387 785` level-1 pulls) and
`two-valued` (`1 100` trials, `241 066` level-1 pulls) — now reports zero
incomplete sets and zero over-estimated min-pivots or level-1 pulls. The
`duan7_completeness` test baseline in `CMakeLists.txt` and default
`--max-incomplete` in `tools/probe_duan7_complete.c` are now `0`.

### Post-fix scaling (`results/runs/probe_duan7_2026-12-13.txt`)

Constant-degree graphs (`m = 2n`), integer weights, `clang 19.1.7 -O3 -DNDEBUG`
(Linux), median of 3 rounds:

| $n$ | `duan7` (ms) | `duan7+dial` (ms) | `bpath` (ms) | `dijkstra` (ms) | `duan7/dijkstra` | `relax_scans/(m log^{2/3} n)` | `ops` | `ops/scale` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^3$ | `0.146` | `0.097` | `0.015` | `0.021` | `7.0×` | `0.361` | `7 378` | `0.797` |
| $10^4$ | `1.809` | `1.912` | `0.157` | `0.566` | `3.2×` | `0.229` | `65 808` | `0.587` |
| $10^5$ | `25.842` | `26.366` | `2.192` | `8.262` | `3.1×` | `0.153` | `562 367` | `0.432` |
| $10^6$ | `591.579` | `596.044` | `74.283` | `285.286` | `2.1×` | `0.119` | `5 197 996` | `0.354` |
| $10^7$ | `8876.965` | `9738.542` | `1384.759` | `4353.146` | `2.0×` | `0.101` | `50 377 817` | `0.309` |

Every operation count falls inside the $m \log^{2/3} n$ scale across four
decades (`ops/scale` drops monotonically from `0.797` to `0.309`), and
`duan7` at $n = 10^7$ sped up by `28.7×` on wall clock (from `254.5 s` /
`73.6×` heap to `8.88 s` / `2.0×` heap), still slower than both the 4-ary heap
(`2.0×`) and the bpath primitive (`6.4×`) because of constant factors.

---

## 16. Base-16 IEEE-754 Radix Heap fallback and Lean 4 formalization

Replacing `Fast4AryHeap` in `src/bpath_dial.c` (`run_heap_phase`) with a lazy
Base-16 IEEE-754 monotone Radix Heap eliminates quantisation error outside the
circular ring's representable regime while keeping both executors behind the
same `BMSP(G, S, B)` contract:

1. **Signed IEEE-754 bijection (`weight_to_ord64` / `Bms.ieeeOrd`)**:
   Canonicalizes `-0.0` to `+0.0` and maps any finite $W$-bit float (`W = 64`
   double, `W = 32` float) injectively onto $[0, 2^W)$ while preserving `<`
   (`Bms.ieeeOrd_strictMono`, `Bms.ieeeOrd_inj`).
2. **Exact key-digit indexing & alias-free in-place compaction (`lean/Radix.lean`)**:
   Keys $x > m$ enter bucket `(g, d)` at the highest differing 4-bit nibble
   group `g` with digit `d = (x / 2^{4g}) % 16 \in \{1, \dots, 15\}`
   (`Bms.radixDigit_pos_of_inBucket`). Lexicographic order `(g_1, d_1) < (g_2, d_2)`
   implies `x < y` (`Bms.radix_bucket_order_lt`), advancing `r_last` to `m'` in
   `(g, d)` preserves untouched higher buckets verbatim
   (`Bms.radix_bucket_preserved_above`), and every live key `x > m'` from `(g, d)`
   strictly descends to `g' < g` (`Bms.radix_strict_descent`), capping moves
   per key at $16$ (`double`) / $8$ (`float`) (`Bms.radix_descent_bound`).
   Because no redistributed key can ever re-enter `(g, d)`, clearing `bk->len = 0`
   and reading `bk->e[0..rem-1]` in a single pass with direct min pop is
   structurally alias-free.
3. **Lean 4 verification (`lean/Check.lean`)**: `tools/check_lean_axioms.py`
   audits all `34` theorems across `Bms.lean`, `Prune.lean`, `Compose.lean`,
   `Rounds.lean`, `Radix.lean`, and `Bpath.lean` against Lean's three standard
   axioms only.
4. **Full-regime verification (`results/runs/probe_radix16_opt_2026-12-14.txt`)**:
   All `26` `(regime, deg, n)` rows achieve bit-exact parity against
   `dijkstra_ref`; for `n >= 10^4`, `bpath` beats `dijkstra_ref` `3.74–4.49×`
   on integers, `2.74–3.72×` on uniform reals, `1.27–2.19×` on exponential reals
   `[1e-6, 1e9]`, and `1.67–1.83×` on sub-quantum reals `[1e-9, 1e-6]`.
