module

public import Bms

set_option autoImplicit false

/-!
# Bpath: generalized bounded multi-source stopping & sparse generation stamps

Machine-checked foundations for the generalized non-SSSP `bpath` engine
(`include/bpath.h`, `src/bpath.c`):

1. **Signed-potential monotone prefix exactness** (`bpath_strict_below_exact`,
   `bpath_settled_exact`, `k_stop_exact`): for any non-negative digraph weights
   `w ≥ 0` and finite seed potentials `dS` bounded below (`∃ lo, ∀ s ∈ S, lo ≤ dS s`,
   permitting negative initial potentials as handled by `bpath_weight_to_ord64`),
   if a monotone extractor settles a set `E` up to boundary `B'` — relaxing every
   `v ∈ E` while every unsettled live vertex satisfies `B' ≤ L.val u` — then:
   * every vertex reachable by a walk of cost `< B'` is settled in `E` at its
     exact `dTrue`;
   * every settled vertex `v ∈ E` holds its exact `dTrue` (without even
     requiring finite-graph walk attainment).
   This simultaneously certifies `max_settled = K` ($k$-NN) and DMSSY's
   Algorithm 2 `BaseCase` raised boundary `B'`.

2. **Target-set early stopping** (`target_stop_any_exact`,
   `target_stop_all_exact`):
   * `BPATH_STOP_ANY_TARGET`: stopping on the first settled target `t₀ ∈ T`
     yields exact `dTrue` for `t₀` and proves `t₀` minimizes `dTrue` over all
     reachable targets `t ∈ T`.
   * `BPATH_STOP_ALL_TARGETS`: stopping once `T ⊆ E` yields exact `dTrue` for
     every `t ∈ T`.

3. **Sublinear generation-stamped sparse storage** (`sparse_reset_empty`,
   `sparse_write_spec`, `sparse_gen_equiv`): incrementing the generation
   counter `gen ↦ gen + 1` logically clears the entire vertex map to `none`
   in `O(1)` while preserving the stamp invariant across arbitrary sequences
   of `write` and `reset` operations.
-/

namespace Bms

universe u

section MonotoneStopping

private theorem dTrue_bddBelow {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S : Set V} {dS : V → ℝ} (hw : ∀ u v, 0 ≤ w u v)
    (hlo : ∃ lo : ℝ, ∀ s ∈ S, lo ≤ dS s) (y : V) :
    BddBelow {t | ∃ s ∈ S, ∃ p : Walk adj s y, t = p.cost w dS} := by
  obtain ⟨lo, hlo⟩ := hlo
  refine ⟨lo, ?_⟩
  rintro t ⟨s, hs, r, rfl⟩
  simp only [Walk.cost]
  linarith [hlo s hs, Walk.length_nonneg w hw r]

private theorem dTrue_le_walk_cost {V : Type u} {adj : V → V → Prop}
    {w : V → V → ℝ} {S : Set V} {dS : V → ℝ} (hw : ∀ u v, 0 ≤ w u v)
    (hlo : ∃ lo : ℝ, ∀ s ∈ S, lo ≤ dS s) {s y : V} (hs : s ∈ S)
    (p : Walk adj s y) : dTrue adj w S dS y ≤ p.cost w dS :=
  csInf_le (dTrue_bddBelow hw hlo y) ⟨s, hs, p, rfl⟩

/-- Monotone-cut induction: along any walk `p` from `S` whose cost is strictly
    below the extraction boundary `B'`, the endpoint is already settled in `E`,
    live in `L`, and labelled at most `p.cost`. -/
private theorem monotone_cut_lt
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S : Set V} {dS : V → ℝ} {B' : ℝ}
    {L : Labelling V} {E : Set V}
    (hw : ∀ u v, 0 ≤ w u v)
    (hSeedLab : ∀ s ∈ S, dS s < B' → s ∈ L.live ∧ L.val s ≤ dS s)
    (hUnsettled : ∀ u ∈ L.live, u ∉ E → B' ≤ L.val u)
    (hExpand : ∀ v ∈ E, ∀ u, adj v u → u ∈ L.live ∧ L.val u ≤ L.val v + w v u) :
    ∀ (n : ℕ) {s x : V} (p : Walk adj s x),
      p.elength = n → s ∈ S → p.cost w dS < B' →
      x ∈ E ∧ x ∈ L.live ∧ L.val x ≤ p.cost w dS := by
  intro n
  induction n with
  | zero =>
    intro s x p hp hs hlt
    have hx : s = x := Walk.eq_nil_of_zero p hp
    subst hx
    have hnil : p = .nil := Walk.nil_of_zero p hp
    subst hnil
    simp only [Walk.cost, Walk.length_nil, add_zero] at hlt ⊢
    obtain ⟨hlive, hle⟩ := hSeedLab s hs hlt
    have hE : s ∈ E := by
      by_contra hnot
      have hge := hUnsettled s hlive hnot
      linarith
    exact ⟨hE, hlive, hle⟩
  | succ n ih =>
    intro s x p hp hs hlt
    obtain ⟨u, q, hstep, rfl⟩ := Walk.snoc_of_ne p (by omega)
    have hqlen : q.elength = n := by simp at hp; omega
    have hstep_cost : (q.snoc hstep).cost w dS = q.cost w dS + w u x := by
      simp [Walk.cost, Walk.length_snoc, add_assoc]
    have hqlt : q.cost w dS < B' := by linarith [hw u x]
    obtain ⟨huE, _, hule⟩ := ih q hqlen hs hqlt
    obtain ⟨hxlive, hxle⟩ := hExpand u huE x hstep
    have hxle_cost : L.val x ≤ (q.snoc hstep).cost w dS := by linarith
    have hxE : x ∈ E := by
      by_contra hnot
      have hge := hUnsettled x hxlive hnot
      linarith
    exact ⟨hxE, hxlive, hxle_cost⟩

/-- Every settled vertex `v ∈ E` with `L.val v ≤ B'` carries its exact
    multi-source shortest-path distance `dTrue`, even under arbitrary finite
    signed seed potentials `dS` bounded below. -/
public theorem bpath_settled_exact
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S : Set V} {dS : V → ℝ} {B' : ℝ}
    {L : Labelling V} {E : Set V}
    (hw : ∀ u v, 0 ≤ w u v)
    (hlo : ∃ lo : ℝ, ∀ s ∈ S, lo ≤ dS s)
    (hSound : L.Sound adj w S dS)
    (hSeedLab : ∀ s ∈ S, dS s < B' → s ∈ L.live ∧ L.val s ≤ dS s)
    (hUnsettled : ∀ u ∈ L.live, u ∉ E → B' ≤ L.val u)
    (hExpand : ∀ v ∈ E, ∀ u, adj v u → u ∈ L.live ∧ L.val u ≤ L.val v + w v u)
    (hE_live : E ⊆ L.live)
    (hE_le : ∀ v ∈ E, L.val v ≤ B')
    {v : V} (hv : v ∈ E) :
    L.val v = dTrue adj w S dS v := by
  have hlive : v ∈ L.live := hE_live hv
  obtain ⟨s1, hs1, r1, hr1⟩ := hSound v hlive
  have hge : dTrue adj w S dS v ≤ L.val v := by
    rw [hr1]
    exact dTrue_le_walk_cost hw hlo hs1 r1
  apply le_antisymm _ hge
  by_contra hnot
  have hlt : dTrue adj w S dS v < L.val v := lt_of_not_ge hnot
  have hne : ({t | ∃ s ∈ S, ∃ p : Walk adj s v, t = p.cost w dS}).Nonempty :=
    ⟨L.val v, s1, hs1, r1, hr1⟩
  have hcs := (csInf_lt_iff (dTrue_bddBelow hw hlo v) hne).mp hlt
  obtain ⟨t, ⟨s, hs, p, rfl⟩, ht_lt⟩ := hcs
  have hp_lt_B : p.cost w dS < B' := lt_of_lt_of_le ht_lt (hE_le v hv)
  obtain ⟨_, _, hle_p⟩ := monotone_cut_lt hw hSeedLab hUnsettled hExpand p.elength p rfl hs hp_lt_B
  linarith

/-- Strict prefix completeness: any vertex reachable from `S` by a walk of
    cost strictly less than `B'` is already settled in `E` at its exact `dTrue`. -/
public theorem bpath_strict_below_exact
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S : Set V} {dS : V → ℝ} {B' : ℝ}
    {L : Labelling V} {E : Set V}
    (hw : ∀ u v, 0 ≤ w u v)
    (hlo : ∃ lo : ℝ, ∀ s ∈ S, lo ≤ dS s)
    (hSound : L.Sound adj w S dS)
    (hSeedLab : ∀ s ∈ S, dS s < B' → s ∈ L.live ∧ L.val s ≤ dS s)
    (hUnsettled : ∀ u ∈ L.live, u ∉ E → B' ≤ L.val u)
    (hExpand : ∀ v ∈ E, ∀ u, adj v u → u ∈ L.live ∧ L.val u ≤ L.val v + w v u)
    (hE_live : E ⊆ L.live)
    (hE_le : ∀ v ∈ E, L.val v ≤ B')
    {v : V} (hreach : ∃ s ∈ S, ∃ p : Walk adj s v, p.cost w dS < B') :
    v ∈ E ∧ L.val v = dTrue adj w S dS v := by
  obtain ⟨s, hs, p, hlt⟩ := hreach
  obtain ⟨hvE, _, _⟩ := monotone_cut_lt hw hSeedLab hUnsettled hExpand p.elength p rfl hs hlt
  exact ⟨hvE, bpath_settled_exact hw hlo hSound hSeedLab hUnsettled hExpand hE_live hE_le hvE⟩

/-- Cardinality-capped stopping (`max_settled = K`, $k$-NN, and DMSSY Algorithm 2
    `BaseCase`): stopping a monotone extraction sequence `seq : Fin K → V` at
    step `K` with raised boundary `B' = L.val (seq ⟨K - 1, _⟩)` guarantees both
    exact distances on all `K` settled vertices and completeness of `Set.range seq`
    for every vertex strictly below `B'`. -/
public theorem k_stop_exact
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S : Set V} {dS : V → ℝ} {K : ℕ} (hK : 0 < K)
    {seq : Fin K → V} {L : Labelling V}
    (hw : ∀ u v, 0 ≤ w u v)
    (hlo : ∃ lo : ℝ, ∀ s ∈ S, lo ≤ dS s)
    (hSound : L.Sound adj w S dS)
    (hMonoSeq : ∀ i : Fin K, L.val (seq i) ≤ L.val (seq ⟨K - 1, by omega⟩))
    (hSeedLab : ∀ s ∈ S, dS s < L.val (seq ⟨K - 1, by omega⟩) → s ∈ L.live ∧ L.val s ≤ dS s)
    (hUnsettled : ∀ u ∈ L.live, u ∉ Set.range seq → L.val (seq ⟨K - 1, by omega⟩) ≤ L.val u)
    (hExpand : ∀ v ∈ Set.range seq, ∀ u, adj v u → u ∈ L.live ∧ L.val u ≤ L.val v + w v u)
    (hRangeLive : Set.range seq ⊆ L.live) :
    (∀ i : Fin K, L.val (seq i) = dTrue adj w S dS (seq i)) ∧
    (∀ v : V, (∃ s ∈ S, ∃ p : Walk adj s v, p.cost w dS < L.val (seq ⟨K - 1, by omega⟩)) →
      v ∈ Set.range seq ∧ L.val v = dTrue adj w S dS v) := by
  have hE_le : ∀ v ∈ Set.range seq, L.val v ≤ L.val (seq ⟨K - 1, by omega⟩) := by
    rintro v ⟨i, rfl⟩
    exact hMonoSeq i
  constructor
  · intro i
    exact bpath_settled_exact hw hlo hSound hSeedLab hUnsettled hExpand hRangeLive hE_le ⟨i, rfl⟩
  · intro v hreach
    exact bpath_strict_below_exact hw hlo hSound hSeedLab hUnsettled hExpand hRangeLive hE_le hreach

/-- `BPATH_STOP_ANY_TARGET`: stopping on the first settled target `t₀ ∈ T ∩ E`
    at boundary `B' = L.val t₀` (so no target settled earlier had a smaller label)
    yields exact `dTrue` for `t₀` and proves `t₀` minimizes `dTrue` across every
    reachable target `t ∈ T`. -/
public theorem target_stop_any_exact
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S T : Set V} {dS : V → ℝ}
    {L : Labelling V} {E : Set V} {t0 : V}
    (hw : ∀ u v, 0 ≤ w u v)
    (hlo : ∃ lo : ℝ, ∀ s ∈ S, lo ≤ dS s)
    (hSound : L.Sound adj w S dS)
    (_ht0T : t0 ∈ T)
    (ht0E : t0 ∈ E)
    (hFirst : ∀ t ∈ T, t ∈ E → L.val t0 ≤ L.val t)
    (hSeedLab : ∀ s ∈ S, dS s < L.val t0 → s ∈ L.live ∧ L.val s ≤ dS s)
    (hUnsettled : ∀ u ∈ L.live, u ∉ E → L.val t0 ≤ L.val u)
    (hExpand : ∀ v ∈ E, ∀ u, adj v u → u ∈ L.live ∧ L.val u ≤ L.val v + w v u)
    (hE_live : E ⊆ L.live)
    (hE_le : ∀ v ∈ E, L.val v ≤ L.val t0) :
    L.val t0 = dTrue adj w S dS t0 ∧
    ∀ t ∈ T, (∃ s ∈ S, Nonempty (Walk adj s t)) →
      dTrue adj w S dS t0 ≤ dTrue adj w S dS t := by
  have ht0_eq : L.val t0 = dTrue adj w S dS t0 :=
    bpath_settled_exact hw hlo hSound hSeedLab hUnsettled hExpand hE_live hE_le ht0E
  refine ⟨ht0_eq, ?_⟩
  intro t htT ⟨s0, hs0, ⟨p0⟩⟩
  rw [← ht0_eq]
  have hne : ({x | ∃ s ∈ S, ∃ p : Walk adj s t, x = p.cost w dS}).Nonempty :=
    ⟨p0.cost w dS, s0, hs0, p0, rfl⟩
  apply le_csInf hne
  rintro x ⟨s, hs, p, rfl⟩
  by_contra hnot
  have hlt : p.cost w dS < L.val t0 := lt_of_not_ge hnot
  obtain ⟨htE, _, hle_p⟩ :=
    monotone_cut_lt hw hSeedLab hUnsettled hExpand p.elength p rfl hs hlt
  have hfirst_t := hFirst t htT htE
  linarith

/-- `BPATH_STOP_ALL_TARGETS`: stopping once every target in `T` is settled
    (`T ⊆ E`) guarantees exact `dTrue` for every `t ∈ T`. -/
public theorem target_stop_all_exact
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S T : Set V} {dS : V → ℝ} {B' : ℝ}
    {L : Labelling V} {E : Set V}
    (hw : ∀ u v, 0 ≤ w u v)
    (hlo : ∃ lo : ℝ, ∀ s ∈ S, lo ≤ dS s)
    (hSound : L.Sound adj w S dS)
    (hTsub : T ⊆ E)
    (hSeedLab : ∀ s ∈ S, dS s < B' → s ∈ L.live ∧ L.val s ≤ dS s)
    (hUnsettled : ∀ u ∈ L.live, u ∉ E → B' ≤ L.val u)
    (hExpand : ∀ v ∈ E, ∀ u, adj v u → u ∈ L.live ∧ L.val u ≤ L.val v + w v u)
    (hE_live : E ⊆ L.live)
    (hE_le : ∀ v ∈ E, L.val v ≤ B') :
    ∀ t ∈ T, L.val t = dTrue adj w S dS t :=
  fun _ ht =>
    bpath_settled_exact hw hlo hSound hSeedLab hUnsettled hExpand hE_live hE_le (hTsub ht)

end MonotoneStopping

section SparseGeneration

/-- Abstract model of generation-stamped sparse workspace storage
    (`ws->sp_stamp`, `ws->sp_d`, `ws->sp_gen` in `src/bpath.c`). -/
public structure SparseState (V : Type u) (α : Type*) where
  stamp : V → ℕ
  val : V → α
  gen : ℕ

/-- Invariant: no vertex carries a stamp from a future generation. -/
@[expose] public def SparseState.Valid {V : Type u} {α : Type*}
    (st : SparseState V α) : Prop :=
  ∀ v, st.stamp v ≤ st.gen

/-- Logical read: live iff `st.stamp v = st.gen`. -/
@[expose] public def SparseState.read {V : Type u} {α : Type*}
    (st : SparseState V α) (v : V) : Option α :=
  if st.stamp v = st.gen then some (st.val v) else none

/-- O(1) generation increment reset (`ws->sp_gen++` without wraparound). -/
@[expose] public def SparseState.reset {V : Type u} {α : Type*}
    (st : SparseState V α) : SparseState V α :=
  { st with gen := st.gen + 1 }

/-- Point write stamping vertex `v` at the active generation `st.gen`. -/
@[expose] public def SparseState.write {V : Type u} [DecidableEq V] {α : Type*}
    (st : SparseState V α) (v : V) (x : α) : SparseState V α :=
  { st with
    stamp := Function.update st.stamp v st.gen
    val := Function.update st.val v x }

/-- An O(1) generation increment clears every vertex logically to `none` and
    preserves `Valid`. -/
public theorem sparse_reset_empty {V : Type u} {α : Type*}
    (st : SparseState V α) (h : st.Valid) :
    st.reset.Valid ∧ ∀ v, st.reset.read v = none := by
  refine ⟨fun v => Nat.le_succ_of_le (h v), ?_⟩
  intro v
  unfold SparseState.read SparseState.reset
  have hne : st.stamp v ≠ st.gen + 1 := by
    have hv := h v
    omega
  simp [hne]

/-- `SparseState.write` preserves `Valid` and agrees with `Function.update`
    on the logical `Option α` map. -/
public theorem sparse_write_spec {V : Type u} [DecidableEq V] {α : Type*}
    (st : SparseState V α) (h : st.Valid) (v : V) (x : α) :
    (st.write v x).Valid ∧
    ∀ u, (st.write v x).read u = Function.update st.read v (some x) u := by
  refine ⟨?_, ?_⟩
  · intro u
    unfold SparseState.write
    by_cases huv : u = v
    · subst huv; simp
    · simp [Function.update_of_ne huv, h u]
  · intro u
    unfold SparseState.read SparseState.write
    by_cases huv : u = v
    · subst huv; simp
    · simp [Function.update_of_ne huv]

/-- Operation sequence over a sparse workspace: `O(1)` reset or point write. -/
public inductive SparseOp (V : Type u) (α : Type*) where
  | reset : SparseOp V α
  | write : V → α → SparseOp V α

/-- Apply a trace of operations to the generation-stamped sparse workspace. -/
@[expose] public def SparseState.exec {V : Type u} [DecidableEq V] {α : Type*} :
    SparseState V α → List (SparseOp V α) → SparseState V α
  | st, [] => st
  | st, .reset :: ops => (st.reset).exec ops
  | st, .write v x :: ops => (st.write v x).exec ops

/-- Reference dense `Option α` map semantics (full clear on `reset`). -/
@[expose] public def denseExec {V : Type u} [DecidableEq V] {α : Type*} :
    (V → Option α) → List (SparseOp V α) → (V → Option α)
  | m, [] => m
  | _, .reset :: ops => denseExec (fun _ => none) ops
  | m, .write v x :: ops => denseExec (Function.update m v (some x)) ops

/-- Exact trace equivalence between O(1) generation-stamped sparse storage and
    O(n) dense clear semantics for any sequence of resets and writes. -/
public theorem sparse_gen_equiv {V : Type u} [DecidableEq V] {α : Type*}
    (ops : List (SparseOp V α)) :
    ∀ (st : SparseState V α), st.Valid →
      (st.exec ops).Valid ∧ (st.exec ops).read = denseExec st.read ops := by
  induction ops with
  | nil =>
    intro st h
    exact ⟨h, rfl⟩
  | cons op ops ih =>
    intro st h
    cases op with
    | reset =>
      obtain ⟨hv, hread⟩ := sparse_reset_empty st h
      have hfun : st.reset.read = fun _ => none := funext hread
      simpa [SparseState.exec, denseExec, hfun] using ih st.reset hv
    | write v x =>
      obtain ⟨hv, hread⟩ := sparse_write_spec st h v x
      have hfun : (st.write v x).read = Function.update st.read v (some x) := funext hread
      simpa [SparseState.exec, denseExec, hfun] using ih (st.write v x) hv

end SparseGeneration

end Bms
