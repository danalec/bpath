module

public import Bms

/-!
# Rounds: what a committed label needs, and what it costs when it does not have it

`Compose.lean` closes the composition from the sampler's side: a recursive
level whose pivots are covered by `k` rounds of **committed** relaxation
discharges the warm-coverage hypothesis at the **same** budget `B`, and the
composition is then exact on every in-budget vertex
(`Compose.composition_exact_of_rounds`).

That file leaves one thing open, and says so in its own header: *"the round
mechanics live in `Rounds.lean` and are owned elsewhere"*. This file is that
`Rounds.lean`. It does **not** model the round mechanics -- they belong to
the C sampler -- but it settles the question those mechanics have to
answer, which the paper's performance record answers empirically and
negatively (`paper/bpath.tex`, the "Optimisations that did not pay"
section):

    Buying the coverage directly was tried and does not work here.
    FindPivots commits the labels its `k` rounds compute, which is what
    covers the part of the ball its pivots do not; three implementations of
    that -- writing at expansion time, writing after the shadow labels
    reach a fixed point, and the same with the predecessor forest left
    alone -- all fail the suite on the same counter-example,
    `d[2] = 78.719` against a reference of `74.612`. The reason is a
    boundary, not a value: the explored set `W` is capped at `k|S|`
    vertices, some `512` against a ball of `99,290`, and a vertex the
    rounds reach but the cap keeps out of `W` is improved and then never
    expanded. Commit a label for a vertex inside `W` that lies on the
    shortest path to such a vertex and every phase above stops at it -- a
    phase relaxes only on strict improvement -- and the over-estimate
    survives. This is the halved budget again in a different guise: what
    makes a written label safe is not that its value is right but that its
    out-edges were *spread* and that everything past it is covered.

This file makes that sentence machine-checked, on the smallest graph that
carries the failure, and states the criterion that replaces it:

* `commitWarm_sound` -- the committed label's **value** is right: it is a
  walk cost, so no label ever falls below the true distance.
* `commitWarm_x_exact` -- and it is *exactly* the true distance of its
  vertex, not merely a sound one.
* `commitWarm_not_covers` -- the warm state nevertheless does **not** cover:
  the vertex past the committed one is within the remaining budget and is
  not warm-live.
* `commit_contract_without_cover` -- the phase contract holds in full --
  soundness, seed labels, the expansion set, the relaxation rule, the
  monotonicity, the liveness, attainment of in-budget distances -- **except**
  the warm coverage, and the conclusion of `Bms.composition_exact` is
  nonetheless false.
* `commit_strands_in_budget_vertex` -- the vertex past the committed one is
  in budget and is left unlabelled.
* `spread_propagates` -- the other half of the criterion: a vertex that
  **is** spread does propagate, because the phase's relaxation rule applies
  to it.

So the coverage obligation a committing sampler must discharge is not "the
committed label is true" -- that is cheap, and `Compose.lean` already
assumes it -- but "the committed vertex's out-edges were spread and
everything past it is covered". A sampler that commits a label for a vertex
it did not spread strands every in-budget vertex beyond it, and no phase
above can recover: the phase relaxes only on strict improvement, so it
stops at the committed label exactly as it stops at a halved budget.

The graph is the three-vertex chain `s → x → t`:

* `s` is the seed, at label `0`;
* `x` is a vertex the sampler's rounds reach, at distance `1`; the sampler
  commits its label -- which is *exact* -- but the rounds' explored set was
  capped before `x` was expanded, so `x`'s out-arcs were never relaxed;
* `t` is at distance `2`, within the budget `B = 2`, and reachable only
  through `x`.

The phase above injects and expands `s`. Writing `x` at `1` is not a strict
improvement over the committed `1`, so `x` is never re-expanded, `t` is
never reached, and `t` is left unlabelled -- an in-budget vertex dropped by
a phase that satisfies every other hypothesis of the composition theorem.
-/

set_option autoImplicit false

namespace Bms

universe u

/-! ## Vocabulary -/

/-- A vertex is *spread* when the phase expanded it: its out-arcs were
relaxed, so every successor of it carries a label no worse than the walk
through it. This is what a committed label needs, and its value alone does
not give. -/
@[expose] public def Spread {V : Type u} (E : Set V) (x : V) : Prop :=
  x ∈ E

/-- A vertex carries a *committed* label when the label was written by the
sampler rather than by the phase: the vertex is in the warm state, the
phase left it at its warm value, and the phase never expanded it.

Nothing here says the label is wrong. It says the phase had no reason to
write it and no obligation to spread it. -/
@[expose] public def Committed {V : Type u} (L0 L : Labelling V) (E : Set V)
    (x : V) : Prop :=
  x ∈ L0.live ∧ x ∈ L.live ∧ L.val x = L0.val x ∧ x ∉ E

/-! ## The commit chain: `s → x → t` -/

/-- Three vertices: a seed `s`, a vertex `x` the sampler's rounds reach, and
a vertex `t` beyond it, reachable only through `x`. -/
public inductive CommitChain where
  | s | x | t
  deriving DecidableEq

/-- The chain's adjacency: `s → x → t` and nothing else. -/
@[expose] public def commitAdj (a b : CommitChain) : Prop :=
  (a = .s ∧ b = .x) ∨ (a = .x ∧ b = .t)

public instance : DecidableRel commitAdj := by
  intro a b
  simp only [commitAdj]
  infer_instance

/-- Unit weights. -/
@[expose] public def commitW (_ _ : CommitChain) : ℝ := 1

/-- The single seed. -/
@[expose] public def commitSeeds : Set CommitChain := {CommitChain.s}

/-- The seed's label: `0`. -/
@[expose] public def commitDS : CommitChain → ℝ := fun _ => 0

/-- The chain's index: `s` at `0`, `x` at `1`, `t` at `2`. Every arc advances
it by one, so it is the potential the walk lengths are measured against. -/
@[expose] public def commitIdx : CommitChain → ℕ
  | .s => 0
  | .x => 1
  | .t => 2

/-- The warm state the recursive level leaves: the seed at `0`, and `x` at
`1` -- the label the sampler's rounds computed and committed, which is
*exact*. `t` was never reached: the rounds' explored set was capped before
`x` was expanded, so `x`'s out-arcs were never relaxed and `t` carries no
label at all. -/
@[expose] public def commitWarm : Labelling CommitChain where
  val := fun
    | .s => 0
    | .x => 1
    | .t => 100
  live := {CommitChain.s, CommitChain.x}

/-- The phase's output. The seed is injected and expanded; writing `x` at
`1` is not a strict improvement over the committed `1`, so `x` is never
re-expanded and `t` is never reached. Nothing moves. -/
@[expose] public def commitFinal : Labelling CommitChain := commitWarm

/-- The phase's expansion set: the seed only. `x` is *not* in it. -/
@[expose] public def commitE : Set CommitChain := {CommitChain.s}

/-! ## The walk arithmetic of the chain -/

/-- Every arc of the chain advances the index by exactly one. -/
public theorem commit_arc_idx {a b : CommitChain} (h : commitAdj a b) :
    (commitIdx b : ℝ) = (commitIdx a : ℝ) + 1 := by
  simp [commitAdj] at h
  rcases h with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
  · norm_num [commitIdx]
  · norm_num [commitIdx]

/-- The length of a walk is the index difference of its endpoints. -/
public theorem walk_len_idx : ∀ {a b : CommitChain} (p : Walk commitAdj a b),
    p.length commitW = (commitIdx b : ℝ) - (commitIdx a : ℝ) := by
  intro a b p
  induction p with
  | nil => simp [Walk.length, commitIdx]
  | cons h q ih =>
    simp only [Walk.length_cons, commitW]
    have hidx := commit_arc_idx h
    linarith

/-- The cost of a walk from the seed is the index of its endpoint. Every
walk to a given vertex therefore costs the same, which is what makes the
committed label's value unambiguous. -/
public theorem walk_cost_idx {u : CommitChain} (p : Walk commitAdj CommitChain.s u) :
    p.cost commitW commitDS = (commitIdx u : ℝ) := by
  have hlen := walk_len_idx p
  simp only [Walk.cost, commitDS]
  rw [hlen]
  simp [commitIdx]

/-- The shortest walk from the seed to each vertex. -/
public def commit_walk_to : (u : CommitChain) → Walk commitAdj CommitChain.s u
  | .s => .nil
  | .x => .cons (show commitAdj CommitChain.s CommitChain.x from by
      simp [commitAdj]) .nil
  | .t => .cons (show commitAdj CommitChain.s CommitChain.x from by
      simp [commitAdj]) (.cons (show commitAdj CommitChain.x CommitChain.t from by
      simp [commitAdj]) .nil)

/-- The shortest walk from the seed to `u` costs the index of `u`. -/
public theorem commit_walk_cost_to (u : CommitChain) :
    (commit_walk_to u).cost commitW commitDS = (commitIdx u : ℝ) := by
  cases u <;>
    norm_num [commit_walk_to, Walk.cost, Walk.length, commitW, commitDS, commitIdx]

/-! ## The true distances -/

/-- The true distance of `u` is its index. Every walk from the seed to `u`
costs the same, so the infimum is that value. -/
public theorem dTrue_idx (u : CommitChain) :
    dTrue commitAdj commitW commitSeeds commitDS u = (commitIdx u : ℝ) := by
  have hbdd : BddBelow {z | ∃ s0 ∈ commitSeeds, ∃ p : Walk commitAdj s0 u,
      z = p.cost commitW commitDS} := by
    refine ⟨0, ?_⟩
    rintro z ⟨s0, hs0, r, rfl⟩
    simp only [commitSeeds, Set.mem_singleton_iff] at hs0
    subst hs0
    have hcost := walk_cost_idx r
    simp only [Walk.cost, commitDS] at hcost ⊢
    linarith
  have hne : {z | ∃ s0 ∈ commitSeeds, ∃ p : Walk commitAdj s0 u,
      z = p.cost commitW commitDS}.Nonempty := by
    refine ⟨(commit_walk_to u).cost commitW commitDS, ?_⟩
    exact ⟨CommitChain.s, by simp [commitSeeds], commit_walk_to u, rfl⟩
  have hge : (commitIdx u : ℝ) ≤ dTrue commitAdj commitW commitSeeds commitDS u := by
    refine le_csInf hne ?_
    rintro z ⟨s0, hs0, r, rfl⟩
    simp only [commitSeeds, Set.mem_singleton_iff] at hs0
    subst hs0
    have hcost := walk_cost_idx r
    simp only [Walk.cost, commitDS] at hcost ⊢
    linarith
  have hle : dTrue commitAdj commitW commitSeeds commitDS u ≤ (commitIdx u : ℝ) := by
    refine csInf_le hbdd ?_
    refine ⟨CommitChain.s, by simp [commitSeeds], commit_walk_to u, ?_⟩
    rw [commit_walk_cost_to]
  linarith

/-- The true distance of the seed is `0`. -/
public theorem dTrue_s : dTrue commitAdj commitW commitSeeds commitDS CommitChain.s = 0 := by
  simp [dTrue_idx, commitIdx]

/-- The true distance of `x` is `1`. -/
public theorem dTrue_x : dTrue commitAdj commitW commitSeeds commitDS CommitChain.x = 1 := by
  simp [dTrue_idx, commitIdx]

/-- The true distance of `t` is `2`. -/
public theorem dTrue_t : dTrue commitAdj commitW commitSeeds commitDS CommitChain.t = 2 := by
  simp [dTrue_idx, commitIdx]

/-! ## The committed label's value is right -/

/-- The warm state is sound: both of its live labels are walk costs from
the seed. The committed label at `x` is a legitimate label -- nothing about
it is a lie. -/
public theorem commitWarm_sound :
    commitWarm.Sound commitAdj commitW commitSeeds commitDS := by
  intro v hv
  have hv' : v = .s ∨ v = .x := by simpa [commitWarm] using hv
  rcases hv' with rfl | rfl
  · refine ⟨CommitChain.s, by simp [commitSeeds], .nil, ?_⟩
    norm_num [commitWarm, Walk.cost, Walk.length, commitDS, commitIdx]
  · refine ⟨CommitChain.s, by simp [commitSeeds], commit_walk_to .x, ?_⟩
    simp [commitWarm, commit_walk_cost_to, commitIdx]

/-- The committed label at `x` is the **true** distance of `x`. The value is
right; what is missing is the coverage. -/
public theorem commitWarm_x_exact :
    commitWarm.val CommitChain.x = dTrue commitAdj commitW commitSeeds commitDS CommitChain.x := by
  simp [commitWarm, dTrue_x]

/-- The label at `x` is a *committed* one: it is in the warm state, the
phase left it at its warm value, and the phase never expanded it. -/
public theorem commit_x_is_committed :
    Committed commitWarm commitFinal commitE CommitChain.x := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp [commitWarm]
  · simp [commitFinal, commitWarm]
  · simp [commitFinal, commitWarm]
  · simp [commitE]

/-! ## And yet the composition strands an in-budget vertex -/

/-- The warm state does **not** cover. From `x` the vertex `t` is one step
away, `1 + 1 = 2 ≤ B`, and `t` is not warm-live. This is the hole the
composition's proof needs (`Bms.Labelling.WarmCovers`) and the one a
committing sampler that does not spread its labels leaves open. -/
public theorem commitWarm_not_covers :
    ¬ commitWarm.WarmCovers commitAdj commitW 2 := by
  intro h
  have hx : CommitChain.x ∈ commitWarm.live := by simp [commitWarm]
  have hstep : commitAdj CommitChain.x CommitChain.t := by simp [commitAdj]
  have hlen : commitWarm.val CommitChain.x
      + (Walk.length commitW (.cons hstep .nil)) ≤ 2 := by
    simp [commitWarm, Walk.length, commitW]
    norm_num
  have hxt := h CommitChain.x hx CommitChain.t ⟨.cons hstep .nil, hlen⟩
  have hcontra : CommitChain.t ∈ commitWarm.live := hxt.1
  simp [commitWarm] at hcontra

/-- `t` is in budget at `B = 2`: the walk `s → x → t` costs `2`. -/
public theorem commit_t_in_budget : InBudget commitAdj commitW commitSeeds commitDS 2 CommitChain.t := by
  refine ⟨CommitChain.s, by simp [commitSeeds], commit_walk_to .t, ?_⟩
  simp [commit_walk_cost_to, commitIdx]

/-- The phase's output never labels `t`. -/
public theorem commit_t_not_live : CommitChain.t ∉ commitFinal.live := by
  simp [commitFinal, commitWarm]

/-- **The counter-example.** The phase's output leaves the in-budget vertex
`t` unlabelled. -/
public theorem commit_strands_in_budget_vertex :
    InBudget commitAdj commitW commitSeeds commitDS 2 CommitChain.t ∧
      CommitChain.t ∉ commitFinal.live :=
  ⟨commit_t_in_budget, commit_t_not_live⟩

/-! ## The phase contract, minus the warm coverage -/

/-- **The phase contract holds in full -- except the warm coverage -- and
the conclusion of `Bms.composition_exact` is nonetheless false.**

Every hypothesis of `composition_exact` is discharged here: soundness
(`hSound`), the seed labels (`hSeedLab`), the expansion set (`hExpanded`,
`hSeedE`, `hE`), the relaxation rule (`hExpand`), the monotonicity
(`hMono`), the liveness (`hLive0`), and the attainment of in-budget
distances (`hAtt`). The one hypothesis that cannot be discharged is the
warm coverage -- `commitWarm_not_covers` -- and without it the composition
drops an in-budget vertex.

This is the formal content of the paper's "the reason is a boundary, not a
value": the committed label's *value* is right, every hypothesis of the
composition theorem holds, and the answer is still wrong. -/
public theorem commit_contract_without_cover :
    -- soundness
    (commitFinal.Sound commitAdj commitW commitSeeds commitDS) ∧
    -- seed labels
    (∀ sd ∈ commitSeeds, sd ∈ commitFinal.live → commitFinal.val sd ≤ commitDS sd) ∧
    -- the expansion set: every live vertex was expanded or left at its warm value
    (∀ v ∈ commitFinal.live,
      v ∈ commitE ∨ (v ∈ commitWarm.live ∧ commitFinal.val v = commitWarm.val v)) ∧
    -- the seed is expanded
    (∀ sd ∈ commitSeeds, commitDS sd ≤ 2 → sd ∈ commitE) ∧
    -- the expansion set is live
    (commitE ⊆ commitFinal.live) ∧
    -- expanded vertices relax their out-arcs
    (∀ v ∈ commitE, ∀ u, commitAdj v u →
      u ∈ commitFinal.live ∧ commitFinal.val u ≤ commitFinal.val v + commitW v u) ∧
    -- the phase never raises a warm label
    (∀ xv, xv ∈ commitFinal.live → xv ∈ commitWarm.live →
      commitFinal.val xv ≤ commitWarm.val xv) ∧
    -- the phase never unlabels
    (commitWarm.live ⊆ commitFinal.live) ∧
    -- in-budget distances are attained
    (∀ u, InBudget commitAdj commitW commitSeeds commitDS 2 u →
      ∃ sd ∈ commitSeeds, ∃ p : Walk commitAdj sd u,
        p.cost commitW commitDS = dTrue commitAdj commitW commitSeeds commitDS u) ∧
    -- and the warm coverage -- the one hypothesis that fails
    (¬ commitWarm.WarmCovers commitAdj commitW 2) ∧
    -- the conclusion of `composition_exact` is false
    ¬ (∀ v : CommitChain,
          InBudget commitAdj commitW commitSeeds commitDS 2 v →
            v ∈ commitFinal.live ∧
              commitFinal.val v = dTrue commitAdj commitW commitSeeds commitDS v) := by
  refine ⟨commitWarm_sound, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, commitWarm_not_covers, ?_⟩
  · -- seed labels
    intro sd hs hlive
    have hs' : sd = CommitChain.s := by simpa [commitSeeds] using hs
    subst hs'
    simp [commitFinal, commitWarm, commitDS]
  · -- the expansion set: every live vertex was expanded or left at its warm value
    intro v hv
    have hv' : v = CommitChain.s ∨ v = CommitChain.x := by
      simpa [commitFinal, commitWarm] using hv
    rcases hv' with hv1 | hv2
    · subst hv1
      exact Or.inl (by simp [commitE])
    · subst hv2
      exact Or.inr ⟨by simp [commitWarm], by simp [commitFinal, commitWarm]⟩
  · -- the seed is expanded
    intro sd hs hB
    have hs' : sd = CommitChain.s := by simpa [commitSeeds] using hs
    subst hs'
    simp [commitE]
  · -- the expansion set is live
    intro v hv
    simp [commitE] at hv
    subst hv
    simp [commitFinal, commitWarm]
  · -- expanded vertices relax their out-arcs
    intro v hv u hu
    have hv' : v = CommitChain.s := by simpa [commitE] using hv
    subst hv'
    have hu' : u = CommitChain.x := by simpa [commitAdj] using hu
    subst hu'
    norm_num [commitFinal, commitWarm, Walk.cost, commitDS, commitW]
  · -- the phase never raises a warm label
    intro xv hx hx0
    have hx' : xv = CommitChain.s ∨ xv = CommitChain.x := by
      simpa [commitFinal, commitWarm] using hx
    rcases hx' with hx1 | hx2
    · subst hx1
      simp [commitFinal, commitWarm]
    · subst hx2
      simp [commitFinal, commitWarm]
  · -- the phase never unlabels
    intro xv hx
    simpa [commitFinal] using hx
  · -- in-budget distances are attained
    intro u hu
    obtain ⟨s0, hs0, p, hp⟩ := hu
    have hs0' : s0 = CommitChain.s := by simpa [commitSeeds] using hs0
    subst hs0'
    have hcost := walk_cost_idx p
    exact ⟨CommitChain.s, by simp [commitSeeds], p, hcost.trans (dTrue_idx u).symm⟩
  · -- the conclusion is false
    intro h
    have hcontra := h CommitChain.t commit_t_in_budget
    simp [commitFinal, commitWarm] at hcontra

/-! ## The other half of the criterion -/

/-- **Spread is what makes a label propagate.** If the phase expanded `x`,
then every successor of `x` is live and carries a label no worse than the
walk through `x`. A committed label that was not spread gets neither: in
the chain above, `x` is not in `commitE`, so nothing propagates past it.

This is the half of the criterion the committed label was missing. -/
public theorem spread_propagates
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {L : Labelling V} {E : Set V} {x u : V}
    (hExpand : ∀ v ∈ E, ∀ u, adj v u → u ∈ L.live ∧ L.val u ≤ L.val v + w v u)
    (hx : x ∈ E) (hxu : adj x u) :
    u ∈ L.live ∧ L.val u ≤ L.val x + w x u :=
  hExpand x hx u hxu

/-- **The relaxation through the committed vertex would have been right.**
Had `x` been expanded, the phase's relaxation rule would have reached `t`
at its true distance. -/
public theorem spread_reaches_t :
    commitFinal.val CommitChain.x + commitW CommitChain.x CommitChain.t
      = dTrue commitAdj commitW commitSeeds commitDS CommitChain.t := by
  norm_num [commitFinal, commitWarm, commitW, dTrue_idx, commitIdx]

/-- **The paper's sentence, machine-checked.** The committed label's value
is right; the relaxation through it would be right; and the answer is
nonetheless wrong -- because the vertex was never expanded, so the
relaxation never happened. -/
public theorem committed_value_right_answer_wrong :
    -- the committed label's value is right
    commitWarm.val CommitChain.x = dTrue commitAdj commitW commitSeeds commitDS CommitChain.x ∧
    -- the relaxation through it would be right
    commitFinal.val CommitChain.x + commitW CommitChain.x CommitChain.t
      = dTrue commitAdj commitW commitSeeds commitDS CommitChain.t ∧
    -- and the answer is wrong
    InBudget commitAdj commitW commitSeeds commitDS 2 CommitChain.t ∧
    CommitChain.t ∉ commitFinal.live := by
  exact ⟨commitWarm_x_exact, spread_reaches_t, commit_t_in_budget, commit_t_not_live⟩

end Bms
