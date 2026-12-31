module

import Bms
import Mathlib

/-!
# The prepared prune tier, machine-checked

Soundness of the discard-only skip in the bounded phase's expand loop: the
cold scan that prepares `max_w` also prepares each vertex's minimum
out-arc weight `minw[x]`, and the bounded phase skips expanding `x` when

    L.val x + min_out x > B

-- no in-budget vertex can be reached through `x` beyond that bound. This
file proves the claim to which that comment owes its safety: **the skip
never removes a relaxation the phase contract needs** -- the pruned
phase's answer on in-budget vertices equals the unpruned one.

**The tier is not in the shipped engine.** `src/bpath_dial.c` computes
`max_w` but keeps no per-vertex minimum out-arc weight, and its expand
loop expands every vertex it pops. The `minw` array this file reasons
about is a design, not a shipped implementation: the file establishes that
the skip *would be* safe, not that the engine performs it. The paper says
so where it lists the development (`paper/bpath.tex`, Table 1).

Statements:

* `prunable` -- the skip predicate, `L.val x + min_out x > B`;
* `prunable_candidates_gt` -- every candidate label an expansion of `x`
  would write is `L.val x + w x u > B`, out of budget;
* `prunable_candidates_miss_inBudget` -- such a candidate is strictly
  above the true distance of any in-budget vertex;
* `prunable_snoc_gt` -- a walk from a seed that attains `x`'s label at
  `x` costs more than `B` at every vertex after `x`;
* `prunable_never_binding` -- the same in `dTrue` form: a walk through a
  prunable `x` at `x`'s label is strictly beaten at every in-budget `t`;
* `composition_exact_pruned` -- the corollary in `Bms.lean`'s vocabulary:
  a phase whose expansion set skips the prunable vertices still concludes
  `v ∈ L.live ∧ L.val v = dTrue ... v` on in-budget vertices. Compared to
  `composition_exact`, `hExpanded` gains the third disjunct
  `prunable min_out B L v` and `hSeedE` becomes `hSeedLive` (a pruned
  phase may skip a seed's own expansion, but the seed is still injected);
* `pruned_answer_eq_unpruned` -- the headline: on in-budget vertices the
  pruned phase's answer equals the unpruned one.

Assumptions, stated plainly: `hmin : ∀ u v, adj u v → min_out u ≤ w u v`
-- `min_out` must be a true lower bound on out-arc weights (the C scan
takes the minimum over the actual out-arcs, `WEIGHT_MAX` at a sink, so it
is one). Weights and labels are exact reals here; the C tier additionally
relies on IEEE addition being monotone. `min_out` is not required to be
the exact minimum -- any lower bound is sound, and a weaker one only
prunes less.
-/

set_option autoImplicit false

namespace Bms

universe u

/-! ## The prune tier -/

/-- The skip predicate: `x`'s label plus its cheapest out-arc already
exceeds the budget, so nothing reachable from `x` in one step -- a
fortiori nothing beyond it, since walk lengths are non-negative -- can
carry an in-budget label. The form a shipped tier would take is
`du + ws->minw[u] > bound_f`; the engine does not keep `minw` today. -/
def prunable {V : Type u} (min_out : V → ℝ) (B : ℝ) (L : Labelling V)
    (x : V) : Prop :=
  L.val x + min_out x > B

/-- Cost of a walk with one step appended. -/
@[simp]
theorem cost_snoc {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {dS : V → ℝ} {a b c : V} (p : Walk adj a b) (h : adj b c) :
    (p.snoc h).cost w dS = p.cost w dS + w b c := by
  simp [Walk.cost, Walk.length_snoc]
  ring

/-- Every candidate label an expansion of a prunable `x` would write is
beyond the budget: `L.val x + w x u ≥ L.val x + min_out x > B`. This is
the C comment's claim, one line. -/
theorem prunable_candidates_gt {V : Type u} {adj : V → V → Prop}
    {w : V → V → ℝ} {min_out : V → ℝ} {B : ℝ} {L : Labelling V} {x : V}
    (hmin : ∀ u v, adj u v → min_out u ≤ w u v)
    (hpr : prunable min_out B L x) :
    ∀ u, adj x u → B < L.val x + w x u := by
  intro u hux
  have hpr' : B < L.val x + min_out x := hpr
  have hle : min_out x ≤ w x u := hmin x u hux
  linarith

/-- Walk costs are bounded below, so `dTrue` is a real infimum. -/
theorem costs_bddBelow {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S : Set V} {dS : V → ℝ}
    (hw : ∀ u v, 0 ≤ w u v) (hdS : ∀ s ∈ S, 0 ≤ dS s) (y : V) :
    BddBelow {t | ∃ s ∈ S, ∃ p : Walk adj s y, t = p.cost w dS} := by
  refine ⟨0, ?_⟩
  rintro t ⟨s, hs, r, rfl⟩
  simp only [Walk.cost]
  linarith [hdS s hs, Walk.length_nonneg w hw r]

/-- An in-budget vertex's true distance is at most the budget: some seed
walk fits `B`, and `dTrue` is the infimum of all of them. -/
theorem dTrue_le_budget {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S : Set V} {dS : V → ℝ} {B : ℝ} {t : V}
    (hw : ∀ u v, 0 ≤ w u v) (hdS : ∀ s ∈ S, 0 ≤ dS s)
    (ht : InBudget adj w S dS B t) :
    dTrue adj w S dS t ≤ B := by
  obtain ⟨s, hs, p, hp⟩ := ht
  refine le_trans ?_ hp
  exact csInf_le (costs_bddBelow hw hdS t) ⟨s, hs, p, rfl⟩

/-- A candidate written by a prunable `x` is strictly above the true
distance of any in-budget vertex -- it can never be the value that vertex
settles at. -/
theorem prunable_candidates_miss_inBudget {V : Type u}
    {adj : V → V → Prop} {w : V → V → ℝ} {min_out : V → ℝ} {B : ℝ}
    {L : Labelling V} {x : V} {S : Set V} {dS : V → ℝ} {t : V}
    (hw : ∀ u v, 0 ≤ w u v) (hdS : ∀ s ∈ S, 0 ≤ dS s)
    (hmin : ∀ u v, adj u v → min_out u ≤ w u v)
    (hpr : prunable min_out B L x)
    (hux : adj x t) (ht : InBudget adj w S dS B t) :
    dTrue adj w S dS t < L.val x + w x t := by
  have hgt := prunable_candidates_gt hmin hpr t hux
  have hle := dTrue_le_budget hw hdS ht
  linarith

/-- Prune soundness in walk form: a walk that attains a prunable vertex's
label at `x` costs more than the budget at every vertex after `x`. The
first step out of `x` alone clears `B`, and walk lengths are
non-negative. -/
theorem prunable_snoc_gt {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {dS : V → ℝ} {min_out : V → ℝ} {B : ℝ} {L : Labelling V} {x : V}
    (hmin : ∀ u v, adj u v → min_out u ≤ w u v)
    (hpr : prunable min_out B L x)
    {s t : V} (q : Walk adj s x) (hq : q.cost w dS = L.val x)
    (hstep : adj x t) :
    B < (q.snoc hstep).cost w dS := by
  have hgt : B < L.val x + w x t := prunable_candidates_gt hmin hpr t hstep
  simp only [cost_snoc]
  linarith [hq]

/-- Prune soundness in `dTrue` form: a walk from a seed that attains a
prunable `x`'s label at `x` and then steps to an in-budget `t` costs
strictly more than `B`, hence strictly more than `t`'s true distance --
it is already beaten. So the relaxation `x` would perform is never the
binding case for an in-budget vertex, and skipping `x`'s expansion
changes nothing the contract needs. -/
theorem prunable_never_binding {V : Type u} {adj : V → V → Prop}
    {w : V → V → ℝ} {dS : V → ℝ}
    {min_out : V → ℝ} {B : ℝ} {L : Labelling V} {x : V} {S : Set V}
    (hw : ∀ u v, 0 ≤ w u v) (hdS : ∀ s ∈ S, 0 ≤ dS s)
    (hmin : ∀ u v, adj u v → min_out u ≤ w u v)
    (hpr : prunable min_out B L x)
    {s t : V} (q : Walk adj s x) (hq : q.cost w dS = L.val x)
    (hstep : adj x t) (ht : InBudget adj w S dS B t) :
    dTrue adj w S dS t < (q.snoc hstep).cost w dS := by
  have hgt := prunable_snoc_gt hmin hpr q hq hstep
  have hle := dTrue_le_budget hw hdS ht
  linarith

/-! ## The composition theorem with the prune tier -/

/-- Exactness of a warm-started relaxation phase that skips the prunable
vertices.

This is `composition_exact` with the prune tier on. Two hypotheses move,
and both moves are the prune tier's contract:

* `hExpanded` gains a third disjunct `prunable min_out B L v` -- a live
  vertex is expanded (`v ∈ E`), or warm and untouched, or skipped by the
  prune tier;
* `hSeedE` becomes `hSeedLive` -- the base case needs an in-budget seed
  only to be injected (`live`, labelled at most `dS s`), not expanded: a
  seed can itself be prunable, and then its expansion is skipped too.

Everything else is verbatim `composition_exact`, and so is the
conclusion. The proof is the same induction along optimal walks; the new
case is discharged by `prunable_snoc_gt`: if the predecessor `u` of the
last step of an optimal walk `p` to an in-budget `x` were prunable, then
`p`'s prefix `q` attains `u`'s label (induction hypothesis), so
`p = q.snoc hstep` would cost more than `B` -- contradicting `p`'s cost
being at most `B`. A prunable vertex is therefore never the immediate
predecessor of an in-budget vertex on an optimal walk, and skipping its
expansion removes no relaxation that a witness walk uses. -/
theorem composition_exact_pruned
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ} {min_out : V → ℝ}
    {S : Set V} {dS : V → ℝ} {B : ℝ}
    {L0 L : Labelling V} {E : Set V}
    (hw : ∀ u v, 0 ≤ w u v)
    (hdS : ∀ s ∈ S, 0 ≤ dS s)
    (hmin : ∀ u v, adj u v → min_out u ≤ w u v)
    (hWarm : L0.WarmCovers adj w B)
    (hSound : L.Sound adj w S dS)
    (hSeedLab : ∀ s ∈ S, s ∈ L.live → L.val s ≤ dS s)
    (hSeedLive : ∀ s ∈ S, dS s ≤ B → s ∈ L.live)
    (hExpanded : ∀ v ∈ L.live,
      v ∈ E ∨ (v ∈ L0.live ∧ L.val v = L0.val v) ∨ prunable min_out B L v)
    (_hE : E ⊆ L.live)
    (hExpand : ∀ v ∈ E, ∀ u, adj v u → u ∈ L.live ∧ L.val u ≤ L.val v + w v u)
    (hMono : ∀ x, x ∈ L.live → x ∈ L0.live → L.val x ≤ L0.val x)
    (hLive0 : L0.live ⊆ L.live)
    (hAtt : ∀ u, InBudget adj w S dS B u →
      ∃ s ∈ S, ∃ p : Walk adj s u, p.cost w dS = dTrue adj w S dS u)
    (v : V)
    (hb : InBudget adj w S dS B v) :
    v ∈ L.live ∧ L.val v = dTrue adj w S dS v := by
  -- Walk costs are bounded below, so `dTrue` is a real infimum.
  have hbdd : ∀ y : V,
      BddBelow {t | ∃ s ∈ S, ∃ p : Walk adj s y, t = p.cost w dS} :=
    costs_bddBelow hw hdS
  -- Every live label is at least its true distance: it is a walk cost.
  have hge : ∀ x ∈ L.live, dTrue adj w S dS x ≤ L.val x := by
    intro x hx
    obtain ⟨s1, hs1, r, hr⟩ := hSound x hx
    exact csInf_le (hbdd x) ⟨s1, hs1, r, hr⟩
  -- The inductive step along optimal walks.
  have aux : ∀ (n : ℕ) (x : V) (s0 : V) (p : Walk adj s0 x),
      s0 ∈ S → p.cost w dS ≤ B → p.cost w dS = dTrue adj w S dS x →
      p.elength = n → x ∈ L.live ∧ L.val x = dTrue adj w S dS x := by
    intro n
    induction n with
    | zero =>
      intro x s0 p hs0 hcost hopt hep
      have hxs : x = s0 := (Walk.eq_nil_of_zero p hep).symm
      subst hxs
      have hp : p = .nil := Walk.nil_of_zero p hep
      subst hp
      simp only [Walk.cost, Walk.length_nil, add_zero] at hopt hcost
      have hxlive : x ∈ L.live := hSeedLive x hs0 hcost
      exact ⟨hxlive, le_antisymm
        (by linarith [hSeedLab x hs0 hxlive, hopt]) (hge x hxlive)⟩
    | succ n ih =>
      intro x s0 p hs0 hcost hopt hep
      obtain ⟨u, q, hstep, rfl⟩ := Walk.snoc_of_ne p (by omega)
      have hepq : q.elength = n := by simp at hep; omega
      have hcostq : q.cost w dS ≤ B := by
        simp [Walk.cost, Walk.length_snoc] at hcost ⊢
        linarith [hw u x]
      -- The prefix of an optimal walk is optimal: otherwise extending the
      -- better prefix beats the walk it prefixes.
      have hoptq : q.cost w dS = dTrue adj w S dS u := by
        by_contra hne
        have hle : dTrue adj w S dS u ≤ q.cost w dS :=
          csInf_le (hbdd u) ⟨s0, hs0, q, rfl⟩
        have hlt : dTrue adj w S dS u < q.cost w dS :=
          lt_of_le_of_ne hle (Ne.symm hne)
        obtain ⟨s1, hs1, r, hr⟩ := hAtt u ⟨s0, hs0, q, hcostq⟩
        have hext : dTrue adj w S dS x ≤ (r.snoc hstep).cost w dS :=
          csInf_le (hbdd x) ⟨s1, hs1, r.snoc hstep, rfl⟩
        simp [Walk.cost, Walk.length_snoc] at hext hopt hr hlt
        linarith
      have hu := ih u s0 q hs0 hcostq hoptq hepq
      have hxopt : dTrue adj w S dS x = dTrue adj w S dS u + w u x := by
        simp [Walk.cost, Walk.length_snoc] at hopt hoptq
        linarith
      rcases hExpanded u hu.1 with huE | huW | hpr
      · -- Expanded: one relaxation of `u` closes the step.
        have hx := hExpand u huE x hstep
        exact ⟨hx.1, le_antisymm (by linarith [hx.2, hu.2, hxopt])
          (hge x hx.1)⟩
      · -- Never re-expanded: the warm coverage carries the step.
        have hwalk : L0.val u + w u x ≤ B := by
          linarith [hu.2, hxopt, hcost]
        have hxw := hWarm u huW.1 x
          ⟨.cons hstep .nil, by simpa [Walk.length] using hwalk⟩
        have hxlive := hLive0 hxw.1
        have hxle0 : L0.val x ≤ L0.val u + w u x := by
          simpa [Walk.length] using hxw.2 (.cons hstep .nil)
        exact ⟨hxlive, le_antisymm
          (by linarith [hMono x hxlive hxw.1, hxle0, hu.2, hxopt])
          (hge x hxlive)⟩
      · -- Pruned: impossible on a witness walk. The prefix `q` attains
        -- `u`'s label (`hoptq`, `hu.2`), so the prunable `u` makes the
        -- whole walk cost more than `B` -- contradicting `hcost`.
        have hqlab : q.cost w dS = L.val u := hoptq.trans hu.2.symm
        exact absurd (prunable_snoc_gt hmin hpr q hqlab hstep)
          (not_lt.mpr hcost)
  obtain ⟨s1, hs1, p, hp⟩ := hAtt v hb
  obtain ⟨s2, hs2, w0, hw0⟩ := hb
  have hcostv : p.cost w dS ≤ B := by
    have hle : dTrue adj w S dS v ≤ w0.cost w dS :=
      csInf_le (hbdd v) ⟨s2, hs2, w0, rfl⟩
    linarith [hp]
  exact aux p.elength v s1 p hs1 hcostv hp rfl

/-- The headline claim: on in-budget vertices the pruned phase's answer
equals the unpruned one. Both phases run from the same warm state `L0` on
the same problem; the pruned one may skip expanding the prunable
vertices, the unpruned one expands its whole set `Eu`. Both conclude
`L.val = dTrue` on in-budget vertices -- `composition_exact_pruned` and
`composition_exact` respectively -- so they agree there. -/
theorem pruned_answer_eq_unpruned
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ} {min_out : V → ℝ}
    {S : Set V} {dS : V → ℝ} {B : ℝ}
    {L0 : Labelling V} {Lp Lu : Labelling V} {Ep Eu : Set V}
    (hw : ∀ u v, 0 ≤ w u v)
    (hdS : ∀ s ∈ S, 0 ≤ dS s)
    (hmin : ∀ u v, adj u v → min_out u ≤ w u v)
    (hWarm : L0.WarmCovers adj w B)
    (hAtt : ∀ u, InBudget adj w S dS B u →
      ∃ s ∈ S, ∃ p : Walk adj s u, p.cost w dS = dTrue adj w S dS u)
    -- The pruned phase.
    (hpSound : Lp.Sound adj w S dS)
    (hpSeedLab : ∀ s ∈ S, s ∈ Lp.live → Lp.val s ≤ dS s)
    (hpSeedLive : ∀ s ∈ S, dS s ≤ B → s ∈ Lp.live)
    (hpExpanded : ∀ v ∈ Lp.live,
      v ∈ Ep ∨ (v ∈ L0.live ∧ Lp.val v = L0.val v) ∨ prunable min_out B Lp v)
    (hpE : Ep ⊆ Lp.live)
    (hpExpand : ∀ v ∈ Ep, ∀ u, adj v u → u ∈ Lp.live ∧ Lp.val u ≤ Lp.val v + w v u)
    (hpMono : ∀ x, x ∈ Lp.live → x ∈ L0.live → Lp.val x ≤ L0.val x)
    (hpLive0 : L0.live ⊆ Lp.live)
    -- The unpruned phase.
    (huSound : Lu.Sound adj w S dS)
    (huSeedLab : ∀ s ∈ S, s ∈ Lu.live → Lu.val s ≤ dS s)
    (huExpanded : ∀ v ∈ Lu.live, v ∈ Eu ∨ (v ∈ L0.live ∧ Lu.val v = L0.val v))
    (huSeedE : ∀ s ∈ S, dS s ≤ B → s ∈ Eu)
    (huE : Eu ⊆ Lu.live)
    (huExpand : ∀ v ∈ Eu, ∀ u, adj v u → u ∈ Lu.live ∧ Lu.val u ≤ Lu.val v + w v u)
    (huMono : ∀ x, x ∈ Lu.live → x ∈ L0.live → Lu.val x ≤ L0.val x)
    (huLive0 : L0.live ⊆ Lu.live)
    (t : V) (ht : InBudget adj w S dS B t) :
    Lp.val t = Lu.val t := by
  have hp := composition_exact_pruned hw hdS hmin hWarm hpSound hpSeedLab
    hpSeedLive hpExpanded hpE hpExpand hpMono hpLive0 hAtt t ht
  have hu := composition_exact hw hdS hWarm huSound huSeedLab huExpanded
    huSeedE huE huExpand huMono huLive0 hAtt t ht
  exact hp.2.trans hu.2.symm

end Bms
