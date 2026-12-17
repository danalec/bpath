module

public import Bms

/-!
# Compose: a committing sampler discharges the composition's coverage

The end-to-end claim of the plan to transplant a committing FindPivots
into the Dial-based composition (`paper/bpath.tex`, section "The
Composition, and What It Computes"): if the recursive level's pivots are
covered by `k` rounds of committed relaxation -- the sampler commits
exact labels -- then the hypotheses of `Bms.composition_exact` hold at
the **same** budget `B`, and the composition is exact on every in-budget
vertex.

* `Labelling.CommittedExact` states the sampler-side property this file
  consumes: the `k` rounds leave a warm state whose labels are committed
  exact labels and whose warm vertices cover their remaining-budget
  balls.
* `warmCovers_of_committedExact` discharges `hWarm`
  (`Labelling.WarmCovers`) of `composition_exact` from that property.
* `composition_exact_of_rounds` is the end-to-end claim: the phase's
  output `L` is exact on every in-budget vertex, at the same budget `B`.
* `committedExact_anti` and `composition_exact_of_rounds_ge` record the
  budget corollary: coverage at any hand-down budget `B' ≥ B` suffices at
  `B` -- in particular the unchanged hand-down `B' = B` the composition
  uses. The inequality cannot be reversed; `Bms.b_half_chain_counterexample`
  is the verified `B/2` failure.

The sampler-side property is stated locally, on purpose: the round
mechanics live in `Rounds.lean` and are owned elsewhere; this file needs
only what the rounds *establish* about the warm state. Nothing here
depends on the C implementation.
-/

set_option autoImplicit false

namespace Bms

universe u

namespace Labelling

/-- What the `k` rounds of committed relaxation establish about the warm
state `L0` they leave behind -- the sampler side of the recursive level's
coverage obligation.

* the sampler **commits exact labels**: every warm label is the cost of an
  actual walk from a seed (`Sound`) and equals that vertex's true value;
* the rounds **cover the pivots' remaining-budget balls**: every in-budget
  vertex reachable through a warm vertex within the remaining budget is
  warm-live and warm-labelled at its true value.

This is what the published FindPivots buys by committing the labels its
rounds compute, and what the composition needs in place of solving the
pivots' `B`-balls at the level below. -/
@[expose] public def CommittedExact {V : Type u} (adj : V → V → Prop) (w : V → V → ℝ)
    (S : Set V) (dS : V → ℝ) (B : ℝ) (L0 : Labelling V) : Prop :=
  (L0.Sound adj w S dS ∧ ∀ y ∈ L0.live, L0.val y = dTrue adj w S dS y) ∧
  (∀ y ∈ L0.live, ∀ t : V,
    (∃ p : Walk adj y t, L0.val y + p.length w ≤ B) →
    InBudget adj w S dS B t →
    t ∈ L0.live ∧ L0.val t = dTrue adj w S dS t)

end Labelling

/-- The sampler's exactness is the recursive level's coverage: the `k`
rounds of committed relaxation discharge `hWarm` of `composition_exact`
at the **same** budget `B`. From every warm vertex, every vertex
reachable within the remaining budget is warm-live and warm-labelled no
worse than going through that vertex -- so a phase that never re-expands
a warm vertex is still exact past it. -/
public theorem warmCovers_of_committedExact
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S : Set V} {dS : V → ℝ} {B : ℝ} {L0 : Labelling V}
    (hw : ∀ u v, 0 ≤ w u v) (hdS : ∀ s ∈ S, 0 ≤ dS s)
    (h : L0.CommittedExact adj w S dS B) :
    L0.WarmCovers adj w B := by
  obtain ⟨⟨hSound, hExact⟩, hCover⟩ := h
  intro y hy t hp
  obtain ⟨p0, hp0⟩ := hp
  -- The sampler committed `y`'s label as an actual walk cost from a seed.
  obtain ⟨s, hs, q, hq⟩ := hSound y hy
  -- So every vertex in `y`'s remaining-budget ball is in budget: the walk
  -- `q` to `y` followed by `p0` to `t` costs `L0.val y + p0.length w ≤ B`.
  have htB : InBudget adj w S dS B t := by
    refine ⟨s, hs, q.append p0, ?_⟩
    have hqp0 : (q.append p0).cost w dS = L0.val y + p0.length w := by
      simp only [Walk.cost, Walk.length_append] at hq ⊢
      linarith
    linarith
  -- The rounds covered it: `t` is warm-live at its true value.
  obtain ⟨ht, hte⟩ := hCover y hy t ⟨p0, hp0⟩ htB
  refine ⟨ht, ?_⟩
  intro p
  -- Every walk to `y` extended by `p` is a walk to `t`, so the true value
  -- at `t` is at most going through `y` along `p`.
  have hbb : BddBelow {x | ∃ s0 ∈ S, ∃ r : Walk adj s0 t, x = r.cost w dS} := by
    refine ⟨0, ?_⟩
    rintro x ⟨s0, hs0, r, rfl⟩
    simp only [Walk.cost]
    linarith [hdS s0 hs0, Walk.length_nonneg w hw r]
  have hle : dTrue adj w S dS t ≤ (q.append p).cost w dS := by
    exact csInf_le hbb ⟨s, hs, q.append p, rfl⟩
  have hqc : (q.append p).cost w dS = L0.val y + p.length w := by
    simp only [Walk.cost, Walk.length_append] at hq ⊢
    linarith
  linarith [hte, hle, hqc]

/-- Coverage is antitone in the budget: commits exact at `B'` are exact
at every `B ≤ B'` -- the ball and the in-budget qualifier at `B` are both
contained in those at `B'`. -/
public theorem committedExact_anti
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S : Set V} {dS : V → ℝ} {B B' : ℝ} {L0 : Labelling V}
    (h : L0.CommittedExact adj w S dS B') (hle : B ≤ B') :
    L0.CommittedExact adj w S dS B := by
  obtain ⟨⟨hSound, hExact⟩, hCover⟩ := h
  refine ⟨⟨hSound, hExact⟩, ?_⟩
  intro y hy t hp htB
  obtain ⟨p, hp⟩ := hp
  obtain ⟨s, hs, r, hr⟩ := htB
  exact hCover y hy t ⟨p, by linarith⟩ ⟨s, hs, r, by linarith⟩

/-- The end-to-end claim: transplanting a committing FindPivots into the
Dial-based composition. If the recursive level's pivots are covered by
`k` rounds of committed relaxation whose commits are exact labels
(`hRounds`), then the hypotheses of `composition_exact` hold at the
**same** budget `B` -- `hWarm` is discharged from the sampler's exactness
by `warmCovers_of_committedExact` -- and the composition's output `L`,
satisfying the phase contract of `composition_exact`, is exact on every
in-budget vertex. This is the paper's Proposition "Composition at the
same budget" specialised to the committing sampler. -/
public theorem composition_exact_of_rounds
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S : Set V} {dS : V → ℝ} {B : ℝ}
    {L0 L : Labelling V} {E : Set V}
    (hw : ∀ u v, 0 ≤ w u v)
    (hdS : ∀ s ∈ S, 0 ≤ dS s)
    (hRounds : L0.CommittedExact adj w S dS B)
    (hSound : L.Sound adj w S dS)
    (hSeedLab : ∀ s ∈ S, s ∈ L.live → L.val s ≤ dS s)
    (hExpanded : ∀ v ∈ L.live, v ∈ E ∨ (v ∈ L0.live ∧ L.val v = L0.val v))
    (hSeedE : ∀ s ∈ S, dS s ≤ B → s ∈ E)
    (hE : E ⊆ L.live)
    (hExpand : ∀ v ∈ E, ∀ u, adj v u → u ∈ L.live ∧ L.val u ≤ L.val v + w v u)
    (hMono : ∀ x, x ∈ L.live → x ∈ L0.live → L.val x ≤ L0.val x)
    (hLive0 : L0.live ⊆ L.live)
    (hAtt : ∀ u, InBudget adj w S dS B u →
      ∃ s ∈ S, ∃ p : Walk adj s u, p.cost w dS = dTrue adj w S dS u) :
    ∀ v : V, InBudget adj w S dS B v →
      v ∈ L.live ∧ L.val v = dTrue adj w S dS v := by
  intro v hv
  exact composition_exact hw hdS (warmCovers_of_committedExact hw hdS hRounds)
    hSound hSeedLab hExpanded hSeedE hE hExpand hMono hLive0 hAtt v hv

/-- The budget-increment corollary. The recursion hands down the **same**
budget `B` -- "the budget handed down is `B`" -- and the conclusion then
holds at `B` by `composition_exact_of_rounds`. More generally it survives
any hand-down budget `B' ≥ B`: coverage at a larger budget covers every
smaller one (`committedExact_anti`). The inequality cannot be reversed,
and that is the whole reason `B/2` is forbidden: recursing at `B/2`
covers at `B/2 < B` and drops in-budget vertices, as
`Bms.b_half_chain_counterexample` verifies on the unit chain
`s → v₁ → v₂ → v₃` with `B = 3`, `B/2 = 3/2` -- `v₂` is in budget and the
phase's fixpoint leaves it unlabelled. -/
public theorem composition_exact_of_rounds_ge
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S : Set V} {dS : V → ℝ} {B B' : ℝ}
    {L0 L : Labelling V} {E : Set V}
    (hw : ∀ u v, 0 ≤ w u v)
    (hdS : ∀ s ∈ S, 0 ≤ dS s)
    (hge : B ≤ B')
    (hRounds : L0.CommittedExact adj w S dS B')
    (hSound : L.Sound adj w S dS)
    (hSeedLab : ∀ s ∈ S, s ∈ L.live → L.val s ≤ dS s)
    (hExpanded : ∀ v ∈ L.live, v ∈ E ∨ (v ∈ L0.live ∧ L.val v = L0.val v))
    (hSeedE : ∀ s ∈ S, dS s ≤ B → s ∈ E)
    (hE : E ⊆ L.live)
    (hExpand : ∀ v ∈ E, ∀ u, adj v u → u ∈ L.live ∧ L.val u ≤ L.val v + w v u)
    (hMono : ∀ x, x ∈ L.live → x ∈ L0.live → L.val x ≤ L0.val x)
    (hLive0 : L0.live ⊆ L.live)
    (hAtt : ∀ u, InBudget adj w S dS B u →
      ∃ s ∈ S, ∃ p : Walk adj s u, p.cost w dS = dTrue adj w S dS u) :
    ∀ v : V, InBudget adj w S dS B v →
      v ∈ L.live ∧ L.val v = dTrue adj w S dS v := by
  exact composition_exact_of_rounds hw hdS (committedExact_anti hRounds hge)
    hSound hSeedLab hExpanded hSeedE hE hExpand hMono hLive0 hAtt

end Bms
