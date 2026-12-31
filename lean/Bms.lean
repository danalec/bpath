module

public import Mathlib

/-!
# The composition contract, machine-checked

Formal core of `paper/bpath.tex`, section "The contract, formally":

* the $B$-bounded multi-source problem on a weighted digraph, where a
  seed set `S` carries caller labels `dS` and every walk from a seed
  costs the seed's label plus the walk's weighted length;
* the exactness of a warm-started relaxation phase `L` whose warm state
  `L0` carries the recursive level's coverage -- every warm vertex's
  `B`-ball is warm-labelled no worse than going through that vertex --
  and whose expansion set `E` contains the injected seeds and every
  vertex the phase improved: this is `composition_exact`;
* the unit chain as the verified counter-example to recursing at `B/2`:
  `b_half_chain_counterexample`.

Nothing here depends on the C implementation. Mathlib has
`SimpleGraph.Walk` for undirected unweighted walks and no `Digraph.Walk`,
so the minimal total inductive below is deliberate.
-/

set_option autoImplicit false

namespace Bms

universe u

/-! ## Walks on a weighted digraph -/

/-- Walks over an adjacency relation: vertices of type `V`, one step of
adjacency at a time. Total and junk-free at the edges: `Walk adj u u`
always contains `nil`. -/
public inductive Walk {V : Type u} (adj : V → V → Prop) : V → V → Type u where
  | nil {u : V} : Walk adj u u
  | cons {u v z : V} : adj u v → Walk adj v z → Walk adj u z

namespace Walk

/-- Weighted length: the sum of arc weights along the walk. The `@`
pattern names the arc's endpoints, which the weight function needs. -/
@[expose] public def length {V : Type u} {adj : V → V → Prop} (w : V → V → ℝ) :
    {a b : V} → Walk adj a b → ℝ
  | _, _, .nil => 0
  | _, _, @Walk.cons _ _ u v _ _ p => w u v + length w p

@[simp]
public theorem length_nil {V : Type u} {adj : V → V → Prop} (w : V → V → ℝ)
    {a : V} : length w (Walk.nil : Walk adj a a) = 0 := by rfl

@[simp]
public theorem length_cons {V : Type u} {adj : V → V → Prop} (w : V → V → ℝ)
    {a b c : V} (h : adj a b) (p : Walk adj b c) :
    length w (Walk.cons h p) = w a b + length w p := by rfl

/-- Concatenation of walks. -/
@[expose] public def append {V : Type u} {adj : V → V → Prop} {a b c : V} :
    Walk adj a b → Walk adj b c → Walk adj a c
  | .nil, q => q
  | .cons h p, q => .cons h (append p q)

@[simp]
public theorem length_append {V : Type u} {adj : V → V → Prop} (w : V → V → ℝ)
    {a b c : V} (p : Walk adj a b) (q : Walk adj b c) :
    length w (append p q) = length w p + length w q := by
  induction p with
  | nil => simp [append]
  | cons _ p ih => simp [append, ih, add_assoc]

/-- Adding one step at the end. -/
@[expose] public def snoc {V : Type u} {adj : V → V → Prop} {a b c : V} (p : Walk adj a b)
    (h : adj b c) : Walk adj a c :=
  append p (.cons h .nil)

@[simp]
public theorem length_snoc {V : Type u} {adj : V → V → Prop} (w : V → V → ℝ)
    {a b c : V} (p : Walk adj a b) (h : adj b c) :
    length w (snoc p h) = length w p + w b c := by
  simp [snoc]

/-- Walk lengths are non-negative when the weights are. -/
public theorem length_nonneg {V : Type u} {adj : V → V → Prop} (w : V → V → ℝ)
    (hw : ∀ u v, 0 ≤ w u v) : ∀ {a b : V} (p : Walk adj a b), 0 ≤ p.length w
  | _, _, .nil => by simp
  | _, _, @Walk.cons _ _ u v _ _ p =>
    add_nonneg (hw u v) (length_nonneg w hw p)

/-- Cost of a walk from a seed: the seed's given label plus the walk's
weighted length. -/
@[expose] public def cost {V : Type u} {adj : V → V → Prop} (w : V → V → ℝ) (dS : V → ℝ)
    {a b : V} (p : Walk adj a b) : ℝ :=
  dS a + length w p

/-- Edge count, for the well-founded induction on walks. -/
@[expose] public def elength {V : Type u} {adj : V → V → Prop} :
    {a b : V} → Walk adj a b → ℕ
  | _, _, .nil => 0
  | _, _, .cons _ p => elength p + 1

@[simp]
public theorem elength_nil {V : Type u} {adj : V → V → Prop} {a : V} :
    (Walk.nil : Walk adj a a).elength = 0 := by rfl

@[simp]
public theorem elength_cons {V : Type u} {adj : V → V → Prop} {a b c : V}
    (h : adj a b) (p : Walk adj b c) :
    (Walk.cons h p).elength = p.elength + 1 := by rfl

@[simp]
public theorem elength_append {V : Type u} {adj : V → V → Prop} {a b c : V}
    (p : Walk adj a b) (q : Walk adj b c) :
    (append p q).elength = p.elength + q.elength := by
  induction p with
  | nil => simp [append]
  | cons _ p ih => simp [append, ih, add_assoc]; omega

@[simp]
public theorem elength_snoc {V : Type u} {adj : V → V → Prop} {a b c : V}
    (p : Walk adj a b) (h : adj b c) :
    (snoc p h).elength = p.elength + 1 := by
  simp [snoc]

/-- A loop walk with no edges is empty. -/
public theorem nil_of_zero {V : Type u} {adj : V → V → Prop} {a : V}
    (p : Walk adj a a) (h : p.elength = 0) : p = .nil := by
  cases p with
  | nil => rfl
  | cons _ q => simp [Walk.elength] at h

/-- A walk with no edges connects its endpoints. -/
public theorem eq_nil_of_zero {V : Type u} {adj : V → V → Prop} {a b : V}
    (p : Walk adj a b) (h : p.elength = 0) : a = b := by
  cases p with
  | nil => rfl
  | cons _ q => simp [Walk.elength] at h

/-- A nonempty walk decomposes at its last step. -/
public theorem snoc_of_ne {V : Type u} {adj : V → V → Prop} :
    ∀ {a b : V} (p : Walk adj a b), p.elength ≠ 0 →
      ∃ u : V, ∃ q : Walk adj a u, ∃ h : adj u b, p = q.snoc h := by
  intro a b p
  induction p with
  | nil => intro hh; exact absurd rfl hh
  | cons h q ih =>
    intro hh
    rcases Nat.eq_zero_or_pos q.elength with hq | hq
    · have hb := eq_nil_of_zero q hq
      subst hb
      have hq0 : q = .nil := nil_of_zero q hq
      subst hq0
      exact ⟨_, .nil, h, rfl⟩
    · obtain ⟨u, q', h', rfl⟩ := ih (by omega)
      exact ⟨u, .cons h q', h', rfl⟩

end Walk

/-! ## The B-bounded multi-source problem -/

/-- The true multi-source distance: the least walk cost from any seed.
`sInf` of the empty set is `0`, a deliberate junk value for unreachable
vertices; no statement below speaks about those. -/
@[expose] public noncomputable def dTrue {V : Type u} (adj : V → V → Prop) (w : V → V → ℝ)
    (S : Set V) (dS : V → ℝ) (v : V) : ℝ :=
  sInf {x | ∃ s ∈ S, ∃ p : Walk adj s v, x = p.cost w dS}

/-- `v` is within budget: some seed walk to `v` fits `B`. -/
@[expose] public def InBudget {V : Type u} (adj : V → V → Prop) (w : V → V → ℝ)
    (S : Set V) (dS : V → ℝ) (B : ℝ) (v : V) : Prop :=
  ∃ s ∈ S, ∃ p : Walk adj s v, p.cost w dS ≤ B

/-- A labelling: total values plus a liveness set standing in for the
implementation's `⊥`. Design note: total with junk outside `live`,
rather than an `Option`, per the project's statement style. -/
public structure Labelling (V : Type u) where
  val : V → ℝ
  live : Set V

namespace Labelling

/-- Soundness: every live label is the cost of an actual walk from a
seed, so no label ever falls below `dTrue`. -/
@[expose] public def Sound {V : Type u} (adj : V → V → Prop) (w : V → V → ℝ) (S : Set V)
    (dS : V → ℝ) (L : Labelling V) : Prop :=
  ∀ v ∈ L.live, ∃ s ∈ S, ∃ p : Walk adj s v, L.val v = p.cost w dS

/-- The recursive level's coverage, in the form the proof uses: from
every warm vertex, every vertex reachable within the remaining budget
is warm-live and warm-labelled no worse than going through that warm
vertex. This is what solving the pivots' `B`-balls exactly gives. -/
@[expose] public def WarmCovers {V : Type u} (adj : V → V → Prop) (w : V → V → ℝ)
    (B : ℝ) (L0 : Labelling V) : Prop :=
  ∀ y ∈ L0.live, ∀ t : V, (∃ p : Walk adj y t, L0.val y + p.length w ≤ B) →
    t ∈ L0.live ∧ ∀ p : Walk adj y t, L0.val t ≤ L0.val y + p.length w

end Labelling

/-! ## The composition theorem -/

/-- Exactness of a warm-started relaxation phase.

`L0` is the warm state, `L` the phase's output, `E` the set of expanded
vertices. The hypotheses are the phase contract written out: seeds
within budget are injected and expanded (`hSeedE`, `hSeedLab`), every
live vertex was either expanded or left at its warm value (`hExpanded`),
expanded vertices relax their out-arcs (`hExpand`), the phase never
raises a warm label (`hMono`) and never unlabels (`hLive0`), labels stay
walk costs (`hSound`), in-budget distances are attained (`hAtt` -- true
on finite graphs), and the warm state carries the recursive level's
coverage (`hWarm`).

Conclusion: every in-budget vertex is live at its true distance. The
proof is the paper's argument in inductive form: along an optimal walk,
each predecessor is exact by the induction hypothesis (strictly smaller
walk) or is the seed, and one arc of propagation closes the step --
through the expansion set, or through the warm coverage when the
predecessor is never re-expanded. The budget handed down is `B`; at
`B/2` the coverage hypothesis is what fails, as
`b_half_chain_counterexample` shows. -/
public theorem composition_exact
    {V : Type u} {adj : V → V → Prop} {w : V → V → ℝ}
    {S : Set V} {dS : V → ℝ} {B : ℝ}
    {L0 L : Labelling V} {E : Set V}
    (hw : ∀ u v, 0 ≤ w u v)
    (hdS : ∀ s ∈ S, 0 ≤ dS s)
    (hWarm : L0.WarmCovers adj w B)
    (hSound : L.Sound adj w S dS)
    (hSeedLab : ∀ s ∈ S, s ∈ L.live → L.val s ≤ dS s)
    (hExpanded : ∀ v ∈ L.live, v ∈ E ∨ (v ∈ L0.live ∧ L.val v = L0.val v))
    (hSeedE : ∀ s ∈ S, dS s ≤ B → s ∈ E)
    (hE : E ⊆ L.live)
    (hExpand : ∀ v ∈ E, ∀ u, adj v u → u ∈ L.live ∧ L.val u ≤ L.val v + w v u)
    (hMono : ∀ x, x ∈ L.live → x ∈ L0.live → L.val x ≤ L0.val x)
    (hLive0 : L0.live ⊆ L.live)
    (hAtt : ∀ u, InBudget adj w S dS B u →
      ∃ s ∈ S, ∃ p : Walk adj s u, p.cost w dS = dTrue adj w S dS u)
    (v : V)
    (hb : InBudget adj w S dS B v) :
    v ∈ L.live ∧ L.val v = dTrue adj w S dS v := by
  -- Walk lengths are non-negative, so all walk costs are bounded below.
  have hlen0 : ∀ {a b : V} (p : Walk adj a b), 0 ≤ p.length w :=
    Walk.length_nonneg w hw
  have hbdd : ∀ y : V,
      BddBelow {t | ∃ s ∈ S, ∃ p : Walk adj s y, t = p.cost w dS} := by
    intro y
    refine ⟨0, ?_⟩
    rintro t ⟨s, hs, r, rfl⟩
    simp only [Walk.cost]
    linarith [hdS s hs, hlen0 r]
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
      have hxlive : x ∈ L.live := hE (hSeedE x hs0 hcost)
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
      cases hExpanded u hu.1 with
      | inl huE =>
        have hx := hExpand u huE x hstep
        exact ⟨hx.1, le_antisymm (by linarith [hx.2, hu.2, hxopt])
          (hge x hx.1)⟩
      | inr huW =>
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
  obtain ⟨s1, hs1, p, hp⟩ := hAtt v hb
  obtain ⟨s2, hs2, w0, hw0⟩ := hb
  have hcostv : p.cost w dS ≤ B := by
    have hle : dTrue adj w S dS v ≤ w0.cost w dS :=
      csInf_le (hbdd v) ⟨s2, hs2, w0, rfl⟩
    linarith [hp]
  exact aux p.elength v s1 p hs1 hcostv hp rfl

/-! ## The B/2 counter-example -/

/-- The unit chain `s → v₁ → v₂ → v₃`: four vertices, three unit arcs,
one seed at `s` with given label `0`, budget `B = 3`. -/
public inductive Chain4 where
  | s | v1 | v2 | v3
  deriving DecidableEq

/-- Chain adjacency: `s → v₁ → v₂ → v₃` and nothing else. A decidable
propositional formula, so the instance below is automatic. -/
@[expose] public def chainAdj (a b : Chain4) : Prop :=
  (a = .s ∧ b = .v1) ∨ (a = .v1 ∧ b = .v2) ∨ (a = .v2 ∧ b = .v3)

public instance : DecidableRel chainAdj := by
  intro a b
  simp only [chainAdj]
  infer_instance

/-- Unit weights on the chain. -/
@[expose] public def chainW (_ _ : Chain4) : ℝ := 1

/-- The seed set is the single vertex `s`. -/
@[expose] public def chainSeeds : Set Chain4 := {Chain4.s}

/-- The seed label: `0` at `s`, junk elsewhere. -/
@[expose] public def chainDS : Chain4 → ℝ
  | .s => 0
  | _ => 0

/-- The warm state the recursive level leaves at `B/2 = 3/2`: it labels
`s` and `v₁` (distances 0 and 1 both fit) and stops there. Values
outside `live` are junk. -/
@[expose] public def chainWarm : Labelling Chain4 where
  val := fun
    | .s => 0
    | .v1 => 1
    | .v2 => 100
    | .v3 => 100
  live := {Chain4.s, Chain4.v1}

/-- The phase's output when the warm vertices are never improved and
therefore never re-expanded: nothing moves. -/
@[expose] public def chainFinal : Labelling Chain4 := chainWarm

/-- Only the seed is expanded: it is injected, and nothing it writes
improves a warm label. -/
@[expose] public def chainE : Set Chain4 := {Chain4.s}

/-- The chain's only walk shape from `s` to `v₂` has length 2: the graph
is a four-vertex path and `s → v₁ → v₂` is the only way through. -/
public theorem length_walk_s_v2 (p : Walk chainAdj Chain4.s Chain4.v2) :
    p.length chainW = 2 := by
  cases p with
  | cons h q =>
    -- h : chainAdj Chain4.s ?a, so the step out of s goes to v₁.
    simp [chainAdj] at h
    subst h
    cases q with
    | cons h2 q2 =>
      -- h2 : chainAdj Chain4.v1 ?b, so the step out of v₁ goes to v₂.
      simp [chainAdj] at h2
      subst h2
      cases q2 with
      | nil => norm_num [Walk.length, chainW]
      | cons h3 q3 =>
        -- h3 : chainAdj Chain4.v2 ?c, so ?c = v₃, and v₃ has no
        -- outgoing step to close the walk.
        simp [chainAdj] at h3
        subst h3
        cases q3 with
        | cons h4 _ => simp [chainAdj] at h4

/-- The chain with `B = 3`: the true distance of `v₂` is 2. -/
public theorem chain_dTrue_v2 :
    dTrue chainAdj chainW chainSeeds chainDS Chain4.v2 = 2 := by
  have hset :
      {x | ∃ s0 ∈ chainSeeds, ∃ p : Walk chainAdj s0 Chain4.v2,
        x = p.cost chainW chainDS} = ({2} : Set ℝ) := by
    ext x
    constructor
    · rintro ⟨ss, hs, p, rfl⟩
      simp only [chainSeeds, Set.mem_singleton_iff] at hs
      subst hs
      have hlen := length_walk_s_v2 p
      norm_num [Walk.cost, chainDS, hlen]
    · rintro hx
      simp only [Set.mem_singleton_iff] at hx
      subst hx
      have h1 : chainAdj Chain4.s Chain4.v1 := by simp [chainAdj]
      have h2 : chainAdj Chain4.v1 Chain4.v2 := by simp [chainAdj]
      exact ⟨.s, by simp [chainSeeds], .cons h1 (.cons h2 .nil), by
        norm_num [Walk.cost, Walk.length, chainW, chainDS]⟩
  simp [dTrue, hset]

/-- The verified counter-example: the warm state left by recursing at
`B/2` is sound and covers at `B/2 = 3/2`, `v₂` is in budget at `B = 3`,
and the phase's fixpoint leaves `v₂` unlabelled. Halving the budget
drops an in-budget vertex. -/
public theorem b_half_chain_counterexample :
    chainWarm.Sound chainAdj chainW chainSeeds chainDS ∧
    InBudget chainAdj chainW chainSeeds chainDS 3 Chain4.v2 ∧
    Chain4.v2 ∉ chainFinal.live := by
  refine ⟨?_, ?_, ?_⟩
  · -- Soundness of the warm state: s and v₁ are walk costs from the seed.
    show ∀ v ∈ chainWarm.live, _
    intro v hv
    have hv : v = .s ∨ v = .v1 := by
      simpa [chainWarm] using hv
    rcases hv with rfl | rfl
    · refine ⟨.s, by simp [chainSeeds], .nil, ?_⟩
      simp [chainWarm, Walk.cost, Walk.length, chainDS]
    · have h : chainAdj Chain4.s Chain4.v1 := by simp [chainAdj]
      refine ⟨.s, by simp [chainSeeds], .cons h .nil, ?_⟩
      simp [chainWarm, Walk.cost, Walk.length, chainW, chainDS]
  · -- v₂ is in budget at B = 3: the walk s → v₁ → v₂ costs 2.
    have h1 : chainAdj Chain4.s Chain4.v1 := by simp [chainAdj]
    have h2 : chainAdj Chain4.v1 Chain4.v2 := by simp [chainAdj]
    refine ⟨.s, by simp [chainSeeds], .cons h1 (.cons h2 .nil), ?_⟩
    norm_num [Walk.cost, Walk.length, chainW, chainDS]
  · -- The phase output never labels v₂.
    simp [chainFinal, chainWarm]

end Bms
