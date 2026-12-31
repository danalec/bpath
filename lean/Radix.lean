module

public import Bms

set_option autoImplicit false

/-!
# Radix: signed IEEE-754 order bijection, base-2^r Radix Heap, and hybrid dispatch

Machine-checked foundations for the Base-16 IEEE-754 monotone Radix Heap
executor (`src/bpath_dial.c`, `weight_to_ord64`, `radix_push`, `run_heap_phase`)
and its composition with the circular ring under the two-executor dispatch:

1. `ieeeOrd` models the signed IEEE-754 order-preserving bijection
   `weight_to_ord64` for any bit-width `W ≥ 1` (covering both 64-bit `double`
   and 32-bit `float`), canonicalizing `-0` to `+0`, preserving `<` (`ieeeOrd_strictMono`),
   and mapping into `[0, 2 ^ W)` (`ieeeOrd_lt_pow`) injectively (`ieeeOrd_inj`).
2. Parametric Base-`2^r` Radix Heap invariants over `(r, m, g, d, x)`:
   * `radixDigit_pos_of_inBucket`: every non-`b0` bucket holds `1 ≤ d < 2^r`;
   * `radix_bucket_exists`: any pair `m < x < 2^(r * G)` has a group placement `g < G`;
   * `radix_bucket_order_lt`: lexicographic bucket order `(g₁, d₁) < (g₂, d₂)` implies `x < y`;
   * `radix_min_bucket_is_global_min`: minimum live key in the smallest non-empty bucket
     is a global minimum across all buckets;
   * `radix_bucket_preserved_above`: advancing `r_last` to `m'` in bucket `(g, d)` preserves
     the exact `(g₂, d₂)` placement of every key in any higher bucket;
   * `radix_strict_descent`: every key `x > m'` in the drained bucket `(g, d)` strictly
     descends to a group `g' < g` upon reinsertion around `m'`;
   * `radix_descent_bound`: any strictly descending group chain starting below `G` has length
     `< G` (instantiated to `16` groups for 64-bit doubles and `8` groups for 32-bit floats
     under radix width `r = 4`).
3. `two_executor_exact`: dispatching a bounded multi-source phase to either
   the circular ring or the Base-16 Radix Heap over `Bms.composition_exact` yields
   exact shortest-path labels for every in-budget vertex.
-/

namespace Bms

section IEEE754

/-- Canonicalize `-0` (`neg = true, mag = 0`) to `+0` (`false`), matching
    `if (x == 0.0) x = 0.0;` in `weight_to_ord64` (`src/bpath_dial.c`). -/
@[expose] public def canonNeg (neg : Bool) (mag : ℕ) : Bool :=
  if mag = 0 then false else neg

/-- Order-preserving bijection from finite IEEE-754 bit representations
    `(neg, mag)` with `mag < 2 ^ (W - 1)` to `[0, 2 ^ W)`.
    Non-negative numbers map to `2 ^ (W - 1) + mag`; strictly negative numbers
    map via ones' complement to `(2 ^ (W - 1) - 1) - mag`. -/
@[expose] public def ieeeOrd (W : ℕ) (neg : Bool) (mag : ℕ) : ℕ :=
  if canonNeg neg mag then (2 ^ (W - 1) - 1) - mag else 2 ^ (W - 1) + mag

/-- Total strict order on finite IEEE-754 representations where `-0` equals `+0`. -/
@[expose] public def floatLt (neg₁ : Bool) (mag₁ : ℕ) (neg₂ : Bool) (mag₂ : ℕ) : Prop :=
  match canonNeg neg₁ mag₁, canonNeg neg₂ mag₂ with
  | true, false => True
  | false, true => False
  | true, true => mag₂ < mag₁
  | false, false => mag₁ < mag₂

/-- `ieeeOrd W neg mag` fits inside `2 ^ W` bits for any width `W ≥ 1`. -/
public theorem ieeeOrd_lt_pow {W : ℕ} (hW : 1 ≤ W) (neg : Bool) {mag : ℕ}
    (hmag : mag < 2 ^ (W - 1)) : ieeeOrd W neg mag < 2 ^ W := by
  have hpow : 2 ^ W = 2 ^ (W - 1) + 2 ^ (W - 1) := by
    have hsplit : W = (W - 1) + 1 := by omega
    conv_lhs => rw [hsplit, Nat.pow_succ]
    omega
  have hpos : 1 ≤ 2 ^ (W - 1) := Nat.one_le_two_pow
  unfold ieeeOrd
  cases canonNeg neg mag
  · simp only [Bool.false_eq_true, ↓reduceIte]
    omega
  · simp only [↓reduceIte]
    omega

/-- `ieeeOrd` is strictly order-preserving on finite IEEE-754 bit-patterns. -/
public theorem ieeeOrd_strictMono {W : ℕ} (neg₁ : Bool) {mag₁ : ℕ}
    (h1 : mag₁ < 2 ^ (W - 1)) (neg₂ : Bool) {mag₂ : ℕ} (h2 : mag₂ < 2 ^ (W - 1)) :
    ieeeOrd W neg₁ mag₁ < ieeeOrd W neg₂ mag₂ ↔ floatLt neg₁ mag₁ neg₂ mag₂ := by
  have hpos : 1 ≤ 2 ^ (W - 1) := Nat.one_le_two_pow
  unfold ieeeOrd floatLt
  cases hcn1 : canonNeg neg₁ mag₁ <;> cases hcn2 : canonNeg neg₂ mag₂ <;> simp <;> omega

/-- `ieeeOrd` is injective modulo canonical `-0 = +0`. -/
public theorem ieeeOrd_inj {W : ℕ} {neg₁ neg₂ : Bool} {mag₁ mag₂ : ℕ}
    (h1 : mag₁ < 2 ^ (W - 1)) (h2 : mag₂ < 2 ^ (W - 1))
    (heq : ieeeOrd W neg₁ mag₁ = ieeeOrd W neg₂ mag₂) :
    canonNeg neg₁ mag₁ = canonNeg neg₂ mag₂ ∧ mag₁ = mag₂ := by
  have hpos : 1 ≤ 2 ^ (W - 1) := Nat.one_le_two_pow
  unfold ieeeOrd at heq
  cases hcn1 : canonNeg neg₁ mag₁ <;> cases hcn2 : canonNeg neg₂ mag₂
  · simp [hcn1, hcn2] at heq
    exact ⟨rfl, by omega⟩
  · simp [hcn1, hcn2] at heq
    omega
  · simp [hcn1, hcn2] at heq
    omega
  · simp [hcn1, hcn2] at heq
    exact ⟨rfl, by omega⟩

end IEEE754

section RadixHeap

/-- Radix-`2^r` prefix of `x` above group `g`: `x / 2 ^ (r * g)`. -/
@[expose] public def radixPrefix (r g x : ℕ) : ℕ :=
  x / 2 ^ (r * g)

/-- Radix-`2^r` digit of `x` at group `g`: `(x / 2 ^ (r * g)) % 2 ^ r`. -/
@[expose] public def radixDigit (r g x : ℕ) : ℕ :=
  (x / 2 ^ (r * g)) % 2 ^ r

/-- Placement invariant for key `x > m` in bucket `(g, d)` relative to current
    minimum `m`: `g` is the highest differing radix-`2^r` group and `d` is `x`'s
    digit at `g`, matching `g = bsr(x ^ m) / r` and `d = (x >> (r * g)) & (2^r - 1)`. -/
@[expose] public def InRadixBucket (r m g d x : ℕ) : Prop :=
  m < x ∧
  radixPrefix r (g + 1) x = radixPrefix r (g + 1) m ∧
  radixDigit r g x = d ∧
  radixDigit r g m < d

/-- Lexicographic order on non-zero bucket coordinates `(g, d)`. -/
@[expose] public def radixLexLt (g₁ d₁ g₂ d₂ : ℕ) : Prop :=
  g₁ < g₂ ∨ (g₁ = g₂ ∧ d₁ < d₂)

private theorem radixPrefix_succ (r g x : ℕ) :
    radixPrefix r (g + 1) x = radixPrefix r g x / 2 ^ r := by
  unfold radixPrefix
  have hmul : r * (g + 1) = r * g + r := by ring
  rw [hmul, Nat.pow_add, Nat.div_div_eq_div_mul]

private theorem radixPrefix_step (r g x : ℕ) :
    radixPrefix r g x = 2 ^ r * radixPrefix r (g + 1) x + radixDigit r g x := by
  rw [radixPrefix_succ]
  unfold radixPrefix radixDigit
  exact (Nat.div_add_mod (x / 2 ^ (r * g)) (2 ^ r)).symm

private theorem radixPrefix_eq_of_le {r g₁ g₂ x y : ℕ} (hle : g₁ ≤ g₂)
    (heq : radixPrefix r g₁ x = radixPrefix r g₁ y) :
    radixPrefix r g₂ x = radixPrefix r g₂ y := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hle
  induction k with
  | zero => simpa using heq
  | succ k ih =>
      rw [← Nat.add_assoc, radixPrefix_succ, radixPrefix_succ]
      rw [ih (Nat.le_add_right g₁ k)]

private theorem radixPrefix_le_of_le (r g : ℕ) {x y : ℕ} (hle : x ≤ y) :
    radixPrefix r g x ≤ radixPrefix r g y :=
  Nat.div_le_div_right hle

private theorem lt_of_radixPrefix_lt {r g x y : ℕ}
    (hlt : radixPrefix r g x < radixPrefix r g y) : x < y := by
  by_contra hnot
  have hle : y ≤ x := Nat.le_of_not_gt hnot
  have hdiv : radixPrefix r g y ≤ radixPrefix r g x := radixPrefix_le_of_le r g hle
  omega

/-- Every key in a non-`b0` bucket has digit `1 ≤ d < 2^r`, matching
    `assert(dig > 0 && dig < 16)` in `radix_push`. -/
public theorem radixDigit_pos_of_inBucket {r m g d x : ℕ}
    (hx : InRadixBucket r m g d x) : 1 ≤ d ∧ d < 2 ^ r := by
  rcases hx with ⟨_, _, rfl, hdm⟩
  have hpos : 0 < 2 ^ r := Nat.pow_pos (by omega)
  exact ⟨by omega, Nat.mod_lt _ hpos⟩

/-- Every pair `m < x < 2 ^ (r * G)` lands in a valid bucket `g < G`. -/
public theorem radix_bucket_exists {r G m x : ℕ} (_hr : 1 ≤ r)
    (hmx : m < x) (hx : x < 2 ^ (r * G)) :
    ∃ g d, g < G ∧ InRadixBucket r m g d x := by
  classical
  have hG_pref : radixPrefix r G x = radixPrefix r G m := by
    unfold radixPrefix
    have hmx_lt : m < 2 ^ (r * G) := Nat.lt_trans hmx hx
    rw [Nat.div_eq_of_lt hx, Nat.div_eq_of_lt hmx_lt]
  have hGpos : 1 ≤ G := by
    by_contra hnot
    have hG0 : G = 0 := by omega
    subst hG0
    simp at hx
    omega
  have hex : ∃ k : ℕ, radixPrefix r (k + 1) x = radixPrefix r (k + 1) m :=
    ⟨G - 1, by simpa [Nat.sub_add_cancel hGpos] using hG_pref⟩
  let g := Nat.find hex
  have hg_spec : radixPrefix r (g + 1) x = radixPrefix r (g + 1) m := Nat.find_spec hex
  have hg_le : g ≤ G - 1 := Nat.find_le (by simpa [Nat.sub_add_cancel hGpos] using hG_pref)
  have hg_lt_G : g < G := by omega
  have hg_ne : radixPrefix r g x ≠ radixPrefix r g m := by
    cases hgc : g with
    | zero =>
        unfold radixPrefix
        simpa [Nat.mul_zero, Nat.pow_zero, Nat.div_one] using Nat.ne_of_gt hmx
    | succ j =>
        have hlt_j : j < g := by omega
        simpa [hgc] using Nat.find_min hex hlt_j
  have hle_pref : radixPrefix r g m ≤ radixPrefix r g x :=
    radixPrefix_le_of_le r g (Nat.le_of_lt hmx)
  have hlt_pref : radixPrefix r g m < radixPrefix r g x := by omega
  rw [radixPrefix_step r g m, radixPrefix_step r g x, hg_spec] at hlt_pref
  have hdig : radixDigit r g m < radixDigit r g x := by omega
  exact ⟨g, radixDigit r g x, hg_lt_G, hmx, hg_spec, rfl, hdig⟩

/-- Lexicographic bucket order is faithful to unsigned key order `<`. -/
public theorem radix_bucket_order_lt {r m g₁ d₁ g₂ d₂ x y : ℕ}
    (hx : InRadixBucket r m g₁ d₁ x) (hy : InRadixBucket r m g₂ d₂ y)
    (hlex : radixLexLt g₁ d₁ g₂ d₂) : x < y := by
  rcases hx with ⟨_, hpx, rfl, _⟩
  rcases hy with ⟨_, hpy, rfl, hdmy⟩
  rcases hlex with hglt | ⟨rfl, hdlt⟩
  · have hge : g₁ + 1 ≤ g₂ := hglt
    have hxm : radixPrefix r g₂ x = radixPrefix r g₂ m :=
      radixPrefix_eq_of_le hge hpx
    have hmy_pref : radixPrefix r g₂ m < radixPrefix r g₂ y := by
      rw [radixPrefix_step r g₂ m, radixPrefix_step r g₂ y, hpy]
      omega
    exact lt_of_radixPrefix_lt (by rw [hxm]; exact hmy_pref)
  · have hpxy : radixPrefix r (g₁ + 1) x = radixPrefix r (g₁ + 1) y := hpx.trans hpy.symm
    have hlt_pref : radixPrefix r g₁ x < radixPrefix r g₁ y := by
      rw [radixPrefix_step r g₁ x, radixPrefix_step r g₁ y, hpxy]
      omega
    exact lt_of_radixPrefix_lt hlt_pref

/-- The minimum key `m'` of the lexicographically smallest non-empty bucket `(g, d)`
    is a global minimum among all keys currently placed across all buckets. -/
public theorem radix_min_bucket_is_global_min {r m g d m' : ℕ}
    (Live : ℕ → ℕ → ℕ → Prop)
    (hIn : ∀ g₂ d₂ y, Live g₂ d₂ y → InRadixBucket r m g₂ d₂ y)
    (hSmallest : ∀ g₂ d₂ y, Live g₂ d₂ y → ¬ radixLexLt g₂ d₂ g d)
    (hm'_live : Live g d m')
    (hBucketMin : ∀ y, Live g d y → m' ≤ y)
    {g₂ d₂ y : ℕ} (hy : Live g₂ d₂ y) : m' ≤ y := by
  by_cases hsame : g₂ = g ∧ d₂ = d
  · rcases hsame with ⟨rfl, rfl⟩
    exact hBucketMin y hy
  · have hnot := hSmallest g₂ d₂ y hy
    have hlex : radixLexLt g d g₂ d₂ := by
      unfold radixLexLt at hnot ⊢
      omega
    exact Nat.le_of_lt
      (radix_bucket_order_lt (hIn g d m' hm'_live) (hIn g₂ d₂ y hy) hlex)

/-- Advancing `r_last` from `m` to `m'` inside bucket `(g, d)` preserves the exact
    `(g₂, d₂)` bucket placement of every key `y` residing in a strictly later
    bucket `radixLexLt g d g₂ d₂` (because `InRadixBucket` stores `y`'s own digit). -/
public theorem radix_bucket_preserved_above {r m g d m' g₂ d₂ y : ℕ}
    (hm' : InRadixBucket r m g d m') (hy : InRadixBucket r m g₂ d₂ y)
    (hlex : radixLexLt g d g₂ d₂) : InRadixBucket r m' g₂ d₂ y := by
  have hm'y : m' < y := radix_bucket_order_lt hm' hy hlex
  rcases hm' with ⟨_, hpm', hdm', _⟩
  rcases hy with ⟨_, hpy, rfl, hdmy⟩
  refine ⟨hm'y, ?_, rfl, ?_⟩
  · have hge : g + 1 ≤ g₂ + 1 := by
      rcases hlex with hglt | ⟨rfl, _⟩ <;> omega
    exact hpy.trans (radixPrefix_eq_of_le hge hpm').symm
  · rcases hlex with hglt | ⟨rfl, hdlt⟩
    · have hge : g + 1 ≤ g₂ := hglt
      have hgm : radixPrefix r g₂ m' = radixPrefix r g₂ m :=
        radixPrefix_eq_of_le hge hpm'
      unfold radixDigit
      unfold radixPrefix at hgm
      rw [hgm]
      exact hdmy
    · rw [← hdm'] at hdlt
      exact hdlt

/-- When bucket `(g, d)` is drained around its minimum `m'`, every strictly
    larger key `x > m'` from `(g, d)` lands in a strictly smaller group `g' < g`. -/
public theorem radix_strict_descent {r m g d m' x : ℕ}
    (hm' : InRadixBucket r m g d m') (hx : InRadixBucket r m g d x)
    (hltx : m' < x) : ∃ g' d', g' < g ∧ InRadixBucket r m' g' d' x := by
  classical
  rcases hm' with ⟨_, hpm', hdm', _⟩
  rcases hx with ⟨_, hpx, hdx, _⟩
  have hsame_g : radixPrefix r g x = radixPrefix r g m' := by
    rw [radixPrefix_step r g x, radixPrefix_step r g m', hpx, hpm', hdx, hdm']
  have hg_pos : 1 ≤ g := by
    by_contra hnot
    have hg0 : g = 0 := by omega
    subst hg0
    unfold radixPrefix at hsame_g
    simp only [Nat.mul_zero, Nat.pow_zero, Nat.div_one] at hsame_g
    omega
  have hex : ∃ k : ℕ, radixPrefix r (k + 1) x = radixPrefix r (k + 1) m' :=
    ⟨g - 1, by simpa [Nat.sub_add_cancel hg_pos] using hsame_g⟩
  let g' := Nat.find hex
  have hg'_spec : radixPrefix r (g' + 1) x = radixPrefix r (g' + 1) m' := Nat.find_spec hex
  have hg'_le : g' ≤ g - 1 := Nat.find_le (by simpa [Nat.sub_add_cancel hg_pos] using hsame_g)
  have hg'_lt : g' < g := by omega
  have hg'_ne : radixPrefix r g' x ≠ radixPrefix r g' m' := by
    cases hgc : g' with
    | zero =>
        unfold radixPrefix
        simpa [Nat.mul_zero, Nat.pow_zero, Nat.div_one] using Nat.ne_of_gt hltx
    | succ j =>
        have hlt_j : j < g' := by omega
        simpa [hgc] using Nat.find_min hex hlt_j
  have hle_pref : radixPrefix r g' m' ≤ radixPrefix r g' x :=
    radixPrefix_le_of_le r g' (Nat.le_of_lt hltx)
  have hlt_pref : radixPrefix r g' m' < radixPrefix r g' x := by omega
  rw [radixPrefix_step r g' m', radixPrefix_step r g' x, hg'_spec] at hlt_pref
  have hdig : radixDigit r g' m' < radixDigit r g' x := by omega
  exact ⟨g', radixDigit r g' x, hg'_lt, hltx, hg'_spec, rfl, hdig⟩

/-- Any strictly decreasing chain of group indices `f 0 > f 1 > ... > f k`
    starting below `G` satisfies `k < G` (hence at most `G` total bucket placements). -/
public theorem radix_descent_bound {G k : ℕ} (f : ℕ → ℕ)
    (h0 : f 0 < G) (hdec : ∀ i, i < k → f (i + 1) < f i) : k < G := by
  have hstep : ∀ i, i ≤ k → f i + i ≤ f 0 := by
    intro i hi
    induction i with
    | zero => simp
    | succ j ih =>
        have hjlt : j < k := by omega
        have hdj := hdec j hjlt
        have hj := ih (by omega)
        omega
  have hk := hstep k (le_refl k)
  omega

/-- Concrete group bound for 64-bit IEEE-754 `double` under Base-16 (`r = 4`):
    every finite pair `m < x < 2 ^ 64` enters group `g < 16`, so any strict
    descent chain has length `< 16` (at most 16 bucket placements per key). -/
public theorem radix16_double_groups {m x : ℕ}
    (hmx : m < x) (hx : x < 2 ^ 64) :
    ∃ g d, g < 16 ∧ InRadixBucket 4 m g d x :=
  radix_bucket_exists (by omega) hmx (by simpa using hx)

/-- Concrete group bound for 32-bit IEEE-754 `float` under Base-16 (`r = 4`):
    every finite pair `m < x < 2 ^ 32` enters group `g < 8`. -/
public theorem radix16_float_groups {m x : ℕ}
    (hmx : m < x) (hx : x < 2 ^ 32) :
    ∃ g d, g < 8 ∧ InRadixBucket 4 m g d x :=
  radix_bucket_exists (by omega) hmx (by simpa using hx)

end RadixHeap

section HybridExecutor

/-- Two-executor selector for `run_dial_phase` (`src/bpath_dial.c`): the circular
    bitmap ring when representable (`use_heap = 0`), or the Base-16 IEEE-754
    monotone Radix Heap fallback (`use_heap = 1`). -/
public inductive PhaseExecutor where
  | dialRing
  | radix16
  deriving DecidableEq

/-- Regardless of which executor `run_dial_phase` dispatches to, a phase
    satisfying the `Bms.composition_exact` contract returns exact
    `B`-bounded shortest-path labels for every in-budget vertex. -/
public theorem two_executor_exact
    {V : Type*} {adj : V → V → Prop} {w : V → V → ℝ}
    {S : Set V} {dS : V → ℝ} {B : ℝ} {L0 L_dial L_radix : Labelling V}
    {E_dial E_radix : Set V} (exec : PhaseExecutor)
    (hw : ∀ u v, 0 ≤ w u v) (hdS : ∀ s ∈ S, 0 ≤ dS s)
    (hWarm : L0.WarmCovers adj w B)
    (hSound_dial : L_dial.Sound adj w S dS)
    (hSeedLab_dial : ∀ s ∈ S, s ∈ L_dial.live → L_dial.val s ≤ dS s)
    (hExpanded_dial : ∀ v ∈ L_dial.live, v ∈ E_dial ∨ (v ∈ L0.live ∧ L_dial.val v = L0.val v))
    (hSeedE_dial : ∀ s ∈ S, dS s ≤ B → s ∈ E_dial)
    (hE_dial : E_dial ⊆ L_dial.live)
    (hExpand_dial : ∀ v ∈ E_dial, ∀ u, adj v u → u ∈ L_dial.live ∧ L_dial.val u ≤ L_dial.val v + w v u)
    (hMono_dial : ∀ x, x ∈ L_dial.live → x ∈ L0.live → L_dial.val x ≤ L0.val x)
    (hLive0_dial : L0.live ⊆ L_dial.live)
    (hSound_radix : L_radix.Sound adj w S dS)
    (hSeedLab_radix : ∀ s ∈ S, s ∈ L_radix.live → L_radix.val s ≤ dS s)
    (hExpanded_radix : ∀ v ∈ L_radix.live, v ∈ E_radix ∨ (v ∈ L0.live ∧ L_radix.val v = L0.val v))
    (hSeedE_radix : ∀ s ∈ S, dS s ≤ B → s ∈ E_radix)
    (hE_radix : E_radix ⊆ L_radix.live)
    (hExpand_radix : ∀ v ∈ E_radix, ∀ u, adj v u → u ∈ L_radix.live ∧ L_radix.val u ≤ L_radix.val v + w v u)
    (hMono_radix : ∀ x, x ∈ L_radix.live → x ∈ L0.live → L_radix.val x ≤ L0.val x)
    (hLive0_radix : L0.live ⊆ L_radix.live)
    (hAtt : ∀ u, InBudget adj w S dS B u → ∃ s ∈ S, ∃ p : Walk adj s u, p.cost w dS = dTrue adj w S dS u)
    (v : V) (hb : InBudget adj w S dS B v) :
    let L := match exec with | .dialRing => L_dial | .radix16 => L_radix
    v ∈ L.live ∧ L.val v = dTrue adj w S dS v := by
  cases exec with
  | dialRing =>
      exact composition_exact hw hdS hWarm hSound_dial hSeedLab_dial
        hExpanded_dial hSeedE_dial hE_dial hExpand_dial hMono_dial hLive0_dial hAtt v hb
  | radix16 =>
      exact composition_exact hw hdS hWarm hSound_radix hSeedLab_radix
        hExpanded_radix hSeedE_radix hE_radix hExpand_radix hMono_radix hLive0_radix hAtt v hb

end HybridExecutor

end Bms
