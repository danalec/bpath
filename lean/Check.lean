/-
# Check.lean — the axiom audit

The gate for the formalisation. Every theorem this tree proves must rest on
nothing but Lean's three standard axioms — `propext`, `Classical.choice`
and `Quot.sound`. Anything else (a `sorryAx`, a custom axiom, an
unimplemented placeholder) shows up in the `#print axioms` output and is a
failure, even though the build is green: `sorry` compiles.

Run it from this directory:

    lake build            # the library, including Rounds
    lake env lean Check.lean

The expected output is one line per theorem, each listing exactly

    'Bms.foo' depends on axioms: [propext, Classical.choice, Quot.sound]

Any theorem that does not appear in that list depends on nothing at all,
which is also fine. Anything else is a failure.

This file is NOT a library root: it is a script, run by hand or by a CI
step, and it imports the library rather than being part of it.
-/
import Rounds
import Radix
import Bpath

/-! The theorems this tree added: the commit criterion and its
counter-example. -/
#print axioms Bms.commitWarm_sound
#print axioms Bms.commitWarm_x_exact
#print axioms Bms.commit_x_is_committed
#print axioms Bms.commitWarm_not_covers
#print axioms Bms.commit_t_in_budget
#print axioms Bms.commit_t_not_live
#print axioms Bms.commit_strands_in_budget_vertex
#print axioms Bms.commit_contract_without_cover
#print axioms Bms.spread_propagates
#print axioms Bms.spread_reaches_t
#print axioms Bms.committed_value_right_answer_wrong

/-! The theorems the library already had: the composition theorem and the
`B/2` counter-example this tree's round semantics was built against. -/
#print axioms Bms.composition_exact
#print axioms Bms.b_half_chain_counterexample

/-! The Base-2^r IEEE-754 Radix Heap and hybrid executor dispatch theorems. -/
#print axioms Bms.ieeeOrd_lt_pow
#print axioms Bms.ieeeOrd_strictMono
#print axioms Bms.ieeeOrd_inj
#print axioms Bms.radixDigit_pos_of_inBucket
#print axioms Bms.radix_bucket_exists
#print axioms Bms.radix_bucket_order_lt
#print axioms Bms.radix_min_bucket_is_global_min
#print axioms Bms.radix_bucket_preserved_above
#print axioms Bms.radix_strict_descent
#print axioms Bms.radix_descent_bound
#print axioms Bms.radix16_double_groups
#print axioms Bms.radix16_float_groups
#print axioms Bms.two_executor_exact

/-! Generalized non-SSSP bpath stopping & generation-stamped sparse theorems. -/
#print axioms Bms.bpath_settled_exact
#print axioms Bms.bpath_strict_below_exact
#print axioms Bms.k_stop_exact
#print axioms Bms.target_stop_any_exact
#print axioms Bms.target_stop_all_exact
#print axioms Bms.sparse_reset_empty
#print axioms Bms.sparse_write_spec
#print axioms Bms.sparse_gen_equiv

