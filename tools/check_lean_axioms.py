"""The Lean gate: the library builds, and every theorem rests on nothing but
Lean's three standard axioms.

    python tools/check_lean_axioms.py

Two things are checked, and the second is the one that matters.

  1. `lake build` succeeds in lean/. The kernel accepts every proof. A
     `sorry` also compiles, so a green build is not a proof of anything.

  2. `lake env lean Check.lean` prints one line per theorem, and every line
     lists exactly [propext, Classical.choice, Quot.sound]. A `sorryAx` --
     what a `sorry` compiles to -- shows up here and nowhere else, and so
     does a custom axiom declared to make a proof go through.

The theorem list below is the baseline. A theorem that disappears, or one
that appears, is a change to the baseline and has to be deliberate: the
baseline is updated in the same commit that changes the proof, with the new
name in the commit message. A gate that adapts to whatever it finds is a
gate that cannot fail.

The audit this script automates is lean/Check.lean's own, which says the
same thing and prints the same lines. The script is the gate: it fails on
an axiom that is not one of the three, on a theorem that is not in the
baseline, and on a theorem in the baseline that no longer appears.
"""

import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LEAN_DIR = ROOT / "lean"

# The three axioms a theorem in this tree may rest on. Lean's own, and the
# ones the paper's formalisation is allowed to use.
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}

# The theorems lean/Check.lean audits. A theorem added or removed is a
# change here, in the same commit, with the name in the commit message.
BASELINE = [
    "Bms.commitWarm_sound",
    "Bms.commitWarm_x_exact",
    "Bms.commit_x_is_committed",
    "Bms.commitWarm_not_covers",
    "Bms.commit_t_in_budget",
    "Bms.commit_t_not_live",
    "Bms.commit_strands_in_budget_vertex",
    "Bms.commit_contract_without_cover",
    "Bms.spread_propagates",
    "Bms.spread_reaches_t",
    "Bms.committed_value_right_answer_wrong",
    "Bms.composition_exact",
    "Bms.b_half_chain_counterexample",
    "Bms.ieeeOrd_lt_pow",
    "Bms.ieeeOrd_strictMono",
    "Bms.ieeeOrd_inj",
    "Bms.radixDigit_pos_of_inBucket",
    "Bms.radix_bucket_exists",
    "Bms.radix_bucket_order_lt",
    "Bms.radix_min_bucket_is_global_min",
    "Bms.radix_bucket_preserved_above",
    "Bms.radix_strict_descent",
    "Bms.radix_descent_bound",
    "Bms.radix16_double_groups",
    "Bms.radix16_float_groups",
    "Bms.two_executor_exact",
    "Bms.bpath_settled_exact",
    "Bms.bpath_strict_below_exact",
    "Bms.k_stop_exact",
    "Bms.target_stop_any_exact",
    "Bms.target_stop_all_exact",
    "Bms.sparse_reset_empty",
    "Bms.sparse_write_spec",
    "Bms.sparse_gen_equiv",
]

DEPENDS = re.compile(r"^'(?P<name>[^']+)' depends on axioms: \[(?P<axioms>[^\]]*)\]\s*$")
NO_AXIOMS = re.compile(r"^'(?P<name>[^']+)' does not depend on any axioms\s*$")


def run(cmd: list[str]) -> tuple[int, str]:
    proc = subprocess.run(cmd, cwd=LEAN_DIR, capture_output=True, text=True,
                          timeout=3600)
    return proc.returncode, (proc.stdout or "") + (proc.stderr or "")


def main() -> int:
    if shutil.which("lake") is None:
        print("FAIL: `lake` is not on PATH, so the gate did not run.")
        print("      A gate that could not run is not a gate that passed.")
        print("      Install the pinned toolchain: elan, then")
        print("        elan toolchain install $(cat lean/lean-toolchain)")
        return 1

    print("== lake build ==")
    code, out = run(["lake", "build"])
    if code != 0:
        print("FAIL: lake build failed")
        print(out[-4000:])
        return 1
    print("  the library builds")

    print("== the axiom audit ==")
    code, out = run(["lake", "env", "lean", "Check.lean"])
    if code != 0:
        print("FAIL: the audit did not run")
        print(out[-4000:])
        return 1

    found: dict[str, list[str]] = {}
    for line in out.splitlines():
        m = DEPENDS.match(line)
        if m:
            axioms = [a.strip() for a in m.group("axioms").split(",") if a.strip()]
            found[m.group("name")] = axioms
            continue
        m = NO_AXIOMS.match(line)
        if m:
            found[m.group("name")] = []

    if not found:
        print("FAIL: the audit printed no theorem at all.")
        print("      A run that says nothing is not a clean run.")
        print(out[-4000:])
        return 1

    bad = False
    for name in BASELINE:
        if name not in found:
            print(f"  MISSING  {name}  (in the baseline, not in the audit)")
            bad = True
    for name, axioms in sorted(found.items()):
        extra = [a for a in axioms if a not in ALLOWED]
        if extra:
            # The axiom comes first: a theorem that is new AND rests on a
            # sorryAx is reported as unsound, because that is the fact that
            # matters, and "new" alone would send the reader looking in the
            # wrong place.
            print(f"  UNSOUND  {name}  depends on {', '.join(extra)}")
            bad = True
        elif name not in BASELINE:
            print(f"  NEW      {name}  (in the audit, not in the baseline)")
            bad = True
        else:
            print(f"  ok       {name}  {axioms if axioms else '(no axioms)'}")

    if bad:
        print("FAIL: the baseline and the audit do not agree, or a theorem rests")
        print("      on something outside Lean's three standard axioms.")
        print("      A new theorem is a baseline change: update BASELINE here in")
        print("      the same commit that changes the proof, and name it there.")
        return 1

    print(f"OK: {len(found)} theorem(s) rest on nothing but "
          f"{', '.join(sorted(ALLOWED))}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
