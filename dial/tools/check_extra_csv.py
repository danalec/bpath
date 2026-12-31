"""Check that results/bench_extra.csv agrees with itself.

    python dial/tools/check_extra_csv.py [PATH]

The extra CSV records one row per engine per configuration, and the columns
that describe the *graph* -- `reachable` above all -- are properties of the
configuration, not of the engine that happened to be measured first. So all
rows of a configuration that completed must report the same reachable count,
and this gate fails when they do not.

It exists because they did not. `run_config` in src/bench_dial.c hands the
first completed engine's distance vector to `ref` before writing that engine's
row, and write_rows derives `reachable` from the vector -- a NULL vector
reports 0. The reference row of every one of the 52 configurations therefore
carried reachable=0 next to settled=10,000 on the same row: the count said
nothing was reachable while the very same row said everything settled. The
data was not wrong by measurement; it was wrong by ownership. The ordering is
fixed, and this is the gate that keeps a future reorder from landing the same
way.

What it pins, per configuration (graph, n, m, weight_range, seed):

    ok rows agree      one reachable value across every row that completed
    ok rows are real   1 <= reachable <= n -- a completed run always labels
                       its own source, and cannot reach more than it has
    ok rows measure    reachable >= n/2 -- a source with no out-arc labels
    a graph            itself and stops, and a row that times an empty graph
                       is not a measurement. Every configuration in the sweep
                       reaches all of n; the floor is what says so.
    no vector, no count  rows that skipped or ran out of budget have no
                       distance vector, so they must report 0, not a number
    no unvalidated rows  a mismatching engine is a failing run; it must not
                       be committed as a result

A gate that passes on an empty file is not a gate: a missing file, no data
rows or no complete row in a configuration is a failure here, not a pass.
"""

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CSV = ROOT / "results" / "bench_extra.csv"

COLUMNS = ("graph", "n", "m", "weight_range", "seed", "algorithm", "status",
           "reachable")

# A row whose run produced no distance vector. bench_dial.c reports 0 for
# these -- there is no array to count -- so 0 is the only honest value.
NO_VECTOR = ("skipped", "budget")


def main() -> int:
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else CSV
    if not path.exists():
        print(f"FAIL: {path} does not exist; there is nothing to check")
        return 1

    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        rows = list(reader)
        fields = reader.fieldnames or []

    missing = [c for c in COLUMNS if c not in fields]
    if missing:
        print(f"FAIL: {path} is missing column(s) {missing}; "
              f"has {fields}")
        return 1
    if not rows:
        print(f"FAIL: {path} has no data rows; a gate must fail when it "
              f"finds nothing to check")
        return 1

    bad = 0
    groups = {}
    for i, r in enumerate(rows, start=2):  # line 1 is the header
        key = (r["graph"], r["n"], r["m"], r["weight_range"], r["seed"])
        groups.setdefault(key, []).append((i, r))

    for key, rs in groups.items():
        tag = f"{key[0]} n={key[1]} m={key[2]} {key[3]}"

        unval = [(i, r["algorithm"]) for i, r in rs if r["status"] == "unvalidated"]
        if unval:
            print(f"FAIL: {tag}: unvalidated row(s) committed: {unval}")
            bad += 1

        ok = [(i, r) for i, r in rs if r["status"] == "ok"]
        if not ok:
            print(f"FAIL: {tag}: no row completed; nothing here was measured")
            bad += 1
            continue

        counts = {}
        for i, r in ok:
            try:
                reach = int(r["reachable"])
            except ValueError:
                print(f"FAIL: {tag}: line {i} ({r['algorithm']}) has a "
                      f"non-integer reachable {r['reachable']!r}")
                bad += 1
                continue
            n = int(key[1])
            if reach < 1 or reach > n:
                print(f"FAIL: {tag}: line {i} ({r['algorithm']}) reports "
                      f"reachable={reach}, outside [1, {n}] -- a completed "
                      f"run labels at least its own source")
                bad += 1
            elif reach * 2 < n:
                print(f"FAIL: {tag}: line {i} ({r['algorithm']}) reached "
                      f"only {reach} of {n} vertices, under half, so the row "
                      f"times an empty graph instead of the configuration")
                bad += 1
            counts.setdefault(reach, []).append((i, r["algorithm"]))

        if len(counts) > 1:
            detail = ", ".join(f"{v} on {algs}" for v, algs in sorted(counts.items()))
            print(f"FAIL: {tag}: the rows that completed do not agree on how "
                  f"much of the graph is reachable: {detail}. `reachable` is a "
                  f"property of the configuration, so this is a reporting bug, "
                  f"not a measurement difference")
            bad += 1

        for i, r in rs:
            if r["status"] in NO_VECTOR and int(r["reachable"] or 0) != 0:
                print(f"FAIL: {tag}: line {i} ({r['algorithm']}) is "
                      f"{r['status']} -- it has no distance vector -- but "
                      f"reports reachable={r['reachable']}")
                bad += 1

    print(f"{len(rows)} row(s), {len(groups)} configuration(s), "
          f"{sum(1 for r in rows if r['status'] == 'ok')} completed")
    if bad:
        print(f"FAIL: {bad} problem(s) in {path}")
        return 1
    print(f"ok: every configuration reports one reachable count in {path.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
