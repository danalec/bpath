"""Check that the single-file amalgamation behaves exactly like the header build.

    python3 dial/tools/check_amalgamation.py <headers.csv> <single.csv>

Compares two CSVs produced by the same configuration, ignoring only the
wall-clock columns (time_ms, setup_ms), which are allowed to differ between
runs. Everything else -- graph shape, push counts, empty-bucket visits, ring
sizes, the engine each row chose, and the status of every row -- must match.

bench_dial writes two files per binary and both pairs need comparing: the
main CSV carries the headline columns and the --extra one carries ring
sizes, bitmap word reads, the window and the graph shape, which is where an
amalgamation that silently changed behaviour would show up. Comparing only
the main pair is what the CI used to do, and its ring sizes would have gone
unchecked.
"""

import csv
import sys

VOLATILE = {"time_ms", "setup_ms"}


def load(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return [{k: v for k, v in row.items() if k not in VOLATILE} for row in csv.DictReader(fh)]


def main() -> int:
    a_path, b_path = sys.argv[1], sys.argv[2]
    a, b = load(a_path), load(b_path)
    # An empty comparison is not a pass. Two files read before the benchmark
    # finished writing them would compare equal row-for-row and report success
    # having checked nothing at all, which is worse than no check.
    if not a or not b:
        print(f"FAIL: nothing to compare: {len(a)} and {len(b)} rows")
        return 1
    if len(a) != len(b):
        print(f"FAIL: row counts differ: {len(a)} vs {len(b)}")
        return 1
    for i, (ra, rb) in enumerate(zip(a, b)):
        if ra != rb:
            print(f"FAIL: row {i} differs")
            for k in ra:
                if ra[k] != rb[k]:
                    print(f"   {k}: {ra[k]!r} vs {rb[k]!r}")
            return 1
    print(f"OK: {len(a)} rows identical apart from wall-clock columns")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())