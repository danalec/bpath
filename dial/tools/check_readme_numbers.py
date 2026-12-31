"""Check the numbers quoted in dial/README.md against results/bench.csv.

The point is that no figure in the write-up is typed from memory: each claim
below names a CSV row and the expected value, and the script fails if the file
disagrees. Run it after any re-run of the sweep.
"""

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CSV = ROOT / "results" / "bench.csv"


def rows():
    return list(csv.DictReader(CSV.open(newline="", encoding="utf-8")))


def pick(rs, graph, n, wr, alg, m=None):
    """Fetch one row. ER has three densities per size, so `m` is required to
    identify which instance a README table cell refers to."""
    hits = [r for r in rs
            if r["graph"] == graph and r["n"] == str(n) and r["weight_range"] == wr
            and r["algorithm"] == alg and (m is None or r["m"] == str(m))]
    if not hits:
        raise KeyError(f"no row for {graph} n={n} m={m} {wr} {alg}")
    if len(hits) > 1:
        raise KeyError(f"ambiguous row for {graph} n={n} {wr} {alg}: "
                       f"m={[r['m'] for r in hits]}")
    return hits[0]


def close(a, b, tol=0.02):
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(b)))


def main() -> int:
    rs = rows()
    bad = []

    # (graph, n, m, weight_range, algorithm, expected time_ms)
    #
    # Every cell the three tables display is pinned, not a sample of them. The
    # old list skipped the grid rows' binary/pairing columns and three of the
    # four chain "best heap" cells, so those numbers could drift out of the
    # write-up unnoticed. In the losses table the "best heap" cell is the
    # minimum over the three heaps, so the pinned engine differs per row --
    # whichever engine happens to be fastest on that configuration.
    times = [
        ("er", 1000000, 39999958, "small", "bucket_bitmap", 317.8),
        ("er", 1000000, 39999958, "small", "binary_heap", 613.6),
        ("er", 1000000, 39999958, "small", "fourary_heap", 523.2),
        ("er", 1000000, 39999958, "small", "pairing_heap", 1601.3),
        ("er", 1000000, 7999998, "medium", "bucket_bitmap", 147.2),
        ("er", 1000000, 7999998, "medium", "binary_heap", 446.5),
        ("er", 1000000, 7999998, "medium", "fourary_heap", 378.1),
        ("er", 1000000, 7999998, "medium", "pairing_heap", 1025.5),
        ("er", 1000000, 39999958, "medium", "bucket_bitmap", 327.0),
        ("er", 1000000, 39999958, "medium", "binary_heap", 780.6),
        ("er", 1000000, 39999958, "medium", "fourary_heap", 731.8),
        ("er", 1000000, 39999958, "medium", "pairing_heap", 2492.6),
        ("er", 10000000, 79999992, "small", "bucket_bitmap", 1997.4),
        ("er", 10000000, 79999992, "small", "binary_heap", 5511.3),
        ("er", 10000000, 79999992, "small", "fourary_heap", 5140.5),
        ("er", 10000000, 79999992, "small", "pairing_heap", 13290.0),
        ("er", 10000000, 79999992, "medium", "bucket_bitmap", 2061.1),
        ("er", 10000000, 79999992, "medium", "binary_heap", 6714.7),
        ("er", 10000000, 79999992, "medium", "fourary_heap", 7230.4),
        ("er", 10000000, 79999992, "medium", "pairing_heap", 22041.4),
        ("grid", 1000000, 3996000, "small", "bucket_bitmap", 40.8),
        ("grid", 1000000, 3996000, "small", "binary_heap", 92.3),
        ("grid", 1000000, 3996000, "small", "fourary_heap", 59.2),
        ("grid", 1000000, 3996000, "small", "pairing_heap", 147.3),
        ("grid", 1000000, 3996000, "medium", "bucket_bitmap", 51.6),
        ("grid", 1000000, 3996000, "medium", "binary_heap", 96.5),
        ("grid", 1000000, 3996000, "medium", "fourary_heap", 64.2),
        ("grid", 1000000, 3996000, "medium", "pairing_heap", 155.5),
        ("chain", 1000000, None, "small", "bucket_bitmap", 10.9),
        ("chain", 1000000, None, "small", "pairing_heap", 5.7),
        ("chain", 1000000, None, "medium", "bucket_bitmap", 18.1),
        ("chain", 1000000, None, "medium", "pairing_heap", 5.5),
        ("chain", 1000000, None, "large", "bucket_bitmap", 228.8),
        ("chain", 1000000, None, "large", "fourary_heap", 5.9),
        ("chain", 10000000, None, "large", "bucket_bitmap", 2234.7),
        ("chain", 10000000, None, "large", "pairing_heap", 55.4),
        ("chain", 100000, 199998, "small", "bucket_bitmap", 0.97),
        ("chain", 100000, 199998, "small", "linear_dial", 2.86),
        ("chain", 100000, 199998, "medium", "bucket_bitmap", 1.705),
        ("chain", 100000, 199998, "medium", "linear_dial", 79.645),
        ("chain", 100000, 199998, "large", "bucket_bitmap", 24.793),
        ("chain", 100000, 199998, "large", "linear_dial", 102.972),
    ]
    for graph, n, m, wr, alg, want in times:
        got = float(pick(rs, graph, n, wr, alg, m)["time_ms"])
        if not close(got, want):
            bad.append(f"time {graph} n={n} m={m} {wr} {alg}: csv={got} readme={want}")

    counts = [
        ("chain", 100000, "small", "linear_dial", "empty_bucket_visits", "5054220"),
        ("chain", 100000, "medium", "linear_dial", "empty_bucket_visits", "200000001"),
        ("chain", 100000, "large", "linear_dial", "empty_bucket_visits", "200000001"),
        ("chain", 100000, "small", "linear_dial", "pushes", "100000"),
        ("chain", 100000, "medium", "linear_dial", "pushes", "39656"),
        ("chain", 100000, "large", "linear_dial", "pushes", "201"),
    ]
    for graph, n, wr, alg, field, want in counts:
        got = pick(rs, graph, n, wr, alg)[field]
        if got != want:
            bad.append(f"{field} {graph} n={n} {wr} {alg}: csv={got} readme={want}")

    for graph, n, wr, alg in [("chain", 100000, x, "bucket_bitmap")
                              for x in ("small", "medium", "large")]:
        got = pick(rs, graph, n, wr, alg)["empty_bucket_visits"]
        if got != "0":
            bad.append(f"bitmap visited {got} empty buckets on chain {wr}")
        if pick(rs, graph, n, wr, alg)["status"] != "ok":
            bad.append(f"bitmap chain {wr} status is not ok")

    for wr in ("medium", "large"):
        if pick(rs, "chain", 100000, wr, "linear_dial")["status"] != "budget":
            bad.append(f"linear chain {wr} did not hit its budget")

    fallback = sum(1 for r in rs if r["algorithm"] == "adaptive:binary_heap_fallback")
    skipped = sum(1 for r in rs if r["status"] == "skipped")
    if fallback != 9:
        bad.append(f"expected 9 adaptive fallback rows, found {fallback}")
    if skipped != 18:
        bad.append(f"expected 18 skipped rows, found {skipped}")

    mismatched = [r for r in rs if r["status"] == "unvalidated"]
    if mismatched:
        bad.append(f"{len(mismatched)} rows are marked unvalidated")

    configs = len({(r["graph"], r["n"], r["m"], r["weight_range"]) for r in rs})
    if configs != 52:
        bad.append(f"expected 52 configurations, found {configs}")

    if bad:
        print("README claims that do not match the CSV:")
        for b in bad:
            print("  " + b)
        return 1
    print(f"OK: every figure in README.md matches {CSV} "
          f"({configs} configurations, {len(rs)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())