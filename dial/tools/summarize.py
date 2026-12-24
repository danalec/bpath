"""Summarise a benchmark CSV: bucket queue versus each heap, per configuration.

Reads build/bench.csv (or any file with the same columns) and prints the
speedup of the bucket queue over each heap baseline. Written as a script so the
numbers in README.md come out of the CSV rather than out of anyone's memory.
"""

import csv
import sys
from collections import defaultdict

HEAPS = ("binary_heap", "fourary_heap", "pairing_heap")


def main() -> int:
    path = sys.argv[1] if len(sys.argv) > 1 else "build/bench.csv"
    only_n = sys.argv[2] if len(sys.argv) > 2 else None

    rows = list(csv.DictReader(open(path, newline="", encoding="utf-8")))
    groups: dict[tuple, dict] = defaultdict(dict)
    for r in rows:
        if r["algorithm"].startswith("adaptive:"):
            continue
        key = (r["graph"], int(r["n"]), int(r["m"]), r["weight_range"])
        groups[key][r["algorithm"]] = r

    print(f"{'graph':6} {'n':>9} {'weights':7} {'bucket':>9} "
          + " ".join(f"{h:>9}" for h in HEAPS) + "   speedup vs best heap")
    print("-" * 78)
    for key in sorted(groups, key=lambda k: (k[0], k[1], k[3])):
        fam, n, m, wr = key
        if only_n and str(n) != only_n:
            continue
        g = groups[key]
        b = g.get("bucket_bitmap")
        if not b or b["status"] != "ok":
            print(f"{fam:6} {n:9d} {wr:7} {'--':>9}  (bucket engine did not run: "
                  f"{b['status'] if b else 'absent'})")
            continue
        bt = float(b["time_ms"])
        times = {h: float(g[h]["time_ms"]) for h in HEAPS if h in g and g[h]["status"] == "ok"}
        best_h = min(times, key=times.get)
        cells = " ".join(f"{times[h]:9.3f}" if h in times else f"{'--':>9}" for h in HEAPS)
        print(f"{fam:6} {n:9d} {wr:7} {bt:9.3f} {cells}   {times[best_h]/bt:6.2f}x vs {best_h}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())