"""Check the published performance tables against the dataset they come from.

the requirement was the published table to be replaced with the measured
one. It has been, but "it has been" is a claim that decays the next time somebody
edits one cell and not the other -- and a performance table that silently stops
matching its dataset is worse than no table, because it still looks authoritative.

Every published number in README.md, PERFORMANCE.md, and paper/tables/random.tex
is verified directly from retained datasets and logs:

1. README.md, PERFORMANCE.md 11.1, and paper/tables/random.tex (14 canonical
   sizes against benchmark_data.csv, checked bidirectionally).
2. README.md "What the design decisions are worth" (5 compile-time ablation
   sizes across linear_nocap, linear, nocap, and default against
   results/runs/probe_ablation_2026-12-17.txt).
"""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# Every non-breaking or thin space the tables may have been written with. The
# README uses U+00A0 in "1 000"; copy-paste from a spreadsheet brings U+2009.
SPACES = " \u00a0\u2009\u202f"


def strip_spaces(s: str) -> str:
    for sp in SPACES:
        s = s.replace(sp, "")
    return s


def as_int(s: str) -> int:
    """Row sizes are written '1 000' in the README and '1,000' in PERFORMANCE."""
    return int(strip_spaces(s).replace(",", ""))


# Sizes are written "1 000" in the README and "1,000" in PERFORMANCE.md, so
# the digit classes carry the separators and as_int removes them. The shape is
# otherwise identical: five columns, median +/- IQR.
ROW_FULL = re.compile(
    r"^\|\s*(?P<n>[0-9\s,]+)\s*\|\s*(?P<m>[0-9\s,]+)\s*\|\s*"
    r"(?P<dj>[0-9.]+)\s*±(?P<djq>[0-9.]+)\s*\|\s*"
    r"(?P<dd>[0-9.]+)\s*±(?P<ddq>[0-9.]+)\s*\|\s*"
    r"(?P<sp>[0-9.]+)\s*×?\s*\|\s*$"
)



def parse_full(path: Path) -> dict[int, dict]:
    """The 5-column full table, as published in README.md and PERFORMANCE.md."""
    rows: dict[int, dict] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        # The headline row is bolded, so the emphasis markers have to come off
        # before the pattern can see the numbers inside them.
        m = ROW_FULL.match(line.replace("*", ""))
        if not m:
            continue
        rows[as_int(m["n"])] = {
            "m": as_int(m["m"]),
            "dijkstra_ms": float(m["dj"]),
            "dijkstra_iqr": float(m["djq"]),
            "bpath_ms": float(m["dd"]),
            "bpath_iqr": float(m["ddq"]),
            "speedup": float(m["sp"]),
        }
    return rows




def parse_paper(path: Path) -> dict[int, dict]:
    """tables/random.tex -- the same full table in LaTeX markup.

    Sizes are grouped as 1{,}000, the separators are & and \\\\, and the last
    speedup is wrapped in \\textbf. Normalising that to the markdown row shape
    and reusing ROW_FULL is less code than a fourth row grammar, and the two
    cannot drift apart.
    """
    rows: dict[int, dict] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "&" not in line or not line.rstrip().endswith("\\\\"):
            continue
        norm = (
            line.replace("\\textbf{", "")
            .replace("{,}", "")
            .replace("}", "")  # closes \textbf; braces are gone by now otherwise
            .replace(" & ", " | ")
            .replace("$\\pm$", "\u00b1")
            .replace("$\\times$", "\u00d7")
            .replace("\\", "")
            .strip()
        )
        norm = "| " + " | ".join(p.strip() for p in norm.split("|")) + " |"
        m = ROW_FULL.match(norm)
        if not m:
            continue
        rows[as_int(m["n"])] = {
            "m": as_int(m["m"]),
            "dijkstra_ms": float(m["dj"]),
            "dijkstra_iqr": float(m["djq"]),
            "bpath_ms": float(m["dd"]),
            "bpath_iqr": float(m["ddq"]),
            "speedup": float(m["sp"]),
        }
    return rows


def load_csv(path: Path) -> dict[int, dict]:
    out: dict[int, dict] = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            out[int(r["n"])] = r
    return out


def fmt3(x: float) -> str:
    return f"{float(x):.3f}"


def speedup_of(d: dict) -> float:
    return float(d["dijkstra_ms"]) / float(d["bpath_ms"])


def report(tag: str, n: int, name: str, got: str, want: str) -> bool:
    if got != want:
        print(f"FAIL: {tag} n={n} {name}: doc {got} vs dataset {want}")
        return True
    return False


def check_full_rows(tag: str, doc: dict[int, dict], ds: dict[int, dict]) -> int:
    """A 5-column full table: completeness in both directions plus every cell."""
    bad = 0
    missing = sorted(set(ds) - set(doc))
    if missing:
        print(
            f"FAIL: {len(missing)} dataset size(s) are not published in "
            f"{tag}: {missing}"
        )
        bad += len(missing)

    for n in sorted(doc):
        r, d = doc[n], ds.get(n)
        if d is None:
            print(f"FAIL: {tag} n={n} is in the document but not in benchmark_data.csv")
            bad += 1
            continue
        # Both sides are formatted before comparing, so "0.061" in the table
        # and 0.061076 in the CSV agree on the three decimals the table claims
        # to publish rather than differing on trailing zeros.
        if report(tag, n, "m", str(r["m"]), str(int(d["m"]))):
            bad += 1
        for name in ("dijkstra_ms", "dijkstra_iqr", "bpath_ms", "bpath_iqr"):
            if report(tag, n, name, fmt3(r[name]), fmt3(d[name])):
                bad += 1
        ratio = speedup_of(d)
        if f"{ratio:.2f}" != f"{r['speedup']:.2f}":
            print(
                f"FAIL: {tag} n={n} speedup: doc {r['speedup']} vs "
                f"recomputed {ratio:.2f} from {d['dijkstra_ms']}/{d['bpath_ms']}"
            )
            bad += 1
    return bad


ROW_ABLATION = re.compile(
    r"^\|\s*(?P<n>[0-9\s,]+)\s*\|\s*"
    r"(?P<ln>[0-9.]+)\s*ms\s*\|\s*"
    r"(?P<li>[0-9.]+)\s*ms\s*\|\s*"
    r"(?P<nc>[0-9.]+)\s*ms\s*\|\s*"
    r"(?P<df>[0-9.]+)\s*ms\s*\|\s*"
    r"(?P<sp>[0-9.]+)\s*×?\s*\|\s*$"
)


def parse_ablation_doc(path: Path) -> dict[int, dict]:
    rows: dict[int, dict] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        m = ROW_ABLATION.match(line.replace("*", ""))
        if not m:
            continue
        rows[as_int(m["n"])] = {
            "linear_nocap": float(m["ln"]),
            "linear": float(m["li"]),
            "nocap": float(m["nc"]),
            "default": float(m["df"]),
            "speedup": float(m["sp"]),
        }
    return rows


def load_ablation_log(path: Path) -> dict[int, dict[str, dict]]:
    out: dict[int, dict[str, dict]] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#") or s.startswith("variant"):
            continue
        parts = s.split()
        if len(parts) != 6:
            continue
        var = parts[0]
        n = int(parts[1])
        out.setdefault(n, {})[var] = {
            "dijkstra_ms": float(parts[3]),
            "bpath_ms": float(parts[4]),
            "speedup": float(parts[5].rstrip("x")),
        }
    return out


def check_ablation(doc: dict[int, dict], log: dict[int, dict[str, dict]]) -> int:
    bad = 0
    if not doc:
        print("FAIL: no ablation table rows recognised in README.md")
        return 1
    missing = sorted(set(log) - set(doc))
    if missing:
        print(f"FAIL: missing ablation size(s) in README.md: {missing}")
        bad += len(missing)
    for n, r in sorted(doc.items()):
        if n not in log:
            print(f"FAIL: README ablation n={n} missing from probe_ablation log")
            bad += 1
            continue
        for key in ("linear_nocap", "linear", "nocap", "default"):
            want = fmt3(log[n][key]["bpath_ms"])
            got = fmt3(r[key])
            if report("README-ablation", n, key, got, want):
                bad += 1
        want_sp = f"{log[n]['default']['speedup']:.2f}"
        got_sp = f"{r['speedup']:.2f}"
        if report("README-ablation", n, "speedup", got_sp, want_sp):
            bad += 1
    return bad


def main() -> int:
    readme = ROOT / "README.md"
    perf = ROOT / "docs" / "PERFORMANCE.md"
    papertab = ROOT / "paper" / "tables" / "random.tex"
    data = ROOT / "results" / "benchmark_data.csv"
    ablation_log = ROOT / "results" / "runs" / "probe_ablation_2026-12-17.txt"
    for p in (readme, perf, papertab, data, ablation_log):
        if not p.exists():
            print(f"FAIL: {p.name} missing")
            return 1

    doc = parse_full(readme)
    ref = parse_full(perf)
    paper = parse_paper(papertab)
    ds = load_csv(data)
    abl_doc = parse_ablation_doc(readme)
    abl_log = load_ablation_log(ablation_log)
    if not doc:
        print("FAIL: no performance table rows recognised in README.md")
        return 1
    if not ref:
        print("FAIL: no 11.1 table rows recognised in PERFORMANCE.md")
        return 1
    if not paper:
        print("FAIL: no rows recognised in paper/tables/random.tex")
        return 1

    print(
        f"checking {len(doc)} README, {len(ref)} PERFORMANCE, {len(paper)} PAPER, "
        f"and {len(abl_doc)} ablation row(s)"
    )
    bad = 0

    # --- full tables, checked in both directions -----------------------------
    bad += check_full_rows("README", doc, ds)
    bad += check_full_rows("PERFORMANCE", ref, ds)
    bad += check_full_rows("PAPER", paper, ds)
    bad += check_ablation(abl_doc, abl_log)

    if bad:
        print(f"FAIL: {bad} disagreement(s)")
        return 1
    print(
        f"OK: {len(doc)} README, {len(ref)} PERFORMANCE, {len(paper)} PAPER, "
        f"and {len(abl_doc)} ablation row(s) match canonical datasets"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())