#!/usr/bin/env python3
"""Regenerate the published performance tables from benchmark_data.csv.

    python tools/render_tables.py

Two tables are machine-checked by tools/check_readme_numbers.py, so their
cells are produced the way that script verifies them: medians and IQRs to
three decimals, speedup = dijkstra_ms / bpath_ms to two decimals. Typing
the rows by hand is how a table drifts; this writes all of them from the CSV,
which is what a re-run of the benchmark needs afterwards.

Formats, matched byte-for-byte to what the documents already use:

  README.md        n and m with a plain space as thousands separator, IQR
                   cells, the whole last row bolded.
  PERFORMANCE.md   the same cells with commas in the sizes, the speedup of the
                   last row bolded (section 11.1, the table the paper cites).
  paper/tables/random.tex
                   the same cells in LaTeX, sizes grouped with {,}, the last
                   speedup in \\textbf. The whole file is rewritten so the
                   provenance header cannot outlive the run it describes.

The paper's other tables (chain, visits, scale) are NOT regenerated here:
chain and visits are deterministic visit counts from tools/probe_*.c, and
scale compares two runs measured back to back in one earlier session, so
neither is a function of benchmark_data.csv.
"""
import csv
import os
import re
import sys
from pathlib import Path

# The provenance line in the paper table below describes the run the
# dataset came from -- not the machine running this rewrite. A rewrite
# after --adopt-run-data must say so:
#   python tools/render_tables.py --run-note "14 October 2026 re-run, ..."
DEFAULT_RUN_NOTE = "13 October 2026 re-run, machine otherwise idle"
RUN_NOTE = DEFAULT_RUN_NOTE
if "--run-note" in sys.argv:
    RUN_NOTE = sys.argv[sys.argv.index("--run-note") + 1]
else:
    print(f"NOTE: the paper table's provenance header still says "
          f"({DEFAULT_RUN_NOTE}); pass --run-note if this dataset is "
          f"from another run")

ROOT = Path(__file__).resolve().parent.parent
rows = {
    int(r["n"]): r
    for r in csv.DictReader(open(ROOT / "results" / "benchmark_data.csv", newline="", encoding="utf-8"))
}
if not rows:
    raise SystemExit("FAIL: benchmark_data.csv is empty")


def f3(x) -> str:
    return f"{float(x):.3f}"


def speedup(r) -> float:
    return float(r["dijkstra_ms"]) / float(r["bpath_ms"])


def write(path: Path, text: str) -> None:
    """Replace a file's contents without a window where it is half-written.

    Path.write_text truncates and then writes, so a failure partway leaves a
    published table gone rather than old. Writing to a sibling and renaming
    makes the swap atomic: the reader sees either the previous table or the
    new one, never neither. newline="" is the other half of it -- without it
    Python on Windows turns the LF this tree is pinned to into CRLF.
    """
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8", newline="")
    os.replace(tmp, path)
    print(f"{path.name}: rewritten")


# ---- README.md: all sizes, n/m spaced, the last row fully bolded -----------
out = []
for n in sorted(rows):
    r = rows[n]
    cells = (f"{int(r['n']):,}".replace(",", " "), f"{int(r['m']):,}".replace(",", " "),
             f"{f3(r['dijkstra_ms'])} \u00b1{f3(r['dijkstra_iqr'])}",
             f"{f3(r['bpath_ms'])} \u00b1{f3(r['bpath_iqr'])}",
             f"{speedup(r):.2f}\u00d7")
    if n == max(rows):
        out.append("| " + " | ".join(f"**{c}**" for c in cells) + " |")
    else:
        out.append("| " + " | ".join(cells) + " |")
block = "\n".join(out)

text = (ROOT / "README.md").read_text(encoding="utf-8")
pat = re.compile(
    r"(\| \*n\* \| \*m\* \| Dijkstra \(ms\) \| bpath \(ms\) \| \*\*Speedup\*\* \|\n\|---:.*?\n)(?:\|.*\n)+",
    re.M,
)
text, c = pat.subn(lambda m: m.group(1) + block + "\n", text, count=1)
if c != 1:
    raise SystemExit("FAIL: README table block not found")
write(ROOT / "README.md", text)

# ---- PERFORMANCE.md 11.1: same cells, comma sizes, only the speedup bold --
# Replaced row by row rather than as a block: the file holds other five-column
# tables whose separator line looks identical, and the rows themselves are what
# identify this one.
new_by_n = {}
for n in sorted(rows):
    r = rows[n]
    sp = f"{speedup(r):.2f}\u00d7"
    if n == max(rows):
        sp = f"**{sp}**"
    new_by_n[n] = (
        f"| {int(r['n']):,} | {int(r['m']):,} | "
        f"{f3(r['dijkstra_ms'])} \u00b1{f3(r['dijkstra_iqr'])} | "
        f"{f3(r['bpath_ms'])} \u00b1{f3(r['bpath_iqr'])} | {sp} |"
    )

path = ROOT / "docs" / "PERFORMANCE.md"
with open(path, encoding="utf-8", newline="") as fh:
    raw = fh.read()
lines = raw.splitlines(keepends=True)
ROW = re.compile(
    r"^\|\s*(?P<n>[0-9,\s]+)\s*\|\s*[0-9,\s]+\s*\|\s*[0-9.]+\s*\u00b1[0-9.]+\s*\|\s*"
    r"[0-9.]+\s*\u00b1[0-9.]+\s*\|\s*\**[0-9.]+\s*\u00d7?\**\s*\|\s*(?P<eol>\r?\n)?$"
)
hit = 0
for k, line in enumerate(lines):
    m = ROW.match(line)
    if not m:
        continue
    n = int(m["n"].replace(",", "").replace(" ", ""))
    if n not in new_by_n:
        raise SystemExit(f"FAIL: unexpected PERFORMANCE row n={n}")
    lines[k] = new_by_n[n] + (m["eol"] or "\n")
    hit += 1
if hit != len(rows):
    raise SystemExit(f"FAIL: PERFORMANCE 11.1: replaced {hit} of {len(rows)} rows")
write(path, "".join(lines))

print("\nnow run: python tools/check_readme_numbers.py")

# ---- paper/tables/random.tex: LaTeX cells, whole file rewritten -----------
# Sizes grouped as 1{,}000; the provenance header is part of the rewrite so it
# cannot describe a run that has been superseded.


def tex_num(x: int) -> str:
    return f"{x:,}".replace(",", "{,}")


out = []
for n in sorted(rows):
    r = rows[n]
    sp = f"{speedup(r):.2f}$\\times$"
    if n == max(rows):
        sp = f"\\textbf{{{sp}}}"
    out.append(
        f"{tex_num(int(r['n']))} & {tex_num(int(r['m']))} & "
        f"{f3(r['dijkstra_ms'])} $\\pm${f3(r['dijkstra_iqr'])} & "
        f"{f3(r['bpath_ms'])} $\\pm${f3(r['bpath_iqr'])} & {sp} \\\\"
    )

tex = f"""% Head-to-head on random graphs, m = 5n, weights uniform in [0,100).
% gcc 16.2 -O3 -march=native, AMD 7950X3D at 4.192 GHz, single core
% (affinity pinned, raised priority), median of 15 rounds with a 256 MB
% flush before each sample; $\\pm$ is the interquartile range.
% Source: results/benchmark_data.csv, regenerated by tools/render_tables.py from the
% current run of
%   python tools/run_bench.py --core 1 --exe build/bench.exe
% ({RUN_NOTE}). The full run history,
% including the contended ones, is in docs/PERFORMANCE.md section 11.1.
% "Dial" is compared against a 4-ary index-heap Dijkstra given the same
% thread-local reusable workspace as the bucket engine.
\\begin{{table}}[t]
\\caption{{Single-source shortest paths on random graphs. The bucket engine
(Dial) is compared against a 4-ary heap Dijkstra given an identical
thread-local reusable workspace. Ratios below 1.0 would mean the bucket
engine loses; it does not, at any size measured. Medians of 15 rounds;
$\\pm$ is the interquartile range, which widens at the largest sizes where
a single sample no longer fits comfortably in the last-level cache.}}
\\label{{tab:random}}
\\centering
\\small
\\begin{{tabular}}{{r r r r r}}
\\toprule
$n$ & $m$ & Dijkstra (ms) & Dial (ms) & Dial speedup \\\\
\\midrule
{chr(10).join(out)}
\\bottomrule
\\end{{tabular}}
\\end{{table}}
"""
path = ROOT / "paper" / "tables" / "random.tex"
write(path, tex)