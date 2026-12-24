#!/usr/bin/env python3
"""Check that every documented build command has a complete source list.

The docs carry the commands that regenerate the published numbers, and two of
them did not link: they named the engines but not src/workspace.c, so
`dmmsy_ws_get` and `dmmsy_check_single` came back undefined. Nothing caught it
because nothing built what the docs say to build.

This does not compile -- that would be slow and machine-dependent. It checks
the structural invariant instead: a command that names an engine names the
workspace and the common code with it, and does not name src/benchmark.c
alongside another translation unit that also defines main.

Run: python tools/check_build_commands.py   (exit 0 = every command is closed)
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# Where the build commands live.
DOCS = [
    ROOT / "README.md",
    ROOT / "docs" / "PERFORMANCE.md",
    ROOT / "CONTRIBUTING.md",
    ROOT / "AGENTS.md",
    ROOT / "paper" / "tables" / "visits.tex",
    ROOT / "paper" / "tables" / "chain.tex",
    ROOT / "paper" / "tables" / "scale.tex",
]

ENGINES = {
    "src/dijkstra.c",
    "src/bpath_dial.c",
    "src/bpath.c",
    "src/bpath_astar.c",
    "src/bpath_routing.c",
    "src/bpath_compact.c",
    "src/dmmsy_opt.c",
    "src/dmmsy_res.c",
}
V02_MODULES = {
    "src/bpath_astar.c",
    "src/bpath_routing.c",
    "src/bpath_compact.c",
}
NEEDED_WITH = {"src/common.c", "src/workspace.c"}
# Two mains in one link is the other way a documented command fails.
MAIN_HOLDER = "src/benchmark.c"
MAIN_TESTS = {"tests/hardening.c", "tests/test_bpath.c", "dial/tests/test_dial.c"}

failures: list[str] = []
seen = 0


def expand(token: str) -> set[str]:
    """Normalise a source token: strip braces/commas from `src/{a,b}.c`."""
    token = token.strip().strip('"').replace("\\", "/")
    return {token}


def check_command(line: str, where: str) -> None:
    global seen
    # Only gcc/clang invocations.
    if not re.match(r"\s*(gcc|clang)\b", line):
        return
    # A shell variable for the sources is a glob form we cannot evaluate here.
    if "$SRC" in line or "${SRC}" in line:
        return
    seen += 1

    # Collect every src/*.c-ish token, expanding `src/{a,b}.c` braces.
    srcs: set[str] = set()
    for m in re.finditer(r"src/[\w{},./-]+\.c", line):
        frag = m.group(0)
        if "{" in frag:
            head, rest = frag.split("{", 1)
            body, tail = rest.split("}", 1)
            for part in body.split(","):
                srcs.add(f"{head}{part}{tail}")
        else:
            srcs.add(frag)

    if not srcs:
        return

    if srcs & ENGINES:
        missing = NEEDED_WITH - srcs
        if missing:
            failures.append(
                f"{where}: engine listed but {sorted(missing)} missing -> "
                f"the link fails on dmmsy_ws_get / dmmsy_check_single\n"
                f"    {line.strip()[:120]}"
            )

    if (srcs & V02_MODULES) and ("src/bpath.c" not in srcs):
        failures.append(
            f"{where}: v0.2 module listed without src/bpath.c -> "
            f"shared BPathWS / SIMD tier helpers will be undefined\n"
            f"    {line.strip()[:120]}"
        )

    # two mains?
    tests = {t for t in MAIN_TESTS if t.replace("\\", "/") in line.replace("\\", "/")}
    if MAIN_HOLDER in srcs and tests:
        failures.append(
            f"{where}: {MAIN_HOLDER} and {sorted(tests)} both define main\n"
            f"    {line.strip()[:120]}"
        )


for doc in DOCS:
    if not doc.exists():
        continue
    text = doc.read_text(encoding="utf-8")
    # Join backslash continuations first: a documented command wrapped across
    # three lines still links as one, and a line-by-line read would call it
    # incomplete for the file list it puts on the second line.
    logical = []
    buf = ""
    starts: list[int] = []
    for i, line in enumerate(text.splitlines(), 1):
        if buf == "":
            starts.append(i)
        stripped = line.rstrip()
        if stripped.endswith("\\"):
            buf += stripped[:-1] + " "
        else:
            buf += stripped
            logical.append((starts[-1], buf))
            buf = ""
    if buf.strip():
        logical.append((starts[-1], buf))

    for i, line in logical:
        check_command(line, f"{doc.relative_to(ROOT)}:{i}")

print(f"checked {seen} documented build command(s) in "
      f"{sum(1 for d in DOCS if d.exists())} files")

# Nothing found is not the same as nothing wrong. The command list comes out
# of a regex over prose, and a regex that stops matching -- a fence changed, a
# doc reworded -- leaves this printing "checked 0" and then OK, having
# verified no command at all. That is the same shape as a format gate
# counting a word the toolchain stopped printing.
if seen == 0:
    print("FAIL: no documented build command was found at all, so this would")
    print("      be reporting on commands it never saw.")
    sys.exit(1)

if failures:
    for f in failures:
        print(f"\nFAIL {f}")
    print(f"\nFAIL: {len(failures)} command(s) have an incomplete source list")
    sys.exit(1)

print("OK: every documented build command lists what it links")
