#!/usr/bin/env python3
"""Amalgamate the dial headers and the benchmark driver into one .c file.

The objective asks for "single-file or header-only if possible". This project is
header-only already (dial/include/*.h); this script produces the single-file
form as well, for anyone who wants one translation unit they can drop into a
project without an include path.

    python tools/amalgamate.py            # -> build/dial_single.c
    python tools/amalgamate.py --out x.c

The output is mechanically derived from the headers: it is their text in
dependency order with the include guards and the cross-includes removed. It is
generated, never edited, so it cannot drift from the sources except by being
regenerated. tools/check_amalgamation.py compares the CSVs the two builds emit,
so a drift in the derivation shows up as a row difference rather than as a
silent staleness.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

# Dependency order: each header may only use what precedes it.
HEADERS = [
    "dial_util.h",
    "dial_queue.h",
    "dial_graph.h",
    "dial_heaps.h",
    "dial_dijkstra.h",
]
DRIVER = "src/bench_dial.c"

BANNER = """\
/* GENERATED FILE -- do not edit.
 *
 * Single-file amalgamation of the dial bucket queue and its benchmark, produced
 * by tools/amalgamate.py from:
 *
{detail}
 *
 * Build:
 *   gcc -std=c11 -O3 -march=native dial_single.c -o dial_single
 */

#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(_WIN32)
#include <windows.h>
#endif

"""


def strip_includes(text: str, self_name: str) -> str:
    """Drop the project's own #include lines and system includes we re-provide."""
    out = []
    for line in text.splitlines(keepends=True):
        stripped = line.strip()
        if stripped.startswith('#include "dial_'):
            continue
        if stripped in (
            "#include <stdarg.h>",
            "#include <stdint.h>",
            "#include <stdio.h>",
            "#include <stdlib.h>",
            "#include <string.h>",
            "#include <time.h>",
        ):
            continue
        if stripped == "#include <windows.h>":
            continue
        out.append(line)
    return "".join(out)


def strip_guards(text: str) -> str:
    """Remove the include guards (#ifndef NAME_H / #define NAME_H / #endif).

    Three lines go: the opening #ifndef, its #define, and the matching #endif.
    Everything between is kept, including every other conditional in the header
    -- the __cplusplus wrappers, the clock selection, the MSVC bit-scan
    fallback. Deleting every #endif instead of the guard's own would unbalance
    all of them, so the depth counter matters.
    """
    guard_re = re.compile(r"#ifndef (DIAL_[A-Z_]+_H)\s*$")
    out: list[str] = []
    depth = 0
    expect_define = False
    for line in text.splitlines(keepends=True):
        stripped = line.strip()
        if expect_define:
            expect_define = False  # this is the guard's #define
            continue
        m = guard_re.match(stripped)
        if m:
            expect_define = True
            continue
        if stripped.startswith("#if"):
            depth += 1
            out.append(line)
            continue
        if stripped.startswith("#endif"):
            if depth == 0:
                continue  # closes the include guard
            depth -= 1
            out.append(line)
            continue
        out.append(line)
    return "".join(out)


def main() -> int:
    ap = argparse.ArgumentParser()
    here = Path(__file__).resolve().parent.parent
    ap.add_argument("--out", default=str(here / "build" / "dial_single.c"))
    ap.add_argument("--root", default=str(here))
    args = ap.parse_args()

    root = Path(args.root)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    parts: list[str] = []
    detail_lines: list[str] = []
    for name in HEADERS:
        src = root / "include" / name
        text = src.read_text(encoding="utf-8")
        parts.append(strip_guards(strip_includes(text, name)))
        detail_lines.append(f" *   include/{name}  ({len(text.splitlines())} lines)")

    driver = root / DRIVER
    driver_text = strip_includes(driver.read_text(encoding="utf-8"), DRIVER)
    parts.append(driver_text)
    detail_lines.append(f" *   {DRIVER}  ({len(driver.read_text(encoding='utf-8').splitlines())} lines)")

    banner = BANNER.format(detail="\n".join(detail_lines))
    combined = banner + "\n".join(parts)
    out_path.write_text(combined, encoding="utf-8", newline="\n")
    print(f"wrote {out_path} ({len(combined.splitlines())} lines)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())