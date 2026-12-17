"""Check that the quoted test count matches what the suite actually reports.

    python3 dial/tools/check_suite_count.py <dial_suite binary>

The count is the one published figure in this project that cannot be
re-derived from a file: every other number in the READMEs comes from a CSV
or from the layout, and has a gate reading it back. This one only exists
while the suite runs, so the gate has to run it. That is the whole reason
it is a separate tool rather than a line in check_readme_numbers.py.

It also fails when the suite reports failures, so a red suite cannot be
described as passing by a README that has not been told.
"""

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
# Every file that quotes the count. Keeping the list here means adding a new
# citation without adding it here is a visible omission.
QUOTERS = ["README.md", "dial/README.md", "CHANGELOG.md"]


def main() -> int:
    if len(sys.argv) != 2:
        print("usage: check_suite_count.py <dial_suite binary>")
        return 2
    exe = Path(sys.argv[1])
    if not exe.exists():
        print(f"FAIL: {exe} does not exist -- build dial_suite first")
        return 1

    out = subprocess.run([str(exe)], capture_output=True, text=True)
    m = re.search(r"(\d+) checks, (\d+) failures", out.stdout)
    if not m:
        print(f"FAIL: {exe} printed no check summary")
        print(out.stdout[-400:])
        return 1
    checks, failures = int(m.group(1)), int(m.group(2))
    print(f"suite reports {checks} checks, {failures} failures")

    if failures != 0:
        print(f"FAIL: the suite is red ({failures} failures); no README may "
              f"describe it as passing")
        return 1

    bad = 0
    for rel in QUOTERS:
        p = ROOT / rel
        if not p.exists():
            print(f"FAIL: {rel} is listed as quoting the count but does not exist")
            bad += 1
            continue
        text = p.read_text(encoding="utf-8")
        # The count is written "42102", "42 102", or "42,102". Exclude lines
        # that quote test_bpath.c's own check count in root-level docs.
        lines = [ln for ln in text.splitlines() if "test_bpath" not in ln]
        scoped = "\n".join(lines)
        quoted = {
            int(x.replace(" ", "").replace(",", ""))
            for x in re.findall(r"(?<![0-9,])(\d[\d ,]{2,}?)\s*[- ]?check", scoped)
        }
        if not quoted:
            print(f"FAIL: {rel} quotes no check count")
            bad += 1
        elif quoted != {checks}:
            print(f"FAIL: {rel} quotes {sorted(quoted)}, the suite reports {checks}")
            bad += 1
        else:
            print(f"  ok  {rel} quotes {checks}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
