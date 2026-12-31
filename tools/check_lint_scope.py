"""Check that the lint step covers what it claims to cover.

    python tools/check_lint_scope.py

Two exclusions keep the sanitizer probes out of clang-tidy and
clang --analyze, and the reason is real: tools/ubsan_probe.c and
tools/asan_probe.c are planted undefined behaviour, so every static check
would correctly flag them and the gate would be permanently red. The same
two names are written down in tools/run_lint.ps1 and in .woodpecker.yml,
and both comments say the lists must agree.

Nothing was making them agree. That is the drift the comments warn about,
and it is not hypothetical here: the exclusion used to cover clang-format
as well, and clang-format is not a static check -- it moves bytes and leaves
the undefined behaviour where it was. Eight real violations sat in a file
the gate never opened, while the gate printed "FORMAT: clean".

Two rules, then.

The two lists must name the same files. A name dropped from one and not the
other means the same tree is checked differently locally and in CI, which is
the kind of disagreement that only shows up as a surprise.

And every tracked source and header must be clang-format-clean, checked here
over the whole set regardless of what the lint scripts decide to look at. A
file can then never sit outside the format check's reach -- which is exactly
where the eight were.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

PS1 = ROOT / "tools" / "run_lint.ps1"
YML = ROOT / ".woodpecker.yml"

# `-notin @('a.c', 'b.c')` in the PowerShell, `-e "^tools/a.c$"` in the yaml.
PS1_LIST = re.compile(r"notin\s+@\(([^)]*)\)")
QUOTED = re.compile(r"'([^']+)'")
YML_LIST = re.compile(r'-e "\^([^"]+)\$"')


def names_in(text: str, pattern: re.Pattern[str], strip_path: bool) -> set[str]:
    out: set[str] = set()
    for m in pattern.finditer(text):
        for n in QUOTED.findall(m.group(1)) if pattern is PS1_LIST else [m.group(1)]:
            out.add(n.split("/")[-1] if strip_path else n)
    return out


def tracked() -> list[str]:
    r = subprocess.run(["git", "ls-files", "*.c", "*.h"],
                       cwd=ROOT, capture_output=True, text=True)
    return r.stdout.split() if r.returncode == 0 else []


def main() -> int:
    if not PS1.exists() or not YML.exists():
        print("FAIL: tools/run_lint.ps1 or .woodpecker.yml is missing")
        return 1

    ps1 = names_in(PS1.read_text(encoding="utf-8"), PS1_LIST, strip_path=True)
    yml = names_in(YML.read_text(encoding="utf-8"), YML_LIST, strip_path=True)

    bad = 0
    print(f"static-analysis exclusions: {len(ps1)} in run_lint.ps1, "
          f"{len(yml)} in .woodpecker.yml")
    if ps1 != yml:
        bad += 1
        for n in sorted(ps1 ^ yml):
            where = "run_lint.ps1 only" if n in ps1 else ".woodpecker.yml only"
            print(f"  {n}: excluded in {where}")
        print("  the two lists name the same files or the tree is checked "
              "differently locally and in CI")

    files = tracked()
    if not files:
        print("FAIL: git listed no tracked sources, so this is looking at the "
              "wrong place rather than at a clean tree")
        return 1

    r = subprocess.run(["clang-format", "--dry-run", "--Werror", *files],
                       cwd=ROOT, capture_output=True, text=True)
    out = r.stdout + r.stderr
    n = len(re.findall(r"(?m)^(?:.*: )(?:error|warning): ", out))
    print(f"clang-format: {len(files)} tracked file(s), {n} violation(s)")
    if n:
        bad += 1
        for line in out.splitlines():
            if "error:" in line or "warning:" in line:
                print(f"  {line}")
        print("  every tracked source must be clean, including any the lint "
              "scripts skip")

    if bad:
        print(f"FAIL: {bad} lint-scope rule(s) broken")
        return 1
    print("ok: the exclusion lists agree and every tracked source is formatted")
    return 0


if __name__ == "__main__":
    sys.exit(main())
