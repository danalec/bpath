"""Check that every tool script is documented, and every gate is also invoked.

    python tools/check_gate_list.py

A tool nobody is told about is a tool nobody runs. A gate needs two things:
a contributor has to be told to run it, and the CI has to run it. Both are
prose or config, and both drift. The CONTRIBUTING list was missing
check_paper.py entirely while CI ran it; dial/tools/summarize.py sat in the
tree with a docstring explaining that the README's numbers come from it and
not one word about it anywhere else.

So every *.py under tools/ and dial/tools/ has to be named in
CONTRIBUTING.md -- gates and utilities alike. And every check_*.py, being a
gate, additionally has to be invoked in one of the two files the CI executes
that call gates: .woodpecker.yml directly, and tools/linux_matrix.sh which
the matrix step runs. Including this one.
"""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "CONTRIBUTING.md"
SCAN_DIRS = [ROOT / "tools", ROOT / "dial" / "tools"]
# The two places the CI invokes gates. run_lint.ps1 and run_sanitizers.*
# are themselves gates but call no check_ tool.
CI_SOURCES = [ROOT / ".woodpecker.yml", ROOT / "tools" / "linux_matrix.sh"]


def main() -> int:
    tools = []
    for d in SCAN_DIRS:
        if not d.is_dir():
            continue
        tools += sorted(p.name for p in d.glob("*.py"))
    if not tools:
        print("FAIL: no tool scripts found; this check is looking at the wrong place")
        return 1

    doc = DOC.read_text(encoding="utf-8")

    # "Invoked" means a command line, not a mention. The CI comments name
    # tools to explain why they exist -- check_paper.py is named in one of
    # them -- and matching those made this gate pass on a CI that no longer
    # ran the tool. Strip comments, then require a line that actually calls
    # the interpreter.
    invoked_lines = []
    for p in CI_SOURCES:
        if not p.exists():
            continue
        for line in p.read_text(encoding="utf-8").splitlines():
            code = line.split("#", 1)[0]
            if "python" in code:
                invoked_lines.append(code)
    ci = "\n".join(invoked_lines)

    print(f"{len(tools)} tool script(s) under tools/ and dial/tools/")
    bad = []
    for t in tools:
        listed = re.search(rf"\b{re.escape(t)}\b", doc) is not None
        is_gate = t.startswith("check_")
        invoked = (not is_gate) or re.search(rf"\b{re.escape(t)}\b", ci) is not None
        print(f"  {'ok ' if listed and invoked else 'MISSING'}  {t}"
              f"{'' if listed else '  (not in CONTRIBUTING.md)'}"
              f"{'' if invoked else '  (a gate the CI does not invoke)'}")
        if not (listed and invoked):
            bad.append(t)

    if bad:
        print(f"FAIL: {len(bad)} tool(s) are not documented, or are gates the CI "
              f"does not run: {', '.join(bad)}")
        print("      a tool nobody runs, or nobody is told to run, is not a tool")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
