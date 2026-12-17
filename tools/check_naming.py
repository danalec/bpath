"""Check that the project uses its canonical name `bpath` everywhere.

    python tools/check_naming.py

The project was renamed from DDMMSY to `bpath` so it is never confused with
DMSSY (Duan, Mao, Mao, Shu, Yin, STOC 2025). Legacy `DDMMSY`/`ddmmsy` and
dropped-m `DDMSY`/`ddmsy` spellings must not appear in tracked files or
filenames.

Only two immutable historical references are exempted on matching lines:
  * git object citations of the form `<hex>:path` (e.g. `6c17284a:src/ddmmsy.c`),
    which must retain the path the object had at that commit;
  * archived run log paths and files under `results/runs/...` (and scratch
    `build/runs/...`), which preserve verbatim historical pre-rename logs.

Checks the spelling in tracked text files and in the names of the files
themselves.
"""

import re
import subprocess
import sys

WRONG = re.compile(r"(?<![A-Za-z0-9_])(?:[Dd]dmmsy|DDMMSY|[Dd]dmsy|DDMSY)")
GIT_SPEC = re.compile(r"\b[0-9a-f]{7,40}:[A-Za-z0-9_./-]+")
RUN_LOG = re.compile(r"(?:build|results)/runs/[A-Za-z0-9_./-]+")
BINARY = {".pdf", ".png", ".jpg", ".jpeg", ".gif", ".zip", ".exe", ".obj",
          ".o", ".dll", ".lib", ".pdb", ".so", ".a", ".dylib"}
# Enumerated exclusions (never globbed):
# - tools/check_naming.py defines the forbidden patterns themselves;
# - tools/render_standalone.py parses archived pre-rename probe logs in results/runs/.
EXCLUDED = {
    "tools/check_naming.py",
    "tools/render_standalone.py",
}


def main() -> int:
    files = subprocess.run(
        ["git", "ls-files"], capture_output=True, text=True, encoding="utf-8"
    ).stdout.split()
    files = [
        f
        for f in files
        if f.replace("\\", "/") not in EXCLUDED
        and not f.replace("\\", "/").startswith("results/runs/")
    ]
    bad = []

    for f in files:
        if any(f.lower().endswith(s) for s in BINARY):
            continue
        if WRONG.search(f):
            print(f"  BAD NAME  {f}")
            bad.append((f, "file name"))
            continue
        try:
            raw = open(f, "rb").read()
        except OSError:
            continue
        if b"\x00" in raw:
            continue
        text = raw.decode("utf-8", errors="ignore")
        for i, line in enumerate(text.splitlines(), 1):
            cleaned = RUN_LOG.sub("", GIT_SPEC.sub("", line))
            if WRONG.search(cleaned):
                print(f"  {f}:{i}: {line.strip()[:100]}")
                bad.append((f, f"line {i}"))

    if not files:
        print("FAIL: no tracked file was found to scan, so this would be")
        print("      passing on nothing.")
        return 1

    if bad:
        print(f"FAIL: {len(bad)} occurrence(s) of legacy DDMMSY / dropped-m DDMSY spelling")
        print("      the project name is `bpath` (use DMSSY only for the STOC 2025 paper)")
        return 1
    print(f"ok: {len(files)} tracked file(s), canonical `bpath` naming throughout")
    return 0


if __name__ == "__main__":
    sys.exit(main())
