"""Check that every git object cited by hand in a document resolves.

    python tools/check_git_refs.py

check_refs.py covers path:line references and check_paper.py covers
\\ref/\\cite, but a third kind is written straight into prose and commands:
``git cat-file blob <rev>:src/<file>``. The revision is the only thing
tying that sentence to the code it describes -- the provenance for a claim
about code history, exactly as a table number is the provenance for a claim
about a measurement.

Those ids break in two silent ways. Rewriting the history -- a rebase, or a
rename carried through the past -- replaces every commit hash at once, and
the document keeps telling the reader to run a command that fails. That is
the one change most likely to happen late, when nobody re-reads
PERFORMANCE.md. And a typo in the id is indistinguishable from a valid one,
since a hash is not prose anyone reads.

So both forms must resolve through ``git cat-file -e``: a bare ``rev``
quoted in prose -- "Base commit: ``<rev>``" names no git command at all,
which is exactly why a narrower rule misses it -- and every ``rev:path``
on a line mentioning git. When one does not resolve, the close names at that
revision are printed.

A shallow clone does not contain the old objects at all, so a missing object
there is a warning and not a failure: the gate must not claim to have
verified what the checkout cannot contain. It says so and passes.
"""

from __future__ import annotations

import difflib
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

SCAN = ["README.md", "docs/PERFORMANCE.md", "docs/THEORY_AUDIT.md",
        "CONTRIBUTING.md", "CHANGELOG.md", "FINDINGS.md",
        "docs/INTERPRETATION.md", "paper/bpath.tex", "dial/README.md",
        "AGENTS.md"]

# A revision is 7-40 hex digits; a path is anything non-space after a colon.
# The line must mention git, which is what keeps a URL or a ratio from
# matching -- rev:path on its own is too common in prose.
REV_PATH = re.compile(r"\b([0-9a-f]{7,40}):([A-Za-z0-9_./-]+)")
REV_ONLY = re.compile(r"\b([0-9a-f]{7,40})\b")

# A revision quoted in prose is a citation whatever the line says, and hex
# between backticks is unambiguous -- no number in these documents is quoted
# that way. This is the form the git filter misses: "Base commit: `<rev>`"
# names no git command, and it is exactly the reference a rewrite strands.
# Two shas escaped a sweep that looked only at git commands. LaTeX quotes the
# same way with ``...''.
REV_QUOTED = re.compile(r"\x60([0-9a-f]{7,40})\x60")
REV_QUOTED_TEX = re.compile(r"\x60\x60([0-9a-f]{7,40})''")


def shallow() -> bool:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "--is-shallow-repository"],
            cwd=ROOT, capture_output=True, text=True, timeout=30,
        )
    except (OSError, subprocess.SubprocessError):
        return False
    return out.returncode == 0 and out.stdout.strip() == "true"


def flat_mirror() -> bool:
    """True on a squashed mirror rooted at a rootless `bpath v*` commit."""
    try:
        cnt = subprocess.run(
            ["git", "rev-list", "--count", "HEAD"],
            cwd=ROOT, capture_output=True, text=True, timeout=30,
        )
        if cnt.returncode == 0 and cnt.stdout.strip() == "1":
            return True
        root_msg = subprocess.run(
            ["git", "log", "--max-parents=0", "--format=%s", "HEAD"],
            cwd=ROOT, capture_output=True, text=True, timeout=30,
        )
    except (OSError, subprocess.SubprocessError):
        return False
    if root_msg.returncode != 0:
        return False
    roots = [ln.strip() for ln in root_msg.stdout.splitlines() if ln.strip()]
    return len(roots) == 1 and roots[0].startswith("bpath v")


def have_git() -> bool:
    """False outside a git checkout: a tarball has no objects to resolve."""
    try:
        out = subprocess.run(
            ["git", "rev-parse", "--git-dir"],
            cwd=ROOT, capture_output=True, text=True, timeout=30,
        )
    except (OSError, subprocess.SubprocessError):
        return False
    return out.returncode == 0


def exists(spec: str) -> bool:
    """True when git can produce the object named by spec."""
    try:
        out = subprocess.run(
            ["git", "cat-file", "-e", spec],
            cwd=ROOT, capture_output=True, text=True, timeout=30,
        )
    except (OSError, subprocess.SubprocessError):
        return False
    return out.returncode == 0


def near_misses(rev: str, path: str) -> list[str]:
    """Paths at that commit which the given name could have meant.

    Reporting only "cannot produce" hides the usual cause. The id is right
    and the command is right; one character of the path is not. A path
    written from memory drifts toward the spelling the project prefers
    rather than the one the path must carry, and the two differ by exactly
    enough to be unnoticed. The close names at that revision say which one
    the path has to be.
    """
    try:
        out = subprocess.run(
            ["git", "ls-tree", "-r", "--name-only", rev],
            cwd=ROOT, capture_output=True, text=True, timeout=30,
        )
    except (OSError, subprocess.SubprocessError):
        return []
    if out.returncode != 0:
        return []
    return difflib.get_close_matches(path, out.stdout.splitlines(), n=3, cutoff=0.6)


def main() -> int:
    if not have_git():
        print("SKIP: not a git checkout -- nothing here can resolve an object")
        return 0
    is_shallow = shallow()
    is_flat = flat_mirror()
    checked = 0
    missing: list[str] = []
    seen: set[str] = set()

    for rel in SCAN:
        p = ROOT / rel
        if not p.exists():
            continue
        for i, line in enumerate(
                p.read_text(encoding="utf-8").splitlines(), 1):
            # Prose quotations first, and deliberately without the git
            # filter below: a rev quoted in a sentence is a citation whether
            # or not a command sits next to it.
            for pat in (REV_QUOTED, REV_QUOTED_TEX):
                for m in pat.finditer(line):
                    rev = m.group(1)
                    if rev in seen:
                        continue
                    seen.add(rev)
                    checked += 1
                    if not exists(rev):
                        missing.append(f"{rel}:{i}: git cannot produce {rev}")
            if "git" not in line:
                continue
            for m in REV_PATH.finditer(line):
                spec = f"{m.group(1)}:{m.group(2)}"
                if spec in seen:
                    continue
                seen.add(spec)
                checked += 1
                if not exists(spec):
                    rev, path = spec.split(":", 1)
                    msg = f"{rel}:{i}: git cannot produce {spec}"
                    near = near_misses(rev, path)
                    if near:
                        msg += ("\n"
                                f"        at {rev} the close name(s) are: "
                                + ", ".join(near)
                                + "  -- a file must keep the name it had then")
                    missing.append(msg)
            # A bare revision is only a citation when the command names the
            # object directly: "git show <rev>". A rev that already came
            # with a path above is not re-tested on its own.
            for m in REV_ONLY.finditer(line):
                rev = m.group(1)
                if f"{rev}:" in line[m.start():m.start() + 45]:
                    continue
                if rev in seen:
                    continue
                seen.add(rev)
                checked += 1
                if not exists(rev):
                    missing.append(f"{rel}:{i}: git cannot produce {rev}")

    # Zero citations found is not zero citations broken. Both patterns -- a
    # rev quoted in prose, and a rev:path on a line naming git -- come out of
    # regexes over prose, and a regex that stops matching leaves this green on
    # a document that cites plenty. The count is the evidence it looked.
    if checked == 0:
        print("FAIL: no git object citation was found at all, so this gate")
        print("      would be resolving nothing and passing.")
        return 1

    if missing and (is_shallow or is_flat):
        kind = "shallow clone" if is_shallow else "1-commit flat mirror"
        for line in missing:
            print(f"WARN: {line}")
        print(f"warn: {len(missing)} of {checked} git reference(s) unresolved "
              f"-- {kind}, old objects absent; not counted as a failure")
        return 0

    if missing:
        for line in missing:
            print(f"  {line}")
        print(f"FAIL: {len(missing)} of {checked} git reference(s) do not resolve")
        return 1

    suffix = " (shallow clone)" if is_shallow else (" (1-commit flat mirror)" if is_flat else "")
    print(f"ok: {checked} git object reference(s) resolve" + suffix)
    return 0


if __name__ == "__main__":
    sys.exit(main())
