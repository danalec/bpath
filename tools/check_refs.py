"""Check that hard-coded cross-references resolve.

    python tools/check_refs.py

check_paper.py resolves the paper's internal \\ref{} and \\cite{}, but a
reference written from one document into another by hand -- "section 4 of
PERFORMANCE.md", "Lemma 4.4" -- is prose no gate parses. Those go stale the
moment the target renumbers: add a lemma to the paper and every hard-coded
"Lemma N.M" elsewhere silently points at the wrong one. One such reference
already described a different binary's measurement before it was corrected.

Three rules, and deliberately only these three, because anything looser
starts guessing which document a bare §N means:

  * In PERFORMANCE.md, every §N and §N.M resolves to one of its own headings.
  * Where a line names PERFORMANCE.md before a §N, that N resolves there.
  * Anywhere, "Lemma N.M" resolves to the paper's N.M-th lemma.

Existence is what this checks, not meaning -- a reference to a real section
about something else still reads as correct here. That is the limit of an
automatic check on prose and it is why the last correction to one of these
was made by reading.
"""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PERF = ROOT / "docs" / "PERFORMANCE.md"
PAPER = ROOT / "paper" / "bpath.tex"
SCAN = ["README.md", "FAQ.md", "docs/PERFORMANCE.md", "CONTRIBUTING.md",
        "CHANGELOG.md", "dial/README.md"]


def perf_sections():
    """Numbered section ids, e.g. {'9', '9.4'}."""
    ids = set()
    for line in PERF.read_text(encoding="utf-8").splitlines():
        m = re.match(r"^#{2,3}\s+(\d+(?:\.\d+)*)(?:\.)?\s", line)
        if m:
            ids.add(m.group(1))
    return ids


def paper_lemmas():
    """Lemma numbers per section, e.g. {4: 6} -- section 4 has six lemmas."""
    text = PAPER.read_text(encoding="utf-8")
    sec = 0
    counts = {}
    for line in text.splitlines():
        if re.match(r"^\s*\\section\*?\{", line):
            sec += 1
            counts.setdefault(sec, 0)
        elif re.match(r"^\s*\\begin\{lemma\}", line) and sec:
            counts[sec] = counts.get(sec, 0) + 1
    return counts


def main() -> int:
    if not PERF.exists() or not PAPER.exists():
        print("FAIL: PERFORMANCE.md or paper/bpath.tex is missing")
        return 1
    secs = perf_sections()
    lemmas = paper_lemmas()
    print(f"PERFORMANCE.md: {len(secs)} numbered sections; "
          f"paper: {sum(lemmas.values())} lemmas in {len(lemmas)} sections")

    bad = 0
    checked = 0
    for rel in SCAN:
        p = ROOT / rel
        if not p.exists():
            continue
        for i, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1):
            # A §N belongs to PERFORMANCE.md only when the line says so or
            # the reference sits in PERFORMANCE.md itself -- and even there,
            # "paper §6.2" names the paper and is not resolvable here.
            perf_wanted = ("PERFORMANCE" in line) or rel == "docs/PERFORMANCE.md"
            if re.search(r"paper\s*[~§]", line):
                perf_wanted = False
            for m in re.finditer(r"§\s?(\d+)(?:\.(\d+))?", line):
                if not perf_wanted:
                    continue  # could be the paper's; not resolvable here
                ref = m.group(1) + ("." + m.group(2) if m.group(2) else "")
                checked += 1
                if ref not in secs:
                    print(f"  {rel}:{i}: §{ref} is not a PERFORMANCE.md section")
                    bad += 1
            for m in re.finditer(r"Lemma\s+(\d+)\.(\d+)", line):
                checked += 1
                sec, idx = int(m.group(1)), int(m.group(2))
                if lemmas.get(sec, 0) < idx:
                    print(f"  {rel}:{i}: Lemma {sec}.{idx} does not exist -- "
                          f"section {sec} has {lemmas.get(sec, 0)} lemmas")
                    bad += 1

    # Zero references found is not zero references broken. Both patterns --
    # a §N and a Lemma N.M -- come out of regexes over prose, and a regex that
    # stops matching leaves this green on a document full of references.
    if checked == 0:
        print("FAIL: no hard-coded reference was found at all, so this gate")
        print("      would be resolving nothing and passing.")
        return 1

    if bad:
        print(f"FAIL: {bad} of {checked} hard-coded reference(s) do not resolve")
        return 1
    print(f"ok: {checked} hard-coded reference(s) resolve")
    return 0


if __name__ == "__main__":
    sys.exit(main())
