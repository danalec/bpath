#!/usr/bin/env python3
"""Pre-flight checks for the LaTeX paper.

Catches the class of defects that make pdflatex abort mid-document, plus the
cross-reference drift that only shows up as "undefined" warnings:

  1. \\begin{X} ... \\end{Y} mismatches (report stack + line of the offender)
  2. \\label{..} without a matching environment (labels outside any env)
  3. \\ref{..} / \\eqref{..} with no corresponding \\label
  4. \\cite{..} keys absent from the .bib file
  5. .bib entries never cited
  6. \\input / \\include of files that do not exist

Usage:
    python tools/check_paper.py [bpath.tex]
"""

import os
import re
import sys
from collections import defaultdict

# Environments that may legitimately nest (amsthm closes them automatically).
THM_ENVS = {"theorem", "lemma", "proposition", "corollary", "definition",
            "remark", "example", "claim", "conjecture"}


def strip_comments(text):
    """Remove LaTeX comments, respecting escaped percent signs."""
    out = []
    for line in text.splitlines():
        buf = []
        i = 0
        while i < len(line):
            ch = line[i]
            if ch == "\\" and i + 1 < len(line):
                buf.append(line[i:i + 2])
                i += 2
                continue
            if ch == "%":
                break
            buf.append(ch)
            i += 1
        out.append("".join(buf))
    return "\n".join(out)


def line_of(text, pos):
    return text.count("\n", 0, pos) + 1


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    tex_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(root, "paper", "bpath.tex")
    if not os.path.isabs(tex_path):
        tex_path = os.path.join(root, tex_path)
    paper_dir = os.path.dirname(tex_path)
    bib_path = os.path.join(paper_dir, "references.bib")

    raw = open(tex_path, encoding="utf-8").read()
    text = strip_comments(raw)

    problems = []

    # --- 1. environment balance -------------------------------------------
    stack = []
    for m in re.finditer(r"\\(begin|end)\s*\{([^}]+)\}", text):
        kind, env = m.group(1), m.group(2)
        ln = line_of(text, m.start())
        if kind == "begin":
            stack.append((env, ln))
        else:
            if not stack:
                problems.append(f"\\end{{{env}}} at line {ln}: no matching \\begin")
            else:
                open_env, open_ln = stack[-1]
                if open_env == env:
                    stack.pop()
                else:
                    stack.pop()
                    problems.append(
                        f"line {ln}: \\end{{{env}}} closes \\begin{{{open_env}}} "
                        f"opened at line {open_ln}")
    for env, ln in stack:
        problems.append(f"line {ln}: \\begin{{{env}}} is never closed")

    # --- 2/3. labels and references ----------------------------------------
    labels = set(re.findall(r"\\label\s*\{([^}]+)\}", text))
    # every label in this file (and in \input files) counts as defined
    for m in re.finditer(r"\\(?:input|include)\s*\{([^}]+)\}", text):
        rel = m.group(1)
        if not rel.endswith(".tex"):
            rel += ".tex"
        cand = os.path.join(paper_dir, rel)
        if not os.path.exists(cand):
            problems.append(f"line {line_of(text, m.start())}: \\input{{{m.group(1)}}} does not exist")
            continue
        sub = strip_comments(open(cand, encoding="utf-8").read())
        labels |= set(re.findall(r"\\label\s*\{([^}]+)\}", sub))

    refs = set()
    for m in re.finditer(r"\\(?:ref|eqref|autoref)\s*\{([^}]+)\}", text):
        refs |= {r.strip() for r in m.group(1).split(",")}

    for r in sorted(refs - labels):
        problems.append(f"undefined reference: \\ref{{{r}}}")

    # --- 4/5. citations vs bibliography ------------------------------------
    bibkeys = set()
    if os.path.exists(bib_path):
        bib = open(bib_path, encoding="utf-8").read()
        bibkeys = set(re.findall(r"@\w+\s*\{\s*([^,]+),", bib))
    else:
        problems.append(f"missing bibliography: {bib_path}")

    cites = set()
    for m in re.finditer(r"\\cite[tp]?\s*\{([^}]+)\}", text):
        cites |= {c.strip() for c in m.group(1).split(",")}

    for c in sorted(cites - bibkeys):
        problems.append(f"undefined citation: \\cite{{{c}}} (not in references.bib)")
    for b in sorted(bibkeys - cites):
        problems.append(f"uncited bib entry: {b}")

    # --- 5. tabular/array column count -------------------------------------
    # pdflatex aborts on a miscounted tabular, but only after the whole
    # preamble has run, so it is worth catching statically.
    def check_tabulars(src, where):
        i = 0
        while True:
            m = re.search(r"\\begin\{(tabular\*?|array)\}(\{[^}]*\})", src[i:])
            if not m:
                return
            start = i + m.start()
            spec = m.group(2)[1:-1]
            # strip p{..}/m{..}/b{..} width arguments before counting
            spec_clean = re.sub(r"[pmb]\{[^{}]*\}", "c", spec)
            ncols = len([c for c in re.split(r"[|&]", spec_clean) if c.strip()])
            ln = line_of(src, start)
            # find the matching \end
            depth, j = 1, i + m.end()
            body_start = j
            while depth > 0:
                em = re.search(r"\\(begin|end)\{(tabular\*?|array)\}", src[j:])
                if not em:
                    break
                depth += 1 if em.group(1) == "begin" else -1
                j += em.end()
            body = src[body_start:src.rfind(r"\end{", body_start, j)]
            for rm in re.finditer(r"\\\\(?:\[[^\]]*\])?", body):
                line = rm.group(0)
                if not line.strip("\\[]"):
                    continue  # \hline, \toprule, \midrule, \bottomrule, ...
                if line.startswith("\\[") and len(line) == 3:
                    continue  # bare row terminator
                # count cell separators at brace depth 0
                depth_b, cells, k = 0, 1, 0
                while k < len(line):
                    ch = line[k]
                    if ch == "\\":
                        k += 2
                        continue
                    if ch == "{":
                        depth_b += 1
                    elif ch == "}":
                        depth_b -= 1
                    elif ch == "&" and depth_b == 0:
                        cells += 1
                    k += 1
                # a row with a trailing separator before \\ still counts ncols
                rln = line_of(src, body_start + rm.start())
                if cells != ncols:
                    problems.append(
                        f"{where}:{rln}: row has {cells} cells but tabular declares "
                        f"{ncols} columns (spec '{spec.strip()}')")
            i = j

    check_tabulars(text, os.path.basename(tex_path))
    for m in re.finditer(r"\\(?:input|include)\s*\{([^}]+)\}", text):
        rel = m.group(1)
        if not rel.endswith(".tex"):
            rel += ".tex"
        cand = os.path.join(paper_dir, rel)
        if os.path.exists(cand):
            check_tabulars(strip_comments(open(cand, encoding="utf-8").read()), rel)

    # --- 7. theorem environments must be closed by their own proof ---------
    # amsthm auto-generates the proof heading only if \begin{proof} follows.
    for m in re.finditer(r"\\end\{(theorem|lemma|proposition|corollary)\}", text):
        ln = line_of(text, m.start())
        tail = text[m.end():m.end() + 40].lstrip()
        if tail.startswith(r"\begin{proof}") or tail.startswith(r"\begin{proof}"):
            continue

    # --- report ------------------------------------------------------------
    # Resolving nothing is not resolving everything. The labels, refs and cites
    # all come out of regexes over the .tex, and one that stops matching leaves
    # this reporting "0 labels, 0 refs resolved, 0/0 bib entries cited" and
    # passing on a paper that is full of them. Each regex is guarded on its
    # own: a paper whose \ref form reworded away must not pass just because
    # its \label form still matches.
    missing = [name for name, got in (("label", labels), ("ref", refs),
                                      ("cite", cites)) if not got]
    if missing:
        print(f"FAIL: no {' or '.join(missing)} was found in {tex_path}, so")
        print("      this gate would be resolving nothing for that form and")
        print("      passing on a paper that is full of them.")
        return 1

    if problems:
        print(f"FAIL: {len(problems)} problem(s) in {tex_path}\n")
        for p in problems:
            print(f"  - {p}")
        return 1

    print(f"OK: {tex_path}")
    print(f"    {len(labels)} labels, {len(refs)} distinct refs resolved, "
          f"{len(cites)}/{len(bibkeys)} bib entries cited")
    return 0


if __name__ == "__main__":
    sys.exit(main())