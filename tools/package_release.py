#!/usr/bin/env python3
"""Verify citation metadata and build upload bundles for Zenodo, arXiv, and conferences.

    python3 tools/package_release.py --check
    python3 tools/package_release.py [--out-dir build/dist]

Generates clean, ready-to-upload distribution artifacts under build/dist/:
  1. bpath-zenodo-v<ver>.zip      -- git-clean source/data/Lean/paper archive for Zenodo upload
  2. bpath-zenodo-v<ver>.tar.gz   -- identical git-clean archive as .tar.gz
  3. bpath-arxiv-v<ver>.tar.gz    -- flat LaTeX + compiled .bbl source bundle for arXiv / ACM JEA
  4. bpath-conference-v<ver>.tar.gz -- compact conference edition + compiled .bbl source bundle
  5. SUBMISSION_GUIDE.md          -- step-by-step upload checklists & copy-paste metadata
  6. SHA256SUMS.txt               -- exact SHA-256 digests of all generated bundles
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PAPER_DIR = ROOT / "paper"
ZENODO_JSON = ROOT / ".zenodo.json"
CITATION_CFF = ROOT / "CITATION.cff"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_metadata() -> str:
    if not ZENODO_JSON.exists():
        raise SystemExit("FAIL: .zenodo.json missing")
    meta = json.loads(ZENODO_JSON.read_text(encoding="utf-8"))
    for req in (
        "title",
        "version",
        "upload_type",
        "publication_date",
        "license",
        "access_right",
        "creators",
        "keywords",
        "description",
    ):
        if req not in meta or not meta[req]:
            raise SystemExit(f"FAIL: .zenodo.json missing non-empty field '{req}'")
    if meta["license"] != "AGPL-3.0-only":
        raise SystemExit(
            f"FAIL: .zenodo.json license must be AGPL-3.0-only, got {meta['license']}"
        )

    if not CITATION_CFF.exists():
        raise SystemExit("FAIL: CITATION.cff missing")
    cff = CITATION_CFF.read_text(encoding="utf-8")
    for token in (
        "cff-version: 1.2.0",
        'license: "AGPL-3.0-only"',
        f'version: "{meta["version"]}"',
        "0009-0002-9725-7779",
        "10.5281/zenodo.25328477",
    ):
        if token not in cff:
            raise SystemExit(f"FAIL: CITATION.cff missing expected entry: {token}")

    for rel in (
        "paper/bpath.tex",
        "paper/bpath.pdf",
        "paper/bpath_conference.tex",
        "paper/bpath_conference.pdf",
    ):
        p = ROOT / rel
        if not p.exists() or p.stat().st_size == 0:
            raise SystemExit(f"FAIL: missing or empty deliverable {rel}")

    print(
        f"OK: release metadata validated (version={meta['version']}, "
        f"Zenodo JSON + CFF 1.2.0 + full/conference PDFs present)"
    )
    return str(meta["version"])


def git_tracked_entries() -> list[tuple[str, int]]:
    out = subprocess.check_output(
        ["git", "ls-files", "--stage"], cwd=ROOT, text=True, encoding="utf-8"
    )
    entries: list[tuple[str, int]] = []
    for line in out.splitlines():
        if not line.strip():
            continue
        meta, path = line.split("\t", 1)
        mode_str = meta.split()[0]
        mode = 0o755 if mode_str == "100755" else 0o644
        if (ROOT / path).is_file():
            entries.append((path, mode))
    return sorted(entries, key=lambda x: x[0])


def build_zenodo_archives(
    ver: str, entries: list[tuple[str, int]], out_dir: Path
) -> tuple[Path, Path]:
    prefix = f"bpath-{ver}"
    fixed_time = (2026, 12, 17, 0, 0, 0)
    fixed_epoch = 1797465600  # 2026-12-17T00:00:00Z

    zip_path = out_dir / f"bpath-zenodo-v{ver}.zip"
    tgz_path = out_dir / f"bpath-zenodo-v{ver}.tar.gz"

    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for rel, mode in entries:
            data = (ROOT / rel).read_bytes()
            zi = zipfile.ZipInfo(f"{prefix}/{rel}", date_time=fixed_time)
            zi.external_attr = ((0o100000 | mode) & 0xFFFF) << 16
            zi.create_system = 3
            zf.writestr(zi, data)

    with tarfile.open(tgz_path, "w:gz") as tf:
        for rel, mode in entries:
            raw = (ROOT / rel).read_bytes()
            ti = tarfile.TarInfo(f"{prefix}/{rel}")
            ti.size = len(raw)
            ti.mode = mode
            ti.mtime = fixed_epoch
            ti.uid = 0
            ti.gid = 0
            ti.uname = "root"
            ti.gname = "root"
            tf.addfile(ti, io.BytesIO(raw))

    return zip_path, tgz_path


def run_cmd(cmd: list[str], cwd: Path) -> None:
    proc = subprocess.run(
        cmd, cwd=cwd, capture_output=True, text=True, encoding="utf-8", errors="replace"
    )
    if proc.returncode != 0:
        raise SystemExit(
            f"FAIL: command {' '.join(cmd)} in {cwd} failed ({proc.returncode}):\n"
            f"{proc.stdout[-1200:]}\n{proc.stderr[-1200:]}"
        )


def build_tex_bundle(
    stem: str, ver: str, out_name: str, out_dir: Path, verify_tex: bool
) -> Path:
    bundle_path = out_dir / out_name
    tex_src = PAPER_DIR / f"{stem}.tex"
    bib_src = PAPER_DIR / "references.bib"
    table_files = sorted((PAPER_DIR / "tables").glob("*.tex"))

    with tempfile.TemporaryDirectory(prefix=f"bpath_{stem}_") as tmp_s:
        stage = Path(tmp_s) / "src"
        (stage / "tables").mkdir(parents=True, exist_ok=True)
        shutil.copy2(tex_src, stage / f"{stem}.tex")
        shutil.copy2(bib_src, stage / "references.bib")
        for tf in table_files:
            shutil.copy2(tf, stage / "tables" / tf.name)

        if verify_tex:
            run_cmd(["pdflatex", "-interaction=nonstopmode", f"{stem}.tex"], stage)
            run_cmd(["bibtex", stem], stage)
            run_cmd(["pdflatex", "-interaction=nonstopmode", f"{stem}.tex"], stage)
            bbl_path = stage / f"{stem}.bbl"
            if not bbl_path.exists() or bbl_path.stat().st_size == 0:
                raise SystemExit(f"FAIL: missing generated {stem}.bbl")
        else:
            pre_bbl = PAPER_DIR / f"{stem}.bbl"
            bbl_path = pre_bbl if (pre_bbl.exists() and pre_bbl.stat().st_size > 0) else None

        # Write clean flat arXiv/conference archive (no .aux/.blg/.log/.out/.pdf).
        include_files: list[tuple[str, bytes]] = [
            ("00README.XXX", f"{stem}.tex\n".encode("utf-8")),
            (f"{stem}.tex", (stage / f"{stem}.tex").read_bytes()),
            ("references.bib", (stage / "references.bib").read_bytes()),
        ]
        if bbl_path is not None:
            include_files.append((f"{stem}.bbl", bbl_path.read_bytes()))
        for tf in table_files:
            include_files.append((f"tables/{tf.name}", (stage / "tables" / tf.name).read_bytes()))

        fixed_epoch = 1797465600
        with tarfile.open(bundle_path, "w:gz") as out_tf:
            for rel, data in include_files:
                ti = tarfile.TarInfo(rel)
                ti.size = len(data)
                ti.mode = 0o644
                ti.mtime = fixed_epoch
                ti.uid = 0
                ti.gid = 0
                ti.uname = "root"
                ti.gname = "root"
                out_tf.addfile(ti, io.BytesIO(data))

        # Simulate arXiv AutoTeX: extract archive cleanly and run pdflatex twice with NO bibtex.
        if verify_tex:
            autotex = Path(tmp_s) / "autotex"
            autotex.mkdir()
            with tarfile.open(bundle_path, "r:gz") as check_tf:
                check_tf.extractall(autotex)
            run_cmd(["pdflatex", "-interaction=nonstopmode", f"{stem}.tex"], autotex)
            run_cmd(["pdflatex", "-interaction=nonstopmode", f"{stem}.tex"], autotex)
            log = (autotex / f"{stem}.log").read_text(encoding="utf-8", errors="ignore")
            overfull = [ln for ln in log.splitlines() if "Overfull" in ln]
            warn = [
                ln
                for ln in log.splitlines()
                if re.search(r"LaTeX Warning:.*(undefined|There were)", ln)
            ]
            if overfull or warn:
                raise SystemExit(
                    f"FAIL: AutoTeX simulation for {out_name} had warnings/overfulls:\n"
                    + "\n".join(overfull + warn)
                )
            pdf_out = autotex / f"{stem}.pdf"
            if not pdf_out.exists() or pdf_out.stat().st_size == 0:
                raise SystemExit(f"FAIL: AutoTeX simulation did not produce {stem}.pdf")

    return bundle_path


def write_guide(ver: str, out_dir: Path, artifacts: list[Path]) -> Path:
    meta = json.loads(ZENODO_JSON.read_text(encoding="utf-8"))
    lines = [
        f"# bpath v{ver} — Publication & Archival Submission Guide",
        "",
        "## Generated Deliverables",
        "",
        "| File | Purpose | Size (bytes) | SHA-256 |",
        "|---|---|---:|---|",
    ]
    purposes = {
        f"bpath-zenodo-v{ver}.zip": "Zenodo direct upload (clean git snapshot: source, Lean 4 proofs, raw logs, docs, full + conference PDFs)",
        f"bpath-zenodo-v{ver}.tar.gz": "Zenodo / long-term mirror tarball (identical tracked snapshot)",
        f"bpath-arxiv-v{ver}.tar.gz": "arXiv (`cs.DS`) & ACM JEA flat LaTeX bundle with pre-compiled `bpath.bbl` + AutoTeX verified",
        f"bpath-conference-v{ver}.tar.gz": "SIAM ALENEX / SEA / ESA Track B compact bundle (`bpath_conference.tex` + `.bbl` + Appendix)",
    }
    sha_lines = []
    for p in artifacts:
        digest = sha256_file(p)
        size = p.stat().st_size
        lines.append(f"| `{p.name}` | {purposes.get(p.name, '')} | {size:,} | `{digest}` |")
        sha_lines.append(f"{digest}  {p.name}")

    lines.extend(
        [
            "",
            "---",
            "",
            "## 1. Zenodo Direct Upload (No GitHub Account Required)",
            "",
            "1. Open `https://zenodo.org/uploads/new` and log in (ORCID sign-in works directly).",
            f"2. Upload **`bpath-zenodo-v{ver}.zip`** (and optionally `paper/bpath.pdf` for instant browser preview).",
            "3. Fill the form fields from `.zenodo.json`:",
            f"   - **Resource type**: `Software` (`upload_type: {meta['upload_type']}`)",
            f"   - **Title**: `{meta['title']}`",
            f"   - **Version**: `{ver}`",
            f"   - **Publication date**: `{meta['publication_date']}`",
            "   - **Creator**: `Yamaguchi, Dan Alec` — Affiliation: `Independent Researcher` — ORCID: `0009-0002-9725-7779`",
            "   - **Contributor (`Other`)**: `Neumann, Leonardo Henrique` — Affiliation: `University of Campinas (Unicamp)`",
            "   - **License**: `AGPL-3.0-only` (dual-licensed with commercial option)",
            f"   - **Keywords**: `{', '.join(meta['keywords'])}`",
            "4. Click **Publish** to mint a permanent DOI, then paste that Zenodo DOI into the arXiv `Report-no` / `Comments` and conference artifact badge form.",
            "",
            "## 2. arXiv (`cs.DS`) Submission (Full 34-Page Preprint)",
            "",
            "1. Start a new submission at `https://arxiv.org/submit` with primary category **`cs.DS`** (secondary: **`cs.LO`**, **`cs.MS`**).",
            f"2. Upload **`bpath-arxiv-v{ver}.tar.gz`** directly (contains `bpath.tex`, pre-generated `bpath.bbl`, `references.bib`, `tables/*.tex`, and `00README.XXX`; verified via double `pdflatex` without `bibtex`).",
            "3. Paste metadata:",
            f"   - **Title**: `{meta['title']}`",
            "   - **Authors**: `Dan Alec Yamaguchi`",
            "   - **ACM Class**: `F.2.2; G.2.2; D.2.4`",
            "   - **Comments**: `34 pages, 11 tables, C99/C11 engine, C++/Boost benchmarks, 34 Lean 4 theorems (zero sorry), and artifact package; Zenodo DOI: https://doi.org/10.5281/zenodo.25328477`",
            "4. Inspect the arXiv-compiled PDF preview and submit.",
            "",
            "## 3. Journal (ACM JEA / MPC) & Conference (SIAM ALENEX / SEA / ESA Track B)",
            "",
            f"- **ACM JEA / Mathematical Programming Computation**: submit `paper/bpath.pdf` (34 pages) or package `bpath-arxiv-v{ver}.tar.gz` once accepted for production.",
            "- **SIAM ALENEX / SEA / ESA Track B**:",
            "  - `paper/bpath_conference.pdf` has an **8-page main body** (12 pages total including Bibliography + Appendices A–B), giving comfortable headroom under 12–15 page conference limits even after switching to `lipics-v2021` or `ltexpprt`.",
            f"  - For camera-ready templates, swap lines 6–8 in `paper/bpath_conference.tex` and upload `bpath-conference-v{ver}.tar.gz` alongside the Zenodo DOI for Artifact Evaluation (*Available* & *Reusable*).",
            "",
        ]
    )

    guide_path = out_dir / "SUBMISSION_GUIDE.md"
    guide_path.write_bytes("\n".join(lines).encode("utf-8"))
    (out_dir / "SHA256SUMS.txt").write_bytes(("\n".join(sha_lines) + "\n").encode("utf-8"))
    return guide_path


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description="Validate metadata and build submission bundles.")
    ap.add_argument("--check", action="store_true", help="Validate metadata and PDFs only")
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "build" / "dist",
        help="Output directory for archives (default: build/dist)",
    )
    ap.add_argument(
        "--skip-tex",
        action="store_true",
        help="Skip pdflatex/AutoTeX bundle verification (only if TeX Live is unavailable)",
    )
    args = ap.parse_args(argv)

    ver = check_metadata()
    if args.check:
        return 0

    verify_tex = not args.skip_tex
    if verify_tex and (shutil.which("pdflatex") is None or shutil.which("bibtex") is None):
        raise SystemExit(
            "FAIL: pdflatex/bibtex not on PATH (add TeX Live to PATH or pass --skip-tex)"
        )

    out_dir = args.out_dir if args.out_dir.is_absolute() else ROOT / args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    entries = git_tracked_entries()
    if not entries:
        raise SystemExit("FAIL: git ls-files returned no entries")

    zip_p, tgz_p = build_zenodo_archives(ver, entries, out_dir)
    arxiv_p = build_tex_bundle("bpath", ver, f"bpath-arxiv-v{ver}.tar.gz", out_dir, verify_tex)
    conf_p = build_tex_bundle(
        "bpath_conference", ver, f"bpath-conference-v{ver}.tar.gz", out_dir, verify_tex
    )
    artifacts = [zip_p, tgz_p, arxiv_p, conf_p]
    guide_p = write_guide(ver, out_dir, artifacts)

    print(f"wrote {len(artifacts)} release bundles + {guide_p.name} + SHA256SUMS.txt in {out_dir}")
    for p in artifacts:
        print(f"  {p.name:34s} {p.stat().st_size:10d} B")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
