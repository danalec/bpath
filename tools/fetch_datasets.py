#!/usr/bin/env python3
"""Download and extract real-world benchmark graphs into build/datasets/.

    python3 tools/fetch_datasets.py
    python3 tools/fetch_datasets.py --only USA-road-d.NY,roadNet-CA
    python3 tools/fetch_datasets.py --dest build/datasets --force

Datasets fetched (public research archives; unbundled from git):
  - USA-road-d.NY.gr   : 9th DIMACS Implementation Challenge (NYC road network)
  - USA-road-d.BAY.gr  : 9th DIMACS Implementation Challenge (SF Bay Area)
  - belgium_osm.mtx    : SuiteSparse / DIMACS10 OpenStreetMap Belgium
  - roadNet-CA.txt     : SNAP California road network
  - web-Google.txt     : SNAP Google web crawl graph
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import shutil
import sys
import tarfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DEST = ROOT / "build" / "datasets"

DATASETS = [
    {
        "name": "USA-road-d.NY",
        "filename": "USA-road-d.NY.gr",
        "kind": "gz",
        "url": (
            "https://web.archive.org/web/2022id_/http://www.diag.uniroma1.it/"
            "challenge9/data/USA-road-d/USA-road-d.NY.gr.gz"
        ),
        "description": "9th DIMACS NYC road network (distance weights)",
    },
    {
        "name": "USA-road-d.BAY",
        "filename": "USA-road-d.BAY.gr",
        "kind": "gz",
        "url": (
            "https://web.archive.org/web/2022id_/http://www.diag.uniroma1.it/"
            "challenge9/data/USA-road-d/USA-road-d.BAY.gr.gz"
        ),
        "description": "9th DIMACS SF Bay Area road network (distance weights)",
    },
    {
        "name": "belgium_osm",
        "filename": "belgium_osm.mtx",
        "kind": "targz_mtx",
        "url": (
            "https://suitesparse-collection-website.herokuapp.com/MM/DIMACS10/"
            "belgium_osm.tar.gz"
        ),
        "description": "DIMACS10 / SuiteSparse Belgium OpenStreetMap",
    },
    {
        "name": "roadNet-CA",
        "filename": "roadNet-CA.txt",
        "kind": "gz",
        "url": "https://snap.stanford.edu/data/roadNet-CA.txt.gz",
        "description": "SNAP California road network (unweighted)",
    },
    {
        "name": "web-Google",
        "filename": "web-Google.txt",
        "kind": "gz",
        "url": "https://snap.stanford.edu/data/web-Google.txt.gz",
        "description": "SNAP Google web graph (unweighted directed)",
    },
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_stream(url: str, dst: Path) -> None:
    req = urllib.request.Request(
        url, headers={"User-Agent": "bpath-fetch-datasets/1.0"}
    )
    tmp = dst.with_suffix(dst.suffix + ".part")
    with urllib.request.urlopen(req, timeout=120) as resp, open(tmp, "wb") as out:
        shutil.copyfileobj(resp, out, length=1 << 18)
    tmp.replace(dst)


def extract_dataset(spec: dict, dest_dir: Path, force: bool) -> Path:
    out_path = dest_dir / spec["filename"]
    if out_path.exists() and not force and out_path.stat().st_size > 0:
        print(f"ok   {spec['name']:16s} -> {out_path} (cached, {out_path.stat().st_size} B)")
        return out_path

    archive_ext = ".tar.gz" if spec["kind"] == "targz_mtx" else ".gz"
    arc_path = dest_dir / (spec["filename"] + archive_ext)
    if force or not arc_path.exists() or arc_path.stat().st_size == 0:
        print(f"get  {spec['name']:16s} <- {spec['url']}")
        download_stream(spec["url"], arc_path)

    tmp_out = out_path.with_suffix(out_path.suffix + ".part")
    if spec["kind"] == "gz":
        with gzip.open(arc_path, "rb") as gz, open(tmp_out, "wb") as out:
            shutil.copyfileobj(gz, out, length=1 << 18)
    elif spec["kind"] == "targz_mtx":
        found = False
        with tarfile.open(arc_path, "r:gz") as tf:
            for member in tf.getmembers():
                if member.isfile() and member.name.endswith(".mtx"):
                    src = tf.extractfile(member)
                    assert src is not None
                    with src, open(tmp_out, "wb") as out:
                        shutil.copyfileobj(src, out, length=1 << 18)
                    found = True
                    break
        if not found:
            raise RuntimeError(f"no .mtx member found inside {arc_path}")
    else:
        raise RuntimeError(f"unknown archive kind {spec['kind']}")

    tmp_out.replace(out_path)
    digest = sha256_file(out_path)
    print(
        f"done {spec['name']:16s} -> {out_path} ({out_path.stat().st_size} B, sha256={digest[:16]}...)"
    )
    return out_path


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description="Fetch real-world graph benchmarks.")
    ap.add_argument(
        "--dest",
        type=Path,
        default=DEFAULT_DEST,
        help="Destination directory (default: build/datasets)",
    )
    ap.add_argument(
        "--only",
        default="all",
        help="Comma-separated dataset names or 'all'",
    )
    ap.add_argument(
        "--force",
        action="store_true",
        help="Re-download and re-extract even if already present",
    )
    args = ap.parse_args(argv)

    args.dest.mkdir(parents=True, exist_ok=True)
    if args.only == "all":
        selected = DATASETS
    else:
        want = {s.strip() for s in args.only.split(",") if s.strip()}
        known = {d["name"] for d in DATASETS}
        unknown = want - known
        if unknown:
            print(f"error: unknown dataset(s): {sorted(unknown)}", file=sys.stderr)
            return 2
        selected = [d for d in DATASETS if d["name"] in want]

    for spec in selected:
        extract_dataset(spec, args.dest, args.force)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
