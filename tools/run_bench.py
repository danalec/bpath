#!/usr/bin/env python3
"""Run the benchmark under controlled conditions and capture its output.

Timing numbers are only meaningful when the process owns a core and is not
competing with ordinary background load, so this pins to a single core and
raises priority before the timed work starts. stdout is mirrored to a log
file, because a run that takes minutes must not depend on a live terminal.

Affinity is applied through psutil when available. When it is not, the run
still happens exactly once but the report says the pin was not applied --
never silently pretend the conditions held.

Usage:
    python tools/run_bench.py [--core 1] [--out build/bench.log] [--exe build/bench.exe] [-- args...]
"""

import argparse
import os
import subprocess
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--core", type=int, default=1)
    ap.add_argument("--out", default=os.path.join("build", "bench.log"))
    ap.add_argument("--exe", default=os.path.join("build", "bench.exe"))
    # The harness always writes benchmark_data.csv / .js in its working
    # directory, including for partial runs (--quick, --big). Those two files
    # are the published dataset that every table and the dashboard trace to,
    # so the default here is to put them back afterwards: a run must not be
    # able to destroy them just by happening. Every run is archived under its
    # own name regardless. --adopt-run-data is the deliberate exception, for
    # when this run is meant to become the new canonical data.
    ap.add_argument("--tag", default=None,
                    help="archive name for this run's csv/js (default: exe stem)")
    ap.add_argument("--adopt-run-data", action="store_true",
                    help="leave THIS run's csv/js in the repo instead of "
                         "restoring the canonical dataset afterwards")
    # C7: a regression gate. After the run, this run's medians are compared
    # against the canonical dataset for every row both runs share; any
    # engine median more than --gate slower than canonical fails the run.
    # Opt-in, because timing gates on shared hardware are advisory by
    # nature -- but an optimisation cannot silently pessimize another.
    ap.add_argument("--gate", type=float, default=None, metavar="TOLERANCE",
                    help="fail if any median regresses vs the canonical "
                         "dataset by more than TOLERANCE (e.g. 0.15)")
    ap.add_argument("rest", nargs=argparse.REMAINDER)
    args = ap.parse_args()

    exe = args.exe if os.path.isabs(args.exe) else os.path.join(REPO, args.exe)
    if not os.path.exists(exe) and os.path.exists(exe + ".exe"):
        # The documented build commands are POSIX and name their outputs
        # without a suffix; Windows appends .exe. Resolve it so the same
        # command works on both.
        exe += ".exe"
    out = args.out if os.path.isabs(args.out) else os.path.join(REPO, args.out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    extra = [a for a in args.rest if a != "--"]

    if not os.path.exists(exe):
        print(f"error: {exe} not found", file=sys.stderr)
        return 2

    stem = args.tag or os.path.splitext(os.path.basename(exe))[0]
    arch_dir = os.path.join(REPO, "build", "runs")
    os.makedirs(arch_dir, exist_ok=True)

    # Snapshot the canonical dataset so a partial run cannot destroy it.
    results_dir = os.path.join(REPO, "results")
    canonical = {}
    for name in ("benchmark_data.csv", "benchmark_data.js"):
        p = os.path.join(results_dir, name)
        if os.path.exists(p):
            with open(p, "rb") as f:
                canonical[name] = f.read()
    if canonical:
        print(f"saved canonical dataset ({len(canonical)} files) before run")

    try:
        import psutil
        have_psutil = True
    except ImportError:
        have_psutil = False

    print(f"exe    = {exe}")
    print(f"core   = {args.core}")
    print(f"out    = {out}")
    print(f"args   = {extra}")
    print(f"pin    = {'psutil' if have_psutil else 'NOT APPLIED (psutil missing)'}")
    sys.stdout.flush()

    if os.path.isdir(out):
        raise SystemExit(
            f"FAIL: --out must be a file path, not a directory: {out}"
        )

    t0 = time.time()
    with open(out, "w", encoding="utf-8", newline="\n") as log:
        proc = subprocess.Popen(
            [exe] + extra,
            cwd=REPO,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
        )

        if have_psutil:
            try:
                p = psutil.Process(proc.pid)
                p.cpu_affinity([args.core])
                print("pinned to core")
                try:
                    p.nice(-5)
                    print("priority raised")
                except Exception:
                    # The raise may be rejected on some platform. Say what
                    # happened; a line printed regardless of the call is a
                    # claim, not a status.
                    print("priority unchanged (the nice() request was rejected)")
            except Exception as e:
                print(f"warning: could not pin ({e}); continuing unpinned")
        sys.stdout.flush()

        for line in proc.stdout:
            log.write(line)
            log.flush()
            sys.stdout.write(line)
            sys.stdout.flush()
        rc = proc.wait()

    # Archive whatever this run produced, then put the canonical dataset back.
    archived = []
    for ext in ("csv", "js"):
        produced = os.path.join(results_dir, f"benchmark_data.{ext}")
        if not os.path.exists(produced):
            produced = os.path.join(REPO, f"benchmark_data.{ext}")
        if os.path.exists(produced):
            dest = os.path.join(arch_dir, f"benchmark_data_{stem}.{ext}")
            with open(produced, "rb") as src, open(dest, "wb") as dst:
                dst.write(src.read())
            archived.append(os.path.basename(dest))

    if args.adopt_run_data:
        print("NOTE: results/benchmark_data.csv/.js now hold THIS run's data "
              "(--adopt-run-data). The previous canonical copy is at "
              "build/runs/ -- archive it deliberately, do not mix sessions.")
    elif canonical:
        for name, blob in canonical.items():
            with open(os.path.join(results_dir, name), "wb") as f:
                f.write(blob)
        print("restored canonical results/benchmark_data.csv/.js after the run "
              "(--adopt-run-data keeps this run's instead)")

    print(f"\nexit={rc}  elapsed={time.time() - t0:.1f}s  log={out}")
    if archived:
        print(f"archived this run: {', '.join(archived)}")

    if args.gate is not None and rc == 0:
        rc = gate_check(canonical.get("benchmark_data.csv"),
                        os.path.join(arch_dir, f"benchmark_data_{stem}.csv"),
                        args.gate)

    return rc


def _medians(blob):
    """Parse a benchmark_data.csv blob into {n: {engine: ms}}."""
    rows = {}
    engines = ("dijkstra", "dmmsy_opt", "dmmsy_research", "bpath")
    for line in blob.decode("utf-8", "replace").splitlines()[1:]:
        parts = line.split(",")
        if len(parts) < 7:
            continue
        try:
            n = int(parts[0])
            vals = {e: float(parts[3 + i]) for i, e in enumerate(engines)}
        except ValueError:
            continue
        rows[n] = vals
    return rows


def gate_check(canonical_blob, this_csv, tolerance):
    """C7: fail when a median regressed more than tolerance vs canonical.

    A gate that was asked for and could not compare anything must fail: a
    --gate run exiting green without one comparison is indistinguishable from
    a run where every median held.
    """
    if not canonical_blob or not os.path.exists(this_csv):
        print("GATE FAILED: no canonical dataset to compare against -- "
              "nothing was compared")
        return 1
    with open(this_csv, "rb") as f:
        this_blob = f.read()
    old, new = _medians(canonical_blob), _medians(this_blob)
    shared = sorted(set(old) & set(new))
    if not shared:
        print("GATE FAILED: no shared rows between runs -- nothing was compared")
        return 1
    worst = 0.0
    failed = []
    for n in shared:
        for engine, old_ms in old[n].items():
            if old_ms <= 0.0:
                continue
            ratio = new[n][engine] / old_ms - 1.0
            if ratio > worst:
                worst = ratio
            if ratio > tolerance:
                failed.append((n, engine, old_ms, new[n][engine], ratio))
    if failed:
        print(f"\nGATE FAILED: {len(failed)} median(s) regressed more than "
              f"{tolerance:.0%}:")
        for n, engine, old_ms, new_ms, ratio in failed:
            print(f"  n={n:<8} {engine:<15} {old_ms:.3f}ms -> {new_ms:.3f}ms "
                  f"(+{ratio:.1%})")
        return 1
    print(f"\ngate passed: {len(shared)} shared rows, worst delta "
          f"+{worst:.1%} (tolerance {tolerance:.0%})")
    return 0


if __name__ == "__main__":
    sys.exit(main())