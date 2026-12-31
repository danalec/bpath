#!/bin/sh
# run all five suites under AddressSanitizer and
# UndefinedBehaviorSanitizer.
#
#   tools/run_sanitizers.sh
#   CC=gcc tools/run_sanitizers.sh
#
# On Linux clang ships both runtimes behind one driver, which is why this is a
# single file rather than the two-compiler arrangement tools/run_sanitizers.ps1
# needs on Windows (there, UBSan will not link with the MinGW linker at all and
# has to go through clang-cl and MSVC's link.exe).
#
# The self-check is the point. A sanitizer runtime that links but never
# instruments is indistinguishable from a clean run, which is the failure this
# script is most able to hide from itself. So both probes are built and run
# first and each has to trip all three of its cases: tools/ubsan_probe.c for
# the arithmetic, tools/asan_probe.c for the heap. One binary carries both
# runtimes here, which is exactly why one probe is not enough -- a build can
# instrument the arithmetic and still be missing the heap checks, and the first
# probe would never notice. If either does not trip, this exits non-zero rather
# than reporting anything as clean.
set -eu

cd "$(dirname "$0")/.."

CC="${CC:-clang}"
OUT=build/san
# The engine sources without the driver: targets below bring their own main().
# src/dmmsy_bound.c and src/duan7.c are both in this list, and both were
# missing from it until the decomposition landed. Without dmmsy_bound.c the
# benchmark does not link (it calls ssp_dmssy); without duan7.c a source
# that no sanitizer ever sees is a source nothing has checked.
LIB="src/common.c src/dijkstra.c src/dmmsy_opt.c src/dmmsy_res.c src/dmmsy_bound.c src/bpath_dial.c src/duan7.c src/bpath.c src/bpath_astar.c src/bpath_routing.c src/bpath_compact.c src/workspace.c"
SAN="-fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer"
FLAGS="-std=c99 -O1 -g -Wall -Wextra"

mkdir -p "$OUT"

# --- runtime self-check ---------------------------------------------------
echo "== sanitizer runtime self-check =="
probe_log="$OUT/probe.log"
# shellcheck disable=SC2086
if "$CC" $FLAGS $SAN -I include tools/ubsan_probe.c -o "$OUT/probe" 2>"$probe_log"; then
  tripped=0
  for c in 1 2 3; do
    # -fno-sanitize-recover makes each planted error abort, so a probe that
    # trips exits non-zero instead of printing and carrying on to the next.
    if "$OUT/probe" "$c" >"$OUT/probe_$c.log" 2>&1; then
      echo "  case $c did NOT trip -- the runtime is not instrumenting"
    else
      tripped=$((tripped + 1))
    fi
  done
  if [ "$tripped" -eq 3 ]; then
    echo "  runtime self-check PASS (3/3 undefined behaviours reported)"
  else
    echo "  runtime self-check FAIL: $tripped/3. Anything below would read as a"
    echo "  clean run whether or not it is one, so it is not being trusted."
    exit 1
  fi
else
  echo "  runtime self-check FAIL: the probe did not build"
  sed -n '1,20p' "$probe_log"
  exit 1
fi

# The block above proves UBSan and nothing else. The suites below run under
# both runtimes in one binary, so ASan needs its own evidence: a runtime that
# catches an over-wide shift can still be missing the heap checks, and no
# number of arithmetic cases would reveal that. tools/asan_probe.c supplies the
# heap half -- heap-buffer-overflow, use-after-free, double free.
echo "== ASan runtime self-check =="
asan_log="$OUT/asan_probe.build.log"
# shellcheck disable=SC2086
if "$CC" $FLAGS $SAN -I include tools/asan_probe.c -o "$OUT/asan_probe" 2>"$asan_log"; then
  tripped=0
  for c in 1 2 3; do
    if "$OUT/asan_probe" "$c" >"$OUT/asan_probe_$c.log" 2>&1; then
      echo "  case $c did NOT trip -- ASan is not instrumenting the heap"
    else
      tripped=$((tripped + 1))
    fi
  done
  if [ "$tripped" -eq 3 ]; then
    echo "  ASan self-check PASS (3/3 heap errors reported)"
  else
    echo "  ASan self-check FAIL: $tripped/3. The suites below run under ASan too,"
    echo "  so a silent heap runtime would make their PASS meaningless."
    exit 1
  fi
else
  echo "  ASan self-check FAIL: the probe did not build"
  sed -n '1,20p' "$asan_log"
  exit 1
fi

# --- suites ---------------------------------------------------------------
fail=0

# build_and_run LABEL SUITE-STD INCLUDE-PATH [extra sources...]
# RUN_ARGS carries whatever the binary itself takes. It exists because the
# correctness target needs --check and the other two do not, and the sources
# are variadic so the flag cannot be distinguished from one.
RUN_ARGS=""
build_and_run() {
  label="$1"
  std="$2"
  inc="$3"
  shift 3
  exe="$OUT/san_$label"
  # -lm is here because src/duan7.c calls floor(); on Linux that lives in
  # libm and the link fails without it. The dial suite does not need it and
  # does not mind it.
  # shellcheck disable=SC2086
  if ! "$CC" "-std=$std" -O1 -g -Wall -Wextra $SAN -I "$inc" "$@" -o "$exe" -lm \
      2>"$exe.build.log"; then
    echo "  $label: BUILD FAILED"
    sed -n '1,20p' "$exe.build.log"
    fail=1
    return
  fi
  set +e
  # shellcheck disable=SC2086
  "$exe" $RUN_ARGS >"$exe.run.log" 2>&1
  rc=$?
  set -e
  if grep -qE 'runtime error:|AddressSanitizer|LeakSanitizer' "$exe.run.log"; then
    echo "  $label: FAILED (sanitizer report, exit $rc)"
    grep -m3 -E 'runtime error:|AddressSanitizer|LeakSanitizer' \
      "$exe.run.log" | sed 's/^/    /'
    fail=1
  elif [ "$rc" -ne 0 ]; then
    echo "  $label: FAILED (exit $rc)"
    tail -5 "$exe.run.log" | sed 's/^/    /'
    fail=1
  else
    echo "  $label: PASS"
  fi
}

echo "== suites =="
# --check is load-bearing, not a convenience. Without it the benchmark runs its
# full timed sweep and writes benchmark_data.csv / .js into the working
# directory, so this gate silently overwrote the tracked dataset with timings
# measured under a sanitizer -- slower, and not the numbers the README quotes.
# The correctness suites are what a sanitizer gate is for; the timed sweep is
# run_bench.py's job, which is where --keep-repo-data lives. tools/run_bench.py
# documents the hazard, this gate simply walked into it.
RUN_ARGS="--check"
build_and_run correctness c99 include  $LIB src/benchmark.c
RUN_ARGS=""
build_and_run hardening  c99 include  $LIB tests/hardening.c
build_and_run bpath      c99 include  $LIB tests/test_bpath.c
build_and_run dial       c11 dial/include dial/tests/test_dial.c
# The decomposition, under both runtimes. The suites above compile it now but
# do not call it -- a file that is linked and never executed is compiled and
# not exercised, and this is the suite that actually runs it: the comparison
# probe checks the decomposition, the same decomposition with a bucket queue
# in the base case, and the heap baseline against each other, and exits
# non-zero if they disagree. The smallest graph and one rep, because the
# sanitizer makes the run slow and the question here is whether the code is
# clean, not how fast it is.
RUN_ARGS="--reps 1 --sizes 1 --int"
build_and_run duan7      c99 include  $LIB tools/probe_duan7.c
RUN_ARGS=""

if [ "$fail" -ne 0 ]; then
  echo "sanitizers FAILED"
  exit 1
fi
echo "sanitizers passed"