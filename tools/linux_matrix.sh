#!/usr/bin/env bash
# Cross-platform matrix leg: Linux, gcc and clang.
#
#   tools/linux_matrix.sh                  everything
#   TOOLS="gcc" tools/linux_matrix.sh      one compiler
#
# Portable on purpose: it works out of the tree it lives in, so CI and a WSL
# checkout run the same script. The Windows-specific path handling that used to
# live here is gone -- a checkout on a drvfs mount is slow to compile from, but
# that is a reason to run it from /tmp, not a reason to hardcode /mnt/c.
#
# What it checks, per compiler:
#   - the main sources build with zero warnings and pass --check
#   - the hardening and generalized bpath suites build and pass
#   - the dial subtree (C11, own include root) builds and passes its suite
#   - each numeric type configuration builds with zero warnings and passes
# Zero warnings is a pass condition, not a note: a toolchain that builds with
# warnings produces output nobody can trust, and this file is what caught dial/
# not linking on MSVC once already.
set -u

cd "$(dirname "$0")/.."
SRC_ROOT="$PWD"
TOOLS="${TOOLS:-gcc clang}"

# src/dmmsy_bound.c and src/duan7.c were both missing from this list until
# the decomposition landed, and src/benchmark.c calls ssp_dmssy, so the main
# target had been failing to link: the matrix compiled the library without
# the two largest files in it and the "zero warnings" condition never
# covered either. The list is CMakeLists.txt's DMMSY_SOURCES, in the same
# order.
LIB="src/common.c src/dijkstra.c src/dmmsy_opt.c src/dmmsy_res.c src/dmmsy_bound.c src/bpath_dial.c src/duan7.c src/bpath.c src/bpath_astar.c src/bpath_routing.c src/bpath_compact.c src/workspace.c"
OUT=build/linux
mkdir -p "$OUT"

rc=0

# grep -c prints the count AND exits non-zero when the count is zero, so the
# `|| true` is there to swallow the status -- adding `|| echo 0` as well would
# append a second line and make every warning count read "0\n0", which then
# compares unequal to "0" and fails the whole run.
# Enumerated driver-only diagnostic filter: GCC 14.3/15.1 under -march=native on
# AVX10.1 Xeon runners passes -mavx10.1 internally and warns about its own alias.
# Every source/header compiler warning still fails the zero-warnings gate.
warn_count() {
  local n
  n=$(grep 'warning:' "$1" 2>/dev/null \
      | grep -vE "['‘]-mavx10\.1['’] is aliased to 512 bit" \
      | grep -c 'warning:' || true)
  echo "${n:-0}"
}

# check_built NAME BINARY RUN-ARGS... : run and report, no build.
check_built() {
  local name="$1" exe="$2"; shift 2
  local log="$OUT/$name.run.log"
  if [ ! -x "$exe" ]; then
    echo "    $name: NOT BUILT"
    return 1
  fi
  if "$exe" "$@" >"$log" 2>&1; then
    echo "    $name: PASSED"
    return 0
  fi
  echo "    $name: FAILED"
  tail -20 "$log" | sed 's/^/      /'
  return 1
}

# sweep_one CC TAG LABEL EXTRA-DEFINES...
sweep_one() {
  local cc="$1" tag="$2" label="$3"; shift 3
  local defs=("$@")
  local log="$OUT/types_$tag.log"
  local exe="$OUT/types_$tag.exe"
  local hexe="$OUT/types_${tag}_hardening.exe"
  local bexe="$OUT/types_${tag}_bpath.exe"

  echo "  --- types: $label ---"
  # shellcheck disable=SC2086
  if ! "$cc" -std=c99 -O2 -Wall -Wextra -I include "${defs[@]}" \
        $LIB src/benchmark.c -o "$exe" -lm 2>"$log"; then
    echo "    build FAILED"
    sed -n '1,15p' "$log" | sed 's/^/      /'
    rc=1
    return
  fi
  local w
  w=$(warn_count "$log")
  [ "$w" != "0" ] && { sed -n '1,15p' "$log" | sed 's/^/      /'; rc=1; }
  echo "    bench: warnings=$w"
  check_built "types_${tag}_bench" "$exe" --check || rc=1

  # shellcheck disable=SC2086
  if ! "$cc" -std=c99 -O2 -Wall -Wextra -I include "${defs[@]}" \
        $LIB tests/hardening.c -o "$hexe" -lm 2>"$OUT/types_${tag}_hard.log"; then
    echo "    hardening build FAILED"
    sed -n '1,15p' "$OUT/types_${tag}_hard.log" | sed 's/^/      /'
    rc=1
    return
  fi
  w=$(warn_count "$OUT/types_${tag}_hard.log")
  [ "$w" != "0" ] && { sed -n '1,15p' "$OUT/types_${tag}_hard.log" | sed 's/^/      /'; rc=1; }
  echo "    hardening: warnings=$w"
  check_built "types_${tag}_hardening" "$hexe" || rc=1

  # shellcheck disable=SC2086
  if ! "$cc" -std=c99 -O2 -Wall -Wextra -I include "${defs[@]}" \
        $LIB tests/test_bpath.c -o "$bexe" -lm 2>"$OUT/types_${tag}_bpath.log"; then
    echo "    test_bpath build FAILED"
    sed -n '1,15p' "$OUT/types_${tag}_bpath.log" | sed 's/^/      /'
    rc=1
    return
  fi
  w=$(warn_count "$OUT/types_${tag}_bpath.log")
  [ "$w" != "0" ] && { sed -n '1,15p' "$OUT/types_${tag}_bpath.log" | sed 's/^/      /'; rc=1; }
  echo "    test_bpath: warnings=$w"
  check_built "types_${tag}_bpath" "$bexe" || rc=1
}

for cc in $TOOLS; do
  echo "=== linux/$cc ==="
  if ! command -v "$cc" >/dev/null 2>&1; then
    echo "  SKIP: $cc is not installed"
    continue
  fi
  "$cc" --version | head -1

  log="$OUT/$cc.build.log"
  # shellcheck disable=SC2086
  if "$cc" -std=c99 -O3 -march=native -Wall -Wextra -I include \
        $LIB src/benchmark.c -o "$OUT/bench_$cc" -lm 2>"$log"; then
    w=$(warn_count "$log")
    echo "  main build OK (warnings=$w)"
    [ "$w" != "0" ] && sed -n '1,15p' "$log" | sed 's/^/    /'
    [ "$w" != "0" ] && rc=1
    check_built "check_$cc" "$OUT/bench_$cc" --check || rc=1
  else
    echo "  main build FAILED"
    sed -n '1,25p' "$log" | sed 's/^/    /'
    rc=1
  fi

  log="$OUT/$cc.hard.log"
  # shellcheck disable=SC2086
  if "$cc" -std=c99 -O2 -Wall -Wextra -I include \
        $LIB tests/hardening.c -o "$OUT/hardening_$cc" -lm 2>"$log"; then
    w=$(warn_count "$log")
    echo "  hardening build OK (warnings=$w)"
    [ "$w" != "0" ] && sed -n '1,15p' "$log" | sed 's/^/    /'
    [ "$w" != "0" ] && rc=1
    check_built "hardening_$cc" "$OUT/hardening_$cc" || rc=1
  else
    echo "  hardening build FAILED"
    sed -n '1,25p' "$log" | sed 's/^/    /'
    rc=1
  fi

  log="$OUT/$cc.bpath.log"
  # shellcheck disable=SC2086
  if "$cc" -std=c99 -O2 -Wall -Wextra -I include \
        $LIB tests/test_bpath.c -o "$OUT/bpath_$cc" -lm 2>"$log"; then
    w=$(warn_count "$log")
    echo "  test_bpath build OK (warnings=$w)"
    [ "$w" != "0" ] && sed -n '1,15p' "$log" | sed 's/^/    /'
    [ "$w" != "0" ] && rc=1
    check_built "bpath_$cc" "$OUT/bpath_$cc" || rc=1
  else
    echo "  test_bpath build FAILED"
    sed -n '1,25p' "$log" | sed 's/^/    /'
    rc=1
  fi

  log="$OUT/$cc.dial.log"
  if "$cc" -std=c11 -O2 -Wall -Wextra -I dial/include \
        dial/tests/test_dial.c -o "$OUT/dial_$cc" -lm 2>"$log"; then
    w=$(warn_count "$log")
    echo "  dial build OK (warnings=$w)"
    [ "$w" != "0" ] && sed -n '1,15p' "$log" | sed 's/^/    /'
    [ "$w" != "0" ] && rc=1
    check_built "dial_$cc" "$OUT/dial_$cc" || rc=1
    # The check count the READMEs quote exists only while the suite runs, so
    # this is the only place it can be verified. Without this the figure
    # drifts the first time a test is added, which it already has once.
    python3 dial/tools/check_suite_count.py "$OUT/dial_$cc" || rc=1
  else
    echo "  dial build FAILED"
    sed -n '1,25p' "$log" | sed 's/^/    /'
    rc=1
  fi

  sweep_one "$cc" default "double/u32"
  sweep_one "$cc" wfloat  "BPATH_WEIGHT_FLOAT" -DBPATH_WEIGHT_FLOAT
  sweep_one "$cc" node64 "BPATH_NODE_64"      -DBPATH_NODE_64
  sweep_one "$cc" both    "float + node64"     -DBPATH_WEIGHT_FLOAT -DBPATH_NODE_64
done

if [ "$rc" -ne 0 ]; then
  echo "linux matrix FAILED"
  exit 1
fi
echo "linux matrix passed"
exit 0