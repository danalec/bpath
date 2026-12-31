#!/usr/bin/env bash
# reproduce.sh -- Single-command artifact evaluation & reproduction driver for bpath.
#
# Usage:
#   ./reproduce.sh [--verify] [--skip-lean]
#                                 Build debug/asserts suite, run CTest + Boost self-test,
#                                 check Lean 4 axioms (if lake is available and not skipped),
#                                 and run all documentation/dataset/paper consistency gates.
#   ./reproduce.sh --fetch-data   Download public DIMACS / OSM / SNAP real-world graphs
#                                 into build/datasets/ (ignored by git).
#   ./reproduce.sh --bench        Build release binaries (core-1 pinned if taskset exists)
#                                 and write fresh benchmark/probe logs under build/runs/ae_<ts>/
#                                 without overwriting canonical results/benchmark_data.csv.

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

MODE="--verify"
SKIP_LEAN=0
for arg in "$@"; do
  case "$arg" in
    --verify|--fetch-data|--bench)
      MODE="$arg"
      ;;
    --skip-lean)
      SKIP_LEAN=1
      ;;
    -h|--help)
      sed -n '2,15p' "$0" | sed 's/^# \?//'
      exit 0
      ;;
    *)
      echo "Unknown option: $arg (try --help)" >&2
      exit 2
      ;;
  esac
done

find_cxx() {
  for cand in "${CXX:-}" clang++ g++ c++; do
    if [[ -n "$cand" ]] && command -v "$cand" >/dev/null 2>&1; then
      echo "$cand"
      return 0
    fi
  done
  return 1
}

find_cc() {
  for cand in "${CC:-}" clang gcc cc; do
    if [[ -n "$cand" ]] && command -v "$cand" >/dev/null 2>&1; then
      echo "$cand"
      return 0
    fi
  done
  return 1
}

has_boost() {
  local cxx="$1"
  printf '#include <boost/graph/dijkstra_shortest_paths.hpp>\n#include <boost/heap/pairing_heap.hpp>\nint main(){return 0;}\n' \
    | "$cxx" -std=c++17 -x c++ -fsyntax-only - >/dev/null 2>&1
}

run_pinned() {
  if command -v taskset >/dev/null 2>&1; then
    taskset -c 1 "$@"
  else
    "$@"
  fi
}

if [[ "$MODE" == "--fetch-data" ]]; then
  exec python3 tools/fetch_datasets.py --dest build/datasets
fi

if [[ "$MODE" == "--verify" ]]; then
  echo "==> [1/4] Configuring & building debug/asserts suite..."
  cmake --preset debug
  cmake --build --preset debug -j"$(nproc 2>/dev/null || echo 4)"

  echo "==> [2/4] Running CTest suite (8 suites)..."
  ctest --preset check --output-on-failure

  if cxx="$(find_cxx)" && cc="$(find_cc)" && has_boost "$cxx"; then
    echo "==> [2b/4] Compiling & running Boost/C++ probe_external --self-test ($cxx)..."
    mkdir -p build/ae_ext
    ext_srcs=(
      src/common.c src/bpath_dial.c src/dijkstra.c src/dmmsy_bound.c
      src/dmmsy_opt.c src/dmmsy_res.c src/duan7.c src/bpath.c
      src/bpath_astar.c src/bpath_routing.c src/bpath_compact.c src/workspace.c
    )
    objs=()
    for s in "${ext_srcs[@]}"; do
      obj="build/ae_ext/$(basename "$s" .c).o"
      "$cc" -std=c99 -O2 -DNDEBUG -Iinclude -c "$s" -o "$obj"
      objs+=("$obj")
    done
    "$cxx" -std=c++17 -O2 -DNDEBUG -Wall -Wextra -Werror -Iinclude \
      tools/probe_external.cpp "${objs[@]}" -lm -o build/ae_ext/probe_external
    build/ae_ext/probe_external --self-test
  else
    echo "SKIP: Boost C++ headers not detected; skipping probe_external --self-test"
  fi

  echo "==> [3/4] Checking Lean 4 formalization & axiom audit..."
  if [[ "$SKIP_LEAN" -eq 1 ]]; then
    echo "SKIP: Lean 4 check disabled via --skip-lean"
  elif command -v lake >/dev/null 2>&1; then
    if [[ ! -d lean/.lake/packages/mathlib/.lake/build ]]; then
      echo "==> Fetching precompiled Mathlib cache via lake exe cache get..."
      (cd lean && lake exe cache get)
    fi
    python3 tools/check_lean_axioms.py
  else
    echo "SKIP: lake not on PATH; skipping Lean 4 axiom check"
  fi

  echo "==> [4/4] Running repository/documentation/dataset gates..."
  python3 tools/check_readme_numbers.py
  python3 tools/check_dashboard.py
  python3 tools/check_build_commands.py
  python3 tools/check_paper.py
  python3 tools/check_paper.py paper/bpath_conference.tex
  python3 tools/package_release.py --check
  python3 tools/check_gate_list.py
  python3 tools/check_refs.py
  python3 dial/tools/check_readme_numbers.py
  python3 tools/render_standalone.py --check
  python3 tools/render_assets.py --check

  if [[ -d .git ]] && command -v git >/dev/null 2>&1; then
    python3 tools/check_naming.py
    python3 tools/check_git_refs.py
    if command -v clang-format >/dev/null 2>&1; then
      python3 tools/check_lint_scope.py
    else
      echo "SKIP: clang-format not on PATH; skipping check_lint_scope.py"
    fi
  else
    echo "SKIP: no .git metadata; skipping git-tracked checks"
  fi

  echo "OK: bpath artifact verification completed cleanly."
  exit 0
fi

# --bench mode
TS="$(date -u +%Y%m%d_%H%M%S)"
OUT_DIR="build/runs/ae_${TS}"
mkdir -p "$OUT_DIR"

echo "==> [1/4] Building Release preset..."
cmake --preset release
cmake --build --preset release -j"$(nproc 2>/dev/null || echo 4)"

BENCH_EXE="$(find build/cmake-release -maxdepth 2 -type f -name 'bench*' -executable | head -n1)"
if [[ -z "$BENCH_EXE" ]]; then
  echo "FATAL: release bench executable not found under build/cmake-release" >&2
  exit 1
fi

echo "==> [2/4] Running canonical benchmark via tools/run_bench.py (preserving results/benchmark_data.csv)..."
python3 tools/run_bench.py --core 1 --exe "$BENCH_EXE" --tag "ae_${TS}"

echo "==> [3/4] Running probe_bpath, probe_v02, probe_radix, and 4-variant probe_ablation..."
PROBE_BPATH="$(find build/cmake-release -maxdepth 2 -type f -name 'probe_bpath*' -executable | head -n1)"
PROBE_V02="$(find build/cmake-release -maxdepth 2 -type f -name 'probe_v02*' -executable | head -n1)"
PROBE_RADIX="$(find build/cmake-release -maxdepth 2 -type f -name 'probe_radix*' -executable | head -n1)"
run_pinned "$PROBE_BPATH" > "$OUT_DIR/probe_bpath.txt"
run_pinned "$PROBE_V02" --quick > "$OUT_DIR/probe_v02.txt"
run_pinned "$PROBE_RADIX" > "$OUT_DIR/probe_radix.txt"

cc="$(find_cc)"
mkdir -p build/ae_ablation
abl_srcs=(
  src/common.c src/bpath_dial.c src/dijkstra.c src/dmmsy_bound.c
  src/dmmsy_opt.c src/dmmsy_res.c src/duan7.c src/bpath.c
  src/bpath_astar.c src/bpath_routing.c src/bpath_compact.c src/workspace.c
)
{
  echo "# ae_ablation tag=${TS}"
  for spec in "default:" "nocap:-DDIAL_CAP_RING_TO_N=0" "linear:-DDIAL_LINEAR_CURSOR" "linear_nocap:-DDIAL_LINEAR_CURSOR -DDIAL_CAP_RING_TO_N=0"; do
    tag="${spec%%:*}"
    flags="${spec#*:}"
    # shellcheck disable=SC2086
    "$cc" -std=c99 -O3 -march=native -DNDEBUG -Iinclude $flags \
      tools/probe_ablation.c "${abl_srcs[@]}" -lm -o "build/ae_ablation/probe_${tag}"
    run_pinned "build/ae_ablation/probe_${tag}" --reps 5 --tag "$tag"
    echo ""
  done
} > "$OUT_DIR/probe_ablation.txt"

if cxx="$(find_cxx)" && has_boost "$cxx" && [[ -d build/datasets ]]; then
  echo "==> [4/4] Running real-world external C++/Boost benchmark..."
  mkdir -p build/ae_ext_rel
  objs=()
  for s in "${abl_srcs[@]}"; do
    obj="build/ae_ext_rel/$(basename "$s" .c).o"
    "$cc" -std=c99 -O3 -march=native -DNDEBUG -Iinclude -c "$s" -o "$obj"
    objs+=("$obj")
  done
  "$cxx" -std=c++17 -O3 -march=native -DNDEBUG -Wall -Wextra -Werror -Iinclude \
    tools/probe_external.cpp "${objs[@]}" -lm -o build/ae_ext_rel/probe_external
  run_pinned build/ae_ext_rel/probe_external --reps 5 --data-dir build/datasets \
    > "$OUT_DIR/probe_realworld.txt"
else
  echo "SKIP: Boost or build/datasets/ missing; run ./reproduce.sh --fetch-data first."
fi

echo "OK: Artifact benchmark logs archived in $OUT_DIR"
