# bpath build system .
#
# The one-line compiler invocation from the README keeps working and is
# still the fastest path; this file exists because a single line does not
# scale to sanitizers, tests, or the counted instrumentation rigs. Presets
# live in CMakePresets.json: release, debug, asan, ubsan, bench.
#
#   cmake --preset release && cmake --build --preset release
#   cmake --preset asan    && cmake --build --preset asan && ctest --preset asan
#
# Targets: bench (the benchmark driver and correctness suites, run with
# --check for the suites alone), hardening (tests/hardening.c), and the
# probe rigs from tools/. The counted rigs link a separate library build
# with DIAL_COUNT: the counters exist only under that define, which no
# release build defines.
cmake_minimum_required(VERSION 3.16)

# UBSan cannot link on this Windows toolchain, and the failure would
# otherwise surface from inside project() as thirteen undefined symbols
# with no hint about what to do. clang_rt.ubsan_standalone references
# VS-only aux symbols (__coe_win::*) and SDK import libs that
# clang + lld-link does not pull in. Checked before project() because
# that is where the failure actually lands: the compiler probe links with
# the same flags and dies before CMake reaches any of this file's logic.
# tools/run_sanitizers.ps1 drives clang-cl through vcvars64 instead, and
# self-checks the runtime before it believes a green suite.
if(CMAKE_HOST_WIN32 AND CMAKE_C_FLAGS MATCHES "-fsanitize=undefined")
  message(FATAL_ERROR
    "The UBSan preset cannot link on Windows: clang_rt.ubsan_standalone "
    "needs VS-only aux symbols and SDK import libs that clang + lld-link "
    "does not pull in. Use tools/run_sanitizers.ps1, which drives clang-cl "
    "through vcvars64 and self-checks the runtime before trusting a pass.")
endif()

# Prefer Clang/LLVM over GCC by default when the user has not explicitly
# pinned CC or CMAKE_C_COMPILER (Clang + LLD + Fat LTO is the fastest
# production/benchmark path; GCC remains fully supported via CC=gcc,
# -DCMAKE_C_COMPILER=gcc, -DBPATH_PREFER_CLANG=OFF, or --preset release-gcc).
option(BPATH_PREFER_CLANG
  "Prefer Clang/LLVM over GCC when CC and CMAKE_C_COMPILER are unset" ON)
if(BPATH_PREFER_CLANG AND NOT WIN32 AND NOT APPLE
   AND NOT DEFINED CMAKE_C_COMPILER AND "$ENV{CC}" STREQUAL ""
   AND NOT CMAKE_GENERATOR MATCHES "Visual Studio|Xcode")
  find_program(_bpath_clang clang)
  if(_bpath_clang)
    set(CMAKE_C_COMPILER "${_bpath_clang}" CACHE FILEPATH
        "C compiler (Clang/LLVM preferred)" FORCE)
  endif()
endif()

project(bpath LANGUAGES C)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

# --- Clang/LLVM LLD + Fat LTO fast path (with clean GCC/fallback support) ---
option(BPATH_USE_LLD "Use LLD (-fuse-ld=lld) when available with Clang" ON)
option(BPATH_LTO "Enable Fat LTO (-flto) on Release builds" ON)

include(CheckCSourceCompiles)
set(_bpath_has_lld FALSE)
if(BPATH_USE_LLD AND CMAKE_C_COMPILER_ID MATCHES "Clang" AND NOT APPLE
   AND NOT MSVC AND NOT CMAKE_C_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
  find_program(_bpath_lld NAMES ld.lld lld)
  if(_bpath_lld)
    set(CMAKE_REQUIRED_LINK_OPTIONS "-fuse-ld=lld")
    check_c_source_compiles("int main(void) { return 0; }" BPATH_HAVE_LLD)
    unset(CMAKE_REQUIRED_LINK_OPTIONS)
    if(BPATH_HAVE_LLD)
      add_link_options(-fuse-ld=lld)
      set(_bpath_has_lld TRUE)
      message(STATUS "bpath linker: LLD (-fuse-ld=lld)")
    endif()
  endif()
  if(NOT _bpath_has_lld)
    message(STATUS "bpath linker: system default (ld.lld unavailable)")
  endif()
endif()

if(BPATH_LTO AND CMAKE_BUILD_TYPE STREQUAL "Release"
   AND NOT CMAKE_C_FLAGS MATCHES "-fsanitize="
   AND CMAKE_C_COMPILER_ID MATCHES "Clang|GNU"
   AND NOT CMAKE_C_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
  set(_bpath_lto_ready TRUE)
  if(CMAKE_C_COMPILER_ID MATCHES "Clang" AND NOT APPLE)
    # Static archives containing LLVM bitcode need llvm-ar/llvm-ranlib and
    # an LTO-capable linker (LLD or gold plugin).
    find_program(_bpath_llvm_ar llvm-ar)
    find_program(_bpath_llvm_ranlib llvm-ranlib)
    if(_bpath_llvm_ar AND _bpath_llvm_ranlib)
      set(CMAKE_AR "${_bpath_llvm_ar}" CACHE FILEPATH "Archiver" FORCE)
      set(CMAKE_RANLIB "${_bpath_llvm_ranlib}" CACHE FILEPATH "Ranlib" FORCE)
      set(CMAKE_C_COMPILER_AR "${_bpath_llvm_ar}")
      set(CMAKE_C_COMPILER_RANLIB "${_bpath_llvm_ranlib}")
    else()
      set(_bpath_lto_ready FALSE)
    endif()
  elseif(CMAKE_C_COMPILER_ID STREQUAL "GNU")
    find_program(_bpath_gcc_ar gcc-ar)
    find_program(_bpath_gcc_ranlib gcc-ranlib)
    if(_bpath_gcc_ar AND _bpath_gcc_ranlib)
      set(CMAKE_AR "${_bpath_gcc_ar}" CACHE FILEPATH "Archiver" FORCE)
      set(CMAKE_RANLIB "${_bpath_gcc_ranlib}" CACHE FILEPATH "Ranlib" FORCE)
      set(CMAKE_C_COMPILER_AR "${_bpath_gcc_ar}")
      set(CMAKE_C_COMPILER_RANLIB "${_bpath_gcc_ranlib}")
    else()
      set(_bpath_lto_ready FALSE)
    endif()
  endif()

  if(_bpath_lto_ready)
    if(CMAKE_C_COMPILER_ID STREQUAL "GNU")
      set(_bpath_lto_flag "-flto=auto")
    else()
      set(_bpath_lto_flag "-flto")
    endif()
    set(CMAKE_REQUIRED_FLAGS "${_bpath_lto_flag}")
    if(_bpath_has_lld)
      set(CMAKE_REQUIRED_LINK_OPTIONS "${_bpath_lto_flag}" "-fuse-ld=lld")
    else()
      set(CMAKE_REQUIRED_LINK_OPTIONS "${_bpath_lto_flag}")
    endif()
    check_c_source_compiles("int main(void) { return 0; }" BPATH_HAVE_FAT_LTO)
    unset(CMAKE_REQUIRED_FLAGS)
    unset(CMAKE_REQUIRED_LINK_OPTIONS)
    if(BPATH_HAVE_FAT_LTO)
      add_compile_options(${_bpath_lto_flag})
      add_link_options(${_bpath_lto_flag})
      message(STATUS "bpath LTO: ${CMAKE_C_COMPILER_ID} Fat LTO (${_bpath_lto_flag})")
    else()
      message(STATUS "bpath LTO: disabled (toolchain LTO link probe failed)")
    endif()
  else()
    message(STATUS "bpath LTO: disabled (LTO-aware ar/ranlib not found)")
  endif()
endif()

# --- warnings ------------------------------------------------------------
#
# Every translation unit in the tree -- library, driver, tests, probes and
# the dial/ subtree -- compiles without a single diagnostic under this set
# on gcc 14 and clang 19. It is on for every target so a new warning shows
# up in the build that introduced it, not in the next audit. The sign and
# conversion checks are the ones that matter here: node_t is unsigned and
# weight_t is a float type, and most of the defects closed during
# development were a wrong-sign compare or a silent narrowing.
#
# -DBPATH_WERROR=ON turns the set into a gate. It is opt-in rather than
# default because the Windows-only paths (QPC, SetThreadAffinityMask) are
# not compiled by the Linux audit that keeps the set clean.
#
# The guard is on the front end, not the compiler id: clang-cl reports
# itself as Clang but reads -Wall as MSVC's /Wall, which is -Weverything.
option(BPATH_WERROR "Treat compiler warnings as errors" OFF)
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang" AND
   NOT CMAKE_C_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
  add_compile_options(
    -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wsign-conversion
    -Wcast-qual -Wstrict-prototypes -Wmissing-prototypes -Wformat=2 -Wundef)
  if(BPATH_WERROR)
    add_compile_options(-Werror)
  endif()
endif()

# --- sanitizer runtime plumbing (Windows) -------------------------------
#
# An ASan binary built with clang on Windows links against
# clang_rt.asan_dynamic-x86_64.dll. The import library is on the linker's
# search path but the DLL is not on the loader's, so the executable dies
# with 0xC0000135 (STATUS_DLL_NOT_FOUND) before main(): it compiles, it
# links, and it "runs" to no output at all. Asking the compiler where its
# own runtime lives and copying it beside every binary is what makes
# `ctest --preset asan` work without a vcvars shell.
#
# UBSan has no equivalent fix on this link path. clang_rt.ubsan_standalone
# references VS-only aux symbols (__coe_win::*) and SDK import libs that
# clang + lld-link does not pull in, so it cannot link at all. Fail at
# configure with that reason rather than with thirteen undefined symbols,
# and point at tools/run_sanitizers.ps1, which drives clang-cl through
# vcvars64 and has a runtime self-check to prove the instrumentation is
# actually live before believing a green suite.
set(DMMSY_ASAN_RUNTIME "")
if(WIN32 AND CMAKE_C_FLAGS MATCHES "-fsanitize=address")
  execute_process(
    COMMAND "${CMAKE_C_COMPILER}"
            --print-file-name=clang_rt.asan_dynamic-x86_64.dll
    OUTPUT_VARIABLE _dmmsy_asan_rt
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET)
  if(_dmmsy_asan_rt AND EXISTS "${_dmmsy_asan_rt}")
    set(DMMSY_ASAN_RUNTIME "${_dmmsy_asan_rt}")
    message(STATUS "ASan runtime: ${DMMSY_ASAN_RUNTIME}")
  else()
    message(WARNING
      "clang reports no ASan runtime; the tests will fail to start. "
      "Use tools/run_sanitizers.ps1 instead.")
  endif()
endif()

# Copies the ASan runtime beside a target, and does nothing where there is
# no runtime to copy -- Linux's libasan is already on the loader's path.
function(dmmsy_place_asan_runtime target)
  if(DMMSY_ASAN_RUNTIME)
    add_custom_command(TARGET ${target} POST_BUILD
      COMMAND "${CMAKE_COMMAND}" -E copy_if_different
              "${DMMSY_ASAN_RUNTIME}" "$<TARGET_FILE_DIR:${target}>"
      COMMENT "ASan runtime beside ${target}")
  endif()
endfunction()

set(DMMSY_SOURCES
  src/common.c
  src/dijkstra.c
  src/dmmsy_opt.c
  src/dmmsy_res.c
  src/dmmsy_bound.c
  src/bpath_dial.c
  src/duan7.c
  src/bpath.c
  src/bpath_astar.c
  src/bpath_routing.c
  src/bpath_compact.c
  src/workspace.c
)

add_library(dmmsy STATIC ${DMMSY_SOURCES})
target_include_directories(dmmsy PUBLIC include)
if(UNIX)
  target_link_libraries(dmmsy PUBLIC m)
endif()

# Instrumented variants of the library for the measurement rigs.
add_library(dmmsy_counted STATIC ${DMMSY_SOURCES})
target_include_directories(dmmsy_counted PUBLIC include)
target_compile_definitions(dmmsy_counted PUBLIC DIAL_COUNT)
if(UNIX)
  target_link_libraries(dmmsy_counted PUBLIC m)
endif()

add_library(dmmsy_counted_linear STATIC ${DMMSY_SOURCES})
target_include_directories(dmmsy_counted_linear PUBLIC include)
target_compile_definitions(dmmsy_counted_linear PUBLIC DIAL_COUNT
                           DIAL_LINEAR_CURSOR)
if(UNIX)
  target_link_libraries(dmmsy_counted_linear PUBLIC m)
endif()

# The reference-instrumented library. D7_DEBUG_REF turns on the checks that
# compare the decomposition's own bookkeeping against the true distances: the
# completeness of every U a level returns, of every base case, and of every
# seed a sub-call is handed. Those counters are what the completeness gate
# reads; without the define they do not exist, and the check cannot run.
add_library(dmmsy_ref STATIC ${DMMSY_SOURCES})
target_include_directories(dmmsy_ref PUBLIC include)
target_compile_definitions(dmmsy_ref PUBLIC D7_DEBUG_REF)
if(UNIX)
  target_link_libraries(dmmsy_ref PUBLIC m)
endif()

add_executable(bench src/benchmark.c)
target_link_libraries(bench PRIVATE dmmsy)

add_executable(hardening tests/hardening.c)
target_link_libraries(hardening PRIVATE dmmsy)

add_executable(probe_visits tools/probe_visits.c)
target_link_libraries(probe_visits PRIVATE dmmsy_counted)
add_executable(probe_visits_linear tools/probe_visits.c)
target_link_libraries(probe_visits_linear PRIVATE dmmsy_counted_linear)
add_executable(probe_sweep tools/probe_sweep.c)
target_link_libraries(probe_sweep PRIVATE dmmsy_counted)
add_executable(probe_composition tools/probe_composition.c)
target_link_libraries(probe_composition PRIVATE dmmsy)
add_executable(probe_composition_counted tools/probe_composition.c)
target_link_libraries(probe_composition_counted PRIVATE dmmsy_counted)

# The regime sweep: composition against one phase across the axes it could
# win on. Uninstrumented -- it reports wall-clock ratios, and the counted
# library would change what it measures.
add_executable(probe_regimes tools/probe_regimes.c)
target_link_libraries(probe_regimes PRIVATE dmmsy)

# The reachability probe behind PERFORMANCE.md 2's table. The documented
# ad-hoc build links only common + workspace + dijkstra; linking the full
# library here costs nothing and keeps one target shape for every probe.
add_executable(probe_reach tools/probe_reach.c)
target_link_libraries(probe_reach PRIVATE dmmsy)

# The multi-source faces probe behind PERFORMANCE.md 9.8: the same
# decomposition across its three Phase executors.
add_executable(probe_ms_faces tools/probe_ms_faces.c)
target_link_libraries(probe_ms_faces PRIVATE dmmsy)

# The seed-clause probe: the instance on which the paper's two readings of a
# seed's final label disagree, and which the engine's answer settles. It is
# a correctness rig, not a measurement, so it is wired as a test too.
add_executable(probe_seed_clause tools/probe_seed_clause.c)
target_link_libraries(probe_seed_clause PRIVATE dmmsy)

# The 2x2 comparison the paper leaves open: the published O(m log^{2/3} n)
# decomposition of arXiv:2504.17033 (src/duan7.c), the same decomposition
# with a bucket queue in the base case, the bpath primitive, and the heap
# baseline, on constant-degree graphs with integral and with real weights.
add_executable(probe_duan7 tools/probe_duan7.c)
target_link_libraries(probe_duan7 PRIVATE dmmsy)

# Prototype 64-bit IEEE-754 Radix Heap comparison harness.
add_executable(probe_radix tools/probe_radix.c)
target_link_libraries(probe_radix PRIVATE dmmsy)

# Generalized non-SSSP bpath test suite and benchmark probe.
add_executable(test_bpath tests/test_bpath.c)
target_link_libraries(test_bpath PRIVATE dmmsy)

add_executable(probe_bpath tools/probe_bpath.c)
target_link_libraries(probe_bpath PRIVATE dmmsy)

add_executable(probe_v02 tools/probe_v02.c)
target_link_libraries(probe_v02 PRIVATE dmmsy)

# The completeness gate: the decomposition's own bookkeeping against the true
# distances, on the reference-instrumented library.
add_executable(probe_duan7_complete tools/probe_duan7_complete.c)
target_link_libraries(probe_duan7_complete PRIVATE dmmsy_ref)

# The prepared prune tier's own comparison: the same bounded call with the
# valve closed and open, on the same graph and the same seeds, reporting the
# tier's skip counter per mode. It is the source of the README's prune table,
# so it is a target: a measurement whose tool is not in the build system is a
# measurement nobody can reproduce. It is NOT a test -- it times a sweep, and
# a timing is not a pass condition.
add_executable(probe_prune tools/probe_prune.c)
target_link_libraries(probe_prune PRIVATE dmmsy)

add_executable(probe_ablation tools/probe_ablation.c)
target_link_libraries(probe_ablation PRIVATE dmmsy)

enable_testing()
add_test(NAME correctness COMMAND bench --check)
add_test(NAME hardening COMMAND hardening)
add_test(NAME bpath COMMAND test_bpath)
add_test(NAME seed_clause COMMAND probe_seed_clause)
# The comparison probe is a measurement, not a gate: it is wired as a test
# only in its smallest, exact configuration, where it either finds all four
# engines exact or it fails loudly.
add_test(NAME duan7_comparison COMMAND probe_duan7 --reps 1 --sizes 1 --int)
# The completeness gate: the paper's completeness lemma, checked against the
# true distances. It is a correctness rig, so it is a test, and it is the
# regression test enforcing zero incomplete sets across all six regimes.
add_test(NAME duan7_completeness
         COMMAND probe_duan7_complete --per-regime 20 --max-incomplete 0)

# The capped build: the level's iteration cap lowered far enough for a graph
# to hit it, so the refusal it earns can be tested. The default cap is 2^22
# iterations, which no suite reaches.
add_library(dmmsy_capped STATIC ${DMMSY_SOURCES})
target_include_directories(dmmsy_capped PUBLIC include)
target_compile_definitions(dmmsy_capped PUBLIC D7_ITERATION_CAP=4)
if(UNIX)
  target_link_libraries(dmmsy_capped PUBLIC m)
endif()

add_executable(probe_cap tools/probe_cap.c)
target_link_libraries(probe_cap PRIVATE dmmsy_capped)
add_test(NAME duan7_cap_refusal COMMAND probe_cap)

# The bucket-queue subtree under dial/ is a second deliverable: header-only C11
# with its own include root, benchmarked against this library's ideas but not
# linked to it. It gets its own target rather than a slot in DMMSY_SOURCES,
# because folding it in would impose one C standard on both and would make a
# failure in either look like a failure of one binary. It is in ctest so that
# "the suites pass" means all three, not two.
add_executable(dial_suite dial/tests/test_dial.c)
target_include_directories(dial_suite PRIVATE dial/include)
set_target_properties(dial_suite PROPERTIES C_STANDARD 11 C_STANDARD_REQUIRED ON)
if(UNIX)
  target_link_libraries(dial_suite PRIVATE m)
endif()
add_test(NAME dial COMMAND dial_suite)

# Every executable gets the ASan runtime placed beside it when the build is
# instrumented. Listed explicitly rather than globbed, so adding a target
# without adding it here is a visible omission rather than a silent one.
foreach(_dmmsy_exe bench hardening test_bpath probe_visits probe_visits_linear
                   probe_sweep probe_composition probe_composition_counted
                   probe_regimes probe_reach probe_ms_faces probe_seed_clause
                   probe_duan7 probe_radix probe_bpath probe_v02
                   probe_duan7_complete probe_cap probe_prune probe_ablation
                   dial_suite)
  dmmsy_place_asan_runtime(${_dmmsy_exe})
endforeach()
