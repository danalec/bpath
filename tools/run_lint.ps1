param([switch]$Diff)
# one command for the three static checks.
#
#   tools/run_lint.ps1            check the whole tree
#   tools/run_lint.ps1 -Diff      check only what git tracks as changed
#
# -Diff is what CI should use on a pull request: it reports on the files the
# change touches, so a pre-existing finding elsewhere cannot block an unrelated
# commit. A full run is what a release gate wants.

# tools/ubsan_probe.c and tools/asan_probe.c are excluded from clang-tidy and
# clang --analyze, and deliberately: each is a probe whose entire content is
# planted undefined behaviour -- an over-wide shift, a division by zero, a
# signed overflow; a heap-buffer-overflow, a use-after-free, a double free --
# which is the only way to prove the sanitizer runtime is actually
# instrumenting. Every static check in the world would correctly flag them, so
# including them would mean a permanently red gate that teaches people to
# ignore the gate. Each is named for what it is, and they are covered by
# tools/run_sanitizers.{ps1,sh} instead.
#
# clang-format is not a static check and does not skip them. The exclusion is
# scoped to the two checks that have a reason, because a blanket one hid eight
# formatting violations behind it.
#
# The .woodpecker.yml lint step excludes the same two from the same two checks,
# and the lists must agree -- a gate that silently stopped checking a file, or
# started checking one, would be the kind of drift nobody notices.
# tools/check_lint_scope.py is that gate: it fails when the two lists disagree,
# and when a tracked source is not format-clean.

$ErrorActionPreference = 'Continue'
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root
$fail = 0

# Two include roots: the dmmsy library under include/, the standalone dial
# queue under dial/include. Passing both to every file is harmless and keeps
# the invocation uniform.
$inc = @('-I', 'include', '-I', 'dial/include')

# build/ is excluded, and the test is done on the path RELATIVE to the repo
# root rather than the absolute one. Matching the absolute path meant any
# checkout living under a directory named "build" -- including the audit copies
# the self-check scripts make -- silently filtered out every file, and the run
# then reported
#
#   lint: checking 0 file(s) / FORMAT: clean / TIDY: clean / ANALYZE: clean
#   lint passed
#
# which is the shape of a gate that cannot fail.
#
# Any path segment named "build" is excluded, not just the one at the root:
# dial/build/dial_single.c is the generated single-file amalgamation, it is not
# tracked, and linting it reports MSVC deprecation notices for fopen/sscanf
# that no tracked file produces. The old absolute-path filter hid this file by
# accident, along with everything else.
# The two sanitizer probes are excluded from the STATIC checks only, and the
# distinction is the whole point. Each is planted undefined behaviour -- an
# over-wide shift, a division by zero, a signed overflow; a heap overflow, a
# use-after-free, a double free -- which is the only way to prove the sanitizer
# runtime is instrumenting at all. clang-tidy and clang --analyze would
# correctly flag every one of them, so running them there means a permanently
# red gate that teaches people to ignore the gate.
#
# clang-format is not an analysis. It moves bytes around and leaves the
# undefined behaviour exactly where it was, so the probes are formatted like
# everything else. Excluding them from format as well is what hid eight real
# violations behind a reason that only ever applied to the other two checks.
$files = Get-ChildItem src, include, tools, tests, dial -Include *.c, *.h -Recurse -File |
  Where-Object { $_.FullName.Substring($root.Length) -notmatch '(^|[\\/])build[\\/]' } |
  ForEach-Object { $_.FullName }
$staticFiles = $files | Where-Object { (Split-Path $_ -Leaf) -notin @('ubsan_probe.c', 'asan_probe.c') }

if ($Diff) {
  $changed = git diff --name-only --diff-filter=ACMR origin/main...HEAD 2>$null
  if (-not $changed) { $changed = git diff --name-only --diff-filter=ACMR HEAD 2>$null }
  if (-not $changed) { $changed = git diff --name-only --diff-filter=ACMR 2>$null }
  $sel = $changed | Where-Object { $_ -match '\.(c|h)$' } |
    ForEach-Object { Join-Path $root $_ } | Where-Object { Test-Path $_ }
  if ($sel) { $files = $sel }
  "lint: checking $($files.Count) changed file(s)"
} else {
  "lint: checking $($files.Count) file(s)"
}

# An empty file list is always a bug in the invocation, never a clean tree, and
# without this the script would print three lines of "clean" and exit 0 having
# checked nothing at all -- which is exactly how the absolute-path filter above
# stayed hidden for as long as it did. The three checks below cannot fail on
# zero files; the only thing that can catch that is this.
if ($files.Count -eq 0) {
  "FAIL: no files to check. The file list came back empty, so FORMAT, TIDY and"
  "      ANALYZE would each report 'clean' having examined nothing."
  exit 1
}

# The static list is filtered from the first one, so it can come back empty on
# its own while FORMAT still has plenty to look at. TIDY and ANALYZE iterate
# over it and cannot fail on zero files either: they would print "clean" twice
# having examined nothing. One bad line in the filter is enough to do it --
# `Split-Path $_ -Leaf -notin @(...)` passes -notin to Split-Path, which
# errors per file and leaves the list empty, and the run then reads green.
if ($staticFiles.Count -eq 0) {
  "FAIL: the static-check file list came back empty, so TIDY and ANALYZE would"
  "      both report 'clean' having examined nothing. FORMAT covers $($files.Count)"
  "      file(s), so the filter between the two lists is the thing to look at."
  exit 1
}

# --- 1. format ------------------------------------------------------------
# --dry-run --Werror makes clang-format report instead of rewrite, so this can
# gate a commit.
#
# THE COUNTING BUG THIS FIXES. The check counted lines matching "warning:", which
# is how clang-format used to report a formatting violation and is no longer how
# it reports one: version 15 and later print "error: code should be
# clang-formatted [-Wclang-format-violations]". So on any current toolchain the
# count was always zero, this branch never ran, and the script printed
# "FORMAT: clean" and exited 0 having examined nothing -- the exact shape the
# empty-file-list guard above was written to catch, reached by a different road.
# .woodpecker.yml had the same `grep -c "warning:"` in the same step.
#
# NO BASELINE. A threshold above zero is a gate that allows violations, and a
# check that only ever says yes is not a gate, it is a report. The tree is
# conformant, so the threshold is zero and the first violation fails. A
# clang-format upgrade may reflow differently and fail this step on a tree
# nobody touched; that is a reformat to accept, not a regression to argue
# about.
$fmt = clang-format --dry-run --Werror @files 2>&1
$fmtViolations = ($fmt | Select-String -Pattern 'error:|warning:').Count
if ($fmtViolations -gt 0) {
  "FORMAT: $fmtViolations violation(s)"
  $fmt | Select-String -Pattern 'error:|warning:' | Select-Object -First 10 | ForEach-Object { '  ' + $_.Line }
  $fail = 1
} else { "FORMAT: clean" }

# --- 2. clang-tidy --------------------------------------------------------
$tidyn = 0
foreach ($f in $staticFiles) {
  $out = clang-tidy $f -- -std=c99 @inc 2>&1
  $n = ($out | Select-String -Pattern 'warning:').Count
  if ($n -gt 0) {
    $tidyn += $n
    "TIDY: $(Split-Path $f -Leaf)"
    $out | Select-String -Pattern 'warning:' | Select-Object -First 5 | ForEach-Object { '  ' + $_.Line }
  }
}
if ($tidyn -gt 0) { $fail = 1 } else { "TIDY: clean" }

# --- 3. static analyzer ---------------------------------------------------
$lintOut = Join-Path $root 'build/lint'
if (-not (Test-Path $lintOut)) { New-Item -ItemType Directory -Path $lintOut -Force | Out-Null }
$ann = 0
foreach ($f in $staticFiles) {
  $plistOut = Join-Path $lintOut "$((Split-Path $f -Leaf)).plist"
  $out = clang --analyze -std=c99 @inc -o $plistOut $f 2>&1
  $n = ($out | Select-String -Pattern 'warning:|error:').Count
  if ($n -gt 0) {
    $ann += $n
    "ANALYZE: $(Split-Path $f -Leaf)"
    $out | Select-String -Pattern 'warning:|error:' | Select-Object -First 5 | ForEach-Object { '  ' + $_.Line }
  }
}
if ($ann -gt 0) { $fail = 1 } else { "ANALYZE: clean" }

if ($fail -ne 0) { "lint FAILED"; exit 1 }
"lint passed"
exit 0