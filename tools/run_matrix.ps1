# the cross-platform build matrix.
#
#   tools/run_matrix.ps1            every Windows toolchain that is installed
#
# Each toolchain builds two targets and runs both:
#
#   main   src/*.c        -> the dmmsy benchmark driver, run with --check
#   dial   dial/tests/*.c -> the bucket-queue suite, run in full
#
# The dial subtree is a separate deliverable with its own include root, so
# building only src/*.c would leave half the repository unverified on every
# platform that is not the developer's default compiler. A warning count of
# zero is part of the pass condition, not a note: a toolchain that builds with
# warnings is a toolchain whose output nobody can trust.
#
# That sentence was here before the warning count was actually compared, and
# the mismatch survived because the count was computed, formatted into the
# report line, and then thrown away: every pass condition read
# `$okMain -and $tMain -and $okDial -and $tDial`. gcc exits 0 on warnings, so
# an injected unused variable printed `warn=1 main PASSED` and the script
# exited 0. Count-Warnings now feeds each condition below, and
# tools/selfcheck_matrix.ps1 re-proves it by injecting a warning and requiring
# the script to fail.
#
# One honest limit: "zero warnings" is only as strong as the warning level.
# gcc, clang and clang-cl all report the unused-variable case the self-check
# injects; MSVC's own cl at /W3 does not, because that diagnostic is /W4 there.
# /W4 would enable it, but /W4 also turns on C4127 on every loop of the form the
# engines use, and silencing that to keep the rest is not a better gate. The
# difference is recorded here rather than papered over by a /W3 that happens to
# be quiet: three of the four Windows legs cover this case, and that is the
# honest number.
$ErrorActionPreference = 'Continue'
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root
# src\dmmsy_bound.c and src\duan7.c were both missing from this list until
# the decomposition landed, and src\benchmark.c calls ssp_dmssy, so the main
# target had been failing to link: the matrix compiled the library without
# the two largest files in it and the "zero warnings" condition never
# covered either. The list is CMakeLists.txt's DMMSY_SOURCES, in the same
# order.
$srcs = 'src\common.c', 'src\dijkstra.c', 'src\dmmsy_opt.c', 'src\dmmsy_res.c', 'src\dmmsy_bound.c', 'src\bpath_dial.c', 'src\duan7.c', 'src\bpath.c', 'src\bpath_astar.c', 'src\bpath_routing.c', 'src\bpath_compact.c', 'src\workspace.c', 'src\benchmark.c'
$dialTest = 'dial\tests\test_dial.c'
$fail = 0

# MSVC-style /Fo and /Fe need a directory path ending in a separator when more
# than one source file is compiled, so give each toolchain its own object dir.
foreach ($d in 'build\cobj', 'build\mobj') {
  if (-not (Test-Path $d)) { New-Item -ItemType Directory -Force -Path $d | Out-Null }
}

function Count-Warnings($log) {
  if (-not (Test-Path $log)) { return 0 }
  return (Select-String -Path $log -Pattern 'warning:' -AllMatches | Measure-Object).Count
}

# Finds vcvars64.bat, which is what the MSVC leg and the UBSan leg need.
# The path is discovered rather than written down because Visual Studio
# renumbers its version directory -- 2022 became 18 -- and a script that
# names the old one never runs the leg at all, and then reports it as a
# build failure, which reads like a broken tree rather than a missing
# toolchain. The version segment is compared as a number, because the
# numbers do not sort as strings: '18' is newer than '2022'.
function Find-VcVars {
  $roots = @('C:\Program Files\Microsoft Visual Studio',
             'C:\Program Files (x86)\Microsoft Visual Studio')
  $hits = @()
  foreach ($r in $roots) {
    if (-not (Test-Path $r)) { continue }
    $hits += Get-ChildItem $r -Filter 'vcvars64.bat' -Recurse -ErrorAction SilentlyContinue
  }
  if ($hits.Count -eq 0) { return $null }
  $hits | Sort-Object {
    $n = 0
    $seg = ($_.FullName -split '\\')[3]
    if ([int]::TryParse($seg, [ref]$n)) { $n } else { 0 }
  } -Descending | Select-Object -First 1 -ExpandProperty FullName
}

# Runs a binary and reports whether it passed. Output goes to <exe>.log so a
# failure can be read back without re-running anything.
function Run-Check($exe, $argList) {
  if (-not (Test-Path $exe)) { return $false }
  & $exe $argList *>&1 | Out-File -Encoding utf8 ($exe + '.log')
  return ($LASTEXITCODE -eq 0)
}

function Report($name, $mainOk, $warnMain, $mainTest, $secondOk, $warnSecond, $secondTest, $secondLabel) {
  $b = if ($mainOk) { 'build OK   ' } else { 'build FAILED' }
  $t = if ($mainTest) { 'main PASSED' } else { 'main FAILED' }
  $d = if ($secondOk) { "$secondLabel OK   " } else { "$secondLabel FAILED" }
  $dt = if ($secondTest) { "$secondLabel PASSED" } else { "$secondLabel FAILED" }
  "{0,-24} {1} warn={2,-3} {3}   |  {4} warn={5,-3} {6}" -f $name, $b, $warnMain, $t, $d, $warnSecond, $dt
}

# --- gcc (MinGW) ---------------------------------------------------------
$logMain = 'build\matrix_gcc.log'
$logDial = 'build\matrix_gcc_dial.log'
$a = @('-std=c99', '-O3', '-march=native', '-Wall', '-Wextra', '-I', 'include') + $srcs + @('-o', 'build\matrix_gcc.exe')
& gcc @a *>&1 | Out-File -Encoding utf8 $logMain
$okMain = ($LASTEXITCODE -eq 0) -and (Test-Path 'build\matrix_gcc.exe')
$d = @('-std=c11', '-O3', '-march=native', '-Wall', '-Wextra', '-I', 'dial\include', $dialTest, '-o', 'build\matrix_dial_gcc.exe')
& gcc @d *>&1 | Out-File -Encoding utf8 $logDial
$okDial = ($LASTEXITCODE -eq 0) -and (Test-Path 'build\matrix_dial_gcc.exe')
$tMain = Run-Check 'build\matrix_gcc.exe' @('--check')
$tDial = Run-Check 'build\matrix_dial_gcc.exe' @()
$wMain = Count-Warnings $logMain
$wDial = Count-Warnings $logDial
if (-not ($okMain -and $wMain -eq 0 -and $tMain -and $okDial -and $wDial -eq 0 -and $tDial)) { $fail = 1 }
Report 'windows/gcc 16.2 (MinGW)' $okMain $wMain $tMain $okDial $wDial $tDial 'dial'

# --- clang (MSVC target + lld) -------------------------------------------
$logMain = 'build\matrix_clang.log'
$logDial = 'build\matrix_clang_dial.log'
$a = @('-std=c99', '-O2', '-fuse-ld=lld', '-Wall', '-Wextra', '-I', 'include') + $srcs + @('-o', 'build\matrix_clang.exe')
& clang @a *>&1 | Out-File -Encoding utf8 $logMain
$okMain = ($LASTEXITCODE -eq 0) -and (Test-Path 'build\matrix_clang.exe')
$d = @('-std=c11', '-O2', '-fuse-ld=lld', '-Wall', '-Wextra', '-I', 'dial\include', $dialTest, '-o', 'build\matrix_dial_clang.exe')
& clang @d *>&1 | Out-File -Encoding utf8 $logDial
$okDial = ($LASTEXITCODE -eq 0) -and (Test-Path 'build\matrix_dial_clang.exe')
$tMain = Run-Check 'build\matrix_clang.exe' @('--check')
$tDial = Run-Check 'build\matrix_dial_clang.exe' @()
$wMain = Count-Warnings $logMain
$wDial = Count-Warnings $logDial
if (-not ($okMain -and $wMain -eq 0 -and $tMain -and $okDial -and $wDial -eq 0 -and $tDial)) { $fail = 1 }
Report 'windows/clang 23.1 (msvc)' $okMain $wMain $tMain $okDial $wDial $tDial 'dial'

# --- clang-cl ------------------------------------------------------------
# PowerShell passes a joined string to a native command as ONE argument, so
# clang-cl sees a single filename. Splat an array instead.
$logMain = 'build\matrix_clangcl.log'
$logDial = 'build\matrix_clangcl_dial.log'
$ccMain = @('/nologo', '/std:c11', '/W3', '/O2', '/I', 'include') + $srcs +
          @('/Fe:build\matrix_clangcl.exe', '/Fo:build\cobj\')
& clang-cl @ccMain *>&1 | Out-File -Encoding utf8 $logMain
$okMain = Test-Path 'build\matrix_clangcl.exe'
$ccDial = @('/nologo', '/std:c11', '/W3', '/O2', '/I', 'dial\include', $dialTest) +
          @('/Fe:build\matrix_dial_clangcl.exe', '/Fo:build\cobj\dial_')
& clang-cl @ccDial *>&1 | Out-File -Encoding utf8 $logDial
$okDial = Test-Path 'build\matrix_dial_clangcl.exe'
$tMain = Run-Check 'build\matrix_clangcl.exe' @('--check')
$tDial = Run-Check 'build\matrix_dial_clangcl.exe' @()
$wMain = Count-Warnings $logMain
$wDial = Count-Warnings $logDial
if (-not ($okMain -and $wMain -eq 0 -and $tMain -and $okDial -and $wDial -eq 0 -and $tDial)) { $fail = 1 }
Report 'windows/clang-cl 23.1' $okMain $wMain $tMain $okDial $wDial $tDial 'dial'

# --- MSVC ----------------------------------------------------------------
# The toolchain is discovered, not assumed: see Find-VcVars above. When it is
# not there at all, the leg is reported as not run -- which is a different
# thing from a build that failed, and the report says so.
$vcvars = Find-VcVars
if ($vcvars) {
  Write-Output ("msvc toolchain: " + $vcvars)
  $logMain = 'build\matrix_msvc.log'
  $logDial = 'build\matrix_msvc_dial.log'
  $mMain = ($ccMain -join ' ').Replace('build\matrix_clangcl.exe', 'build\matrix_msvc.exe').Replace('build\cobj\', 'build\mobj\')
  $mDial = ($ccDial -join ' ').Replace('build\matrix_dial_clangcl.exe', 'build\matrix_dial_msvc.exe').Replace('/Fo:build\cobj\dial_', '/Fo:build\mobj\dial_')
  cmd /c ('call "' + $vcvars + '" >nul 2>&1 && cl ' + $mMain + ' 2>&1') | Out-File -Encoding utf8 $logMain
  $okMain = Test-Path 'build\matrix_msvc.exe'
  cmd /c ('call "' + $vcvars + '" >nul 2>&1 && cl ' + $mDial + ' 2>&1') | Out-File -Encoding utf8 $logDial
  $okDial = Test-Path 'build\matrix_dial_msvc.exe'
  $tMain = Run-Check 'build\matrix_msvc.exe' @('--check')
  $tDial = Run-Check 'build\matrix_dial_msvc.exe' @()
  $wMain = Count-Warnings $logMain
  $wDial = Count-Warnings $logDial
  if (-not ($okMain -and $wMain -eq 0 -and $tMain -and $okDial -and $wDial -eq 0 -and $tDial)) { $fail = 1 }
  Report 'windows/MSVC' $okMain $wMain $tMain $okDial $wDial $tDial 'dial'
} else {
  # Not run, not failed: the toolchain is not installed. The leg still fails
  # the matrix, because a leg that cannot run is not a leg that passed -- but
  # the report says which of the two it is.
  Write-Output 'windows/MSVC: NOT RUN -- no vcvars64.bat found (Visual Studio not installed)'
  Report 'windows/MSVC' $false 0 $false $false 0 $false 'dial'
  $fail = 1
}

# --- type sweep (F4) -------------------------------------------------------
# weight_t and node_t are selectable at compile time. The defaults are what
# every published number was measured with, so an override that silently broke
# a suite would be caught here rather than by the next person who needed the
# configuration. The check is that each configuration builds warning-free and
# passes both suites -- not that it reproduces the double results, because float
# accumulation is not expected to.
# hardening brings its own main, so benchmark.c is excluded and the engine
# sources are listed without it.
$libSrcs = @('src\common.c', 'src\dijkstra.c', 'src\dmmsy_opt.c', 'src\dmmsy_res.c',
             'src\dmmsy_bound.c', 'src\bpath_dial.c', 'src\duan7.c', 'src\bpath.c', 'src\bpath_astar.c', 'src\bpath_routing.c', 'src\bpath_compact.c', 'src\workspace.c')
$typeSweep = @(
  @{ name = 'default (double/u32)'; defs = @() },
  @{ name = 'BPATH_WEIGHT_FLOAT';  defs = @('-DBPATH_WEIGHT_FLOAT') },
  @{ name = 'BPATH_NODE_64';       defs = @('-DBPATH_NODE_64') },
  @{ name = 'float + node64';      defs = @('-DBPATH_WEIGHT_FLOAT', '-DBPATH_NODE_64') }
)
foreach ($t in $typeSweep) {
  $tag = ($t.name -replace '[^A-Za-z0-9]', '_')
  $log = "build\types_$tag.log"
  $exe = "build\types_$tag.exe"
  $hexe = "build\types_${tag}_hardening.exe"
  $a = @('-std=c99', '-O2', '-Wall', '-Wextra', '-I', 'include') + $t.defs +
       ($libSrcs + @('src\benchmark.c')) + @('-o', $exe)
  & gcc @a *>&1 | Out-File -Encoding utf8 $log
  $okB = (Test-Path $exe)
  $tB = Run-Check $exe @('--check')

  $h = @('-std=c99', '-O2', '-Wall', '-Wextra', '-I', 'include') + $t.defs +
       (@('tests\hardening.c') + $libSrcs) + @('-o', $hexe)
  $hlog = "build\types_${tag}_hard.log"
  & gcc @h *>&1 | Out-File -Encoding utf8 $hlog
  $okH = (Test-Path $hexe)
  $tH = Run-Check $hexe @()

  $bpexe = "build\types_${tag}_bpath.exe"
  $bp = @('-std=c99', '-O2', '-Wall', '-Wextra', '-I', 'include') + $t.defs +
        (@('tests\test_bpath.c') + $libSrcs) + @('-o', $bpexe)
  $bplog = "build\types_${tag}_bpath.log"
  & gcc @bp *>&1 | Out-File -Encoding utf8 $bplog
  $okBP = (Test-Path $bpexe)
  $tBP = Run-Check $bpexe @()

  $wB = Count-Warnings $log
  $wH = Count-Warnings $hlog
  $wBP = Count-Warnings $bplog
  if (-not ($okB -and $wB -eq 0 -and $tB -and $okH -and $wH -eq 0 -and $tH -and $okBP -and $wBP -eq 0 -and $tBP)) { $fail = 1 }
  Report ("types: " + $t.name) $okB $wB $tB ($okH -and $okBP) ($wH + $wBP) ($tH -and $tBP) 'hardening+bpath'
}

if ($fail -ne 0) {
  "--- first failure detail ---"
  foreach ($l in 'build\matrix_gcc.log', 'build\matrix_clang.log', 'build\matrix_clangcl.log', 'build\matrix_msvc.log',
                'build\matrix_gcc_dial.log', 'build\matrix_clang_dial.log', 'build\matrix_clangcl_dial.log', 'build\matrix_msvc_dial.log') {
    if ((Test-Path $l) -and (Select-String -Path $l -Pattern 'error' -Quiet)) {
      "== $l =="
      Select-String -Path $l -Pattern 'error' | Select-Object -First 8 | ForEach-Object { $_.Line }
    }
  }
  Get-ChildItem build -Filter 'types_*.log' | ForEach-Object {
    if (Select-String -Path $_.FullName -Pattern 'error' -Quiet) {
      "== $($_.Name) =="
      Select-String -Path $_.FullName -Pattern 'error' | Select-Object -First 8 | ForEach-Object { $_.Line }
    }
  }
}
exit $fail