# run both suites under ASan and UBSan.
#
#   tools/run_sanitizers.ps1            every sanitizer that works here
#   tools/run_sanitizers.ps1 -Only ubsan
#
# Why two different compilers
# ---------------------------
# ASan and UBSan link the same clang runtime, but the two linkers available on
# this machine accept it differently:
#
#   ASan  builds with clang + lld and runs. The instrumented binary imports
#         clang_rt.asan_dynamic-x86_64.dll, so the clang resource lib dir has
#         to be on PATH at run time or the loader fails before main().
#   UBSan does NOT build with the MinGW/w64devkit linker: clang_rt.
#         ubsan_standalone references VS sanitizer aux symbols (__coe_win::*)
#         and SDK import libs that w64devkit does not carry. It DOES build with
#         clang-cl driving MSVC's link.exe. So UBSan goes through vcvars64.
#
# Self-check
# ----------
# A sanitizer runtime that links but never reports reads exactly like a clean
# run, which is the failure mode this file is most able to hide from itself. So
# before a green suite is believed, a probe is compiled and run and has to trip
# every one of its cases: tools/ubsan_probe.c for UBSan, tools/asan_probe.c for
# ASan. Each sanitizer has its own probe because each is the authority on
# different undefined behaviour -- UBSan on the arithmetic, ASan on the heap --
# and one runtime saying nothing says nothing about the other. Previously only
# the UBSan leg had one, which is why the "gated on a runtime
# self-check" described half of what it sounded like.
#
# If a probe is silent the sanitizer is reported UNTRUSTED, the suite rows are
# reported UNTRUSTED rather than PASS, and the script exits non-zero. The suite
# rows used to print "PASS no runtime error reported" underneath a self-check
# that had just failed: the exit code was honest and the display was not, and a
# reader scanning the table took the wrong one.

param([ValidateSet('asan', 'ubsan')][string[]]$Only)

$ErrorActionPreference = 'Continue'
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root

# Finds vcvars64.bat, which the UBSan leg drives clang-cl through. The path
# is discovered rather than written down because Visual Studio renumbers its
# version directory -- 2022 became 18 -- and a script that names the old
# one cannot build the UBSan half at all, on a machine where the compiler is
# installed. The version segment is compared as a number, because the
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

# src\dmmsy_bound.c and src\duan7.c were both missing from both lists until
# the decomposition landed. Without dmmsy_bound.c the benchmark does not link
# (it calls ssp_dmssy); without duan7.c a source that no sanitizer ever sees
# is a source nothing has checked.
$srcs = @('src\common.c', 'src\dijkstra.c', 'src\dmmsy_opt.c', 'src\dmmsy_res.c', 'src\dmmsy_bound.c', 'src\bpath_dial.c', 'src\duan7.c', 'src\bpath.c', 'src\bpath_astar.c', 'src\bpath_routing.c', 'src\bpath_compact.c', 'src\workspace.c', 'src\benchmark.c')
# Everything except the driver, for targets that bring their own main().
$libSrcs = @('src\common.c', 'src\dijkstra.c', 'src\dmmsy_opt.c', 'src\dmmsy_res.c', 'src\dmmsy_bound.c', 'src\bpath_dial.c', 'src\duan7.c', 'src\bpath.c', 'src\bpath_astar.c', 'src\bpath_routing.c', 'src\bpath_compact.c', 'src\workspace.c')
$dialTest = 'dial\tests\test_dial.c'
$fail = 0
$outdir = 'build\san'
if (-not (Test-Path $outdir)) { New-Item -ItemType Directory -Force -Path $outdir | Out-Null }

function Want($name) {
  if (-not $Only) { return $true }
  return ($Only -contains $name)
}

# clang's runtime DLLs live in the resource lib dir, not next to clang.exe.
$llvmLib = Get-ChildItem (Join-Path $env:USERPROFILE 'scoop\apps\llvm') -Directory -ErrorAction SilentlyContinue |
  Sort-Object Name -Descending | Select-Object -First 1
$rtDir = if ($llvmLib) { Join-Path $llvmLib.FullName 'lib\clang' } else { $null }

function Sanitize([string]$label, [bool]$ok, [string]$detail) {
  $s = if ($ok) { 'PASS' } else { 'FAIL' }
  "{0,-34} {1}  {2}" -f $label, $s, $detail
}

# A suite row under a runtime that has just been shown inert. It reports what
# the run said and refuses to call it a pass, because the run means nothing
# until the probe says the instrumentation is live.
function Untrusted([string]$label, [string]$detail) {
  "{0,-34} {1}  {2}" -f $label, 'UNTRUSTED', $detail
}

# Builds a probe, runs each case in its own process, and counts how many the
# runtime caught. Returns the count; 0 means the runtime is inert.
function Probe-Tripped([string]$exe, [string]$pattern, [int]$cases) {
  if (-not (Test-Path $exe)) { return 0 }
  $tripped = 0
  foreach ($c in 1..$cases) {
    $o = (cmd /c ($exe + ' ' + $c + ' 2>&1')) -join "`n"
    if ($o -match $pattern) { $tripped++ }
  }
  return $tripped
}

# --- UBSan self-check ----------------------------------------------------
# Compiled with clang-cl + MSVC link.exe. Three deliberately undefined
# behaviours; a run that reaches "NO TRAP" on any of them means the runtime is
# inert, and an inert runtime must not be allowed to certify a suite.
$probeTrusted = $false
if (Want 'ubsan') {
  $vc = Find-VcVars
  if ($vc) {
    $obj = "$outdir\ubsan_probe.obj"
    $exe = "$outdir\ubsan_probe.exe"
    $build = 'call "' + $vc + '" >nul 2>&1 && clang-cl /nologo /std:c11 /W3 /O1 ' +
             '-fsanitize=undefined /Fe:' + $exe + ' /Fo:' + $obj + ' tools\ubsan_probe.c'
    cmd /c ($build + ' 2>&1') | Out-Null
    if (Test-Path $exe) {
      $tripped = Probe-Tripped $exe 'runtime error:' 3
      $probeTrusted = ($tripped -eq 3)
      Sanitize 'UBSan runtime self-check' $probeTrusted "$tripped/3 undefined behaviours reported"
      if (-not $probeTrusted) { $fail = 1 }
    } else {
      Sanitize 'UBSan runtime self-check' $false 'probe did not build'
      $fail = 1
    }
  } else {
    Sanitize 'UBSan runtime self-check' $false 'vcvars64.bat not found'
    $fail = 1
  }
}

# --- ASan ----------------------------------------------------------------
$asanTrusted = $false
if (Want 'asan') {
  $oldPath = $env:PATH
  if ($rtDir -and (Test-Path $rtDir)) {
    # the version subdirectory is the one that holds the DLLs
    $ver = Get-ChildItem $rtDir -Directory | Sort-Object Name -Descending | Select-Object -First 1
    if ($ver) { $env:PATH = (Join-Path $ver.FullName 'lib\windows') + ';' + $oldPath }
  }

  # Self-check first: heap-buffer-overflow, use-after-free, double free. Built
  # with the same compiler and flags as the suites below, because the question
  # is not "does ASan work" in the abstract but "is this build instrumented".
  $asanProbe = "$outdir\asan_probe.exe"
  $probeLog = "$outdir\asan_probe.build.log"
  & clang @('-std=c11', '-O1', '-g', '-fuse-ld=lld', '-fsanitize=address',
            'tools\asan_probe.c', '-o', $asanProbe) *>&1 | Out-File -Encoding utf8 $probeLog
  if (Test-Path $asanProbe) {
    $tripped = Probe-Tripped $asanProbe 'ERROR: AddressSanitizer' 3
    $asanTrusted = ($tripped -eq 3)
    Sanitize 'ASan runtime self-check' $asanTrusted "$tripped/3 heap errors reported"
  } else {
    Sanitize 'ASan runtime self-check' $false 'probe did not build'
  }
  if (-not $asanTrusted) { $fail = 1 }

  $targets = @(
    @{ name = 'dmmsy --check'; exe = "$outdir\asan_bench.exe"; args = @('--check') },
    @{ name = 'hardening';     exe = "$outdir\asan_hardening.exe"; args = @() },
    @{ name = 'bpath suite';   exe = "$outdir\asan_bpath.exe";     args = @() },
    @{ name = 'dial suite';    exe = "$outdir\asan_dial.exe";      args = @() },
    # The decomposition, run and not merely compiled. The suites above link
    # src\duan7.c now but never call it; this one calls it, and it exits
    # non-zero if the decomposition, the bucket-base variant and the heap
    # baseline disagree.
    @{ name = 'duan7 decomposition'; exe = "$outdir\asan_duan7.exe"; args = @('--reps', '1', '--sizes', '1', '--int') }
  )
  foreach ($t in $targets) {
    $log = $t.exe + '.log'
    if ($t.name -eq 'dial suite') {
      & clang @('-std=c11', '-O1', '-g', '-fuse-ld=lld', '-fsanitize=address', '-I', 'dial\include',
                $dialTest, '-o', $t.exe) *>&1 | Out-File -Encoding utf8 $log
    } else {
      # hardening has its own main(), so benchmark.c must be left out -- the
      # same split CMakeLists.txt makes when it declares the two targets.
      $files = if ($t.name -eq 'hardening') { @('tests\hardening.c') + $libSrcs }
               elseif ($t.name -eq 'bpath suite') { @('tests\test_bpath.c') + $libSrcs }
               elseif ($t.name -eq 'duan7 decomposition') { @('tools\probe_duan7.c') + $libSrcs }
               else { $srcs }
      & clang @(@('-std=c99', '-O1', '-g', '-fuse-ld=lld', '-fsanitize=address', '-I', 'include') +
                 $files + @('-o', $t.exe)) *>&1 | Out-File -Encoding utf8 $log
    }
    if (-not (Test-Path $t.exe)) {
      Sanitize ('ASan ' + $t.name) $false 'build failed'
      $fail = 1
      continue
    }
    & $t.exe @($t.args) *>&1 | Out-File -Encoding utf8 ($t.exe + '.run.log')
    $ok = ($LASTEXITCODE -eq 0)
    $run = Get-Content ($t.exe + '.run.log') -Raw -ErrorAction SilentlyContinue
    if ($run -match 'ERROR: AddressSanitizer' -or $run -match 'SUMMARY: AddressSanitizer') {
      $ok = $false
      $run = ($run -split "`n" | Select-String -Pattern 'SUMMARY: AddressSanitizer' | Select-Object -First 1)
    }
    if (-not $asanTrusted) {
      # The run still happened, and its output is still worth printing -- but
      # "no runtime error reported" from a runtime just shown inert is not a
      # pass, so it is not labelled one.
      Untrusted ('ASan ' + $t.name) 'runtime self-check failed; this run certifies nothing'
    } else {
      Sanitize ('ASan ' + $t.name) $ok $run
    }
    if (-not $ok) { $fail = 1 }
  }
  $env:PATH = $oldPath
}

# --- UBSan ---------------------------------------------------------------
if (Want 'ubsan' -and $probeTrusted) {
  $vc = Find-VcVars
  $targets = @(
    @{ name = 'dmmsy --check'; obj = "$outdir\ubsan_main\\"; exe = "$outdir\ubsan_bench.exe"; args = @('--check'); inc = 'include'; std = '/std:c11' },
    @{ name = 'hardening';     obj = "$outdir\ubsan_hard\\"; exe = "$outdir\ubsan_hardening.exe"; args = @(); inc = 'include'; std = '/std:c11' },
    @{ name = 'bpath suite';   obj = "$outdir\ubsan_bpath\\"; exe = "$outdir\ubsan_bpath.exe"; args = @(); inc = 'include'; std = '/std:c11' },
    @{ name = 'dial suite';    obj = "$outdir\ubsan_dial\\"; exe = "$outdir\ubsan_dial.exe"; args = @(); inc = 'dial\include'; std = '/std:c11' },
    # The decomposition, run and not merely compiled. See the ASan target
    # above: this is the suite that calls src\duan7.c.
    @{ name = 'duan7 decomposition'; obj = "$outdir\ubsan_duan7\\"; exe = "$outdir\ubsan_duan7.exe"; args = @('--reps', '1', '--sizes', '1', '--int'); inc = 'include'; std = '/std:c11' }
  )
  foreach ($t in $targets) {
    $objDir = $t.obj -replace '\\$', ''
    if (-not (Test-Path $objDir)) { New-Item -ItemType Directory -Force -Path $objDir | Out-Null }
    $files = if ($t.name -eq 'dial suite') { @($dialTest) }
             elseif ($t.name -eq 'hardening') { @('tests\hardening.c') + $libSrcs }
             elseif ($t.name -eq 'bpath suite') { @('tests\test_bpath.c') + $libSrcs }
             elseif ($t.name -eq 'duan7 decomposition') { @('tools\probe_duan7.c') + $libSrcs }
             else { $srcs }
    $line = 'call "' + $vc + '" >nul 2>&1 && clang-cl /nologo ' + $t.std + ' /W3 /O1 ' +
            '-fsanitize=undefined /I ' + $t.inc + ' ' + ($files -join ' ') +
            ' /Fe:' + $t.exe + ' /Fo:' + $objDir
    cmd /c ($line + ' 2>&1') | Out-File -Encoding utf8 ($t.exe + '.build.log')
    if (-not (Test-Path $t.exe)) {
      Sanitize ('UBSan ' + $t.name) $false 'build failed'
      $fail = 1
      continue
    }
    & $t.exe @($t.args) *>&1 | Out-File -Encoding utf8 ($t.exe + '.run.log')
    $ok = ($LASTEXITCODE -eq 0)
    $run = Get-Content ($t.exe + '.run.log') -Raw -ErrorAction SilentlyContinue
    if ($run -match 'runtime error:') {
      # UBSan reports and continues by default, so a clean exit code proves
      # nothing: the text is the verdict.
      $ok = $false
      $run = ($run -split "`n" | Select-String -Pattern 'runtime error:' | Select-Object -First 3) -join ' | '
    }
    if ($ok) { $run = 'no runtime error reported' }
    if (-not $probeTrusted) {
      Untrusted ('UBSan ' + $t.name) 'runtime self-check failed; this run certifies nothing'
    } else {
      Sanitize ('UBSan ' + $t.name) $ok $run
    }
    if (-not $ok) { $fail = 1 }
  }
}

if ($fail -ne 0) { 'sanitizers FAILED'; exit 1 }
'sanitizers passed'
exit 0