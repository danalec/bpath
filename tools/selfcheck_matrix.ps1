# prove the build matrix can actually fail.
#
#   pwsh -NoProfile -File tools/selfcheck_matrix.ps1
#
# The matrix claimed, in its own header, that "a warning count of zero is part
# of the pass condition, not a note". It was not. Count-Warnings fed only the
# report line; every pass condition read
#
#   if (-not ($okMain -and $tMain -and $okDial -and $tDial)) { $fail = 1 }
#
# and gcc exits 0 on warnings, so an injected unused variable produced
#
#   windows/gcc 16.2 (MinGW)  build OK  warn=1 main PASSED
#   MATRIX_EXIT_WITH_WARNINGS=0
#
# A claim like that is worth nothing until it has been shown to fail, so this
# copies the tree, injects exactly that warning, runs the copied matrix, and
# requires a non-zero exit.
#
# It deliberately does NOT run the clean tree first. A self-check that also
# demanded a clean pass would be satisfied by a matrix that fails everything,
# which is the failure mode a self-check is most prone to; here the only
# requirement is that the warning is caught, and the clean tree is what CI runs
# on every push.
#
# Nothing tracked is touched: the copy lives under build/, which is gitignored,
# and the injected line is asserted present before the run and removed by
# discarding the copy.

$ErrorActionPreference = 'Continue'
$root = Split-Path -Parent $PSScriptRoot
$audit = Join-Path $root 'build\matrix_audit'

function Copy-Tree($src, $dst) {
  if (-not (Test-Path $dst)) { New-Item -ItemType Directory -Force -Path $dst | Out-Null }
  Copy-Item -Recurse -Force -Path (Join-Path $src '*') -Destination $dst
}

if (Test-Path $audit) { Remove-Item -Recurse -Force $audit }
foreach ($d in 'src', 'include', 'dial', 'tests', 'tools') {
  Copy-Tree (Join-Path $root $d) (Join-Path $audit $d)
}

# The injected warning: a file-scope variable that nothing reads. gcc, clang
# and clang-cl all report it as -Wunused-variable. MSVC's cl at /W3 does not --
# that diagnostic is /W4 there -- which is the caveat run_matrix.ps1 documents.
# So the requirement is that *some* leg fails, not that every leg does: three of
# the four is the honest number, and pretending MSVC covers it would be the same
# overclaim this script exists to catch.
$victim = Join-Path $audit 'src\common.c'
$text = Get-Content -Raw -Encoding utf8 $victim
$marker = 'static int g_matrix_audit_unused = 7; /* injected by selfcheck_matrix */'
if ($text.Contains($marker)) { throw "audit tree already carries the injection" }
$text = "$marker`r`n" + $text
Set-Content -LiteralPath $victim -Value $text -Encoding utf8
if (-not (Select-String -Path $victim -Pattern 'g_matrix_audit_unused' -Quiet)) {
  throw "injection failed: marker not found in $victim"
}
"injected an unused variable into $victim"

& (Join-Path $audit 'tools\run_matrix.ps1')
$rc = $LASTEXITCODE
"--- selfcheck: matrix exit with an injected warning = $rc ---"

if ($rc -eq 0) {
  "FAIL: the matrix reported success while compiling a warning it can see."
  "      Count-Warnings is printed but not compared again."
  exit 1
}
"PASS: the matrix refuses a tree that compiles with warnings it can see."
exit 0