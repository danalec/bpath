# Contributing

## What this project is, and what it is not

A C99 implementation of **bpath** — an adaptive exact bounded multi-source
shortest-path engine (`include/bpath.h`, `src/bpath.c`) combining a
two-level-bitmap circular Dial ring with an IEEE-754 monotone Radix Heap, its
composition with the DMSSY recursive pivot decomposition (`src/bpath_dial.c`),
`dial/` (a standalone C11 bucket queue), `lean/` (a 34-theorem Lean 4
formalization), a benchmark harness, eight CTest verification suites, and a
paper (`paper/bpath.pdf`).

**It is not a claim to demonstrate the paper's $O(m\log^{2/3}n)$ bound.** A
single source takes the base case immediately — the recursion guard is
`len_src <= k` and `k >= 4` always — so every published figure is a base-case
measurement. `README.md` and the paper both say this. Please keep saying it. A
change that quietly turns the headline number into a recursion measurement, or
the reverse, is the most damaging thing that can happen to this repository.

## Before you open a pull request

Run all of it. On Windows:

```powershell
tools/run_lint.ps1          # clang-format, clang-tidy, clang --analyze
tools/run_matrix.ps1        # 4 toolchains + the dial suite + the type sweep
tools/run_sanitizers.ps1    # ASan and UBSan over the C test suites
python tools/check_readme_numbers.py
python tools/check_dashboard.py
python tools/render_standalone.py --check
python tools/render_assets.py --check
python tools/check_build_commands.py
python tools/check_paper.py
python tools/check_gate_list.py
python tools/check_naming.py
python tools/check_refs.py
python tools/check_git_refs.py
python tools/check_lint_scope.py
python tools/check_lean_axioms.py
python dial/tools/check_readme_numbers.py
python dial/tools/check_extra_csv.py
python dial/tools/check_suite_count.py build/cmake-debug/dial_suite.exe
```

`tools/check_lean_axioms.py` is the gate for `lean/`. It runs `lake build`
and then the axiom audit `lean/Check.lean` prints, and it fails if a
theorem rests on anything but Lean's three standard axioms, if a theorem in
its baseline disappeared, or if a new one appeared. It needs the pinned
toolchain: `elan toolchain install $(cat lean/lean-toolchain)`. The
baseline lives in the script, and a new theorem is a baseline change — the
list is updated in the same commit that changes the proof, with the name in
the commit message.

`dial/tools/check_amalgamation.py` is the sixth gate and the one that needs
a run to feed it: it compares the single-file build's output against the
header build's, so it wants the CSVs that `dial/src/bench_dial.c` writes —
both pairs of them, the main one and the `--extra` one, because the second
carries the ring sizes and graph shape the first does not. The CI
`dial-amalgamation` step does the whole dance; the point is that the
amalgamation producing different answers than the headers would make the
header-only claim a lie for anyone who amalgamates it.

`check_gate_list.py` is the reader for this list: it fails if any
`check_*.py` under `tools/` or `dial/tools/` is not named here. That is
how `check_paper.py` came to be missing from the earlier version of this
block while the CI was running it.

A gate must also fail when it finds nothing to check. Anything derived from
a regex over prose stops matching one day, and a gate that then reports
"checked 0" and passes is not weak, it is silent. Five of them did exactly
that before they were given guards. When you add one, guard the empty case
and prove the guard fires.

`check_refs.py` resolves the cross-references written by hand between
documents, and `check_git_refs.py` the git objects they cite: a
`git cat-file blob 6c17284a:src/ddmmsy.c` in `docs/PERFORMANCE.md` is the only
tie a sentence has to the code it describes, and rewriting the history
moves every such id without changing a word of prose. On a shallow clone
the old objects are absent, so there a missing object is a warning rather
than a failure — the gate must not claim to have verified what the checkout
cannot contain.

`check_lint_scope.py` checks the shape of the lint step: that the two
lists of static-analysis exclusions name the same files, and that every
tracked source is clang-format-clean. The exclusion keeps the sanitizer
probes out of `clang-tidy` and `clang --analyze`, which is right - they are
planted undefined behaviour and those checks would flag them correctly -
but it used to cover `clang-format` as well, and a formatting check that
never opens a file reports clean on whatever it did not look at.

`dial/tools/check_extra_csv.py` checks that `dial/results/bench_extra.csv`
agrees with itself. `reachable` describes the configuration, not the engine
that was measured first, so every completed row of a configuration must
report the same count of it. They did not: `run_config` moved the reference
engine's distance vector away before writing that engine's row, and a row
that writes its reach from a vector it no longer has says 0 - one row in
every one of the 52 configurations, next to a `settled` column on the same
row that said 10,000. The ordering is fixed and the data repaired from the
sibling rows the tool itself had proved equal; this gate is what keeps a
future reorder from landing the same way, and it also refuses a row that
reached under half of `n`, which is a row that timed an empty graph.

Five more scripts in those directories are renderers (some with `--check` mode)
and still need naming, because a tool nobody is told about is a tool nobody runs:

- `tools/render_tables.py` rewrites every published table from
  `results/benchmark_data.csv`. Run it after touching the dataset, then the gates.
- `tools/render_standalone.py` builds the single-file offline dashboard
  `results/benchmark_results_standalone.html` from `results/benchmark_data.csv` and the archived
  probe logs under `results/runs/` (`--check` fails if the file drifts).
- `tools/render_assets.py` regenerates all five visual PNGs under `assets/`
  (`banner.png`, `how_it_works.png`, `chart_regimes.png`, `chart_scaling.png`,
  `chart_ratio.png`) from the live CSV/probe logs (`--check` verifies PNG headers,
  Retina dimensions, and dataset parity using stdlib only).
- `dial/tools/amalgamate.py` builds the single-file `dial/` amalgamation
  that `check_amalgamation.py` then compares against the header build.
- `dial/tools/summarize.py` prints the bucket-versus-heap speedups out of a
  benchmark CSV, which is how the `dial/README.md` figures are produced
  rather than remembered.
- `tools/fetch_datasets.py` downloads and extracts the public 9th DIMACS,
  DIMACS10/SuiteSparse OSM, and SNAP real-world road/web benchmarks into
  `build/datasets/` for `tools/probe_external.cpp` (never committed).
- `tools/package_release.py` verifies `.zenodo.json`, `CITATION.cff`, and the
  full/conference PDFs (`--check`) and generates ready-to-upload bundles for
  Zenodo, arXiv, and conferences under `build/dist/`.

The last two belong to `dial/`, which publishes its own table and its own
check count. `check_suite_count.py` needs a built `dial_suite` because the
count it checks exists only while the suite runs -- it is the one published
number here that cannot be re-derived from a file.

This list is what the CI `docs` and `matrix` steps run between them, and
keeping the two in step is the point: a gate missing from here is a gate a
contributor does not run.

`tools/check_build_commands.py` is there because two documented reproduction
commands did not link for months — they named the engines and not
`src/workspace.c`, so `dmmsy_ws_get` and `dmmsy_check_single` came back
undefined. Nothing built what the docs said to build.

On Linux:

```bash
tools/linux_matrix.sh
tools/run_sanitizers.sh     # if present; otherwise the gcc/clang legs of the matrix
```

`tools/run_matrix.ps1` is the one that matters most: it is what caught `dial/`
not linking on MSVC, which is the kind of defect no amount of reading finds.

## House rules

These are not style preferences. Each is here because the obvious alternative
fails.

**A measurement comes from a run, not from memory.** Every number in
`README.md`, `docs/PERFORMANCE.md`, `paper/bpath.tex` and
`results/benchmark_results.html` must be traceable to a log in `results/runs/`. If you
cannot produce the run, do not publish the number. The list has to include the
paper and the dashboard and not only the Markdown files: a figure nothing is
checking is the one that drifts.

Every published table — including the canonical 14-size sweep
(`results/benchmark_data.csv`) and the four-variant compile-time ablation
(`results/runs/probe_ablation_2026-12-17.txt`) — is machine-checked by
`tools/check_readme_numbers.py` against its retained log.

**Repeat before believing a small difference.** Machine noise routinely passes
15%. Run three times and take the median before claiming anything under about
20%, and re-measure after reverting to check whether the delta was yours at
all.

**Validate the clock before reporting a millisecond.** `dial_clock_selfcheck()`
runs first and aborts if the timer does not advance. The same discipline
applies to any timing you add.

**Check that a gate can fail.** After writing a checker, sabotage the thing it
checks and confirm it fails. A gate that cannot fail is indistinguishable from
one that passes.

**Do not suppress a checker to make it quiet.** If a static analyzer cannot see
why a bound holds, make the bound explicit — a guard, a `_Noreturn`, a
comment that names the invariant. If it is genuinely unprovable, say why in the
suppression. Silencing a whole check list is how coverage stops being coverage.

**Enumerate checks; do not glob them.** A `bugprone-*` glob runs to ~34
findings per file here, which gets disabled within a week.

**Fix the contract, not the symptom.** When a function promises something the
code does not do, either implement it or correct the promise. Do not leave a
caller reading a header that lies.

**Say what a number is not.** The section "What the speedup is not" states the
limits of the measurement — the complexity result is not demonstrated, the
factor is not flat, the figure is not above ~2.8×. A number published without
its limits is the one that gets misquoted. When a published figure has to be
corrected, the correction is a visible blockquote, not a silent edit.

## Naming and layout

- **The project and its engine are `bpath`.** The generalized API lives in
  `include/bpath.h` / `src/bpath.c`, the Dial/Radix composition engine in
  `src/bpath_dial.c`, the paper in `paper/bpath.tex`, and the benchmark columns
  are `bpath_ms` / `bpath_iqr`. **DMSSY** (and the legacy `dmmsy_` shared
  comparison harness types) refer to Duan, Mao, Mao, Shu, and Yin (STOC 2025).
  `tools/check_naming.py` enforces this boundary and rejects legacy pre-rename
  spellings anywhere in tracked files (except immutable git object citations).
- **LF everywhere.** `.gitattributes` pins `* text=auto eol=lf`. An editor
  that writes CRLF will not show up in the diff and git will silently
  normalise it away, so a Windows edit can flip a file's line endings
  without anyone noticing. If a commit says "CRLF will be replaced by LF",
  restore the file before committing — a Python `Path.write_text` round trip
  is the usual culprit.
- C99 for `src/` and `include/`. C11 for `dial/`, which is a separate
  deliverable with its own include root and its own target.
- `clang-format` config is checked in; the tree is conformant, so a format run
  should produce no diff. If it does, the config is the thing to discuss.
- Public APIs and their contracts live in `include/bpath.h` and
  `include/common.h`. Anything shared only
  between translation units goes in `src/dmmsy_internal.h` or
  `src/bpath_internal.h` and stays out of the public headers.

## Tests

Eight suites, all expected to pass before a commit lands:

| Suite | Lives in | Run with |
|---|---|---|
| Correctness + composition | `src/benchmark.c` | `dmmsy_bench --check` |
| Hardening (RNG, heap, corpus, reuse, property, workspace, status) | `tests/hardening.c` | `hardening` |
| Generalized non-SSSP `bpath` (dense, sparse, Voronoi, $k$-NN, targets) | `tests/test_bpath.c` | `test_bpath` |
| Seed-clause boundary regression | `tools/probe_seed_clause.c` | `probe_seed_clause` |
| Bucket queue | `dial/tests/test_dial.c` | `dial_suite` |
| Decomposition comparison | `tools/probe_duan7.c` | `probe_duan7` |
| Decomposition completeness | `tools/probe_duan7_complete.c` | `probe_duan7_complete` |
| Decomposition cap refusal | `tools/probe_cap.c` | `probe_cap` |

`ctest --preset check` runs all of them.

The two decomposition gates are the ones a change to `src/duan7.c` has to
answer for. `duan7_completeness` replays a fixed 120-trial set across all six
weight regimes against the true distances and enforces **`0` incomplete sets**
(`incomplete_u = 0`, `incomplete_base = 0`, `incomplete_seeds = 0`, established
in the December 2026 port resolution — see `docs/THEORY_AUDIT.md` §15); any
change that moves the count above zero fails the gate and must be answered for
explicitly. `duan7_cap_refusal` builds the library with
the level's iteration cap lowered far enough for a graph to hit it, and
checks that the engine refuses the short answer instead of returning it.

A bug fix wants a regression test that fails on the old code. If you cannot
write one, that is worth saying in the pull request rather than glossing over.

## Benchmarks

`dmmsy_bench` overwrites `results/benchmark_data.csv` on **every** invocation, including
partial ones — a `--quick` run after a full one truncates the dataset. Use
`tools/run_bench.py`, which archives each run under `build/runs/` and restores
the canonical dataset afterwards.

After changing anything on a hot path, run
`python tools/run_bench.py --core 1 --gate 0.15`. The gate fails the run when
any engine regresses more than 15% against the canonical dataset, so an
optimisation cannot silently pessimise another engine.

If you update the dataset, re-run `python tools/check_readme_numbers.py` and
`python tools/check_dashboard.py` - the README table and the dashboard's
captions are both derived from it, and CI will check that the three agree.
`python tools/check_build_commands.py` covers the reproduction commands in
this file and in the paper's table comments.

All five README visual assets under `assets/` (`banner.png`,
`how_it_works.png`, `chart_regimes.png`, `chart_scaling.png`, and
`chart_ratio.png`, where the last two are cropped individually out of a
headless render of `results/benchmark_results.html`) are regenerated from live datasets
and verified with:

```bash
python3 tools/render_assets.py
python3 tools/render_assets.py --check
```

The capture window is deliberately taller than the page and the crop selects
the two chart panels, dropping the summary strip and the rendered table (the
README carries that table as text). Those crop coordinates are a property of
the page layout: if `results/benchmark_results.html` gains or loses content, re-derive
them from the panel borders rather than reusing the numbers above.

## License

Dual-licensed: **GNU AGPL-3.0-only** (see `LICENSE`) or a commercial license (contact `danalec@gmail.com`).
