# dial/tools

## Overview
Python tooling for the standalone `dial/` subproject: single-file C11 amalgamation, header-vs-amalgamation CSV equivalence checking, `dial/results/` dataset integrity gates, `dial/README.md` number verification, test-suite check-count validation, and speedup summarization.

## Interface
- **`amalgamate.py`**: CLI (`--out`, default `<root>/build/dial_single.c`; `--root`, default `dial/`) concatenating `HEADERS` (`dial_util.h`, `dial_queue.h`, `dial_graph.h`, `dial_heaps.h`, `dial_dijkstra.h`) and `DRIVER` (`src/bench_dial.c`) via `strip_includes`, `strip_guards`, and `BANNER` `[dial/tools/amalgamate.py:HEADERS,DRIVER,BANNER,strip_includes,strip_guards,main]`.
- **`check_amalgamation.py`**: CLI taking `<headers.csv>` and `<single.csv>`; `load` strips `VOLATILE` (`{"time_ms", "setup_ms"}`) and `main` checks exact row-by-row parity `[dial/tools/check_amalgamation.py:VOLATILE,load,main]`.
- **`check_extra_csv.py`**: CLI taking optional CSV path (default `dial/results/bench_extra.csv`), validating `COLUMNS` and `NO_VECTOR` (`("skipped", "budget")`) rules per configuration `[dial/tools/check_extra_csv.py:CSV,COLUMNS,NO_VECTOR,main]`.
- **`check_readme_numbers.py`**: CLI validating `dial/results/bench.csv` via `rows`, `pick`, and `close` against pinned table metrics `[dial/tools/check_readme_numbers.py:CSV,rows,pick,close,main]`.
- **`check_suite_count.py`**: CLI taking `<dial_suite binary>`, running it and matching the reported check count against `QUOTERS` (`["README.md", "dial/README.md", "CHANGELOG.md"]`) `[dial/tools/check_suite_count.py:QUOTERS,main]`.
- **`summarize.py`**: CLI taking optional `<csv_path>` (default `"build/bench.csv"`) and `<only_n>` filter, comparing `bucket_bitmap` against `HEAPS` (`("binary_heap", "fourary_heap", "pairing_heap")`) `[dial/tools/summarize.py:HEAPS,main]`.

## Invariants
- **Amalgamation Order & Guard Stripping**: `HEADERS` order satisfies all forward declarations; `strip_includes` removes internal `dial_*` and banner-provided system includes, while `strip_guards` tracks `#if`/`#endif` depth so only top-level `DIAL_*_H` header guards are removed `[dial/tools/amalgamate.py:HEADERS,strip_includes,strip_guards]`.
- **Equivalence & Dataset Consistency**: `check_amalgamation.py` fails on empty CSVs, mismatched row counts, or any difference outside `VOLATILE`; `check_extra_csv.py` rejects missing columns, empty CSVs, `"unvalidated"` rows, configurations without `"ok"` rows, `"ok"` rows with non-integer/`< 1`/`> n`/`< n/2` reachability or cross-engine disagreement, and `NO_VECTOR` rows with `reachable != 0` `[dial/tools/check_amalgamation.py:main] [dial/tools/check_extra_csv.py:main]`.
- **Pinned Table & Check-Count Gates**: `check_readme_numbers.py` enforces 42 `time_ms` cells within `tol=0.02`, 6 exact `linear_dial` counts, 0 `empty_bucket_visits` for `bucket_bitmap` chains, 9 `adaptive:binary_heap_fallback` rows, 18 `skipped` rows, 0 `unvalidated` rows, and 52 distinct configurations; `check_suite_count.py` fails if the binary fails, `failures != 0`, or any file in `QUOTERS` lacks or disagrees on the reported check count `[dial/tools/check_readme_numbers.py:pick,close,main] [dial/tools/check_suite_count.py:main]`.
- **Summary Filtering**: `summarize.py` ignores `adaptive:*` rows and computes speedups only for configurations where `bucket_bitmap` and compared `HEAPS` rows have `status == "ok"` `[dial/tools/summarize.py:main]`.

## Side Effects
- **File Creation**: `amalgamate.py` creates parent directories and writes the LF-formatted amalgamated `.c` file to `--out` (default `dial/build/dial_single.c`) `[dial/tools/amalgamate.py:main]`.
- **Subprocess & Disk Reads**: `check_suite_count.py` executes the `<dial_suite>` binary and reads `README.md`, `dial/README.md`, and `CHANGELOG.md`; the remaining scripts read CSV inputs and write diagnostics/tables to `stdout`/`stderr` `[dial/tools/check_suite_count.py:main] [dial/tools/check_extra_csv.py:main] [dial/tools/check_readme_numbers.py:rows] [dial/tools/summarize.py:main]`.

## Verification
- Run: `python3 dial/tools/check_readme_numbers.py && python3 dial/tools/check_extra_csv.py`
- Run suite count gate (after building `dial_suite`): `python3 dial/tools/check_suite_count.py build/cmake-debug/dial_suite`
