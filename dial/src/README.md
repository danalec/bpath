# dial/src

## Overview
Benchmark driver (`bench_dial.c`) for the standalone Dial bucket queue and heap baselines in [../include/README.md](../include/README.md). Builds synthetic ER, grid, and chain sweeps plus optional DIMACS `"sp"` road networks, verifies exact distance agreement across engines, and writes CSV results (`bench.csv` and `bench_extra.csv`).

## Interface
- **Executable Entry Point**: `main(int argc, char **argv)` returns `0` on success, `1` on unknown flags or cross-engine distance mismatches, `2` if `dial_clock_selfcheck()` fails, `3` on DIMACS load failure, and `4` on insufficient reachability `[dial/src/bench_dial.c:main]`.
- **CLI Flags**: `--out PATH` (default `build/bench.csv`), `--extra PATH` (default `build/bench_extra.csv`), `--road PATH` (appends `FAM_ROAD`), `--max-n N`, `--ring-cap-bits B` (default `DIAL_MAX_RING_BITS`), `--linear-budget V` (default `200000000`), `--repeats N` (default `3` for `n <= 100000`), `--seed N` (default `20261012`), and `--help` `[dial/src/bench_dial.c:--out,--extra,--road,--max-n,--ring-cap-bits,--linear-budget,--repeats,--seed,--help]`.
- **Internal Dispatch & Config Types**: `weight_range` (`WR_SMALL` `[1, 100]`, `WR_MEDIUM` `[100, 10000]`, `WR_LARGE` `[1000000, 1001000]`), `family` (`FAM_ER`, `FAM_GRID`, `FAM_CHAIN`, `FAM_ROAD`), `config` table `g_configs[MAX_CONFIGS]`, and `g_engine_names` (`bucket_bitmap`, `linear_dial`, `binary_heap`, `fourary_heap`, `pairing_heap`, plus `adaptive:<engine>`) consuming `dial_dijkstra_*` from [../include/README.md](../include/README.md) `[dial/src/bench_dial.c:weight_range,family,config,g_engine_names]`.

## Invariants
- **Clock Self-Check Gate**: `dial_clock_selfcheck()` must return `0` before any configuration is constructed or CSV file is opened `[dial/src/bench_dial.c:main]`.
- **Configuration Capacity & Grid Geometry**: `add_config` bounds `g_config_count < MAX_CONFIGS` (256); `FAM_GRID` chooses `side` as the smallest integer `>= 1` with `side * (side + 1) > n` and dimensions `(side, n / side)`; synthetic generators seed with `g_seed + n * 131 + degree` `[dial/src/bench_dial.c:MAX_CONFIGS,build_configs,build_graph]`.
- **Timing Selection & Validation**: `run_best` keeps the completed non-aborted result (`!cur.aborted && cur.dist != NULL`) with minimum `time_ms` over `repeats` attempts; the first completed engine sets reference `ref` which must satisfy `reach * 2 >= g.n`, and every subsequent completed engine must match `ref.dist` via `dial_search_equal` or mark `status = "unvalidated"` and increment `g_mismatches` `[dial/src/bench_dial.c:run_best,run_config]`.
- **Pointer & Status Guards**: `run_config` checks `r.engine != NULL` before calling `strstr(r.engine, "skipped")` and defers setting `r.dist = NULL` until after `write_rows` computes `reachable`; `main` asserts non-NULL `g_csv` and `g_extra` via `dial_die` `[dial/src/bench_dial.c:run_config,main]`.

## Side Effects
- **CSV File Creation**: Opens/truncates `--out` and `--extra` paths in `"wb"` mode and writes benchmark rows `[dial/src/bench_dial.c:main]`.
- **Console Diagnostics & Exit**: Prints progress, configuration headers, diff diagnostics, and usage help to `stderr`; may terminate with `dial_die` (`exit(2)`), `exit(3)` (DIMACS failure), or `exit(4)` (low reachability) `[dial/src/bench_dial.c:main,build_graph,run_config]`.
- **Global & Memory State**: Mutates file-scope globals (`g_configs`, `g_config_count`, `g_mismatches`, CLI options) and allocates/frees temporary CSR graphs and `dial_search.dist` buffers `[dial/src/bench_dial.c:build_configs,build_graph,run_config]`.

## Verification
- Run: `gcc -std=c11 -O2 -Wall -Wextra -I dial/include dial/tests/test_dial.c -o build/test_dial && ./build/test_dial`
- Build & run driver (smoke check): `gcc -std=c11 -O3 -march=native -I dial/include dial/src/bench_dial.c -o build/bench_dial && ./build/bench_dial --max-n 10000 --out build/bench_smoke.csv --extra build/bench_smoke_extra.csv`
