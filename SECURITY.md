# Security Policy

## Supported Versions

Only the current release series receives security and correctness fixes:

| Version | Supported |
|---|---|
| `0.1.x` (`main`) | Yes |

## Reporting a Vulnerability

Please **do not** open a public issue for unpatched security vulnerabilities, memory-safety bugs, or integer/bounds bypasses.

Instead, report privately via one of these channels:

1. **GitHub Security Advisories** (*Security* -> *Advisories* -> *Report a vulnerability* once hosted on GitHub).
2. **Email**: `danalec@gmail.com` with `[SECURITY] bpath:` in the subject line.

Reports receive an initial acknowledgment within **72 hours**, along with a status update and coordinated disclosure timeline after triage. Please include a minimal C/C++ reproducer or malformed CSR fixture when possible.

## Security Boundary & Caller Contract

- **Library code is offline and dependency-free**: the C99/C11 core (`src/`, `include/`, `dial/`) performs zero network I/O, spawns no subprocesses, and executes no dynamic code loading.
- **Untrusted CSR inputs**: Release builds treat CSR structural validity (`offset[0] == 0`, monotonic `offset`, `offset[n] == m`, vertices `< n`, finite non-negative arc weights) as a caller precondition for zero-scan performance. Always validate untrusted graphs with `dmmsy_graph_ok(&g)` before invoking any solver, and always check the returned `dmmsy_status` / `bpath_status`.
- **Static & dynamic hardening**: Every push and pull request runs `clang-tidy`, `clang --analyze`, `clang-format --dry-run --Werror`, self-checked AddressSanitizer + UndefinedBehaviorSanitizer suites (`tools/run_sanitizers.sh`), cross-architecture type sweeps (`tools/linux_matrix.sh`), and GitHub CodeQL (`c-cpp`, `python`).
- **Offline HTML reports**: `results/benchmark_results.html` and `results/benchmark_results_standalone.html` contain zero external scripts, stylesheets, images, or CDN links (`tools/check_dashboard.py` enforces self-containment).
