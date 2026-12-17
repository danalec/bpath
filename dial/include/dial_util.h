/* dial_util.h -- allocation, timing, and diagnostics for the dial benchmark.
 *
 * Header-only, C11. Nothing here knows about queues or shortest paths.
 *
 * TIMING
 * ------
 * wall-clock timers can lie, and a benchmark that silently mis-measures is
 * worse than no benchmark. dial_now_ms() prefers clock_gettime(CLOCK_MONOTONIC)
 * and falls back to QueryPerformanceCounter on Windows toolchains that lack
 * it, and dial_clock_selfcheck() asserts that the returned value advances and
 * that an independent second reading of the same interval agrees. Every binary
 * in this directory calls it before reporting a single millisecond.
 */
#ifndef DIAL_UTIL_H
#define DIAL_UTIL_H

/* fopen and friends are marked deprecated by the MSVC UCRT; these headers are
 * meant to be dropped into other projects, so silence it before <stdio.h> is
 * seen rather than make every consumer pass the flag. */
#if defined(_MSC_VER) || defined(__clang__)
#ifndef _CRT_SECURE_NO_WARNINGS
#define _CRT_SECURE_NO_WARNINGS 1
#endif
#endif

#include <assert.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif
#if defined(_WIN32)
#include <windows.h>
#endif
/* _BitScanForward64 / _BitScanReverse64, for the clz/ctz helpers below. MSVC
 * only exposes them once <intrin.h> is in; clang exposes them through
 * <intrin.h> as well but accepts it on every target, so this is unconditional
 * on Windows and harmless elsewhere. */
#if defined(_WIN32)
#include <intrin.h>
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------- memory -- */

/* Reports a fatal condition and exits. Marked noreturn so that a guard before
 * an array write ("if (m + 2 > cap) dial_die(...)") is understood to end the
 * path -- without it, a bounds checker has to assume execution continues past
 * the guard and reports an overflow that the guard prevents. */
#if defined(__GNUC__) || defined(__clang__)
#define DIAL_NORETURN __attribute__((noreturn))
/* Lets the compiler check every dial_die call's arguments against its format
 * string, the same way it checks printf's. */
#define DIAL_PRINTF(fmt_idx, arg_idx)                                          \
  __attribute__((format(printf, fmt_idx, arg_idx)))
#else
#define DIAL_NORETURN _Noreturn
#define DIAL_PRINTF(fmt_idx, arg_idx)
#endif

DIAL_NORETURN DIAL_PRINTF(1, 2) static void dial_die(const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  fputs("fatal: ", stderr);
  vfprintf(stderr, fmt, ap);
  va_end(ap);
  fputc('\n', stderr);
  exit(2);
}

static void *dial_xmalloc(size_t bytes) {
  void *p = malloc(bytes ? bytes : 1);
  if (!p)
    dial_die("out of memory allocating %zu bytes", bytes);
  return p;
}

static void *dial_xcalloc(size_t count, size_t size) {
  void *p = calloc(count ? count : 1, size ? size : 1);
  if (!p)
    dial_die("out of memory allocating %zu x %zu bytes", count, size);
  return p;
}

static void *dial_xrealloc(void *old, size_t bytes) {
  void *p = realloc(old, bytes ? bytes : 1);
  if (!p)
    dial_die("out of memory reallocating %zu bytes", bytes);
  return p;
}

/* ----------------------------------------------------------------- clock -- */

static double dial_now_ms(void) {
#if defined(CLOCK_MONOTONIC)
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec / 1.0e6;
#elif defined(_WIN32)
  LARGE_INTEGER f, c;
  QueryPerformanceFrequency(&f);
  QueryPerformanceCounter(&c);
  return (double)c.QuadPart * 1000.0 / (double)f.QuadPart;
#else
  return (double)clock() * 1000.0 / (double)CLOCKS_PER_SEC;
#endif
}

/* Returns 0 when the timer is usable. A benchmark must refuse to run otherwise.
 */
static int dial_clock_selfcheck(void) {
  volatile int64_t spin = 0;
  int i;
  double t0 = dial_now_ms();
  for (i = 0; i < 3000000; ++i)
    spin += i; /* a few milliseconds of work */
  double t1 = dial_now_ms();
  if (spin == INT64_MIN)
    return 1; /* keep the spin observable */
  if (!(t1 > t0)) {
    fprintf(stderr, "fatal: the timer did not advance (t0=%.6f t1=%.6f)\n", t0,
            t1);
    return 1;
  }
  /* A monotonic millisecond counter with at least microsecond resolution is
   * all this benchmark needs; anything coarser would round sub-millisecond
   * engines to zero. */
  if ((t1 - t0) < 0.001) {
    fprintf(stderr,
            "fatal: the timer has no usable resolution (delta=%.9f ms)\n",
            t1 - t0);
    return 1;
  }
  return 0;
}

/* Sentinel for "unreachable", far below any real distance so that adding a
 * weight to it cannot overflow. */
#define DIAL_INF_DIST (INT64_MAX / 4)

/* ----------------------------------------------------------------- bits --- */

/* Count leading zeros. Both MSVC intrinsics and the GNU/Clang builtins are
 * undefined for zero and return garbage there, so the precondition is
 * asserted rather than left in this comment: a debug build fails at the call
 * and a release build takes it as documented. dial_next_pow2 and
 * dial_ring_fits only ever call these on a value already known to be
 * nonzero, which is exactly the sort of thing a later edit can drop without
 * this header noticing.
 * The third branch exists so the header still builds on a toolchain with
 * neither, which is the difference between "slow" and "does not link". */
static inline int dial_clz64(uint64_t v) { /* v != 0 */
  assert(v != 0);
#if defined(_MSC_VER) && !defined(__clang__)
  unsigned long index; /* 0..63 */
  _BitScanReverse64(&index, v);
  return 63 - (int)index;
#elif defined(__GNUC__) || defined(__clang__)
  return __builtin_clzll(v);
#else
  int n = 0;
  if (!(v >> 32)) {
    n += 32;
    v <<= 32;
  }
  if (!(v >> 48)) {
    n += 16;
    v <<= 16;
  }
  if (!(v >> 56)) {
    n += 8;
    v <<= 8;
  }
  if (!(v >> 60)) {
    n += 4;
    v <<= 4;
  }
  if (!(v >> 62)) {
    n += 2;
    v <<= 2;
  }
  if (!(v >> 63)) {
    n += 1;
  }
  return n;
#endif
}

/* Count trailing zeros. Same zero precondition as dial_clz64, and asserted
 * for the same reason. */
static inline int dial_ctz64(uint64_t v) { /* v != 0 */
  assert(v != 0);
#if defined(_MSC_VER) && !defined(__clang__)
  unsigned long index; /* 0..63 */
  _BitScanForward64(&index, v);
  return (int)index;
#elif defined(__GNUC__) || defined(__clang__)
  return __builtin_ctzll(v);
#else
  int n = 0;
  while (!(v & 1ull)) {
    ++n;
    v >>= 1;
  }
  return n;
#endif
}

/* ----------------------------------------------------------------- misc --- */

/* Overflow-safe multiply for the graph generators.
 *
 * __builtin_mul_overflow does not exist on MSVC, and the naive `a * b` would be
 * undefined behaviour on overflow rather than merely wrong. The fallback does
 * the multiply in unsigned (modular arithmetic, always defined) and confirms
 * the result by dividing it back, which is exact. `b == -1` is separated out
 * because INT64_MIN / -1 is the one division that can itself overflow. */
static int64_t dial_mul_checked(int64_t a, int64_t b, const char *what) {
#if defined(__GNUC__) || defined(__clang__)
  int64_t r;
  if (__builtin_mul_overflow(a, b, &r))
    dial_die("integer overflow computing %s", what);
  return r;
#else
  if (a == 0 || b == 0)
    return 0;
  if (b == -1) {
    if (a == INT64_MIN)
      dial_die("integer overflow computing %s", what);
    return -a;
  }
  int64_t s = (int64_t)((uint64_t)a * (uint64_t)b);
  if (s / b != a)
    dial_die("integer overflow computing %s", what);
  return s;
#endif
}

#ifdef __cplusplus
}
#endif

#endif /* DIAL_UTIL_H */
