// Benchmark driver and correctness/composition test suites (--check).

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif

#include "../include/common.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifdef _WIN32
#include <windows.h>
#endif

#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) ||             \
    defined(_M_IX86)
#if defined(_MSC_VER)
#include <intrin.h>
#else
#include <x86intrin.h>
#endif
#define COUNTER_RDTSC 1
#elif (defined(__aarch64__) || defined(_M_ARM64)) &&                           \
    (defined(__GNUC__) || defined(__clang__))
#define COUNTER_CNTVCT 1
#endif

static double g_counter_hz = 0.0;
static const char *g_counter_name = "none";

#if defined(COUNTER_RDTSC)
static inline uint64_t cycles_start(void) {
  _mm_lfence();
  return __rdtsc();
}
static inline uint64_t cycles_end(void) {
  unsigned int aux;
  uint64_t v = __rdtscp(&aux); // rdtscp waits for prior instructions to retire
  _mm_lfence();
  return v;
}
#elif defined(COUNTER_CNTVCT)
static inline uint64_t cycles_start(void) {
  uint64_t v;
  __asm__ volatile("isb" ::: "memory");
  __asm__ volatile("mrs %0, cntvct_el0" : "=r"(v));
  return v;
}
static inline uint64_t cycles_end(void) {
  uint64_t v;
  __asm__ volatile("mrs %0, cntvct_el0" : "=r"(v));
  __asm__ volatile("isb" ::: "memory");
  return v;
}
#else
static inline uint64_t clock_ns(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (uint64_t)ts.tv_sec * 1000000000ull + (uint64_t)ts.tv_nsec;
}
static inline uint64_t cycles_start(void) {
  return clock_ns();
}
static inline uint64_t cycles_end(void) {
  return clock_ns();
}
#endif

static double qpc_sec(void) {
#ifdef _WIN32
  LARGE_INTEGER freq, counter;
  QueryPerformanceFrequency(&freq);
  QueryPerformanceCounter(&counter);
  return (double)counter.QuadPart / (double)freq.QuadPart;
#else
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
#endif
}

// Sleep, portably. Sleep() is a Win32 symbol; nanosleep is POSIX .
static void sleep_ms(unsigned ms) {
#ifdef _WIN32
  Sleep(ms);
#else
  struct timespec req;
  req.tv_sec = (time_t)(ms / 1000u);
  req.tv_nsec = (long)(ms % 1000u) * 1000000L;
  while (nanosleep(&req, &req) == -1) {
    // resume with the remaining interval; a signal must not shorten the sleep
  }
#endif
}

static int calibrate_counter(void) {
#if defined(COUNTER_RDTSC) || defined(COUNTER_CNTVCT)
  g_counter_name = "rdtsc";
#ifdef COUNTER_RDTSC
  g_counter_name = "rdtsc";
#else
  g_counter_name = "cntvct_el0";
#endif
  uint64_t c0 = cycles_start();
  double t0 = qpc_sec();
  sleep_ms(200);
  uint64_t c1 = cycles_end();
  double t1 = qpc_sec();
  double dt = t1 - t0;
  if (dt > 0.01) {
    g_counter_hz = (double)(c1 - c0) / dt;
    return 1;
  }
  fprintf(stderr,
          "counter calibration failed: %.4f s elapsed over a 200 ms sleep.\n"
          "The wall clock is not advancing; refusing to report timings.\n",
          dt);
  return 0;
#else
  // The fallback counter is already in nanoseconds.
  g_counter_name = "clock_monotonic";
  g_counter_hz = 1e9;
  return 1;
#endif
}

static inline double cycles_to_ms(uint64_t cycles) {
  return (double)cycles / g_counter_hz * 1000.0;
}

enum { ALG_DIJKSTRA, ALG_OPT, ALG_RES, ALG_DIAL, NUM_ALGS };
static const char *ALG_NAMES[NUM_ALGS] = {"Dijkstra", "DMSSY Opt", "DMSSY Res",
                                          "bpath"};

typedef dmmsy_status (*alg_fn)(const CSRGraph *, node_t, weight_t *, node_t *);
static const alg_fn ALG_FNS[NUM_ALGS] = {dijkstra_ref, ssp_duan,
                                         ssp_duan_research, ssp_bpath};

static int run_alg(int alg, const CSRGraph *g, node_t src, weight_t *d,
                   node_t *pr) {
  dmmsy_status st = ALG_FNS[alg](g, src, d, pr);
  if (st != DMMSY_OK) {
    fprintf(stderr, "%s failed: %s (status %d)\n", ALG_NAMES[alg],
            dmmsy_status_str(st), (int)st);
    return -1;
  }
  return 0;
}

static void prefault(void *p, size_t bytes) {
  volatile unsigned char *c = (volatile unsigned char *)p;
  for (size_t i = 0; i < bytes; i += 4096)
    c[i] = 0;
}

static void prefault_read(const void *p, size_t bytes) {
  const volatile unsigned char *c = (const volatile unsigned char *)p;
  unsigned char acc = 0;
  for (size_t i = 0; i < bytes; i += 4096)
    acc ^= c[i];
  (void)acc;
}

static unsigned char *g_flush_buf = NULL;
static size_t g_flush_bytes = 0;

static void flush_cache_init(void) {
  size_t tries[] = {256u << 20, 96u << 20, 32u << 20};
  for (size_t i = 0; i < 3; i++) {
    g_flush_buf = (unsigned char *)xmalloc(tries[i]);
    if (g_flush_buf) {
      g_flush_bytes = tries[i];
      prefault(g_flush_buf, g_flush_bytes);
      return;
    }
  }
  g_flush_bytes = 0;
}

static void flush_cache(void) {
  if (g_flush_buf)
    memset(g_flush_buf, 0, g_flush_bytes);
}

static uint32_t xorshift32(uint32_t *s) {
  uint32_t x = *s;
  x ^= x << 13;
  x ^= x >> 17;
  x ^= x << 5;
  *s = x;
  return x;
}

static void shuffle4(int *a, uint32_t *seed) {
  for (int i = 3; i > 0; i--) {
    int j = (int)(xorshift32(seed) % (uint32_t)(i + 1));
    int t = a[i];
    a[i] = a[j];
    a[j] = t;
  }
}

static int cmp_u64(const void *a, const void *b) {
  uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
  return (x > y) - (x < y);
}

typedef struct {
  uint64_t median, p25, p75;
} Stats;

static Stats stats_of(uint64_t *samples, int n) {
  qsort(samples, (size_t)n, sizeof(uint64_t), cmp_u64);
  Stats s;
  s.median = samples[n / 2];
  s.p25 = samples[n / 4];
  s.p75 = samples[(3 * n) / 4];
  return s;
}

static bool arrays_approx_equal(const weight_t *a, const weight_t *b,
                                node_t n) {
  for (node_t i = 0; i < n; i++) {
    if (a[i] == WEIGHT_MAX && b[i] == WEIGHT_MAX)
      continue;
    if (a[i] == WEIGHT_MAX || b[i] == WEIGHT_MAX)
      return false;
    if (fabs(a[i] - b[i]) > 1e-6)
      return false;
  }
  return true;
}

static bool preds_are_optimal(const CSRGraph *g, const node_t *pr,
                              const weight_t *d, node_t n, const node_t *roots,
                              node_t len_roots, node_t *why_v,
                              const char **why) {
#ifdef BPATH_WEIGHT_FLOAT
  const double rel = 1e-6;
#else
  const double rel = 1e-12;
#endif
  for (node_t v = 0; v < n; v++) {
    node_t u = pr[v];
    if (u == NODE_MAX) {
      if (d[v] == WEIGHT_MAX)
        continue; // never reached, so no arc to claim
      bool is_root = false;
      for (node_t i = 0; i < len_roots; i++)
        if (roots[i] == v) {
          is_root = true;
          break;
        }
      if (!is_root) {
        *why_v = v;
        *why = "reached but has no predecessor, and is not a source or seed";
        return false;
      }
      continue;
    }
    if (u >= n) {
      *why_v = v;
      *why = "predecessor is outside the graph";
      return false;
    }
    if (d[u] == WEIGHT_MAX) {
      *why_v = v;
      *why = "predecessor is itself unreachable";
      return false;
    }
    bool arc_exists = false;
    bool arc_optimal = false;
    for (node_t i = g->offset[u]; i < g->offset[u + 1]; i++) {
      if (g->edges[i].v != v)
        continue;
      arc_exists = true;
      if (fabs((double)((d[u] + g->edges[i].w) - d[v])) <=
          rel * (1.0 + fabs((double)d[v])))
        arc_optimal = true;
    }
    if (!arc_exists) {
      *why_v = v;
      *why = "no arc from the predecessor into this vertex";
      return false;
    }
    if (!arc_optimal) {
      *why_v = v;
      *why = "every arc from the predecessor into this vertex overshoots d[v]";
      return false;
    }
  }
  return true;
}

static bool preds_terminate(const node_t *pr, const weight_t *d, node_t n,
                            node_t *why_v) {
  for (node_t v = 0; v < n; v++) {
    if (d[v] == WEIGHT_MAX)
      continue;
    node_t cur = v;
    node_t steps = 0;
    while (pr[cur] != NODE_MAX && steps <= n) {
      node_t nx = pr[cur];
      if (nx >= n) {
        *why_v = v;
        return false; // predecessor outside the graph
      }
      cur = nx;
      steps++;
    }
    if (pr[cur] != NODE_MAX) {
      *why_v = v; // n steps and no root: a cycle
      return false;
    }
  }
  return true;
}

static CSRGraph tie_graph(void) {
  enum { NN = 9 };
  static const node_t off[NN + 1] = {0, 2, 3, 4, 6, 7, 8, 9, 10, 11};
  static const Edge ed[11] = {{1, 0.0}, {2, 0.0}, {3, 1.0}, {3, 1.0},
                              {4, 0.0}, {5, 0.0}, {6, 2.0}, {6, 2.0},
                              {7, 0.0}, {8, 0.0}, {7, 0.0}};
  CSRGraph g;
  g.n = NN;
  g.m = 11;
  g.offset = (node_t *)xmalloc(sizeof(node_t) * (NN + 1));
  g.edges = (Edge *)xmalloc(sizeof(Edge) * 11);
  memcpy(g.offset, off, sizeof(off));
  memcpy(g.edges, ed, sizeof(ed));
  g.mean_weight = 6.0 / 11.0;
  return g;
}

static CSRGraph chain_graph(node_t n, weight_t w) {
  CSRGraph g;
  g.n = n;
  g.m = n - 1;
  g.offset = (node_t *)xmalloc(sizeof(node_t) * (n + 1));
  g.edges = (Edge *)xmalloc(sizeof(Edge) * (n - 1));
  for (node_t i = 0; i < n; i++)
    g.offset[i] = i;
  g.offset[n] = n - 1;
  for (node_t i = 0; i + 1 < n; i++) {
    g.edges[i].v = i + 1;
    g.edges[i].w = w;
  }
  g.mean_weight = w;
  return g;
}

static void verify_on(CSRGraph *g, node_t src, weight_t *d, weight_t *d_ref,
                      node_t *pr, node_t *pr_ref, bool check_preds) {
  for (node_t i = 0; i < g->n; i++) {
    d_ref[i] = NAN;
    pr_ref[i] = NODE_MAX - 1;
  }
  if (run_alg(ALG_DIJKSTRA, g, src, d_ref, pr_ref) != 0)
    exit(1);
  for (int a = 1; a < NUM_ALGS; a++) {
    for (node_t i = 0; i < g->n; i++) {
      d[i] = NAN;
      pr[i] = NODE_MAX - 1;
    }
    if (run_alg(a, g, src, d, pr) != 0)
      exit(1);
    if (!arrays_approx_equal(d_ref, d, g->n)) {
      printf("CORRECTNESS FAILURE: %s disagrees with Dijkstra on distances "
             "(n=%llu, m=%llu)\n",
             ALG_NAMES[a], NODE_U(g->n), NODE_U(g->m));
      exit(1);
    }
    node_t walk_v = 0;
    if (!preds_terminate(pr, d, g->n, &walk_v) ||
        !preds_terminate(pr_ref, d_ref, g->n, &walk_v)) {
      printf("CORRECTNESS FAILURE: a predecessor chain from %llu does not "
             "reach a root within %llu steps (n=%llu, m=%llu)\n",
             NODE_U(walk_v), NODE_U(g->n), NODE_U(g->n), NODE_U(g->m));
      exit(1);
    }
    if (check_preds) {
      node_t why_v = 0;
      const char *why = NULL;
      if (!preds_are_optimal(g, pr_ref, d_ref, g->n, &src, 1, &why_v, &why)) {
        printf("CORRECTNESS FAILURE: the Dijkstra reference itself has a "
               "non-optimal predecessor at %llu (%s)\n",
               NODE_U(why_v), why);
        exit(1);
      }
      if (!preds_are_optimal(g, pr, d, g->n, &src, 1, &why_v, &why)) {
        printf("CORRECTNESS FAILURE: %s recorded a non-optimal predecessor at "
               "%llu: pr=%llu d=%g, %s (n=%llu, m=%llu)\n",
               ALG_NAMES[a], NODE_U(why_v), NODE_U((node_t)pr[why_v]),
               (double)d[why_v], why, NODE_U(g->n), NODE_U(g->m));
        exit(1);
      }
    }
  }

  for (node_t i = 0; i < g->n; i++) {
    d[i] = NAN;
    pr[i] = NODE_MAX - 1;
  }
  if (ssp_dmssy(g, src, d, pr) != DMMSY_OK) {
    printf("CORRECTNESS FAILURE: ssp_dmssy returned a status "
           "(n=%llu, m=%llu)\n",
           NODE_U(g->n), NODE_U(g->m));
    exit(1);
  }
  if (!arrays_approx_equal(d_ref, d, g->n)) {
    printf("CORRECTNESS FAILURE: ssp_dmssy disagrees with Dijkstra on "
           "distances (n=%llu, m=%llu)\n",
           NODE_U(g->n), NODE_U(g->m));
    exit(1);
  }
  {
    node_t walk_v = 0;
    if (!preds_terminate(pr, d, g->n, &walk_v)) {
      printf("CORRECTNESS FAILURE: ssp_dmssy left a predecessor chain from "
             "%llu without a root (n=%llu, m=%llu)\n",
             NODE_U(walk_v), NODE_U(g->n), NODE_U(g->m));
      exit(1);
    }
  }
}

static void multi_ref(CSRGraph *g, const node_t *src, const weight_t *seed_d,
                      node_t len_src, weight_t B, weight_t *d, node_t *pr) {
  const bool bounded = (B > 0.0);
  for (node_t i = 0; i < g->n; i++) {
    d[i] = WEIGHT_MAX;
    pr[i] = NODE_MAX;
  }
  for (node_t i = 0; i < len_src; i++)
    if (seed_d[i] != WEIGHT_MAX)
      d[src[i]] = seed_d[i];

  for (bool changed = true; changed;) {
    changed = false;
    for (node_t u = 0; u < g->n; u++) {
      if (d[u] == WEIGHT_MAX)
        continue;
      for (node_t i = g->offset[u]; i < g->offset[u + 1]; i++) {
        node_t v = g->edges[i].v;
        weight_t nd = d[u] + g->edges[i].w;
        if (nd < d[v] && (!bounded || nd <= B)) {
          d[v] = nd;
          pr[v] = u;
          changed = true;
        }
      }
    }
  }
}

static void verify_multi_on(CSRGraph *g, const node_t *src,
                            const weight_t *seed_d, node_t len_src, weight_t B,
                            weight_t *d, weight_t *d_ref, node_t *pr,
                            node_t *pr_ref, bool check_preds,
                            const char *what) {
  multi_ref(g, src, seed_d, len_src, B, d_ref, pr_ref);
  for (node_t i = 0; i < g->n; i++) {
    d[i] = NAN;
    pr[i] = NODE_MAX - 1;
  }
  dmmsy_status st = bmsp_bpath(g, src, seed_d, len_src, B, d, pr);
  if (st != DMMSY_OK) {
    printf("COMPOSITION FAILURE: %s: bmsp_bpath returned %d (%s)\n", what,
           (int)st, dmmsy_status_str(st));
    exit(1);
  }
  if (!arrays_approx_equal(d_ref, d, g->n)) {
    for (node_t i = 0; i < g->n; i++) {
      if (d[i] == WEIGHT_MAX && d_ref[i] == WEIGHT_MAX)
        continue;
      if (d[i] == WEIGHT_MAX || d_ref[i] == WEIGHT_MAX ||
          fabs(d[i] - d_ref[i]) > 1e-6) {
        printf("COMPOSITION FAILURE: %s: d[%llu] = %g, reference %g "
               "(n=%llu, m=%llu, seeds=%llu, B=%g)\n",
               what, NODE_U(i), d[i], d_ref[i], NODE_U(g->n), NODE_U(g->m),
               NODE_U(len_src), (double)B);
        break;
      }
    }
    exit(1);
  }
  // The forest must terminate even where optimality cannot be checked.
  node_t walk_v = 0;
  if (!preds_terminate(pr, d, g->n, &walk_v) ||
      !preds_terminate(pr_ref, d_ref, g->n, &walk_v)) {
    printf(
        "COMPOSITION FAILURE: %s: a predecessor chain from %llu does not "
        "reach a root within %llu steps (n=%llu, m=%llu, seeds=%llu, B=%g)\n",
        what, NODE_U(walk_v), NODE_U(g->n), NODE_U(g->n), NODE_U(g->m),
        NODE_U(len_src), (double)B);
    exit(1);
  }
  if (check_preds) {
    node_t why_v = 0;
    const char *why = NULL;
    if (!preds_are_optimal(g, pr_ref, d_ref, g->n, src, len_src, &why_v,
                           &why)) {
      printf("COMPOSITION FAILURE: %s: the reference itself has a non-optimal "
             "predecessor at %llu (%s)\n",
             what, NODE_U(why_v), why);
      exit(1);
    }
    if (!preds_are_optimal(g, pr, d, g->n, src, len_src, &why_v, &why)) {
      printf("COMPOSITION FAILURE: %s: non-optimal predecessor at %llu: "
             "pr=%llu d=%g, %s (n=%llu, m=%llu, seeds=%llu, B=%g)\n",
             what, NODE_U(why_v), NODE_U((node_t)pr[why_v]), (double)d[why_v],
             why, NODE_U(g->n), NODE_U(g->m), NODE_U(len_src), (double)B);
      exit(1);
    }
  }

  for (node_t i = 0; i < g->n; i++) {
    d[i] = NAN;
    pr[i] = NODE_MAX - 1;
  }
  {
    dmmsy_status st_bound = bmsp_dmssy(g, src, seed_d, len_src, B, d, pr);
    if (st_bound != DMMSY_OK) {
      printf("COMPOSITION FAILURE: %s: bmsp_dmssy returned %d (%s)\n", what,
             (int)st_bound, dmmsy_status_str(st_bound));
      exit(1);
    }
    if (!arrays_approx_equal(d_ref, d, g->n)) {
      for (node_t i = 0; i < g->n; i++) {
        if (d[i] == WEIGHT_MAX && d_ref[i] == WEIGHT_MAX)
          continue;
        if (d[i] == WEIGHT_MAX || d_ref[i] == WEIGHT_MAX ||
            fabs(d[i] - d_ref[i]) > 1e-6) {
          printf("COMPOSITION FAILURE: %s: bmsp_dmssy d[%llu] = %g, "
                 "reference %g (n=%llu, m=%llu, seeds=%llu, B=%g)\n",
                 what, NODE_U(i), d[i], d_ref[i], NODE_U(g->n), NODE_U(g->m),
                 NODE_U(len_src), (double)B);
          break;
        }
      }
      exit(1);
    }
    walk_v = 0;
    if (!preds_terminate(pr, d, g->n, &walk_v)) {
      printf("COMPOSITION FAILURE: %s: bmsp_dmssy left a predecessor chain "
             "from %llu without a root (n=%llu, m=%llu)\n",
             what, NODE_U(walk_v), NODE_U(g->n), NODE_U(g->m));
      exit(1);
    }
  }
}

#define WARMUP_ROUNDS 2
#define SAMPLE_ROUNDS 15

static int g_quick = 0;
static int g_warm = 0;
static int g_big = 0;
static int g_check = 0;

static void report_search_coverage(const CSRGraph *g, node_t src,
                                   const weight_t *d_ref) {
  node_t reach = 0;
  for (node_t i = 0; i < g->n; i++)
    if (d_ref[i] != WEIGHT_MAX)
      reach++;
  printf("  graph n=%llu m=%llu: source %llu reaches %llu (%.1f%%)\n",
         NODE_U(g->n), NODE_U(g->m), NODE_U(src), NODE_U(reach),
         100.0 * (double)reach / (double)g->n);
  if ((uint64_t)reach * 2u >= (uint64_t)g->n)
    return;
  fprintf(stderr,
          "BENCHMARK FAILURE: at n=%llu m=%llu the search from vertex %llu "
          "reached %llu of %llu vertices, so the row would time an empty "
          "graph; the dataset it writes would be meaningless\n",
          NODE_U(g->n), NODE_U(g->m), NODE_U(src), NODE_U(reach), NODE_U(g->n));
  exit(1);
}

int main(int argc, char **argv) {
  srand(1234);
  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--quick") == 0)
      g_quick = 1;
    else if (strcmp(argv[i], "--warm") == 0)
      g_warm = 1;
    else if (strcmp(argv[i], "--big") == 0)
      g_big = 1;
    else if (strcmp(argv[i], "--check") == 0)
      g_check = 1;
  }

  printf("bpath Benchmark v6.0 (RDTSC, shuffled, median+IQR)\n");

#ifdef _WIN32
  SetPriorityClass(GetCurrentProcess(), HIGH_PRIORITY_CLASS);
  SetThreadAffinityMask(GetCurrentThread(), 1);
#endif
  if (!calibrate_counter())
    return 2;
  flush_cache_init();
  printf("Counter: %s | %.3f GHz | flush buffer: %zu MB\n", g_counter_name,
         g_counter_hz / 1e9, g_flush_bytes >> 20);

  node_t test_cases[][2] = {
      {1000, 5000},      {5000, 25000},     {10000, 50000},
      {25000, 125000},   {50000, 250000},   {75000, 375000},
      {100000, 500000},  {150000, 750000},  {200000, 1000000},
      {250000, 1250000}, {350000, 1750000}, {500000, 2500000},
      {750000, 3750000}, {1000000, 5000000}};
  int num_tests = (int)(sizeof(test_cases) / sizeof(test_cases[0]));
  int test_first = 0;
  int sample_rounds = (g_quick || g_big) ? 7 : SAMPLE_ROUNDS;
  if (g_big)
    test_first = num_tests - 3; // --big exercises only the largest sizes
  if (g_quick)
    num_tests -= 4; // --quick drops the four smallest

  // ---- small correctness suite (fixed graphs) ----
  printf("Correctness: diamond + ties + random(1000) + long chain + huge "
         "weights... ");
  {
    CSRGraph g;
    g.n = 4;
    g.m = 4;
    g.offset = (node_t *)xmalloc(sizeof(node_t) * 5);
    g.offset[0] = 0;
    g.offset[1] = 2;
    g.offset[2] = 3;
    g.offset[3] = 4;
    g.offset[4] = 4;
    g.edges = (Edge *)xmalloc(sizeof(Edge) * 4);
    g.edges[0] = (Edge){1, 2.0};
    g.edges[1] = (Edge){2, 3.0};
    g.edges[2] = (Edge){3, 1.0};
    g.edges[3] = (Edge){3, 1.0};
    g.mean_weight = 7.0 / 4.0;
    weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * 4);
    weight_t *dr = (weight_t *)xmalloc(sizeof(weight_t) * 4);
    node_t *pr = (node_t *)xmalloc(sizeof(node_t) * 4);
    node_t *prr = (node_t *)xmalloc(sizeof(node_t) * 4);
    verify_on(&g, 0, d, dr, pr, prr, true);
    free_graph(&g);
    free(d);
    free(dr);
    free(pr);
    free(prr);

    CSRGraph tg = tie_graph();
    d = (weight_t *)xmalloc(sizeof(weight_t) * tg.n);
    dr = (weight_t *)xmalloc(sizeof(weight_t) * tg.n);
    pr = (node_t *)xmalloc(sizeof(node_t) * tg.n);
    prr = (node_t *)xmalloc(sizeof(node_t) * tg.n);
    verify_on(&tg, 0, d, dr, pr, prr, false);
    free_graph(&tg);
    free(d);
    free(dr);
    free(pr);
    free(prr);

    CSRGraph rg = random_graph(1000, 5000, 100.0);
    d = (weight_t *)xmalloc(sizeof(weight_t) * rg.n);
    dr = (weight_t *)xmalloc(sizeof(weight_t) * rg.n);
    pr = (node_t *)xmalloc(sizeof(node_t) * rg.n);
    prr = (node_t *)xmalloc(sizeof(node_t) * rg.n);
    verify_on(&rg, 0, d, dr, pr, prr, true);
    free_graph(&rg);
    free(d);
    free(dr);
    free(pr);
    free(prr);

    CSRGraph cg = chain_graph(4000, 100.0);
    d = (weight_t *)xmalloc(sizeof(weight_t) * cg.n);
    dr = (weight_t *)xmalloc(sizeof(weight_t) * cg.n);
    pr = (node_t *)xmalloc(sizeof(node_t) * cg.n);
    prr = (node_t *)xmalloc(sizeof(node_t) * cg.n);
    verify_on(&cg, 0, d, dr, pr, prr, true);
    if (fabs(dr[cg.n - 1] - 399900.0) > 1e-6) {
      printf("CORRECTNESS FAILURE: chain harness is wrong\n");
      exit(1);
    }
    free_graph(&cg);
    free(d);
    free(dr);
    free(pr);
    free(prr);

    CSRGraph hg = chain_graph(3000, 2000000.0);
    d = (weight_t *)xmalloc(sizeof(weight_t) * hg.n);
    dr = (weight_t *)xmalloc(sizeof(weight_t) * hg.n);
    pr = (node_t *)xmalloc(sizeof(node_t) * hg.n);
    prr = (node_t *)xmalloc(sizeof(node_t) * hg.n);
    verify_on(&hg, 0, d, dr, pr, prr, true);
    free_graph(&hg);
    free(d);
    free(dr);
    free(pr);
    free(prr);
  }
  printf("PASSED\n\n");

  printf("Composition: pivot branch + recursion + bounded multi-seed "
         "Phase... ");
  {
    enum { COMP_MAX_N = 3000 };
    weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * COMP_MAX_N);
    weight_t *dr = (weight_t *)xmalloc(sizeof(weight_t) * COMP_MAX_N);
    node_t *pr = (node_t *)xmalloc(sizeof(node_t) * COMP_MAX_N);
    node_t *prr = (node_t *)xmalloc(sizeof(node_t) * COMP_MAX_N);
    bpath_composition_reset();
    bpath_set_phase_placement(DMMSY_PHASE_LEAVES_AND_ROOT);
    bpath_set_recursion(DMMSY_RECURSION_ALWAYS);

    {
      CSRGraph g = random_graph(1000, 5000, 100.0);
      node_t s[12];
      weight_t sd[12];
      for (node_t i = 0; i < 12; i++) {
        s[i] = i * 83;
        sd[i] = 0.0;
      }
      bpath_set_recursion(DMMSY_RECURSION_AUTO);
      bpath_composition_reset();
      verify_multi_on(&g, s, sd, 12, 0.0, d, dr, pr, prr, true,
                      "auto-collapse multi-source");
      {
        CompositionStats cs0;
        bpath_composition_stats(&cs0);
        if (cs0.max_depth != 1) {
          printf("COMPOSITION FAILURE: the regime test did not collapse: "
                 "depth %llu\n",
                 (unsigned long long)cs0.max_depth);
          exit(1);
        }
      }
      bpath_set_recursion(DMMSY_RECURSION_ALWAYS);
      bpath_composition_reset();
      free_graph(&g);
    }

    {
      CSRGraph g = chain_graph(100, 1.0);
      node_t s[5] = {0, 20, 40, 60, 80};
      weight_t sd[5] = {0, 0, 0, 0, 0};
      verify_multi_on(&g, s, sd, 5, 0.0, d, dr, pr, prr, false,
                      "chain multi-source unbounded");
      free_graph(&g);
    }

    {
      CSRGraph g = chain_graph(100, 1.0);
      node_t s[5] = {0, 20, 40, 60, 80};
      weight_t sd[5] = {0, 0, 0, 0, 0};
      verify_multi_on(&g, s, sd, 5, 15.0, d, dr, pr, prr, false,
                      "chain multi-source B=15");
      free_graph(&g);
    }

    {
      CSRGraph g = chain_graph(100, 1.0);
      node_t s[3] = {0, 50, 99};
      weight_t sd[3] = {0, 0, 0};
      verify_multi_on(&g, s, sd, 3, 25.0, d, dr, pr, prr, false,
                      "chain three seeds B=25");
      free_graph(&g);
    }

    {
      CSRGraph g = random_graph(400, 2000, 10.0);
      node_t s[6];
      weight_t sd_a[6] = {0.0, 1e3, 7e3, 5e4, 3e5, 2e6};
      for (int i = 0; i < 6; i++) {
        s[i] = (node_t)rand() % g.n;
        for (int j = 0; j < i; j++)
          if (s[j] == s[i]) {
            i--;
            break;
          }
      }
      verify_multi_on(&g, s, sd_a, 6, 0.0, d, dr, pr, prr, true,
                      "label spread unbounded");
      weight_t sd_b[6] = {0.0, 1e3, WEIGHT_MAX, 5e4, 3e5, 2e6};
      verify_multi_on(&g, s, sd_b, 6, 1e5, d, dr, pr, prr, true,
                      "label spread B=1e5");
      free_graph(&g);
    }

    {
      CSRGraph g;
      g.n = 5;
      g.m = 4;
      g.offset = (node_t *)xmalloc(sizeof(node_t) * 6);
      g.edges = (Edge *)xmalloc(sizeof(Edge) * 4);
      node_t off[6] = {0, 1, 2, 3, 4, 4};
      memcpy(g.offset, off, sizeof(off));
      g.edges[0] = (Edge){1, 1.0};
      g.edges[1] = (Edge){2, 0.0};
      g.edges[2] = (Edge){3, 0.0};
      g.edges[3] = (Edge){4, 1.0};
      g.mean_weight = 0.5;
      node_t s[1] = {0};
      weight_t sd[1] = {0.0};
      verify_multi_on(&g, s, sd, 1, 1.0, d, dr, pr, prr, false,
                      "zero-weight budget boundary");
      if (fabs(d[1] - 1.0) > 1e-9 || fabs(d[2] - 1.0) > 1e-9 ||
          fabs(d[3] - 1.0) > 1e-9 || d[4] != WEIGHT_MAX) {
        printf("COMPOSITION FAILURE: boundary expectations wrong\n");
        exit(1);
      }
      free_graph(&g);
    }

    {
      CSRGraph tg = tie_graph();
      node_t s[3] = {0, 3, 7};
      weight_t sd[3] = {0.0, 1.0, 0.0};
      verify_multi_on(&tg, s, sd, 3, 0.0, d, dr, pr, prr, false,
                      "ties + zero-cycle multi-source");
      verify_multi_on(&tg, s, sd, 3, 2.0, d, dr, pr, prr, false,
                      "ties + zero-cycle B=2");
      free_graph(&tg);
    }

    {
      CSRGraph g = chain_graph(3000, 2000000.0);
      node_t s[6] = {0, 500, 1000, 1500, 2000, 2500};
      weight_t sd[6] = {0, 0, 0, 0, 0, 0};
      verify_multi_on(&g, s, sd, 6, 0.0, d, dr, pr, prr, true,
                      "huge weights unbounded (heap hand-off)");
      verify_multi_on(&g, s, sd, 6, 5000000.0, d, dr, pr, prr, true,
                      "huge weights B=5e6 (heap hand-off)");
      free_graph(&g);
    }

    {
      const node_t sizes[3] = {250, 1000, 3000};
      const weight_t maxws[3] = {1.0, 100.0, 12345.0};
      const weight_t budgets[4] = {0.0, 10.0, 1000.0, 1e9};
      for (int t = 0; t < 16; t++) {
        node_t n = sizes[t % 3];
        CSRGraph g = random_graph(n, 5 * n, maxws[(t / 3) % 3]);
        Params p = get_params(n);
        node_t len = (t & 1) ? p.k + 1 : 3 * p.k;
        if (len > 32)
          len = 32;
        node_t s[32];
        weight_t sd[32];
        for (node_t i = 0; i < len; i++) {
          s[i] = (node_t)rand() % n;
          for (node_t j = 0; j < i; j++)
            if (s[j] == s[i]) {
              i--;
              break;
            }
          sd[i] = ((t % 4) == 3) ? WEIGHT_MAX
                                 : ((t % 2) ? (weight_t)(rand() % 10000) : 0.0);
        }
        verify_multi_on(&g, s, sd, len, budgets[t % 4], d, dr, pr, prr, true,
                        "randomised multi-source");
        free_graph(&g);
      }
    }

    {
      CSRGraph g = random_graph(2000, 10000, 100.0);
      node_t s[256];
      weight_t sd[256];
      for (int i = 0; i < 256; i++) {
        s[i] = (node_t)rand() % g.n;
        for (int j = 0; j < i; j++)
          if (s[j] == s[i]) {
            i--;
            break;
          }
        sd[i] = (i % 3 == 0) ? 0.0 : (weight_t)(rand() % 500);
      }
      CompositionStats before;
      bpath_composition_stats(&before);
      verify_multi_on(&g, s, sd, 256, 0.0, d, dr, pr, prr, true,
                      "deep recursion unbounded");
      verify_multi_on(&g, s, sd, 256, 1000.0, d, dr, pr, prr, true,
                      "deep recursion B=1000");
      CompositionStats csd;
      bpath_composition_stats(&csd);
      uint64_t depth = csd.max_depth; // max_depth is a high-water mark
      uint64_t piv_branches = csd.pivot_branches - before.pivot_branches;
      uint64_t skips = csd.recursion_skips - before.recursion_skips;
      if (depth < 3 || skips == piv_branches) {
        printf("COMPOSITION FAILURE: the sampler never recursed past depth 1 "
               "(max_depth=%llu, pivot_branches=%llu, recursion_skips=%llu, "
               "pivots_chosen=%llu)\n",
               (unsigned long long)depth, (unsigned long long)piv_branches,
               (unsigned long long)skips,
               (unsigned long long)(csd.pivots_chosen - before.pivots_chosen));
        exit(1);
      }
      free_graph(&g);
    }

    CompositionStats cs;
    bpath_composition_stats(&cs);
    printf("PASSED\n");
    printf("Composition trace: phases=%llu (bounded %llu / unbounded %llu, "
           "heap %llu) pivot_branches=%llu max_depth=%llu\n"
           "                  sampler: calls=%llu pivots=%llu "
           "recursion_skips=%llu\n"
           "                  seeds=%llu (unlabelled %llu, out_of_budget %llu,"
           " settled %llu)"
           " budget_rejects=%llu\n",
           (unsigned long long)cs.phases, (unsigned long long)cs.bounded_phases,
           (unsigned long long)cs.unbounded_phases,
           (unsigned long long)cs.heap_phases,
           (unsigned long long)cs.pivot_branches,
           (unsigned long long)cs.max_depth,
           (unsigned long long)cs.find_pivots_calls,
           (unsigned long long)cs.pivots_chosen,
           (unsigned long long)cs.recursion_skips,
           (unsigned long long)cs.seeds_injected,
           (unsigned long long)cs.seeds_unlabelled,
           (unsigned long long)cs.seeds_out_of_budget,
           (unsigned long long)cs.seeds_settled,
           (unsigned long long)cs.budget_rejects);
    if (cs.pivot_branches == 0 || cs.bounded_phases == 0 ||
        cs.unbounded_phases == 0 || cs.heap_phases == 0 || cs.max_depth < 2 ||
        cs.budget_rejects == 0 || cs.seeds_out_of_budget == 0 ||
        cs.seeds_unlabelled == 0 || cs.seeds_settled == 0 ||
        cs.phases <= cs.heap_phases) {
      printf("COMPOSITION FAILURE: some branch of the composition never "
             "executed\n");
      exit(1);
    }
    if (cs.window_overflows != 0) {
      printf("COMPOSITION FAILURE: %llu push(es) landed outside the ring "
             "window -- two live entries aliased\n",
             (unsigned long long)cs.window_overflows);
      exit(1);
    }

    {
      static const int placements[2] = {DMMSY_PHASE_LEAVES_AND_ROOT,
                                        DMMSY_PHASE_EVERY_LEVEL};
      const node_t psizes[2] = {1000, 3000};
      const weight_t pmaxws[2] = {100.0, 12345.0};
      const weight_t pbudgets[3] = {0.0, 1000.0, 1e9};
      for (int shape = 0; shape < 2; shape++) {
        bpath_set_phase_placement(placements[shape]);
        for (int t = 0; t < 6; t++) {
          node_t n = psizes[t % 2];
          CSRGraph g = random_graph(n, 5 * n, pmaxws[(t / 2) % 2]);
          Params p = get_params(n);
          node_t len = (t & 1) ? p.k + 1 : 3 * p.k;
          if (len > 32)
            len = 32;
          node_t s[32];
          weight_t sd[32];
          for (node_t i = 0; i < len; i++) {
            s[i] = (node_t)rand() % n;
            for (node_t j = 0; j < i; j++)
              if (s[j] == s[i]) {
                i--;
                break;
              }
            sd[i] = ((t % 3) == 2)
                        ? WEIGHT_MAX
                        : ((t % 2) ? (weight_t)(rand() % 10000) : 0.0);
          }
          verify_multi_on(&g, s, sd, len, pbudgets[t % 3], d, dr, pr, prr, true,
                          "phase placement equivalence");
          free_graph(&g);
        }
      }
      // Leave the knob where callers expect it.
      bpath_set_phase_placement(DMMSY_PHASE_LEAVES_AND_ROOT);
    }

    {
      CSRGraph og;
      og.n = 16;
      og.m = 4;
      og.offset = (node_t *)xcalloc(og.n + 1, sizeof(node_t));
      og.edges = (Edge *)xmalloc(sizeof(Edge) * og.m);
      og.offset[0] = 0;
      og.edges[0] = (Edge){1, 1.0};
      og.offset[1] = 1;
      og.edges[1] = (Edge){2, 1.0};
      og.offset[2] = 2;
      og.offset[3] = 2;
      og.edges[2] = (Edge){4, 1.0};
      og.offset[4] = 3;
      og.edges[3] = (Edge){5, 1.0};
      for (node_t i = 5; i <= og.n; i++)
        og.offset[i] = 4;
      og.mean_weight = 1.0;

      const node_t osrc[2] = {0, 3};
      const weight_t osd[2] = {0.0, 20.0};
      verify_multi_on(&og, osrc, osd, 2, 10.0, d, dr, pr, prr, true,
                      "out-of-budget seed non-expansion");
      free_graph(&og);
    }
    free(d);
    free(dr);
    free(pr);
    free(prr);
  }
  printf("\n");

  if (g_check) {
    printf("All checks passed.\n");
    free(g_flush_buf);
    dmmsy_workspace_thread_release();
    return 0;
  }

  printf("%-8s %-9s |", "n", "m");
  for (int a = 0; a < NUM_ALGS; a++)
    printf(" %-17s|", ALG_NAMES[a]);
  printf(" Spd(Opt) Spd(bpath)\n");
  printf("%-8s %-9s |", "----", "----");
  for (int a = 0; a < NUM_ALGS; a++)
    printf("------------------|");
  printf("---------\n");

  FILE *csv = fopen("results/benchmark_data.csv", "wb");
  const char *csv_label = "results/benchmark_data.csv";
  if (!csv) {
    csv = fopen("benchmark_data.csv", "wb");
    csv_label = "benchmark_data.csv";
  }
  fprintf(csv, "n,m,dijkstra_ms,dmmsy_opt_ms,dmmsy_res_ms,bpath_ms,"
               "dijkstra_iqr,dmmsy_opt_iqr,dmmsy_res_iqr,bpath_iqr\n");

  uint32_t shuffle_seed = 0x9E3779B9u;
  uint64_t samples[NUM_ALGS][SAMPLE_ROUNDS];

  for (int tc = test_first; tc < num_tests; tc++) {
    node_t n = test_cases[tc][0];
    node_t m = test_cases[tc][1];

    CSRGraph g = random_graph(n, m, 100.0);
    node_t src = dmmsy_source_with_arcs(&g);
    weight_t *d_buf = (weight_t *)xmalloc(sizeof(weight_t) * n);
    weight_t *d_ref = (weight_t *)xmalloc(sizeof(weight_t) * n);
    node_t *pr_buf = (node_t *)xmalloc(sizeof(node_t) * n);
    node_t *pr_ref = (node_t *)xmalloc(sizeof(node_t) * n);

    prefault_read(g.offset, sizeof(node_t) * (n + 1));
    prefault_read(g.edges, sizeof(Edge) * m);
    assert(dmmsy_graph_ok(&g) && "benchmark graph corrupted before verify_on");
    prefault(d_buf, sizeof(weight_t) * n);
    prefault(d_ref, sizeof(weight_t) * n);
    prefault(pr_buf, sizeof(node_t) * n);
    prefault(pr_ref, sizeof(node_t) * n);

    verify_on(&g, src, d_buf, d_ref, pr_buf, pr_ref, true);
    report_search_coverage(&g, src, d_ref);

    for (int w = 0; w < WARMUP_ROUNDS; w++)
      for (int a = 0; a < NUM_ALGS; a++)
        ALG_FNS[a](&g, src, d_buf, pr_buf);

    // Sample rounds: flush, shuffle, measure each algorithm once.
    for (int r = 0; r < sample_rounds; r++) {
      int order[NUM_ALGS] = {0, 1, 2, 3};
      shuffle4(order, &shuffle_seed);
      if (!g_warm)
        flush_cache();
      for (int oi = 0; oi < NUM_ALGS; oi++) {
        int a = order[oi];
        uint64_t c0 = cycles_start();
        dmmsy_status rc = ALG_FNS[a](&g, src, d_buf, pr_buf);
        uint64_t c1 = cycles_end();
        if (rc != DMMSY_OK) {
          fprintf(
              stderr,
              "benchmark aborted at n=%llu: %s returned %d (%s); the sample "
              "would have been meaningless\n",
              NODE_U(g.n), ALG_NAMES[a], (int)rc, dmmsy_status_str(rc));
          exit(1);
        }
        samples[a][r] = c1 - c0;
      }
    }

    Stats st[NUM_ALGS];
    for (int a = 0; a < NUM_ALGS; a++)
      st[a] = stats_of(samples[a], sample_rounds);

    double ms_med[NUM_ALGS], ms_iqr[NUM_ALGS];
    for (int a = 0; a < NUM_ALGS; a++) {
      ms_med[a] = cycles_to_ms(st[a].median);
      ms_iqr[a] = cycles_to_ms(st[a].p75 - st[a].p25);
    }
    double spd_opt = ms_med[ALG_DIJKSTRA] / ms_med[ALG_OPT];
    double spd_dial = ms_med[ALG_DIJKSTRA] / ms_med[ALG_DIAL];

    printf("%-8llu %-9llu |", NODE_U(n), NODE_U(m));
    for (int a = 0; a < NUM_ALGS; a++)
      printf(" %7.3f ±%-7.3f|", ms_med[a], ms_iqr[a]);
    printf(" %8.2f %8.2f\n", spd_opt, spd_dial);

    fprintf(csv, "%llu,%llu,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
            NODE_U(n), NODE_U(m), ms_med[0], ms_med[1], ms_med[2], ms_med[3],
            ms_iqr[0], ms_iqr[1], ms_iqr[2], ms_iqr[3]);

    free_graph(&g);
    free(d_buf);
    free(d_ref);
    free(pr_buf);
    free(pr_ref);
  }

  fclose(csv);
  printf("\nDone. %d rounds/sample, cache flush %zu MB, medians saved to "
         "%s\n",
         SAMPLE_ROUNDS, g_flush_bytes >> 20, csv_label);

  FILE *js = fopen("results/benchmark_data.js", "wb");
  const char *js_label = "results/benchmark_data.js";
  if (!js) {
    js = fopen("benchmark_data.js", "wb");
    js_label = "benchmark_data.js";
  }
  FILE *rf = fopen(csv_label, "rb");
  fprintf(js, "const BENCHMARK_CSV_DATA = `\n");
  char line[1024];
  while (fgets(line, sizeof(line), rf)) {
    // Strip a trailing CR left by a CSV written on Windows.
    size_t n = strlen(line);
    if (n > 0 && line[n - 1] == '\n') {
      line[--n] = '\0';
      if (n > 0 && line[n - 1] == '\r')
        line[--n] = '\0';
      fprintf(js, "%s\n", line);
    } else {
      // Final line with no terminator; add one so the template closes cleanly.
      fprintf(js, "%s\n", line);
    }
  }
  fprintf(js, "`;\n");
  fclose(rf);
  fclose(js);
  printf("Exported %s\n", js_label);

  free(g_flush_buf);
  dmmsy_workspace_thread_release();
  return 0;
}
