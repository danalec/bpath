/* asan_probe.c -- proves the ASan runtime is alive before it is trusted.
 *
 * The UBSan leg had a probe (tools/ubsan_probe.c) and the ASan leg did not,
 * which meant the script could say "gated on a runtime self-check" while half
 * the gate had none. An ASan runtime that links but never instruments reads
 * exactly like a clean suite run: every row below would say "no runtime error
 * reported" and every one of those statements would be unfounded.
 *
 * So this is the same contract as the UBSan probe, with the cases ASan is the
 * authority on. It must report all three; if any case reaches "NO TRAP" the
 * runtime is inert and tools/run_sanitizers.ps1 reports the ASan suite rows as
 * UNTRUSTED rather than as passing.
 *
 *   asan_probe 1   heap-buffer-overflow (write one past a 4-byte allocation)
 *   asan_probe 2   use-after-free
 *   asan_probe 3   double free
 *
 * Each case runs in its own process, selected by argv[1]. That is not only
 * because the first fault makes the rest of the program unreliable: ASan halts
 * the process by default, so a single run could never reach case two.
 *
 * This file is excluded from every static check -- format, clang-tidy and
 * clang -- because its entire content is the bug each check is meant to find.
 * tools/run_lint.ps1 and the .woodpecker.yml lint step both exclude it for
 * that reason, and the two lists have to stay in agreement.
 */
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv) {
  if (argc < 2)
    return 2;
  volatile int sink = 0;

  switch (argv[1][0]) {
  case '1': {
    volatile int *p = (int *)malloc(sizeof(int));
    p[0] = 1;
    p[1] = 2; /* one past the end of a 4-byte allocation */
    sink = p[0];
    free((void *)p);
    break;
  }
  case '2': {
    volatile int *p = (int *)malloc(sizeof(int));
    *p = 1;
    free((void *)p);
    sink = *p; /* read after free */
    break;
  }
  case '3': {
    volatile int *p = (int *)malloc(sizeof(int));
    *p = 1;
    free((void *)p);
    free((void *)p); /* second free of the same block */
    break;
  }
  default:
    return 2;
  }

  /* Reaching this line means nothing was reported. */
  printf("NO TRAP: sink=%d\n", sink);
  return 0;
}
