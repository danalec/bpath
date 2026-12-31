/* ubsan_probe.c -- proves the UBSan runtime is alive before it is trusted.
 *
 * A sanitizer runtime that links but never instruments reads exactly like a
 * clean suite run. That is the failure this file exists to rule out: it
 * contains three deliberately undefined behaviours and must report all three.
 * If any case reaches "NO TRAP", the runtime is inert and
 * tools/run_sanitizers.ps1 reports the suite rows as UNTRUSTED rather than as
 * passing.
 *
 *   ubsan_probe 1   shift exponent >= width of type
 *   ubsan_probe 2   signed division by zero
 *   ubsan_probe 3   signed addition overflow
 *
 * Each case runs in its own process, selected by argv[1], because the first
 * undefined behaviour makes the rest of the program unreliable and lumping them
 * together would let the first one mask the other two.
 */
#include <stdio.h>

int main(int argc, char **argv) {
  if (argc < 2)
    return 2;
  volatile int x = 0;
  volatile int zero = 0;
  volatile int big = 2147483647;

  switch (argv[1][0]) {
  case '1':
    x = 1 << 40; /* shifting past the width of int */
    break;
  case '2':
    x = 100 / zero; /* division by zero */
    break;
  case '3':
    x = big + 1; /* INT_MAX + 1 */
    break;
  default:
    return 2;
  }

  /* Reaching this line means nothing was reported. */
  printf("NO TRAP: result=%d\n", x);
  return 0;
}
