// Measurement rig for the paper's Table 1: bucket visits per run on random
// graphs, and how many of them drain nothing.
//
// Built twice against the same source:
//   linear    -> -DDIAL_COUNT -DDIAL_LINEAR_CURSOR
//   successor -> -DDIAL_COUNT
// The counters exist only under DIAL_COUNT, which no release build defines.
#include "../include/common.h"
#include <stdio.h>
#include <stdlib.h>

#ifdef DIAL_COUNT
void dial_counts(uint64_t *out);
void dial_counts_reset(void);
#endif

int main(int argc, char **argv) {
  node_t sizes[] = {1000, 10000, 100000, 1000000};
  int ns = 4;
  if (argc > 1)
    ns = 1, sizes[0] = (node_t)atoi(argv[1]);

  srand(1234);
  for (int s = 0; s < ns; s++) {
    node_t n = sizes[s];
    CSRGraph g = random_graph(n, n * 5, 100.0);
    weight_t *d = xmalloc(sizeof(weight_t) * n);
    node_t *pr = xmalloc(sizeof(node_t) * n);
    dijkstra_ref(&g, 0, d, pr);
    double maxd = 0;
    for (node_t i = 0; i < n; i++)
      if (d[i] > maxd)
        maxd = d[i];
    ssp_bpath(&g, 0, d, pr); // warm the workspace + settle caches
#ifdef DIAL_COUNT
    uint64_t c[6];
    // The counters are global and cumulative; the warm run above would
    // otherwise be folded into the numbers we report.
    dial_counts_reset();
#endif
    ssp_bpath(&g, 0, d, pr);
#ifdef DIAL_COUNT
    dial_counts(c);
    printf("n=%-8u visits=%-9llu EMPTY=%-9llu (%5.1f%%) pushes=%-9llu "
           "expansions=%-8llu edges=%-9llu\n",
           n, (unsigned long long)c[0], (unsigned long long)c[1],
           100.0 * (double)c[1] / (double)(c[0] ? c[0] : 1),
           (unsigned long long)c[2], (unsigned long long)c[3],
           (unsigned long long)c[4]);
    printf("          empty visits drain nothing: a load and a test\n");
#endif
    free(d);
    free(pr);
    free_graph(&g);
  }
  return 0;
}
