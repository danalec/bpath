// Measurement rig for the paper's Table 3: bucket visits on a directed
// chain, where a span-proportional cursor scan is quadratic in n.
//
// Built twice against the same source:
//   linear    -> -DDIAL_COUNT -DDIAL_LINEAR_CURSOR
//   successor -> -DDIAL_COUNT
#include "../include/common.h"
#include <stdio.h>
#include <stdlib.h>

#ifdef DIAL_COUNT
void dial_counts(uint64_t *out);
void dial_counts_reset(void);
#endif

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

int main(int argc, char **argv) {
  node_t sizes[] = {1000, 4000, 20000, 100000};
  weight_t w = 100.0;
  int ns = 4;
  if (argc > 1) {
    ns = 1;
    sizes[0] = (node_t)atoi(argv[1]);
  }
  if (argc > 2)
    w = (weight_t)atof(argv[2]);

  for (int s = 0; s < ns; s++) {
    node_t n = sizes[s];
    CSRGraph g = chain_graph(n, w);
    weight_t *d = xmalloc(sizeof(weight_t) * n);
    node_t *pr = xmalloc(sizeof(node_t) * n);
    ssp_bpath(&g, 0, d, pr);
#ifdef DIAL_COUNT
    uint64_t c[6];
    dial_counts_reset();
    ssp_bpath(&g, 0, d, pr); // measured run, counters start clean
    dial_counts(c);
#endif
    unsigned long long fd = (unsigned long long)d[n - 1];
#ifdef DIAL_COUNT
    printf("chain n=%-7llu w=%-6.0f max_dist=%-10llu visits=%-11llu "
           "EMPTY=%-11llu (%5.1f%%)\n",
           (unsigned long long)n, w, fd, (unsigned long long)c[0],
           (unsigned long long)c[1],
           100.0 * (double)c[1] / (double)(c[0] ? c[0] : 1));
#else
    printf("chain n=%-7llu w=%-6.0f max_dist=%-10llu\n", (unsigned long long)n,
           w, fd);
#endif
    free(d);
    free(pr);
    free_graph(&g);
  }
  return 0;
}
