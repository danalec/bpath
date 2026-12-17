/* probe_reach.c -- how much of the benchmark graph is actually reachable,
 * and what the distance distribution looks like.
 *
 * This is the source behind the reachability table in PERFORMANCE.md 2. The
 * numbers depend on where the generator is standing when the measured graph
 * is drawn, and that is the second argument: it draws that many throwaway
 * graphs first, stepping the RNG the way the correctness suite does. The
 * published table was produced with 2 --
 *
 *   probe_reach 1000 2
 *   probe_reach 5000 2
 *   probe_reach 10000 2
 *   probe_reach 25000 2
 *   probe_reach 100000 2
 *
 * -- and the default of 1 gives different numbers on the same seed. That is
 * why the argument is written down here: a reader who runs this with no
 * arguments and compares against the table finds the table wrong, and the
 * table is not wrong.
 *
 * Build (see PERFORMANCE.md for the full list):
 *
 *   gcc -O2 tools/probe_reach.c src/common.c src/workspace.c src/dijkstra.c \
 *       -I include -o build/probe_reach.exe
 */
#include "../include/common.h"
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv) {
  node_t n = (argc > 1) ? (node_t)atoi(argv[1]) : 1000000u;
  node_t m = n * 5;
  srand(1234);
  for (node_t k = 0; k < (node_t)atoi(argc > 2 ? argv[2] : "1"); k++)
    random_graph(1000, 5000, 100.0); /* mimic the correctness-suite advance */
  CSRGraph g = random_graph(n, m, 100.0);

  weight_t *d = malloc(sizeof(weight_t) * n);
  node_t *pr = malloc(sizeof(node_t) * n);
  dijkstra_ref(&g, 0, d, pr);

  node_t reach = 0;
  double maxd = 0, sumd = 0;
  for (node_t i = 0; i < n; i++) {
    if (d[i] != WEIGHT_MAX) {
      reach++;
      sumd += d[i];
      if (d[i] > maxd)
        maxd = d[i];
    }
  }
  printf("n=%u m=%u reachable=%u (%.2f%%) mean_dist=%.2f max_dist=%.2f\n", n, m,
         reach, 100.0 * reach / n, reach ? sumd / reach : 0.0, maxd);
  printf("mean_weight=%.4f  max_pushed_q_if_dial=%.0f\n", g.mean_weight,
         maxd * 1000.0);

  /* indegree histogram sanity: how many nodes have no incoming edge? */
  node_t *indeg = calloc(n, sizeof(node_t));
  for (node_t i = 0; i < m; i++)
    indeg[g.edges[i].v]++;
  node_t zero = 0;
  for (node_t i = 0; i < n; i++)
    if (indeg[i] == 0)
      zero++;
  printf("nodes with indegree 0: %u\n", zero);

  free(indeg);
  free(d);
  free(pr);
  free_graph(&g);
  return 0;
}
