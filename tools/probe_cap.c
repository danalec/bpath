// The refusal the iteration cap earns.
//
// A level of the decomposition that hits the iteration cap stops early, and
// the answer it leaves is short: the vertices below that level's boundary that
// the cap cut off never get a label. A short distance vector is a wrong one,
// and a caller cannot tell it from a complete one by looking at it -- so the
// engine has to refuse the answer rather than hand the vector back.
//
// The cap is 2^22 iterations, which no suite reaches, so this rig links a
// library built with D7_ITERATION_CAP small enough for a graph to hit it. On
// the pre-fix code the engine returned DMMSY_OK with the short vector and
// this rig fails; that is the regression test.
//
// The rig also refuses to pass vacuously: if no size managed to fire the cap,
// the refusal was never exercised and the rig says so.

#include "../include/common.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static CSRGraph chain_graph(node_t n, weight_t w) {
  CSRGraph g;
  g.n = n;
  g.m = n - 1;
  g.offset = (node_t *)xmalloc(sizeof(node_t) * (size_t)(n + 1));
  g.edges = (Edge *)xmalloc(sizeof(Edge) * (size_t)(g.m ? g.m : 1));
  node_t acc = 0;
  for (node_t v = 0; v + 1 < n; v++) {
    g.offset[v] = acc;
    g.edges[acc].v = v + 1;
    g.edges[acc].w = w;
    acc++;
  }
  g.offset[n - 1] = acc;
  g.offset[n] = acc;
  g.mean_weight = g.m ? w : 0.0;
  return g;
}

typedef dmmsy_status (*engine_fn)(const CSRGraph *, node_t, weight_t *,
                                  node_t *);

int main(void) {
  const struct {
    const char *name;
    engine_fn fn;
  } engines[2] = {
      {"duan7", ssp_duan7},
      {"duan7+bucket", ssp_duan7_dial},
  };
  const node_t sizes[3] = {1000, 10000, 100000};
  const weight_t poison = -777.0;

  int fired = 0;
  int failures = 0;

  for (int e = 0; e < 2; e++) {
    for (int si = 0; si < 3; si++) {
      node_t n = sizes[si];
      CSRGraph g = chain_graph(n, 1.0);
      weight_t *d = (weight_t *)xmalloc(sizeof(weight_t) * n);
      node_t *pr = (node_t *)xmalloc(sizeof(node_t) * n);
      for (node_t i = 0; i < n; i++) {
        d[i] = poison;
        pr[i] = NODE_MAX - 1;
      }
      dmmsy_status st = engines[e].fn(&g, 0, d, pr);
      printf("  %-12s n=%-7u status %d\n", engines[e].name, (unsigned)n,
             (int)st);
      fflush(stdout);
      if (st == DMMSY_ERR_TRUNCATED) {
        fired = 1;
        // The refusal has to leave the answer unwritten: a caller that
        // ignores the status sees the poison, not a plausible short vector.
        for (node_t i = 0; i < n; i++) {
          if (d[i] != poison) {
            printf("FAIL: %s n=%u: the refused run wrote d[%u] = %g\n",
                   engines[e].name, (unsigned)n, (unsigned)i, (double)d[i]);
            failures++;
            break;
          }
        }
      } else if (st != DMMSY_OK) {
        printf("FAIL: %s n=%u: unexpected status %d (%s)\n", engines[e].name,
               (unsigned)n, (int)st, dmmsy_status_str(st));
        failures++;
      }
      free(d);
      free(pr);
      free(g.offset);
      free(g.edges);
    }
  }

  if (!fired) {
    printf("FAIL: the engine never refused a short answer, so the refusal "
           "was never exercised\n");
    failures++;
  }

  if (failures) {
    printf("FAIL: %d problem(s)\n", failures);
    return 1;
  }
  printf("PASS: the cap fired and the engine refused the short answer\n");
  return 0;
}
