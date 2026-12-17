// What does a seed outside the budget end with?
//
// The paper's contract for the bounded multi-source problem has two
// clauses that meet on one instance. Definition def:bms asks for a seed
// with D(s) <= B to end with min{d_S(s), D(s)} and every other seed to
// keep its own given label, and its last sentence asks for the same thing
// from the other side: nothing outside the budget is labelled but the
// seeds' own given labels. The two disagree when a seed whose own label
// is above the budget is reached more cheaply by another seed, and that
// cheaper walk is also above the budget:
//
//     a -> b, weight 3
//     S = {a, b},  d_S(a) = 0,  d_S(b) = 10
//     D(a) = 0,  D(b) = min{10, 0 + 3} = 3
//
// With B = 5, D(b) = 3 <= B, so b is in budget and the contract wants
// d(b) = D(b) = 3. With B = 2, D(b) = 3 > B, so b is outside the budget:
// the seed clause would ask for min{10, 3} = 3 and the last sentence
// asks for 10, and the engine answers 10 -- it writes every seed's label
// before the budget test, and the budget decides only which seeds are
// injected and expanded.
//
// This probe pins that answer down, because the paper and the code
// disagreed about it once: the prose asked for min{d_S(s), D(s)} for every
// seed, the code has always answered the given label, and the formal
// development states the weaker hypothesis the code satisfies (a live
// seed's label is at most its given label). The probe is the executable
// witness, and it fails if the engine's answer moves.
//
//   gcc -O2 tools/probe_seed_clause.c src/bpath_dial.c src/common.c
//       src/workspace.c src/dijkstra.c src/dmmsy_opt.c src/dmmsy_res.c
//       src/dmmsy_bound.c -I include -o build/probe_seed_clause.exe
//
// Exits non-zero if the engine answers anything else.

#include "../include/common.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

// The instance: a -> b with weight 3, seeds at 0 and 10.
#define N_VERTICES 2
#define ARC_WEIGHT 3.0
#define D_SEED_A 0.0
#define D_SEED_B 10.0

// D(b) = min{d_S(b), d_S(a) + w(a->b)} = min{10, 3} = 3.
static const weight_t k_true_distance_b = ARC_WEIGHT;

static int check(weight_t B, weight_t want_b, const char *why) {
  CSRGraph g;
  node_t offset[N_VERTICES + 1];
  Edge edges[1];
  node_t src[2] = {0, 1};
  weight_t seed_d[2] = {D_SEED_A, D_SEED_B};
  weight_t d[N_VERTICES];
  node_t pr[N_VERTICES];

  g.n = N_VERTICES;
  g.m = 1;
  g.offset = offset;
  g.edges = edges;
  g.mean_weight = ARC_WEIGHT;

  offset[0] = 0;
  offset[1] = 1; /* a owns the one arc */
  offset[2] = 1; /* b is a sink */
  edges[0].v = 1;
  edges[0].w = ARC_WEIGHT;

  for (int i = 0; i < N_VERTICES; i++) {
    d[i] = WEIGHT_MAX;
    pr[i] = NODE_MAX;
  }

  dmmsy_status st = bmsp_bpath(&g, src, seed_d, 2, B, d, pr);
  if (st != DMMSY_OK) {
    printf("  FAIL B=%-4.1f %s: bmsp_bpath returned %d (%s)\n", B, why, (int)st,
           dmmsy_status_str(st));
    return 1;
  }

  int bad = 0;
  if (fabs(d[0] - D_SEED_A) > 1e-9) {
    printf("  FAIL B=%-4.1f %s: d[a] = %g, want %g\n", B, why, d[0], D_SEED_A);
    bad = 1;
  }
  if (fabs(d[1] - want_b) > 1e-9) {
    printf("  FAIL B=%-4.1f %s: d[b] = %g, want %g\n", B, why, d[1], want_b);
    bad = 1;
  }
  if (!bad)
    printf("  ok   B=%-4.1f %s: d[a] = %g, d[b] = %g\n", B, why, d[0], d[1]);
  return bad;
}

int main(void) {
  printf("seed clause probe: a -> b (w=3), S={a,b}, d_S(a)=0, d_S(b)=10,"
         " D(b)=3\n");
  printf("D(b) = min{d_S(b), d_S(a) + w} = %g\n\n", k_true_distance_b);

  int bad = 0;
  // b is in budget: the contract wants D(b).
  bad |= check(5.0, k_true_distance_b, "b in budget");
  // b is out of budget: the seed keeps its own given label, and the
  // cheaper walk is discarded with the rest of the out-of-budget work.
  bad |= check(2.0, D_SEED_B, "b out of budget");

  printf("\n%s\n", bad ? "seed clause probe: FAIL" : "seed clause probe: PASS");
  return bad;
}
