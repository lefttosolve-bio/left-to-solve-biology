# semple-steel-threshold-six-states: certified optimal 6-state defining sets for every tree with 19 <= n <= 23 leaves

Problem: https://lefttosolve.com/biology/p/semple-steel-threshold-six-states
Contract: certified. `claim.json` = `{"interval": ["23", "23"]}`.

## Result

Every unlabeled unrooted binary phylogenetic tree on `n` leaves with
`19 <= n <= 23` is defined by the Semple–Steel minimum number
`k = ceil((n-3)/5) = 4` of 6-state characters:

| leaves n | tree shapes (OEIS A000672) | k | certified |
| --- | --- | --- | --- |
| 19 | 5,098 | 4 | 5,098 |
| 20 | 11,020 | 4 | 11,020 |
| 21 | 23,846 | 4 | 23,846 |
| 22 | 52,233 | 4 | 52,233 |
| 23 | 114,796 | 4 | 114,796 |
| total | 206,993 | | 206,993 (no tree failed) |

This is the "largest N" quantity of the problem: `N = 23`, up from the
`N = 22` of the open PR #1451 and from no recorded value on `main`. It is a
certified finite range in support of the Li–Long conjecture `n_6 = 19`; it does
not prove the conjecture.

## Method

All of it is exact integer and bitmask arithmetic in the Python 3.12 standard
library. No floating point is used anywhere.

1. **Enumeration.** Jordan's tree-centroid decomposition: every unrooted binary
   tree on `n >= 4` leaves has a unique degree-3 centroid vertex whose three
   incident rooted subtrees have sizes `a <= b <= c <= floor((n-1)/2)`, or (n
   even) a unique centroid edge splitting it into two rooted halves. Every
   generated tree is validated (n leaves of degree 1, n-2 internal vertices of
   degree 3, connected, acyclic, n-3 internal edges) and the totals are asserted
   against OEIS A000672: 5098, 11020, 23846, 52233, 114796.

2. **Characters.** The internal edges of a binary tree form a tree on its n-2
   internal vertices. A proper k-edge-colouring of that tree whose colour classes
   are matchings of at most 5 edges gives k characters: deleting one matching
   splits T into at most 6 components, and those components are pairwise
   vertex-disjoint subtrees, so the character (leaf -> component) is convex on T
   with at most 6 states. The program finds the colouring itself (randomised
   greedy with bounded backtracking, deterministic given the tree index and the
   attempt number) and re-verifies from T, for every character, that the class is
   a matching, that there are at most 6 states, and that the states partition the
   leaves.

3. **The characters define T.** If `chi(a) = chi(b) != chi(c) = chi(d)` and `chi`
   is convex on a tree `T'`, then `T'` displays the quartet `ab|cd`. Two sound
   closure rules add what the characters do not give directly:
   - **R1.** In any tree `T'`, `T'` displays `UV|WZ` iff `W` and `Z` lie in the
     same component of `T'` minus the path `P_UV`; that relation is an
     equivalence relation on the remaining super-leaves, so if the graph
     `G[U,V]` of known quartets `UV|WZ` is connected on all remaining
     super-leaves then `{U,V}` is a cherry of `T'` and can be contracted.
   - **R2.** On any five leaves, `ab|cd` and `ac|de` force the caterpillar
     `((a,b),c,(d,e))`, hence `ab|de`, `bc|de` and `ab|ce` in every tree that
     displays the two premises.

   Peeling the n-3 cherries of T down to the 3-leaf star shows that any `T'` on
   which all k characters are convex equals T.

## What is mine and what is not

The enumeration scheme and the quartet-closure / cherry-peeling certificate
follow the `n <= 22` verification of PR #1451 (`raidwaleed-1`) on this
repository. Differences here: the colourings are recomputed by the program
instead of being embedded (so the file is 18 KB instead of 470 KB), R2 is
applied only to the quartet of the cherry that is currently stuck — the sound
specialisation of the rule with `(a,b) = (U,V)` or `(V,U)`, which is what makes
the run fit the time limit — and the range is extended to `n = 23`.

AI assistance is declared.

## Error analysis and the only search in the program

- Every step of the certificate is exact: integer masks for quartets, integer
  comparisons for connectivity, exact connected-component computations for the
  characters. There is no numerical approximation to bound.
- The two closure rules are theorems about trees, not heuristics: R1 is the
  characterisation of a displayed quartet by the components of `T'` minus a
  path, and R2 is the uniqueness of the 5-leaf caterpillar with two given
  quartets.
- The one search is the edge colouring. It cannot create a false certificate: a
  colouring that fails is discarded, and only a colouring whose characters
  actually peel T is used. The certificate is therefore independent of how the
  colouring was found.
- The peeling always follows the true cherries of T. Each peel step is licensed
  by the connectivity test, so the reconstruction is forced, not assumed.

## Runtime, measured

Single core, Python 3.12 standard library only. The full run does not fit the
120 s interactive limit used while checking, so it was run in consecutive pieces
with no gap in coverage:

| piece | time |
| --- | --- |
| n = 19, 20, 21 (all trees) | 50.7 s |
| n = 22 (all 52,233 trees) | 80.5 s |
| n = 23, tree index 0..59,999 | 108.0 s |
| n = 23, tree index 60,000..114,795 | 99.6 s |
| total | 338.8 s |

Every tree was certified with at most 3 colouring attempts; no tree failed. The
submitted `run.py` runs the whole range in one process and prints
`{"interval": ["23", "23"]}` as its last line.
