# An exact lower bound of eight for the minimum and-net

The checker excludes a counterexample in every dimension through seven. It also checks Ruet's twelve-vertex example directly, yielding (8\le d_\wedge\le12). All search arithmetic is exact integer arithmetic.

## Reductions for a minimal counterexample

Allow a constant zero as a row for the induction. Dimension zero has its unique fixed point. Restricting a coordinate to a value that its row agrees with throughout the resulting face gives an and-net of smaller dimension, possibly with constant zero rows. Its local graphs are induced subgraphs of the original local graphs, and any fixed point extends. Thus a minimal counterexample admits no invariant proper coordinate face. It has no constant row. A positive self-dependence makes the face with that coordinate zero invariant. A negative self-dependence is a negative local loop wherever the other literals are satisfied. The enumeration therefore uses only nonempty, self-loop-free rows.

An all-positive directed cycle makes the face setting its vertices to zero invariant. If one of two reciprocal influences is the sole literal of its row, these influences are also forbidden. Opposite signs give a local negative two-cycle, since the unary influence is always active. Equal signs make a two-coordinate face invariant. For two positive signs set both coordinates to zero. For two negative signs set the output of the unary row to one and the other coordinate to zero. These prunings apply also when the invariant face is a singleton.

## Exact enumeration

At the all-zero state some row must be true. Choose one with the fewest negative literals and relabel it as row 0 with negative inputs (1,\ldots,k). At state (e_0) a different row must be true. Take its representative in the first group with such a row, either among the inputs (1,\ldots,k) or their complement. Within each group the remaining vertices are interchangeable, so the new row can be sorted by its literals. Its positive input, if present, is vertex 0.

At the next levels the program tracks the subgroup permuting unfixed vertices with identical signed columns among the chosen rows. It uses a state that is constant on each group and agrees with the chosen rows. At that state some unassigned row must disagree. It splits on the first group containing a disagreeing row, chooses the representative of that group, and sorts the new row's literals within the remaining groups. Each group that precedes it is constrained to agree. The restricted domains remain invariant under the surviving permutations. If no such symmetric state is available the program uses the ordinary complete search.

A partial assignment keeps the states that still agree with every selected row. If a live state cannot disagree with any remaining row, the partial assignment would have a fixed point. If only one row can make it disagree, its domain is restricted accordingly. An ordinary branch examines every remaining option for a selected row, or splits on the first row that disagrees at a chosen state.

For each state, signed reachability through assigned vertices is kept as bitsets. A local edge into a newly assigned vertex is active exactly where all other literals of that row are satisfied. Adding that row extends signed paths by one passage through the new vertex. Any unassigned row with an active edge closing a negative walk at a state is removed from its domain. A negative closed walk contains a negative simple cycle. The all-positive global reachability filter works in the same way, using the invariant-face argument above. With two rows left, all cycles wholly within the chosen rows or involving just one unassigned row have been screened. A cycle involving both unassigned rows splits into two opposite-parity paths through assigned rows. The checker compares those path masks directly and tests the remaining fixed-point states for each pair. No completed pair survives.

For (n=12), the checker evaluates all states and their one-bit perturbations. It checks for a fixed point and then searches for a negative local closed walk using a two-layer graph that tracks sign parity.

## Provenance

This develops the search approach of [biology PR #51](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/51). The desk handoffs [#462, #466 and #531](https://lefttosolve.com/biology/p/and-net-no-local-negative-cycle-no-fixed-point-min-dimension) independently reported the dimension-seven exclusion in longer or native replays. This checker adds invariant-face pruning, repeated symmetry breaking, and a direct two-row check to fit the Python replay limit. The upper-bound example is [Ruet's Theorem A](https://arxiv.org/abs/1512.01573).
