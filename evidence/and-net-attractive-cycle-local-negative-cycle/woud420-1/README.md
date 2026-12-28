# The minimum dimension is twelve, with a complete classification

For the [attractive cycle problem](https://lefttosolve.com/biology/p/and-net-attractive-cycle-local-negative-cycle), the largest dimension through which the implication always holds is **11**. This is the quantity n₀ from the brief, so the interval is **[11,11]**.

[PR #56 by jaykobdetar](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/56) already gives a counterexample in dimension twelve, also checked by RossRichardson in desk note #992. My contributions are the matching exclusion through eleven and a classification at twelve. There is one possible attractive cycle up to coordinate permutations and rotation of time. There are exactly **16,456** signed-digraph isomorphism classes of twelve-coordinate counterexamples. All are fixed-point-free. This does not give a lower bound of twelve for the separate question without the attractive cycle requirement.

## The family

Use subscripts modulo four. Bracketed literals are optional, independently for each occurrence.

    xᵢ′ = ¬aᵢ₊₂ ∧ ¬bᵢ₊₂
    aᵢ′ = xᵢ ∧ ¬bᵢ₊₁ ∧ ¬aᵢ₊₂ ∧ [¬bᵢ₊₂]
    bᵢ′ = aᵢ ∧ ¬xᵢ₊₂ ∧ [xᵢ] ∧ [¬aᵢ₊₂] ∧ [¬bᵢ₊₂]

Taking all the options gives the rules of PR #56. With + for a flip to one and − for a flip to zero, concatenate the following for i = 0,1,2,3.

    +xᵢ, +aᵢ, −xᵢ₊₂, +bᵢ, −aᵢ₋₁, −bᵢ₋₁

Each sign fixes the bit before its flip. The checker reconstructs and prints the 24 states with bits 3i, 3i+1, 3i+2 for xᵢ,aᵢ,bᵢ respectively. It evaluates every row option on each state to check that the full map sends it to the next, also across the join. The Hamming distance is one, so the cycle is attractive.

On every one of the 4,096 states, the program takes the **union** of all possible signed local graphs by direct finite differences of these row options. An arc j → i has sign given by the nonzero difference of row i between input j set to one and set to zero, with all other bits unchanged. From each vertex it follows edges keeping sign parity. It checks that no walk returns to its start with odd parity, so no graph in the family has a local negative cycle. It also checks that at each state some row necessarily disagrees with that state.

## Enumerating possible signed graphs by their events

An attractive cycle with distinct states determines a cyclic sequence of single-bit events because the full map equals the next state at every point on the cycle. Each moving coordinate flips in both directions. Freeze all other coordinates at their constant values on the cycle. The remaining rows cannot become constant since they all move. They are AND rows and their local graphs are induced subgraphs of the originals at the corresponding states, so this gives a counterexample on just the moving coordinates. It suffices to search for at most twelve moving coordinates.

A moving coordinate cannot use its own positive literal since it flips upwards. A negative self-literal gives a negative local loop when all other literals of the row are satisfied, which is possible by disjointness of the positive and negative input sets. Thus neither self-literal is allowed. Two consecutive events cannot involve the same coordinate because changing its input would have to change its own output.

Choose a shortest circular gap d between successive events of one coordinate, measured in event positions. Then 2 ≤ d ≤ the number of moving coordinates, since a block of d events has distinct coordinates. Start the word at this gap. Label the coordinates in order of first occurrence. The first d events have distinct coordinates, and event d+1 repeats the first one. At each later position we may use a previously seen coordinate outside the last d−1 events, or the next new coordinate. The direction of each first flip has two choices. Further flips of that coordinate alternate. These choices include a representative of every signed graph and cycle up to simultaneous permutation and rotation. There is no complementation of coordinates.

The program uses masks of coordinates that have flipped an odd number of times since the start. Denote these relative states by z, with initial state zero. The physical state is z XOR origin, where the bit of origin is one precisely for a first downward flip. A new coordinate has relative bit zero throughout the preceding history, so adding it does not affect equality of earlier states. Reject a repeated state except for a return to zero, which ends the word. No length cutoff is used.

## Pruning partial signed graphs

For a transition from one relative state to the next, the physical bits of the latter are all the required outputs at the former. Two necessary tests are especially effective.

1. Where output i is one, every literal in row i must be satisfied. The maximal available conjunction fixes each other relative bit which is constant on those inputs, to that constant. Its positive and negative masks in relative coordinates are `ones[i]` and `zeros[i]`. Where the desired output is zero, even this conjunction must be false. If there is no true sample yet the domain is left open. At the first true sample it starts with all non-self bits fixed to the input. Later true samples can only drop literals. The checker revisits earlier false samples after a change. A newly introduced coordinate with a first downward flip had true outputs throughout all preceding transitions. Their inputs included zero, so exactly the bits never set in them are fixed, to zero. The mask `before` stores their union. Coordinates still unseen stay constant on every sampled state and cannot distinguish two of them.
2. If the event at one step is j and the next is i, then row i changes its output when only j changes. Thus j is a compulsory input to i. Its sign is forced by the value of j on the true sample of that pair of inputs. The program maintains these inputs in `parents`, also linking the final event to the first when the word closes. Every compulsory input must still be constant on the true samples. For every such row at least one true sample exists.

For an AND row, an input arc is locally present exactly when all the *other* literals in that row are satisfied. For a directed cycle of compulsory arcs, take the maximal available conjunction at each head and omit just the incoming cycle literal there. If these remaining pins are consistent together, they give a state realizing the cycle for every possible choice of rows. In particular, an unseen coordinate with a pin can simply keep its initial value. A cycle with negative sign then excludes the prefix. This is the conflict criterion for AND maps, related to the delocalizing triples of [Ruet](https://arxiv.org/pdf/1512.01573).

The backward search in `local_obstruction` checks simple cycles, using their smallest index as root. The relative bits are used for the consistency test and the physical bits for sign parity. Each incoming literal is omitted only at its own head. Before the first repeated coordinate the required arcs form a path, so this test can be skipped.

## Completing the row domains

There are 89 completed words after these necessary tests. Their counts for gaps 5, 6, 7, 8 are 36, 36, 13, 4 respectively, and all other gaps give zero. The algorithm may reach the same pattern from several starts. For each time rotation relabel by first appearance, then keep the least signed tuple. This leaves 47 patterns. Each uses all twelve coordinates, each twice. In particular none could have come from a smaller counterexample.

For each of these 47 patterns the program starts over from the physical states. For each row it enumerates all subsets of the maximal allowed literals and keeps exactly the conjunctions with the required truth table on the word. An empty conjunction cannot fit a moving coordinate. Every retained literal has a unique possible sign because the row has true samples. The Cartesian product of these lists contains every possible completion of that word.

Call the intersection of the input sets in a row its compulsory mask and the union its possible mask. On each negative simple cycle of compulsory arcs a completion must break simultaneous activation. The only way is for two rows on that cycle to require opposite values of the same variable, with neither literal being the omitted predecessor in its row. The routine `blockers` lists all such pairs from the possible masks, keeping just the additional pins they need beyond the compulsory masks.

* If no pair is available, discard this word.
* If the only way to obtain a conflict requires some additional pins, restrict their row domains accordingly and repeat.
* Whenever the restrictions stop, the program requires every negative simple cycle even in the graph of **possible** arcs to have a conflict already among compulsory pins. Failure of that stronger test would stop the certificate.

These tests discard 46 patterns and leave one full product of domains. The checker compares its rows to the displayed family under each relabelling taking its event word to that family's word. Thus both necessity and sufficiency are verified.

## Isomorphisms

The x vertices are recognized by having no positive inputs. The a vertices have positive input from an x and none from another type. Each b has the positive input from its a. So any signed isomorphism must permute the triples together. The mandatory arc from bᵢ₊₁ to aᵢ is distinguishable from the optional one from bᵢ₊₂, since aᵢ₊₂ is the unique negative a input to aᵢ. The cyclic successor is therefore determined. The permutations preserving this structure are the four rotations, and they act on the event word by time rotation. In particular each map in the family has only one attractive cycle.

Each triple has 16 choices of optional literals. Up to rotation the number of four-letter words on 16 symbols is (16⁴ + 16² + 2·16)/4 = 16,456, also enumerated directly. There are 12!·16⁴/4 = 7,847,962,214,400 maps on a labelled set of twelve coordinates, since each labelled map has four ways to designate the starting triple.

Run `python3 -I run.py` with assertions enabled. The checker uses the standard library, exact integers and finite sets. Its interval is for n₀. The minimum dimension of a counterexample is n₀+1.
