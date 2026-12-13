# Exact RSPR diameters: 9 at eight leaves and 11 at nine leaves

Contributor: [@t-choudhury](https://github.com/t-choudhury). AI-assisted discovery, computation, independent verification and writing.

This certificate concerns **RSPR** (HSPR moves plus swaps of consecutive nonadjacent ranks), the second variant in the [Left to Solve problem](https://lefttosolve.com/biology/p/ranked-spr-hspr-diameter). The earlier [#31](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/31), [#39](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/39) and [#57](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/57) concern HSPR. They do not determine the RSPR diameters.

The verifier recomputes $\Delta_{\mathrm{RSPR}}(8)=9$ and outputs the interval $[11,11]$ for $\Delta_{\mathrm{RSPR}}(9)$. Nine leaves refute the analogous proposed formula $\lfloor3(n-2)/2\rfloor$, which gives 10. No claim is made for larger sizes.

## Trees and moves

The packed parent arrays in the verifier label the leaves by integers; internal IDs follow the leaf IDs in increasing rank order, and the root has no parent field. An HSPR move at internal ID $i$ leaves the pruned child's parent entry unchanged. With $s$ the other child of $i$, $p$ the old parent of $i$, and $c\to q$ an original edge with $c<i<q$, the move reassigns the parents of $s,i,c$ to $p,q,i$ respectively. The strict inequalities give the nonidentity target edges spanning this rank, as in Theorem 2 of [Collienne, Whidden and Gavryushkin, *Ranked Subtree Prune and Regraft*](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/). A rank swap relabels the parent slots and parent values of consecutive internal vertices when the lower one is not a child of the upper one. Omitted rank swaps appear as self-loops in the array; they do not change distances.

## Exact eight-leaf prerequisite

The verifier enumerates all 1,587,600 labelled eight-leaf ranked trees by choosing unordered live-lineage pairs at successive ranks. One representative of each of the 272 shapes suffices as a source because leaf relabelling preserves adjacency. Assign previously unused leaves in first-coalescence order to enumerate the representatives.

A bitset at each target records which sources can reach it. Starting with only each source's own bit, each round replaces every bitset by the union of itself and its neighbours. Inductively, after round $d$ this records exactly the sources at distance at most $d$. At round eight, 504 labelled targets are still missing a source. At round nine, all bits are present. A separate per-source quotient search using cherry swaps exhausted 80,196,348 orbit states across all 272 sources and also returned 9. An optional regression test computes diameter 7 for the seven-leaf RSPR graph.

## Exact nine-leaf result

For the lower bound, the verifier takes two explicit ranked trees and computes their full labelled radius-five balls by breadth-first search. The balls have 3,069,992 and 3,154,840 vertices and are disjoint. Any path of length at most ten in this undirected graph would have a midpoint in their intersection. Thus the nine-leaf diameter is at least 11.

For the upper bound, align the rank-one cherries of any two ranked trees in at most two HSPR moves. If they are already equal, do nothing. If the source cherry contains one desired leaf, prune that leaf and reattach it to the other desired leaf at rank one. If neither desired leaf is in the source cherry, first use one move to attach an old cherry leaf to the first desired leaf, then use one move to attach that desired leaf to the second. A leaf outside the rank-one cherry is attached via an edge spanning rank one, so each reattachment is legal.

Contract the common rank-one cherry to a single labelled leaf in both trees and lower every remaining internal rank by one. Any HSPR move on the contracted trees lifts by treating that leaf as the original whole cherry. The target edge remains eligible at the raised rank; if it was incident to the contracted leaf it is now incident to the root of the whole cherry, still below the move rank. A rank swap also lifts: the two corresponding internal ranks remain consecutive, and contraction of the bottom cherry does not change adjacencies between surviving internal vertices. Therefore the eight-leaf route lifts without additional moves, giving the matching upper bound $2+9=11$.

The script uses exact integer operations for move generation and graph reachability. It uses no input files, network calls, or imported graph data.
