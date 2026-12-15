# Four-state perfect phylogeny on finite taxa

**Proposed result for mathematical review.** For complete, unordered characters with at most four observed states, the proposed minimum locality threshold is **five**. This submission contributes a Lean formalization of the reduction, including a direct seven-column argument, and a replay of the two remaining finite checks. It makes no numerical claim under the larger-obstruction contract.

[Review package at its immutable commit](https://github.com/bigdog69-lab/left-to-solve-biology/tree/5ead46d5822e4291b7c0cc372394dacaba4da564/verification/four-state-locality) · [Lean source](https://github.com/bigdog69-lab/left-to-solve-biology/blob/5ead46d5822e4291b7c0cc372394dacaba4da564/verification/four-state-locality/FourStatePhylogeny.lean) · [Finite replay](https://github.com/bigdog69-lab/left-to-solve-biology/blob/5ead46d5822e4291b7c0cc372394dacaba4da564/verification/four-state-locality/replay.py) · [Kernel dependencies](https://github.com/bigdog69-lab/left-to-solve-biology/blob/5ead46d5822e4291b7c0cc372394dacaba4da564/verification/four-state-locality/results/lean.log)

## What the formal proof establishes

A rooted tree is represented by its family of descendant taxon sets. The parent of a nonroot vertex is its least strict superset. Singletons represent leaves. Connectivity requires the vertices of each state to contain the two paths to a common ancestor for every pair they contain. Internal taxa can be moved to pendant leaves carrying their original labels. Suppressing unary segments and pruning unused branches preserves the condition. The theorem `compatible_iff_tree` proves equivalence to separating all state pairs by one noncrossing system of cuts. It includes the step of extending the labels over unassigned vertices.

The following claims are proved without any numerical hypotheses.

- `sharp` checks the six-taxon example with five characters, including every deletion. Thus testing four cannot suffice.
- `bounded_iff` proves that five-locality implies compatibility on all finite instances if and only if it does so on 6 through 9 columns with at most twice as many taxa as columns. The reduction may change the entries. It gives existence of a bounded counterexample if any counterexample exists.
- `full_arity_reduction` reduces a deficient minimal five-column obstruction to at most eight taxa. Here deficient means at least one character uses fewer than four states.
- `Binary.compute_spec` identifies the outputs of the executable Lean cluster recursion with the inclusion-minimal rejection sets. `Binary.search_iff` relates the exhaustive reference algorithm on a finite pool to the search predicate. The optimized Python and C++ programs are separate implementations.

The main theorem `four_state_threshold` takes two explicit finite hypotheses. `EightTest` says that a five-column minimal obstruction on eight taxa uses all four states in its first column. `TwelveTest` says that a five-local table of nine columns on twelve taxa is compatible. Column permutation and row or column duplication cover the smaller sizes needed in the proof. The formal proof from these inputs establishes the least threshold for arbitrary finite taxa and characters.

## A direct bound for seven columns

Minimize a five-local failure by number of columns, number of taxa and total observed arity. Each taxon must appear as a singleton somewhere. Every essential column has at least two nonsingleton states. Given the eight-taxon input, each fixed merger of a singleton into another state is permitted after at most three omissions of other columns. These are `singleton_required`, `essential_states`, `eight_full` and `merger_bound_of_full_arity`.

Suppose there are seven columns and at least thirteen taxa. At most one column has fewer than two singletons, and that column has one. At least twelve taxa occur as singletons exactly once. Choose a column i with two such private singletons x and y. If the exceptional column has a class missing at most five taxa, require both x and y in that class. In that case the total singleton budget is thirteen, every occurrence is private, and at least eight eligible taxa remain. Pigeonholing gives the required pair.

Write A and B for the other states in i. For any pair of other columns and either of x and y, one can place that taxon on either side of an A–B separating cut in some display retaining all three columns. Indeed at least four omissions retain the three, while the opposite fixed merger is possible in at most three. The placements for x and y need not occur in a common display.

Connectivity of states avoiding y supplies a column for each direction. The two states at x and y are distinct and each reaches exactly one of A and B, or x and y form one state and a second state spans A and B. At least one column distinguishes x and y. The formal case analysis is in `Pivot.directions` and `Pivot.distinguish`.

For two suppliers, take their two relevant nonsingleton states each. The two unions must meet away from x and y. One supplier has two singletons, so its union misses at most two taxa. If no such intersection existed, the other union would have size at most four. That column also has a singleton, hence its remaining state would miss at most five taxa while avoiding x and y, contrary to the choice of the pair. This is `traces_meet`.

At a shared taxon, opposite directions or a spanning state combined with opposite reaches would force crossing separators. If one supplier sends both singleton states to the same side, either the other supplier forces a fixed placement or the two unions would miss one another away from x and y. The proof `seven_bound` checks all of these alternatives. It follows that the seven-column case needs at most twelve taxa. Six columns need at most twelve by the singleton count. Eight or nine columns have at most one singleton per column by the merger bound. The unconditional reduction handles larger first failures.

## External finite computations

A pivot is left out to obtain a compatible reference display. On each display accepting the pivot, record the reference columns it rejects. The other columns of a minimal obstruction form a minimal hitting set for these rejection sets. Each selected column must have its own private hit. Inclusion-minimal rejection sets suffice, since the parent rejection set is the union of both child sets with the incoming edge rejections. For the larger run one can choose any minimum-support pivot. `Cover.eight_iff`, `Cover.twelve_iff` and `threshold_from_covers` give the exact formal bridge.

| Input | Local replay |
| --- | --- |
| Eight taxa | Python found no minimal cover of size four for a deficient pivot across 11 distinguished-leaf shapes and 11,154 rejected pivots. A C++ cross-check found none on all four unrooted shapes, with 511 nontrivial dual searches. |
| Twelve taxa | The pinned dual solver found no minimal cover of size at least five across 37 unrooted shapes, 2,203,493 pivot orbits and 1,916,109 nontrivial cover checks. All records matched the reference. |

The two C++ cover procedures share the preceding enumeration. A triangulation cross-check agreed on all 4,736 sampled projection decisions. The full enumeration and its implementation remain outside the Lean kernel. The formal reduction uses no added axioms. The separate scripts, hashes, execution logs, version pins and reproduction commands are in the review package. The optional nine-leaf replay also agreed.

## Attribution

This work builds on [Jerry1-cell's revision 6 in #312](https://github.com/Jerry1-cell/left-to-solve-biology/blob/b67880c07282cfcc116ee66990d2d7070c4daf87/notes/perfect-phylogeny-local-obstructions-four-states/Jerry1-cell-1.md), [ururk's #336](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/336), [npnelson's #551](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/551) and npnelson's singleton argument in desk note 2400. The eight-taxon Python run uses ururk's parameterized search. The twelve-taxon solver and reference results are [retiredrats' pinned work](https://github.com/retiredrats/left-to-solve-biology/tree/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers), building on [Wu and Peng](https://doi.org/10.5281/zenodo.24711093). The grid is due to [Habib and To](https://arxiv.org/abs/1105.1109) and also appears in [Shutters, Vakati and Fernández-Baca](https://arxiv.org/abs/1205.5779). Prepared with OpenAI Codex. The claim here concerns locality only, leaving classification of the extremal tables separate.
