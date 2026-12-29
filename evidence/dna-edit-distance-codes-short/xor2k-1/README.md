# A 368-word quaternary code of length seven

The explicit set C in `run.py` proves **E₄(7,3) ≥ 368**. This addresses
the secondary target of 365 in the verification note. The singleton
interval [368,368] gives the cardinality of this construction. The
maximum remains undetermined.

## Construction

I searched for unions of orbits under reversal and the simultaneous
letter permutation (A G C T), in cycle notation. Both maps preserve
edit distance because they take alignments to alignments of equal cost
and have inverses with the same property. They commute. I discarded
orbits with an internal distance below three and joined two remaining
orbits by an edge if their union contained a violating pair. A tabu
search on this graph inserted an orbit and removed its conflicting
neighbors, using orbit size as weight. The resulting set consists of
42 orbits of size eight and eight of size four. All words are given
explicitly so the certificate is independent of the search and symmetry.

## Exact verification

For each unordered pair x,y let F(i,j) denote the minimum cost to edit
the first i symbols of x into the first j symbols of y. Empty prefixes
give F(i,0) = i and F(0,j) = j. For positive indices, using one-based
symbol positions, the recurrence is

    F(i,j) = min(F(i-1,j) + 1,
                 F(i,j-1) + 1,
                 F(i-1,j-1) + [x_i ≠ y_j]).

Indeed, surviving original letters retain their order under edits.
Aligning them with their final counterparts charges at most the script
cost, since each missing original needs a deletion, each new letter an
insertion and each changed survivor a substitution. Conversely every
alignment can be implemented at its stated cost. Its last column consumes
a letter of x alone, a letter of y alone, or both. Removing this column
gives the three cases above, and appending it to an optimal prefix
alignment attains the corresponding cost. Induction therefore proves
the integer recurrence exact.

The verifier checks length, alphabet and uniqueness, then evaluates
F(7,7) with two rows for each of the 368 × 367 / 2 = 67,528 pairs.
The counts at distances 3 through 7 respectively are 7,672, 17,532,
24,890, 14,916 and 2,518. The program checks the minimum and total
before emitting the list size as both endpoints. No external data or
floating-point operations enter the proof.

The comparison value 364 comes from the problem statement citing
Yeung (arXiv:2609.39081) and the table at
https://abrahamyeung.com/edit-codes dated 5 December 2026.
