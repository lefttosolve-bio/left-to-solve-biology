# A 104-word quaternary edit code of length nine and distance five

The new result is **E₄(9,5) ≥ 104**. [Abraham Yeung's table](https://abrahamyeung.com/edit-codes/)
lists 100 to 384 for this cell in its 5 December 2026 update. The
construction adds four words to the record size, a 4% increase. It also
has a local rigidity property. Every different code of size at least
104 and distance at least five omits at least seven of these words.

The interval in `claim.json` encloses the maximum, **104 ≤ E₄(9,5) ≤ 384**.
The upper endpoint uses a published bound as described below. The maximum
remains open. This is a length-nine extension of the benchmark in
[dna-edit-distance-codes-short](https://lefttosolve.com/biology/p/dna-edit-distance-codes-short).
The problem's online verification contract explicitly lists lengths six
and seven. Acceptance of this extra cell would require maintainer review.

## Reproduce the certificate

Run `python3 -I run.py` with Python 3.12. Only the standard library is
needed. The first JSON line gives n, d, all 104 words and their pair
histogram. The second gives the counts for the local rigidity check.
The last line gives the claimed interval. The program rejects optimized
mode. All calculations use integers. No input files or network access
are required.

## Construction

I searched for unions of orbits under two transformations. The first
reverses the word and applies the letter cycle (A C G T). The second
reverses the word and interchanges C and T, leaving A and G fixed.
Both transformations preserve alignment cost and are invertible. They
generate a group of order eight. Their product is a letter permutation
without reversal.

The offline C++ search discarded orbits with internal distance below
five. Two remaining orbits conflicted if any of their cross pairs were
too close. The graph had 13,143 vertices and 51,405,226 undirected
edges. A randomized tabu search inserted an orbit, removed its conflicting
neighbors and temporarily prevented their reinsertion. It varied the
relative search weights of short orbits across restarts and recorded
solutions by actual size. The successful run started without a code
and used seed 971. The witness has ten orbits of size eight and six of
size four. The verifier uses the explicit list, so neither the search
graph nor the symmetry assumption enters the proof.

## Pair verification

The verifier checks the length, alphabet and distinctness of every
word. For each unordered pair it computes the edit distance of all
prefix pairs, storing two rows. The distance to an empty prefix is
the length of the other prefix. The recurrence for positive lengths is

    D(i,j) = min(D(i-1,j) + 1, D(i,j-1) + 1,
                 D(i-1,j-1) + [x_i != y_j]).

Surviving letters retain their order, so a sequence of edits induces
an alignment of no greater cost. Each alignment also gives an edit
sequence of its cost. The recurrence considers all three possible last
columns of the alignment and is exact by induction.

| Distance | Pairs |
| ---: | ---: |
| 5 | 1,562 |
| 6 | 1,870 |
| 7 | 1,244 |
| 8 | 548 |
| 9 | 132 |
| Total | 5,356 |

## Upper endpoint and its source

The sole external mathematical input is $E_4(7,5)\le24$, recorded by
Sheridan Houghten in August 2006 in item 5 of the improvements below
[her quaternary table](https://www.cosc.brocku.ca/~shoughten/quaternaryedit.html).
That item also reports the length-nine consequence. The program uses
this published length-seven bound without replaying its original proof.

Partition any length-nine code by its first two letters. In each class
a script editing one seven-letter suffix to another can leave the
common prefix untouched. A suffix distance below five would therefore
contradict the distance of the full words. Each class has at most 24
members. The verifier computes $4^{9-7}\cdot24=384$. The construction
and local rigidity checks are independent of this published input.

## Exhaustive check of exchanges of up to six words

Write C for the construction. For any word v, its neighborhood N(v)
is the set of indices of words in C at distance at most four from v.
A new word can join a retained subset of C only if every member of its
neighborhood was removed.

The verifier represents sets of length-nine words by integers, with
one bit for each of the 262,144 base-four indices in A, C, G, T order.
At a position with s suffixes, each symbol repeats for s consecutive
indices with period 4s. Dividing the all-ones integer by $2^{4s}-1$
gives the geometric sum that repeats the mask of s bits in each period.

For each fixed word in C the verifier uses the same edit recurrence
on all possible second words in parallel. A bit in cell (i,j,k) means
that the prefix distance is at most k. A matching diagonal predecessor
can keep k. Each of the three predecessors can use budget k minus one
when k is positive. Including equal letters in the latter diagonal
case is harmless because the matching case already includes them.
The resulting mask represents distance at most four. For each mask
the verifier updates disjoint sets of exact neighborhood sizes in
descending order. Sizes above six can never decrease.

| Neighborhood size | Words |
| ---: | ---: |
| 0 | 0 |
| 1 | 104 |
| 2 | 8 |
| 3 | 212 |
| 4 | 1,460 |
| 5 | 5,704 |
| 6 | 15,540 |

The 104 singleton cases are precisely C. Group the remaining candidates
of sizes two through six by their exact neighborhoods.

Suppose a different code of size at least 104 omits at most six words
of C. Its new words have neighborhoods contained in the omitted set.
Join two new words whenever their neighborhoods intersect. The unions
of neighborhoods in different connected components are disjoint.
The number of new words is at least the number omitted, hence at least
the sum of the union sizes. Some component must contain at least t
new words for its union of size t, where $2\le t\le6$.

Every such union can be built by starting with one neighborhood and
adding neighborhoods in connected order. A step that adds no indices
can be skipped. The verifier starts with all distinct neighborhoods
and processes unions by increasing size. For sizes a and b, an
intersecting pair with union size at most six shares at least
$\max(1,a+b-6)$ indices. Indexing by subsets of exactly that size
finds every possible extension. Containment gives a union already
present. A neighborhood of size six likewise cannot enlarge a union
within the limit except to itself.

For each resulting union S of size t, collect every outside word whose
neighborhood is contained in S. If there are at least t, the verifier
checks every t-subset and requires a pair at distance below five.
These checks find no possible component of the required size.

| t | Distinct unions | Unions with at least t candidates |
| ---: | ---: | ---: |
| 2 | 8 | 0 |
| 3 | 196 | 0 |
| 4 | 1,720 | 4 |
| 5 | 12,204 | 72 |
| 6 | 101,318 | 1,700 |

This proves the exchange property without imposing any symmetry on
the proposed replacement words. It gives no global optimality claim.

## Related work

The prescribed symmetry search follows the approach in
[Yeung's benchmark and code archive](https://abrahamyeung.com/edit-codes/).
The six open contributions reviewed concern shorter lengths.

- [#459, mrcoven94-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/459) gives upper bounds at lengths six and seven for distance three.
- [#470, mrcoven94-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/470) tightens the length-six upper endpoint to 171.
- [#558, marko-vasic-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/558) tightens that endpoint to 170.
- [#510, xor2k](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/510) constructs 368 words at length seven and distance three using orbit search.
- [#237, evnsnclr](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/237) gives a native search proof for length six and distance four.
- [#61, chambersmason](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/61) constructs 365 words at length seven and distance three.
