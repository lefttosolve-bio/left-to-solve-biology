# A four-point certificate for length seven

**368 ≤ E₄(7,3) ≤ 578.** The upper endpoint improves 582 in
[PR #623](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/623).
It also gives A₄(7,3) ≤ 578 for Hamming distance. The lower endpoint
is xor2k's construction from [PR #510](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/510).
The exact maximum remains open.

The key additional constraints come from looking at two projections at
once. A projection onto four positions has 256 cells. A cell containing
two or three words has zero penalty. For every other occupancy the
penalty is positive. Products of these penalties give inequalities on
sets of up to four words. Keeping separate counts for each possible
overlap of the positions and each disagreement pattern on that overlap
connects the integer restrictions to the four-point semidefinite bound.

Run `python -I run.py` under Python 3.12. The file contains everything
needed. It prints the construction and distance histogram, the upper
bound check, then the interval. Optimized Python is rejected. The proof
uses arbitrary-precision integers throughout.

## Lower bound

The program checks 368 distinct words of length seven over A, C, G, T
in the order from #510. For each pair, the distance between prefixes
of lengths i and j is the minimum of the three possible final alignment
costs

    D(i-1,j)+1, D(i,j-1)+1, D(i-1,j-1)+[x_i != y_j].

The empty-prefix costs are the lengths of the other prefixes. This
recurrence computes edit distance because an alignment gives an edit
script of its cost, and the surviving original letters of any script
occur in order and yield an alignment of at most its cost. The 67,528
distances have counts 7,672, 17,532, 24,890, 14,916 and 2,518 at
distances 3 through 7.

## What the upper bound assumes

Substituting at every differing position costs the Hamming distance,
so minimum edit distance three implies minimum Hamming distance at
least three. Any larger code contains a subset of size M = 579.
Suppose such a Hamming code C exists. All symmetries below act on
Hamming space. No invariance assumption is made about C.

An orbit o describes an unordered set of s ≤ 4 words up to permutations
of the seven coordinates and independent letter permutations at each
coordinate. Let z[o] count subsets of C of this type and let N[o] count
all subsets of the ambient space of this type. Include the empty set
with both counts one. Only sets with distinct words at mutual distances
at least three need be kept. In particular

    z[o] ≥ 0,       sum over size s of z[o] = binom(M,s).

Order the s words temporarily. A column is specified up to letter
permutation by the partition of their indices into equal letters.
The histogram of these column types determines the ordered orbit.
Minimizing over the s! reorderings gives the unordered orbit key.
The verifier enumerates all histograms of total seven, testing each
pair's distance by counting separating columns. For a histogram h
there are 7! / product h_j! column orders. Each column with b blocks
has 4! / (4-b)! letter assignments. Multiply by the number of distinct
histograms under word reorderings and divide by s! to get N[o].

For each type o of size s from 1 through 3, counting one-word extensions
in C gives the equality

    sum_p d(o,p) z[p] - (M-s) z[o] = 0,

where d(o,p) counts ways of dropping a word from type p to obtain o.
The singleton count is M. These identities are the only equality
multipliers used in the certificate.

## Integer projection constraints

Represent the four letters by two-bit vectors. For each frequency u
let Q(u) be the sum over C of the signs (-1) raised to the binary dot
product with u. Write B_k for the sum of Q(u)² over frequencies with k
nonzero positions. Since M is odd, each Q(u) is odd, so B_k ≥ binom(7,k) 3^k.
Expanding the squares gives the sum over ordered pairs of the coefficient
of t^k in (1+3t)^(7-h) (1-t)^h, where h is their Hamming distance.
Indeed the three nonconstant characters sum to 3 on zero and to -1
elsewhere. The code counts distinct unordered pairs twice.

Let n be the occupancy of a cell specified by four positions and a
pattern. Put P(n) = (n-2)(n-3)/2 = 3 - 2n + binom(n,2). It is
nonnegative for every integer n. Summing character squares supported on
a fixed set S of four positions, including the constant frequency,
gives 256 times the sum of n² on S by character orthogonality. Subtract
M² and sum over S to obtain

    20 B_1 + 10 B_2 + 4 B_3 + B_4 - 35 (M-512)(768-M)
      = 512 sum_cells P(n) ≥ 0.

A cell contains at most four words because two different words in it
must disagree at all three remaining positions. Write H_s for the sum
of binom(n,s) over cells. H_0 = 35 times 256. For positive s a subset
of s words contributes binom(f,4) where f is its number of constant
columns. Thus the count of cells of occupancy h equals the nonnegative
sum of (-1)^(s-h) binom(s,h) H_s over s from h to 4 by binomial inversion.

### Two cells

For ordered pairs of distinct cells fix t common positions and h
disagreements among those positions. Sum P(n)P(n') over all such pairs.
There are 13 cases, with 1 ≤ t ≤ 4 and 0 ≤ h ≤ t except (4,0).
The product is nonnegative. To see exactly how `pairs_of_cells` expands
it, choose subsets X and Y of the occupants of the respective cells
of sizes a,b in {0,1,2}. The coefficients for each size are 3,-2,1.
Group the terms by the union X ∪ Y, allowing intersections.

For the empty union the number of cell pairs is 35 times 256 times

    D = binom(4,t) binom(3,4-t) binom(t,h) 3^h 4^(4-t).

Here D counts choices for the second cell given the first. If only
one subset is nonempty, its words determine the pattern on any four
of their constant columns. Multiply by D and count both orientations.

When both are nonempty, let e count columns constant within each
subset, f those constant across their union, and l,r those constant
only within X or only within Y respectively. The common positions can
be chosen in binom(f,t-h) binom(e-f,h) ways. Among positions exclusive
to the first cell take x of the remaining e-t and the rest from l.
The second cell then takes 4-t positions from e-t-x+r. Summing over
x gives precisely the coefficient in the program. Both patterns are
forced. This calculation uses only the union orbit.

### One cell and two words

The 141 inequalities in `anchor` sum P(n) over choices of a cell and
an unordered pair of distinct words A,B from C. Group by their Hamming
distance and five counts in the four selected positions. Where A and B
agree, count matches and mismatches with the pattern separately. Where
they differ, count matches with A, matches with B, and matches with
neither. Sort the two one-sided match counts to remove dependence on
the order of the pair.

For each term of P choose a set J of 0, 1 or 2 occupants and group by
the union of J and the pair. For nonempty J the selected columns must
be constant on J. Their values on J specify the pattern, so the five
categories are known for each eligible column. Selecting the desired
number from each category gives the product of five binomial coefficients
in the code. For empty J, take q positions where the pair agrees and
4-q where it differs. Among the former choose the mismatches, with three
possible letters each. Among the latter choose each one-sided match
set in turn and allow two letters at each remaining position. This
counts every choice once, including cases where J meets the pair.


## Why the matrix tests hold

Average the code over all Hamming isometries generated by the letter
and coordinate permutations above. For the resulting random code let
F(x,y) be the indicator that both ordered words belong, allowing x=y.
The expected outer product of the vector (1,F) is positive semidefinite
(PSD). Its entry at (x,y),(u,v) is the probability that their union
is present. This equals z[o]/N[o] for the union orbit o, or zero for
a forbidden distance. This follows by transitivity and the fact that
the number of included subsets of each type stays fixed. The same rule
holds for entries against the initial constant, using the empty index.

The verifier uses 325 smaller PSD matrices obtained by testing this
outer product on explicit vectors. Here are details to justify the
construction independently of completeness of the block decomposition.

* Local vectors are the 4 by 4 matrices in `build_B_pure`, indexed by
  the ordered letters at one coordinate. They come in four lists of
  lengths 2,3,1,1. Tensor products over the seven positions give vectors
  indexed by ordered word pairs.
* Use consecutive groups of coordinates of sizes specified by `nvec`.
  For each group use its corresponding list of vectors. Arrange those
  coordinates in the boxes of the partition chosen for this group.
  A tableau labels each box by an index in the list.
* Sum over all distinct rearrangements of the labels within each row,
  then alternate the positions within each column (sum over permutations
  with their signs). Divide by the square root of the product of the
  column height factorials. This specifies one real test vector per
  tableau. Across groups take tensor products. Any sublist of test
  vectors gives a PSD matrix, so the parity, distance and tableau filters
  need only select a consistent list for both axes.
* In the block for one row of length seven using the first list, also
  include the constant. That list is the identity matrix and its
  off-diagonal complement. A tableau in this row gives the indicator of
  ordered pairs at distance t. Thus the coefficient against the constant
  counts 4^7 binom(7,t) 3^t such pairs before multiplying by their
  inclusion probability. The constant against itself is 1.

### Computing entries

Introduce a formal variable for each of the 15 equality partitions of
four letters. For two local vectors b and c, form the linear polynomial

    X(b,c) = sum_{i,j,k,l} b[i,j] c[k,l] variable[partition(i,j,k,l)].

For tensor products multiply these polynomials. Each monomial records
the histogram of the four words' columns. Evaluating a monomial means
merging identical words, rejecting forbidden distances and returning
the orbit inclusion probability. Extend this rule linearly. Expanding
the product shows it gives exactly the expected bilinear form on the
two vectors.

With the column alternations, a column of height r contributes a
determinant of X entries. In the double sum over permutations each
relative permutation occurs r! times with its sign. The two vector
normalizations cancel this factor. Repeated labels on one side give
zero. For the row rearrangements, `compute_p_tau_sigma` groups columns
of the same height by their two ordered label tuples. If there are m
such columns and the tuple-pair multiplicities are k_j, the number
of assignments is m! divided by the product of k_j!. The recursion
uses the prescribed label counts in every row and multiplies these
multinomial factors across heights. This proves the determinant formula
used by the program. Only the upper triangle is needed because the
evaluated matrix is symmetric.

The main speedup is to contract the blocks with the certificate matrices
before expanding X. There are 15 local X entries across the four lists.
Treat them as separate variables, add the weighted determinant products,
then substitute one linear form at a time by Horner's rule. The low
45 bits of a monomial key store the original exponents and the next
45 store the substituted exponents. All degrees are at most seven, so
three bits per exponent suffice. Finally `monomial_to_orbit` performs
the merging and distance tests above.

## Exact contradiction

`CERT` is compressed decimal integer data. It gives the block count,
then a dimension and upper triangular entries in row order for each
symmetric matrix, then the scalar multipliers in program order.
`check_pd` uses fraction-free elimination with exact divisibility checks.
Each pivot is the next leading principal determinant by the bordered
minor identity. Their strict positivity proves positive definiteness by
Sylvester's criterion. The inner product with the corresponding PSD
test matrix is therefore nonnegative.

Sum these matrix inner products, the inequalities with nonnegative
multipliers and the equalities with signed multipliers. Clear denominators
by the least common multiple of all N[o]. The result is a nonnegative
linear form with integer coefficients c[o] on the counts z[o]. Its
upper bound, using only the known total counts at each size, is

    sum_{s=0}^4 binom(M,s) max_{o of size s} c[o] = -2488240498656846261492387193431457493286912.

This is strictly negative, a contradiction. In particular no feasibility
tolerance, floating-point eigenvalue test or optimizer needs to be
trusted. The numerical search used a primal-dual semidefinite solver
and linear programming to choose multipliers. The verifier recomputes
the complete inequality from the integers alone.

## Sources and credit

[Abraham Yeung's table](https://abrahamyeung.com/edit-codes/) gives
364 to 614 for this cell, following [Sheridan Houghten's table](https://www.cosc.brocku.ca/~shoughten/quaternaryedit.html).
[Brouwer's Hamming table](https://aeb.win.tue.nl/codes/quaternary-1.html)
lists the four-point upper bound 596. See Gijswijt, Schrijver and Tanaka
(2006), New upper bounds for nonbinary codes based on the Terwilliger
algebra and semidefinite programming, for the three-point method, and
[Litjens, Polak and Schrijver (2017)](https://pure.uva.nl/ws/files/18180612/Semidefinite_bounds_for_nonbinary_codes_based_on_quadruples.pdf)
for the four-point method used here.

The orbit, basis, tableau, determinant and containment routines adapt
[PR #558, marko-vasic-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/558),
which proved 170 at length six. The new certificate is for length
seven. [PR #459, mrcoven94-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/459)
and [PR #470, mrcoven94-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/470)
developed the earlier projection bounds. [PR #623, mrcoven94-4](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/623)
supplied the starting bound, construction transcription and distance
checker. The 368 words are from [PR #510, xor2k](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/510),
following 365 in [PR #61, chambersmason](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/61).
Related work on other cells includes [PR #237, evnsnclr](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/237)
on length six and distance four, and [PR #616, mrcoven94-3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/616)
on length nine and distance five.
