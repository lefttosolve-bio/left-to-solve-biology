# Deleting any one match from an 8,192-leaf tanglegram

The submitted pair has **8,191 leaves and minimum crossing number 16,756,475**.
This gives γ(8191) ≥ 16,756,475. The singleton interval concerns the minimum
for these two trees and this matching. The maximum over all such triples
remains open. This size is beyond the small exhaustive checker and needs
maintainer review.

The same minimum holds for **every** choice of the deleted match in this
construction. The argument below explains why the losses in different
blocks can be optimized simultaneously. It uses character orthogonality
and column translations, so it needs no per-deletion search.

## Construction and credit

Start with the complete trees, digital bijection and shift generators of
[green87945-1, PR 260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260).
That entry credits NickPlaysCrypto for the digital rule and woud420 for
shifted Walsh columns. [PR 1263](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1263)
studied a single deletion at size 1,023 from a different seed. The program
here recomputes the block maxima, constructs a minimizing layout and
counts inversions using only Python integer arithmetic.

Label each side independently by the 13-bit paths from its root. The
function partner reads x from low bit to high bit, appending output bits
from high to low. With t output bits already written and k = 12 − t,
XOR the current input bit with a table entry indexed by the k higher
input bits and the t earlier output bits. Delete x = 0 and its partner
0, and suppress both unary parents. Run python3 -I run.py. The first line
gives the two Newicks (labels 1 through 8191), the right partner of each
left label in increasing label order, and two attaining leaf orders.
The last line is the interval.

## Score before deletion

Give each internal vertex a sign +1 for retaining its child order or −1
for swapping. Score a pair +1 for agreement of its two orders and −1 for
a crossing. Its score is its original sign times the signs at the two
lowest common ancestors. Thus minimizing crossings means maximizing
the sum of scores, with total pairs minus score equal to twice the
number of crossings.

Fix left and right prefixes of lengths k and t. If k+t ≤ 13, exactly
2^(13−k−t) matches have those prefixes. Choose the middle 13−k−t input
bits freely. The t low bits are then uniquely recovered in order from
the given output bits and the already known higher input and output
prefixes. For k+t ≥ 13 at most one match is possible.

For k+t < 12 the four child intersections therefore have equal sizes.
The two products counting concordant and discordant pairs cancel.
For k+t = 12 there are exactly two matches, in opposite children on
each side. Their score coefficient is the sign encoded by that table
entry. For k+t > 12 there is no pair. Each depth occurs in just one
nonzero block. Up to transposition these blocks have r rows and 4096/r
columns, r = 2^min(k,t).

## What a deletion changes

Call the vertices on the two deleted paths marked. Keep formal flips
even at the two suppressed vertices, whose choices have no effect.
Only marked-marked entries change. For k+t = s < 12 the deleted match
was paired with exactly 2^(11−s) matches in the opposite child on both
sides. All these pairs had the same sign. Consequently the new entry
has absolute value 2^(11−s). The sum of these absolute values is
Σ(s+1)2^(11−s) = 8178 for 0 ≤ s ≤ 11. We can attain all these upper
bounds at once by ordering the deleted path first at every marked
left vertex and last at every marked right vertex. This makes every
removed pair a disagreement, including the removed pair in each
k+t = 12 block.

Each such block loses exactly one entry. If r = 1 the surviving
maximum is 4095, even with the two marked signs fixed, since every
other column sign is free. For r ≥ 2 let M denote the unpunctured
maximum. Removing a single term raises the maximum by at most one.
We prove that M+1 is attained for any marked cell with the prescribed
disagreement.

The distinct columns form a group under componentwise multiplication,
each with the same multiplicity. Rows are distinct characters of this
group, hence orthogonal (multiplying by a group element on which two
rows differ negates their inner product sum). The program checks all
these hypotheses. In a maximizing assignment every row must contain
a disagreement if M exceeds the number of columns. Otherwise column
signs coincide up to a global sign with that row and orthogonality
gives exactly the number of columns. The only exceptional case is
r = 2, where equal row signs give zero dot product on the mixed column
and we can choose a disagreement there for either specified row.

Multiplying row signs by a column permutes the columns with multiplicity.
Transport the column signs by that permutation. This can move the chosen
disagreement in the marked row to any desired column, including any
copy of a repeated one. Negating both sets of signs together can then
match either prescribed sign at the marked row, and the disagreement
fixes the other sign. This also works for a transposed block. Thus all
blocks attain their bounds under the same marked-path constraints.

## Exact arithmetic and checks

For fixed row signs the optimal score is the sum of absolute column
dot products. Multiplication by a column or by the global negative
leaves this sum unchanged. The program verifies that these operations
realize every pattern on the fixed row positions. We may therefore
enumerate just assignments positive on those positions. At r = 32 this
leaves 24 free signs. For r = 64, orthogonality gives sum of squared
dot products 4096, hence sum of absolute values at most 512 by
Cauchy–Schwarz. The code verifies a quadratic sign vector attains 512.

The enumeration packs the biased dot products 128+d into base 65536
digits. The assembled integer has these digits by linearity, even
though intermediate deltas can be negative. Each d is between −32
and 32. Bit 7 indicates d ≥ 0. For a negative d, complementing the
low seven bits and adding one yields −d. For other lanes retain the
low seven bits. No operation borrows or carries between lanes.
Reduction modulo 65535 sums the absolute values exactly since the
total is at most 4096. Ordinary scalar dot products check every
maximizing vector.

The punctured block maxima are 4095, 2049, 1537, 1121, 817, 633 and
513. Each occurs twice except 513. With the 8178 off-diagonal score,
the maximum is 29195. The program also orders the surviving leaves by
the constructed flips and counts inversions directly, independently
of the score formula. There is no numerical approximation.
