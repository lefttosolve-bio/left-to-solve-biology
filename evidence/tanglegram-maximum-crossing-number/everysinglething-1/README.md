# Exact tanglegram minima at two consecutive powers of two

For the [maximum crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number)
I obtain the following lower bounds. The interval in claim.json is
the exact layout minimum for the first matching. The same run certifies
the second matching as a supplementary result.

| Leaves | Minimum crossings | Improvement over the published dyadic construction |
| ---: | ---: | ---: |
| 16,777,216 | 70,368,716,311,968 | 76,991,904 |
| 33,554,432 | 281,474,920,848,712 | 162,241,864 |

The first increases the minimum in [darbybailey's PR 1162](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1162)
by 272. The improvements in the final column use the construction
of [Czabarka, Liu and Székely](https://doi.org/10.37236/12194).
The maximum over arbitrary trees and matchings remains open.

The new components are two sets of 32 binary labels, a direct count
by syndrome and weight for this layer, and a second instance with an
unpaired central layer. I found the labels by simulated annealing on
the switched score and a high moment of large scores, starting from
random labels and variants of the earlier set. No search heuristic
is used for verification.

## Reproducing the arrays

Run `python3 -I run.py > results.txt` with NumPy. A local run took
about 13 seconds at peak memory below 1 GB. Each line beginning with
`{"height"` contains two parent arrays and a matching in the lossless
format below. To obtain the first triple in raw form run

```sh
grep '^{"height":24,' results.txt | python3 -I run.py --expand > height24.bin
```

Replace 24 by 25 for the other triple. The binary format is consecutive
little-endian unsigned 32-bit integers. Each parent array has length
$2n-1$ and lists parents for vertices $1,\ldots,2n-1$ in that order.
The parent of $i$ is $\lfloor i/2\rfloor$ including the root sentinel
zero. Leaf $x$ means vertex $n+x$. The last $n$ integers give the
matching $y$ in increasing order of $x$, both indices zero-based.

The compressed record stores this heap convention, height $h$, and
one table per depth $d\le(h-1)/2$. Each entry supplies a base width
and the base64 encoding of XZ-compressed row-major bits packed low
bit first, padding the last byte with zeros. There are $2^d$ rows.
Repeat columns cyclically to the required width. The decoding rule
for the matching follows.

## Why this gives the exact minimum over layouts

For $d+e=h-1$, use the indicated table $A$ when $d\le e$ and the
transpose of the exchanged table otherwise. Require

$$x_{d+1}\oplus y_{e+1}=A[x_{1:d},y_{1:e}].$$

Words have length $h$, most significant bit first, with bits numbered
from one. Given $x$, compute the bits of $y$ in increasing order.
More generally, prefixes of lengths adding to $h$ determine exactly
one match. Starting with those prefixes, the equations determine
each subsequent left bit from the right prefix and the left bits
so far, and conversely determine the remaining right bits. This
proves bijectivity and gives exactly $2^{h-j}$ matches at prefix
sum $j\le h$, and at most one for $j>h$.

Partition pairs of matching edges by the two lowest common ancestors.
For each node pair, place the four child-intersection sizes in a
two-by-two matrix. In natural order its determinant counts agreeing
pairs minus crossing pairs in this part. A node flip negates the
contribution. At depth sum below $h-1$ the entries are equal, and
above $h-1$ there is at most one match. At equality, the two matches
occupy opposite corners with determinant $(-1)^A$.

A node therefore interacts with only one depth on the other tree.
All blocks optimize independently. Writing $M=(-1)^A$ entrywise,
the maximum agreement minus disagreement for one is

$$S(M)=\max_{u\in\{\pm1\}^{\text{rows}}}\|u^T M\|_1,$$

since the signs on columns can be chosen last. Transposing preserves
this score, and repeating all columns multiplies it by the repetition
factor. Subtract the sum of scores from $\binom n2$ and divide by two
to get the minimum. The following includes repetitions but counts
each transposed pair just once.

| Depth | Height 24 | Height 25 |
| ---: | ---: | ---: |
| 0 | 8,388,608 | 16,777,216 |
| 1 | 4,194,304 | 8,388,608 |
| 2 | 3,145,728 | 6,291,456 |
| 3 | 2,293,760 | 4,587,520 |
| 4 | 1,647,360 | 3,294,720 |
| 5 | 1,174,688 | 2,348,856 |
| 6 | 852,416 | 1,704,832 |
| 7 | 655,360 | 1,310,720 |
| 8 | 491,520 | 983,040 |
| 9 | 368,896 | 737,792 |
| 10 | 262,144 | 524,288 |
| 11 | 196,608 | 393,216 |
| 12 | absent | 262,144 (central, counted once) |

Thus the two subtractions from $n(n-1)/4$ are 23,671,392 and
47,473,336 respectively.

## The 32-row layer

Take $k=h-6$ and $b=31-k$. The row labels are the $k$ unit vectors
followed by the $b$ entries of LABELS[k] and then zero. Each of the
$2^k$ columns is the list of inner products modulo two of a vector
with those labels. For an arbitrary 32-bit mask $z$, define its
syndrome to be the middle $b$ bits XOR the middle labels applied
to the first $k$ bits, with the syndrome of the last basis vector
chosen so the all-ones word has zero syndrome. Equivalently first
complement the entire mask if its final bit is one, then apply the
middle-bit formula.

All columns and complements have zero syndrome. These words are
distinct by the basis rows and last row. They fill the kernel since
the middle coordinates give rank $b$. Thus adding a row mask to all
columns and their complements gives its entire syndrome class. Each
complementary pair contributes the same absolute sum twice.

Start with a single count at syndrome zero and weight zero. For
each bit, add to each old count a copy in the bin obtained by XOR
with that bit's syndrome and increasing weight by one. This counts
all $2^{32}$ masks exactly once. If $D(s,j)$ denotes the final counts,
the score at syndrome $s$ is $\sum_j D(s,j)|16-j|$ after removing
the factor of two. Maximizing over the 8,192 or 4,096 syndromes gives
the two depth-five entries above. A maximizing syndrome placed in
the middle coordinates supplies actual row signs. Every claimed
score in the table is also checked by evaluating a witness directly.

## Bounds for the other layers

Here is the verification of the underlying constructions from PR 1162.
The code independently constructs and checks these layers.

### Complete and square matrices

At depths through four, use every column modulo complementation.
All inputs merely permute the classes. With $r$ rows the score is
$\tfrac12\sum_j\binom rj|r-2j|$. Write $H_m$ for the Walsh sign
matrix indexed by binary words and given by character evaluation.
Its norm is $\sqrt m$ by orthogonality. If $m=2^{2a}$, the signs
$(-1)^{u\cdot v}$ on pairs of $a$-bit words transform with constant
magnitude $2^a$, by summing over $v$ first.

The 32-square $B$ comes from a Williamson matrix of order 36.
The code constructs the four symmetric circulants and checks
orthogonality with squared norm 36. Restricting to indices not
divisible by nine and transposing gives norm at most six. The
displayed input in restriction() attains magnitude six throughout.
For any square sign matrix of order $r$ and norm at most $q$, the
score is at most $rq$ by Cauchy–Schwarz. A constant output magnitude
$q$ attains this. Tensoring multiplies the norm bounds and preserves
such witnesses. Use $H_{1024}$ at depth ten, $H_{64}\otimes B$ at
eleven and $H_{4096}$ in the central layer of height 25.

### Paired columns

From two independently chosen columns of a given matrix stack one
above the other, including both relative signs. For fixed signs
on each half, let $X,Y$ be the absolute column sums for independent
uniform choices. The average magnitude in the stacked matrix is
$E\max(X,Y)$, by adding the absolute sum and absolute difference.

For independent nonnegative finite variables with both second
moments at most one, this expectation is at most $5/4$. Here are
details of the moment bound used in PR 1162. If one vanishes use
Cauchy–Schwarz. Otherwise scale each second moment up to one. Holding
one distribution fixed, the objective is linear in the other.
With mass and second moment fixed, an optimum on its support uses
at most two points, since three positive masses admit a nonzero
perturbation preserving both constraints. Move in the nondecreasing
direction to eliminate a mass, and do this for both distributions.

Let $X$ have the smaller minimum. If it takes two values, moving the
lower to zero cannot hurt since $Y$ always dominates that value.
Increase the other to recover the second moment. Thus $X$ equals
$1/\sqrt p$ with probability $p$ and zero otherwise, also allowing
$p=1$. Given $Y=y$, the conditional objective is
$\max(y,\sqrt p+(1-p)y)$. Subtract $\lambda y^2$ and complete the
square in each branch. The expectation is bounded above by

$$\lambda+\max\{1/(4\lambda),\sqrt p+(1-p)^2/(4\lambda)\}.$$

When $p\le(3-\sqrt5)/2$, take $\lambda=(1-p)/2$.
Then $\sqrt p(2-p)\le 1\le 2(1-p)$, so the second branch gives
$1-p+\sqrt p\le5/4$. Otherwise put $\lambda=\sqrt p(2-p)/4$.
The branches coincide and $1/4\le\lambda\le1/2$, giving the bound
by convexity on that interval.

At depths seven and eight pair $H_4\otimes D$ with itself, taking
$D=H_{16}$ or $B$ and $q=4$ or $6$. Its norm is at most $2q$,
so each second moment is at most $4q^2$. The mean is bounded by
$5q/2$. Tensor a flat witness for $D$ with a flat witness for
$H_4$ on one half and all positives on the other. This gives
constant $2q$ versus $4q$ on a quarter of columns and zero
elsewhere, achieving equality.

### The 64-row layer

Concatenate copies of $H_{32}$ with all eight toggles of the first
three rows and use the paired construction. To enumerate possible
distributions for one half, first replace the three affected input
signs by zero. Multiplication by a signed character permutes Walsh
magnitudes. On the first 16 positions choose five nondeleted sites
on which signed characters realize all 32 assignments, verified
by counting their distinct restrictions. Normalize these sites
to positive. The other half of 16 is still arbitrary.

Compute all indexed absolute Walsh spectra of 16 signs, fixing
one sign by overall negation. For each normalized first half and
each such second spectrum, the sorted full spectrum is given by
the sums and absolute differences of corresponding magnitudes.
This works since each pair contributes both relative signs. There
are 283 sorted spectra. At each magnitude $a$, restoring the three
signs gives $|a+3-2j|$ with multiplicity $\binom3j$, independent
of the initial signs. For each pair of histograms the sum over
all entries of twice their maximum, weighted by the counts, is
exactly the paired score. Its largest value is 852,416.

### The 512-row layer

Start with 16 Walsh matrices of order 32. In each of four rounds
match the columns of each sibling pair bijectively. Replace each
matched pair $u,v$ by the stacks $(u,v)$ and $(u,-v)$. MATCH gives
the permutations from the earlier witness in breadth-first order.
Child columns are sorted as integers with the first sign the low
bit and normalized to start positive. The input mask INPUT512
attains 11,528.

For the upper bound propagate arbitrary column signs back through
these joins. A pair of parent weights $p,q$ sends $p+q,p-q$ to
the children. Divide once by two at the top, giving exactly one
unit magnitude per initial pair. The two size-256 lists therefore
have complementary binary histograms. Each further round doubles
the squared norm. At the leaves the combined squared norm is
2,048 and all magnitudes are integers at most eight.

For a leaf sort its absolute Walsh transform $a$ and magnitudes
$w$ in decreasing order. Rearrangement bounds the contribution
after division by two by $a\cdot w$. Define the deficit

$$F=3072+\sum_i(24w_i^2-17a_iw_i).$$

The program computes all 40 spectra by the same half enumeration
as above, this time with no deleted sites. It verifies $F\ge0$
even with separately optimized entries. For score $s$, summing
over leaves gives $\sum F\le98304-17s/2$. Hence $s\ge11528$
would require total deficit at most 316.

Enumerate sorted weights with deficit at most 112, pruning by
the sum of the individual minima still available. Store the
smallest deficit per histogram. Combine siblings from the bottom
up. For child weights bounded by $r$, paired magnitudes $i,j$
must have the same parity and $i+j\le r$, since the parent
magnitudes are $(i+j)/2$ and $|i-j|/2$ and bounded by $r/2$.
Match left weights of at least two in descending order with every
permitted partner, requiring ordered partners only among equal
left weights. For remaining zeroes and ones the partner parity
determines the left weight. Minimizing the sum of deficits per
resulting histogram relaxes any sign or permutation restrictions,
so it gives a valid lower bound on deficit.

At cutoff 112 the numbers of histograms for 32, 64 and 128 rows
are 4,857, 1,450 and 91. The smallest deficit at 128 is 68.
Omissions have larger deficit by nonnegativity. Thus each of four
128-row subtrees in a putative total of at most 316 has deficit
at most $316-3\cdot68=112$, justifying the cutoff. A final merge
to 256 rows with cutoff 224 leaves 19 histograms. The least summed
deficit of complementary histograms is 316. This proves the
upper bound 11,528.

## Direct check, arithmetic and credit

The program decodes the printed records, checks the tree parents
and both matching involutions, and constructs the optimizing layout
from the signs on each root-to-leaf path. It checks the ranks are
a permutation. On the right ranks in left order, count inversions
by stable binary partitions from the most significant bit down.
Within a group of size $2m$ there are $m$ zero next bits. Each
zero's distance from its position in the stable zero-first order
counts earlier ones. Sum their indices and subtract the indices
they would occupy at the start of each group. Partitioning all
groups simultaneously preserves their contiguity. Every inversion
contributes once, at the first differing bit.

All computations are exact. Sign products use at most 4,096 terms
in signed 32 bits, or at most 36 in signed 16 bits. Histogram counts,
scores and rank sums fit signed 64 bits (even $2^{32}\cdot32$
and $2^{50}$ fit). Index arithmetic uses unsigned 32 bits for
at most 26-bit indices. Larger masks and deficit arithmetic use
Python integers.

The matching framework, moment inequality, auxiliary blocks,
512-row witness and deficit proof are due to or described by
[darbybailey, contribution 7](https://github.com/darbybailey/left-to-solve-biology/tree/69002014a703c92b18cc67bb2d9de101c6183668/evidence/tanglegram-maximum-crossing-number/darbybailey-7)
and the work credited there. Related earlier contributions include
[PR 260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260)
and [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294).
The present verifier reconstructs the constructions from their
mathematical data. Prepared for PythonProgrammer77 with Codex,
model gpt-6.3-astra.
