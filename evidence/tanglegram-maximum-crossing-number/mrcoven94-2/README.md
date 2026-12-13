# A 16,384-leaf tanglegram with minimum crossing number 67,083,360

For `tanglegram-maximum-crossing-number`, witness `mrcoven94-2`, the interval in `claim.json` gives the exact minimum over layouts of the specific tanglegram printed by `run.py`. Thus **γ(16384) ≥ 67,083,360**. The maximum over all tanglegrams remains open.

At height 14, Theorem 1 of [Czabarka, Liu and Székely](https://arxiv.org/pdf/2307.04309) gives 67,104,768 − 14 · 4,096 = 67,047,424. This witness gains **35,936 crossings**. Relative to simply doubling the column sets from [PR #460](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/460) and including their transposes, the three largest row sizes save 8, 32 and 40 crossings, respectively.

Run `python3 -I run.py` with Python 3.12. The program uses only standard-library integer operations, rejects optimized mode and needs no input. Its first JSON line gives the two Newick trees, the zero-based right partner of every left leaf, all block maxima in left-depth order and both trees' flips indexed by depth and then by original prefix. The last line is `{"interval": ["67083360", "67083360"]}`.

## The fourteen independent blocks

Each row of this table covers two blocks related by transpose. The mask is for the smaller side, with bit i set for a negative sign at prefix i. The larger side takes a negative sign exactly where the column dot product is negative.

| Left depths | Smaller side × larger side | Maximum per block | Attaining mask |
|---|---:|---:|---:|
| 0, 13 | 1 × 8192 | 8192 | 0 |
| 1, 12 | 2 × 4096 | 4096 | 1 |
| 2, 11 | 4 × 2048 | 3072 | 7 |
| 3, 10 | 8 × 1024 | 2240 | 127 |
| 4, 9 | 16 × 512 | 1624 | 63616 |
| 5, 8 | 32 × 256 | 1232 | 1293027008 |
| 6, 7 | 64 × 128 | 952 | 15052811194885224031 |

Both trees are perfect of height 14. In reference order their leaves are the 14-bit words from 0 to 16383. An internal vertex at depth k is a k-bit prefix. At depths k and t with k+t=13, use the shorter prefix as the row of the indicated table and the longer as the column. A table bit 1 denotes a minus sign.

For left word x, construct its right partner y from the most significant end. When t bits of y are known, put k=13−t. Use the first k bits of x and the first t bits of y to look up the table bit. XOR the (k+1)-st bit of x with the table bit and append the result to y. This consumes the bits of x from last to first.

The program checks bijectivity and reconstructs all 14 · 8192 prefix boxes of depth sum 13 from the completed matching. In each box there is one match per next left bit, and the two next bits differ precisely when the table bit is 1. Hence every box with depth sum 14 contains one match, by splitting a box of sum 13 on either side. A box of larger depth sum contains at most one. At depth sums below 13, all four child boxes have equal counts, by subdividing each to sum 14.

At two internal vertices let a,b,c,d be the counts of matches between their children in row order. Pairs having these two lowest common ancestors have agreement count minus crossing count ad−bc in reference order. Swapping children at either vertex reverses this sign. Every pair has unique lowest common ancestors, so these determinants account for all pairs. The box counts give zero determinant off depth sum 13 and the prescribed sign on it. Each vertex occurs in just one surviving block, and all swaps are independent. Thus the maximum signed score is the sum of the fourteen maxima.

## Exact optimization through 32 rows

Given r rows, represent each column by its r-bit negative-sign mask c. With row mask x the optimal column signs give the score

    Σ_c |r − 2 popcount(x XOR c)|.

Through eight rows take all columns with positive first entry with equal multiplicity and enumerate all row masks modulo global negation. At 16 and 32 rows use the Walsh matrix H of order r, with entry (−1) raised to the binary inner product of the row and column indices. For each mask in the binary span of the corresponding generators in `SHIFTS`, include a copy of H with those rows negated.

The verifier checks that the columns and their negatives are distinct and form an XOR group. Translating x by a group element permutes column masks up to sign, leaving the score unchanged. Projection of the group to the indicated pivots is bijective, checked by cardinality. Each orbit therefore contains exactly one mask vanishing on all pivots.

* At 16 rows the pivots are 0,1,2,3,4,5,6,8,9,10. Direct enumeration of the 64 representatives gives 1624.
* At 32 rows the pivots are 0,1,2,4,8,16,18,19,22. There are 2048 low halves and 4096 high halves, hence 8,388,608 representatives.

For the second enumeration the verifier pairs each column with its high-half negation and checks closure under this pairing. For half dot products a,b the pair contributes |a+b| + |a−b| = 2 max(|a|,|b|). For each pair and even |a| from 0 through 16, a lookup integer stores this contribution for all high masks in separate base-65536 digits. For each low mask the program sums 128 such integers, unpacks all digits and takes their maximum. Every digit sum is at most 128 · 32 = 4096, so no carry can reach an adjacent digit. This exhausts the representatives and gives 1232.

## The 64 × 128 block

### Construction and distance

Write h_j for column j of the order-32 Walsh matrix. There are two batches, each with two columns per j. The first stacks h_j above ±h_{P(j)}, taking both signs. The second uses Q instead of P and negates rows 0 and 1 in each 32-row half. The permutations are the explicit tuples in `run.py`.

Let f,g be arbitrary sign vectors on the top and bottom halves. In the first batch use their Walsh transforms U,V. In the second use the transforms after changing signs at 0 and 1 in each vector. For the batch permutation p, put u=U(j), v=V(p(j)). The two dot products are u+v and u−v. After optimizing column signs the pair contributes 2 max(|u|,|v|).

For each pair choose a nearest target among (±8,0),(0,±8). Its squared distance is

    u² + v² + 64 − 16 max(|u|,|v|).

Distinct Walsh columns are orthogonal by cancellation of nonconstant characters. Each of the four transforms has squared norm 32²=1024. Summing the distances over all 64 pairs, for optimized score S we get

    E = 4 · 1024 + 64 · 64 − 8S = 8192 − 8S.

We prove E ≥ 576. Assume to the contrary that E < 576. Every target coordinate is a multiple of eight. In each pair the two target coordinates divided by eight have opposite parity.

### Residues of one half across the two batches

Let W be the transform of a sign vector z on five bits and W' its transform after toggling entries 0 and 1. With j₀ the low bit of j,

    W'(j) − W(j) = −2(z(0) + z(1)(−1)^j₀).

This is zero on one of the two sets j₀=0 or j₀=1, and ±4 on the other. For either transform use the integer multilinear expansion

    W(j) = Σ_i z(i) ∏_{b : i_b=1} (1 − 2j_b).

A coefficient of degree m is (−2)^m times a sum of 2^(5−m) signs. Thus the values are even, and coefficients of degrees at least 1, 2 and 3 are divisible by 4, 8 and 16, respectively. The two transforms have a common residue modulo four. We charge a lower bound on the squared distance for each coordinate as follows.

**Residue 2.** Charge 4 at every coordinate in both transforms, totaling 256. For each transform separately, ℓ=(W−2)/4 modulo two is affine. Then W is congruent to 2(−1)^ℓ modulo eight. The nearest multiple of eight is

    R = W − 2(−1)^ℓ.

Its parity label R/8 modulo two is a polynomial of degree at most two over the binary field. Indeed the sign of an affine function is a signed product of factors (1−2j_b), so after multiplication by two all its coefficients of degree at least three are divisible by 16. The polynomial for R has coefficients divisible by eight because its values are divisible by eight (recover coefficients by successive differences on the Boolean cube). After division by eight, terms of degree at least three vanish modulo two. If the target parity differs from this label, the distance is at least 6 instead of 2, costing at least 32 extra.

**Residue 0.** The function W/4 modulo two is affine, and likewise for W'. A nonzero affine function has weight at least 16. Charge 16 for every coordinate with residue 4 modulo eight and zero elsewhere. At least one affine function is nonzero by the formula for W'−W. Thus this half costs at least 256. If both functions are nonzero the cost is at least 512, impossible since the other half costs at least 256. Consequently exactly one transform is everywhere divisible by eight. Its label W/8 modulo two (using that transform for W) has degree at most two by the expansion above. This label also applies to the other transform on the 16 unchanged indices. A wrong target parity at any of these divisible coordinates costs at least 64 extra.

In total the two halves cost at least 512, leaving strictly less than 64 extra. Call a transform fully labeled if it is in the residue-2 case or is everywhere divisible by eight. Every full label has even weight, since each monomial of degree at most two on five bits has even weight. No full label can be identically one. In the residue-2 case that would require every magnitude to be at least 6, contradicting the squared norm 1024. In the divisible case every magnitude would be at least 8.

### Ten binary rank checks

Let C be the 16-dimensional space of truth tables of binary polynomials of degree at most two on five bits. The verifier constructs the constant, five linear and ten square-free quadratic monomials and checks their rank. Write pA for moving label A at j to position p(j). All additions in this subsection are XOR.

If a batch has two fully labeled transforms with labels A,B, the vector pA+B must be all ones except possibly at one position, because each failure of complementarity costs at least 32 extra. Its weight is even, so there is no exception. For each of P,Q the verifier checks that

    (A,B) ↦ pA + B    on C × C

has rank 31. Its kernel therefore contains only the two equal constant pairs. Applying this to (A,B+1) forces one full label to be identically one, a contradiction.

The only remaining possibility has both halves in residue 0, with their everywhere-divisible transforms in opposite batches. Write p for the batch where the top is everywhere divisible, q for the other. Let A be the top full label and B the bottom full label. Let I,J be the sets of unchanged top and bottom indices, respectively. In batch p both coordinates are divisible on bottom indices J. In batch q they are both divisible on bottom indices q(I). Wrong parity there costs at least 64 extra, so complementarity is compulsory on these sets. The verifier checks that

    (A,B) ↦ ((pA+B) restricted to J, (qA+B) restricted to q(I))

has rank 31 for both orders of P,Q and all four choices of I,J. It represents the two restricted words in disjoint 32-bit fields, zero outside the restrictions. Again (A,B+1) belongs to the kernel, forcing an impossible all-one full label. This exhausts the cases and proves S ≤ 952.

With negative-sign masks 1311258207 on top and 3504755719 on the bottom, the first batch scores 472 and the second scores 480. The program directly scores all 128 columns, attaining 952. None of the searches for generators, permutations or masks is required for verification.

## Attainment and crossing count

The program scores each attaining row mask directly, constructs the column flips, and exchanges the two flip lists for the transpose. The signed maximum is

    2 · (8192 + 4096 + 3072 + 2240 + 1624 + 1232 + 952) = 42,816.

There are 134,209,536 pairs, so the exact crossing minimum is (134,209,536 − 42,816)/2 = **67,083,360**. As a separate check, the verifier computes each leaf's position by following its original path and XORing each child bit with its vertex flip. It orders the matches by flipped left position, checks the right positions form a permutation and counts inversions by counting previously seen larger right positions. It requires this count to satisfy the signed-score identity before printing the witness.

## Scaling for powers of two

The deficit from half the pair count divided by n is 21,408/16,384 = 669/512 here, compared with 41/32 for PR #460 at 8192. The prefix method also gives a linear deficit uniformly in height. For n=2^D, use arbitrary tables at depth sum D−1, taking the left prefix as the row in a tie. Fix k left prefix bits and D−k right prefix bits. Read the known right bits backwards in the construction to recover successive left bits starting at bit k+1. Each step uses only prefixes already known. This proves the one-match box property and the same determinant argument applies.

With smaller dimension r=2^j and larger dimension c=n/(2r), one can always repeat the order-r Walsh matrix c/r times. Orthogonality and Cauchy–Schwarz bound one copy's score by r√r, so the whole block costs at most n/(2√r). Each j occurs at most twice. Halving the sum to convert to the crossing deficit gives at most

    (n/2) Σ_{j≥0} 2^(−j/2) = n/(2(1−1/√2)).

This general estimate is separate from the exact finite certificate.

## Sources and credit

* Éva Czabarka, Junsheng Liu and László A. Székely, [The Largest Crossing Number of Tanglegrams](https://doi.org/10.37236/12194) (2024), Theorem 1 and the signed formulation in equation (5).
* [NickPlaysCrypto](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1) developed the prefix construction. [woud420](https://github.com/woud420/left-to-solve-biology/tree/933d7ad12f5bf095f84237870a2f804d3e62ef64/evidence/tanglegram-maximum-crossing-number/woud420-7) used shifted Walsh blocks.
* [green87945, PR #260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) supplied the outer-block approach and signed-column group reduction. [dr-jun, PR #414](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/414) used paired Walsh transforms at 4096 leaves.
* [mrcoven94-1, PR #460](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/460) supplied the 8192-leaf verifier adapted here, including packed enumeration, the squared-distance argument and the quadratic support restriction. This witness uses new shift generators and a two-batch construction with restricted binary rank checks developed with OpenAI Codex.
