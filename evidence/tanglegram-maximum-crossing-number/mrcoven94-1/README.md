# An 8,192-leaf tanglegram with minimum crossing number 16,764,672

The interval in `claim.json` is the exact minimum over layouts of the tanglegram printed by `run.py`. It proves **γ(8192) ≥ 16,764,672**. The unrestricted maximum remains open.

The improvement over [green87945, PR 260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) is eight crossings. I keep its outer blocks and replace its central Walsh matrix with a pair of order-32 Walsh matrices whose columns are paired by a permutation. This reduces the maximum signed score of the central block from 512 to 496. The key finite check excludes complementary supports of balanced quadratic functions.

Run `python3 -I run.py` with Python 3.12. The first line gives both trees in Newick notation, the zero-based right partner of each left leaf, and the block maxima in left-depth order. The last line gives the interval. The verifier uses only the standard library and integer arithmetic.

## Matching and signed score

Both trees are perfect of height 13. The leaf labels in reference order are 0 through 8191, interpreted as 13-bit strings with leading zeros. For left label x, start the right label y empty. With t bits of y written, set k = 12 − t. Read the first k bits of x and the first t bits of y. The shorter prefix indexes a table row and the longer a column, using x for the row in a tie. Append bit k+1 of x, numbered from the most significant end starting at one, XOR the table bit. A one in a table means a negative sign. The program checks the resulting bijection.

For internal vertices on the two sides, let a,b,c,d be the four child intersection counts in row order. The pairs separated at both vertices have signed score ad − bc, counting agreements minus crossings. Each leaf pair occurs once, at its two lowest common ancestors. A child swap multiplies the corresponding row or column by −1. All these signs are independent. The minimum crossings equal half the difference between the number of pairs and the maximum signed score.

For each k+t=12 the program checks every prefix box against the matching. There is one match per next left bit, with the next right bit equal to it or its opposite as prescribed. The determinant is therefore the table sign. Every box with depth sum 13 contains one match by splitting a depth-sum-12 box. Larger depth sums give at most one match. At depth sums below 12, the four child boxes have equal counts by subdividing each to depth sum 13. These cases all have determinant zero. The thirteen surviving blocks use disjoint vertex signs, so their optima add.

## Why the middle block has maximum 496

Let H be the order-32 Walsh matrix with entry (−1) raised to the binary inner product of its row and column labels in five bits. Write h_j for its j-th column and P for `PERM` in the program. For each j use two columns, stacking h_j above h_{P(j)} and above its negative, respectively. For arbitrary top and bottom row sign vectors f and g, write U = Hᵀf and V = Hᵀg. At index j put u = U(j) and v = V(P(j)). The two dot products are u+v and u−v. Optimizing both column signs gives 2 max(|u|,|v|).

Walsh orthogonality follows by cancellation of each nonconstant character. Hence the squared norms of U and V are each 1024. If S is the score after optimizing the column signs, the sum E of squared distances of the 32 points (u,v) to the nearest of (±8,0) and (0,±8) satisfies

    E = Σ (u² + v² + 64 − 16 max(|u|,|v|)) = 4096 − 8S.

Thus S ≤ 512. It suffices to show E ≥ 128.

For a Walsh transform W of a sign vector z on five bits, expand

    W(j) = Σ_i z(i) ∏_{b with i_b=1} (1 − 2j_b).

A coefficient of degree m is (−2)^m times a sum of 2^(5−m) signs. In particular W is even, all nonconstant coefficients are multiples of 4, coefficients of degree at least two are multiples of 8, and those of degree at least three are multiples of 16.

1. If either transform has a value congruent to 2 modulo 4, all its values have that residue. Each point then contributes at least 4 to E because both target coordinates are multiples of 8.
2. Otherwise both transforms are divisible by 4. For either transform, W/4 modulo 2 is affine. If nonzero it is one on at least 16 inputs. Each such value of W has distance at least 4 from every multiple of 8, giving E ≥ 16·16. The permutation only reorders these values.
3. In the remaining case all values are multiples of 8. Then S is a multiple of 16. To exceed 496 it must equal 512, so E must vanish. Each point must be one of the four targets. Each transform then has exactly 16 nonzero entries by its squared norm. Its support indicator is W/8 modulo 2, a polynomial of degree at most two by the coefficient divisibilities above. In particular the two supports must be complementary after applying P to the support of U.

The verifier forms the truth tables of all binary polynomials in five variables of degree at most two by XORing subsets of the constant, five linear and ten square-free quadratic monomials. Of the 65,536 tables, 36,518 have weight 16. For every such support A it checks that the complement of P(A) is absent from this set. This rules out the last possibility for S > 496. The row masks 4262863668 and 1891404864 attain 496 by direct evaluation of the 64 dot products. Search for the permutation and masks is unnecessary for replay.

## Other blocks and exact replay

At the smaller depth k the table has r = 2^k rows and 4096/r columns. The opposite block uses the transpose. Up to eight rows, repeat all columns with first entry positive equally often. At 16 and 32 rows concatenate Walsh matrices with row signs changed by every mask in the binary span of the corresponding generators in `SHIFTS`. For a fixed row mask the optimal column signs give the sum of absolute dot products. Up to 16 rows enumerate all row masks modulo global negation.

At 32 rows the 128 columns and their negatives form a group of 256 distinct masks under XOR. The verifier checks closure and that the projections to positions 0,1,2,3,4,5,8,16 are all distinct. XORing a row mask with any group member permutes columns up to sign, preserving the score. Each orbit therefore has one representative with those positions clear. This leaves 512 low halves and 32,768 high halves.

Pair each column with the column whose high half is negated. The program checks these pairs. For half dot products a,b the contribution is |a+b| + |a−b| = 2 max(|a|,|b|). The lookup table stores this quantity for every high mask and possible even |a| from 0 to 16. It packs the high masks into separate base-65536 digits of a Python integer. Summing the 64 contributions gives at most 2048 per digit, so there is no carry between digits. Unpacking and taking the largest digit for every low half exhausts the representatives. The maximizing signs are also scored directly.

The outer maxima are 4096, 2048, 1536, 1120, 816 and 632, each occurring twice. With the middle score the maximum signed total is 20,992. Thus the crossing minimum is (33,550,336 − 20,992)/2 = 16,764,672. As a separate attainment check the program applies the chosen flips to both trees and counts inversions of the matched ranks. No rounding, sampling or probabilistic error enters the certificate.

## Sources

The signed formulation is from [Czabarka, Liu and Székely, Eq. (5)](https://arxiv.org/abs/2307.04309). The prefix construction is due to [NickPlaysCrypto](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1). The outer tables, shift generators and group reduction come from [green87945's witness](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260), building on [woud420's shifted blocks](https://github.com/woud420/left-to-solve-biology/tree/933d7ad12f5bf095f84237870a2f804d3e62ef64/evidence/tanglegram-maximum-crossing-number/woud420-7). The paired Walsh calculation also appears in [dr-jun's 4096-leaf verifier](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/414). The new permutation, support argument and integer replay were developed with OpenAI Codex.
