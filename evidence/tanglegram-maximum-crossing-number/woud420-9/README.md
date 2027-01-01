# A 12,288-leaf example and a uniform asymptotic constant for all leaf counts

The computed interval is **[37729260,37729260]**. This is the minimum crossing count of the explicit tanglegram printed by the checker. It gives γ(12288) ≥ 37,729,260. Its deficit from half the pair count is 16,404.

Here is a second result for mathematical review. For *every* sufficiently large integer n, the deficit satisfies

    binom(n,2)/2 − γ(n) ≤ (1+C)n + O(n^(7/8) log n),
    C = (1/2) Σ_{k≥0} c_(2^k),     1.412342428 < C < 1.412342432,
    c_1 = 1,     c_a = binom(a,a/2)/2^a for even a.

Thus the limsup of the deficit divided by n is at most **2.412343**. The proof uses a square array with one exceptional row and one exceptional column. The corner absorbs an arbitrary residue modulo the side length. Middle subtrees distribute the excess matches while preserving almost all of the uniform bundles used for the digital construction.

The linear order for all sizes and an upper bound of 2000n are due to npnelson in [PR 291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291). I use that proof’s randomized rounding and collision argument inside individual cells. The constant C and the digital construction for powers of two are from [PR 294, candidate 2352](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294), building on NickPlaysCrypto’s desk #384 and green87945’s group reduction in [PR 260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260). The finite example here has three matches per cell. I use an exact spectral certificate for the middle layer and a three-coset extension of the column reduction for the outside layers.

## Signed comparisons

Choose reference orders. For an internal vertex on each side let the four counts of matches in the corresponding child intersections be A,B,C',D in row order. Put H = AD−BC'. Each leaf pair is counted at its two lowest common ancestors. The entry H is agreements minus crossings for those pairs. Flipping either split reverses their sign. Therefore for the entire matrix H,

    B(H) = max xᵀHy,      crt = (binom(n,2)−B(H))/2,

where x and y independently range over sign vectors. This is the signing method of [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). Disjoint row and column blocks optimize independently. For general subdivisions the sum of their separate maxima is an upper bound.

## The finite witness

Run python3 -I run.py. It prints two Newick trees and a zero-based matching, then the exact interval. Both trees have 64 top groups in a perfect tree. Each group branches as (0,(1,2)) into three bundles of 64 leaves. A bundle is another perfect tree. Leaf 64(3i+c)+w is the leaf with six-bit label w in bundle c of group i. Every bundle has one leaf for each opposite top group j.

For group pair (i,j) match the three bundles by the permutation selected by WORD[i XOR j] in the program. All four available permutations are involutions. The remaining choice is which leaf in each bundle represents each opposite group.

### Top versus bottom

For each bundle independently, choose a permutation between opposite group labels and the six-bit leaf labels in this bundle. Use a bit rule. With w initially empty, append its next bit by taking the next bit of the opposite group i **from right to left** and XORing with a table entry. At step k = 5,4,…,0 the entry depends on the first k bits of i, the bundle number and the current 5−k bits of w. These are arbitrary independent bits. Given k leading bits of i and 6−k leading bits of the completed w, one recovers i uniquely. Use the last supplied bit of w first, recovering bit k+1 of i in left-to-right numbering, and work backwards.

Thus each complementary prefix box with depth sum 6 has one match. At a pair of depths summing to 5 there are two, in opposite corners determined by the table bit. At smaller depth sums all four child counts agree, and at larger ones the box has at most one match. The only nonzero entries are the chosen signs at depth sums 5. For each k the matrix has a = 2^k rows and b = 6144/a columns. The column index concatenates the bundle and bottom prefix. Opposite sides use the same tables with roles reversed.

For any row signs the best column signs give the sum of absolute column dot products. A mask records the negative coordinates. Up to eight rows, list all masks up to negation equally often. At 16 and 32 rows the columns use bitwise XOR of a Walsh column, an element in the span of the initial generators and one of three shifts (zero or either of the last two generators).

Include negatives to form a set of distinct signed columns. The code finds its translation stabilizer by testing every possible XOR shift in this set. This is exhaustive since the zero vector belongs to it. Each stabilizer element permutes the columns up to sign and hence preserves the objective on row masks. Fix row coordinates successively to zero whenever possible using the remaining subgroup, restricting that subgroup to elements preserving the fixed coordinate. The other coordinates are free. Exhausting these requires 8 and 25 bits respectively. The code adds signed partial sums from the two halves. Absolute sums within a column are at most 32 and the final objective is at most 6144, within signed 8- and 16-bit limits respectively. The maxima are

    6144, 3072, 2304, 1680, 1236, 944.

### Middle versus middle

No other block except the middle one contributes. Group counts are constant. A middle split breaks bundles into sets that each see every opposite group in equal proportion. A bottom vertex against a single opposite group sees at most one leaf.

Each group has two middle flips. In group cell (i,j) order the two splits by ancestry. Its symmetric 2×2 comparison matrix is M(i XOR j), calculated from the relative orders of all three pairs of bundles. The 64 Walsh characters χ_h(i) = (−1)^(h·i) on six bits are orthogonal by cancellation. For a two-vector v, multiplying a vector of blocks χ_h(j)v by the middle matrix gives blocks χ_h(i) M̂_h v where

    M̂_h = Σ_j χ_h(j) M(j).

Let P = diag(20,12). For every h the program checks both P + M̂_h and P − M̂_h are positive semidefinite by their diagonal entries and determinants. Writing H₀ for this middle matrix and P₀ for the repeated block diagonal P, Walsh orthogonality gives P₀ ± H₀ positive semidefinite. Apply the minus form to x+y and the plus form to x−y. Adding yields

    2 xᵀH₀ y ≤ xᵀP₀ x + yᵀP₀ y.

For sign vectors the maximum is therefore at most 64·32 = 2048. All ones attain it by the two row sums of M̂₀. These flips are independent of the top and bottom blocks. As a further check the program applies all optimizing flips to the actual matching and counts inversions by a binary indexed tree. A separate local check parsed both printed trees, recomputed all determinants and repeated the side maxima with the opposite pivot order and a Gray code.

## Uniform bound for all n

### Top groups and the exceptional corner

Let a be the largest power of two at most n^(1/4). Use a top groups on each side, in perfect binary trees. Index them from 1 to a and distinguish group a. Write n = aT + t with 0 ≤ t < a. Choose L to be the smallest nonnegative integer congruent to T modulo a with L ≥ 2√(tn/a²). Set q = (T−L)/a. For large n,

    q ∼ n/a²,    L = O(√(aq)),    L = o(q).

Indeed L < 2√(n/a)+a and T is of order n/a. We have L² ≥ 4qt. Let r be the floor of the smaller root of X(L−X)=qt, and s = L−r. Thus r,s are nonnegative integers and |rs−qt| ≤ L by the derivative bound on [0,L]. Prescribe group intersection counts

    N_ij = q + r [i=a] + s [j=a] + t [i=j=a].

They sum to n. For a pair of top splits, any 2×2 minor of the constituent group array is zero unless it uses the exceptional row and column. In that case its magnitude is |qt−rs|. The determinant after aggregating over children is the sum of the constituent minors with one row in each child and one column in each child. Each minor occurs at just one pair of lowest common ancestors. Thus all top-top entries together cost at most (a−1)² L = O(n^(7/8)).

### Middle trees and bundles

A left group i has Q = q+r[i=a] full bundles of a leaves, each containing one match to each right group, and S = s+t[i=a] extra single leaves for the exceptional right group. The right construction swaps r and s. Throughout, Q ∼ q and S = O(√(aq)). For S zero use ordinary balanced halving on the full bundles. Otherwise form S piles. Pile j contains one extra leaf and

    floor(jQ/S) − floor((j−1)Q/S)

full bundles, for j from 1 to S. Make a balanced binary tree on this list by halving lengths with rounding. Split each pile into its single leaf and a balanced tree over the full bundles. All bundles themselves use perfect binary bottom trees as before.

Consider a middle split into children of counts (Q₀,S₀),(Q₁,S₁) against the opposite top tree. The total absolute determinant cost over those top splits is

    (a−1) |Q₀ S₁−Q₁ S₀|.

Indeed only ancestors of the exceptional group matter, each contributing the number of groups in its other child times the displayed absolute determinant. The other children partition the remaining groups. At pile splits the determinants sum to Q before the factor a−1. Below them they vanish. At each higher split each child has Q_i within one of S_i Q/S by the floor formula. Its determinant is bounded by S₀+S₁. At each level these sums total at most S. Adding over the a groups costs at most

    n + O(a²√(aq) log n) = n + O(n^(7/8) log n)

per direction. Here Σ Q ≤ n/a, counting bundles on that side.

### Top against full bundles

Give each full bundle the digital assignment above with log₂ a bits. There is one block per depth k of the opposite top tree. With u = 2^k rows and v columns we have uv ≤ n/2. The sign entries can be selected freely. For independent fair entries, fixed row signs give expected sum of absolute column dot products uv c_u by elementary binomial summation. Exposing entries successively, the conditional expectation increments are fair signs times values at most 1 in magnitude. Changing one entry changes the objective by at most 2. Since cosh(z) ≤ exp(z²/2), the upper tail for excess h is bounded by exp(−h²/(2uv)) by the exponential moment inequality. Taking h = 2u√v makes the union bound over all row signs less than one. Hence every block can be chosen to cost at most uv c_u + 2u√v. Summing gives at most Cn + O(√(an)) per direction since √u grows geometrically. The numerical enclosure of C is derived in PR 294 by summing through 2^18 and bounding the tail with the ratios of successive central binomial coefficients.

### Middle against middle

There remains the independent choice of a bijection inside every group cell. The middle tree in one row induces a tree with one tip in each full bundle representing its match to that column, together with any extra leaves for it. Allow empty branches. In a cell, at middle depth d there are at most 2^d nodes per side and the largest number of tips under one is O(q/2^d). Depth is at most log₂ q + O(1). Indeed in the pile tree an interval has length at most ceil(S/2^d) and hence at most ceil(S/2^d)(Q/S+2) tips. At these depths 2^d ≤ 2S. The split within a pile takes one more level and the remaining balanced tree has at most ceil(Q/S) tips. The case S=0 follows by halving directly.

Use the rounding scheme of PR 291 per cell. Start with the prescribed subtree counts when either node is its group root. For a node pair with N tips in common, child margins A and B already determined, choose the upper left entry X by rounding AB/N to adjacent integers with that mean. Fill the other entries from the margins. For N zero use zeros. This is feasible because the two possible integers are in [max(0,A+B−N), min(A,B)]. Process by increasing depth sum with fresh independent random numbers. The consistent leaf counts give a bijection. The determinant NX−AB has conditional mean zero and range length at most N.

Here are details of the moment estimate. In a cell of size p write N_uv for the intersection of subtrees of sizes U,V and (z)₂ = z(z−1). Then

    E (N_uv)₂ ≤ (U)₂(V)₂/(p)₂.

One may expose a full left depth before the next, using increasing right depths within it, since only ancestor pairs supply margins. For a left child w of u condition on the full count profile of u. At a right split from v to child v', further condition on N_wv. The new count is adjacent-integer rounding of N_wv N_uv'/N_uv. This minimizes the expected second falling factorial at fixed mean, since (z−k)(z−k−1) ≥ 0 on integers with equality at the adjacent values k,k+1. Compare with selecting N_wv items uniformly from N_uv of which N_uv' are marked. Counting ordered marked pairs gives the conditional upper bound

    (N_wv)₂ (N_uv')₂ / (N_uv)₂.

When the denominator vanishes the descendant counts are at most one. The last ratio is fixed by the profile. Iterate down the right tree starting at the prescribed size of w. The ratios telescope. Iterating down the left tree now gives the estimate.

At middle depths d,e across all a² cells let Z sum N_uv² over node pairs with N_uv ≥ 2. The others give zero determinants. In each cell the sum of (U)₂ at depth d is O(q²/2^d) by the tip bound, and likewise on the right. Since p ≥ q and N² ≤ 2(N)₂ for N ≥ 2,

    E Z = O(a² q² 2^(−d−e)).

Condition on previous depth sums. At most a(2^d+2^e) flip variables occur in this block. For fixed signs the independent centered summands have moment generating function bounded in product by exp(λ² Z/8). Indeed the second derivative of each log moment generating function is a tilted variance, at most one quarter the squared range. Integrate twice. Bounding the exponential of the maximum by the sum over sign choices, taking logs and optimizing λ gives a conditional expected maximum O(√(a(2^d+2^e) Z)). Taking expectations by Cauchy–Schwarz gives

    O(a^(3/2) q 2^(−min(d,e)/2)).

The geometric sum over the smaller depth and the logarithmic number of larger depths give O(n log n/√a) in all. Some choice attains at most this sum. All bottom against middle or bottom entries vanish since a bundle sees any one opposite group only once. Adding the bounds for all blocks and dividing by two proves the stated estimate.
