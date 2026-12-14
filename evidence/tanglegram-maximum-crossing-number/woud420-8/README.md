# A 16,384-leaf witness and the sharp asymptotic deficit for binary prefix matchings

The program gives a tanglegram with **exact minimum 67,083,336 crossings**. Hence γ(16384) ≥ 67,083,336. The interval measures the minimum for this pair of trees and matching.

I also obtain an asymptotic optimum within a restricted family. Take two perfect binary trees with n = 2^d leaves. Call the matching a prefix matching if each box specified by a left prefix of length k and a right prefix of length d−k contains exactly one match, for every k. Let D_d be half the number of leaf pairs minus the largest minimum crossing count among these matchings. Then

    D_d = C n + O(n^(3/4)),
    C = (1/2) Σ_{j≥0} c_(2^j),
    c_1 = 1,    c_a = binom(a,a/2) / 2^a   for even a,
    1.412342428 < C < 1.412342432.

This is a restriction on the matching as well as on the trees. The unrestricted leading constant remains open. Below I prove the limit, characterize equality in its blockwise lower estimate and compute the finite example. The exact large central block uses a Walsh matrix with a second copy in which three rows change sign.

## Prefix representation and crossing number

Label leaves by binary strings in order. For k+t = d−1 let p be a k-bit left prefix and q a t-bit right prefix. Each box (p,q) contains two matches, one in each left child and one in each right child. The next two bits must therefore be equal or opposite. Denote their exclusive OR by h(p,q).

Conversely all choices of these bits are possible simultaneously. Given left label x, form right label y in order from

    y_(t+1) = x_(k+1) XOR h(p,q),    t = 0,…,d−1.

With the first k bits of x and first d−k bits of y fixed, recover x_(k+1) from the last given bit of y, then x_(k+2) from the preceding bit, and continue. Every such box contains one match. Taking k=0 proves bijectivity.

For a pair of internal nodes let a,b,c,e denote the four child counts in row order. Their contribution to agreements minus crossings before flips is ae−bc, counting leaf pairs whose lowest common ancestors are those nodes. A flip at either node reverses this sign. Every leaf pair occurs exactly once. At depth sums ≤ d−2 the child counts are equal by the box condition. At depth sums ≥ d the whole box has at most one match. Thus only complementary depths k+t=d−1 contribute, with entries (−1)^h. The blocks use disjoint flip variables, so the minimum crossings are

    (binom(n,2) − Σ B(A))/2,    B(A) = max_{x_i=±1} ‖Aᵀ x‖₁.

Here the column flips were optimized independently. Transpose to put the shorter side first. The two blocks at opposite depths can be specified independently.

## Finite certificate

For d=14 the matrices on one side have a = 1,2,4,8,16,32,64 rows and b = 8192/a columns. Use their transposes on the other side. A bit in a column mask is one for a negative sign.

* Up to eight rows take all columns up to negation equally often.
* At 16 and 32 rows take the Walsh matrix H with H_ij = (−1)^(i·j) for binary dot product. Concatenate copies in which the signs of rows in a mask flip, using every mask in the binary span of the generators in run.py.
* At 64 rows take H and a copy with rows 0, 1 and 2 reversed.

The maxima are 8192, 4096, 3072, 2240, 1624, 1232, 976 respectively. At 16 and 32 rows, the columns and their negatives form a binary group under XOR, which the checker verifies. Multiplying the row signs by any member permutes the columns up to negation and preserves the objective. Process coordinates in order. If a remaining group element changes that coordinate, use it to make the row sign positive, then keep its stabilizer. The other coordinates are free. This leaves 6 and 23 free bits respectively. The program enumerates all such choices with partial signed sums of magnitude at most 32 and final sums at most 8192, fitting signed 8- and 16-bit integers respectively. A separate local Gray-code enumeration with the opposite pivot order reproduced both maxima.

At 64 rows the upper bound follows next. The checker constructs the attaining row signs (−1)^(u·v) where i is split into two three-bit halves u and v. It checks the column sums directly. Finally it generates the actual matching, checks the prefix boxes and orientations, and counts the inversions in the layout obtained from these row and column signs. The first output line contains the two Newick trees, zero-based matching and block scores. Run python3 -I run.py.

## Why reversing three Walsh rows gives exactly 976

More generally let a = 2^(2l) with l ≥ 3 and q = 2^l. Concatenating a Walsh matrix and a copy with any three row signs reversed gives B = 2aq−6q.

For row signs f put W = Hᵀ f. Orthogonality gives Σ W_j² = a² and

    Σ (|W_j|−q)² = 2q (aq−‖W‖₁).

If f has an odd number of negatives, all W_j equal 2 modulo 4, so the loss aq−‖W‖₁ is at least 2q. For an even number of negatives I claim the loss is zero or at least 4q.

Indeed all W_j are then divisible by 4. Let p be the largest integer ≤ l such that 2^p divides every W_j. As a polynomial in the binary argument y,

    W(y) = Σ_x f_x Π_{i:x_i=1} (1−2y_i).

All its multilinear coefficients are divisible by 2^p by taking differences on the cube. A degree j coefficient for j < 2l is also divisible by 2^(j+1) since the sign sum over x containing those j positions has an even number of terms. The top coefficient is divisible by 2^(2l). Hence W/2^p modulo two has degree at most p−1.

A nonzero binary multilinear polynomial of degree at most s on 2l bits has at least a/2^s nonzero values. Fix the variables outside a highest-degree monomial arbitrarily. That monomial remains, so the restriction is nonzero somewhere. If p < l apply this to W/2^p modulo two. On its support |W| differs from q by at least 2^p. If p=l and the spectrum is not flat, apply it to 1+W/q modulo two. This polynomial is nonzero since otherwise all magnitudes would be at least q, forcing equality by the square sum. In both cases the squared deviations sum to at least a·2^(p+1), giving loss at least 2^p q ≥ 4q.

Of the two sign vectors differing at three rows, one has odd parity. If the even spectrum is nonflat the combined loss is at least 6q. If it is flat, a change of three signs changes every Walsh coefficient by at most six, less than q. Its signs are unchanged. The new absolute sum is the scalar product with the original W/q, equal by orthogonality to q(a−6). This attains the bound. Flat spectra exist since summing (−1)^(u·v) against any Walsh column first over v leaves one term of magnitude q.

## The optimum over the whole prefix family

For any sign block of size a by b with a ≤ b, averaging over independent fair row signs gives B ≥ ab c_a. Indeed the mean absolute sum of a signs is a c_a by binomial summation. Equality holds precisely when the columns occur equally often up to sign. Here is the necessity. Equality forces the absolute sum objective to be constant on the sign cube. For each nonempty even subset S of rows, its Fourier coefficient there is

    κ_S Σ_{columns y} Π_{i in S} y_i,

where the sum is over column vectors y and κ_S is the coefficient of |Σ x_i| at S. Average first over two variables of S against their product. This gives the indicator that the remaining signs sum to zero, by the centered second difference of the absolute value at even arguments. Thus κ_S is the positive probability of this tie times

    (−1)^j binom((a−2)/2,j) / binom(a−2,2j),    2j = |S|−2.

This follows by extracting the coefficient of degree 2j from (1−z²)^((a−2)/2) for the balanced signs. It never vanishes. All nonconstant even moments of the column distribution must therefore vanish. Symmetrizing by including the negatives also kills the odd moments. Fourier inversion gives uniformity. Sufficiency follows by symmetry, and one row is immediate.

For the matching upper estimate on the best B, choose independent fair signs in the whole rectangle. For fixed row signs the objective has mean ab c_a. Exposing the ab entries in order, the two conditional expectations at each step differ by at most two, so the centered increments are conditionally fair signs times numbers of magnitude at most one. Their exponential moment at λ is at most exp(λ²/2) since cosh λ ≤ exp(λ²/2). Multiplication and Markov's inequality give an upper tail exp(−u²/(2ab)). With u = 2a√b the union bound over 2^a row vectors is less than one. Some block has B ≤ ab c_a + 2a√b.

Every block is freely selectable and ab=n/2. The sum of the errors is O(n^(3/4)) since a√b = √(an/2) and a doubles up to √(n/2), with each size occurring at most twice. Half the sum of the mean terms gives nC after extending both ends to infinite series. The missing tail and any single central term are O(n^(3/4)) since c_a ≤ 1/√a by the second moment. This proves the asserted expansion.

For the numerical enclosure sum through M=2^18 exactly. For even a the sequences √a c_a and √(a+1)c_a respectively increase and decrease by the ratio c_(a+2)/c_a = (a+1)/(a+2). The remaining sum before the outer factor 1/2 lies between c_M(1+√2) and that number times 1+1/(2M), by the geometric series. Integer square root and fractions suffice.

## Prior work

The signing and prefix construction build on [Czabarka, Liu and Székely](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57) and [NickPlaysCrypto's candidate 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1). Shifted blocks appear in desk candidates 1370 and 1420. The group reduction at 32 rows builds on [PR 260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) by green87945. See also desk notes 2136 and 2161 by npnelson for linear order at general n.
