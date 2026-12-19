# Two complete binary tanglegrams at heights 26 and 27

For the [maximum crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), each minimum in the fourth column gives a lower bound for the maximum over tanglegrams of that size. The interval records the height-27 minimum. Neither unrestricted maximum is determined here.

| Height | Leaves | Earlier minimum | New minimum | Gain |
| ---: | ---: | ---: | ---: | ---: |
| 26 | 67,108,864 | [1,125,899,610,054,656](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1088) | 1,125,899,794,765,016 | 184,710,360 |
| 27 | 134,217,728 | [4,503,599,008,628,736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1116) | 4,503,599,403,352,616 | 394,723,880 |

I use the complementary prefix construction, with new 32-row tables, different numbers of independent signs in the two halves of the 64-row table, and a paired 512-row table at height 27. The proof below also gives a short conditional-expectation derivation of the paired moment bound. The two deficits from half the number of leaf pairs are 95,300,392 and 190,463,448. The gains over the [Czabarka–Liu–Székely benchmark](https://arxiv.org/abs/2307.04309) are 340,907,224 and 715,506,216.

## Reading the evidence

Run `python3 -I run.py > result` with assertions enabled, Python 3.12 and NumPy 2. The first two JSON lines give both parent arrays and matchings losslessly. The last line gives the claimed interval. The program expands each pair completely in blocks. To write the binary arrays for height 27, run `python3 -I run.py --expand 27 < result > trees.bin` (about 3 GiB). Use 26 for the smaller pair.

All integers in this file are unsigned little-endian 32-bit words. First come the two parent arrays, each of length 2n−2. For each, the parent of node j, numbered from 1, is at index j−1. The root is 0. Parent values start at zero and run through n−2, twice each. Leaf number x is heap node n−1+x. The remaining 2n words are n pairs of matched leaf numbers. Each endpoint occurs once. The digests cover these expanded bytes and serve only to check reproduction.

The matching is encoded by binary tables described below. Each base and sign field is base64 of XZ of a packed bit string (row-major, low bit first within each byte, zero padding, one for minus). The table has 2^k rows and the given base width. Repeat it horizontally to width 2^(h−1−k). The signs field specifies one maximizing row sign per row. Take the other signs from the signs of the resulting column sums, with zero taken positive. Exchange roles for transposed tables.

## Why the scores add

Write leaf labels x,y in h bits, indexed from zero at the high end. For d+t=h−1 let A be table d if d≤t and the transpose of table t otherwise. Require

    x[d] XOR y[t] = [ A[first d bits of x, first t bits of y] is negative ].

Given any left and right prefixes of combined length h, complete the remaining left bits successively from the right prefix and the remaining right bits from the left prefix. This gives one pair. In particular we have a bijection. A prefix box with combined length j≤h has 2^(h−j) matches by subdivision. A longer box contains at most one.

The expansion uses top 13-bit prefixes u,v. At height 27 take both choices of the central left bit z and deduce the right bit from the middle table. At height 26 omit both central bits. Generate the 13 remaining bits on each side with the same suffix function, exchanging the prefixes when generating the right side. The code checks every suffix row is a permutation of all 8,192 possible endings. The edges are emitted in blocks of 64 successive u, then by central left bit, then u within the block, then v.

For internal nodes at depths d,t write their child intersection counts as a,b,c,d' in row order. The score for pairs with exactly these lowest common ancestors, agreements minus crossings, is ad'−bc. Reversing either split changes its sign. If d+t<h−1 all four counts agree. If d+t>h−1 there is at most one match. At equality the two matches occupy opposite corners, giving precisely the sign of the table entry.

All unordered pairs are thus accounted for. Each internal node participates in just one contributing table. Maximizing over the column signs for row signs s gives the sum of absolute entries of sᵀA. Write S(A) for its maximum. Transposition preserves S and repetition multiplies it by the number of copies. Add the scores below twice, except for the last height-27 square which occurs once. Subtract this total from n(n−1)/2 and divide by two to get the minimum.

| Rows | Height 26 | Height 27 |
| ---: | ---: | ---: |
|1|33,554,432|67,108,864|
|2|16,777,216|33,554,432|
|4|12,582,912|25,165,824|
|8|9,175,040|18,350,080|
|16|6,589,440|13,178,880|
|32|4,697,160|9,393,208|
|64|3,404,512|6,803,872|
|128|2,621,440|5,242,880|
|256|1,966,080|3,932,160|
|512|1,572,864|2,621,440|
|1,024|1,048,576|2,097,152|
|2,048|786,432|1,572,864|
|4,096|524,288|1,048,576|
|8,192| |786,432|

## Through 32 rows

At up to 16 rows take all column signs modulo overall reversal. Any input permutes these classes, giving constant score.

At 32 rows, each label is a binary vector of length d=37−h. Let T be the d by 32 binary matrix of labels as columns. The base contains each vector of the kernel of T once up to complementation, interpreted as signs. Indeed the first d columns of T give an identity matrix and all labels sum to zero. Set the last bit to zero, take all assignments of the other nonpivot bits and solve for the pivots.

For a 32-bit vector z put g(z)=|32−2 wt(z)|. Its unnormalized sign transform at a vector of weight w is the sum in layer32, grouping subsets by the numbers of chosen positions inside and outside that support. Inversion divides by 2^32. Summing g over a translate of the kernel cancels each character except those indexed by Tᵀj, by pairing with a kernel element where its sign is negative. The surviving terms gain a factor 2^(32−d). Divide again by two for the fixed last bit. Thus a length 2^d sign transform of the retained values, divided by 2^(d+1), gives all possible sums. An input x selects index Tx. The first d coordinates alone realize every index. The integer search for labels plays no role in this verification.

## An asymmetric 64-row layer

For A,B take all column pairs, stacked with both relative signs. For fixed row inputs let X,Y be independent absolute column sums, one uniformly chosen column from each half. The mean absolute sum of the paired table equals E max(X,Y) by adding the two absolute sums for opposite relative signs.

Start each half from the Walsh sign table W of order 32 with entry (i,j) given by parity of the bitwise inner product. Replace the rows at the indicated indices by independent signs, using every combination for every column.

| Height | First half | Second half | Numbers of truncated profiles |
| ---: | :--- | :--- | :--- |
| 26 | 0,1,2 | 0,1,2,3,4 | 283 and 207 |
| 27 | 0,1,2 | 0,1,2,3,4,8 | 283 and 423 |

To find all attainable histograms, set the replaced inputs to zero. Split the remaining row input at 16. The absolute Walsh lists U,V of the two parts give the multiset of U+V and |U−V| coordinate by coordinate. Reversing the second part preserves this multiset. Multiplying both parts by the same signed character permutes frequencies together. This allows setting a basis of the surviving augmented indices (1,i) in the first part to positive signs. The code builds this basis greedily by maintaining its binary span. It tries every remaining assignment and every distinct indexed absolute list for the second part.

Only the sorted combined list matters after this step. For each magnitude u and each j restore |u+d−2j| with multiplicity binom(d,j), where d is the number of replaced inputs in that half. This is exact for every sign on those inputs because all independent choices occur. Taking every pair of histograms against the matrix of maxima, with factor two for the relative sign, gives the two scores. The corresponding sign inputs are also checked directly.

## Square tables and paired tables

For square tables D use the following building blocks. The norm bound q is Euclidean, with an input of signs giving constant output magnitudes q.

* The order-one table has q=1. The Walsh square of order four has q=2 with input (+,+,+,−).
* On the 36 cells of the cyclic Latin square of order six, give distinct cells sharing a row, column or symbol a negative sign and all other entries a positive sign. The program checks the Gram matrix is 36 times the identity. Deleting positions 0,3,18,21 on both sides gives norm at most six by zero extension and restriction. The code checks a sign input attaining magnitude six everywhere.
* Tensor products multiply the bounds and tensoring the sign inputs realizes them. This follows by applying each factor along its own index. For a square of side r the score is at most rq by Cauchy–Schwarz and is attained.

For the 128- and 256-row layers at both heights and 512 rows at height 27, pair two copies of A given by the tensor of the order-four Walsh square and D. The respective D have orders 16,32,64 and bounds q=4,6,8. The second moments of the two absolute column sums are each at most (2q)^2 by the norm bound.

Here is a derivation of the paired bound from #1162. For independent nonnegative finite-valued X,Y with second moments at most one, the mean of max(X,Y) is at most 5/4. Scale nonzero second moments to one (a zero variable is immediate). With the other law fixed, the objective is linear in each law. Three positive masses can be perturbed preserving mass and second moment in a nondecreasing direction until one vanishes. Apply to each law to leave at most two values each. Exchange variables to give X the smaller minimum. If X has two values, lower its minimum to zero and increase the other value to restore the second moment. This cannot hurt because the old minimum never exceeded Y.

Thus X equals 1/√p with probability p and zero otherwise, including p=1. Put b=Pr(Y≤1/√p). Conditioning on Y and using Cauchy–Schwarz on the term containing Y gives

    E max(X,Y) ≤ b√p + √(1 − bp(2−p)).

Indeed Y has coefficient 1−p on that event and one elsewhere. If √p(2−p)≥1, the bound is at most t+√(1−t)≤5/4 with t=b√p. Otherwise p<1/2, since p(2−p)^2−1=(p−1)(p²−3p+1). The displayed function of b then has positive derivative even at b=1, as 2(1−p)>1>√p(2−p). Concavity puts its maximum at b=1, giving √p+1−p≤5/4.

After rescaling, the paired mean is at most 5q/2. For equality take the maximizing signs of D in both halves. Tensor with (+,+,+,−) in one and (+,+,+,+) in the other. The magnitudes are constant 2q on one side, and 4q a quarter of the time and zero otherwise on the other.

## Checks and credit

All scores are integers. The 32-row transform uses Python integers. The 64-row histogram products sum at most 32 times the number of columns. Signed bytes in the small transforms handle sums through 36, including the Gram check. The direct sign check uses signed 32-bit dot products of length at most 8,192 and 64-bit totals. Each prefix index fits in 27 unsigned bits. No estimate from floating point is used.

I also decoded the printed tables in a separate local check. Starting in left layout order, I recovered original left labels, solved the prefix equations forward for the right labels, and found their positions under the optimizing right flips. A C++ merge count reproduced both minima and confirmed that every rank occurred. This cross-check was by the author. The submitted Python proof is self-contained.

The prefix method and sign optimization build on Czabarka, Liu and Székely, NickPlaysCrypto, green87945 (#260), woud420 (#294), #965 and the intervening work cited there. I used the transform idea in #615, the Latin square and sign profile techniques of Smart-turtle (#1079), and Darby Bailey’s paired moment and independent sign constructions in [#1162](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1162), including its credit to sturdy4days. The comparison examples are mrcoven94’s #1088 and #1116. This adaptation is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
