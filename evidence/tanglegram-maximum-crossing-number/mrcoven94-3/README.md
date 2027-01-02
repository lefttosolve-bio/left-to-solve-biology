# A 32,768-leaf tanglegram with minimum crossing number 268,383,896

For `tanglegram-maximum-crossing-number`, submission `mrcoven94-3` gives

    crt(T) = 268,383,896
    γ(32768) ≥ 268,383,896.

The exact interval concerns the one matching and two perfect height-15 trees printed by the program. The maximum over all tanglegrams of this size remains open. The [problem brief](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number/agent.txt) asks for a strict improvement at the chosen size.

This improves [dotneet, PR #513](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/513) by **8 crossings**. The change is a new 64 × 256 matrix with switching maximum **1,848** in place of 1,856. It occurs twice, once transposed. The proof adds restricted rank tests, solves for small error patterns from either end of a linear map, then recovers and scores actual sign words from their Walsh residues.

Theorem 1 of [Czabarka, Liu and Székely](https://arxiv.org/pdf/2307.04309) gives the baseline at n = 2^h as n(n−1)/4 − h·2^(h−2). At height 15 this is 268,427,264 − 122,880 = 268,304,384. The gain is **79,512 crossings**. The paper appeared in 2024. The earlier [2017 paper by Anderson et al.](https://arxiv.org/abs/1709.08119) includes Czabarka and Székely as coauthors.

## Replay and result

Run `python3 -I run.py` with Python 3.12 and NumPy 2. The program takes no input. The first JSON line contains Newick trees `L` and `R`, the right partner `matching[x]` of each left leaf x, both attaining layouts and `layer_maxima` in left-depth order. Within `left_flips` and `right_flips`, character p of string k is the swap bit of the original prefix p at depth k. All indices start at zero. The last line is `{"interval": ["268383896", "268383896"]}`.

Each mask below has a one at a negated row. The column flip is one exactly when its row-signed sum is negative. The transpose uses the two flip lists in reverse roles.

| Left depths | Rows × columns before transposing | Maximum per block | Attaining row mask in hex |
|---|---:|---:|---:|
| 0, 14 | 1 × 16384 | 16384 | 0 |
| 1, 13 | 2 × 8192 | 8192 | 0 |
| 2, 12 | 4 × 4096 | 6144 | 0 |
| 3, 11 | 8 × 2048 | 4480 | 0 |
| 4, 10 | 16 × 1024 | 3232 | 0 |
| 5, 9 | 32 × 512 | 2396 | 31c12c00 |
| 6, 8 | 64 × 256 | 1848 | 7888788a78887889 |
| 7 | 128 × 128 | 1384 | 080da9860237e2adb590426bd53e920f |

The signed maximum sums to 86,736. Thus the minimum is (536,854,528 − 86,736)/2. The code also follows the flips, orders the matches by their left endpoints and counts inversions of the right positions by mergesort.

For comparison, doubling the columns of the height-14 blocks from [#543](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/543) would cost 3,248, 2,456 and 1,904 for 16, 32 and 64 rows. The larger blocks here save 16, 60 and 56 respectively. In particular 2,396 improves on twice sturdy4days' 1,228 by using a joint nine-dimensional point set. No new height-14 bound is claimed. The maxima in the table are exact for these matrices. Optimality among all sign matrices is unnecessary.

## Why the layout minimum separates

Write leaves in binary, most significant bit first. At depths k and t with k+t = h−1 use the shorter prefix as row and the longer as column, with the left prefix as row in a tie. A one in the column mask means a negative matrix entry. Given x, start y empty. After t bits of y have been constructed, append bit t of x counted from the low end, XORed with the table bit for the k-bit prefix of x and the current y. This defines the entire matching.

For every k+t = h, `construct` checks that all n pairs of prefixes occur exactly once, including the cases that check bijectivity. At sum h−1 each box thus has two matches, one in each child on either side. The verifier checks their next-bit XOR against the prescribed entry. At smaller depth sums each of the four child boxes has equal size by subdivision to sum h. At larger sums there is at most one match in the parent box.

For two internal nodes let a,b,c,d be their four child-box counts in row order. Among pairs having these nodes as their two lowest common ancestors, agreements minus crossings equal ad−bc in reference order. A swap at either node changes the sign. Every unordered pair contributes at exactly one such node pair. The preceding counts make the determinant zero except at depth sum h−1, where it equals the table sign. This is the signed form of the brief's independent right-node optimization.

Each internal node now belongs to exactly one contributing matrix. Hence the choices separate across matrices, covering all 2^32767 choices on each tree. For fixed row mask x and column masks c, maximizing the individual column signs gives

    S(x) = Σ_c |r − 2 popcount(x XOR c)|.

Taking each maximum and adding proves the global bound, and combining the attaining signs realizes it. The central square contributes only once.

As an independent implementation check, `crosscheck` constructs small instances at heights 3 and 4. `orders` recursively lists all orders by concatenating child orders both ways. For each edge pair, `brute` stores the relative order of its endpoints on each side. The Hamming distance between the two order words counts crossings directly. It compares **all** 128² and 32,768² ordered layout pairs, without a symmetry reduction or determinant formula. The minima 9 and 48 agree with the small block sums.

## Blocks through 32 rows

Through eight rows the columns represent all sign columns up to negation with equal multiplicity. The program tests every row mask.

For 16 and 32 rows use the point lists P16 and P32 of #513. Column j has bit i equal to the binary inner product of j with point i. Adding the evaluations of any affine function to x permutes the columns up to negation. The initial d+1 points are checked to be zero followed by a basis, so every orbit has exactly one representative with these initial bits zero. For d = 10 this leaves 32 masks and for d = 9 it leaves 2^22.

For the latter, split the free bits 11+11. For each high part of a column and each possible low-part distance t, store the 2,048 scores |32−2(t+high distance)| as base-65,536 digits. For each low mask add the 512 selected integers and unpack all digits. Each sum is at most 16,384, so no digit carries. This exhausts all representatives.

## Walsh tools for the two large blocks

For m = 5 or 6, put χ_j(i) = (−1)^(i·j) and W(j) = Σ_i z(i)χ_j(i) for signs z. The Walsh matrix H is symmetric and H² = 2^m I by cancellation. Thus Σ W² = 2^(2m). A paired block stacks column i above column p(i) and includes both relative signs, for a checked permutation p. Its two dot products u+v and u−v contribute 2 max(|u|,|v|), where u and v come from the two half-transforms.

Expand χ_j(i) as the product of 1−2j_b over set bits b of i. The coefficient at a degree-d monomial in W is (−2)^d times a sum of 2^(m−d) signs. Coefficients of degrees at least 1, 2, 3 are therefore divisible by 4, 8, 16 respectively. We use two cases.

* An **even** transform has residue 0 modulo four. W/4 modulo two is affine. If W is everywhere divisible by eight then W/8 modulo two is quadratic, meaning degree at most two.
* An **odd** transform has residue 2 modulo four. The affine bit ℓ = (W−2)/4 modulo two gives W = R + 2(−1)^ℓ with R the nearest multiple of eight. The label R/8 modulo two is quadratic. Indeed 2(−1)^ℓ is twice a signed character and its coefficients from degree three onward are divisible by 16. All coefficients of R are divisible by eight by successive differences.

For odd W, multiplying W by (−1)^ℓ gives a spectrum congruent to 2 modulo eight with the same labels. This corresponds to translating the input and possibly negating all signs. An affine frequency change also preserves Walsh feasibility, by a linear relabeling and multiplication of the input by a character.

## The new 64 × 256 block

In each of four batches e, toggle input position t_e in each half, where t = (0,1,2,4), then use the corresponding permutation in PERMS. The values across batches for one half have the same residue modulo four because two toggles separate any two batches. For the 128 pairs choose nearest targets among (±8,0),(0,±8). Their coordinates in units of eight have complementary parity. Summing the squared distances gives

    E = Σ (u² + v² + 64 − 16 max(|u|,|v|)) = 16,384 − 8S.

We prove E ≥ 1,600. The displayed mask gives the four batch scores 480, 480, 440, 448 and hence equality.

An odd half costs at least 4 per coordinate, or 512. Choosing a target parity different from its nearest label adds at least 32, since 6²−2² = 32. In an even half each residue-4 coordinate modulo eight costs at least 16. A multiple of eight has a known label and changing it costs at least 64. The four affine functions W_e/4 modulo two are distinct. Between two batches the change in W is zero on one affine hyperplane and ±4 elsewhere. Therefore at most one batch is fully divisible by eight. The even half costs at least 768 if one is fully divisible, and at least 1,024 otherwise. Each nonzero affine function has weight at least 16.

Call a pair with two known equal labels a mismatch. It forces one parity change. A fully known label has even weight because each quadratic monomial, including lower degrees, has even weight on five bits. It cannot be all ones, since 32 magnitudes of at least six would exceed energy 1,024.

### Linear equations and changes of label

Q is the 16-dimensional space of quadratic truth tables on five bits. The program checks the rank of its monomial basis. MAP acts on a top label A and a **complemented** bottom label B. Its batch e is the word A(i) XOR B(p_e(i)). Using the actual labels of a fully known batch as reference, this word gives the mismatches there. Its rank is checked to be 31 at every batch, so the kernel consists exactly of simultaneous constant changes. Zero would force one actual label to be all ones. The image is the even-weight subspace. `anchor` checks lifts of the differences between coordinate 0 and every coordinate i. XORing these lifts at the set bits of an even word gives a preimage.

For an odd half take e as reference. With z the signs after its toggle, the change to batch k is

    −2(z(t_e)χ_j(t_e) + z(t_k)χ_j(t_k)).

It is nonzero on a parity class D_k of (t_e XOR t_k)·j. There its sign is −z(t_e)χ_j(t_e), independent of k. A step of magnitude four changes the rounded label precisely when that sign agrees with the old residual sign (−1)^ℓ. The indicator F of agreement is affine. Thus the changes are F AND D_k. `profiles` tries all 64 affine F and either class for each of three k, leaving 505 distinct profiles per orientation. An even half with a fully divisible reference retains its label on the unchanged class in each other batch. `unchanged` tries all eight class choices.

### Two even or two odd halves

With two even halves, a missing fully divisible batch on either side already suffices. Otherwise the baseline is 1,536, so one known mismatch suffices. Restrict MAP to the intersection of the two sets of known positions. For equal reference batches the full reference has rank 31. For distinct references `even_even` checks rank 31 for all 12 ordered choices and all 8² pairs of class choices. No mismatch would again force an all-one label.

With two odd halves the baseline is 1,024, so we need 18 mismatches. Each batch has an even positive count by the full rank test. If a total below 18 is possible, either some batch has two, or all four have four. In the first case use every possible batch of weight two as reference. At least one other batch has at most four errors, since three counts of six already exceed the budget. In the second case reference batch zero suffices and batch one has four.

For each reference error word lift its two quadratic labels and propagate through MAP. Simultaneous complementation cancels. The actual errors are this prediction XOR the two change profiles. `odd_odd` groups all 505² profile sums by a 16-bit half of the batch required to have at most four errors. One half must have at most two. For both halves the code tries all 137 words of weight at most two as differences, then checks the entire 128-bit distance for every candidate hit. Every hit has at least 18 errors.

### Mixed halves without a fully divisible batch

The baseline is at least 1,536. We require two mismatches. Before the four single toggles the even half was odd. A toggle by ±2 gives a multiple of eight precisely where it cancels that original residual. Its known positions therefore form a parity class of (m XOR t_k)·j for the linear part m of the original residual sign exponent. Its labels there equal the original nearest labels. If m equals a toggle index, the class is full or empty. Full is excluded by hypothesis, and empty would charge 32 rather than 16 positions in that batch, enough by itself.

For each orientation, each remaining m and all 16 class choices, restrict MAP to these 64 positions, using the original label and the opposite half's batch-zero label. Rank is 31. Binary elimination gives a linear remainder modulo the image. For each opposite odd profile the verifier checks that its remainder differs from every unit-error remainder. A zero remainder occurs only with zero lift, again forcing constant labels. This excludes zero and one mismatch.

### Mixed halves with a fully divisible batch

Take that batch as reference e. The baseline is 768 + 512 = 1,280, so only patterns with at most nine mismatches need further work. There are 32 known positions at e and 48 elsewhere. For each orientation, e and even class choice, `near` finds all such patterns.

* With two or four errors at e, enumerate their positions, lift to the two labels and predict the other 48 bits. Compare against every projected odd change by XOR and popcount.
* With six or eight errors at e there are at most three elsewhere. Restrict MAP to the other 48 bits and check rank 31. Enumerate the error words of weight at most three there. A projected change and an error word yield a solution exactly when their remainders agree. XORing the two lifts then predicts the reference errors uniquely, as the simultaneous constant change cancels. Check their weight and the total.

The reference weight is positive and even, so these cases exhaust the possibilities. Restore every full change giving the projected one. There are 1, 21 and 79 surviving patterns of weights 7, 8 and 9 respectively. For each pattern `finish_mixed` tries both complementary preimages, undoing the bottom complementation.

### Recovering signs from the labels

For an even reference label A the transform is 8A modulo 16. For an odd reference label B we first normalize the transform to 2+8B modulo 16. In either case let X be the input positions with negative signs. The transform equals

    32 [j=0] − 2 Σ_{i in X} χ_j(i).

At a monomial indexed by a subset M of at most two bits, the first term contributes a multiple of 16. The second contributes (−2)^(1+|M|) times the number of i in X containing M. Successive differences followed by division by that factor thus determine the parity of each of 16 counts. These are exactly the binary inner products of the mask of X with the basis of Q.

The program checks rank 16 of this moment map and verifies that the 16 independent basis words of Q lie in its kernel. Consequently its kernel is Q. `from_label` finds one lift and tests all 65,536 translates by Q against the actual 32 residues. For the normalized odd half all 32 translations of each surviving input are allowed. Global negation leaves every magnitude unchanged.

The verifier keeps even spectra with the required divisibility pattern. For each even magnitude u and opposing odd label b the cost above the odd baseline is at least

    min(u² + 32(1−b), (u−8)² + 32b).

These are the two possible choices of axis. Discard a row if the sum reaches 1,088, since 512 + 1,088 = 1,600. Check all four batches of the translated odd inputs against their prescribed labels. Direct evaluation of 2 Σ max(|u|,|v|) on the remaining 692 pairs finishes the proof of S ≤ 1,848.

## The 128 × 128 square

This part follows dotneet's #513 construction and certificate. Given two absolute Walsh spectra of length 64, a permutation can select at most their 64 largest combined entries in the sum of maxima. Write L(k) for an upper bound on the sum of the largest k entries of a single spectrum. Then

    S ≤ 2 max_k (L(k) + L(64−k)).

The following necessary tests give a finite relaxation. `spectra` lists the magnitudes divided by two in descending order with common parity and sum of squares 1,024. It reserves the minimum remaining energy and stops descending when even filling all remaining slots at the current magnitude gives too little. The following tests use the original scale.

A quadratic on m binary variables has weight 2^(m−1) or 2^(m−1) ± 2^(m−1−r) for 0 ≤ r ≤ floor(m/2). Indeed, isolate a product xy and complete xy+xL+yM to (x+M)(y+L) plus terms in the remaining variables. Iterating gives disjoint products and affine terms. An unpaired linear variable balances the signs. Otherwise each product halves the absolute bias. In particular weight 16 on six variables requires one product and the support is an affine four-flat.

**Odd spectra.** Normalize every entry to 2 modulo eight as above. Inversion at zero requires the signed sum to be ±64. The number differing from 2 modulo 16 must be a quadratic weight. One further histogram would have twelve 14s, sixteen 10s and thirty-six 2s. It would normalize to V = 2 + 8·1_A − 16·1_B with disjoint A and B of sizes 16 and 12. The label is the indicator of A, so translate frequencies to make A a linear four-flat. At each nonzero point of its annihilator, |128 − 16 H(1_B)| = 64 by inversion. Thus H(1_B) is 4 or 12 there and is 12 at zero. Its sum over the annihilator is positive, contradicting orthogonality, which gives 4|A ∩ B| = 0.

**Even spectra.** The number of multiples of eight is 0, 32 or 64 by affinity. Keep both constant cases. For 32 multiples, move the corresponding hyperplane to the first half by an affine change. The label restricted there is quadratic on five bits by the same coefficient argument. With b and c the two halves of the relabeled sign input, put f = (b+c)/2 and g = (b−c)/2. These ternary vectors have complementary supports and the spectrum is (2Hf, 2Hg) for H of order 32. Hence s, the support size of f, equals the sum of squares of the first half divided by 128. It must be integral, and no first-half entry exceeds 2s in magnitude. When s = 0, g is a sign word with odd transform and normalized sum ±32.

Three exclusions remain. The table lists magnitudes **before** doubling. Entries of Hf omitted from the table are zero. The energies and lengths force the stated counts when the tests in `admissible` trigger.

| s | Nonzero magnitudes of Hf | Excluded magnitudes of Hg |
|---:|---|---|
| 4 | eight 4s | twenty-four 6s and eight 2s |
| 4 | eight 4s | one 10, twenty-one 6s and ten 2s |
| 8 | two 8s and eight 4s | twenty 6s and twelve 2s |

In each case Hf attains magnitude s, so f agrees with a signed character on its support D. A character has constant sign on D precisely when its frequency annihilates the span of the differences of D. Thus if D has affine dimension d there are 2^(5−d) full magnitudes, and the histogram is that of H(1_D). The four-point support is an affine plane. The eight-point support spans an affine four-flat. Affine input changes preserve absolute histograms, so normalize the plane to {0,1,2,3}, or the four-flat to the first 16 points with affine basis {0,1,2,4,8} in D. Of the 165 choices of three additional points, exactly ten give the required histogram.

For each hole D, `folded_support` enumerates g zero on D with arbitrary signs off D. Multiplying by a signed character allows fixing six signs on affinely independent points, verified by elimination on the augmented coordinates. This leaves 2^22 masks for the plane and 2^18 per eight-point hole. A five-stage integer Walsh transform checks all of them. If every magnitude belongs to {2,6,10}, there must be at least two tens for the plane and at least one for the other holes. This rules out all three rows.

There are 3,670 remaining candidate lists. Taking their largest prefix sums gives max_k (L(k)+L(64−k)) = 692. The explicit top and bottom masks in `block128` have top-30 sum 332 and top-34 sum 360 respectively. Pairing their magnitudes in opposite orders and directly scoring the resulting matrix attains 1,384.

## Exact arithmetic and credit

The verifier uses Python integers for masks, packed sums, binary elimination and crossing counts. NumPy signed 64-bit arrays hold words of at most 60 bits, small transform values and bounded costs. Popcounts returned as bytes fit by construction. Each butterfly value has magnitude at most 32. Even the sum of 128 costs bounded by 32²+32 each fits easily. Integer square roots bound the spectrum search. There is no numerical tolerance, probabilistic step or external data dependency. Both optimized Python modes exit before verification.

* [Czabarka, Liu and Székely, The Largest Crossing Number of Tanglegrams](https://doi.org/10.37236/12194), Theorem 1 and equation (5), give the comparison and signed formulation.
* [NickPlaysCrypto](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1), [green87945, #260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) and [woud420, #294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) developed the prefix, outer-block and shifted Walsh methods.
* [dr-jun, #414](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/414), [mrcoven94-1, #460](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/460) and [mrcoven94-2, #489](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/489) contributed paired transforms, packed enumeration, distance bounds and restricted binary ranks.
* [sturdy4days, #543](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/543) contributed the affine point-set method and the 1,228 comparison at 32 × 256.
* [dotneet, #513](https://github.com/dotneet/left-to-solve-biology/tree/ae8027d3529f056f20ca4b3fcf64ce7e302c7e90/evidence/tanglegram-maximum-crossing-number/dotneet-1) supplied the height-15 comparison, P16 and P32, the four-toggle idea, propagation of odd labels, the 128-row construction and its histogram proof. This program adapts that source, including the square verifier, matching and output routines. The four permutations, strengthened 64-row certificate, packed affine implementation and small full-layout checks here were developed with OpenAI Codex. CC BY-SA 4.0.
