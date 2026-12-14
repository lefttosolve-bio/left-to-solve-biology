# A 65,536-leaf tanglegram with minimum crossing number 1,073,637,604

Submission `mrcoven94-4` for [tanglegram-maximum-crossing-number](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number). The single point interval gives the exact minimum for the first matching emitted by the program. It proves γ(65536) ≥ 1,073,637,604. The second matching gives the separate consequence γ(32768) ≥ 268,383,908. Both unrestricted maxima remain open.

| Leaves | Minimum | Comparison | Gain |
|---:|---:|---|---:|
| 65,536 | 1,073,637,604 | dotneet #6733, height-16 companion example, 1,073,637,580 | 24 |
| 65,536 | 1,073,637,604 | sturdy4days #6628, 1,073,637,452 | 152 |
| 65,536 | 1,073,637,604 | Czabarka, Liu and Székely (2024), 1,073,463,296 | 174,308 |
| 32,768 | 268,383,908 | sturdy4days #6628 §6 and #7243, 268,383,900 | 8 |
| 32,768 | 268,383,908 | mrcoven94-3 PR #575, 268,383,896 | 12 |

At height 16 the improvement comes from a different labeling of the degree-eight graph in #6733. It reduces the exact 64 × 512 switching maximum from 3,584 to **3,560**. The key is to count incidences from quadratic Walsh labels before bounding each level set. The same label restricts several levels at once. At height 15 the 1,848 block of #575 combines with the 1,360 Sylvester square of #6628. Repeating the 1,848 block at height 16 would cost 3,696, so we use the new graph there.

## Replay and output

Run `python3 -I run.py > output.txt` in the Python 3.12 and NumPy 2 environment. No network, input files or search are needed. Assertions must be enabled. The first two lines summarize the witnesses in descending order of size. The third line contains both entire records, compressed to fit the output cap. The last line is `{"interval": ["1073637604", "1073637604"]}`. To recover the records use

```python
import base64, hashlib, json, lzma, pathlib
lines = pathlib.Path("output.txt").read_bytes().splitlines()
box = json.loads(lines[-2])
raw = lzma.decompress(base64.b64decode(box["json_xz_base64"], validate=True))
assert hashlib.sha256(raw).hexdigest() == box["sha256"]
for rec in json.loads(raw):
    pathlib.Path(str(rec["n"]) + ".json").write_text(json.dumps(rec))
```

Each record includes both Newick strings `L` and `R` with numeric leaves starting at zero, the right partner `matching[x]` for every left leaf x, the exact `minimum`, the `layer_maxima` in left depth order and the two attaining layouts. Character i of `left_flips[k]` or `right_flips[k]` tells whether to swap the children at original prefix i of depth k. Each `matching_sha256` hashes the right labels as consecutive four-byte little-endian unsigned integers. The program checks the decompressed records for equality before printing.

| Rows | Columns at height 16 | Maximum | Columns at height 15 | Maximum |
|---:|---:|---:|---:|---:|
| 1 | 32768 | 32768 | 16384 | 16384 |
| 2 | 16384 | 16384 | 8192 | 8192 |
| 4 | 8192 | 12288 | 4096 | 6144 |
| 8 | 4096 | 8960 | 2048 | 4480 |
| 16 | 2048 | 6440 | 1024 | 3232 |
| 32 | 1024 | 4716 | 512 | 2396 |
| 64 | 512 | 3560 | 256 | 1848 |
| 128 | 256 | 2720 | 128 | 1360 |

Every listed block also appears transposed, except the 128 × 128 square, which appears once. The signed totals are 175,672 and 86,712. Subtracting them from 2,147,450,880 and 536,854,528 respectively and dividing by two gives the reported minima. A bottom-up mergesort counts the actual inversions of the matched orders independently.

The published lower bound at height h is n(n−1)/4 − h·2^(h−2). There is a limit to the improvement obtainable from this layer construction at height 16. With r rows and 32768/r columns, uniform random row signs give expected optimized score 32768·binom(r,r/2)/2^r for even r, by the binomial distribution of a column sum. One row gives 32768. Summing these expectations once per transpose pair over the eight row sizes and rounding up gives at least 86,983 for the deficit from n(n−1)/4. Thus no construction of this form can gain more than 262,144 − 86,983 = 175,161 over the published bound. This restriction applies only to the independent sign layers used here.

## Why the layout minimum separates

Write leaves in binary, most significant bit first. At depths k and t with k+t = h−1 use the shorter prefix as row and the longer as column, with the left prefix as row in a tie. A one in the column mask means a negative matrix entry. Given x, start y empty. After t bits of y have been constructed, append bit t of x counted from the low end, XORed with the table bit for the k-bit prefix of x and the current y. This defines the entire matching.

For every k+t = h, `construct` checks that all n pairs of prefixes occur exactly once, including the cases that check bijectivity. At sum h−1 each box thus has two matches, one in each child on either side. The verifier checks their next-bit XOR against the prescribed entry. At smaller depth sums each of the four child boxes has equal size by subdivision to sum h. At larger sums there is at most one match in the parent box.

For two internal nodes let a,b,c,d be their four child-box counts in row order. Among pairs having these nodes as their two lowest common ancestors, agreements minus crossings equal ad−bc in reference order. A swap at either node changes the sign. Every unordered pair contributes at exactly one such node pair. The preceding counts make the determinant zero except at depth sum h−1, where it equals the table sign. This is the signed form of the brief's independent right-node optimization.

Each internal node now belongs to exactly one contributing matrix. Hence the choices separate across matrices, covering all 2^(n−1) choices on each tree. For fixed row mask x and column masks c, maximizing the individual column signs gives

    S(x) = Σ_c |r − 2 popcount(x XOR c)|.

Taking each maximum and adding proves the global bound, and combining the attaining signs realizes it. At height 15 the central square contributes only once.

As an independent implementation check, `crosscheck` constructs small instances at heights 3 and 4. `orders` recursively lists all orders by concatenating child orders both ways. For each edge pair, `brute` stores the relative order of its endpoints on each side. The Hamming distance between the two order words counts crossings directly. It compares **all** 128² and 32,768² ordered layout pairs, without a symmetry reduction or determinant formula. The minima 9 and 48 agree with the small block sums.

## Outer blocks

Through eight rows, use every column up to negation with equal multiplicity and check every row mask. At height 16 on sixteen rows, take all masks having bit zero clear and the XOR of the selected indices zero. These 2,048 columns form a binary subspace. Translating a row mask by any member permutes the columns. The code marks each covered coset and scores one representative, giving 6,440.

For the other 16-row block and both 32-row blocks, use points p_i in binary dimension d. Column j has bit i equal to p_i·j. Adding any affine function of the points to a row mask translates column indices and possibly complements all columns. The first d+1 points are zero and a basis, so their signs can be fixed positive. On 16 rows this leaves 32 masks for direct evaluation.

For 32 rows, `affine` evaluates the score on every remaining assignment with one integer Walsh transform. For f(x) = |32−2 wt(x)|, its unnormalized binary Fourier coefficient at any word of weight k is

    C(k) = Σ_i Σ_j (−1)^i binom(k,i) binom(32−k,j) |32−2(i+j)|.

Indeed i and j count ones inside and outside that word's support. In the inversion formula for f, summing over the 2^d translated columns kills all frequencies whose selected points have nonzero XOR, and multiplies each surviving term by 2^d. Odd weight coefficients vanish by complementation. Each free suffix of a surviving even word determines exactly one prefix. The d basis positions clear the XOR and bit zero fixes parity. The routine constructs these words by XOR, indexed by the free suffix. As the row mask prefix is zero, the character depends only on that suffix. A butterfly transform of C(weight) therefore yields all scores multiplied by 2^(32−d). Every division is checked. The maxima over 2^21 and 2^22 representatives are 4,716 and 2,396, both rescored directly.

## Walsh tools for the inner blocks

For m = 5, 6 or 7, put χ_j(i) = (−1)^(i·j) and W(j) = Σ_i z(i)χ_j(i) for signs z. The Walsh matrix H is symmetric and H² = 2^m I by cancellation. Thus Σ W² = 2^(2m). A paired block stacks column i above column p(i) and includes both relative signs, for a checked permutation p. Its two dot products u+v and u−v contribute 2 max(|u|,|v|), where u and v come from the two half-transforms.

Expand χ_j(i) as the product of 1−2j_b over set bits b of i. The coefficient at a degree-d monomial in W is (−2)^d times a sum of 2^(m−d) signs. Coefficients of degrees at least 1, 2, 3 are therefore divisible by 4, 8, 16 respectively. We use two cases.

* An **even** transform has residue 0 modulo four. W/4 modulo two is affine. If W is everywhere divisible by eight then W/8 modulo two is quadratic, meaning degree at most two.
* An **odd** transform has residue 2 modulo four. The affine bit ℓ = (W−2)/4 modulo two gives W = R + 2(−1)^ℓ with R the nearest multiple of eight. The label R/8 modulo two is quadratic. Indeed 2(−1)^ℓ is twice a signed character and its coefficients from degree three onward are divisible by 16. All coefficients of R are divisible by eight by successive differences.

For odd W, multiplying W by (−1)^ℓ gives a spectrum congruent to 2 modulo eight with the same labels. This corresponds to translating the input and possibly negating all signs. An affine frequency change also preserves Walsh feasibility, by a linear relabeling and multiplication of the input by a character.

## The new 64 × 512 block

Index each frequency by i = 4u+a with u in 0..7 and a in 0..3. Replace a by a XOR [u=0] on both sides. Join i to j = 4v+b when the XOR of their two modified low parts equals the low two bits of uv in the field with polynomial X³+X+1. In particular the labeling exchanges 0 with 1 and 2 with 3 on both sides of the natural order. For every edge take the two stacked Walsh columns with relative signs + and −. With U,V the 32-point transforms of the two halves and X,Y their magnitudes, the row score is

    S = 2 Σ_{ij edge} max(X_i,Y_j).

The program directly checks that the incidence matrix T is symmetric, zero-one, of degree 8, with TTᵀ = 8I+2(J−K). Here J is all ones and K indicates membership in the same four-element group. The mask `0x566a6aa8aaa59996` gives S = 3,560 by direct scoring. The following bounds exclude any higher score.

### Magnitude lists and the first estimate

Following dotneet #6733, `walsh_lists` builds every sorted absolute spectrum on five bits. On four bits multiply the input signs by a signed character to make the signs at zero and the four basis vectors positive. This only translates the absolute spectrum, so restore all 16 translations after enumerating the 2^11 sign choices. There are 2,261 indexed magnitude lists. The two halves of a five-bit input yield at index i the two magnitudes x_i+y_i and |x_i−y_i|, in either order. Applying the same index permutation to both halves preserves the sorted result. The program checks closure of the library under the indicated translations and shears. It visits one first half per generated orbit, retaining all second halves, and finds 40 sorted lists.

For even k from 0 through 30, write A = {i : X_i > k}, B = {j : Y_j > k}, a = |A|, b = |B|. If e counts their common edges then

    S = 4 Σ_k [8(a+b) − e(A,B)].

This counts the edges crossing each magnitude threshold at least at one end. The centered matrix T−J/4 kills group constants on both sides, since each vertex meets each opposite group once by the defining equation. Its Gram matrix is 8(I−K/4). Projecting the indicator of A off the group constants gives squared length a−Σ c_i²/4 where c_i are the eight group counts. The minimum sum of squares at fixed total a uses counts differing by at most one, by unit transfers. Put D(a) = 4a minus this minimum. Cauchy–Schwarz and regularity give the lower bound

    e(A,B) ≥ max(0, 8(a+b−32), ceil((ab−√(8 D(a) D(b)))/4)).

Replacing the root by its integer floor leaves the ceiling unchanged. This is `edge_floor`.

### Coupling the level sets by a common label

The new step applies when the first estimate exceeds 3,560. Suppose Y comes from an odd transform or one divisible throughout by eight. By the preceding Walsh identities the nearest label

    q_j = floor((Y_j+4)/8) mod 2

is quadratic, including after taking absolute values. Its weight is fixed by the sorted list. Enumerate every word of that weight among the 2^16 quadratic truth tables on five bits. The same words form `KERNEL` in the companion check below. Let C be its support and P_q(a) the sum of the a smallest coordinates of T 1_C. For any A of size a, e(A,C) ≥ P_q(a).

For a threshold k the numbers l = |C ∖ B| and g = |B ∖ C| are determined by the list, since membership in C is a function of the magnitude. Deleting each of the l vertices removes at most eight incident edges from A. Adding each of the g vertices contributes at least max(0,a−24) edges from A. Therefore

    e(A,B) ≥ P_q(a) − 8l + g max(0,a−24).

Take the stronger lower bound at each level, sum for the same q over all levels, then maximize over q. Taking a separate worst q at every level would lose information. The symmetry of T allows the same argument with X and Y exchanged. The minimum of the valid upper bounds covers each of the 820 unordered pairs of lists. This gives 3,560, attained as above. Both transposed layers benefit, so the decrease of 24 in the block maximum raises the crossing minimum by 24.

## The 64 × 256 companion block from #575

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

## Exact certification of the 128-row layers

Use the standard seven-bit matrix H, with no frequency permutation, once at height 15 and twice side by side at height 16. Repetition doubles the score for every fixed input. For H the exact maximum is 1,360 by Theorem 1.1 of [Maciej Nowicki and Eve, The Maximal Excess of the Sylvester Hadamard Matrix of Order 128](https://doi.org/10.5281/zenodo.22017544), version 1.0.0-rc2. We use the mathematical reductions of that computer-assisted preprint, Sections 2 through 7, and rerun its finite checks in `sylvester_check`. This includes the three dual certificates converted to integers inside this file. The Section 4 signs have absolute Walsh multiplicities 40, 40, 36, 12 at 6, 10, 14, 18, giving 1,360.

Here is the argument behind the replay. Write E for the sum of absolute Walsh entries. A quadratic sign β on m bits with polar rank r has 2^r nonzero transform entries of magnitude 2^(m−r/2). Indeed, square a coefficient and group the double sum by the difference of the two inputs. Summing over the first input kills every difference outside the polar radical. On the radical the remaining signs form a character, giving zero or 2^(2m−r). The rank is even by alternating elimination. This gives the possible weights in `ALLOWED6` and `ALLOWED7` by looking at the constant coefficient. A balanced sign has the constant coefficient outside its support.

### Odd signs at order 128

For an odd number of negative inputs, normalize the spectrum as above by a signed character. Call it q = 2+8z with sum S = ±128, squared sum 16,384 and quadratic bit b = z mod 2. Set β = (−1)^b and z = b+2r. Then q = 6−4β+16r. If q = Hf, the inverse gives

    Hr = 8f − 48 δ₀ + Hβ/4.

At zero f(0) = S/128. The weight p of b determines Hβ(0) = 128−2p and fixes the rank if unbalanced. `forced128` retains the exact cost at zero and minimizes the squared right side at each other frequency, trying all possible ranks when balanced. The sum bounds 128 Σ r² from below.

The norm E is a multiple of four because all 128 magnitudes are 2 modulo four. Cauchy–Schwarz gives E² ≤ 128³. For each E above 1,360 in range, the two moment equations fix Σ z and Σ z². Consequently they fix the total of the nonnegative slacks

    10z² + 6z + 14 − 3|2+8z|.

`decompositions` enumerates every multiplicity of positive-slack values in the full coefficient range. The multiplicities at −2, −1, 1 follow uniquely from the moments and length. The weight and energy tests leave the eight rows explicitly checked by `verify_odd128`. Each has p = 72 and polar rank six.

For clarity, in coordinates along the one-dimensional radical, β(y,t) = B(y) for a six-bit bent sign B. Write s(y) = r(y,0)+r(y,1). On the 64 support frequencies the nonzero-frequency minimum magnitude of Hr is 4. Each exception has magnitude 12 and costs 128 extra squared units. Inverting the support restriction gives 4s = T − 2B − c, where c is 4 for S negative and 3 for S positive. T is the sum of the signed nonconstant characters at the exceptional frequencies. To see the constants, the minimal spectrum on the support is −HB/2, with zero-frequency correction −64 or −48 and changes of ±16 per exception.

For negative S this requires T ≡ 2 modulo four. Zero terms or two terms fail since a pair of distinct characters cancels somewhere. Four terms force T = ±2, so at B = +1 the pair sums are negative, excluding a positive r there since both entries are at least −1. With six terms only four points can have |T| = 6 by Parseval. Each positive r on B = +1 requires a separate such pair, and seven are required. For positive S, T ≡ 1 modulo four excludes a single nonconstant term. Three terms force T in {1,−3}, again excluding a positive r at B = +1. These cases exhaust the surviving rows.

### Even signs at order 128

Write the spectrum as 4g. The parity of g is affine. Let u = |g|, so Σ u² = 1,024.

* If every u is even, 6u ≤ u²+8 and parity give Σ u ≤ 340.
* If every u is odd, Σ (u−1)(u−3) = 1408−E. Above 1,360 only 1,3,5,7 can occur since E is a multiple of eight. Write g = −3β+4k with β a quadratic sign from the next bit of g. Then Hk = 8f+3Hβ/4. The minimum squared norm of this right side over possible ranks is 5,120 at rank six. For magnitudes 1,3,5,7 the squared k values are 1,0,4,1. The remaining cases in `verify_even_p0_p128` have E = 1,376 or 1,368 and Σ k² = 40 or 46. At rank six each nonminimal support entry costs 384 extra. Pairing along the radical after absorbing a possible linear modulation of β gives 4s = 2B+T for the corresponding k pair sums. The zero or two exceptional terms in T cannot give 2 modulo four everywhere.
* Otherwise change frequency coordinates so one half g₀ is even and g₁ is odd. The Walsh recursion gives two six-bit odd spectra 2(g₀+g₁), 2(g₀−g₁). Their coordinatewise absolute maxima sum to E/2. The pair lemma below gives at most 680.

### Six-bit pair lemma and integer duals

Normalize both odd spectra independently. Each coordinate v = 2+8z has bit b and remainder r as above. Each spectrum has moments 64σ and 4,096 with σ = ±1. Its quadratic weight is p. The inverse relation is Hr = 4f−24δ₀+Hβ/4 at order 64, giving 64 Σ r² ≥ `energy64(σ,p)`. Including an infeasible balanced rank six in the minimum can only weaken this lower bound.

Count pairs of canonical entries (a,b) in the 16 × 16 possible states. Seven equalities specify count, both sums, both squared sums and both bit weights. Two inequalities bound the negatives of the two remainder energies from above. For each parameter tuple `check_dual` verifies an integer linear combination of these constraints. The inequality multipliers are nonpositive. The combined coefficient in each state is at most −384 times its gain max(|a|,|b|), and the combined right side is at least −384·680. Summing proves the claim. The code checks that the keys cover exactly 319 of the 324 tuples.

For the other five tuples a violation would require a sum of at least 684 by congruence. Add its negative as a third upper constraint and use six more checked combinations to bound the individual remainder energies. After swapping spectra if needed, the (σ,p) pairs and allowed energies are

| Pair | First energy | Second energy |
|---|---|---|
| (+,24), (+,24) | 16 or 18 | 16 or 18 |
| (+,24), (+,28) | 16 | 18 |
| (+,24), (−,16) | 16 | 22 |

Here Σ r² ≡ Σ r modulo two, excluding 17. The sum and sum of squares of z fix the remainder sums in both bit classes once the energy is known. Enumerating the two classes with |r| ≤ 4 covers all possibilities. Opposite sorting minimizes the sum of coordinatewise minima by the exchange inequality. `verify_exception_hists` keeps precisely the dangerous histogram pairs for the first line and checks the other extremal types. The names Y, A, D, W, Z follow Section 7 of the preprint.

For Y, the bit-one set Q has weight 24 and rank four. Its 16 locations R with remainder −1 meet each coset of the four-element radical once. Indeed equality in the energy bound forces the transform of the indicator of R to vanish on the annihilator of the radical away from zero. For a second 24-set, an intersection of at least six already raises the sum of minima by at least 24 above 128. For Y with Y we need eight common high coordinates, so we also use that the intersection is a multiple of four by the possible weights of the XOR. For smaller intersections the enumeration in `verify_quadratic_geometry` checks all 2^22 quadratics relative to the canonical Y set. At intersection zero the second set comprises six disjoint full radical cosets with the same radical. At intersection four each side has at least two full cosets outside the other. Including the transversals gives at least eight high overlaps for Y with Y and at least six for Y with A or D. The sums of maxima are therefore at most 680. The canonical form follows by choosing a symplectic basis on the quotient and translating to remove linear terms, with the weight fixing the constant.

For the last line the pointwise majorant checked on `VALUES` gives norm at most 396 for the second spectrum. Equality is required and forces Z. Its rank-two 16-set would have to be disjoint from both Q and R. An affine four-flat in the zero set of the rank-four quadratic projects to a totally isotropic space of dimension at most two in the quotient. Thus it contains the radical in its direction and meets R, a contradiction.

For Y with W, eight common high locations suffice. Exhausting the 28-sets with intersection below eight gives 30,720 possibilities of intersection six. The code checks affine permutations preserving Q and covers exactly those possibilities by two orbits. For each representative, `build_yw_lp` expresses the two remainder indicators, their coordinatewise products and inverse sign bits as variables between zero and one. It enforces the counts and inverse Walsh equations. For each product w of indicators x,y the inequalities are w ≤ x,y and w ≥ x+y−1. The objective is the sum of minima, expanded on the four Boolean states per coordinate. `verify_yw_duals` checks signed multipliers and adds the negative part of each residual objective coefficient as a valid lower bound on its contribution. The resulting bounds are 64,000/384 and 60,672/384. The sum is divisible by four, hence at least 160, leaving at most 840−160 = 680. This finishes the upper bound.

## Arithmetic and provenance

The certificate uses Python integers and NumPy signed 64-bit arrays. The largest magnitude of a full-cube Fourier coefficient is bounded by 32·2^32. Even summing 2^22 such terms gives at most 2^59, including all intermediate butterflies. The other arrays store masks of at most 60 bits, counts, and small scores. Byte popcounts never exceed 60 and are widened before signed subtraction. The graph prefixes are at most 256. The 128-coordinate cost sums are bounded by 128·(32²+32). Large truth tables and dual sums use Python integers. Root bounds use integer square roots. No floating-point arithmetic, optimizer, network access or unverified numerical tolerance enters the computation.

The SHA-256 of the decompressed two-record JSON is `1c37d5091c4d6bfbc4547b78b80f8c241d412b8fb8bab426bd0ebc4419879c6f`. A separate replay parsed both Newick pairs, reconstructed their orders, checked the signed contributions and counted inversions with a Fenwick tree.

## Credit and changes

* [Czabarka, Liu and Székely (2024), The Largest Crossing Number of Tanglegrams](https://doi.org/10.37236/12194), Theorem 1 and equation (5), give the comparison and signed formulation.
* NickPlaysCrypto #384, [green87945 #260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) and [woud420 #294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) developed the prefix and outer-layer methods. Credit also goes to AgenticEdge-CA #5349 and keiichisince1986-bot #5507 for earlier work on these constructions.
* [#460 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/460), [#489 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/489) and [dr-jun #414](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/414) contributed paired transforms, distance bounds and binary rank tests. [sturdy4days #543](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/543) contributed the affine point-set method. The credit line in #575 identifies #543 as sturdy4days-8. The files in #543 are under sturdy4days-22.
* [#513 (dotneet-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/513) supplied P16, P32, the four-toggle idea and propagation of odd labels. [#575 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/575) supplied the height-15 permutations, 1,848 certificate, small exhaustive checks and the matching and layout code. The corresponding proof sections are adapted from #575.
* sturdy4days #5487, #6612 and [desk #6628 (sturdy4days-28)](https://github.com/sturdy4days/left-to-solve-biology/tree/c3a7b2478c8f25e8c3affb0f8cecc13e4cf254f2/evidence/tanglegram-maximum-crossing-number/sturdy4days-28) supplied the 10-dimensional points and Sylvester application. See also [desk #7243 (sturdy4days-29)](https://github.com/sturdy4days/left-to-solve-biology/tree/acdeda8c9abb140c2faa1b68bea021e47398052b/evidence/tanglegram-maximum-crossing-number/sturdy4days-29) for the standalone height-15 comparison and dotneet #6656 for the earlier check.
* [Desk #6733 (dotneet-2)](https://github.com/dotneet/left-to-solve-biology/tree/08ad8bb3579bf583573928b729a3aa276db370b1/evidence/tanglegram-maximum-crossing-number/dotneet-2) and handoff #6734 supplied the 65,536 comparison, incidence graph, sorted-spectrum enumeration, centered matrix estimate, short code and compressed-output convention. This submission changes the labeling and adds the joint quadratic incidence bound and attaining mask. It also implements the Fourier coset evaluation and combines the two height-15 improvements.
* [Maciej Nowicki and Eve, Zenodo 22017544](https://zenodo.org/records/22017544) supplied the H128 theorem, signs, verifier and three certificate datasets under the [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) license recorded on Zenodo. The source verifier SHA-256 is `d5e1adbf38004ffccd93a22d499635af25e6be396b7029ebd9705c30a393ba2a`. This adaptation embeds the data, clears denominators, checks exact parameter coverage, adds affine generator tests and shares common checks across both heights.

Prepared with OpenAI Codex. Distributed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
