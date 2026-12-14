# A 65,536-leaf tanglegram with minimum crossing number 1,073,637,652

Submission `mrcoven94-6` for [tanglegram-maximum-crossing-number](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number). The interval in `claim.json` gives the exact minimum over all layouts of the first pair. The same program certifies a second pair at 131,072 leaves. These are lower bounds on the unrestricted maxima γ(n). Both unrestricted values remain open.

| Leaves | Exact minimum here | Previous example | Gain |
|---:|---:|---|---:|
| 65,536 | 1,073,637,652 | #607 (mrcoven94-5), 1,073,637,636 | 16 |
| 65,536 | 1,073,637,652 | #593 (mrcoven94-4), 1,073,637,604 | 48 |
| 65,536 | 1,073,637,652 | dotneet #6733, 1,073,637,580 | 72 |
| 65,536 | 1,073,637,652 | sturdy4days #6628, 1,073,637,452 | 200 |
| 65,536 | 1,073,637,652 | Czabarka–Liu–Székely (2024), 1,073,463,296 | 174,356 |
| 131,072 | 4,294,757,092 | #607 (mrcoven94-5), 4,294,757,072 | 20 |
| 131,072 | 4,294,757,092 | dotneet #6733, 4,294,757,036 | 56 |
| 131,072 | 4,294,757,092 | Czabarka–Liu–Székely (2024), 4,294,377,472 | 379,620 |

Two changes account for all the gains over #607. Both 32-row matrices come from point sets with a symmetry of order five. Their switching maxima fall from 4,716 to 4,708 and from 9,328 to 9,308. At height 16, negating rows 17 and 19 together in the second Walsh copy lowers the 128 × 256 maximum from 2,712 to 2,704. Each changed block occurs twice, once in each orientation. A decrease of one in a block maximum therefore adds one crossing to the layout minimum.

## Replay and output

Run `python3 -I run.py > output.txt` in the Python 3.12 and NumPy 2 environment. No network, input files or search are needed. Assertions must be enabled. The first two lines summarize the witnesses in ascending order of size. The third line contains both entire records, compressed to fit the output cap. The last line is `{"interval": ["1073637652", "1073637652"]}`. To recover the records use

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

| Rows | Columns at height 16 | Maximum | Columns at height 17 | Maximum |
|---:|---:|---:|---:|---:|
| 1 | 32768 | 32768 | 65536 | 65536 |
| 2 | 16384 | 16384 | 32768 | 32768 |
| 4 | 8192 | 12288 | 16384 | 24576 |
| 8 | 4096 | 8960 | 8192 | 17920 |
| 16 | 2048 | 6440 | 4096 | 12880 |
| 32 | 1024 | 4708 | 2048 | 9308 |
| 64 | 512 | 3536 | 1024 | 7008 |
| 128 | 256 | 2704 | 512 | 5408 |
| 256 | | | 256 | 4064 |

Every rectangular block also appears transposed. The signed totals are 175,576 and 354,872. Subtracting these totals from 2,147,450,880 and 8,589,869,056 respectively and halving gives the two minima. The program also counts the inversions of the actual matched orders by bottom-up mergesort.

The published lower bound at height h is n(n−1)/4 − h·2^(h−2). There is a limit to the improvement obtainable from this layer construction at height 16. With r rows and 32768/r columns, uniform random row signs give expected optimized score 32768·binom(r,r/2)/2^r for even r, by the binomial distribution of a column sum. One row gives 32768. For 16 rows the expectation is exactly 6,435. For 32, 64 and 128 rows it is between 4,585 and 4,586, between 3,255 and 3,256, and between 2,306 and 2,307 respectively. Each switching score is even. Rounding each expectation up to the next allowed value and summing once per transpose pair gives a deficit of at least 86,986 from n(n−1)/4. This limits the gain over the published bound to 262,144 − 86,986 = 175,158 for the independent layers used here.

## Why the layout minimum separates

Write leaves in binary, most significant bit first. At depths k and t with k+t = h−1 use the shorter prefix as row and the longer as column, with the left prefix as row in a tie. A one in the column mask means a negative matrix entry. Given x, start y empty. After t bits of y have been constructed, append bit t of x counted from the low end, XORed with the table bit for the k-bit prefix of x and the current y. This defines the entire matching.

For every k+t = h, `construct` checks that all n pairs of prefixes occur exactly once, including the cases that check bijectivity. At sum h−1 each box thus has two matches, one in each child on either side. The verifier checks their next-bit XOR against the prescribed entry. At smaller depth sums each of the four child boxes has equal size by subdivision to sum h. At larger sums there is at most one match in the parent box.

For two internal nodes let a,b,c,d be their four child-box counts in row order. Among pairs having these nodes as their two lowest common ancestors, agreements minus crossings equal ad−bc in reference order. A swap at either node changes the sign. Every unordered pair contributes at exactly one such node pair. The preceding counts make the determinant zero except at depth sum h−1, where it equals the table sign. This is the signed form of the brief's independent right-node optimization.

Each internal node now belongs to exactly one contributing matrix. Hence the choices separate across matrices, covering all 2^(n−1) choices on each tree. For fixed row mask x and column masks c, maximizing the individual column signs gives

    S(x) = Σ_c |r − 2 popcount(x XOR c)|.

Taking each maximum and adding proves the global bound, and combining the attaining signs realizes it. At height 17 the central square contributes only once.

As an independent implementation check, `crosscheck` constructs small instances at heights 3 and 4. `orders` recursively lists all orders by concatenating child orders both ways. For each edge pair, `brute` stores the relative order of its endpoints on each side. The Hamming distance between the two order words counts crossings directly. It compares **all** 128² and 32,768² ordered layout pairs, without a symmetry reduction or determinant formula. The minima 9 and 48 agree with the small block sums.

## Outer blocks

Through eight rows, use every column up to negation with equal multiplicity and check every row mask. For sixteen rows at height 16, take all masks having bit zero clear and the XOR of the selected indices zero. These 2,048 columns form a binary subspace. Translating a row mask by any member permutes the columns. The code marks each covered coset and scores one representative, giving 6,440.

At height 17 double the 16-row columns, doubling every score. The 6,440 maximum is optimal within the class of 2,048 columns forming an affine binary subspace, even allowing column negations. To see this, pick any nonzero even-weight word in the orthogonal complement of the column direction space. Such a word exists since the complement has dimension five. At weights 2, 4, …, 16 the full-cube Fourier coefficients of the absolute sum on 16 rows, divided by 32, are respectively 429, −33, 9, −5, 5, −9, 33, −429 by the binomial formula below. The normalized Fourier coefficient of the score at the chosen word therefore has magnitude at least five, since the character is constant on the columns and 2,048/2^16 = 1/32. The same coefficient up to sign occurs in the nonnegative function maximum minus score. Its magnitude is at most that function's mean, proving the lower bound 6,435 + 5. For arbitrary columns the expectation and parity only give 6,436.

### How the two point sets were found

I searched sets consisting of two fixed points and six orbits of size five. This puts 32 points in a space of dimension 10 or 11 without having to choose each point separately. The offline search tried binary linear actions of several orders, screened candidates for repeated pair sums and scored promising sets by the integer butterfly method below. Only the two selected sets enter the certificate. No assumption about the quality of the screen or optimality of the search is needed.

Read the low four bits and the next four bits as elements of GF(16), represented in the polynomial basis with low bit first, modulo X⁴+X+1. The map multiplies those elements by a and b respectively, preserving the remaining bits. The two multipliers in each row have order five.

| d | a | b | Fixed points | Orbit seeds |
|---:|---:|---:|---|---|
| 10 | 12 | 12 | 768, 0 | 234, 358, 214, 814, 758, 310 |
| 11 | 15 | 8 | 1024, 1792 | 68, 347, 1617, 546, 1806, 1112 |

`orbit_points` emits the fixed points followed by each seed and its first four iterates. It checks that all 32 values are distinct, that the two fixed points stay fixed and that the fifth iterate returns each seed. Translate the first point to zero using XOR. In the given order, each point outside the span so far becomes the next basis vector. Record the coordinates of dependent points in encounter order. The returned list puts zero and the basis first, then these dependent points. This specifies the row order of the actual matrices. Translation only changes column signs, an invertible change of basis permutes columns, and a row permutation preserves the maximum.

### Checking the 32-row scores

For both 32-row blocks, use points p_i in binary dimension d. Column j has bit i equal to p_i·j. Adding any affine function of the points to a row mask translates column indices and possibly complements all columns. The first d+1 points are zero and a basis, so their signs can be fixed positive.

For 32 rows, `affine` evaluates the score on every remaining assignment with one integer Walsh transform. For f(x) = |32−2 wt(x)|, its unnormalized binary Fourier coefficient at any word of weight k is

    C(k) = Σ_i Σ_j (−1)^i binom(k,i) binom(32−k,j) |32−2(i+j)|.

Indeed i and j count ones inside and outside that word's support. In the inversion formula for f, summing over the 2^d translated columns kills all frequencies whose selected points have nonzero XOR, and multiplies each surviving term by 2^d. Odd weight coefficients vanish by complementation. Each free suffix of a surviving even word determines exactly one prefix. The d basis positions clear the XOR and bit zero fixes parity. The routine constructs these words by XOR, indexed by the free suffix. As the row mask prefix is zero, the character depends only on that suffix. A butterfly transform of C(weight) therefore yields all scores multiplied by 2^(32−d). Every division is checked. The maxima over 2^21 and 2^20 representatives are 4,708 and 9,308. Direct scoring at row masks 655360 and 954032128, respectively, attains those bounds.

As an independent check outside the submitted program, I recovered the points from the printed matchings by reading the columns indexed by basis vectors. I verified every entry of the two matrices against those points. A Gray code traversal then flipped one free row at a time and updated the actual column sums directly. Among the representatives, 35 attained 4,708 at height 16 and 20 attained 9,308 at height 17.

## Walsh tools for the inner blocks

For m = 5, 6 or 7, put χ_j(i) = (−1)^(i·j) and W(j) = Σ_i z(i)χ_j(i) for signs z. The Walsh matrix H is symmetric and H² = 2^m I by cancellation. Thus Σ W² = 2^(2m). A paired block stacks column i above column p(i) and includes both relative signs, for a checked permutation p. Its two dot products u+v and u−v contribute 2 max(|u|,|v|), where u and v come from the two half-transforms.

Expand χ_j(i) as the product of 1−2j_b over set bits b of i. The coefficient at a degree-d monomial in W is (−2)^d times a sum of 2^(m−d) signs. Coefficients of degrees at least 1, 2, 3 are therefore divisible by 4, 8, 16 respectively. We use two cases.

* An **even** transform has residue 0 modulo four. W/4 modulo two is affine. If W is everywhere divisible by eight then W/8 modulo two is quadratic, meaning degree at most two.
* An **odd** transform has residue 2 modulo four. The affine bit ℓ = (W−2)/4 modulo two gives W = R + 2(−1)^ℓ with R the nearest multiple of eight. The label R/8 modulo two is quadratic. Indeed 2(−1)^ℓ is twice a signed character and its coefficients from degree three onward are divisible by 16. All coefficients of R are divisible by eight by successive differences.

For odd W, multiplying W by (−1)^ℓ gives a spectrum congruent to 2 modulo eight with the same labels. This corresponds to translating the input and possibly negating all signs. An affine frequency change also preserves Walsh feasibility, by a linear relabeling and multiplication of the input by a character.

## The 64 × 512 block at height 16

Index each frequency by i = 4u+a with u in 0..7 and a in 0..3. Join i to j = 4v+b when a XOR b equals the low two bits of uv in the field with polynomial X³+X+1. Here the frequency labels are in natural order. For every edge take the two stacked Walsh columns with relative signs + and −. With U,V the 32-point transforms of the two halves and X,Y their magnitudes, the row score is

    S = 2 Σ_{ij edge} max(X_i,Y_j).

The program directly checks that the incidence matrix T is symmetric, zero-one, of degree 8, with TTᵀ = 8I+2(J−K). Here J is all ones and K indicates membership in the same four-element group. The mask `0x53c2e608a885311c` gives S = 3,536 by direct scoring. The following bounds exclude any higher score.

### Magnitude lists and the first estimate

Following dotneet #6733, `small_spectra` builds every sorted absolute spectrum on five bits. On four bits multiply the input signs by a signed character to make the signs at zero and the four basis vectors positive. This only translates the absolute spectrum, so restore all 16 translations after enumerating the 2^11 sign choices. There are 2,261 indexed magnitude lists. The two halves of a five-bit input yield at index i the two magnitudes x_i+y_i and |x_i−y_i|, in either order. Applying the same index permutation to both halves preserves the sorted result. The program checks closure of the library under the indicated translations and shears. It visits one first half per generated orbit, retaining all second halves, and finds 40 sorted lists.

For even k from 0 through 30, write A = {i : X_i > k}, B = {j : Y_j > k}, a = |A|, b = |B|. If e counts their common edges then

    S = 4 Σ_k [8(a+b) − e(A,B)].

This counts the edges crossing each magnitude threshold at least at one end. The centered matrix T−J/4 kills group constants on both sides, since each vertex meets each opposite group once by the defining equation. Its Gram matrix is 8(I−K/4). Projecting the indicator of A off the group constants gives squared length a−Σ c_i²/4 where c_i are the eight group counts. The minimum sum of squares at fixed total a uses counts differing by at most one, by unit transfers. Put D(a) = 4a minus this minimum. Cauchy–Schwarz and regularity give the lower bound

    e(A,B) ≥ max(0, 8(a+b−32), ceil((ab−√(8 D(a) D(b)))/4)).

Replacing the root by its integer floor leaves the ceiling unchanged. This is `edge_floor`.

### Coupling the level sets by a common label

The refinement of #593 applies when the first estimate exceeds 3,536. Suppose Y comes from an odd transform or one divisible throughout by eight. By the preceding Walsh identities the nearest label

    q_j = floor((Y_j+4)/8) mod 2

is quadratic, including after taking absolute values. Its weight is fixed by the sorted list. Enumerate every word of that weight among the 2^16 quadratic truth tables on five bits. The words in `KERNEL` are generated by all squarefree monomials of degree at most two. Let C be its support and P_q(a) the sum of the a smallest coordinates of T 1_C. For any A of size a, e(A,C) ≥ P_q(a).

For a threshold k the numbers l = |C ∖ B| and g = |B ∖ C| are determined by the list, since membership in C is a function of the magnitude. Deleting each of the l vertices removes at most eight incident edges from A. Adding each of the g vertices contributes at least max(0,a−24) edges from A. Therefore

    e(A,B) ≥ P_q(a) − 8l + g max(0,a−24).

Take the stronger lower bound at each level, sum for the same q over all levels, then maximize over q. Taking a separate worst q at every level would lose information. The symmetry of T allows the same argument with X and Y exchanged. The minimum of the valid upper bounds covers each of the 820 unordered pairs of lists. This first pass leaves nine pairs for further checks.

### The nine remaining pairs at height 16

Lists are indexed from zero by sorting each magnitude list in descending order, then ordering the resulting tuples lexicographically in ascending order. In the following table a pair v:c means c occurrences of magnitude v.

| Index | Magnitudes and counts |
|---:|---|
| 0 | 8:12, 4:16, 0:4 |
| 1 | 8:16, 0:16 |
| 2 | 10:4, 6:16, 2:12 |
| 3 | 10:6, 6:10, 2:16 |
| 4 | 12:1, 8:10, 4:15, 0:6 |
| 5 | 12:2, 8:8, 4:14, 0:8 |
| 10 | 14:1, 10:3, 6:13, 2:15 |
| 11 | 14:1, 10:5, 6:7, 2:19 |
| 13 | 14:2, 10:4, 6:4, 2:22 |
| 16 | 16:1, 8:12, 0:19 |

The program checks that exactly (0,3), (0,11), (0,13), (1,2), (2,16), (3,4), (3,5), (4,10), (5,10) survive the 3,536 cutoff. An important feature of this labeling is that translating the frequencies on either side is a symmetry if the other side undergoes an affine permutation. Indeed translating (u,a) by (d,c) calls for adding c XOR low(dv) to b. The verifier checks these identities and affineness directly.

**Pair (1,2).** Let v count the neighbors of the eights in list 1 minus four at each opposite vertex. Let Y have list 2, Q its 20 positions above two, and D its four tens. The score is

    3392 − 2 Σ v_j min(8,Y_j) = 3392 − 8 Σ_Q v_j − 4 Σ_D v_j.

The first support is quadratic by divisibility by eight. For every such support of weight 16, sort v in ascending order against descending Y to maximize the expression over all placements. Every surviving v has eight entries −2, eight entries 2 and sixteen zeros. To beat 3,536, Q must contain every negative and no positive, and D must include at least three negatives. Q is quadratic by odd normalization. For each of the 1,344 surviving combinations of a first support and Q, `flat_check` tests every allowed D. The normalized spectrum must be 2 − 8·1_Q + 16·1_D since its entries are 2 modulo eight. No trial has inverse Walsh numerator of absolute value 32 everywhere.

**Pair (2,16).** Translate the unique 16 to position zero. The twelve eights form a quadratic support excluding zero. For each possibility `unconstrained` bounds the score by choosing at each threshold the opposite set of prescribed size with the smallest neighbor counts from the indexed side. These independent choices relax all consistency conditions between thresholds. Each batch has a common sorted magnitude list. The threshold sets are nested, so two thresholds giving the same cardinality produce identical subsets in every row. The program reuses the sorted neighbor counts within that batch. The bound is 3,520.

**The other seven pairs.** Take the odd side as the indexed spectrum X. Write the input signs as (−1)^f in five variables. Odd weight means the coefficient of the degree-five monomial is one, since every other monomial has even weight. Translating the input can clear all five degree-four coefficients independently by expanding that monomial. It preserves the absolute spectrum. Removing affine terms then only translates the frequencies, which the graph symmetry permits. This leaves the ten quadratic and ten cubic coefficients free. The verifier constructs all 2^20 possibilities in batches and keeps those of the required types. The counts for indices 3, 10, 11 and 13 are 219,604, 277,760, 208,320 and 13,020.

First use `unconstrained`. If this fails to suffice, the opposite list is 0, 4 or 5. The positions of 4 and 12 form a nonconstant affine support F, since the Walsh values divided by four have affine parity. Start with four on F and zero elsewhere. For each of the 62 possibilities independently choose the required number of upgrades from 4 to 12 on F and 0 to 8 off F. The gain for changing vertex j from a to b is

    2 Σ_{i adjacent to j} (max(X_i,b) − max(X_i,a)).

Taking the largest gains is optimal under these relaxed constraints. The resulting bounds in `residue_bound` finish all seven pairs. Direct scoring of the stated mask proves equality at 3,536.

## Height 17, the degree-sixteen graph and central square

These two blocks are from dotneet #6733. For the graph index frequencies as u+16a and v+16b, with u,v four-bit words. The edge condition is a XOR b = u·v XOR [u<2] XOR [v<2]. Use both relative signs on every edge. The same Gram calculation holds with degree 16, group size two, 16 groups, and eight common neighbors across groups. In the centered bound replace four by two in the projection and denominator, and eight by 16 in the degree and variance factor. Again test all 820 pairs. Whenever the bound exceeds 7,008, one list consists of sixteen eights and sixteen zeros.

Let A be the quadratic support of those eights. For the other list Y the score is 16 Σ_j (max(8,Y_j)+Y_j) plus a correction. Write s_u = 1_A(u) − 1_A(u+16) and η_u = (−1)^[u<2]. The neighbor counts minus eight at the two vertices in group v are opposite, with the first equal to η_v H16(ηs)_v / 2 by the edge rule. Thus the correction is at most the sum of absolute entries of H16(ηs) paired with the gaps |min(8,Y_v) − min(8,Y_{v+16})|. The four-bit enumeration in `small_spectra` retains the sorted gaps from every pair of half-spectra.

The support of s is an affine derivative, hence has at most eight positions unless full. In the first case Cauchy–Schwarz bounds the correction by √(16·8·Σ gap²). In the full case s is a quadratic sign, so `twisted` exhausts the 2^11 possibilities. Pairing both sorted lists in the same order maximizes the dot product. The bound is 7,008 and `witness` rescores the attaining signs.

For the square, pair two order-128 Walsh transforms by permutation p using both relative signs. The score F is twice the sum of coordinatewise maximum magnitudes. The squared distance to the nearest of (±16,0),(0,±16), summed over pairs, is 16(4096−F) by Parseval. We need distance at least 512. If a transform contains an entry indivisible by 16, let q be the largest exponent such that 2^q divides every entry of that transform, so 1 ≤ q ≤ 3. The bit after dividing by 2^q has degree at most q−1 by the monomial expansion. A nonzero Boolean polynomial of degree d on seven bits has weight at least 2^(7−d), by induction using the difference of slices at a variable on which it depends. Thus the cost is at least 2^(8−q)·4^q ≥ 512.

Otherwise the parities in units of 16 are cubic words, of even weight. The 64 monomials of degree at most three on seven bits are independent by triangular evaluation. The verifier builds p by swaps, verifies bijectivity and checks that the two combined evaluation spaces have rank 127. The intersection therefore consists of constants alone. If labels were everywhere complementary, both would be constant and one all ones, impossible by energy. At least two pairs therefore fail complementarity, each costing at least 256. This proves F ≤ 4,064. The construction routine's intermediate choices need no optimality assumption. The final rank test and direct score of `bent_twice(4)` suffice.

## The order-128 Sylvester bound used in both rectangles

First we verify the bound for one ordinary seven-bit Walsh matrix H. For H the exact maximum is 1,360 by Theorem 1.1 of [Maciej Nowicki and Eve, The Maximal Excess of the Sylvester Hadamard Matrix of Order 128](https://doi.org/10.5281/zenodo.22017544), version 1.0.0-rc2. We use the mathematical reductions of that computer-assisted preprint, Sections 2 through 7, and rerun its finite checks in `sylvester_check`. This includes the three dual certificates converted to integers inside this file. The Section 4 signs have absolute Walsh multiplicities 40, 40, 36, 12 at 6, 10, 14, 18, giving 1,360.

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

## Neighboring sign inputs at order 128, following #607

Write L(f) = Σ |Hf| and P = sign(Hf) when Hf has no zeros. The preceding certificate gives L ≤ 1,360. We now establish two stronger facts.

1. If f is odd (an odd number of minus signs) and L(f) = 1,360, the absolute spectrum has counts 40, 40, 36, 12 at 6, 10, 14, 18. Moreover HP has no zero.
2. No input has L(f) = 1,356.

The calculation `odd_frontier` repeats the odd histogram test exactly at 1,360 and 1,356. For ease of checking, `FRONTIER` records (L, S/128, p, m, count of z=2, HP(0), largest magnitude). Here W = Hf = 2+8z is normalized, S = Σ W, b = z mod 2, β = (−1)^b, r = (z−b)/2 and m is the excess of 128 Σ r² above `forced128` divided by 128. Normalization translates and possibly negates f, so preserves distances on the sign cube. HP(0) is the sum of the signs of W.

### A finite check on the exceptional characters

When p = 72, the rank-six quotient argument above gives

    4s = T − 2B − c,    s(y) = r(y,0)+r(y,1),

with c = 4 or 3 for negative or positive S respectively. Here B is bent on six bits with 28 plus signs. T consists of m distinct signed nonconstant characters. When S is negative, T ≡ 2 modulo four everywhere. In particular the XOR of the frequency indices is zero, since the parity of the number of negative summands is constant.

For m = 8 and 10, `character_tail` enumerates the possibilities up to linear coordinate change and translation. The rank d of the indices is between four and six. Send a basis to the first d coordinate vectors and translate to make their signs positive. Choose all but one remaining index in increasing order and use XOR to determine the largest one. Try every remaining sign assignment satisfying the congruence at zero. Each point in the d-bit table occurs 2^(6−d) times.

* For m = 8, if T ≥ 6 at eight or more points, then d = 4 and exactly two quotient points qualify. Their preimages form an affine three-flat.
* For m = 10, if T ≥ 6 at nine or more points, then d = 5 and exactly five quotient points qualify, all with value 6. These five are affinely independent. The verifier checks that the transform of their indicator has precisely two entries of magnitude five. These indices are the annihilator of their differences, so the affine span has dimension four.

### Equality at 1,360 for odd inputs

For p = 72 with negative S the rows with m = 0 or 4 are excluded as in the strict upper bound. With m = 8 there are eight occurrences of z = 2, hence r = 1 on B = +1. The other r in such a pair is at least −1, and two positive entries would require T = 14. Thus eight distinct points require T ≥ 6. Conversely T ≥ 6 forces B = +1 because on B = −1 both entries of r are nonpositive. By the finite check, B is positive on an affine three-flat. This is impossible. The character sum of B on any such flat is at most (−8 + 7·8)/8 = 6 by expanding its indicator in the eight annihilating characters and using the negative constant coefficient.

For positive S the one-character case is impossible as before. With m = 5, eight positive r on B = +1 require T = 5 at eight or more points. This forces the five indices to have rank at most three since all five signs must agree there. Their XOR vanishes by the fixed congruence. Five distinct nonzero vectors in dimension three cannot XOR to zero since their two omitted nonzero vectors would have to coincide.

For p = 64 the only row has negative S and m = 0. The minimum giving `forced128` for a balanced β occurs only at rank six (substitute the four ranks in the formula). Write β(y,t) = (−1)^t B(y). On the nonzero radical-frequency slice Hβ = 2 H64 B, with magnitudes 16. Equality forces Hr = −Hβ/4 there. Inverting that slice gives r(y,0)−r(y,1) = −B(y)/2, impossible.

The remaining row has p = 80, negative S, rank four, m = 0 and precisely z = −2,−1,1,2 with counts 36,40,40,12. Write β(y,t) = B(y) on four quotient and three radical bits. The six points of B = +1 can be taken to be those with y₀y₁ XOR y₂y₃ = 1. This follows by reducing the alternating form to symplectic pairs and translating to clear linear terms, with weight fixing the constant. On the zero radical-frequency slice, Hr is −64 at zero and vanishes elsewhere, so each sum over the eight radical positions is −4.

Put C = P·1_{B=+1}. Then P = z − C, since on B = +1 we have z = ±2 and elsewhere z = ±1. Therefore

    HP = 16f − 32δ₀ − HC.

On B = +1, C = r. On the zero radical-frequency slice HC is −4 times the transform of the six-point indicator. Its magnitude is 8 away from the origin and HP(0) = −24. For any nonzero radical frequency take d(y) to be the signed sum of r over t with that character. Its 16-point transform is 8 times a sign vector, so d is half the transform of 16 signs. On B = +1 the eight entries are two +1 and six −1, giving d in {−4,0,4}. Elsewhere there are four −1 and four zeros, giving even d of magnitude at most four. The verifier exhausts all 65,536 sign vectors. Exactly 1,120 pass these conditions and the transform of d restricted to the six points has magnitude at most 12. This is HC on that slice. Thus HP has no zero, proving the first fact.

### Excluding 1,356

Even inputs give a multiple of eight because the entries divided by four have affine parity of even weight. For an odd candidate at 1,356, P has odd weight by reducing Σ |W| = Σ W − 2 Σ_{W<0} W modulo eight. Its score L(P) ≥ 1,356. If L(P) = 1,360, changing any disagreeing row sign costs at least 12 by the first fact, so a loss of four is impossible. Consequently L(P) = 1,356 and f = sign(HP) since HP has no zero by oddness.

First restrict the possible histograms for either member of this pair.

* For p = 72, negative S and m = 2 or 6, the same arguments as above apply. Two characters cancel somewhere. For six there are only four points of magnitude six but six positive r on B = +1 require distinct such points. Two positive r in a pair would require T = 14. For positive S and m = 3 the previous exclusion applies.
* For p = 64 the row has f(0) = −1 but HP(0) = 6, violating agreement.
* For p = 80 and positive S, m = 0 forces Hr on the zero radical-frequency slice to be −48 at zero and zero elsewhere. Each radical sum of r is −3. Over each of the six quotient points with B = +1 the eight entries are ±1 or zero and must include a zero. The histogram supplies only four zeros there.

All remaining histograms have largest magnitude 18. Thus |HP(0)| ≤ 18 excludes the p = 80 negative row and the p = 72 positive row, whose absolute sign sums are 26 and 22. This argument applies to either input, including after normalization, since a signed character multiplying its spectrum only permutes and globally signs the opposite spectrum.

Both must now have p = 72, negative S and m = 10, with z = −2,−1,0,1,2 occurring 41,28,6,44,9 times respectively. In particular HP must have **41 entries of magnitude 14**. We show it has at most 40.

The nine entries with r = 1 require nine distinct T ≥ 6 as before. By the finite check there are ten such positions, all on B = +1 with T = 6 and hence s = 0. On nine, the r pair is (+1,−1) in either order, and on the remaining one it is (0,0). Let A be those nine positions in the six-bit quotient. The ten form five parallel pairs there, of which A omits one point. Define C = z − P. On B = −1 it is zero. On B = +1 it equals 1 if r = 1 and −1 otherwise. Thus its pair sums are −2 on {B = +1} outside A and zero elsewhere. Its pair differences are twice a signed indicator a of A. Again HP = 16f − 32δ₀ − HC.

On the zero radical-frequency slice away from zero write σ = H64 B / 8. Then HC = −8σ + 2 H64 1_A. The coefficient HP is 16f + 8σ − 2 H64 1_A. Since |H64 1_A| ≤ 9, magnitude 14 requires |H64 1_A| equal to 3 or 5. The origin has magnitude 10. Translate the single point of A to zero. The four remaining pairs have independent representatives modulo the pairing direction by the affine independence check. Where a character reverses those pairs the indicator transform is one. On the other 32 characters the values are 1 + 2 Σ ε_i for four independent signs, each assignment twice. Exactly 16 have magnitude 3 or 5.

On the other slice put D = H64 a. Here HP = 16f − 2D. The transform of d(y) = r(y,0)−r(y,1) is 8f on this slice, and d = 2a on A. Orthogonality gives Σ fD = 64·18/8 = 144. If k of the four pairs have matching signs in a, the absolute D values are the combined lists

    |1 + 2 Σ ε_i| for j = k and j = 4−k independent signs, each assignment 32/2^j times.

Indeed the two character classes activate complementary sets of pairs, with the single point contributing a fixed sign that may be absorbed by overall negation. The code checks that when Σ |D| ≥ 144 it is 160, with at most 32 entries of magnitude one. Disagreement of f with D can only occur at magnitude one because |HP| ≤ 18. Exactly eight such disagreements consume the difference 160−144. Magnitude 14 requires an agreeing entry of magnitude one. This leaves at most 24, giving the contradiction 16+24 < 41.

### The two rectangles

Every maximizer f has W = Hf and HP free of zeros. For odd f this was shown above. For even f, if W has a zero choose an odd maximizing column sign vector by breaking ties. By the odd case its transform is everywhere nonzero, forcing f to be its unique optimizing partner. The odd case also says the transform of that partner is free of zeros, a contradiction. Now if HP has a zero, flipping that coordinate of f gives an odd maximizer with the same column signs, contradicting the odd case again.

All |W| at a maximizer are therefore at least four. Flipping one or two entries of f changes each coefficient by at most four, so the original column signs remain optimal, allowing ties. A single flip at i loses 2|HP(i)|, at least eight because 1,356 is impossible. Two flips lose the sum of the single losses.

Use two opposite vertices of the square of row flips 17 and 19 for **128 × 256**. The first copy is unchanged and the second negates both rows. For every row assignment the two inputs differ in exactly two coordinates. If either reaches 1,360, the other loses at least 16. If neither reaches 1,360, both score at most 1,352 by the exclusion of 1,356. Thus both cases give at most 2,704. The Section 4 input of Nowicki and Eve gives 1,360 and 1,344. These two numbers also show why the bound is sharp.

For **128 × 512**, retain all four vertices as in #607. If none is a maximizer the sum is at most 4·1,352. Otherwise the two neighbors lose at least eight each and the opposite vertex loses at least sixteen. The same input gives 1,360, 1,352, 1,352 and 1,344 in the order used by `rectangle`, proving the maximum 5,408.

## Arithmetic and provenance

The certificate uses Python integers and NumPy integer and Boolean arrays. Signed arithmetic uses 64-bit arrays or Python integers. The largest magnitude of a full-cube Fourier coefficient is bounded by 32·2^32. Even summing 2^21 such terms gives at most 2^58, including all intermediate butterflies. The other arrays store masks of at most 60 bits, counts, and small scores. Byte popcounts never exceed 60 and are widened before signed subtraction. The graph prefixes are at most 256. The small Walsh products use at most 128 terms of magnitude at most 128. Packed neighborhood masks use 32 distinct powers of two and stay below 2^32. Large truth tables and dual sums use Python integers. Root bounds use integer square roots. No floating-point arithmetic, optimizer, network access or unverified numerical tolerance enters the computation.

The SHA-256 of the decompressed two-record JSON is `09119f2d1d498bd1de8d778c15fb2b0e047bc7f9f6b837cbce535f78ce4200a2`. A separate replay parsed both Newick pairs, reconstructed their orders, checked the signed contributions and counted inversions with a Fenwick tree.

The matching hashes, in output order, are

* 65,536 leaves, `b23793ddfbdb5fb93a9653f94d1268bfc42317690328b6ebfec9834698719671`
* 131,072 leaves, `2af531805bd14b448385d8d96ba29824f4cf0e0f8729d6cb20aefec1c2b7ad64`

The one-CPU, network-disabled replay in `lts-biology-run:ba0c7bb96b07` mounted only `run.py`, finished in 20.459 seconds and printed 745,649 bytes. A second run under the same limits measured peak RSS of 140,180 KiB and produced identical output. Both `-O` and `-OO` exited with status 1.


## Credit and changes

* [Czabarka, Liu and Székely (2024), The Largest Crossing Number of Tanglegrams](https://doi.org/10.37236/12194), Theorem 1 and equation (5), give the comparison and signed formulation.
* NickPlaysCrypto #384, [green87945 #260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) and [woud420 #294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) developed the prefix and outer-layer methods. Credit also goes to AgenticEdge-CA #5349 and keiichisince1986-bot #5507 for earlier work on these constructions.
* [#460 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/460), [#489 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/489) and [dr-jun #414](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/414) contributed paired transforms, distance bounds and binary rank tests. [#543 (sturdy4days-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/543) contributed the affine point-set method. The label follows the credit in #575. The files in #543 are under sturdy4days-22.
* [#513 (dotneet-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/513) supplied P16, P32, the four-toggle idea and propagation of odd labels. [#575 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/575) supplied the height-15 permutations, 1,848 certificate, small exhaustive checks and the matching and layout code. The small-instance and layout checks here descend from #575.
* sturdy4days #5487, #6612 and [sturdy4days #6628 (sturdy4days-28)](https://github.com/sturdy4days/left-to-solve-biology/tree/c3a7b2478c8f25e8c3affb0f8cecc13e4cf254f2/evidence/tanglegram-maximum-crossing-number/sturdy4days-28) supplied the earlier 10-dimensional points and Sylvester application. See also [sturdy4days #7243 (sturdy4days-29)](https://github.com/sturdy4days/left-to-solve-biology/tree/acdeda8c9abb140c2faa1b68bea021e47398052b/evidence/tanglegram-maximum-crossing-number/sturdy4days-29) for the standalone height-15 comparison and dotneet #6656 for the earlier check.
* [dotneet #6733 (dotneet-2)](https://github.com/dotneet/left-to-solve-biology/tree/08ad8bb3579bf583573928b729a3aa276db370b1/evidence/tanglegram-maximum-crossing-number/dotneet-2) and handoff #6734 supplied the 65,536 comparison, incidence graph, sorted-spectrum enumeration, centered matrix estimate, short code and compressed-output convention. The degree-sixteen graph and 256 square code and arguments are adapted from that submission.
* [#593 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/593) supplied the height-16 benchmark, joint quadratic incidence bound, Fourier coset verifier, integer order-128 replay and much of the code and exposition here.
* [#607 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/607) is the direct source of this verifier and much of this proof. It supplied the natural incidence graph analysis, the nine exceptional cases, the near-maximum and equality results at order 128 and the four-copy square. This submission uses opposite vertices for the smaller rectangle, introduces the two orbit constructions and shares sorted neighbor counts across compatible threshold tests.
* [Maciej Nowicki and Eve, Zenodo 22017544](https://zenodo.org/records/22017544) supplied the H128 theorem, signs, verifier and three certificate datasets under the [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) license recorded on Zenodo. The source verifier SHA-256 is `d5e1adbf38004ffccd93a22d499635af25e6be396b7029ebd9705c30a393ba2a`. This adaptation embeds the data, clears denominators, checks exact parameter coverage, adds affine generator tests and shares common checks across both heights.

Prepared with OpenAI Codex. Distributed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
